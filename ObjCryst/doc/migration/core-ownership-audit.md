# ObjCryst #107 — source-level core ownership audit

**Baseline:** ObjCryst master commit `1cd83fe6b89ef3a26dadc93c156fd064f1798a48`. Line numbers refer to this baseline, not to the evolving integration branch. This is an audit and implementation checklist, not a claim that the changes have been implemented or tested. Date: 2026-12-23.

## Design contract

- One intrusive reference count per heap-owned object, with C++ strong handles and nanobind using that same count. No separate Python-only keepalive registry substituting for C++ ownership.
- Heap allocation is required for objects passed into owning APIs; short-lived stack temporaries and explicitly bounded internal borrow relationships may remain.
- Every relationship is classified: structural ownership, functional dependency, non-owning backlink, non-owning registry/index, or an ephemeral borrow bounded by its owner.
- Strong reference release never substitutes for detaching a relationship. Disconnection of clocks, client/registry relationships and UI observer links must happen while the previous referent is still pinned.
- Removal should leave externally retained objects alive, and useful when their own dependencies suffice. Parent-dependent operations need either a well-defined detached behavior or a clear exception, never unchecked null/dangling dereferences.
- Constructors, cloning, XML reload, exception paths, static shutdown and optimizer temporary objects are first-class cases.
- Python-facing return policies, copying behavior and object identity should remain as close to the existing public API as the new lifetime contract permits.
- Preserve Fox's current top-level ownership convention initially, but implement it through explicit strong intrusive handles rather than accidental ownership in globally observing registries.

```mermaid
flowchart TD
    Py[Python wrapper] -->|same intrusive count| X[Heap C++ object]
    CPP[C++ ref handle] -->|same intrusive count| X
    C[Crystal] -->|owns| S[Scatterer]
    C -->|owns| P[Scattering power]
    S -->|functional dependency| P
    S -.->|tracked parent only| C
    D[Scattering data] -->|retains| C
    PP[Powder pattern] -->|owns| PD[Powder component]
    PD -.->|tracked parent only| PP
    PD -->|owns| RP[Reflection profile]
    PD -->|owns| T[Texture]
    T -.->|tracked parent only| PD
    M[Molecule] -->|owns| A[MolAtom]
    M -->|owns| B[Restraint or rigid group]
    B -->|retains constituent atoms| A
    A -->|retains| P
    A -.->|tracked parent only| M
    B -.->|tracked parent only| M
```

Arrows marked "owns" or "retains" advance the object's common intrusive count. The dotted relationship does not. Registries used merely to locate objects must not supply hidden ownership. A detached parent's lifetime token must not keep the parent alive or constitute an alternate ownership counter.

## 1. Common ownership and observing registries

### Existing implementation and anchors

- `ObjCryst/RefinableObj/RefinableObj.cpp:1019–1032`: release hooks used currently to defer deletion in bindings.
- Same file `1075–1150`: `ObjRegistry<T>::Register`, `DeRegister` (object and name), `DeRegisterAll`. Raw pointer vector + list, registration deduplicated by pointer, registry clock and optional GUI synchronization.
- Same file `1172`: `DeleteAll` dispatches through release hooks for `RefinableObj`, direct delete for other types.
- Same file `1393–1459`: base-class globals and constructor/destructor registration.
- Same file `2270–2284`: `AddSubRefObj` / `RemoveSubRefObj`, including clock edges.
- `ObjCryst/ObjCryst/Crystal.h:161–167`: public mutable scatterer and scattering power registries.
- `ObjCryst/ObjCryst/Molecule.h:956–978`: public mutable child pointer containers.

### Required work

1. Introduce lightweight refcounted base and RAII handle supporting const/derived conversions (including virtual base adjustments); explicit new-object factory; count starts at zero; copy/move of objects cannot copy lifetime state. Clarify deletion responsibility and forbid direct deletion of live strongly owned objects.
2. Keep generic observer registries valid for non-refcounted entries (`RefObjOpt`, options, other small classes). Not every `ObjRegistry<T>` can become owning; in particular auto-registering from constructors into a global owner creates a permanent owner or early-construction hazard.
3. For owning registries either a dedicated owning policy or a private strong-reference collection with a read-only raw index is acceptable. Ensure public mutable registry operations cannot bypass owning APIs. Do not copy raw registry objects (clock, GUI, and pointer metadata) when cloning objects.
4. Address `DeRegister(const string&)` reading its erased vector slot (existing bug); cache the removed pointer before erasing and update both representations consistently.
5. Define common observer-link mechanism, likely a tracked non-owning parent pointer or parent lifetime token with checked access. This must catch unattached copies and objects whose constructors create a parent link before ownership registration.
6. Retire manual `ReleaseObj`, release hooks and delete flags after all users migrated. During transition distinguish legacy direct ownership and refcounted ownership; never release an adopted object twice through parallel paths.

### Base destructor hazard

The `RefinableObj` base destructor currently traverses its sub-object registry and deregisters clients. Derived member children may already be destroyed by this stage. Remove/replace this raw traversal and ensure all relevant links are detached before releasing owning members. `RefinableObjClock::~RefinableObjClock` (same file:95) unlinks its own parent/child clock graph, but cannot repair arbitrary external pointers to the clock (notably parameters). Clock copy construction must not duplicate graph links; existing assignment behavior only copies ticks.

## 2. Parameters: independent metadata lifetime, invalidatable value/clock aliasing

### Anchors

- `ObjCryst/RefinableObj/RefinableObj.cpp:225–314`: constructors, initialization and copy. Copy aliases `mpValue` and `mpClock`.
- `339–526`: value access/mutation, pointer access, human-scale operations, limits, relative mutation.
- `584`: value-dependent derivative step.
- `665–675`: assign/click clock.
- `733–867`: `RefinableParProxy` forwards metadata and value access to raw `mpSrcPar`, with separately assigned clock.
- `1664–1736`: AddPar by value/copy, pointer, copied/proxy list; RemovePar.
- `2108–2127`: ResetParList, stored parameter sets.
- `2186`: SetDeleteRefParInDestructor.
- `ObjCryst/RefinableObj/LSQNumObj.cpp:938–949`: compiled list reconstructs and changes delete flag based on copy_param (incorrect for allocated proxies).
- `ObjCryst/RefinableObj/GlobalOptimObj.cpp:90,116,142,441–498`: compiled-list deletion flags and rebuild.

### Core problem

Retaining the `RefinablePar` object is not enough: its value often resides directly in a parent's REAL, CrystVector or phase object, and its clock in a parent/member. A copied parameter may preserve independent fixed/limit metadata yet refer to the same underlying value/clock storage. A proxy may share metadata too. Detaching only the source parameter's pointer does not stop copied parameter objects from accessing freed storage.

```mermaid
flowchart LR
    Owner[Owner's REAL/clock storage] -->|owns and invalidates| State[Shared storage validity]
    Src[Source RefinablePar] --> State
    Copy[Copied RefinablePar with independent metadata] --> State
    Proxy[Compiled proxy] -->|strong ref| Src
    Py[Retained Python wrapper] -->|strong ref| Copy
    D[Owner destruction or reallocation] -->|invalidate before storage dies| State
```

Shared storage validity is not a second lifetime counter for any object. It tracks whether value/clock access is legal. The source and copied parameter objects still each have the same single intrusive lifetime mechanism used in C++ and Python.

### Required work

- Storage-owning parameter lists own the parameter objects. All copies/proxies retain required value-state/source metadata handles.
- Make value/clock validity centrally checked in every access/mutation path. A detached parameter can retain its name, limits, fixed/used status, sigma and other independent metadata; define consistently whether `GetPointer` returns null or throws and how identity-based lookup handles invalid state. Value-dependent operations must throw a descriptive exception, not dereference null. Include XML, Print, human value, derivative step, relative limits and clock clicks.
- Real-storage owner invalidates the shared state *before* removal, reallocation or teardown. Compiled alias-list removal/reset only releases the alias, leaving the source intact. Temporary stack parameters frequently passed to `AddPar(tmp)` must not invalidate their copied owner's state when the temp dies.
- Preserve `copyParam=true` behavior (metadata can be independent while underlying value is shared) and `copyParam=false` proxy behavior (forwarding source metadata).
- Track independently assigned proxy clocks, and verify any equations or `RefParType` lifetime edges if those are exposed as independently Python-owned values.
- Stop using `SetDeleteRefParInDestructor`; this currently leaks allocated proxies in LSQ's false-copy mode. Every list owns its own parameter objects (which may in turn reference source params).
- Audit parameter index-map and saved derivative cache keys; invalidation during removal may leave old object/REAL addresses in cached structures. Rebuild or remove dependent cache entries when membership changes.

**Storage-reallocation hotspots:**
- `ObjCryst/ObjCryst/PowderPattern.cpp:351–375,693`: background interpolation points resize data before `InitRefParList` resets parameters. Invalidate old params before resizing.
- Same file `2963–3023`: shifting pattern scale factors and removing wrong-index parameter (see section 5).
- `ObjCryst/ObjCryst/ScatteringCorr.cpp:406–437`: texture phase deletion; parameters must be detached before deleting phase storage.
- `ObjCryst/ObjCryst/Molecule.cpp:3876–3985`: atom coordinate and occupancy parameter removal.
- `ObjCryst/ObjCryst/IO.cpp:689–760`: ZAtom registry and ZAtom-owned REAL values during XML input.

## 3. Crystal, scatterers, scattering powers

### Anchors

- `ObjCryst/ObjCryst/Crystal.cpp:118–179`: copy via XML, destructor explicitly releasing scatterers/powers according to old flag.
- Same file `188–207`: AddScatterer/RemoveScatterer.
- Same file `241–282`: AddScatteringPower/RemoveScatteringPower, bump-merge/bond-valence maps.
- Same file `1627–1969`: ConnectAtoms (temporary molecules and atom replacement).
- Same file `1972–2075`: MergeEqualScatteringPowers (repoints atoms and molecular atoms; unrecognized scatterer warning).
- `ObjCryst/ObjCryst/Scatterer.cpp:69–84,136–138`: constructor/copy capture raw crystal and accessor dereferences unconditionally.
- `ObjCryst/ObjCryst/Atom.cpp:57–153,487–519`: Atom constructors/init/set power.
- `ObjCryst/ObjCryst/IO.cpp:930–1223`: Crystal XML parsing, optional preservation/reuse of existing scattering powers.
- `ObjCryst/ObjCryst/Molecule.cpp:1946–2034`: Molecule created with Crystal before AddScatterer.

### Required work

- Crystal owns strong refs to attached scatterers and scattering powers, retaining incoming objects before registration or replacement. Detect/reject a scatterer already attached to another owning crystal unless explicitly moved; repeated insertion into same owner should be well-defined and must not increment multiple times.
- Scatterer parent is a checked non-owning reference. Clear the attachment on removal; if constructor announces context before actual membership, that context pointer must still expire on crystal destruction. Do not require a detached atom/molecule to retain the entire crystal for its own lifetime.
- Atom scattering power is a strong dependency; similarly MolAtom and ZAtom. Dummy/no-power atoms remain legitimate null cases.
- Decide attached scattering-power removal policy. Existing Crystal calculations iterate registered powers, which makes silently removing a power still used by a constituent scatterer scientifically suspect. Recommend rejecting removal while an attached scatterer references it, except during explicit remapping/complete teardown. A retained detached atom may freely keep its power after removal. Preserve or explicitly revise `mvBumpMergePar` and `mvBondValenceRo` cleanup.
- During ConnectAtoms, pin temporary molecule and extracted atoms as necessary; ensure rejected candidates release normally. During MergeEqualScatteringPowers, remap all relevant dependencies including ZAtom or reject unsupported cases.
- Crystal XML reload should preserve existing externally retained children where possible but not reuse stale raw storage. The existing `SetDeleteSubObjInDestructor(false)` behavior tries to reuse equivalent powers by name; explicitly specify whether/when to preserve Python identity on reload. Pin reuse candidates through parsing, attach retained refs only after successful construction, avoid raw deletion.
- Clear cache indexes containing removed objects where necessary (ScatteringComponent lists, named lists, neighbor/distance maps) and ensure clock propagation reflects each ownership change.

## 4. Molecule and related small objects

### Anchors

- `ObjCryst/ObjCryst/Molecule.h:58–139`: MolAtom raw scattering power and Molecule.
- Same file `164–242,270–333,365–430`: bonds, angles, dihedrals with atom pointers and Molecule backlink.
- Same file `526`: RigidGroup inherits a raw-pointer set.
- Same file `956–978,1162–1170`: mutable child lists/vector storage.
- Same file `612–729,1278–1334`: stretch-mode and derived caches hold raw child pointers.
- `ObjCryst/ObjCryst/Molecule.cpp:255`: MolAtom power setter.
- Same file `2034–2156`: Molecule copy and destructor.
- Same file `3876–3985`: atom/parameter/restraint addition and removal.
- Same file `4254–4269`: internal temporary optimizer and conformation refinement.

### Required work

- Lightweight intrusive counters for MolAtom, MolBond, MolBondAngle, MolDihedralAngle, RigidGroup. Preserve Python wrapper identity and concrete class types.
- Molecule owns all direct child memberships. Restraints (bond/angle/dihedral) retain their constituent atoms strongly so retained restraints can still compute geometry after parent or atom removal, wherever no extra parent calculation is necessary.
- MolAtom retains its scattering power; Molecule backlink for each child is tracked non-owning.
- RigidGroup should retain its members or provide a checked membership abstraction satisfying detached behavior. Public inheritance from raw set permits unchecked mutation; redesign required if that mutability remains public.
- On atom removal, detach impacted coordinate/occupancy params and dependent restraints first; prune rigid groups and center-atom references; invalidate dependent connectivity, stretch-mode, cost and coordinate caches. Pin removed objects through mutation and GUI notifications. Consider retained restraint functionality after attachment is gone.
- Ensure all raw child-pointer caches remain within a valid owner generation; no exposed reference into mutable vector/derived cache can silently outlive the generation.
- Molecule structural copy must rebuild new children, their parent links and cross-references, not copy counters or accidentally retain original child ownership.
- ZAtom is independently bound in pyobjcryst. `ObjCryst/ObjCryst/ZScatterer.h/ cpp` and IO: give ZAtom suitable counter, ZScatterer owner registry, strong power dependencies and checked parent links. Review raw GlobalScatteringPower ownership separately.

## 5. Data and powder pattern

### Anchors

- `ObjCryst/ObjCryst/ScatteringData.h:631`: Crystal*.
- `ObjCryst/ObjCryst/ScatteringData.cpp:469–504,519–521,665`: constructor, shallow copy, destructor, SetCrystal.
- `ObjCryst/ObjCryst/PowderPattern.cpp:133–140,279`: component parent setup and copy.
- Same file `1026–1128`: PowderPatternDiffraction constructors/destructor and parent registration with several clock links.
- Same file `1067,1357,1478,1644`: lazily new'd internal Le Bail diffraction-data objects, not currently reliably released.
- Same file `1293`: diffraction SetCrystal delegates to ScatteringData.
- Same file `2894–2946`: PowderPattern ctor/copy (component registry shallow-copied at 2925) and destructor.
- Same file `2963–3023`: component add/remove and scale parameter mutation.
- `ObjCryst/ObjCryst/PowderPattern.h:572,602,604,648,1162`: raw reflection profile, embedded texture objects, Le Bail data, embedded Radiation.
- `ObjCryst/ObjCryst/DiffractionDataSingleCrystal.h:365`: embedded Radiation.
- `ObjCryst/ObjCryst/ReflectionProfile.h:365`, `ReflectionProfile.cpp:1287,1306,1325,1360,1481,1620`: profile's raw UnitCell dependency.
- `ObjCryst/ObjCryst/ScatteringCorr.h:56,143`: raw data and texture backlinks.
- `ObjCryst/ObjCryst/ScatteringCorr.cpp:319–337,406–437`: phase lifetime and DeletePhase.
- `ObjCryst/ObjCryst/IO.cpp:1942,2364–2474`: diffraction and pattern parsing, pattern component lookup.

### Required work

- ScatteringData strongly retains crystal. SetCrystal must pin incoming and old crystal, unhook old client's registration, subregistry and all old lattice/group clock relationships, then attach new relationship and release old. Destructor needs same symmetric unlink. Copy should use the setup path (not just copy raw crystal pointer).
- PowderPattern structurally owns components. Attachment is a non-owning parent relation; prohibit simultaneous incompatible attachments. Both background and diffraction SetParent implementations establish different clock relationships; implement fully symmetric removal. Detached components can use their retained dependencies but operations requiring a pattern must fail safely.
- Pattern copy currently shares original component registry, fails to reparent and may omit observation state. Deep clone and attach components, preserve scale factors/observation data/other copy semantics explicitly. No sharing of structural parent relation.
- RemovePowderPatternComponent currently removes a scale parameter for last registry entry irrespective of target, then searches for removed component after deleting registry entry and risks unsigned underflow. Compute index before mutation; detach all affected old params before reallocating scale storage; preserve remaining parameter metadata. Prefer stable per-component scale storage if possible; otherwise rebuild safely.
- Reflection profile and Le Bail data are functional dependencies owned by diffraction; retain old references until clock links removed. Setter must never delete old profile if other refs exist, and same-object replacement must be safe. Profile UnitCell/Crystal dependency should be strong if independently usable, or checked/detachable if merely parent context.
- Convert four embedded externally accessible RefinableObj children to heap-owned references: two Radiation instances (PowderPattern, DiffractionDataSingleCrystal) and two textures (PowderPatternDiffraction). Preserve public getter reference signatures to minimize API churn, audit copy/assignment as value copying vs sharing intentionally. Convert optimizer compiled-list embeddings separately (section 6). Ensure reference members outlive dependent clock hooks.
- Texture retains its own phase objects; texture phase parent reference checked. A retained texture must not dereference destroyed diffraction data via `ScatteringCorr::mpData`. Detach and guard operations needing parent. On DeletePhase, invalidate params before freeing phase REALs. Current phase-deletion code collects param pointers, removes params, deletes phase, then ReleaseObj(params); remove manual deletion and ensure pins where still used.
- Evaluate dormant `ObjCryst/ObjCryst/PDF.cpp:47–129`: shallow PDF copy and raw phase ownership, strong dependency on Crystal from PDFCrystal, checked phase PDF backlink. PDF object excluded default GNU build (`ObjCryst/ObjCryst/gnu.mak:4`, `#PDF.o`); either migrate and verify independently or explicitly defer/document.

## 6. Optimizers, compiled parameters and internal borrowing

### Anchors

- `ObjCryst/RefinableObj/GlobalOptimObj.h:102,278,338–341`: OptimizationObj independent class, embedded compiled RefinableObj, direct/recursive registries.
- `GlobalOptimObj.cpp:74–145,283–290,410–498,533–545`: construction, adding model, retrieval, compiled list/recursive cache building.
- `ObjCryst/RefinableObj/LSQNumObj.h:38,144,226–235`: LSQ independent class, raw direct model map and embedded compiled list.
- `LSQNumObj.cpp:844–870,938–949`: assignment of model, compiled-list access and reconstruction.
- `ObjCryst/ObjCryst/ZScatterer.cpp:142–149`: ZMoveMinimizer has embedded optimizer and adds *this in constructor.
- `ObjCryst/ObjCryst/Indexing.cpp:1549`: CellExplorer sets itself as refined object in embedded LSQ.
- `ObjCryst/ObjCryst/Molecule.cpp:4254–4269`: local optimizer refines *this.
- `ObjCryst/ObjCryst/PowderPattern.cpp:436–466`: local Bayesian minimizer and LSQ taking stack object.
- `ObjCryst/ObjCryst/PowderPatternBackgroundBayesianMinimiser.h:36` and .cpp: borrowed background used as helper/dependency.

### Required work

- Public external optimizer setup retains requested refinable objects strongly; old direct list/map and recursive cache entries must not dangle. Choose strong snapshot membership for recursive models or ensure cache rebuild/invalidation before access. Mutable registry/map access must not bypass ownership.
- **Do not turn every existing AddRefinableObj/SetRefinedObj invocation into strong ownership blindly.** ZMoveMinimizer and CellExplorer would self-own through embedded optimizers, including during partial construction. Refactor internal scratch methods or introduce clearly named internal-only borrowing. A borrow must not escape the known parent/stack duration. Recursively discovered children need compatible handling (no reintroduced parent self-cycle from the recursive cache).
- LSQ Bayesian minimizer itself is stack allocated; do not acquire a deleting intrusive ref to it. Scope scratch refinement or heap-allocate the helper with a checked/non-owning relationship back to its background model.
- Both compiled-list RefinableObj members should be heap-owned handles if externally accessible. Ensure retained old compiled lists either preserve valid independent metadata or safely invalidate expired dependent source storage. Prefer stable compiled list identity across rebuild if Python compatibility requires it; ensure aliases are detached appropriately.
- OptimizationObj is not a RefinableObj subclass. If scope includes Fox or Python lifetime of optimizers, add the same refcount base, not an alternative lifetime mechanism. LSQNumObj likewise independent; review Python-exposed getters and self/ref relationships.
- Update optimizer saved parameter sets, recursive index structures, covariance and derivative maps across model membership changes; enforce invalidation even if previous source params are retained externally.

## 7. XML, CIF, experimental Undo and top-level ownership

**Scope clarification (24 December 2026):** Undo/Redo is experimental, not an available Fox feature. History findings below are retained for future work, not a #107 functional implementation or acceptance gate. Adapt dormant code only as necessary to avoid compilation or ownership API regressions.

### Anchors

- `ObjCryst/ObjCryst/IO.cpp:203,223–269`: XML single/all object loaders. LoadAll returns void, allocates globals and relies on constructor auto-registration.
- Same file `930–1223`: crystal reload, child objects and scattering power reuse (notably 1151–1193).
- Same file `1942,2364–2474`: powder component parse and later global name lookup.
- `ObjCryst/ObjCryst/CIF.cpp:1002–1303,1307–1322`: factories return raw pointers, may create/reuse registered objects and resolve Crystal dependencies.
- `ObjCryst/ObjCryst/Undo.cpp:205,227,249,271`: reconstruction XML input for top-level objects.

### Required work

- Return owning handles or explicit owning bundles/sink from loaders and factories. If retaining C++ compatibility wrappers around raw factory results temporarily, document exact adoption and ensure ownership is transferred safely before local refs disappear.
- XML parse pinning must preserve sibling components until resolution; pattern XML currently parses components then uses globally registered names to attach them. Prefer a local owner vector/map in load context to avoid accidental aliasing by equal names/zero-count intermediates.
- Ensure root loader retains the entire newly loaded graph until references resolved and handoff (Fox explicit owner, Python return object collection, or other C++ owner). On failed XML/CIF parse, all temporary owned objects cleaned; no dangling registrations or clock links.
- Undo may snapshot/remove/restore top-level objects. Replace manual delete/release hooks with dropping the Fox owner. An external strong reference must keep removed old objects alive, with explicitly defined detached/obsolete state; avoid silently repurposing objects by name unless existing identity semantics require it.
- Global top-level registries are convenient for discovery and existing Fox semantics; distinguish Fox's explicit lifetime ownership from general observing registries. Avoid strong self-registration in constructors.
- Check destruction during static registry shutdown; an owning registry that destructs objects whose destructor deregisters from that same registry can reenter container mutation. Explicit orderly clear or disconnection protocol required.

## 8. Suggested implementation stack and handoff

| Patch | Primary scope | Gate before dependents merge |
| --- | --- | --- |
| A | Intrusive handle/refcount base, observer-link policy, registry corrections, ownership assertions | RAII tests including virtual base, copy, count monotonicity and release |
| B | RefinablePar, alias validity, compiled alias behavior, storage invalidation helper | Source/copy/proxy destruction and removal tests; no stale clock dereference |
| C | Crystal, scatterers, power dependencies, tracked parent links | Add/remove/copy/replace, detached power/atom and crystal destruction |
| D | Molecule children, ZAtom, removal algorithms and caches | Retained children/restraints, rigid groups, geometry/copy tests |
| E | ScatteringData, pattern components/profile/embedded children, scale/interp storage | Replacement, deep copy, removal index, retained Radiation/texture/profile tests |
| F | Optimizers/compiled-list ownership, scratch borrow paths | Constructor self-cycle checks, LSQ/proxy lifetime, refinement regressions |
| G | XML/CIF/Fox adoption contract and obsolete hook/flags cleanup (experimental Undo compatibility only) | Exception-clean import, roundtrip, global registry behavior |
| H | Broad C++/wx/pyobjcryst validation, C++ migration guide | Cross-platform full regression suite; sanitizer and Python compatibility evidence |

A–B define shared public conventions; C, D, E can proceed in separate worktrees against those stable conventions. F relies on parameter lifetime API. G must coordinate exact ownership handoff with Fox and nanobind agents. No partially migrated public branch should be merged to the default branch.

## 9. Testing and known baseline test changes

- `test/unit/test_common.h:80`: MakePbso4Crystal currently returns Crystal by value. Callers in ground_truth.cpp, api_scattering.cpp, api_powderpattern.cpp, api_crystal.cpp, api_optimization.cpp frequently pass stack models into owning APIs. Migrate factory/test locals to heap references; use scoped handle plus reference alias where convenient to reduce churn.
- `test/unit/api_crystal.cpp:116–200`: old release-hook and SetDeleteSubObjInDestructor tests. Replace hook assertions with destructor instrumentation/common count assertions, including ConnectAtoms and XML reload behavior.
- `test/unit/api_molecule.cpp:105–110`: retained atom/bond release hooks; replace with actual strong reference tests.
- `test/unit/api_powderpattern.cpp:1071–1109`: profile and parameter hooks; verify lifetime/invalidatable storage instead.
- `test/integration/tutorial_*`: audit raw factories, top-level model allocations and stack optimizers; ensure root refs scoped to lifetime.
- Exercise sanitizer builds (ASan/UBSan, LSan where available); run C++ numeric and XML roundtrip suite, then wx-enabled build and Fox scripted/manual checks, then Python identity/GC/regression suite on the exact core integration commit.

### Focused test matrix

| Scenario | Expected invariant |
| --- | --- |
| Two C++ refs, then Python wrapper, then drop in any order | Exactly one object destruction after final strong ref |
| Remove owned child while C++/Python retains it | Child detached from container yet alive; no old clock updates |
| Destroy parent before independently retained child | No stale backlink; independent operations work; parent-only methods report clear failure |
| Retain atom after power registry removal where legal | Atom's own dependency keeps power alive |
| Replace ScatteringData crystal twice incl same object | New count correct, old graph unlinked, no obsolete parent clock events |
| Retain parameter and copied/proxy aliases after owner death/realloc | Independent metadata works; value/clock operations throw, not crash |
| Clear compiled proxy list while source owner alive | Source parameter remains valid |
| Remove powder component at first/middle/last positions | Correct scale and parameter associations; no underflow |
| Add/remove many molecule atoms and restraints, keep one restraint | Constituent atoms retained, all parent cache/membership invariants valid |
| Internal self-refinement constructors and exceptions | No strong cycle, stack-pointer deleting ref or early deletion |
| Deep copy crystal/pattern/molecule, destroy original | Copy coherent, parent links refer to copy, intended power sharing explicit |
| XML/CIF invalid input and duplicate names | No leaked temporaries or wrong-registry object adoption |
| Fox project clear, exit | Explicit top-level ownership released safely |
| Python garbage collection and C++ registry traversal interleavings | Same shared count; no independent binding owner or dangling C++ pointer |

## 10. Decision points for implementation review

These are audit recommendations, not new requirements silently attributed to the user:

1. Disallow removal of attached, still-used scattering powers rather than permit an internally inconsistent Crystal; support explicit remapping in merge/removal.
2. Select tracked parent-link strategy that handles unattached objects, not only registered children.
3. Specify detached parameter access semantics (throw on value/clock access, retain metadata); preserve alias metadata behavior.
4. Define structural clone semantics for PowderPattern components and identity policy for XML reload, particularly equivalent scattering powers already retained in Python.
5. Determine stable identity policy for heap-owned embedded Radiation/Texture and compiled-list getter objects across assignment/rebuild.
6. Decide whether dormant experimental PDF code is part of this migration's tested scope.
7. Make scratch-only borrow API inaccessible or conspicuously internal; document legitimate exception to external heap-only ownership rule.

