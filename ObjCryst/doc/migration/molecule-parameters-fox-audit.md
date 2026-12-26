# ObjCryst #107 — molecule, parameters, wxCryst and Fox ownership audit

**Status:** read-only source audit and implementation/test recommendations, not an implementation or an executed GUI test report. Anchors refer to ObjCryst commit `1cd83fe6b89ef3a26dadc93c156fd064f1798a48` and pyobjcryst commit `5176c837db510765ff1f45a37f9137ae7a0dc5e8`; line numbers are approximate source spans (the foundation adds a few lines to `RefinableObj.cpp`) and will shift on the integration branch; function/class names are the stable anchors. Unless prefixed by `pyobjcryst/`, paths below are relative to the ObjCryst repository root. Consult the main #107 plan for the canonical intrusive handle interface; `ref<T>` in this document is schematic, not a proposed competing type.

## 1. Invariants and scope

- **Exactly one strong-reference count per owned C++ instance, shared with Python.** A Python wrapper, a C++ owner and a temporary guard all hold/release that same lifetime. No independent Python-owned count governing the same allocation; no wrapper-specific retention registry. Intrusive base copy construction starts a new object with a fresh count. Assignment must not overwrite the destination's count. Use release on the last owned reference, not `delete` on a borrowed pointer.
- Owned objects are heap-allocated. Stack temporaries/embedded value objects can remain value objects, but cannot be adopted into an intrusive owner or exposed with a refcounted wrapper unless first converted to heap storage. This distinction matters for temporary `RefinablePar` objects, `RigidGroup` copies and stretch-mode caches.
- Separate **membership** (e.g. being in a molecule or a Fox document) from **lifetime**. A retained removed object should no longer affect the old parent's caches, cost, GUI or XML, but should continue to work where its actual dependencies survive. A detached object must not retain its former parent simply to paper over broken ownership.
- A strong dependency on an object needed for a computation is appropriate. A parent backlink used for contextual metadata or change notification is non-owning, with safe invalidation. Do not introduce strong cycles. Raw observers are acceptable internally if their invalidation is explicit and provable.
- The count protects lifetime, not concurrent mutable state. GUI updates, registry mutations and optimisation/MD must obey thread/lifetime rules independent of the counter implementation.

## 2. Molecule ownership graph

```mermaid
flowchart TD
  CP[Crystal] -->|owns| M[Molecule]
  CP -->|owns registered powers| S[ScatteringPower]
  M -->|owns| A[MolAtom]
  M -->|owns| R[Bond / angle / dihedral]
  M -->|owns| G[RigidGroup]
  R -->|owns each constituent| A
  G -->|owns members| A
  A -->|owns if non-dummy| S
  A -.->|checked non-owning parent| M
  R -.->|checked non-owning parent| M
  G -.->|optional checked membership context| M
  M -.->|checked non-owning crystal| CP
  PY[Python or external C++ refs] --> A
  PY --> R
  PY --> G
```

Arrows labelled owns denote strong native references. This topology avoids a parent/child cycle while retaining the dependencies necessary for detached geometry. The diagram does not prescribe that every internal cache is an owned public object.

### 2.1 Atom and restraint lifetimes

| Anchor | Current hazard and proposed change |
|---|---|
| `ObjCryst/ObjCryst/Molecule.h:58–150` (`MolAtom`) | Coordinates/occupancy are stored directly in the atom; `mpScattPow` and `mpMol` are raw. A non-dummy atom should hold a strong reference to its scattering power, and have a checked non-owning molecule backlink. A dummy atom has no scattering power. Guard C++ accessors that dereference a null scattering power; preserve the Python `None` behaviour for dummy atoms. |
| `ObjCryst/ObjCryst/Molecule.cpp:191–262`, `:300–337` | `GetMolecule()` directly dereferences `mpMol`; x/y/z setters click parent clocks unconditionally; `SetScatteringPower()` reaches the parent. Allow detached coordinate/name/occupancy/scattering-power mutations while skipping parent clocks. `XMLInput` needs checked parent/crystal context for named-power lookup; XML output from stored state can remain valid. Expose a `HasParent` or equivalent query if consistent with main design. |
| `ObjCryst/ObjCryst/Molecule.h:164–427`; `Molecule.cpp:378–444`, `:487ff`, `:660–721`, `:781ff`, `:970–1041`, `:1108ff` | Bonds store raw pairs; bond angles and dihedrals store raw atom vectors. Make these owning (2/3/4 refs respectively); update all constructors, rewire setters, XML input and iterator adapters. `GetMolecule()` must check the parent. Geometric cost and likelihood computations already use constituent atoms: detached restraints can retain usable geometry/likelihood rather than merely surviving as zombies. |
| `Molecule.cpp:611–612`, `:941–943`, `:1302–1305` | Rewire operations currently overwrite raw references. Acquire new atom before releasing old, validate same-molecule membership when attached, and update connectivity/cache clocks. A detached restraint may work from a retained atom set without a molecule. |
| `Molecule.h:956–978`, `:1162–1178` | Public mutable `GetAtomList()`, `GetBondList()` etc. and raw vectors allow mutation outside owner bookkeeping. Use owning containers and explicit graph mutators, or an owner-aware container/view; raw read-only borrowed views are acceptable with documented mutation invalidation. Do not keep a separately mutable raw list plus a strong-reference sidecar that can silently diverge. |
| `Molecule.cpp:2034–2131` | Copy constructor currently recreates state by XML and finds source crystal in a global registry. Detached copies may have no live crystal. Preserve deep-copy semantics, use a copy path based on available owned state; operations needing named crystal power resolution should fail clearly if context is missing. Do not copy stale GUI pointer/parent links. |
| `pyobjcryst/src/extensions/nb_molatom.cpp:42` | `MolAtom` copy constructor bound to Python. A copied atom is a new allocation and must not clone the source's count or widget attachment. Audit whether source molecule association is meaningful or should become detached on an independent copy. |

**Backlink subtlety:** public C++ child constructors take a `Molecule&`; a user can build a child that is not added into the molecule's owner lists. Nulling backlinks by iterating only owned children during parent destruction misses such standalone children and copies. Prefer a checked non-owning parent lifetime token or an equivalent explicit registration of *all* backlinks, and clear the membership backlink on explicit removal even while the parent remains alive. Do not keep an independent owning reference to the parent from the child. Checked expiration of a token does not itself solve concurrent dereference; the relevant thread/lock contract still applies.

### 2.2 Removal, rigid groups and destruction ordering

- `Molecule.cpp:3932–3987` (`RemoveAtom`) removes coordinate parameters and dependent bonds/angles/dihedrals, clears centre atom, erases/releases atom, and updates display. It **does not remove rigid-group membership**. `pyobjcryst/src/extensions/nb_molecule.cpp:105–125` explicitly documents retaining/leaking the atom when a group still refers to it, and manually releases the coordinate parameters. This workaround is not the target architecture. There is also a `KeepRestraintAtomsAlive` guard in this and the individual removal bindings.
- `Molecule.cpp:4002–4123` individual restraint removal also mutates `RefinableObj`'s restraint list and invokes UI updates. Nested updates while `RemoveAtom` is halfway through changing the graph should be consolidated into a final update, so neither optimiser nor GUI observes inconsistent membership.
- `Molecule.h:526ff` (`RigidGroup`) derives publicly from `std::set<MolAtom*>`. Public `insert`, `erase`, `clear` bypass ownership, and Python `nb_rigidgroup.cpp` exposes set-like mutation. Change to an owning set/composition with controlled membership mutation. Preserve Python set-like methods with adaptors. A copied group should contain strong refs to the same atoms (where existing shallow-copy semantics apply), but have a new count. `Molecule.cpp:4142ff` copies a supplied group on add; `:4222ff` removes groups; `:7901ff` resets rigid-group transforms. `ObjCryst/wxCryst/wxMolecule.cpp:1171,1712` builds local group temporaries. `ObjCryst/wxCryst/wxMolecule.h:250` stores an embedded `RigidGroup mGroupCopy`. These temporary value groups must never be refcount-adopted.
- Recommended rule for a removed atom: eliminate it from every active rigid group and retire any no-longer-valid group; handle the rigid-body coordinate transform before changing membership, and do not leave stale atom indices. The exact minimum viable group size and overlap policy should follow the existing rigid-body algorithm, not silently introduce a crystallographic restriction. Mutating a retained group outside membership must not reactivate it in the parent. Test strict rigid groups during and after optimisation.
- `Molecule.cpp:2134–2158` destructor currently releases atoms before restraints and does not include rigid-group cleanup in the shown block. New order: stop active worker access; detach GUI/backlinks; invalidate parameters and all observer caches; remove restraint aliases; release owning graph containers in dependency-aware order. Keep locally retained handles through any cleanup callback requiring the object. Remove `mDeleteSubObjInDestructor` flag and `del` booleans from core ownership semantics; retain deprecated Python signature shims only if needed for compatibility.
- `Molecule.cpp:2331–2441` XML input builds atoms/restraints/groups, and the copy constructor uses this path. Ensure fresh load and in-place reload have defined semantics (currently input appends child state in relevant paths). A failed load must unwind only new allocations; an intended replacement must detach old retained children, not overwrite their state in ways that create dangling parameter aliases. Audit import from Fenske–Hall Z matrix, connectivity rebuild and molecule conversion helpers.

Suggested remove transaction (not a precise API specification):

```mermaid
flowchart TD
  S[Acquire local strong guard for target and affected children] --> P[Stop / exclude concurrent topology changes; reset rigid transforms if needed]
  P --> V[Invalidate or detach affected value/clock aliases and GUI links]
  V --> R[Detach active restraints and rigid group memberships]
  R --> C[Clear centre atom/backlinks/caches; erase owning membership]
  C --> U[Update clocks and display once on consistent graph]
  U --> D[Drop guards: last reference destroys; others remain detached]
```

### 2.3 Internal observers and special public exposures

`Molecule.h:1179ff` holds connectivity/atom-bond tables, ring lists, centre atom, rotor/flip groups, scattering components, Z-matrix state, MD atom-group caches and stretch modes. `Molecule.h:1355ff` includes stretch modes in embedded `std::list` nodes; `MolRing` stores raw atom pointers (`:462–467`), and `MDAtomGroup` stores raw sets/vectors (`:727–730`). Not everything needs an intrusive handle: purely internal computed caches can continue to borrow, but any cache holding a removed object must be invalidated before access or release.

`pyobjcryst/src/extensions/nb_stretchmode.cpp:61–118` exposes stretch modes and atoms; users can also create standalone modes. If wrappers are returned for internal list nodes, rebuild/erase is not safe merely because the molecule itself survives. Before final release, either convert publicly retained mode instances to heap/strong-owner objects, return defined detached copies, or implement a checked invalidation scheme stopping access to invalid embedded nodes. For standalone modes, hold strong dependency references if they must keep atoms/restraints/molecule alive; ensure they cannot form a parent cycle. Never apply intrusive adoption directly to an embedded list node. Audit existing stretch-mode API and tests before deciding whether this is part of the child migration PR or a separately gated follow-up.

## 3. RefinablePar: handle lifetime is distinct from backing storage

A counted `RefinablePar` wrapper does not automatically make a raw `REAL*` or `RefinableObjClock*` valid. This is especially important for an externally held parameter of a deleted crystal, removed atom, deleted texture phase or replaced background interpolation vector.

| Anchor | Current hazard / implementation implication |
|---|---|
| `ObjCryst/RefinableObj/RefinableObj.h:200–224`, `:492–535`, `:555–605` | `Restraint` is a virtual-destructor base of `RefinablePar` and molecular restraints. Decide the intrusive base placement once to avoid two counters in a multiple-inheritance object; if `Restraint` is counted, its subclasses reuse that count. Both value and clock are borrowed, and proxy source is raw. |
| `ObjCryst/RefinableObj/RefinableObj.cpp:225–330` | `RefinablePar` initialization and copy currently copy the raw value and clock pointers. A copied parameter may alias the same model storage even though it has independent metadata. Design alias validity independent of each wrapper's lifetime. |
| `RefinableObj.cpp:344–527`, `:584`, `:668–676` | Value/get/set/mutate/relative calculations and clock click dereference pointers. Central checked access must cover all these paths, and also the print/serialisation helpers. Metadata (name, flags, limits as absolute metadata) remains usable when backing value is invalid. No dangling assigned clock. |
| `RefinableObj.cpp:733–870` | `RefinableParProxy` delegates nearly all metadata/value functions to `mpSrcPar`. Replace source with a strong handle; a proxy must remain valid to inspect even when source is unlisted, and fail safely if shared backing storage is invalid. Prevent cycles in proxy/delegation chains. |
| `RefinableObj.cpp:1664–1728` | `AddPar(const RefinablePar&)` heap-copies a descriptor; `AddPar(pointer)` adds same descriptor; `AddPar(obj,copyParam=true)` shallow-copies backing pointer, false makes proxies. Constructor code widely creates `RefinablePar tmp` stack value descriptors and clones into the list. Migrate owned insertion to precisely one strong reference per membership entry; preserve explicit cloning semantics rather than intrusively adopting stack temporary. |
| `RefinableObj.cpp:1730–1740`, `:1445–1459` | `RemovePar` only erases; callers sometimes manually release. New Removal must release its membership reference and update list clock/index/cache. The owner of *backing storage* must invalidate backing aliases before deleting/reallocating value or clock. Removing one list entry must not blindly invalidate all references to independent storage, including multiple entries in one list. Base destructor alone may be too late: derived members/clock values are destroyed before base destruction. |
| `ObjCryst/ObjCryst/PowderPattern.cpp:351–375` | `SetInterpPoints` resizes backing vectors *before* rebuilding parameter list. Invalidate old borrowed values before resize or replace and ensure any synchronous UI callback sees the safe state. |
| `ObjCryst/ObjCryst/ScatteringCorr.cpp:406–437` | `TextureMarchDollase::DeletePhase` removes five parameter entries, deregisters/deletes the phase, manually calls `ReleaseObj` on parameters. Replace with explicit alias invalidation before phase loss and ordinary membership release; guard wx field teardown. Renaming succeeding indexed phases must still work. |
| `RefinableObj.cpp:2199–2219` | `mvpRestraint` is a raw alias list. Make ownership semantics explicit: user-added standalone restraints may require ownership; internal duplicate lists must not cause cycles or a second deletion. Reconcile this with molecule's typed owning lists and `Restraint` base. |
| `pyobjcryst/src/extensions/nb_refinablepar.cpp:18–42,107ff` | `PyRefinablePar` holds an independent heap-allocated `REAL* pval` and deletes it in its destructor. A Python-origin parameter retained after list removal should keep its own usable storage. If native aliases retain storage independently, move that storage into a C++ shared validity/storage object or otherwise ensure aliases cannot outlive it without detection. |
| `pyobjcryst/src/extensions/nb_refinableobj.cpp:73–79,195–196`; `nb_molecule.cpp:339–344,539–540` | Existing binding helpers set deletion flags and keep references in Python. Replace lifetime workarounds with native ownership; preserve public method signatures and alias semantics. |

### 3.1 Proposed backing-storage model

Use a common checked backing state for all descriptors that alias the same value. This state is **not a second strong counter for the same RefinablePar instance**: it represents a separate object/resource (the backing data or its validity). Possible design:

- Native owner explicitly creates/attaches the alias state when declaring a parameter, with borrowed value and clock or owning storage as appropriate.
- Descriptor copies and proxies share/preserve access to that state. A temporary descriptor copy's destruction does not invalidate the actual value.
- True storage owner invalidates the borrowed value and clock before destroying/reallocating them. Independently allocated storage may remain live until its actual last owner disappears. It is also possible to keep a removed atom's coordinate parameter independently useful by tying coordinate-storage lifetime to the atom (but detach the parent clock and remove any cyclic edge first). If not implemented, document safe invalidation on atom removal.
- `GetValue`, setters, relative/value-dependent operations and XML output require checked backing value. `GetPointer` should have a well-defined null/exception behavior; callers cannot cache it across mutation/destruction. Clock assignment/notification is separately guarded. Detached metadata must not need a value.
- Explicit invalidation is idempotent and can be tested for every storage-reset site. For truly external C++ scalar values passed by raw pointer, document the lifetime obligation or provide an explicit validity token; no refcount can detect arbitrary stack memory expiration on its own.

```mermaid
flowchart LR
  P[Original parameter] --> V[Shared checked backing record]
  C[Copied descriptor] --> V
  X[Proxy] --> P
  O[True model storage owner] -.->|invalidate before storage changes| V
  V -.->|borrowed value / clock while valid| M[Native value and clock]
  H[External Python/C++ ref] --> X
```

Alternative for initially simple classes: explicit invalidation of the parameter and all its known aliases, provided complete alias tracking is proved and no stale clock survives. A single `mpValue=nullptr` on one descriptor is not sufficient with today's `copyParam=true` behavior.

### 3.2 Existing compatibility evidence

- `pyobjcryst/tests/test_refinableobj.py:187–208` Python/C++ parameter exchange; `:303–328` parameter-list forwarding and `testAddParTwice`; preserve object identity/behavior where meaningful even with repeated membership.
- `pyobjcryst/tests/test_molecule.py:80–94` AddPar; `:95–451` children, rigid groups, mutation; `:463–529` MolAtom accessors; `:749–867` stretch modes; `:909ff` retained wrappers on atom removal. These should be a baseline, not overwritten with weaker tests.
- `pyobjcryst/tests/test_powderpattern.py:728–805` includes texture deletion and background interpolation parameter/backing-storage cases; `test_molecule.py:909–924` covers retained atom and removed-coordinate parameter wrappers. Existing tests may specify legacy warning/exception details for invalidated parameter values. Keep Python exception classes/messages as close as possible; an intentional change must be justified and documented rather than hiding a stale-access error.
- `TestMolAtom.setUp` (`test_molecule.py:463ff`) creates local crystal then stores child objects; old keep-alive links may have kept parent hierarchy alive. Check whether each existing use genuinely requires a parent. Do not add a cycle to preserve unrelated methods; make detached calculations work from owned dependencies, and document the narrow parent-context limitation.

## 4. Fox, wxCryst and global roots

### 4.1 Preserve current Fox behavior without rooting every C++/Python object

Before this migration, Fox's global registries act *effectively* as document owner lists: creation generally allocates with `new`, constructor self-registers, creation drops the original raw variable, and later `DeleteAll` kills the objects. This is not a robust strong-reference protocol. For example, `Fox/src/Fox.cpp:1122` declares `PowderPattern data` on the stack for CLI simulation. Crystal, powder-pattern, diffraction-data and optimizer constructors also register objects created by C++ or Python, including temporary/internal objects. Making every registration own an intrusive reference would leak constructor self-registrations and/or eventually try to delete stack objects.

Keep the current *user-visible Fox root lifetime* while implementing the minimum separation:

1. Observing/live registries remain non-owning, with safe removal on destruction. A new explicit root-adoption action adds one strong native reference for Fox's long-lived heap-created objects. It may be implemented as an owning membership mode, a separate root collection keyed by identity, or a more complete document object if already available. Do not require redesign of Fox's overall registry architecture for #107.
2. All top-level app creation and load paths retain a native local guard immediately on allocation; publish the root only on successful creation/loading. Selection dialogs and UI updates must not adopt temporary objects. A loader that allocates multiple crystals must not discard ownership of the earlier ones when returning the last crystal.
3. Root removal should immediately withdraw active GUI/document membership, then drop the reference after cleanup. A retained crystal, pattern, diffraction object or optimizer remains a valid living object but is no longer an active Fox document root. Do not use global visibility of all living objects to infer document membership after this distinction.
4. Fox-specific listing, name resolution, save/history and unsaved-state detection should respect active root membership. A detached object with the same name must not shadow a newly created document root. Preserve the existing C++ registry inspection API where feasible; avoid adding strong roots to Python-created objects just because a registry lookup can find them.

```mermaid
flowchart LR
  P[Fox active roots] -->|native strong references| C[Crystal]
  P -->|native strong references| D[Diffraction data / powder pattern]
  P -->|native strong references| O[Optimizer]
  D -->|owns needed dependencies| C
  O -->|owns optimised objects| D
  G[Live-object registries] -.->|observe| C
  G -.->|observe| D
  G -.->|observe| O
  W[wx widgets] -.->|checked view of active members| P
  H[External C++/Python refs] --> C
  H --> D
  H --> O
```

This describes lifetime, not a required UI restructuring. It is consistent with postponing modernisation of all Fox global-registry design choices until a later issue.

### 4.2 Concrete migration anchors

| Source | Current risk, recommended change |
|---|---|
| `ObjCryst/RefinableObj/RefinableObj.cpp:1075–1093`, `:1095–1122`, `:1124–1147`, `:1149–1178` | Registry stores a redundant raw vector/list; `Register` can create wx widget; `DeRegister(All)` removes GUI then raw membership; `DeleteAll` snapshots raw list and calls release/delete helper. Clearly separate non-owning erase from release of an owning root/container. Avoid re-entrant mutation when destruction deregisters objects. Existing `DeRegister(name)` erases vector entry then uses `mvpRegistry[i]` to erase list (wrong object / out of bounds); delegate to reference overload. |
| `ObjCryst/ObjCryst/IO.cpp:223–269` | `XMLCrystFileLoadAllObject(filename/istream)` creates heap Crystal, PowderPattern, DiffractionDataSingleCrystal and MonteCarloObj, returns `void`. Migrate to return owning roots or accept a root sink, not just scan registry after XML parsing. Hold guards through `XMLInput` and exception paths; ensure dependencies can resolve in load context before publishing. Audit corresponding `IO.h` signatures and Python XML-load return conventions. |
| `ObjCryst/ObjCryst/IO.cpp:117–143`, `:1468`, `:1949` | Global save serialises *every* registry member; diffraction input looks up crystal by name globally. Use active-root scope for Fox save and name resolution, or explicit loader context, to prevent retained detached data or duplicate names polluting document state. Public legacy global-save API needs documented semantics. |
| `ObjCryst/ObjCryst/CIF.cpp:1002–1007ff`, `:1307–1340ff` | CIF constructors produce Crystal(s), powder pattern(s), single-crystal diffraction data; return/adopt all created roots, not merely a raw last pointer. Validate parse failure cleanup and intentional retained output ownership. |
| `Fox/src/Fox.cpp:119–147`, `:1008–1057`, `:1120–1169`, `:1928–1999` | CIF import helper currently discards return of CreateCrystalFromCIF and inspects appended registry entries; CLI XML and GUI compressed/uncompressed XML load calls ignore unreturned allocations; CLI uses stack PowderPattern for simulation. Update all load paths and keep non-root stack alternatives safe. |
| `Fox/src/Fox.cpp:2085–2091`, `:2102–2153` | File Close/Close All and `SafeQuit` currently call `DeleteAll` for optimization/data/pattern/crystal registries. `!safe` confirmation-disabled branch bypasses this cleanup and returns after `Destroy`. Stop work, detach UI and release document roots in dependency order on every shutdown/close route. Keep dialog confirmation separate from actual cleanup. |
| `Fox/src/Fox.cpp:2198,2222,2246,2257`, `:2345ff` | New Crystal, PowderPattern, DiffractionDataSingleCrystal, MonteCarloObj and example objects: use explicit root adoption on successful creation. |
| `Fox/src/foxgrid/wxFoxMaster.cpp:850–853` | Result reload directly kills all registry objects. Route through same document clear/reload with proper worker and widget handling. |
| `ObjCryst/wxCryst/wxPowderPattern.cpp:736–769` | `OnMenuRemoveComp` removes powder component then explicitly deletes it (`:762–763`). Remove double-delete path; native container removal releases ownership. Cancelled new component creation also needs RAII guard, even before adoption. |
| `ObjCryst/wxCryst/wxPowderPattern.cpp:3056–3196` | `WXCellExplorer::OnAutoLeBail` creates/selects Crystal and powder diffraction components. Adopt newly created document root explicitly; manage persistent explorer/model refs or invalidation on document removal. |
| `ObjCryst/wxCryst/wxCrystal.cpp:1059–1085`, `:1573–1586`, `:1634ff` | Remove scattering-power/scatterer and conversion paths may explicitly delete or use delete flags. Replace with graph membership operations, guard live selected values across modal dialogs and rebuild. |
| `ObjCryst/wxCryst/wxMolecule.cpp:936–943`, `:2352–2695` | Floating bond inspector and molecule/atom/restraint GUI updates depend on raw model pointers. Cleanup must be independent of object destruction when children survive removed from molecule. Audit all add/remove and grid-update paths for changed container iterators. |

### 4.3 GUI widget lifetime and worker threads

`ObjCryst/wxCryst/wxRefinableObj.cpp:122ff` (`WXFieldRefPar::~`), `:387–393` (`WXRegistry::~`), `:404–414` (`WXRegistry::Remove`), `:611–620` (`WXRefinableObj::~`) illustrate bidirectional references: a model remembers its widget, the widget calls its model's `WXNotifyDelete` on destruction, and model `WXDelete()` directly destroys its remembered widget. Registry removal queues `wxWindow::Destroy()`, which may finish later. Simply replacing `delete` with `release` will not make these callbacks safe: the model might be gone before widget destructor runs or model and registry may try to destroy the same widget. The same issue extends to wx atom/restraint/texture/radiation/profile classes.

Recommended model/view contract:

- Widget destruction and model/view detachment are idempotent and clear both links synchronously on the GUI thread before deferred destruction or release of the final model ownership reference. Keep local strong guards while model-dependent cleanup executes; guard destructor callbacks and later event handlers against null/invalid model link. Cancel scheduled events/timers or ensure they use a checked link. A removed-but-retained model has no stale widget association and can be reattached cleanly under a documented membership rule.
- If existing wx destructor callbacks need a live model, arrange the required on-main-thread teardown before releasing the model rather than introducing a permanent strong widget-to-model link that forms a model/widget cycle. Never delete or update a wx window from the arbitrary C++/Python thread that happens to release a last reference.
- `ObjCryst/wxCryst/wxGlobalOptimObj.cpp:503ff` (`WXMonteCarloObj::~`) attempts to stop optimisation work. Stop/join before app-document/model dependency cleanup; not only as a side effect of a late widget destructor.
- `ObjCryst/wxCryst/wxMolecule.cpp:1878–2030` contains `MoleculeMDTestThread`, a detached wxThread holding raw `Molecule*`, reading atom/restraint caches and calling `GetCrystal().UpdateDisplay()` (`:1989`) while running. Convert to cancellable/joinable managed work or an equivalent safe worker lifecycle. Pin any needed model dependencies while actively computing, suppress UI callbacks after document removal, and release guards only once thread has stopped. Pinning the molecule alone does not ensure its weak parent crystal remains valid or prevent concurrent topology mutation.
- Inspect optimisation, profile-fitting, indexing and grid threads for the same lifetime contract. Do not assume a thread-safe reference count makes their state mutations thread-safe.

Suggested close/remove order:

```mermaid
flowchart TD
  A[Request close / remove] --> B[Stop accepting edits and callbacks]
  B --> C[Cancel and join relevant workers]
  C --> D[Detach model/widget and active-root links on GUI thread]
  D --> E[Clear observer maps and child views]
  E --> F[Release active strong refs and temporary cleanup guards]
  F --> G{External/dependency refs remain?}
  G -->|Yes| H[Detached native object survives]
  G -->|No| I[Native destruction exactly once]
```

### 4.4 Fourier maps: replacement for Crystal client registry

`ObjCryst/wxCryst/wxCrystal.cpp:4153–4257`, `WXGLCrystalCanvas::CrystUpdate`, checks each `UnitCellMap::GetData()` against a Crystal client registry and enumerates its clients as possible `ScatteringData` sources. If #107 removes client registries, replace enumeration with live source discovery filtered by `GetCrystal` association — for example, observing `gRefinableObjRegistry` including powder diffraction components, not only top-level single-crystal datasets. Apply active membership filters where appropriate.

- Snapshot live candidates in a thread-safe/main-thread context, keep appropriate strong handles during rendering/update, and use pointer identity comparisons with live snapshot *before* dereferencing or dynamic-casting map data pointers. Casting a stale `UnitCellMap::GetData()` where virtual/multiple base conversion may access memory is not safe.
- Keep map lifetime and its actual data dependencies explicit: either maps observe and invalidate deleted/removed sources, or maps deliberately own dependencies and are removed from the active UI when data root is removed. Do not silently let an obsolete map retain a removed document.
- Update existing Crystal/data map invalidation and recomputation paths when switching data, replacing Crystal, closing a document and during refinement updates. Remove dangling observers promptly even for retained model objects.

### 4.5 Experimental Undo/redo, XML and identity (future work)

**Scope clarification (24 December 2026):** Fox has no supported Undo/Redo feature. The following history findings are retained for future work; #107 will not implement or enable Undo/Redo, nor require functional Undo/Redo tests. Adapt dormant code for build/ownership compatibility only if needed.

`ObjCryst/ObjCryst/Undo.cpp:33–72` and following copy/snapshot constructors store maps keyed by raw object addresses with `boost::shared_ptr<std::string>` XML snapshot values. `XMLConfig::Restore` at `:177–305` restores/recreates Crystal, diffraction, PowderPattern and optimization objects, then compares live addresses to old snapshot keys for deletion.

Existing edge cases directly relevant to the migration:

- Debug logging dereferences `pos->first` before testing membership (`:187,212,234,256`): historical pointer may be dead.
- A recreated object has a different address, yet the deletion pass (`:275–287`) tests membership by the historical raw pointer keys. Newly restored objects may be treated as extraneous. Address reuse can also falsely match a different object.
- Several paths serialize `ss << pos->second` rather than `ss << *(pos->second)` (`:222,244,266`), i.e. shared pointer rather than XML string. Correct and regression-test restoration of each object type.
- Restore currently `delete`s objects selected for removal (`:293–300`), regardless of external references.

Recommended independent undo subtask: snapshots remain XML strings, with stable active-document IDs (or generation-tagged identity and explicit old-to-new mapping) rather than historical raw address dereferences. Restore phase: establish desired active roots, restore/recreate crystals before diffraction/patterns, then optimizers; maintain the remapping and active membership throughout; do not destroy newly created roots in difference calculation. Retire undesired roots with normal GUI detach and release. A root retained externally after removal should not silently be treated as still part of the current document on next snapshot. Define whether undo reattaches that still-alive object or recreates a fresh document instance; prefer stable active identity where safe and document behavior where new instance is necessary. Test error/partial load behavior and preservation of unaffected object identity. The history must not keep an entire obsolete graph alive simply to reuse pointers.

## 5. Agent implementation split and dependencies

| Workstream | Scope and hand-off |
|---|---|
| Core protocol | Establish one intrusive reference protocol, copy/delete/adopt semantics, owning vs observing registry conventions and checked parent links. Publish shared interface and test fixtures first. |
| Parameters | Implement backing storage validity and proxy ownership, convert parameter list operations, audit all storage reset paths and derived destruction ordering. Coordinate with molecule and powder/texture code; provide Python-validity behavior contract. |
| Molecule | Convert atom/restraint/group owner containers and dependencies, backlinks, detach transactions, cache and deep-copy semantics. Coordinate parameter removal/invalidation and deliver C++ API signatures for wx and Python adaptation. |
| wx/Fox | In parallel with source conversion only after core interfaces are stable: explicit root adoption/load/save, two-way widget detach, worker lifecycle, GUI call sites and Fourier map discovery; defer functional Undo restore. Build full `__WX__CRYST__` code, not just Fox-nogui. |
| pyobjcryst | Use the same native count and native dependencies; erase `SetDelete*`/manual ReleaseObj/`KeepRestraintAtomsAlive` lifetime workarounds; adapt owning container signatures, wrapper identity and invalidated-parameter behavior. Preserve tests and public API as closely as possible. |

Avoid simultaneous incompatible edits to `Molecule.cpp`/`RefinableObj.cpp`. Use smaller PRs against the integration branch, with a matching ObjCryst commit or tagged SHA in pyobjcryst's integration branch. Every transitional PR should compile and pass the agreed core tests; full branch should also pass matched GUI and Python test gates. Keep both main branches unchanged until integration validation and the migration guide are complete.

## 6. Build routes and available tooling

At audit time this scratch environment contains neither `wx-config` nor `Xvfb`; no system wxWidgets development include tree was found. The environment also restricts outbound network (repository mirror and approved endpoints only), so local distro package installation/downloads cannot be assumed. No GUI build or runtime test has been executed in this audit. **Do not report Fox-nogui success as wxCryst success.**

The repository already has a realistic GUI build route: `.github/workflows/fox-build.yml`, which runs for `pull_request` and `workflow_dispatch`, on `ubuntu-latest` with a 45-minute timeout. Two build variants: bundled cctbx path and system cctbx path. Existing job installs the GUI toolchain and makes GNU rules link; use a PR targeting the #107 integration branch, not main.

Reproduce `fox-build` locally on a suitable Ubuntu runner (dependencies/commands exactly following the existing CI workflow):

```bash
sudo apt-get update
sudo apt-get install -y build-essential make \
  libwxgtk3.2-dev libfftw3-dev freeglut3-dev libnewmat10-dev \
  libgl1-mesa-dev libglu1-mesa-dev
ln -sf rules-gnu.mak ObjCryst/rules.mak
make -f gnu.mak -C Fox \
  shared-wxgtk=1 shared-fftw=1 shared-glut=1 shared-newmat=1 cod=0
```

The bundled variant may require access to third-party source archives from the build rules if not cached. The existing CI system-cctbx variant additionally installs `libcctbx-dev libboost-math-dev` and adds `shared-cctbx=1`; preferable when network-independent distro dependencies are preinstalled. Verify that package availability and CI outcomes match the runner, rather than assuming this sandbox has the packages. The built executable is `Fox/src/Fox`. Separate build directories/checkouts or fully clean between GUI vs non-GUI and debug vs sanitised builds (compile flags/layout differ). Existing `Fox/gnu.mak` enables `wxcryst=1 opengl=1 fftw=1` for the GUI target; `Fox-nogui` intentionally disables them.

The core/CLI regression route is `.github/workflows/non-gui-tests.yml`: Ubuntu default and `real_double=1 sse=0`, macOS ARM and MinGW/Windows. Local command:

```bash
FOX_TEST_TIMEOUT=30s make -C test all
# in a separate clean checkout:
FOX_TEST_TIMEOUT=30s make -C test all real_double=1 sse=0
```

`test/gnu.mak` builds unit tests, `Fox-nogui`, integration and regression. Existing and newly added foundation `test/unit/gnu.mak` targets include `api_intrusive_ref`, `api_refinableobj`, `api_molecule`, `api_crystal`, `api_scattering`, `api_powderpattern`, `api_cif`, `api_optimization`, `crystallography_workflow` and others. Extend these or introduce focused tests registered in `run_unit_tests.sh`. For sanitizer gate, add a dedicated make/CI option applying `-fsanitize=address,undefined -fno-omit-frame-pointer` consistently to all native compilation and link steps, with meaningful debug symbols and no conflicting optimisation flags. Include leak sanitizer on supported Linux runners; if third-party library or GUI infrastructure needs suppressions, document and narrowly scope them. `ObjCryst/rules-gnu.mak:37,43,146–165` controls CXXFLAGS, link flags and debug/release options. Do not suggest overriding CPPFLAGS wholesale without preserving essential include/feature defines.

GUI runtime additions (proposed, not presently in existing CI job): install `xvfb`, `xauth`, appropriate Mesa software GL and GTK runtime packages; launch GUI under `xvfb-run -a` with software GL where needed, using controlled fixtures and deterministic app/test shutdown. A headless window launch can detect initialisation crashes but doesn't prove ownership interactions. Add an event-loop harness or minimal app-driven scripted smoke covering model removal, deferred destruction, save/restore, optimiser cancellation. Avoid treating a timeout/kill as a successful clean shutdown. Run with ASan/UBSan and capture stdout/stderr/stack traces. Consider actual OS-specific builds later, as the existing GUI CI covers Linux only.

### User/manual validation before merging

The user should not need to be interrupted immediately: first implement and run native/GUI CI tests autonomously, and generate test fixtures/instructions. **Before merging into main**, if automated GUI harness or available runtime cannot cover critical real-window behavior, a maintainer/manual test run is required. Ask for review only then; state exactly which GUI outcomes remain unverified. Particularly valuable on the user's actual Fox setups: interactive OpenGL 3D/Fourier map viewing across remove/reload, multi-window teardown, grid server/client workflows, optimisation/MD live displays, platform-specific GUI lifecycle (Windows/macOS as applicable). A compilation-only CI result does not clear these gates. Use disposable sample inputs, not a production refinement session, when testing failure/shutdown paths.

## 7. Acceptance matrix

All retained-object tests should assert both semantics and lifetime (native destructor count or baseline registry/instance count where possible; ASan/UBSan/LSan on a dedicated Linux run). Python wrapper collection tests should check native lifetime, not just presence/absence of a weakref to a Python wrapper. Cover C++ ownership without Python at all, Python ownership without a parent wrapper, and mixed ownership with both destruction orders.

| Area | Acceptance scenario and expected observation |
|---|---|
| Detached atom | Hold atom externally, remove it from molecule, release molecule and original power owner; atom coordinates/name/occupancy and scattering power remain valid. SetXYZ updates fields without dereferencing former parent. GetMolecule reports detached safely. Dummy power remains None in Python. |
| Restrained atoms | Hold bond/angle/dihedral externally while removing a constituent atom; active restraints are removed, retained restraint and constituents remain alive, length/angle/likelihood remains evaluable; changing coordinates updates retained geometry. |
| Parent expires without removal | Hold atom + restraint, destroy parent directly without explicit remove. Access independent methods; checked parent access fails; no hidden parent ownership or leaks. Also test externally constructed unattached child given a parent reference, and atom copy. |
| Rewire | Replace an endpoint, destroy previous external reference, verify old atom is destroyed only if no remaining owner. Attached mutation updates topology. Wrong-parent attachment is rejected or follows explicitly documented adoption rules. |
| Rigid groups | Remove member atom from active group, handle prior rigid transform, run cost/optimisation and XML save/load; no stale membership. Hold group externally after removing it; set operations and retained atom use behave as documented. Group copying and Python `add/update/discard/clear/remove` remain functional without lifetime leaks. |
| Topology caches | Build connected rings, flip/rotor/stretch/MD caches, remove children, rebuild and calculate cost/reference geometry; no stale pointer use. Retained internal stretch-mode wrapper across rebuild is either a valid owned instance, an independent copy or safely rejected, never UAF. |
| XML/copy/import | Deep-copy attached molecule, optionally detached one where feasible; ensure separate identity/count and correct shared scattering powers. Reload XML over existing retained children and load malformed input: old detached children remain safe; partial allocations unwound. Test Z-matrix import and scatterer-to-molecule conversion. |
| Parameter independently owned | Create Python/native owned standalone parameter, add twice or into two lists, remove one membership and destroy list(s); parameter retains own value and valid methods until its last reference. |
| Parameter borrowed storage | Hold original parameter, copy alias, proxy, and optional chained proxy. Destroy actual owner / erase texture phase / replace background vector; all value operations fail consistently, all metadata still safe, no dangling clock. Verify one-list removal alone does not invalidate live aliases. |
| Parameter owner survives | Remove descriptor from list while underlying storage remains; precisely follow documented validity policy. Proxy forwarding must not force storage owner alive through a cycle. Parameter-list change invalidates indices/compiled optimisation parameter view. |
| Parameter clock | Remove atom/phase/background with assigned clock; exercise every Get/Set/Human/relative/mutate/print/XML path after invalidation. Plot/wx field callback cannot touch invalid value/clock. |
| Optimizer | Compile parameter list, replace subobject/storage, rebuild; no stale proxy state and unchanged likelihood/LSQ/Monte Carlo numerical outputs on unaffected model. Stop/join worker before graph removal. |
| Fox roots | Create root via each menu/load/CLI/CIF/Le Bail path; no root lifetime depends on caller's raw temporary; observing registrations do not root stack objects. Close root while extra native ref exists: UI/save exclude removed root, external calculations remain usable, last ref destroys once. |
| XML and project replacement | Save/open compressed and normal XML, close/reopen, load invalid data; externally retained removed roots and same-name recreation remain safe. Experimental Undo/Redo deferred. |
| wx widgets | Open floating parameter/atom/bond/scattering power/profile/plot windows; remove parent/child, allow event loop to drain; close GUI with confirmation on/off; recreate and reattach where allowed. No double destroy, queued callback use-after-free or dead widget backpointer. |
| Fourier maps / GL | Compute available maps from both single-crystal and powder data, switch/reload data, remove a data object or crystal while view open; remove stale maps, keep live maps usable, no stale pointer cast/deref. |
| Active work | Start optimisation and molecule MD test, close/remove or switch documents while work is running. Clean cancellation/join, no queued GUI updates after teardown, no worker keeping obsolete doc alive indefinitely. |
| Grid | Reload result, close grid client/server and cancel jobs while roots/views open. Verify root lifecycle, worker cleanup and numerical result retrieval. |
| Cross-language | Repeat retained child and standalone parameter scenarios with Python wrappers, C++ graph references and C++ temporary guards. Release in different orders, confirm exactly one native count/deletion and stable Python public signatures/identity where applicable. |

## 8. Proposed C++ migration guide entries

- Before/after owned heap allocation and graph insertion; raw borrowed `Get*()` return vs explicit owning handle, retaining across parent removal.
- Removal no longer accepts commands to forcibly delete shared objects; detachment and last-reference destruction are distinct.
- Access to parent context after detach; safe independent attributes/computations; parameter backing validity and explicit alias/clock handling.
- Controlled owning molecule containers/rigid group mutation and iterator invalidation rules; no writing raw vectors.
- Registry observers vs explicit root ownership and multi-object XML/CIF factory return adoption; correct handling of stack/embedded non-adoptable values.
- Updated proxy/list semantics and custom class initialization/copy/destructor requirements; handling borrowed external scalar data.
- GUI/thread restrictions: stop/join background work before model teardown; never rely on refcount alone to make mutable model access safe.
- Python public compatibility notes limited to intentional safety changes and documented detached behavior, not new user-managed reference counting.

**Open design decisions to settle during native interface review:** exact parent-token mechanism; parameter alias-storage representation; whether removed atom coordinate descriptor can remain live independently or must become safely invalid; concrete controlled rigid-group API and minimum-valid membership handling; stable identity policy for future Undo (deferred). The analysis recommends safe semantics but intentionally does not commit to incompatible implementation details before agreement with the shared core protocol.
