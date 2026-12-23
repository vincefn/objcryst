# ObjCryst #107 — molecule, parameters, wxCryst and Fox ownership audit

**Status:** read-only source audit and implementation/test recommendations, not an implementation or an executed GUI test report. Anchors refer to ObjCryst commit `1cd83fe6b89ef3a26dadc93c156fd064f1798a48` and pyobjcryst commit `5176c837db510765ff1f45a37f9137ae7a0dc5e8`; line numbers will shift on the integration branch. Unless prefixed by `pyobjcryst/`, paths below are relative to the ObjCryst repository root. Consult the main #107 plan for the canonical intrusive handle interface; `ref<T>` in this document is schematic, not a proposed competing type.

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
- `pyobjcryst/tests/test_powderpattern.py` includes parameter/backing-storage edge cases in the latter part of the file. Existing tests may specify legacy warning/exception details for invalidated parameter values. Keep Python exception classes/messages as close as possible; an intentional change must be justified and documented rather than hiding a stale-access error.
- `TestMolAtom.setUp` (`test_molecule.py:463ff`) creates local crystal then stores child objects; old keep-alive links may have kept parent hierarchy alive. Check whether each existing use genuinely requires a parent. Do not add a cycle to preserve unrelated methods; make detached calculations work from owned dependencies, and document the narrow parent-context limitation.

