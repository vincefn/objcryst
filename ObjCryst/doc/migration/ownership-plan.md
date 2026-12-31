# ObjCryst #107 — Common C++/Python intrusive ownership migration

**Agreed scope and execution plan — 23 December 2026; execution policy updated 24 December 2026**

**Live tracking:** [implementation-status.md](implementation-status.md) records the actual ordered draft-PR stack, tested commit IDs, handoffs and known failures. Issue #107 is the public master tracking point. The original proposed phase order below has been adjusted to the dependency order discovered in the source audit.

Tracking issue: [vincefn/objcryst #107](https://github.com/vincefn/objcryst/issues/107).
Related prior fixes: [ObjCryst #106](https://github.com/vincefn/objcryst/pull/106), [pyobjcryst #133](https://github.com/diffpy/pyobjcryst/pull/133).
Repositories: [ObjCryst++ / Fox](https://github.com/vincefn/objcryst), [pyobjcryst](https://github.com/diffpy/pyobjcryst).

## 1. Decisions and success criteria

- C++ API and ABI changes are acceptable: every object participating in an owning edge must be heap-allocated.
- **There is one lifetime/reference-counting mechanism shared by C++ and Python.** A Python wrapper does not introduce an independent competing ownership count. In the native state a counter tracks C++ strong references; on association with a Python wrapper those references transfer into that wrapper's Python reference count. Subsequent C++ increments/decrements use the same Python count. C++-only builds have no Python or nanobind dependency.
- Use the BSD-licensed nanobind intrusive counter design, with appropriate attribution, a reusable lightweight counter, and ObjCryst::ref<T>. Validate interoperability before migrating ownership edges. See https://nanobind.readthedocs.io/en/latest/ownership_adv.html.
- Public C++ reference/pointer accessors remain where reasonable, but returned raw references are borrowed; hold a ref<T> across an ownership-changing operation.
- On removal or destruction of an owner, objects remain alive while referenced, and independently functional wherever meaningful. Clear non-owning parent pointers and invalidate only operations that genuinely require missing storage/context.
- Molecule children (MolAtom, MolBond, MolBondAngle, MolDihedralAngle, RigidGroup) receive lightweight intrusive refcounts; avoid back-edge cycles.
- Preserve AddSubRefObj and its optimization/clock/parameter semantics. Delete RegisterClient/DeRegisterClient and manual ownership flags after conversion.
- Retain Fox's effective top-level ownership via its registries initially. Review broader document architecture later. Registry ownership must be explicit, must not self-retain objects forever, and must not accidentally pin Python-created objects.
- pyobjcryst must remain as close to 100% compatible as practical. Existing API signatures, constructors, default values, properties, arrays, class hierarchy, exception behavior and scientific results are baseline contracts. Retain safe legacy Python shims where useful.
- Use separate, long-lived integration branches in both repositories, with smaller reviewable commits/PRs targeting them. No production merges without human review.
- No libobjcryst dependency or release step: pyobjcryst builds its vendored extern/objcryst revision directly. Update obsolete AGENTS.md within the Python integration branch.
- Final delivery includes a direct-C++ migration guide, a Python compatibility report, scientific regression results and GUI validation.

## 2. Ownership semantics

Ownership, attachment and dependency are distinct. A child may have several lifetime holders but only one structural parent. The strong-reference graph must remain acyclic. A retained detached object may be removed from its former owner without losing independent state.

### One shared count across C++ and Python

```mermaid
flowchart LR
  A["C++ ref<T> holders"] --> B["Intrusive counter: native state"]
  B -->|"associate wrapper; transfer live C++ refs"| C["Python object refcount"]
  D["Python references"] --> C
  A -->|"subsequent C++ incref/decref via GIL callbacks"| C
  B -->|"last native ref, if not wrapped"| E["Destroy object"]
  C -->|"last combined reference"| E
```

Counter is initially zero logically; construction of an owning ref acquires one reference. Copy/move construction of a scientific object starts a new counter, not a copy of the source association; assignment preserves destination identity. Pointer copy acquires a reference, move transfers it. Native last release deletes exactly once. Python-backed last release is managed by Python, never a separate native delete. A counter destructor assertion detects live native refs, but cannot independently prove the safety of every Python-backed raw delete. Debug guards, audit and tests are needed.

Use a thin native API opaque to Python, with callbacks registered by the extension. Type-correct wrapper association and virtual-base pointer adjustment deserve focused tests. Pin the nanobind version used for testing. Atomic refcounts do not make scientific data or registries automatically thread-safe. GIL acquisition on C++ ref operations requires auditing parallel code, lock order, reentrancy, interpreter shutdown, and Python-facing GIL release.

### Main object graph (illustrative, audit actual edges)

```mermaid
flowchart TD
  Opt["Optimizers"] --> PP["PowderPattern"]
  Opt --> SD["ScatteringData"]
  Opt --> C["Crystal"]
  PP --> R["Radiation"]
  PP --> PPD["PowderPatternDiffraction"]
  PP --> B["Background/component"]
  PPD --> Prof["ReflectionProfile"]
  PPD --> Text["Textures"]
  PPD --> C
  SD --> C
  SD --> R2["Radiation (single-crystal)"]
  C --> S["Scatterer / Atom / Molecule"]
  C --> SP["ScatteringPower"]
  S --> SP
  S -. "non-owning parent" .-> C
  PPD -. "non-owning parent" .-> PP
  B -. "non-owning parent" .-> PP
```

Solid edges own objects; dashed edges observe a parent and are cleared safely on detach. Embedded RefinableObj members become heap-backed refs. Do not store strong refs for transient pointers in hot numerical loops when a lifetime owner is already guaranteed.

### Molecular subgraph

```mermaid
flowchart TD
  M["Molecule"] --> MA["MolAtom A"]
  M --> MB["MolAtom B"]
  M --> MC["MolAtom C"]
  M --> Bond["MolBond"]
  M --> Angle["MolBondAngle / dihedral"]
  M --> RG["RigidGroup"]
  Bond --> MA
  Bond --> MB
  Angle --> MA
  Angle --> MB
  Angle --> MC
  RG --> MB
  RG --> MC
  MA --> SP["ScatteringPower"]
  MB --> SP
  MC --> SP
  MA -. "non-owning parent" .-> M
  Bond -. "non-owning parent" .-> M
```

An independently retained bond/restraint keeps required atoms alive. Parent-dependent geometry, caches, clocks and cross-molecule relationships must be audited. Removing an atom must consistently update molecule topology and invalidate/rebuild dependent caches before releasing ownership. Avoid making a surviving child retain its structural parent.

RefinablePar retains its own metadata and identity, but borrows numerical storage. Invalidation must happen before storage is destroyed/reallocated (not just at the end of the base destructor). Null or otherwise mark invalid value/clock pointers; operations on invalid storage throw. Safe metadata may remain readable, subject to the Python compatibility audit. Audit copied/borrowed parameters and optimizer lists.

## 3. Agent roles and dependencies

The following are logical roles, not eight agents running simultaneously. Use a sequential, bounded specialist checkpoint by default (GPT-6.2 Sol/medium); escalate reasoning only for hard debugging or architecture review. Avoid parallel complex agent tasks and shared-file conflicts. Rotate roles and isolate changes in worktrees/feature branches. Commit implementation before lengthy tests so a quota interruption cannot erase progress.

```mermaid
flowchart TD
  A0["A0 Architect / integrator"] --> A1["A1 counter and ref<T>"]
  A0 --> A2["A2 main C++ ownership"]
  A0 --> A3["A3 molecule and parameters"]
  A0 --> A4["A4 wxCryst / Fox"]
  A0 --> A5["A5 pyobjcryst"]
  A0 --> A6["A6 independent validation"]
  A1 --> A2
  A1 --> A3
  A1 --> A5
  A2 --> A4
  A3 --> A4
  A2 --> A5
  A3 --> A5
  A4 --> A6
  A5 --> A6
  A6 --> A7["A7 documentation / final review"]
```

| Role | Scope / deliverable |
| --- | --- |
| A0 | Common ownership matrix; specification, branch/commit integration, reviews, dependency resolution |
| A1 | Counter, smart pointer, copy/move semantics, polymorphic deletion, nanobind proof-of-concept |
| A2 | Crystal, Atom, PowderPattern, ScatteringData, profiles, textures, optimizers and remaining core ownership |
| A3 | Molecule children, parameter detachment, associated restraints, stretch modes, caches |
| A4 | wxCryst, Fox, registries, GUI event lifetime, headless and interactive testing |
| A5 | nanobind holder integration, virtual-base wrapper identity, Python API compatibility and GC |
| A6 | Independently reproduce regressions, test destruction permutations, sanitizers, scientific comparisons, performance |
| A7 | C++ migration guide, API/ABI and compatibility report, release notes and final review |

A6 must be independent of core implementation where possible. Agents report exact changes, unresolved risks and test evidence. Do not have multiple agents edit shared headers/IO files simultaneously without a coordinated handoff.

## 4. Branch strategy

Recommended integration branch in each repo: `refactor/intrusive-ownership`.

```mermaid
gitGraph
  commit id: "production baseline"
  branch refactor/intrusive-ownership
  checkout refactor/intrusive-ownership
  branch ownership/01-counter
  checkout ownership/01-counter
  commit id: "foundation and tests"
  checkout refactor/intrusive-ownership
  merge ownership/01-counter
  branch ownership/02-core
  checkout ownership/02-core
  commit id: "core edges and tests"
  checkout refactor/intrusive-ownership
  merge ownership/02-core
  branch ownership/03-molecule
  checkout ownership/03-molecule
  commit id: "children and parameters"
  checkout refactor/intrusive-ownership
  merge ownership/03-molecule
  commit id: "cross-repo and GUI validation"
  checkout main
  commit id: "unrelated production work"
```

This diagram illustrates one repository (ObjCryst uses master, Python uses main). The pyobjcryst integration branch pins exact ObjCryst integration commits via the existing submodule. Keep production branches unchanged. Use a stacked series of draft feature PRs, each targeting its immediate predecessor (first targets integration), with focused commit messages. Review and integrate in dependency order; the actual current stack is in [implementation-status.md](implementation-status.md). No automatic production merge. Temporary bridge mechanisms only where needed for testing; remove for final design. Do not create two competing ownership mechanisms during transitional phases.

## 5. Execution phases

| Phase | Key work | Gate |
| --- | --- | --- |
| 0 Audit | Parallel inventories, exact baseline refs, API/ownership matrix, stack audit, build tools and baseline tests | Architecture and baseline |
| 1 Foundation | Shared counter and ref<T>; minimal C++/nanobind proof-of-concept, virtual-inheritance and GIL tests | Counter verified |
| 2 Core | Convert embedded members, PowderPattern, ScatteringData, Crystal, copying/import, optimizers | Core unit/integration + ASan |
| 3 Special cases | Molecule children and RefinablePar, clocks and aliases | Lifetime and detachment tests |
| 4 Legacy cleanup | Removed APIs/flags/client registry, named ownership hierarchy and wx Fourier lookup | Clean ownership graph |
| 5 Integration | wx/Fox ownership, pyobjcryst bindings, remove redundant hooks and keep_alive only when proven superseded | Full application builds/tests |
| 6 Validation/release candidate | Intensive memory/science/GUI/API tests, migration guide, final review | Human review before production merge |

```mermaid
flowchart LR
 A["Audit + baseline"] --> B["Counter + minimal binding prototype"]
 B --> C["Embedded objects / core"]
 B --> D["Molecules / parameters"]
 C --> E["Legacy API cleanup"]
 D --> E
 A --> F["GUI ownership audit + test preparation"]
 A --> G["Python API audit + test preparation"]
 E --> H["wx/Fox migration"]
 F --> H
 E --> I["Python migration"]
 G --> I
 H --> J["Independent validation"]
 I --> J
 J --> K["Migration guide + release candidate"]
```

Every core change must pass make -C test all including ASan, ideally at each review checkpoint. Retain existing clock/optimization behavior. Baseline known failures and leaks before asserting regressions. Use clean separate build directories/configurations to avoid mismatched instrumentation.

### Core feature PR sequence (adjust once source audit is complete)

1. Counter/ref<T> plus isolated tests; copy semantics and native-to-Python migration prototype.
2. Heap-back embedded RefinableObj members (Radiation; texture classes; optimizer compiled parameter lists), including all copy constructors.
3. PowderPattern components, profiles, textures; parent pointer detach.
4. ScatteringData strong Crystal refs and crystal replacement.
5. Crystal ownership of scatterers and scattering powers; Atom/MolAtom/ZAtom dependencies; ConnectAtoms and MergeEqualScatteringPowers.
6. XML/CIF loading, copying, replacement, ZScatterer/PDF/other discovered edges, normal project/configuration restoration and exception safety (some of these changes must accompany each affected feature rather than wait).
7. Optimizer references and compiled parameter lists.
8. Molecule children, geometry/restraints/rigid groups; lightweight counters; RefinablePar lifetime/invalidation.
9. Remove RegisterClient, flags and del arguments; explicit non-owning hierarchy owner; wx Fourier-map lookup scans relevant registries; replace misleading deletion APIs.
10. wx/Fox ownership and event safety; Python migration; retire ReleaseObj hooks after downstream validation.

### Audit scope

- Owning vs observing registries, all constructor and destructor registration/deregistration paths.
- AddSubRefObj and RemoveSubRefObj, clock children, cached pointers and optimizer alias lists.
- Stack allocations, constructor failure, exception safety, copy/assignment/CreateCopy, polymorphic deletion.
- All public accessors, factories, XML reload, CIF imports and Fox grid result loading. Experimental Undo.cpp is a lifetime-safety audit only; implementing Undo/Redo is out of scope.
- ZScatterer/ZAtom/polyhedra, PDF, profile UnitCell dependencies, texture phases, stretch modes, indexing and other classes outside the first list in #107.
- Python holder registration, wrapper cache and identity, virtual inheritance, embedded return values, ndarray/borrowed buffers, iterators and callbacks.
- Explicit ownership changes in Remove/Replace APIs must unlink clocks, subobjects, attachment and registry entries before refs can vanish.

## 6. Fox and wxCryst

Preserve current top-level object ownership initially. Prefer explicitly acquiring/releasing refs for Fox's top-level objects while keeping observer behavior for global lookup in ordinary library/Python use; a registry can hold explicit owning refs under an application-level policy if safe. Do not blindly let constructor self-registration create an owning reference that only the destructor removes. Do not redesign Fox document/UI architecture as a prerequisite. Separate wxWidgets window lifetime from scientific-model lifetime; GUI destruction must neither manually delete still-referenced objects nor leave queued callbacks with dangling data.

Acceptance checklist:
- [ ] Create/remove Crystal, Atom, Molecule, PowderPattern, diffraction data/components.
- [ ] Replace profiles, remove Crystal while a diffraction object still depends on it.
- [ ] XML load into existing session, repeated open/close/reload.
- [ ] Least squares and global optimization.
- [ ] Normal configuration load/replace, Fourier map lookup/rendering.
- Experimental Undo/Redo is disabled in normal Fox builds (`__FOX_UNDO__`); implementing or enabling it is deferred. Do not make it an acceptance gate for #107. Make only changes necessary to keep dormant code compatible/safe after ownership API changes.
- [ ] Fox grid results and no-GUI CLI workflows.
- [ ] Close with multiple interdependent objects, queued wx events and windows.
- [ ] Automated/headless tests where feasible; manual GUI tests when required. Report untested platforms/scenarios explicitly.

## 7. pyobjcryst compatibility and implementation

Use the same intrusive count, not merely a parallel count held in binding code. Use type-correct nb::intrusive_ptr<T> association, registered callbacks into the core counter facility, and test the transition of existing native refs. Check every virtual-base/disconnected binding hierarchy; do not assume casting void* to an arbitrary base yields the correct pointer. Ensure wrapper reuse via registry getters/other polymorphic paths, and no double destruction for in-place nanobind construction.

Audit nb::keep_alive, rv_policy::reference_internal, rv_policy::take_ownership, inst_set_state, ReleaseObj hooks, custom wrappers and Python-side retention. Remove only those superseded by shared native ownership; protect remaining borrowed non-intrusive objects and buffers. Treat legacy Python del/ownership-control arguments as compatibility shims where safe, otherwise document exact behavioral changes or raise defined exceptions.

Compare pre/post API inventories and tests: exported names, class inheritance, constructors, methods, properties, defaults, return types/identity, numerical arrays, exceptions. Preserve behavior whenever compatible with sound ownership. Python references to removed subobjects survive and remain functional as far as independent state permits. Add tests for weakrefs/GC and object destruction after final combined ref, both directions of ownership transfer, replace/reload, parent destruction, aliases, virtual bases, subclassing and Python-defined methods, threading/GIL. Confirm no wrapper cycle warnings or unexplained leaks. Use the actual vendored C++ build and pin tested commits/versions.

## 8. Test matrix / release gates

| Area | Acceptance |
| --- | --- |
| Counter | Native inc/dec, last release, null/copy/move/reset, self-assignment, polymorphic/virtual-base deletion; fresh count for object copies |
| Shared C++/Python | Existing C++ holders transferred to Python count; Python-created objects retained by C++; only last combined reference destroys; ref operations across threads |
| Crystal/scattering | Destruction order, detach/reuse, scattering power replacement/merge, ConnectAtoms, XML reload, CIF imports |
| Powder | Component removal, profile replacement, textures, radiation |
| Molecule | Removed atom retained by bond/group, retained child after molecule destruction, caches/topology, reattachment |
| Parameters/optimizers | Reset or reallocated storage rejected safely; no stale borrowed clocks, aliased compiled parameters; optimizer keeps refined object alive |
| Registry | No owning self-registration cycles; observers remove destroyed objects; safe registry iteration when destruction deregisters |
| GUI | Full Fox build, scenarios in §6; no stale events or model/window double deletes |
| Python | Existing pytest suite and new lifetime regressions; no unintentional API differences; no cycles or stale wrapper aliases |
| Memory | ASan/UBSan, LeakSanitizer where supported, targeted TSan counter tests; track existing baseline non-ownership noise |
| Scientific | Structure factors, powder intensities, likelihoods, clock invalidation, optimization and regression results unchanged within appropriate numerical tolerances |
| Performance | Compare representative computation speed and memory; avoid atomic/GIL ops in numerical inner loops |
| Serialization | XML/CIF compatibility and round-trip tests |
| Release | ABI rebuild requirement, migration guide, compatibility report, dependency revisions, human review |

Gates: (0) agreed architecture and baseline; (1) shared counter prototype passes; (2) core ownership graph validated; (3) Fox/pyobjcryst integration builds; (4) intensive regression/GC/sanitizer/GUI performance tests; (5) documentation and human-approved release candidate.

## 9. C++ migration guide outline

Prepare a guide in the ObjCryst repository, e.g. ObjCryst/doc/migration/intrusive-ownership.md. Maintain as each PR lands:
- Heap allocation requirement for objects in owning relationships; independent stack objects may remain allowed if not owned.
- ref<T>, make_ref<T> (illustrative), ownership acquisition and borrowed accessors.
- Add/Remove/Replace semantics and reattachment restrictions.
- No direct delete for referenced objects; removal drops only the relevant strong reference.
- Replacement of ownership flags and RegisterClient; unchanged AddSubRefObj behavior.
- Registry types and policy; Fox application lifetimes.
- Custom subclasses: virtual destructor, refcount/copy semantics, no embedded intrusive objects exposed to Python.
- Detached parameter and child behavior; exception contracts.
- Thread safety limitations; ABI-breaking changes and rebuilding external software.

Illustrative use (final signatures to be validated):
```cpp
auto crystal = make_ref<Crystal>();
auto atom = make_ref<Atom>(/* ... */);
crystal->AddScatterer(atom.get());
crystal->RemoveScatterer(atom.get());
// Atom remains alive due to local ref; its former Crystal pointer is cleared.
```

## 10. Risks and autonomous execution policy

High risks: hidden ownership edges and cycles, stack ownership, embedded/by-value intrusive objects, borrowed parameter storage invalidated too late, virtual inheritance and wrapper address adjustment, GIL/lock deadlock and Python finalization, GUI lifetime/reentrancy and global registry ownership. Mitigate with early proof-of-concept and independent tests. Stop and seek clarification only for consequential semantics not covered by the decisions, unresolvable blockers, or a proposed scope/behavior change. Proceed autonomously with unambiguous work; never merge production branches autonomously.

This is the agreed implementation plan and a living design outline, not a claim that code has already been migrated or that all tests pass. The data gathered by the audit may refine the proposed interfaces and PR boundaries. Mermaid diagrams render in GitHub and compatible Markdown viewers; plain-text readers retain their diagram source.
