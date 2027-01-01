# #107 implementation checkpoint — 24 December 2026

This document complements [ownership-plan.md](ownership-plan.md) and the two source audits. The plan is unchanged: one intrusive lifetime count shared by native C++ and nanobind, retained detached objects, explicit heap allocation for owned objects, no production-branch merges during development.

## Cost-conscious execution

One substantial implementation checkpoint at a time. Commit before prolonged tests, reuse worktrees and compatible third-party archives, run focused tests while implementing, then the full ordinary and sanitized suites on the exact commit to publish. Record failures. No repeated broad audit unless a new dependency requires it.

Suggested effort, for any agent family:

| Effort | Tasks |
| --- | --- |
| Highest available | Fox project lifecycle design and teardown order, strong ScatteringData -> Crystal edge, optimizer and compiled parameter list ownership, removal of the client registry, subtle lifetime bugs, final review |
| High | Fox and wx callsite changes once the lifecycle API exists, pyobjcryst bindings for each class, independent validation |
| Medium | Extra regression tests, builds and test runs, API inventory comparison, migration guide, scientific and performance comparisons, documentation |

## Published stack

| Phase | Branch | PR | Status |
| --- | --- | --- | --- |
| Counter and native/nanobind proof | ownership/01-counter | #121 | Merged (`17ed944`). Working foundation; deterministic concurrency and wrapper handoff tests. 36 unit tests abort on macOS and Windows until #124. |
| Heap-allocated embedded objects | ownership/02-embedded | #124 | Merged (`7675885`). 86 unit, 6 integration, 1 regression pass, ordinary and strict ASan/UBSan |
| Crystal, Atom, ZScatterer | ownership/03-crystal | #126 | Merged. `2f23634`, with `OwningObjRegistry` and `weak_ref`. 89 unit, 6 integration, 1 regression pass, and all CI jobs. Combined tests included in later checkpoints. |
| Molecule children and restraints | ownership/04-molecule | #127 | Merged (`8d4d7c0`), `624fb78`. 94 unit, 6 integration, 1 regression pass, ordinary and ASan/UBSan. |
| Parameter descriptors and shared value validity | ownership/05-parameters | #128 | Merged (`31e1018`), `c432eaa`. 100 unit, 6 integration, 1 regression pass, ordinary and ASan/UBSan. |
| Fox molecule API | ownership/06-wx-molecule | #129 | Merged (`5ca947f`), `674618a`. 100 unit, 6 integration, 1 regression pass; its dialogs are tested in Fox.app with #150. |
| Stable powder parameter slots | ownership/07-powder-scale-storage | #130 | Merged (`67f83d8`). `83f75d0`, simplified and documented before review: the scale factor is a member of each component. The integrated pattern and backgrounds compare their own clock. 102 unit, 6 integration, 1 regression pass, ordinary, ASan/UBSan and `debug=1`. |
| PowderPattern component ownership | ownership/08-powder-components | #131 | Merged (`2feb711`). `e2e94ed`, simplified and documented before review: the parent is a `weak_ref`, a removed component still knows its pattern. 106 unit, 6 integration, 1 regression pass, ordinary, ASan/UBSan and `debug=1`. Before, at `63da70e`: 100 unit, 6 integration, CLI regression, Fox-nogui build passed ordinary and strict ASan/UBSan. All four non-GUI CI jobs and both Fox CI builds passed (51550434585, 51550434462). |
| Profile and Le Bail ownership | ownership/09-powder-profiles | #132 | Merged (`ffad066`). `d5b6510`, simplified and documented before review: `weak_ref` for the unit cell, a profile can be shared. 109 unit, 6 integration, 1 regression pass, ordinary, ASan/UBSan and `debug=1`. Before, at `c78d59c`: 103 unit, 6 integration, CLI regression and Fox-nogui build passed on fresh ordinary and strict ASan/UBSan. All four non-GUI CI jobs and both Fox CI builds passed (51552423331, 51552423423). |
| Owning XML result and scoped lookup | ownership/10-owned-xml | #133 | Merged (`2177245`). `393f2dd`, simplified and documented before review: no stream slot nor thread flag, `ObjCrystException` for all errors, unknown tags ignored and the last of several objects with the same name used, as in master. 112 unit, 6 integration, 1 regression pass, ordinary, ASan/UBSan and `debug=1`. Before, at `df85c6d`: 105 unit, 6 integration, CLI regression, Fox-nogui build and 3 real fixture probes passed ordinary and strict ASan/UBSan. Both Fox and all four non-GUI CI jobs passed (51555208603, 51555208546). |
| Staged XML registry isolation | ownership/11-xml-staging | #134 | `86eeb46`, simplified and documented before review: a constructor parameter `regist` instead of the private staged constructors. 113 unit, 6 integration, 1 regression pass, ordinary, ASan/UBSan and `debug=1`. Before, at `d331251`: 106 unit, 6 integration, CLI regression, Fox-nogui and 3 fixture probes passed clean ordinary and strict ASan/UBSan. Both Fox and all four non-GUI CI jobs passed (51557067146, 51557067176). |
| Approved external XML dependencies | ownership/12-xml-external | #135 | `c36269e`, with the review of the lower PRs (113 unit tests passed at `6e1aa5f`). Before, at `b314e6f`: 109 unit, 6 integration, CLI regression, Fox-nogui and 3 real fixture probes pass ordinary and strict ASan/UBSan. Both Fox and all four non-GUI CI jobs passed (51600085602, 51600085688). |
| Merge of master `8f972e3` | ownership/13-sync-master | #136 | `3a9ac59`; 120 unit, 6 integration, CLI regression and Fox-nogui pass ordinary and ASan/UBSan. Both Fox and all four non-GUI CI jobs passed. |
| Owning Crystal CIF import | ownership/14-cif-crystal | #137 | `c9e6366`, with the review of the lower PRs (127 unit tests passed at `0e940ef`). Before, at `66272ff`: 123 unit, 6 integration, CLI regression and Fox-nogui pass ordinary and ASan/UBSan, 0 leaks. Both Fox and all four non-GUI CI jobs passed. |
| Owning powder and single crystal CIF imports | ownership/15-cif-data | #138 | `87cedeb`, with the review of the lower PRs. Before, at `1001d0a`: 125 unit, 6 integration, CLI regression and Fox-nogui pass ordinary and ASan/UBSan, 0 leaks. Both Fox and all four non-GUI CI jobs passed. |
| Project owner and command-line Fox | ownership/16-fox-project | #139 | `c379a49`, with the review of the lower PRs. Before, at `7cb0618`: 133 unit, 10 integration, CLI regression and Fox-nogui pass ordinary and ASan/UBSan, 0 leaks. The first CI run passed except `windows-x64`: the round trip test used `diff`, missing there. Fixed in `8f502bf`; all Fox and non-GUI CI jobs passed. |
| Project owner for the Fox GUI | ownership/16b-fox-gui | #140 | `ba58461`, with the review of the lower PRs. Before, at `911c2bf`: 134 unit, 10 integration, CLI regression pass ordinary and ASan/UBSan; the real Fox.app driven by scripts, ordinary and ASan. All Fox and non-GUI CI jobs passed. |
| Diffraction data keep their Crystal | ownership/17-scattering-crystal | #141 | `df8aa49`, with the review of the lower PRs. Before, at `fc739d1`: 138 unit, 10 integration, CLI regression pass ordinary and ASan/UBSan, 0 leaks in the new tests; Fox.app driven by scripts, ordinary and ASan. All Fox and non-GUI CI jobs passed. |
| Optimizers and least squares keep the refined objects | ownership/18-optimizers | #142 | `ee4b488`, with the review of the lower PRs. Tested at `fd13b35`: 143 unit, 10 integration, CLI regression pass ordinary and ASan/UBSan, 0 leaks in the new tests; Fox.app driven by scripts, ordinary and ASan. All Fox and non-GUI CI jobs passed. |
| Old release hooks removed, last raw pointers | ownership/19-legacy-hooks | #143 | `ba6e7e2`, with the review of the lower PRs (149 unit tests passed at `93f0654`). Before, at `c505140`: 144 unit, 10 integration, CLI regression pass ordinary and ASan/UBSan, 0 leaks in the new tests; Fox.app driven by scripts, ordinary and ASan. All Fox and non-GUI CI jobs passed. |
| pyobjcryst bindings on the shared counter | intrusive/02-shared-counter, in the vincefn/pyobjcryst fork | [vincefn/pyobjcryst#4](https://github.com/vincefn/pyobjcryst/pull/4) | `36fd3ad`; before, `c31084c` with ObjCryst `c505140`: 249 tests pass ordinary and ASan/UBSan on macOS, and ordinary on Linux with Python 3.15 (GitHub). Its CI job fails afterwards, as the fork has no Codecov token. 0 leaks. Base `refactor/intrusive-ownership` of the fork. |
| C++ migration guide | ownership/20-migration-guide | #144 | `8ea272f`; documentation, and two comments in `IO.h`. All Fox and non-GUI CI jobs passed. |
| Python compatibility report | intrusive/03-compatibility, in the vincefn/pyobjcryst fork | [vincefn/pyobjcryst#5](https://github.com/vincefn/pyobjcryst/pull/5) | `38a069f`; documentation. GitHub CI pending at publication. |
| Parts keep their parent in Python (prototype, not adopted) | intrusive/04-keep-parents, in the vincefn/pyobjcryst fork | [vincefn/pyobjcryst#6](https://github.com/vincefn/pyobjcryst/pull/6) | `9c4b67d`; 252 tests pass ordinary and ASan/UBSan on macOS, 0 leaks. |
| Loading functions return all objects | intrusive/05-loaded-objects, in the vincefn/pyobjcryst fork | [vincefn/pyobjcryst#7](https://github.com/vincefn/pyobjcryst/pull/7) | `1d15be3`; 259 tests pass ordinary and ASan/UBSan on macOS. |
| Flag of the random moves initialised | ownership/21-random-move-flag | #145 | `d015953`; 145 unit, 10 integration, CLI regression pass ordinary and ASan/UBSan. |
| Molecule random moves set up once | ownership/22-molecule-random-moves | #146 | `07a4ac9`, now included in #127: nothing is left in this PR, to be closed once #127 is merged. Before: 146 unit, 10 integration, CLI regression pass ordinary and ASan/UBSan. |
| Fast access to parameter values | ownership/23-parameter-access-speed | #147 | `9728b68`, with the review of #127 and #128: 151 unit tests pass. Before, at `9b87801`: 147 unit, 10 integration, CLI regression pass ordinary and ASan/UBSan; 259 pyobjcryst tests pass. |
| Access to the references of the optimizers | ownership/24-refined-obj-owner | #149 | `c91fc97`; 147 unit, 10 integration, CLI regression pass ordinary and ASan/UBSan. |
| Optimizers visible to the garbage collector | intrusive/06-optimizer-cycles, in the vincefn/pyobjcryst fork | [vincefn/pyobjcryst#8](https://github.com/vincefn/pyobjcryst/pull/8) | `c229255`, with ObjCryst `0315684` (#150); 271 tests pass ordinary and ASan/UBSan. |
| Merge of master `1ad697b` | ownership/25-sync-master | #150 | `fbde1d1`, with the review of the lower PRs; 154 unit, 10 integration, CLI regression and 287 pyobjcryst tests pass ordinary, ASan/UBSan and with debugging; same results and speed for Fox-nogui; scripted tests of Fox.app pass, ordinary and ASan. |
| Merge of pyobjcryst `main` `d7def92` | intrusive/07-sync-main, in the vincefn/pyobjcryst fork | [vincefn/pyobjcryst#9](https://github.com/vincefn/pyobjcryst/pull/9) | `822bc4f`, with ObjCryst `fbde1d1` (#150), the registry fix of diffpy/pyobjcryst#140 and diffpy/pyobjcryst#142; 287 tests pass ordinary and ASan/UBSan. |

From master, included in the stack by #150: #148 fixes the crash of `DiffractionDataSingleCrystal::FitScaleFactorForRw()`, `FitScaleFactorForR()`, `GetRw()` and `GetR()` before the intensities are calculated.

Issue #107 is the master public tracker, and this file is the durable detailed implementation log. All PRs are drafts, stacked so that each can be reviewed independently; the rows above are in dependency/merge order. Their destination is this integration branch, not master. Master was merged at `8f972e3` in #136; merge later master changes the same way, as their own checkpoint. From #136 on, commits are pushed with git, so local and remote IDs are the same.

## Local worktree recovery (previous executor, up to #135)

The persistent workspace uses a shared Git repository with separate worktrees. Local commit IDs below are checkpoints, not all available remotely. The remotely uploaded commit IDs differ from the locally authored IDs because the GitHub connector creates commits.

- `objcryst-aggregate`, branch `issue107-aggregate`: validated native stack at `7c5f7fb`, including the ConnectAtoms fix: motion-cache invalidation no longer clears connectivity while adding angles. Both ordinary and strict suites pass (91 + 6 + 1).
- `objcryst-parameter-merged`, branch `issue107-parameter-merged`: validated parameter checkpoint `f5e1740` (original WIP `15bfa23` preserved in `objcryst-parameters`). Fixed Molecule parameter removal and saved-set ID retention, added focused tests. Both ordinary and strict suites pass (94 + 6 + 1). Early derived-storage teardown checkpoint completed in `objcryst-parameter-teardown`, branch `issue107-parameter-teardown`, at `961607a`. Ordinary and strict suites pass (96 + 6 + 1); a regression fails at the preceding checkpoint and passes with the fix.
- `objcryst-wx-compat`, branch `issue107-wx-compat`: local `ed181cf` fixed const/mutable selection and temporary dihedral copies, with topology snapshots and checked parent. Native API C++14 syntax smoke passed. Fox CI run 51429161812 and non-GUI CI 51429161815 both passed all jobs; real GUI tests not run.
- `objcryst-powder-slots`, branch `issue107-powder-slots`: completed at `36babba`, stable per-component scale storage and background parameter invalidation, XML reload fixed. Native no-argument GetScaleFactor now returns a snapshot. All local gates pass (97 unit + 6 integration + 1 CLI regression + Fox-nogui build), both configurations; logs `powder-slots-native-final.log` and `powder-slots-sanitized-final.log` in workspace. The executor restarted mid-test but Git commits preserved the work.
- `objcryst-powder-components`, branch `issue107-powder-components`: validated `aa63115`, based on `36babba` (commits `20b7a3a`, `e1e5e17`, `aa63115`); strong component lifetime, checked parent tokens, registry ownership guard, detachment, independent built-in component clone, locally pinned XML definitions, wx callsites. 100 unit, 6 integration, CLI regression and Fox-nogui build pass ordinary and strict; a fresh verification agent resumed after the credit interruption. `objcryst-powder-components-asan` is the separate sanitizer worktree; exact commands and results in `powder-components-sanitized.log`; native logs `powder-components-native-{build,test,rest}.log`. Independent diffraction copies reset Le Bail extraction results and temporarily borrow the same Crystal; unsupported custom component copies throw. Python helpers using unique_ptr around Add/Remove must use intrusive refs instead. Leave profile/Le Bail and ScatteringData->Crystal to separate slices.
- `objcryst/objcryst-powder-profiles`, branch `issue107-powder-profiles`: validated `8205baaa624b42cc9669fb02686f647aa1533cc2`, profile and internal Le Bail strong refs, safe replacement/destruction, checked borrowed UnitCell context until explicit Fox root adoption. DE-PV preserves explicit cell on installation, rebinds on SetCrystal, rejects simultaneous attachment to two phases; stale Le Bail data is dropped on Crystal change. 103 unit + 6 integration + CLI regression + Fox-nogui build pass ordinary and strict. Logs `powder-profiles-native-clean.log` and `powder-profiles-sanitized-final.log` (initial ordinary failure traced to mixed SSE flags, fresh worktree green). Binding handoff [powder-profile-ownership.md](https://github.com/vincefn/objcryst/blob/ownership/09-powder-profiles/ObjCryst/doc/migration/powder-profile-ownership.md).
- `objcryst-fox-root-design`, branch `issue107-fox-root-design`, from `8205baa`: high-reasoning design review completed as local `fe756b0`; published [fox-root-ownership-design.md](fox-root-ownership-design.md) on integration branch, commit `0db7d49`. No source code changes. Staged order: owning XML/CIF results and constructor/registry safety, Fox project lifecycle including grid/GUI/CLI (experimental Undo deferred), then strong Crystal edge. Keep checked UnitCell borrow (stack cell API) until a deliberately designed owning overload.
- `objcryst-owned-xml`, branch `issue107-owned-xml`, from `8205baa`: validated owned XML result API at `90d6c77` (published `df85c6d`). Introduced explicit XMLCrystFileLoadOwnedObjects stream/path, move-only result, reverse model destruction and optimizer-before-model release; per-document earlier-root lookup, EOF failure unwind and no auto-save of partial roots. 105 unit + 6 integration + CLI regression + Fox-nogui and three actual fixture probes pass ordinary and strict. Logs `owned-xml-native.log`, `owned-xml-strict.log`, `owned-xml-fixtures.log`, `owned-xml-fixtures-strict.log`. Outer envelope and EOF checked, no schema/full inner-tag validation; legacy loader still used by Fox/Python. Staging isolation and constructor hardening completed in #134; approved external dependencies, CIF and Fox adoption remain.
- `objcryst-xml-staging`, branch `issue107-xml-staging`, from `90d6c77`: validated `af3d802fa37b7b87544a4499c611f1d0c7fada12` (published `d331251`), explicit staged root construction avoids typed/top registry membership and clock changes; normal registration after initialization, paired/index rollback. 106 unit, 6 integration, CLI regression, Fox-nogui and 3 real fixtures pass clean ordinary and strict; logs `xml-staging-{native,strict}.log`, `xml-staging-fixtures-{native,strict}.log`. Executor LSan failure preserved separately. Existing legacy constructors/void loader semantics retained; approved external fallback/CIF/Fox adoption and strong Crystal edges still later.
- `objcryst-xml-external`, branch `issue107-xml-external`, from `af3d802`: validated clean `f1f52db247e3c4f517617f679c6381206622ef2c`, published on `ownership/12-xml-external` as `b314e6f9e617415205073879078f2f69750b9c13` (#135). Recovered prior quota-interrupted diff, committed before testing (`5a7b7d4`), amended test namespace qualification, and reran exact HEAD. Added explicit vector of approved intrusive refs to stream/path owning XML APIs; earlier document roots take precedence, exact class/name matching with identity deduplication, ambiguous distinct and missing references throw; no arbitrary global fallback. Result pins all approved roots separately from new roots and releases optimizers, new models, then approvals (reverse dependency order). Caller must keep the result and any omitted dependencies alive until model edges become strong; legacy void loader unchanged. 109 unit, six integration, CLI regression, Fox-nogui and three actual fixture probes (pbso4-joint, ktartrate, Cimetidine, including approved Crystal reuse/cleanup) pass in both builds. Exact logs: `xml-external-f1f52db-{native,strict}.log`, `xml-external-f1f52db-fixtures-{native,strict}.log`. Separate ordinary/strict worktrees, `sse=0`, unique TMPDIR plus GNU make `--jobserver-style=pipe` to avoid FIFO collision; strict instrumented ObjCryst/Fox/tests with cached cctbx/Newmat and LSan disabled. No CIF/Fox adoption or strong Crystal edges yet.
- `pyobjcryst`, branch `refactor/intrusive-ownership`: `8803fa0` first production intrusive Radiation/texture binding slice; `30b7a78` updated AGENTS.md; WIP `7dc2f5d` Crystal/Atom/SP bindings, pinned to local core `cdc7627`. The first slice passed 224 tests plus two subtests; interim Crystal slice passed 227/228, with the old Atom copy source-retention test asserting obsolete keep-alive behavior. nanobind instance leak report fell from 56 to 6 (not a proof of leak-free behavior). Remote branch creation in diffpy/pyobjcryst failed with HTTP 403. The existing writable `vincefn/pyobjcryst` fork now has an isolated `refactor/intrusive-ownership` branch, commit `3fc0939`, publishing the tested first binding slice (source identical to local 30b7a78, except gitlink points to public C++ commit e2bf48b). Crystal WIP remains local until synchronized. Upstream is unchanged.

## Gates still to complete

1. Molecule and ZScatterer native integration validated; GUI and Python paths remain.
2. Early invalidation added at the audited Crystal/Atom/Scatterer, UnitCell, Radiation/ScatteringData, and ScatteringPower levels, with regression coverage. PowderPattern scale slots are now stable and detached descriptors invalidate correctly; background reload fixed. Continue derived-storage audit as new ownership edges land.
3. PowderPattern profile and Le Bail ownership complete; checked UnitCell remains borrowed until explicit root adoption. Owning XML with approved external dependencies and owning CIF factories complete. [Explicit Fox root adoption](fox-root-ownership-design.md) is done for the command-line version (#139) and the GUI (#140). ScatteringData->Crystal edge done (#141). Optimizers, LSQ and recursive caches done (#142). Legacy release/deletion hooks removed (#143).
4. Production nanobind migration done, with leak, identity and lifetime tests (vincefn/pyobjcryst#4). Tested on macOS arm64 (Python 3.12) and Linux x86-64 (Python 3.15).
5. Cross-platform non-GUI CI passed through #143. Fox CI initially failed at molecule-editor const/copy callsites (workflow 51427527241), fixed by #129; #129–#143 pass all Fox/non-GUI CI jobs. Fox/wxCryst build and interactive event/thread/queued destruction testing, not just Fox-nogui; scientific regression and performance checks across the full integrated branch.
6. C++ migration guide (#144) and Python compatibility report (vincefn/pyobjcryst#5) written. Final review remains.

Strict ASan/UBSan checks here use `ASAN_OPTIONS=detect_leaks=0` (LSan unsupported in this sandbox); LeakSanitizer was run on Linux, [see below](#leaksanitizer-on-linux). Clean all affected Fox objects when switching build flags; mixed SSE/sanitized builds caused a false failure. Keep top-level make targets sequential because Fox-nogui must finish before the CLI regression.

## Scope clarification — Fox Undo

Vincent clarified that Fox has no supported Undo/Redo feature; the experimental code in `Undo.{h,cpp}` and the `__FOX_UNDO__`-guarded menu/capture hooks are not an active feature. Do not implement, enable, or certify Undo/Redo in #107. Preserve compilation and adapt any dormant direct deletion/ownership calls if required by the API migration; retain the earlier history design as optional future work. Normal project load/replace, clear, close, grid and GUI teardown remain required.

## Checkpoints 13 to 15 — master sync and owning CIF imports

**13 (#136).** The stack forked before #119 and #125, which rewrote parts of `CreateCrystalFromCIF()` and of the XML readers, so master was merged first. Only the `DiffractionDataSingleCrystal` constructors conflicted.

**14 (#137) and 15 (#138).** `CreateOwnedCrystalsFromCIF()`, `CreateOwnedPowderPatternsFromCIF()` and `CreateOwnedSingleCrystalDataFromCIF()` in `CIF.h` return a `LoadedObjects`. Decisions:

- The new roots are not in the global registries, like those of the XML loader. They are listed in block order, and released if an exception is thrown.
- No data gives an empty result, not an exception, so that the three imports of one CIF can be chained. The raw factories keep their behaviour, including the exception of `CreateCrystalFromCIF()`. The Python bindings must raise their existing exceptions from an empty result.
- `approvedRoots` replaces every use of the global registry: whether a block without atoms is ignored, and which `Crystal` single crystal data use (the last one listed). That crystal is pinned by the result until the ScatteringData -> Crystal edge is strong. Without one, a new `Crystal` is listed before the data.
- In-place import is still `CreateCrystalFromCIF(..., pcryst)`, which only borrows.
- Names are not checked for duplicates, as two blocks can have the same formula. This must be handled on adoption in a Fox project, since XML references use names.

Bugs fixed on the way, both still in master: the atoms of all the structures of a CIF were added to a single `Crystal` (since c0a6bb8e, 2021), and all the powder patterns of a CIF were copies of the last one.

Seen by reading, not fixed:

- `FoxLoadCIF()` leaves `gCrystalRegistry.AutoUpdateUI(false)` set if the import throws, and a CIF with only diffraction data throws before the data are imported. Checkpoint 16 replaces this code.
- `ScatteringPowerAtom::Init()` deletes `mpGaussian` twice when an object which already has one is given an unknown symbol.

## Checkpoint 16a — project owner and command-line Fox (#139)

`Fox/src/FoxProject.{h,cpp}`: `Adopt()` (a `LoadedObjects` or a single `ref`), `Replace()`, `Clear()`, `LoadXML()`, `LoadCIF()`. `Fox-nogui` uses it for all loading, and returns from `main()` (`FOX_EXIT`) so that the project is released before the registries. Decisions:

- Adoption is atomic. The objects are listed in the registries, and removed again if anything fails. An object which was already listed before adoption stays listed on failure.
- Approved roots used by a load result must already belong to the project, otherwise it could not be saved. The objects given to `Replace()` cannot use those of the current project.
- `Clear()` empties the project before any object is destroyed, then releases optimizers, data and patterns, and crystals.
- **Duplicate names are accepted and not changed.** Fox can save files with two crystals of the same name, so the owning XML loader accepts them. References use the last one, like the old loader. It is the same for the *approved* roots (since the review of #133). Making names unique on adoption would be a new visible behaviour, and was not done.
- The wx version still uses the raw loaders and `DeleteAll()`, also with `--nogui`. It cannot be mixed with the project, since `DeleteAll()` would delete the objects which the project owns. `FoxProject.cpp` is compiled in the wx version by `Fox/src/gnu.mak`, but not used.

Comparison with the previous `Fox-nogui`: same files and exit codes for 10 command lines. The old and owning XML loaders also give the same XML output for the 17 files tried (examples, test outputs, pyobjcryst runs). The old version stopped with exit code 134 for a missing XML file or a CIF without a structure.

## Checkpoint 16b — project owner for the Fox GUI (#140)

`MyApp` owns the `FoxProject`; the main frame and the grid code get a reference. No GUI code of Fox calls the raw loaders or `DeleteAll()` any more. Decisions:

- Library windows which create a top-level object use `WXAdoptRoot()` (`wxCryst.h`). The main frame receives it through a `WXRootAdoption`. Without a receiver, the object is kept with `inc_ref()`, as before. Remove this fallback with the last legacy hooks.
- `SafeQuit()` clears the project while the windows exist, then deletes the four `WXRegistry` windows, so that the registries do not delete them again at exit. `OnExit()` clears the project again, for the other ways out.
- `exit()` does not destroy `MyApp`: in the GUI version `FOX_EXIT` clears the project first.
- Files are read exactly (`FoxCopyStream`), since the owning XML loader refuses extra characters.

Tests: a small library loaded in Fox.app with `DYLD_INSERT_LIBRARIES` plays scripts through the real menus, buttons and dialogs. It is only in `own13/test/.tmp/drv` (`run.sh`, `all.sh`, `full.sh`), which git ignores. `profile.txt` changes the profile of a phase (#132). The PR lists what was covered. The 16a build fails some of the same scripts: it crashes on Close All with the cell explorer or the profile fitting window open, and when quitting through macOS.

Not tested, or left open:

- **Grid server on macOS:** its window freezes as soon as a client connects (`wxSocketImplUnix::OnReadWaiting` blocks in `recvfrom`). Same with the 16a build, so "Open by server" was not tested with a real result. The tests only listened on the loopback interface.
- The COD download, and running the GUI on Linux or Windows.
- `WXProfileFitting` still keeps raw pointers to its pattern and diffraction component.
- Leak detection is off in the ASan runs.

## Checkpoint 17 — diffraction data keep their Crystal (#141)

`ScatteringData::mpCrystal` is a `ref<Crystal>`. There is no cycle: a `Crystal` only owns its scatterers and scattering powers, and its client and sub-object registries own nothing. Decisions:

- `SetCrystal()` throws for a `Crystal` with neither a native reference nor a Python wrapper, since a `ref` would delete a local variable. The new crystal is attached before the old one is detached, so a failure changes nothing.
- A crystal change clears the maps which use `const ScatteringPower*` as keys, and resets their clocks. Some calculations dereference these keys.
- The copy constructor delegates to the default one, so that the destructor detaches the crystal if the copy fails.
- The functions which returned raw top-level objects would create crystals which `SetCrystal()` refuses, so they are removed: `XMLCrystFileLoadAllObject()`, `CreatePowderPatternFromCIF()`, `CreateSingleCrystalDataFromCIF()`, `CreateCrystalFromCIF()` without a `Crystal`. **The Python bindings use them, and must switch to the owned versions.** For the migration guide: stack crystals used by data become `make_ref<Crystal>()`.
- `WXAdoptRoot()` no longer keeps the object when there is no receiver.
- `LoadedObjects` still keeps the approved roots, as `FoxProject` uses them to check that they belong to the project.
- The TOF profile has a `weak_ref` to the `UnitCell` (#132).

With the previous library, 4 of the 5 new tests fail. Fox without GUI gives the same files as #140 for 9 of 10 commands; `--fitprofile` varies from run to run in both versions, as restraints are ordered by address.

Left open:

- `PDFCrystal` borrows its `Crystal`; `PDF.cpp` is not in the default build.
- `ZScatterer::SetUseGlobalScatteringPower(true)`: null pointer in `CalcStructFactor()`, as the global scattering power is not in the crystal registry. Reproduced with `911c2bf`.

## Checkpoint 18 — optimizers and LSQ keep the refined objects (#142)

`OptimizationObj` and `LSQNumObj` own the objects given to them and all their sub-objects. Decisions:

- Both keep their raw registry or map, plus a vector of `ref` for the same objects. A sub-object without an owner (embedded in its parent) is not retained: its parent is in the list. New `IntrusiveBase::has_owner()`.
- `AddRefinableObj()` and `SetRefinedObj()` throw for an object without an owner. For the migration guide: stack patterns and crystals given to an optimizer become `make_ref<>()`.
- Objects which refine themselves, or a local object, use the private `BorrowRefinableObj()` and `BorrowRefinedObj()`, for friends only: `Molecule`, `ZMoveMinimizer`, `CellExplorer`, `PowderPatternBackground`. The internal LSQ of a `MonteCarloObj` borrows the same objects. A copy of an optimizer refuses a borrowed object which has no owner.
- `OptimizationObj` rebuilds its list when a sub-object registry has changed, now also in `GetLogLikelihood()` when it is not optimizing. The trackers are then deleted, and the weights and statistics of removed objects erased. The internal LSQ releases removed objects when the next optimization starts.
- `LSQNumObj` does not follow changes: its list is a snapshot, as before. If `SetRefinedObj()` drops objects, the compiled list, covariances and derivatives are cleared.
- `LSQNumObj` is not copyable, and the non-const `GetRefinedObjMap()` is replaced by `SetLSQFuncIndex()`. The Python bindings use neither.
- A removed phase can now outlive its removal. Anything which lists the clients of a `Crystal` must check `IsInPowderPattern()`: this was needed for the Fourier maps of Fox, found by the GUI scripts (an exception, not a crash).

With the previous library the 5 new tests fail. Fox without GUI gives the same files as `911c2bf`, except for `--fitprofile`, which varies from run to run in both versions.

Left open:

- `mpDiff`/`mpPattern` in `WXProfileFitting` are raw pointers.
- `OptimizationObj` has no shared counter: `FoxProject` and `LoadedObjects` own them with `unique_ptr`, which may not suit a handoff to Python.
- **Python:** an object stored as an attribute of an object that it refines is a cycle through C++, which the Python garbage collector does not see. pyobjcryst does not do this itself (`quick_fit_profile` uses a local `LSQ`), but the bindings need a test and a note, or `tp_traverse`.

## Checkpoint 19 — old release hooks and last raw pointers (#143)

Removed, with their replacement for the migration guide:

| Removed | Use |
| --- | --- |
| `ReleaseObj()`, `SetReleaseObjHook()`, `RefinableObjReleaseHook`, `RefinableParReleaseHook` | `ref<T>`: the last owner deletes the object |
| `ObjRegistry::DeleteAll()` | release the owners; a registry owns nothing |
| `RefinableObj::SetDeleteRefParInDestructor()` | nothing |
| `del` argument of `Crystal::RemoveScatterer()` and `RemoveScatteringPower()` | hold a `ref` to keep the object |
| `Crystal::SetDeleteSubObjInDestructor()` | nothing; `XMLInput()` always replaces the scattering powers |
| Iterator returned by `RefinableObj::RemoveRestraint()` | nothing |

Now owned: restraints, the phase of a `SpaceGroupExplorer`, the phases of a `PDF` and the `Crystal` of a `PDFCrystal` (compiled by hand, not in the default build), the scattering factor of a `ScatteringPowerAtom`, the minimizer of a `ZScatterer`. Restraints, explorers and PDF reject objects without an owner. `SpaceGroupExplorer` checks that the phase still has a pattern before it changes the crystal.

Fox:

- Windows which are children of the window of an object are deleted before it, as `FoxProject::Clear()` first takes the objects out of the registries. Their raw pointer to that object is safe. A pointer to another object (the phase in the fit window) must be a `ref`.
- A thread must neither release the last reference nor touch a window: `WXReleaseInMainThread()` and `WXUpdateDisplayFromThread()` in `wxCryst.h`. Used by the two 30 s tests. The optimizer thread still updates the windows itself; it is stopped before the project is closed.

Decisions:

- `OptimizationObj` keeps `unique_ptr` owners. It can be handed over to Python once, with `rv_policy::take_ownership`, so it does not need the shared counter.
- `RegisterClient()` stays: it only observes.

With the previous library the 3 new tests and the extended one fail, 2 of them with a use after free.

Left open:

- `ZScatterer::SetUseGlobalScatteringPower(true)`: null pointer in `CalcStructFactor()`. This needs a decision on how the crystal lists this scattering power.
- `CellExplorer` borrows its `PeakList`, which it also modifies. Python must keep the list alive, as it does now.

## Checkpoint 20 — pyobjcryst bindings (vincefn/pyobjcryst#4)

Public issue in pyobjcryst: [diffpy/pyobjcryst#141](https://github.com/diffpy/pyobjcryst/issues/141).

Design:

- `nb_intrusive.hpp/.cpp` convert all classes derived from `IntrusiveBase`, and `ref<T>`: one wrapper for each object, whatever the return policy. An object without an owner is refused, unless a function returns a new one.
- Each bound class has `intrusive_holder<T>()`; the root classes also have `nb::is_weak_referenceable()`.
- No `keep_alive` or `reference_internal` between two objects with a counter: with the C++ references it makes cycles which are never released. They remain for types without a counter.
- Objects of XML files, and all but the last object of a CIF, were kept until `atexit` in `nb_io.cpp`. Removed in vincefn/pyobjcryst#7, see below.
- The callbacks test `nb::is_alive()`. `Py_IsInitialized()` is already false when the modules are cleared, and objects were then reported as leaked.

Changes for Python users, for the compatibility report:

- A child does not keep its parent alive, including the crystal of `ZScatterer()` and `ImportFenskeHallZMatrix()`. Accessing a deleted parent raises `ObjCrystException`.
- The value of a parameter deleted with its object raises `ObjCrystException` instead of `TypeError`.
- Removed objects stay valid. An invalid XML file leaves no object.
- The comparison of the module contents shows no removed class or function. `RemoveRestraint()` returns `None`.
- nanobind 3.1 is the oldest version tested, and is now required.

Results, macOS arm64, Python 3.12:

- 249 tests pass, 224 existing and 25 new, ordinary and ASan/UBSan, without any sanitizer report. 4 existing tests were changed: 3 for the new exception, 1 for the copy of an `Atom`.
- `leaks` on one script (molecules, CIF, XML, powder patterns, LSQ, Monte-Carlo): 22771 leaks with the previous bindings, 0 now. Memory is stable in repeated runs.

Sanitized runs: the ASan library of the conda clang 21 hangs on this macOS, even for an empty program. Build with `/usr/bin/clang++`, preload its library with `DYLD_INSERT_LIBRARIES`, and use `strip_env=0` for the tests which start another Python.

Left open:

- An optimizer or a powder pattern stored as an attribute of its own crystal is a cycle through C++, never released. Same as before.
- `ZScatterer.AddAtom()` refuses any `ScatteringPowerAtom`: older bug of the nanobind bindings.
- `wrap_boost_*` helpers of the global registries fail for objects of XML files (`MethodType` not defined, `_plot_fig` missing): older bug.

## Guides (#144, vincefn/pyobjcryst#5)

- C++: `ObjCryst/doc/migration/intrusive-ownership.md`, from a comparison of all headers between `master` and #143. Its 5 complete examples compile and run with ASan.
- Python: `docs/source/ownership-compatibility.rst` in pyobjcryst. All statements on the parents were measured with the previous and new bindings, each in its own process.
- Testing a downstream refinement package showed a bug, fixed in vincefn/pyobjcryst#4: the parameters of `LSQ.GetCompiledRefinedObj()` are C++ proxies, and were given to Python as `Restraint`. The pyobjcryst tests did not cover it.
- The same package has 3 failing tests, and one failing function, for one reason: `make_pattern().get_crystalline_components()` is used after the pattern was deleted. Fit results, time and memory are the same.

## Prototype, not adopted — parts keep their parent in Python (vincefn/pyobjcryst#6)

- Asked by Vincent, to keep the behaviour of the previous bindings. Only `nb_intrusive.hpp/.cpp` change.
- The references of C++ to a wrapped object are counted in a table, not as Python references. When Python stops using a wrapper which C++ still needs, the wrapper "sleeps" and releases its parent, so there is no cycle. It wakes up when it is given to Python again.
- `tp_dealloc`, `tp_finalize`, `tp_traverse` and `tp_clear` of the nanobind types are replaced. The "finalized" bit of the garbage collector (`_gc_prev`, private) is cleared, as Python otherwise calls `tp_finalize` only once. Free-threaded Python is not supported.
- 150 fits with a new crystal and pattern each: +2 MB, with the garbage collector disabled. The downstream package passes without any change.
- `sys.getrefcount()` no longer includes the references from C++.

**Decision (Vincent, 2026-12-25):** not adopted, the single counter of vincefn/pyobjcryst#4 is final. Containers own their parts, never the reverse, with the same rule in C++ and Python; Python code keeps the container while it uses a part. The pull request is closed, and the branch `intrusive/04-keep-parents` is kept.

## Loading functions return all objects (vincefn/pyobjcryst#7)

- Decided by Vincent: no hidden list. The loading functions return all the objects they create, which belong to the caller. Global registries list objects, and never keep them alive.
- Branch `intrusive/05-loaded-objects` (`1d15be3`), based on `intrusive/03-compatibility`, so with the single counter of vincefn/pyobjcryst#4 and without the prototype of vincefn/pyobjcryst#6.
- The XML function also returns the optimizers, as `MonteCarlo` objects owned by Python: an optimizer keeps its crystals and patterns. CIF functions return a list with `multiple=True`, the default result is unchanged.
- Breaking change: a script which ignores the result of the XML function finds empty registries. In the Python report, with the other one (a part does not keep its parent).
- 259 tests pass (10 new), ordinary and ASan/UBSan, macOS. Three of them check a phase or background whose pattern was deleted: whatever needs the pattern raises `ObjCrystException`. 300 loads without garbage collection: +1 MB (CIF with two structures), +2 MB (XML), before +86 and +182 MB. The downstream package gives the same result as with vincefn/pyobjcryst#5.

## Flag of the random moves (#145)

- `RefinableObj::mRandomMoveIsDone` was never initialised, also in master: found by UBSan when Python calls `GlobalOptRandomMove()` without `BeginGlobalOptRandomMove()`.
- The submodule of the pyobjcryst branches is still at `c505140`, without this fix.

## Comparison with master on macOS (#146, #147)

Master is `8f972e3`, with the same compiler flags, on macOS arm64. pyobjcryst: upstream `5176c83` with this master, against vincefn/pyobjcryst#7 with the ObjCryst sources of #147. All timings are CPU times of alternated runs, one at a time.

**Leaks.** LeakSanitizer does not work on this Mac: Apple clang does not support it, and the conda clang 21 hangs at its final check. `leaks --atExit` was used instead, after checking that it finds 300 blocks leaked on purpose, cycles included.

| Programs | Master | Refactored (`9b87801`) |
| --- | --- | --- |
| C++ tests and Fox-nogui | 17499 leaks, 4.57 MB | 0 |
| pyobjcryst tests, each version with its own | 12669 leaks | 0 to 2, of 528 bytes |

The last ones come from the OpenMP library (`__kmp_str_format`), and also appear at random in a test which only imports numpy.

**Results.** Two differences with master were found and fixed: #146 changed the results, #147 the speed.

- Fox-nogui, 6 examples, 5 seeds, 200000 trials: same result files except for the date. This needs a fixed seed and objects placed in memory in the order of their creation: both versions depend on the order of addresses. Checked again with #147, 2 seeds and 100000 trials.
- Structure factors and patterns of the test CIF files, X-ray and neutron: relative differences below 1e-15.
- Rietveld fit of 3 phases and quantitative analysis, 69 atomic coordinates against single crystal data, Le Bail fit: 1e-9 or better, as between two runs of master.
- Profile fit of cimetidine: stops at one of a few solutions (Rw 0.05419 or 0.05425), depending on addresses, with both versions.
- Fits of a downstream refinement package: relative differences below 1e-12.

**Speed and memory**, relative to master:

- Fox-nogui: 0.99 to 1.02 (1.10 to 1.17 on small problems before #147). Same peak memory.
- Python fits, space group search, Monte-Carlo, CIF import, pattern calculation: 0.99 to 1.02. Access to scatterers 0.73, to parameters 0.58. Same peak memory within 7 MB.

**Not changed, also in master:**

- `DiffractionDataSingleCrystal::FitScaleFactorForRw()` crashes if the intensities were never calculated. Fixed since in #148.
- In Python, `pattern.x = lsq` with an `LSQ` refining this pattern makes a cycle which is never freed. Fixed since in vincefn/pyobjcryst#8.
- The new version no longer prints the "Finished loading XML" messages.

## Optimizers visible to the garbage collector (#149, vincefn/pyobjcryst#8)

- `LSQ` and `MonteCarlo` implement `tp_traverse` with `GetRefinedObjOwner()`: Python can free an object which has its own optimizer as an attribute.
- Each reference must be reported exactly once. A wrapper which does not own its C++ object, such as `mc.GetLSQObj()`, reports nothing: the `MonteCarlo` reports the references of its internal `LSQNumObj`.
- `tp_clear` is not needed: such a cycle always includes the `__dict__` of a Python object, which Python clears.
- Not covered: an attribute of a part of the refined object (`crystal.lsq` for a refinement of its pattern), because the C++ references between the pattern, its phases and the crystal are not reported.

## LeakSanitizer on Linux

Ubuntu 24.04 x86-64, conda-forge GCC 16.2 and Python 3.12.16. Top of the stack: ObjCryst `1980e64` (#150), pyobjcryst `be3b4df` (vincefn/pyobjcryst#9). Before the tests, LeakSanitizer was checked to find a block leaked on purpose.

| Tests | Ordinary | ASan, UBSan (`vptr` excluded) | LeakSanitizer |
| --- | --- | --- | --- |
| C++: 153 unit, 10 integration, 1 regression | pass | pass, no error | 0 leaks |
| Fox-nogui, 6 examples | pass | pass, no error | 0 leaks |
| pyobjcryst, 286 | pass | pass, no error | no leak with ObjCryst++ or pyobjcryst code in its call stack |

- Python leaves 24000 to 25400 objects in each test process, nearly all strings. Their number does not follow the work done: 23949 for the 2 tests of the version, 23962 for 35 s of optimizations. The stacks of these strings stop inside Python, so a string leaked by the bindings would not be told apart.
- With the leak detection, 8 pyobjcryst tests fail as expected: they check the exit code of a second Python, which LeakSanitizer changes because of these strings. They pass with ASan and UBSan alone.
- GCC 16 and binutils 2.46 make a Python module which needs `GLIBC_ABI_GNU2_TLS`, not available in the glibc of Ubuntu 24.04. It was built with `-mtls-dialect=gnu -Wl,--no-gnu2-tls-tag`.
- Not covered: the Fox GUI on Linux.

## Order of the merges

After the validation, and not before the maintainer decides it:

1. Merge the ObjCryst++ PRs in `refactor/intrusive-ownership`, from the bottom of the stack: #121, #124, #126 to #133 (merged), #134 to #147 (without #146, included in #127 and closed), #149, #150. Use merge commits, not squash, since each PR includes the previous ones. Once a branch is merged and deleted, check that the next PR has the integration branch as its base.
2. Merge `refactor/intrusive-ownership` in master with a single PR. The intermediate steps are not fit for master: Fox does not compile in #127 and #128, and 36 unit tests abort in #121 on macOS and Windows (the CI stops at the first one, `crystallography_workflow`). The destructor of `RefinableObj` uses embedded sub-objects which are already deleted, also in master where it goes unnoticed; #124 fixes this.
3. Merge the pyobjcryst drafts of the fork (vincefn/pyobjcryst#4, vincefn/pyobjcryst#5, vincefn/pyobjcryst#7, vincefn/pyobjcryst#8, vincefn/pyobjcryst#9), move the submodule to the final commit of master, and open one PR upstream.

Rehearsed locally after the merge of #133, with #134 at `86eeb46`, #135 at `c36269e`, #137 at `c9e6366`, #138 at `87cedeb`, #139 at `c379a49`, #141 at `df8aa49`, #142 at `ee4b488`, #143 at `ba6e7e2`, #144 at `8ea272f`, #150 at `fbde1d1` and the others unchanged: 15 merges without conflict, the same code as #150, and no conflict with master `1ad697b`. The files changed in the review of #134 compile at each step (before step 13, not on macOS for those which need AGL).

#121 and #124 were reviewed, accepted and merged together on 26 December 2026. All the tests of the integration branch pass at `7675885`, ordinary and ASan/UBSan. #127, #128 and #129 were accepted and merged together on 26 December 2026 (`5ca947f`), #130 on 30 December 2026 (`67f83d8`), #131 (`2feb711`), #132 (`ffad066`) and #133 (`2177245`) on 31 December 2026; #147 is now based on #145. Each following PR is merged once it is reviewed and accepted.

Changes requested in the review of a PR go in the branch of this PR, as new commits, without a rebase. They are then merged once in the top branch (#150), which is tested. The branches in between are not changed, unless the rehearsal finds a conflict. #151 was closed for this reason, and its change moved to #121.

During the review of #126, the maps of references next to the registries of `Crystal`, `ZScatterer` and `PowderPattern` were replaced by `OwningObjRegistry`, an `ObjRegistry` which keeps its objects alive. #134, #137 and #143 change the same lines, so they include this change too. `OwningObjRegistry` overrides `Register()`, `DeRegister()`... to throw an exception, so that only the owner changes the list; `ObjRegistry` has no flag or additional function for this. All their unit, integration and regression tests pass.

A scatterer removed from its crystal still knows it, as in master: forgetting it broke `GetCrystal()` and `GetScatteringComponentList()` for a removed molecule. `Scatterer::IsInCrystal()` looks in the list of the crystal, instead of a flag. The same is true for the parts of a molecule (#127). The same is true for the components of a powder pattern (#131), with `PowderPatternComponent::IsInPowderPattern()`.

`weak_ref` (`WeakRef.h`) then replaced the raw pointer and lifetime token of `Scatterer` and `ZAtom`, which removes the friend declarations between `Crystal` and `Scatterer`, and `ZAtom` in `ZScatterer`. It is also used for the powder pattern components (#131). It is also used by the TOF profile for its unit cell (#132). Reusing equivalent scattering powers in `Crystal::XMLInput()` was removed, with the last effect of `SetDeleteSubObjInDestructor()`. #134, #135, #137, #143 and pyobjcryst (vincefn/pyobjcryst#4 and vincefn/pyobjcryst#9) include these changes.

In #127, before its review, `MoleculePart` became the common base class of the atoms, restraints and rigid groups, with a `weak_ref` to the molecule: no friend declaration or detach function is needed. `RemoveAtom()`, `RemoveBond()`... have one argument, so that a former `del` flag does not compile instead of changing its meaning. #128 and #143 include this change.

During the review of #127, the functions which emptied the lists of random moves at each change were removed: the clocks are enough. The former test, also in master, compared the most recent clock of all the moves, so reading the connectivity table after a change prevented their update. `Molecule::BuildMoves()` now builds them if one of the stretch modes is older than the last change, for `BeginOptimization()` and `RandomizeConfiguration()`. The functions which change the atoms of a restraint or a group click the clock of their list. Only the removal of parts is refused during an optimization.

In #128, before its review, the values of the parameters used a second list in each `RefinableObj`, and a call to `InvalidateOwnedParValues()` in about 25 destructors. Now a parameter knows the object with its value with a `weak_ref`, set by the first `AddPar()`, and `RefinableObj` has the only `WeakRefSource`. `RefinablePar::InvalidateValue()` is still needed when a value is deleted or moved before its object. The profiles (#132) and the powder pattern components (#131) use the same source. A search by address compares the address before it checks the object, otherwise Fox is 3 to 7% slower (#147). `AddPar(RefinablePar*)` is the only function which sets the object.

There is a single `RefinablePar::Init()`. A parameter with its own value is created by a constructor with a `REAL` instead of a `REAL*`, so pyobjcryst has a single `RefinablePar` class, without a derived C++ class. The disabled code for parameters defined by equations is removed.

In #130, before its review, the scale factors were a list of separately allocated values, in the order of the components. Now each `PowderPatternComponent` has its own `mScaleFactor`, so this list and its functions are not needed. `CalcPowderPatternIntegrated()` compared the wrong clock, also in master, so the integrated pattern could keep the previous scale factor.

In #131, before its review, a component had a raw pointer to its pattern with a lifetime token, and functions to forget the pattern and reset everything calculated for it. Now `weak_ref` has `operator->`, which throws if the object was deleted, so the calculation code is the same as in master. A removed component still knows its pattern; Fox and `SpaceGroupExplorer` check `IsInPowderPattern()` (#140, #142, #143). Adding a component clicks the clock of the pattern parameters, so nothing is kept from another pattern. A phase resets the clock of its resonant scattering factors when it gets another pattern, whose wavelength clock can be older. A `weak_ref` created with `weak_ref(holder,"PowderPattern")` names its holder in the exception, using the new `RefinableObj::GetClassAndName()`. A pattern without any phase kept the previous integrated observed data, also in master, and the least squares then read out of bounds.

In #132, before its review, the TOF profile had a raw pointer to its unit cell with a lifetime token, and could only be used by one phase, which was checked with a `friend` declaration. Now it has a `weak_ref`, and the virtual function `ReflectionProfile::SetUnitCell()` is called by both `SetProfile()` and `SetCrystal()`. The extracted data were dropped when the crystal changed; now they are kept with the new crystal, as in master. In master, `SetCrystal()` gave the TOF profile a pointer to a temporary copy of the unit cell.

In #133, before its review, the XML loader refused unknown tags, several objects with the same name, and anything after the closing tag, and its errors were `std::runtime_error`. It passed the loaded objects to `XMLInput()` in a slot of the stream, with a separate flag for the thread. Now there is only one `thread_local` pointer to the `LoadedObjects` in `IO.cpp`, used by `detail::FindXMLObject()`, and all errors are `ObjCrystException`. The destructor and the move functions of `LoadedObjects` only order the deletions, until the data and the optimizers keep the objects they use: remove them when reviewing #142.

In #134, before its review, the objects which are not listed were made with private constructors (`detail::StagedRoot`), used by friend functions, and listed with `detail::RegisterProjectRoot()`. Now `Crystal`, `PowderPattern` and `MonteCarloObj` have a public parameter `regist`, as `DiffractionDataSingleCrystal` had in master. `MonteCarloObj(const bool internalUseOnly)` is removed, because `MonteCarloObj("name")` used it in master instead of the constructor with a `string`.

Known problem, with the same code in master: `RefinableObjClock::Click()` is not protected against another thread which changes the list of parent clocks. Removing a molecule in Fox during its molecular dynamics test can read deleted memory (3 of 31 runs with ASan, before and after #128). See #152.

The stack still adds undocumented functions and members in the PRs after #127. None is left in #127, #128 and #129. Each PR is documented in the same way just before its review. To list them, run doxygen with `WARN_IF_UNDOCUMENTED = YES` on a PR and on the previous one.

## Next checkpoint: 21, full validation

- About 50 exception messages (older and new) do not name the object, e.g. "Scatterer is already attached to another Crystal". Use `RefinableObj::GetClassAndName()` (#131) there. Best done in one PR on top of the stack, as this changes about 15 files: to be decided.
- The submodule of pyobjcryst is at `fbde1d1` in vincefn/pyobjcryst#9. It must follow #150 during the review.
- Linux: [done](#leaksanitizer-on-linux), except the Fox GUI.
- Windows and other Python versions for pyobjcryst.
- At the end, run all the tests both without and with debugging (`debug=1` for the makefiles, `-DCMAKE_BUILD_TYPE=Debug` for pyobjcryst), which defines `__DEBUG__`. Last done on macOS at `fbde1d1`: 154 unit, 10 integration, CLI regression and 287 pyobjcryst tests pass in both. The GitHub jobs do not test it.
- Scientific results and speed: compared with master on macOS only.

No worker or task is in progress, and nothing is unpublished.

## Local environment on Vincent's Mac (from checkpoint 13)

- Worktrees in `.claude/worktrees` of `~/dev/objcryst`: `own13` (ordinary builds), `own13-asan` (sanitized builds only), `own-integration` (this branch).
- wxWidgets 3.2 and FFTW are already built in their `static-libs`, so the wx version of Fox can be built and tested interactively with `Fox/macosx.mak` and the Xcode project. Done for checkpoint 16b, see there.
- In a new tree, build `static-libs/lib/libcctbx.a` before using `make -j`, otherwise the tests can be compiled before the cctbx headers are installed.
- Sanitizers: use the flags below without `-fno-pie` and `-no-pie`. LeakSanitizer is not available on macOS; use `leaks --atExit -- ./api_cif <test>` on an ordinary build. On Linux, see [LeakSanitizer on Linux](#leaksanitizer-on-linux).
- Limit the memory of runs with many Python fits: they exhausted this machine twice.

## Reproduction / new-agent handoff

The remote feature head in the final row of the published stack is self-contained; a different agent can fetch that branch and create its own worktree. The local checkpoint IDs identify the tested source; the GitHub-created commits also contain migration docs inherited from integration. Do not start a later feature from master or an older PR. Preserve PR base order, and update this log plus the [master issue comment](https://github.com/vincefn/objcryst/issues/107#issuecomment-8027253490) at publication or interruption.

After configuring/building the normal newmat/cctbx dependencies (see the repository's existing Makefiles and CI workflows), run from the worktree root, **one target at a time**:

```bash
for target in unit build-fox-nogui integration regression; do
    make -C test "$target" || exit $?
done
```

For the separate strict ASan/UBSan worktree, the exact completed checkpoint command was:

```bash
export ASAN_OPTIONS=detect_leaks=0:halt_on_error=1
export UBSAN_OPTIONS=halt_on_error=1
for target in unit build-fox-nogui integration regression; do
    make -j5 -C test "$target" sse=0 shared-newmat=1 shared-cctbx=1 \
      CPPFLAGS='-O1 -g1 -fno-omit-frame-pointer -fsanitize=address,undefined -fno-pie -fno-sanitize-recover=all' \
      LDFLAGS='-fsanitize=address,undefined -no-pie' || exit $?
done
```

Disk recovery: generated ignored build files in the old parameter-teardown, powder-slots and powder-components ASan worktrees were cleaned on 24 December; their tracked sources/commits and recorded log files are preserved. Reuse latest XML/staging/profile dependencies instead.

Reuse only compatible third-party dependency archives; the strict ObjCryst/Fox/tests must be freshly instrumented, not linked to ordinary ObjCryst objects. Verify exact HEAD, clean tracked worktree, test/CLI binaries linked to ASan/UBSan, and `git diff --check`. Sanitizer/ordinary builds used separate worktrees and the prebuilt uninstrumented third-party archives. LSan should be enabled in a supported environment for the final independent gate. Full wx/Fox builds are tested by GitHub Actions; the local executor has no wxWidgets headers or Xvfb, so interactive GUI testing is still outstanding.
