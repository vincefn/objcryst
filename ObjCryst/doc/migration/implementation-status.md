# #107 implementation checkpoint — 24 December 2026

This document complements [ownership-plan.md](ownership-plan.md) and the two source audits. The plan is unchanged: one intrusive lifetime count shared by native C++ and nanobind, retained detached objects, explicit heap allocation for owned objects, no production-branch merges during development.

## Cost-conscious execution

Use sequential bounded implementation checkpoints, normally one GPT-6.2 Sol/medium specialist at a time; escalate reasoning only for hard debugging or architecture review. Commit each checkpoint before running prolonged tests. Reuse build worktrees and dependency artifacts, run focused tests while implementing, then full normal and strict sanitizer regression suites on the combined checkpoint. Record failures, do not treat a partially migrated branch as released. No repeated broad audit unless an actual new dependency requires it.

## Published stack

| Phase | Branch | PR | Status |
| --- | --- | --- | --- |
| Counter and native/nanobind proof | ownership/01-counter | #121 | Working foundation; deterministic concurrency and wrapper handoff tests |
| Heap-allocated embedded objects | ownership/02-embedded | #124 | 86 unit, 6 integration, 1 regression pass, ordinary and strict ASan/UBSan |
| Crystal, Atom, ZScatterer | ownership/03-crystal | #126 | Combined tests included in later checkpoints. |
| Molecule children and restraints | ownership/04-molecule | #127 | 91 unit, 6 integration, 1 regression, Fox-nogui build, ordinary and strict ASan/UBSan. |
| Parameter descriptors and shared value validity | ownership/05-parameters | #128 | 96 unit, 6 integration, 1 regression, ordinary and strict ASan/UBSan. Early derived teardown and stable Radiation wavelength slot added at remote `029a7a3`. Fox-nogui build passed at prior checkpoint. |
| Fox molecule API | ownership/06-wx-molecule | #129 | `3cdc005`; local API syntax smoke passed; both Fox builds and all four non-GUI CI jobs passed. |
| Stable powder parameter slots | ownership/07-powder-scale-storage | #130 | `782cc8a`; 97 unit, 6 integration, CLI regression, Fox-nogui build passed in ordinary and strict ASan/UBSan. All four non-GUI CI jobs and both Fox CI builds passed (runs 51430779094 and 51430779091). |
| PowderPattern component ownership | ownership/08-powder-components | #131 | `63da70e`; 100 unit, 6 integration, CLI regression, Fox-nogui build passed ordinary and strict ASan/UBSan. All four non-GUI CI jobs and both Fox CI builds passed (51550434585, 51550434462). |
| Profile and Le Bail ownership | ownership/09-powder-profiles | #132 | `c78d59c`; 103 unit, 6 integration, CLI regression and Fox-nogui build passed on fresh ordinary and strict ASan/UBSan. All four non-GUI CI jobs and both Fox CI builds passed (51552423331, 51552423423). |
| Owning XML result and scoped lookup | ownership/10-owned-xml | #133 | `df85c6d`; 105 unit, 6 integration, CLI regression, Fox-nogui build and 3 real fixture probes passed ordinary and strict ASan/UBSan. Both Fox and all four non-GUI CI jobs passed (51555208603, 51555208546). |
| Staged XML registry isolation | ownership/11-xml-staging | #134 | `d331251`; 106 unit, 6 integration, CLI regression, Fox-nogui and 3 fixture probes passed clean ordinary and strict ASan/UBSan. Both Fox and all four non-GUI CI jobs passed (51557067146, 51557067176). |

Issue #107 is the master public tracker, and this file is the durable detailed implementation log. All PRs are drafts, stacked so that each can be reviewed independently; the rows above are in dependency/merge order. Their destination is this integration branch, not master. Core master has received unrelated changes since the original baseline; synchronize those before final integration.

## Local worktree recovery

The persistent workspace uses a shared Git repository with separate worktrees. Local commit IDs below are checkpoints, not all available remotely. The remotely uploaded commit IDs differ from the locally authored IDs because the GitHub connector creates commits.

- `objcryst-aggregate`, branch `issue107-aggregate`: validated native stack at `7c5f7fb`, including the ConnectAtoms fix: motion-cache invalidation no longer clears connectivity while adding angles. Both ordinary and strict suites pass (91 + 6 + 1).
- `objcryst-parameter-merged`, branch `issue107-parameter-merged`: validated parameter checkpoint `f5e1740` (original WIP `15bfa23` preserved in `objcryst-parameters`). Fixed Molecule parameter removal and saved-set ID retention, added focused tests. Both ordinary and strict suites pass (94 + 6 + 1). Early derived-storage teardown checkpoint completed in `objcryst-parameter-teardown`, branch `issue107-parameter-teardown`, at `961607a`. Ordinary and strict suites pass (96 + 6 + 1); a regression fails at the preceding checkpoint and passes with the fix.
- `objcryst-wx-compat`, branch `issue107-wx-compat`: local `ed181cf` fixed const/mutable selection and temporary dihedral copies, with topology snapshots and checked parent. Native API C++14 syntax smoke passed. Fox CI run 51429161812 and non-GUI CI 51429161815 both passed all jobs; real GUI tests not run.
- `objcryst-powder-slots`, branch `issue107-powder-slots`: completed at `36babba`, stable per-component scale storage and background parameter invalidation, XML reload fixed. Native no-argument GetScaleFactor now returns a snapshot. All local gates pass (97 unit + 6 integration + 1 CLI regression + Fox-nogui build), both configurations; logs `powder-slots-native-final.log` and `powder-slots-sanitized-final.log` in workspace. The executor restarted mid-test but Git commits preserved the work.
- `objcryst-powder-components`, branch `issue107-powder-components`: validated `aa63115`, based on `36babba` (commits `20b7a3a`, `e1e5e17`, `aa63115`); strong component lifetime, checked parent tokens, registry ownership guard, detachment, independent built-in component clone, locally pinned XML definitions, wx callsites. 100 unit, 6 integration, CLI regression and Fox-nogui build pass ordinary and strict; a fresh verification agent resumed after the credit interruption. `objcryst-powder-components-asan` is the separate sanitizer worktree; exact commands and results in `powder-components-sanitized.log`; native logs `powder-components-native-{build,test,rest}.log`. Independent diffraction copies reset Le Bail extraction results and temporarily borrow the same Crystal; unsupported custom component copies throw. Python helpers using unique_ptr around Add/Remove must use intrusive refs instead. Leave profile/Le Bail and ScatteringData->Crystal to separate slices.
- `objcryst/objcryst-powder-profiles`, branch `issue107-powder-profiles`: validated `8205baaa624b42cc9669fb02686f647aa1533cc2`, profile and internal Le Bail strong refs, safe replacement/destruction, checked borrowed UnitCell context until explicit Fox root adoption. DE-PV preserves explicit cell on installation, rebinds on SetCrystal, rejects simultaneous attachment to two phases; stale Le Bail data is dropped on Crystal change. 103 unit + 6 integration + CLI regression + Fox-nogui build pass ordinary and strict. Logs `powder-profiles-native-clean.log` and `powder-profiles-sanitized-final.log` (initial ordinary failure traced to mixed SSE flags, fresh worktree green). Binding handoff [powder-profile-ownership.md](https://github.com/vincefn/objcryst/blob/ownership/09-powder-profiles/ObjCryst/doc/migration/powder-profile-ownership.md).
- `objcryst-fox-root-design`, branch `issue107-fox-root-design`, from `8205baa`: high-reasoning design review completed as local `fe756b0`; published [fox-root-ownership-design.md](fox-root-ownership-design.md) on integration branch, commit `0db7d49`. No source code changes. Staged order: owning XML/CIF results and constructor/registry safety, Fox project lifecycle including Undo/grid/GUI/CLI, then strong Crystal edge. Keep checked UnitCell borrow (stack cell API) until a deliberately designed owning overload.
- `objcryst-owned-xml`, branch `issue107-owned-xml`, from `8205baa`: validated owned XML result API at `90d6c77` (published `df85c6d`). Introduced explicit XMLCrystFileLoadOwnedObjects stream/path, move-only result, reverse model destruction and optimizer-before-model release; per-document earlier-root lookup, EOF failure unwind and no auto-save of partial roots. 105 unit + 6 integration + CLI regression + Fox-nogui and three actual fixture probes pass ordinary and strict. Logs `owned-xml-native.log`, `owned-xml-strict.log`, `owned-xml-fixtures.log`, `owned-xml-fixtures-strict.log`. Outer envelope and EOF checked, no schema/full inner-tag validation; legacy loader still used by Fox/Python. Staging isolation and constructor hardening completed in #134; approved external dependencies, CIF and Fox adoption remain.
- `objcryst-xml-staging`, branch `issue107-xml-staging`, from `90d6c77`: validated `af3d802fa37b7b87544a4499c611f1d0c7fada12` (published `d331251`), explicit staged root construction avoids typed/top registry membership and clock changes; normal registration after initialization, paired/index rollback. 106 unit, 6 integration, CLI regression, Fox-nogui and 3 real fixtures pass clean ordinary and strict; logs `xml-staging-{native,strict}.log`, `xml-staging-fixtures-{native,strict}.log`. Executor LSan failure preserved separately. Existing legacy constructors/void loader semantics retained; approved external fallback/CIF/Fox adoption and strong Crystal edges still later.
- `objcryst-xml-external`, branch `issue107-xml-external`, from `af3d802`: active bounded approved external dependency resolver and result pins; the prior quota interruption preserved the uncommitted diff, resumed in the same worktree. Next commit before prolonged testing. No arbitrary global fallback, no CIF/Fox adoption or strong Crystal edges yet.
- `pyobjcryst`, branch `refactor/intrusive-ownership`: `8803fa0` first production intrusive Radiation/texture binding slice; `30b7a78` updated AGENTS.md; WIP `7dc2f5d` Crystal/Atom/SP bindings, pinned to local core `cdc7627`. The first slice passed 224 tests plus two subtests; interim Crystal slice passed 227/228, with the old Atom copy source-retention test asserting obsolete keep-alive behavior. nanobind instance leak report fell from 56 to 6 (not a proof of leak-free behavior). Remote branch creation in diffpy/pyobjcryst failed with HTTP 403. The existing writable `vincefn/pyobjcryst` fork now has an isolated `refactor/intrusive-ownership` branch, commit `3fc0939`, publishing the tested first binding slice (source identical to local 30b7a78, except gitlink points to public C++ commit e2bf48b). Crystal WIP remains local until synchronized. Upstream is unchanged.

## Gates still to complete

1. Molecule and ZScatterer native integration validated; GUI and Python paths remain.
2. Early invalidation added at the audited Crystal/Atom/Scatterer, UnitCell, Radiation/ScatteringData, and ScatteringPower levels, with regression coverage. PowderPattern scale slots are now stable and detached descriptors invalidate correctly; background reload fixed. Continue derived-storage audit as new ownership edges land.
3. PowderPattern profile and Le Bail ownership complete; checked UnitCell remains borrowed until explicit root adoption. Implement [explicit Fox root adoption](fox-root-ownership-design.md) before strong ScatteringData->Crystal edges; optimizers and recursive caches; remove legacy release/deletion hooks.
4. Production nanobind migration synchronized to the final C++ APIs; full regression + leak/GC/identity and keep-alive tests.
5. Cross-platform non-GUI CI passed through #134. Fox CI initially failed at molecule-editor const/copy callsites (workflow 51427527241), fixed by #129; #129–#134 pass all Fox/non-GUI CI jobs. Fox/wxCryst build and interactive event/thread/queued destruction testing, not just Fox-nogui; scientific regression and performance checks across the full integrated branch.
6. C++ migration guide, Python compatibility report, final review.

Strict ASan/UBSan checks here use `ASAN_OPTIONS=detect_leaks=0` (LSan unsupported in this sandbox); the final validation must include leak-capable infrastructure. Clean all affected Fox objects when switching build flags; mixed SSE/sanitized builds caused a false failure. Keep top-level make targets sequential because Fox-nogui must finish before the CLI regression.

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
