# #107 implementation checkpoint — 23 December 2026

This document complements [ownership-plan.md](ownership-plan.md) and the two source audits. The plan is unchanged: one intrusive lifetime count shared by native C++ and nanobind, retained detached objects, explicit heap allocation for owned objects, no production-branch merges during development.

## Cost-conscious execution

Use sequential bounded implementation checkpoints, normally one GPT-6.2 Sol/medium specialist at a time; escalate reasoning only for hard debugging or architecture review. Commit each checkpoint before running prolonged tests. Reuse build worktrees and dependency artifacts, run focused tests while implementing, then full normal and strict sanitizer regression suites on the combined checkpoint. Record failures, do not treat a partially migrated branch as released. No repeated broad audit unless an actual new dependency requires it.

## Published stack

| Phase | Branch | PR | Status |
| --- | --- | --- | --- |
| Counter and native/nanobind proof | ownership/01-counter | #121 | Working foundation; deterministic concurrency and wrapper handoff tests |
| Heap-allocated embedded objects | ownership/02-embedded | #124 | 86 unit, 6 integration, 1 regression pass, ordinary and strict ASan/UBSan |
| Crystal, Atom, ZScatterer | ownership/03-crystal | #126 | Crystal slice full ordinary suite; combined 87 strict sanitizer unit tests; ZScatterer follow-up 88 ordinary unit tests |

All PRs are drafts, stacked so that each can be reviewed independently. Their destination is this integration branch, not master. Core master has received unrelated changes since the original baseline; synchronize those before final integration.

## Local worktree recovery

The persistent workspace uses a shared Git repository with separate worktrees. Local commit IDs below are checkpoints, not all available remotely. The remotely uploaded commit IDs differ from the locally authored IDs because the GitHub connector creates commits.

- `objcryst-aggregate`, branch `issue107-aggregate`: combined native stack at `cde33e7`, including molecule and MolAtom-scattering-power changes. Current focused gate: fix the `crystal-connectatoms-retained` crash from mutation of connectivity during traversal; repeat full ordinary and sanitizer checks before publishing the molecule PR.
- `objcryst-parameters`, branch `issue107-parameters`: WIP `15bfa23` (shared parameter value validity and descriptor ownership). Not yet integrated or validated. Integrate with molecule changes once molecule checkpoint passes, and audit early storage invalidation and dynamic storage changes.
- `pyobjcryst`, branch `refactor/intrusive-ownership`: `8803fa0` first production intrusive Radiation/texture binding slice; `30b7a78` updated AGENTS.md; WIP `7dc2f5d` Crystal/Atom/SP bindings, pinned to local core `cdc7627`. The first slice passed 224 tests plus two subtests; interim Crystal slice passed 227/228, with the old Atom copy source-retention test asserting obsolete keep-alive behavior. nanobind instance leak report fell from 56 to 6 (not a proof of leak-free behavior). Remote branch creation in diffpy/pyobjcryst failed with HTTP 403. Do not overwrite or bypass organization permissions.

## Gates still to complete

1. Finish molecule and ZScatterer integration; test deletion, detachment, constructor/copy, connectivity, XML reload and scientific changes.
2. Finish parameter storage validity, atomic lifetime and alias/proxy semantics; test all representative derived-storage destruction/reallocation paths.
3. PowderPattern component/profile/LeBail ownership; explicit root adoption before strong ScatteringData->Crystal edges; optimizers and recursive caches; remove legacy release/deletion hooks.
4. Production nanobind migration synchronized to the final C++ APIs; full regression + leak/GC/identity and keep-alive tests.
5. Fox/wxCryst build and interactive event/thread/queued destruction testing, not just Fox-nogui; scientific regression and performance checks across the full integrated branch.
6. C++ migration guide, Python compatibility report, final review.

Strict ASan/UBSan checks here use `ASAN_OPTIONS=detect_leaks=0` (LSan unsupported in this sandbox); the final validation must include leak-capable infrastructure. Clean all affected Fox objects when switching build flags; mixed SSE/sanitized builds caused a false failure. Keep top-level make targets sequential because Fox-nogui must finish before the CLI regression.
