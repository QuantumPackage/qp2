# QP3 issues #495–#502

Base: PR #546 branch `fix/issues-494-526` at `04171d3c`. Preserve the #494
ownership guard and the sourced-environment cleanup test.

## Decisions and tasks

1. **#499 — configure option parsing.** In `configure`, remove only the
   nonempty `g)` branch's `break`; keep GPU, config, and build-system options
   parsed in any order. Add stubbed Make/Ninja argument-order tests.
2. **#497 — configure failure propagation.** Check early submodule/dependency
   commands and both generator calls. After requested generation, require the
   selected manifest and use the existing error path. Preserve bare
   dependency-check mode. Add Make/Ninja failure and stale-manifest tests.
3. **#498 — build-system switching.** Before generating, clean the old system
   while its manifest still exists; abort on cleanup failure. Do not print a
   post-deletion cleanup command. Preserve hand-written Makefiles through the
   #494 guard. Add both switch-direction tests.
4. **#495 and #496 — EZFIO graph edges.** In `qp_create_ninja`, chain Ninja
   commands with `&&` and declare EZFIO source/pin inputs in both Make and
   Ninja graphs. Avoid perpetual rebuilds from unchanged manifest rewrites.
   Add failing-command, source-change, pin-change, and no-change tests.
5. **#500 and #501 — Rust installation.** Add `qp_summary` to the install and
   archive lists; export the computed `QP_ROOT` from the root Makefile. Test
   installation with `QP_ROOT` unset and verify `qp_summary` is copied.
6. **#502 — docs gate safety.** Never overwrite or resurrect local docs work.
   Prefer generation in a temporary copy; at minimum refuse a dirty
   `docs/source` with exit 1 and remove unrestricted checkout restoration.
   Update the pre-commit deletion gap and the #494/#526 spec advice.

## Rejected alternatives

- Masking generator/installer failures with `|| :`: hides the reported bugs.
- Cleaning after the old manifest is deleted: cannot produce a valid cleanup.
- Always rebuilding EZFIO without proving incremental behavior: unnecessary
  cost and possible relinking churn.
- Generating docs directly in a dirty worktree: destroys user work.

## Acceptance checks

Run the new focused tests for configure, both build graphs, Rust installation,
and docs safety, followed by:

```bash
bash -n configure scripts/compilation/check_docs_sync.sh
python3 -m unittest discover -s scripts/module/tests -v
python3 ai/bin/check_ai.py lint --strict
git diff --check
```

Expected: all focused tests pass and no command reports an error. CI must
include both Make and Ninja compilation plus the documentation no-diff gate.
