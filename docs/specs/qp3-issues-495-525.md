# QP3 issues #495–#525

Scope: expand PR #546 to one full-range PR for #494–#526. The existing
commits `fdb37f72` and `04171d3c` cover #494, #526, and the cleanup-test CI
environment; preserve them.

## Ledger

| Issues | Focus | Detail |
|---|---|---|
| #495–#502 | Build, plugin, update, and CI workflows | `qp3-issues-495-502.md` |
| #503–#510 | Plugin regeneration, Rust CI, caches, installers | `qp3-issues-503-510.md` |
| #511–#518 | CI diagnostics, environment, AI checks, RAG | `qp3-issues-511-518.md` |
| #519–#525 | Documentation search, shell paths, configuration | `qp3-issues-519-525.md` |

## Tasks

1. Preserve the existing #494/#526 fixes and the sourced-environment CI test.
2. Implement each issue against the detailed group spec; combine changes that
   share a file rather than creating conflicting patches.
3. Land RAG freshness/model changes together (#516–#518), and cache/installer
   changes together (#507–#510).
4. Reverify skill stamps after referenced files change (#513–#515).
5. Run the focused checks in each group spec, then the full PR checks. Do not
   run `./configure` locally unless explicitly requested.

## Acceptance checks

From the worktree root, after all group tasks are complete:

```bash
python3 -m unittest discover -s scripts/module/tests -v
python3 ai/bin/check_ai.py lint --strict
python3 ai/bin/check_ai.py stale --strict
git diff --check
```

The group specs add their exact regression commands. The documentation
no-diff gate must pass in CI; a local exit 2 is unavailable, not a pass.
