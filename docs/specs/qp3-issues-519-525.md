# QP3 issues #519–#525

Base: PR #546 branch at `04171d3c`. Preserve the #494 cleanup tests and the
#526 Rust guide while editing shared files.

## Decisions and tasks

1. **#519 and #520 — program inventory and safe scanning.** Track generated
   program pages and prune only unbacked core pages, protecting plugin-owned
   pages; remove the eight stale pages and update their references. Replace
   shell-interpolated `get_binaries` scanning with direct file iteration and a
   program regex, preserving return contracts. Coordinate with the #502 docs
   gate so pruning is not masked.
2. **#521 and #522 — docs index.** Include tool content/schema in the index
   fingerprint and parse matching RST overline/title/underline units. Extend
   the existing `ai/tests/test_qp_docs.py` for invalidation and title paths.
3. **#523 — EZFIO guide.** Remove only the claim that the current generator
   emits `ocaml/Input_<module>.ml`; retain historical interface documentation.
4. **#524 and #525 — configuration guide.** Remove absent literal config
   names and unbacked ifort/NVIDIA variants, and replace removed MPI
   instructions with the current single-node OpenMP guidance. Combine both
   edits in `configure.rst` and correct the AGENTS inventory.

## Rejected alternatives

- Adding support for absent config files: outside the reported documentation
  bug and a larger support decision.
- Pruning every core-unbacked page: plugin-backed pages must survive.
- Shell-based source scanning: paths with whitespace/metacharacters are data,
  not commands.
- A manual docs-index version bump alone: tool edits would still be missed.

## Acceptance checks

Run the new generator/scanner/docs-index tests, then:

```bash
python3 -m unittest discover -s ai/tests -t .
python3 -m unittest discover -s scripts/module/tests -v
python3 ai/bin/check_ai.py lint --strict
python3 ai/bin/check_ai.py stale --strict
git diff --check
```

Expected: all tests pass, stale pages are gone without plugin-page loss, and
Sphinx/AI checks are clean. The built-tree documentation no-diff gate remains
required in CI.
