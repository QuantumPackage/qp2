# QP3 issues #470–#491

Base: `origin/qp3` at `0c1724fe`; branch: `fix/issues-470-491`.
EZFIO fix commit: `e44f096` (`fix/issue-477-gzip-bounds`).
One PR for all 22 issues. Do not touch the dirty `~/qp3` worktree. Ask before
every commit. For #476/#477, prepare a separate EZFIO branch/worktree
(`/Users/scemama/OpenCode/tmp/ezfio-477`), then update the qp3 gitlink after
that upstream change is approved and committed; do not edit submodule content
inside the qp3 worktree.

## Decisions

- Paths are opaque argv elements, never shell syntax. Parse `-p` prefixes
  separately; document intentional OCaml parity changes in `rust/DEVIATIONS.md`.
- Preserve whole-file atomic publication and clean up children on every error.
- Keep the strict `qp3/1` JSON contract and the existing test coverage.
- The documentation no-diff gate regenerates files in the working tree. A
  nonzero stale result is not a license to commit unrelated or deleted pages;
  review the diff and keep only pages required by this change.

## Tasks

1. **Shell and creation paths (#470–#473).** Replace shell interpolation in
   `qp_run`/`qp_stop` and `qp_create_ezfio` with direct argv spawning; propagate
   required helper failures; make `qp_edit` backup replacement atomic. Add
   space/metacharacter and failing-helper regression tests.
2. **JSON readers and C tests (#474–#475).** Implement highest-valid
   `qp3/1` selection in Python and the Rust contract; add malformed/root cases.
   Wire the standalone C JSON suite into a tracked test/CI target on Linux.
3. **EZFIO atomicity and input bounds (#476–#477, #483).** In the separate
   EZFIO branch, use uniquely and exclusively created temporary files in both
   `fs` and `pack`, and stream/bound gzip reads. In qp3, reject unsigned values
   outside the signed storage range. Add concurrency, symlink, truncation,
   and boundary tests.
4. **MCP lifecycle and concurrency (#478–#482).** Clean up failed launches,
   make job IDs unique, protect stale-lock recovery and write transactions,
   and make result publication non-replacing and atomic. Add synchronized
   race and failure-injection tests.
5. **MCP scripts and tool resolution (#484–#490).** Validate UTF-8 byte widths,
   require fresh strict JSON results, confine fingerprints to the tree, use
   exclusive scratch directories, and prefer installed `bin/` tools. Add the
   corresponding script and unit/integration tests.
6. **Darwin coverage (#491).** Skip only the APFS-incompatible raw filename
   fixture while retaining direct byte-path unit tests; use a compiled child
   for loader-environment propagation and canonicalize path comparisons.
7. **Verification and docs.** Run the EZFIO focused tests, all qp3 focused
   tests, the workspace tests, the C suite, and the documentation no-diff
   gate. Update `rust/DEVIATIONS.md` and `ai/mcp.md` only where behavior or
   tool resolution changes. Record the approved EZFIO commit and qp3 gitlink.

## Rejected alternatives

- Hand-written shell quoting: conflates path data with supported prefix syntax.
- Editing `external/irpf90` or making an unapproved submodule-content edit in
  the qp3 worktree: forbidden by the repo guide; #476/#477 use a separate
  approved EZFIO branch and gitlink update instead.
- `cp -n` or check-then-copy publication: not atomic under concurrency.
- Weakening or wholesale skipping Darwin tests: loses the required coverage.
- Blanket docs regeneration/revert: can commit drift or destroy local work.

## Acceptance checks

Run from the worktree unless a command says otherwise.

1. `cd rust && cargo test --workspace --exclude qp_edit` — exit 0, all tests pass.
2. In `/Users/scemama/OpenCode/tmp/ezfio-477`, run the focused `ezfio-core`
   backend tests — exit 0, including bounded-gzip regression cases; record the
   approved commit and use its hash as the qp3 `external/ezfio` gitlink.
3. `cd rust && cargo test -p qp-json --test review non_utf8_json_names_are_reported_as_skipped -- --exact` — exit 0 on Linux; on APFS only the fixture skips with a reason and direct byte-path tests still run.
3. `cd rust && cargo test -p qp-mcp-core --test run run_returns_a_handle_and_feeds_the_child -- --exact` — exit 0 with the compiled-child loader assertion active.
4. `tests/json/run.sh` — exit 0 on Linux; any platform skip is explicit.
5. `scripts/compilation/check_docs_sync.sh -q` on a clean, fully built tree —
   exit 0 and no `docs/source` diff. The wrapper restores deleted tracked
   pages, so also run `git diff --name-status -- docs/source` and manually
   review the staged diff; exit 0 alone does not prove deletion correctness.
   Exit 2 means the local check was unavailable and must be covered by CI.
6. `git diff --check` — exit 0 with no output.
7. After opening the PR, `gh pr checks fix/issues-470-491 --repo QuantumPackage/qp2 --watch` — all required checks green.
