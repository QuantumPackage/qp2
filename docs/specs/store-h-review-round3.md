# PR #456 review round 3 — stored-H correctness

Source: new review on `QuantumPackage/qp2#456`, review id `6489242149`, against
head `e04992ec`. This spec covers the ten blocking findings and the additional
corrections and regression-test requests in that review. Earlier round-two work
is in `store-h-pr456-fixes.md`; do not rewrite prior commits.

## Review findings to triage

1. Persistent caches do not identify the Hamiltonian or its integral inputs.
2. Cholesky gather and beta-double walk use different unique-determinant lists.
3. Read/write paths do not validate complete block geometry before replay or publication.
4. Streaming build and resident replay bypass memory controls and allocation-failure fallback.
5. Exit cleanup deletes files when storage is disabled and after tier failures.
6. Initial Fortran open failures incorrectly trigger rebuild and replacement.
7. Direct I/O hardcodes an architecture-specific `O_DIRECT` value.
8. `diagonalize_h` makes MCP report every `tools` program as JSON-producing.
9. Shared explicit paths have reader/writer generation and temporary-file races.
10. Optional cache write failures abort instead of falling back to the walk.

Additional corrections: JSON input keys for `store_h_file` and `store_h_io`;
fingerprint work frequency; recovery-message commands; PR format/version and
head references; README path, fallback, window, dispatch, and memory statements;
`man/diagonalize_h.1`; `RELEASE_NOTES.org`; and focused tracked regressions.

## Earlier open review threads (round 2)

Re-verify these against the current tree as part of the same pass; their
implementation status is recorded in `store-h-pr456-fixes.md`:

- `5038406300`: use a portable C `errno` helper, not `__errno_location`.
- `5038406401`: size `hbuf` and the writer window from `nthreads_davidson`,
  not `omp_get_max_threads()`.
- `5038406483`: record map rows in whole `BLK_ROWS` chunks so dynamic
  scheduling cannot deliver rows out of order.
- `5038406561`: regenerate the Rust EZFIO registry with both new keys.
- `5038406630`: avoid determinant hashing when `store_h=false`.

## Audit confirmations — cache provenance

- **Decision (user, 2026-12-24): per-call-only replay.** Explicit files may be
  kept, but only a file published by the current Davidson call is replayed.
  This avoids claiming cross-run Hamiltonian provenance; a complete integral
  digest is not required for this fix.
- **Persistent cache identity (finding 1): confirmed for explicit
  `store_h_file`.** Current checks cover dimensions, representation, and the
  determinant fingerprint, but not Hamiltonian or integral content. Default
  `work/store_h.fmtR` is deleted at cleanup, so do not claim that every default
  cache persists. Smallest safe direction: disable replay of pre-existing
  explicit files and retain only per-call reuse; alternatively bump the format
  and add a complete deterministic Hamiltonian digest. Do not hash only
  `mo_coef` or threshold keywords.
- **Fingerprint frequency: partly stale.** The `store_h=false` path is already
  guarded. With `store_h=true`, hashing still occurs before early exits. Move
  the existing callee after `h_store_davidson_enter`, guarded by `store_h` and
  `sze > n_det_max_full`, so it runs once per eligible Davidson call. Entry
  clears `h_det_fp`; preserve that ordering.
- **JSON input records: confirmed.** `store_h_file` and `store_h_io` are read
  but not logged. Add `json_add` calls for
  `/input/davidson_keywords/store_h_file` and
  `/input/davidson_keywords/store_h_io`, including empty-path and zero-I/O
  defaults (`""` and `0`). Do not edit generated providers.
- **Recovery messages: confirmed.** Replace `QP_STORE_H_FILE` and
  `QP_STORE_H_IO=buf` guidance with the actual EZFIO controls:
  `davidson_keywords/store_h_file` and `qp set davidson_keywords store_h_io 0`.

## Audit confirmations — cleanup and I/O

- **Finding 5, cleanup: confirmed.** Cleanup clears `h_tier_fail` before
  `h_store_cleanup_call` and removes `.part`/default files unconditionally.
  Guard cleanup with `if (.not. h_kw_on .or. h_tier_fail) return`, and call
  cleanup before clearing failure flags or pass saved flags. Consider
  `h_writer_fail` too. The path comment is stale; actual paths are flat.
- **Finding 6, initial open: confirmed.** The Fortran `open(..., iostat=ios)`
  error branch does not set `h_tier_fail`, allowing writer arm and replacement.
  Set the flag on that branch only; keep genuinely stale/readable headers on
  the rebuild path. Pair with the cleanup fix.
- **Finding 7, direct I/O: confirmed with a consequence qualification.** The
  hardcoded `16384` is `O_DIRECTORY`, not `O_DIRECT`, on aarch64. The resulting
  open normally fails and the existing tier-failure path walks; it does not
  provide direct I/O. Add a hand-written C helper using `<fcntl.h>` and the
  platform `O_DIRECT` under `#ifdef O_DIRECT`, bind it for `IO_DIRECT`, and
  return an error on unsupported platforms rather than silently using buffered
  I/O.
- **Finding 10, optional write failures: confirmed for payload, block-table,
  and header writes.** `h_store_io_fail` stops, finalization renames before
  checking `h_writer_fail`, and padding/close errors are unchecked. Replace
  with a sticky writer-error flag, checked closes, and abandon the `.part`
  before any rename. Add a per-call writer-disabled guard so later applies do
  not retry. Do not remove intentional row-consistency or decode `stop 1` sites.

## Audit confirmations — geometry and memory

- **Finding 2, beta doubles: confirmed.** The walk passes
  `psi_det_alpha_unique` to `get_double_excitation_spin` at
  `src/davidson/u0_hs2_u0.irp.f:1517`, while the gather, map, and H-only paths
  use beta. Change only that argument to `psi_det_beta_unique`; do not change
  the gather. This is a pre-existing walk defect. Test an open-shell Cholesky
  space with complete $H u$ and $S^2u$ comparisons for walk, gather/build, and
  replay, including `N_det_alpha_unique < N_det_beta_unique` under
  `-fcheck=all`.
- **Finding 3, block geometry: loader confirmed; writer hole latent.** The
  loader trusts block count, row ranges, offsets, and aggregate counts without
  validating complete geometry. The writer never compares `w_rows` with
  `f_ndet` or validates every block before rename. Add one geometry validator
  before publication and before reader allocation/tier attachment: actual file
  size, expected blocks, row ranges, offsets/spans, aggregate counts, and
  degree sums. Test synthetic multi-block corruption, omitted writer blocks,
  and valid blocks retired in a different physical order.
- **Finding 4, memory controls: confirmed.** Streaming arms before the budget
  gate; optional allocations lack `stat=`; retired slots are omitted from held
  bytes; replay ignores `nthreads_davidson` and per-worker decode arrays. Add a
  streaming pre-arm budget and checked growth, count all allocated capacities,
  pass the Davidson team size into replay with `NUM_THREADS`, and discard and
  restart an apply through the walk if replay allocation fails. Test
  restrictive `QP_MAXMEM`, fault-injected growth/replay allocation, and
  `OMP_NUM_THREADS=4` with `QP_NTHREADS_DAVIDSON=1` while checking actual team
  size and complete apply vectors.

## Audit confirmations — MCP and shared paths

- **Finding 8, MCP JSON detection: confirmed.** `module_calls_json_init`
  scans every `.irp.f` in a module and caches one answer for all programs.
  Use a per-program call graph or the current-tree convention of an actual
  `call json_init('<program>')` in the program's own file. An own-file-only
  scan is insufficient without moving initialization: `cipsi_orb_opt` reaches
  `json_init` through `run_optimization_mos_CIPSI` in another module. Cover
  comment-only mentions and cross-module calls in Rust tests.
- **Finding 9, shared explicit paths: confirmed.** Readers reopen pathnames
  after validating headers/tables, and overlapping writers share `<path>.part`.
  Use generation isolation: exclusively created unique same-directory
  temporary files plus a generation identifier checked on every reopen,
  including post-publish reload. Unique names alone are insufficient; cleanup
  must remove only the current writer's temporary. Implementation will use a
  new header generation slot and format version, with replay enabled only
  after the current call publishes its own file.
- **Documentation/accounting:** regenerate `man/diagonalize_h.1`; add a
  `RELEASE_NOTES.org` stored-H entry; correct README explicit-path and
  temporary-file statements, incomplete-store fallback wording, writer-window
  formulas and Cholesky dispatch. Fix retained-capacity high-water accounting
  before retaining derived memory claims.

## Rejected alternatives

- Own-file-only MCP JSON scanning: misses `cipsi_orb_opt` initialization through
  another module; use a per-program call graph or move initialization.
- Unique temporary names alone: they do not prevent reader or post-publish
  generation mixing; every reopen needs a generation check.

## Constraints

- Confirm each finding against current source before changing it; record stale or
  invalid findings and the reason for rejection.
- Edit `.irp.f` or hand-written Fortran/C/Rust, never generated F90.
- Preserve unrelated working-tree changes and prior review fixes.
- Every confirmed correctness finding needs a focused regression test or an
  explicit machine-runnable acceptance check. Do not rely only on untracked
  machine-local scripts. Use Rust tests under `rust/crates` and `rust/bins`
  (including `qp-mcp-core/src/read.rs` for program/JSON detection), Fortran
  tests under `plugins/local/tc_scf/tests`, or Bats under `tests/bats` as
  appropriate.
- No commit, push, review-thread resolution, PR-body edit, or merge without
  separate user approval.

## Tasks

All items below are provisional until the corresponding audit confirms the
finding. Each unit must include its focused regression or acceptance command.
Candidate regression checks are detailed in `store-h-review-round3-tests.md`.

1. Complete the four read-only audits and classify every finding; reject stale
   or invalid findings with evidence.
2. Cache provenance — validate determinant and Hamiltonian inputs, or restrict
   reuse to the call that built the file; test a stale determinant set.
3. Determinant consistency — make Cholesky gather and the beta-double walk use
   the same unique-determinant list; test a multi-block beta case.
4. Geometry validation — validate complete block rows, columns, and spin data
   before replay and publication; test a truncated or corrupt block header.
5. Memory controls — route streaming build and resident replay through memory
   controls and allocation-failure fallback; test a constrained-memory run.
6. Cleanup semantics — do not delete files when storage is disabled or after a
   tier failure; test disabled storage and failed-load cleanup.
7. Initial-open failures — do not rebuild and replace an existing file after an
   initial open failure; test an unreadable existing cache.
8. Direct I/O — replace the architecture-specific `O_DIRECT` value with a
   portable or compile-time-selected implementation; test Linux and macOS builds.
9. MCP JSON reporting — detect JSON production per program rather than per
   module; test `diagonalize_h` and a non-JSON `tools` program.
10. Shared-path races — add reader/writer generation checks and unique temporary
    files; test concurrent runs sharing an explicit cache path.
11. Optional-cache fallback — make cache write failure fall back to the walk
    instead of aborting; test an unwritable cache path.
12. Input keys and fingerprint frequency — cover `store_h_file` and `store_h_io`
    in JSON input and avoid fingerprint work when `store_h=false`.
13. Diagnostics and documentation — correct recovery commands, PR format/version
    and head references, README, `man/diagonalize_h.1`, and `RELEASE_NOTES.org`.
14. Tracked regressions — add the focused tests in the locations identified in
    this spec and regenerate documentation through the normal build path.
15. Final verification — run unit, integration, runtime, static, Rust, Clippy,
    and documentation checks; request approval before any external action.

## Implementation status (2026-12-24 audit)

- User decisions: cache replay is per-call only; unrelated debug/regression
  hunks (scalar `dgemm`, random-seed reset, MKL-only call, debug prints) were
  removed from this fix. Preserve all other unrelated working-tree files.
- The beta-double key, portable errno, Davidson thread propagation, whole-block
  recording schedule, registry keys, per-program MCP test, JSON input records,
  release note, and initial cleanup/open guards are present. Rust `qp-mcp-core`
  and `qp-ezfio` tests pass. The writer now uses a locked helper so OpenMP
  critical sections cannot be exited by an early return.
- Geometry/header validation, checked allocations, replay fallback, direct-I/O
  inode/generation checks, read-error handling, `newunit` tracking, and
  per-call fingerprint gating are implemented and covered by the ten Bats
  regressions. Generated docs have been regenerated and the man page updated;
  commit is still pending.
- The second review's issues are addressed: `move_alloc` after checked growth,
  streaming cleanup on fallback, cumulative memory accounting, reopen-and-
  validate publication, and stale-versus-current read-error handling. Replay
  tests compare final energies, not only diagnostics.
- The candidate tracked test plan is in `store-h-review-round3-tests.md`.
  The 1407-determinant serial frozen controls pass within $2.7\times10^{-13}$
  Ha. Both threaded arms hit the documented Davidson divergence, including
  `store_h=false`; no multithreaded replay-parity claim is made.

## External actions requiring separate approval

- Update the PR body: magic `QPRFMT03`, numeric format version 5, per-call-only
  replay, and the final validation head (not the older `e3c10d7e` head).
- Commit, push, resolve review threads, and merge only after explicit user
  approval. Do not merge as part of this fix.

## Acceptance checks

- Each confirmed finding has a passing focused regression or an exact command
  with expected output recorded here.
- The `N_det=1407` serial frozen controls pass with final energies within
  `1e-12 Ha`. The four-thread arms retain the documented pre-existing Davidson
  divergence in both `store_h=false` and `store_h=true`; multithreaded replay
  parity is not claimed.
- `make -f config/Makefile -j8`, Rust tests, Clippy, static scans, and
  `scripts/compilation/check_docs_sync.sh` pass after generated docs are
  committed.
- `source quantum_package.rc && bats src/davidson/41.store_h.bats` passes all
  ten focused stored-H tests, including all replay tiers, open-shell Cholesky
  and concurrent shared-path writers. The open-shell case was verified with a
  locally generated 142-determinant fixture; the test skips explicitly if its
  fixture has only one determinant.
- `make -f config/Makefile -j8`, `cargo clippy --workspace --all-targets --
  -D warnings`, and `cargo test --workspace --exclude qp_edit -j4` pass.
- `scripts/compilation/check_docs_sync.sh` regenerates the four required
  Davidson/MCP pages. Its local exit remains 1 until those pages are committed;
  unrelated plugin-page prunes were reverted. The man page lists `json_init`.
- No finding is marked fixed without source evidence and a passing check.
