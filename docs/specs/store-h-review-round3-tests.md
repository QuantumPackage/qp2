# PR #456 round 3 — candidate regression plan

Status: `src/davidson/41.store_h.bats` adds tracked coverage for differential
replay/JSON records, disabled cleanup, writer/open failures, corrupt headers,
and per-call-only cache rebuilding. The remaining items below still need a
tracked test or an exact machine-runnable acceptance check before completion.

## Candidate checks

1. **Cache provenance** — create a cache from one determinant set, then replay
   with a different determinant set or orbital rotation. Expected: rejection or
   rebuild with a clear diagnostic, never silent reuse.
2. **Determinant consistency** — exercise a multi-block beta-double walk and
   compare its determinant list with the Cholesky gather. Expected: identical
   lists and correct row/column/spin mapping.
3. **Geometry validation** — supply a truncated block header or inconsistent
   row/column/spin counts. Expected: rejection before replay or publication.
4. **Memory controls** — run a small stored-H build with constrained
   `qp_max_mem` and an allocation failure. Expected: controlled fallback, not
   an abort or out-of-bounds access.
5. **Cleanup semantics** — with `store_h=false`, pre-create a cache and verify
   it is not deleted; repeat after a tier-load failure. Expected: no destructive
   cleanup on either path.
6. **Initial-open failure** — make an existing cache unreadable. Expected: an
   error or safe fallback without rebuilding and replacing the file.
7. **Direct I/O portability** — build with the supported Linux and macOS
   configurations, or run a static check that rejects the hardcoded constant.
   Expected: no architecture-specific `O_DIRECT` assumption.
8. **MCP JSON reporting** — add a Rust unit test near
   `rust/crates/qp-mcp-core/src/read.rs` with temporary program sources.
   Expected: `diagonalize_h` reports JSON, while a non-JSON `tools` program does
   not inherit that flag from its module.
9. **Shared-path races** — run two Davidson jobs concurrently with the same
   explicit cache path. Expected: generation checks or unique temporary files
   prevent corruption and row-order errors.
10. **Optional-cache fallback** — use an unwritable cache path. Expected: the
    walk is used and the calculation succeeds instead of aborting.

## Cache-provenance audit checks

- Reuse one explicit cache path across two runs with different
  `mo_integrals_threshold` values and, separately, rotated `mo_coef` at fixed
  determinants. Expected: no stale replay; results agree with `store_h=false`.
  If persistent replay is retained, also test unchanged-input reuse and v4
  rejection.
- Instrument fingerprint construction in a focused build. Expected: zero calls
  for disabled, below-threshold, and outside-Davidson applies, and exactly one
  call across several applies of an eligible Davidson call.
- Run once with explicit `store_h_file`/`store_h_io` values and once with both
  absent. Expected JSON input records contain the explicit values, then `""`
  and `0` respectively.
- Inject a v1 header and force direct-I/O open failure. Expected diagnostics
  name `davidson_keywords/store_h_file` and
  `qp set davidson_keywords store_h_io 0`, and following those controls changes
  behavior as documented.

## Cleanup and I/O audit checks

- With `store_h=false`, pre-create default `.fmtR`, `.part`, and explicit
  `.part` sentinels and verify unchanged contents. Repeat with an enabled store
  and forced tier-attach failure; expect no deletion or rebuild.
- As a non-root user, create an explicit cache with mode `000` and a sentinel
  `.part`. Expected: `store_h: cannot open store file`, no writer-arm or
  `store_h: wrote`, unchanged original and `.part`, and walk completion.
- On x86-64 and aarch64, verify through `fcntl(F_GETFL)` that the direct-open
  helper uses the header’s `O_DIRECT`. On unsupported platforms/filesystems,
  expect an explicit tier diagnostic and walk fallback, not buffered replay or
  a link failure.
- Inject write errors at a payload section and at block-table/header
  finalization using a test-only failing writer/stream. Expected: exit status
  zero, no `STOP 1`, fallback message, no published replacement, walk-equivalent
  results, and no writer retry on later applies. Include padding and close
  errors if the injection seam permits.

11. **Geometry validator** — use synthetic multi-block tables with missing
    blocks, header mutations, wrong `r0/nb`, inconsistent section sizes,
    overlapping/out-of-file offsets, truncated files, and degree-sum
    mismatches. Expected: refusal/rebuild without partial replay. Writer
    controls must fail publication when a block is omitted and pass valid
    blocks retired in a different physical order.
12. **Memory controls** — run the default-path build under restrictive
    `QP_MAXMEM`, fault-inject growth and replay allocation failures, and run
    with `OMP_NUM_THREADS=4` plus `QP_NTHREADS_DAVIDSON=1`. Expected: refusal
    before writer arming, controlled replay failure, actual team-size logging,
    and complete apply vectors equivalent to the walk.
13. **Tracked integration** — `src/davidson/41.store_h.bats` now covers the
    small-fixture stored-H paths, including open-shell Cholesky, direct-I/O and
    concurrent shared-path writers. A hand-written Fortran format-validator
    test remains to be added.

## Additional tracked checks

- JSON input includes `store_h_file` and `store_h_io` with correct types.
- Disabling `store_h` avoids fingerprint construction and its full determinant
  pass.
- Recovery messages contain valid, current commands.
- PR format/version and head references, README, `man/diagonalize_h.1`, and
  `RELEASE_NOTES.org` are updated consistently.
- Regenerated documentation passes `scripts/compilation/check_docs_sync.sh`
  after being committed.

## Test locations

- Rust tests: `rust/crates` and `rust/bins`, especially
  `rust/crates/qp-mcp-core/src/read.rs`.
- Standalone Fortran tests: `plugins/local/tc_scf/tests`, using error-stop
  assertions and the direct compiler commands in `.github/workflows/compilation.yml`.
- Bats integration tests: `tests/bats` and `tests/bats/common.bats.sh`; the
  audit also identified `src/davidson/90.store_h_failure_modes.bats`, discovered
  by `bin/qp_test` under `src`.
