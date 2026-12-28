# QP3 issues #527–#545: review-fix PR

Base: `1da7438f` on `qp3` (rebased 2026-12-28; retains upstream `8d3606a6`
for `pt2_F` provider ordering). Worktree:
`/Users/scemama/OpenCode/tmp/qp3-issues-527-545`. Scope is the inclusive
19-issue range, not only #527/#545.

## Work groups

1. **Cache/PT2 (#527, #528, #530, #533, #545)** — per-state cache reset,
   guarded thread slots and logging, one-time overlap scaling, negative
   thread validation, and 8-byte/inclusive-list budgeted allocation.
2. **ECP (#529, #536)** — declared-rank ECP indexing and Bats coverage.
3. **Davidson/stored-H (#531, #532, #541, #543, #544)** — accumulator
   intents, atomic failure flags, JSON completion, budget checks, and abort
   cleanup.
4. **CIPSI/selection/JSON (#537, #539, #540, #542)** — complete state-fastest
   history, checked capacity arithmetic, whole-configuration cap, and
   consecutive-round convergence publication.
5. **Spin wrappers (#538)** — heap workspace and checked C-int conversions.
6. **Test infrastructure (#534, #535)** — preserve producer failures through
   pipelines and reject nonconverged TC-SCF runs.

## Decisions

- End/begin the neighbourhood phase for each stochastic state after its
  providers and final thread-count calculation.
- Compute each cache request as `8*(npre+1) + 8*(nprefull+1)` in int64;
  reserve with one OpenMP atomic counter and release old/failed reservations.
  Budget or allocation failure skips only the optional store.
- Reject negative `QP_NTHREADS_PT2`; zero retains the safe one-slot behavior.
  Do not clamp oversized teams to hide slot overflow.
- Keep `json_txn_commit(..., converged, ...)`; `commit.complete` is not a
  run-convergence flag.

## Tasks

1. Implement and probe the cache/PT2 group. **Done.**
2. Implement the other groups in their owned files with focused checks.
   **Done.**
3. Rebase onto current `origin/qp3`, retain upstream provider ordering, and
   complete the stock OPT build and focused regressions. **Done.**
4. Complete the approved DEBUG build and production ECP bounds verification
   in `/Users/scemama/OpenCode/tmp/qp3-issues-527-545-debug`. **Done.**
5. Regenerate affected documentation and the AI docs inventory from the fully
   built OPT tree and review the generated diff. **Done; no-diff gate awaits
   the approved commit.**
6. Review tracked and untracked changes, obtain commit approval, commit/push
   `fix/issues-527-545`, and open one PR closing all 19 issues. **Pending.**
7. After green CI and explicit merge approval, merge, delete the PR branch,
   and close #527–#545. **Pending.**

## Verification

- Rebased OPT build, both ECP tests, and H2_1 pass. Stored-H is 10/11: test
  10 sets `n_states=1` on a three-state `oh.ezfio` and fails identically on
  the clean base before stored-H runs. The H2 multiplicity-3 crash is also
  pre-existing on the clean base.
- Two-state cache-off/cache-on A/B with the fixed PT2 seed gives identical
  energies, selected determinants, and JSON history lengths (`shape=[2,6]`,
  12 values per per-state series). Cache, bounds, race, and arithmetic probes
  pass. Fake-producer probes pass for Bats `pipefail` and TC status checks.
- Full TC-SCF Bats cannot start here because the `tc_scf` plugin is not
  installed (`set_tc_keywords_tc_integ_type not found`). Full-suite runs also
  need missing external fixtures; these are environment limitations, not
  evidence of a source regression.
- The initial DEBUG Cu test and the clean DEBUG base both SIGILL in existing
  integration code. Reconfiguring with the same checks but without only
  `-ffpe-trap=zero,overflow` gives a successful DEBUG build and passing ECP
  tests. DEBUG stored-H is also 10/11 with the same pre-existing fixture
  failure in test 10.

## Acceptance checks

Use the existing configured trees; do not run `./configure` unless explicitly
requested. The approved build exception is low-priority `nice -n 19 make -j 8`.

```bash
bash -lc 'cd /Users/scemama/OpenCode/tmp/qp3-issues-527-545 && source quantum_package.rc && nice -n 19 make -j 8'
bash -lc 'cd /Users/scemama/OpenCode/tmp/qp3-issues-527-545 && source quantum_package.rc && qp_test -a'
# Separately approved DEBUG worktree, with -fcheck=all and no FPE trap:
bash -lc 'cd /Users/scemama/OpenCode/tmp/qp3-issues-527-545-debug && source quantum_package.rc && nice -n 19 make -j 8'
bash -lc 'cd /Users/scemama/OpenCode/tmp/qp3-issues-527-545-debug && source quantum_package.rc && bats --verbose-run src/ao_one_e_ints/11.ecp.bats'
git diff --check
# Run after the generated pages are committed:
scripts/compilation/check_docs_sync.sh
```

Expected: build and CI full Bats exit 0; both DEBUG ECP tests pass with
`-fcheck=all`; `git diff --check` exits 0; after commit,
`check_docs_sync.sh` exits 0 and prints `docs/source is in sync.` A stale tree
exits 1 with the regenerated diff. Cache probes must include the 65-thread
case, exact 40-byte boundary, per-state invalidation, and concurrent
reservation. CI must close #527–#545.

## Rejected alternatives

- Generation-keyed cache invalidation: more state to maintain and easier to
  miss an input than a per-state phase reset.
- A critical section around budget checks: workers would serialize; use the
  atomic reservation counter. A critical section is used only for oversized
  diagnostics.
- Keeping the old cache slot allocated during replacement: at full budget it
  needlessly rejects replacements; release it first.
- Fixing only #527/#545: the request explicitly includes the whole range.
- Patching `bin/qp_reset` for BSD `getopt`: out of scope; use GNU `getopt`
  only for the local test run.
- Using the all-electron water fixture or changing `pseudo_lmax` for the ECP
  boundary test: pseudo arrays are absent or incompatible; `test_ecp_ylm`
  tests the boundary directly.
- Using `gfortran_debug.cfg` on arm64: its `-msse4.2` flag is unsupported;
  use the temporary macOS debug configuration.
- Keeping `-ffpe-trap=zero,overflow` in the local DEBUG ECP run: the clean
  base SIGILLs in existing integration code; retain bounds checking but drop
  only that trap for the production verification.
- Redefining `commit.complete` as always true: it has transaction semantics;
  keep it and fix only method convergence computation/publication for #542.
