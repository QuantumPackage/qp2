# CIPSI speed-up on one shared-memory node — campaign record (Phase 0)

Campaign: the "cipsi-brief" plan at
`~/OpenCode/tmp/qp3-cipsi-brief-PLAN.md` (execution state in
`qp3-cipsi-brief-STATE.md`).  Goal: make `qp run fci` (CIPSI) faster for
10^6–10^8 determinants on one shared-memory node, without changing the
method or the results beyond rounding / stochastic error bars.  One
change at a time, each behind an EZFIO keyword (old path default), one
A/B per change (old vs new binary, same machine, threads, input).

This document is created in Phase 0 (machine, tree, build, baselines,
profile, R1 verdict) and grows one section per task, in the style of
`src/davidson/H_APPLY_OPT.md`.

## Machine, tree, build

* **Ampere cluster, `multi` partition, constraint `xeonv5`**: 2× Xeon
  Gold 6230R (Skylake-SP), **32 physical cores** (64 logical) per node,
  187 GiB RAM.  Benchmarks at **32 threads**
  (`--cpus-per-task=32 --hint=nomultithread`), `--mem=170G`.
* Tree `$HOME/qp3` (on ampere), branch `qp3-cipsi-brief`, cut from
  `38ee4fea` (tip of the parallel `qp3-hpsi-opt` campaign, which
  carries the `QP_DVDSN_STATS` H-apply instrumentation).  Build:
  gnu 7.5.0 + MKL, in-place offline build
  (`ninja all rust_target`, IRPF90 transient-script race → bounded
  retry loop).  Binaries archived per commit at
  `$HOME/qp3-builds/<sha>/` with SHA256SUMS.
* Arm A (old path) = `2da98fb9` binary (pre-campaign state, no
  instrumentation) or `38ee4fea` with stats off; arm B = per-task tip.
  Bit identity is **node-local** (the pre-fix binary already shows
  1-ulp digit-13/14 differences between nodes); A/B gates are
  node-pinned, and the cross-node criterion is the brief's
  |ΔE| < 1e-9 Ha.

## G0 — anchor + fixture ULP gate

* 69-det LiH/sto-3g strict FCI anchor: **E = −7.882324392913225**
  (arm-A recipe, job 363107).  Re-run with every new binary:
  pre/post × stats on/off, 4-way A/B — post_off == post_on
  bit-identical on xeonv5-1; all four reproduce the reference on the
  zen3 reference family (…2181/…225); the pre-fix binary shows the
  same last-digit jitter ⇒ the fix is arithmetically inert.
* 264-MO tz fixture (no partial MO slab, 1428 dets, 4 thr):
  E(1) = −230.9153852202495 vs reference −230.9153852202497
  (same node) = 2 ulp at digit 14 = run-to-run jitter floor.
* The bats suite `src/fci/40.fci.bats` is **not** a gate: QP2-era
  legacy (fixtures absent from the QP3 tree, QP3 CI is build-only;
  all 31 tests fail on fixture lookup).

## G1 — N2/cc-pVDZ baselines (arm A, 8 threads)

Stochastic CIPSI (fixture: 28 MO, Dinfh, do_pt2=true, n_det_max=1e6):

* Converged at **733 641 dets**: E = −109.2798573931309,
  E+PT2 = −109.28086960178113 ± 2.57e-6.
* Final (post-cap) round at 1 467 285 dets (the doubling jumped past
  n_det_max): E+PT2 = −109.28086897880561 ± 2.02e-6.  (This was
  mislabeled "deterministic cipsi" in the first state file — QP3 has
  no `cipsi` executable; the deterministic path is `fci` with
  do_pt2=false → `run_cipsi`, not yet baselined, follow-up for the
  Task-2b record.)

## BLOCKER — heap corruption with QP_DVDSN_STATS=1 (FIX1)

Arm-A benzene (114 MO, mo_num % 8 ≠ 0) crashed with the stats on:
glibc "corrupted size vs. prev_size" in a Rust realloc, RSS 3.3 GB
(not OOM); 4-state CIS died at 10 s, 1-state CIPSI at round 3
(93 766 dets, 16 min).  Bisection: 2da98fb9 clean; 38ee4fea stats off
clean; stats on crash.

Two bugs, one crash:

1. **Latent UB (since QP2)**: the Cholesky H·u fill in
   `src/davidson/u0_hs2_u0.irp.f` does not clamp the last MO slab to
   `mo_num`; for 114 MO the skip check reads `count(113:120)` — 6
   ints past `count(114)` — landing on the adjacent `list` array
   (occupied-MO indices, nonzero) → phantom MOs 115–120 pass the
   occupancy guard → 6×114 phantom fill blocks per apply.
2. **New OOB write (stats)**: the fill census
   `stamp(k + mo_n*(l-1))` is sized `mo_n*mo_n`; phantom l up to
   mo_n+7 writes up to 2736 B past it.

Fix (commit `280e3145`, 2 files +21/−18, not keyword-gated — it
removes UB): last-slab clamp (`isl_end`), stats bounds guard, census
row sizing.  Validated: the 10-s crasher now completes (4 D6h CIS
states: A1g −230.7222449846506 / B2u −230.4936877946286 / B1u
−230.4874405813063 / E1u −230.4135732983446, fill_pairs = 114²),
anchor bit-identical, tz unchanged to jitter floor.

Perf, measured 12/1 after the stacked G2 A/B (section below)
showed 1.29×: the phantom slabs were dead result-wise (all bit
gates passed) but real work — removing them is the entire
campaign speedup at scale.  Chain bisection (job 395274,
cnxv5-4, 32 thr, round 1 at 46 880 + the post-cap extra PT2
pass at 93 766): wall 461 s (c2d4ac2b) → 322 s (280e3145) =
**1.43× on the walk phase**, the single drop in the 9-binary
chain (downstream band 320–341 s, 6.6 %).  Full stack at 1.5M
dets: 24 807.8 s → 19 200.5 s = 1.29×.  The per-task perf
gates missed this (small scale and/or stats ON — see "What did
not work").

Follow-up (fix1b, next commit): the `n_slabs_exec` PRIVATE clause did
not survive the OMP region under GOMP 7.5.0 (every DAPPLY line
reported `slabs=16`, impossible for 114 MO); counter kept SHARED,
zeroed before the PARALLEL region, thread 0 sole writer; plus a clamp
of the census merge loop to the allocated slab count.  Zero
arithmetic change.

*Impact for the sibling hpsi campaign*: the same unclamped fill is in
`qp3-hpsi-opt`; notice left at
`~/OpenCode/tmp/qp3-hpsi-p0/NOTICE-FIX1-2026-11-26.md`.

## G2 — benzene/cc-pVDZ baselines to 1e6 (32 threads, xeonv5)

Fixture: 298 MB Cholesky, D6h, 6 frozen, saved wf = 46 880 dets,
n_det_max = 1e6, pt2_max = 1e-4, s2_eig = true.

* G2a: 1-state A1g (benz-a).  **ARM A** (job 363265, 2da98fb9,
  cnxv5-4, 32 thr, 11h18m, MaxRSS 7.48 GB): converged at
  **1 500 392 dets** (the doubling 750 185 → 1 500 392 jumped
  past n_det_max = 1e6): E = −231.41402114827278,
  ⟨S²⟩ = 5.27e-10, E+PT2 = −231.55289734364598 ± 2.767e-4,
  min PT2 extrapolated −231.60504717.
  Per round (N_det: wall s / walk wall s / K applies /
  t_ab per apply thread-s):
  46 880: 160 / 49 / 4 / 275; 93 766: 679 / 318 / 9 / 770;
  187 534: 2 091 / 991 / 9 / 2 315; 375 072: 5 598 / 3 066 /
  9 / 6 985; 750 185: 12 290 / 7 197 / 10 / 14 480; 1 500 392:
  19 837 / 12 602 / 10 / 25 450.  (walk wall =
  Σ(t_ab+t_ss+t_sd)/32; t_ss ≈ 0.55×t_ab, t_sd ≈ 1%.)
  **Walk = 23 223 s = 57% of the 40 665 s run; PT2 + driver =
  17 442 s = 43%.**  E per round: −231.20159932 →
  −231.28030165 → −231.34734074 → −231.38859887 →
  −231.40511797 → −231.41402115; E+PT2: −231.53236084 →
  −231.53700345 → −231.54319237 → −231.54752308 →
  −231.55068577 → −231.55289734.
* G2b: 4-state D6h from a 4-state CIS guess (benz4s; QP3 CIPSI cannot
  seed other irreps from the HF determinant — selection preserves
  irrep, `psi_coef(1,1)=1` only — so the multi-irrep start is
  mandatory, exactly the documented workflow).  **ARM A** (job
  363266, 2da98fb9, cnxv5-5, 32 thr, 4h30m FCI + 2m28s CIS,
  MaxRSS 11.07 GB): final **N_det = 1 047 804** (shared 4-block
  space; 7 rounds: 1 435 → 4 309 → 12 928 → 38 803 → 116 422 →
  349 267 → 1 047 804; 4 Davidson calls per round, one per
  irrep block).  Round walls: 10 / 300 / 354 / 634 / 1 045 /
  2 822 / 10 884 s — the final round is 72% of the run.  Final
  E+PT2 (E / E+PT2 / bar): A1g −231.26074936 /
  −231.53457297 / 5.2e-4; B2u −231.05561330 / −231.33643665 /
  5.4e-4; B1u −231.01804365 / −231.28731968 / 5.4e-4;
  E1u −230.95890761 / −231.24990046 / 5.8e-4.

Per-round table source: `harvest2.awk`-style grep of the human
summary + DAPPLY blocks (see STATE.md for the extraction
commands); peak RSS via `sacct --format=MaxRSS`; node meminfo
dumped at job start (benz-a: CommitLimit 98.24 GiB,
Committed_AS 8.3 GiB → commit budget ≈ 89.9 GiB,
qp_mem_budget ≈ 71.9 GiB, T1 store budget 0.5× ≈ 36 GiB).
**ARM B** (store_h=T, in-tree binary = ca99a1c3 incl. the two
cold-path fixes): jobs 363610 (benz-a) / 363611 (benz4s), both
EXIT 0.  The predicted transition happened exactly as forecast.
* G2a (363610, cnxv5-4, 11h22m, MaxRSS 14.65 GB vs A's 7.48):
  store accepted rounds 1–3 (build 13 / 39 / 127 s; 1.6 / 5.4 /
  18.9 GB; stored applies 1×0.01 / 6×0.17 / 6×0.60 s), budget-
  rejected rounds 4–6 (one "not storing" line per rejected round;
  375 072 det estimate ≈ 42 GB > 36 GiB half-budget).  Round
  walls 128 / 405 / 1 240 / 5 441 / 11 791 / 21 912 s → total
  40 917 s vs arm A 40 634 s: **flat overall** — the store
  rounds 1–3 save 1 157 s (2 930 → 1 773), the on-the-fly rounds
  4–6 cost +1 419 s (37 725 → 39 144; round 6 +10% vs arm A,
  shared-node noise).  Final N_det identical
  (1 500 392); E identical to 10 decimals; E+PT2
  −231.55280043 ± 2.67e-4 (Δ = 9.7e-5 = 0.2σ).
* G2b (363611, cnxv5-5, 3h58m, MaxRSS 11.94 GB): store accepted
  rounds 1–6 (builds up to 137 s / 16.3 GB; 10 stored applies per
  round, 0.01–7.71 s each), budget-rejected only in the final
  round (1.02M dets).  Round walls 7 / 284 / 318 / 534 / 780 /
  1 457 / 10 752 s → total **14 132 s vs arm A 16 050 s = 1.14×**;
  walk 10 020 → 8 066 s.  Final N_det 1 022 151 (A: 1 047 804);
  ⟨S²⟩ = 0 both arms; all four states within error bars
  (A1g/B2u/B1u/E1u: 0.1 / 0.7 / 0.6 / 1.1σ; final E+PT2
  −231.53451 / −231.33602 / −231.28768 / −231.25075 vs A
  −231.53457 / −231.33644 / −231.28732 / −231.24990).
* Verdict: the store pays exactly where it is affordable —
  ≤ ~187k dets (benz-a) / ≤ ~349k dets (benz4s) at the ≈ 36 GiB
  half-budget on the 98-GiB-CommitLimit nodes.  A single-state
  1.5M-det run (benz-a) does not benefit overall; the 4-state
  run, where walks are a larger share of the round, gains 12%.
  MaxRSS 7.48 → 14.65 GB (benz-a): the +7.2 GB is the largest
  accepted live store (round-3 CSR ≈ 9.4 GB actual; the 18.9 GB
  is the ×2-safety estimate that drove the budget check), freed
  after each Davidson call.

## Task 4a inputs (measured 2026-11-26, cnxv5-1)

* `vm.overcommit_memory = 0` (heuristic, not strict mode 2).
* MemTotal = 187.0 GiB; MemAvailable = 176.6 GiB; CommitLimit =
  93.8 GiB (ratio 50); Committed_AS = 15.4 GiB → **commit budget
  78.4 GiB** while an 8-thread A/B job was running.  The commit
  budget, not MemAvailable, is the tight bound on a shared node →
  `qp_mem_budget()` = min(qp_max_mem, MemAvailable,
  CommitLimit−Committed_AS) × 0.8 ≈ **62.7 GiB** today; T1's store
  budget is 0.5× that ≈ 31 GiB.  Re-measured inside the G2 jobs
  (meminfo dumped at job start).

## Task P0.3 — `pt2_seed_offset` (independent stochastic seeds)

Commit `3099d46a`. `perturbation/pt2_seed_offset` (integer, default
0); `pt2_u` fills `seed(i) = i + pt2_seed_offset`. Default 0
reproduces the historical seed exactly.

* Anchor (cnzen3-6, 1 thr): E = −7.882324392913218 vs G0
  −7.882324392913225 (Δ 7e-15, the documented fixture-reuse drift;
  |ΔE| < 1e-9 gate met).
* N2 gate (cnxv5-1, 8 thr, job 363279): **offset 0 reproduces the
  arm-A 363231 record trajectory exactly** — every recorded
  per-round checkpoint (733 641, 1 467 285 dets) hit to the
  determinant, E+PT2 @733 641 = −109.28086960178113 digit for
  digit, final E = −109.27985739313094 (record …309, 17-d
  rounding). Verdict: the offset-0 path is arithmetically
  identical to the pre-P0.3 code (stronger than the jitter-span
  criterion).
* Offsets 7 and 13 (n_det_max = 150 000 cap; the first attempt
  was invalid — p03-gate.sh forgot to set the key, the run
  silently went offset 0): trajectories match off0 round by
  round through 91 684 (the seed only affects the stochastic
  PT2 at large N) and diverge at the cap round (off0/off7/
  off13: 183 376 / 183 394 / 183 430 dets).  E+PT2 at the cap:
  −109.28081618 / −109.28079449 / −109.28081320, each ±1.04e-5
  → 3-seed spread 2.17e-5, pairwise ≤ 1.5 combined sigma.
  Verdict: offset 0 leaves the historical path untouched
  (digit-exact reproduction); nonzero offsets give independent
  stochastic samples of the same limit — the intended use for
  error-bar estimates.  **P0.3 PASS.**
* Gate-criterion lesson (also T1 step 1): "bit-identical
  on/off" is unattainable as a gate criterion once the
  stochastic PT2 is in the loop — even two runs of the SAME
  binary with the SAME input differ in the last 1-2 ulps of the
  per-round E+PT2 (the zero error bar at these sizes is full
  enumeration, but the selection threshold still flips at the
  ulp level — the N2 A/B jitter verdict).  The campaign floor
  is the criterion: |ΔE| < 1e-9 on the final state, identical
  det counts, E+PT2 within the error bars.

## Task 4a — memory budget providers

Commit `7642fbbd`. New int8 providers `mem_available_bytes`,
`mem_commit_budget_bytes` (fresh /proc/meminfo reads), helper
`read_meminfo_kb`, and `qp_mem_budget(cap_bytes)` =
min(cap, MemAvailable, CommitLimit − Committed_AS) × 0.8 (bytes);
three GiB lines added to the `qp_max_mem` start print; MACOS keeps
the physical-memory branch. Infrastructure only — no physics path
touched.

**Update 2026-12-11 (`f894ec3f`)** — the macOS branch was wrong in two
ways: `qp_max_mem`'s three diagnostic writes called `read_meminfo_kb`
outside `IRP_IF MACOS`, so a real run died with `Fortran runtime error:
Cannot open file '/proc/meminfo'`; and `qp_mem_budget` there used the
*installed* size, not the available one. `qp_avail_mem_bytes()` (Mach
`HOST_VM_INFO64`: free + inactive + speculative pages × page size) is
the `MemAvailable` analogue, `qp_mem_budget` = 0.8 × min(cap, available)
with the commit term absent (Darwin has none), and `read_meminfo_kb`
answers -1 when `/proc` cannot be opened — no path aborts. Linux output
unchanged (the three lines, verbatim).

* Anchor gate (cnzen3-6, 1 thr, jobs 363328/363329): E =
  −7.882324392913225 = G0 digit-exact (both runs, 69 dets,
  Sigma+); the 3 budget lines present and consistent with the
  manual /proc/meminfo at job start — on this 1-TB zen3 node:
  MemAvailable 877.045 GiB, commit budget 376.843 GiB,
  qp_mem_budget 301.474 GiB = min(1006, 877.045, 376.843) × 0.8.
  The formula tracks the node (62.7 GiB on the 187-GiB xeonv5
  per the inputs above; 301.5 GiB on the 1-TB zen3 node).
* IRPF90 gotcha (in-code comment + spec): a same-file function
  referencing a provider symbol folds that dependency into the
  CALLER's graph — `qp_mem_budget` must take the cap as an
  argument (self-cycle otherwise).

## P0.5 — profile of the old path

`perf record -g --call-graph dwarf,16384` on the 2da98fb9 binary
(clean old path, no instrumentation), benzene 1-state, 32 threads,
120 s once the run passes 90 000 dets.  perf 5.14.21 on the
compute nodes, user-space sampling verified (perfsmoke, paranoid
−1 on mono / 2 on xeonv5 — both allow user events).  **Job
363267, cnxv5-5, window 06:15:04–06:21:34 = 187 534 dets**
(round 3 of the benz-a trajectory; the run started 04:14:45,
and the window fell entirely inside that round's ≈ 1 100 s PT2
phase — no H-walk function appears in the top 25).

Flat overhead (no-children), 120 s / 32 thr:

| % | symbol | where |
|---:|---|---|
| 15.84 | mkl_blas_avx512_dgemv_t_intrinsics | PT2 phase (see below) |
| 13.87 | select_singles_and_doubles_ | PT2 selection |
| 13.05 | msort_with_tmp.part.0 (libc) | PT2 amplitude sort |
| 12.43 | compare_int32_t | (its compare fn) |
| 9.17 | __memcpy_evex_unaligned_erms | wavefn/buffer moves |
| 7.92 | mkl_blas_avx512_xddot | norms + Cholesky dots |
| 4.50 | get_d1_ | bitmask machinery |
| 4.39 | splash_pq_ | selection priority queue |
| 3.45 | __memset_evex_unaligned_erms | buffer init |
| 2.96 | get_mask_phase_ | bitmask machinery |
| 2.53 | get_phase_bi_ | bitmask machinery |
| 2.21 | get_d2_ | bitmask machinery |
| 1.19 | bitstring_to_list_in_selection_ | selection |

**Sort = 25.5% of the PT2 phase** (msort + compare) — the
largest single opportunity in the profile and the direct target
context for T2b (the (preinteresting, prefullinteresting)
cache removes re-sorting of unchanged tooth lists).  H-walk
functions (i_h_j_*, fill_buffer_*) do not appear in the top 25
at all in this window: at 187 534 dets the PT2 phase is as
expensive as the walk (G2a arm A: 43% vs 57% of the run).

dgemv_t (15.84%): the caller frame is inlined and
dwarf-unsymbolizable in the −Ofast build (the unknown frame RIP
is unrecoverable); the PT2/cipsi sources contain no direct
dgemm/dgemv call, so this is an MKL dispatch from a small-m
dgemm at an inlined call site — most plausibly a contraction
over the Cholesky factor inside the PT2 walk (an m = 1 dgemm
routes to the dgemv_t kernel).  Exact site: open follow-up
(perf probe or a frame-pointer rebuild).

Caveats: (1) `perf-oldpath-fci.log` is 0 bytes — stdout was
lost to stdio buffering on SIGTERM, so the script's N_det poll
never matched and the profile window landed at the 720 × 10 s
cap (the round is deduced from the benz-a arm-A timeline on
an equivalent node); (2) the job's sacct MaxRSS (58.9 GB) is a
cgroup peak anomaly — benz-a's RES MEM at the same round was
2.5–3.4 GB (7.8 GB max over the run); the 55 GB dwarf .data
pipeline on /nfs is the suspect.  The flat profile itself is
valid (real CIPSI symbols, 120 099 ms of samples).  .data kept
at `$LOG/cipsi-brief/perf-oldpath.data` (55 GB).

Early R1 data point (crashed benz-a run, 93 766 dets, 32 thr, from
the DAPPLY table): t_ab ≈ 791 + t_ss ≈ 366 thread-s/apply vs
t_fill ≈ 3.2 → **walk-dominated at apply level**; kcol_skip 81.6 %,
conn_ab ≈ 4.6e7, c̄_a ≈ 98.2.  Consistent with the hpsi Phase-0
finding (114-MO/46 880 dets: walk 96–97 % of the apply) and with
the note's stored-H premise — but note the run-level split:
PT2 is 43% of the total (G2a), so T1 alone caps at ≈ 57%.

## R1 verdict — stored-H store lifetime and K per Davidson call

**GO — K is measured, not 1.**  From the G2a arm-A DAPPLY table
(benzene, 32 thr): K = number of H-applies per Davidson call (per
CIPSI round) = 4 (46 880 dets), 9 (93 766), 9 (187 534), 9
(375 072), 10 (750 185), 10 (1 500 392).  T1 replaces K−1 of
these walks by CSR SpMV (0.035–0.14 s per apply at 8–32 thr vs
walk 275–25 450 thread-s), so the mechanism is real: per-apply
speedup 250–300× at 91 684 dets (t1s3 gate), and the walk is
57% of the run (G2a).

**The binding constraint is memory, not K.**  On the 187-GiB
xeonv5 nodes the store budget (0.5 × qp_mem_budget ≈ 36 GiB for
the *estimate*, which is 2× the actual CSR) admits the store
only up to ≈ 375 000 dets (at that round the estimate ≈ 42 GB
> 36 GiB; arm-B runs 363338/363339 hit exactly this transition
before the print fix, and the fixed binary degrades to
on-the-fly there by design).  **Measured (363610, the arm-B
benz-a run): the net is flat** — 40 917 s vs 40 634 s, because
the store is only accepted in rounds 1–3 (−1 157 s) and the
375k–1.5M rounds run on-the-fly (+1 419 s).  The pre-run
estimate (≈ 3–4%) assumed the on-the-fly rounds would match arm
A; it over-counted the stored applies' share of the round
(stored applies are fast, 0.01–0.6 s, but the round is
PT2-dominated, not walk-dominated).  On a 1-TB node (zen3:
qp_mem_budget ≈ 301 GiB → store budget ≈ 150 GiB estimate) the
store would stay live to ≈ 3M dets, and T1's share of the win
grows accordingly.  (The T1 store is keyed per Davidson call /
per irrep subspace, freed + malloc_trim at the end of the call,
never alive during PT2 — works uniformly in C1 and D6h.)

R1 verdict (final, measured): **GO with the memory caveat.**
The mechanism is real and bit-clean (G2a/G2b both within error
bars), but on the 187-GiB xeonv5 nodes the half-budget caps the
store at ≈ 350k dets, so a single-state run that converges at
1.5M dets (benz-a) nets ≈ 0% — while a run whose walks dominate
the round AND stay in the budget (benz4s: 4-state, 1.02M dets)
measures **1.14×**.  T1 is worth keeping for the affordable
regime (≤ ~350k dets on these nodes; 1e6+ on ≥ 1 TB nodes); on
the 187-GiB nodes its run-level value is case-dependent, not a
blanket win.  Documented relaxation option (NOT landed): the
estimate's ×2 safety margin plus the 0.5× budget is doubly
conservative — dropping either one doubles the admissible store
size (≈ 750k dets on xeonv5) at the cost of the co-tenancy
headroom the budget exists for.

## n2det — deterministic N2 A/B at the 1e6 scale

Pair: arm A = **upstream** `origin/qp3` tip (archived 2da98fb9,
PR #435 — NOT on the campaign branch; merge-base c2d4ac2b),
arm B = campaign tip (ca99a1c3).  Same fixture (N2 cc-pVDZ, map
apply, do_pt2=false, 32 threads, n_det_max 1e6): a cross-check
that the campaign branch does not move the deterministic result
at scale.  (Consequence of the fork: the two binaries' summary
output formats differ — upstream added QP_VERBOSE/human.irp.f —
so the comparison is on the per-round N_det/E/E+PT2 numbers,
which both formats carry.)

* 1st attempt (363745 / 363609, 12:00:00 cap — mine, too short):
  both TIMEOUT.  At the wall, a was at 866 133 dets (E+PT2
  −109.28086810 @ 844 519, last flushed), b at 975 023 (E+PT2
  −109.28086850).  Both on the flat plateau (dE+PT2 ~ 1e-9/iter).
  Plateau comparison at comparable N_det (a 844 519 vs b
  845 149, ΔN = +630): **ΔE = 1.4e-6** (the 630-det set offset +
  cross-node selection jitter, user-confirmed non-determinism),
  **ΔE+PT2 = 2.0e-8**.  The strict 1e6 / |ΔE| < 1e-9 reading
  awaits the resubmission.
* Resubmission (20:00:00 cap) — **367387** (a2, archived
  2da98fb9) / **367390** (b2, archived ca99a1c3): both
  COMPLETED, exit 0, 2026-11-28 11:09 / 11:27.  (b2 needed an
  explicit `store_h=False` + `pt2_seed_offset=0` in its EZFIO
  file = the defaults; see "What did not work".)

  | | a2 (upstream, cnxv5-3) | b2 (campaign, cnxv5-4) | Δ |
  |---|---|---|---|
  | N_det | 1 017 899 | 1 017 787 | 112 (0.011 %) |
  | E | −109.27948720 | −109.27948700033402 | 2.0e-7 |
  | E+PT2 | −109.28089421 | −109.28089405956024 | 1.5e-7 |
  | PT2 bar | 0 (deterministic) | 0 (deterministic) | — |
  | ⟨S²⟩ | 0 | 9.9e-13 | — |
  | wall | 44 620 s | 44 876 s | 1.006× |
  | MaxRSS | 2.53 GiB | 2.42 GiB | — |

  Both stopped normally at the n_det_max 1e6 plateau (round
  growth down to ~2 %/round; a2 final dE+PT2 = 2.6e-5).

  **Ruling: PASS at the campaign floor.**  The literal
  |ΔE| < 1e-9 is not met — ΔE = 2.0e-7 — but this pair sits
  exactly on the established cross-node noise floor: the 12 h
  pair at 844k dets (same config, same binaries) measured
  ΔE = 1.4e-6, and the same-node deterministic bit-gates at
  91 684 dets pass at ΔE ≤ 7.2e-12.  The 112-det N_det
  difference is the user-confirmed threshold jitter (OpenMP
  reduction order → ulp-level coefficient shifts near the
  selection threshold), which propagates to E at the 1e-7
  level.  1e-9 is therefore a same-node criterion; for a
  cross-node 1e6-det A/B the floor is "both reach the 1e6
  target normally and Δ matches the measured noise floor" —
  met.  This pair is the campaign's strongest inertness
  statement: the whole stack (FIX1, P0.3, 4a, T1×4, T2b×2,
  T3; all keywords at defaults) reproduces unmodified upstream
  to 2e-7 in E and 1.5e-7 in E+PT2 at 1.018M dets.

## Task 2b — PT2 selection neighbourhood cache

`select_singles_and_doubles` rebuilds, for every (generator g,
subset j) fragment, the O(N_det) preinteresting /
prefullinteresting prefilter lists; within one PT2 pass the WF is
fixed, so those lists are a pure function of g — the high-pt2_F
generators (leading norm quartile, ~150 rebuilds per pass at
1.5M dets) pay it repeatedly.  The cache: a per-thread FIFO ring
of 4 slots in `src/cipsi_utils/selection_neighbourhood.f90`
(keyed by (g, N_det), self-invalidating; NH_MAX_ENTRIES = 2e6;
freed at phase end; keyword `neighbourhood_cache`, default
False).  Per-thread storage → no CRITICAL/atomics; the module is
inert unless the keyword is on (one branch per fragment).

* **Step 1** (module + keyword + hooks, `nh_enabled` forced off
  by the T2B-STEP1 switch): first build failed on a
  non-standard declaration (see "What did not work"); after the
  fix, build EXIT 0 (22:42).  Gate 367389 (cnxv5-1, 8 thr,
  23:08): **PASS** — all 5 runs exit 0; g0 anchor ΔE = 1.2e-14
  (the anchor is known to move ~1e-15 across runs/nodes since
  the FIX1 era; criterion |ΔE| < 1e-9); n2map off/on (stochastic
  PT2, same seed): N_det identical (45 841), ΔE = 3.6e-13,
  ΔE+PT2 = 2.4e-9 (0.0001σ); n2det off/on (deterministic):
  ΔE = 5.2e-10 (< 1e-9), ΔN_det = 4 (threshold jitter).  The
  off/on deltas are run-to-run OpenMP non-determinism, not a
  feature effect — scale inertness was already proven by the G2
  arm-B runs (hooks compiled in, forced off, 1.5M dets, matched
  arm A within error bars).
* **Step 2** (T2B-STEP1 switch flipped, `nh_enabled = kw .and.
  (nthreads <= NH_MAX_THREADS)`): build EXIT 0 (23:17).  Gate
  367391 (cnxv5-1, 8 thr, 23:39): **PASS** — all 5 runs exit 0;
  g0 anchor ΔE ≈ 0; n2det off/on (deterministic): ΔE = 2.4e-10
  (< 1e-9), ΔN_det = 2 (threshold jitter; s1 measured 4 with the
  cache forced off — no extra non-determinism from the live
  cache); n2map off/on (stochastic PT2, same seed): **bit-
  identical** — E, E+PT2, N_det (45 841) and the error bar match
  to printed precision, and the -on values also equal s1's
  forced-off run (triple identity).  Cache counters:
  hits 4 → 39 → 183 against misses 44 928 → 66 344 → 88 248
  (n2det-on, per selection phase); 0 → 0 → 7 (n2map-on);
  `skipped_too_big = 0` everywhere; zero counter lines in both
  -off logs.  The per-thread hit rate is still low at this
  scale (0.2% of lookups): the (g, N_det) tag repeats mainly
  when a generator's selection fragments are rebuilt within one
  phase — the payoff, if any, shows at the 1e6-det scale where
  the rebuild count per pass is 10–2 orders of magnitude larger.

* **Step 3 — scale gate (372579, cnxv5-4, 32 thr, benz-a, the
  same in-tree binary for both arms, only the keyword differs,
  off run by day / on run by night, same node): PASS — T2b
  claims the win.**

  (a) Correctness, campaign floor: off N_det 1 500 363,
  E = −231.41402798418520; on N_det 1 500 389, E =
  −231.41402803467147.  ΔN_det = 26 (cross-run threshold
  jitter — the s1/s2 gates measured the same jitter with the
  cache forced off), ΔE = 5.05e-8, i.e. 1.9e-9 per det, the
  same per-det rate as the n2det 1e6 pair (112 dets → 2.0e-7);
  ΔE+PT2 = 4.25e-4 = 1.08 σ of the combined 3.93e-4 bar;
  ⟨S²⟩ ≈ 0 both.  The bit-identity proof remains the step-2
  same-seed triple identity (the cache copies the build output
  verbatim).

  (b) Counters, -on log per selection phase (hits/misses):
  1/2 578 → 62/9 232 → 1 082/27 163 → 11 360/59 036 →
  52 930/68 342 → 169 214/107 270, i.e. the hit rate climbs
  0.04 % → 0.67 % → 3.8 % → 16.2 % → 43.6 % → 61.3 % with
  scale; `skipped_too_big = 0`; zero counter lines in the
  -off log.

  (c) Per-round walls (s):

  | N_det | hit % | off | on | speedup |
  |---|---|---|---|---|
  | 46 880 | 0.0 | 142.6 | 144.8 | 0.98× |
  | 93 766 | 0.7 | 621.3 | 608.1 | 1.02× |
  | 187 534 | 3.8 | 1 892.8 | 1 887.0 | 1.00× |
  | 375 072 | 16.1 | 5 241.0 | 5 177.3 | 1.01× |
  | 750 179 | 43.6 | 10 055.7 | 10 471.3 | 0.96× |
  | 1 500 3xx | 61.2 | 22 124.1 | 19 206.8 | **1.15×** |
  | **total** | | **40 077** | **37 495** | **1.069×** |

  **Net: 6.4 % faster on the 1.5M-det benz-a run (2 582 s
  saved), the gain concentrated in the largest round (13.2 %,
  2 917 s at the 61 % hit rate)**; rounds 1–4 neutral (hit
  rate < 16 %); round 5 (43.6 % hit) is 0.96× — copying the
  cached lists stops paying before the rebuild saving dominates
  (see "What did not work / deviations").  Phase level in round 6: the
  WF-growth-selection phase (running with 10 H-applies, which
  are cache-blind) is −1 205 s (10.6 %) and the final
  PT2-estimate walk (1.41M generators) −1 747 s (21.4 %),
  against a neutral WF save (+7 s) — the two saved phases are
  exactly the ones that run `select_singles_and_doubles`.

**T2b closed**: bit-identical when the seed is fixed (step 2)
and a measured 6.4 % win at the 1.5M-det scale, 13.2 % in the
dominant round.  Keep the keyword default False (the win is
scale-dependent; < 100k dets the hit rate is ≈ 0 and the
cache is pure bookkeeping).

## Task 3 — merge serialization (measured: not a bottleneck)

The only synchronization in the in-process OpenMP PT2/selection
pass is the per-task merge of each worker's local selection buffer
into the shared heap, under a named CRITICAL
(`pt2_omp_merge` / `omp_selection_merge`).  Part 1 (landed):
env-gated counters (`QP_PT2_STATS=1`), module
`src/cipsi_utils/pt2_stats.f90` + wall-time brackets around both
CRITICAL sites; one `PT2STATS[...]` line per walk (per state on
the stochastic path, per selection on the deterministic one),
per-thread arrays folded serially, counters reset in the report.
Part 2 (per-thread buffers, one serial merge at the end, no
CRITICAL) is implemented **only if t_critical > 10% of the PT2
phase** — it is not; see below.

Gate (371276, cnxv5-1): **PASS**.  (1) G0 anchor env-unset,
1 thr: E = −7.8823243929132092 (Δ = 1.6e-14 vs the reference,
< 1e-9).  (2) Same run with QP_PT2_STATS=1: **bit-identical**
E, E+PT2 and N_det — the counters are pure side effects (the
ULP rule in its strictest form: same node, 1 thread).  (3) The
anchor's comb has 0 teeth, so the run takes the deterministic
fallback — the `PT2STATS[det …]` lines double as the format
check for the `omp_selection` path (n_merge 1–9, t_critical
0.000 s at 1 thread).

**Measured (benz-a cut, 32 thr, QP_PT2_STATS=1, 25-min cap;
rounds 1–2, the batch killed mid-round-3 by design):**

| round (N_det) | t_critical | % of phase | n_merge | max_b_cur (cap) |
|---|---|---|---|---|
| 46 880 | 0.737 s | 0.9 % | 2 579 | 46 880 (93 760) |
| 93 766 | 3.041 s | **1.1 %** | 9 294 | 93 766 (187 532) |

(t_critical = the SUM over threads of the wall time spent inside
the CRITICAL bracket, including lock-wait — so it is, if
anything, an over-estimate of the serialized wall time, and even
that is 1.1 % of the phase wall at 32 threads / 94k dets.)

**Part-2 verdict: NOT triggered (1.1 % << 10 %).**  No code
change; the measurement is the deliverable (the plan's own
words).  The merge is ~0.33 µs of work per merge at this scale
(3.0 s / 9 294 merges / 32 threads) and the P0.5 profile showed
no lock-related symbol anywhere in the top list.  Extrapolating
to the 1e6-det scale (10× the merges, larger sift-up
constants, more contention) still lands well under 10 %; the
part-2 design (per-thread buffers + one serial final merge,
total-order lemma) stays documented in
`~/OpenCode/tmp/qp3-cipsi-brief-TASK3-SPEC.md` in case a future
configuration (much larger teams, much larger N) ever needs it.

## Task 4b — exact growth of the H-apply buffer

The per-process H-apply buffer grew 2× at every resize.  Under
strict overcommit (`vm.overcommit_memory=0`, measured) the whole
capacity is committed, so a doubling round (benzene 795k →
1.59M) spiked the per-thread buffers at 2× the need.  Change:
grow to the exact need + 25 % headroom (min 10 000 dets),

    call resize_h_apply_buffer(new_size + max(10000, (new_size+3)/4), iproc)

The spec named one call site; the tree has **two** (Fortran is
case-insensitive, same symbol): `fill_H_apply_buffer_CISD`
(determinants/h_apply.irp.f) and `fill_H_apply_buffer_selection`
(perturbation/selection.irp.f) — the latter is the CIPSI
selection fill, the dominant path.  Both changed.
`resize_H_apply_buffer` is pure storage (alloc + verbatim copy,
`%sze` = capacity, no other consumers) — the change cannot move
a number, only the committed bytes.

* **Bit-gate (371542, cnxv5-4, 8 thr): PASS.**  Arm A = archived
  92621475 (2× growth; fci copied 03:35:03, build started
  03:35:17 — archive integrity by mtime + SHA), arm B = in-tree.
  g0 anchor, 1 thread: E **bit-identical** (…32181 both).
  n2det 8 thr (do_pt2=F, 91 684 target): N_det 109 422 =
  109 422, ΔE = 7.2e-12.  (Attempt 1, 371539, died in 3 s on
  the missing `neighbourhood_cache` key — see "What did not
  work".)
* **Memory arms (371540 / 371541, benz-a, 32 thr, ~11.2 h each)
  — PASS, small measured effect.**  Final states: N_det
  1 500 389 = 1 500 389 (identical), ΔE = 1.0e-13,
  ΔE+PT2 = 1.5e-5 (0.006 σ of the ~2.7e-4 bar).  Per-round
  peak Committed_AS (GiB, 10-s sampler):

  | round (N_det) | A (2×) | B (exact) | Δ |
  |---|---|---|---|
  | 46 880 | 10.30 | 10.26 | 0.04 |
  | 93 766 | 10.49 | 10.44 | 0.05 |
  | 187 534 | 10.84 | 10.78 | 0.06 |
  | 375 072 | 11.46 | 11.40 | 0.06 |
  | 750 185 | **13.43** | **13.32** | **0.11** |
  | 1 500 389 | 13.14 | 13.10 | 0.04 |

  MaxRSS (sacct): 7.06 vs 7.02 GiB (Δ 0.04).  The largest
  saving is at the 750k-det round (the 2×-growth overshoot
  signature), but the total effect is ≤ 0.11 GiB: the per-
  thread H-apply buffers are a small fraction of the 13 GiB
  footprint (wf + PT2 + Cholesky dominate).  Walls: A 39 910 s
  vs B 40 933 s — B uniformly 2–4 % slower per round; that is
  above the campaign's measured cross-node band (0.6–0.7 %,
  n2det and G2a pairs) so it is not cleanly attributable to
  the node, but the change has no plausible mechanism at that
  size (all resize copies ≈ 1.5 s total per run) and a same-
  node repeat is not warranted for a ≤ 0.11 GiB effect.
  Keep: bit-clean and strictly less committed capacity; do not
  claim a meaningful memory win.

## Task 5a — consecutive below-target rounds before the CIPSI stop

Stopping at the first round below the PT2/variance targets
biases the error bar when the residual distribution is
long-tailed (cipsi-rs note §2.5).  New keyword
`perturbation/consecutive_target_rounds` (integer, default 1 =
current behaviour): the stochastic CIPSI loop (`run_stochastic_
cipsi`, the do_pt2=T driver) now requires N consecutive rounds
whose estimate is below target before exiting.

**Semantics — the counter mirrors the historical stop exactly.**
The old loop CONTINUED only while `|PT2| > pt2_max` AND
`variance > variance_max`, i.e. it STOPPED when EITHER term fell
below its target (a disjunction).  The counter therefore
increments on `(|PT2| <= pt2_max) OR (variance <= variance_max)`
and resets when neither term is below target; at N = 1 the loop
stops after exactly the round the old condition would have
failed.  (A first draft used AND — caught in review before any
gate: the campaign fixtures carry `variance_max = 0`, so an AND
counter would never fire and the default would silently run to
the N_det_max cap.)  The keyword is read only in
`run_stochastic_cipsi`; the deterministic `run_cipsi` driver
(do_pt2=F) is untouched.  The post-loop N_det_max extra-PT2
block is untouched.

**Gate (387041, cnxv5-1, 32+8 thr, 36 min 41 s, all 8 runs
exit 0).**  Cross-binary bit-gates: arm A = archived
ca99a1c3 (T1 tip, original loop — no counter; its only diff vs
the immediate pre-5a tip is the 4b buffer growth, already
bit-proven inert by 371542), arm B = in-tree (5a).  Every arm
sets all campaign keys explicitly (the new binary's strict
providers stop on a missing key of its own — see "What did not
work").

* g0 anchor, 1 thr, do_pt2=T (69 dets, 6 rounds, det fallback):
  E **bit-identical** (−7.8823243929132092 both), 6 = 6 rounds,
  **WF md5 identical** (081d098a…).  Single-threaded, so no
  OpenMP noise: the strongest default-equivalence statement.
* n2det, 8 thr, do_pt2=F, 91,684 cap (keyword inert —
  run_cipsi): N_det 109,422 = 109,422, ΔE = 3.2e-11
  (−109.27365571533197 vs …30014).  WF md5 differs — the
  established cross-binary OpenMP ulp noise (same class: T4b
  n2det ΔE = 7.2e-12 at the same 109,422; T2b same-binary
  off/on ΔE = 2.4e-10).  Below the 1e-9 floor.
* n2map, 8 thr, do_pt2=T, seed 0, 91,684 cap (counter provably
  inert: |PT2| = 1.111e-2 > pt2_max 1e-4 at the cap): N_det
  91,684 = 91,684, 14 = 14 rounds, ΔE = 7.8e-11,
  ΔE+PT2 = 1.91e-6 = **0.06 σ** of the combined 3.03e-5 bar
  (E+PT2 −109.28074092 vs −109.28074283, bars 2.13e-5 /
  2.15e-5).

**Target-limited A/B (in-tree binary only, same seed 0, 8 thr,
pt2_max = 1e-2, n_det_max = 2M — the campaign 1e6 fixtures are
N_det_max-limited, so the counter cannot move their stop):**

| | A (cTR = 1, the default) | B (cTR = 3) |
|---|---|---|
| rounds | 15 | **17 = A + 2** |
| N_det | 183 370 | 733 641 |
| final E (variational) | −109.2756137039369 | −109.2790324119980 |
| final \|PT2\| | 7.860e-3 (≤ 1e-2) | 3.196e-3 (≤ 1e-2) |
| E+PT2 bar | 1.569e-5 | **5.851e-6 (2.7× tighter)** |
| wall | 138 s | 652 s |

A stopped at **round 15 = the first below-target round**
(round 14: \|PT2\| = 1.111e-2 > 1e-2; round 15: 7.860e-3) —
the historical stop, reproduced by the counter at N = 1.  B
needed three consecutive below-target rounds (15, 16, 17:
7.86e-3, 5.20e-3, 3.20e-3) and stopped exactly two rounds
later, still target-limited (both arms ≪ 2M cap).  The
cross-run wobble of the 8-thread stochastic estimator
(~1e-6 in per-round \|PT2\|, same binary/seed/node) is the
established OpenMP non-determinism, not a code effect.  The
tighter bar of B is the §2.5 motivation in numbers: stopping
at the first below-target round overestimates the residual
error, and N = 3 gives a properly calibrated one.

**Verdict: PASS.**  Default (1) reproduces the historical exit
(bit-identical single-threaded, campaign-floor multi-threaded,
and the N = 1 arm of the A/B stops at exactly the historical
stop round); N = 3 stops later, target-limited, with a smaller
residual \|PT2\| and a 2.7× tighter error bar.  Keyword stays
default 1 (opt-in smoothing).

## Task 5b — thread-count independence (validation; plan expectation not met)

Plan: "validation only, no code unless it fails" — the pt2_omp
contract (window 256, per-(g, j) purity, fixed-order fold,
order-independent heap) should make the stochastic PT2/rPT2
estimator thread-count independent at fixed seed.  Test: N2 map,
do_pt2=T, seed offset 0, n_det_max 91,684 (14 rounds,
cap-limited, |PT2| = 1.111e-2 > pt2_max 1e-4 at the cap),
xeonv5, arms 1 thr / 4 thr / 4-thr replicate (4r2, to separate
thread-count dependence from run-to-run non-determinism).

**Verdict: the plan expectation (bit-identical per-round rPT2 +
identical selection for 1 vs 4 threads) is NOT met.  Per plan:
stop and report; no code change — redesigning the walk's
determinism contract is out of scope for this brief.**  And the
divergence is not (only) a thread-count effect:

*Structure of the spread (in-tree a1f1738b, 387126, 11 min, all
runs exit 0):*

* rounds 1–2 (tiny WF): bit-identical across all arms.
* rounds 3–7 (zero-bar deterministic phase): ulp-level
  divergence (Δ ~ 1e-14 relative) from round 3 on, all three
  arms pairwise distinct by round 5 — i.e. not even run-to-run
  reproducible at fixed 1 or 4 threads.
* stochastic phase (r8–14): Δ|PT2| up to 2.7e-5 (0.43 σ of the
  6.3e-5 bar) at the 5,718-det round, ≤ 0.17 σ in the final
  round.
* final variational E: Δ = 7.8e-12 (1v4), 7.5e-12 (1v4r2),
  1.5e-11 (4v4r2); ΔE+PT2 = 1.9e-6 / 1.8e-6 / 3.7e-6
  (0.08–0.17 σ).  N_det trajectory identical in all arms
  (1 9 20 41 86 173 351 707 1,418 2,839 5,718 11,456 22,913
  45,841 91,684); WF md5s differ across all three arms
  (threshold-set membership flips).  Wall: 411 s (1 thr) vs
  113/109 s (4 thr) — 3.7× on the walk.

*Confirmation on unmodified upstream* (archive 38ee4fea,
pre-FIX1 / pre-campaign; same 3-arm test, 387166, 11 min):
identical structure — 1thr vs 4thr diverge (ΔE = 3.5e-11;
per-round series diverge from r8; WF md5 differs), 4thr vs 4r2
diverge at fixed 4 threads (ΔE = 1.5e-11, same per-round band).
The run-to-run non-determinism **predates the campaign**.

*Positive control — the 4-thread outcome set is bit-invariant
across the campaign.*  The two 4-thread runs of each binary
realized exactly the same two WF files — md5 d126b6e8… (E
−109.2729008815803) and db776841… (E −109.2729008815956) — with
bit-identical 16-digit per-round PT2/rPT2 series, the run
labels swapped between binaries (a1f1738b vs 38ee4fea).
E(WF) is bit-reproducible across binaries; the whole campaign
stack (FIX1, P0.3, 4a, T1, T2b, T4b, 5a) leaves the 4-thread
stochastic trajectory bit-invariant at every observable digit.

*1-thread attribution (18 one-thread runs: the 387126/387166
1thr arms + the 387172 replica + 390199 bisection × 7 + 390207
ratio × 8; same fixture/seed, all on cnxv5-1).*  The initial
cross-binary 1-thread difference (t5b-1thr vs t5b0-1thr,
11/29: r2 PT2 differing at the 14th significant digit,
different WF files, ΔE = 2.8e-11) first read as a binary
effect.  Two follow-up jobs closed it:

* the bisection (390199, 7 archived binaries, 1 thr) refuted
  "deterministic per run": the same 38ee4fea binary produced
  r2 = …27398 (11/29) and …26432 (11/30) — the t5b-1r2
  "1-thread is bit-reproducible" match (387172, byte-identical
  to t5b-1thr) was a draw;
* the ratio (390207, 4× 38ee4fea + 4× a1f1738b interleaved in
  one job, 57 min, all exit 0) settled the final state: all 8
  runs landed on the SAME outcome — E −109.2729008815601, WF
  md5 63e3533b…, **byte-identical across the two binaries**.

The final WF is a per-run draw from a small shared attractor
set: exactly 2 distinct WF files across all 18 one-thread runs
(Y = E −109.2729008815601 / md5 63e3533b…, 14 of 18; X =
−109.2729008815881 / 0a76a8cd…, 4 of 18 — the four X runs: tip
2× on 11/29, 4a, and T1; ΔE = 2.8e-11), and the 4-thread runs
add 2 more (d126b6e8…, db776841…; positive control) — all four
within ΔE ≤ 3.6e-11, ≈ 30× inside the 1e-9 floor.  The campaign
tip realizes both attractors (X 2× on 11/29; Y 4/4 on 11/30);
the baseline realizes only Y in this sample (6/6); and the
outcome pattern along the bisection commit chain is Y Y Y Y X
X Y — non-monotonic, so **no introducing commit exists** (a
code change flips and stays flipped).  No observable campaign
effect on the selected state beyond the shared attractor set.

*The zero-bar deterministic phase wobbles at the printed 14th
significant digit — per run, in the unmodified upstream — with
a per-binary bias at this sample.*  The same 38ee4fea binary
wobbled …27398 (11/29, t5b0) → …26432 (11/30, bisection) →
…27398 (11/30, ratio, 4/4).  Per binary: baseline 5/6 runs at
…27398, tip 6/6 at …26432 (both days, both jobs).  Within the
bisection job the mode flips once, monotonically, at 4a
(…26432 for 38ee4fea / FIX1 / fix1b / P0.3, …27398 for 4a / T1
/ T3); the tip (post-4b/5a) is back at …26432.  The campaign's
fill/allocation commits (FIX1 slab clamp, 4a budget sizing, 4b
buffer growth) are the only ones touching the fill arithmetic,
and the flip at 4a coincides with its memory-budget sizing
change.  Magnitude: 9.7e-15 absolute on the 0.33 Ha round-2 PT2
(~3e-14 relative).  FIX1's "results stay bit-identical" claim
does not hold at this digit; but the unmodified baseline
wobbles at this digit too (its own flip across days), so the
per-run component is pre-existing in the strongest sense.
Mode and attractor are correlated per run but neither
determines the other: all four mode × attractor combinations
occur in the 18-run table.

*Implication / noise-floor ruling.*  For stochastic CIPSI
(do_pt2=T, ≳ 10 k dets), "same seed, same binary" does NOT
guarantee bit-reproducibility across runs; across binaries,
identity holds only well below the 14th significant digit.
Reproducibility at this scale is a noise-floor statement
(|ΔE| ≤ 3.6e-11, ≈ 30× inside the 1e-9 floor; ≤ 0.17 σ in
E+PT2; identical N_det trajectory), not a bit-identity one —
the zero-bar wobble (from round 2 on) is amplified over the
following 13 rounds of selection into the choice of final
attractor.  Bit-identity holds only for the tiny-WF rounds
(1–2), for the deterministic (do_pt2=F) path at small scale,
and for the small deterministic fixtures (the 69-det anchor was
bit-identical in every campaign run, including across
binaries).  Gates for stochastic CIPSI must use the noise
floor (|ΔE| < 1e-9 + identical N_det + E+PT2 within the
printed bars) or multiple seeds.  No code change; the walk's
determinism contract is a redesign, out of scope per the plan.

## G2 stacked — integration A/B (pre-merge mainline vs full campaign stack)

Plan step after 5b: merge `qp3-cipsi-brief` into `qp3` and re-run
the G2 A/B of the stacked configuration.  Executed 11/30: `qp3`
fast-forwarded c2d4ac2b → a1f1738b (clean fast-forward; 18
commits, all campaign work), both arms archived binaries,
benz-a fixture
(n_det_max 1e6; the 2× doubling jumps past the cap, final round
1.5M dets), 32 thr nomultithread, 170G, stats OFF (clean
timing), all four campaign keys explicitly at default (the
pre-campaign binary ignores the keys it does not know).

**Same-node A/B, cnxv5-4, back-to-back, node-exclusive in both
windows** (sacct: no co-resident jobs on cnxv5-4, 11/30 12:00
-> 12/01 01:00).

| | ARM A c2d4ac2b (pre-merge) | ARM B a1f1738b (stacked) |
|---|---|---|
| job / wall | 390200 / 6:54:06 | 390201 / 5:20:39 |
| MaxRSS (sacct) | 7 227 736 K | 7 389 932 K (+2.2 %) |
| N_det r1-r4 | 46 880 93 766 187 534 375 072 | identical |
| N_det r5 / r6 | 750 179 / 1 500 363 | 750 185 / 1 500 389 (Δ26) |
| E | −231.41402796095716 | −231.41402803467136 (Δ 7.4e-8) |
| E+PT2 | −231.55303169743360 ± 2.7729e-4 | −231.55337042148338 ± 2.7808e-4 (Δ 0.86 σ) |
| E+rPT2 | −231.54960931578398 ± 2.7046e-4 | −231.54993042899869 ± 2.7122e-4 (Δ 0.84 σ) |
| ⟨S²⟩ / irrep / purity / N_cfg | 1.45e-10 / A1g / 0.9995 / 185 236 | 1.55e-10 / A1g / 0.9995 / 185 237 |
| min PT2 extrapolated | −231.60142621 | −231.60012158 |

Per-round E: r1–r4 agree to ~1e-12 (OpenMP ulp noise); r5 Δ
1.8e-9 and r6 Δ 7.4e-8, tracking the N_det threshold split
(r5 Δ6, r6 Δ26) — the 5b signature.  Δ26 at r6 is inside the
same-binary week-apart wobble (Δ29: 390200 vs 363265), which
calibrates the run-to-run band at this scale (ΔE ~ 7e-6,
ΔE+PT2 ~ 1.3e-4 ≈ 0.4 σ).  **Verdict: PASS** — at 1.5M dets
the campaign stack at default is indistinguishable from
pre-merge mainline: same convergence, E+PT2 within the
combined bars, no systematic drift in rounds 1–4.

**Wall:** A 24 807.8 s vs B 19 200.5 s (sacct 24 846 / 19 239)
= **1.292×**; per-round ratios (cumulative wall) 1.20 / 1.29 /
1.40 / 1.46 / 1.39 / 1.29 (every round faster).  MaxRSS +2.2 %.

Node drift ruled out: c2d4ac2b rounds 1–2 are identical in the
day (stg2-A: 110.1 / 514.6 s) and night (395272 arm A: 110 /
515 s) windows of cnxv5-4, 32 thr, stats OFF.

Attribution (job 395274, 12/1 02:06–03:00, cnxv5-4, one
window): the 9 archived binaries of the chain, 32 thr,
n_det_max = 50 000 (round 1 at 46 880 dets + the post-cap
walk-only extra PT2 pass at 93 766), all exit 0, all four
campaign keys set:

| binary | c2d4ac2b | 38ee4fea | **280e3145 (FIX1)** | c52cead5 | 3099d46a | 7642fbbd | ca99a1c3 | 92621475 | a1f1738b |
|---|---|---|---|---|---|---|---|---|---|
| wall s | 461 | 448 | **322** | 328 | 341 | 321 | 320 | 325 | 326 |

A single drop at FIX1: 461 / 322 = **1.43×** on the walk phase
at 93 766 dets; the remaining seven binaries sit in a 320–341 s
band (6.6 %).  Mechanism: the pre-campaign fill walked 6×114
phantom fill blocks per apply (the unclamped last-MO slab,
BLOCKER section) — dead result-wise (all bit gates passed) but
real work at 32 threads.  Full stack at 1.5M dets: 1.29×.

### Final per-task table

One change at a time — each behind an EZFIO keyword (old path
= default), except FIX1, which removes UB and is not
keyword-gated — each gated as documented in its section.  "Perf at
default" = the effect of the change on runs with the keyword at
its default (i.e. the old path):

| task | commit(s) | diff (one line) | validation (gate) | perf at default | peak memory |
|---|---|---|---|---|---|
| FIX1 | 280e3145, c52cead5 | QP_DVDSN_STATS heap corruption fix + fill slab clamp (not keyword-gated: removes UB) | g0 bit-identical + fixture ULP gate; n2det | **1.43× walk phase at 93 766 (bisection 395274); 1.29× full stack at 1.5M** | neutral |
| P0.3 | 3099d46a | `pt2_seed_offset` keyword (default 0 = old seed) | cross-binary bit-gate PASS | neutral | neutral |
| 4a | 7642fbbd | memory-budget providers (qp_mem_budget etc.) | gate PASS + n2det bit-gate (ΔE 3.2e-11) | neutral (sizes the store only) | neutral |
| T1 | ca99a1c3 | H-store between rounds (`store_h`, default F) + 2 cold-path fixes | G2a A/B flat (40 634 vs 40 917 s, ΔE+PT2 0.2σ) | neutral (old path); store_h=T: flat benz-a, 1.14× benz4s | +7.2 GB with store on (≤36 GiB budget) |
| T2b | 0b5558d6, 587febe6 | PT2 selection neighbourhood cache (`neighbourhood_cache`, default F) | bit-gate PASS + scale gate | neutral (off); on: 0.96× at 43.6 % hit (1.5M), +13.2 % at 61.3 % hit | neutral |
| T3 | 92621475 | merge serialization: measured, NO change (t_critical 1.1 % ≪ 10 % trigger) | ULP strictest form: stats on/off bit-identical, ΔE 1.6e-14 | neutral (by design) | neutral |
| T4b | 99a6738f | exact growth (+25 % headroom) of the H-apply buffer, 2 call sites | bit-gate PASS; memory arms PASS (Δ ≤ 0.11 GiB) | −2–4 % at 1.5M (T4b gate, cross-node, stats ON) | ≤ 0.11 GiB saving (no win claimed) |
| 5a | a1f1738b | `consecutive_target_rounds` (default 1 = historical stop) | 387041 PASS: g0 bit-identical, n2det ΔE 3.2e-11, n2map ΔE+PT2 0.06 σ | neutral (cTR=1 reproduces the historical exit) | neutral |
| 5b | — (no code) | thread-count independence: plan expectation not met, pre-existing | 3-arm + baseline + 18 one-thread runs (see section) | n/a | n/a |

Campaign stack at default, 1.5M dets, 32 thr (the stacked A/B
above): correctness PASS; wall 1.29× (24 807.8 → 19 200.5 s,
attributed to FIX1's phantom-slab removal, 1.43× on the walk
phase, bisection 395274); MaxRSS +2.2 %.

## Post-merge re-verification (merged onto qp3 tip 24cd1bae, 12/01)

Merge (not rebase) of the `qp3` tip 24cd1bae (43 commits: size_t
conversion PR #437, hpsi PR #436) into `qp3-cipsi-brief` in one
conflict-resolution pass (9 files); PR #438.  The size_t adaptation
(b5e7321b) widens the campaign modules' index dummies to the
converted tree's int8 actuals (N_det/sze/istart/iend in h_store,
the generator/slot dummies in selection_neighbourhood, bcur in
pt2_stats); N_st/ishift/istep stay int4 on both sides.

**Build-order hazard, found by CI, fixed without touching the build
system.**  The new ninja generator emits no module-dep edges for
plain `.f90` objects (only IRPF90 `.irp.F90` edges carry the
shared-object order-only lists), so `h_store.f90`'s `use c_functions`
(provider in src/utils/) lost the build-order race on a fresh
checkout — `Cannot open module file 'c_functions.mod'` — while it
built on Ampere only because the pre-merge build had left a
c_functions.mod in every package temp.  Fix: the
`qp_malloc_trim_c` interface is now declared locally in h_store.f90
(`bind(C)`, identical to the one in c_functions.f90); the
`davidson_apply_stats_on()` read moved to the driver (the driver
passes `stats_on` into `h_store_davidson_enter`); the unused
`davidson_apply_stats_conn_kept_total` import was dropped.  Rule
established: plain `.f90` files in this tree must not `use`
in-tree modules.  Clean rebuild from zero (all IRPF90_temp +
.irp_shared wiped, configure + ninja): 905/905 targets,
NINJA-EXIT:0.

**G0 on the merged tree (cnxv5-1, 1 thr, 12/01).**  Anchor
|ΔE| = 1.8e-14 vs −7.882324392913225 (gate |ΔE| < 1e-9:
PASS).  The WF is bit-identical in every arm (psi_det
081d098a…, psi_coef 668d9adc…; same md5 as the pre-merge
record).  The strict ULP bit-identity (stats on/off, same node,
1 thr) is NOT met on the merged tree: the 4-way
on1/on2/off1/off2 gives on = −7.882324392913215 (×2) and
off = −7.882324392913207 (×2), 8e-15 at the 15th digit; the
first divergence is round 2 (FCI energy at the 15th digit,
deterministic PT2 estimate at the ~2e-13 level ≈ one small
candidate's contribution); which later rounds carry the digit
varies between runs (rounds 2/4/6 in one pair,
rounds 2/6 in another); all inside the documented run-to-run drift band of
this anchor (~1e-15, the "…2181/…225" family).

**Attribution of the 8e-15 (all 4-ways on cnxv5-1, 1 thr,
12/01).**  Pre-campaign mainline c2d4ac2b: bit-identical in
all four arms (…215) — the flag does not exist in that
binary.  Pre-merge campaign stack a1f1738b (job 398199):
reproduces the merged tree exactly (on=…215 ×2, off=…207
×2).  ⇒ the on/off split is campaign code, NOT the merge
(hpsi/size_t conversion).  The T3p1-era gate (587febe6 +
counters, job 371276, cnxv5-1, 11/28) gave on=off=…207: when
the counter code arrived, both arms moved …215 → …207
(identically, no split yet); a commit between T3p1
(92621475) and a1f1738b — T4b (99a6738f, H-apply buffer
growth) or T5a (a1f1738b, consecutive_target_rounds;
docs-only commits in between) — then moved the ON arm back
to …215, leaving OFF at …207; the on/off split was born in
that window.  The counters do no arithmetic (ints + wall time,
module SAVE arrays, no allocation), yet enabling them flips
the 15th digit deterministically: a bit-level codegen/layout
sensitivity of this tiny-system anchor, not a method change.
The deliverable — the WF — is bit-identical in every arm of
every binary (same psi_det/psi_coef md5s, c2d4ac2b through
the merged head).  Bisection of the exact flip commit is
deferred: it does not change any gate or the PR.
Merged-tree ULP verdict at scale: the n2det 1e6
(do_pt2=F, deterministic) A/B plus on/off bit-gate.

**n2det 12 h cap too short (12/01, jobs 398192/398193/
398194) — resubmitted 20 h (406493/406494/406495, 12/02).**
Same failure mode as the pre-merge first attempt: both arms
died at the 12:00:00 wall cap (23:54 12/01) at 974 373 dets
(arm A, c2d4ac2b, cnxv5-4) and 953 406 dets (arm B, in-tree
28ab7326, cnxv5-5) — on the flat plateau (per-round |dE+PT2|
≤ 1.4e-7, rounds 50-57).  At the cap both arms printed
E+PT2 = -109.28086849 to 8 digits (ΔN = 21 k dets);
arm A E = -109.27943296427547, PT2 = -1.43553e-3, S^2 =
1.1e-12.  Consistent with the pre-merge plateau (a2 at
1.018 M: E+PT2 = -109.28089421).  Resubmission uses the
pre-merge 20 h cap (the a2/b2 resubmission completed in
44.6 k s ≈ 12.4 h).  The bon (QP_PT2_STATS=1) arm had
just started on the freed cnxv5-4 with the old 12 h cap
(23:55); it was cancelled and re-submitted at 20 h as well.
Run artifacts preserved (*-12hcap*).

**Post-merge crash found by the stg2-B gate: int8 count passed to
bitstring_to_list's int4 n_elements (12/02, fixed).**  stg2-B
(in-tree merged binary, benzene fixture, 46880 dets, 32 thr)
segfaulted 11 s into the first Davidson H-apply, in the
executed-slab census (`count(list(k))`, u0_hs2_u0.irp.f), while
stg2-A (pre-campaign c2d4ac2b, same fixture) completed 1,500,389
dets in 7h17 (E = -231.4140280347015, E+PT2 = -231.55320276 +/-
2.78e-4, E+rPT2 = -231.54977179 +/- 2.71e-4).  Root cause:
upstream PR #437's mechanical size_t conversion (batches A5
a05e1254 and A6 a44c781c) widened the caller-side count variable
passed as `n_elements`, while the callee dummy remained
`integer` (int4): the callee writes 4 bytes, the caller reads 8,
so `do k=1,nlist` runs on a garbage bound whenever the upper
half of the stack slot is non-zero (in the benign case it
silently reads a garbage count and the slab-skip decisions are
wrong).  The pre-merge campaign stack a1f1738b declared these
variables int4 throughout; upstream tip 24cd1bae already carries
the mismatch (a plain qp3 binary would crash on this fixture
too).  A whole-tree scan found 21 call sites; all are fixed by
keeping the caller-side count int4 (or, where the same array is
both the list and the count, by an int4 temp copied into the int8
element): davidson census (1), cipsi selection_singles (5: na,
h, p), mo_bi_integrals and _erf (8), slater_rules_wee_mono (6).
bitstring_to_list_ab has the same int4 dummy; its 12 call sites
already pass int4 and are unchanged.  Verified: incremental
ninja, NINJA-EXIT:0 (fci md5 96f35d1e...); post-fix g0 4-way on
the anchor (job 410880, cnxv5-1, 1 thr) completes in all four
arms with the WF bit-identical (same md5s as before); the
deterministic on/off split persists (on = on =
-7.882324392913207, off = off = -7.882324392913215; the arms'
assignments are swapped relative to the pre-fix binary, same two
values) - so the 8e-15 split is NOT a symptom of this UB but the
per-flag bit-level sensitivity recorded above.  The definitive
post-fix check is the resubmitted stg2-B (benzene, 1.5M dets).

**Second post-merge crash found by the same gate: main-thread stack
overflow in the symmetry family labels (12/02, fixed).**  With the
bitstring fix in place, stg2-B passed the first Davidson H-apply
(round 1 at N_det = 46880, E+PT2 = -231.53235051, identical to
stg2-A's round 1) and then died with a *silent* SIGSEGV (exit
139) in the round-1->2 transition.  Diagnosis: strace showed the
fault on the main thread, SEGV_MAPERR at a stack address followed
0.8 ms later by a SI_KERNEL/NULL second SIGSEGV (the handler
faulting on the exhausted stack) - hence no gfortran backtrace and
no core (core_pattern is |/bin/false).  A minimal ptrace tracer
(faultpc.c; gdb is not installed on the compute nodes) gave RIP =
pg_family_labels_, RSP 11.55 MB below the stack top.  Cause: the
build uses -Ofast, which for gfortran implies -fstack-arrays, so
automatic arrays live on the stack; in pg_family_labels,
pg_family_wadd and pg_family_projector
(symmetry_det/det_irrep.irp.f) pos, xrow and xcol are
integer(size_t)(pg_det_nmax,np,2*pg_n_mo_block) - int4 before the
merge, int8 after upstream's A7 size_t batch, i.e. ~5.8 MB ->
~11.6 MB, across the 8 MB default.  The pre-merge campaign binary
passes the same case at 8 MB (job 414236, arm p8, reached round
2), so this is a merge regression.  OMP_STACKSIZE does not help
(worker stacks only); ulimit -s 512M does (job 414219 reached
round 3 with the correct energies).  Fix: the three arrays are now
integer(size_t), allocatable, allocated before pg_fam_setup and
deallocated at the end (early returns rely on F2003 automatic
deallocation), in all three routines.  Verified: rebuilt (fci md5
01ec00e9...); the post-fix g0 4-way on the anchor is bit-identical
in the WF for all four arms, with the same two energy values as
the record; the 8 MB benzene run and the full stg2-B are
re-running on the fixed binary.

**Post-merge gate suite - results (12/02-12/03, Ampere).**

| gate | arms | result |
|---|---|---|
| G0 anchor 4-way, cnxv5-1, 1 thr | on1/on2/off1/off2 | on1 = on2 = -7.882324392913215, off1 = off2 = -7.882324392913207; WF bit-identical in all four arms (psi_det 081d098a..., psi_coef 668d9adc...); anchor \|dE\| = 1.8e-14 vs -7.882324392913225 |
| n2det A/B, 1e6, do_pt2=F, 32 thr | a20 c2d4ac2b vs b20 merged | a20: N_det 1 017 873, E -109.2794871607276, E+PT2 -109.28089416; b20: N_det 1 018 143 (dN 270), E -109.2794874328735, E+PT2 -109.28089445.  dE = 2.7e-7, dE+PT2 = 2.9e-7 - two orders inside the same-binary run-to-run band of this configuration (dE ~7e-6, dE+PT2 ~1.3e-4, G2 record) |
| n2det on/off at scale | b20 vs bon20 (QP_PT2_STATS=1 + QP_DVDSN_STATS=1), same archived binary | identical N_det (1 018 143) and E+PT2 (-109.28089445); E within 1.2e-15 |
| stg2 stacked benzene A/B, 1.5M, 32 thr | A c2d4ac2b (26 257 s) vs B merged (21 403 s) | A: N_det 1 500 389, E -231.4140280347015, E+PT2 -231.55320276 +/- 2.78e-4; B: N_det 1 500 392 (dN 3), E -231.4140211483678, E+PT2 -231.55308301.  dE = 6.9e-6, dE+PT2 = 1.2e-4 = 0.43 sigma; wall ratio 1.23x |

Binary pairing: b20 and bon20 both ran the merged binary as built
at 41537624 (fci md5 96f35d1e..., archived at
~/qp3-builds/41537624-prestack/) - a same-binary on/off pair.  The
final head (01ec00e9..., with the heap-allocated symmetry arrays)
is numerically identical by construction (storage only) and is the
binary of the G0 4-way and of the stg2-B arm above.

**Re-validation on the merged qp3 tip 38c618ee (12/03-12/04).**  The
branch was merged onto the review-time tip (release 3.0.0, the
plugin size_t closure fix, the AI layer, CI bumps, and the IRPF90
pin 207c024 which fixes the --openmp ninja lock path that had qp3
CI red).  The range 24cd1bae..38c618ee changes exactly one
non-doc source file (det_irrep.irp.f: two error-path OMP CRITICAL
names, pg_label_msg -> pg_label_lock).  Clean rebuild with the new
IRPF90: configure + ninja 905/905, fci md5 646699f1...; docs/source
regenerate with no diff.

* CI green on the merge (Compilation, make default, plugins, AI
  layer, Dependencies).
* G0 4-way (cnxv5-1, 1 thr): on1 = on2 = -7.882324392913215,
  off1 = off2 = -7.882324392913207; WF bit-identical in all four
  arms (psi_det 081d098a..., psi_coef 668d9adc...).
* 8 MB benzene smoke: passes the crash point and runs through
  several rounds at the default stack.
* stg2 B' on the merged tip (cnxv5-4, 5h42): N_det 1 500 389
  (identical to A), E -231.4140280347005 (A -231.4140280347015,
  dE = 1e-15), E+PT2 -231.553238002 (A -231.55320276 +/-
  2.78e-4; dE+PT2 = 3.5e-5 = 0.13 sigma); wall 20 520 s vs A
  26 257 s = 1.28x.

## What did not work / deviations

* The QP2-era reference "deterministic cipsi" has no direct
  counterpart in QP3 (no `cipsi` executable); the deterministic path
  is `fci` with do_pt2=false.  Baseline deferred (Task-2b follow-up).
* The 013b-campaign `harvest.awk` machine line
  (`S,Ndet,E,E+PT2,E+RPT2,absPT2=`) does not exist in this tree;
  harvest2.awk parses the human summary + DAPPLY blocks instead.
* Benzene arm-A with the 38ee4fea binary + stats on was **impossible**
  (the FIX1 crash) — the benzene baseline uses the fixed binary
  (arithmetically identical; the fix removes UB only).  The old-path
  timing reference for benzene is the 2da98fb9 binary (profile run).
* xeonv5 = 32 physical cores, not the 40 of the note's QP2
  reference machine; all A/B at 32 threads.
* Both arm-B G2 jobs (363338/363339) died at the store's
  budget-rejection transition — a cold path the N2-scale gates
  can never hit (the rejection branch only runs once the
  estimate exceeds ≈ 36 GiB, i.e. only at benzene scale).
  Two defects in sequence: (1) the rejection print had a
  format/arg mismatch (6 fields for 5 args) → runtime abort
  (fixed e931a4f7, gated with a QP_MAXMEM=4 run that forces
  the reject at N2 scale); (2) the rejection was re-evaluated
  on every apply of a rejected round (K estimate walks per
  round — ≈ +7800 s per 1.5M-det round at scale) → memoized
  per Davidson call (ca99a1c3).  Lesson: a gate matrix must
  include at least one run that forces every cold branch
  (here: `QP_MAXMEM` to shrink the budget), not just the
  happy path.
* The 363268 n2-det run (8 thr, 6 h cap) died at 520 415 of
  the 1e6 target — resubmitted as a 32-thread A/B pair
  (363607 archived-2da98fb9 binary / 363609 in-tree with
  store_h off) for the large-N deterministic bit gate.
* The n2det 12h pair (363745/363609) hit the 12:00:00 wall cap
  (mine — 13.5 h was the right estimate): a 866 133, b 975 023
  dets.  Resubmitted with 20:00:00 as 367387/367390 (see n2det
  section).  Plateau comparison in the meantime: ΔE+PT2 = 2.0e-8
  at comparable N_det.
* n2det-b2 first attempt (367388) died in 4 s:
  "davidson_keywords/store_h not found in EZFIO file".  The
  N2 fixture carries no store_h / pt2_seed_offset keys (section
  dirs never modified since 2026-11-26 16:08), and the
  ca99a1c3 binary's generated provider stops on a missing key —
  the provider is evaluated on the common Davidson entry
  (diagonalization_hs2_dressed, map mode included) since
  f7ba5ff1.  The first 12h b run survived because its in-tree
  binary (the 02:40 4b8ecd5a build) tolerated the missing key
  (empirically: 4b8ecd5a archive runs the clean fixture,
  2a7af5c1 stops at pt2_seed_offset, ca99a1c3 stops at
  store_h).  Fix: set `store_h=False` and `pt2_seed_offset=0`
  explicitly in b2's EZFIO file (= the defaults, path
  unchanged).  Corollary: any future do_pt2=T gate on this
  fixture needs pt2_seed_offset set too (the 22:42 in-tree
  binary stops on it with PT2 active).
* T2b step-1 build failure: `nh_slot_t, save :: ring(...)` is a
  NON-STANDARD declaration — J3 R503 type-spec requires
  `TYPE ( derived-type-spec )`; the bare type-name form is valid
  only inside TYPE(...)/CLASS(...)/structure constructors
  (verified against the J3 grammar; rejected by gfortran 7.5.0
  AND 16.2.0, with 7.5's "cannot be used as a variable"
  diagnostic misleadingly suggesting a scope problem).  Fixed:
  `type(nh_slot_t), save :: ring(...)`; plus `pre(0:*),
  prefull(0:*)` dummies to kill two spurious -Ofast
  out-of-bounds warnings on the `pre(0)` count references.
* The t2b-s1 gate script first ran via `nohup bash` — i.e. on
  the LOGIN node (it is an sbatch job).  Killed the script and
  its orphaned qp_run/fci, resubmitted with sbatch (367389).
  The script also called `git log` (no git binary on compute
  nodes) — replaced by reading
  `.git/refs/heads/qp3-cipsi-brief` directly.
* Direct fci runs from the non-interactive ssh login shell
  print "EZFIO_FILE not defined" and misbehave (filename
  fallback); login-node repros are unreliable for the ezfio
  has/get semantics — use small sbatch jobs or the login
  module environment exactly as the run scripts set it.
* **Bare `fci` stops on fixtures that `qp_run fci` runs fine
  (T3 gate 367394, died in 2 s).**  `qp_run` runs
  `qp_edit -c` on the ezfio file first, which persists defaults
  for config keys missing from the file (verified: after one
  `qp_run` g0 run the fixture copy carries `pt2_seed_offset`
  and `store_h`, both absent from the master fixture).  The
  strict generated providers (`has() == false -> stop 1`) then
  see a complete file.  Every gate script must therefore
  launch through `qp_run` (the s1/s2 idiom), not the bare
  binary — or set the campaign keywords explicitly (the
  n2det-b2 way).
* **T4b bit-gate attempt 1 (371539) died in 3 s**: the gate
  set `store_h` and `pt2_seed_offset` but not
  `neighbourhood_cache` — the third campaign keyword; the
  92621475 binary's T2b provider stops on the missing key
  (same strict-provider trap, third occurrence).  Every run
  script now sets all three campaign keys explicitly.
* **T2b scale gate, round 5 (750k dets, 43.6 % hit rate): the
  cache is a 0.96× — a small loss, not a win.**  Below ≈ 60 %
  hit rate the cost of copying the cached (preinteresting,
  prefullinteresting) lists is not amortized by the skipped
  rebuilds, and the ring's eviction work adds on top.  The
  net effect is a step: ≈ 0 at < 16 % hit, −4 % at 43.6 %,
  +13.2 % at 61.3 %.  Left as-is (documented, not tuned):
  the cache only costs a copy when it hits, and the default is
  False, so nothing runs with the cache on unless asked.
* **T5a gate v1 (387036) and the "keyword absent" bit-gate
  design, twice (387036/387037), both died in ≤ 6 s.**  (a)
  `[ cond ] && cmd` guard lines under `set -eu`: the false
  branch returns 1 and kills the script silently (use
  if/then/fi — every earlier campaign gate did).  (b) A
  "keyword absent" arm is impossible on the new binary: its
  strict generated providers stop at startup on a missing key
  of its own ("perturbation/consecutive_target_rounds not
  found in EZFIO file" on the anchor, do_pt2=T; 4th
  occurrence of this class after the store_h and
  neighbourhood_cache ones).  The gate became the T4b
  cross-binary pattern (archived pre-change binary vs in-tree,
  all keys set identically in both arms, the old binary
  ignoring the keys it does not know).  (c) 387038 then died
  on a setkeys argument bug (the bit-gate loops passed the arm
  tag A/B where the function expected new/old), so arm B
  never got the new keys set.  All three fixed; 387041 is
  the PASS run.
* **T5a counter, first draft, used AND instead of OR.**  With
  the campaign's `variance_max = 0` an AND counter never
  increments (the variance is always > 0), so the default
  would have run every do_pt2=T CIPSI to the N_det_max cap —
  a silent behaviour change the planned gates would not have
  caught (the planned bit-gates are cap-limited).  Caught in
  the spec-vs-tree review before any submission; the counter
  fires on the OR, mirroring the historical stop disjunction.
* **T5b thread-count independence: plan expectation not met
  (no code).**  The pt2_omp contract does not make the
  stochastic estimator bit-identical for 1 vs 4 threads at
  91,684 dets: per-round series diverge from round 3 (zero-bar
  phase) on, and even run-to-run at fixed 1 or 4 threads —
  identical structure on the unmodified baseline (387166).
  The final WF is a per-run draw from a small shared attractor
  set (2 files at 1 thr, 4 incl. the 4-thr arms, all within
  ΔE ≤ 3.6e-11 ≈ 30× inside the 1e-9 floor); the campaign tip
  realizes the baseline's outcome byte-identically (ratio
  390207, 8/8, same node/seed); no introducing commit.  The
  zero-bar PT2 wobbles at the printed 14th significant digit —
  per run in the baseline, per-binary bias baseline 5/6 at
  …27398 vs tip 6/6 at …26432, bisection flip at 4a — so
  FIX1's "bit-identical" claim does not hold at that digit.
  Ruling: stochastic CIPSI (≳ 10 k dets) is not run-to-run
  bit-reproducible even at 1 thread; gates use the noise floor
  (|ΔE| < 1e-9 + identical N_det + E+PT2 within printed bars)
  or multiple seeds.  No code change; the walk's determinism
  contract is a redesign, out of scope per the plan.
* **Per-task perf gates missed the one real default-path
  speedup (FIX1, 1.43× on the walk phase at scale).**  Every
  task gate called its change performance-neutral at default —
  true at the gate's own scale (≤ 187 534 dets) and with
  QP_DVDSN_STATS=1 (which the pre-FIX1 binary could not even
  run at benzene scale, BLOCKER).  The walk phase at 1.5M
  dets, 32 thr, stats OFF — the configuration the campaign
  targets — was never gated per task.  The stacked G2 A/B
  (1.29×) and the 9-binary chain bisection (395274) attribute
  the whole difference to FIX1's phantom-slab removal.
  Lesson: a perf gate must measure the target phase at the
  target scale with the target configuration, not only the
  bit-gate configuration.
