# tests/tc/refs -- pinned TC references, base SHA and how to reproduce them

Written by the T1a/T1b worker on 2026-12-16. **No `.bats` file was modified**
(`git diff --stat -- '*.bats'` is empty), nothing was committed, and the main
checkout `/Users/scemama/qp3` was only ever read.

    base SHA ........ e24b17741646b6fb16623bdc578093767d9f5f0f  (= origin/qp3)
    branch .......... tc/core-integration
    worktree ........ /Users/scemama/OpenCode/tmp/qp3-tc-core
    build system .... ninja  (./configure -c config/gfortran_macos.cfg -b ninja)
    $QP_ROOT ........ the worktree itself
    bats ............ 1.7.0, from the tree (bin/bats + libexec/bats-core)

## 1. Environment and wrapper

Every heavy command runs under the machine lock, from the worktree root:

    machine-reserve run --who gvs5h-tc --wait 3600 -- bash -lc '<command>'

Exit code 75 means another session holds the machine: wait and retry, never
debug. Shell setup for anything that uses `qp` (`qp` is a **bash function**,
not a file; it needs `$EZFIO_FILE`, which `qp set_file` sets):

    cd /Users/scemama/OpenCode/tmp/qp3-tc-core && source quantum_package.rc

Two prerequisites that a fresh worktree lacks, and which are build
artefacts, not source (both were restored read-only from the main checkout,
neither is tracked):

  * `lib/bats-core/` -- `./configure -i bats` normally installs it here.
    Without it bats prints `lib/bats-core/validator.bash: No such file or
    directory` and **exits 0 having run no test at all** (see
    `<ledger>/logs/t1-bats-asfound-attempt0-missing-bats-lib.log`).
  * `data/executables` -- built by `scripts/compilation/build_rust_tools.sh`
    (root `ninja` target `executables`), 103 entries, none dangling.

## 2. (a) The as-found baseline -- one invocation, spec A2 order

The three files are chained: 11 produces `Ne/C/O/ch2_tc_scf`, 31 consumes
them, 13 consumes `O_tc_scf`. `tests/bats/common.bats.sh:30-34` does
`mkdir -p $QP_ROOT/tests/work && cd` there, so every case runs in
`<worktree>/tests/work`; run alone, 31 and 13 fail for lack of the producer.

    cd /Users/scemama/OpenCode/tmp/qp3-tc-core
    rm -rf tests/work && mkdir -p tests/work
    machine-reserve run --who gvs5h-tc --wait 3600 -- bash -lc '
      cd /Users/scemama/OpenCode/tmp/qp3-tc-core && source quantum_package.rc &&
      bats plugins/local/tc_scf/11.tc_scf.bats \
           plugins/local/tc_bi_ortho/31.tc_bi_ortho.bats \
           plugins/local/fci_tc_bi/13.fci_tc_bi_ortho.bats'

Script used: `<ledger>/logs/run-t1-bats-asfound.sh`
Log: `<ledger>/logs/t1-bats-asfound.log` (3395 lines)
rc = 1, wall = 274 s, 8 tests, **0 passed / 8 failed**.

The eleven `qp get tc_scf bitc_energy` values (D-c) are a *second pass*, run
after the suite on the EZFIO directories it left behind, because the .bats
never gets a number out of them:

    cd tests/work && qp set_file Ne_tc_scf && qp get tc_scf tcscf_energy
    (same for C_tc_scf, O_tc_scf, ch2_tc_scf)

## 3. (b) The corrected cases -- label: "corrected, not yet committed"

> **SUPERSEDED: contaminated snapshots.** The Ne and C runs in `corrected/`
> started from the post-suite EZFIO snapshots (after 31's `run_O` had run
> `cisd` a second time on `C_tc_scf`, after 13 had set `n_det_max=20000` on
> `O_tc_scf`). They are kept as evidence but must not be quoted as the
> reference: `corrected-clean/` is the reference (see §10).

Only two things are corrected, both defects of the test, not of the code:

  * **D-a** `qp run tc_bi_ortho` -> `qp run diagonalize_tc_h`
    (`a906a1ec`: one line of `plugins/local/tc_bi_ortho/diagonalize_tc_h.irp.f`,
    `program tc_bi_ortho` -> `program diagonalize_tc_h`, file body
    byte-identical => behaviour neutral, proven by `git show a906a1ec --
    plugins/local/tc_bi_ortho`, not assumed).
  * **D-b** for case O only: `qp set_file C_tc_scf` -> `qp set_file O_tc_scf`
    (`31.tc_bi_ortho.bats:41`).

    machine-reserve run --who gvs5h-tc --wait 3600 -- bash -lc '
      /Users/scemama/OpenCode/tmp/gvs5h/tc-core-integration/logs/run-t1b-corrected.sh'

Per case the commands are 31's own three lines with those fixes:

    # Ne and C: start from the post-suite snapshot of <X>_tc_scf
    cp -a <snapshot>/<X>_tc_scf tests/work/
    qp set_file <X>_tc_scf
    qp run cisd
    qp run diagonalize_tc_h | tee <X>_tc_scf.cisd_tc_bi_ortho.out

    # O: the post-suite snapshot is NOT 11's state (13 left n_det_max=20000
    # and a 5-determinant tc_bi_ortho group), so 11's run_O is replayed first:
    rm -rf O_tc_scf; echo O > O.xyz
    qp create_ezfio -b cc-pcvdz O.xyz -o O_tc_scf -m 3
    qp run scf
    qp set tc_keywords tc_integ_type numeric; qp set jastrow env_type Sum_Gauss
    qp set jastrow j1e_type None; qp set jastrow env_coef "[1.]"
    qp set jastrow env_expo "[1.5]"; qp set hamiltonian mu_erf 0.87
    qp run tc_scf
    qp set_file O_tc_scf && qp run cisd && qp run diagonalize_tc_h

Extraction, unchanged from the .bats:

    grep "eigval_right_tc_bi_orth" <log> | cut -d '=' -f 2 | xargs

Snapshots of the as-found EZFIO directories: `<ledger>/logs/snapshots/`.
Corrected logs: `<ledger>/logs/corrected/`.

## 4. (c) tau = 0 -- written by hpc-coder, not by this phase

A4's tau=0 check lives in `tests/tc/tools/tau0_check.py` with its outputs
under `tests/tc/refs/tau0/{h2,h2o}/`; another worker owns it and it is *not*
described here beyond its invocation shape:

    machine-reserve run --who gvs5h-tc --wait 3600 -- bash -lc '
      cd /Users/scemama/OpenCode/tmp/qp3-tc-core && source quantum_package.rc &&
      python3 tests/tc/tools/tau0_check.py --system <h2|h2o>'

(The `h2o` variant was running when this file was written; see its own log.)

## 5. Case table

`as found` = what the .bats does today. `corrected` = D-a/D-b fixed only.

**SUPERSEDED for the verdict by §11 (T1b, 2026-12-17): the repaired suite is
8/8 in both orders, and the numbers below are the as-found record, kept as
evidence.**

| bats case | bats reference (tol) | measured as found | as-found verdict | measured corrected |
|---|---|---|---|---|
| 11.tc_scf / Ne | -128.552134 (2e-4) | none: `get_tc_scf_bitc_energy not found`, rc=1. Same run, json `results/tc_scf/scf_tc_energy` = **-128.55213168248406** | FAIL (D-c) | n/a -- the program is fine, diff 2.3e-6 |
| 11.tc_scf / C | -37.691254356408791 (2e-4) | none (D-c); json = **-37.6912495044079** | FAIL (D-c) | n/a -- diff 4.9e-6 |
| 11.tc_scf / O | -74.814687229354590 (2e-4) | none (D-c); json = **-74.81468253595973** | FAIL (D-c) | n/a -- diff 4.7e-6 |
| 11.tc_scf / ch2 | -38.903247818077737 (2e-4) | none (D-c); json = **-38.90323443689775** | FAIL (D-c) | n/a -- diff 1.3e-5 |
| 31.tc_bi_ortho / Ne | -128.77020441279302 (2e-4) | none (D-a) | FAIL (D-a) | **-128.77018303307651** -> PASS at 2e-4 (2.1e-5), FAIL at A3's 1e-8 |
| 31.tc_bi_ortho / C | -37.757536149952514 (2e-4) | none (D-a) | FAIL (D-a) | **-37.800619852780805** -> FAIL, 4.3e-2 *below* the reference |
| 31.tc_bi_ortho / O | -74.908518517716161 (2e-4) | none (D-a), and its cisd computed C's (D-b) | FAIL (D-a + D-b) | **-74.967341050046969** -> FAIL, 5.9e-2 *below* the reference |
| 13.fci_tc_bi_ortho / O | -74.971188861115309 (1e-4) | none: stale pattern (D-e), program SIGBUS (D-d) | FAIL (D-d + D-e) | n/a -- no corrected run in this phase |

As found: **8 cases, 0 pass, 8 fail.** Which cases fail, and why:

  * tests 1-4 (11.tc_scf Ne, C, O, ch2) -- **D-c**, a wrong EZFIO key name.
    The physics is green: every energy is 15-40x inside the 2e-4 tolerance.
  * tests 5-7 (31.tc_bi_ortho Ne, C, O) -- **D-a** (whole file); test 7 also
    **D-b**.
  * test 8 (13.fci_tc_bi_ortho O) -- **D-d** (SIGBUS) and **D-e** (stale
    grep pattern).

## 6. Defects, all recorded in `as-found-defects/`, none fixed

| id | what | evidence file |
|---|---|---|
| D-a | `qp run tc_bi_ortho` absent from `data/executables`; .bats calls it at 31:14,29,43. Rename proven one-line and behaviour-neutral by `a906a1ec` | `D-a-missing-program.log` |
| D-b | 31:41 `qp set_file C_tc_scf` inside `run_O` -- the O case's cisd ran on C_tc_scf; the banner says `EZFIO Dir : C_tc_scf`, the numbers are C's, `O_tc_scf/json/` has no cisd record | `D-b-wrong-ezfio.log` |
| D-c | `qp get tc_scf bitc_energy`: key exists nowhere in the tree; the real scalar is `tc_scf/tcscf_energy`. Aborts 11's four cases at the extraction line | `D-c-missing-ezfio-key.log` |
| D-d | `fci_tc_bi_ortho` SIGBUS, exit 255, on O_tc_scf with n_det_max=20000 | `D-d-fci-sigbus.log` |
| D-e | 13's pattern `'E(before) +rPT2   ='` matches nothing (BRE group; `E(before)` is printed nowhere) | `D-e-stale-pattern.log` |
| D-f | trap, not a defect: the post-suite `O_tc_scf` snapshot is polluted by 13, and `read_wf=.True.` makes `diagonalize_tc_h` abort silently on a dimension mismatch | `D-f-polluted-snapshot.log` |

D-a and D-b were known before this run; **D-c, D-d and D-e are new**.
`13-precondition.log` covers 13's unsatisfiable guard.

## 7. The unbudgeted finding: the pinned CI references are not reproduced

With D-a and D-b corrected, the two saturated-shell cases are **not**
reproduced: C is 4.31e-2 Ha and O 5.88e-2 Ha *below* the value pinned in
2024, i.e. 200-300x the .bats tolerance and 1e6x the A3 target. Ne is 2.1e-5
above (passes 2e-4, fails A3's 1e-8).

This is not a test defect and must not be "fixed" in this phase; it says the
2024 numbers were pinned before something in the TC CI path changed. What is
*excluded*: the Hamiltonian, because 11's TC-SCF energies reproduce their own
2024 references to 2-13e-6 through the very same EZFIO. What differs is the
CI step. Facts for whoever takes it:

    cisd is bit-reproducible: as-found vs corrected re-run agree to 4e-14
    (Ne N_det=5916, C N_det=4150, O N_det=7329 generated / 2592, 917, 1567 saved)
    the .bats pinned the 31 references on 2024-03-12 (a42c79ca), 13's on 2023-11-07
    commits touching the TC CI path since then include 31028f89 (2024-07-16,
      "fixed some weird dependencies in TC, introduced an AO cholesky 2e
      function"), 84445aa5 (2024-08-08, "Combine calculation of Left & RIGHT MOs
      in r"), and 9e9bb42d (2026-11-12, in-process OpenMP selection/Davidson/TC
      eff_map)
    diagonalize_tc_h itself prints "Not bi-orthonormal !!" for C
      (sum of diag S = 916.735 of 917) -- the LAPACK path on 917 dets

A3 ("equal the recorded values within 1e-8") cannot be honoured for C and O
until this is resolved; the reference values above are measurements of today,
labelled accordingly in `corrected/<case>/LABEL`.

## 8. Extraction is stdout, which AGENTS.md §9 calls non-contractual

31 and 13 read the answer out of **stdout**:

    31:  grep "eigval_right_tc_bi_orth" <tee file> | cut -d '=' -f 2 | xargs
    13:  grep 'E(before) +rPT2   =' <tee file> | tail -1 | cut -d '=' -f 2

§9 says only `<EZFIO>/json/NNNNN.json` is a contract. Here:

  * `tc_scf` (11) **does** write JSON -- `json/00002.json`,
    `results/tc_scf/{scf_tc_energy,energy_1e,energy_2e,energy_3e,iteration,
    converged,...}` -- so 11 has a contract-grade number today (used above);
  * `cisd` writes `results/davidson` only, no cisd-level energy;
  * `diagonalize_tc_h` calls **no `json_init` at all** (`grep json_init
    plugins/local/tc_bi_ortho/*.irp.f` -> nothing; contrast
    `plugins/local/fci_tc_bi/fci_tc_bi_ortho.irp.f:98`), so its energy exists
    only on stdout -- the 31 references are non-contractual by construction;
  * `fci_tc_bi_ortho` (13) writes JSON (`...irp.f:98`), and the killed run
    left `json/00003.json` with `results: {}`.

Making `diagonalize_tc_h` emit `results/tc_bi_ortho/eigval_right` through
`json_add` would give 31 a contract and is a prerequisite for T8, but it is a
source change and belongs to a later task.

## 9. What is in this directory

    README                      this file
    corrected-clean/{Ne,C,O}/   THE REFERENCE (§10): command.txt, run.log,
                                cisd.log, tc_scf.log, energy.txt, control.txt
    corrected-clean/table.txt   the three cases on one line each
    11.tc_scf/{Ne,C,O,ch2}/     command.txt, run.log (the case's own tee file),
                                bats-log-section.txt, energy.txt,
                                bats_reference.txt, verdict.txt, json/*.json
    31.tc_bi_ortho/{Ne,C,O}/    same, plus
                                O/json-from-C_tc_scf/ (D-b: these records are
                                C_tc_scf's, not O's)
    13.fci_tc_bi_ortho/O/       same
    corrected/{Ne,C,O}/         LABEL ("corrected, not yet committed"),
                                command.txt, run.log, cisd.log, energy.txt,
                                bats_reference.txt, verdict.txt
    as-found-defects/           D-a..D-f + 13-precondition, with transcripts
    tau0/{h2,h2o}/              A4's tau=0 evidence (written by hpc-coder)

`energy.txt` in an as-found directory says which extraction failed and gives
both numbers it could have read (EZFIO scalar and JSON) when they exist.

    corrected/{Ne,C,O}/         SUPERSEDED (§3, §10): contaminated snapshots

`energy.txt` in an as-found directory says which extraction failed and gives
both numbers it could have read (EZFIO scalar and JSON) when they exist.

## 10. CLEAN-ROOM DIAGNOSTIC (2026-12-16, T2 worker): the verdict

**VERDICT: the pinned C and O references in `31.tc_bi_ortho.bats` are stale.**
The earlier "corrected" runs were *not* the cause of the deviation: a
clean-room replay that never touches a snapshot reproduces them to 1.1e-8 (C) /
5.9e-8 (O) / 2.2e-8 (Ne), and still misses the pinned values by 4.31e-2 and
5.88e-2 Ha.
`corrected-clean/` supersedes `corrected/`.

Method: each case rebuilt from nothing in its own fresh directory
`tests/tc/clean/<case>/` (no snapshot, no reuse of `tests/work`), by 11's
exact commands, then 31's two lines with only D-a/D-b fixed. One
`machine-reserve` invocation, 78 s; driver transcript
`<ledger>/logs/t2-clean-driver.log`. Scripts:
`<ledger>/logs/run-t2-clean.sh` (step 1+2), `run-t2-sweep{,2,3}.sh` (knobs),
`run-t2-fcitc.sh` (cross-check), `write-corrected-clean.py` (this directory).
The golden EZFIOs stay at `tests/tc/clean/<case>/<case>_clean` (post-`cisd`,
N_det 2592 / 917 / 1567) and are replayable; the per-variant knob logs are
`tests/tc/clean/_sweep{,2}/SW-*.{log,out}`. Nothing in `tests/work` was used
or touched.

### 10.1 The numbers

| case | E(cisd) | E_tc clean-room | pinned (31) | delta | N_det gen/kept | control: tcscf_energy | vs 11's pinned |
|---|---|---|---|---|---|---|---|
| Ne | -128.71587097404355 | **-128.77018305504072** | -128.77020441279302 | +2.14e-5 | 5916 / 2592 | -128.55213168248409 | +2.3e-6 |
| C  | -37.794879553441703 | **-37.800619842129905** | -37.757536149952514 | **-4.3084e-2** | 4150 / 917 | -37.691249504407892 | +4.9e-6 |
| O  | -74.946458156551714 | **-74.967341109436489** | -74.908518517716161 | **-5.8823e-2** | 7329 / 1567 | -74.814682535959747 | +4.7e-6 |

The **control column passes**: the same protocol reproduces 11's own 2023
TC-SCF references to 5e-6, so the basis, the SCF, `mu_erf` = 0.87, the grids
and the Hamiltonian at the one-determinant level are unchanged. Only the
many-determinant CI step moved. (Read with `qp get tc_scf tcscf_energy`, not
the non-existent `bitc_energy` of D-c.)

### 10.2 Why the earlier numbers were right about the physics, wrong about the cause

* **Contamination excluded, twice.** (i) clean-room vs `corrected/`: C
  -37.800619842 vs -37.800619853 (1.1e-8), O -74.967341109 vs -74.967341050
  (5.9e-8), Ne -128.770183055 vs -128.770183033 (2.2e-8). (ii) The suspected
  mechanism tested directly: `qp run cisd` re-run on a copy that already holds
  `psi_det`/`psi_coef` — exactly what 31's `run_O` did to `C_tc_scf` — gives
  E_tc = -37.800619842129905, identical to the last digit (and E(cisd) to
  1.6e-14). 13's `n_det_max=20000` on `O_tc_scf` is irrelevant: the O
  clean-room case recreates the EZFIO from scratch, and the O miss is the
  same 5.88e-2 as on the previous worker's already-pristine replay.
* **State (knob a) excluded.** `<S2>` = 1.9999999996 (C) and 2.0000000 (O)
  with `expected_s2` = 2.0: the eigenvalue *is* the requested triplet.
  `s2_eig False` (562 dets instead of 917) gives E_tc = -37.800585730, i.e.
  3.4e-5 away — the spin filter is energetically irrelevant. `n_states 3`
  tracks state 1 at -37.8006197779 and never shows -37.7575 (that run also
  prints `eigval_right_tc_bi_orth :` instead of `=`, and dies on "Found an
  imaginary component to eigenvalue": another D-e-family extraction trap).
* **Space (knob b) excluded.** Today's `cisd` space *is* the full CISD space,
  so the thresholds are inert: `pt2_max` 1e-3 and 1e-2 (15x/100x looser) and
  `n_det_max` 500/2000 all give the identical N_det (4150 C, 7329 O) and the
  identical E_tc to 3e-11 (C) / 1e-7 (O, Davidson noise). And the space is
  not the lever: 917 -> 562 determinants moves E_tc by 3.4e-5, so no
  determinant count can produce 4.3e-2. Ne shares the same protocol and
  reproduces, so a protocol-wide change is excluded too.
* **Grid (knob c) excluded.** `tc_grid1_{a,r}` 26/20 + `tc_grid2_{a,r}` 74/26
  -> -37.800566794; `tc_grid2` 434/110 -> -37.800622863. Total spread 5.6e-5
  over 4x-16x grid changes. (The grids became keywords in `b4ba0eda`,
  2024-01-15; no default change since — `git log -S"default: 266"` finds only
  that commit. Whatever 2023 hard-coded, the sensitivity is 1e-5.)
* **Coulomb term (knob d) excluded.** `ao_cholesky_threshold` 1e-14 ->
  identical to 3e-14; `tc_save_mem True` (exact `ao_integrals_map` ERIs
  instead of the pivoted Cholesky of `get_ao_integ_chol`) -> -37.800619842129933,
  the same to 1e-14. Arithmetic: a 1e-12 pivot threshold perturbs elements by
  <=1e-12, at most O(N^4) = 1.3e5 of them with coefficients <=1, i.e. <=1.3e-7
  Ha — five orders of magnitude short. (That path arrived in `31028f89`,
  2024-07-16: innocent by measurement, not by assumption.)
* **The two independent cross-checks both favour today's numbers.**
  (i) `fci_tc_bi_ortho` on a private copy of the clean C EZFIO, at N_det=1,
  prints E_tc = -37.691249504407871 — today's TC-SCF energy to 1e-15 and
  11's pinned TC-SCF to 4.9e-6 — so eras agree at one determinant; its first
  PT2 estimate is E+rPT2 = -37.805978128663476, 5.4 mHa *below* today's
  variational -37.80062. (ii) 13's O reference, pinned the *same day*
  (dd4ea54c, 2023-02-08) on the *same* `O_tc_scf`, is E+rPT2 =
  -74.971188861115309: 62.7 mHa *below* 31's pinned -74.908519 for the same
  system, while today's variational -74.967341 sits 3.85 mHa above it — the
  size and sign of an incomplete-space PT2 correction. No CISD whose PT2 sits
  5 mHa below today's value can have a variational value 43 mHa above it.
* **History.** The three 31 references and the four 11 references were pinned
  2023-02-08 (`dd4ea54c`, `261ff400`) and never touched since; the file was
  already known not to reproduce, because `a42c79ca` (2024-03-12) relaxed the
  tolerance 1e-6 -> 2e-4 in all three with the message "The test works for
  fci_tc_bi but not for tc_bi_ortho". Today's deviation is 200-300x that
  relaxed tolerance, so if the 2024 relaxation did make it pass, the drift
  window is `a42c79ca..HEAD`. Semantic commits touching the TC CI path inside
  `2023-02-08..HEAD`: `1d5ff0df` (2023-05-22, 3/4/5-idx term selection),
  `677b58ae` (2023-09-12, "noL dredding" — `noL_standard` did not exist when
  the references were pinned), `b4ba0eda`/`ef60141f`/`fbcd70db` (2024-01-15,
  Jastrow keyword refactor), `35a773ef` (2024-01-17), `31028f89` (2024-07-16),
  `84445aa5` (2024-08-08), `9e9bb42d` (2026-11-12). The two surviving knobs
  from that list move the number by only 2-9 mHa and in no useful direction:
  `noL_standard False` -> C -37.798584 (+2.0 mHa), O -74.958121 (+9.2 mHa);
  `three_body_h_tc True` -> C -37.802666 (-2.0), O -74.976624 (-9.3);
  `three_e_3_idx_term False` and `double_normal_ord True` are inert while
  `three_body_h_tc` is False.
* **New fact: D-d is not O-specific.** `fci_tc_bi_ortho` on C also
  SIGSEGVs (exit 255, 2/2 runs, after the second `E_tc`).

Nothing was tuned: every knob was applied to a private copy of the clean
EZFIO and the recorded references are on the untouched default path.

### 10.3 What T3 must treat as golden

    Ne   -128.77018305504072     (31's pinned -128.77020441279302 is still
                                  inside 2e-4: keep it)
    C    -37.800619842129905     (pinned value is stale by -4.31e-2)
    O    -74.967341109436489     (pinned value is stale by -5.88e-2)

with E(cisd) / N_det(gen -> kept) / <S2> as in §10.1. Reproducibility:
C takes the LAPACK path and is bit-reproducible (1e-14); Ne and O go through
Davidson and move by ~2e-8 / 8e-8 between runs, so a pinned tolerance for them
must be >= 1e-7. **A3's 1e-8 target is met by none of the three cases** (Ne
agrees with its own reference only to 2.1e-5): it needs the JSON contract and
determinism work of T8, not a tighter `eq` in the .bats. Do not edit the
`.bats` files in T3 either — the numbers above are measurements of
`e24b1774` and are labelled as such.

## 11. T1b REPAIR (2026-12-17): the baseline is 8/8, it was 0/8

Sections 2-10 are the as-found record and the diagnostic; they stay as
evidence. This section is the verdict after the repairs, all measured at

    base SHA ....... c9af922d67dae7a5d25bc4a4a52abeda7b2017dc
    branch ......... tc/core-integration, worktree /Users/scemama/OpenCode/tmp/qp3-tc-core
    tolerance ...... UNCHANGED: 2e-4 (11, 31), 1e-4 (13)
    decided by ..... <ledger>/logs/t1b/{gate.sh,bats-order.sh,rc-probe.sh,selfsuff.sh}
    logs ........... <ledger>/logs/t1b/bats-order-{forward,reverse}.{log,rc}
                     bats-alone-{31,13}.log, rc-probe.log, selfsuff.log, gate.log

Only three files were edited by this task, all of them tests, none committed:
`plugins/local/tc_scf/11.tc_scf.bats`,
`plugins/local/tc_bi_ortho/31.tc_bi_ortho.bats`,
`plugins/local/fci_tc_bi/13.fci_tc_bi_ortho.bats`
(`git diff --stat -- '*.bats'` = 3 files). Plus a comment-only fix in
`tests/tc/tools/tau0_check.py` (§11.7). **No production `.irp.f` was touched
by this task**; the two modified Fortran files in the tree
(`plugins/local/cipsi_tc_bi_ortho/selection.irp.f`,
`src/csf/configurations.irp.f`) are the concurrent D-d/D-d2 worker's, and the
binaries used here (timestamps 2026-12-17 12:31:58-12:33:10, sha256 prefixes
recorded in every log header) contain that work.

### 11.1 The five defects and their repair

| id | as found | repair |
|---|---|---|
| D-a | `31:14,29,43` `qp run tc_bi_ortho` (absent from `data/executables`) | `qp run diagonalize_tc_h`, with a comment naming `a906a1ec`, the one-line rename that is behaviour-neutral |
| D-b | `31:41` `qp set_file C_tc_scf` inside `run_O` | `qp set_file O_tc_scf` |
| D-c | `11:22,46,71,97` `qp get tc_scf bitc_energy` (key exists nowhere) | `qp get tc_scf tcscf_energy` (`plugins/local/tc_scf/EZFIO.cfg`) |
| D-d | `13` SIGBUS/SIGSEGV | **not a test defect and not repaired here**: two source bugs, `isort_noidx` (int32) applied to an `integer(size_t)` array in `cipsi_tc_bi_ortho/selection.irp.f`, and an uninitialised `iorder32` before `isort` in `src/csf/configurations.irp.f`. Both are the other worker's uncommitted fix |
| D-e | `13:17` `grep 'E(before) +rPT2   ='` matches nothing this tree prints | `grep -E '^ E\+rPT2 +=' ... \| tail -1 \| sed -E 's/^ *E\+rPT2 *= *//; s/ .*//'`, which reads the last ` E+rPT2          =   -74.971156314201863   +/-  ...` line |

D-e carries the honesty note the spec asks for: stdout is the only source
today because `diagonalize_tc_h` and `fci_tc_bi_ortho` call no `json_init`
(§8 here, AGENTS.md §9), so T6/T8 replaces this extraction by a JSON record,
not by a tighter grep.

### 11.2 Self-sufficiency (new requirement, not in the spec)

`31` and `13` used to consume `Ne/C/O_tc_scf` from `11`; run alone they failed
for lack of the producer (spec A2 order was the only way to get a number).
Both now carry `ensure_tc_scf <case> [-m 3]`, which recreates the EZFIO
**only when it is missing** (marker: the `tc_scf` scalar
`<case>_tc_scf/tc_scf/tcscf_energy`) by replaying `11`'s protocol verbatim:
`create_ezfio -b cc-pcvdz`, `-m 3` for C and O, `qp run scf`, then the
`tc_keywords`/`jastrow`/`hamiltonian` block and `qp run tc_scf`. The fast path
is untouched: when `11` ran first, the marker exists and nothing is redone, so
A2 costs what it always did.

`31` also carries `drop_stale_tc_wf`, the D-f cure `13` always had: an
`tc_bi_ortho/psi_{l,r}_coef_bi_ortho` group left by an earlier run at another
`N_det` makes the EZFIO read in `diagonalize_tc_h` (`read_wf = .True.`) abort.
Measured, with the same binary, in `rc-probe.log` (probe 3 = the as-found
behaviour, 31's body without the cure, on the state `13` leaves behind):

    qp run cisd            RC=0   n_det after cisd = 1567
    qp run diagonalize_tc_h RC=0  wall=1s   lines with eigval_right_tc_bi_orth = 0
    (the same call takes 2-8 s and prints the energy when the group is dropped)

rc = 0 with **no energy line**: that is why this cure, and not an `eq`
tolerance, is what makes `31` order-independent.

Evidence that each file stands alone, on a *verified empty* `tests/work`
(`selfsuff.log`, driver `selfsuff.sh`; "setup_tee=yes" is the
`<case>_tc_scf.tc_scf.out` file that only the setup branch writes, so it
proves the EZFIO did not come from a sibling test):

    31.tc_bi_ortho.bats  tests/work at start: 0 entries   rc=0  wall=47s
      ok 1 Ne   ok 2 C   ok 3 O
      Ne_tc_scf created 13:03:43  tcscf_energy -128.5521316824841  n_det 2592  setup_tee=yes
      C_tc_scf  created 13:03:58  tcscf_energy -37.69124950440789  n_det 917   setup_tee=yes
      O_tc_scf  created 13:04:13  tcscf_energy -74.81468253595973  n_det 1567  setup_tee=yes

    13.fci_tc_bi_ortho.bats  tests/work at start: 0 entries  rc=0  wall=38s
      ok 1 O
      O_tc_scf created 13:04:31  tcscf_energy -74.81468253595973  n_det 20465  setup_tee=yes
      energy -74.971156446354954  (eref -74.971156353262742, -9.3e-8)

### 11.3 The two orders (the order-independence proof)

Two `machine-reserve` invocations, each with `rm -rf tests/work` first, the
same three file md5s in both (`11:3b8d27b8 31:3de58f56 13:dfac23d8`), the same
binaries before and after (recorded in the logs).

| bats case | forward (11 31 13) | dev vs pin | reverse (13 31 11) | dev vs pin | forward - reverse |
|---|---|---|---|---|---|
| 1 11.tc_scf / Ne  | -128.5521316824841  | +2.3e-6 | -128.5521316824841  | +2.3e-6 | 0 |
| 2 11.tc_scf / C   | -37.69124950440787  | +4.9e-6 | -37.69124950440789  | +4.9e-6 | 2e-14 |
| 3 11.tc_scf / O   | -74.81468253595978  | +4.7e-6 | -74.81468253595975  | +4.7e-6 | 3e-14 |
| 4 11.tc_scf / ch2 | -38.90323443689774  | +1.3e-5 | -38.90323443689774  | +1.3e-5 | 0 |
| 5 31.tc_bi_ortho / Ne | -128.77018311318335 | -7.5e-8 | -128.77018307218901 | -3.4e-8 | 4.1e-8 |
| 6 31.tc_bi_ortho / C  | -37.800619850142958 | -4.2e-10 | -37.800619838314539 | +1.1e-8 | 1.2e-8 |
| 7 31.tc_bi_ortho / O  | -74.967341105443055 | -3.9e-8 | -74.967341080854368 | -1.5e-8 | 2.5e-8 |
| 8 13.fci_tc_bi_ortho / O | -74.971156314201863 | +3.9e-8 | -74.971156381563659 | -2.8e-8 | 6.7e-8 |

**forward 8/8 pass, bats rc = 0, 134 s. reverse 8/8 pass, bats rc = 0,
144 s.** The `31`/`13` energies agree across orders to <= 6.7e-8, four orders
of magnitude inside the 2e-4 tolerance, so **no case depends on the order the
files are run in** -- and this is not luck: without `drop_stale_tc_wf`, case 7
would print no energy at all in the reverse order (§11.2).
The `13` case in the reverse order ran first, with its own `ensure_tc_scf`:
that is the self-sufficiency proof, and `11` then rebuilt `O_tc_scf` from
scratch at the end (which is why the post-run `n_det` inventory in the reverse
log reads 1 -- the EZFIO is `11`'s, not `13`'s; the tee file is intact).

Reproducibility over eight independent runs of the same binaries (the two
orders twice each, both files alone, the rc probe, one order run before the
`13` re-pin): `31/Ne` spread 9.8e-8, `31/C` 1.6e-8, `31/O` 8.7e-8, `13/O`
2.1e-7, `11` unchanged to 1e-13. **So A3's 1e-7 target is met by most runs but not
guaranteed**: a run-to-run pin for A3 needs the JSON contract and determinism
of T8, not a tighter `eq` here (the tolerance stays 2e-4).

### 11.4 The re-pinned values and their provenance

| case | old pin (2023/2024) | **new pin** | N_det kept | control: `tcscf_energy` | control dev vs 11's pin |
|---|---|---|---|---|---|
| 31 / Ne | -128.77020441279302 | **-128.77018303790430** | 2592 | -128.55213168248406 | +2.3e-6 |
| 31 / C  | -37.757536149952514  | **-37.800619849722821** | 917  | -37.691249504407885  | +4.9e-6 |
| 31 / O  | -74.908518517716161  | **-74.967341066168117** | 1567 | -74.814682535959776  | +4.7e-6 |
| 13 / O  | -74.971188861115309  | **-74.971156353262742** | 24165-32791 | n/a (PT2 driver) | n/a |

Base SHA for every value above: `c9af922d67dae7a5d25bc4a4a52abeda7b2017dc`;
clean-room provenance `tests/tc/refs/corrected-clean-c9af922d/{Ne,C,O}` and
`table.txt` (protocol: 11's commands, then 31's two lines with only D-a/D-b
fixed, one fresh directory per case, nothing reused from `tests/work`).
The **control column is the evidence** that the 2024 C and O CI references
were stale in the CI step and not in the Hamiltonian: the same protocol
reproduces `11`'s own 2023 TC-SCF energies to 2-5e-6, while the many-
determinant step moved by -4.3e-2 (C) and -5.9e-2 (O). `11`'s four pins are
**unchanged** -- their physics reproduces to 2e-6..1.3e-5, and re-pinning them
would only hide that they are the tightest evidence in the suite.

`13`'s new pin is different in kind: today's code reproduces the 2023 value
`-74.971188861115309` to **+3.25e-5**, i.e. the PT2 path did not drift (and it
already passed at 1e-4 with the old pin: see
`bats-order-{forward,reverse}-prerepin.log`). The re-pin is a provenance
refresh from the run this file actually performs, as T1b requires; the two
runs behind it gave -74.97115624 / -74.97115635 (spread 1.1e-7) with N_det
32471 / 25064, because CIPSI stops on the *stochastic* |PT2| (pt2_max 1e-4),
not on `n_det_max` (20000 is exceeded before the test fires). The energy is
stable where the determinant count is not.

### 11.5 `13`'s honest status: green, and it exits 0

`qp run fci_tc_bi_ortho | tee $file` makes bats see `tee`'s status, so a
program that crashed after printing its energies would still report `ok`.
That is not a hypothetical: D-d2 (a crash after the energies) was the state of
the tree at the start of T1b. The exit status was therefore measured directly
(`rc-probe.log`, same binary, same protocol, status captured instead of
swallowed by the pipe):

    qp run fci_tc_bi_ortho   RC=0   wall=27s
    energy = -74.971156364278002   n_det = 24165
    crash marks ('Program received signal' / 'Fortran runtime error') = 0
    qp run diagonalize_tc_h  RC=0   energy = -74.967341103152620

So `13` is **green because the program exits 0**, not because the pipe hides
a failure. The pipe is still a latent hole: nothing in the `.bats` would catch
a regression of D-d2. Closing it means `set -o pipefail` or a JSON record, and
both are out of T1b's scope (report, do not paper over: no `skip`, no `|| true`
was added).

### 11.6 What T1b does NOT do

  * The extraction is still stdout (§8). `13` and `31` have no JSON contract.
  * `n_det_max = 20000` in `13` is inert as a stopping rule (the run stops on
    `pt2_max`), so `N_det` varies 21k-33k run to run at a fixed energy.
  * The Davidson/LAPACK scatter (<=2.1e-7) is unchanged, so A3's 1e-8 is out of
    reach until T8.
  * The spec's "Facts" bullet still calls D-d "unexplained" and still quotes
    the `e24b1774` clean-room numbers; §10 and §11 supersede both.

### 11.7 `tests/tc/tools/tau0_check.py`: stale comment fixed, nothing re-run

`tests/input/h2o.xyz` **does** exist in this tree (added by `a03f2996`, 3
atoms, O at `0,0,0.1173` A, H at `+-0.7572,-0.4692` A, i.e. R(O-H) = 0.9578 A,
H-O-H = 104.48 deg), so the two comments and the `geometry_note` string that
claimed otherwise were corrected. The inline `H2O_XYZ` is **kept unchanged**:
it is a different frame (its coordinates give R = 0.9573 A, the file's
0.9578 A), the geometry constant, the numbers and the logic are untouched, and
nothing was re-run. The tau=0 result in §4/§10 stands for the geometry it was
measured on.


## 12. T6b step-6 EZFIO provenance (2026-12-27, Amendment B)

The reader-safe map moves all 37 `jastrow` keys and 18 `tc_keywords` keys to
`tc_hamiltonian`; the four `bi_ortho_mos` keys and the two `tc_bi_ortho` psi
arrays move to `bi_ortho`; `tc_gs_energy`/`tc_gs_var` move to `transcorrelated`.
`pt2_en_root`, `do_singles_selection`, `transpose_two_e_int`, `im_thresh_tc`, and the other
deferred keys remain in `tc_keywords` as the interim plugin carrier until T7.
`fci_tc_bi` `energy`/`energy_pt2`/`cipsi_tc` remain with `save_energy`.

Old `tests/work` EZFIO directories are generated state, not reference inputs.
The gate protocol deletes and rebuilds them fresh with the bats `ensure_tc_scf`
commands; it does not rename group directories inside an EZFIO file. The
historical `command.txt` files and reference logs in this directory remain
unchanged as provenance. Current protocol lines in the bats and
`tests/tc/tools/` use the amended group names.
