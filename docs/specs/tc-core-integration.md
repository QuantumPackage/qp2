# Transcorrelated into core: one non-Hermitian code path

## Goal

The transcorrelated (TC) capability becomes first-class core in QP3: no TC
plugin, one non-Hermitian eigensolver, and one CI/selection/PT2
implementation shared by the Hermitian and TC paths. Behaviour is preserved
(pinned reference energies) during the move; optimisation comes after.

## Non-goals

- No new physics, no re-tuning of the Jastrow, no change to the TC equations.
- No reorganisation of non-TC modules beyond the seams named below.

## Facts that drive the plan

- TC lives in 20 dirs of `plugins/local/` (22 counting
  `ao_many_one_e_ints` and `extra_basis_int`, shared with the
  basis/integral layer), 211 tracked `.irp.f`; the inventory covers all
  240 `.irp.f` under `plugins/local/`. Only 5 leaves / 17 modules are ever
  built in CI (`ci/plugins.txt`); the rest is unbuilt and may be dead.
- Measured duplication (`docs/specs/tc-core-inventory.tsv`, dual ratio —
  line-granular for the verdict, raw-character as a cross-check):
  `fci_tc_bi/class` 1.0000 of `src/fci`; `cipsi_tc_bi_ortho/fock_diag`
  0.9239 of `src/determinants/fock_diag`; `casscf_tc_bi/det_manip` 0.9008 of
  `src/casscf_cipsi/det_manip`; `cipsi.irp.f` line 0.6667; `selection.irp.f`
  line 0.377 / raw-char 0.545 / code-only 0.480 (1094 vs 1757 lines). Not
  copies: `save_energy` 0.972 (9 lines, 2 of them the EZFIO group name) and
  `fci_tc_bi/diagonalize_ci` 0.074 — the latter is the `psi_coef = |l*r|`
  definition itself, a rewrite, not a copy.
- Core already has the right-vector machinery:
  `davidson_diag_nonsym_h(_hjj)` (`src/davidson/diagonalization_nonsym_h_dressed.irp.f:5,87`),
  `diag_nonsym_right` on `dgeevx` (`src/utils/linear_algebra.irp.f:1795`),
  a nonsymmetric `diagonalize_CI` (`src/davidson_dressed/nonsym_diagonalize_ci.irp.f`).
  `non_hermit_dav` duplicates the Davidson loop anyway, and
  `tc_bi_ortho/dav_h_tc_s2.irp.f:330` already calls `diag_nonsym_right`.
- The gap is left vectors: `diag_nonsym_right` returns right vectors only and
  discards `RCONDE/RCONDV`, the conditioning needed to detect near-defective
  TC problems. No biorthogonal reorthogonalisation exists in core.
- `src/generators_full_tc` is a core module that reads `psi_det_sorted_tc`,
  provided only by `plugins/local/tc_bi_ortho`. A core module already depends
  on a plugin: the build is incoherent today.
- In TC, `psi_coef = |l*r|` is the in-memory assignment
  (`plugins/local/fci_tc_bi/diagonalize_ci.irp.f:34`); the **saved**
  artefact is not that: `tc_bi_ortho/psi_r_l_prov.irp.f:219` overwrites
  `psi_coef` with the right vector, and measured dumps give
  `max|psi_coef - psi_r_coef| = 0` exactly. Every consumer audit must start
  from the stored object, not from the source line.
- **The C reference sits in a near-defective eigenspace.** `RCONDV ≈ 6e-17`
  and `Not bi-orthonormal !!` on C; plain `dgeev` and balanced `dgeevx`
  resolve the same subspace with individual eigenvectors differing by
  2.6e-4, while `l·r` is invariant to 1.5e-15 and the eigenvalues agree to
  printed digits. Both routines normalise to Euclidean norm 1 with the
  largest component real (netlib `dgeev.f`/`dgeevx.f`), so the difference is
  genuine subspace sensitivity, not a scaling artefact. No driver swap can be "bit-identical" there, and a
  bit-identity bar is therefore not the right acceptance test for reusing
  the core eigensolver: `l·r`, eigenvalues and RCOND are. Whether TC should
  adopt the better-conditioned driver (and warn or stop on
  `RCONDV < thr`) is a T4/T6 decision with the D3 audit, not a side effect.
- The TC test baseline was red as found (0 pass / 8 fail, all pre-existing);
  T1b repaired it to 8/8 in both orders. **D-a** `qp run tc_bi_ortho`
  (renamed `diagonalize_tc_h` by `a906a1ec`, `.bats` never updated:
  `31...:14,29,43`); **D-b** `31...:41` loads `C_tc_scf` inside `run_O`;
  **D-c** `qp get tc_scf bitc_energy` — the key does not exist anywhere,
  the real one is `tcscf_energy` (`11` all four cases, whose physics
  reproduces its 2024 reference to 2e-6..1e-5); **D-e** `13`'s grep pattern
  `E(before) +rPT2   =` matches nothing. The C/O drift is in the CI step,
  not the Hamiltonian: the TC-SCF control still reproduces its pinned
  energy to ~5e-6, so the 2024 CIPSI references are stale (19 commits,
  `a42c79ca..HEAD`). References on `c9af922d`: Ne
  `-128.77018303790430`, C `-37.800619849722821`, O
  `-74.967341066168117`; `13`'s O pin `-74.971188861115309` survives.
- **D-d, two bugs, both fixed in T1b.**
  (1) `cipsi_tc_bi_ortho/selection.irp.f:279` calls `isort_noidx` on an
  `integer(size_t)` array, while `isort_noidx` declares
  `integer(c_int32_t)` (`src/utils/qsort_module.f90:208`): qsort splices
  each 64-bit element into two 32-bit halves (`PRE 1 4 7 6 3 2 5` →
  `POST 0 4294967296 25769803780 7 3 2 5`), and the resulting index reads
  `psi_det_sorted_tc` out of bounds — SIGBUS/SIGSEGV only when
  `nmax > 1`, i.e. from the second CIPSI iteration. Core does it right
  (`src/cipsi/selection.irp.f:305`, `i8sort_noidx_big`): fork drift, one
  line. (2) `src/csf/configurations.irp.f` passes an uninitialised
  `iorder32(N_det)` to `qsort_int32_t`, which *permutes* the caller's
  vector instead of filling it (`src/utils/qsort.c:102-118`), so
  `psi_configuration_to_psi_det` inherited malloc garbage — silent while
  fresh pages read zero, lethal once the allocator recycles dirty memory.
  Every other caller (e.g. `casscf_cipsi/reorder_orb.irp.f:36-38`)
  pre-fills the identity. The D-d2 fix is 4 lines in core and changes
  behaviour for every CSF consumer: it needs A7 (`qp_test -a`), and the
  core fix is independent of TC and PR-able on its own.
- `13`'s `n_det_max 20000` is inert: the run stops on stochastic `pt2_max`,
  so `N_det` wanders (20 465…32 791) at a fixed energy and its reference is
  provenance, not a correction. `| tee` hides the program's exit status in
  `13`, so the exit code must be checked explicitly until T8's JSON
  contract replaces the stdout scrape.
- τ=0 (A4) is measured, not hoped: H2 `6.7e-16` on a closed 32-determinant
  space, H2O/cc-pVDZ `7.1e-14` at N_det = 2815, same stored list asserted
  (`tests/tc/tools/tau0_check.py`). Envelope route: `Prod_Gauss` with
  `env_expo = 0`, nucleus-count independent.
- Transport and parallelism are already harmonised at the tree level: ZMQ is
  deleted (`5ec2ab2d`), MPI is stripped to single-node constants
  (`cb30197c`, `src/mpi/mpi.irp.f` = 4 providers), there is no collective
  left anywhere, and the only MPI trace in TC is the `mpi_master` print
  guard, which core also keeps. One plugin NEEDs `mpi`
  (`cipsi_tc_bi_ortho`), exactly as core `cipsi` does. OpenMP is the only
  threading model; the remaining gap is coverage, not transport.

## Decisions

- **D1 — Staged, behaviour preserving.** Pin golden references first; every
  task must leave them unchanged within 1e-8 unless it says otherwise.
- **D2 — One eigensolver.** Extend the core one with left vectors,
  biorthogonal reorthogonalisation and `RCOND` diagnostics; delete the
  `non_hermit_dav` loop. If the plugin version has a feature core lacks, add
  it to core first, never drop it.
- **D3 — One wavefunction view, one sigma-vector interface.** Core
  FCI/CIPSI/PT2/Davidson are written once and call an operator (`apply_H`
  with a right/left direction) plus a metric. The Hermitian Hamiltonian and
  the TC Hamiltonian are two implementations. Dependency is one-way: TC
  modules NEED core; no core module NEEDs TC.
- **D4 — Four core modules**: `src/bi_ortho` (left/right MOs and CI vectors,
  biorthogonalisation, eigensolver wrapper), `src/tc_hamiltonian` (one-,
  effective two- and three-body pieces, the sigma apply), `src/tc_scf`
  (Fock builder passed to the generic SCF driver), `src/transcorrelated`
  (thin drivers over core FCI/CIPSI/casscf). `tc_keywords` merges into their
  `EZFIO.cfg` with defaults that leave non-TC runs bit-identical.
- **D5 — Legacy is archived, not migrated, and only what is measurably
  dead.** Safe now: `old_delta_tc_qmc/{old_delta_tc_qmc,dressing_vectors_lr,
  compute_deltamu_right}`, `slater_tc_no_opt/*`, `tc_bi_ortho/two_rdm_naive`,
  `casscf_tc_bi/grad_old`, `normal_order_old/{normal_ordered_old,
  normal_ordered_v0}`, `bi_ortho_mos/bi_ort_mos_in_r_old`,
  `cipsi_tc_bi_ortho/pouet`. Needs an edit, not a bare `git rm`:
  `bi_ort_ints/semi_num_ints_mo_old` is load-bearing
  (`int2_grad1_u12_bimo_transp`, used by live in-closure code),
  `bi_ort_ints/{three_body_ijmk_old,three_body_ijmkl_old,no_dressing_naive}`
  are referenced by live benchmarks, and `normal_order_old/normal_ordered`
  is live: `slater_tc` NEEDs it, which also drags its 2085-line
  `normal_ordered_contractions` into every CI build; archiving it is blocked
  behind T6/T7 dropping that NEED. There are no spelling-pair duplicates:
  `bi_ortho_mos` and `bi_ort_ints` are distinct and NEED-linked, and
  `ortho_three_e_ints`/`tc_int` are different modules.
- **D6 — Always compiled, keyword-gated.** Keep lazy providers and inert
  EZFIO defaults; no `--without-transcorrelated` switch unless a measured
  compile-time or namespace problem forces it.
- **D7 — Core threading model only.** Moved TC code carries no ZMQ, no MPI
  branch beyond the inert `mpi_master` constant, and no transport of its
  own: OpenMP work-sharing with the core `nthreads_*` providers. Parallel
  regions are audited for private temporaries and shared accumulation, and
  any speedup claimed is measured at fixed thread count, not assumed.

## Task list

**T6 plan (2026-12-27, parent-written after three orchestrator sessions died on connection errors before dispatching):**

- **T6a — CIPSI-loop unification.** Semantic diff of each fork loop file vs its core counterpart (`run_cipsi`/`run_stochastic_cipsi`/`write_cipsi_json` vs the `*_tc_bi_ortho` renames), then unify: core drivers grow the TC entry points, the plugin keeps renamed copies only where genuinely TC physics. Delete the unread `[selection_tc]` EZFIO block with the interface regen. Decide here whether the restart-path sort-key suspect is in scope; if the unification touches read_wf paths, add a `read_wf=True` TC restart test or prove it harmless, else record it deferred to T6d with the protocol. Gates: TC suite 8/8 both orders, kernel_check 2/2, biortho 4/4, A3 bands, Hermitian content-md5 bit-identity exact.
- **T6b — the four core modules.** `src/bi_ortho`, `src/tc_hamiltonian`, `src/tc_scf`, `src/transcorrelated`. File-movement manifest from `tc-core-inventory.tsv` with per-file verdicts (move/adapt/delete), approved before moving. `src/generators_full_tc` stops reading plugin providers. Namespaces + inert defaults; `README.rst`/`BEGIN_DOC` everywhere public.
- **T6c — the JSON contract.** `json_init` + JSON record in `diagonalize_tc_h`/`fci_tc_bi_ortho`; convert `tests/tc/tools/*` and the bats to read JSON. Pin refresh prepared but staged only on parent approval — never bundled with a refactor commit.
- **T6d — eigensolver adoption + consumer audit.** Audit `psi_coef` semantics and coefficient scaling before touching any caller; adoption gated on invariants + an RCOND policy, not byte equality.
- **T6e — plugin removal prep.** T7 list (core-complete modules, D5 deletions, `ci/plugins.txt`, docs/man regen). Prepare only.

1. **T0 — Branch hygiene.** Dedicated worktree off `origin/qp3` (not off
   `feat/ecp-integrals`, which carries unrelated commits and uncommitted
   CCSD work). Record the base SHA. Run `./configure` once in the worktree,
   same config as the main checkout, with the user's approval (AGENTS.md §1).
2. **T1 — Pin references.** Install the plugin closure, build, run the TC
   bats and the τ=0 script; write energies and logs under `tests/tc/refs/`.
   Done: A4 passes, baseline recorded.
3. **T0b — Rebase onto the moved origin.** Move `tc/core-integration` to
   `c9af922d` (nothing is committed yet, so it is a reset, not a replay),
   re-init the submodules, regenerate the build graph, rebuild, re-run
   τ=0, re-pin Ne/C/O clean-room, regenerate the inventory against the new
   `src/`. Deliverables are untracked and survive the reset; verify that.
4. **T1b — Repair the baseline, then freeze it.** One commit per fix:
   D-a/D-b/D-c/D-e in the `.bats`, the D-d one-liner
   (`i8sort_noidx_big`), D-d2 in `src/csf/configurations.irp.f` (identity
   `iorder32`, with A7 evidence), the C/O re-pin with the TC-SCF control
   and N_det as provenance. `13`'s O pin survives (`-74.971188861115309`,
   the fixed run lands 3.2e-5 away at 1e-4 tolerance). The suite must be
   8/8 in both orders, and every run must exit 0 — `| tee` hides the
   program's status, so the exit code is checked explicitly. Done: 8/8
   forward and reverse, rc=0; commits per the user's one-per-fix rule.
    **Restart-path suspect for T6 (found in T5b/E1)**: on read-back TC
    wavefunctions the stored `psi_coef` is the right coefficient vector, so
    the core sort key (c_R squared) and the TC key (the |c_L*c_R| product)
    diverge on ~99 % of positions; harmless to every closed gate (all runs
    start at N_det=1; in memory `psi_coef = |l*r|` before the sorts) but
    any `read_wf=True` restart path is affected. Two operational traps:
    `touch` does not re-run IRPF90 provider bodies, and ninja never
    regenerates `data/executables` (use
    `scripts/module/create_executables_list.sh`).
5. **T2 — Inventory.** One TSV: each TC file → duplicate / near-copy /
   unique, built / not built, test coverage, keep / archive. Produces the D5
   deletion list and the T5 semantic-diff shortlist. Done; re-generated in
   T0b against the new `src/`.
6. **T3a — Core direct eigensolver.** Extend `src/utils/linear_algebra`
   (`diag_nonsym_right` asks `JOBVL='N'` and throws `RCONDE/RCONDV` away) with
   a left+right `dgeevx` routine: left and right vectors in the same sorted
   order and complex-pair storage as today, the bilinear (not Hermitian)
   biorthogonality `Vl^T Vr = I` for real modes, `RCOND` returned and warned
   on, plus the biorthogonal normalisation/QR utilities ported from
   `non_hermit_dav/{biorthog,gram_schmit}`. Synthetic tests in the tree's
   convention: diagonalisable non-symmetric, complex pair, defective Jordan
   block, degenerate eigenvalues; biorthogonality `< 1e-10` for the
   well-conditioned cases and a warning (not `stop`) for the defective one.
   **T3a is additive: no caller rewire.** The plugin keeps its plain
   `dgeev` path in this task, so the saved coefficients stay byte-identical;
   the core routine, its utilities and tests land as new infrastructure.
   Wiring `non_hrmt_real_diag` (or any TC caller) to `diag_nonsym_bi`
   moves to T4/T6 with the D3 audit, because on C the eigenspace is
   near-defective (`RCONDV ≈ 6e-17`): the two drivers agree on `l·r` and on
   the eigenvalues but not on the individual vectors, so the acceptance
   test there is invariants + RCOND policy, not equality.
   `bi_ortho_degen` cannot repair a defective block (measured: right
   residual 1.6e-16 → 2.0 for the 4×4 Jordan block) — `RCONDE/RCONDV` is the
   only signal and T3b must test it before calling it.
   **T3c — latent defects in `diag_nonsym_right`**, fixed separately with a
   regression test: `IWORK(2n−2)` where dgeevx documents `N+6` (short for
   n < 8), and a sort on the stored energy that can split a complex pair's
   two columns.
   **T3d — docs generator vs plugin symlinks.** `docs/source/auto_generate.py`
   (prune loop at `:291-299`) skips symlinked module dirs (`os.path.islink`)
   and then prunes every page
   it did not generate, so in a tree where `qp plugins install` has run a
   regeneration silently deletes the nine TC plugin pages and the docs gate
   can never be green. Prune only what was scanned (or follow the symlinks);
   test in a plugin-installed tree: regeneration changes no committed page
   and the gate returns 0. Note the interpreter trap: the rc file puts
   `/usr/bin/python3` first and that one has no `docopt`.
   **T3b — Davidson absorption, deferred to T6.** The iterative loop takes
   its `hcalc_r`/`hcalc_l` as callbacks; moving it to core needs the sigma
   interface of D3, so it lands with T6 and `non_hermit_dav`'s loop is
   deleted there, not here.
7. **T4 — Delete copies, where a semantic diff proves equivalence.** One
   deletion survives: `cipsi_tc_bi_ortho/fock_diag` (normalised diff leaves
   only declaration order; core `build_fock_tmp`). The rest is not T4:
   `fci_tc_bi/class` is byte-identical to `src/fci` but the same provider
   triple exists in `src/fci`, `src/casscf_cipsi` and `src/mo_optimization`
   — a core refactor, not a plugin delete; `fci_tc_bi/save_energy` is live
   (`stochastic_cipsi.irp.f:138`) and its only output `fci_tc_bi_energy` is
   read by nothing; `pt2_tc` is a program whose `run_pt2_tc` calls
   `cipsi_tc_bi_ortho/pt2.irp.f::tc_pt2` — a T6 move only;
   `casscf_tc_bi/det_manip` is the **size_t-corrected** copy (all 44 diff
   lines are declarations, `use sizet`, `int(...)` at the core API), so the
   direction is to port those kinds into `src/casscf_cipsi` first, then
   delete — a core change with its own risk, and that module is not even in
   the CI closure. `fci_tc_bi/diagonalize_ci` is not a copy: it carries the
   `psi_coef` definition and is rewritten against the core wavefunction
   view in T6.
8. **T5 — Unify CI selection/PT2, in two steps** (`docs/specs/t5-selection-diff.md`,
   264 lines, is the evidence; 6 TC-physics items ≈90 lines, 9 drift items
   ≈82 lines plus 812 lines of two core files the fork lacks entirely; the
   fork last moved algorithmically at `a38bf009`, so every later core commit
   on `selection.irp.f` is drift by construction).
   **T5a — kernel interface, behaviour identical.** Core exposes
   `kernel_elem_l`/`kernel_elem_r` (transposed twin), `kernel_diag` (ε),
   `kernel_e0`, and `kernel_is_biorthogonal`; "metric" here is a **pair of
   coefficient arrays** `psi_selectors_coef_l/_r`, not a matrix. The TC
   module supplies them; no new linear algebra (`diag_nonsym_bi` suffices).
   Tests: a **kernel-level** τ=0 (an energy-only τ=0 cannot see a swapped
   left/right side), the eight references inside the T1b band, and the
   EN-swap A/B. Gate: A3 holds because nothing behavioural moves.
   **T5b — deliberate physics choices become parameters, then decisions.**
   The fork carries two choices core lacks: the **plain EN root**
   (`0.25·val/Δ`) where core uses `0.5·(√(Δ²+(2α)²)−Δ)` since `24d97450`,
   and **singles selection disabled** (the `select_singles` call commented
   out; core guard `caa11f20`). Expose both as parameters; decide each with
   the paper's numbers — doc 135 `tab:ip`, all-electron IP 789.88 mH, its
   own fc/all-e spread 0.20 mH — and pin the new references afterwards.
   Known silent-change classes to test explicitly: the EN-root gate
   perturbing the `-Ofast` instruction stream, `psi_selectors`/
   `psi_det_sorted` aliasing (safe only while `N_det_selectors = N_det`),
   and `do_diag` state coupling for `N_states > 1`.
   Also: `fock_diag_tmp` is built and never read on the TC path — its dead
   `allocate`+`build_fock_tmp`+`deallocate` per generator can go in T5a. **Denominator, settled by source**: the TC path
   already uses the bi-orthogonal TC diagonal — `fill_buffer_double` calls
   `diag_htilde_mu_mat_fock_bi_ortho(..., hii)` (`:923`), and `Hii` is that
   same case-insensitive variable, so a grep on `Hii` alone reads as an
   uninitialised Hermitian quantity and is wrong; this matches the 2023
   paper's `ε_i = ⟨χ_i|H_tc|Φ_i⟩`. The real deviation is the extra
   `E_shift` (`:805`, `psi_det_Hii(generator) − psi_configuration_Hii(j)`
   from core `diag_H_mat_elem`), a Hermitian configuration shift absent from
   the published equation: settle it with a one-case A/B at `E_shift = 0`
   against the paper's table, not by reading. **Behavioural drift found**:
   the fork's `select_singles` call is commented out, so TC selection never
   adds single excitations through that path (core guard `caa11f20`); the
   unification restores it, which is a results-changing fix and must be
   gated by the published TC-CIPSI numbers, not only by A3. **A3 therefore
   does not apply unchanged to T5**: restoring singles moves the energies on
   purpose, so T5's gate is τ=0 + the paper's table on a case both cover +
   an explicit new reference set pinned afterwards.
9. **T5c — Threading and transport harmonisation.** Audit every loop that
   moves: same OpenMP model as the core analogue, `nthreads_davidson` and
   friends instead of new knobs, no MPI/ZMQ branch beyond the constant.
   Bring the serial hot loops to parity where core is parallel
   (`ao_tc_eff_map/two_e_1bgauss_j{1,2}`, `slater_tc/slater_tc_opt_single`,
   `cipsi_tc_bi_ortho/get_d*` after checking the caller already
   parallelises — do not nest a second region). Measure scaling, do not
   assume it.
10. **T6 — Create the four core modules and move code.** Namespace providers
   and EZFIO keys, inert defaults, `README.rst` and `BEGIN_DOC` for every
   public item. `src/generators_full_tc` stops reading plugin providers.
   The TC drivers gain `json_init` and a JSON record: no TC number may be a
   stdout scrape (AGENTS.md §9).
11. **T7 — Remove the plugins.** Archive legacy per D5, drop the TC entries
    from `ci/plugins.txt`, regenerate the docs inventory and man pages.
12. **T8 — Tests in the core suite.** τ=0, `<L|R> = I`, residual norm,
    `H_tc^T` by explicit dot products, 3/4/5-index three-body additivity,
    and the JSON contract of the TC drivers.
13. **T9 — Optimise (hpc-coder).** Profile first; then the `H_tc` sigma and
    three-body apply, one kernel per tranche, paired end-to-end measurement
    in one clock regime, <10 ulp policy.

## Acceptance checks

All commands run in the T0 worktree after `source quantum_package.rc`.

- **A0** `git status --porcelain` is empty before T0 and the recorded base
  SHA is `origin/qp3`.
- **A1** `make` returns 0 with zero errors (repeat with ninja if the tree
  keeps the ninja build).
- **A2** Baseline as found, before any edit:
  `qp plugins install tc_scf non_h_ints_mu non_hermit_dav fci_tc_bi cipsi_tc_bi_ortho`
  then build (`ninja -f config/build.ninja` for Fortran, then
  `scripts/compilation/build_rust_tools.sh` for `data/executables`), then
  `bats plugins/local/tc_scf/11.tc_scf.bats
  plugins/local/tc_bi_ortho/31.tc_bi_ortho.bats
  plugins/local/fci_tc_bi/13.fci_tc_bi_ortho.bats`. Measured: 0 pass / 8
  fail (D-a..D-e), logs and corrected references in `tests/tc/refs/`.
  A2 is green only after T1b: 8/8 pass. **Pin definition**: bit-identity
  claims hash the *uncompressed* content of the wavefunction files, never
  the `.gz` archive — its gzip header embeds the EZFIO directory name, so
  the archive md5 changes when the fixture is renamed while the content is
  byte-identical (measured 2026-12-27: `psi_det` content `ff5cb98e…`,
  `psi_coef` content `2ffd4e4b…` under two directory names).
- **A2c (T5a)** `bats tests/tc/tools/kernel_check.bats` passes 2/2: the
  Hermitian kernel has `kernel_elem_l == kernel_elem_r` element-wise and
  `kernel_diag == i_H_j` to 1e-14; the TC kernel at u≡0 reproduces the
  fork element-wise (`mat_r`, diag, e0, coefficient slabs exact). The TC
  half writes the Cholesky vectors in its `fci` step and reads them in the
  kernel step: recomputing the serial pivoted Cholesky at 1e-12 on 25 AOs
  costs >40 min (measured), so a fresh TC run must never recompute it.
- **A3** After each task, the frozen energies hold: ≤2e-7 on the
  deterministic cases (`11`, `31`), and on the stochastic `13` within the
  measured determinism band of its protocol (7-draw distribution under the
  restored fork semantics: mean +1.36e-7 on the pin, std 1.9e-6, width
  5.7e-6 — the earlier 2.1e-7 band was a 3-draw underestimate). 1e-8 is
  met by no case. The bats tolerance, 2e-4, is a floor, not the target.
- **A4** τ=0: zero Jastrow, H2O/cc-pVDZ, `qp run fci` and the TC driver
  agree to |ΔE| < 1e-10 on the same determinant list. Measured 7.1e-14
  (H2O, N_det = 2815) and 6.7e-16 (H2, closed space); the check asserts the
  two programs saw the same N_det.
- **A5** Biorthogonality: `max |<L_i|R_j> - δ_ij| < 1e-10`, N_states=2,
  C/6-31G*.
- **A6** `git grep -n "plugins/local" -- src/` is empty and
  `scripts/module/module_handler.py print_descendant dummy` lists no plugin.
- **A6b** Transport and threading:
  `git grep -nE "zmq|IRP_IF MPI|MPI_Init|MPI_Comm|MPI_Allreduce|MPI_Bcast|use mpi" -- src plugins/local`
  is empty;
  `git grep -n "mpi_master" -- plugins/local` matches print guards only; the
  core `dummy` build links no MPI/ZMQ library (`otool -L` / `ldd` on the
  built binaries); the OpenMP scaling table (1, 2, 4, 8 threads) for the
  `H_tc` sigma and the TC RDM accumulation is in `tests/tc/refs/`, with the
  speedup at 8 threads ≥ 4× or the shortfall explained by Amdahl on the
  measured serial fraction.
- **A7** Core suite green **on Linux CI** (`TRAVIS=1 qp_test -a`, the job in
  `qp-test.yml`), plus the AI/docs gates (`ai/bin/check_ai.py`, docs
  no-diff) returning 0. On macOS `qp_test -a` aborts on the `qp_reset`/BSD
  `getopt` platform defect before reaching CIS/CISD/FCI/CASSCF/CCSD: local
  A7 is documented as unmeasured, never as green.

## Rejected alternatives

- `git mv plugins/local/* src/`: imports dead code and old spellings, no
  deduplication.
- Keep the plugin and only share the eigensolver: two Davidson loops keep
  disagreeing on edge cases, which is the reported problem.
- Let core CIPSI NEED TC modules: IRPF90 cycle, every non-TC user pays.
- `--without-transcorrelated` configure switch: extra build surface; lazy
  providers already gate the cost (revisit only with a measurement).
- Rewrite TC from scratch: throws away validated physics; the pinned
  references are the only safety net.
- Move before deduplicating: a 70k-line move is unreviewable and unfixable.

## Open points

- Distributed memory: QP3 has no MPI path at all (`cb30197c`), TC included.
  Scale-out is OpenMP-only; if MPI returns upstream, TC inherits the core
  path rather than growing its own (out of scope here).
- Maintainer acceptance of TC in `src/` and the added compile time.
- **Base**: `c9af922d` (PR #452, the ECP merge) since T0b, 2026-12-17. It
  rewrites `src/ao_one_e_ints` (`ecp_integrals.f90` +3576,
  `pseudopot.f90` −2127), the one-electron path TC sits on; every number in
  this spec was re-measured there. `external/ezfio` is at `35628af2`.
- **Correction to the T4 commit body.** It says `build_fock_tmp` feeds the
  TC PT2 denominators from Hermitian integrals; measurement of the code
  shows the denominator uses `diag_htilde_mu_mat_fock_bi_ortho` (the TC
  bi-orthogonal diagonal). `build_fock_tmp` still supplies the Fock diagonal
  used elsewhere in selection, so the deletion stands, but the record must
  not repeat the wrong premise; the T5 note is the correction of record.
- **Stale plugin pages are a cost of T3d.** Protecting symlinked modules
  from the prune keeps their pages alive but stops them being regenerated, so
  `docs/source/modules/cipsi_tc_bi_ortho.rst` still documents the deleted
  `build_fock_tmp_tc` (and a stale `IRPF90_man/build_fock_tmp_tc.l` would
  re-emit it even if regenerated). No gate catches this. It resolves itself
  only when T6/T7 make these modules real directories; do not hand-edit the
  generated page.
- **A7 is unmeasured here.** `qp_test -a` aborts on macOS in
  `src/hartree_fock/10.hf.bats` because `bin/qp_reset` needs GNU `getopt`
  (documented "Do not patch"), so CIS/CISD/FCI/CASSCF/CCSD are unmeasured,
  not green. The Linux CI job (`qp-test.yml`, `TRAVIS=1 qp_test -a`) is the
  only place that check is meaningful: it belongs to the PR, not to a local
  gate. The `trexio` export consumer of `N_csf`/`psi_configuration_to_psi_det`
  is likewise unexercised since the D-d2 fix.
- `tc_scf` is in the closure and reproduces its 2024 energies to ~5e-6; T2
  does not settle whether it forks `hartree_fock`/`scf_utils`. T4/T6
  decision deferred to the T5 semantic diff.
- Operational traps (worth keeping in the next briefs): a fresh worktree
  has no gitignored `lib/`/`include/`, so `configure` fails with "QMCkl not
  installed" until they are copied read-only; `ninja -f config/build.ninja`
  builds the Fortran layer only (`data/executables` needs
  `build_rust_tools.sh`); `machine-reserve run --wait 0` is broken
  (`flock: timeout must be greater than 0`), use `--wait 5`; a concurrent
  unreserved build can fill the disk and kill a reserved one with ENOSPC.
