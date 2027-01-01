# T6b file-movement manifest — AMENDED EXECUTION MANIFEST

Worktree `/Users/scemama/OpenCode/tmp/qp3-tc-core`, branch `tc/core-integration`,
HEAD `9f6d3933` + uncommitted T6a state. Date 2026-12-27. Nothing staged, nothing
committed; `/Users/scemama/qp3` untouched (read-only).

**AMENDMENT A/B (manager ruling, 2026-12-27):** step 7 moves only
`src/utils/biortho.irp.f`; `linear_algebra.irp.f` stays whole in `utils`, and
the thin D4 eigensolver wrapper is deferred to T6d. Step 6 follows readers:
only the explicitly reader-safe keys move; `tc_keywords` remains the interim
NEED carrier for the STAY-PLUGIN body sets and deferred keys until T7.

**Method.** The per-file table is driven by `docs/specs/tc-core-inventory.tsv`
(T2, 240 rows) but RE-DERIVED against the actual current closure: module list from
`scripts/module/module_handler.py print_descendant fci_tc_bi` (68 modules; the 17
CI plugin modules + core), file list from `git ls-files` per closure plugin module
plus the untracked T6a file `plugins/local/fci_tc_bi/kernel_loop_tc.irp.f`, line
counts from `wc -l` on the working tree. TSV rows that are now STALE (corrected
here): `cipsi_tc_bi_ortho/get_d.irp.f` 1933→864 lines (T5b prune, commit 9f6d3933);
`cipsi_tc_bi_ortho/{selection,energy,fock_diag}.irp.f` already deleted in committed
rounds T4/T5b; `cipsi_tc_bi_ortho/{cipsi,stochastic_cipsi,write_cipsi_json}.irp.f`
deleted by T6a (uncommitted `D`); `fci_tc_bi` gained `audit_sorted_tc.irp.f`,
`kernel_check_tc.irp.f`, `kernel_loop_tc.irp.f` (new); `fci_tc_bi_ortho.irp.f`
107→113 lines; `tc_keywords/EZFIO.cfg` lost `[selection_tc]` (T6a).

**Scope of the table:** every `.irp.f` under `plugins/local/` in the TC closure =
**168 files** (167 tracked + 1 untracked). Plugin modules NOT in the closure
(`slater_tc_no_opt`, `old_delta_tc_qmc`, `casscf_tc_bi`, `tc_int`, `tc_progs`,
`extra_basis_int`, `mo_localization`, `basis_correction`, `tuto_plugins`,
`gpu_*`) are out of scope here; their D5 deletions are T6e's list.
`plugins/local/qmckl` has no `.irp.f` (only `qmckl.F90`) — stays as-is.

**Verdict totals: MOVE 142 · MOVE+ADAPT 17 · DELETE 5 (4 D5-safe-now + 1
pending caller-grep) · STAY-PLUGIN 4.** Per target module: `src/tc_hamiltonian`
111 (+2 DELETE), `src/bi_ortho` 13 (+1 DELETE, + core-internal move from
`src/utils`), `src/tc_scf` 17, `src/transcorrelated` 18 (+2 DELETE, +3 STAY).

---

## 1. Module map

### 1a. `src/bi_ortho` — left/right MOs and CI vectors, biorthogonalisation, eigensolver wrapper

- **Reconciliation with existing `src/biortho` (T3a): KEEP SEPARATE.** `src/biortho`
  is the T3a *test* module (program `test_biortho`, `05.biortho.bats` 4/4 gate);
  `src/bi_ortho` is the D4 *library* module. Reasons: (i) the test module's
  separation from `src/utils` was deliberate (utils↔ezfio_files NEED cycle, per its
  README) — merging library code into the test module would drag the test program
  into every consumer's build; (ii) the standing gate path
  `bats src/biortho/05.biortho.bats` must not move; (iii) the name pair
  `biortho`/`bi_ortho` is cosmetic but the docs pages and the RAG corpus
  (`__<module>` suffixing) stay distinct. After T3a's utility file moves out of
  `src/utils` into `src/bi_ortho`, `src/biortho/NEED` gains `bi_ortho`.
  `linear_algebra.irp.f` and its Hermitian-closure callers are unchanged.
  **Stale-state finding fixed in T6b:** `src/biortho/README.rst` claimed a case f
  calling `non_hrmt_real_diag`; the program actually has five synthetic cases
  (a-e) and calls `diag_nonsym_bi`, `diag_nonsym_right`, and the `bi_ortho_*`
  utilities. Reconcile README + NEED + generated symlinks to the amended graph:
  `bi_ortho ezfio_files tc_keywords` (the last is the interim body-set carrier).
- **NEED (proposed, finalize at move):** `utils ezfio_files determinants mo_basis`.
- **README scope:** bi-orthogonal left/right MO coefficients (`mo_l_coef`,
  `mo_r_coef`), the TC wavefunction's left/right CI vector view (`psi_coef =
  |l·r|` in memory, right vector on disk — T6d audit pending), the sorted TC
  determinant list (`psi_det_sorted_tc` family), biorthogonalisation utilities
  (`bi_ortho_check/normalize/qr/get_degen`), and the T3a eigensolver wrapper
  (`bi_ortho_*`, moved from
  `src/utils/biortho.irp.f`; `diag_nonsym_bi` and the general linear-algebra
  routines stay in `utils`. The thin D4 wrapper is deferred to T6d).
- **EZFIO groups owned:** `mo_r_coef`, `mo_l_coef`, `mo_r_coef_read`,
  `mo_l_coef_read` (from plugin `bi_ortho_mos` — **group rename
  `bi_ortho_mos`→`bi_ortho`**); `psi_l_coef_bi_ortho`, `psi_r_coef_bi_ortho`
  (from plugin `tc_bi_ortho` — **rename `tc_bi_ortho`→`bi_ortho`**). These are
  `interface: ezfio` array keys with no `default:` — inert-default requirement is
  trivially met (no default changes); old fixtures carrying `bi_ortho_mos/` or
  `tc_bi_ortho/` group dirs are rebuilt fresh, never renamed in place (see §3c).
- **Plugin files landing here:** `bi_ortho_mos/{mos_rl,overlap,bi_density,
  bi_ort_mos_in_r,grad_bi_ort_mos_in_r}.irp.f` (MOVE); `bi_ortho_mos/
  bi_ort_mos_in_r_old.irp.f` (MOVE to `src/bi_ortho` per the step-6 blocker ruling); `tc_bi_ortho/
  {psi_r_l_prov,psi_det_tc_sorted}.irp.f` (MOVE / MOVE+ADAPT);
  `tc_h_eigvectors.irp.f` STAY-PLUGIN in `cipsi_tc_bi_ortho` (placement rule);
  `fci_tc_bi/diagonalize_ci.irp.f` (MOVE+ADAPT); `non_hermit_dav/{biorthog,
  gram_schmit,project,utils}.irp.f` (MOVE+ADAPT — prune if superseded by the T3a
  port in `src/utils/biortho.irp.f`; verify callers at move time).

### 1b. `src/tc_hamiltonian` — one-/effective two-/three-body pieces, the sigma apply

- **NEED (proposed):** `determinants mo_basis mo_one_e_ints mo_two_e_ints
  ao_one_e_ints ao_two_e_ints ao_basis becke_numerical_grid dft_utils_in_r nuclei
  electrons hamiltonian mu_of_r qmckl libcint_ao_integrals trexio bi_ortho`
  (finalize with `print_descendant` at move time). One-way D3: core modules only.
- **README scope:** the transcorrelated Hamiltonian's integral pieces — effective
  potential maps (`ao_tc_eff_map`), Jastrow/μ-of-r one- and two-electron integrals
  and derivatives (`non_h_ints_mu`, `jastrow`), bi-orthogonal and normal-ordered
  three-body pieces (`bi_ort_ints`, `ortho_three_e_ints`, `normal_order_old`
  live files), Slater-determinant TC matrix elements and the sigma apply
  (`slater_tc`, `tc_bi_ortho/h_tc_u0`, `non_hermit_dav/htilde_mat`,
  `fci_tc_bi/copy_wf`), and the TC `get_d*` matrix-element support routines.
- **EZFIO groups owned:** all 37 `jastrow` keys (**rename `jastrow`→`tc_hamiltonian`**),
  plus these reader-safe `tc_keywords` keys (**rename to `tc_hamiltonian`**):
  `three_body_h_tc`, `three_e_[345]_idx_term`, `double_normal_ord`,
  `noL_standard`, `tc_grid[12]_[ar]`, `tc_integ_type`, `ao_to_mo_tc_n3`,
  `mu_r_ct`, `beta_rho_power`, `zeta_erf_mu_of_r`,
  `io_tc_integ`, `io_tc_norm_ord`, and `tc_save_mem_loops`.
  `transpose_two_e_int`, `pure_three_body_h_tc`, `core_tc_op`, and
  `im_thresh_tc` STAY in
  `tc_keywords`: the first is read by both STAY-PLUGIN body sets, and the last
  two have readers in `bi_ortho`. **Inert defaults:** every `default:` value is
  carried over verbatim — non-TC runs never read these keys.
- **Plugin files landing here:** 111 files — all of `ao_many_one_e_ints` (16),
  `ao_tc_eff_map` (10), `non_h_ints_mu` (38, incl. 16 unreferenced
  debug/test/plot programs flagged as T6e deletion candidates), `jastrow` (7),
  `bi_ort_ints` library files (15), `ortho_three_e_ints` (2), `slater_tc` (7),
  `normal_order_old/{normal_ordered,normal_ordered_contractions}` (2, live —
  D5 archive blocked until `slater_tc`'s NEED on `normal_order_old` is dropped,
  T6e), `non_hermit_dav/htilde_mat`, `tc_bi_ortho/{h_tc_u0,symmetrized_3_e_int}`,
  `cipsi_tc_bi_ortho/get_d*.irp.f` (7), `fci_tc_bi/copy_wf`,
  `spher_harm/{assoc_gaus_pol,spher_harm_func,routines_test}` (3);
  `normal_order_old/{normal_ordered_old,normal_ordered_v0}` (DELETE, D5).

### 1c. `src/tc_scf` — Fock builder passed to the generic SCF driver

- **Name-collision reconciliation:** `tc_scf` is ALSO an existing plugin
  (`plugins/local/tc_scf`, currently symlinked as `src/tc_scf`). The core module
  **replaces the plugin of the same name**: first remove the `src/tc_scf` symlink
  (plugin uninstall), then create the real `src/tc_scf/` directory and move the
  plugin's files into it. Because group = module name and the name is unchanged,
  **the EZFIO group `tc_scf` does NOT rename** — `tcscf_energy`,
  `converged_tcscf`, `max_dim_diis_tcscf`, `level_shift_tcscf`, `thresh_tcscf`,
  `n_it_tcscf_max`, `tc_Brillouin_Right` keep their paths; **no fixture or bats
  breakage** (`qp get tc_scf tcscf_energy` in `11.tc_scf.bats` keeps working).
  Program names are unchanged (`tc_scf`, `diis_history_qp_test`,
  `minimize_tc_angles`, `molden_lr_mos`, `print_overlap_bi_ort`,
  `write_ao_2e_tc_integ`) — only their binary paths in `data/executables` change.
- **NEED (proposed):** `hartree_fock scf_utils bi_ortho tc_hamiltonian`
  (was: `hartree_fock bi_ortho_mos ortho_three_e_ints bi_ort_ints tc_keywords
  non_hermit_dav`).
- **README scope:** the TC-SCF Fock builder (AO and MO Fock matrices of H̃,
  `fock_tc*`), the bi-orthogonal TC-SCF DIIS/damping loops passed to the generic
  SCF driver, left/right angle minimization, and the TC-SCF driver program.
- **Plugin files landing here:** all 17 `tc_scf` `.irp.f` (MOVE, verbatim).

### 1d. `src/transcorrelated` — thin drivers over core FCI/CIPSI/casscf

- **NEED (proposed):** `cipsi perturbation json davidson_undressed bi_ortho
  tc_hamiltonian tc_scf generators_full_tc mol_properties two_rdm_routines`
  (finalize at move time). Carries NO body-set names (see §3a) — the two TC body
  sets stay in their plugin modules in T6b.
- **README scope:** the TC driver programs (`fci_tc_bi_ortho`, `diagonalize_tc_h`,
  `pt2_tc`, `kernel_check_tc`, `audit_sorted_tc`, `bi_ort_ints`, `spher_harm`),
  the TC selector/space-class providers (moved verbatim; rename debt is T7), TC PT2 routines,
  and the TC property/natorb/QMC-interface drivers.
- **EZFIO groups owned:** `tc_gs_energy`, `tc_gs_var` (from `tc_bi_ortho`,
  renamed to `transcorrelated`). The other `tc_keywords` keys in the former
  §1d list STAY in the interim `tc_keywords` carrier; `tc_save_mem_loops` is
  the sole exception and moves to `tc_hamiltonian` because its reader is there.
  In particular `pt2_en_root` and `do_singles_selection` STAY with the
  STAY-PLUGIN selection body set. `energy`, `energy_pt2`, and `cipsi_tc` also
  STAY with `fci_tc_bi/save_energy.irp.f` per the recorded caller ruling.
  Defaults carried verbatim (inert).
- **Plugin files landing here:** 18 files (see §2 table).

---

## 2. Per-file manifest (168 files, current working tree)

Verdicts: **MOVE** (verbatim to target) · **MOVE+ADAPT** (what adapts named) ·
**DELETE** (D5 class; `save_energy` is pending-verification) · **STAY-PLUGIN**
(why + T6e/T6d fate). Line counts from `wc -l` today.

### plugins/local/ao_many_one_e_ints → src/tc_hamiltonian (16, all MOVE)
Effective-potential one-electron integrals in the AO basis; they are the AO-side
counterparts of the TC effective potential, no core analogue exists (TSV
"unique" across the board).

| file | lines | verdict | reason |
|---|---|---|---|
| ao_erf_gauss.irp.f | 1439 | MOVE | erf-Gauss one-e integrals, TC potential |
| ao_erf_gauss_grad.irp.f | 158 | MOVE | gradient of the same |
| ao_gaus_gauss.irp.f | 516 | MOVE | Gaussian product integrals |
| grad2_jmu_manu.irp.f | 563 | MOVE | Jastrow-μ gradient machinery |
| grad2_jmu_modif.irp.f | 504 | MOVE | modified variant, live in closure |
| grad_lapl_jmu_manu.irp.f | 387 | MOVE | Laplacian variant |
| grad_lapl_jmu_modif.irp.f | 555 | MOVE | modified variant |
| grad_related_ints.irp.f | 438 | MOVE | related gradient integrals |
| lin_fc_rsdft.irp.f | 576 | MOVE | linear-response RS-DFT pieces |
| list_grid.irp.f | 61 | MOVE | grid lists |
| listj1b_sorted.irp.f | 198 | MOVE | J1b lists (sorted) |
| prim_int_erf_gauss.irp.f | 195 | MOVE | primitive erf integrals |
| prim_int_gauss_gauss.irp.f | 344 | MOVE | primitive Gauss integrals |
| stg_gauss_int.irp.f | 121 | MOVE | STO-Gauss integrals |
| taylor_exp.irp.f | 101 | MOVE | Taylor expansion utilities |
| xyz_grad_xyz_ao_pol.irp.f | 357 | MOVE | AO polarization gradients |

### plugins/local/ao_tc_eff_map → src/tc_hamiltonian (10, all MOVE)
Effective-potential integral maps; `two_e_1bgauss_j{1,2}` are the T5c
serial-vs-parallel parity candidates — move verbatim now, parity work is T5c/T9.

| file | lines | verdict | reason |
|---|---|---|---|
| compute_ints_eff_pot.irp.f | 69 | MOVE | effective-potential integral driver |
| map_integrals_eff_pot.irp.f | 319 | MOVE | effective-potential map builder |
| one_e_1bgauss_grad2.irp.f | 267 | MOVE | 1bgauss gradient |
| one_e_1bgauss_lap.irp.f | 241 | MOVE | 1bgauss Laplacian |
| one_e_1bgauss_nonherm.irp.f | 315 | MOVE | non-Hermitian 1bgauss |
| providers_ao_eff_pot.irp.f | 115 | MOVE | AO effective-potential providers |
| two_e_1bgauss_j1.irp.f | 726 | MOVE | two-e 1bgauss j1 (T5c parity candidate) |
| two_e_1bgauss_j2.irp.f | 730 | MOVE | two-e 1bgauss j2 (T5c parity candidate) |
| two_e_ints_gauss.irp.f | 332 | MOVE | Gaussian two-e integrals |
| useful_sub.irp.f | 409 | MOVE | shared utilities |

### plugins/local/bi_ort_ints → src/tc_hamiltonian (15 MOVE) + src/transcorrelated (1 MOVE)
`bi_ort_ints.irp.f` is `program bi_ort_ints` → driver → transcorrelated.
`no_dressing_naive`, `three_body_ijmk_old`, `three_body_ijmkl_old` are D5
"needs-an-edit" (referenced by live benchmarks) → MOVE, flagged T6e review.
`semi_num_ints_mo_old` is load-bearing (`int2_grad1_u12_bimo_transp`) → MOVE,
cannot be deleted.

| file | lines | verdict | reason |
|---|---|---|---|
| bi_ort_ints.irp.f | 628 | MOVE → transcorrelated | program bi_ort_ints (driver) |
| biorthog_mo_for_h.irp.f | 188 | MOVE | bi-orthogonal MO transform for H |
| no_dressing.irp.f | 1764 | MOVE | no-dressing energy machinery |
| no_dressing_energy.irp.f | 66 | MOVE | no-dressing energy |
| no_dressing_naive.irp.f | 512 | MOVE (flag T6e) | D5 need-an-edit: referenced by live benchmarks |
| one_e_bi_ort.irp.f | 69 | MOVE | one-e bi-orthogonal integrals |
| semi_num_ints_mo.irp.f | 59 | MOVE | semi-numerical MO integrals |
| semi_num_ints_mo_old.irp.f | 370 | MOVE | D5 load-bearing (int2_grad1_u12_bimo_transp) — NOT deletable |
| three_body_ijm.irp.f | 390 | MOVE | three-body i,j,m |
| three_body_ijmk.irp.f | 234 | MOVE | three-body i,j,m,k |
| three_body_ijmk_n4.irp.f | 498 | MOVE | three-body n4 variant |
| three_body_ijmk_old.irp.f | 290 | MOVE (flag T6e) | D5 need-an-edit: live benchmarks |
| three_body_ijmkl.irp.f | 250 | MOVE | three-body i,j,m,k,l |
| three_body_ijmkl_old.irp.f | 295 | MOVE (flag T6e) | D5 need-an-edit: live benchmarks |
| three_body_ints_bi_ort.irp.f | 254 | MOVE | bi-orthogonal three-body integrals |
| total_twoe_pot.irp.f | 394 | MOVE | total two-e potential |

### plugins/local/bi_ortho_mos → src/bi_ortho (5 MOVE) + DELETE (1, D5)

| file | lines | verdict | reason |
|---|---|---|---|
| bi_density.irp.f | 129 | MOVE | bi-orthogonal density |
| bi_ort_mos_in_r.irp.f | 76 | MOVE | MOs in R-space |
| bi_ort_mos_in_r_old.irp.f | 142 | **MOVE → src/bi_ortho** | only reader is src/transcorrelated/bi_ort_ints.irp.f; manager ruling |
| grad_bi_ort_mos_in_r.irp.f | 116 | MOVE | gradient of MOs in R |
| mos_rl.irp.f | 250 | MOVE | left/right MO coefficients (mo_l/r_coef) |
| overlap.irp.f | 278 | MOVE | bi-orthogonal overlap |

### plugins/local/cipsi_tc_bi_ortho → tc_hamiltonian (7) + transcorrelated (2) + STAY (1)
After the T5b rewire, `kernel_tc.irp.f` provides `get_d0/get_d1/get_d2` (TC
bodies); live callers of the `get_d*.irp.f` support subroutines
(`get_d0_new`, `get_d3_htc`, `get_phase_bi`, …) exist only inside the plugin
itself — **at move time, git-grep each defined symbol tree-wide; files with zero
live callers outside the file set are pruned in the move (record the grep;
kernel_check 2/2 is the gate), the rest move verbatim.**

| file | lines | verdict | reason |
|---|---|---|---|
| get_d.irp.f | 864 | MOVE+ADAPT → tc_hamiltonian | prune dead support routines if caller-grep confirms (see above); also drops the duplicate `get_phase_bi` (core `src/cipsi/selection.irp.f:125` has the same function — semantically equal modulo `int()` casts) |
| get_d0_good.irp.f | 144 | MOVE+ADAPT → tc_hamiltonian | same prune rule |
| get_d0_transp.irp.f | 113 | MOVE+ADAPT → tc_hamiltonian | same prune rule |
| get_d1_good.irp.f | 460 | MOVE+ADAPT → tc_hamiltonian | same prune rule |
| get_d1_transp.irp.f | 364 | MOVE+ADAPT → tc_hamiltonian | same prune rule |
| get_d2_good.irp.f | 310 | MOVE+ADAPT → tc_hamiltonian | same prune rule |
| get_d2_transp.irp.f | 240 | MOVE+ADAPT → tc_hamiltonian | same prune rule |
| kernel_tc.irp.f | 445 | **STAY-PLUGIN** | TC body set of the selection kernel (Ruling-5 pattern); Hermitian twin in core `src/selectors_kernel/selection_kernel.irp.f`; must never share a closure with it (§3a). T6e/T7 re-evaluates. |
| pt2.irp.f | 84 | MOVE → transcorrelated | `tc_pt2` called by program `pt2_tc` (T4 note: "a T6 move only") |
| pt2_stoch_routines.irp.f | 10 | MOVE → transcorrelated | stochastic PT2 routines |

### plugins/local/fci_tc_bi → transcorrelated (6) + tc_hamiltonian (1) + bi_ortho (1) + DELETE (1) + STAY (1)

| file | lines | verdict | reason |
|---|---|---|---|
| audit_sorted_tc.irp.f | 66 | MOVE → transcorrelated | program audit_sorted_tc (driver over the sorted TC wf) |
| class.irp.f | 12 | MOVE+ADAPT → transcorrelated | literal copy of `src/fci/class.irp.f`; providers `do_ddci/do_only_cas/do_only_1h1p` also exist in `src/fci`, `src/casscf_cipsi`, `src/mo_optimization` (all in `dummy`'s closure) → **rename `tc_do_ddci` etc. + adapt call sites in `src/cipsi/selection.irp.f`** (they are used there) |
| copy_wf.irp.f | 225 | MOVE+ADAPT → tc_hamiltonian | TC sigma-buffer copy (`copy_H_apply_buffer_to_wf_tc`); called by the TC loop bodies that stay in the plugin — keep provider names, no collision found |
| diagonalize_ci.irp.f | 45 | MOVE+ADAPT → bi_ortho | carries the `psi_coef = |l·r|` in-memory definition; rewrite against the core wavefunction view is T6d's consumer audit — move token-identical now |
| fci_tc_bi_ortho.irp.f | 113 | MOVE → transcorrelated | program fci_tc_bi_ortho (thin driver over core cipsi) |
| kernel_check_tc.irp.f | 388 | MOVE → transcorrelated | program kernel_check_tc (gate tool; `qp run` name unchanged) |
| kernel_loop_tc.irp.f | 203 | **STAY-PLUGIN** | TC body set of the 8 `kernel_cipsi_*` loop hooks; Hermitian twin in `src/selectors_kernel/cipsi_loop_hooks.irp.f`; never share a closure (§3a). Untracked T6a file — becomes tracked at the next commit. |
| pt2_tc.irp.f | 44 | MOVE → transcorrelated | program pt2_tc |
| save_energy.irp.f | 9 | **DELETE (pending caller-grep)** | near-copy (0.972) of `src/fci/save_energy.irp.f`; after T6a no live caller in the TC closure (`kernel_loop_tc.irp.f` does not call it — verified); its only output key is read by nothing (T4). If the grep finds a caller, fall back to MOVE+ADAPT with a `tc_` rename. Collides by name with `src/fci`/`src/ccsd`/`src/casscf_cipsi`/`src/mo_optimization`/`src/mrci` if moved into a `dummy`-NEEDed module. |
| selectors.irp.f | 74 | MOVE+ADAPT → transcorrelated | load-bearing for the rewired core driver (`src/cipsi/selection.irp.f`, `src/cipsi_utils/pt2_omp.irp.f`, `src/perturbation/*` reference `psi_selectors`); providers `threshold_selectors/N_det_selectors/psi_selectors/psi_selectors_coef/psi_selectors_coef_transp/psi_selectors_size` collide with `selectors_full`/`selectors_cassd`/`selectors_utils` (all in `dummy`'s closure) → **rename with `_tc` suffix (the file already carries `psi_selectors_coef_tc` twins — extend the pattern) + adapt the core call sites** under `.not. kernel_is_hermitian` (Ruling-5 hook shape) |

### plugins/local/jastrow → src/tc_hamiltonian (7, all MOVE)
Jastrow factor parameters and fitting; EZFIO group `jastrow` renames to
`tc_hamiltonian` (§3c — bats impact).

| file | lines | verdict | reason |
|---|---|---|---|
| bh_param.irp.f | 166 | MOVE | Boys-function Jastrow params |
| env_param.irp.f | 70 | MOVE | env (Sum_Gauss) params |
| fit_j.irp.f | 578 | MOVE | Jastrow fitting |
| fit_potential.irp.f | 335 | MOVE | potential fitting |
| fit_slat_gauss.irp.f | 94 | MOVE | Slater-Gauss fitting |
| jast_1e_param.irp.f | 73 | MOVE | one-e Jastrow params |
| listj1b.irp.f | 375 | MOVE | J1b lists |

### plugins/local/non_h_ints_mu → src/tc_hamiltonian (38)
22 library files MOVE; 16 unreferenced debug/test/plot/print **programs** MOVE
along (thematically integral-side) and are **flagged as T6e D5-style deletion
candidates** (no bats coverage per TSV; deletion beyond D5 needs the parent's
ruling at T6e).

| file | lines | verdict | reason |
|---|---|---|---|
| deb_aos.irp.f | 96 | MOVE (flag T6e) | program deb_Aos — debug |
| deb_deriv_mu.irp.f | 28 | MOVE (flag T6e) | program — debug |
| deb_j_bump.irp.f | 102 | MOVE (flag T6e) | program — debug |
| deb_j_gauss.irp.f | 64 | MOVE (flag T6e) | program — debug |
| deb_j_mu_of_r.irp.f | 101 | MOVE (flag T6e) | program — debug |
| deb_j_psi.irp.f | 136 | MOVE (flag T6e) | program — debug |
| deb_mos.irp.f | 102 | MOVE (flag T6e) | program — debug |
| debug_fit.irp.f | 459 | MOVE (flag T6e) | program — debug |
| debug_integ_jmu_modif.irp.f | 791 | MOVE (flag T6e) | program — debug |
| grad_squared.irp.f | 128 | MOVE | gradient-squared integrals |
| grad_squared_manu.irp.f | 302 | MOVE | manual variant |
| grad_tc_int.irp.f | 225 | MOVE | TC integral gradients |
| j12_nucl_utils.irp.f | 603 | MOVE | J1/J2 nuclear utilities |
| j_bump.irp.f | 90 | MOVE | bump-function integrals |
| jast_1e.irp.f | 301 | MOVE | one-e Jastrow integrals |
| jast_1e_utils.irp.f | 455 | MOVE | one-e Jastrow utilities |
| jast_2e_utils.irp.f | 405 | MOVE | two-e Jastrow utilities |
| jast_deriv.irp.f | 241 | MOVE | Jastrow derivatives |
| jast_deriv_mu_of_r.irp.f | 306 | MOVE | μ-of-r derivatives |
| jast_deriv_utils.irp.f | 950 | MOVE | derivative utilities |
| jast_deriv_utils_vect.irp.f | 1078 | MOVE | vectorized derivatives |
| jastrow_psi.irp.f | 128 | MOVE | Jastrow wavefunction factor |
| mu_of_r.irp.f | 43 | MOVE | μ-of-r provider |
| mu_of_r_mean_field.irp.f | 170 | MOVE | mean-field μ |
| new_grad_tc_manu.irp.f | 205 | MOVE | manual TC gradients |
| numerical_integ.irp.f | 564 | MOVE | numerical integration |
| plot_j_gauss.irp.f | 59 | MOVE (flag T6e) | program — plot |
| plot_mo.irp.f | 19 | MOVE (flag T6e) | program — plot |
| plot_mu_of_r.irp.f | 40 | MOVE (flag T6e) | program — plot |
| pot_j_gauss.irp.f | 146 | MOVE | Jastrow potential |
| print_j1ecoef_info.irp.f | 78 | MOVE (flag T6e) | program — print |
| print_jastrow_psi.irp.f | 16 | MOVE (flag T6e) | program — print |
| qmckl.irp.f | 197 | MOVE | QMCkl interface for TC integrals |
| tc_integ.irp.f | 401 | MOVE | TC integrals |
| tc_integ_num.irp.f | 166 | MOVE | numerical TC integrals |
| test_mu_of_r_tc.irp.f | 161 | MOVE (flag T6e) | program — test |
| test_non_h_ints.irp.f | 1595 | MOVE (flag T6e) | program — test |
| total_tc_int.irp.f | 353 | MOVE | total TC integral |

### plugins/local/non_hermit_dav → bi_ortho (4 MOVE+ADAPT) + tc_hamiltonian (1 MOVE) + STAY (1)

| file | lines | verdict | reason |
|---|---|---|---|
| biorthog.irp.f | 456 | MOVE+ADAPT → bi_ortho | biorthogonalisation; prune if superseded by the T3a port `src/utils/biortho.irp.f` (verify callers at move time) |
| gram_schmit.irp.f | 61 | MOVE+ADAPT → bi_ortho | Gram-Schmidt; same supersession check |
| htilde_mat.irp.f | 99 | MOVE → tc_hamiltonian | the H̃ matrix — Hamiltonian piece |
| lapack_diag_non_hermit.irp.f | 2962 | **STAY-PLUGIN** | the non-Hermitian Davidson/LAPACK loop — D2 deletion is T6d's eigensolver-adoption decision; also referenced by `src/biortho` case f per its (stale) README — reconcile first |
| project.irp.f | 61 | MOVE+ADAPT → bi_ortho | projection utilities; same supersession check |
| utils.irp.f | 326 | MOVE+ADAPT → bi_ortho | non-Hermitian utilities; same supersession check |

### plugins/local/normal_order_old → tc_hamiltonian (2 MOVE) + DELETE (2, D5)
`normal_ordered` + `normal_ordered_contractions` (2085 l.) are LIVE
(`slater_tc` NEEDs `normal_order_old`) — D5 archiving is blocked until that NEED
is dropped (T6e). The `_old`/`_v0` files are D5 safe-now.

| file | lines | verdict | reason |
|---|---|---|---|
| normal_ordered.irp.f | 940 | MOVE | live normal ordering (dragged by slater_tc NEED) |
| normal_ordered_contractions.irp.f | 2085 | MOVE | live contractions (same NEED) |
| normal_ordered_old.irp.f | 440 | **DELETE** | D5 safe-now archive |
| normal_ordered_v0.irp.f | 1048 | **DELETE** | D5 safe-now archive |

### plugins/local/ortho_three_e_ints → src/tc_hamiltonian (2, all MOVE)

| file | lines | verdict | reason |
|---|---|---|---|
| io_6_index_tensor.irp.f | 63 | MOVE | 6-index tensor I/O |
| mu_j_ints_usual_mos.irp.f | 201 | MOVE | μ·J integrals in usual MOs |

### plugins/local/slater_tc → src/tc_hamiltonian (7, all MOVE)
The Slater-determinant TC matrix elements — the sigma-apply core of D4.
`slater_tc_opt_single` is a T5c serial-vs-parallel parity candidate.

| file | lines | verdict | reason |
|---|---|---|---|
| h_mat_triple.irp.f | 216 | MOVE | triple-excitation H_tc elements |
| h_tc_s2_u0.irp.f | 812 | MOVE | H_tc·u0 with spin adaptation |
| slater_tc_opt.irp.f | 231 | MOVE | optimized Slater TC driver routines |
| slater_tc_opt_diag.irp.f | 854 | MOVE | diagonal optimization |
| slater_tc_opt_double.irp.f | 598 | MOVE | double excitations |
| slater_tc_opt_single.irp.f | 791 | MOVE | single excitations (T5c parity candidate) |
| tc_hmat.irp.f | 78 | MOVE | TC Hamiltonian matrix elements |

### plugins/local/spher_harm → tc_hamiltonian (3 MOVE) + transcorrelated (1 MOVE)

| file | lines | verdict | reason |
|---|---|---|---|
| assoc_gaus_pol.irp.f | 50 | MOVE → tc_hamiltonian | associated Gaussian polynomials |
| routines_test.irp.f | 231 | MOVE → tc_hamiltonian | test routines (flag T6e review) |
| spher_harm.irp.f | 7 | MOVE → transcorrelated | `program spher_harm` (driver/test) |
| spher_harm_func.irp.f | 164 | MOVE → tc_hamiltonian | spherical harmonics functions |

### plugins/local/tc_bi_ortho → bi_ortho (3) + tc_hamiltonian (2) + transcorrelated (8) + DELETE (1) + STAY (1)

| file | lines | verdict | reason |
|---|---|---|---|
| dav_h_tc_s2.irp.f | 561 | **STAY-PLUGIN** | TC Davidson loop (near-copy of core `dav_general_mat`); D2 eigensolver adoption is T6d — delete or adopt there |
| diagonalize_tc_h.irp.f | 131 | MOVE → transcorrelated | program diagonalize_tc_h (fixed-space TC diagonalization; bats 31 target) |
| e_corr_bi_ortho.irp.f | 112 | MOVE → transcorrelated | bi-orthogonal correlation energy driver |
| h_tc_u0.irp.f | 782 | MOVE+ADAPT → tc_hamiltonian | TC sigma apply on u0 (near-copy of core `davidson/u0_h_u0` — semantic diff at move time) |
| psi_det_tc_sorted.irp.f | 173 | MOVE → bi_ortho | provides `psi_det_sorted_tc` family — **the provider `src/generators_full_tc` must stop reading from the plugin** (§4) |
| psi_left_qmc.irp.f | 50 | MOVE → transcorrelated | QMC left-vector interface |
| psi_r_l_prov.irp.f | 265 | MOVE+ADAPT → bi_ortho | left/right CI vector providers; overwrites `psi_coef` with the right vector on save — T6d consumer audit pending, move token-identical |
| spin_mulliken.irp.f | 120 | MOVE → transcorrelated | spin Mulliken properties |
| symmetrized_3_e_int.irp.f | 153 | MOVE → tc_hamiltonian | symmetrized three-e integrals |
| tc_h_eigvectors.irp.f | 428 | STAY-PLUGIN → `plugins/local/cipsi_tc_bi_ortho` | placement rule: readers are kernel_tc and TC drivers; own deps include tc_hamiltonian/davidson_keywords |
| tc_natorb.irp.f | 236 | MOVE → transcorrelated | TC natural orbitals |
| tc_prop.irp.f | 164 | MOVE → transcorrelated | TC properties driver |
| tc_utils.irp.f | 160 | MOVE → transcorrelated | TC driver utilities |
| test_spin_dens.irp.f | 31 | MOVE → transcorrelated | spin-density test program |
| two_rdm_naive.irp.f | 184 | **DELETE** | D5 safe-now archive |

### plugins/local/tc_scf → src/tc_scf (17, all MOVE — same module name, group `tc_scf` unchanged)

| file | lines | verdict | reason |
|---|---|---|---|
| biorthogonal_scaling_provider.irp.f | 28 | MOVE | bi-orthogonal scaling provider |
| diago_bi_ort_tcfock.irp.f | 208 | MOVE | bi-orthogonal TC-Fock diagonalization |
| diis_history_qp_test.irp.f | 64 | MOVE | program (test) |
| diis_tcscf.irp.f | 187 | MOVE | TC-SCF DIIS |
| fock_tc.irp.f | 1111 | MOVE | TC Fock builder (core of the module) |
| fock_tc_core.irp.f | 470 | MOVE | TC Fock core pieces |
| fock_tc_mo_tot.irp.f | 157 | MOVE | total MO TC-Fock |
| fock_three_bi_ortho.irp.f | 469 | MOVE | three-body bi-orthogonal Fock |
| minimize_tc_angles.irp.f | 26 | MOVE | program (angle minimization) |
| molden_lr_mos.irp.f | 497 | MOVE | program (left/right MOs to Molden) |
| print_overlap_bi_ort.irp.f | 13 | MOVE | program (bi-orthogonal overlap print) |
| rh_tcscf_diis.irp.f | 288 | MOVE | RHF TC-SCF DIIS loop |
| routines_rotates.irp.f | 516 | MOVE | MO rotation routines |
| tc_scf.irp.f | 107 | MOVE | `program tc_scf` driver |
| tc_scf_dm.irp.f | 52 | MOVE | TC-SCF density matrix |
| tc_scf_energy.irp.f | 54 | MOVE | TC-SCF energy provider (`tcscf_energy`) |
| write_ao_2e_tc_integ.irp.f | 56 | MOVE | program (AO two-e TC integrals to disk) |

### Already deleted (context, not in the 168)
`cipsi_tc_bi_ortho/{cipsi,stochastic_cipsi,write_cipsi_json}.irp.f` (T6a,
uncommitted `D`); `cipsi_tc_bi_ortho/{selection,energy,fock_diag}.irp.f`
(committed T4/T5b); `cipsi_tc_bi_ortho/pouet` (D5, not `.irp.f`).

---

## 3. Collisions, body sets, and the rename map

### 3a. Body-set invariant (binding)
Two name-identical body-set pairs exist by design (Ruling-5 / D3 pattern):
- **Selection kernel:** TC bodies in `plugins/local/cipsi_tc_bi_ortho/kernel_tc.irp.f`
  vs Hermitian bodies in `src/selectors_kernel/selection_kernel.irp.f`
  (`kernel_is_hermitian`, `pt2_en_root`, `do_singles_selection`, `kernel_e0`,
  `psi_selectors_coef_l/_r/_lr`, `get_d0/1/2`, `kernel_elem_l/_r`, `kernel_diag`,
  `kernel_accumulate`, `kernel_weight`).
- **CIPSI loop hooks:** TC bodies in `plugins/local/fci_tc_bi/kernel_loop_tc.irp.f`
  (8 × `kernel_cipsi_*`) vs Hermitian bodies in
  `src/selectors_kernel/cipsi_loop_hooks.irp.f`.

**The Hermitian and TC body sets must NEVER meet in one closure.** This is NOT
enforced by the build: **empirically verified 2026-12-27 — IRPF90 resolves
duplicate providers/subroutines "last version wins" with only a `Warning:`**
(two-file repro in the ledger scratch). A mixed closure would build green and
silently pick one body set by file order — the worst failure mode. Topology
today keeps them apart: nothing in the TC closure NEEDs `selectors_kernel`
(`src/cipsi/NEED` does not list it; only `fci`/`mrci`/`casscf_cipsi`/
`mo_optimization` do), and no Hermitian module NEEDs `cipsi_tc_bi_ortho`/
`fci_tc_bi`.

**Which moved files are body sets:** `kernel_tc.irp.f` and `kernel_loop_tc.irp.f`
— both verdict **STAY-PLUGIN** in T6b. They may enter only closures that exclude
`src/selectors_kernel` (today: the `fci_tc_bi_ortho`/`pt2_tc`/`kernel_check_tc`
program closures). **T7 must restructure `src/dummy/NEED` atomically with any
future move of a body set into core** (dummy NEEDs `fci` → `selectors_kernel`;
adding a TC-body-carrying module to dummy would silently mix).
The 13/O A3 acceptance band is the 7-draw mean ±3σ band defined in §5.

**T7 rename debt (recorded 2026-12-27, manager ruling):** the MOVE+ADAPT verdicts for
`fci_tc_bi/class.irp.f` and `fci_tc_bi/selectors.irp.f` were amended to **MOVE-verbatim**
(provider names unchanged: `do_ddci`/`do_only_cas`/`do_only_1h1p` and
`threshold_selectors`/`N_det_selectors`/`psi_selectors`/`psi_selectors_coef`/
`psi_selectors_coef_transp`/`psi_selectors_size`). The rename+adapt was found infeasible
as specified: IRPF90 resolves provider names statically per closure, and the TC/Hermitian
closures are asymmetric — a rename would leave the TC closure without `do_ddci`/`psi_selectors`
etc. (undefined-variable compile errors in the shared driver) while the Hermitian closure
loses the `tc_` names; the `selectors.irp.f` rename map is also internally inconsistent
(`psi_selectors_coef` → `psi_selectors_coef_tc` collides with the existing
`psi_selectors_coef_tc` provider in the same file). The verbatim move is collision-free
because `transcorrelated` is in no closure with `src/fci`/`src/casscf_cipsi`/
`src/mo_optimization`/`src/selectors_*` (verified: none of the new core modules are in
`print_descendant dummy`). The rename debt (`do_ddci`/`do_only_cas`/`do_only_1h1p`, the
selectors names, the `psi_selectors_coef_tc` internal collision) is deferred to **T7**,
where `src/dummy/NEED` is restructured atomically with the body-set moves.

**Amendment B T7 debt:** `tc_keywords` remains a NEED carrier of
`cipsi_tc_bi_ortho` and `fci_tc_bi` during T6b. `pt2_en_root`,
`do_singles_selection`, `transpose_two_e_int`, and the other deferred keys move
with their body sets atomically at T7; no provider rename is attempted in T6b.

**D4 T7 debt (placement rule):** the full CI-vector definitions and the core
eigensolver wrapper remain deferred. Their final core home requires the
sigma-interface/callback design of T3b/T6d; the placement rule keeps providers
below every reader without pulling that design into T6b.

### 3a1. Placement-rule audit (standing)
A provider definition must be at-or-below every module whose code reads it;
subroutine calls alone impose no NEED edge. Comments are not readers.

| file | providers and code readers | own provider reads | disposition |
|---|---|---|---|
| `tc_h_eigvectors.irp.f` | `eigval_right/left_tc_bi_orth`, `reigvec/leigvec_tc_bi_orth`, `s2_eigvec_tc_bi_orth`, `norm_ground_left_right_bi_orth`, `index_HF_psi_det`; readers are `kernel_tc` and the `transcorrelated` CI/eigenvector drivers | `htilde_matrix_elmt_bi_ortho`; `n_det_max_full`, `n_states_diag`, `only_expected_s2` | MOVED to `plugins/local/cipsi_tc_bi_ortho`; its NEEDs cover all three dependency modules |
| all other `src/bi_ortho` files | no code readers in the Hermitian closures | no `tc_hamiltonian` or `davidson_keywords` provider reads | STAY in `bi_ortho`; its data/utilities NEEDs remain |

`bi_ortho` therefore retains the l/r MO data, sorted/CI-vector data, old-frame
arrays, and biorthogonal utilities. The full CI-vector/eigensolver core vision
is T7 debt as above.

### 3b. Provider-collision rename map (names defined in >1 module, found by tree-wide scan)

| name(s) | definers | action in T6b |
|---|---|---|
| `do_ddci`, `do_only_cas`, `do_only_1h1p` | `fci_tc_bi/class.irp.f` + `src/fci`, `src/casscf_cipsi`, `src/mo_optimization` (all in `dummy`'s closure) | MOVE-verbatim in T6b; rename debt is T7 |
| `threshold_selectors`, `N_det_selectors`, `psi_selectors`, `psi_selectors_coef`, `psi_selectors_coef_transp`, `psi_selectors_size` | `fci_tc_bi/selectors.irp.f` + `src/selectors_full`, `src/selectors_cassd`, `src/selectors_utils` | MOVE-verbatim in T6b; rename debt is T7 |
| `save_energy` | `fci_tc_bi/save_energy.irp.f` + `src/fci`, `src/ccsd`, `src/casscf_cipsi`, `src/mo_optimization`, `src/mrci` | STAY-PLUGIN: live callers in the unified TC loops; its EZFIO keys stay too |
| `get_phase_bi` | `cipsi_tc_bi_ortho/get_d.irp.f` + `src/cipsi/selection.irp.f:125` | dies with the get_d* prune decision (§2) |
| `excitation_ref/max/alpha_max/beta_max`, `seniority_max`, `save_wf_after_selection` | `cipsi_tc_bi_ortho/EZFIO.cfg` (generated providers) + core `src/cipsi/EZFIO.cfg` — **identical keys AND defaults** | DELETE the plugin's 6 groups from its EZFIO.cfg; core `cipsi` provides them (in the TC closure the core definition wins last-wins — the plugin keys are currently shadowed) |
| `create_guess` | `tc_scf/tc_scf.irp.f` + `src/hartree_fock`, `src/kohn_sham`, `src/kohn_sham_rs` | if `src/tc_scf` is added to `dummy/NEED`, rename the TC one (`tc_create_guess`) or keep `tc_scf` out of dummy — decide at move time |
| `main` (program entry) | several programs incl. `tc_scf` | harmless (separate executables); no action |
| `test` | `tc_bi_ortho/diagonalize_tc_h.irp.f` + `src/mu_of_r/test_proj_op.irp.f` | false positive of the scan (a variable), no action |

No per-module `FC`/`FCFLAGS`/`CFLAGS`/`LIB` files exist in any closure plugin
(verified) — no special compiler flags must be carried across the move; still
re-check per module at move time (the `-Ofast` risk, §7).

### 3c. EZFIO group rename map and fixture/protocol impact
Group = module name, so every key moving to a differently-named module changes
its EZFIO path. **No rename:** group `tc_scf` (core module keeps the plugin's
name). **Delete without rename:** the 6 `cipsi_tc_bi_ortho` groups (duplicates of
core `cipsi`). **Reader-safe renames in step 6:** `jastrow` → `tc_hamiltonian`;
`bi_ortho_mos` → `bi_ortho`; `tc_bi_ortho` → `bi_ortho` (`psi_*_coef_bi_ortho`) +
`transcorrelated` (`tc_gs_*`); the 18 `tc_keywords` keys listed in §1b →
`tc_hamiltonian`. **Interim stay:** `tc_keywords` itself remains in
`plugins/local/tc_keywords` with `pt2_en_root`, `do_singles_selection`,
`transpose_two_e_int`, `pure_three_body_h_tc`, `core_tc_op`, and all other
deferred keys. It remains a NEED carrier of `cipsi_tc_bi_ortho` + `fci_tc_bi`
until T7. `fci_tc_bi` `energy`/`energy_pt2`/`cipsi_tc` also stay with
`save_energy`.

**Impact — an EZFIO group rename breaks old fixtures' reads** (the code reads the
new group; stored files only have the old group dir):
- **Bats protocols** (fresh fixtures each run, only the `qp set` lines need
  editing): `plugins/local/tc_scf/11.tc_scf.bats`,
  `plugins/local/tc_bi_ortho/31.tc_bi_ortho.bats`,
  `plugins/local/fci_tc_bi/13.fci_tc_bi_ortho.bats` — 6× `qp set tc_keywords
  tc_integ_type numeric`, 6× `qp set jastrow j1e_type None`, 16× `qp set jastrow
  env_type/env_expo/env_coef` (incl. `ensure_tc_scf` in 13). `qp get tc_scf
  tcscf_energy` is unaffected (no rename).
- **Stored fixtures** under `tests/work/` and the reproduction commands in
  `tests/tc/refs/README` carry old group dirs. Do NOT rename directories inside
  an EZFIO file: remove the generated `tests/work` fixtures and rebuild them
  fresh with the recorded `ensure_tc_scf`/bats protocols, then use the clean-room
  controls for comparison. Update the current `tests/tc/tools/*` protocols; keep
  historical reference command files as provenance.
- **Mitigation:** do the EZFIO.cfg move and the bats/fixture edits in ONE step;
  the inert-default requirement (defaults carried verbatim) keeps every non-TC
  run bit-identical; the A3/Hermitian-bit-identity gates verify.

---

## 4. `src/generators_full_tc` decoupling

`src/generators_full_tc/generators.irp.f` reads `psi_average_norm_contrib_sorted_tc`,
`psi_det_sorted_tc`, `psi_coef_sorted_tc`, `psi_det_sorted_tc_order` — all provided
only by `plugins/local/tc_bi_ortho/psi_det_tc_sorted.irp.f` (the spec's named
incoherence: a core root module depending on a plugin). Post-move that file lands
in **`src/bi_ortho`** (§2). **Minimal edit: add `bi_ortho` to
`src/generators_full_tc/NEED`** (core→core, D3 one-way compliant); no source edit —
provider names are unchanged and collision-free vs core `psi_det_sorted`
(verified by the tree-wide scan). `generators_full_tc` stays a root module NEEDed
only by TC-side modules; no Hermitian closure pulls it.

---

## 5. Build / closure verification plan

**Executables that rebuild** (program names unchanged; binary paths in
`data/executables` change for moved programs): `fci_tc_bi_ortho`, `pt2_tc`,
`kernel_check_tc`, `audit_sorted_tc`, `diagonalize_tc_h`, `tc_scf`,
`diis_history_qp_test`, `minimize_tc_angles`, `molden_lr_mos`,
`print_overlap_bi_ort`, `write_ao_2e_tc_integ`, `bi_ort_ints`, `spher_harm`,
`test_spin_dens`, the 16 `non_h_ints_mu` debug/test programs (if moved), and
`test_biortho` (after its NEED change). After any program move run
`scripts/module/create_executables_list.sh` — **ninja never regenerates
`data/executables`** (standing trap).

**Move order (every intermediate state buildable):**
1. Create the four core module dirs with `NEED`/`README.rst`/`EZFIO.cfg`
   skeletons only (no file moves) → build unchanged.
2. Leaves first into `src/tc_hamiltonian`: `spher_harm`, `jastrow`,
   `ao_many_one_e_ints`, `ao_tc_eff_map`, `ortho_three_e_ints`, `non_h_ints_mu`;
   update every NEED that referenced the plugin names in the same step.
3. `bi_ortho_mos` → `src/bi_ortho`; `non_hermit_dav` (minus the STAY files) →
   `bi_ortho`/`tc_hamiltonian`; `bi_ort_ints`, `normal_order_old` (minus DELETEs),
   `slater_tc` → `tc_hamiltonian`.
4. `tc_scf` plugin → `src/tc_scf`: **remove the `src/tc_scf` symlink first**
   (name collision), then move the 17 files; EZFIO group unchanged.
5. `tc_bi_ortho` → `bi_ortho`/`tc_hamiltonian`/`transcorrelated`;
   `cipsi_tc_bi_ortho` (minus `kernel_tc.irp.f` STAY) → `tc_hamiltonian`/
   `transcorrelated`; `fci_tc_bi` (minus `kernel_loop_tc.irp.f` STAY) →
   `transcorrelated`/`tc_hamiltonian`/`bi_ortho`.
6. Distribute only the reader-safe EZFIO keys in §1b/§1d/§3c; delete the
   `cipsi_tc_bi_ortho/EZFIO.cfg` 6-group duplicates; keep `tc_keywords` as the
   interim carrier of the plugins and deferred keys.
7. Core-internal: move only `src/utils/biortho.irp.f` → `src/bi_ortho`; leave
   `linear_algebra.irp.f` whole in `utils`; apply the §3a1 placement audit
   (`tc_h_eigvectors.irp.f` stays in `plugins/local/cipsi_tc_bi_ortho`); set
   `src/biortho/NEED` to `bi_ortho ezfio_files tc_keywords` (interim carrier);
   add `bi_ortho` to `src/generators_full_tc/NEED` (§4); reconcile
   README/NEED/stale symlinks.

**Gate set between moves (standing T6 gates, each under
`machine-reserve run --who gvs5h-tc --wait 5`, one `--wait 3600` retry on exit 75):**
`qp_create_ninja update` after every NEED/EZFIO.cfg edit, before the build;
build rc=0; `bats tests/tc/tools/kernel_check.bats` 2/2; `bats
src/biortho/05.biortho.bats` 4/4; TC suite 8/8 **both orders** with A3 bands;
Hermitian content-md5 bit-identity exact (`ff5cb98e…`/`2ffd4e4b…`, E
`-76.16656203350999`, n_det 351); disk check before builds; scratch in
`/Users/scemama/OpenCode/tmp/`; nothing committed. End-state additionally:
A6 (`git grep -n "plugins/local" -- src/` empty; `print_descendant dummy` lists
no plugin), docs pages regenerated (`check_docs_sync.sh`), A6b transport greps.

**13/O A3 plateau protocol (parent ruling):** T6b gate scripts use
`n_det_max 40000`; the gate is
`|E+rPT2(final extrapolated) - (-74.971156353262742)| <= 3e-6`.
The committed `13.fci_tc_bi_ortho.bats` remains frozen at `n_det_max 20000`
and its `1e-4` tolerance: this is a gate-protocol versus suite distinction,
not a test edit. The pin is not re-pinned. Cases 11 and 31 keep their `2e-7`
deterministic bands. The earlier 3σ band was an intermediate amendment; the
plateau protocol supersedes it.

**Mechanism:** the T1b-era sequence showed that `n_det_max 20000` was inert as
a stopping rule: CIPSI stopped on stochastic `|PT2|` with `N_det` around
21k–33k while the energy remained stable. At `n_det_max 40000`, cap-stops land
at or above 30k on the extrapolation plateau, so the gate compares the final
extrapolated `E+rPT2`, not a cap-dependent iterate. The observed plateau width
is `+0.3/+0.5/+0.9/+1.3/+2.6e-6`.

---

## 6. Docs / man plan

- **New core pages:** `docs/source/modules/{bi_ortho,tc_hamiltonian,tc_scf,
  transcorrelated}.rst` regenerate from the new `README.rst` + `IRPF90_man`
  via `docs/source/auto_generate.py` (needs a fully built tree); provider index
  regenerated; `check_docs_sync.sh` must return 0.
- **`src/biortho` page stays** (test module) but its README is stale (§1a) —
  fix in T6b so the regenerated page is truthful.
- **T3d end-state for the plugin pages being emptied:** T3d protects symlinked
  plugin dirs from the prune, so the pages of the modules whose files move
  (`tc_scf`, `fci_tc_bi`, `cipsi_tc_bi_ortho`, `tc_bi_ortho`, `bi_ortho_mos`,
  `bi_ort_ints`, `non_h_ints_mu`, `non_hermit_dav`, `slater_tc`, `jastrow`,
  `normal_order_old`, `ao_tc_eff_map`, `ao_many_one_e_ints`, `ortho_three_e_ints`,
  `spher_harm`, `tc_keywords`) stay alive but stop being regenerated — e.g.
  `cipsi_tc_bi_ortho.rst` still documents the deleted `build_fock_tmp_tc`. Do NOT
  hand-edit generated pages. They resolve only when T6/T7 make these modules real
  directories or remove them: **T6e** regenerates the docs inventory and prepares
  the page-removal list; **T7** removes the plugin pages and regenerates the man
  pages. T6b end-state: the four new core pages plus the existing protected
  plugin pages; no plugin-page deletions (T6e/T7 own the removal inventory).

---

## 7. Risks, ranked, with mitigations

1. **Silent body-set mixing (highest).** IRPF90 last-wins duplicate resolution is
   warning-only (verified). If `kernel_tc.irp.f`/`kernel_loop_tc.irp.f` ever share
   a closure with `selectors_kernel`, the build stays green with the wrong body
   set. *Mitigation:* STAY-PLUGIN verdicts in T6b; NEED-topology assertion
   (`print_descendant`) in every gate step; T7 restructures `dummy/NEED`
   atomically with any body-set move.
2. **EZFIO group renames break old fixtures' reads** (§3c): bats `qp set` lines,
   `tests/work/*` stored fixtures, `tests/tc/refs` commands. *Mitigation:* the
   amended reader-safe map + one-step bats/protocol edits + fresh fixture rebuild;
   never rename group directories inside an existing EZFIO file. `tc_scf` and
   the retained `tc_keywords` keys need no rename.
3. **Provider collisions after moves into `dummy`-NEEDed core modules**
   (`class.irp.f`, `selectors.irp.f`, `save_energy`, `get_phase_bi`,
   `create_guess`) — silent last-wins in Hermitian builds. *Mitigation:* the
   recorded verbatim-move ruling and body-set closure audit; provider renames
   are T7 debt, not a T6b edit. Arbitrated by kernel_check 2/2 and the
   Hermitian content-md5 gate.
4. **NEED/update ordering trap (T5a/T6a):** editing NEED/EZFIO.cfg without
   `qp_create_ninja update` before the build leaves a stale graph; `touch` does
   not re-run IRPF90 provider bodies. *Mitigation:* update→build→gate sequence
   per move step, recorded in §5.
5. **Standalone-plugin-edge trap:** moving files out of a plugin module while
   another module still NEEDs its name → unresolved NEED aborts
   `module_handler`; empty plugin dirs. *Mitigation:* move order (§5) updates all
   NEED referencers in the same step; `print_descendant` after each step.
6. **data/executables trap:** ninja never regenerates it; moved programs keep
   names but change binary paths. *Mitigation:*
   `scripts/module/create_executables_list.sh` after program moves (§5).
7. **`-Ofast` bit-identity classes:** a module with special `FC`/`FCFLAGS`/`LIB`
   moving into one without them changes codegen. *Mitigation:* none exist in the
   closure today (verified) — re-check per module at move time; the Hermitian
   content-md5 gate arbitrates any drift.
8. **`psi_coef` semantic hazard:** `psi_r_l_prov.irp.f` overwrites `psi_coef`
   with the right vector on save; any closure mixing `bi_ortho` with code that
   assumes `psi_coef = |l·r|` in memory gets wrong results. *Mitigation:* T6d
   consumer audit before any caller edit; moves are token-identical.
9. **`src/tc_scf` name collision with the installed plugin symlink:** creating
   the real dir while the symlink exists corrupts the module graph. *Mitigation:*
   uninstall the plugin symlink first (§1c, §5 step 4); EZFIO group unchanged.
10. **`biortho`/`bi_ortho` near-name collision + stale `src/biortho` state:**
    docs pages, RAG suffixing, and the stale README/NEED/symlinks (§1a) can
    confuse gates and docs. *Mitigation:* keep the modules separate; move only
    `biortho.irp.f`, retain `linear_algebra.irp.f` in `utils`, and reconcile the
    test module to the amended NEED graph during T6b.

---

*Prepared by the T6b finalize worker, 2026-12-27; amended by the manager ruling
of the same date. Execution is uncommitted; the amendment list is recorded in
the ledger notes.*
