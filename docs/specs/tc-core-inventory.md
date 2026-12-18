# TC duplication inventory (spec T2)

Companion to `tc-core-inventory.tsv` (240 data rows, one per git-tracked
`*.irp.f` under `plugins/local/`). Base `c9af922d` (see "Base c9af922d";
first generated on `e24b1774`), branch `tc/core-integration`; static
analysis only, nothing built or run.

## Regenerate and method

```bash
cd <worktree root>
LC_ALL=C python3 tests/tc/tools/tc_inventory.py           # rewrites the TSV
LC_ALL=C python3 tests/tc/tools/tc_inventory.py --calib   # calibration table
LC_ALL=C python3 tests/tc/tools/tc_inventory.py --calib --char-max 2e9  # + the slow pair
```

Metric: `difflib.SequenceMatcher(None, A, B, autojunk=False).ratio()` over
**lines**, computed twice (raw, and code-only: `BEGIN_DOC..END_DOC`, `!`
comments and blanks dropped, lower-cased); `score = max(raw, code-only)`, best
candidate wins. Bands `>=0.99` literal-copy, `0.75–0.99` near-copy, else unique;
D5 families override to `legacy`. Candidates: same-basename core file, else the
5 core files with the highest word-Jaccard over code-only text (topical
shortlist), plus the script's forced table (`get_d*` →
`src/determinants/density_matrix.irp.f`). The character-level ratio is a
cross-check only, never the classifier (minutes on the single `selection.irp.f`
pair), and line granularity is a conservative lower bound: it can under-report a
copy, never over-report one. Full definitions: the TSV header block.

## Calibration on the spec's anchors

Re-verified unchanged on `c9af922d`: all eight rows are identical to `e24b1774`.

| file | spec | line raw | line code | char | verdict |
|---|---|---|---|---|---|
| `fci_tc_bi/class` (12 l.) | identical to `src/fci` | **1.0000** | 1.0000 | 1.0000 | reproduced (byte-identical) |
| `fci_tc_bi/save_energy` (9 l.) | "identical" | 0.7778 | 0.6667 | 0.9720 | **not literal**: 9 lines, 2 differ, only in the EZFIO group (`fci`→`fci_tc_bi`) |
| `cipsi_tc_bi_ortho/fock_diag` (99 l.) | 92 % | **0.9239** | 0.9157 | 0.9771 | reproduced |
| `casscf_tc_bi/det_manip` (134 l.) | 90 % | **0.9008** | 0.8395 | 0.9343 | reproduced |
| `cipsi_tc_bi_ortho/cipsi` (145 l.) | 69 % | 0.6667 | 0.6198 | 0.6727 | 67 %, off by 2.3 pts |
| `cipsi_tc_bi_ortho/selection` (1094 l.) | 55 % | 0.3774 | 0.3947 | 0.4800 code / **0.5458 raw** | 55 % only as a raw-text char ratio |
| neg: `non_h_ints_mu/jast_deriv_utils` | < 0.3 | 0.1563 (best of 5) | — | — | ok |
| neg: `tc_progs/print_tc_wf` | < 0.3 | 0.2244 (best of 5) | — | — | ok |

Settled: `class`/`save_energy` match **`src/fci`**, not `src/casscf_cipsi`
(an earlier claim, refuted). Sub-20-line files inherit boilerplate ratios; no
band decision rests on one.

## Base c9af922d — what moved vs e24b1774

- **New TSV md5 `9097704e99e9211ffc12db955312cca0`** (was
  `c0a507167fbc79d71e1d3f61905eb1f6`), 240 rows, 11 fields/row, 70 header
  lines; two consecutive runs byte-identical (determinism confirmed).
- **Zero of the 240 data rows changed** in `classification`, `core_analogue`,
  `core_analogue_omp`, `omp_regions`, `lines`, `built_in_ci`, `bats_coverage`
  or `keep_archive`. The md5 moved only because the header's core-candidate
  count went **475 → 477**.
- **Why nothing moved:** `e24b1774..c9af922d` (PR #452, the ECP merge) touches
  only `src/ao_one_e_ints` — `pseudopot.f90` deleted (−2127), `ecp_integrals.f90`
  added (+3576), `pot_ao_pseudo_ints.irp.f` +78/−233, two **new test files**
  `test_ecp.irp.f` (178) / `test_ecp_kernel.irp.f` (2975) — plus `rust/`,
  `scripts/`, `tests/input/`. `git diff --stat e24b1774 c9af922d --
  plugins/local/` is **empty** (verified, not assumed).
- A row can only move if its candidate set moves: 18 of 240 rows have a
  same-basename core candidate (none of them new), the other 222 use the
  Jaccard top-5, and no new file enters any top-5 (best score 0.226, below
  every shortlist's fifth entry). The invariance is structural, not luck.
  Detail: `docs/specs/tc-core-inventory-c9af922d-notes.md`.

## D5 dead-code list

Safe now (dead island, no reference from live code, no bats coverage):
- `plugins/local/old_delta_tc_qmc/{old_delta_tc_qmc,dressing_vectors_lr,compute_deltamu_right}.irp.f` — unreferenced outside the module, not in the closure, 0 bats.
- `plugins/local/slater_tc_no_opt/*` (6 files) — not in the closure; `slater_tc_3e_slow`'s `diag_htc_bi_orth_3e_brute` is defined **twice** (also in live `slater_tc/slater_tc_opt_diag.irp.f`), so the two modules cannot be linked together: deliberate exclusion. Caveat: `casscf_tc_bi/test_tc_casscf.irp.f` calls `i_H_tc_psi_phi` from `h_tc_bi_ortho_psi`; repoint it in the same change.
- `plugins/local/tc_bi_ortho/two_rdm_naive.irp.f` — provider `tc_two_rdm` used only by `casscf_tc_bi/grad_dm` and `tc_progs/test_tc_two_rdm` (both outside the closure); the bats module never computes a 2-RDM.
- `plugins/local/casscf_tc_bi/grad_old.irp.f` — only consumer is `casscf_tc_bi/test_tc_casscf` (same non-closure module).
- `plugins/local/normal_order_old/{normal_ordered_old,normal_ordered_v0}.irp.f` — `*_old`/`*_v0` spellings; sole consumer is the dead `slater_tc_no_opt/test_tc_bi_ortho`.
- `plugins/local/bi_ortho_mos/bi_ort_mos_in_r_old.irp.f` — `give_all_mos_{l,r}_at_r` unreferenced; the `*_transp_old` providers are used only by benchmark subroutines of `bi_ort_ints.irp.f`.
- `plugins/local/cipsi_tc_bi_ortho/pouet` — 1-file scratch dump of debug prints (not a directory, not `.irp.f`, so no TSV row).

Archive needs an edit, not a bare `git rm`:
- `bi_ort_ints/semi_num_ints_mo_old.irp.f` — **not dead**: `int2_grad1_u12_bimo_transp`, `int2_grad1_u12_ao_t/transp` exist *only* here and are consumed by live in-closure `bi_ort_ints/three_body_ints_bi_ort.irp.f` and `fci_tc_bi/fci_tc_bi_ortho.irp.f`; merge/rename into `semi_num_ints_mo.irp.f` (T4/T6).
- `bi_ort_ints/{three_body_ijmk_old,three_body_ijmkl_old,no_dressing_naive}.irp.f` — referenced only by test/benchmark subroutines inside live `bi_ort_ints.irp.f` and by dead `slater_tc_no_opt/test_tc_bi_ortho.irp.f`; delete those call sites in the same commit.
- `normal_order_old/normal_ordered.irp.f` (940 l.) — **live**: `normal_two_body_bi_orth` is used by `slater_tc/{slater_tc_opt,slater_tc_opt_double}.irp.f`, both in the closure. Blocked until slater_tc stops NEEDing `normal_order_old` (T6/T7).
- `normal_order_old/normal_ordered_contractions.irp.f` (2085 l.) — compiled in every CI build only because slater_tc NEEDs the module; its `no_*_contraction` providers are consumed only by `slater_tc_no_opt/test_tc_bi_ortho`. Goes with the NEED.

Spelling pairs — canonical side:
- `bi_ortho_mos` / `bi_ort_ints`: **not a spelling pair**. Different content (L/R MOs in real space, density, overlap vs bi-orthogonal 1e/2e/3e tensors), **both in the closure**, and `bi_ort_ints/NEED:3` needs `bi_ortho_mos`. Keep both. The real duplication inside `bi_ort_ints` is the `_old`/`_naive` spellings above, plus `three_body_ijmk_n4.irp.f` (unique vs core, a within-plugin near-duplicate for T4).
- `ortho_three_e_ints` / `tc_int`: **not a spelling pair** either. `ortho_three_e_ints` (2 files) is in the closure via `tc_scf` (`built_in_ci=yes`) → canonical; `tc_int` (15 files, 8 debug/GPU programs, `built_in_ci=no`, no NEED consumer) → archive side.

## T4 deletion list

Named by the spec, with what the inventory proves:
- `fci_tc_bi/class.irp.f` (12) → literal-copy 1.000 of `src/fci/class.irp.f`; 3 logical providers, all `.False.`.
- `fci_tc_bi/save_energy.irp.f` (9) → near-copy 0.778 line / 0.972 char of `src/fci/save_energy.irp.f`; the only delta is the EZFIO group name in 2 lines.
- `cipsi_tc_bi_ortho/fock_diag.irp.f` (99) → near-copy 0.924 of `src/determinants/fock_diag.irp.f` (0 OMP both sides).
- `casscf_tc_bi/det_manip.irp.f` (134) → near-copy 0.901 of `src/casscf_cipsi/det_manip.irp.f` (0 OMP both sides).
- `fci_tc_bi/diagonalize_ci.irp.f` (45) → **not a copy** (0.074 raw / 0.048 code vs `src/davidson_dressed/diagonalize_ci.irp.f`): `diagonalize_CI_tc_bi_ortho` sets `psi_coef = |l*r|`; "become a core call" = rewrite over the core eigensolver, do not delete blindly.
- `fci_tc_bi/pt2.irp.f` → **does not exist**; the real path is `fci_tc_bi/pt2_tc.irp.f` (44 l., `program pt2_tc` + `run_pt2_tc`, analogue 0.380 against `src/utils_cc/print_wf_qp_edit.irp.f` — irrelevant, so "no structural relation"): a thin driver to rewrite.

Beyond the spec (inventory-proven near copies of core logic):
- `tc_bi_ortho/h_tc_u0.irp.f` (782) → 0.797 of `src/davidson/u0_h_u0.irp.f` (5 vs 5 OMP openers) — the TC sigma-vector fork; converge in T3/T6, not before the operator interface exists.
- `tc_bi_ortho/dav_h_tc_s2.irp.f` (561) → 0.840 of `src/dav_general_mat/dav_ext_rout_nonsym_B1space.irp.f` — the second Davidson loop D2 wants gone; T3.
- `slater_tc/h_tc_s2_u0.irp.f` (812) → 0.728 of `src/davidson/u0_h_u0.irp.f` (just under the band) — rank with the two above.

## T5 semantic-diff shortlist

Diff these against core before unifying (fork of core logic is real):
- `cipsi_tc_bi_ortho/selection.irp.f` 1094 vs `src/cipsi/selection.irp.f` 1757 → 0.377 line / 0.480 char. The kernel of T5.
- `cipsi_tc_bi_ortho/cipsi.irp.f` 145 vs `src/cipsi/cipsi.irp.f` 170 → 0.667 / 0.673 (driver).
- `stochastic_cipsi.irp.f` 173 → 0.318 vs `src/cipsi/stochastic_cipsi.irp.f`; `energy.irp.f` 19 → 0.500 vs `src/cipsi/energy.irp.f`; `pt2.irp.f` 84 → 0.167 vs `src/fci/pt2.irp.f`; `write_cipsi_json.irp.f` 58 → 0.160 vs `src/cipsi/write_cipsi_json.irp.f`; `pt2_stoch_routines.irp.f` 10 → no analogue.
- Not in the diff: `get_d*.irp.f` (7 files, 3444 l.) scores 0.02–0.08 against `src/determinants/density_matrix.irp.f` — a from-scratch bi-orthogonal RDM family, not a fork (T6 provider design).

## T5b serial-vs-parallel flag

`omp_regions == 0` while `core_analogue_omp > 0` (**19 rows**; TC subset by
lines; ✱ = functional counterpart, ○ = topical neighbour only). Zero is not
serial: a provider/driver file has no region of its own and the region may be
one level up — core `src/cipsi/selection.irp.f` is 0 itself while the selection
runs under `!$OMP TASK` in the caller.

| lines | file | core analogue (openers) | |
|---|---|---|---|
| 2962 | `non_hermit_dav/lapack_diag_non_hermit.irp.f` | `dav_general_mat/dav_dressed_ext_rout` (1) | ✱ |
| 1933/460/364/310/240/144/113 | `cipsi_tc_bi_ortho/get_d{,0_good,0_transp,1_good,1_transp,2_good,2_transp}.irp.f` (7 files) | `determinants/density_matrix` (3) | ✱ |
| 950 | `non_h_ints_mu/jast_deriv_utils.irp.f` | `ao_one_e_ints/one_e_coul_integrals_cgtos` (2) | ○ |
| 603 | `non_h_ints_mu/j12_nucl_utils.irp.f` | same (2) | ○ |
| 265 | `tc_bi_ortho/psi_r_l_prov.irp.f` | `determinants/determinants` (1) | ○ |
| 164 | `tc_bi_ortho/tc_prop.irp.f` | `mol_properties/multi_s_dipole_moment` (2) | ○ |
| 158 | `ao_many_one_e_ints/ao_erf_gauss_grad.irp.f` | `ao_one_e_ints/pot_pt_charges` (2) | ○ |
| 143 | `extra_basis_int/pot_ao_ints.irp.f` | `ao_one_e_ints/pot_ao_ints` (4) | ✱ |

Remaining ○ rows (topical neighbour only, no functional claim): `tc_progs/print_he_tc_energy` 142, `basis_correction/{eff_xi_based_func,weak_corr_func}` 96/87, `tc_bi_ortho/test_spin_dens` 31, `tuto_plugins/print_one_e_h` 21.

Spec guesses on this list: `cipsi_tc_bi_ortho/get_d*` **confirmed** (7 files;
`density_matrix.irp.f` = 3 openers — the naive `grep -c '!$OMP'` count of 19 is
inflated ~6× by `END`/clause lines). `ao_tc_eff_map/two_e_1bgauss_j{1,2}`
(726/730 l.) and `slater_tc/slater_tc_opt_single` (791 l.) **rejected as parity
items**: their nearest core files (`ao_two_e_ints/two_e_integrals_erf.irp.f`,
`determinants/single_excitations.irp.f`) are 0 too — core has no parallel
version to reach. They stay T9 performance targets.

## Tree facts and spec contradictions

- Row count: `git ls-files plugins/local | grep -c '\.irp\.f$'` = **240** on both bases; `find plugins/local -name '*.irp.f'` = **2356** in this configured tree, because `qp plugins install` created `IRPF90_temp/` copies and 7 generated per-module `ezfio_interface.irp.f` (both excluded by the script, and by `git`). 240 is the real count; 2356 is build artefact.
- Core comparison set: **477** git-tracked `src/**/*.irp.f` on `c9af922d` (475 on `e24b1774`: `test_ecp.irp.f` + `test_ecp_kernel.irp.f` added, none removed) and 16 tracked `*.bats`. Neither new file is a plausible analogue for any plugin file (peak word-Jaccard 0.226, below every shortlist's fifth entry).
- 24 plugin dirs carry `.irp.f` (30 carry any tracked file, 344 files). The TC families are **211** `.irp.f` — exact as 240 − (`extra_basis_int` 9 + `basis_correction` 9 + `mo_localization` 6 + `tuto_plugins` 5), which spans **20** dirs, or as the 17-module closure + `casscf_tc_bi` + `old_delta_tc_qmc` + `slater_tc_no_opt` + `tc_progs` + `tc_int`, which spans 22. No definition yields 21 dirs: the spec's "21 dirs / 211 files" is right on files, off by one on dirs.
- `normal_order_old` is **in** the CI closure (via `slater_tc/NEED:2`) although D5 calls it legacy: the TSV shows `built_in_ci=yes, keep_archive=archive` for its 4 files. That pair is D5's decision plus the T7 work order, not an inconsistency to fix in the TSV.
- Column totals, identical on both bases: unique 214 / legacy 20 / near-copy 5 / literal-copy 1; `built_in_ci=yes` 170; `bats_coverage=yes` 43; `keep` 220 / `archive` 20.
- 0 files reference `zmq` (A6b holds on both bases); 14 carry `mpi_master`/`MPI_` (max 12, print guards or dead `_old` code); 170/240 have 0 OpenMP openers; 43 are bats-covered but only 6 by a program name — the rest is module-level. `tc_bi_ortho`'s 15 "yes" rows are **nominal**: `31.tc_bi_ortho.bats:14,29,43` call `qp run tc_bi_ortho`, which is not an executable (defect D-a), so no tc_bi_ortho code path is actually exercised.
