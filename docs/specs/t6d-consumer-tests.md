# T6d — bilinear wavefunction consumer tests

Test-only work on top of `docs/specs/t6d-consumer-audit.md`. No production
eigensolver caller and no production consumer is changed; the tests freeze
the current contract and make the unsupported consumers explicit. No commit
without the user's approval.

## Contract

A TC left/right wavefunction has `psi_det`, `psi_l_coef_bi_ortho`,
`psi_r_coef_bi_ortho`; after a restart `determinants/psi_coef` is the right
vector only. A valid TC consumer uses matched `l_i r_j` products, never
`psi_coef^2` or a single coefficient side. The new program
`consumer_check_tc` (`src/transcorrelated/consumer_check_tc.irp.f`) checks:

- **C1** `tc_transition_matrix_mo_alpha/beta`, `tc_transition_matrix_mo`
  and `tc_spin_transition_matrix_mo` equal an independent determinant loop
  over `psi_det`, `psi_l_coef_bi_ortho`, `psi_r_coef_bi_ortho` (bitmask
  excitation helpers, same excitation phase convention) to `1e-11` for
  every `(p,h,istate,jstate)`. Trace invariants:
  `sum_p T_alpha(p,p,is,js) = N_alpha * ov(is,js)`,
  `... beta = N_beta * ov(is,js)`,
  `sum_p T_mo(p,p,is,js) = N_elec * ov(is,js)` to `1e-10`, where
  `ov(is,js) = sum_i l(i,is) r(i,js)`. With `N_states > 1`, print
  `PASS consumer_check_tc: C1 off-diagonal state transitions checked`.
- **C2** `tc_transition_matrix_ao` and `tc_spin_transition_matrix_ao`
  equal `L * T_mo(is,js) * R^T` via `dgemm`
  (`ao(l,k,is,js) = sum_{i,j} mo_l_coef(l,j) tc_transition_matrix_mo(j,i,is,js) mo_r_coef(k,i)`)
  to `1e-11` for all state pairs.
- **C3** TC natural orbitals (only when `max |l-r| < 1e-8`, i.e. the
  Hermitian base fixture): after `PROVIDE natorb_tc_reigvec_mo
  natorb_tc_leigvec_mo natorb_tc_eigval fock_diag_sorted_r_natorb
  fock_diag_sorted_l_natorb natorb_tc_reigvec_ao natorb_tc_leigvec_ao
  overlap_natorb_tc_eigvec_ao`, with `D = -tc_transition_matrix_mo(1,1)`
  truncated at `1e-6` as in the producer:
  residual `max |D R - R diag(eigval)| <= 1e-8`,
  `max |sum_k L(k,i)R(k,j) - (+-1)delta_ij| <= 1e-8`,
  `|sum_i eigval(i) + N_elec*ov(1,1)| <= 1e-8`, and AO overlap matches
  the sorted MO overlap to `1e-8` (``overlap_natorb_tc_eigvec_ao`` may have
  `-1` diagonal for a negative bilinear norm). On a non-Hermitian fixture
  print `SKIP consumer_check_tc: C3 natorb on non-Hermitian fixture` and do
  not run C3.
- **C4** `psi_bitcleft_bilinear_matrix_values(p,k)` equals
  `psi_l_coef_bi_ortho(psi_bilinear_matrix_order(p),k)` to `1e-13` for
  `N_det > 1`. When `N_det == 1`, assert it is exactly `1.d0`; if
  `psi_l_coef_bi_ortho(1,k)` differs from `1` by more than `1e-12`, print
  `UNSUPPORTED consumer_check_tc: N_det=1 left QMC shortcut writes 1.0`
  and mark the result unsupported.
- **C5** provide `one_e_dm_mo_alpha/beta`; report
  `UNSUPPORTED consumer_check_tc: generic one-body density uses psi_coef
  (right only), mismatch = <value>` (minimum over the two MO orientations
  against `tc_transition_matrix_mo(1,1)`). It never fails a nonsingular
  run; it marks the run unsupported.

On a non-Hermitian fixture (`max |l-r| > 1e-6`), C1/C2/C4/C5 additionally
assert that the bilinear result differs from the right-only reference by
more than `1e-4`: `T_mo`, `L T_right R^T`, the permuted left array, and the
generic density mismatch. Any non-finite value or failed invariant prints
`FAIL consumer_check_tc: ...` and `stop 1`. Exit codes: `0` all supported
and no unsupported consumer, `2` all supported checks passed and at least
one unsupported consumer reported, `1` invariant failure. Print exactly the
`PASS`/`UNSUPPORTED`/`SKIP` prefixes named above.

## Fixtures and Bats (`tests/tc/tools/consumer_check.bats`)

Run from `tests/work` (relative fixtures there), like `lifecycle_check.bats`.
Helpers recreate fixtures in copies; existing `life_*.ezfio` are never
modified:

- `ensure_cons_base`: same protocol as `lifecycle_check.bats`'s
  `ensure_base` but writes `cons_base.ezfio` (H2O/cc-pVDZ, 10 dets,
  `N_states=1`, tau=0 Jastrow, `io_ao_cholesky Write` then `Read`), marker
  `.consumer_base`.
- `ensure_cons_n2`: copy `cons_base.ezfio` to `cons_n2.ezfio`, delete
  `determinants/psi_coef.gz`, `psi_coef_qp_edit.gz`,
  `state_average_weight.gz`, `bi_ortho/psi_l_coef_bi_ortho.gz`,
  `bi_ortho/psi_r_coef_bi_ortho.gz`, set `n_states 2`, run
  `OMP_NUM_THREADS=4 qp run fci_tc_bi_ortho`; marker `.consumer_n2`.
- Synthetic left vectors: inline Python (`gzip`) rewrites only
  `bi_ortho/psi_l_coef_bi_ortho.gz` of a copy, keeping header `2` and dims
  line, multiplying each state column by `1 + 0.25*(-1)^i` and rescaling
  each state so `sum_i l(i,k) r(i,k) = 1`; `determinants/psi_coef.gz` and
  `psi_r_coef_bi_ortho.gz` stay byte-identical. Check `max |l-r| > 1e-4`.
- `cons_ndet1.ezfio`: copy `cons_base.ezfio`, rewrite
  `determinants/n_det=1`, remove `n_det_qp_edit`/`psi_*_qp_edit.gz`, and
  rewrite `psi_det.gz` (`1 2 1`, first determinant pair), `psi_coef.gz`,
  `bi_ortho/psi_{l,r}_coef_bi_ortho.gz` (`1 1`, first coefficient).

Four Bats tests, all using `run qp run consumer_check_tc` and a `status`
plus `grep -Fq` assertion:

1. Base (`cons_base.ezfio`): `status == 2`; PASS C1,C2,C3,C4; grep C5
   `UNSUPPORTED`.
2. Synthetic non-Hermitian `N_states=1` (`cons_synth.ezfio`): `status == 2`;
   PASS C1,C2,C4; grep `SKIP ... C3 natorb on non-Hermitian fixture`; grep
   C5 `UNSUPPORTED`.
3. `N_det=1` shortcut (`cons_ndet1.ezfio`): `status == 2`; grep C4
   `PASS ... C4 N_det=1 shortcut value is exactly 1.0` and
   `UNSUPPORTED ... N_det=1 left QMC shortcut writes 1.0`.
4. `N_states=2` synthetic non-Hermitian (`cons_n2_synth.ezfio`): `status
   == 2`; PASS C1 including `C1 off-diagonal state transitions checked`,
   C2, C4; grep `UNSUPPORTED ... generic one-body density`.

## Tasks

1. Write `src/transcorrelated/consumer_check_tc.irp.f` implementing C1–C5,
   markers, tolerances, non-Hermitian discriminator assertions and exit
   codes above. Declare `use bitmasks`, `use sizet`; call only providers
   already in the transcorrelated closure; do not edit `tc_prop`,
   `tc_natorb`, `psi_left_qmc`, `density_matrix` or any solver caller.
2. Write `tests/tc/tools/consumer_check.bats` with the fixture helpers,
   inline synthetic-left rewrite, N_det=1 rewrite and the four tests.
3. Regenerate the build graph and executable list
   (`python3 scripts/compilation/qp_create_ninja update`,
   `scripts/module/create_executables_list.sh`) and build
   `ninja -f config/build.ninja`; check `data/executables` has
   `consumer_check_tc`. Run the Bats file and record logs under `tests/work`
   without deleting existing fixtures.
4. Append measured results and exact commands to
   `docs/specs/t6d-consumer-audit.md` under "Verified test progress"; leave
   `t6d-consumer-audit.md`'s adoption verdict unchanged (consumer evidence
   only; no caller swap, no commit until user approval).

Verified 2026-12-29: build rc 0; `consumer_check.bats` 4/4 (`ok 1..4`);
existing `kernel_check.bats` + `lifecycle_check.bats` 5/5 (`ok 1..5`).
Measured `max |l-r|` and C5 mismatches: base `8.19e-16` / `9.37e-17`;
synthetic N_states=1 `2.41e-2` / `3.74e-3`; N_det=1 shortcut reports both
C4 and C5 UNSUPPORTED; synthetic N_states=2 `1.74e-1` / `3.74e-3`.

## Rejected alternatives

- Rewire `plugins/local/cipsi_tc_bi_ortho/tc_h_eigvectors.irp.f` to
  `diag_nonsym_bi` in this task: adoption is gated on this evidence plus
  RCOND policy, not on the tests.
- Fix `psi_left_qmc`/`one_e_dm` in the same change: the audit first freezes
  and reports the unsupported behavior; fixes need their own reviewed task.
- Run C3 on synthetic non-Hermitian vectors: the producer truncates at
  `1e-6` and assumes real eigenspectrum; aimed at the Hermitian base
  fixture to keep the check deterministic.
- Touch stored `psi_coef` or restart format: outside T6d test scope.

## Acceptance checks

```bash
cd /Users/scemama/OpenCode/tmp/qp3-tc-core
source quantum_package.rc
machine-reserve run --who gvs5h-tc --wait 5 -- bash -c '
  cd /Users/scemama/OpenCode/tmp/qp3-tc-core &&
  source quantum_package.rc &&
  python3 scripts/compilation/qp_create_ninja update &&
  ninja -f config/build.ninja &&
  scripts/module/create_executables_list.sh &&
  grep -q "^consumer_check_tc " data/executables &&
  mkdir -p tests/work &&
  cd tests/work &&
  bats ../tc/tools/consumer_check.bats
'
```

Expected: build rc 0, `1..4` and four `ok` lines; every test sees the
specified status (`2`) and markers. No production source diff:
`git diff --name-only -- src/transcorrelated/tc_prop.irp.f
src/transcorrelated/tc_natorb.irp.f src/transcorrelated/psi_left_qmc.irp.f
src/determinants/density_matrix.irp.f src/utils/linear_algebra.irp.f` is
empty. Existing T6d gates still pass: same `machine-reserve` form with
`bats ../tc/tools/kernel_check.bats ../tc/tools/lifecycle_check.bats`
(2/2 and 5/5). `git status --porcelain` shows only the new test program,
the new Bats file and the updated spec (plus the preserved pre-existing
staged/unstaged work and untracked artifacts; do not stage `external/ezfio`).
