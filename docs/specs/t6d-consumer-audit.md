# T6d — eigensolver and wavefunction-consumer audit

## Verdict

Do not make a drop-in caller swap to `diag_nonsym_bi`. The live full-diagonalization
path still calls `non_hrmt_real_diag` in
`plugins/local/cipsi_tc_bi_ortho/tc_h_eigvectors.irp.f:81-103`.
Conditional adoption is possible only through an explicit TC adapter after the
coefficient, normalization, restart, consumer, and RCOND audits below.

## Evidence

- In memory, `psi_coef = abs(l*r)` (`src/transcorrelated/diagonalize_ci.irp.f:30-40`);
  the save path writes the right vector to `determinants/psi_coef`
  (`src/bi_ortho/psi_r_l_prov.irp.f:208-220,246-258`). Generic norms/sorting and
  the TC sort therefore use different keys (`src/determinants/determinants.irp.f:182-281`,
  `src/bi_ortho/psi_det_tc_sorted.irp.f:13-93`). Restart fallback can also manufacture
  `l=r` when dedicated arrays are absent (`src/bi_ortho/psi_r_l_prov.irp.f:47-54,105-112`).
- Legacy normalization and core `Vl^T Vr=1` normalization are different gauges
  (`plugins/local/cipsi_tc_bi_ortho/tc_h_eigvectors.irp.f:383-423` versus
  `src/utils/linear_algebra.irp.f:2190-2203`). Applying legacy `bi_normalize` after
  the core routine does not recover the legacy gauge.
- Legacy `dgeev` and core balanced `dgeevx` use different mode filters
  (`plugins/local/non_hermit_dav/lapack_diag_non_hermit.irp.f:38-49,311-332` versus
  `src/utils/linear_algebra.irp.f:2075-2147`). Small-imaginary pairs need an explicit
  policy and regression test.
- Core warns on `RCOND < 1e-8` but returns vectors (`src/utils/linear_algebra.irp.f:2269-2275`).
  C is near-defective (`RCONDV ~ 6e-17`); individual vectors may differ while
  eigenvalues and `l·r` remain stable. `bi_ortho_degen` cannot repair a defective block.

## Required audit and tests before caller edits

1. Freeze the same `H_prime` for legacy and core. Compare eigenvalues, left/right
   residuals, `Vl^T Vr`, `l·r`, bilinear Hamiltonian and S² expectations, and RCOND.
   Require requested-state biorthogonality `< 1e-10`; report full-spectrum deviations
   and fail any consumed-mode failure. Do not require individual vectors or saved
   right coefficients to match on C.
2. Pin the adapter contract: raw LAPACK versus legacy normalization, positive/negative
   `l^T r`, Euclidean right norm/sign, no double normalization, `col_pair`, complex
   and small-imaginary pairs, defective Jordan blocks, `INFO` failure, and sorted RCOND.
   Audit both legacy call sites, including `src/tc_hamiltonian/htilde_mat.irp.f:30`.
3. Test the lifecycle: immediately after diagonalization assert `psi_coef=abs(l*r)`;
   after saving assert `determinants/psi_coef=psi_r_coef_bi_ortho`. Test `read_wf=True`
   with dedicated arrays and the legacy fallback, comparing determinant identity and
   sort keys. Extend `src/transcorrelated/audit_sorted_tc.irp.f` and kernel checks.
   Resolve or explicitly declare the restart mismatch unsupported; do not assume safety.
4. Audit consumers by actual coefficient use. TC transition matrices use matched
   `l_i r_j` products (`src/transcorrelated/tc_prop.irp.f:32-51`); test off-diagonal
   states. Generic densities/2-RDMs square or pass `psi_coef` directly and are not valid
   TC consumers without a bilinear interface. TC natural orbitals use the TC transition
   matrix (`src/transcorrelated/tc_natorb.irp.f:25,55-79`); generic `save_natorb` is not
   a TC acceptance test. Check left-only QMC export scaling explicitly
   (`src/transcorrelated/psi_left_qmc.irp.f:32-40`).
5. Cover `N_states=2`, `s2_eig`, `state_following_tc`, full and Davidson branches,
   restart, both TC suite orders, kernel checks, tau=0, A3 bands, A5, Hermitian
   bit identity, and Linux A7.

## RCOND policy

Warn on per-mode `RCONDE/RCONDV < 1e-8`, then require residuals, overlap, and bilinear
consumer invariants before accepting or saving results. Stop on `INFO`, non-finite
output, or failed invariants; if C cannot meet them, retain legacy or reject the case.
Warning-and-continue unconditionally is not sufficient.

## Rejected alternatives

- Right-only `diag_nonsym_right`; QR/`bi_ortho_degen` repair of a defective block.
- Silently changing the saved `psi_coef` format or deleting all of `non_hermit_dav`.
- Replacing specialized generalized/degenerate solvers with `diag_nonsym_bi`.
- Using bit equality of individual eigenvectors as the acceptance criterion.

## Verified test progress

- Synthetic solver/adapter tests: 8/8 Bats cases pass. The narrow solver changes
  preserve every nonzero imaginary pair, zero non-finite outputs, and report
  RCOND in sorted order. No production caller was rewired.
- Lifecycle/restart tests: 5/5 pass. They verify the in-memory/saved coefficient
  contract and determinant/order maps. The known restart product mismatch is
  explicitly reported as **UNSUPPORTED** (dedicated and legacy fallback about
  `6.42e-2`; two-state about `0.85`), not assumed away.
- Bilinear consumer tests (plan `docs/specs/t6d-consumer-tests.md`): 4/4 Bats
  cases pass (`consumer_check.bats`), and the existing kernel + lifecycle gates
  still pass 5/5. On the base fixture C1/C2/C3/C4 pass while C5 reports
  `UNSUPPORTED generic one-body density` (mismatch `9.37e-17`); synthetic
  non-Hermitian fixtures (`max |l-r|` `2.41e-2` and `1.74e-1`) still pass
  C1/C2/C4 while skipping C3 and report C5 mismatch `3.74e-3`. The `N_det=1`
  fixture reports both the C4 left-QMC shortcut (`1.0` instead of
  `psi_l_coef_bi_ortho`) and C5 as UNSUPPORTED. No production consumer or
  eigensolver caller was changed.
- Remaining before eigensolver adoption: RCOND/adoption policy, both TC suite
  orders, A3/A5/A7 coverage, and resolution or an explicit supported restriction
  for the restart path, left-only QMC `N_det=1` shortcut, and generic density
  consumer.
