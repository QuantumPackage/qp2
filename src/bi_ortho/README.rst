==========
bi_ortho
==========

Library module (T6b, D4): bi-orthogonal left/right MOs and CI vectors and
biorthogonalisation utilities. The thin D4 eigensolver wrapper is deferred to
T6d; it is not implemented here.

Scope (per docs/specs/t6b-movement-manifest.md section 1a):

- bi-orthogonal left/right MO coefficients (``mo_l_coef``, ``mo_r_coef``)
  and the bi-orthogonal overlap;
- the TC wavefunction's left/right CI vector view (``psi_coef = |l·r|`` in
  memory, right vector on disk — T6d consumer audit pending);
- the sorted TC determinant list (``psi_det_sorted_tc`` family);
- biorthogonalisation utilities (``bi_ortho_check/normalize/qr/get_degen``),
  moved from ``src/utils/biortho.irp.f``;
- the old MO grid providers in ``bi_ort_mos_in_r_old.irp.f``, whose only
  reader is the ``bi_ort_ints`` driver in ``src/transcorrelated``.

``diag_nonsym_bi`` and the general linear-algebra routines stay in
``src/utils/linear_algebra.irp.f``; they were not moved by step 7.
``tc_h_eigvectors.irp.f`` remains in the ``cipsi_tc_bi_ortho`` plugin module
until T7 under the provider placement rule (see manifest §3a1).

EZFIO groups owned (after the step-6 key distribution): ``mo_r_coef``,
``mo_l_coef``, ``mo_r_coef_read``, ``mo_l_coef_read`` (group rename
``bi_ortho_mos`` → ``bi_ortho``) and ``psi_l_coef_bi_ortho``,
``psi_r_coef_bi_ortho`` (rename ``tc_bi_ortho`` → ``bi_ortho``).

Kept separate from ``src/biortho`` (the T3a *test* module, program
``test_biortho``, gate ``05.biortho.bats``): the test module's separation
from ``src/utils`` was deliberate (utils↔ezfio_files NEED cycle), and the
gate path must not move.

NEED is finalized at each move step (manifest "finalize at move time").
