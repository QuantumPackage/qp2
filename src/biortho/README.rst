======
biortho
======

Unit test module for the biorthogonal (left and right) eigensolver utilities.
:c:func:`diag_nonsym_bi` and :c:func:`diag_nonsym_right` remain in
``src/utils/linear_algebra.irp.f``; the ``bi_ortho_*`` routines moved to
``src/bi_ortho/biortho.irp.f``. The module contains no library code, only the
program ``test_biortho``.

The program builds nine synthetic cases (a-i): diagonalisable non-symmetric
matrices, complex pairs, defective Jordan blocks, degenerate eigenvalues,
``diag_nonsym_right`` pair adjacency, normalization gauge and idempotence,
small-imaginary pairs, sorted per-mode RCOND diagnostics, and INFO/non-finite
handling. It prints one ``PASS case_x`` line per case and exits non-zero when
one fails. It reads no EZFIO file and no keyword;
``src/biortho/05.biortho.bats`` runs the binary directly without skips.

``biortho`` NEEDs ``bi_ortho ezfio_files tc_keywords``. ``bi_ortho`` carries
``utils`` transitively, so the linear-algebra routines remain available.
``tc_keywords`` is the interim provider carrier for the ``bi_ortho`` library
until T7; the former ``non_hermit_dav`` dependency was removed.

The test module stays separate from ``utils`` directly: ``src/utils/NEED`` is
empty while ``src/utils/EZFIO.cfg`` exists, and adding ``ezfio_files`` to
``utils`` would close the ``utils -> ezfio_files -> utils`` cycle.
