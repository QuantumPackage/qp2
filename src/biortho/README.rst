======
biortho
======

Unit test module for the biorthogonal (left and right) eigensolver utilities.
:c:func:`diag_nonsym_bi` and :c:func:`diag_nonsym_right` remain in
``src/utils/linear_algebra.irp.f``; the ``bi_ortho_*`` routines moved to
``src/bi_ortho/biortho.irp.f``. The module contains no library code, only the
program ``test_biortho``.

The program builds five synthetic cases (a-e): diagonalisable non-symmetric
matrices, a complex pair, a defective Jordan block, degenerate eigenvalues,
and ``diag_nonsym_right`` pair adjacency. It prints one ``PASS case_x`` line
per case and exits non-zero when one fails. It reads no EZFIO file and no
keyword; ``src/biortho/05.biortho.bats`` runs the binary directly.

``biortho`` NEEDs ``bi_ortho ezfio_files tc_keywords``. ``bi_ortho`` carries
``utils`` transitively, so the linear-algebra routines remain available.
``tc_keywords`` is the interim provider carrier for the ``bi_ortho`` library
until T7; the former ``non_hermit_dav`` dependency and the stale case-f text
were removed because no such case exists.

The test module stays separate from ``utils`` directly: ``src/utils/NEED`` is
empty while ``src/utils/EZFIO.cfg`` exists, and adding ``ezfio_files`` to
``utils`` would close the ``utils -> ezfio_files -> utils`` cycle.
