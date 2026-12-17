======
biortho
======

Unit test module for the biorthogonal (left and right) eigensolver
utilities of the core ``utils`` module: :c:func:`diag_nonsym_bi`
(``src/utils/linear_algebra.irp.f``) and the ``bi_ortho_*`` routines
(``src/utils/biortho.irp.f``), plus the two T3c fixes of
:c:func:`diag_nonsym_right` and the legacy scaling contract of
``non_hermit_dav``'s ``non_hrmt_real_diag``.

This module contains no library code, only the program
``test_biortho``, which builds six synthetic cases (diagonalisable
non-symmetric, complex pair, defective Jordan block, degenerate
eigenvalues, ``diag_nonsym_right`` pair adjacency, wrapper scaling),
prints one ``PASS case_x`` line per case, and exits non-zero when one
fails. It reads no EZFIO file and no keyword: the binary is run directly
by ``src/biortho/05.biortho.bats``.

Why not in ``utils`` directly: ``src/utils/NEED`` is empty while
``src/utils/EZFIO.cfg`` exists, so the generated
``src/utils/ezfio_interface.irp.f`` PROVIDEs ``ezfio_filename`` and uses
``mpi_master``. A program inside ``utils`` forces that module through
IRPF90, where neither entity resolves; giving ``utils`` the
``ezfio_files`` it needs would close the cycle
``utils -> ezfio_files -> utils`` (``src/ezfio_files/NEED`` lists
``utils``). ``biortho`` NEEDs ``utils`` and ``ezfio_files`` instead.

Case f additionally calls ``non_hrmt_real_diag``, so ``NEED`` also lists
``tc_keywords`` and ``non_hermit_dav``. That dependency is the price of
testing the wrapper's legacy scaling where it lives; when T7 removes the
plugins, case f goes with it and ``NEED`` drops back to
``utils ezfio_files``.
