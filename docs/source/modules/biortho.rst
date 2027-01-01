.. _module_biortho:

.. program:: biortho

.. default-role:: option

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



Programs
--------

 * :ref:`test_biortho`

Subroutines / functions
-----------------------

.. c:function:: void tb_case_a(void)


    File : :file:`test_biortho.irp.f`

    .. code:: fortran

        subroutine tb_case_a(n_fail)


    Case a: diagonalisable non-symmetric matrices with the analytic
    eigenvalues 1, 3 and 2, 5. Asserts the eigenvalues, the right and
    left residual norms, Vl^T Vr = 1 to 1e-10, and that no conditioning
    warning is raised (min RCONDE and min RCONDV above 1e-8).

    Called by:

    .. hlist::
       :columns: 3

       * :c:func:`test_biortho`

    Calls:

    .. hlist::
       :columns: 3

       * :c:func:`bi_ortho_check`
       * :c:func:`bi_ortho_normalize`
       * :c:func:`diag_nonsym_bi`
       * :c:func:`tb_res_left`
       * :c:func:`tb_res_right`


.. c:function:: void tb_case_b(void)


    File : :file:`test_biortho.irp.f`

    .. code:: fortran

        subroutine tb_case_b(n_fail)


    Case b: A = [[0,-1],[1,0]], lambda = +-i. Checks the documented
    storage: energy = (Re lambda, Im lambda) = (0, 1); the right columns
    are Re and Im of lambda z and the left columns Re and Im of
    lambda vl, so dividing them by lambda gives back the eigenvectors;
    the 2 by 2 block is the identity to 1e-10.

    Called by:

    .. hlist::
       :columns: 3

       * :c:func:`test_biortho`

    Calls:

    .. hlist::
       :columns: 3

       * :c:func:`bi_ortho_check`
       * :c:func:`diag_nonsym_bi`
       * :c:func:`tb_res_left_c`
       * :c:func:`tb_res_right_c`


.. c:function:: void tb_case_c(void)


    File : :file:`test_biortho.irp.f`

    .. code:: fortran

        subroutine tb_case_c(n_fail)


    Case c: the defective Jordan block [[1,1],[0,1]]. Both eigenvalues
    are 1 and there is a single eigenvector, so dgeevx reports a tiny
    RCONDV, `diag_nonsym_bi` prints its WARNING, `bi_ortho_check`
    reports a large deviation, and none of them stops. Asserts the
    eigenvalues, min(RCONDV) < 1e-8, the deviation above 1e-2 and that
    the program goes on.

    Called by:

    .. hlist::
       :columns: 3

       * :c:func:`test_biortho`

    Calls:

    .. hlist::
       :columns: 3

       * :c:func:`bi_ortho_check`
       * :c:func:`diag_nonsym_bi`


.. c:function:: void tb_case_d(void)


    File : :file:`test_biortho.irp.f`

    .. code:: fortran

        subroutine tb_case_d(n_fail)


    Case d: degenerate eigenvalues.

    d1: A = identity 2 by 2. The two eigenvectors are arbitrary and
    LAPACK may pair the left and right ones in either order, so the
    biorthogonality is asserted after `bi_ortho_degen`, which mixes the
    block with a QR factorisation.

    d2: the 4 by 4 matrix [[C,I],[0,C]] with C = [[0,-1],[1,0]], whose
    double eigenvalue +-i has a single eigenvector (a Jordan block over
    the complexes). The two conjugate pairs must stay on adjacent
    columns, `bi_ortho_get_degen` must group all four columns, and
    `bi_ortho_degen` must not stop. Its block mixing cannot repair a
    defective block - the warning comes from diag_nonsym_bi's RCONDV,
    not from the overlap - so the residuals are printed, not asserted.

    Called by:

    .. hlist::
       :columns: 3

       * :c:func:`test_biortho`

    Calls:

    .. hlist::
       :columns: 3

       * :c:func:`bi_ortho_check`
       * :c:func:`bi_ortho_degen`
       * :c:func:`bi_ortho_get_degen`
       * :c:func:`bi_ortho_qr`
       * :c:func:`diag_nonsym_bi`
       * :c:func:`tb_res_right`
       * :c:func:`tb_res_right_c`


.. c:function:: void tb_case_e(void)


    File : :file:`test_biortho.irp.f`

    .. code:: fortran

        subroutine tb_case_e(n_fail)


    Case e (T3c regression): `diag_nonsym_right` on a 4 by 4 matrix whose
    spectrum is {1, 0.5 +- 2i, 3}. Re(lambda) of the pair is 0.5 and its
    Im is 2, so the former sort on the flat stored energy placed the real
    eigenvalue 1 BETWEEN the pair's two columns; the block sort must keep
    them adjacent. The residual, taken on the complex vector
    (V(:,1) + i V(:,2)) / lambda, pins the documented lambda*v storage.

    Note on -fcheck=all: the rest of T3c is the IWORK size, and an IWORK
    overrun happens INSIDE LAPACK, outside any Fortran object this test
    compiles, so -fcheck cannot observe it. That fix is a specification
    fix (dgeevx documents N+6); this case proves the sort fix only.

    Called by:

    .. hlist::
       :columns: 3

       * :c:func:`test_biortho`

    Calls:

    .. hlist::
       :columns: 3

       * :c:func:`diag_nonsym_right`
       * :c:func:`tb_res_right`
       * :c:func:`tb_res_right_c`


.. c:function:: void tb_case_f(void)


    File : :file:`test_biortho.irp.f`

    .. code:: fortran

        subroutine tb_case_f(n_fail)


    Case f: pin the normalization gauge. With unit-magnitude overlaps the
    utility must flip a negative left vector but leave both right vectors
    unchanged; a second call must be a no-op. The solver output is also
    checked against `diag_nonsym_right`, so its right norm and sign are the
    raw LAPACK gauge and a further normalization cannot change them.

    Called by:

    .. hlist::
       :columns: 3

       * :c:func:`test_biortho`

    Calls:

    .. hlist::
       :columns: 3

       * :c:func:`bi_ortho_check`
       * :c:func:`bi_ortho_normalize`
       * :c:func:`diag_nonsym_bi`
       * :c:func:`diag_nonsym_right`


.. c:function:: void tb_case_g(void)


    File : :file:`test_biortho.irp.f`

    .. code:: fortran

        subroutine tb_case_g(n_fail)


    Case g: an ordinary pair and a pair with |Im(lambda)| below the old
    absolute filter must both remain two-column complex pairs. Check the
    explicit map, the stored lambda*v convention, left/right residuals,
    biorthogonality and the unit norm of the reconstructed right vector.
    The same two matrices are run through `diag_nonsym_right`.

    Called by:

    .. hlist::
       :columns: 3

       * :c:func:`test_biortho`

    Calls:

    .. hlist::
       :columns: 3

       * :c:func:`bi_ortho_check`
       * :c:func:`diag_nonsym_bi`
       * :c:func:`diag_nonsym_right`
       * :c:func:`tb_res_left_c`
       * :c:func:`tb_res_right_c`


.. c:function:: void tb_case_h(void)


    File : :file:`test_biortho.irp.f`

    .. code:: fortran

        subroutine tb_case_h(n_fail)


    Case h: [[3,1,0],[0,3,0],[0,0,1]] has LAPACK order (3,3,1)
    but stored order (1,3,3). The healthy mode must have large RCOND;
    both Jordan modes must have small RCOND. The warning must name the
    sorted defective energy 3, not the healthy energy 1, and the defective
    block must still fail the biorthogonality check.

    Called by:

    .. hlist::
       :columns: 3

       * :c:func:`test_biortho`

    Calls:

    .. hlist::
       :columns: 3

       * :c:func:`bi_ortho_check`
       * :c:func:`diag_nonsym_bi`
       * :c:func:`tb_res_left`
       * :c:func:`tb_res_right`


.. c:function:: void tb_case_i(void)


    File : :file:`test_biortho.irp.f`

    .. code:: fortran

        subroutine tb_case_i(n_fail)


    Case i: N=0 with zero leading dimensions makes dgeevx reject an
    argument without any invalid array access. E_ldim=1 keeps a nonempty
    energy sentinel so the INFO zeroing path is checked by value. A NaN
    input must likewise return finite zero outputs, including col_pair.

    Called by:

    .. hlist::
       :columns: 3

       * :c:func:`test_biortho`

    Calls:

    .. hlist::
       :columns: 3

       * :c:func:`diag_nonsym_bi`


.. c:function:: void tb_res_left(void)


    File : :file:`test_biortho.irp.f`

    .. code:: fortran

        subroutine tb_res_left(n, A, u, lam, res)


    res = || u^T A - lambda u^T ||_2 / || u ||_2 for a real u: the
    bilinear left residual, not the conjugate-transpose one.

    Called by:

    .. hlist::
       :columns: 3

       * :c:func:`tb_case_a`
       * :c:func:`tb_case_h`


.. c:function:: void tb_res_left_c(void)


    File : :file:`test_biortho.irp.f`

    .. code:: fortran

        subroutine tb_res_left_c(n, A, u, lam, res)


    res = || u^T A - lambda u^T ||_2 / || u ||_2 for a complex u and a
    real A: the bilinear left residual.

    Called by:

    .. hlist::
       :columns: 3

       * :c:func:`tb_case_b`
       * :c:func:`tb_case_g`


.. c:function:: void tb_res_right(void)


    File : :file:`test_biortho.irp.f`

    .. code:: fortran

        subroutine tb_res_right(n, A, v, lam, res)


    res = || A v - lambda v ||_2 / || v ||_2 for a real v.

    Called by:

    .. hlist::
       :columns: 3

       * :c:func:`tb_case_a`
       * :c:func:`tb_case_d`
       * :c:func:`tb_case_e`
       * :c:func:`tb_case_h`


.. c:function:: void tb_res_right_c(void)


    File : :file:`test_biortho.irp.f`

    .. code:: fortran

        subroutine tb_res_right_c(n, A, v, lam, res)


    res = || A v - lambda v ||_2 / || v ||_2 for a complex v and a real
    A.

    Called by:

    .. hlist::
       :columns: 3

       * :c:func:`tb_case_b`
       * :c:func:`tb_case_d`
       * :c:func:`tb_case_e`
       * :c:func:`tb_case_g`
