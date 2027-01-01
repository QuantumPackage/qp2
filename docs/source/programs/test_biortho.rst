.. _test_biortho:

.. program:: test_biortho

=============
test_biortho
=============




 Standalone unit test of `diag_nonsym_bi` (in
 src/utils/linear_algebra.irp.f) and of the biorthogonal utilities of
 src/bi_ortho/biortho.irp.f. It needs no EZFIO file and reads no
 keyword: the binary is run directly, see src/biortho/05.biortho.bats.

 Nine cases, each printing one 'PASS case_x' line:

   a. diagonalisable non-symmetric 2 by 2 matrices ([[1,2],[0,3]] and
      [[4,2],[1,3]]): analytic eigenvalues, right and left residuals,
      and Vl^T Vr = 1 to 1e-10;
   b. a complex pair ([[0,-1],[1,0]], lambda = +-i): the stored
      columns are checked against the documented convention (Vr and
      Vl hold the real and imaginary parts of lambda times the
      eigenvector, and the block is |lambda|^2 s / 2 times the
      identity times the dividing factor) and Vl^T Vr = 1;
   c. a defective Jordan block ([[1,1],[0,1]]): RCONDV is small and
      the program does not stop;
   d. degenerate eigenvalues ([[1,0],[0,1]] and a 4 by 4 matrix with
      a defective double complex eigenvalue): the two columns of a
      complex pair stay adjacent, `bi_ortho_degen` restores
      Vl^T Vr = 1 on the diagonalisable case, and the defective one
      is exercised without stopping, its small RCONDV being the
      signal that the block cannot be repaired (the residuals are
      printed for the record).
   e. T3c regression: `diag_nonsym_right` on a 4 by 4 matrix with the
      spectrum {1, 0.5+-2i, 3}, where the real eigenvalue 1 lies
      between Re(lambda)=0.5 and Im(lambda)=2 of the pair, so the old
      flat sort separated the pair's two columns. Asserts adjacency
      and the lambda*v reconstruction.
   f. normalization gauge: positive and negative unit overlaps, an
      idempotent second normalization, unchanged right Euclidean norm
      and sign, and no second normalization of solver output;
   g. ordinary and small-imaginary complex pairs in both solvers:
      `col_pair`, pair adjacency, lambda*v residuals and right norms;
   h. a sorted Jordan-plus-real spectrum: per-mode RCONDE/RCONDV,
      the defective overlap and the sorted warning mode;
   i. a safe zero-dimensional dgeevx INFO call and a NaN input: the
      INFO sentinel and all non-finite-case outputs are zeroed.

 Warnings from cases c, d, g and h are expected; the small pair in g
 has RCONDV below 1e-8. Case i also expects an INFO warning and a
 non-finite-input warning. Cases a, b and f fail if an unexpected
 conditioning warning is raised. The exit status is 0 only when all nine
 cases pass (`stop 1` otherwise), so the bats wrapper is a real gate.

 Calls:

 .. hlist::
    :columns: 3

    * :c:func:`tb_case_a`
    * :c:func:`tb_case_b`
    * :c:func:`tb_case_c`
    * :c:func:`tb_case_d`
    * :c:func:`tb_case_e`
    * :c:func:`tb_case_f`
    * :c:func:`tb_case_g`
    * :c:func:`tb_case_h`
    * :c:func:`tb_case_i`
