.. _test_biortho: 
 
.. program:: test_biortho 
 
============ 
test_biortho 
============ 
 
 
 
 
 Standalone unit test of `diag_nonsym_bi` (in 
 src/utils/linear_algebra.irp.f) and of the biorthogonal utilities of 
 src/utils/biortho.irp.f. It needs no EZFIO file and reads no 
 keyword: the binary is run directly, see src/biortho/05.biortho.bats. 
  
 Four cases, each printing one 'PASS case_x' line: 
  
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
  
 Every WARNING printed by the routines is part of the expected output 
 of cases c and d; cases a and b fail if any conditioning warning is 
 raised. The exit status is 0 only when all four cases pass (`stop 1` 
 otherwise), so the bats wrapper is a real gate. 
 
 Calls: 
 
 .. hlist:: 
    :columns: 3 
 
    * :c:func:`tb_case_a` 
    * :c:func:`tb_case_b` 
    * :c:func:`tb_case_c` 
    * :c:func:`tb_case_d` 
    * :c:func:`tb_case_e` 
