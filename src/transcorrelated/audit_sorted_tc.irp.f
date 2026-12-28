! ---

program audit_sorted_tc
  use bitmasks
  use sizet
  implicit none
  BEGIN_DOC
  ! Data-source audit of the T5b rewire, on the wave function stored in
  ! the EZFIO directory given to `qp run audit_sorted_tc <ezfio>` (use
  ! read_wf = True; typically a post-run O_tc_scf fixture, N_det ~ 32k).
  !
  ! The rewired driver (core selection.irp.f) reads psi_det_sorted /
  ! psi_det_sorted_order / psi_selectors where the deleted fork read the
  ! _tc arrays. Two equalities must hold for the driver to see what the
  ! fork saw:
  !
  !  * psi_det_sorted == psi_det_sorted_tc element-wise (the two sorts
  !    key on psi_coef^2 = |l.r|^2 and |l.r|; monotone transforms of
  !    each other for N_states = 1, so the permutations must coincide up
  !    to sort-stability on ties -- a differing position is a structural
  !    suspect for a selection-trajectory shift);
  !  * psi_selectors == psi_det_sorted_tc element-wise for
  !    i <= N_det_selectors (the fci_tc_bi/selectors.irp.f binding at
  !    N_det_selectors = N_det), which is the minilist alias the driver
  !    relies on.
  !
  ! Prints the differing-position counts; exit status 0 only when both
  ! are zero (`stop 1` otherwise).
  END_DOC

  integer(size_t) :: i
  integer :: k, n_diff_det, n_diff_sel

  read_wf = .True.
  touch read_wf
  PROVIDE N_int N_det psi_det
  PROVIDE N_det_selectors psi_selectors
  PROVIDE psi_det_sorted psi_det_sorted_tc

  n_diff_det = 0
  do i = 1, N_det
    do k = 1, N_int
      if (psi_det_sorted(k,1,i) /= psi_det_sorted_tc(k,1,i)) n_diff_det = n_diff_det + 1
      if (psi_det_sorted(k,2,i) /= psi_det_sorted_tc(k,2,i)) n_diff_det = n_diff_det + 1
    enddo
  enddo

  n_diff_sel = 0
  do i = 1, N_det_selectors
    do k = 1, N_int
      if (psi_selectors(k,1,i) /= psi_det_sorted_tc(k,1,i)) n_diff_sel = n_diff_sel + 1
      if (psi_selectors(k,2,i) /= psi_det_sorted_tc(k,2,i)) n_diff_sel = n_diff_sel + 1
    enddo
  enddo

  print '(A,I0)', 'determinants checked : ', int(N_det,4)
  print '(A,I0)', 'psi_det_sorted /= psi_det_sorted_tc positions : ', n_diff_det
  print '(A,I0)', 'psi_selectors /= psi_det_sorted_tc positions  : ', n_diff_sel

  if (n_diff_det > 0 .or. n_diff_sel > 0) then
    print *, 'FAIL audit_sorted_tc: the driver data sources differ from the fork arrays'
    stop 1
  endif
  print *, 'PASS audit_sorted_tc: psi_det_sorted == psi_det_sorted_tc and psi_selectors == psi_det_sorted_tc'

end
