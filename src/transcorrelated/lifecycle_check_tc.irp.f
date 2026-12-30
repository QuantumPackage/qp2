! ---

program lifecycle_check_tc
  use bitmasks
  use sizet
  implicit none
  BEGIN_DOC
  ! T6d wavefunction-lifecycle check on a copy of a TC EZFIO directory.
  ! The program deliberately calls the legacy diagonalize_CI_tc_bi_ortho
  ! path; it does not replace the eigensolver caller. Immediately after
  ! that call it checks psi_coef = abs(l*r), then reads the saved EZFIO
  ! arrays and checks the determinant and right-coefficient artefacts.
  ! The in-memory check is made when the legacy routine returns, before the
  ! saved artifact is read back; audit_sorted_tc performs the restart check
  ! in a separate process.
  END_DOC

  integer(size_t) :: i, ndet
  integer :: k, n_fail
  double precision :: e_tc(N_states), norm(N_states)
  double precision :: max_immediate, max_saved, err
  logical :: exists, finite_ok
  integer(bit_kind), allocatable :: saved_det(:,:,:)
  double precision, allocatable :: saved_coef(:,:)
  double precision, allocatable :: saved_l(:,:), saved_r(:,:)

  read_wf = .True.
  touch read_wf
  PROVIDE N_int N_det N_states psi_det psi_coef
  PROVIDE psi_l_coef_bi_ortho psi_r_coef_bi_ortho
  PROVIDE save_sorted_tc_wf

  if (N_det < 1) then
    print *, 'FAIL lifecycle_check_tc: no determinant in the EZFIO file'
    stop 1
  endif

  n_fail = 0
  ndet = N_det
  e_tc = 0.d0
  norm = 0.d0
  call diagonalize_CI_tc_bi_ortho(ndet, e_tc, norm)

  ! Do not request another provider between the diagonalization and this
  ! loop: psi_coef is the in-memory |l*r| object at this point.
  max_immediate = 0.d0
  finite_ok = .True.
  do k = 1, N_states
    do i = 1, N_det
      err = dabs(psi_coef(i,k) - dabs(psi_l_coef_bi_ortho(i,k) * &
        psi_r_coef_bi_ortho(i,k)))
      if (isnan(err)) finite_ok = .False.
      max_immediate = max(max_immediate, err)
    enddo
  enddo
  print '(A,ES24.16)', 'max |psi_coef - abs(l*r)| after diagonalize = ', &
    max_immediate

  ! Read the artefact just written, rather than the in-memory providers.
  call ezfio_has_determinants_psi_coef(exists)
  if (.not. exists) then
    print *, 'FAIL lifecycle_check_tc: determinants/psi_coef was not saved'
    stop 1
  endif
  allocate(saved_coef(N_det,N_states))
  allocate(saved_l(N_det,N_states), saved_r(N_det,N_states))
  allocate(saved_det(N_int,2,N_det))
  call ezfio_get_determinants_psi_coef(saved_coef)
  call ezfio_get_bi_ortho_psi_l_coef_bi_ortho(saved_l)
  call ezfio_get_bi_ortho_psi_r_coef_bi_ortho(saved_r)
  call read_dets(saved_det, N_int, N_det)

  do k = 1, N_states
    do i = 1, N_det
      if (isnan(saved_coef(i,k)) .or. isnan(saved_l(i,k)) .or. &
          isnan(saved_r(i,k))) finite_ok = .False.
    enddo
  enddo

  max_saved = 0.d0
  if (save_sorted_tc_wf) then
    PROVIDE psi_det_sorted_tc psi_l_coef_sorted_bi_ortho
    PROVIDE psi_r_coef_sorted_bi_ortho
    do k = 1, N_states
      do i = 1, N_det
        max_saved = max(max_saved, dabs(saved_coef(i,k) - &
          psi_r_coef_sorted_bi_ortho(i,k)))
        max_saved = max(max_saved, dabs(saved_l(i,k) - &
          psi_l_coef_sorted_bi_ortho(i,k)))
        max_saved = max(max_saved, dabs(saved_r(i,k) - &
          psi_r_coef_sorted_bi_ortho(i,k)))
      enddo
    enddo
    do i = 1, N_det
      do k = 1, N_int
        if (saved_det(k,1,i) /= psi_det_sorted_tc(k,1,i)) then
          n_fail = n_fail + 1
        endif
        if (saved_det(k,2,i) /= psi_det_sorted_tc(k,2,i)) then
          n_fail = n_fail + 1
        endif
      enddo
    enddo
  else
    do k = 1, N_states
      do i = 1, N_det
        max_saved = max(max_saved, dabs(saved_coef(i,k) - &
          psi_r_coef_bi_ortho(i,k)))
        max_saved = max(max_saved, dabs(saved_l(i,k) - &
          psi_l_coef_bi_ortho(i,k)))
        max_saved = max(max_saved, dabs(saved_r(i,k) - &
          psi_r_coef_bi_ortho(i,k)))
      enddo
    enddo
    do i = 1, N_det
      do k = 1, N_int
        if (saved_det(k,1,i) /= psi_det(k,1,i)) n_fail = n_fail + 1
        if (saved_det(k,2,i) /= psi_det(k,2,i)) n_fail = n_fail + 1
      enddo
    enddo
  endif

  print '(A,ES24.16)', 'max saved coefficient/right-array difference = ', &
    max_saved
  if (.not. finite_ok .or. max_immediate > 1.d-12) then
    print *, 'FAIL lifecycle_check_tc: psi_coef != abs(l*r) after diagonalize'
    n_fail = n_fail + 1
  endif
  if (.not. finite_ok .or. max_saved > 1.d-12) then
    print *, 'FAIL lifecycle_check_tc: saved coefficients differ from l/r'
    n_fail = n_fail + 1
  endif
  if (n_fail > 0) then
    print *, 'FAIL lifecycle_check_tc: lifecycle checks failed'
    stop 1
  endif

  print *, 'PASS lifecycle_check_tc: psi_coef == abs(l*r) after diagonalize'
  print *, 'PASS lifecycle_check_tc: saved determinants/psi_coef == ' // &
    'right coefficients'
  print *, 'PASS lifecycle_check_tc: saved determinant identity and ' // &
    'left/right arrays'

end
