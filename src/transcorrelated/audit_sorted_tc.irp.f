! ---

program audit_sorted_tc
  use bitmasks
  use sizet
  implicit none
  BEGIN_DOC
  ! T6d restart audit of the wave function stored in the EZFIO directory
  ! given to `qp run audit_sorted_tc <ezfio>` (read_wf = True).
  !
  ! The saved determinants/psi_coef artefact is the right vector, whereas
  ! the in-memory diagonalization contract is psi_coef = abs(l*r). This
  ! program checks the restart arrays and both sort maps explicitly, then
  ! reports that restart as UNSUPPORTED rather than silently accepting the
  ! different coefficient semantics. Exit 0 is reserved for a supported
  ! restart; exit 2 means the structural checks passed but the known
  ! restart mismatch remains unsupported; exit 1 means a structural check
  ! failed. With the current save format, a structurally valid audit exits 2.
  !
  ! For each sorted array, the order provider maps an original determinant
  ! to its sorted position. The checks below compare determinant bitmasks
  ! and sort keys through that map, so they remain meaningful for N_states
  ! > 1, where the generic and TC keys need not be monotone transforms.
  END_DOC

  integer(size_t) :: i, pos
  integer :: k, n_diff_det, n_diff_sel, n_fail
  integer :: n_sort_fail, n_key_fail
  logical :: has_l, has_r, exists, finite_ok
  double precision :: max_saved_right, max_readback, max_product
  double precision :: max_key_tc, max_key_generic, max_cross_key
  double precision :: err
  double precision, allocatable :: saved_coef(:,:)
  double precision, allocatable :: saved_l(:,:), saved_r(:,:)
  integer(bit_kind), allocatable :: saved_det(:,:,:)

  read_wf = .True.
  touch read_wf
  PROVIDE N_int N_det N_states psi_det psi_coef
  PROVIDE psi_l_coef_bi_ortho psi_r_coef_bi_ortho
  PROVIDE N_det_selectors psi_selectors
  PROVIDE psi_det_sorted psi_det_sorted_tc
  PROVIDE psi_det_sorted_order psi_det_sorted_tc_order
  PROVIDE psi_average_norm_contrib psi_average_norm_contrib_tc
  PROVIDE psi_average_norm_contrib_sorted
  PROVIDE psi_average_norm_contrib_sorted_tc
  PROVIDE psi_coef_sorted psi_coef_sorted_tc

  n_fail = 0
  n_sort_fail = 0
  n_key_fail = 0
  max_saved_right = 0.d0
  max_readback = 0.d0
  max_product = 0.d0
  max_key_tc = 0.d0
  max_key_generic = 0.d0
  max_cross_key = 0.d0
  finite_ok = .True.

  ! Read the saved artefact independently of the providers.
  call ezfio_has_determinants_psi_coef(exists)
  if (.not. exists) then
    print *, 'FAIL audit_sorted_tc: determinants/psi_coef is absent'
    stop 1
  endif
  allocate(saved_coef(N_det,N_states))
  allocate(saved_det(N_int,2,N_det))
  call ezfio_get_determinants_psi_coef(saved_coef)
  call read_dets(saved_det, N_int, N_det)
  call ezfio_has_bi_ortho_psi_l_coef_bi_ortho(has_l)
  call ezfio_has_bi_ortho_psi_r_coef_bi_ortho(has_r)

  if (has_l .and. has_r) then
    allocate(saved_l(N_det,N_states), saved_r(N_det,N_states))
    call ezfio_get_bi_ortho_psi_l_coef_bi_ortho(saved_l)
    call ezfio_get_bi_ortho_psi_r_coef_bi_ortho(saved_r)
  else if (has_l .or. has_r) then
    print *, 'FAIL audit_sorted_tc: only one dedicated coefficient array exists'
    stop 1
  endif

  ! The saved generic coefficients and the dedicated right array must be
  ! the same artefact. Also check that read_wf=True returned those arrays.
  do k = 1, N_states
    do i = 1, N_det
      if (isnan(saved_coef(i,k)) .or. isnan(psi_coef(i,k)) .or. &
          isnan(psi_l_coef_bi_ortho(i,k)) .or. &
          isnan(psi_r_coef_bi_ortho(i,k))) finite_ok = .False.
      if (has_l .and. has_r) then
        if (isnan(saved_l(i,k)) .or. isnan(saved_r(i,k))) then
          finite_ok = .False.
        endif
      endif
      max_saved_right = max(max_saved_right, dabs(saved_coef(i,k) - &
        psi_r_coef_bi_ortho(i,k)))
      max_readback = max(max_readback, dabs(saved_coef(i,k) - psi_coef(i,k)))
      if (has_l .and. has_r) then
        max_readback = max(max_readback, dabs(saved_l(i,k) - &
          psi_l_coef_bi_ortho(i,k)))
        max_readback = max(max_readback, dabs(saved_r(i,k) - &
          psi_r_coef_bi_ortho(i,k)))
      else
        ! The legacy fallback manufactures l = r = psi_coef.
        max_readback = max(max_readback, dabs(psi_coef(i,k) - &
          psi_l_coef_bi_ortho(i,k)))
        max_readback = max(max_readback, dabs(psi_coef(i,k) - &
          psi_r_coef_bi_ortho(i,k)))
      endif
      err = dabs(psi_coef(i,k) - dabs(&
        psi_l_coef_bi_ortho(i,k) * psi_r_coef_bi_ortho(i,k)))
      if (isnan(err)) finite_ok = .False.
      max_product = max(max_product, err)
    enddo
  enddo

  ! Determinant identity in the stored wave function.
  do i = 1, N_det
    do k = 1, N_int
      if (saved_det(k,1,i) /= psi_det(k,1,i)) n_fail = n_fail + 1
      if (saved_det(k,2,i) /= psi_det(k,2,i)) n_fail = n_fail + 1
    enddo
  enddo

  ! TC sort map: original i -> sorted position pos. Compare both the
  ! determinant identity and the actual TC sort key at that position.
  do i = 1, N_det
    pos = int(psi_det_sorted_tc_order(i), size_t)
    if (pos < 1_size_t .or. pos > N_det) then
      n_sort_fail = n_sort_fail + 1
      cycle
    endif
    do k = 1, N_int
      if (psi_det_sorted_tc(k,1,pos) /= psi_det(k,1,i)) then
        n_sort_fail = n_sort_fail + 1
      endif
      if (psi_det_sorted_tc(k,2,pos) /= psi_det(k,2,i)) then
        n_sort_fail = n_sort_fail + 1
      endif
    enddo
    err = dabs(psi_average_norm_contrib_sorted_tc(pos) - &
      psi_average_norm_contrib_tc(i))
    max_key_tc = max(max_key_tc, err)
    if (isnan(err)) finite_ok = .False.
    if (err > 1.d-12) n_key_fail = n_key_fail + 1
  enddo

  ! Generic sort map and its independent psi_coef**2-based key.
  do i = 1, N_det
    pos = psi_det_sorted_order(i)
    if (pos < 1_size_t .or. pos > N_det) then
      n_sort_fail = n_sort_fail + 1
      cycle
    endif
    do k = 1, N_int
      if (psi_det_sorted(k,1,pos) /= psi_det(k,1,i)) then
        n_sort_fail = n_sort_fail + 1
      endif
      if (psi_det_sorted(k,2,pos) /= psi_det(k,2,i)) then
        n_sort_fail = n_sort_fail + 1
      endif
    enddo
    err = dabs(psi_average_norm_contrib_sorted(pos) - &
      psi_average_norm_contrib(i))
    max_key_generic = max(max_key_generic, err)
    if (isnan(err)) finite_ok = .False.
    if (err > 1.d-12) n_key_fail = n_key_fail + 1
    do k = 1, N_states
      err = dabs(psi_coef_sorted(pos,k) - psi_coef(i,k))
      if (isnan(err)) finite_ok = .False.
    if (err > 1.d-12) n_key_fail = n_key_fail + 1
    enddo
  enddo

  ! Retain the T5b cross-source comparison, but do not assume equal TC and
  ! generic permutations for multiple states. The key comparison is explicit.
  n_diff_det = 0
  n_diff_sel = 0
  do i = 1, N_det
    do k = 1, N_int
      if (psi_det_sorted(k,1,i) /= psi_det_sorted_tc(k,1,i)) then
        n_diff_det = n_diff_det + 1
      endif
      if (psi_det_sorted(k,2,i) /= psi_det_sorted_tc(k,2,i)) then
        n_diff_det = n_diff_det + 1
      endif
    enddo
    err = dabs(psi_average_norm_contrib_sorted(i) - &
      psi_average_norm_contrib_sorted_tc(i))
    if (isnan(err)) finite_ok = .False.
    max_cross_key = max(max_cross_key, err)
  enddo
  do i = 1, N_det_selectors
    do k = 1, N_int
      if (psi_selectors(k,1,i) /= psi_det_sorted_tc(k,1,i)) then
        n_diff_sel = n_diff_sel + 1
      endif
      if (psi_selectors(k,2,i) /= psi_det_sorted_tc(k,2,i)) then
        n_diff_sel = n_diff_sel + 1
      endif
    enddo
  enddo

  print '(A,I0)', 'determinants checked : ', int(N_det,4)
  print '(A,I0)', 'psi_det_sorted /= psi_det_sorted_tc positions : ', n_diff_det
  print '(A,I0)', 'psi_selectors /= psi_det_sorted_tc positions  : ', n_diff_sel
  print '(A,ES24.16)', 'max |saved psi_coef - psi_r| = ', max_saved_right
  print '(A,ES24.16)', 'max restart readback difference = ', max_readback
  print '(A,ES24.16)', 'max |psi_coef - abs(l*r)| on restart = ', &
    max_product
  print '(A,ES24.16)', 'max TC sort-key map error = ', max_key_tc
  print '(A,ES24.16)', 'max generic sort-key map error = ', &
    max_key_generic
  print '(A,ES24.16)', 'max cross-source sort-key difference = ', &
    max_cross_key

  if (.not. finite_ok) then
    print *, 'FAIL audit_sorted_tc: non-finite coefficient or sort key'
    n_fail = n_fail + 1
  endif
  if (max_saved_right > 1.d-12 .or. max_readback > 1.d-12) then
    print *, 'FAIL audit_sorted_tc: saved/restart coefficient arrays differ'
    n_fail = n_fail + 1
  endif
  if (n_sort_fail > 0 .or. n_key_fail > 0) then
    print *, 'FAIL audit_sorted_tc: determinant or sort-key map is inconsistent'
    n_fail = n_fail + 1
  endif
  if (n_diff_sel > 0) then
    print *, 'FAIL audit_sorted_tc: selectors are not the TC sorted determinants'
    n_fail = n_fail + 1
  endif
  ! For N_states=1 the generic key (psi_coef**2) and the TC key (|l*r|)
  ! are monotone transforms only when psi_coef=abs(l*r) (the in-memory
  ! contract).  On a restart read, psi_coef is the saved right vector, so
  ! the two permutations may differ; that is part of the unsupported
  ! restart mismatch reported below, not a structural map failure (both
  ! maps are independently checked against their own keys above).
  if (N_states == 1 .and. n_diff_det > 0) then
    if (max_product <= 1.d-12) then
      print *, 'FAIL audit_sorted_tc: generic and TC sorts differ for one state'
      n_fail = n_fail + 1
    else
      print *, 'UNSUPPORTED audit_sorted_tc: restart generic and TC sort ' // &
        'permutations differ'
      print '(A,I0)', '  differing determinant positions : ', n_diff_det
    endif
  endif
  if (n_fail > 0) then
    print *, 'FAIL audit_sorted_tc: structural restart check failed'
    stop 1
  endif

  print *, 'PASS audit_sorted_tc: dedicated/fallback arrays and ' // &
    'determinant maps read'
  print *, 'UNSUPPORTED audit_sorted_tc: saved determinants/psi_coef ' // &
    'is the right vector,'
  print *, '  not generally abs(l*r); legacy fallback sets l=r=psi_coef'
  print *, 'Restart remains unsupported until the coefficient contract ' // &
    'is resolved.'
  stop 2

end
