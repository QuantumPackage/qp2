! ---

program test_tc_davidson_pairs

  BEGIN_DOC
  ! Tests the complex pairs of eigenvalues in the nonsymmetric Davidson
  ! diagonalization, on model matrices with known eigenvalues.
  !
  ! The matrices do not depend on the EZFIO file. The last line is
  ! 'Number of failed tests = 0' if everything is correct.
  END_DOC

  implicit none
  integer :: n_failed

  PROVIDE ezfio_filename

  n_failed = 0
  call test_ritz_pairs(n_failed)
  call test_davidson_pairs(n_failed)
  print *, 'Number of failed tests =', n_failed

end

! ---

BEGIN_PROVIDER [integer, n_model_pairs]

  implicit none
  BEGIN_DOC
  ! Size of the model matrix
  END_DOC

  n_model_pairs = 60

END_PROVIDER

 BEGIN_PROVIDER [double precision, h_model_pairs, (n_model_pairs,n_model_pairs)]
&BEGIN_PROVIDER [double precision, s2_model_pairs, (n_model_pairs)]

  implicit none
  BEGIN_DOC
  ! Model matrix and its diagonal S^2, set by hand in test_davidson_pairs
  END_DOC

  h_model_pairs  = 0.d0
  s2_model_pairs = expected_s2

END_PROVIDER

! ---

subroutine h_model_pairs_u_0(v, s, u, n_vec, sze)

  BEGIN_DOC
  ! v = H u and s = S^2 u for the model matrix
  END_DOC

  use sizet
  implicit none
  integer, intent(in)           :: n_vec
  integer(size_t), intent(in)   :: sze
  double precision, intent(in)  :: u(sze,n_vec)
  double precision, intent(out) :: v(sze,n_vec), s(sze,n_vec)
  integer(size_t)               :: i
  integer                       :: k, sze4

  sze4 = int(sze,4)
  call dgemm('N', 'N', sze4, n_vec, sze4, 1.d0, h_model_pairs, sze4, u, sze4, 0.d0, v, sze4)
  do k = 1, n_vec
    do i = 1, sze
      s(i,k) = s2_model_pairs(i) * u(i,k)
    enddo
  enddo

end

! ---

subroutine check_pairs(label, ok, n_failed)

  implicit none
  BEGIN_DOC
  ! Prints the result of one test
  END_DOC
  character*(*), intent(in) :: label
  logical, intent(in)       :: ok
  integer, intent(inout)    :: n_failed

  if (ok) then
    print *, 'passed: ', label
  else
    print *, 'FAILED: ', label
    n_failed = n_failed + 1
  endif

end

! ---

double precision function stable_space_error(n, ldh, h, m, c)

  BEGIN_DOC
  ! Largest element of h c - c (c^T c)^{-1} c^T h c: zero if the space spanned by
  ! the m columns of c is stable by h.
  END_DOC

  use sizet
  implicit none
  integer, intent(in)          :: n, ldh, m
  double precision, intent(in) :: h(ldh,n), c(n,m)
  double precision             :: q(n,m), hq(n,m), b(m,m)

  q = c
  call ortho_qr(q, int(n,size_t), int(n,size_t), int(m,size_t))
  call dgemm('N', 'N', n, m, n, 1.d0, h, ldh, q, n, 0.d0, hq, n)
  call dgemm('T', 'N', m, m, n, 1.d0, q, n, hq, n, 0.d0, b, m)
  call dgemm('N', 'N', n, m, m, -1.d0, q, n, b, m, 1.d0, hq, n)
  stable_space_error = maxval(dabs(hq))

end

! ---

subroutine test_ritz_pairs(n_failed)

  BEGIN_DOC
  ! ritz_right_vectors and ritz_order: normal, degenerate and almost defective
  ! pairs, and all the positions of the N_st_diag limit.
  END_DOC

  use sizet
  implicit none
  integer, intent(inout)        :: n_failed
  integer, parameter            :: n = 10, ldh = 13
  integer                       :: i, j, k, i_case, i_filter, n_st, n_diag, n_keep, n_ok
  integer                       :: kind_y(n), kind0(n)
  logical                       :: is_real(n), is_real0(n), ok, expected
  double precision              :: h(ldh,n), y(ldh,n), lambda(n), s2(n)
  double precision              :: y0(ldh,n), lambda0(n), s20(n), im, coupling
  double precision, external    :: stable_space_error, u_dot_v
  character*(40)                :: label

  do i_case = 1, 6

    ! Five pairs and no real eigenvalue. The first one has the 2 x 2 matrix
    ! ( e, coupling ; -im^2/coupling, e ), with the eigenvalues e +/- i im
    if (i_case == 1) then
      label = 'complex pair'
      im = 0.3d0   ; coupling = 0.3d0
    else if (i_case == 2) then
      label = 'non-normal complex pair'
      im = 1.d-3   ; coupling = 1.d0
    else if (i_case == 3) then
      label = 'degenerate real eigenvalue, noise in WI'
      im = 5.d-8   ; coupling = 5.d-8
    else if (i_case == 4) then
      label = 'almost defective pair, WI = 5.d-8'
      im = 5.d-8   ; coupling = 1.d0
    else if (i_case == 5) then
      label = 'almost defective pair, WI = 1.d-10'
      im = 1.d-10  ; coupling = 1.d0
    else
      label = 'parallel Re and Im, WI = 1.d-16'
      im = 1.d-16  ; coupling = 1.d0
    endif

    h = 0.d0
    do i = 1, n, 2
      h(i  ,i  ) = dble(i)
      h(i+1,i+1) = dble(i)
      h(i  ,i+1) =  0.2d0
      h(i+1,i  ) = -0.2d0
    enddo
    h(1,2) = coupling
    h(2,1) = -im*im/coupling

    call ritz_right_vectors(n, ldh, h, y0, lambda0, kind0, is_real0)

    ok = .True.
    do k = 1, n, 2
      ok = ok .and. (kind0(k) == 1) .and. (kind0(k+1) == 2)
      ok = ok .and. (dabs(lambda0(k) - dble(k)) < 1.d-10) .and. (lambda0(k) == lambda0(k+1))
      ok = ok .and. (dabs(u_dot_v(y0(1,k  ), y0(1,k  ), int(n,size_t)) - 1.d0) < 1.d-12)
      ok = ok .and. (dabs(u_dot_v(y0(1,k+1), y0(1,k+1), int(n,size_t)) - 1.d0) < 1.d-12)
      ok = ok .and. (dabs(u_dot_v(y0(1,k  ), y0(1,k+1), int(n,size_t))) < 1.d-12)
      ok = ok .and. (stable_space_error(n, ldh, h, 2, y0(1:n,k:k+1)) < 1.d-7)
    enddo
    call check_pairs('orthonormal stable pairs, '//trim(label), ok, n_failed)

    ! first column: real eigenvector if |WI| < 1.d-7. Second one: only if degenerate
    ok = (is_real0(1) .eqv. (i_case >= 3)) .and. (is_real0(2) .eqv. (i_case == 3))
    do k = 3, n
      ok = ok .and. (.not. is_real0(k))
    enddo
    call check_pairs('real or not, '//trim(label), ok, n_failed)

    ok = .True.
    do i_filter = 0, 1
      do n_diag = 1, n
        do n_st = 1, n_diag
          y = y0 ; lambda = lambda0 ; kind_y = kind0 ; is_real = is_real0
          s20 = expected_s2
          s2  = s20
          call ritz_order(n, ldh, n_st, n_diag, (i_filter==1), y, lambda, s2, kind_y, is_real, n_keep, n_ok)
          ok = ok .and. (n_keep == n_diag + mod(n_diag,2)) .and. (kind_y(n_keep) == 2)
          ok = ok .and. (n_ok == count(is_real0(1:n_st)))
          do k = 1, n, 2
            ok = ok .and. (kind_y(k) == 1) .and. (kind_y(k+1) == 2)
          enddo
        enddo
      enddo
    enddo
    call check_pairs('no cut at N_st_diag, '//trim(label), ok, n_failed)

  enddo

  ! With the filter: a real vector of the right spin goes before two pairs, and
  ! a pair of the right spin which is degenerate goes with the accepted ones.
  h = 0.d0
  do i = 1, n
    h(i,i) = dble(i)
  enddo
  h(2,2) = 1.d0 ; h(1,2) = 0.2d0  ; h(2,1) = -0.2d0
  h(5,5) = 4.d0 ; h(4,5) = 5.d-8  ; h(5,4) = -5.d-8
  h(8,8) = 7.d0 ; h(7,8) = 0.2d0  ; h(8,7) = -0.2d0
  call ritz_right_vectors(n, ldh, h, y, lambda, kind_y, is_real)
  s2    = expected_s2
  s2(3) = expected_s2 + 2.d0
  call ritz_order(n, ldh, 3, 6, .True., y, lambda, s2, kind_y, is_real, n_keep, n_ok)
  ! accepted: 4 4 6 9 10, then: 1 1 3 7 7
  ok = (n_ok == 3) .and. (n_keep == 7)
  ok = ok .and. (maxval(dabs(lambda - (/4.d0,4.d0,6.d0,9.d0,10.d0,1.d0,1.d0,3.d0,7.d0,7.d0/))) < 1.d-10)
  ok = ok .and. all(kind_y == (/1,2,0,0,0,1,2,0,1,2/))
  call check_pairs('order with the S^2 filter', ok, n_failed)

end

! ---

subroutine test_davidson_pairs(n_failed)

  BEGIN_DOC
  ! Davidson diagonalization, with only complex pairs (no real vector can be
  ! put at the N_st_diag limit), and with a small imaginary part.
  END_DOC

  use sizet
  implicit none
  integer, intent(inout)        :: n_failed
  integer                       :: i, j, k, n, i_case, i_call, n_st, n_diag, n_guess
  logical                       :: converged, ok
  double precision              :: im, coupling, err_e, err_r, tol_e
  double precision, allocatable :: u(:,:), h_diag(:), e(:), s2(:), q(:,:), tmp(:,:)
  double precision, external    :: stable_space_error
  external                      :: h_model_pairs_u_0
  character*(60)                :: label

  ! nothing depends on these arrays: they are assigned without TOUCH
  PROVIDE h_model_pairs s2_model_pairs

  n = n_model_pairs
  allocate(q(n,n), tmp(n,n), h_diag(n))

  s2_eig = .True.
  TOUCH s2_eig

  do i_case = 1, 5

    ! 1, 2: pairs only, without and with the filter
    ! 3   : the lowest eigenvalue is real and degenerate, with noise in WI
    ! 4   : the lowest pair is almost defective
    ! 5   : no filter, same as 1 with non-normal pairs
    only_expected_s2 = (i_case >= 2) .and. (i_case <= 4)
    TOUCH only_expected_s2

    h_model_pairs = 0.d0
    do i = 1, n, 2
      im       = 0.3d0
      coupling = 0.3d0
      if (i_case == 5) coupling = 0.6d0
      if ((i == 1) .and. (i_case == 3)) then
        im       = 5.d-8
        coupling = 5.d-8
      else if ((i == 1) .and. (i_case == 4)) then
        im       = 1.d-9
        coupling = 0.1d0
      endif
      h_model_pairs(i  ,i  ) = -5.d0 + 0.5d0*i
      h_model_pairs(i+1,i+1) = -5.d0 + 0.5d0*i
      h_model_pairs(i  ,i+1) = coupling
      h_model_pairs(i+1,i  ) = -im*im/coupling
    enddo

    ! Orthogonal transformation close to the identity: h -> q^T h q
    do j = 1, n
      do i = 1, n
        q(i,j) = 0.02d0 * dsin(dble(3*i + 7*j + i*j))
      enddo
      q(j,j) = q(j,j) + 1.d0
    enddo
    call ortho_qr(q, int(n,size_t), int(n,size_t), int(n,size_t))
    call dgemm('N', 'N', n, n, n, 1.d0, h_model_pairs, n, q, n, 0.d0, tmp, n)
    call dgemm('T', 'N', n, n, n, 1.d0, q, n, tmp, n, 0.d0, h_model_pairs, n)
    s2_model_pairs = expected_s2
    do i = 1, n
      h_diag(i) = h_model_pairs(i,i)
    enddo

    do n_diag = 1, 5
      do n_st = 1, min(n_diag,3)

        ! the second vector of an almost defective pair is not an eigenvector
        if ((i_case == 4) .and. (n_st > 1)) cycle
        ! the third state is complex
        if ((i_case == 3) .and. (n_st > 2)) cycle

        allocate(u(n,n_diag+1), e(n_st), s2(n_st))
        u = 0.d0
        do i = 1, n_diag
          u(i,i) = 1.d0
        enddo
        n_guess   = n_st
        converged = .False.
        do i_call = 1, 6
          call davidson_hs2_nonsym_b1space(u, n_guess, h_diag, s2, e, int(n,size_t), n_st, n_diag, 1, converged, h_model_pairs_u_0)
          if (converged) exit
        enddo

        write(label, '(A,I2,A,I2,A,I2)') 'Davidson, case', i_case, ', N_st =', n_st, ', N_st_diag =', n_diag
        if (i_case == 2) then
          ! No real state exists: it must not be accepted
          call check_pairs(trim(label)//', rejected', .not. converged, n_failed)
        else
          err_e = 0.d0
          do k = 1, n_st
            err_e = max(err_e, dabs(e(k) - (-5.d0 + 0.5d0*(2*((k-1)/2) + 1))))
          enddo
          err_r = stable_space_error(n, n, h_model_pairs, n_guess, u)
          print *, 'errors on the energies and on the vectors:', err_e, err_r
          ! For an almost defective pair, the error on the energy is the square root of
          ! coupling * residual, and the residual is about sqrt(threshold_nonsym_davidson)
          tol_e = 1.d-6
          if (i_case == 4) tol_e = 1.d-3
          ok = converged .and. (err_e < tol_e) .and. (err_r < 1.d-4)
          call check_pairs(trim(label), ok, n_failed)
        endif
        deallocate(u, e, s2)

      enddo
    enddo
  enddo

  deallocate(q, tmp, h_diag)

end

! ---
