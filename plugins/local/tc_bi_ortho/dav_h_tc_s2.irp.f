
! ---

subroutine davidson_hs2_nonsym_b1space(u_in, n_guess, H_jj, s2_out,energies, sze, N_st, N_st_diag_in, n_it_max_dav, converged, hcalc)

  use mmap_module
  use sizet

  BEGIN_DOC
  ! Generic modified-Davidson diagonalization 
  !
  ! H_jj : specific diagonal H matrix elements to diagonalize de Davidson
  !
  ! u_in : guess coefficients on the various states. Overwritten on exit by right eigenvectors
  !
  ! n_guess : number of guess vectors in u_in, at least N_st. The next ones are random.
  ! On exit, it is N_st, or N_st+1 if the state N_st is the first column of a
  ! complex pair: with this value, the next call restarts from the whole pair.
  !
  ! sze : Number of determinants
  !
  ! N_st : Number of eigenstates
  !
  ! N_st_diag_in : Number of states in which H is diagonalized. Assumed >= N_st.
  ! One more vector is kept when a complex pair starts at N_st_diag_in, so that
  ! a pair is never cut. This is why u_in has N_st_diag_in+1 columns.
  !
  ! Initial guess vectors are not necessarily orthonormal
  !
  ! hcalc subroutine to compute W = H U (see routine hcalc_template for template of input/output)
  ! 
  ! !!! WARNING !!! IT SEEMS THAT IF THE NUMBER OF MACRO ITERATIONS EXCEEDS n_it_max_dav, 
  ! 
  !                 THE RECONTRACTION IS WRONG. YOU SHOULD CONSIDER CALLING MULTIPLE TIME THE ROUTINE
  !
  !                 SEE FOR INSTANCE IN tc_bi_ortho/tc_h_eigvectors.irp.f
  END_DOC

  implicit none

  integer(size_t),   intent(in)   :: sze
  integer,           intent(in)   :: N_st, N_st_diag_in, n_it_max_dav
  double precision,  intent(in)   :: H_jj(sze)
  integer,          intent(inout) :: n_guess
  logical,          intent(inout) :: converged
  double precision, intent(inout) :: u_in(sze,N_st_diag_in+1)
  double precision, intent(out)   :: energies(N_st)
  double precision,  intent(inout) :: s2_out(N_st)
  external                           hcalc

  character*(16384)               :: write_buffer
  integer                         :: iter, N_st_diag
  integer(size_t)                   :: i, j, k
  integer                         :: l, m
  integer                         :: sze4
  integer                         :: iter2, itertot
  logical                         :: disk_based
  integer                         :: shift, shift2, itermax
  integer                         :: nproc_target
  double precision                :: to_print(3,N_st)
  double precision                :: r1, r2, alpha
  double precision                :: cpu, wall
  double precision                :: cmax
  double precision, allocatable   :: U(:,:)
  double precision, allocatable   :: y(:,:), h(:,:), lambda(:), h_p(:,:), s2(:)
  real, allocatable               :: y_s(:,:)
  double precision, allocatable   :: s_(:,:),  s_tmp(:,:)
  double precision, allocatable   :: residual_norm(:)

  double precision                :: lambda_tmp
  integer,          allocatable   :: i_omax(:)
  integer                         :: n_ok, n_keep, n_max, n_check
  integer,          allocatable   :: kind_y(:)
  logical                         :: filter_s2
  logical,          allocatable   :: is_real(:)
  double precision                :: b_pair(0:1,0:1)
  double precision, allocatable   :: U_tmp(:), overlap(:), S_d(:,:)

  double precision, allocatable :: W(:,:)
  real, pointer                 :: S(:,:)

  !double precision, pointer       :: W(:,:)
  double precision, external      :: u_dot_v, u_dot_u


  include 'constants.include.F'

  N_st_diag = N_st_diag_in
  sze4 = int(sze, 4)
!  print*,'trial vector'
   do i = 1, sze
    if(isnan(u_in(i,1)))then
     print*,'pb in input vector of davidson_general_ext_rout_nonsym_b1space'
     print*,i,u_in(i,1)
     stop
    else if (dabs(u_in(i,1)).lt.1.d-16)then
     u_in(i,1) = 0.d0
    endif
   enddo

  !DIR$ ATTRIBUTES ALIGN : $IRP_ALIGN :: U, W, S, y, y_s, S_d, h, lambda

  ! two blocks of N_st_diag+1 vectors must fit in the space
  if(max(N_st_diag*3, 2*(N_st_diag+1)) > sze) then
    print *,  'error in Davidson :'
    print *,  'Increase n_det_max_full to ', max(N_st_diag*3, 2*(N_st_diag+1))
    stop -1
  endif

  itermax = max(2, min(davidson_sze_max, sze/(N_st_diag+1))) + 1

  provide threshold_nonsym_davidson 
  call write_time(6)
  write(6,'(A)') ''
  write(6,'(A)') 'Davidson Diagonalization'
  write(6,'(A)') '------------------------'
  write(6,'(A)') ''


  ! Find max number of cores to fit in memory
  ! -----------------------------------------

  nproc_target = nproc
  double precision :: rss
  integer(size_t) :: maxab
  maxab = sze 

  m=1
  disk_based = .False.
  call resident_memory(rss)
  do
    r1 = 8.d0 *                                   &! bytes
         ( dble(sze)*((N_st_diag+1)*itermax)      &! U
         + 1.5d0*dble(sze*m)*((N_st_diag+1)*itermax)&! W, S
         + 4.5d0*((N_st_diag+1)*itermax)**2       &! h,y,y_s,s_, s_tmp
         + 2.d0*((N_st_diag+1)*itermax)           &! s2,lambda
         + 1.d0*(N_st_diag)                       &! residual_norm
                                                   ! In H_S2_u_0_nstates_zmq
         + 3.d0*((N_st_diag+1)*N_det)             &! u_t, v_t, s_t in H_S2_u_0_nstates
         + 0.5d0*maxab                            &! idx0 in H_S2_u_0_nstates_openmp_work_*
         + nproc_target *                         &! In OMP section
           ( 1.d0*(N_int*maxab)                   &! buffer
           + 3.5d0*(maxab) )                      &! singles_a, singles_b, doubles, idx
         ) / 1024.d0**3

    if(nproc_target == 0) then
      call check_mem(r1, irp_here)
      nproc_target = 1
      exit
    endif

    if(r1+rss < qp_max_mem) then
      exit
    endif

    if(itermax > 4) then
      itermax = itermax - 1
!    else if (m==1.and.disk_based_davidson) then
!      m = 0
!      disk_based = .True.
!      itermax = 6
    else
      nproc_target = nproc_target - 1
    endif

  enddo

  nthreads_davidson = nproc_target
  TOUCH nthreads_davidson

  call write_int(6, N_st, 'Number of states')
  call write_int(6, N_st_diag, 'Number of states in diagonalization')
  call write_int(6, sze4, 'Number of basis functions')
  call write_int(6, nproc_target, 'Number of threads for diagonalization')
  call write_double(6, r1, 'Memory(Gb)')
  if(disk_based) then
    print *, 'Using swap space to reduce RAM'
  endif

  !---------------

  write(6,'(A)') ''
  write_buffer = '====='
  do i=1,N_st
    write_buffer = trim(write_buffer)//' ================ =========== ==========='
  enddo
  write(6,'(A)') write_buffer(1:6+41*N_st)
  write_buffer = 'Iter'
  do i=1,N_st
    write_buffer = trim(write_buffer)//'       Energy          S^2       Residual '
  enddo
  write(6,'(A)') write_buffer(1:6+41*N_st)
  write_buffer = '====='
  do i=1,N_st
    write_buffer = trim(write_buffer)//' ================ =========== ==========='
  enddo
  write(6,'(A)') write_buffer(1:6+41*N_st)


  ! ---


  ! Each block has N_st_diag vectors, or N_st_diag+1 to keep a complex pair whole
  n_max = (N_st_diag+1)*itermax

  allocate( W(sze,n_max), S(sze,n_max) )

  allocate(                                                          &
      ! Large
      U(sze,n_max),                                                  &
      S_d(sze,N_st_diag+1),                                          &

      ! Small
      h(n_max,n_max),                                                &
      h_p(n_max,n_max),                                              &
      y(n_max,n_max),                                                &
      s_(n_max,n_max),                                               &
      s_tmp(n_max,n_max),                                            &
      lambda(n_max),                                                 &
      residual_norm(N_st_diag+1),                                    &
      i_omax(N_st),                                                  &
      kind_y(n_max),                                                 &
      is_real(n_max),                                                &
      s2(n_max),                                                     &
      y_s(n_max,n_max)                                               &
  )

  U = 0.d0
  h = 0.d0
  y = 0.d0
  s_ = 0.d0
  s_tmp = 0.d0

  lambda = 0.d0
  residual_norm = 0.d0


  ASSERT (N_st > 0)
  ASSERT (N_st_diag >= N_st)
  ASSERT (sze > 0)

  ! Davidson iterations
  ! ===================

  converged = .False.

  ! Initialize from n_guess to N_st_diag with gaussian random numbers
  ! to be sure to have overlap with any eigenvectors
  do k = n_guess+1, N_st_diag
    u_in(k,k) = 10.d0
    do i = 1, sze
      call random_number(r1)
      call random_number(r2)
      r1 = dsqrt(-2.d0*dlog(r1))
      r2 = dtwo_pi*r2
      u_in(i,k) = r1*dcos(r2)
    enddo
  enddo
  n_keep = max(N_st_diag, n_guess)
  ! Normalize all states 
  do k = 1, n_keep
    call normalize(u_in(1,k), sze)
  enddo

  ! Copy from the guess input "u_in" to the working vectors "U"
  do k = 1, n_keep
    do i = 1, sze
      U(i,k) = u_in(i,k)
    enddo
  enddo

  ! ---

  itertot = 0

!  do while (.not.converged.or.itertot.le.n_it_max_dav)
  integer :: iiii
  do iiii = 1, n_it_max_dav

    itertot = itertot + 1
    if(itertot == 8) then
      exit
    endif

    shift2 = 0
    do iter = 1, itermax-1

      ! The new vectors are those kept in the previous iteration
      shift  = shift2
      shift2 = shift + n_keep

      if( (iter > 1) .or. (itertot == 1) ) then

        ! Gram-Schmidt to orthogonalize all new guess with the previous vectors 
        call ortho_qr(U, sze, sze, int(shift2, size_t))
        call ortho_qr(U, sze, sze, int(shift2, size_t))

        ! W = H U
!        call hcalc(W(1,shift+1), U(1,shift+1), N_st_diag, sze)
        call hcalc(W(1,shift+1),S_d,U(1,shift+1),n_keep,sze)
        S(1:sze,shift+1:shift+n_keep) = real(S_d(1:sze,1:n_keep))
      else

        ! Already computed in update below
        continue
      endif
      ! Compute s_kl = <u_k | S_l> = <u_k| S2 |u_l>
      ! -------------------------------------------

       !$OMP PARALLEL DO DEFAULT(SHARED) PRIVATE(i,j,k) COLLAPSE(2)
       do j=1,shift2
         do i=1,shift2
           s_(i,j) = 0.d0
           do k=1,sze
             s_(i,j) = s_(i,j) + U(k,i) * dble(S(k,j))
           enddo
          enddo
        enddo
        !$OMP END PARALLEL DO


      ! Compute h_kl = <u_k | W_l> = <u_k| H |u_l>
      ! -------------------------------------------
      call dgemm( 'T', 'N', shift2, shift2, sze4, 1.d0 &
                , U, size(U, 1), W, size(W, 1)        &
                , 0.d0, h, size(h, 1) )
      ! Penalty method
      ! --------------

!      if (s2_eig) then
!        h_p = s_
!        do k=1,shift2
!          h_p(k,k) = h_p(k,k) - expected_s2
!        enddo
!        if (only_expected_s2) then
!          alpha = 0.1d0
!          h_p = h + alpha*h_p
!        else
!          alpha = 0.0001d0
!          h_p = h + alpha*h_p
!        endif
!      else
        h_p = h
        alpha = 0.d0
!      endif


      ! Diagonalize h y = lambda y
      ! ---------------------------
      call ritz_right_vectors(shift2, size(h,1), h_p, y, lambda, kind_y, is_real)

      ! Compute S2 for each eigenvector                                                                                                                 
      ! -------------------------------

      call dgemm('N','N',shift2,shift2,shift2,                       &
          1.d0, s_, size(s_,1), y, size(y,1),                        &
          0.d0, s_tmp, size(s_tmp,1))

      call dgemm('T','N',shift2,shift2,shift2,                       &
          1.d0, y, size(y,1), s_tmp, size(s_tmp,1),                  &
          0.d0, s_, size(s_,1))

      do k=1,shift2
        s2(k) = s_(k,k)
      enddo

      ! Put first the real vectors with the expected value of S^2, and choose the
      ! number of vectors to keep (n_keep) without cutting a complex pair
      ! ------------------------------------------------------------------------

      filter_s2 = s2_eig .and. only_expected_s2
      call ritz_order(shift2, size(h,1), N_st, N_st_diag, filter_s2, y, lambda, s2, kind_y, is_real, n_keep, n_ok)

      ! Express eigenvectors of h in the determinant basis:
      ! ---------------------------------------------------

      ! y(:,k) = rk
      ! U(:,k) = Bk 
      ! U(:,shift2+k) = Rk = Bk x rk
      call dgemm( 'N', 'N', sze4, n_keep, shift2, 1.d0 &
                , U, size(U, 1), y, size(y, 1)           & 
                , 0.d0, U(1,shift2+1), size(U, 1) )

      do k = 1, n_keep
        call normalize(U(1,shift2+k), sze)
      enddo

      ! ---
      ! select the max overlap

      !
      ! start test ------------------------------------------------------------------------
      !
      !double precision, allocatable :: Utest(:,:), Otest(:)
      !allocate( Utest(sze,shift2), Otest(shift2) )

      !call dgemm( 'N', 'N', sze, shift2, shift2, 1.d0 &
      !          , U, size(U, 1), y, size(y, 1), 0.d0, Utest(1,1), size(Utest, 1) )
      !do k = 1, shift2
      !  call normalize(Utest(1,k), sze)
      !enddo
      !do j = 1, sze
      !  write(455, '(100(1X, F16.10))') (Utest(j,k), k=1,shift2)
      !enddo

      !do k = 1, shift2 
      !  Otest(k) = 0.d0
      !  do i = 1, sze
      !    Otest(k) += Utest(i,k) * u_in(i,1)
      !  enddo
      !  Otest(k) = dabs(Otest(k))
      !  print *, ' Otest =', k, Otest(k), lambda(k)
      !enddo
     
      !deallocate(Utest, Otest)
      !
      ! end test ------------------------------------------------------------------------
      !

      ! TODO 
      ! state_following is more efficient
      do l = 1, N_st

        allocate( overlap(n_keep) )

        do k = 1, n_keep
          overlap(k) = 0.d0
          do i = 1, sze
            overlap(k) = overlap(k) + U(i,shift2+k) * u_in(i,l)
          enddo
          overlap(k) = dabs(overlap(k))
          !print *, ' overlap =', k, overlap(k)
        enddo

        lambda_tmp = 0.d0 
        do k = 1, n_keep
          if(overlap(k) .gt. lambda_tmp) then 
            i_omax(l)  = k
            lambda_tmp = overlap(k)
          endif
        enddo

        deallocate(overlap)

        if(lambda_tmp .lt. 0.7d0) then
          print *, ' very small overlap ...', l, i_omax(l)
          print *, ' max overlap = ', lambda_tmp
          !stop
        endif

        if(i_omax(l) .ne. l) then
          print *, ' !!! WARNONG !!!'
          print *, ' index of state', l, i_omax(l)
        endif
      enddo

      ! y(:,k) = rk
      ! W(:,k) = H x Bk 
      ! W(:,shift2+k) = H x Bk x rk
      !               = Wk
      call dgemm( 'N', 'N', sze4, n_keep, shift2, 1.d0 &
                , W, size(W, 1), y, size(y, 1)           &
                , 0.d0, W(1,shift2+1), size(W, 1) )

      ! ---

      ! The two columns C of a complex pair are not eigenvectors, but H C = C B with
      ! B = C^T H C (2 x 2). W is changed such that the residual below is C B - H C,
      ! which vanishes when the pair is converged.
      do k = 1, n_keep-1
        if (kind_y(k) /= 1) cycle
        do m = 0, 1
          do l = 0, 1
            b_pair(l,m) = 0.d0
            do j = 1, shift2
              do i = 1, shift2
                b_pair(l,m) += y(i,k+l) * h(i,j) * y(j,k+m)
              enddo
            enddo
          enddo
          b_pair(m,m) = b_pair(m,m) - lambda(k+m)
        enddo
        do i = 1, sze
          W(i,shift2+k)   = W(i,shift2+k)   - b_pair(0,0) * U(i,shift2+k) - b_pair(1,0) * U(i,shift2+k+1)
          W(i,shift2+k+1) = W(i,shift2+k+1) - b_pair(0,1) * U(i,shift2+k) - b_pair(1,1) * U(i,shift2+k+1)
        enddo
      enddo

      ! Compute residual vector and davidson step
      ! -----------------------------------------

      !$OMP PARALLEL DO DEFAULT(SHARED) PRIVATE(i,k,l)
      do k = 1, n_keep
        do i = 1, sze
          U(i,shift2+k) = (lambda(k) * U(i,shift2+k) - W(i,shift2+k)) / max(H_jj(i)-lambda(k), 1.d-2)
        enddo
        residual_norm(k) = u_dot_u(U(1,shift2+k), sze)
        if(k <= N_st) then
          l = k
          to_print(1,k)    = lambda(l) 
          to_print(2,k)    = s2(l)
          to_print(3,k)    = residual_norm(l)
        endif
      enddo
      !$OMP END PARALLEL DO
      !residual_norm(1) = u_dot_u(U(1,shift2+1), sze)
      !to_print(1,1) = lambda(1) 
      !to_print(2,1) = residual_norm(1)


      if( (itertot > 1) .and. (iter == 1) ) then
        !don't print 
        continue
      else
        write(*, '(1X, I3, 1X, 100(1X, F16.10, 1X, F16.10, 1X, F16.10))') iter-1, to_print(1:3,1:N_st)
      endif

      ! Check convergence
      if(iter > 1) then
        ! both columns of a complex pair have to be converged
        n_check = N_st
        if (kind_y(N_st) == 1) n_check = N_st+1
        converged = dabs(maxval(residual_norm(1:n_check))) < threshold_nonsym_davidson
        ! with the filter, a state which is not real or has another spin is not accepted
        if (filter_s2) converged = converged .and. (n_ok >= N_st)
      endif   
      
      do k = 1, N_st
        if(residual_norm(k) > 1.e8) then
          print *, 'Davidson failed'
          stop -1
        endif
      enddo
      if(converged) then
        exit
      endif

      logical, external :: qp_stop
      if(qp_stop()) then
        converged = .True.
        exit
      endif

    enddo ! loop over iter


    ! Re-contract U and update W
    ! --------------------------------

    call dgemm( 'N', 'N', sze4, n_keep, shift2, 1.d0  &
              , W, size(W, 1), y, size(y, 1)            &
              , 0.d0, S_d, size(S_d, 1) )
    do k = 1, n_keep
      do i = 1, sze
        W(i,k) = S_d(i,k)
      enddo
    enddo

    call dgemm( 'N', 'N', sze4, n_keep, shift2, 1.d0 &
              , U, size(U, 1), y, size(y, 1)           &
              , 0.d0, S_d, size(S_d, 1) )
    do k = 1, n_keep
      do i = 1, sze
        U(i,k)    = S_d(i,k)
        u_in(i,k) = S_d(i,k)
      enddo
    enddo

    call ortho_qr(U, sze, sze, int(n_keep, size_t))
    call ortho_qr(U, sze, sze, int(n_keep, size_t))
    do j = 1, n_keep
      k = 1
      do while( (k < sze) .and. (U(k,j) == 0.d0) )
        k = k+1
      enddo
      if(U(k,j) * u_in(k,j) < 0.d0) then
        do i = 1, sze
          W(i,j) = -W(i,j)
        enddo
      endif
    enddo
   if(converged)exit
  enddo ! loop over while

  ! ---

  if (n_ok < N_st) then
    print *, ''
    print *, '!!!!!!!!   WARNING  !!!!!!!!!'
    if (filter_s2) then
      print *, '  The Davidson diagonalization found', n_ok, 'real state(s) with S^2 close to', expected_s2
      print *, '  and', N_st, 'are requested: the last state(s) have another spin or are not real.'
    else
      print *, '  The Davidson diagonalization found', n_ok, 'real state(s) among the', N_st, 'lowest ones:'
      print *, '  the others belong to complex or defective pairs. The energy is the real part of the eigenvalue.'
    endif
    print *, '  You should consider a larger n_states_diag or a larger CI space.'
    print *, ''
  endif

  do k = 1, N_st
    energies(k) = lambda(k)
    s2_out(k) = s2(k)
  enddo

  n_guess = N_st
  if (kind_y(N_st) == 1) n_guess = N_st+1

  write_buffer = '====='
  do i = 1, N_st
    write_buffer = trim(write_buffer)//' ================  ==========='
  enddo
  write(6,'(A)') trim(write_buffer)
  write(6,'(A)') ''
  call write_time(6)

  deallocate(W, S)
  deallocate(U, S_d, h, y, lambda, residual_norm, i_omax, kind_y, is_real)

  FREE nthreads_davidson

end subroutine davidson_general_ext_rout_nonsym_b1space

! ---

subroutine ritz_right_vectors(n, ldh, h, y, lambda, kind_y, is_real)

  BEGIN_DOC
  ! Right eigenvectors y of the real nonsymmetric matrix h, as n real unit
  ! columns, in increasing order of the real part of the eigenvalue, which is
  ! returned in lambda.
  !
  ! kind_y(k) = 0 : eigenvector of a real eigenvalue (WI = 0).
  !
  ! kind_y(k) = 1, 2 : first and second columns of a pair (any WI /= 0). They are
  ! adjacent, and are an orthonormal basis of the space stable by h which is
  ! spanned by the real and imaginary parts of the eigenvector. The columns
  ! are in general not eigenvectors, so their residual is that of the pair.
  !
  ! is_real(k) : the column can be used as a real eigenvector. It is always true
  ! if WI = 0. In a pair, it needs |WI| < 1.d-7 (as in diag_nonsym_right) and
  ! |h y - lambda y|^2 < threshold_nonsym_davidson. For a degenerate real
  ! eigenvalue, where WI is only noise, it is true for the two columns. If the pair
  ! is close to a defective one (only one eigenvector), it is false for the second.
  END_DOC

  use sizet
  implicit none
  integer, intent(in)           :: n, ldh
  double precision, intent(in)  :: h(ldh,n)
  double precision, intent(out) :: y(ldh,n), lambda(n)
  integer, intent(out)          :: kind_y(n)
  logical, intent(out)          :: is_real(n)

  integer                       :: i, j, k, l, m, n_block, i_row
  integer, allocatable          :: first(:), iorder(:)
  double precision              :: c, r
  double precision, allocatable :: A(:,:), WR(:), WI(:), VL(:,:), VR(:,:), key(:)
  double precision, external    :: u_dot_v, u_dot_u

  allocate(A(n,n), WR(n), WI(n), VL(n,n), VR(n,n), key(n), first(n), iorder(n))
  do j = 1, n
    do i = 1, n
      A(i,j) = h(i,j)
    enddo
  enddo
  call lapack_diag_non_sym_new(n, A, WR, WI, VL, VR)

  ! One block is one real eigenvalue or one pair, which LAPACK stores as (Re, Im)
  n_block = 0
  i = 1
  do while (i <= n)
    n_block = n_block + 1
    first(n_block)  = i
    key(n_block)    = WR(i)
    iorder(n_block) = n_block
    if (WI(i) == 0.d0) then
      i = i + 1
    else
      i = i + 2
    endif
  enddo
  call dsort(key, iorder, n_block)

  k = 0
  do m = 1, n_block
    i = first(iorder(m))

    k = k + 1
    lambda(k)  = WR(i)
    kind_y(k)  = 0
    is_real(k) = .True.
    call normalize(VR(1,i), int(n,size_t))
    do j = 1, n
      y(j,k) = VR(j,i)
    enddo
    if (WI(i) == 0.d0) cycle

    kind_y(k)   = 1
    kind_y(k+1) = 2
    lambda(k+1) = WR(i)

    ! Second column: imaginary part, orthogonalized to the first column
    c = u_dot_v(VR(1,i), VR(1,i+1), int(n,size_t))
    do j = 1, n
      y(j,k+1) = VR(j,i+1) - c * VR(j,i)
    enddo
    if (u_dot_u(y(1,k+1), int(n,size_t)) > 1.d-14) then
      call normalize(y(1,k+1), int(n,size_t))
      ! remove what the normalization has amplified
      c = u_dot_v(y(1,k), y(1,k+1), int(n,size_t))
      do j = 1, n
        y(j,k+1) = y(j,k+1) - c * y(j,k)
      enddo
      call normalize(y(1,k+1), int(n,size_t))
    else
      ! The real and imaginary parts are parallel
      call ritz_second_vector(n, ldh, h, WR(i), y(1,k), y(1,k+1))
    endif

    do l = k, k+1
      ! r = |h y - lambda y|^2
      r = 0.d0
      do i_row = 1, n
        c = -lambda(l) * y(i_row,l)
        do j = 1, n
          c = c + h(i_row,j) * y(j,l)
        enddo
        r = r + c*c
      enddo
      is_real(l) = (dabs(WI(i)) < 1.d-7) .and. (r < threshold_nonsym_davidson)
    enddo

    if (dabs(WI(i)) >= 1.d-7) then
      print *, ' Found a complex pair of eigenvalues: Re, |Im| =', WR(i), dabs(WI(i))
    endif
    k = k + 1
  enddo

  deallocate(A, WR, WI, VL, VR, key, first, iorder)

end

! ---

subroutine ritz_second_vector(n, ldh, h, e, y1, y2)

  BEGIN_DOC
  ! y1 is a unit eigenvector of h, and e is a double eigenvalue. Returns the unit
  ! vector y2, orthogonal to y1, such that the space (y1,y2) is stable by h:
  ! P (h - e) P y2 = 0, with P = 1 - y1 y1^T.
  !
  ! It is the right singular vector of the smallest singular value of
  ! P (h - e) P + c y1 y1^T, where c is large to exclude y1.
  END_DOC

  use sizet
  implicit none
  integer, intent(in)           :: n, ldh
  double precision, intent(in)  :: h(ldh,n), e, y1(n)
  double precision, intent(out) :: y2(n)

  integer                       :: i, j
  double precision              :: c, a11
  double precision, allocatable :: A(:,:), U(:,:), D(:), Vt(:,:), a_l(:), a_r(:)
  double precision, external    :: u_dot_v

  allocate(A(n,n), U(n,n), D(n), Vt(n,n), a_l(n), a_r(n))

  c = 1.d0
  do j = 1, n
    do i = 1, n
      A(i,j) = h(i,j)
      if (i == j) A(i,j) = A(i,j) - e
      c = c + dabs(A(i,j))
    enddo
  enddo

  ! a_l = y1^T A, a_r = A y1, a11 = y1^T A y1
  a_r = 0.d0
  do j = 1, n
    a_l(j) = u_dot_v(y1, A(1,j), int(n,size_t))
    do i = 1, n
      a_r(i) = a_r(i) + A(i,j) * y1(j)
    enddo
  enddo
  a11 = u_dot_v(y1, a_r, int(n,size_t))
  do j = 1, n
    do i = 1, n
      A(i,j) = A(i,j) - y1(i)*a_l(j) - a_r(i)*y1(j) + (a11 + c)*y1(i)*y1(j)
    enddo
  enddo

  call svd(A, int(n,size_t), U, int(n,size_t), D, Vt, int(n,size_t), &
           int(n,size_t), int(n,size_t))

  do i = 1, n
    y2(i) = Vt(n,i)
  enddo
  c = u_dot_v(y1, y2, int(n,size_t))
  do i = 1, n
    y2(i) = y2(i) - c * y1(i)
  enddo
  call normalize(y2, int(n,size_t))

  deallocate(A, U, D, Vt, a_l, a_r)

end

! ---

subroutine ritz_order(n, ldh, n_st, n_diag, filter_s2, y, lambda, s2, kind_y, is_real, n_keep, n_ok)

  BEGIN_DOC
  ! Reorders the output of ritz_right_vectors (y, lambda, s2, kind_y, is_real). The
  ! order is kept inside each group, and a pair is always moved as one block.
  !
  ! If filter_s2 is true, the accepted vectors are put first: the real ones with
  ! |s2 - expected_s2| < 0.6 (the criterion of davidson_diag_hjj_sjj). A pair
  ! is put there if its first column is accepted.
  !
  ! n_ok is the number of accepted vectors among the n_st first ones. Without the
  ! filter, all the real vectors are accepted.
  !
  ! n_keep is the number of vectors to keep: n_diag, or n_diag+1 if a pair starts
  ! at n_diag. A pair is therefore never cut.
  !
  ! s2 is the one-sided value r^T S^2 r / r^T r: the left and right
  ! eigenvectors are computed by separate calls, so that l^T S^2 r / l^T r is
  ! not available here. It is only used to recognize the spin.
  END_DOC

  implicit none
  integer, intent(in)             :: n, ldh, n_st, n_diag
  logical, intent(in)             :: filter_s2
  double precision, intent(inout) :: y(ldh,n), lambda(n), s2(n)
  integer, intent(inout)          :: kind_y(n)
  logical, intent(inout)          :: is_real(n)
  integer, intent(out)            :: n_keep, n_ok

  integer                         :: i, k, m, i_group
  integer, allocatable            :: order(:), kind0(:)
  logical, allocatable            :: ok(:), front(:), is_real0(:)
  double precision, allocatable   :: y0(:,:), lambda0(:), s20(:)

  allocate(order(n), ok(n), front(n), kind0(n), is_real0(n))
  allocate(y0(n,n), lambda0(n), s20(n))

  do k = 1, n
    ok(k) = is_real(k)
    if (filter_s2) ok(k) = ok(k) .and. (dabs(s2(k) - expected_s2) < 0.6d0)
    front(k) = ok(k) .or. (.not. filter_s2)
    ! the second column of a pair follows the first one
    if (kind_y(k) == 2) front(k) = front(k-1)
  enddo

  m = 0
  do i_group = 1, 2
    do k = 1, n
      if (front(k) .eqv. (i_group == 1)) then
        m = m + 1
        order(m) = k
      endif
    enddo
  enddo

  do k = 1, n
    lambda0(k)  = lambda(k)
    s20(k)      = s2(k)
    kind0(k)    = kind_y(k)
    is_real0(k) = is_real(k)
    do i = 1, n
      y0(i,k) = y(i,k)
    enddo
  enddo
  do k = 1, n
    lambda(k)  = lambda0(order(k))
    s2(k)      = s20(order(k))
    kind_y(k)  = kind0(order(k))
    is_real(k) = is_real0(order(k))
    do i = 1, n
      y(i,k) = y0(i,order(k))
    enddo
  enddo

  n_ok = 0
  do k = 1, n_st
    if (ok(order(k))) n_ok = n_ok + 1
  enddo

  n_keep = n_diag
  if (kind_y(n_diag) == 1) n_keep = n_diag + 1

  deallocate(order, ok, front, kind0, is_real0, y0, lambda0, s20)

end

! ---
