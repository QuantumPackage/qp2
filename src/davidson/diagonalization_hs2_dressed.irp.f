use sizet

BEGIN_PROVIDER [ character*(64), diag_algorithm ]
  implicit none
  BEGIN_DOC
  ! Diagonalization algorithm (Davidson or Lapack)
  END_DOC
  if (N_det > N_det_max_full) then
    diag_algorithm = "Davidson"
  else
    diag_algorithm = "Lapack"
  endif

  if (N_det < N_states) then
    diag_algorithm = "Lapack"
  endif
END_PROVIDER



BEGIN_PROVIDER [ integer(size_t), dressed_column_idx, (N_states) ]
 implicit none
 BEGIN_DOC
 ! Index of the dressed columns
 END_DOC
 integer :: i
 double precision :: tmp
 integer, external :: idamax
 do i=1,N_states
   dressed_column_idx(i) = idamax(N_det, psi_coef(1,i), 1)
 enddo
END_PROVIDER

subroutine davidson_diag_hs2(dets_in,u_in,s2_out,dim_in,energies,sze,N_st,N_st_diag,Nint,dressing_state,converged)
 use sizet
  use bitmasks
  implicit none
  BEGIN_DOC
  ! Davidson diagonalization.
  !
  ! dets_in : bitmasks corresponding to determinants
  !
  ! u_in : guess coefficients on the various states. Overwritten
  !   on exit
  !
  ! dim_in : leftmost dimension of u_in
  !
  ! sze : Number of determinants
  !
  ! N_st : Number of eigenstates
  !
  ! Initial guess vectors are not necessarily orthonormal
  END_DOC
  integer, intent(in)            :: N_st, N_st_diag
  integer(size_t), intent(in)    :: dim_in, sze, Nint
  integer(bit_kind), intent(in)  :: dets_in(Nint,2,sze)
  double precision, intent(inout) :: u_in(dim_in,N_st_diag)
  double precision, intent(out)  :: energies(N_st_diag), s2_out(N_st_diag)
  integer, intent(in)            :: dressing_state
  logical, intent(out)           :: converged
  double precision, allocatable  :: H_jj(:)

  double precision, external     :: diag_H_mat_elem, diag_S_mat_elem
  integer                        :: k,l
  integer(size_t)                :: i
  ASSERT (N_st > 0)
  ASSERT (sze > 0)
  ASSERT (Nint > 0)
  ASSERT (Nint == N_int)
  PROVIDE all_mo_integrals
  allocate(H_jj(sze))

  H_jj(1) = diag_h_mat_elem(dets_in(1,1,1),Nint)
  !$OMP PARALLEL DEFAULT(NONE)                                       &
      !$OMP  SHARED(sze,H_jj, dets_in,Nint)                    &
      !$OMP  PRIVATE(i)
  !$OMP DO SCHEDULE(static)
  do i=2,sze
    H_jj(i)  = diag_H_mat_elem(dets_in(1,1,i),Nint)
  enddo
  !$OMP END DO
  !$OMP END PARALLEL

  if (dressing_state > 0) then
    do k=1,N_st

      do i=1,sze
        H_jj(i) += u_in(i,k) * dressing_column_h(i,k)
      enddo

      !l = dressed_column_idx(k)
      !H_jj(l) += u_in(l,k) * dressing_column_h(l,k)

    enddo
  endif

  call davidson_diag_hjj_sjj(dets_in,u_in,H_jj,S2_out,energies,dim_in,sze,N_st,N_st_diag,Nint,dressing_state,converged)
  deallocate(H_jj)
end


subroutine davidson_diag_hjj_sjj(dets_in,u_in,H_jj,s2_out,energies,dim_in,sze,N_st,N_st_diag_in,Nint,dressing_state,converged)
 use sizet
  use bitmasks
  use mmap_module
  use davidson_apply_stats_mod
  use h_store_mod
  use davidson_json, only: davidson_json_begin, davidson_json_step
  use c_functions, only: qp_epoch_c
  implicit none
  BEGIN_DOC
  ! Davidson diagonalization with specific diagonal elements of the H matrix
  !
  ! H_jj : specific diagonal H matrix elements to diagonalize de Davidson
  !
  ! S2_out : Output : s^2
  !
  ! dets_in : bitmasks corresponding to determinants
  !
  ! u_in : guess coefficients on the various states. Overwritten
  !   on exit
  !
  ! dim_in : leftmost dimension of u_in
  !
  ! sze : Number of determinants
  !
  ! N_st : Number of eigenstates
  !
  ! N_st_diag_in : Number of states in which H is diagonalized. Assumed > sze
  !
  ! Initial guess vectors are not necessarily orthonormal
  END_DOC
  integer, intent(in)            :: N_st, N_st_diag_in
  integer(size_t), intent(in)    :: dim_in, sze, Nint
  integer(bit_kind), intent(in)  :: dets_in(Nint,2,sze)
  double precision,  intent(in)  :: H_jj(sze)
  integer, intent(in)            :: dressing_state
  double precision,  intent(inout) :: s2_out(N_st_diag_in)
  double precision, intent(inout) :: u_in(dim_in,N_st_diag_in)
  double precision, intent(out)  :: energies(N_st_diag_in)

  integer                        :: iter, N_st_diag
  double precision :: st0, st1
  integer                        :: j,m
  integer(size_t)                :: i,k,l
  logical, intent(inout)         :: converged

  double precision, external     :: u_dot_v, u_dot_u

  integer                        :: k_pairs, kl

  integer                        :: iter2, itertot
  double precision, allocatable  :: y(:,:), h(:,:), lambda(:), s2(:)
  double precision, allocatable  :: s_tmp(:,:), prev_y(:,:), s_(:,:)
  real, allocatable              :: y_s(:,:)
  double precision               :: diag_h_mat_elem
  double precision, allocatable  :: residual_norm(:)
  character*(16384)              :: write_buffer
  double precision               :: to_print(3,N_st)
  double precision               :: cpu, wall
  integer                        :: shift, shift2, itermax, istate
  double precision               :: r1, r2, alpha
  logical                        :: state_ok(N_st_diag_in*davidson_sze_max)
  integer                        :: nproc_target
  integer                        :: order(N_st_diag_in)
  double precision               :: cmax
  double precision, allocatable  :: U(:,:), overlap(:,:), S_d(:,:)
  double precision, pointer      :: W(:,:)
  real, pointer                  :: S(:,:)
  logical                        :: disk_based
  double precision               :: energy_shift(N_st_diag_in*davidson_sze_max)
  logical                        :: use_sym
  integer                        :: lab(N_st_diag_in*davidson_sze_max)
  integer                        :: lab_prev(N_st)
  double precision               :: lab_pur(N_st_diag_in*davidson_sze_max)
  double precision               :: lab_mix(N_st_diag_in*davidson_sze_max)
  integer                        :: n_col
  logical, external              :: pg_labels_usable

  include 'constants.include.F'

  if (state_following.and. (.not. only_expected_s2)) then
     print*,''
     print*,'!!! State following only available with only_expected_s2 = .True. !!!'
     STOP -1
  endif

  if (sze /= N_det) then
    call qp_bug(irp_here, -1, 'N_det /= sze')
  endif

  N_st_diag = N_st_diag_in
  if (N_st_diag*3 > sze) then
    print *,  'error in Davidson :'
    print *,  'Increase n_det_max_full to ', N_st_diag*3
    stop -1
  endif

  itermax = int(max(2,min(davidson_sze_max, sze/N_st_diag))+1, 4)
  itertot = 0
  call davidson_json_begin('davidson_diag_hjj_sjj', N_st, qp_epoch_c())

  if (state_following) then
    allocate(overlap(N_st_diag*itermax, N_st_diag*itermax))
  else
    allocate(overlap(1,1))  ! avoid 'if' for deallocate
  endif
  overlap = 0.d0

  ! Labels are needed inside the loop only by state following, which matches
  ! a Ritz vector to the previous state of the same irrep. The irrep filter
  ! runs after the diagonalization (see diagonalize_ci), so it costs nothing
  ! here: enabling it must not add a labelling pass per iteration.
  use_sym = .false.
  lab_prev = 0
  if (state_following) then
    if (pg_labels_usable()) use_sym = .true.
  endif

  PROVIDE nuclear_repulsion expected_s2 psi_bilinear_matrix_order psi_bilinear_matrix_order_reverse threshold_davidson_pt2 threshold_davidson_from_pt2 mo_num do_mo_cholesky mo_integrals_cache_shift

  call h_store_davidson_enter(store_h, davidson_apply_stats_on(), &
       store_h_file, store_h_io, ezfio_filename)

  call write_time(6)
  if (.not.human_quiet) then
    write(6,'(A)') ''
    write(6,'(A)') 'Davidson Diagonalization'
    write(6,'(A)') '------------------------'
    write(6,'(A)') ''
  endif

  ! Find max number of cores to fit in memory
  ! -----------------------------------------

  nproc_target = nproc
  double precision :: rss
  integer(size_t) :: maxab
  maxab = max(N_det_alpha_unique, N_det_beta_unique)+1

  m=1
  disk_based = .False.
  call resident_memory(rss)
  do
    r1 = 8.d0 *                                   &! bytes
         ( dble(sze)*(N_st_diag*itermax)          &! U
         + 1.5d0*dble(sze*m)*(N_st_diag*itermax)  &! W,S
         + 1.d0*dble(sze)*(N_st_diag)             &! S_d
         + 4.5d0*(N_st_diag*itermax)**2           &! h,y,y_s,s_,s_tmp
         + 2.d0*(N_st_diag*itermax)               &! s2,lambda
         + 1.d0*(N_st_diag)                       &! residual_norm
                                                   ! In H_S2_u_0_nstates
         + 3.d0*(N_st_diag*N_det)                 &! u_t, v_t, s_t in H_S2_u_0_nstates
         + 0.5d0*maxab                            &! idx0 in H_S2_u_0_nstates_openmp_work_*
         + nproc_target *                         &! In OMP section
           ( 1.d0*(N_int*maxab)                   &! buffer
           + 3.5d0*(maxab) )                      &! singles_a, singles_b, doubles, idx
         ) / 1024.d0**3

    if (nproc_target == 0) then
      call check_mem(r1,irp_here)
      nproc_target = 1
      exit
    endif

    if (r1+rss < qp_max_mem) then
      exit
    endif

    if (disk_based_davidson) then
      m=0
      disk_based = .True.
    else if (itermax > 4) then
      itermax = itermax - 1
    else
      nproc_target = nproc_target - 1
    endif

  enddo
  nthreads_davidson = nproc_target
  TOUCH nthreads_davidson
  call write_int(6,N_st,'Number of states')
  call write_int(6,N_st_diag,'Number of states in diagonalization')
  call write_int(6,int(sze,4),'Number of determinants')
  call write_int(6,nproc_target,'Number of threads for diagonalization')
  call write_double(6, r1, 'Memory(Gb)')

  ! Phase-0 memory-model audit (H_APPLY_OPT.md, item 0.5): the large
  ! terms not covered by the r1 estimate above.  Report only, no
  ! behaviour change.
  if (do_mo_cholesky) then
    ! H-apply integral slab, u0_hs2_u0.irp.f (8*B*M^3*norb_block,
    ! norb_block = 8)
    call write_double(6, 64.d0*dble(mo_num)**3/1024.d0**3, &
         'H-apply slab 8*M^3*8 (Gb)')
  endif
  ! big_array_coulomb/exchange (2 arrays of 8 B * M^3)
  call write_double(6, 16.d0*dble(mo_num)**3/1024.d0**3, &
       'big_array_coulomb/exchange (Gb)')
  ! ezfio window cache, 2^(4*shift) words of 8 B
  call write_double(6, dble(2)**(4*mo_integrals_cache_shift)*8.d0/1024.d0**3, &
       'ezfio window cache (Gb)')

  if (disk_based) then
    print *, 'Using swap space to reduce RAM'
  endif

  !---------------

  if (.not.human_quiet) write(6,'(A)') ''
  write_buffer = '====='
  do i=1,N_st
    write_buffer = trim(write_buffer)//' ================ =========== ==========='
  enddo
  if (.not.human_quiet) write(6,'(A)') write_buffer(1:6+41*N_st)
  write_buffer = 'Iter'
  do i=1,N_st
    write_buffer = trim(write_buffer)//'       Energy          S^2       Residual '
  enddo
  if (.not.human_quiet) write(6,'(A)') write_buffer(1:6+41*N_st)
  write_buffer = '====='
  do i=1,N_st
    write_buffer = trim(write_buffer)//' ================ =========== ==========='
  enddo
  if (.not.human_quiet) write(6,'(A)') write_buffer(1:6+41*N_st)


  if (disk_based) then
    ! Create memory-mapped files for W and S
    type(mmap_type) :: map_s, map_w

    call mmap_create_d('', (/ 1_8*sze, 1_8*N_st_diag*itermax /), .False., .True., map_w)
    call mmap_create_s('', (/ 1_8*sze, 1_8*N_st_diag*itermax /), .False., .True., map_s)
    w => map_w%d2
    s => map_s%s2
  else
    allocate(W(sze,N_st_diag*itermax), S(sze,N_st_diag*itermax))
  endif

  allocate(                                                          &
      ! Large
      U(sze,N_st_diag*itermax),                                      &
      S_d(sze,N_st_diag),                                            &

      ! Small
      h(N_st_diag*itermax,N_st_diag*itermax),                        &
      y(N_st_diag*itermax,N_st_diag*itermax),                        &
      prev_y(N_st_diag*itermax,N_st_diag*itermax),                   &
      s_tmp(N_st_diag*itermax,N_st_diag*itermax),                    &
      residual_norm(N_st_diag),                                      &
      s_(N_st_diag*itermax,N_st_diag*itermax),                       &
      s2(N_st_diag*itermax),                                         &
      y_s(N_st_diag*itermax,N_st_diag*itermax),                      &
      lambda(N_st_diag*itermax))

  h = 0.d0
  U = 0.d0
  y = 0.d0
  s_ = 0.d0
  s_tmp = 0.d0

  prev_y = 0.d0
  do i = 1, N_st_diag*itermax
    prev_y(i,i) = 1d0
  enddo

  ASSERT (N_st > 0)
  ASSERT (N_st_diag >= N_st)
  ASSERT (sze > 0)
  ASSERT (Nint > 0)
  ASSERT (Nint == N_int)

  ! Davidson iterations
  ! ===================

  converged = .False.

  do k=N_st+1,N_st_diag
    do i=1,sze
        call random_number(r1)
        call random_number(r2)
        r1 = dsqrt(-2.d0*dlog(r1))
        r2 = dtwo_pi*r2
        u_in(i,k) = r1*dcos(r2) * u_in(i,k-N_st)
    enddo
    u_in(k,k) = u_in(k,k) + 10.d0
  enddo
  do k=1,N_st_diag
    call normalize(u_in(1,k),sze)
  enddo

  do k=1,N_st_diag
    do i=1,sze
      U(i,k) = u_in(i,k)
    enddo
  enddo


  do while (.not.converged)
    itertot = itertot+1
    if (itertot == 8) then
      exit
    endif

    iter = 0
    do while (iter < itermax-1)
      ! Phase-0 tooling fix (H_APPLY_OPT.md): qp_stop() was polled nowhere
      ! in this file, so work/qpkill was honoured only between
      ! diagonalization calls (diagonalize_ci.irp.f:105 doubles the state
      ! count and re-enters, ~105 applies per call). Modelled on
      ! dav_general.irp.f:340-344. No numerical effect without qpkill.
      if (qp_stop()) then
        converged = .True.
        exit
      endif
      iter += 1
!    do iter=1,itermax-1

      shift  = N_st_diag*(iter-1)
      shift2 = N_st_diag*iter

!      if ((iter > 1).or.(itertot == 1)) then
        ! Compute |W_k> = \sum_i |i><i|H|u_k>
        ! -----------------------------------

        ! QP_DVDSN_STATS: hold the apply line until the driver sections
        ! of this iteration are measured (no-op unless the env var is set)
        call davidson_apply_stats_driver_enter()

        if ((sze > 100000).and.distributed_davidson) then
            call H_S2_u_0_nstates   (W(1:sze,shift+1:shift2),S_d,U(1,shift+1),N_st_diag,sze)
        else
            call H_S2_u_0_nstates_openmp(W(1:sze,shift+1:shift2),S_d,U(1,shift+1),N_st_diag,sze)
        endif
        S(1:sze,shift+1:shift2) = real(S_d(1:sze,1:N_st_diag))
!      else
!         ! Already computed in update below
!         continue
!      endif

      if (dressing_state > 0) then

        if (N_st == 1) then

          l = dressed_column_idx(1)
          double precision :: f
          f = 1.0d0/psi_coef(l,1)
          do istate=1,N_st_diag
            do i=1,sze
              W(i,shift+istate) += dressing_column_h(i,1) *f * U(l,shift+istate)
              W(l,shift+istate) += dressing_column_h(i,1) *f * U(i,shift+istate)
              S(i,shift+istate) += real(dressing_column_s(i,1) *f * U(l,shift+istate))
              S(l,shift+istate) += real(dressing_column_s(i,1) *f * U(i,shift+istate))
            enddo

          enddo

        else

          call dgemm('T','N', N_st, N_st_diag, int(sze,4), 1.d0, &
            psi_coef, size(psi_coef,1), &
            U(:,shift+1:shift2), size(U,1), 0.d0, s_tmp, size(s_tmp,1))

          call dgemm('N', 'N', int(sze,4), N_st_diag, N_st, 1.0d0, &
                     dressing_column_h, size(dressing_column_h,1), s_tmp, &
                     size(s_tmp,1), 1.d0, W(:,shift+1:shift2), size(W,1))

          call dgemm('N', 'N', int(sze,4), N_st_diag, N_st, 1.0d0, &
                     dressing_column_s, size(dressing_column_s,1), s_tmp, &
                     size(s_tmp,1), 1.d0, S_d, size(S_d,1))


          call dgemm('T','N', N_st, N_st_diag, int(sze,4), 1.d0, &
            dressing_column_h, size(dressing_column_h,1), &
            U(:,shift+1), size(U,1), 0.d0, s_tmp, size(s_tmp,1))

          call dgemm('N','N', int(sze,4), N_st_diag, N_st, 1.0d0, &
            psi_coef, size(psi_coef,1), s_tmp, size(s_tmp,1), &
            1.d0, W(:,shift+1:shift2), size(W,1))

          call dgemm('T','N', N_st, N_st_diag, int(sze,4), 1.d0, &
            dressing_column_s, size(dressing_column_s,1), &
            U(:,shift+1:shift2), size(U,1), 0.d0, s_tmp, size(s_tmp,1))

          call dgemm('N','N', int(sze,4), N_st_diag, N_st, 1.0d0, &
            psi_coef, size(psi_coef,1), s_tmp, size(s_tmp,1), &
            1.d0, S_d, size(S_d,1))

        endif
      endif

      ! Compute s_kl = <u_k | S_l> = <u_k| S2 |u_l>
      ! -------------------------------------------

       call wall_time(st0)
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
        call wall_time(st1)
        call davidson_apply_stats_add('drv_sloop', st1-st0)

      ! Compute h_kl = <u_k | W_l> = <u_k| H |u_l>
      ! -------------------------------------------

      call wall_time(st0)
      call dgemm('T','N', shift2, shift2, int(sze,4),                       &
          1.d0, U, size(U,1), W, size(W,1),                          &
          0.d0, h, size(h,1))
      call dgemm('T','N', shift2, shift2, int(sze,4),                       &
          1.d0, U, size(U,1), U, size(U,1),                          &
          0.d0, s_tmp, size(s_tmp,1))
      call wall_time(st1)
      call davidson_apply_stats_add('drv_dgemm', st1-st0)

      ! Diagonalize h
      ! -------------

       integer :: lwork, info
       double precision, allocatable :: work(:)

       y = h
       lwork = -1
       allocate(work(1))
       call dsygv(1,'V','U',shift2,y,size(y,1), &
          s_tmp,size(s_tmp,1), lambda, work,lwork,info)
       lwork = int(work(1))
       deallocate(work)
       allocate(work(lwork))
       call dsygv(1,'V','U',shift2,y,size(y,1), &
          s_tmp,size(s_tmp,1), lambda, work,lwork,info)
       deallocate(work)
       if (info > 0) then
         ! Numerical errors propagate. We need to reduce the number of iterations
         itermax = iter-1

         ! eigenvectors of the previous iteration
         y = prev_y
         shift2 = shift2 - N_st_diag
         exit
       endif

      ! Compute Energy for each eigenvector
      ! -----------------------------------

      call wall_time(st0)
      call dgemm('N','N',shift2,shift2,shift2,                       &
          1.d0, h, size(h,1), y, size(y,1),                          &
          0.d0, s_tmp, size(s_tmp,1))

      call dgemm('T','N',shift2,shift2,shift2,                       &
          1.d0, y, size(y,1), s_tmp, size(s_tmp,1),                  &
          0.d0, h, size(h,1))

      do k=1,shift2
        lambda(k) = h(k,k)
      enddo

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
      call wall_time(st1)
      call davidson_apply_stats_add('drv_symm', st1-st0)

      if (use_sym) then
        lab = 0
        do j = 1, shift2, N_st_diag
          n_col = min(N_st_diag, shift2-j+1)
          call dgemm('N','N', int(sze,4), n_col, shift2, 1.d0, U, size(U,1), &
               y(1,j), size(y,1), 0.d0, U(1,shift2+1), size(U,1))
          call pg_det_state_labels(sze, U(1,shift2+1), &
               int(size(U,1),size_t), n_col, lab(j), lab_pur(j), lab_mix(j))
        enddo
      endif

      if (only_expected_s2) then
          do k=1,shift2
            state_ok(k) = (dabs(s2(k)-expected_s2) < 0.6d0)
          enddo
      else
        do k=1,size(state_ok)
          state_ok(k) = .True.
        enddo
      endif

      if (state_following) then

        integer ::  state(N_st), idx, ipass
        double precision :: omax
        logical :: used
        logical, allocatable :: ok(:)
        double precision, allocatable :: overlp(:,:)

        allocate(overlp(shift2,N_st),ok(shift2))

        overlp = 0d0
        do j = 1, shift2-1, N_st_diag

          ! Computes some states from the guess vectors
          ! Psi(:,j:j+N_st_diag) = U y(:,j:j+N_st_diag) and put them
          ! in U(1,shift2+1:shift2+1+N_st_diag) as temporary array
          call dgemm('N', 'N', int(sze,4), N_st_diag, shift2, 1.d0, U, &
                     size(U,1), y(1,j), size(y,1), 0.d0, U(1,shift2+1), &
                     size(U,1))

          ! Overlap
          do l = 1, N_st
            do k = 1, N_st_diag
              do i = 1, sze
                overlp(k+j-1,l) += u_in(i,l) * U(i,shift2+k)
              enddo
            enddo
          enddo

        enddo

        state = 0
        do l = 1, N_st
          do ipass = 1, 2
            omax = 0d0
            idx = 0
            do k = 1, shift2
              ! Already used ?
              used = .False.
              do i = 1, N_st
                if (state(i) == k) then
                  used = .True.
                endif
              enddo
              if (ipass == 1) then
                if (.not. use_sym) cycle
                if (lab_prev(l) < 1) cycle
                if (lab(k) /= lab_prev(l)) cycle
              endif
              ! Maximum overlap
              if ((dabs(overlp(k,l)) > omax) .and. (.not. used) .and. state_ok(k)) then
                omax = dabs(overlp(k,l))
                idx = int(k,4)
              endif
            enddo
            if (idx /= 0) exit
          enddo
          state(l) = idx
        enddo

        ! Check if all states are attributed. If not, exit and N_st_diag will be
        ! increased. The aborted attempt is still a block of its own: the caller
        ! retries with a larger N_st_diag, and a hole in the solve counter would
        ! read as a lost call.
        do l=1,N_st
          if (state(l) == 0) then
            call davidson_json_end(itertot, converged)
            return
          endif
        enddo

        ! tmp array before setting state_ok
        ok = .False.
        do l = 1, N_st
          ok(state(l)) = .True.
        enddo

        do k = 1, shift2
          if (.not. ok(k)) then
            state_ok(k) = .False.
          endif
        enddo

        deallocate(overlp,ok)
      endif

      do k=1,shift2
        if (.not. state_ok(k)) then
          do l=k+1,shift2
            if (state_ok(l)) then
              call dswap(shift2, y(1,k), 1, y(1,l), 1)
              call dswap(1, s2(k), 1, s2(l), 1)
              call dswap(1, lambda(k), 1, lambda(l), 1)
              state_ok(k) = .True.
              state_ok(l) = .False.
              exit
            endif
          enddo
        endif
      enddo

      ! Swapped eigenvectors
      prev_y = y


      ! Express eigenvectors of h in the determinant basis
      ! --------------------------------------------------

      call wall_time(st0)
      call dgemm('N', 'N', int(sze,4), N_st_diag, shift2, 1.d0, U, size(U,1), &
                 y, size(y,1), 0.d0, U(:,shift2+1:shift2+N_st_diag), size(U,1))
      call dgemm('N', 'N', int(sze,4), N_st_diag, shift2, 1.d0, W, size(W,1), &
                 y, size(y,1), 0.d0, W(:,shift2+1:shift2+N_st_diag), size(W,1))

      y_s(:,:) = real(y(:,:))
      call sgemm('N', 'N', int(sze,4), N_st_diag, shift2, 1., S, size(S,1), &
                 y_s, size(y_s,1), 0., S(:,shift2+1:shift2+N_st_diag), &
                 size(S,1))
      call wall_time(st1)
      call davidson_apply_stats_add('drv_upd1', st1-st0)

      if (use_sym) then
        call pg_det_state_labels(sze, U(1,shift2+1), &
             int(size(U,1),size_t), N_st, lab_prev, lab_pur, lab_mix)
      endif

      ! Compute residual vector and davidson step
      ! -----------------------------------------

      !$OMP PARALLEL DO DEFAULT(SHARED) PRIVATE(i,k)
      do k=1,N_st_diag
        do i=1,sze
          U(i,shift2+k) =  &
            (lambda(k) * U(i,shift2+k) - W(i,shift2+k) )      &
              /max(dabs(H_jj(i) - lambda (k)),1.d-2) * dsign(1d0,H_jj(i) - lambda (k))
        enddo

        if (k <= N_st) then
          residual_norm(k) = u_dot_u(U(1,shift2+k),sze)
          to_print(1,k) = lambda(k) + nuclear_repulsion
          to_print(2,k) = s2(k)
          to_print(3,k) = residual_norm(k)
        endif
      enddo
      !$OMP END PARALLEL DO


      if ((itertot>1).and.(iter == 1)) then
        ! Don't print
        continue
      else
        call davidson_json_step(iter-1, to_print(1,1:N_st), &
            to_print(3,1:N_st), N_st, to_print(2,1:N_st))
        if (.not.human_quiet) then
          write(*,'(1X,I3,1X,100(1X,F16.10,1X,F11.6,1X,ES11.3))') iter-1, to_print(1:3,1:N_st)
        endif
      endif

      ! Check convergence
      if (iter > 1) then
        if (threshold_davidson_from_pt2) then
          converged = dabs(maxval(residual_norm(1:N_st))) < threshold_davidson_pt2
        else
          converged = dabs(maxval(residual_norm(1:N_st))) < threshold_davidson
        endif
      endif

      do k=1,N_st
        if (residual_norm(k) > 1.d8) then
          print *, 'Davidson failed'
          stop -1
        endif
      enddo
      if (converged) then
        exit
      endif

      logical, external :: qp_stop
      if (qp_stop()) then
        converged = .True.
        exit
      endif


    enddo

    ! Re-contract U and update S and W
    ! --------------------------------

    call wall_time(st0)
    call sgemm('N', 'N', int(sze,4), N_st_diag, shift2, 1., S, size(S,1), y_s, &
               size(y_s,1), 0., S(:,shift2+1:shift2+N_st_diag), size(S,1))
    do k=1,N_st_diag
      do i=1,sze
        S(i,k) = S(i,shift2+k)
      enddo
    enddo

    call dgemm('N','N', int(sze,4), N_st_diag, shift2, 1.d0,      &
        W, size(W,1), y, size(y,1), 0.d0, u_in, size(u_in,1))
    do k=1,N_st_diag
      do i=1,sze
        W(i,k) = u_in(i,k)
      enddo
    enddo

    call dgemm('N','N', int(sze,4), N_st_diag, shift2, 1.d0,      &
        U, size(U,1), y, size(y,1), 0.d0, u_in, size(u_in,1))

    do k=1,N_st_diag
      do i=1,sze
        U(i,k) = u_in(i,k)
      enddo
    enddo
    call wall_time(st1)
    call davidson_apply_stats_add('drv_upd2', st1-st0)

    ! QP_DVDSN_STATS: print the apply line of this iteration
    call davidson_apply_stats_driver_exit()

  enddo

  call davidson_json_end(itertot, converged)

  call h_store_davidson_exit()

  call nullify_small_elements(sze,int(N_st_diag, size_t),U, &
      int(size(U,1), size_t),threshold_davidson_pt2)
  do k=1,N_st_diag
    do i=1,sze
      u_in(i,k) = U(i,k)
    enddo
  enddo

  if (use_sym) then
    call pg_det_state_labels(sze, u_in, dim_in, N_st, lab_prev, lab_pur, lab_mix)
  endif

  do k=1,N_st_diag
    energies(k) = lambda(k)
    s2_out(k) = s2(k)
  enddo
  write_buffer = '======'
  do i=1,N_st
    write_buffer = trim(write_buffer)//' ================ =========== ==========='
  enddo
  if (.not.human_quiet) then
    write(6,'(A)') trim(write_buffer)
    write(6,'(A)') ''
  endif
  call write_time(6)

  if (disk_based)then
    ! Remove temp files
    call mmap_destroy(map_w)
    call mmap_destroy(map_s)
  else
    deallocate(W,S)
  endif

  deallocate (                                                       &
      residual_norm,                                                 &
      U, overlap,                                                    &
      h, y_s, S_d,                                                   &
      y, s_, s_tmp, prev_y,                                          &
      lambda                                                         &
      )
  FREE nthreads_davidson

end







