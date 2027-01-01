use sizet
 use omp_lib

 BEGIN_PROVIDER [ double precision, psi_energy, (N_states) ]
&BEGIN_PROVIDER [ double precision, psi_s2, (N_states) ]
  implicit none
  BEGIN_DOC
! psi_energy(i) = $\langle \Psi_i | H | \Psi_i \rangle$
!
! psi_s2(i) = $\langle \Psi_i | S^2 | \Psi_i \rangle$
  END_DOC
  call u_0_HS2_u_0(psi_energy,psi_s2,psi_coef,N_det,psi_det,N_int,N_states,psi_det_size)
  integer(size_t) :: i
  do i=N_det+1,N_states
    psi_energy(i) = 0.d0
    psi_s2(i) = 0.d0
  enddo
END_PROVIDER


BEGIN_PROVIDER [ double precision, psi_energy_with_nucl_rep, (N_states) ]
 implicit none
 BEGIN_DOC
 ! Energy of the wave function with the nuclear repulsion energy.
 END_DOC
 psi_energy_with_nucl_rep(1:N_states) = psi_energy(1:N_states) + nuclear_repulsion
END_PROVIDER


subroutine u_0_HS2_u_0(e_0,s_0,u_0,n,keys_tmp,Nint,N_st,sze)
 use sizet
  use bitmasks
  implicit none
  BEGIN_DOC
  ! Computes $E_0 = \frac{\langle u_0 | H | u_0 \rangle}{\langle u_0 | u_0 \rangle}$
  !
  ! and      $S_0 = \frac{\langle u_0 | S^2 | u_0 \rangle}{\langle u_0 | u_0 \rangle}$
  !
  ! n : number of determinants
  !
  END_DOC
  integer(size_t), intent(in)     :: n
  integer, intent(in)             :: N_st
  integer(size_t), intent(in)     :: Nint, sze
  double precision, intent(out)   :: e_0(N_st),s_0(N_st)
  double precision, intent(inout) :: u_0(sze,N_st)
  integer(bit_kind),intent(in)    :: keys_tmp(Nint,2,n)

  double precision, allocatable   :: v_0(:,:), s_vec(:,:), u_1(:,:)
  double precision                :: u_dot_u,u_dot_v,diag_H_mat_elem
  integer                         :: istate
  integer(size_t)                 :: i,j

  if (n < n_det_max_full) then
    allocate (v_0(n,N_st),s_vec(n,N_st), u_1(n,N_st))
    v_0(:,:) = 0.d0
    u_1(:,:) = 0.d0
    s_vec(:,:) = 0.d0
    u_1(1:n,1:N_st) = u_0(1:n,1:N_st)
    do istate = 1,N_st
      do j=1,n
        do i=1,n
          v_0(i,istate) = v_0(i,istate) + h_matrix_all_dets(i,j) * u_0(j,istate)
          s_vec(i,istate) = s_vec(i,istate) + S2_matrix_all_dets(i,j) * u_0(j,istate)
        enddo
      enddo
    enddo
  else
    allocate (v_0(n,N_st),s_vec(n,N_st),u_1(n,N_st))
    u_1(:,:) = 0.d0
    u_1(1:n,1:N_st) = u_0(1:n,1:N_st)
    call H_S2_u_0_nstates_openmp(v_0,s_vec,u_1,N_st,n)
  endif
  u_0(1:n,1:N_st) = u_1(1:n,1:N_st)
  deallocate(u_1)
  double precision :: norm
  !$OMP PARALLEL DO PRIVATE(i,norm) DEFAULT(SHARED)
  do i=1,N_st
    norm = u_dot_u(u_0(1,i),n)
    if (norm /= 0.d0) then
      e_0(i) = u_dot_v(v_0(1,i),u_0(1,i),n)/norm
      s_0(i) = u_dot_v(s_vec(1,i),u_0(1,i),n)/norm
    else
      e_0(i) = 0.d0
      s_0(i) = 0.d0
    endif
  enddo
  !$OMP END PARALLEL DO
  deallocate (s_vec, v_0)
end





subroutine H_S2_u_0_nstates_openmp(v_0,s_0,u_0,N_st,sze)
 use sizet
  use bitmasks
  use davidson_apply_stats_mod
  use h_store_mod
  implicit none
  BEGIN_DOC
  ! Computes $v_0 = H | u_0\rangle$ and $s_0 = S^2  | u_0\rangle$.
  !
  ! Assumes that the determinants are in psi_det
  !
  ! istart, iend, ishift, istep split the work between the OpenMP threads.
  END_DOC
  integer, intent(in)            :: N_st
  integer(size_t), intent(in)    :: sze
  double precision, intent(inout)  :: v_0(sze,N_st), s_0(sze,N_st), u_0(sze,N_st)
  integer :: k
  double precision, allocatable  :: u_t(:,:), v_t(:,:), s_t(:,:)
  double precision :: st0, st1
  PROVIDE N_int nthreads_davidson store_h
  allocate(u_t(N_st,N_det),v_t(N_st,N_det),s_t(N_st,N_det))

  do k=1,N_st
    call dset_order_big(u_0(1,k),psi_bilinear_matrix_order,N_det)
  enddo
  v_t = 0.d0
  s_t = 0.d0
  call wall_time(st0)
  call dtranspose(                                                   &
      u_0,                                                           &
      int(size(u_0, 1),size_t), &
      u_t,                                                           &
      int(size(u_t, 1),size_t), &
      N_det, int(N_st,size_t))
  call wall_time(st1)
  call davidson_apply_stats_add('transp_in', st1-st0)

  if (h_store_fingerprint_needed(N_det, n_det_max_full)) then
    call H_S2_u_0_nstates_openmp_fingerprint(N_int, N_det)
  endif
  if (h_store_maybe_begin(N_st, N_det, N_int, u_t, do_mo_cholesky, &
       n_det_max_full, qp_max_mem, nthreads_davidson)) then
  endif
  call H_S2_u_0_nstates_openmp_work(v_t,s_t,u_t,N_st,sze,1_size_t,N_det,0,1)
  call h_store_conn_acc_add(davidson_apply_stats_conn_kept_total())
  call h_store_apply_finish(N_st, N_det)
  deallocate(u_t)

  call wall_time(st0)
  call dtranspose(                                                   &
      v_t,                                                           &
      int(size(v_t, 1),size_t), &
      v_0,                                                           &
      int(size(v_0, 1),size_t), &
      int(N_st,size_t), N_det)
  call dtranspose(                                                   &
      s_t,                                                           &
      int(size(s_t, 1),size_t), &
      s_0,                                                           &
      int(size(s_0, 1),size_t), &
      int(N_st,size_t), N_det)
  call wall_time(st1)
  call davidson_apply_stats_add('transp_out', st1-st0)
  deallocate(v_t,s_t)

  do k=1,N_st
    call dset_order_big(v_0(1,k),psi_bilinear_matrix_order_reverse,N_det)
    call dset_order_big(s_0(1,k),psi_bilinear_matrix_order_reverse,N_det)
    call dset_order_big(u_0(1,k),psi_bilinear_matrix_order_reverse,N_det)
  enddo

end


subroutine H_S2_u_0_nstates_openmp_fingerprint(n_int_in,n_det_in)
 use sizet
  use h_store_mod
  implicit none
  BEGIN_DOC
  ! Compute and record the determinant-set fingerprint for the stored-H file.
  ! This callee owns the determinant providers; the dispatcher calls it only
  ! when store_h is enabled, so the disabled path does not build psi_det.
  END_DOC
  integer(size_t), intent(in) :: n_int_in, n_det_in
  PROVIDE psi_det mo_num
  call h_store_set_det_fingerprint(h_store_det_fingerprint(psi_det(1,1,1), &
       int(n_int_in, 8), int(n_det_in, 8), mo_num))
end


subroutine H_S2_u_0_nstates_openmp_work(v_t,s_t,u_t,N_st,sze,istart,iend,ishift,istep)
 use sizet
  use bitmasks
  implicit none
  BEGIN_DOC
  ! Computes $v_t = H | u_t\rangle$ and $s_t = S^2  | u_t\rangle$
  !
  ! Default should be 1,N_det,0,1
  END_DOC
  integer, intent(in)            :: N_st, ishift, istep
  integer(size_t), intent(in)    :: sze, istart, iend
  double precision, intent(in)   :: u_t(N_st,N_det)
  double precision, intent(inout) :: v_t(N_st,sze), s_t(N_st,sze)


  PROVIDE ref_bitmask_energy N_int all_mo_integrals

  select case (N_int)
    case (1)
      call H_S2_u_0_nstates_openmp_work_1(v_t,s_t,u_t,N_st,sze,istart,iend,ishift,istep)
    case (2)
      call H_S2_u_0_nstates_openmp_work_2(v_t,s_t,u_t,N_st,sze,istart,iend,ishift,istep)
    case (3)
      call H_S2_u_0_nstates_openmp_work_3(v_t,s_t,u_t,N_st,sze,istart,iend,ishift,istep)
    case (4)
      call H_S2_u_0_nstates_openmp_work_4(v_t,s_t,u_t,N_st,sze,istart,iend,ishift,istep)
    case default
      call H_S2_u_0_nstates_openmp_work_N_int(v_t,s_t,u_t,N_st,sze,istart,iend,ishift,istep)
  end select
end
BEGIN_TEMPLATE

subroutine H_S2_u_0_nstates_openmp_work_$N_int(v_t,s_t,u_t,N_st,sze,istart,iend,ishift,istep)
 use sizet
  use bitmasks
  use h_store_mod
  implicit none
  BEGIN_DOC
  ! Computes $v_t = H | u_t \\rangle$ and $s_t = S^2 | u_t\\rangle$
  !
  ! Default should be 1,N_det,0,1
  END_DOC
  integer, intent(in)            :: N_st, ishift, istep
  integer(size_t), intent(in)    :: sze, istart, iend
  double precision, intent(in)   :: u_t(N_st,N_det)
  double precision, intent(inout) :: v_t(N_st,sze), s_t(N_st,sze)

  double precision               :: hij, sij
  integer(size_t)                :: i,j,k
  integer(size_t)                :: l, kk, nzero
  integer(size_t)                :: k_a, k_b, l_a, l_b
  integer                        :: m_a, m_b
  integer                        :: istate
  integer(size_t)                :: krow, kcol
  integer                        :: krow_b, kcol_b
  integer(size_t)                :: lrow, lcol
  integer                        :: mrow, mcol
  integer(bit_kind)              :: spindet($N_int)
  integer(bit_kind)              :: tmp_det($N_int,2)
  integer(bit_kind)              :: tmp_det2($N_int,2)
  integer(bit_kind)              :: tmp_det3($N_int,2)
  integer(bit_kind), allocatable :: tmp_det4(:,:)
  integer(bit_kind), allocatable :: buffer(:,:)
  integer(size_t)                :: n_doubles
  integer(size_t), allocatable   :: doubles(:)
  integer(size_t), allocatable   :: singles_a(:)
  integer(size_t), allocatable   :: singles_b(:)
  ! Beta-column singles of the alpha/beta block, kept apart from
  ! singles_b: the single-pass row body below overwrites singles_b with
  ! the beta same-spin list further down the same visit, and the
  ! alpha/beta block needs its own list to keep the kcol_prev
  ! amortisation (one get_all_spin_singles per beta column, not per row).
  integer(size_t), allocatable   :: singles_bc(:)
  integer(size_t), allocatable   :: idx(:), buffer_lrow(:), idx0(:)
  integer(size_t)                :: maxab, n_singles_a, n_singles_b, kcol_prev
  integer(size_t)                :: n_singles_bc
  integer*8                      :: k8
  logical                        :: compute_singles
  integer*8                      :: last_found, left, right, right_max
  double precision               :: rss, mem, ratio
  double precision, allocatable  :: utl(:,:)
  integer, parameter             :: block_size=8192
  logical                        :: u_is_sparse
  integer                        :: schedule_chunk
  double precision, allocatable  :: hij_block(:), sij_block(:)

  ! T1 step 3: stored apply.  If the store for this Davidson call was
  ! built by the first apply, replay it instead of the walk.  Contract as
  ! for the walk: the caller has zeroed the v_t/s_t columns to be filled;
  ! each row's replay addition order is ascending column then diagonal
  ! (the writer sorts the row by column), not the walk's connection-family
  ! order -- see the h_store header for the numerics.  R5: the store is
  ! representation-agnostic
  ! (it holds H's values), so a map-mode table is built by the map body
  ! below and replayed here; the file header records which representation
  ! wrote it and h_store refuses a mismatch.
  if (h_store_is_ready(N_st)) then
    if (h_store_apply_work(v_t,s_t,u_t,N_st,sze,istart,iend,ishift,istep)) return
    v_t = 0.d0
    s_t = 0.d0
    call h_store_apply_abort()
  endif
  if (do_mo_cholesky) then
    ! The store's build apply for a Cholesky space is the row-complete
    ! gather, not the slab walk: the walk cannot close a row (its row loop
    ! is nested inside the MO-slab loop), the gather can (one row, one
    ! visit, diagonal last).  h_store_gather_armed() is false outside the
    ! build, so every other apply takes the walk below.
    if (h_store_gather_armed()) then
      call H_S2_u_0_nstates_openmp_work_$N_int_gather(v_t,s_t,u_t,N_st,sze,istart,iend,ishift,istep)
    else
      call H_S2_u_0_nstates_openmp_work_$N_int_cholesky(v_t,s_t,u_t,N_st,sze,istart,iend,ishift,istep)
    endif
    return
  endif
!  call resident_memory(rss)
!  mem = dble(singles_beta_csc_size) / 1024.d0**3
!
!  compute_singles = (mem+rss > qp_max_mem)
!
  compute_singles=.True.

  if (.not.compute_singles) then
    provide singles_alpha_csc
    provide singles_alpha_csc_idx
    provide singles_beta_csc
    provide singles_beta_csc_idx
  endif


  maxab = max(N_det_alpha_unique, N_det_beta_unique)+1
  allocate(idx0(maxab))

  do i=1,maxab
    idx0(i) = i
  enddo

  ! Prepare the array of all alpha single excitations
  ! -------------------------------------------------

  PROVIDE N_int nthreads_davidson
  schedule_chunk = merge(BLK_ROWS, 64, h_hook_record)
  nzero = 1
  !$OMP PARALLEL DEFAULT(NONE) NUM_THREADS(nthreads_davidson)        &
      !$OMP   SHARED(psi_bilinear_matrix_rows, N_det,                &
      !$OMP          psi_bilinear_matrix_columns,                    &
      !$OMP          psi_det_alpha_unique, psi_det_beta_unique,      &
      !$OMP          n_det_alpha_unique, n_det_beta_unique, N_int,   &
      !$OMP          psi_bilinear_matrix_transp_rows,                &
      !$OMP          psi_bilinear_matrix_transp_columns,             &
      !$OMP          psi_bilinear_matrix_transp_order, N_st,         &
      !$OMP          psi_bilinear_matrix_order_transp_reverse,       &
      !$OMP          psi_bilinear_matrix_columns_loc,                &
      !$OMP          psi_bilinear_matrix_transp_rows_loc,            &
      !$OMP          istart, iend, istep, irp_here, v_t, s_t,        &
      !$OMP          ishift, idx0, u_t, maxab, compute_singles,      &
      !$OMP          singles_alpha_csc,singles_alpha_csc_idx,        &
      !$OMP          singles_beta_csc,singles_beta_csc_idx,           &
      !$OMP          schedule_chunk, h_hook_record, h_hook_estimate,  &
      !$OMP          nzero, irp_is_built)                                           &
      !$OMP   PRIVATE(krow, kcol, tmp_det, spindet, k_a, k_b, i, j, k, &
      !$OMP          lcol, lrow, l_a, l_b, utl, kk, u_is_sparse,     &
      !$OMP          buffer, doubles, n_doubles, umax, tmp_det4,     &
      !$OMP          tmp_det2, hij, sij, idx, buffer_lrow, l, kcol_prev,  &
      !$OMP          singles_a, n_singles_a, singles_b, ratio,       &
      !$OMP          n_singles_b, singles_bc, n_singles_bc, k8,      &
      !$OMP          last_found,left,right,right_max,                &
      !$OMP          hij_block, sij_block)

  ! Alpha/Beta double excitations
  ! =============================

  allocate( buffer($N_int,maxab),                                    &
      singles_a(maxab),                                              &
      singles_b(maxab),                                              &
      singles_bc(maxab),                                             &
      doubles(maxab),                                                &
      idx(maxab), buffer_lrow(maxab), utl(N_st,block_size), &
      tmp_det4($N_int,block_size), hij_block(block_size), sij_block(block_size))

  kcol_prev=-1

  ! Check if u has multiple zeros
  !$OMP DO
  do k=1,N_det
    umax = 0.d0
    do l=1,N_st
      umax = max(umax, dabs(u_t(l,k)))
    enddo
    if (umax < 1.d-20) then
      !$OMP ATOMIC
      nzero = nzero+1
    endif
  enddo
  !$OMP END DO
  u_is_sparse = N_det / nzero < 20  ! 5%

  ASSERT (iend <= N_det)
  ASSERT (istart > 0)
  ASSERT (istep  > 0)

  !$OMP DO SCHEDULE(dynamic,schedule_chunk)
  do k_a=istart+ishift,iend,istep

    ! One visit per determinant, and the visit produces the complete row:
    ! the alpha/beta block below used to be a pass of its own over k_a,
    ! ahead of the same-spin and diagonal pass, so every row was left
    ! half-recorded at the pass boundary.  Merged, the sections run in the
    ! walk's own order for each row -- alpha/beta block, alpha singles,
    ! alpha doubles, beta singles, beta doubles, diagonal last -- and the
    ! diagonal last is what makes the streaming writer's row guard
    ! (h_store_add, "row changed before its diagonal") unreachable in map
    ! mode by construction: the diagonal that closes a row is the last
    ! hook of the same k_a visit.

    krow = psi_bilinear_matrix_rows(k_a)
    ASSERT (krow <= N_det_alpha_unique)

    kcol = psi_bilinear_matrix_columns(k_a)
    ASSERT (kcol <= N_det_beta_unique)

    tmp_det(1:$N_int,1) = psi_det_alpha_unique(1:$N_int, krow)
    tmp_det(1:$N_int,2) = psi_det_beta_unique (1:$N_int, kcol)

    if (kcol /= kcol_prev) then
      if (compute_singles) then
        call get_all_spin_singles(                    &
            psi_det_beta_unique, idx0,                &
            tmp_det(1,2), N_int, N_det_beta_unique,   &
            singles_bc, n_singles_bc)
      else
        n_singles_bc = 0
        do k8=singles_beta_csc_idx(kcol),singles_beta_csc_idx(kcol+1)-1
          n_singles_bc = n_singles_bc+1
          singles_bc(n_singles_bc) = singles_beta_csc(k8)
        enddo
      endif

    endif
    kcol_prev = kcol

    ! Loop over singly excited beta columns
    ! -------------------------------------

    do i=1,n_singles_bc
      lcol = singles_bc(i)

      tmp_det2(1:$N_int,2) = psi_det_beta_unique(1:$N_int, lcol)

      if (compute_singles) then

        l_a = psi_bilinear_matrix_columns_loc(lcol)
        ASSERT (l_a <= N_det)

        do j=1,psi_bilinear_matrix_columns_loc(lcol+1) - psi_bilinear_matrix_columns_loc(lcol)
          lrow = psi_bilinear_matrix_rows(l_a)
          ASSERT (lrow <= N_det_alpha_unique)

          buffer_lrow(j) = lrow

          ASSERT (l_a <= N_det)
          idx(j) = l_a
          l_a = l_a+1
        enddo

        do j=1,psi_bilinear_matrix_columns_loc(lcol+1) - psi_bilinear_matrix_columns_loc(lcol)
          buffer(1:$N_int,j) = psi_det_alpha_unique(1:$N_int, buffer_lrow(j))  ! hot spot
        enddo
        j = j-1

        call get_all_spin_singles(                &
            buffer, idx, tmp_det(1,1), N_int, j,  &
            singles_a, n_singles_a )

      else

 ! Search for singles

 ! Right boundary
        l_a = psi_bilinear_matrix_columns_loc(lcol+1)-1
        ASSERT (l_a <= N_det)
        do j=1,psi_bilinear_matrix_columns_loc(lcol+1) - psi_bilinear_matrix_columns_loc(lcol)
          lrow = psi_bilinear_matrix_rows(l_a)
          ASSERT (lrow <= N_det_alpha_unique)

          left = singles_alpha_csc_idx(krow)
          right_max = -1_8
          right = singles_alpha_csc_idx(krow+1)
          do while (right-left>0_8)
            k8 = shiftr(right+left,1)
            if (singles_alpha_csc(k8) > lrow) then
              right = k8
            else if (singles_alpha_csc(k8) < lrow) then
              left = k8 + 1_8
            else
              right_max = k8+1_8
              exit
            endif
          enddo
          if (right_max > 0_8) exit
          l_a = l_a-1
        enddo
        if (right_max < 0_8) right_max = singles_alpha_csc_idx(krow)

 ! Search
        n_singles_a = 0
        l_a = psi_bilinear_matrix_columns_loc(lcol)
        ASSERT (l_a <= N_det)

        last_found = singles_alpha_csc_idx(krow)
        do j=1,psi_bilinear_matrix_columns_loc(lcol+1) - psi_bilinear_matrix_columns_loc(lcol)
          lrow = psi_bilinear_matrix_rows(l_a)
          ASSERT (lrow <= N_det_alpha_unique)

          left = last_found
          right = right_max
          do while (right-left>0_8)
            k8 = shiftr(right+left,1)
            if (singles_alpha_csc(k8) > lrow) then
              right = k8
            else if (singles_alpha_csc(k8) < lrow) then
              left = k8 + 1_8
            else
              n_singles_a += 1
              singles_a(n_singles_a) = l_a
              last_found = k8+1_8
              exit
            endif
          enddo
          l_a = l_a+1
        enddo
        j = j-1

      endif

      ! Loop over alpha singles
      ! -----------------------

      double precision :: umax

      do k = 1,n_singles_a,block_size
        umax = 0.d0
        ! Prefetch u_t(:,l_a)
        if (u_is_sparse) then
          do kk=0,min(int(block_size-1,size_t),n_singles_a-k)
            l_a = singles_a(k+kk)
            ASSERT (l_a <= N_det)

            do l=1,N_st
              utl(l,kk+1) = u_t(l,l_a)
              umax = max(umax, dabs(utl(l,kk+1)))
            enddo
          enddo
        else
          do kk=0,min(int(block_size-1,size_t), n_singles_a-k)
            l_a = singles_a(k+kk)
            ASSERT (l_a <= N_det)
            utl(:,kk+1) = u_t(:,l_a)
          enddo
          umax = 1.d0
        endif
        if (umax < 1.d-20 .and. .not.(h_hook_record .or. h_hook_estimate)) cycle

        do kk=0,min(int(block_size-1,size_t), n_singles_a-k)
          l_a = singles_a(k+kk)
          lrow = psi_bilinear_matrix_rows(l_a)
          ASSERT (lrow <= N_det_alpha_unique)
          tmp_det4(1:$N_int,kk+1) = psi_det_alpha_unique(1:$N_int, lrow)
        enddo

        call i_H_j_double_alpha_beta_s2(tmp_det, tmp_det4(1,1), &
            tmp_det2(1:$N_int,2), int($N_int,size_t), hij_block(1), &
            sij_block(1), min(int(block_size,size_t),n_singles_a-k+1))

        do kk=1,min(int(block_size,size_t), n_singles_a-k+1)
          if (h_hook_record) then
            call h_store_add(k_a, singles_a(k+kk-1), hij_block(kk), sij_block(kk))
          else if (h_hook_estimate) then
            call h_store_deg(k_a)
          endif
          do l=1,N_st
            v_t(l,k_a) = v_t(l,k_a) + hij_block(kk) * utl(l,kk)
            s_t(l,k_a) = s_t(l,k_a) + sij_block(kk) * utl(l,kk)
          enddo
        enddo

      enddo

    enddo

    ! Single and double alpha excitations
    ! ===================================

    ! Initial determinant is at k_b in beta-major representation
    ! ----------------------------------------------------------------------

    k_b = psi_bilinear_matrix_order_transp_reverse(k_a)
    ASSERT (k_b <= N_det)

    spindet(1:$N_int) = tmp_det(1:$N_int,1)

    ! Loop inside the beta column to gather all the connected alphas
    lcol = psi_bilinear_matrix_columns(k_a)
    l_a = psi_bilinear_matrix_columns_loc(lcol)

    do i=1,N_det_alpha_unique
      if (l_a > N_det) exit
      lcol = psi_bilinear_matrix_columns(l_a)
      if (lcol /= kcol) exit
      lrow = psi_bilinear_matrix_rows(l_a)
      ASSERT (lrow <= N_det_alpha_unique)

      buffer(1:$N_int,i) = psi_det_alpha_unique(1:$N_int, lrow) ! Hot spot
      idx(i) = l_a
      l_a = l_a+1
    enddo
    i = i-1

    call get_all_spin_singles_and_doubles(    &
        buffer, idx, spindet, int($N_int,size_t), i, &
        singles_a, doubles, n_singles_a, n_doubles )

    ! Compute Hij for all alpha singles
    ! ----------------------------------

    tmp_det2(1:$N_int,2) = psi_det_beta_unique (1:$N_int, kcol)
    do i=1,n_singles_a,block_size
      umax = 0.d0
      ! Prefetch u_t(:,l_a)
      if (u_is_sparse) then
        do kk=0,block_size-1
          if (i+kk > n_singles_a) exit
          l_a = singles_a(i+kk)
          ASSERT (l_a <= N_det)

          do l=1,N_st
            utl(l,kk+1) = u_t(l,l_a)
            umax = max(umax, dabs(utl(l,kk+1)))
          enddo
        enddo
      else
        do kk=0,block_size-1
          if (i+kk > n_singles_a) exit
          l_a = singles_a(i+kk)
          ASSERT (l_a <= N_det)
          utl(:,kk+1) = u_t(:,l_a)
        enddo
        umax = 1.d0
      endif
      if (umax < 1.d-20 .and. .not.(h_hook_record .or. h_hook_estimate)) cycle

      do kk=0,block_size-1
        if (i+kk > n_singles_a) exit
        l_a = singles_a(i+kk)
        lrow = psi_bilinear_matrix_rows(l_a)
        ASSERT (lrow <= N_det_alpha_unique)

        tmp_det2(1:$N_int,1) = psi_det_alpha_unique(1:$N_int, lrow)
        call i_h_j_single_spin( tmp_det, tmp_det2, int($N_int,size_t), 1, hij)
        if (h_hook_record) then
          call h_store_add(k_a, l_a, hij, 0.d0)
        else if (h_hook_estimate) then
          call h_store_deg(k_a)
        endif

        do l=1,N_st
          v_t(l,k_a) = v_t(l,k_a) + hij * utl(l,kk+1)
          ! single => sij = 0
        enddo
      enddo
    enddo


    ! Compute Hij for all alpha doubles
    ! ----------------------------------

    do i=1,n_doubles,block_size
      umax = 0.d0
      ! Prefetch u_t(:,l_a)
      if (u_is_sparse) then
        do kk=0,block_size-1
          if (i+kk > n_doubles) exit
          l_a = doubles(i+kk)
          ASSERT (l_a <= N_det)

          do l=1,N_st
            utl(l,kk+1) = u_t(l,l_a)
            umax = max(umax, dabs(utl(l,kk+1)))
          enddo
        enddo
      else
        do kk=0,block_size-1
          if (i+kk > n_doubles) exit
          l_a = doubles(i+kk)
          ASSERT (l_a <= N_det)
          utl(:,kk+1) = u_t(:,l_a)
        enddo
        umax = 1.d0
      endif
      if (umax < 1.d-20 .and. .not.(h_hook_record .or. h_hook_estimate)) cycle

      do kk=0,block_size-1
        if (i+kk > n_doubles) exit
        l_a = doubles(i+kk)
        lrow = psi_bilinear_matrix_rows(l_a)
        ASSERT (lrow <= N_det_alpha_unique)

        call i_H_j_double_spin(tmp_det(1,1), psi_det_alpha_unique(1,lrow), &
                               int($N_int,size_t), hij)
        if (h_hook_record) then
          call h_store_add(k_a, l_a, hij, 0.d0)
        else if (h_hook_estimate) then
          call h_store_deg(k_a)
        endif
        do l=1,N_st
          v_t(l,k_a) = v_t(l,k_a) + hij * utl(l,kk+1)
          ! same spin => sij = 0
        enddo
      enddo
    enddo


    ! Single and double beta excitations
    ! ==================================

    ! tmp_det is still the row's (alpha, beta) pair from the top of this
    ! visit, and the calls above take it as intent(in): no re-fill here.

    spindet(1:$N_int) = tmp_det(1:$N_int,2)

    ! Initial determinant is at k_b in beta-major representation
    ! -----------------------------------------------------------------------

    k_b = psi_bilinear_matrix_order_transp_reverse(k_a)
    ASSERT (k_b <= N_det)

    ! Loop inside the alpha row to gather all the connected betas
    lrow = psi_bilinear_matrix_transp_rows(k_b)
    l_b = psi_bilinear_matrix_transp_rows_loc(lrow)
    do i=1,N_det_beta_unique
      if (l_b > N_det) exit
      lrow = psi_bilinear_matrix_transp_rows(l_b)
      if (lrow /= krow) exit
      lcol = psi_bilinear_matrix_transp_columns(l_b)
      ASSERT (lcol <= N_det_beta_unique)

      buffer(1:$N_int,i) = psi_det_beta_unique(1:$N_int, lcol)
      idx(i) = l_b
      l_b = l_b+1
    enddo
    i = i-1

    call get_all_spin_singles_and_doubles(   &
        buffer, idx, spindet, int($N_int,size_t), i, &
        singles_b, doubles, n_singles_b, n_doubles )

    ! Compute Hij for all beta singles
    ! ----------------------------------

    tmp_det2(1:$N_int,1) = psi_det_alpha_unique(1:$N_int, krow)
    do i=1,n_singles_b,block_size
      umax = 0.d0
      if (u_is_sparse) then
        do kk=0,block_size-1
          if (i+kk > n_singles_b) exit
          l_b = singles_b(i+kk)
          l_a = psi_bilinear_matrix_transp_order(l_b)
          ASSERT (l_b <= N_det)
          ASSERT (l_a <= N_det)

          do l=1,N_st
            utl(l,kk+1) = u_t(l,l_a)
            umax = max(umax, dabs(utl(l,kk+1)))
          enddo
        enddo
      else
        do kk=0,block_size-1
          if (i+kk > n_singles_b) exit
          l_b = singles_b(i+kk)
          l_a = psi_bilinear_matrix_transp_order(l_b)
          ASSERT (l_b <= N_det)
          ASSERT (l_a <= N_det)
          utl(:,kk+1) = u_t(:,l_a)
        enddo
        umax = 1.d0
      endif
      if (umax < 1.d-20 .and. .not.(h_hook_record .or. h_hook_estimate)) cycle

      do kk=0,block_size-1
        if (i+kk > n_singles_b) exit
        l_b = singles_b(i+kk)
        l_a = psi_bilinear_matrix_transp_order(l_b)
        lcol = psi_bilinear_matrix_transp_columns(l_b)
        ASSERT (lcol <= N_det_beta_unique)

        tmp_det2(1:$N_int,2) = psi_det_beta_unique (1:$N_int, lcol)
        call i_h_j_single_spin( tmp_det, tmp_det2, int($N_int,size_t), 2, hij)
        if (h_hook_record) then
          call h_store_add(k_a, l_a, hij, 0.d0)
        else if (h_hook_estimate) then
          call h_store_deg(k_a)
        endif
        do l=1,N_st
          v_t(l,k_a) = v_t(l,k_a) + hij * utl(l,kk+1)
          ! single => sij = 0
        enddo
      enddo
    enddo

    ! Compute Hij for all beta doubles
    ! ----------------------------------

    do i=1,n_doubles,block_size
      umax = 0.d0
      if (u_is_sparse) then
        do kk=0,block_size-1
          if (i+kk > n_doubles) exit
          l_b = doubles(i+kk)
          l_a = psi_bilinear_matrix_transp_order(l_b)
          ASSERT (l_b <= N_det)
          ASSERT (l_a <= N_det)
          do l=1,N_st
            utl(l,kk+1) = u_t(l,l_a)
            umax = max(umax, dabs(utl(l,kk+1)))
          enddo
        enddo
      else
        do kk=0,block_size-1
          if (i+kk > n_doubles) exit
          l_b = doubles(i+kk)
          l_a = psi_bilinear_matrix_transp_order(l_b)
          ASSERT (l_b <= N_det)
          ASSERT (l_a <= N_det)
          utl(:,kk+1) = u_t(:,l_a)
        enddo
        umax = 1.d0
      endif
      if (umax < 1.d-20 .and. .not.(h_hook_record .or. h_hook_estimate)) cycle

      do kk=0,block_size-1
        if (i+kk > n_doubles) exit
        l_b = doubles(i+kk)
        l_a = psi_bilinear_matrix_transp_order(l_b)
        lcol = psi_bilinear_matrix_transp_columns(l_b)
        ASSERT (lcol <= N_det_beta_unique)

        call i_H_j_double_spin(tmp_det(1,2), psi_det_beta_unique(1,lcol), &
                               int($N_int,size_t), hij)
        if (h_hook_record) then
          call h_store_add(k_a, l_a, hij, 0.d0)
        else if (h_hook_estimate) then
          call h_store_deg(k_a)
        endif

        do l=1,N_st
          v_t(l,k_a) = v_t(l,k_a) + hij * utl(l,kk+1)
          ! same spin => sij = 0
        enddo
      enddo
    enddo


    ! Diagonal contribution
    ! =====================


    ! Initial determinant is at k_a in alpha-major representation
    ! -----------------------------------------------------------------------

    if (u_is_sparse) then
      umax = 0.d0
      do l=1,N_st
        umax = max(umax, dabs(u_t(l,k_a)))
      enddo
    else
      umax = 1.d0
    endif
    ! The row skip must be suppressed while a hook is active: the diagonal
    ! site is what closes a row for the store (h_store_diag), so a skipped
    ! row would leave its block incomplete.
    if (umax < 1.d-20 .and. .not.(h_hook_record .or. h_hook_estimate)) cycle

    krow = psi_bilinear_matrix_rows(k_a)
    ASSERT (krow <= N_det_alpha_unique)

    kcol = psi_bilinear_matrix_columns(k_a)
    ASSERT (kcol <= N_det_beta_unique)

    tmp_det(1:$N_int,1) = psi_det_alpha_unique(1:$N_int, krow)
    tmp_det(1:$N_int,2) = psi_det_beta_unique (1:$N_int, kcol)

    double precision, external :: diag_H_mat_elem, diag_S_mat_elem

    hij = diag_H_mat_elem(tmp_det,int($N_int,size_t))
    sij = diag_S_mat_elem(tmp_det,int($N_int,size_t))
    if (h_hook_record) then
      call h_store_diag(k_a, hij, sij)
    else if (h_hook_estimate) then
      call h_store_deg(k_a)
    endif
    do l=1,N_st
      v_t(l,k_a) = v_t(l,k_a) + hij * u_t(l,k_a)
      s_t(l,k_a) = s_t(l,k_a) + sij * u_t(l,k_a)
    enddo

  end do
  !$OMP END DO
  deallocate(buffer, singles_a, singles_b, singles_bc, doubles, idx, buffer_lrow, utl, &
   tmp_det4, hij_block, sij_block)
  !$OMP END PARALLEL

end

subroutine H_S2_u_0_nstates_openmp_work_$N_int_cholesky(v_t,s_t,u_t,N_st,sze,istart,iend,ishift,istep)
 use sizet
  use bitmasks
  use davidson_apply_stats_mod
  use h_store_mod
  implicit none
  BEGIN_DOC
  ! Computes $v_t = H | u_t \\rangle$ and $s_t = S^2 | u_t\\rangle$
  !
  ! Default should be 1,N_det,0,1
  END_DOC
  integer, intent(in)            :: N_st, ishift, istep
  integer(size_t), intent(in)    :: sze, istart, iend
  double precision, intent(in)   :: u_t(N_st,N_det)
  double precision, intent(inout) :: v_t(N_st,sze), s_t(N_st,sze)

  double precision               :: hij, sij
  integer(size_t)                :: i,j,k
  integer(size_t)                :: l, kk, nzero
  integer(size_t)                :: k_a, k_b, l_a, l_b
  integer                        :: m_a, m_b
  integer                        :: istate
  integer(size_t)                :: krow, kcol
  integer                        :: krow_b, kcol_b
  integer(size_t)                :: lrow, lcol
  integer                        :: mrow, mcol
  integer(bit_kind)              :: spindet($N_int)
  integer(bit_kind)              :: tmp_det($N_int,2)
  integer(bit_kind)              :: tmp_det2($N_int,2)
  integer(bit_kind)              :: tmp_det3($N_int,2)
  integer(bit_kind), allocatable :: tmp_det4(:,:)
  integer(bit_kind), allocatable :: buffer(:,:)
  integer(size_t)                :: n_doubles
  integer(size_t), allocatable   :: doubles(:)
  integer(size_t), allocatable   :: singles_a(:)
  integer(size_t), allocatable   :: singles_b(:)
  integer(size_t), allocatable   :: idx(:), buffer_lrow(:), idx0(:)
  integer(size_t)                :: maxab, n_singles_a, n_singles_b, kcol_prev
  integer*8                      :: k8
  logical                        :: compute_singles
  integer*8                      :: last_found, left, right, right_max
  double precision               :: rss, mem, ratio
  double precision, allocatable  :: utl(:,:)
  integer, parameter             :: block_size=1024
  logical                        :: u_is_sparse
  double precision, allocatable  :: hij_block(:), sij_block(:)

  ! QP_DVDSN_STATS instrumentation (see utils/davidson_apply_stats.f90):
  ! per-thread section brackets and counters; no arithmetic touched.
  double precision               :: st0, st1
  integer                        :: slab_idx, n_slabs_exec, nkk

  integer(size_t)                :: exc(0:2,2,2), i_, j_, k_, l_, iexc_loop
  integer(size_t)                :: m
  double precision               :: phase, phase2
  double precision, allocatable  :: integral(:,:,:,:)
  integer :: norb_block
  integer(size_t) :: isl_end
  integer :: nlist
  integer(size_t) :: count_max

  integer(size_t),allocatable :: count(:)
  integer(size_t),allocatable :: list(:)
!  integer(bit_kind) :: mask($N_int)

  allocate(count(mo_num),list(mo_num))
  do k=1,mo_num
    count(k) = 0
  end do
  do i=1,N_det_alpha_unique
    call bitstring_to_list(psi_det_alpha_unique(:,i),list, &
        nlist,int($N_int,size_t))
    do k=1,nlist
      count( list(k) ) = count( list(k) ) + 1
    enddo
  enddo

  do i=1,N_det_beta_unique
    call bitstring_to_list(psi_det_beta_unique(:,i),list, &
        nlist,int($N_int,size_t))
    do k=1,nlist
      count( list(k) ) = count( list(k) ) + 1
    enddo
  enddo
  count_max = N_det_alpha_unique+N_det_beta_unique

!  do k=1,mo_num
!    print *, k, count( k ) , '/', count_max
!  enddo

!  call resident_memory(rss)
!  mem = dble(singles_beta_csc_size) / 1024.d0**3
!
!  compute_singles = (mem+rss > qp_max_mem)
!
  compute_singles=.True.

  if (.not.compute_singles) then
    provide singles_alpha_csc
    provide singles_alpha_csc_idx
    provide singles_beta_csc
    provide singles_beta_csc_idx
  endif


  maxab = max(N_det_alpha_unique, N_det_beta_unique)+1
  allocate(idx0(maxab))

  do i=1,maxab
    idx0(i) = i
  enddo

  ! Prepare the array of all alpha single excitations
  ! -------------------------------------------------

  norb_block = 8 !mo_num
  allocate (integral(mo_num,mo_num,mo_num,norb_block))

  PROVIDE N_int nthreads_davidson

  ! QP_DVDSN_STATS: open the apply line (no-op unless the env var is set)
  call davidson_apply_stats_begin(int(mo_num,4), int(cholesky_mo_num,4), &
      int(sze,4), nthreads_davidson)

  ! QP_DVDSN_STATS: executed-slab census counter.  It must stay SHARED and
  ! be initialised here, before the region: thread 0 alone increments it
  ! inside the region (single writer) and it is read after the region's
  ! end barrier.  A PRIVATE copy would not survive the region (GOMP 7.5.0
  ! leaves the outer variable uninitialised, which misreported slabs=16
  ! for a 114-MO apply), and an in-region zero write would race with
  ! thread 0's first increment and lose the count.
  n_slabs_exec = 0
  nzero = 1

  !$OMP PARALLEL DEFAULT(NONE) NUM_THREADS(nthreads_davidson)        &
      !$OMP   SHARED(psi_bilinear_matrix_rows, N_det,                &
      !$OMP          psi_bilinear_matrix_columns,                    &
      !$OMP          psi_det_alpha_unique, psi_det_beta_unique,      &
      !$OMP          n_det_alpha_unique, n_det_beta_unique, N_int,   &
      !$OMP          psi_bilinear_matrix_transp_rows,                &
      !$OMP          psi_bilinear_matrix_transp_columns,             &
      !$OMP          psi_bilinear_matrix_transp_order, N_st,         &
      !$OMP          psi_bilinear_matrix_order_transp_reverse,       &
      !$OMP          psi_bilinear_matrix_columns_loc,                &
      !$OMP          psi_bilinear_matrix_transp_rows_loc,            &
      !$OMP          istart, iend, istep, irp_here, v_t, s_t,        &
      !$OMP          ishift, idx0, u_t, maxab, compute_singles,      &
      !$OMP          singles_alpha_csc,singles_alpha_csc_idx,        &
      !$OMP          singles_beta_csc,singles_beta_csc_idx,          &
      !$OMP          integral, count, count_max,            &
      !$OMP          norb_block, n_slabs_exec, mo_num,       &
      !$OMP          mo_integrals_map, h_hook_record,        &
      !$OMP          h_hook_estimate, nzero, irp_is_built)                 &
      !$OMP   PRIVATE(krow, kcol, tmp_det, spindet, k_a, k_b, i, j, k, &
      !$OMP          lcol, lrow, l_a, l_b, utl, kk, u_is_sparse,     &
      !$OMP          buffer, doubles, n_doubles, umax, tmp_det4,     &
      !$OMP          tmp_det2, hij, sij, idx, buffer_lrow, l, kcol_prev,  &
      !$OMP          singles_a, n_singles_a, singles_b, ratio,       &
      !$OMP          n_singles_b, k8, last_found,left,right,right_max, &
      !$OMP          hij_block, sij_block, exc, phase, phase2,       &
      !$OMP          i_, k_, j_, l_, m, iexc_loop, isl_end,   &
      !$OMP          st0, st1, slab_idx, nkk)

  ! Alpha/Beta double excitations
  ! =============================

  allocate( buffer($N_int,maxab),                                    &
      singles_a(maxab),                                              &
      singles_b(maxab),                                              &
      doubles(maxab),                                                &
      idx(maxab), buffer_lrow(maxab), utl(N_st,block_size), &
      tmp_det4($N_int,block_size), hij_block(block_size), sij_block(block_size))

  ! Check if u has multiple zeros
  call wall_time(st0)
  !$OMP DO
  do k=1,N_det
    umax = 0.d0
    do l=1,N_st
      umax = max(umax, dabs(u_t(l,k)))
    enddo
    if (umax < 1.d-20) then
      !$OMP ATOMIC
      nzero = nzero+1
    endif
  enddo
  !$OMP END DO
  call wall_time(st1)
  call davidson_apply_stats_add('uscan', st1-st0)
  u_is_sparse = N_det / nzero < 20  ! 5%

  ASSERT (iend <= N_det)
  ASSERT (istart > 0)
  ASSERT (istep  > 0)

  do iexc_loop = 1, mo_num, norb_block
    isl_end = min(iexc_loop+norb_block-1, mo_num)

    ! Skip MOs that are always unoccupied
    if (maxval( count(iexc_loop:isl_end) ) == 0) cycle

    ! Skip MOs that are always occupied
    if (minval( count(iexc_loop:isl_end) ) == count_max) cycle

    ! QP_DVDSN_STATS: executed-slab census.  All threads write the same
    ! slab_idx (no conflict); only thread 0 counts the slab, and the
    ! counter is read only after the region's end barrier.
    slab_idx = int((iexc_loop-1)/norb_block + 1, 4)
    if (omp_get_thread_num() == 0) n_slabs_exec = n_slabs_exec + 1

    call wall_time(st0)
    !$OMP DO SCHEDULE(static,1) COLLAPSE(2)
    do k=1,mo_num
      do l=iexc_loop,isl_end
        if ( (count(l) == 0).or.(count(l) == count_max).or. &
             (count(k) == 0).or.(count(k) == count_max) ) cycle
        call get_mo_two_e_integrals_ij(k, int(l,size_t), int(mo_num,size_t), &
                                       integral(1,1,k,l-iexc_loop+1), &
                                       mo_integrals_map)
      end do
    end do
    !$OMP END DO
    call wall_time(st1)
    call davidson_apply_stats_add('fill', st1-st0)

    kcol_prev=-1

    call wall_time(st0)
    !$OMP DO SCHEDULE(dynamic,64)
    do k_a=istart+ishift,iend,istep   ! Doubles ab

      krow = psi_bilinear_matrix_rows(k_a)
      ASSERT (krow <= N_det_alpha_unique)

      kcol = psi_bilinear_matrix_columns(k_a)
      ASSERT (kcol <= N_det_beta_unique)

      tmp_det(1:$N_int,1) = psi_det_alpha_unique(1:$N_int, krow)
      call davidson_apply_stats_bytes(int(8*$N_int,8))

      if (kcol /= kcol_prev) then
        tmp_det(1:$N_int,2) = psi_det_beta_unique (1:$N_int, kcol)
        call davidson_apply_stats_bytes(int(8*$N_int,8))
        if (compute_singles) then
          call get_all_spin_singles(                  &
              psi_det_beta_unique, idx0,              &
              tmp_det(1,2), int($N_int,size_t), N_det_beta_unique, &
              singles_b, n_singles_b)
        else
          n_singles_b = 0
          do k8=singles_beta_csc_idx(kcol),singles_beta_csc_idx(kcol+1)-1
            n_singles_b = n_singles_b+1
            singles_b(n_singles_b) = singles_beta_csc(k8)
          enddo
        endif

      endif
      call davidson_apply_stats_kcol(kcol == kcol_prev)
      kcol_prev = kcol



    ! Loop over singly excited beta columns
    ! -------------------------------------
      do i=1,n_singles_b
        lcol = singles_b(i)

        tmp_det2(1:$N_int,2) = psi_det_beta_unique(1:$N_int, lcol)

        call get_single_excitation_spin(tmp_det(1,2), tmp_det2(1,2), &
                                        exc(0,1,2), phase2, int($N_int,size_t))
        j_=exc(1,1,2)
        l_=exc(1,2,2)
        if ((l_ < iexc_loop).or.(l_ >= iexc_loop+norb_block)) cycle

        if (compute_singles) then

          l_a = psi_bilinear_matrix_columns_loc(lcol)
          ASSERT (l_a <= N_det)

          do j=1,psi_bilinear_matrix_columns_loc(lcol+1) - psi_bilinear_matrix_columns_loc(lcol)
            lrow = psi_bilinear_matrix_rows(l_a)
            ASSERT (lrow <= N_det_alpha_unique)

            buffer_lrow(j) = lrow

            ASSERT (l_a <= N_det)
            idx(j) = l_a
            l_a = l_a+1
          enddo

          do j=1,psi_bilinear_matrix_columns_loc(lcol+1) - psi_bilinear_matrix_columns_loc(lcol)
            buffer(1:$N_int,j) = psi_det_alpha_unique(1:$N_int, buffer_lrow(j))  ! hot spot
          enddo
          j = j-1
          call davidson_apply_stats_bytes(int(j,8)*8*$N_int)
          call davidson_apply_stats_col_occ(int(j,4))

          call get_all_spin_singles(               &
              buffer, idx, tmp_det(1,1), N_int, j, &
              singles_a, n_singles_a )
          call davidson_apply_stats_conn('ab_g', int(n_singles_a,4))

        else

   ! Search for singles

   ! Right boundary
          l_a = psi_bilinear_matrix_columns_loc(lcol+1)-1
          ASSERT (l_a <= N_det)
          do j=1,psi_bilinear_matrix_columns_loc(lcol+1) - psi_bilinear_matrix_columns_loc(lcol)
            lrow = psi_bilinear_matrix_rows(l_a)
            ASSERT (lrow <= N_det_alpha_unique)

            left = singles_alpha_csc_idx(krow)
            right_max = -1_8
            right = singles_alpha_csc_idx(krow+1)
            do while (right-left>0_8)
              k8 = shiftr(right+left,1)
              if (singles_alpha_csc(k8) > lrow) then
                right = k8
              else if (singles_alpha_csc(k8) < lrow) then
                left = k8 + 1_8
              else
                right_max = k8+1_8
                exit
              endif
            enddo
            if (right_max > 0_8) exit
            l_a = l_a-1
          enddo
          if (right_max < 0_8) right_max = singles_alpha_csc_idx(krow)

   ! Search
          n_singles_a = 0
          l_a = psi_bilinear_matrix_columns_loc(lcol)
          ASSERT (l_a <= N_det)

          last_found = singles_alpha_csc_idx(krow)
          do j=1,psi_bilinear_matrix_columns_loc(lcol+1) - psi_bilinear_matrix_columns_loc(lcol)
            lrow = psi_bilinear_matrix_rows(l_a)
            ASSERT (lrow <= N_det_alpha_unique)

            left = last_found
            right = right_max
            do while (right-left>0_8)
              k8 = shiftr(right+left,1)
              if (singles_alpha_csc(k8) > lrow) then
                right = k8
              else if (singles_alpha_csc(k8) < lrow) then
                left = k8 + 1_8
              else
                n_singles_a += 1
                singles_a(n_singles_a) = l_a
                last_found = k8+1_8
                exit
              endif
            enddo
            l_a = l_a+1
          enddo
          j = j-1
          call davidson_apply_stats_conn('ab_g', int(n_singles_a,4))

        endif

        ! Loop over alpha singles
        ! -----------------------

        double precision :: umax

        do k = 1,n_singles_a,block_size
          umax = 0.d0
          ! Prefetch u_t(:,l_a)
          if (u_is_sparse) then
            do kk=0,min(int(block_size-1,size_t),n_singles_a-k)
              l_a = singles_a(k+kk)
              ASSERT (l_a <= N_det)

              do l=1,N_st
                utl(l,kk+1) = u_t(l,l_a)
                umax = max(umax, dabs(utl(l,kk+1)))
              enddo
            enddo
          else
            do kk=0,min(int(block_size-1,size_t), n_singles_a-k)
              l_a = singles_a(k+kk)
              ASSERT (l_a <= N_det)
              utl(:,kk+1) = u_t(:,l_a)
            enddo
            umax = 1.d0
          endif
          if (umax < 1.d-20 .and. .not.(h_hook_record .or. h_hook_estimate)) cycle
          call davidson_apply_stats_conn('ab_k', int(min(block_size, n_singles_a-k+1),4))

          do kk=0,min(int(block_size-1,size_t), n_singles_a-k)
            l_a = singles_a(k+kk)
            lrow = psi_bilinear_matrix_rows(l_a)
            ASSERT (lrow <= N_det_alpha_unique)
            tmp_det4(1:$N_int,kk+1) = psi_det_alpha_unique(1:$N_int, lrow)
          enddo


          do m=1,min(int(block_size,size_t), n_singles_a-k+1)
            call get_single_excitation_spin(tmp_det(1,1), tmp_det4(1,m), &
                                            exc(0,1,1), phase, &
                                            int($N_int,size_t))
            i_=exc(1,1,1)
            k_=exc(1,2,1)
            phase = phase*phase2
            sij_block(m) = 0.d0
            if ( (i_ == l_).and.(j_ == k_) ) then
              sij_block(m) =  -phase
            endif
            call davidson_apply_stats_census(int(i_,4), int(j_,4), int(k_,4), slab_idx)
            call davidson_apply_stats_conn('ra', 1)
            hij_block(m) = phase*integral(i_,j_,k_,l_-iexc_loop+1)
            if (h_hook_record) then
              call h_store_add(k_a, singles_a(k+m-1), hij_block(m), sij_block(m))
            else if (h_hook_estimate) then
              call h_store_deg(k_a)
            endif
          enddo

          do kk=1,min(int(block_size,size_t), n_singles_a-k+1)
            do l=1,N_st
              v_t(l,k_a) = v_t(l,k_a) + hij_block(kk) * utl(l,kk)
              s_t(l,k_a) = s_t(l,k_a) + sij_block(kk) * utl(l,kk)
            enddo
          enddo

        enddo

      enddo  ! i

    enddo
    !$OMP END DO
    call wall_time(st1)
    call davidson_apply_stats_add('ab', st1-st0)

    ! Double alpha excitations
    ! ========================

    call wall_time(st0)
    !$OMP DO SCHEDULE(dynamic,64)
    do k_a=istart+ishift,iend,istep ! Doubles a


      ! Initial determinant is at k_a in alpha-major representation
      ! -----------------------------------------------------------------------

      krow = psi_bilinear_matrix_rows(k_a)
      ASSERT (krow <= N_det_alpha_unique)

      kcol = psi_bilinear_matrix_columns(k_a)
      ASSERT (kcol <= N_det_beta_unique)

      tmp_det(1:$N_int,1) = psi_det_alpha_unique(1:$N_int, krow)
      call davidson_apply_stats_bytes(int(8*$N_int,8))
      tmp_det(1:$N_int,2) = psi_det_beta_unique (1:$N_int, kcol)
      call davidson_apply_stats_bytes(int(8*$N_int,8))

      spindet(1:$N_int) = tmp_det(1:$N_int,1)

      ! Initial determinant is at k_b in beta-major representation
      ! ----------------------------------------------------------------------

      k_b = psi_bilinear_matrix_order_transp_reverse(k_a)
      ASSERT (k_b <= N_det)

      ! Loop inside the beta column to gather all the connected alphas
      lcol = psi_bilinear_matrix_columns(k_a)
      l_a = psi_bilinear_matrix_columns_loc(lcol)

      do i=1,N_det_alpha_unique
        if (l_a > N_det) exit
        lcol = psi_bilinear_matrix_columns(l_a)
        if (lcol /= kcol) exit
        lrow = psi_bilinear_matrix_rows(l_a)
        ASSERT (lrow <= N_det_alpha_unique)

        buffer(1:$N_int,i) = psi_det_alpha_unique(1:$N_int, lrow) ! Hot spot
        idx(i) = l_a
        l_a = l_a+1
      enddo
      i = i-1
      call davidson_apply_stats_bytes(int(i,8)*8*$N_int)
      call davidson_apply_stats_col_occ(int(i,4))

      call get_all_spin_doubles( &
          buffer, idx, spindet, N_int, i, &
          doubles, n_doubles )
      call davidson_apply_stats_conn('ss_g', int(n_doubles,4))

      ! Compute Hij for all alpha doubles
      ! ----------------------------------

      do i=1,n_doubles,block_size
        umax = 0.d0
        nkk = 0
        ! Prefetch u_t(:,l_a)
        if (u_is_sparse) then
          do kk=0,min(int(block_size-1,size_t),n_doubles-i)
            l_a = doubles(i+kk)
            ASSERT (l_a <= N_det)

            do l=1,N_st
              utl(l,kk+1) = u_t(l,l_a)
              umax = max(umax, dabs(utl(l,kk+1)))
            enddo
          enddo
        else
          do kk=0,min(int(block_size-1,size_t),n_doubles-i)
            l_a = doubles(i+kk)
            ASSERT (l_a <= N_det)
            utl(:,kk+1) = u_t(:,l_a)
          enddo
          umax = 1.d0
        endif
        if (umax < 1.d-20 .and. .not.(h_hook_record .or. h_hook_estimate)) cycle

        do kk=0,min(int(block_size-1,size_t),n_doubles-i)
          l_a = doubles(i+kk)
          lrow = psi_bilinear_matrix_rows(l_a)
          ASSERT (lrow <= N_det_alpha_unique)

          call get_double_excitation_spin(tmp_det(1,1), &
                                          psi_det_alpha_unique(1,lrow), exc, &
                                          phase, int($N_int,size_t))
          i_=exc(1,1,1)
          j_=exc(2,1,1)
          k_=exc(1,2,1)
          l_=exc(2,2,1)
          if ((j_ < iexc_loop).or.(j_ >= iexc_loop+norb_block)) cycle
          nkk = nkk + 1
          call davidson_apply_stats_census(int(k_,4), int(l_,4), int(i_,4), slab_idx)
          call davidson_apply_stats_census(int(l_,4), int(k_,4), int(i_,4), slab_idx)
          call davidson_apply_stats_conn('rs', 2)

          hij = phase*(integral(k_, l_, i_, j_-iexc_loop+1) - &
                       integral(l_, k_, i_, j_-iexc_loop+1))
          if (h_hook_record) then
            call h_store_add(k_a, l_a, hij, 0.d0)
          else if (h_hook_estimate) then
            call h_store_deg(k_a)
          endif
          do l=1,N_st
            v_t(l,k_a) = v_t(l,k_a) + hij * utl(l,kk+1)
            ! same spin => sij = 0
          enddo
        enddo
        call davidson_apply_stats_conn('ss_k', nkk)
      enddo

      ! Double beta excitations
      ! =======================

      spindet(1:$N_int) = tmp_det(1:$N_int,2)

      ! Initial determinant is at k_b in beta-major representation
      ! -----------------------------------------------------------------------

      ! Loop inside the alpha row to gather all the connected betas
      lrow = psi_bilinear_matrix_transp_rows(k_b)
      l_b = psi_bilinear_matrix_transp_rows_loc(lrow)
      do i=1,N_det_beta_unique
        if (l_b > N_det) exit
        lrow = psi_bilinear_matrix_transp_rows(l_b)
        if (lrow /= krow) exit
        lcol = psi_bilinear_matrix_transp_columns(l_b)
        ASSERT (lcol <= N_det_beta_unique)

        buffer(1:$N_int,i) = psi_det_beta_unique(1:$N_int, lcol)
        idx(i) = l_b
        l_b = l_b+1
      enddo
      i = i-1
      call davidson_apply_stats_bytes(int(i,8)*8*$N_int)

      call get_all_spin_doubles( &
          buffer, idx, spindet, N_int, i,      &
          doubles, n_doubles )
      call davidson_apply_stats_conn('ss_g', int(n_doubles,4))


      ! Compute Hij for all beta doubles
      ! ----------------------------------

      do i=1,n_doubles,block_size
        umax = 0.d0
        nkk = 0
        if (u_is_sparse) then
          do kk=0,min(int(block_size-1,size_t),n_doubles-i)
            l_b = doubles(i+kk)
            l_a = psi_bilinear_matrix_transp_order(l_b)
            ASSERT (l_b <= N_det)
            ASSERT (l_a <= N_det)
            do l=1,N_st
              utl(l,kk+1) = u_t(l,l_a)
              umax = max(umax, dabs(utl(l,kk+1)))
            enddo
          enddo
        else
          do kk=0,min(int(block_size-1,size_t),n_doubles-i)
            l_b = doubles(i+kk)
            l_a = psi_bilinear_matrix_transp_order(l_b)
            ASSERT (l_b <= N_det)
            ASSERT (l_a <= N_det)
            utl(:,kk+1) = u_t(:,l_a)
          enddo
          umax = 1.d0
        endif
        if (umax < 1.d-20 .and. .not.(h_hook_record .or. h_hook_estimate)) cycle

        do kk=0,min(int(block_size-1,size_t),n_doubles-i)
          l_b = doubles(i+kk)
          l_a = psi_bilinear_matrix_transp_order(l_b)
          lcol = psi_bilinear_matrix_transp_columns(l_b)
          ASSERT (lcol <= N_det_beta_unique)

          call get_double_excitation_spin(tmp_det(1,2), &
                                          psi_det_beta_unique(1,lcol), exc, &
                                          phase, int($N_int,size_t))
          i_=exc(1,1,1)
          j_=exc(2,1,1)
          k_=exc(1,2,1)
          l_=exc(2,2,1)
          if ((j_ < iexc_loop).or.(j_ >= iexc_loop+norb_block)) cycle
          nkk = nkk + 1
          call davidson_apply_stats_census(int(k_,4), int(l_,4), int(i_,4), slab_idx)
          call davidson_apply_stats_census(int(l_,4), int(k_,4), int(i_,4), slab_idx)
          call davidson_apply_stats_conn('rs', 2)

          hij = phase*(integral(k_, l_, i_, j_-iexc_loop+1) - &
                       integral(l_, k_, i_, j_-iexc_loop+1))
          if (h_hook_record) then
            call h_store_add(k_a, l_a, hij, 0.d0)
          else if (h_hook_estimate) then
            call h_store_deg(k_a)
          endif

          do l=1,N_st
            v_t(l,k_a) = v_t(l,k_a) + hij * utl(l,kk+1)
            ! same spin => sij = 0
          enddo
        enddo
        call davidson_apply_stats_conn('ss_k', nkk)
      enddo

    end do
    !$OMP END DO
    call wall_time(st1)
    call davidson_apply_stats_add('ss', st1-st0)

  end do  ! iexc_loop

  call wall_time(st0)
  !$OMP DO SCHEDULE(dynamic,64)
  do k_a=istart+ishift,iend,istep ! Singles a

    ! Single alpha excitations
    ! ========================


    ! Initial determinant is at k_a in alpha-major representation
    ! -----------------------------------------------------------------------

    krow = psi_bilinear_matrix_rows(k_a)
    ASSERT (krow <= N_det_alpha_unique)

    kcol = psi_bilinear_matrix_columns(k_a)
    ASSERT (kcol <= N_det_beta_unique)

    tmp_det(1:$N_int,1) = psi_det_alpha_unique(1:$N_int, krow)
    call davidson_apply_stats_bytes(int(8*$N_int,8))
    tmp_det(1:$N_int,2) = psi_det_beta_unique (1:$N_int, kcol)
    call davidson_apply_stats_bytes(int(8*$N_int,8))

    ! Initial determinant is at k_b in beta-major representation
    ! ----------------------------------------------------------------------

    k_b = psi_bilinear_matrix_order_transp_reverse(k_a)
    ASSERT (k_b <= N_det)

    spindet(1:$N_int) = tmp_det(1:$N_int,1)

    ! Loop inside the beta column to gather all the connected alphas
    lcol = psi_bilinear_matrix_columns(k_a)
    l_a = psi_bilinear_matrix_columns_loc(lcol)

    do i=1,N_det_alpha_unique
      if (l_a > N_det) exit
      lcol = psi_bilinear_matrix_columns(l_a)
      if (lcol /= kcol) exit
      lrow = psi_bilinear_matrix_rows(l_a)
      ASSERT (lrow <= N_det_alpha_unique)

      buffer(1:$N_int,i) = psi_det_alpha_unique(1:$N_int, lrow) ! Hot spot
      idx(i) = l_a
      l_a = l_a+1
    enddo
    i = i-1
    call davidson_apply_stats_bytes(int(i,8)*8*$N_int)
    call davidson_apply_stats_col_occ(int(i,4))

    call get_all_spin_singles(  &
        buffer, idx, spindet, N_int, i,       &
        singles_a, n_singles_a)
    call davidson_apply_stats_conn('sd_g', int(n_singles_a,4))

    ! Compute Hij for all alpha singles
    ! ----------------------------------

    tmp_det2(1:$N_int,2) = psi_det_beta_unique (1:$N_int, kcol)

    do i=1,n_singles_a,block_size
      umax = 0.d0
      ! Prefetch u_t(:,l_a)
      if (u_is_sparse) then
        do kk=0,min(int(block_size-1,size_t),n_singles_a-i)
          l_a = singles_a(i+kk)
          ASSERT (l_a <= N_det)

          do l=1,N_st
            utl(l,kk+1) = u_t(l,l_a)
            umax = max(umax, dabs(utl(l,kk+1)))
          enddo
        enddo
      else
        do kk=0,min(int(block_size-1,size_t),n_singles_a-i)
          l_a = singles_a(i+kk)
          ASSERT (l_a <= N_det)
          utl(:,kk+1) = u_t(:,l_a)
        enddo
        umax = 1.d0
      endif
      if (umax < 1.d-20 .and. .not.(h_hook_record .or. h_hook_estimate)) cycle
      call davidson_apply_stats_conn('sd_k', int(min(block_size, n_singles_a-i+1),4))

      do kk=0,min(int(block_size-1,size_t),n_singles_a-i)
        l_a = singles_a(i+kk)
        lrow = psi_bilinear_matrix_rows(l_a)
        ASSERT (lrow <= N_det_alpha_unique)

        tmp_det2(1:$N_int,1) = psi_det_alpha_unique(1:$N_int, lrow)
        call i_h_j_single_spin( tmp_det, tmp_det2, int($N_int,size_t), 1, hij)
        if (h_hook_record) then
          call h_store_add(k_a, l_a, hij, 0.d0)
        else if (h_hook_estimate) then
          call h_store_deg(k_a)
        endif

        do l=1,N_st
          v_t(l,k_a) = v_t(l,k_a) + hij * utl(l,kk+1)
          ! single => sij = 0
        enddo
      enddo
    enddo


    ! Single beta excitations
    ! =======================

     spindet(1:$N_int) = tmp_det(1:$N_int,2)

    ! Initial determinant is at k_b in beta-major representation
    ! -----------------------------------------------------------------------

    k_b = psi_bilinear_matrix_order_transp_reverse(k_a)
    ASSERT (k_b <= N_det)

    ! Loop inside the alpha row to gather all the connected betas
    lrow = psi_bilinear_matrix_transp_rows(k_b)
    l_b = psi_bilinear_matrix_transp_rows_loc(lrow)
    do i=1,N_det_beta_unique
      if (l_b > N_det) exit
      lrow = psi_bilinear_matrix_transp_rows(l_b)
      if (lrow /= krow) exit
      lcol = psi_bilinear_matrix_transp_columns(l_b)
      ASSERT (lcol <= N_det_beta_unique)

      buffer(1:$N_int,i) = psi_det_beta_unique(1:$N_int, lcol)
      idx(i) = l_b
      l_b = l_b+1
    enddo
    i = i-1
    call davidson_apply_stats_bytes(int(i,8)*8*$N_int)

    call get_all_spin_singles(  &
        buffer, idx, spindet, N_int, i,       &
        singles_b, n_singles_b)
    call davidson_apply_stats_conn('sd_g', int(n_singles_b,4))

    tmp_det2(1:$N_int,1) = psi_det_alpha_unique(1:$N_int, krow)

    ! Compute Hij for all beta singles
    ! ----------------------------------

    do i=1,n_singles_b,block_size
      umax = 0.d0
      if (u_is_sparse) then
        do kk=0,min(int(block_size-1,size_t),n_singles_b-i)
          l_b = singles_b(i+kk)
          l_a = psi_bilinear_matrix_transp_order(l_b)
          ASSERT (l_b <= N_det)
          ASSERT (l_a <= N_det)

          do l=1,N_st
            utl(l,kk+1) = u_t(l,l_a)
            umax = max(umax, dabs(utl(l,kk+1)))
          enddo
        enddo
      else
        do kk=0,min(int(block_size-1,size_t),n_singles_b-i)
          l_b = singles_b(i+kk)
          l_a = psi_bilinear_matrix_transp_order(l_b)
          ASSERT (l_b <= N_det)
          ASSERT (l_a <= N_det)
          utl(:,kk+1) = u_t(:,l_a)
        enddo
        umax = 1.d0
      endif
      if (umax < 1.d-20 .and. .not.(h_hook_record .or. h_hook_estimate)) cycle
      call davidson_apply_stats_conn('sd_k', int(min(block_size, n_singles_b-i+1),4))

      do kk=0,min(int(block_size-1,size_t),n_singles_b-i)
        l_b = singles_b(i+kk)
        l_a = psi_bilinear_matrix_transp_order(l_b)
        lcol = psi_bilinear_matrix_transp_columns(l_b)
        ASSERT (lcol <= N_det_beta_unique)

        tmp_det2(1:$N_int,2) = psi_det_beta_unique (1:$N_int, lcol)
        call i_h_j_single_spin( tmp_det, tmp_det2, int($N_int,size_t), 2, hij)
        if (h_hook_record) then
          call h_store_add(k_a, l_a, hij, 0.d0)
        else if (h_hook_estimate) then
          call h_store_deg(k_a)
        endif
        do l=1,N_st
          v_t(l,k_a) = v_t(l,k_a) + hij * utl(l,kk+1)
          ! single => sij = 0
        enddo
      enddo
    enddo


    ! Diagonal contribution
    ! =====================


    ! Initial determinant is at k_a in alpha-major representation
    ! -----------------------------------------------------------------------

    krow = psi_bilinear_matrix_rows(k_a)
    ASSERT (krow <= N_det_alpha_unique)

    kcol = psi_bilinear_matrix_columns(k_a)
    ASSERT (kcol <= N_det_beta_unique)

    tmp_det(1:$N_int,1) = psi_det_alpha_unique(1:$N_int, krow)
    tmp_det(1:$N_int,2) = psi_det_beta_unique (1:$N_int, kcol)

    double precision, external :: diag_H_mat_elem, diag_S_mat_elem

    hij = diag_H_mat_elem(tmp_det,int($N_int,size_t))
    sij = diag_S_mat_elem(tmp_det,int($N_int,size_t))
    if (h_hook_record) then
      call h_store_diag(k_a, hij, sij)
    else if (h_hook_estimate) then
      call h_store_deg(k_a)
    endif
    do l=1,N_st
      v_t(l,k_a) = v_t(l,k_a) + hij * u_t(l,k_a)
      s_t(l,k_a) = s_t(l,k_a) + sij * u_t(l,k_a)
    enddo

  end do
  !$OMP END DO
  call wall_time(st1)
  call davidson_apply_stats_add('sd', st1-st0)

  deallocate(buffer, singles_a, singles_b, doubles, idx, buffer_lrow, utl, &
   tmp_det4, hij_block, sij_block)

  !$OMP END PARALLEL

  ! QP_DVDSN_STATS: close the apply line (prints unless a Davidson
  ! driver is active, in which case the driver prints it)
  call davidson_apply_stats_end_work(n_slabs_exec)

  deallocate(integral)

end

subroutine H_S2_u_0_nstates_openmp_work_$N_int_gather(v_t,s_t,u_t,N_st,sze,istart,iend,ishift,istep)
 use sizet
  use bitmasks
  use h_store_mod
  implicit none
  BEGIN_DOC
  ! Cholesky BUILD apply: $v_t = H|u_t\rangle$ and $s_t = S^2|u_t\rangle$
  ! computed as a row-complete GATHER, one finished row per determinant
  ! for the streaming writer of h_store.
  !
  ! Same four connection families and the same elements as the Cholesky
  ! walk ($N_int_cholesky), but each row's own connections are enumerated
  ! once, from the row itself, so the row is final when the visit ends and
  ! the writer never has to hold an accumulator proportional to nnz:
  !
  !   alpha/beta doubles  row-batched i_H_j_double_alpha_beta_s2 over the
  !                       alpha partners of one beta column; it returns
  !                       both H and S^2 (the mutual-exchange term)
  !   alpha singles      i_H_j_single_spin, spin 1
  !   alpha doubles      i_H_j_double_spin on the alpha spin keys
  !   beta singles       i_H_j_single_spin, spin 2
  !   beta doubles       i_H_j_double_spin on the beta spin keys
  !   diagonal           diag_H_mat_elem / diag_S_mat_elem, emitted last
  !
  ! The order above is the order the merged map body uses and the order
  ! the stored row documents; the diagonal is last, which is what closes
  ! the row at the writer (h_store_diag -> h_store_flush_row).
  !
  ! Rows are visited over blocks of BLK_ROWS rows, block-parallel, in
  ! determinant order inside a block.  The order is required: the beta
  ! single-excitation list comes from one get_all_spin_singles over the
  ! whole beta space, amortised by keeping the previous beta column
  ! (kcol_prev) -- once per column instead of once per row.  It is also
  ! what makes the writer's window nthreads blocks wide instead of
  ! thousands: a thread owns one block at a time.
  !
  ! Cost: ~2 walk applies per build at one thread (the same-spin families
  ! pay one or two ddot(cholesky_mo_num) per element where the walk reads
  ! a slab-resident array), paid once per determinant space; the replays
  ! that follow are unaffected.  Memory: the row buffers per thread, plus
  ! what the writer holds (open blocks x block), never O(nnz).
  END_DOC
  integer, intent(in)            :: N_st, ishift, istep
  integer(size_t), intent(in)    :: sze, istart, iend
  double precision, intent(in)   :: u_t(N_st,N_det)
  double precision, intent(inout) :: v_t(N_st,sze), s_t(N_st,sze)

  double precision               :: hij, sij
  double precision, external     :: diag_H_mat_elem, diag_S_mat_elem
  integer(size_t)                :: i, j, m, k_a, k_b, l_a, l_b
  integer(size_t)                :: krow, kcol, lrow, lcol, n_b
  integer(size_t)                :: n_singles_a, n_singles_b, n_doubles
  integer(size_t)                :: kcol_prev
  integer(size_t)                :: b, r0, r1, nblk
  integer                        :: istate
  integer(bit_kind)              :: tmp_det($N_int,2)
  integer(bit_kind)              :: tmp_det2($N_int,2)
  integer(bit_kind), allocatable :: buffer(:,:), apart(:,:)
  integer(size_t), allocatable   :: idx(:), idx0(:)
  integer(size_t), allocatable   :: singles_a(:), singles_b(:), doubles(:)
  ! Beta-column singles of the alpha/beta section, kept apart from
  ! singles_b: the beta same-spin section of the SAME visit overwrites
  ! singles_b, and the next row's alpha/beta section would then reuse it
  ! -- the kcol_prev guard only says "same beta column", not "same list".
  ! Same array, same reason, as the merged map body.
  integer(size_t), allocatable   :: singles_bc(:)
  integer(size_t)                :: n_singles_bc
  double precision, allocatable  :: hij_ab(:), s2_ab(:)
  integer(size_t)                :: maxab

  PROVIDE N_int all_mo_integrals nthreads_davidson

  ! Every row's diagonal must reach the writer: it is the hook that
  ! flushes the row and, for the last row of a block, retires it.  A
  ! partial range would leave open blocks and the file is then refused,
  ! so refuse the range here instead of writing a table nobody can read.
  if (istart+ishift /= 1_size_t .or. iend /= N_det .or. istep /= 1_size_t) then
     write(6,'(A,I0,A,I0,A,I0)') 'store_h: ASSERT failed: the Cholesky '// &
          'gather needs the full range 1..N_det, got istart+ishift=', &
          istart+ishift, ' iend=', iend, ' istep=', istep
     stop 1
  endif

  nblk = (N_det + int(BLK_ROWS,8) - 1_8)/int(BLK_ROWS,8)
  ! Candidate buffers: one spin space at most, plus one.
  maxab = max(N_det_alpha_unique, N_det_beta_unique) + 1

  !$OMP PARALLEL DEFAULT(SHARED) NUM_THREADS(nthreads_davidson)         &
      !$OMP   SHARED(N_st, N_det, nblk, maxab, u_t, v_t, s_t)           &
      !$OMP   PRIVATE(i, j, m, k_a, k_b, l_a, l_b, krow, kcol, lrow,    &
      !$OMP           lcol, n_b, n_singles_a, n_singles_b,             &
      !$OMP           n_doubles, kcol_prev, b, r0, r1, istate, hij, sij, &
      !$OMP           tmp_det, tmp_det2, buffer, apart, idx, idx0,      &
      !$OMP           singles_a, singles_b, singles_bc, n_singles_bc,   &
      !$OMP           doubles, hij_ab, s2_ab)

  allocate(buffer($N_int,maxab), apart($N_int,maxab), idx(maxab), idx0(maxab), &
      singles_a(maxab), singles_b(maxab), singles_bc(maxab), doubles(maxab), &
      hij_ab(maxab), s2_ab(maxab))
  do i = 1, maxab
     idx0(i) = i
  enddo
  kcol_prev = -1

  !$OMP DO SCHEDULE(dynamic,1)
  do b = 1, nblk
    r0 = int(b - 1, 8)*int(BLK_ROWS, 8) + 1_8
    r1 = min(int(b, 8)*int(BLK_ROWS, 8), N_det)

    do k_a = r0, r1

      krow = psi_bilinear_matrix_rows(k_a)
      ASSERT (krow <= N_det_alpha_unique)

      kcol = psi_bilinear_matrix_columns(k_a)
      ASSERT (kcol <= N_det_beta_unique)

      tmp_det(1:$N_int,1) = psi_det_alpha_unique(1:$N_int, krow)
      tmp_det(1:$N_int,2) = psi_det_beta_unique (1:$N_int, kcol)

      ! Alpha/Beta doubles
      ! ==================
      ! Candidate beta columns: the single excitations of this row's beta
      ! determinant, one scan of the beta space per column (kcol_prev).
      if (kcol /= kcol_prev) then
        call get_all_spin_singles(                     &
            psi_det_beta_unique, idx0,                 &
            tmp_det(1,2), int($N_int,size_t), N_det_beta_unique, &
            singles_bc, n_singles_bc)
      endif
      kcol_prev = kcol

      do i = 1, n_singles_bc
        lcol = singles_bc(i)
        tmp_det2(1:$N_int,2) = psi_det_beta_unique(1:$N_int, lcol)

        ! Alpha partners of the column that are single excitations of krow
        l_a = psi_bilinear_matrix_columns_loc(lcol)
        ASSERT (l_a <= N_det)
        n_b = 0
        do j = 1, psi_bilinear_matrix_columns_loc(lcol+1) - &
                  psi_bilinear_matrix_columns_loc(lcol)
          lrow = psi_bilinear_matrix_rows(l_a)
          ASSERT (lrow <= N_det_alpha_unique)
          buffer(1:$N_int,j) = psi_det_alpha_unique(1:$N_int, lrow)
          idx(j) = l_a
          l_a = l_a + 1
          n_b = n_b + 1
        enddo

        n_singles_a = 0
        if (n_b > 0) then
          call get_all_spin_singles(                   &
              buffer, idx, tmp_det(1,1), int($N_int,size_t), n_b, &
              singles_a, n_singles_a)
        endif

        ! One row-batched element call for the whole column: H and S^2.
        do m = 1, n_singles_a
          l_a = singles_a(m)
          lrow = psi_bilinear_matrix_rows(l_a)
          apart(1:$N_int,m) = psi_det_alpha_unique(1:$N_int, lrow)
        enddo
        if (n_singles_a > 0) then
          call i_H_j_double_alpha_beta_s2(tmp_det, apart, tmp_det2(1,2), &
              int($N_int,size_t), hij_ab, s2_ab, n_singles_a)
        endif
        do m = 1, n_singles_a
          l_a = singles_a(m)
          hij = hij_ab(m)
          sij = s2_ab(m)
          call h_store_add(k_a, l_a, hij, sij)
          do istate = 1, N_st
            v_t(istate,k_a) = v_t(istate,k_a) + hij*u_t(istate,l_a)
            s_t(istate,k_a) = s_t(istate,k_a) + sij*u_t(istate,l_a)
          enddo
        enddo
      enddo

      ! Same-spin alpha: singles then doubles
      ! =====================================
      ! Candidates: the alpha determinants of this row's own beta column.
      l_a = psi_bilinear_matrix_columns_loc(kcol)
      ASSERT (l_a <= N_det)
      n_b = 0
      do i = 1, N_det_alpha_unique
        if (l_a > N_det) exit
        if (psi_bilinear_matrix_columns(l_a) /= kcol) exit
        lrow = psi_bilinear_matrix_rows(l_a)
        ASSERT (lrow <= N_det_alpha_unique)
        buffer(1:$N_int,i) = psi_det_alpha_unique(1:$N_int, lrow)
        idx(i) = l_a
        l_a = l_a + 1
        n_b = n_b + 1
      enddo

      n_singles_a = 0
      n_doubles = 0
      if (n_b > 0) then
        call get_all_spin_singles(                     &
            buffer, idx, tmp_det(1,1), int($N_int,size_t), n_b, &
            singles_a, n_singles_a)
        call get_all_spin_doubles(                     &
            buffer, idx, tmp_det(1,1), int($N_int,size_t), n_b, &
            doubles, n_doubles)
      endif

      tmp_det2(1:$N_int,2) = tmp_det(1:$N_int,2)
      do m = 1, n_singles_a
        l_a = singles_a(m)
        lrow = psi_bilinear_matrix_rows(l_a)
        tmp_det2(1:$N_int,1) = psi_det_alpha_unique(1:$N_int, lrow)
        call i_h_j_single_spin(tmp_det, tmp_det2, int($N_int,size_t), 1, hij)
        call h_store_add(k_a, l_a, hij, 0.d0)
        do istate = 1, N_st
          v_t(istate,k_a) = v_t(istate,k_a) + hij*u_t(istate,l_a)
        enddo
      enddo

      do m = 1, n_doubles
        l_a = doubles(m)
        lrow = psi_bilinear_matrix_rows(l_a)
        call i_H_j_double_spin(tmp_det(1,1), psi_det_alpha_unique(1,lrow), &
            int($N_int,size_t), hij)
        call h_store_add(k_a, l_a, hij, 0.d0)
        do istate = 1, N_st
          v_t(istate,k_a) = v_t(istate,k_a) + hij*u_t(istate,l_a)
        enddo
      enddo

      ! Same-spin beta: singles then doubles
      ! ====================================
      ! Candidates: the beta determinants of this row's own alpha row, in
      ! the transposed bilinear structure.
      k_b = psi_bilinear_matrix_order_transp_reverse(k_a)
      ASSERT (k_b <= N_det)
      lrow = psi_bilinear_matrix_transp_rows(k_b)
      l_b = psi_bilinear_matrix_transp_rows_loc(lrow)
      n_b = 0
      do i = 1, N_det_beta_unique
        if (l_b > N_det) exit
        if (psi_bilinear_matrix_transp_rows(l_b) /= krow) exit
        lcol = psi_bilinear_matrix_transp_columns(l_b)
        ASSERT (lcol <= N_det_beta_unique)
        buffer(1:$N_int,i) = psi_det_beta_unique(1:$N_int, lcol)
        idx(i) = l_b
        l_b = l_b + 1
        n_b = n_b + 1
      enddo

      n_singles_b = 0
      n_doubles = 0
      if (n_b > 0) then
        call get_all_spin_singles(                     &
            buffer, idx, tmp_det(1,2), int($N_int,size_t), n_b, &
            singles_b, n_singles_b)
        call get_all_spin_doubles(                     &
            buffer, idx, tmp_det(1,2), int($N_int,size_t), n_b, &
            doubles, n_doubles)
      endif

      tmp_det2(1:$N_int,1) = tmp_det(1:$N_int,1)
      do m = 1, n_singles_b
        l_b = singles_b(m)
        l_a = psi_bilinear_matrix_transp_order(l_b)
        ASSERT (l_a <= N_det)
        lcol = psi_bilinear_matrix_transp_columns(l_b)
        tmp_det2(1:$N_int,2) = psi_det_beta_unique(1:$N_int, lcol)
        call i_h_j_single_spin(tmp_det, tmp_det2, int($N_int,size_t), 2, hij)
        call h_store_add(k_a, l_a, hij, 0.d0)
        do istate = 1, N_st
          v_t(istate,k_a) = v_t(istate,k_a) + hij*u_t(istate,l_a)
        enddo
      enddo

      do m = 1, n_doubles
        l_b = doubles(m)
        l_a = psi_bilinear_matrix_transp_order(l_b)
        ASSERT (l_a <= N_det)
        lcol = psi_bilinear_matrix_transp_columns(l_b)
        call i_H_j_double_spin(tmp_det(1,2), psi_det_beta_unique(1,lcol), &
            int($N_int,size_t), hij)
        call h_store_add(k_a, l_a, hij, 0.d0)
        do istate = 1, N_st
          v_t(istate,k_a) = v_t(istate,k_a) + hij*u_t(istate,l_a)
        enddo
      enddo

      ! Diagonal
      ! ========
      ! Emitted last: it is the hook that closes the row at the writer.
      hij = diag_H_mat_elem(tmp_det, int($N_int,size_t))
      sij = diag_S_mat_elem(tmp_det, int($N_int,size_t))
      call h_store_diag(k_a, hij, sij)
      do istate = 1, N_st
        v_t(istate,k_a) = v_t(istate,k_a) + hij*u_t(istate,k_a)
        s_t(istate,k_a) = s_t(istate,k_a) + sij*u_t(istate,k_a)
      enddo

    enddo
  enddo
  !$OMP END DO
  deallocate(buffer, apart, idx, idx0, singles_a, singles_b, singles_bc, &
      doubles, hij_ab, s2_ab)
  !$OMP END PARALLEL

end

SUBST [ N_int ]

1;;
2;;
3;;
4;;
N_int;;

END_TEMPLATE


