use sizet

! ---

 BEGIN_PROVIDER [double precision, int2_grad1_u12_ao_num       , (ao_num,ao_num,n_points_final_grid,3)]
&BEGIN_PROVIDER [double precision, int2_grad1_u12_square_ao_num, (ao_num,ao_num,n_points_final_grid)  ]

  BEGIN_DOC
  !
  ! int2_grad1_u12_ao_num(i,j,ipoint,:) = \int dr2 [\grad_r1 J(r1,r2)] \phi_i(r2) \phi_j(r2) 
  !
  ! int2_grad1_u12_square_ao_num = -(1/2) x int dr2 chi_l(r2) chi_j(r2) [grad_1 u(r1,r2)]^2
  !
  END_DOC

  implicit none
  integer                       :: m
  integer(size_t)               :: ipoint
  integer(size_t)               :: n_blocks, n_this
  integer(size_t)               :: i_blocks, ii, jj, n_j, n_r2
  integer(size_t), external     :: tc_grid_block_size
  double precision              :: beta
  double precision              :: time0, time1
  integer(size_t)               :: n_ij, ao2
  double precision, allocatable :: tmp(:,:)
  double precision, allocatable :: tmp_grad1_u12(:,:,:), tmp_grad1_u12_squared(:,:)

  print*, ' providing int2_grad1_u12_ao_num & int2_grad1_u12_square_ao_num ...'
  call wall_time(time0)

  PROVIDE final_weight_at_r_vector_extra aos_in_r_array_extra

  ! r2 is treated by blocks of points, to limit the size of tmp
  n_r2 = min(2048_size_t, n_points_extra_final_grid)
  if (j2e_type == 'Qmckl') n_r2 = n_points_extra_final_grid ! few r1 per block
  ! only the pairs i <= j are computed: the integrals are symmetric in i,j
  ao2  = int(ao_num,size_t)*ao_num
  n_ij = int(ao_num,size_t)*(ao_num + 1)/2
  allocate(tmp(n_r2,n_ij))
  call ao_products_extra_grid(1_size_t, n_r2, n_r2, tmp)

  if (j2e_type == 'Qmckl') then
    ! Bound the number of electron pairs held by the QMCkl context.
    n_blocks = min(32_size_t, n_points_final_grid)
  else
    n_blocks = tc_grid_block_size(4_size_t)
  endif

  call write_int(6, int(n_blocks, 4), 'Size of the blocks')
  allocate(tmp_grad1_u12(n_points_extra_final_grid,n_blocks,3))
  allocate(tmp_grad1_u12_squared(n_points_extra_final_grid,n_blocks))

  do ii = 1, n_points_final_grid, n_blocks
    n_this = min(n_blocks, n_points_final_grid - ii + 1)
    if (j2e_type == 'Qmckl') then
      call get_grad1_u12_withsq_qmckl_block(ii, n_this, n_points_extra_final_grid, &
          tmp_grad1_u12(1,1,1), tmp_grad1_u12(1,1,2), tmp_grad1_u12(1,1,3), &
          tmp_grad1_u12_squared(1,1))
    else
      !$OMP PARALLEL DO DEFAULT(NONE) PRIVATE(i_blocks,ipoint) &
      !$OMP SHARED(ii,n_this,n_points_extra_final_grid,tmp_grad1_u12,tmp_grad1_u12_squared)
      do i_blocks = 1, n_this
        ipoint = ii + i_blocks - 1
        call get_grad1_u12_withsq_r1_seq(ipoint, n_points_extra_final_grid, &
            tmp_grad1_u12(1,i_blocks,1), tmp_grad1_u12(1,i_blocks,2), &
            tmp_grad1_u12(1,i_blocks,3), tmp_grad1_u12_squared(1,i_blocks))
      enddo
      !$OMP END PARALLEL DO
    endif

    ! Use both results before reusing the pair-grid workspace for the next block.
    do jj = 1, n_points_extra_final_grid, n_r2
      n_j = min(n_r2, n_points_extra_final_grid - jj + 1)
      if (n_r2 < n_points_extra_final_grid) then
        call ao_products_extra_grid(jj, n_j, n_r2, tmp)
      endif
      beta = 1.d0
      if (jj == 1) beta = 0.d0
      do m = 1, 3
        call dgemm('T','N',int(n_ij,4),int(n_this,4),int(n_j,4),1.d0, &
            tmp,int(n_r2,4),tmp_grad1_u12(jj,1,m),int(n_points_extra_final_grid,4), &
            beta,int2_grad1_u12_ao_num(1,1,ii,m),int(ao2,4))
      enddo
      call dgemm('T','N',int(n_ij,4),int(n_this,4),int(n_j,4),-0.5d0, &
          tmp,int(n_r2,4),tmp_grad1_u12_squared(jj,1),int(n_points_extra_final_grid,4), &
          beta,int2_grad1_u12_square_ao_num(1,1,ii),int(ao2,4))
    enddo
    do m = 1, 3
      call ao_pairs_to_square(n_this, int2_grad1_u12_ao_num(1,1,ii,m))
    enddo
    call ao_pairs_to_square(n_this, int2_grad1_u12_square_ao_num(1,1,ii))
  enddo

  deallocate(tmp_grad1_u12, tmp_grad1_u12_squared)
  deallocate(tmp)

  call wall_time(time1)
  print*, ' wall time for int2_grad1_u12_ao_num & int2_grad1_u12_square_ao_num = (min)', (time1-time0) / 60.d0
  call print_memory_usage()

END_PROVIDER

! ---

 BEGIN_PROVIDER [double precision, int2_grad1_u12_ao_num_1shot       , (ao_num,ao_num,n_points_final_grid,3)]
&BEGIN_PROVIDER [double precision, int2_grad1_u12_square_ao_num_1shot, (ao_num,ao_num,n_points_final_grid)  ]

  BEGIN_DOC
  !
  ! int2_grad1_u12_ao_num_1shot(i,j,ipoint,:) = \int dr2 [\grad_r1 J(r1,r2)] \phi_i(r2) \phi_j(r2) 
  !
  ! int2_grad1_u12_square_ao_num_1shot = -(1/2) x int dr2 chi_l(r2) chi_j(r2) [grad_1 u(r1,r2)]^2
  !
  END_DOC

  implicit none
  integer                       :: m
  integer(size_t)               :: jj, n_j, n_r2
  double precision              :: beta
  integer(size_t)               :: n_ij, ao2
  double precision              :: time0, time1
  double precision, allocatable :: tmp(:,:)

  print*, ' providing int2_grad1_u12_ao_num_1shot & int2_grad1_u12_square_ao_num_1shot ...'
  call wall_time(time0)

  PROVIDE final_weight_at_r_vector_extra aos_in_r_array_extra
  PROVIDE grad1_u12_num grad1_u12_squared_num

  ! r2 is treated by blocks of points, to limit the size of tmp
  n_r2 = min(2048_size_t, n_points_extra_final_grid)
  ! only the pairs i <= j are computed: the integrals are symmetric in i,j
  ao2  = int(ao_num,size_t)*ao_num
  n_ij = int(ao_num,size_t)*(ao_num + 1)/2
  allocate(tmp(n_r2,n_ij))
  do jj = 1, n_points_extra_final_grid, n_r2
    n_j = min(n_r2, n_points_extra_final_grid - jj + 1)
    call ao_products_extra_grid(jj, n_j, n_r2, tmp)
    beta = 1.d0
    if (jj == 1) beta = 0.d0
    do m = 1, 3
      call dgemm( "T", "N", int(n_ij,4), int(n_points_final_grid,4), int(n_j,4), 1.d0    &
                , tmp(1,1), int(n_r2,4), grad1_u12_num(jj,1,m), int(n_points_extra_final_grid,4) &
                , beta, int2_grad1_u12_ao_num_1shot(1,1,1,m), int(ao2,4))
    enddo
    call dgemm( "T", "N", int(n_ij,4), int(n_points_final_grid,4), int(n_j,4), -0.5d0      &
              , tmp(1,1), int(n_r2,4), grad1_u12_squared_num(jj,1), int(n_points_extra_final_grid,4) &
              , beta, int2_grad1_u12_square_ao_num_1shot(1,1,1), int(ao2,4))
  enddo
  do m = 1, 3
    call ao_pairs_to_square(n_points_final_grid, int2_grad1_u12_ao_num_1shot(1,1,1,m))
  enddo
  call ao_pairs_to_square(n_points_final_grid, int2_grad1_u12_square_ao_num_1shot)
  FREE grad1_u12_num
  FREE grad1_u12_squared_num

  deallocate(tmp)

  call wall_time(time1)
  print*, ' wall time for int2_grad1_u12_ao_num_1shot & int2_grad1_u12_square_ao_num_1shot =', time1-time0 
  call print_memory_usage()

END_PROVIDER

! ---

subroutine ao_products_extra_grid(jj, n_j, LDA, tmp)

  BEGIN_DOC
  !
  ! tmp(jpoint,ij) = w(r2) \phi_i(r2) \phi_j(r2) for the n_j points of the
  ! extra grid that start at jj, and the pairs i <= j, ij = j(j-1)/2 + i
  !
  END_DOC

  use sizet
  implicit none
  integer(size_t),  intent(in)  :: jj, n_j, LDA
  double precision, intent(out) :: tmp(LDA,int(ao_num,size_t)*(ao_num+1)/2)
  integer(size_t)               :: i, j, ij, jpoint

  PROVIDE final_weight_at_r_vector_extra aos_in_r_array_extra_transp

  !$OMP PARALLEL                   &
  !$OMP DEFAULT (NONE)             &
  !$OMP PRIVATE (j, i, ij, jpoint) &
  !$OMP SHARED (jj, n_j, tmp, ao_num, final_weight_at_r_vector_extra, aos_in_r_array_extra_transp)
  !$OMP DO SCHEDULE (dynamic)
  do j = 1, ao_num
    do i = 1, j
      ij = (j*(j-1))/2 + i
      do jpoint = 1, n_j
        tmp(jpoint,ij) = final_weight_at_r_vector_extra(jj+jpoint-1) &
                       * aos_in_r_array_extra_transp(jj+jpoint-1,i)  &
                       * aos_in_r_array_extra_transp(jj+jpoint-1,j)
      enddo
    enddo
  enddo
  !$OMP END DO
  !$OMP END PARALLEL

end

! ---

subroutine ao_pairs_to_square(n, A)

  BEGIN_DOC
  !
  ! In: the first ao_num (ao_num+1)/2 elements of each column of A are the
  ! pairs i <= j of a symmetric matrix. Out: the columns are full matrices.
  !
  END_DOC

  use sizet
  implicit none
  integer(size_t),  intent(in)    :: n
  double precision, intent(inout) :: A(int(ao_num,size_t)*ao_num,n)
  integer(size_t)                 :: i, j, ij, k, n_ij
  double precision, allocatable   :: x(:)

  n_ij = int(ao_num,size_t)*(ao_num + 1)/2
  !$OMP PARALLEL DEFAULT (NONE) PRIVATE (i, j, ij, k, x) SHARED (n, n_ij, ao_num, A)
  allocate(x(n_ij))
  !$OMP DO SCHEDULE (static)
  do k = 1, n
    x(:) = A(1:n_ij,k)
    ij = 0
    do j = 1, ao_num
      do i = 1, j
        ij = ij + 1
        A(i+(j-1)*ao_num,k) = x(ij)
        A(j+(i-1)*ao_num,k) = x(ij)
      enddo
    enddo
  enddo
  !$OMP END DO
  deallocate(x)
  !$OMP END PARALLEL

end

! ---

integer*8 function tc_grid_block_size(n)

  BEGIN_DOC
  !
  ! Number of points r1 treated together when n arrays of size
  ! n_points_extra_final_grid are needed for each r1.
  !
  ! The buffers use at most 4 GB, and less if the memory left by
  ! qp_max_mem is smaller.
  !
  END_DOC

  use sizet
  implicit none
  integer(size_t), intent(in) :: n
  double precision            :: mem

  call total_memory(mem)
  mem = min(4.d0, max(1.d0, qp_max_mem - mem))
  tc_grid_block_size = int(min(mem * 1.25d8 / (dble(n) * dble(n_points_extra_final_grid)), &
                               dble(n_points_final_grid)), size_t)
  tc_grid_block_size = max(1_size_t, tc_grid_block_size)

end

! ---

