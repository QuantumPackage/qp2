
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
  integer                       :: ipoint, m
  integer                       :: n_blocks, n_this
  integer                       :: i_blocks, ii, jj, n_j, n_r2
  double precision              :: beta
  double precision              :: time0, time1
  double precision              :: mem, n_double
  double precision, allocatable :: tmp(:,:,:)
  double precision, allocatable :: tmp_grad1_u12(:,:,:), tmp_grad1_u12_squared(:,:)

  print*, ' providing int2_grad1_u12_ao_num & int2_grad1_u12_square_ao_num ...'
  call wall_time(time0)

  PROVIDE final_weight_at_r_vector_extra aos_in_r_array_extra

  ! r2 is treated by blocks of points, to limit the size of tmp
  n_r2 = min(2048, n_points_extra_final_grid)
  if (j2e_type == 'Qmckl') n_r2 = n_points_extra_final_grid ! few r1 per block
  allocate(tmp(n_r2,ao_num,ao_num))
  call ao_products_extra_grid(1, n_r2, n_r2, tmp)

  if (j2e_type == 'Qmckl') then
    ! Bound the number of electron pairs held by the QMCkl context.
    n_blocks = min(32, n_points_final_grid)
  else
    call total_memory(mem)
    mem = max(1.d0, qp_max_mem - mem)
    n_double = mem * 1.d8
    n_blocks = max(1, int(min(n_double / (4.d0 * n_points_extra_final_grid), &
                              dble(n_points_final_grid))))
  endif

  call write_int(6, n_blocks, 'Size of the blocks')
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
        call dgemm('T','N',ao_num*ao_num,n_this,n_j,1.d0, &
            tmp,n_r2,tmp_grad1_u12(jj,1,m),n_points_extra_final_grid, &
            beta,int2_grad1_u12_ao_num(1,1,ii,m),ao_num*ao_num)
      enddo
      call dgemm('T','N',ao_num*ao_num,n_this,n_j,-0.5d0, &
          tmp,n_r2,tmp_grad1_u12_squared(jj,1),n_points_extra_final_grid, &
          beta,int2_grad1_u12_square_ao_num(1,1,ii),ao_num*ao_num)
    enddo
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
  integer                       :: m, jj, n_j, n_r2
  double precision              :: beta
  double precision              :: time0, time1
  double precision, allocatable :: tmp(:,:,:)

  print*, ' providing int2_grad1_u12_ao_num_1shot & int2_grad1_u12_square_ao_num_1shot ...'
  call wall_time(time0)

  PROVIDE final_weight_at_r_vector_extra aos_in_r_array_extra
  PROVIDE grad1_u12_num grad1_u12_squared_num

  ! r2 is treated by blocks of points, to limit the size of tmp
  n_r2 = min(2048, n_points_extra_final_grid)
  allocate(tmp(n_r2,ao_num,ao_num))
  do jj = 1, n_points_extra_final_grid, n_r2
    n_j = min(n_r2, n_points_extra_final_grid - jj + 1)
    call ao_products_extra_grid(jj, n_j, n_r2, tmp)
    beta = 1.d0
    if (jj == 1) beta = 0.d0
    do m = 1, 3
      call dgemm( "T", "N", ao_num*ao_num, n_points_final_grid, n_j, 1.d0          &
                , tmp(1,1,1), n_r2, grad1_u12_num(jj,1,m), n_points_extra_final_grid &
                , beta, int2_grad1_u12_ao_num_1shot(1,1,1,m), ao_num*ao_num)
    enddo
    call dgemm( "T", "N", ao_num*ao_num, n_points_final_grid, n_j, -0.5d0             &
              , tmp(1,1,1), n_r2, grad1_u12_squared_num(jj,1), n_points_extra_final_grid &
              , beta, int2_grad1_u12_square_ao_num_1shot(1,1,1), ao_num*ao_num)
  enddo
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
  ! tmp(jpoint,i,j) = w(r2) \phi_i(r2) \phi_j(r2) for the n_j points of the
  ! extra grid that start at jj
  !
  END_DOC

  implicit none
  integer,          intent(in)  :: jj, n_j, LDA
  double precision, intent(out) :: tmp(LDA,ao_num,ao_num)
  integer                       :: i, j, jpoint

  PROVIDE final_weight_at_r_vector_extra aos_in_r_array_extra_transp

  !$OMP PARALLEL               &
  !$OMP DEFAULT (NONE)         &
  !$OMP PRIVATE (j, i, jpoint) &
  !$OMP SHARED (jj, n_j, tmp, ao_num, final_weight_at_r_vector_extra, aos_in_r_array_extra_transp)
  !$OMP DO COLLAPSE(2)
  do j = 1, ao_num
    do i = 1, ao_num
      do jpoint = 1, n_j
        tmp(jpoint,i,j) = final_weight_at_r_vector_extra(jj+jpoint-1) &
                        * aos_in_r_array_extra_transp(jj+jpoint-1,i)  &
                        * aos_in_r_array_extra_transp(jj+jpoint-1,j)
      enddo
    enddo
  enddo
  !$OMP END DO
  !$OMP END PARALLEL

end

! ---

