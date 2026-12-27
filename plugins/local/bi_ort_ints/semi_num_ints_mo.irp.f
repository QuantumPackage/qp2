
use sizet

! ---

BEGIN_PROVIDER [double precision, int2_grad1_u12_bimo_t, (n_points_final_grid, 3, mo_num, mo_num)]

  implicit none
  integer                       :: i, j, m
  integer(size_t)               :: ipoint
  double precision              :: tt1, tt2
  double precision, allocatable :: tmp(:,:,:)

  PROVIDE mo_l_coef mo_r_coef
  PROVIDE int2_grad1_u12_ao

  call wall_time(tt1)

  ! one component at a time, to limit the size of tmp
  allocate(tmp(mo_num,mo_num,n_points_final_grid))

  do m = 1, 3

    !$OMP PARALLEL               &
    !$OMP DEFAULT (NONE)         &
    !$OMP PRIVATE (i, j, ipoint) &
    !$OMP SHARED (m, mo_num, ao_num, n_points_final_grid, int2_grad1_u12_ao, tmp, int2_grad1_u12_bimo_t)
    !$OMP DO SCHEDULE (dynamic)
    do ipoint = 1, n_points_final_grid
      call ao_to_mo_bi_ortho(int2_grad1_u12_ao(1,1,ipoint,m), ao_num, tmp(1,1,ipoint), mo_num)
    enddo
    !$OMP END DO
    !$OMP DO COLLAPSE(2) SCHEDULE (static)
    do i = 1, mo_num
      do j = 1, mo_num
        do ipoint = 1, n_points_final_grid
          int2_grad1_u12_bimo_t(ipoint,m,j,i) = tmp(j,i,ipoint)
        enddo
      enddo
    enddo
    !$OMP END DO
    !$OMP END PARALLEL

  enddo

  deallocate(tmp)

  call wall_time(tt2)
  write(*,"(A,2X,F15.7)") ' wall time for int2_grad1_u12_bimo_t (sec) = ', (tt2 - tt1)

END_PROVIDER 

! ---

