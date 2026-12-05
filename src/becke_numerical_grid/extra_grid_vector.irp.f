use sizet

! ---

BEGIN_PROVIDER [integer(size_t), n_points_extra_final_grid]

  BEGIN_DOC
  ! Number of points_extra which are non zero
  END_DOC

  implicit none
  integer         :: i, k, l
  integer(size_t) :: j

  if (read_extra_grid)then
   print*,'Reading number of extra grid points '
   call ezfio_get_becke_numerical_grid_n_points_extra_final_grid(i)
   n_points_extra_final_grid = i
  else
    print*,'Computing number of extra grid points and weights based on a sperical grid'
    n_points_extra_final_grid = 0
    do j = 1, nucl_num
      do i = 1, n_points_extra_radial_grid -1
        do k = 1, n_points_extra_integration_angular
          if(dabs(final_weight_at_r_extra(k,i,j)) < thresh_extra_grid) then
            cycle
          endif
          n_points_extra_final_grid += 1
        enddo
      enddo
    enddo
   print*, ' n max point               = ', n_points_extra_integration_angular*(n_points_extra_radial_grid*nucl_num - 1)
  endif
  print*, ' n_points_extra_final_grid = ', n_points_extra_final_grid
  if(write_extra_grid)then
   print*,'Writing number of extra grid points and weights based on a sperical grid'
   call ezfio_set_becke_numerical_grid_n_points_extra_final_grid( &
     int(n_points_extra_final_grid, 4))
  endif

END_PROVIDER

! ---

 BEGIN_PROVIDER [double precision, final_grid_points_extra, (3,n_points_extra_final_grid)]
&BEGIN_PROVIDER [double precision, final_weight_at_r_vector_extra, (n_points_extra_final_grid)]
&BEGIN_PROVIDER [integer, index_final_points_extra, (3,n_points_extra_final_grid)]
&BEGIN_PROVIDER [integer(size_t), index_final_points_extra_reverse, (n_points_extra_integration_angular,n_points_extra_radial_grid,nucl_num)]

  BEGIN_DOC
  !  final_grid_points_extra(1:3,j) = (/ x, y, z /) of the jth grid point
  !
  ! final_weight_at_r_vector_extra(i) = Total weight function of the ith grid point which contains the Lebedev, Voronoi and radial weights contributions
  !
  ! index_final_points_extra(1:3,i) = gives the angular, radial and atomic indices associated to the ith grid point
  !
  ! index_final_points_extra_reverse(i,j,k) = index of the grid point having i as angular, j as radial and l as atomic indices
  END_DOC

  implicit none
  integer          :: i, k, l
  integer(size_t)  :: i_count
  integer(size_t)  :: j
  double precision :: r(3)
  double precision :: wall0, wall1

  call wall_time(wall0)
  print *, ' Providing extra_final_grid_points ...'

 
  if (read_extra_grid)then
   print*,'Reading extra grid points and weights'
   call ezfio_get_becke_numerical_grid_final_grid_points_extra(final_grid_points_extra)
   call ezfio_get_becke_numerical_grid_final_weight_at_r_vector_extra(final_weight_at_r_vector_extra)
   index_final_points_extra = -10000000
   index_final_points_extra_reverse = -10000
  else
   print*,'Computing extra grid points and weights based on a sperical grid'
   i_count = 0
   do j = 1, nucl_num
     do i = 1, n_points_extra_radial_grid -1
       do k = 1, n_points_extra_integration_angular
         if(dabs(final_weight_at_r_extra(k,i,j)) < thresh_extra_grid)then
           cycle
         endif
         i_count += 1
         final_grid_points_extra(1,i_count) = grid_points_extra_per_atom(1,k,i,j)
         final_grid_points_extra(2,i_count) = grid_points_extra_per_atom(2,k,i,j)
         final_grid_points_extra(3,i_count) = grid_points_extra_per_atom(3,k,i,j)
         final_weight_at_r_vector_extra(i_count) = final_weight_at_r_extra(k,i,j)
         index_final_points_extra(1,i_count) = k
         index_final_points_extra(2,i_count) = i
         index_final_points_extra(3,i_count) = int(j, 4)
         index_final_points_extra_reverse(k,i,j) = i_count
       enddo
     enddo
   enddo
  endif

  if(write_extra_grid)then
   print*,'Writing extra grid points and weights based on a sperical grid'
   call ezfio_set_becke_numerical_grid_final_grid_points_extra(final_grid_points_extra)
   call ezfio_set_becke_numerical_grid_final_weight_at_r_vector_extra(final_weight_at_r_vector_extra)
  endif
  call wall_time(wall1)
  print *, ' wall time for extra_final_grid_points,', wall1 - wall0
  call print_memory_usage()

END_PROVIDER


