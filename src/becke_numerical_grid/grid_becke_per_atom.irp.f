

use sizet

 BEGIN_PROVIDER [integer, n_pts_per_atom, (nucl_num)]
&BEGIN_PROVIDER [integer, n_pts_max_per_atom]
  BEGIN_DOC
  ! Number of points which are non zero
  END_DOC
  integer                        :: i,k,l
  integer(size_t)                 :: j
  n_pts_per_atom = 0
  do j = 1, nucl_num
    do i = 1, n_points_radial_grid -1
      do k = 1, n_points_integration_angular
        if(dabs(final_weight_at_r(k,i,j)) < thresh_grid)then
          cycle
        endif
        n_pts_per_atom(j) += 1
      enddo
    enddo
  enddo
  n_pts_max_per_atom = maxval(n_pts_per_atom)
END_PROVIDER

 BEGIN_PROVIDER [double precision, final_grid_points_per_atom, (3,n_pts_max_per_atom,nucl_num)]
&BEGIN_PROVIDER [double precision, final_weight_at_r_per_atom, (n_pts_max_per_atom,nucl_num) ]
&BEGIN_PROVIDER [integer, index_final_points_per_atom, (3,n_pts_max_per_atom,nucl_num) ]
&BEGIN_PROVIDER [integer, index_final_pts_per_atom_rev, (n_points_integration_angular,n_points_radial_grid,nucl_num) ]
 implicit none
 BEGIN_DOC
 !  final_grid_points_per_atom(1:3,i,j) = x, y, z coordinates of the
 !  i-th grid point kept for atom j. Points whose weight satisfies
 !  |w| < thresh_grid are discarded. Kept points are stored in loop
 !  order (radial index, then angular index); only the first
 !  n_pts_per_atom(j) entries of the second dimension are set, whose
 !  length is n_pts_max_per_atom.
 !
 ! final_weight_at_r_vector_per_atom(i,j) = total weight at the i-th
 ! kept grid point of atom j (the value of final_weight_at_r at that
 ! point)
 !
 ! index_final_points_per_atom(1:3,i,j) = angular, radial and atomic
 ! indices of the i-th kept grid point of atom j
 !
 ! index_final_points_per_atom_reverse(k,i,j) = position in the
 ! per-atom list of kept points of the point with angular index k
 ! and radial index i around atom j (assigned only for kept points)
 END_DOC
 integer                        :: i,k,l,i_count(nucl_num)
  integer(size_t)                 :: j
 double precision               :: r(3)
 i_count = 0
  do j = 1, nucl_num
    do i = 1, n_points_radial_grid -1
      do k = 1, n_points_integration_angular
        if(dabs(final_weight_at_r(k,i,j)) < thresh_grid)then
          cycle
        endif
        i_count(j) += 1
        final_grid_points_per_atom(1,i_count(j),j) = grid_points_per_atom(1,k,i,j)
        final_grid_points_per_atom(2,i_count(j),j) = grid_points_per_atom(2,k,i,j)
        final_grid_points_per_atom(3,i_count(j),j) = grid_points_per_atom(3,k,i,j)
        final_weight_at_r_per_atom(i_count(j),j) = final_weight_at_r(k,i,j)
        index_final_points_per_atom(1,i_count(j),j) = k
        index_final_points_per_atom(2,i_count(j),j) = i
        index_final_points_per_atom(3,i_count(j),j) = int(j, 4)
        index_final_pts_per_atom_rev(k,i,j) = i_count(j)
      enddo
    enddo
  enddo




END_PROVIDER 
