use sizet
use bitmasks


 BEGIN_PROVIDER [ integer(bit_kind), psi_ref_sorted_bit, (N_int,2,psi_det_size) ]
&BEGIN_PROVIDER [ double precision, psi_ref_coef_sorted_bit, (psi_det_size,N_states) ]
 implicit none
 BEGIN_DOC
 ! Reference determinants sorted to accelerate the search of a random determinant in the wave
 ! function.
 END_DOC
 ! The sorted order of the reference determinants is not needed here:
 ! iorder_tmp is a throwaway (the call used to omit both sze and iorder,
 ! so every actual after the third was in the wrong slot).
 integer(size_t), allocatable   :: iorder_tmp(:)
 allocate(iorder_tmp(size(psi_ref_coef,1)))
 call sort_dets_by_det_search_key(N_det_ref, psi_ref, psi_ref_coef, &
     int(size(psi_ref_coef,1),size_t), &
     psi_ref_sorted_bit, psi_ref_coef_sorted_bit, iorder_tmp, N_states)
 deallocate(iorder_tmp)

END_PROVIDER


BEGIN_PROVIDER [ double precision, psi_ref_coef_transp, (n_states,psi_det_size) ]
 implicit none
 BEGIN_DOC
! Transposed psi_ref_coef
 END_DOC
 integer(size_t)                :: j
 integer                        :: i
 do j=1,N_det_ref
   do i=1, n_states
     psi_ref_coef_transp(i,j) = psi_ref_coef(j,i)
   enddo
 enddo
END_PROVIDER

BEGIN_PROVIDER [ double precision, psi_ref_coef_normalized,  (psi_det_size,n_states) ]
 implicit none
 BEGIN_DOC
! Normalized coefficients of the reference
 END_DOC
 integer(size_t)                :: j
 integer                        :: i,k
 do k=1,N_states
   do j=1,N_det_ref
     psi_ref_coef_normalized(j,k) = psi_ref_coef(j,k)
   enddo
   call normalize(psi_ref_coef_normalized(1,k), N_det_ref)
 enddo

END_PROVIDER


BEGIN_PROVIDER [ double precision, psi_non_ref_coef_transp, (n_states,psi_det_size) ]
 implicit none
 BEGIN_DOC
! Transposed psi_non_ref_coef
 END_DOC
 integer(size_t)                :: j
 integer                        :: i
 do j=1,N_det_non_ref
   do i=1, n_states
     psi_non_ref_coef_transp(i,j) = psi_non_ref_coef(j,i)
   enddo
 enddo
END_PROVIDER

 BEGIN_PROVIDER [ integer(bit_kind), psi_non_ref,  (N_int,2,psi_det_size) ]
&BEGIN_PROVIDER [ double precision, psi_non_ref_coef, (psi_det_size,n_states) ]
&BEGIN_PROVIDER [ integer(size_t), idx_non_ref,  (psi_det_size) ]
&BEGIN_PROVIDER [ integer(size_t), idx_non_ref_rev,  (psi_det_size) ]
&BEGIN_PROVIDER [ integer(size_t), N_det_non_ref ]
 implicit none
 BEGIN_DOC
  ! Set of determinants which are not part of the reference, defined from the application
  ! of the reference bitmask on the determinants.
  ! idx_non_ref gives the indice of the determinant in psi_det.
  ! idx_non_ref_rev gives the reverse.
 END_DOC
 integer(size_t)                :: i_non_ref,j,k
 integer                        :: degree
 logical                        :: in_ref
 i_non_ref =0
 idx_non_ref_rev = 0
 do k=1,N_det
   in_ref = .False.
   do j=1,N_det_ref
     call get_excitation_degree(psi_ref(1,1,j), psi_det(1,1,k), degree, N_int)
     if (degree == 0) then
       in_ref = .True.
       exit
     endif
   enddo
   if (.not.in_ref) then
     double precision :: hij
     i_non_ref += 1
     do j=1,N_int
       psi_non_ref(j,1,i_non_ref) = psi_det(j,1,k)
       psi_non_ref(j,2,i_non_ref) = psi_det(j,2,k)
     enddo
     do j=1,N_states
       psi_non_ref_coef(i_non_ref,j) = psi_coef(k,j)
     enddo
     idx_non_ref(i_non_ref) = k
     idx_non_ref_rev(k) = i_non_ref
   endif
 enddo
 N_det_non_ref = i_non_ref
 if (N_det_non_ref < 1) then
   print *,  'Warning : All determinants are in the reference'
 endif
END_PROVIDER

 BEGIN_PROVIDER [ integer(bit_kind), psi_non_ref_restart,  (N_int,2,psi_det_size) ]
&BEGIN_PROVIDER [ double precision, psi_non_ref_coef_restart, (psi_det_size,n_states) ]
 implicit none
 BEGIN_DOC
  ! Set of determinants which are not part of the reference, defined from the application
  ! of the reference bitmask on the determinants.
  ! idx_non_ref gives the indice of the determinant in psi_det.
  ! But this is with respect to the restart wave function.
 END_DOC
 integer(size_t)                :: i_non_ref,j,k
 integer                        :: degree
 logical                        :: in_ref
 integer, save                  :: ifirst = 0
 if(ifirst==0)then
  ifirst = 1
  i_non_ref =0
  do k=1,N_det
    in_ref = .False.
    do j=1,N_det_ref
      call get_excitation_degree(psi_ref(1,1,j), psi_det(1,1,k), degree, N_int)
      if (degree == 0) then
        in_ref = .True.
        exit
      endif
    enddo
    if (.not.in_ref) then
      double precision :: hij
      i_non_ref += 1
      do j=1,N_int
        psi_non_ref_restart(j,1,i_non_ref) = psi_det(j,1,k)
        psi_non_ref_restart(j,2,i_non_ref) = psi_det(j,2,k)
      enddo
      do j=1,N_states
        psi_non_ref_coef_restart(i_non_ref,j) = psi_coef(k,j)
      enddo
    endif
  enddo
 endif
END_PROVIDER



 BEGIN_PROVIDER [ integer(bit_kind), psi_non_ref_sorted_bit, (N_int,2,psi_det_size) ]
&BEGIN_PROVIDER [ double precision, psi_non_ref_coef_sorted_bit, (psi_det_size,N_states) ]
 implicit none
 BEGIN_DOC
 ! Reference determinants sorted to accelerate the search of a random determinant in the wave
 ! function.
 END_DOC
 ! Throwaway iorder (see psi_ref_sorted_bit above): the sorted order is
 ! not needed here.
 integer(size_t), allocatable   :: iorder_tmp(:)
 allocate(iorder_tmp(size(psi_non_ref_coef,1)))
 call sort_dets_by_det_search_key(N_det_ref, psi_non_ref, psi_non_ref_coef, &
     int(size(psi_non_ref_coef,1), size_t), &
     psi_non_ref_sorted_bit, psi_non_ref_coef_sorted_bit, &
     iorder_tmp, N_states)
 deallocate(iorder_tmp)

END_PROVIDER


BEGIN_PROVIDER [double precision, H_matrix_ref, (N_det_ref,N_det_ref)]
 implicit none
  BEGIN_DOC
  ! Hamiltonian matrix in the reference space:
  ! H_matrix_ref(i,j) is <psi_ref(i)|H|psi_ref(j)>, computed by i_H_j
  ! for i, j = 1..N_det_ref.
  END_DOC
 integer(size_t)                :: i,j
 double precision :: hij
  do i = 1, N_det_ref
   do j = 1, N_det_ref
    call i_H_j(psi_ref(1,1,i),psi_ref(1,1,j),N_int,hij)
    H_matrix_ref(i,j) = hij
   enddo
  enddo
END_PROVIDER

 BEGIN_PROVIDER [double precision, psi_ref_coef_diagonalized, (N_det_ref,N_states)]
&BEGIN_PROVIDER [double precision, psi_ref_energy_diagonalized, (N_states)]
 implicit none
  BEGIN_DOC
  ! Diagonalizes the Hamiltonian matrix H_matrix_ref in the reference
  ! space. psi_ref_energy_diagonalized(i) is the i-th eigenvalue and
  ! psi_ref_coef_diagonalized(j,i) the corresponding eigenvector,
  ! for i = 1..N_states.
  END_DOC
 integer(size_t)                :: j
 integer                        :: i
  double precision, allocatable  :: eigenvectors(:,:), eigenvalues(:)
  allocate (eigenvectors(int(size(H_matrix_ref,1), size_t),N_det_ref))
  allocate (eigenvalues(N_det_ref))
  call lapack_diag(eigenvalues,eigenvectors,                       &
      H_matrix_ref,int(size(H_matrix_ref,1), size_t), N_det_ref)
  do i = 1, N_states
   psi_ref_energy_diagonalized(i) = eigenvalues(i)
   do j = 1, N_det_ref
    psi_ref_coef_diagonalized(j,i) = eigenvectors(j,i)
   enddo
  enddo
  deallocate (eigenvectors)
  deallocate (eigenvalues)


 END_PROVIDER

 BEGIN_PROVIDER [double precision, psi_ref_energy, (N_states)]
 implicit none
  BEGIN_DOC
  ! Energy of the reference wave function, state by state:
  ! psi_ref_energy(k) = <psi_ref|H|psi_ref> / <psi_ref|psi_ref>,
  ! the sums running over the N_det_ref reference determinants with
  ! coefficients psi_ref_coef(:,k) and matrix elements H_matrix_ref.
  END_DOC
 integer(size_t)                :: i,j
 integer                        :: k
 double precision :: hij,norm,u_dot_v
  psi_ref_energy = 0.d0


  do k = 1, N_states
   norm = 0.d0
   do i = 1, N_det_ref
    norm += psi_ref_coef(i,k) * psi_ref_coef(i,k)
    do j = 1, N_det_ref
      psi_ref_energy(k) += psi_ref_coef(i,k) * psi_ref_coef(j,k) * H_matrix_ref(i,j)
    enddo
   enddo
   psi_ref_energy(k) = psi_ref_energy(k) /norm
  enddo

END_PROVIDER


logical function is_in_psi_ref(key,Nint)
  use bitmasks
  ! size_t comes from sizet: a bare procedure does not inherit the
  ! file-level `use sizet` (IRPF90 gives it no own-module use), so the
  ! integer(size_t) declarations below need the import here.
  use sizet
  implicit none
  BEGIN_DOC
! True if the determinant ``det`` is in the wave function
  END_DOC
  integer(size_t), intent(in)    :: Nint
  integer(bit_kind), intent(in)  :: key(Nint,2)
  integer(size_t), external      :: get_index_in_psi_ref_sorted_bit

  !DIR$ FORCEINLINE
  is_in_psi_ref = get_index_in_psi_ref_sorted_bit(key,Nint) > 0
end

function get_index_in_psi_ref_sorted_bit(key,Nint)
  use bitmasks
  use sizet
  BEGIN_DOC
! Returns the index of the determinant in the ``psi_ref_sorted_bit`` array
  END_DOC
  integer(size_t) :: get_index_in_psi_ref_sorted_bit
  implicit none

  integer(size_t), intent(in)    :: Nint
  integer(bit_kind), intent(in)  :: key(Nint,2)

  integer(size_t)                :: i, ibegin, iend, istep, l
  integer*8                      :: det_ref, det_search
  integer*8, external            :: det_search_key
  logical                        :: in_wavefunction

  in_wavefunction = .False.
  get_index_in_psi_ref_sorted_bit = 0
  ibegin = 1
  iend   = N_det+1

  !DIR$ FORCEINLINE
  det_ref = det_search_key(key,Nint)
  !DIR$ FORCEINLINE
  det_search = det_search_key(psi_ref_sorted_bit(1,1,1),Nint)

  istep = shiftr(iend-ibegin,1)
  i=ibegin+istep
  do while (istep > 0)
    !DIR$ FORCEINLINE
    det_search = det_search_key(psi_ref_sorted_bit(1,1,i),Nint)
    if ( det_search > det_ref ) then
      iend = i
    else if ( det_search == det_ref ) then
      exit
    else
      ibegin = i
    endif
    istep = shiftr(iend-ibegin,1)
    i = ibegin + istep
  end do

  !DIR$ FORCEINLINE
  do while (det_search_key(psi_ref_sorted_bit(1,1,i),Nint) == det_ref)
    i = i-1
    if (i == 0) then
      exit
    endif
  enddo
  i += 1

  if (i > N_det) then
    return
  endif

  !DIR$ FORCEINLINE
  do while (det_search_key(psi_ref_sorted_bit(1,1,i),Nint) == det_ref)
    if ( (key(1,1) /= psi_ref_sorted_bit(1,1,i)).or.                               &
          (key(1,2) /= psi_ref_sorted_bit(1,2,i)) ) then
      continue
    else
      in_wavefunction = .True.
      !DIR$ IVDEP
      !DIR$ LOOP COUNT MIN(3)
      do l=2,Nint
        if ( (key(l,1) /= psi_ref_sorted_bit(l,1,i)).or.                           &
              (key(l,2) /= psi_ref_sorted_bit(l,2,i)) ) then
          in_wavefunction = .False.
        endif
      enddo
      if (in_wavefunction) then
        get_index_in_psi_ref_sorted_bit = i
!        exit
        return
      endif
    endif
    i += 1
    if (i > N_det) then
!      exit
      return
    endif

  enddo

end

BEGIN_PROVIDER [double precision, ref_hamiltonian_matrix, (n_det_ref,n_det_ref)]
 BEGIN_DOC
 ! H matrix in the Reference space
 END_DOC
 implicit none
 integer(size_t)                :: i,j
 double precision :: hij
 do i = 1, N_det_ref
  do j = 1, N_det_ref
   call i_H_j(psi_ref(1,1,i),psi_ref(1,1,j),N_int,hij)
   ref_hamiltonian_matrix(i,j) = hij
  enddo
 enddo
END_PROVIDER


BEGIN_PROVIDER [ integer(size_t), idx_non_ref_from_sorted, (N_det) ]
  implicit none
  BEGIN_DOC
  ! For each determinant of the sorted wave function, gives its index
  ! in the psi_non_ref array: idx_non_ref_from_sorted(p) is the index
  ! of psi_det_sorted(:,:,p) in psi_non_ref, or 0 if that determinant
  ! is in the reference. Stops if a determinant is not in the sorted
  ! list.
  END_DOC
  integer(size_t) :: i,inpsisor

  idx_non_ref_from_sorted = 0

  do i=1,N_det
    inpsisor = psi_det_sorted_order(i)
    if(inpsisor <= 0) then
      print *, 'idx_non_ref_from_sorted'
      stop -1
    endif
    idx_non_ref_from_sorted(inpsisor) = idx_non_ref_rev(i)
  end do
END_PROVIDER

