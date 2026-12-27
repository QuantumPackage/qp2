!==============================================================================!
!                                                                              !
!                          Independent alpha/beta parts                        !
!                                                                              !
!==============================================================================!

use sizet
use bitmasks
use spin_excitations

integer*8 function spin_det_search_key(det,Nint)
 use sizet
  use bitmasks
  implicit none
  BEGIN_DOC
! Returns an integer(8) corresponding to a determinant index for searching
  END_DOC
  integer(size_t), intent(in) :: Nint
  integer(bit_kind), intent(in) :: det(Nint)
  integer(bit_kind), parameter :: unsigned_shift = 0_bit_kind ! 1_bit_kind-huge(1_bit_kind) ! 100...00
  integer(size_t) :: i
  spin_det_search_key = det(1) !+unsigned_shift
  do i=2,Nint
    spin_det_search_key = ieor(spin_det_search_key,det(i))
  enddo
end


BEGIN_PROVIDER [ integer(bit_kind), psi_det_alpha, (N_int,psi_det_size) ]
  implicit none
  BEGIN_DOC
  ! List of $\alpha$ determinants of psi_det
  END_DOC
  integer(size_t)                :: i,k

  do i=1,N_det
    do k=1,N_int
      psi_det_alpha(k,i) = psi_det(k,1,i)
    enddo
  enddo

END_PROVIDER

BEGIN_PROVIDER [ integer(bit_kind), psi_det_beta, (N_int,psi_det_size) ]
  implicit none
  BEGIN_DOC
  ! List of $\beta$ determinants of psi_det
  END_DOC
  integer(size_t)                :: i,k

  do i=1,N_det
    do k=1,N_int
      psi_det_beta(k,i) = psi_det(k,2,i)
    enddo
  enddo
END_PROVIDER


BEGIN_TEMPLATE

 BEGIN_PROVIDER [ integer(bit_kind), psi_det_$alpha_unique, (N_int,psi_det_size) ]
&BEGIN_PROVIDER [ integer(size_t), N_det_$alpha_unique ]
  implicit none
  BEGIN_DOC
  ! Unique $\\$alpha$ determinants
  END_DOC

  integer(size_t)                :: i,j,k
  integer(size_t), allocatable   :: iorder(:)
  integer*8, allocatable         :: bit_tmp(:)
  integer*8                      :: last_key
  integer*8, external            :: spin_det_search_key
  logical,allocatable            :: duplicate(:)

  allocate ( iorder(N_det), bit_tmp(N_det), duplicate(N_det) )

  !$OMP PARALLEL DO DEFAULT(SHARED) PRIVATE(i)
  do i=1,N_det
    iorder(i) = i
    bit_tmp(i) = spin_det_search_key(psi_det_$alpha(1,i),N_int)
  enddo
  !$OMP END PARALLEL DO


  call i8sort_big(bit_tmp,iorder,N_det)

  N_det_$alpha_unique = 0
  last_key = 0_8
  do i=1,N_det
    last_key = bit_tmp(i)
    N_det_$alpha_unique += 1
    do k=1,N_int
      psi_det_$alpha_unique(k,N_det_$alpha_unique) = psi_det_$alpha(k,iorder(i))
    enddo
    duplicate(i) = .False.
  enddo

  j=1
  do i=1,N_det_$alpha_unique-1
    if (duplicate(i)) then
      cycle
    endif
    j = i+1
    do while (bit_tmp(j)==bit_tmp(i))
      if (duplicate(j)) then
        j += 1
        cycle
      endif
      duplicate(j) = .True.
      do k=1,N_int
        if (psi_det_$alpha_unique(k,i) /= psi_det_$alpha_unique(k,j)) then
          duplicate(j) = .False.
          exit
        endif
      enddo
      j+=1
      if (j > N_det_$alpha_unique) then
        exit
      endif
    enddo
  enddo

  j=1
  do i=2,N_det_$alpha_unique
    if (duplicate(i)) then
      cycle
    else
      j += 1
      psi_det_$alpha_unique(:,j) = psi_det_$alpha_unique(:,i)
    endif
  enddo
  N_det_$alpha_unique = j

  call write_int(6,int(N_det_$alpha_unique,4), &
      'Number of unique $alpha determinants')

  deallocate (iorder, bit_tmp, duplicate)

END_PROVIDER


SUBST [ alpha ]

alpha ;;
beta ;;

END_TEMPLATE




function get_index_in_psi_det_alpha_unique(key,Nint)
 use sizet
  use bitmasks
  BEGIN_DOC
  ! Returns the index of the determinant in the :c:data:`psi_det_alpha_unique` array
  END_DOC
  implicit none

  integer(size_t), intent(in)    :: Nint
  integer(bit_kind), intent(in)  :: key(Nint)

  integer(size_t)                :: get_index_in_psi_det_alpha_unique
  integer(size_t)                :: i, ibegin, iend, istep, l
  integer(8)                     :: det_ref, det_search
  integer(8), external           :: spin_det_search_key
  logical                        :: in_wavefunction

  in_wavefunction = .False.
  get_index_in_psi_det_alpha_unique = 0
  ibegin = 1
  iend   = N_det_alpha_unique + 1

  !DIR$ FORCEINLINE
  det_ref = spin_det_search_key(key,Nint)

  !DIR$ FORCEINLINE
  det_search = spin_det_search_key(psi_det_alpha_unique(1,1),Nint)

  istep = shiftr(iend-ibegin,1)
  i=ibegin+istep
  do while (istep > 0)
    !DIR$ FORCEINLINE
    det_search = spin_det_search_key(psi_det_alpha_unique(1,i),Nint)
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
  do while (spin_det_search_key(psi_det_alpha_unique(1,i),Nint) == det_ref)
    i = i-1
    if (i == 0) then
      exit
    endif
  enddo
  i += 1

  if (i> N_det_alpha_unique) then
    call qp_bug(irp_here, int(i,4), 'i> N_det_alpha_unique')
  endif

  !DIR$ FORCEINLINE
  do while (spin_det_search_key(psi_det_alpha_unique(1,i),Nint) == det_ref)
    if (key(1) /= psi_det_alpha_unique(1,i)) then
      continue
    else
      in_wavefunction = .True.
      !DIR$ IVDEP
      !DIR$ LOOP COUNT MIN(3)
      do l=2,Nint
        if (key(l) /= psi_det_alpha_unique(l,i)) then
          in_wavefunction = .False.
        endif
      enddo
      if (in_wavefunction) then
        get_index_in_psi_det_alpha_unique = i
        return
      endif
    endif
    i += 1
    if (i > N_det_alpha_unique) then
      exit
    endif

  enddo

  if (get_index_in_psi_det_alpha_unique <= 0) then
    call qp_bug(irp_here, int(get_index_in_psi_det_alpha_unique,4), &
        'get_index_in_psi_det_alpha_unique <= 0')
  endif

end

function get_index_in_psi_det_beta_unique(key,Nint)
 use sizet
  use bitmasks
  BEGIN_DOC
  ! Returns the index of the determinant in the :c:data:`psi_det_beta_unique` array
  END_DOC
  implicit none

  integer(size_t), intent(in)    :: Nint
  integer(bit_kind), intent(in)  :: key(Nint)

  integer(size_t)                :: get_index_in_psi_det_beta_unique
  integer(size_t)                :: i, ibegin, iend, istep, l
  integer(8)                     :: det_ref, det_search
  integer(8), external           :: spin_det_search_key
  logical                        :: in_wavefunction

  in_wavefunction = .False.
  get_index_in_psi_det_beta_unique = 0
  ibegin = 1
  iend   = N_det_beta_unique + 1

  !DIR$ FORCEINLINE
  det_ref = spin_det_search_key(key,Nint)
  !DIR$ FORCEINLINE
  det_search = spin_det_search_key(psi_det_beta_unique(1,1),Nint)

  istep = shiftr(iend-ibegin,1)
  i=ibegin+istep
  do while (istep > 0)
    !DIR$ FORCEINLINE
    det_search = spin_det_search_key(psi_det_beta_unique(1,i),Nint)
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
  do while (spin_det_search_key(psi_det_beta_unique(1,i),Nint) == det_ref)
    i = i-1
    if (i == 0) then
      exit
    endif
  enddo
  i += 1

  if (i > N_det_beta_unique) then
    call qp_bug(irp_here, int(i,4), 'i> N_det_beta_unique')
  endif

  !DIR$ FORCEINLINE
  do while (spin_det_search_key(psi_det_beta_unique(1,i),Nint) == det_ref)
    if (key(1) /= psi_det_beta_unique(1,i)) then
      continue
    else
      in_wavefunction = .True.
      !DIR$ IVDEP
      !DIR$ LOOP COUNT MIN(3)
      do l=2,Nint
        if (key(l) /= psi_det_beta_unique(l,i)) then
          in_wavefunction = .False.
        endif
      enddo
      if (in_wavefunction) then
        get_index_in_psi_det_beta_unique = i
        return
      endif
    endif
    i += 1
    if (i > N_det_beta_unique) then
      exit
    endif

  enddo

  if (get_index_in_psi_det_beta_unique <= 0) then
    call qp_bug(irp_here, int(i,4), 'get_index_in_psi_det_beta_unique <= 0')
  endif

end


subroutine write_spindeterminants
 use sizet
  use bitmasks
  implicit none
  BEGIN_DOC
  ! Saves the wave function in the spindeterminants node of the
  ! |EZFIO| file, in the independent alpha/beta form: the unique
  ! alpha and beta determinants, and the sparse coefficient matrix
  ! (rows, columns, values) of the bilinear form
  ! $D_\alpha^\dagger C D_\beta$.
  END_DOC
  integer(8), allocatable        :: tmpdet(:,:)
  integer, allocatable         :: rows4(:), cols4(:)
  integer(size_t)                :: N_int2
  integer(size_t)                :: i,k
  integer                        :: j
  integer(8)                     :: det_8(100)
  integer(bit_kind)              :: det_bk((100*8)/bit_kind)
  equivalence (det_8, det_bk)

  N_int2 = (N_int*bit_kind)/8
  call ezfio_set_spindeterminants_n_det_alpha(int(N_det_alpha_unique,4))
  call ezfio_set_spindeterminants_n_det_beta(int(N_det_beta_unique,4))
  call ezfio_set_spindeterminants_n_det(int(N_det,4))
  call ezfio_set_spindeterminants_n_int(int(N_int,4))
  call ezfio_set_spindeterminants_bit_kind(bit_kind)
  call ezfio_set_spindeterminants_n_states(N_states)

  allocate(tmpdet(N_int2,N_det_alpha_unique))
  do i=1,N_det_alpha_unique
    do k=1,N_int
      det_bk(k) = psi_det_alpha_unique(k,i)
    enddo
    do k=1,N_int2
      tmpdet(k,i) = det_8(k)
    enddo
  enddo
  call ezfio_set_spindeterminants_psi_det_alpha(psi_det_alpha_unique)
  deallocate(tmpdet)

  allocate(tmpdet(N_int2,N_det_beta_unique))
  do i=1,N_det_beta_unique
    do k=1,N_int
      det_bk(k) = psi_det_beta_unique(k,i)
    enddo
    do k=1,N_int2
      tmpdet(k,i) = det_8(k)
    enddo
  enddo
  call ezfio_set_spindeterminants_psi_det_beta(psi_det_beta_unique)
  deallocate(tmpdet)

  call ezfio_set_spindeterminants_psi_coef_matrix_values(psi_bilinear_matrix_values)
  ! On-disk format of rows/columns is 32-bit integer: the providers
  ! are integer(size_t), so convert at the boundary.
  allocate(rows4(N_det), cols4(N_det))
  rows4 = int(psi_bilinear_matrix_rows,4)
  cols4 = int(psi_bilinear_matrix_columns,4)
  call ezfio_set_spindeterminants_psi_coef_matrix_rows(rows4)
  call ezfio_set_spindeterminants_psi_coef_matrix_columns(cols4)
  deallocate(rows4, cols4)

end

subroutine read_spindeterminants
 use sizet
  use bitmasks
  implicit none
  BEGIN_DOC
  ! Reads the wave function from the spindeterminants node of the
  ! |EZFIO| file: the unique alpha and beta determinants and the
  ! sparse coefficient matrix (rows, columns, values) of the
  ! bilinear form $D_\alpha^\dagger C D_\beta$, then calls
  ! :c:func:`wf_of_psi_bilinear_matrix` to fill
  ! :c:data:`psi_det` and :c:data:`psi_coef`.
  END_DOC
  integer(size_t)                :: k
  integer, allocatable         :: rows4(:), cols4(:)
  integer                        :: n_det4, n_det_alpha4, n_det_beta4

  call ezfio_get_spindeterminants_n_det(n_det4)
  N_det = n_det4
  call ezfio_get_spindeterminants_n_states(N_states)
  TOUCH N_det N_states

  call ezfio_get_spindeterminants_n_det_alpha(n_det_alpha4)
  N_det_alpha_unique = n_det_alpha4
  call ezfio_get_spindeterminants_n_det_beta(n_det_beta4)
  N_det_beta_unique = n_det_beta4
  call ezfio_get_spindeterminants_psi_coef_matrix_values(psi_bilinear_matrix_values)
  ! On-disk format of rows/columns is 32-bit integer: read into a
  ! temporary and convert at the boundary.
  allocate(rows4(N_det), cols4(N_det))
  call ezfio_get_spindeterminants_psi_coef_matrix_rows(rows4)
  call ezfio_get_spindeterminants_psi_coef_matrix_columns(cols4)
  psi_bilinear_matrix_rows = rows4
  psi_bilinear_matrix_columns = cols4
  deallocate(rows4, cols4)
  call ezfio_get_spindeterminants_psi_det_alpha(psi_det_alpha_unique)
  call ezfio_get_spindeterminants_psi_det_beta(psi_det_beta_unique)
  do k=1,N_det
    psi_bilinear_matrix_order(k) = k
  enddo
  TOUCH psi_bilinear_matrix_values psi_bilinear_matrix_rows psi_bilinear_matrix_columns N_det_alpha_unique N_det_beta_unique psi_det_alpha_unique psi_det_beta_unique psi_bilinear_matrix_order

  call wf_of_psi_bilinear_matrix(.True.)

end

 BEGIN_PROVIDER [ double precision, det_alpha_norm, (N_det_alpha_unique) ]
&BEGIN_PROVIDER [ double precision, det_beta_norm, (N_det_beta_unique) ]
  implicit none
  BEGIN_DOC
  ! Norm of the $\alpha$ and $\beta$ spin determinants in the wave function:
  !
  ! $||D_\alpha||_i = \sum_j C_{ij}^2$
  END_DOC

  integer(size_t)                :: i,j,k
  integer                        :: l
  double precision               :: f

  det_alpha_norm = 0.d0
  det_beta_norm  = 0.d0
  do k=1,N_det
    i = psi_bilinear_matrix_rows(k)
    j = psi_bilinear_matrix_columns(k)
    f = 0.d0
    do l=1,N_states
      f += psi_bilinear_matrix_values(k,l)*psi_bilinear_matrix_values(k,l) * state_average_weight(l)
    enddo
    det_alpha_norm(i) += f
    det_beta_norm(j)  += f
  enddo
  det_alpha_norm = det_alpha_norm
  det_beta_norm = det_beta_norm

END_PROVIDER


!==============================================================================!
!                                                                              !
!                               Alpha x Beta Matrix                            !
!                                                                              !
!==============================================================================!

 BEGIN_PROVIDER  [ double precision, psi_bilinear_matrix_values, (N_det,N_states) ]
&BEGIN_PROVIDER [ integer(size_t), psi_bilinear_matrix_rows   , (N_det) ]
&BEGIN_PROVIDER [ integer(size_t), psi_bilinear_matrix_columns, (N_det) ]
&BEGIN_PROVIDER [ integer(size_t), psi_bilinear_matrix_order  , (N_det) ]
  use bitmasks
  implicit none
  BEGIN_DOC
  ! Sparse coefficient matrix if the wave function is expressed in a bilinear form :
  !  $D_\alpha^\dagger.C.D_\beta$
  !
  ! Rows are $\alpha$ determinants and columns are $\beta$.
  !
  ! Order refers to psi_det
  END_DOC
  integer(size_t)                :: i,j,k
  integer                        :: l
  integer(bit_kind)              :: tmp_det(N_int,2)
  integer(size_t), external      :: get_index_in_psi_det_sorted_bit


  PROVIDE psi_coef_sorted_bit

  ! The parallel loop below calls get_index_in_psi_det_{alpha,beta}_unique,
  ! which carry IRPF90's lazy-build guard (a non-atomic check-then-act).
  ! IRPF90 auto-detects the dependency on psi_det_alpha_unique (via the
  ! N_det_alpha_unique reference in to_sort) but NOT on psi_det_beta_unique
  ! (N_det_beta_unique appears only in an ASSERT, which the static analysis
  ! ignores).  If psi_det_beta_unique is not already built when the parallel
  ! region runs, several threads build it at the same time: a data race that
  ! corrupts the array and N_det_beta_unique and aborts (qp_bug) at
  ! OMP_NUM_THREADS >= 2.  Build both explicitly, serially, here so the
  ! guards are no-ops for every worker.
  PROVIDE psi_det_alpha_unique psi_det_beta_unique

  integer*8, allocatable         :: to_sort(:)
  integer(size_t), external      :: get_index_in_psi_det_alpha_unique
  integer(size_t), external      :: get_index_in_psi_det_beta_unique
  allocate(to_sort(N_det))
  !$OMP PARALLEL DO DEFAULT(SHARED) PRIVATE(i,j,k,l)
  do k=1,N_det
    i = get_index_in_psi_det_alpha_unique(psi_det(1,1,k),N_int)
    ASSERT (i>0)
    ASSERT (i<=N_det_alpha_unique)

    j = get_index_in_psi_det_beta_unique (psi_det(1,2,k),N_int)
    ASSERT (j>0)
    ASSERT (j<=N_det_beta_unique)

    do l=1,N_states
      psi_bilinear_matrix_values(k,l) = psi_coef(k,l)
    enddo
    psi_bilinear_matrix_rows(k) = i
    psi_bilinear_matrix_columns(k) = j
    to_sort(k) = int(N_det_alpha_unique,8) * int(j-1,8) + int(i,8)
    ASSERT (to_sort(k) > 0_8)
    psi_bilinear_matrix_order(k) = k
  enddo
  !$OMP END PARALLEL DO
  call i8sort_big(to_sort, psi_bilinear_matrix_order, N_det)
  !$OMP PARALLEL
  !$OMP SINGLE
  call i8set_order_big(psi_bilinear_matrix_rows, &
      psi_bilinear_matrix_order,N_det)
  !$OMP END SINGLE
  !$OMP SINGLE
  call i8set_order_big(psi_bilinear_matrix_columns, &
      psi_bilinear_matrix_order,N_det)
  !$OMP END SINGLE
  !$OMP DO
  do l=1,N_states
    call dset_order_big(psi_bilinear_matrix_values(1,l), &
        psi_bilinear_matrix_order,N_det)
  enddo
  !$OMP END DO
  !$OMP END PARALLEL
  deallocate(to_sort)
  ASSERT (minval(psi_bilinear_matrix_rows) == 1)
  ASSERT (minval(psi_bilinear_matrix_columns) == 1)
  ASSERT (minval(psi_bilinear_matrix_order) == 1)
  ASSERT (maxval(psi_bilinear_matrix_rows) == N_det_alpha_unique)
  ASSERT (maxval(psi_bilinear_matrix_columns) == N_det_beta_unique)
  ASSERT (maxval(psi_bilinear_matrix_order) == N_det)

END_PROVIDER


BEGIN_PROVIDER [ integer(size_t), psi_bilinear_matrix_order_reverse , (N_det) ]
  use bitmasks
  implicit none
  BEGIN_DOC
  ! Order which allows to go from :c:data:`psi_bilinear_matrix` to :c:data:`psi_det`
  END_DOC
  integer(size_t)                :: k
  !$OMP PARALLEL DO DEFAULT(SHARED) PRIVATE(k)
  do k=1,N_det
    psi_bilinear_matrix_order_reverse(psi_bilinear_matrix_order(k)) = k
  enddo
  !$OMP END PARALLEL DO
  ASSERT (minval(psi_bilinear_matrix_order) == 1)
  ASSERT (maxval(psi_bilinear_matrix_order) == N_det)
END_PROVIDER


BEGIN_PROVIDER [ integer(size_t), psi_bilinear_matrix_columns_loc, (N_det_beta_unique+1) ]
  use bitmasks
  implicit none
  BEGIN_DOC
  ! Sparse coefficient matrix if the wave function is expressed in a bilinear form :
  !
  ! $D_\alpha^\dagger.C.D_\beta$
  !
  ! Rows are $\alpha$ determinants and columns are $\beta$.
  !
  ! Order refers to :c:data:`psi_det`
  END_DOC
  integer                        :: i,j
  integer(size_t)                :: k,l

  l = psi_bilinear_matrix_columns(1)
  psi_bilinear_matrix_columns_loc(l) = 1
  !$OMP PARALLEL DO DEFAULT(SHARED) PRIVATE(k,l)
  do k=2,N_det
    if (psi_bilinear_matrix_columns(k) == psi_bilinear_matrix_columns(k-1)) then
      cycle
    else
      l = psi_bilinear_matrix_columns(k)
      psi_bilinear_matrix_columns_loc(l) = k
    endif
    if (psi_bilinear_matrix_columns(k) < 1) then
      print *, '(psi_bilinear_matrix_columns(k) < 1)'
      stop -1
    endif
  enddo
  !$OMP END PARALLEL DO
  psi_bilinear_matrix_columns_loc(N_det_beta_unique+1) = N_det+1
  ASSERT (minval(psi_bilinear_matrix_columns_loc) == 1)
  ASSERT (maxval(psi_bilinear_matrix_columns_loc) == N_det+1)

END_PROVIDER

 BEGIN_PROVIDER  [ double precision, psi_bilinear_matrix_transp_values, (N_det,N_states) ]
&BEGIN_PROVIDER [ integer(size_t), psi_bilinear_matrix_transp_rows   , (N_det) ]
&BEGIN_PROVIDER [ integer(size_t), psi_bilinear_matrix_transp_columns, (N_det) ]
&BEGIN_PROVIDER [ integer(size_t), psi_bilinear_matrix_transp_order  , (N_det) ]
  use bitmasks
  implicit none
  BEGIN_DOC
  ! Transpose of :c:data:`psi_bilinear_matrix`
  !
  ! $D_\beta^\dagger.C^\dagger.D_\alpha$
  !
  ! Rows are $\alpha$ determinants and columns are $\beta$, but the matrix is stored in row major
  ! format.
  END_DOC
  integer(size_t)                :: i,j,k
  integer                        :: l

  PROVIDE psi_coef_sorted_bit

  integer*8, allocatable         :: to_sort(:)
  allocate(to_sort(N_det))
  !$OMP PARALLEL DEFAULT(SHARED) PRIVATE(i,j,k,l)
  do l=1,N_states
    !$OMP DO
    do k=1,N_det
      psi_bilinear_matrix_transp_values (k,l) = psi_bilinear_matrix_values (k,l)
    enddo
    !$OMP ENDDO NOWAIT
  enddo
  !$OMP DO
  do k=1,N_det
    psi_bilinear_matrix_transp_columns(k) = psi_bilinear_matrix_columns(k)
    ASSERT (psi_bilinear_matrix_transp_columns(k) > 0)
    ASSERT (psi_bilinear_matrix_transp_columns(k) <= N_det)

    psi_bilinear_matrix_transp_rows   (k) = psi_bilinear_matrix_rows   (k)
    ASSERT (psi_bilinear_matrix_transp_rows(k) > 0)
    ASSERT (psi_bilinear_matrix_transp_rows(k) <= N_det)

    i = psi_bilinear_matrix_transp_columns(k)
    j = psi_bilinear_matrix_transp_rows   (k)
    to_sort(k) = int(N_det_beta_unique,8) * int(j-1,8) + int(i,8)
    ASSERT (to_sort(k) > 0)
    psi_bilinear_matrix_transp_order(k) = k
  enddo
  !$OMP ENDDO
  !$OMP END PARALLEL
  call i8sort_big(to_sort, psi_bilinear_matrix_transp_order, N_det)
  call i8set_order_big(psi_bilinear_matrix_transp_rows, &
      psi_bilinear_matrix_transp_order,N_det)
  call i8set_order_big(psi_bilinear_matrix_transp_columns, &
      psi_bilinear_matrix_transp_order,N_det)
  !$OMP PARALLEL DO DEFAULT(SHARED) PRIVATE(l)
  do l=1,N_states
    call dset_order_big(psi_bilinear_matrix_transp_values(1,l), &
        psi_bilinear_matrix_transp_order,N_det)
  enddo
  !$OMP END PARALLEL DO
  deallocate(to_sort)
  ASSERT (minval(psi_bilinear_matrix_transp_columns) == 1)
  ASSERT (minval(psi_bilinear_matrix_transp_rows) == 1)
  ASSERT (minval(psi_bilinear_matrix_transp_order) == 1)
  ASSERT (maxval(psi_bilinear_matrix_transp_columns) == N_det_beta_unique)
  ASSERT (maxval(psi_bilinear_matrix_transp_rows) == N_det_alpha_unique)
  ASSERT (maxval(psi_bilinear_matrix_transp_order) == N_det)

END_PROVIDER

BEGIN_PROVIDER [ integer(size_t), psi_bilinear_matrix_transp_rows_loc, (N_det_alpha_unique+1) ]
  use bitmasks
  implicit none
  BEGIN_DOC
  ! Location of the columns in the :c:data:`psi_bilinear_matrix`
  END_DOC
  integer                        :: i,j
  integer(size_t)                :: k,l

  l = psi_bilinear_matrix_transp_rows(1)
  psi_bilinear_matrix_transp_rows_loc(l) = 1
  !$OMP PARALLEL DO DEFAULT(SHARED) PRIVATE(k,l)
  do k=2,N_det
    if (psi_bilinear_matrix_transp_rows(k) == psi_bilinear_matrix_transp_rows(k-1)) then
      cycle
    else
      l = psi_bilinear_matrix_transp_rows(k)
      psi_bilinear_matrix_transp_rows_loc(l) = k
    endif
  enddo
  !$OMP END PARALLEL DO
  psi_bilinear_matrix_transp_rows_loc(N_det_alpha_unique+1) = N_det+1
  ASSERT (minval(psi_bilinear_matrix_transp_rows_loc) == 1)
  ASSERT (maxval(psi_bilinear_matrix_transp_rows_loc) == N_det+1)

END_PROVIDER

BEGIN_PROVIDER [ integer(size_t), psi_bilinear_matrix_order_transp_reverse , (N_det) ]
  use bitmasks
  implicit none
  BEGIN_DOC
  ! Order which allows to go from :c:data:`psi_bilinear_matrix_order_transp` to
  ! :c:data:`psi_bilinear_matrix`
  END_DOC
  integer(size_t)                :: k
  psi_bilinear_matrix_order_transp_reverse = -1
  !$OMP PARALLEL DO DEFAULT(SHARED) PRIVATE(k)
  do k=1,N_det
    psi_bilinear_matrix_order_transp_reverse(psi_bilinear_matrix_transp_order(k)) = k
  enddo
  !$OMP END PARALLEL DO
  ASSERT (minval(psi_bilinear_matrix_order_transp_reverse) == 1)
  ASSERT (maxval(psi_bilinear_matrix_order_transp_reverse) == N_det)
END_PROVIDER


BEGIN_PROVIDER [ double precision, psi_bilinear_matrix, (N_det_alpha_unique,N_det_beta_unique,N_states) ]
  implicit none
  BEGIN_DOC
  ! Coefficient matrix if the wave function is expressed in a bilinear form :
  !
  ! $D_\alpha^\dagger.C.D_\beta$
  END_DOC
  integer(size_t)                :: i,j,k
  integer                        :: istate
  psi_bilinear_matrix = 0.d0
  do k=1,N_det
    i = psi_bilinear_matrix_rows(k)
    j = psi_bilinear_matrix_columns(k)
    do istate=1,N_states
      psi_bilinear_matrix(i,j,istate) = psi_bilinear_matrix_values(k,istate)
    enddo
  enddo
END_PROVIDER

subroutine create_wf_of_psi_bilinear_matrix(truncate)
  use bitmasks
  implicit none
  BEGIN_DOC
  ! Generates a wave function containing all possible products
  ! of $\alpha$ and $\beta$ determinants
  END_DOC
  logical, intent(in)            :: truncate

  call generate_all_alpha_beta_det_products
  call update_wf_of_psi_bilinear_matrix(truncate)

end

subroutine update_wf_of_psi_bilinear_matrix(truncate)
 use sizet
  use bitmasks
  implicit none
  BEGIN_DOC
  ! Updates a wave function when psi_bilinear_matrix was modified
  END_DOC
  logical, intent(in)            :: truncate
  integer(size_t)                :: i,j,k
  integer(bit_kind)              :: tmp_det(N_int,2)
  integer(size_t)                :: idx
  integer(size_t), external      :: get_index_in_psi_det_sorted_bit
  double precision               :: norm(N_states)
  PROVIDE psi_bilinear_matrix

  norm = 0.d0
  !$OMP PARALLEL DO DEFAULT(NONE)                                    &
      !$OMP PRIVATE(i,j,k,idx,tmp_det)                               &
      !$OMP SHARED(N_det_alpha_unique, N_det_beta_unique, N_det,     &
      !$OMP N_int, N_states, norm, psi_det_beta_unique,              &
      !$OMP psi_det_alpha_unique, psi_bilinear_matrix,               &
      !$OMP psi_coef_sorted_bit)
  do j=1,N_det_beta_unique
    do k=1,N_int
      tmp_det(k,2) = psi_det_beta_unique(k,j)
    enddo
    do i=1,N_det_alpha_unique
      do k=1,N_int
        tmp_det(k,1) = psi_det_alpha_unique(k,i)
      enddo
      idx = get_index_in_psi_det_sorted_bit(tmp_det,N_int)
      if (idx > 0) then
        do k=1,N_states
          psi_coef_sorted_bit(idx,k) = psi_bilinear_matrix(i,j,k)
          !$OMP ATOMIC
          norm(k) += psi_bilinear_matrix(i,j,k)*psi_bilinear_matrix(i,j,k)
        enddo
      endif
    enddo
  enddo
  !$OMP END PARALLEL DO

  do k=1,N_states
    norm(k) = 1.d0/dsqrt(norm(k))
    do i=1,N_det
      psi_coef_sorted_bit(i,k) = psi_coef_sorted_bit(i,k)*norm(k)
    enddo
  enddo
  psi_det  = psi_det_sorted_bit
  psi_coef = psi_coef_sorted_bit
  TOUCH psi_det psi_coef N_det_beta_unique N_det_alpha_unique psi_det_beta_unique psi_det_alpha_unique
  psi_det  = psi_det_sorted
  psi_coef = psi_coef_sorted
  norm(1) = 0.d0
  do i=1,N_det
    norm(1) += psi_average_norm_contrib_sorted(i)
    if (truncate) then
      if (norm(1) >= 1.d0) then
        exit
      endif
      if (psi_average_norm_contrib_sorted(i) == 0.d0) then
        exit
      endif
    endif
  enddo
  N_det = min(i,N_det)
  SOFT_TOUCH psi_det psi_coef N_det N_det_beta_unique N_det_alpha_unique psi_det_beta_unique psi_det_alpha_unique

end

subroutine generate_all_alpha_beta_det_products
 use sizet
  implicit none
  BEGIN_DOC
  ! Creates a wave function from all possible $\alpha \times \beta$ determinants
  END_DOC
  integer(size_t)                :: i,j,k,l
  integer                        :: iproc
  integer(size_t), external      :: get_index_in_psi_det_sorted_bit
  integer(bit_kind), allocatable :: tmp_det(:,:,:)
  logical, external              :: is_in_wavefunction
  PROVIDE H_apply_buffer_allocated

  !$OMP PARALLEL DEFAULT(NONE) SHARED(psi_coef_sorted_bit,N_det_beta_unique,&
      !$OMP N_det_alpha_unique, N_int, psi_det_alpha_unique, psi_det_beta_unique,&
      !$OMP N_det)                                                   &
      !$OMP PRIVATE(i,j,k,l,tmp_det,iproc)
  !$ iproc = omp_get_thread_num()
  allocate (tmp_det(N_int,2,N_det_alpha_unique))
  !$OMP DO SCHEDULE(static,8)
  do j=1,N_det_beta_unique
    l = 1
    do i=1,N_det_alpha_unique
      do k=1,N_int
        tmp_det(k,1,l) = psi_det_alpha_unique(k,i)
        tmp_det(k,2,l) = psi_det_beta_unique (k,j)
      enddo
      if (.not.is_in_wavefunction(tmp_det(1,1,l),int(N_int,size_t))) then
        l = l+1
      endif
    enddo
    call fill_H_apply_buffer_no_selection(l-1, tmp_det, N_int, iproc)
  enddo
  !$OMP END DO
  deallocate(tmp_det)
  !$OMP END PARALLEL
  call copy_H_apply_buffer_to_wf
  SOFT_TOUCH psi_det psi_coef N_det N_det_beta_unique N_det_alpha_unique psi_det_alpha_unique psi_det_beta_unique
end




subroutine copy_psi_bilinear_to_psi(psi, isize)
 use sizet
  implicit none
  BEGIN_DOC
  ! Overwrites :c:data:`psi_det` and :c:data:`psi_coef` with the wave function
  ! in bilinear order
  END_DOC
  integer(size_t), intent(in)    :: isize
  integer(bit_kind), intent(out) :: psi(N_int,2,isize)
  integer(size_t)                :: i,j,k
  integer                        :: l
  do k=1,isize
    i = psi_bilinear_matrix_rows(k)
    j = psi_bilinear_matrix_columns(k)
    psi(1:N_int,1,k) = psi_det_alpha_unique(1:N_int,i)
    psi(1:N_int,2,k) = psi_det_beta_unique(1:N_int,j)
  enddo
end


use mmap_module

 BEGIN_PROVIDER [ integer*8, singles_alpha_csc_idx, (N_det_alpha_unique+1) ]
&BEGIN_PROVIDER [ integer*8, singles_alpha_csc_size ]
  implicit none
  BEGIN_DOC
  ! singles_alpha_csc_size : Dimension of the :c:data:`singles_alpha_csc` array
  !
  ! singles_alpha_csc_idx  : Index where the single excitations of determinant i start
  END_DOC
  integer(size_t)                :: i
  integer(size_t)                :: j
  integer(size_t), allocatable   :: idx0(:), s(:)
  allocate (idx0(N_det_alpha_unique))
  do i=1, N_det_alpha_unique
    idx0(i) = i
  enddo

  !$OMP PARALLEL DEFAULT(NONE)                                 &
      !$OMP   SHARED(N_det_alpha_unique, psi_det_alpha_unique, &
      !$OMP          idx0, N_int, singles_alpha_csc_idx)       &
      !$OMP   PRIVATE(i,s,j)
  allocate (s(N_det_alpha_unique))
  !$OMP DO SCHEDULE(static,64)
  do i=1, N_det_alpha_unique
    call get_all_spin_singles(                                       &
        psi_det_alpha_unique, idx0, psi_det_alpha_unique(1,i), N_int,&
        N_det_alpha_unique, s, j)
    singles_alpha_csc_idx(i+1) = int(j,8)
  enddo
  !$OMP END DO
  deallocate(s)
  !$OMP END PARALLEL
  deallocate(idx0)

  singles_alpha_csc_idx(1) = 1_8
  do i=2, N_det_alpha_unique+1
    singles_alpha_csc_idx(i) = singles_alpha_csc_idx(i) + singles_alpha_csc_idx(i-1)
  enddo
  singles_alpha_csc_size = singles_alpha_csc_idx(N_det_alpha_unique+1)
END_PROVIDER


BEGIN_PROVIDER [ integer(size_t), singles_alpha_csc, (singles_alpha_csc_size) ]
  implicit none
  BEGIN_DOC
  ! Indices of all single excitations
  END_DOC
  integer(size_t)                :: i
  integer(size_t)                :: k
  integer(size_t), allocatable   :: idx0(:)
  allocate (idx0(N_det_alpha_unique))
  do i=1, N_det_alpha_unique
    idx0(i) = i
  enddo

  !$OMP PARALLEL DO DEFAULT(NONE)                                    &
      !$OMP   SHARED(N_det_alpha_unique, psi_det_alpha_unique,       &
      !$OMP          idx0, N_int, singles_alpha_csc, singles_alpha_csc_idx)&
      !$OMP   PRIVATE(i,k) SCHEDULE(static)
  do i=1, N_det_alpha_unique
    call get_all_spin_singles(                                       &
        psi_det_alpha_unique, idx0, psi_det_alpha_unique(1,i), N_int,&
        N_det_alpha_unique, singles_alpha_csc(singles_alpha_csc_idx(i)),&
        k)
  enddo
  !$OMP END PARALLEL DO
  deallocate(idx0)

END_PROVIDER

BEGIN_PROVIDER [ type(mmap_type), singles_alpha_csc_map ]
  implicit none
  BEGIN_DOC
  ! Indices of all single excitations
  END_DOC
  integer(size_t)                :: i
  integer(size_t)                :: k
  integer(size_t), allocatable   :: idx0(:)

  call mmap_create_i8('', (/ 1_8*singles_alpha_csc_size /), &
                           .False., .False., singles_alpha_csc_map)

  allocate (idx0(N_det_alpha_unique))
  do i=1, N_det_alpha_unique
    idx0(i) = i
  enddo

  !$OMP PARALLEL DO DEFAULT(NONE)                                    &
      !$OMP   SHARED(N_det_alpha_unique, psi_det_alpha_unique,       &
      !$OMP          idx0, N_int, singles_alpha_csc_map, singles_alpha_csc_idx)&
      !$OMP   PRIVATE(i,k) SCHEDULE(static)
  do i=1, N_det_alpha_unique
    call get_all_spin_singles(                                       &
        psi_det_alpha_unique, idx0, psi_det_alpha_unique(1,i),       &
        N_int, N_det_alpha_unique,                                   &
        singles_alpha_csc_map%i81(                                   &
            singles_alpha_csc_idx(i):singles_alpha_csc_idx(i)+       &
            N_det_alpha_unique-1),                                   &
        k)
  enddo
  !$OMP END PARALLEL DO
  deallocate(idx0)

END_PROVIDER


 BEGIN_PROVIDER [ integer*8, singles_beta_csc_idx, (N_det_beta_unique+1) ]
&BEGIN_PROVIDER [ integer*8, singles_beta_csc_size ]
  implicit none
  BEGIN_DOC
  ! singles_beta_csc_size : Dimension of the :c:data:`singles_beta_csc` array
  !
  ! singles_beta_csc_idx  : Index where the single excitations of determinant i start
  END_DOC
  integer(size_t)                :: i
  integer(size_t)                :: j
  integer(size_t), allocatable   :: idx0(:), s(:)
  allocate (idx0(N_det_beta_unique))
  do i=1, N_det_beta_unique
    idx0(i) = i
  enddo

  !$OMP PARALLEL DEFAULT(NONE)                                     &
      !$OMP   SHARED(N_det_beta_unique, psi_det_beta_unique,       &
      !$OMP          idx0, N_int, singles_beta_csc_idx)            &
      !$OMP   PRIVATE(i,s,j)
  allocate (s(N_det_beta_unique))
  !$OMP DO SCHEDULE(static)
  do i=1, N_det_beta_unique
    call get_all_spin_singles(                                       &
        psi_det_beta_unique, idx0, psi_det_beta_unique(1,i), N_int,&
        N_det_beta_unique, s, j)
    singles_beta_csc_idx(i+1) = int(j,8)
  enddo
  !$OMP END DO
  deallocate(s)
  !$OMP END PARALLEL
  deallocate(idx0)

  singles_beta_csc_idx(1) = 1_8
  do i=2, N_det_beta_unique+1
    singles_beta_csc_idx(i) = singles_beta_csc_idx(i) + singles_beta_csc_idx(i-1)
  enddo
  singles_beta_csc_size = singles_beta_csc_idx(N_det_beta_unique+1)
END_PROVIDER


BEGIN_PROVIDER [ integer(size_t), singles_beta_csc, (singles_beta_csc_size) ]
  implicit none
  BEGIN_DOC
  ! Indices of all single excitations
  END_DOC
  integer(size_t)                :: i
  integer(size_t)                :: k
  integer(size_t), allocatable   :: idx0(:)
  allocate (idx0(N_det_beta_unique))
  do i=1, N_det_beta_unique
    idx0(i) = i
  enddo

  !$OMP PARALLEL DO DEFAULT(NONE)                                    &
      !$OMP   SHARED(N_det_beta_unique, psi_det_beta_unique,       &
      !$OMP          idx0, N_int, singles_beta_csc, singles_beta_csc_idx)&
      !$OMP   PRIVATE(i,k) SCHEDULE(static)
  do i=1, N_det_beta_unique
    call get_all_spin_singles(                                       &
        psi_det_beta_unique, idx0, psi_det_beta_unique(1,i), N_int,&
        N_det_beta_unique, singles_beta_csc(singles_beta_csc_idx(i)),&
        k)
  enddo
  !$OMP END PARALLEL DO
  deallocate(idx0)

END_PROVIDER

BEGIN_PROVIDER [ type(mmap_type), singles_beta_csc_map ]
  implicit none
  BEGIN_DOC
  ! Indices of all single excitations
  END_DOC
  integer(size_t)                :: i
  integer(size_t)                :: k
  integer(size_t), allocatable   :: idx0(:)

  call mmap_create_i8('', (/ 1_8*singles_beta_csc_size /), &
                           .False., .False., singles_beta_csc_map)

  allocate (idx0(N_det_beta_unique))
  do i=1, N_det_beta_unique
    idx0(i) = i
  enddo

  !$OMP PARALLEL DO DEFAULT(NONE)                                    &
      !$OMP   SHARED(N_det_beta_unique, psi_det_beta_unique,       &
      !$OMP          idx0, N_int, singles_beta_csc_map, singles_beta_csc_idx)&
      !$OMP   PRIVATE(i,k) SCHEDULE(static)
  do i=1, N_det_beta_unique
    call get_all_spin_singles(                                       &
        psi_det_beta_unique, idx0, psi_det_beta_unique(1,i),         &
        N_int, N_det_beta_unique,                                    &
        singles_beta_csc_map%i81(                                    &
            singles_beta_csc_idx(i):singles_beta_csc_idx(i)+         &
            N_det_beta_unique-1),                                    &
        k)
  enddo
  !$OMP END PARALLEL DO
  deallocate(idx0)

END_PROVIDER


subroutine wf_of_psi_bilinear_matrix(truncate)
 use sizet
  use bitmasks
  implicit none
  BEGIN_DOC
  ! Generate a wave function containing all possible products
  ! of $\alpha$ and $\beta$ determinants
  END_DOC
  logical, intent(in)            :: truncate
  integer(size_t)                :: i,j,k
  integer(bit_kind)              :: tmp_det(N_int,2)
  integer(size_t)                :: idx
  integer(size_t), external      :: get_index_in_psi_det_sorted_bit
  double precision               :: norm(N_states)

  do k=1,N_det
    i = psi_bilinear_matrix_rows(k)
    j = psi_bilinear_matrix_columns(k)
    psi_det(1:N_int,1,k) = psi_det_alpha_unique(1:N_int,i)
    psi_det(1:N_int,2,k) = psi_det_beta_unique (1:N_int,j)
  enddo
  psi_coef(1:N_det,1:N_states) = psi_bilinear_matrix_values(1:N_det,1:N_states)
  TOUCH psi_det psi_coef

  psi_det   = psi_det_sorted
  psi_coef  = psi_coef_sorted
  do while (sum( dabs(psi_coef(N_det,1:N_states)) ) == 0.d0)
    N_det -= 1
  enddo
  SOFT_TOUCH psi_det psi_coef N_det

end

