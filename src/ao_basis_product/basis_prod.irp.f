use sizet
BEGIN_PROVIDER [ double precision, ao_basis_prod_threshold ]
 implicit none
 BEGIN_DOC
 ! Threshold to select a product of basis functions
 END_DOC
 ao_basis_prod_threshold = ao_one_e_integrals_threshold

END_PROVIDER

BEGIN_PROVIDER [ integer(size_t), basis_prod_num ]
  implicit none
  BEGIN_DOC
  ! Maximum number of basis functions for the projector
  END_DOC
  basis_prod_num = int(ao_num,size_t) * (ao_num+1) / 2
!  basis_prod_num = ao_num 
END_PROVIDER

BEGIN_PROVIDER [ integer, basis_prod_idx, (2,basis_prod_num) ]
  implicit none
  BEGIN_DOC
  ! Indices of main basis to create projector basis
  END_DOC
  integer(size_t) :: a
  integer :: i,j
  a=0
  do j=1,ao_num
     do i=1,j
        if (ao_overlap_abs(i,j) > ao_basis_prod_threshold) then
          a = a+1
          basis_prod_idx(1,a) = i
          basis_prod_idx(2,a) = j
        endif
     enddo
  enddo
!
!   a=0
!   do i=1,ao_num
!         a = a+1
!         basis_prod_idx(1,a) = i
!         basis_prod_idx(2,a) = i
!   enddo

  basis_prod_num = a
  SOFT_TOUCH basis_prod_num
END_PROVIDER

double precision function general_overlap_integral(dim,            &
     P_new,P_center,fact_p,p,p_inv,iorder_p,                       &
     Q_new,Q_center,fact_q,q,q_inv,iorder_q)
  implicit none
  BEGIN_DOC
  ! Computes the overlap integral <p|q> where p,q are products of primitives
  END_DOC
  integer,intent(in)             :: dim
  include 'utils/constants.include.F'
  double precision, intent(in)   :: P_new(0:max_dim,3),P_center(3),fact_p,p,p_inv
  double precision, intent(in)   :: Q_new(0:max_dim,3),Q_center(3),fact_q,q,q_inv
  integer, intent(in)            :: iorder_p(3)
  integer, intent(in)            :: iorder_q(3)

  double precision :: overlap, tmp
  double precision, external :: overlap_gaussian_x
  integer :: i,j,k

  general_overlap_integral = 1.d0
  do k=1,3
     tmp = 0.d0
     do i=0,iorder_p(k)
        do j=0,iorder_q(k)
           tmp += P_new(i,k)* Q_new(j,k) * overlap_gaussian_x(P_center(k), Q_center(k), p, q, i, j, dim)
        enddo
     enddo
     general_overlap_integral *= tmp
     if (tmp == 0.d0) exit
  enddo
  general_overlap_integral *= fact_p * fact_q
end function general_overlap_integral

double precision function basis_prod_overlap_func(a,b)
 use sizet
  implicit none
  BEGIN_DOC
  ! Overlap matrix element of the basis of products
  END_DOC
  include 'constants.include.F'

  integer(size_t), intent(in)      :: a,b
  double precision, external     :: general_overlap_integral
  double precision, external     :: ao_two_e_integral_general

  integer(size_t) :: i,j,k,l
  i = basis_prod_idx(1,a)
  k = basis_prod_idx(2,a)
  j = basis_prod_idx(1,b)
  l = basis_prod_idx(2,b)
  if (ao_overlap_abs(i,j)*ao_overlap_abs(k,l) > ao_basis_prod_threshold) then
    basis_prod_overlap_func = ao_two_e_integral_general(i,j,k,l,general_overlap_integral)
  else
    basis_prod_overlap_func = 0.d0
  endif

end function basis_prod_overlap_func

 BEGIN_PROVIDER [ double precision, basis_prod_overlap, (basis_prod_num, basis_prod_num) ]
&BEGIN_PROVIDER [ double precision, basis_prod_overlap_inv, (basis_prod_num, basis_prod_num) ]
  implicit none
  BEGIN_DOC
  ! Overlap matrix of the basis of products
  END_DOC
  integer(size_t)                :: a,b
  double precision, external     :: basis_prod_overlap_func

  basis_prod_overlap(1,1) = basis_prod_overlap_func(1_size_t,1_size_t)
  !$OMP PARALLEL DO PRIVATE(a,b) SCHEDULE(guided)
  do a=2,basis_prod_num
     basis_prod_overlap(a,a) = basis_prod_overlap_func(a,a)
  enddo
  !$OMP END PARALLEL DO

  !$OMP PARALLEL DO PRIVATE(a,b) SCHEDULE(guided)
  do a=1,basis_prod_num
     do b=1,a-1
        if (basis_prod_overlap(a,a)*basis_prod_overlap(b,b) > ao_basis_prod_threshold*ao_basis_prod_threshold) then
          basis_prod_overlap(b,a) = basis_prod_overlap_func(b,a)
        else
          basis_prod_overlap(b,a) = 0.d0
        endif
        basis_prod_overlap(a,b) = basis_prod_overlap(b,a)
     enddo
  enddo
  !$OMP END PARALLEL DO


  ! Eliminate linear dependencies

  double precision, allocatable :: U(:,:), D(:), Vt(:,:)
  allocate(U(basis_prod_num,basis_prod_num), D(basis_prod_num))
  allocate(Vt(basis_prod_num,basis_prod_num))
!
  call svd( &
       basis_prod_overlap, int(size(basis_prod_overlap,1),size_t), &
       U,  int(size(U,1),size_t), D, &
       Vt, int(size(Vt,1),size_t), &
       basis_prod_num,basis_prod_num)
!  call lapack_diag(D,U,basis_prod_overlap,basis_prod_num,basis_prod_num)
!
  double precision :: local_cutoff
  integer(size_t)   :: i, j, k, mm

  local_cutoff = 1.d-10
!  local_cutoff = -1.d-15
  mm=basis_prod_num
  do i=1,basis_prod_num
    if ( D(i) < local_cutoff) then
      mm = mm-1
      D(i) = 0.d0
    endif
    do j=1,basis_prod_num
      basis_prod_overlap(j,i) = 0.d0
      basis_prod_overlap_inv(j,i) = 0.d0
    enddo
  enddo

  if (mm < basis_prod_num) then
     print *,  'Removed Linear dependencies below ', local_cutoff
  endif

  double precision :: dk, dk_inv
  double precision, allocatable :: U2(:,:)
  allocate(U2(basis_prod_num,basis_prod_num))
  do k=1,basis_prod_num
     dk = D(k)
     do i=1,basis_prod_num
        U2(i,k) = U(i,k)*dk
     enddo
  enddo

  call dgemm('N','T', int(basis_prod_num,4), int(basis_prod_num,4), &
       int(basis_prod_num,4), 1.d0, &
       U2, int(basis_prod_num,4), U, int(basis_prod_num,4), 0.d0, &
       basis_prod_overlap, int(basis_prod_num,4))

  do k=1,basis_prod_num
     if (D(k) == 0.d0) then
       dk = 0.d0
     else
       dk = 1.d0/D(k)
    endif
     do i=1,basis_prod_num
        U2(i,k) = U(i,k)*dk
     enddo
  enddo

  call dgemm('N','T', int(basis_prod_num,4), int(basis_prod_num,4), &
       int(basis_prod_num,4), 1.d0, &
       U2, int(basis_prod_num,4), U, int(basis_prod_num,4), 0.d0, &
       basis_prod_overlap_inv, int(basis_prod_num,4))

  deallocate(U,U2,D)
!  deallocate(Vt)
END_PROVIDER

