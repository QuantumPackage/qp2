
use sizet

! ---

double precision function bi_ortho_mo_ints(l, k, j, i)

  BEGIN_DOC
  !
  ! <mo^L_k mo^L_l | V^TC(r_12) | mo^R_i mo^R_j>
  !
  ! WARNING :: very naive, super slow, only used to DEBUG.
  !
  END_DOC

  implicit none
  integer, intent(in) :: i, j, k, l
  integer             :: m, n, p, q

  bi_ortho_mo_ints = 0.d0
  do p = 1, ao_num
    do m = 1, ao_num
      do q = 1, ao_num
        do n = 1, ao_num
          !                                   p1h1p2h2   l1                  l2              r1               r2
          bi_ortho_mo_ints += ao_two_e_tc_tot(n,q,m,p) * mo_l_coef(m,l) * mo_l_coef(n,k) * mo_r_coef(p,j) * mo_r_coef(q,i)
        enddo
      enddo
    enddo
  enddo

end

! ---

BEGIN_PROVIDER [double precision, mo_bi_ortho_tc_two_e_chemist, (mo_num, mo_num, mo_num, mo_num)]

  BEGIN_DOC
  !
  ! mo_bi_ortho_tc_two_e_chemist(k,i,l,j) = <k l|V(r_12)|i j> where i,j are right MOs and k,l are left MOs
  !
  END_DOC

  implicit none
  integer                       :: i, j, k, l, m, n, p, q, s, r
  double precision              :: t1, t2, tt1, tt2
  double precision, allocatable :: a_jkp(:,:,:), a_kpq(:,:,:), ao_two_e_tc_tot_tmp(:,:,:)

  print *, ' PROVIDING mo_bi_ortho_tc_two_e_chemist ...'
  call wall_time(t1)
  call print_memory_usage()

  PROVIDE mo_r_coef mo_l_coef

  if(ao_to_mo_tc_n3) then

    print*, ' memory scale of TC ao -> mo: O(N3) '

    if(.not.read_tc_integ) then
       print *, 'read_tc_integ needs to be set to true'
       stop -1
    endif

    allocate(a_jkp(ao_num,ao_num,mo_num))
    allocate(a_kpq(ao_num,mo_num,mo_num))
    allocate(ao_two_e_tc_tot_tmp(ao_num,ao_num,ao_num))

    open(unit=11, form="unformatted", file=trim(ezfio_filename)//'/work/ao_two_e_tc_tot', action="read")

    call wall_time(tt1)

    mo_bi_ortho_tc_two_e_chemist(:,:,:,:) = 0.d0
    do l = 1, ao_num
      read(11) ao_two_e_tc_tot_tmp(:,:,:)

      do s = 1, mo_num

        call dgemm( 'T', 'N', ao_num*ao_num, mo_num, ao_num, 1.d0              &
                  , ao_two_e_tc_tot_tmp(1,1,1), ao_num, mo_l_coef(1,1), ao_num &
                  , 0.d0, a_jkp(1,1,1), ao_num*ao_num)

        call dgemm( 'T', 'N', ao_num*mo_num, mo_num, ao_num, 1.d0 &
                  , a_jkp(1,1,1), ao_num, mo_r_coef(1,1), ao_num  &
                  , 0.d0, a_kpq(1,1,1), ao_num*mo_num)

        call dgemm( 'T', 'N', mo_num*mo_num, mo_num, ao_num, mo_r_coef(l,s) &
                  , a_kpq(1,1,1), ao_num, mo_l_coef(1,1), ao_num            &
                  , 1.d0, mo_bi_ortho_tc_two_e_chemist(1,1,1,s), mo_num*mo_num)

      enddo ! s

      if(l == 2) then
        call wall_time(tt2)
        print*, ' 1 / mo_num done in (min)', (tt2-tt1)/60.d0
        print*, ' estimated time required (min)', dble(mo_num-1)*(tt2-tt1)/60.d0
      elseif(l == 11) then
        call wall_time(tt2)
        print*, ' 10 / mo_num done in (min)', (tt2-tt1)/60.d0
        print*, ' estimated time required (min)', dble(mo_num-10)*(tt2-tt1)/(60.d0*10.d0)
      elseif(l == 101) then
        call wall_time(tt2)
        print*, ' 100 / mo_num done in (min)', (tt2-tt1)/60.d0
        print*, ' estimated time required (min)', dble(mo_num-100)*(tt2-tt1)/(60.d0*100.d0)
      endif
    enddo ! l

    close(11)

    deallocate(a_jkp, a_kpq, ao_two_e_tc_tot_tmp)

  else

    print*, ' memory scale of TC ao -> mo: O(N4) '

    ! in place: no other array of size ao_num^4
    PROVIDE ao_two_e_tc_tot
    call ao_to_mo_bi_ortho_chemist(ao_two_e_tc_tot, mo_bi_ortho_tc_two_e_chemist)
    FREE ao_two_e_tc_tot
  
  endif
  
  
 !! IF EFFECTIVE CORE OPERATOR THEN CANCEL ALL INTEGRALS INVOLVING CORE ORBITALS
  if(core_tc_op)then
   logical :: is_i_in_core, core_i, core_j, core_k, core_l
   do i = 1, mo_num
    core_i = is_i_in_core(int(i,size_t))
    do j = 1, mo_num
     core_j = is_i_in_core(int(j,size_t))
     do k = 1, mo_num
      core_k = is_i_in_core(int(k,size_t))
      do l = 1, mo_num
       core_l = is_i_in_core(int(l,size_t))
       if(core_i.or.core_j.or.core_k.or.core_l)then
        mo_bi_ortho_tc_two_e_chemist(l,k,j,i) = mo_bi_ortho_eri_two_e_chemist(l,k,j,i)
       endif
      enddo
     enddo
    enddo
   enddo
  endif

  call wall_time(t2)
  print *, ' WALL TIME for PROVIDING mo_bi_ortho_tc_two_e_chemist (min)', (t2-t1)/60.d0
  call print_memory_usage()

END_PROVIDER 

! ---

subroutine ao_to_mo_bi_ortho_chemist(A, B)

  BEGIN_DOC
  !
  ! B(k,i,l,j) = \sum_{pqrs} L(p,k) R(q,i) L(r,l) R(s,j) A(p,q,r,s)
  !
  ! where L and R are the left and right |MO| coefficients. A is overwritten:
  ! besides A and B, only small buffers are allocated.
  !
  END_DOC

  use sizet
  implicit none
  double precision, intent(inout) :: A(int(ao_num,size_t)*ao_num,int(ao_num,size_t)*ao_num)
  double precision, intent(out)   :: B(int(mo_num,size_t)*mo_num,int(mo_num,size_t)*mo_num)

  integer(size_t),  parameter     :: n_rows = 32
  integer(size_t)                 :: ao2, mo2, rs, lj, r0, r, nr
  double precision, allocatable   :: X(:,:), Y(:,:)

  PROVIDE mo_l_coef mo_r_coef

  ao2 = int(ao_num,size_t)*ao_num
  mo2 = int(mo_num,size_t)*mo_num

  !$OMP PARALLEL                               &
  !$OMP DEFAULT (NONE)                         &
  !$OMP PRIVATE (rs, lj, r0, r, nr, X, Y)      &
  !$OMP SHARED (ao2, mo2, ao_num, mo_num, A, B)
  allocate(X(ao2,n_rows), Y(mo2,n_rows))

  ! first pair of indices: the result is stored in the first mo2 rows of A
  !$OMP DO SCHEDULE (static)
  do rs = 1, ao2
    call ao_to_mo_bi_ortho(A(1,rs), ao_num, Y(1,1), mo_num)
    A(1:mo2,rs) = Y(1:mo2,1)
  enddo
  !$OMP END DO

  ! second pair of indices, by blocks of rows
  !$OMP DO SCHEDULE (dynamic)
  do r0 = 1, mo2, n_rows
    nr = min(n_rows, mo2-r0+1)
    do rs = 1, ao2
      do r = 1, nr
        X(rs,r) = A(r0+r-1,rs)
      enddo
    enddo
    do r = 1, nr
      call ao_to_mo_bi_ortho(X(1,r), ao_num, Y(1,r), mo_num)
    enddo
    do lj = 1, mo2
      do r = 1, nr
        B(r0+r-1,lj) = Y(lj,r)
      enddo
    enddo
  enddo
  !$OMP END DO

  deallocate(X, Y)
  !$OMP END PARALLEL

end subroutine ao_to_mo_bi_ortho_chemist

! ---

! ---

BEGIN_PROVIDER [double precision, mo_bi_ortho_tc_two_e, (mo_num, mo_num, mo_num, mo_num)]

  BEGIN_DOC
  !
  ! mo_bi_ortho_tc_two_e(k,l,i,j) = <k l| V(r_12) |i j> where i,j are right MOs and k,l are left MOs
  !
  ! the potential V(r_12) contains ALL TWO-E CONTRIBUTION OF THE TC-HAMILTONIAN
  !
  END_DOC

  implicit none
  integer :: i, j, k, l

  PROVIDE mo_bi_ortho_tc_two_e_chemist

  do j = 1, mo_num
    do i = 1, mo_num
      do l = 1, mo_num
        do k = 1, mo_num
           !              < k l | V12 | i j >                          (k i|l j)
           mo_bi_ortho_tc_two_e(k,l,i,j) = mo_bi_ortho_tc_two_e_chemist(k,i,l,j)
        enddo
      enddo
    enddo
  enddo

  FREE mo_bi_ortho_tc_two_e_chemist

  if(noL_standard) then
    PROVIDE noL_2e
    ! x 2 because of the Slater-Condon rules convention
    mo_bi_ortho_tc_two_e = mo_bi_ortho_tc_two_e + 2.d0 * noL_2e
    FREE noL_2e
  endif

END_PROVIDER 

BEGIN_PROVIDER [ double precision, mo_bi_ortho_tc_two_e_transp, (mo_num, mo_num, mo_num, mo_num)]
 implicit none
 BEGIN_DOC
  !
  ! mo_bi_ortho_tc_two_e_transp(i,j,k,l) = <k l| V(r_12) |i j> = transpose of mo_bi_ortho_tc_two_e
  !
  ! the potential V(r_12) contains ALL TWO-E CONTRIBUTION OF THE TC-HAMILTONIAN
  !
 END_DOC

 integer :: i,j,k,l
 print*,'Providing mo_bi_ortho_tc_two_e_transp'
 double precision :: t0,t1
 call wall_time(t0)
 do i = 1, mo_num
  do j = 1, mo_num
   do k = 1, mo_num
    do l = 1, mo_num
     mo_bi_ortho_tc_two_e_transp(i,j,k,l) = mo_bi_ortho_tc_two_e(k,l,i,j)
    enddo
   enddo
  enddo
 enddo
 call wall_time(t1)
 
 print *, ' WALL TIME for PROVIDING mo_bi_ortho_tc_two_e_transp (min)', (t1-t0)/60.d0

END_PROVIDER 
! ---

 BEGIN_PROVIDER [ double precision, mo_bi_ortho_tc_two_e_jj,          (mo_num,mo_num)]
&BEGIN_PROVIDER [ double precision, mo_bi_ortho_tc_two_e_jj_exchange, (mo_num,mo_num)]
&BEGIN_PROVIDER [ double precision, mo_bi_ortho_tc_two_e_jj_anti,     (mo_num,mo_num)]

  BEGIN_DOC
  !
  ! mo_bi_ortho_tc_two_e_jj         (i,j) = J_ij = <ji|W-K|ji>
  ! mo_bi_ortho_tc_two_e_jj_exchange(i,j) = K_ij = <ij|W-K|ji>
  ! mo_bi_ortho_tc_two_e_jj_anti    (i,j) = J_ij - K_ij
  !
  END_DOC

  implicit none
  integer :: i, j

  mo_bi_ortho_tc_two_e_jj          = 0.d0
  mo_bi_ortho_tc_two_e_jj_exchange = 0.d0

  do i = 1, mo_num
    do j = 1, mo_num
      mo_bi_ortho_tc_two_e_jj         (i,j) = mo_bi_ortho_tc_two_e(j,i,j,i)
      mo_bi_ortho_tc_two_e_jj_exchange(i,j) = mo_bi_ortho_tc_two_e(i,j,j,i)
      mo_bi_ortho_tc_two_e_jj_anti    (i,j) = mo_bi_ortho_tc_two_e_jj(i,j) - mo_bi_ortho_tc_two_e_jj_exchange(i,j)
    enddo
  enddo

END_PROVIDER

! ---

 BEGIN_PROVIDER [double precision, tc_2e_3idx_coulomb_integrals , (mo_num,mo_num,mo_num)]
&BEGIN_PROVIDER [double precision, tc_2e_3idx_exchange_integrals, (mo_num,mo_num,mo_num)]

  BEGIN_DOC
  ! tc_2e_3idx_coulomb_integrals (j,k,i) = <jk|ji> 
  ! tc_2e_3idx_exchange_integrals(j,k,i) = <kj|ji> 
  END_DOC

  implicit none
  integer :: i, j, k

  do i = 1, mo_num
    do k = 1, mo_num
      do j = 1, mo_num
        tc_2e_3idx_coulomb_integrals(j, k,i) = mo_bi_ortho_tc_two_e(j ,k ,j ,i ) 
        tc_2e_3idx_exchange_integrals(j,k,i) = mo_bi_ortho_tc_two_e(k ,j ,j ,i ) 
      enddo
    enddo
  enddo

END_PROVIDER

! ---

 BEGIN_PROVIDER [double precision, tc_2e_3idx_coulomb_integrals_transp , (mo_num,mo_num,mo_num)]
&BEGIN_PROVIDER [double precision, tc_2e_3idx_exchange_integrals_transp, (mo_num,mo_num,mo_num)]

  BEGIN_DOC
  ! tc_2e_3idx_coulomb_integrals_transp (j,k,i) = <jk|ji> 
  ! tc_2e_3idx_exchange_integrals_transp(j,k,i) = <kj|ji> 
  END_DOC
 implicit none
 integer :: i, j, k

  do i = 1, mo_num
    do k = 1, mo_num
      do j = 1, mo_num
        tc_2e_3idx_coulomb_integrals_transp(j, k,i) = mo_bi_ortho_tc_two_e_transp(j ,k ,j ,i ) 
        tc_2e_3idx_exchange_integrals_transp(j,k,i) = mo_bi_ortho_tc_two_e_transp(k ,j ,j ,i ) 
      enddo
    enddo
  enddo

END_PROVIDER 

BEGIN_PROVIDER [double precision, mo_bi_ortho_eri_two_e_chemist, (mo_num, mo_num, mo_num, mo_num)]

  BEGIN_DOC
  !
  ! mo_bi_ortho_eri_two_e_chemist(k,i,l,j) = <k l|V(r_12)|i j> where i,j are right MOs and k,l are left MOs
  !
  END_DOC

  implicit none
  integer                       :: i, j, k, l, m, n, p, q, s, r
  double precision              :: t1, t2, tt1, tt2
  double precision, allocatable :: a1(:,:,:,:), a2(:,:,:,:),ao_eri(:,:,:,:)
  double precision, allocatable :: a_jkp(:,:,:), a_kpq(:,:,:), ao_two_e_tc_tot_tmp(:,:,:)

  print *, ' PROVIDING mo_bi_ortho_eri_two_e_chemist ...'
  call wall_time(t1)
  call print_memory_usage()

  PROVIDE mo_r_coef mo_l_coef

    print*, ' memory scale of TC ao -> mo: O(N4) '
    allocate(ao_eri(ao_num,ao_num,ao_num,ao_num))
    print*,'Cholesky vectors will be used '
    double precision :: get_ao_integ_chol,eri
    eri = get_ao_integ_chol(int(1,size_t),int(1,size_t), &
         int(1,size_t),int(1,size_t)) ! FOR OPENMP
    !$OMP PARALLEL DEFAULT(NONE)                            &
    !$OMP SHARED(ao_num, ao_eri) &
    !$OMP PRIVATE(i, j, k, l)
    !$OMP DO COLLAPSE(3)
    do j = 1, ao_num
      do l = 1, ao_num
        do i = 1, ao_num
          do k = 1, ao_num
            ao_eri(k,i,l,j) = get_ao_integ_chol( &
                 int(k,size_t),int(i,size_t),int(l,size_t),int(j,size_t))
          enddo
        enddo
      enddo
    enddo
    !$OMP END DO
    !$OMP END PARALLEL

  call print_memory_usage()
    print*,ao_num,ao_num,ao_num,mo_num
    allocate(a2(ao_num,ao_num,ao_num,mo_num))
  
    call dgemm( 'T', 'N', ao_num*ao_num*ao_num, mo_num, ao_num, 1.d0     &
              , ao_eri(1,1,1,1), ao_num, mo_l_coef(1,1), ao_num &
              , 0.d0, a2(1,1,1,1), ao_num*ao_num*ao_num)
  
    FREE ao_two_e_tc_tot

    allocate(a1(ao_num,ao_num,mo_num,mo_num))
  
    call dgemm( 'T', 'N', ao_num*ao_num*mo_num, mo_num, ao_num, 1.d0 &
              , a2(1,1,1,1), ao_num, mo_r_coef(1,1), ao_num          &
              , 0.d0, a1(1,1,1,1), ao_num*ao_num*mo_num)
  
    deallocate(a2)
    allocate(a2(ao_num,mo_num,mo_num,mo_num))
  
    call dgemm( 'T', 'N', ao_num*mo_num*mo_num, mo_num, ao_num, 1.d0 &
              , a1(1,1,1,1), ao_num, mo_l_coef(1,1), ao_num          &
              , 0.d0, a2(1,1,1,1), ao_num*mo_num*mo_num)
  
    deallocate(a1)
  
    call dgemm( 'T', 'N', mo_num*mo_num*mo_num, mo_num, ao_num, 1.d0 &
              , a2(1,1,1,1), ao_num, mo_r_coef(1,1), ao_num          &
              , 0.d0, mo_bi_ortho_eri_two_e_chemist(1,1,1,1), mo_num*mo_num*mo_num)
  
    deallocate(a2)
  
  
  call wall_time(t2)
  print *, ' WALL TIME for PROVIDING mo_bi_ortho_eri_two_e_chemist (min)', (t2-t1)/60.d0
  call print_memory_usage()

END_PROVIDER 

! ---
