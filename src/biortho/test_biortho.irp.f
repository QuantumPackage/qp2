! ---

program test_biortho

  implicit none
  BEGIN_DOC
  ! Standalone unit test of `diag_nonsym_bi` (in
  ! src/utils/linear_algebra.irp.f) and of the biorthogonal utilities of
  ! src/bi_ortho/biortho.irp.f. It needs no EZFIO file and reads no
  ! keyword: the binary is run directly, see src/biortho/05.biortho.bats.
  !
  ! Four cases, each printing one 'PASS case_x' line:
  !
  !   a. diagonalisable non-symmetric 2 by 2 matrices ([[1,2],[0,3]] and
  !      [[4,2],[1,3]]): analytic eigenvalues, right and left residuals,
  !      and Vl^T Vr = 1 to 1e-10;
  !   b. a complex pair ([[0,-1],[1,0]], lambda = +-i): the stored
  !      columns are checked against the documented convention (Vr and
  !      Vl hold the real and imaginary parts of lambda times the
  !      eigenvector, and the block is |lambda|^2 s / 2 times the
  !      identity times the dividing factor) and Vl^T Vr = 1;
  !   c. a defective Jordan block ([[1,1],[0,1]]): RCONDV is small and
  !      the program does not stop;
  !   d. degenerate eigenvalues ([[1,0],[0,1]] and a 4 by 4 matrix with
  !      a defective double complex eigenvalue): the two columns of a
  !      complex pair stay adjacent, `bi_ortho_degen` restores
  !      Vl^T Vr = 1 on the diagonalisable case, and the defective one
  !      is exercised without stopping, its small RCONDV being the
  !      signal that the block cannot be repaired (the residuals are
  !      printed for the record).
  !   e. T3c regression: `diag_nonsym_right` on a 4 by 4 matrix with the
  !      spectrum {1, 0.5+-2i, 3}, where the real eigenvalue 1 lies
  !      between Re(lambda)=0.5 and Im(lambda)=2 of the pair, so the old
  !      flat sort separated the pair's two columns. Asserts adjacency
  !      and the lambda*v reconstruction.
  !
  ! Every WARNING printed by the routines is part of the expected output
  ! of cases c and d; cases a and b fail if any conditioning warning is
  ! raised. The exit status is 0 only when all four cases pass (`stop 1`
  ! otherwise), so the bats wrapper is a real gate.
  END_DOC

  integer :: n_fail

  n_fail = 0
  call tb_case_a(n_fail)
  call tb_case_b(n_fail)
  call tb_case_c(n_fail)
  call tb_case_d(n_fail)
  call tb_case_e(n_fail)

  if (n_fail /= 0) then
    print *, 'FAIL ', n_fail, ' case(s) failed'
    stop 1
  endif
  print *, 'ALL CASES PASSED'

end program test_biortho

! ---

subroutine tb_case_a(n_fail)
  use sizet

  implicit none
  BEGIN_DOC
  ! Case a: diagonalisable non-symmetric matrices with the analytic
  ! eigenvalues 1, 3 and 2, 5. Asserts the eigenvalues, the right and
  ! left residual norms, Vl^T Vr = 1 to 1e-10, and that no conditioning
  ! warning is raised (min RCONDE and min RCONDV above 1e-8).
  END_DOC

  integer, intent(inout)       :: n_fail
  integer(size_t), parameter   :: n = 2
  double precision             :: A(n,n), Vl(n,n), Vr(n,n)
  double precision             :: e(n), rce(n), rcv(n), lam(n)
  double precision             :: res_r, res_l, dev, thr, rce_min, rcv_min
  integer                      :: icase
  integer(size_t)              :: i
  logical                      :: ok

  thr = 1.d-10
  ok  = .True.

  do icase = 1, 2

    A = 0.d0
    if (icase == 1) then
      A(1,1) = 1.d0
      A(1,2) = 2.d0
      A(2,2) = 3.d0
      lam(1) = 1.d0
      lam(2) = 3.d0
    else
      A(1,1) = 4.d0
      A(1,2) = 2.d0
      A(2,1) = 1.d0
      A(2,2) = 3.d0
      lam(1) = 2.d0
      lam(2) = 5.d0
    endif

    call diag_nonsym_bi(n, A, n, Vr, n, Vl, n, e, n, rce, rcv)

    rce_min = rce(1)
    rcv_min = rcv(1)
    do i = 1, n
      rce_min = min(rce_min, rce(i))
      rcv_min = min(rcv_min, rcv(i))
      if (dabs(e(i) - lam(i)) > 1.d-12) then
        print *, 'FAIL case_a', icase, ' eigenvalue', i, e(i), lam(i)
        ok = .False.
      endif
      call tb_res_right(n, A, Vr(1,i), e(i), res_r)
      call tb_res_left(n, A, Vl(1,i), e(i), res_l)
      write(6,'(A,2(1X,ES24.16))') 'INFO case_a residual', res_r, res_l
      if (res_r > 1.d-12) ok = .False.
      if (res_l > 1.d-12) ok = .False.
      if (rce(i) < 1.d-8) ok = .False.
      if (rcv(i) < 1.d-8) ok = .False.
    enddo

    call bi_ortho_check(n, n, Vl, n, Vr, n, dev, thr)
    write(6,'(A,1X,ES24.16)') 'INFO case_a max_dev', dev
    if (dev > 1.d-10) ok = .False.
    write(6,'(A,2(1X,ES24.16))') 'INFO case_a min rconde rcondv' &
                               , rce_min, rcv_min

    ! the normalisation utility must restore a scrambled left scaling

    do i = 1, n
      Vl(:,i) = (1.7d0 + i) * Vl(:,i)
    enddo
    call bi_ortho_normalize(n, n, Vl, n, Vr, n, 1.d-14)
    call bi_ortho_check(n, n, Vl, n, Vr, n, dev, thr)
    write(6,'(A,1X,ES24.16)') 'INFO case_a max_dev after normalize', dev
    if (dev > 1.d-10) ok = .False.

  enddo

  if (ok) then
    print *, 'PASS case_a diagonalisable non-symmetric'
  else
    print *, 'FAIL case_a diagonalisable non-symmetric'
    n_fail = n_fail + 1
  endif

end subroutine tb_case_a

! ---

subroutine tb_case_b(n_fail)
  use sizet

  implicit none
  BEGIN_DOC
  ! Case b: A = [[0,-1],[1,0]], lambda = +-i. Checks the documented
  ! storage: energy = (Re lambda, Im lambda) = (0, 1); the right columns
  ! are Re and Im of lambda z and the left columns Re and Im of
  ! lambda vl, so dividing them by lambda gives back the eigenvectors;
  ! the 2 by 2 block is the identity to 1e-10.
  END_DOC

  integer, intent(inout)       :: n_fail
  integer(size_t), parameter   :: n = 2
  double precision             :: A(n,n), Vl(n,n), Vr(n,n)
  double precision             :: e(n), rce(n), rcv(n)
  double precision             :: res_r, res_l, dev, thr
  double complex               :: lam_c, z_c(n), vl_c(n), w_c(n)
  logical                      :: ok

  thr = 1.d-10
  ok  = .True.

  A    = 0.d0
  A(1,2) = -1.d0
  A(2,1) =  1.d0

  call diag_nonsym_bi(n, A, n, Vr, n, Vl, n, e, n, rce, rcv)

  ! lambda = +i must be the first stored column of the pair

  if (dabs(e(1)) > 1.d-12) ok = .False.
  if (dabs(e(2) - 1.d0) > 1.d-12) ok = .False.
  write(6,'(A,2(1X,ES24.16))') 'INFO case_b energy', e(1), e(2)

  lam_c = dcmplx(e(1), e(2))

  ! right: z = (Vr(:,1) + i Vr(:,2)) / lambda

  z_c(:) = dcmplx(Vr(:,1), Vr(:,2)) / lam_c
  call tb_res_right_c(n, A, z_c, lam_c, res_r)

  ! left: vl = (Vl(:,1) + i Vl(:,2)) / lambda and w = conj(vl) is the
  ! left eigenvector of the bilinear product

  vl_c(:) = dcmplx(Vl(:,1), Vl(:,2)) / lam_c
  w_c(:)  = dconjg(vl_c(:))
  call tb_res_left_c(n, A, w_c, lam_c, res_l)

  write(6,'(A,2(1X,ES24.16))') 'INFO case_b residual', res_r, res_l
  if (res_r > 1.d-12) ok = .False.
  if (res_l > 1.d-12) ok = .False.

  call bi_ortho_check(n, n, Vl, n, Vr, n, dev, thr)
  write(6,'(A,1X,ES24.16)') 'INFO case_b max_dev', dev
  if (dev > 1.d-10) ok = .False.
  if (rce(1) < 1.d-8) ok = .False.
  if (rce(2) < 1.d-8) ok = .False.
  if (rcv(1) < 1.d-8) ok = .False.
  if (rcv(2) < 1.d-8) ok = .False.

  if (ok) then
    print *, 'PASS case_b complex pair'
  else
    print *, 'FAIL case_b complex pair'
    n_fail = n_fail + 1
  endif

end subroutine tb_case_b

! ---

subroutine tb_case_c(n_fail)
  use sizet

  implicit none
  BEGIN_DOC
  ! Case c: the defective Jordan block [[1,1],[0,1]]. Both eigenvalues
  ! are 1 and there is a single eigenvector, so dgeevx reports a tiny
  ! RCONDV, `diag_nonsym_bi` prints its WARNING, `bi_ortho_check`
  ! reports a large deviation, and none of them stops. Asserts the
  ! eigenvalues, min(RCONDV) < 1e-8, the deviation above 1e-2 and that
  ! the program goes on.
  END_DOC

  integer, intent(inout)       :: n_fail
  integer(size_t), parameter   :: n = 2
  double precision             :: A(n,n), Vl(n,n), Vr(n,n)
  double precision             :: e(n), rce(n), rcv(n)
  double precision             :: dev, thr, rce_min, rcv_min
  integer(size_t)              :: i
  logical                      :: ok

  thr = 1.d-10
  ok  = .True.

  A    = 0.d0
  A(1,1) = 1.d0
  A(1,2) = 1.d0
  A(2,2) = 1.d0

  call diag_nonsym_bi(n, A, n, Vr, n, Vl, n, e, n, rce, rcv)

  rce_min = rce(1)
  rcv_min = rcv(1)
  do i = 1, n
    rce_min = min(rce_min, rce(i))
    rcv_min = min(rcv_min, rcv(i))
    if (dabs(e(i) - 1.d0) > 1.d-10) ok = .False.
  enddo
  write(6,'(A,2(1X,ES26.16))') 'INFO case_c min rconde rcondv' &
                             , rce_min, rcv_min
  if (rce_min > 1.d-8) ok = .False.
  if (rcv_min > 1.d-8) ok = .False.

  call bi_ortho_check(n, n, Vl, n, Vr, n, dev, thr)
  write(6,'(A,1X,ES24.16)') 'INFO case_c max_dev', dev
  if (dev < 1.d-2) ok = .False.

  if (ok) then
    print *, 'PASS case_c defective jordan block'
  else
    print *, 'FAIL case_c defective jordan block'
    n_fail = n_fail + 1
  endif

end subroutine tb_case_c

! ---

subroutine tb_case_d(n_fail)
  use sizet

  implicit none
  BEGIN_DOC
  ! Case d: degenerate eigenvalues.
  !
  ! d1: A = identity 2 by 2. The two eigenvectors are arbitrary and
  ! LAPACK may pair the left and right ones in either order, so the
  ! biorthogonality is asserted after `bi_ortho_degen`, which mixes the
  ! block with a QR factorisation.
  !
  ! d2: the 4 by 4 matrix [[C,I],[0,C]] with C = [[0,-1],[1,0]], whose
  ! double eigenvalue +-i has a single eigenvector (a Jordan block over
  ! the complexes). The two conjugate pairs must stay on adjacent
  ! columns, `bi_ortho_get_degen` must group all four columns, and
  ! `bi_ortho_degen` must not stop. Its block mixing cannot repair a
  ! defective block - the warning comes from diag_nonsym_bi's RCONDV,
  ! not from the overlap - so the residuals are printed, not asserted.
  END_DOC

  integer, intent(inout)          :: n_fail
  integer(size_t), parameter      :: n = 4
  double precision                :: A4(n,n), Vl4(n,n), Vr4(n,n)
  double precision                :: e4(n), rce4(n), rcv4(n), ereal4(n)
  double precision, allocatable   :: A(:,:), Vl(:,:), Vr(:,:), e(:)
  double precision, allocatable   :: rce(:), rcv(:), ereal(:)
  double precision                :: dev, thr, rcv_min
  double complex                  :: lam_c, z_c(n)
  integer, allocatable            :: deg_num(:)
  integer(size_t)                 :: i, j
  logical                         :: ok

  thr = 1.d-10
  ok  = .True.

  ! --- d1: the identity

  allocate( A(2,2), Vl(2,2), Vr(2,2), e(2), rce(2), rcv(2), ereal(2) )
  A = 0.d0
  A(1,1) = 1.d0
  A(2,2) = 1.d0

  call diag_nonsym_bi(int(2,size_t), A, int(2,size_t), Vr &
                    , int(2,size_t), Vl, int(2,size_t), e &
                    , int(2,size_t), rce, rcv)
  do i = 1, 2
    if (dabs(e(i) - 1.d0) > 1.d-12) ok = .False.
  enddo
  ereal(1:2) = e(1:2)
  call bi_ortho_degen(int(2,size_t), int(2,size_t), ereal, Vl &
                    , int(2,size_t), Vr, int(2,size_t), 1.d-8, thr)
  call bi_ortho_check(int(2,size_t), int(2,size_t), Vl, int(2,size_t) &
                    , Vr, int(2,size_t), dev, thr)
  write(6,'(A,1X,ES24.16)') 'INFO case_d1 max_dev', dev
  if (dev > 1.d-10) ok = .False.
  do i = 1, 2
    call tb_res_right(int(2,size_t), A, Vr(1,i), e(i), dev)
    if (dev > 1.d-12) ok = .False.
  enddo

  ! the rank-deficient guard of bi_ortho_qr must REPORT, not repair: make
  ! the two columns identical, which is what a defective block looks like
  ! when its vectors span a single direction

  Vl(:,2) = Vl(:,1)
  Vr(:,2) = Vr(:,1)
  call bi_ortho_qr(int(2,size_t), int(2,size_t), Vl, int(2,size_t) &
                 , Vr, int(2,size_t), thr)

  deallocate( A, Vl, Vr, e, rce, rcv, ereal )

  ! --- d2: defective double complex eigenvalue

  A4 = 0.d0
  A4(1,2) = -1.d0
  A4(1,3) =  1.d0
  A4(2,1) =  1.d0
  A4(2,4) =  1.d0
  A4(3,4) = -1.d0
  A4(4,3) =  1.d0

  call diag_nonsym_bi(n, A4, n, Vr4, n, Vl4, n, e4, n, rce4, rcv4)

  ! the two conjugate pairs stay adjacent: (0, 1) then (0, 1)

  do i = 1, 3, 2
    if (dabs(e4(i)) > 1.d-12) ok = .False.
    if (dabs(e4(i+1) - 1.d0) > 1.d-12) ok = .False.
  enddo
  write(6,'(A,4(1X,ES24.16))') 'INFO case_d2 energy', e4(1), e4(2) &
                              , e4(3), e4(4)

  rcv_min = rcv4(1)
  do i = 1, n
    rcv_min = min(rcv_min, rcv4(i))
  enddo
  write(6,'(A,1X,ES26.16)') 'INFO case_d2 min rcondv', rcv_min
  if (rcv_min > 1.d-8) ok = .False.

  allocate( deg_num(n) )
  ereal4(:) = 0.d0
  call bi_ortho_get_degen(ereal4, 1.d-8, int(n,4), deg_num)
  if (deg_num(1) /= 4) ok = .False.
  write(6,'(A,4(1X,I3))') 'INFO case_d2 deg_num', deg_num(1:4)
  deallocate( deg_num )

  ! INFO only: are the two stored pairs still eigenvectors of A? The
  ! defectiveness is not in the individual residuals, it is in the fact
  ! that the four columns are not an invariant subspace; diag_nonsym_bi
  ! reported it through RCONDV above, and bi_ortho_degen mixes the block
  ! blindly (see its doc block), so the residual is printed before and
  ! after rather than asserted.

  do i = 1, 3, 2
    lam_c = dcmplx(e4(i), e4(i+1))
    z_c(:) = dcmplx(Vr4(:,i), Vr4(:,i+1)) / lam_c
    call tb_res_right_c(n, A4, z_c, lam_c, dev)
    write(6,'(A,I2,1X,ES24.16)') 'INFO case_d2 residual before', &
                                 int(i,4), dev
  enddo

  call bi_ortho_degen(n, n, ereal4, Vl4, n, Vr4, n, 1.d-8, thr)

  do i = 1, 3, 2
    lam_c = dcmplx(e4(i), e4(i+1))
    z_c(:) = dcmplx(Vr4(:,i), Vr4(:,i+1)) / lam_c
    call tb_res_right_c(n, A4, z_c, lam_c, dev)
    write(6,'(A,I2,1X,ES24.16)') 'INFO case_d2 residual after ', &
                                 int(i,4), dev
  enddo
  call bi_ortho_check(n, n, Vl4, n, Vr4, n, dev, thr)
  write(6,'(A,1X,ES24.16)') 'INFO case_d2 max_dev after degen', dev

  if (ok) then
    print *, 'PASS case_d degenerate eigenvalues'
  else
    print *, 'FAIL case_d degenerate eigenvalues'
    n_fail = n_fail + 1
  endif

end subroutine tb_case_d

! ---

subroutine tb_case_e(n_fail)
  use sizet

  implicit none
  BEGIN_DOC
  ! Case e (T3c regression): `diag_nonsym_right` on a 4 by 4 matrix whose
  ! spectrum is {1, 0.5 +- 2i, 3}. Re(lambda) of the pair is 0.5 and its
  ! Im is 2, so the former sort on the flat stored energy placed the real
  ! eigenvalue 1 BETWEEN the pair's two columns; the block sort must keep
  ! them adjacent. The residual, taken on the complex vector
  ! (V(:,1) + i V(:,2)) / lambda, pins the documented lambda*v storage.
  !
  ! Note on -fcheck=all: the rest of T3c is the IWORK size, and an IWORK
  ! overrun happens INSIDE LAPACK, outside any Fortran object this test
  ! compiles, so -fcheck cannot observe it. That fix is a specification
  ! fix (dgeevx documents N+6); this case proves the sort fix only.
  END_DOC

  integer, intent(inout)       :: n_fail
  integer(size_t), parameter   :: n = 4
  double precision             :: A(n,n), V(n,n), e(n)
  double precision             :: res
  double complex               :: lam_c, z_c(n)
  logical                      :: ok
  integer(size_t)              :: i

  ok = .True.

  A = 0.d0
  A(1,1) = 1.d0
  A(1,2) = 0.3d0
  A(2,2) = 0.5d0
  A(2,3) = -2.d0
  A(3,2) = 2.d0
  A(3,3) = 0.5d0
  A(4,3) = 0.5d0
  A(4,4) = 3.d0

  call diag_nonsym_right(n, A, n, V, n, e, n)

  ! the pair (0.5, 2) on columns 1 and 2, then the real 1 and 3

  if (dabs(e(1) - 0.5d0) > 1.d-13) ok = .False.
  if (dabs(e(2) - 2.d0) > 1.d-13) ok = .False.
  if (dabs(e(3) - 1.d0) > 1.d-13) ok = .False.
  if (dabs(e(4) - 3.d0) > 1.d-13) ok = .False.
  write(6,'(A,4(1X,ES24.16))') 'INFO case_e stored energy', e(1), e(2) &
                              , e(3), e(4)

  lam_c = dcmplx(e(1), e(2))
  z_c(:) = dcmplx(V(:,1), V(:,2)) / lam_c
  call tb_res_right_c(n, A, z_c, lam_c, res)
  write(6,'(A,1X,ES24.16)') 'INFO case_e pair residual', res
  if (res > 1.d-12) ok = .False.

  do i = 3, 4
    call tb_res_right(n, A, V(1,i), e(i), res)
    write(6,'(A,I2,1X,ES24.16)') 'INFO case_e real residual' &
                               , int(i,4), res
    if (res > 1.d-12) ok = .False.
  enddo

  if (ok) then
    print *, 'PASS case_e diag_nonsym_right pair adjacency'
  else
    print *, 'FAIL case_e diag_nonsym_right pair adjacency'
    n_fail = n_fail + 1
  endif

end subroutine tb_case_e

! ---

subroutine tb_res_right(n, A, v, lam, res)
  use sizet

  implicit none
  BEGIN_DOC
  ! res = || A v - lambda v ||_2 / || v ||_2 for a real v.
  END_DOC
  integer(size_t),  intent(in)  :: n
  double precision, intent(in)  :: A(n,n), v(n), lam
  double precision, intent(out) :: res

  integer(size_t)  :: i, j
  double precision :: t, nv

  res = 0.d0
  nv  = 0.d0
  do i = 1, n
    t = -lam * v(i)
    do j = 1, n
      t = t + A(i,j) * v(j)
    enddo
    res = res + t * t
    nv  = nv  + v(i) * v(i)
  enddo
  res = dsqrt(res) / dsqrt(nv)

end subroutine tb_res_right

! ---

subroutine tb_res_left(n, A, u, lam, res)
  use sizet

  implicit none
  BEGIN_DOC
  ! res = || u^T A - lambda u^T ||_2 / || u ||_2 for a real u: the
  ! bilinear left residual, not the conjugate-transpose one.
  END_DOC
  integer(size_t),  intent(in)  :: n
  double precision, intent(in)  :: A(n,n), u(n), lam
  double precision, intent(out) :: res

  integer(size_t)  :: i, j
  double precision :: t, nu

  res = 0.d0
  nu  = 0.d0
  do j = 1, n
    t = -lam * u(j)
    do i = 1, n
      t = t + u(i) * A(i,j)
    enddo
    res = res + t * t
    nu  = nu  + u(j) * u(j)
  enddo
  res = dsqrt(res) / dsqrt(nu)

end subroutine tb_res_left

! ---

subroutine tb_res_right_c(n, A, v, lam, res)
  use sizet

  implicit none
  BEGIN_DOC
  ! res = || A v - lambda v ||_2 / || v ||_2 for a complex v and a real
  ! A.
  END_DOC
  integer(size_t),  intent(in)  :: n
  double precision, intent(in)  :: A(n,n)
  double complex,   intent(in)  :: v(n), lam
  double precision, intent(out) :: res

  integer(size_t)  :: i, j
  double complex   :: t
  double precision :: nv

  res = 0.d0
  nv  = 0.d0
  do i = 1, n
    t = -lam * v(i)
    do j = 1, n
      t = t + A(i,j) * v(j)
    enddo
    res = res + dble(dconjg(t) * t)
    nv  = nv  + dble(dconjg(v(i)) * v(i))
  enddo
  res = dsqrt(res) / dsqrt(nv)

end subroutine tb_res_right_c

! ---

subroutine tb_res_left_c(n, A, u, lam, res)
  use sizet

  implicit none
  BEGIN_DOC
  ! res = || u^T A - lambda u^T ||_2 / || u ||_2 for a complex u and a
  ! real A: the bilinear left residual.
  END_DOC
  integer(size_t),  intent(in)  :: n
  double precision, intent(in)  :: A(n,n)
  double complex,   intent(in)  :: u(n), lam
  double precision, intent(out) :: res

  integer(size_t)  :: i, j
  double complex   :: t
  double precision :: nu

  res = 0.d0
  nu  = 0.d0
  do j = 1, n
    t = -lam * u(j)
    do i = 1, n
      t = t + u(i) * A(i,j)
    enddo
    res = res + dble(dconjg(t) * t)
    nu  = nu  + dble(dconjg(u(j)) * u(j))
  enddo
  res = dsqrt(res) / dsqrt(nu)

end subroutine tb_res_left_c

! ---
