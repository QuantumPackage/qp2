use sizet

subroutine svd(A,LDA,U,LDU,D,Vt,LDVt,m,n)
 use sizet
  implicit none
  BEGIN_DOC
  ! Compute A = U.D.Vt
  !
  ! LDx : leftmost dimension of x
  !
  ! Dimension of A is m x n
  !
  END_DOC

  integer(size_t), intent(in)     :: LDA, LDU, LDVt, m, n
  double precision, intent(in)    :: A(LDA,n)
  double precision, intent(out)   :: U(LDU,min(m,n))
  double precision,intent(out)    :: Vt(LDVt,n)
  double precision,intent(out)    :: D(min(m,n))
  double precision,allocatable    :: work(:)
  integer, allocatable            :: iwork(:)
  integer                         :: info, lwork, liwork
  integer(size_t)                 :: i, j, k

  double precision,allocatable    :: A_tmp(:,:)
  allocate (A_tmp(LDA,n))
  do k=1,n
    do i=1,m
      A_tmp(i,k) = A(i,k)
    enddo
  enddo

  ! Find optimal size for temp arrays
  liwork = int(8*min(m,n), 4)
  lwork = -1
  allocate(work(1), iwork(liwork))

  call dgesdd('S', int(m,4), int(n,4), A_tmp, int(LDA,4),       &
      D, U, int(LDU,4), Vt, int(LDVt,4), work, lwork, iwork, info)
  ! /!\ int(WORK(1)) becomes negative when WORK(1) > 2147483648
  lwork = max(int(work(1),4), int(10*min(m,n),4))
  deallocate(work)

  allocate(work(lwork))
  call dgesdd('S', int(m,4), int(n,4), A_tmp, int(LDA,4),       &
      D, U, int(LDU,4), Vt, int(LDVt,4), work, lwork, iwork, info)
  deallocate(A_tmp,work,iwork)

  if (info /= 0) then
    print *,  info, ': SVD failed'
    stop
  endif

  do j=1,min(m,n)
    do i=1,m
      if (dabs(U(i,j)) < 1.d-14)  U(i,j) = 0.d0
    enddo
  enddo

  do j=1,n
    do i=1,n
      if (dabs(Vt(i,j)) < 1.d-14) Vt(i,j) = 0.d0
    enddo
  enddo

end

subroutine svd_symm(A,LDA,U,LDU,D,Vt,LDVt,m,n)
 use sizet
  implicit none
  BEGIN_DOC
  ! Compute A = U.D.Vt
  !
  ! LDx : leftmost dimension of x
  !
  ! Dimension of A is m x n
  !
  END_DOC

  integer(size_t), intent(in)     :: LDA, LDU, LDVt, m, n
  double precision, intent(in)    :: A(LDA,n)
  double precision, intent(out)   :: U(LDU,min(m,n))
  double precision,intent(out)    :: Vt(LDVt,n)
  double precision,intent(out)    :: D(min(m,n))
  double precision,allocatable    :: work(:)
  integer                         :: info, lwork
  integer(size_t)                 :: i, j, k

  double precision,allocatable    :: A_tmp(:,:)
  allocate (A_tmp(LDA,n))
  A_tmp(:,:) = A(:,:)

  ! Find optimal size for temp arrays
  allocate(work(1))
  lwork = -1
  call dgesvd('A','A', int(m,4), int(n,4), A_tmp, int(LDA,4),     &
      D, U, int(LDU,4), Vt, int(LDVt,4), work, lwork, info)
  ! /!\ int(WORK(1)) becomes negative when WORK(1) > 2147483648
  lwork = max(int(work(1),4), int(5*min(m,n),4))
  deallocate(work)

  allocate(work(lwork))
  call dgesvd('A','A', int(m,4), int(n,4), A_tmp, int(LDA,4),     &
      D, U, int(LDU,4), Vt, int(LDVt,4), work, lwork, info)
  deallocate(A_tmp,work)

  if (info /= 0) then
    print *,  info, ': SVD failed'
    stop
  endif

  ! Iterative refinement
  ! --------------------
  ! https://doi.org/10.1016/j.cam.2019.112512

  integer :: iter
  double precision,allocatable    :: R(:,:), S(:,:), T(:,:)
  double precision,allocatable    :: sigma(:), F(:,:), G(:,:)
  double precision :: alpha, beta, x, thresh

  allocate (R(m,m), S(n,n), T(m,n), sigma(m), F(m,m), G(n,n), A_tmp(m,n))
  sigma = 0.d0
  R = 0.d0
  S = 0.d0
  T = 0.d0
  F = 0.d0
  G = 0.d0

  thresh = 1.d-8
  call restore_symmetry(m,m,U,int(size(U,1),size_t),thresh)
  call restore_symmetry(n,n,Vt,int(size(Vt,1),size_t),thresh)

  do iter=1,4
    do k=1,n
      A_tmp(1:m,k) = D(k) * U(1:m,k)
    enddo

    call dgemm('N','N',int(m,4),int(n,4),int(n,4),1.d0,A_tmp,size(A_tmp,1), &
       Vt,size(Vt,1),0.d0,R,size(R,1))

    print *, maxval(dabs(R(1:m,1:n) - A(1:m,1:n)))


    call dgemm('T','N',int(m,4),int(m,4),int(m,4),-1.d0,U,size(U,1), &
      U,size(U,1),0.d0,R,size(R,1))
    do i=1,m
      R(i,i) = R(i,i) + 1.d0
    enddo

    call dgemm('N','T',int(n,4),int(n,4),int(n,4),-1.d0,Vt,size(Vt,1), &
      Vt,size(Vt,1),0.d0,S,size(S,1))
    do i=1,n
      S(i,i) = S(i,i) + 1.d0
    enddo


    call dgemm('T','N',int(m,4),int(n,4),int(m,4),1.d0,U,size(U,1), &
       A,size(A,1),0.d0,A_tmp,size(A_tmp,1))

    call dgemm('N','T',int(m,4),int(n,4),int(n,4),1.d0,A_tmp,size(A_tmp,1), &
       Vt,size(Vt,1),0.d0,T,size(T,1))


    do i=1,n
      sigma(i) = T(i,i)/(1.d0 - (R(i,i)+S(i,i))*0.5d0)
      F(i,i) = 0.5d0*R(i,i)
      G(i,i) = 0.5d0*S(i,i)
    enddo

    do j=1,n
      do i=1,n
        if (i == j) cycle
        alpha = T(i,j) + sigma(j) * R(i,j)
        beta  = T(i,j) + sigma(j) * S(i,j)
        x = 1.d0 / (sigma(j)*sigma(j) - sigma(i)*sigma(i))
        F(i,j) = (alpha * sigma(j) + beta * sigma(i)) * x
        G(i,j) = (alpha * sigma(i) + beta * sigma(j)) * x
      enddo
    enddo

    do i=1,n
      x = 1.d0/sigma(i)
      do j=n+1,m
        F(i,j) = -T(j,i) * x
      enddo
    enddo

    do i=n+1,m
      do j=1,n
        F(i,j) = R(i,j) - F(j,i)
      enddo
    enddo

    do i=n+1,m
      do j=n+1,m
        F(i,j) = R(i,j)*0.5d0
      enddo
    enddo

    D(1:min(n,m)) = sigma(1:min(n,m))
    call dgemm('N', 'N', int(m,4), int(m,4), int(m,4), 1.d0, U, size(U,1), F, &
               size(F,1), 0.d0, A_tmp, size(A_tmp,1))
    do j=1,m
      do i=1,m
        U(i,j) = U(i,j) + A_tmp(i,j)
      enddo
    enddo

    call dgemm('T', 'N', int(n,4), int(n,4), int(n,4), 1.d0, G, size(G,1), Vt, &
               size(Vt,1), 0.d0, A_tmp, size(A_tmp,1))
    do j=1,n
      do i=1,n
        Vt(i,j) = Vt(i,j) + A_tmp(i,j)
      enddo
    enddo

    thresh = 0.01d0 * thresh
    call restore_symmetry(m,m,U,int(size(U,1),size_t),thresh)
    call restore_symmetry(n,n,Vt,int(size(Vt,1),size_t),thresh)

  enddo

  deallocate(A_tmp,R,S,F,G,sigma)
end

subroutine eigSVD(A,LDA,U,LDU,D,Vt,LDVt,m,n)
 use sizet
  implicit none
  BEGIN_DOC
! Algorithm 3 of https://arxiv.org/pdf/1810.06860.pdf
!
! A(m,n) = U(m,n) D(n) Vt(n,n) with m>n
  END_DOC
  integer(size_t), intent(in)    :: LDA, LDU, LDVt, m, n
  double precision, intent(in)   :: A(LDA,n)
  double precision, intent(out)  :: U(LDU,n)
  double precision,intent(out)   :: Vt(LDVt,n)
  double precision,intent(out)   :: D(n)

  integer(size_t)                :: i,j,k

  if (m<n) then
    stop -1
    call svd(A,LDA,U,LDU,D,Vt,LDVt,m,n)
    return
  endif

  double precision, allocatable :: B(:,:), V(:,:)
  allocate(B(n,n))
  ! B = - At . A
  call dgemm('T', 'N', int(n,4), int(n,4), int(m,4), -1.d0, A, size(A,1), A, &
             size(A,1), 0.d0, B, size(B,1))

  ! V, D = eig(B)
  allocate(V(n,n))
  call lapack_diagd(D,V,B,n,n)
  deallocate(B)
  do j=1,n
   do i=1,n
     Vt(i,j) = V(j,i)
   enddo
  enddo

  ! S = sqrt(-D)
  ! U = A.V.S^-1
  ! U = A.(S^-1.vt)t

  do k=1,n
    if (D(k) >= 0.d0) then
      exit
    endif
    D(k) = dsqrt(-D(k))
    call dscal(int(n,4), 1.d0/D(k), V(1,k), 1)
  enddo
  D(k:n) = 0.d0
  k=k-1
    call dgemm('N', 'N', int(m,4), int(n,4), int(k,4), 1.d0, A, size(A,1), V, &
             size(V,1), 0.d0, U, size(U,1))

end


subroutine randomized_svd(A,LDA,U,LDU,D,Vt,LDVt,m,n,q,r)
 use sizet
  implicit none
  include 'constants.include.F'
  BEGIN_DOC
! Randomized SVD: rank r, q power iterations
!
! 1. Sample column space of A with P: Z = A.P where P is random with r+p columns.
!
! 2. Power iterations : Z <- X . (Xt.Z)
!
! 3. Z = Q.R
!
! 4. Compute SVD on projected Qt.X = U' . S. Vt
!
! 5. U = Q U'
  END_DOC

  integer(size_t), intent(in)     :: LDA, LDU, LDVt, m, n
  integer, intent(in)             :: q, r
  double precision, intent(in)    :: A(LDA,n)
  double precision, intent(out)   :: U(LDU,r)
  double precision,intent(out)    :: Vt(LDVt,r)
  double precision,intent(out)    :: D(r)
  integer                         :: j, k
  integer(size_t)                 :: i

  double precision,allocatable    :: Z(:,:), P(:,:), Y(:,:), UY(:,:)
  double precision :: r1,r2
  allocate(P(n,r), Z(m,r))

  ! P is a normal random matrix (n,r)
  do k=1,r
    do i=1,n
      call random_number(r1)
      call random_number(r2)
      r1 = dsqrt(-2.d0*dlog(r1))
      r2 = dtwo_pi*r2
      P(i,k) = r1*dcos(r2)
    enddo
  enddo

  ! Z(m,r) = A(m,n).P(n,r)
    call dgemm('N', 'N', int(m,4), r, int(n,4), 1.d0, A, size(A,1), P, &
             size(P,1), 0.d0, Z, size(Z,1))

  ! Power iterations
  do k=1,q
    ! P(n,r) = At(n,m).Z(m,r)
        call dgemm('T', 'N', int(n,4), r, int(m,4), 1.d0, A, size(A,1), Z, &
               size(Z,1), 0.d0, P, size(P,1))
    ! Z(m,r) = A(m,n).P(n,r)
        call dgemm('N', 'N', int(m,4), r, int(n,4), 1.d0, A, size(A,1), P, &
               size(P,1), 0.d0, Z, size(Z,1))
  enddo

  deallocate(P)

  ! QR factorization of Z
  call ortho_svd(Z,int(size(Z,1),size_t),m,int(r,size_t))

  allocate(Y(r,n), UY(r,r))
  ! Y(r,n) = Zt(r,m).A(m,n)
    call dgemm('T', 'N', r, int(n,4), int(m,4), 1.d0, Z, size(Z,1), A, &
             size(A,1), 0.d0, Y, size(Y,1))

  ! SVD of Y
  call svd(Y,int(size(Y,1),size_t),UY,int(size(UY,1),size_t), &
      D,Vt,int(size(Vt,1),size_t),int(r,size_t),n)
  deallocate(Y)

  ! U(m,r) = Z(m,r).UY(r,r)
    call dgemm('N', 'N', int(m,4), r, r, 1.d0, Z, size(Z,1), UY, size(UY,1), &
             0.d0, U, size(U,1))
  deallocate(UY,Z)

end

subroutine svd_complex(A,LDA,U,LDU,D,Vt,LDVt,m,n)
 use sizet
  implicit none
  BEGIN_DOC
  ! Compute A = U.D.Vt
  !
  ! LDx : leftmost dimension of x
  !
  ! Dimension of A is m x n
  ! A,U,Vt are complex*16
  ! D is double precision
  END_DOC

  integer(size_t), intent(in)     :: LDA, LDU, LDVt, m, n
  complex*16, intent(in)          :: A(LDA,n)
  complex*16, intent(out)         :: U(LDU,m)
  complex*16, intent(out)         :: Vt(LDVt,n)
  double precision,intent(out)    :: D(min(m,n))
  complex*16,allocatable          :: work(:)
  double precision,allocatable    :: rwork(:)
  integer                         :: info, lwork, lrwork
  integer(size_t)                 :: i, j, k

  complex*16,allocatable          :: A_tmp(:,:)
  allocate (A_tmp(LDA,n))
  A_tmp = A
  lrwork = int(5*min(m,n), 4)

  ! Find optimal size for temp arrays
  allocate(work(1),rwork(lrwork))
  lwork = -1
  call zgesvd('A','A', int(m,4), int(n,4), A_tmp, int(LDA,4),     &
      D, U, int(LDU,4), Vt, int(LDVt,4), work, lwork, rwork, info)
  lwork = int(work(1))
  deallocate(work)

  allocate(work(lwork))
  call zgesvd('A','A', int(m,4), int(n,4), A_tmp, int(LDA,4),     &
      D, U, int(LDU,4), Vt, int(LDVt,4), work, lwork, rwork, info)
  deallocate(work,rwork,A_tmp)

  if (info /= 0) then
    print *,  info, ': SVD failed'
    stop
  endif

end

subroutine ortho_canonical_complex(overlap,LDA,N,C,LDC,m,cutoff)
 use sizet
  implicit none
  BEGIN_DOC
  ! Compute C_new=C_old.U.s^-1/2 canonical orthogonalization.
  !
  ! overlap : overlap matrix
  !
  ! LDA : leftmost dimension of overlap array
  !
  ! N : Overlap matrix is NxN (array is (LDA,N) )
  !
  ! C : Coefficients of the vectors to orthogonalize. On exit,
  !     orthogonal vectors
  !
  ! LDC : leftmost dimension of C
  !
  ! m : Coefficients matrix is MxN, ( array is (LDC,N) )
  !
  END_DOC

  integer(size_t), intent(in)    :: lda, ldc, n
  integer(size_t), intent(out)   :: m
  complex*16, intent(in)   :: overlap(lda,n)
  double precision, intent(in)   :: cutoff
  complex*16, intent(inout) :: C(ldc,n)
  complex*16, allocatable  :: U(:,:)
  complex*16, allocatable  :: Vt(:,:)
  double precision, allocatable  :: D(:)
  complex*16, allocatable  :: S(:,:)
  !DIR$ ATTRIBUTES ALIGN : 64    :: U, Vt, D
  integer                        :: info
  integer(size_t)                :: i, j
  double precision :: local_cutoff

  if (n < 2) then
    return
  endif

  allocate (U(ldc,n), Vt(lda,n), D(n), S(lda,n))

  call svd_complex(overlap,lda,U,ldc,D,Vt,lda,n,n)

  D(:) = dsqrt(D(:))
  local_cutoff = dsqrt(cutoff)*D(1) ! such that D(i)/D(1) > dsqrt(cutoff) is kept
  m=n
  do i=1,n
    if ( D(i) >= local_cutoff ) then
      D(i) = 1.d0/D(i)
    else
      m = i-1
      print *,  'Removed Linear dependencies below:', local_cutoff
      exit
    endif
  enddo
  do i=m+1,n
    D(i) = 0.d0
  enddo

  do j=1,n
    do i=1,n
      S(i,j) = U(i,j)*D(j)
    enddo
  enddo

  do j=1,n
    do i=1,n
      U(i,j) = C(i,j)
    enddo
  enddo

    call zgemm('N', 'N', int(n,4), int(n,4), int(n,4), (1.d0,0.d0), U, &
             size(U,1), S, size(S,1), (0.d0,0.d0), C, size(C,1))
  deallocate (U, Vt, D, S)

end


subroutine ortho_qr_complex(A,LDA,m,n)
 use sizet
  implicit none
  BEGIN_DOC
  ! Orthogonalization using Q.R factorization
  !
  ! A : matrix to orthogonalize
  !
  ! LDA : leftmost dimension of A
  !
  ! n : Number of rows of A
  !
  ! m : Number of columns of A
  !
  END_DOC
  integer(size_t), intent(in)    :: m,n, LDA
  complex*16, intent(inout) :: A(LDA,n)

  integer                        :: lwork, info
  integer, allocatable           :: jpvt(:)
  complex*16, allocatable  :: tau(:), work(:)

  allocate (jpvt(n), tau(n), work(1))
  LWORK=-1
  call  zgeqrf( int(m,4), int(n,4), A, int(LDA,4), TAU, WORK, LWORK, INFO )
  LWORK=2*int(WORK(1))
  deallocate(WORK)
  allocate(WORK(LWORK))
  call  zgeqrf(int(m,4), int(n,4), A, int(LDA,4), TAU, WORK, LWORK, INFO )
        call  zungqr(int(m,4), int(n,4), int(n,4), A, int(LDA,4), tau, WORK, &
                 LWORK, INFO)
  deallocate(WORK,jpvt,tau)
end

subroutine ortho_qr_unblocked_complex(A,LDA,m,n)
 use sizet
  implicit none
  BEGIN_DOC
  ! Orthogonalization using Q.R factorization
  !
  ! A : matrix to orthogonalize
  !
  ! LDA : leftmost dimension of A
  !
  ! n : Number of rows of A
  !
  ! m : Number of columns of A
  !
  END_DOC
  integer(size_t), intent(in)    :: m,n, LDA
  double precision, intent(inout) :: A(LDA,n)

  integer                        :: info
  integer, allocatable           :: jpvt(:)
  double precision, allocatable  :: tau(:), work(:)

  print *, irp_here, ': TO DO'
  stop -1

!  allocate (jpvt(n), tau(n), work(n))
!  call  dgeqr2( m, n, A, LDA, TAU, WORK, INFO )
!  call dorg2r(m, n, n, A, LDA, tau, WORK, INFO)
!  deallocate(WORK,jpvt,tau)
end

subroutine ortho_lowdin_complex(overlap,LDA,N,C,LDC,m,cutoff)
 use sizet
  implicit none
  BEGIN_DOC
  ! Compute C_new=C_old.S^-1/2 orthogonalization.
  !
  ! overlap : overlap matrix
  !
  ! LDA : leftmost dimension of overlap array
  !
  ! N : Overlap matrix is NxN (array is (LDA,N) )
  !
  ! C : Coefficients of the vectors to orthogonalize. On exit,
  !     orthogonal vectors
  !
  ! LDC : leftmost dimension of C
  !
  ! M : Coefficients matrix is MxN, ( array is (LDC,N) )
  !
  END_DOC

  integer(size_t), intent(in)    :: LDA, ldc, n, m
  complex*16, intent(in)   :: overlap(lda,n)
  complex*16, intent(inout) :: C(ldc,n)
  complex*16, allocatable  :: U(:,:)
  complex*16, allocatable  :: Vt(:,:)
  double precision, allocatable  :: D(:)
  complex*16, allocatable  :: S(:,:)
  double precision, intent(in) :: cutoff
  double precision :: local_cutoff
  integer                        :: info
  integer(size_t)                :: i, j, k, mm

  if (n < 2) then
    return
  endif

  allocate(U(ldc,n),Vt(lda,n),S(lda,n),D(n))

  call svd_complex(overlap,lda,U,ldc,D,Vt,lda,n,n)
  D(:) = dsqrt(D(:))
  local_cutoff = dsqrt(cutoff)*D(1) ! such that D(i)/D(1) > dsqrt(cutoff) is kept
  mm=n
  do i=1,n
    if ( D(i) >= local_cutoff) then
      D(i) = 1.d0/D(i)
    else
      mm = mm-1
      D(i) = 0.d0
    endif
    do j=1,n
      S(j,i) = (0.d0,0.d0)
    enddo
  enddo

  if (mm < n) then
    print *,  'Removed Linear dependencies below ', local_cutoff
  endif

  !$OMP PARALLEL DEFAULT(NONE) &
  !$OMP SHARED(S,U,D,Vt,n,C,m,local_cutoff) &
  !$OMP PRIVATE(i,j,k)

  do k=1,n
    if (D(k) /= 0.d0) then
      !$OMP DO SCHEDULE(STATIC)
      do j=1,n
        do i=1,n
          S(i,j) = S(i,j) + U(i,k)*D(k)*Vt(k,j)
        enddo
      enddo
      !$OMP END DO NOWAIT
    endif
  enddo

  !$OMP BARRIER
  !$OMP DO
  do j=1,n
    do i=1,m
      U(i,j) = C(i,j)
    enddo
  enddo
  !$OMP END DO

  !$OMP END PARALLEL

    call zgemm('N', 'N', int(m,4), int(n,4), int(n,4), (1.d0,0.d0), U, &
             size(U,1), S, size(S,1), (0.d0,0.d0), C, size(C,1))

  deallocate(U,Vt,S,D)
end

subroutine get_inverse_complex(A,LDA,m,C,LDC)
 use sizet
  implicit none
  BEGIN_DOC
  ! Returns the inverse of the square matrix A
  END_DOC
  integer(size_t), intent(in)    :: m, LDA, LDC
  complex*16, intent(in)   :: A(LDA,m)
  complex*16, intent(out)  :: C(LDC,m)

  integer                        :: info,lwork
  integer, allocatable           :: ipiv(:)
  complex*16,allocatable   :: work(:)
  allocate (ipiv(m), work(m*m))
  lwork = size(work)
  C(1:m,1:m) = A(1:m,1:m)
  call zgetrf(int(m,4),int(m,4),C,size(C,1),ipiv,info)
  if (info /= 0) then
    print *,  info
    print *, 'error in inverse (zgetrf)'
    stop -1
  endif
  call zgetri(int(m,4),C,size(C,1),ipiv,work,lwork,info)
  if (info /= 0) then
    print *,  info
    print *, 'error in inverse (zgetri)'
    stop -1
  endif
  deallocate(ipiv,work)
end


subroutine get_pseudo_inverse_complex(A,LDA,m,n,C,LDC,cutoff)
 use sizet
  implicit none
  BEGIN_DOC
  ! Find C = A^-1
  END_DOC
  integer(size_t), intent(in)    :: m,n, LDA, LDC
  complex*16, intent(in)   :: A(LDA,n)
  double precision, intent(in)   :: cutoff
  complex*16, intent(out)  :: C(LDC,m)

  double precision, allocatable  :: D(:), rwork(:)
  complex*16, allocatable  :: U(:,:), Vt(:,:), work(:), A_tmp(:,:)
  integer                        :: info, lwork
  integer(size_t)                :: i,j,k
  double precision  :: d1
  allocate (D(n),U(m,n),Vt(n,n),work(1),A_tmp(m,n),rwork(5*n))
  do j=1,n
    do i=1,m
      A_tmp(i,j) = A(i,j)
    enddo
  enddo
  lwork = -1
    call zgesvd('S', 'A', int(m,4), int(n,4), A_tmp, int(m,4), D, U, int(m,4), &
              Vt, int(n,4), work, lwork, rwork, info)
  if (info /= 0) then
    print *,  info, ': SVD failed'
    stop
  endif
  lwork = int(real(work(1)))
  deallocate(work)
  allocate(work(lwork))
    call zgesvd('S', 'A', int(m,4), int(n,4), A_tmp, int(m,4), D, U, int(m,4), &
              Vt, int(n,4), work, lwork, rwork, info)
  if (info /= 0) then
    print *,  info, ':: SVD failed'
    stop 1
  endif

  d1 = D(1)
  do i=1,n
    if (D(i) > cutoff*d1) then
      D(i) = 1.d0/D(i)
    else
      D(i) = 0.d0
    endif
  enddo

  C = (0.d0,0.d0)
  do i=1,m
    do j=1,n
      do k=1,n
        C(j,i) = C(j,i) + U(i,k) * D(k) * Vt(k,j)
      enddo
    enddo
  enddo

  deallocate(U,D,Vt,work,A_tmp,rwork)

end

subroutine lapack_diagd_diag_in_place_complex(eigvalues,eigvectors,nmax,n)
 use sizet
  implicit none
  BEGIN_DOC
  ! Diagonalize matrix H(complex)
  !
  ! H is untouched between input and ouptut
  !
  ! eigevalues(i) = ith lowest eigenvalue of the H matrix
  !
  ! eigvectors(i,j) = <i|psi_j> where i is the basis function and psi_j is the j th eigenvector
  !
  END_DOC
  integer(size_t), intent(in)    :: n,nmax
!  double precision, intent(out)  :: eigvectors(nmax,n)
  complex*16, intent(inout)        :: eigvectors(nmax,n)
  double precision, intent(out)  :: eigvalues(n)
!  double precision, intent(in)   :: H(nmax,n)
  complex*16,allocatable         :: work(:)
  integer         ,allocatable   :: iwork(:)
!  complex*16,allocatable         :: A(:,:)
  double precision, allocatable  :: rwork(:)
  integer                        :: lrwork, lwork, info, liwork
  integer(size_t)                :: i,j,l,k

! print*,'Diagonalization by jacobi'
! print*,'n = ',n

  lwork = int(2*n*n + 2*n, 4)
  lrwork = int(2*n*n + 5*n+ 1, 4)
  liwork = int(5*n + 3, 4)
  allocate (work(lwork),iwork(liwork),rwork(lrwork))

  lwork = -1
  liwork = -1
  lrwork = -1
  ! get optimal work size
    call ZHEEVD('V', 'U', int(n,4), eigvectors, int(nmax,4), eigvalues, work, &
              lwork, rwork, lrwork, iwork, liwork, info)
  if (info < 0) then
    print *, irp_here, ': ZHEEVD: the ',-info,'-th argument had an illegal value'
    stop 2
  endif
  lwork  = int( real(work(1)))
  liwork = iwork(1)
  lrwork = int(rwork(1))
  deallocate (work,iwork,rwork)

  allocate (work(lwork),iwork(liwork),rwork(lrwork))
    call ZHEEVD('V', 'U', int(n,4), eigvectors, int(nmax,4), eigvalues, work, &
              lwork, rwork, lrwork, iwork, liwork, info)
  deallocate(work,iwork,rwork)


  if (info < 0) then
    print *, irp_here, ': ZHEEVD: the ',-info,'-th argument had an illegal value'
    stop 2
  else if( info > 0  ) then
     write(*,*)'ZHEEVD Failed; calling ZHEEV'
     lwork = int(2*n - 1, 4)
     lrwork = int(3*n - 2, 4)
     allocate(work(lwork),rwork(lrwork))
     lwork = -1
     call ZHEEV('V', 'L', int(n,4), eigvectors, int(nmax,4), eigvalues, work, &
                lwork, rwork, info)
     if (info < 0) then
       print *, irp_here, ': ZHEEV: the ',-info,'-th argument had an illegal value'
       stop 2
     endif
     lwork = int(work(1))
     deallocate(work)
     allocate(work(lwork))
     call ZHEEV('V', 'L', int(n,4), eigvectors, int(nmax,4), eigvalues, work, &
                lwork, rwork, info)
     if (info /= 0 ) then
       write(*,*)'ZHEEV Failed'
       stop 1
     endif
    deallocate(work,rwork)
  end if

end

subroutine lapack_diagd_diag_complex(eigvalues,eigvectors,H,nmax,n)
 use sizet
  implicit none
  BEGIN_DOC
  ! Diagonalize matrix H(complex)
  !
  ! H is untouched between input and ouptut
  !
  ! eigevalues(i) = ith lowest eigenvalue of the H matrix
  !
  ! eigvectors(i,j) = <i|psi_j> where i is the basis function and psi_j is the j th eigenvector
  !
  END_DOC
  integer(size_t), intent(in)    :: n,nmax
!  double precision, intent(out)  :: eigvectors(nmax,n)
  complex*16, intent(out)        :: eigvectors(nmax,n)
  double precision, intent(out)  :: eigvalues(n)
!  double precision, intent(in)   :: H(nmax,n)
  complex*16, intent(in)         :: H(nmax,n)
  double precision, allocatable  :: eigenvalues(:)
  complex*16,allocatable         :: work(:)
  integer         ,allocatable   :: iwork(:)
  complex*16,allocatable         :: A(:,:)
  double precision, allocatable  :: rwork(:)
  integer                        :: lrwork, lwork, info, liwork
  integer(size_t)                :: i,j,l,k

  allocate(A(nmax,n),eigenvalues(n))
! print*,'Diagonalization by jacobi'
! print*,'n = ',n

  A=H
  lwork = int(2*n*n + 2*n, 4)
  lrwork = int(2*n*n + 5*n+ 1, 4)
  liwork = int(5*n + 3, 4)
  allocate (work(lwork),iwork(liwork),rwork(lrwork))

  lwork = -1
  liwork = -1
  lrwork = -1
  ! get optimal work size
  call ZHEEVD( 'V', 'U', int(n,4), A, int(nmax,4), eigenvalues, work, lwork, &
    rwork, lrwork, iwork, liwork, info )
  if (info < 0) then
    print *, irp_here, ': ZHEEVD: the ',-info,'-th argument had an illegal value'
    stop 2
  endif
  lwork  = int( real(work(1)))
  liwork = iwork(1)
  lrwork = int(rwork(1))
  deallocate (work,iwork,rwork)

  allocate (work(lwork),iwork(liwork),rwork(lrwork))
  call ZHEEVD( 'V', 'U', int(n,4), A, int(nmax,4), eigenvalues, work, lwork, &
    rwork, lrwork, iwork, liwork, info )
  deallocate(work,iwork,rwork)

  if (info < 0) then
    print *, irp_here, ': ZHEEVD: the ',-info,'-th argument had an illegal value'
    stop 2
  else if( info > 0  ) then
     write(*,*)'ZHEEVD Failed; calling ZHEEV'
     lwork = int(2*n - 1, 4)
     lrwork = int(3*n - 2, 4)
     allocate(work(lwork),rwork(lrwork))
     lwork = -1
     call ZHEEV('V', 'L', int(n,4), A, int(nmax,4), eigenvalues, work, lwork, &
                rwork, info)
     if (info < 0) then
       print *, irp_here, ': ZHEEV: the ',-info,'-th argument had an illegal value'
       stop 2
     endif
     lwork = int(work(1))
     deallocate(work)
     allocate(work(lwork))
     call ZHEEV('V', 'L', int(n,4), A, int(nmax,4), eigenvalues, work, lwork, &
                rwork, info)
     if (info /= 0 ) then
       write(*,*)'ZHEEV Failed'
       stop 1
     endif
    deallocate(work,rwork)
  end if

  eigvectors = (0.d0,0.d0)
  eigvalues = 0.d0
  do j = 1, n
    eigvalues(j) = eigenvalues(j)
    do i = 1, n
      eigvectors(i,j) = A(i,j)
    enddo
  enddo
  deallocate(A,eigenvalues)
end

subroutine lapack_diagd_complex(eigvalues,eigvectors,H,nmax,n)
 use sizet
  implicit none
  BEGIN_DOC
  ! Diagonalize matrix H(complex)
  !
  ! H is untouched between input and ouptut
  !
  ! eigevalues(i) = ith lowest eigenvalue of the H matrix
  !
  ! eigvectors(i,j) = <i|psi_j> where i is the basis function and psi_j is the j th eigenvector
  !
  END_DOC
  integer(size_t), intent(in)    :: n,nmax
!  double precision, intent(out)  :: eigvectors(nmax,n)
  complex*16, intent(out)        :: eigvectors(nmax,n)
  double precision, intent(out)  :: eigvalues(n)
!  double precision, intent(in)   :: H(nmax,n)
  complex*16, intent(in)         :: H(nmax,n)
  double precision, allocatable  :: eigenvalues(:)
  complex*16,allocatable         :: work(:)
  integer         ,allocatable   :: iwork(:)
  complex*16,allocatable         :: A(:,:)
  double precision, allocatable  :: rwork(:)
  integer                        :: lrwork, lwork, info, liwork
  integer(size_t)                :: i,j,l,k

  allocate(A(nmax,n),eigenvalues(n))
! print*,'Diagonalization by jacobi'
! print*,'n = ',n

  A=H
  lwork = int(2*n*n + 2*n, 4)
  lrwork = int(2*n*n + 5*n+ 1, 4)
  liwork = int(5*n + 3, 4)
  allocate (work(lwork),iwork(liwork),rwork(lrwork))

  lwork = -1
  liwork = -1
  lrwork = -1
  call ZHEEVD( 'V', 'U', int(n,4), A, int(nmax,4), eigenvalues, work, lwork, &
    rwork, lrwork, iwork, liwork, info )
  if (info < 0) then
    print *, irp_here, ': ZHEEVD: the ',-info,'-th argument had an illegal value'
    stop 2
  endif
  lwork  = max(int( work( 1 ) ),lwork)
  liwork = iwork(1)
  lrwork = max(int(rwork(1),4),lrwork)
  deallocate (work,iwork,rwork)

  allocate (work(lwork),iwork(liwork),rwork(lrwork))
  call ZHEEVD( 'V', 'U', int(n,4), A, int(nmax,4), eigenvalues, work, lwork, &
    rwork, lrwork, iwork, liwork, info )
  deallocate(work,iwork,rwork)


  if (info < 0) then
    print *, irp_here, ': ZHEEVD: the ',-info,'-th argument had an illegal value'
    stop 2
  else if( info > 0  ) then
     write(*,*)'ZHEEVD Failed'
     stop 1
  end if

  eigvectors = (0.d0,0.d0)
  eigvalues = 0.d0
  do j = 1, n
    eigvalues(j) = eigenvalues(j)
    do i = 1, n
      eigvectors(i,j) = A(i,j)
    enddo
  enddo
  deallocate(A,eigenvalues)
end

subroutine lapack_diag_complex(eigvalues,eigvectors,H,nmax,n)
 use sizet
  implicit none
  BEGIN_DOC
  ! Diagonalize matrix H (complex)
  !
  ! H is untouched between input and ouptut
  !
  ! eigevalues(i) = ith lowest eigenvalue of the H matrix
  !
  ! eigvectors(i,j) = <i|psi_j> where i is the basis function and psi_j is the j th eigenvector
  !
  END_DOC
  integer(size_t), intent(in)    :: n,nmax
  complex*16, intent(out)        :: eigvectors(nmax,n)
  double precision, intent(out)  :: eigvalues(n)
  complex*16, intent(in)   :: H(nmax,n)
  double precision,allocatable   :: eigenvalues(:)
  complex*16,allocatable   :: work(:)
  complex*16,allocatable   :: A(:,:)
  double precision,allocatable   :: rwork(:)
  integer                        :: lwork, info, lrwork
  integer(size_t)                :: i,j,l,k

  allocate(A(nmax,n),eigenvalues(n))
! print*,'Diagonalization by jacobi'
! print*,'n = ',n

  A=H
  !lwork = 2*n*n + 6*n+ 1
  lwork = int(2*n - 1, 4)
  lrwork = int(3*n - 2, 4)
  allocate (work(lwork),rwork(lrwork))

  lwork = -1
  call ZHEEV( 'V', 'U', int(n,4), A, int(nmax,4), eigenvalues, work, lwork, &
    rwork, info )
  if (info < 0) then
    print *, irp_here, ': ZHEEV: the ',-info,'-th argument had an illegal value'
    stop 2
  endif
  lwork  = int( work( 1 ) )
  deallocate (work)

  allocate (work(lwork))
  call ZHEEV( 'V', 'U', int(n,4), A, int(nmax,4), eigenvalues, work, lwork, &
    rwork, info )
  deallocate(work,rwork)

  if (info < 0) then
    print *, irp_here, ': ZHEEV: the ',-info,'-th argument had an illegal value'
    stop 2
  else if( info > 0  ) then
     write(*,*)'ZHEEV Failed : ', info
     do i=1,n
      do j=1,n
        print *,  H(i,j)
      enddo
     enddo
     stop 1
  end if

  eigvectors = (0.d0,0.d0)
  eigvalues = 0.d0
  do j = 1, n
    eigvalues(j) = eigenvalues(j)
    do i = 1, n
      eigvectors(i,j) = A(i,j)
    enddo
  enddo
  deallocate(A,eigenvalues)
end

subroutine matrix_vector_product_complex(u0,u1,matrix,sze,lda)
 use sizet
 implicit none
 BEGIN_DOC
! performs u1 += u0 * matrix
 END_DOC
 integer(size_t), intent(in)     :: sze,lda
 complex*16, intent(in)    :: u0(sze)
 complex*16, intent(inout) :: u1(sze)
 complex*16, intent(in)    :: matrix(lda,sze)
 integer :: i,j
 integer                        :: incx,incy
 incx = 1
 incy = 1
 !call dsymv('U', sze, 1.d0, matrix, lda, u0, incx, 1.d0, u1, incy)
  call zhemv('U', int(sze,4), (1.d0,0.d0), matrix, int(lda,4), &
      u0, incx, (1.d0,0.d0), u1, incy)
end

subroutine ortho_canonical(overlap,LDA,N,C,LDC,m,cutoff)
 use sizet
  implicit none
  BEGIN_DOC
  ! Compute C_new=C_old.U.s^-1/2 canonical orthogonalization.
  !
  ! overlap : overlap matrix
  !
  ! LDA : leftmost dimension of overlap array
  !
  ! N : Overlap matrix is NxN (array is (LDA,N) )
  !
  ! C : Coefficients of the vectors to orthogonalize. On exit,
  !     orthogonal vectors
  !
  ! LDC : leftmost dimension of C
  !
  ! m : Coefficients matrix is MxN, ( array is (LDC,N) )
  !
  END_DOC

  integer(size_t), intent(in)    :: lda, ldc, n
  integer(size_t), intent(out)   :: m
  double precision, intent(in)   :: overlap(lda,n)
  double precision, intent(in)   :: cutoff
  double precision, intent(inout) :: C(ldc,n)
  double precision, allocatable  :: U(:,:)
  double precision, allocatable  :: Vt(:,:)
  double precision, allocatable  :: D(:)
  double precision, allocatable  :: S(:,:)
  !DIR$ ATTRIBUTES ALIGN : 64    :: U, Vt, D
  integer                        :: info
  integer(size_t)                :: i, j
  double precision :: local_cutoff

  if (n < 2) then
    return
  endif

  allocate (U(ldc,n), Vt(lda,n), D(n), S(lda,n))

  call svd(overlap,lda,U,ldc,D,Vt,lda,n,n)

  D(:) = dsqrt(D(:))
!  local_cutoff = dsqrt(cutoff)*D(1) ! such that D(i)/D(1) > dsqrt(cutoff) is kept
  local_cutoff = cutoff*D(1) ! such that D(i)/D(1) > cutoff is kept
  m=n
  do i=1,n
    if ( D(i) >= local_cutoff ) then
      D(i) = 1.d0/D(i)
    else
      m = i-1
      print *,  'Removed Linear dependencies below:', local_cutoff
      exit
    endif
  enddo
  do i=m+1,n
    D(i) = 0.d0
  enddo

  do j=1,n
    do i=1,n
      S(i,j) = U(i,j)*D(j)
    enddo
  enddo

  do j=1,n
    do i=1,n
      U(i,j) = C(i,j)
    enddo
  enddo

    call dgemm('N', 'N', int(n,4), int(n,4), int(n,4), 1.d0, U, size(U,1), S, &
             size(S,1), 0.d0, C, size(C,1))
  deallocate (U, Vt, D, S)

end


subroutine ortho_svd(A,LDA,m,n)
 use sizet
  implicit none
  BEGIN_DOC
  ! Orthogonalization via fast SVD
  !
  ! A : matrix to orthogonalize
  !
  ! LDA : leftmost dimension of A
  !
  ! m : Number of rows of A
  !
  ! n : Number of columns of A
  !
  END_DOC
  integer(size_t), intent(in)    :: m,n, LDA
  double precision, intent(inout) :: A(LDA,n)
  if (m < n) then
    call ortho_qr(A,LDA,m,n)
  endif
  double precision, allocatable :: U(:,:), D(:), Vt(:,:)
  allocate(U(m,n), D(n), Vt(n,n))
  call SVD(A,LDA,U,int(size(U,1),size_t),D,Vt,int(size(Vt,1),size_t),m,n)
  integer(size_t) :: i,j
  do j=1,n
    do i=1,m
      A(i,j) = U(i,j)
    enddo
  enddo
  deallocate(U,D, Vt)

end

subroutine ortho_qr(A,LDA,m,n)
 use sizet
  implicit none
  BEGIN_DOC
  ! Orthogonalization using Q.R factorization
  !
  ! A : matrix to orthogonalize
  !
  ! LDA : leftmost dimension of A
  !
  ! m : Number of rows of A
  !
  ! n : Number of columns of A
  !
  END_DOC
  integer(size_t), intent(in)    :: m,n, LDA
  double precision, intent(inout) :: A(LDA,n)

  integer                        :: LWORK, INFO
  double precision, allocatable  :: TAU(:), WORK(:)

  allocate (TAU(min(m,n)), WORK(1))

  LWORK=-1
  call dgeqrf( int(m,4), int(n,4), A, int(LDA,4), TAU, WORK, LWORK, INFO )
  ! /!\ int(WORK(1)) becomes negative when WORK(1) > 2147483648
  LWORK=max(int(n,4),int(WORK(1),4))

  deallocate(WORK)
  allocate(WORK(LWORK))
  call dgeqrf(int(m,4), int(n,4), A, int(LDA,4), TAU, WORK, LWORK, INFO )

  LWORK=-1
    call dorgqr(int(m,4), int(n,4), int(n,4), A, int(LDA,4), TAU, WORK, LWORK, &
              INFO)
  ! /!\ int(WORK(1)) becomes negative when WORK(1) > 2147483648
  LWORK=max(int(n,4),int(WORK(1),4))

  deallocate(WORK)
  allocate(WORK(LWORK))
    call dorgqr(int(m,4), int(n,4), int(n,4), A, int(LDA,4), TAU, WORK, LWORK, &
              INFO)

  deallocate(WORK,TAU)
end

subroutine ortho_qr_unblocked(A,LDA,m,n)
 use sizet
  implicit none
  BEGIN_DOC
  ! Orthogonalization using Q.R factorization
  !
  ! A : matrix to orthogonalize
  !
  ! LDA : leftmost dimension of A
  !
  ! n : Number of rows of A
  !
  ! m : Number of columns of A
  !
  END_DOC
  integer(size_t), intent(in)    :: m,n, LDA
  double precision, intent(inout) :: A(LDA,n)

  integer                        :: info
  double precision, allocatable  :: TAU(:), WORK(:)

  allocate (TAU(n), WORK(n))
  call dgeqr2( int(m,4), int(n,4), A, int(LDA,4), TAU, WORK, INFO )
  call dorg2r(int(m,4), int(n,4), int(n,4), A, int(LDA,4), TAU, WORK, INFO)
  deallocate(WORK,TAU)
end

subroutine ortho_lowdin(overlap,LDA,N,C,LDC,m,cutoff)
 use sizet
  implicit none
  BEGIN_DOC
  ! Compute C_new=C_old.S^-1/2 orthogonalization.
  !
  ! overlap : overlap matrix
  !
  ! LDA : leftmost dimension of overlap array
  !
  ! N : Overlap matrix is NxN (array is (LDA,N) )
  !
  ! C : Coefficients of the vectors to orthogonalize. On exit,
  !     orthogonal vectors
  !
  ! LDC : leftmost dimension of C
  !
  ! M : Coefficients matrix is MxN, ( array is (LDC,N) )
  !
  END_DOC

  integer(size_t), intent(in)    :: LDA, ldc, n, m
  double precision, intent(in)   :: overlap(lda,n)
  double precision, intent(in)   :: cutoff
  double precision, intent(inout) :: C(ldc,n)
  double precision, allocatable  :: U(:,:)
  double precision, allocatable  :: Vt(:,:)
  double precision, allocatable  :: D(:)
  double precision, allocatable  :: S(:,:)
  integer                        :: info
  integer(size_t)                :: i, j, k, mm
  double precision :: local_cutoff

  if (n < 2) then
    return
  endif

  allocate(U(ldc,n),Vt(lda,n),S(lda,n),D(n))

  call svd(overlap,lda,U,ldc,D,Vt,lda,n,n)
  D(:) = dsqrt(D(:))
  local_cutoff = dsqrt(cutoff)*D(1) ! such that D(i)/D(1) > dsqrt(cutoff) is kept
  mm=n
  do i=1,n
    if ( D(i) >= local_cutoff) then
      D(i) = 1.d0/D(i)
    else
      mm = mm-1
      D(i) = 0.d0
    endif
    do j=1,n
      S(j,i) = 0.d0
    enddo
  enddo

  if (mm < n) then
    print *,  'Removed Linear dependencies below ', local_cutoff
  endif

  !$OMP PARALLEL DEFAULT(NONE) &
  !$OMP SHARED(S,U,D,Vt,n,C,m,cutoff) &
  !$OMP PRIVATE(i,j,k)

  do k=1,n
    if (D(k) /= 0.d0) then
      !$OMP DO
      do j=1,n
        do i=1,n
          S(i,j) = S(i,j) + U(i,k)*D(k)*Vt(k,j)
        enddo
      enddo
      !$OMP END DO NOWAIT
    endif
  enddo

  !$OMP BARRIER
  !$OMP DO
  do j=1,n
    do i=1,m
      U(i,j) = C(i,j)
    enddo
  enddo
  !$OMP END DO

  !$OMP END PARALLEL

  call dgemm('N','N',int(m,4),int(n,4),int(n,4),1.d0, &
      U,size(U,1),S,size(S,1),0.d0,C,size(C,1))

  deallocate(U,Vt,S,D)
end



subroutine get_inverse(A,LDA,m,C,LDC)
 use sizet
  implicit none
  BEGIN_DOC
  ! Returns the inverse of the square matrix A
  END_DOC
  integer(size_t), intent(in)    :: m, LDA, LDC
  double precision, intent(in)   :: A(LDA,m)
  double precision, intent(out)  :: C(LDC,m)

  integer                        :: info,lwork
  integer, allocatable           :: ipiv(:)
  double precision,allocatable   :: work(:)
  allocate (ipiv(m), work(m*m))
  lwork = size(work)
  C(1:m,1:m) = A(1:m,1:m)
  call dgetrf(int(m,4),int(m,4),C,int(size(C,1),4),ipiv,info)
  if (info /= 0) then
    print *,  info
    print *, 'error in inverse (dgetrf)'
    stop -1
  endif
  call dgetri(int(m,4),C,int(size(C,1),4),ipiv,work,lwork,info)
  if (info /= 0) then
    print *,  info
    print *, 'error in inverse (dgetri)'
    stop -1
  endif
  deallocate(ipiv,work)
end

subroutine get_pseudo_inverse(A, LDA, m, n, C, LDC, cutoff)
 use sizet

  BEGIN_DOC
  ! Find C = A^-1: A(m,n), C(n,m)
  END_DOC

  implicit none
  integer(size_t), intent(in)   :: m, n, LDA, LDC
  double precision, intent(in)  :: A(LDA,n)
  double precision, intent(in)  :: cutoff
  double precision, intent(out) :: C(LDC,m)

  integer                       :: info, lwork
  integer(size_t)               :: i, j, k, n_svd
  double precision              :: D1_inv
  double precision, allocatable :: U(:,:), D(:), Vt(:,:), work(:), A_tmp(:,:)

  allocate (D(n),U(m,n),Vt(n,n),work(1),A_tmp(m,n))
  do j=1,n
    do i=1,m
      A_tmp(i,j) = A(i,j)
    enddo
  enddo
  lwork = -1
  call dgesvd('S','A', int(m,4), int(n,4), A_tmp, int(m,4), &
      D,U,int(m,4),Vt,int(n,4),work,lwork,info)
  if (info /= 0) then
    print *,  info, ': SVD failed'
    stop
  endif
  LWORK=max(int(5*min(m,n),4),int(WORK(1),4))
  deallocate(work)
  allocate(work(lwork))
  call dgesvd('S','A', int(m,4), int(n,4), A_tmp, int(m,4), &
      D,U,int(m,4),Vt,int(n,4),work,lwork,info)
  if (info /= 0) then
    print *,  info, ':: SVD failed'
    stop 1
  endif

  if(D(1) .lt. 1d-14) then
    print*, ' largest singular value is very small:', D(1)
    n_svd = 1
  else
    n_svd  = 0
    D1_inv = 1.d0 / D(1)
    do i = 1, n
      if(D(i)*D1_inv > cutoff) then
        D(i) = 1.d0 / D(i)
        n_svd = n_svd + 1
      else
        D(i) = 0.d0
      endif
    enddo
  endif

  !$OMP PARALLEL       &
  !$OMP DEFAULT (NONE) &
  !$OMP PRIVATE (i, j) &
  !$OMP SHARED (n, n_svd, D, Vt)
  !$OMP DO
  do j = 1, n
    do i = 1, n_svd
      Vt(i,j) = D(i) * Vt(i,j)
    enddo
  enddo
  !$OMP END DO
  !$OMP END PARALLEL

  call dgemm('T', 'T', int(n,4), int(m,4), int(n_svd,4), &
      1.d0, Vt, size(Vt,1), U, size(U,1), 0.d0, C, size(C,1))

  deallocate(U,D,Vt,work,A_tmp)

end



subroutine find_rotation(A,LDA,B,m,C,n)
 use sizet
  implicit none
  BEGIN_DOC
  ! Find A.C = B
  END_DOC
  integer(size_t), intent(in)    :: m,n, LDA
  double precision, intent(in)   :: A(LDA,n), B(LDA,n)
  double precision, intent(out)  :: C(n,n)

  double precision, allocatable  :: A_inv(:,:)
  allocate(A_inv(LDA,n))
  call get_pseudo_inverse(A,LDA,m,n,A_inv,LDA,1.d-10)

  integer                        :: i,j,k
  call dgemm('N','N',int(n,4),int(n,4),int(m,4), &
      1.d0,A_inv,int(n,4),B,int(LDA,4),0.d0,C,int(n,4))
  deallocate(A_inv)
end


subroutine apply_rotation(A,LDA,R,LDR,B,LDB,m,n)
 use sizet
  implicit none
  BEGIN_DOC
  ! Apply the rotation found by find_rotation
  END_DOC
  integer(size_t), intent(in)    :: m,n, LDA, LDB, LDR
  double precision, intent(in)   :: R(LDR,n)
  double precision, intent(in)   :: A(LDA,n)
  double precision, intent(out)  :: B(LDB,n)
  call dgemm('N','N',int(m,4),int(n,4),int(n,4), &
      1.d0,A,int(LDA,4),R,int(LDR,4),0.d0,B,int(LDB,4))
end

subroutine lapack_diagd(eigvalues,eigvectors,H,nmax,n)
 use sizet
  implicit none
  BEGIN_DOC
  ! Diagonalize matrix H
  !
  ! H is untouched between input and ouptut
  !
  ! eigevalues(i) = ith lowest eigenvalue of the H matrix
  !
  ! eigvectors(i,j) = <i|psi_j> where i is the basis function and psi_j is the j th eigenvector
  !
  END_DOC
  integer(size_t), intent(in)    :: n,nmax
  double precision, intent(out)  :: eigvectors(nmax,n)
  double precision, intent(out)  :: eigvalues(n)
  double precision, intent(in)   :: H(nmax,n)
  double precision,allocatable   :: eigenvalues(:)
  double precision,allocatable   :: work(:)
  integer         ,allocatable   :: iwork(:)
  double precision,allocatable   :: A(:,:)
  integer                        :: lwork, info, liwork
  integer(size_t)                :: i,j,l,k

  allocate(A(nmax,n),eigenvalues(n))
  ! print*,'Diagonalization by jacobi'
  ! print*,'n = ',n

  A=H
  lwork = 1
  liwork = 1
  allocate (work(lwork),iwork(liwork))

  lwork = -1
  liwork = -1
  call DSYEVD( 'V', 'U', n, A, nmax, eigenvalues, work, lwork,       &
      iwork, liwork, info )
  if (info < 0) then
    print *, irp_here, ': DSYEVD: the ',-info,'-th argument had an illegal value'
    stop 2
  endif
  ! /!\ int(WORK(1)) becomes negative when WORK(1) > 2147483648
  LWORK  = int(max(int(work(1)), 2*n*n + 6*n+ 1), 4)
  liwork = int(max(iwork(1), 5*n + 3), 4)
  deallocate (work,iwork)

  allocate (work(lwork),iwork(liwork))
  call DSYEVD( 'V', 'U', n, A, nmax, eigenvalues, work, lwork,       &
      iwork, liwork, info )
  deallocate(work,iwork)

  if (info < 0) then
    print *, irp_here, ': DSYEVD: the ',-info,'-th argument had an illegal value'
    stop 2
  else if( info > 0  ) then
    write(*,*)'DSYEVD Failed'
    stop 1
  end if

  eigvectors = 0.d0
  eigvalues = 0.d0
  do j = 1, n
    eigvalues(j) = eigenvalues(j)
    do i = 1, n
      eigvectors(i,j) = A(i,j)
    enddo
  enddo
  deallocate(A,eigenvalues)
end

subroutine lapack_diag(eigvalues,eigvectors,H,nmax,n)
 use sizet
  implicit none
  BEGIN_DOC
  ! Diagonalize matrix H
  !
  ! H is untouched between input and ouptut
  !
  ! eigevalues(i) = ith lowest eigenvalue of the H matrix
  !
  ! eigvectors(i,j) = <i|psi_j> where i is the basis function and psi_j is the j th eigenvector
  !
  END_DOC
  integer(size_t), intent(in)    :: n,nmax
  double precision, intent(out)  :: eigvectors(nmax,n)
  double precision, intent(out)  :: eigvalues(n)
  double precision, intent(in)   :: H(nmax,n)
  double precision,allocatable   :: eigenvalues(:)
  double precision,allocatable   :: work(:)
  double precision,allocatable   :: A(:,:)
  integer                        :: lwork, info, liwork
  integer(size_t)                :: i,j,l,k

  allocate(A(nmax,n),eigenvalues(n))

  A=H
  lwork = 1
  allocate (work(lwork))

  lwork = -1
  call DSYEV( 'V', 'U', n, A, nmax, eigenvalues, work, lwork, &
    info )
  if (info < 0) then
    print *, irp_here, ': DSYEV: the ',-info,'-th argument had an illegal value'
    stop 2
  endif
  ! /!\ int(WORK(1)) becomes negative when WORK(1) > 2147483648
  LWORK  = int(max(int(work(1)), 2*n*n + 6*n+ 1), 4)
  deallocate (work)

  allocate (work(lwork))
  call DSYEV( 'V', 'U', n, A, nmax, eigenvalues, work, lwork, &
    info )
  deallocate(work)

  if (info < 0) then
    print *, irp_here, ': DSYEV: the ',-info,'-th argument had an illegal value'
    stop 2
  else if( info > 0  ) then
     write(*,*)'DSYEV Failed : ', info
     do i=1,n
      do j=1,n
        print *,  H(i,j)
      enddo
     enddo
     stop 1
  end if

  eigvectors = 0.d0
  eigvalues = 0.d0
  do j = 1, n
    eigvalues(j) = eigenvalues(j)
    do i = 1, n
      eigvectors(i,j) = A(i,j)
    enddo
  enddo
  deallocate(A,eigenvalues)
end

subroutine nullify_small_elements(m,n,A,LDA,thresh)
 use sizet
  implicit none
  BEGIN_DOC
  ! Nullifies, in place, the small elements of the m by n matrix A
  ! (stored as A(LDA, n)). An element is set to zero if |A(i,j)| <
  ! 1.d-99 or |A(i,j)| / amax < thresh, where amax is the largest
  ! modulus of the elements of A. If amax = 0, A is left unchanged.
  END_DOC
  integer(size_t), intent(in) :: m,n,LDA
  double precision, intent(inout) :: A(LDA,n)
  double precision, intent(in) :: thresh
  integer(size_t) :: i,j
  double precision :: amax

  ! Find max value
  amax = 0.d0
  do j=1,n
    do i=1,m
      amax = max(dabs(A(i,j)), amax)
    enddo
  enddo
  if (amax == 0.d0) return
  amax = 1.d0/amax

  ! Remove tiny elements
  do j=1,n
    do i=1,m
      if ( (dabs(A(i,j) * amax) < thresh).or.(dabs(A(i,j)) < 1.d-99) ) then
         A(i,j) = 0.d0
      endif
    enddo
  enddo

end

subroutine restore_symmetry(m,n,A,LDA,thresh)
 use sizet

  implicit none

  BEGIN_DOC
  ! Tries to find the matrix elements that are the same, and sets them
  ! to the average value.
  ! If restore_symm is False, only nullify small elements
  END_DOC

  integer(size_t), intent(in) :: m,n,LDA
  double precision, intent(inout) :: A(LDA,n)
  double precision, intent(in) :: thresh

  double precision, allocatable :: copy(:), copy_sign(:)
  integer(size_t), allocatable :: key(:), ii(:), jj(:)
  integer(size_t) :: sze, pi, pf, idx, i,j,k
  double precision :: average, val, thresh2

  thresh2 = dsqrt(thresh)

  sze = m * n

  allocate(copy(sze),copy_sign(sze),key(sze),ii(sze),jj(sze))

  ! Copy to 1D
  !$OMP PARALLEL if (m>100) &
  !$OMP SHARED(A,m,n,sze,copy_sign,copy,key,ii,jj) &
  !$OMP PRIVATE(i,j,k) &
  !$OMP DEFAULT(NONE)
  !$OMP DO
  do j = 1, n
    do i = 1, m
      k = i+(j-1)*m
      copy(k) = A(i,j)
      copy_sign(k) = sign(1.d0,copy(k))
      copy(k) = -dabs(copy(k))
      key(k) = k
      ii(k) = i
      jj(k) = j
    enddo
  enddo
  !$OMP END DO
  !$OMP END PARALLEL

  ! Sort
  call dsort_big(copy,key,sze)
  call i8set_order_big(ii,key,sze)
  call i8set_order_big(jj,key,sze)
  call dset_order_big(copy_sign,key,sze)

  !TODO
  ! Parallelization with OMP

  ! Symmetrize
  i = 1
  do while (i < sze)
    pi = i
    pf = i

    ! Exit if the remaining elements are below thresh
    if (-copy(i) <= thresh) exit

    val = 1d0/copy(i)
    do while (dabs(val * copy(pf+1) - 1d0) < thresh2)
      pf = pf + 1
      ! if pf == sze, copy(pf+1) will not be valid
      if (pf == sze) then
        exit
      endif
    enddo
    ! if pi and pf are different do the average from pi to pf
    if (pf - pi > 0) then
      average = 0d0
      do j = pi, pf
        average = average + copy(j)
      enddo
      average = average / (pf-pi+1.d0)
      do j = pi, pf
        copy(j) = average
      enddo
      ! Update i
      i = pf
    endif

    ! Update i
    i = i + 1
  enddo

  ! To nullify the remaining elements that are below the threshold
  if (i == sze) then
    if (-copy(i) <= thresh) then
      copy(i) = 0d0
    endif
  else
    copy(i:) = 0.d0
  endif

  !$OMP PARALLEL if (sze>10000) &
  !$OMP SHARED(m,sze,copy_sign,copy,key,A,ii,jj) &
  !$OMP PRIVATE(i,j,k,idx) &
  !$OMP DEFAULT(NONE)
  ! copy -> A
  !$OMP DO
  do k = 1, sze
      i = ii(k)
      j = jj(k)
      A(i,j) = sign(copy(k),copy_sign(k))
  enddo
  !$OMP END DO
  !$OMP END PARALLEL

  deallocate(copy,copy_sign,key,ii,jj)

end

subroutine diag_nonsym_right(n, A, A_ldim, V, V_ldim, energy, E_ldim)
 use sizet

  implicit none
  BEGIN_DOC
  ! Diagonalizes the nonsymmetric n by n matrix A (A(A_ldim, n)) with
  ! LAPACK dgeevx (right eigenvectors, balancing). On exit, energy(i)
  ! and V(:, i) (V(V_ldim, n)) hold the eigenvalues and eigenvectors,
  ! sorted in increasing order of the stored eigenvalue; a complex
  ! pair (any nonzero Im(lambda)) is stored as two columns: (Re, Im) of
  ! the eigenvalue and of the eigenvalue times the eigenvector.
  END_DOC

  integer(size_t), intent(in)   :: n, A_ldim, V_ldim, E_ldim
  double precision, intent(in)  :: A(A_ldim,n)
  double precision, intent(out) :: energy(E_ldim), V(V_ldim,n)

  character*1                   :: JOBVL, JOBVR, BALANC, SENSE
  integer(size_t)               :: i, j, k, ib, ie, n_blk
  integer                       :: ILO, IHI, lda, ldvl, ldvr, LWORK, INFO
  double precision              :: ABNRM
  integer(size_t), allocatable  :: iorder(:), blk_first(:), blk_n(:)
  integer,          allocatable :: IWORK(:)
  double precision, allocatable :: WORK(:), SCALE_array(:), RCONDE(:), RCONDV(:)
  double precision, allocatable :: Atmp(:,:), WR(:), WI(:), VL(:,:), VR(:,:), Vtmp(:)
  double precision, allocatable :: energy_loc(:), V_loc(:,:), blk_key(:)

  allocate( Atmp(n,n), WR(n), WI(n), VL(1,1), VR(n,n) )
  do i = 1, n
    do j = 1, n
      Atmp(j,i) = A(j,i)
    enddo
  enddo

  JOBVL  = "N" ! computes the left  eigenvectors
  JOBVR  = "V" ! computes the right eigenvectors
  BALANC = "B" ! Diagonal scaling and Permutation for optimization
  SENSE  = "V" ! Determines which reciprocal condition numbers are computed
  lda  = int(n,4)
  ldvr = int(n,4)
  ldvl = 1

  ! dgeevx with SENSE='V' needs IWORK of size N+6 (LAPACK dgeevx.f);
  ! the former 2*N-2 was short for N < 8.
  allocate( WORK(1), SCALE_array(n), RCONDE(n), RCONDV(n), IWORK(n+6) )

  LWORK = -1 ! to ask for the optimal size of WORK
  call dgeevx( BALANC, JOBVL, JOBVR, SENSE                  & ! CHARACTERS
             , int(n,4), Atmp, lda & ! MATRIX TO DIAGONALIZE
             , WR, WI                                       & ! REAL AND IMAGINARY PART OF EIGENVALUES
             , VL, ldvl, VR, ldvr                           & ! LEFT AND RIGHT EIGENVECTORS
             , ILO, IHI, SCALE_array, ABNRM, RCONDE, RCONDV & ! OUTPUTS OF OPTIMIZATION
             , WORK, LWORK, IWORK, INFO )

  if(INFO .ne. 0) then
    print*, 'dgeevx failed !!', INFO
    stop
  endif

  LWORK = max(int(work(1)), 1) ! this is the optimal size of WORK
  deallocate(WORK)
  allocate(WORK(LWORK))
  call dgeevx( BALANC, JOBVL, JOBVR, SENSE                  &
             , int(n,4), Atmp, lda                         &
             , WR, WI                                       &
             , VL, ldvl, VR, ldvr                           &
             , ILO, IHI, SCALE_array, ABNRM, RCONDE, RCONDV &
             , WORK, LWORK, IWORK, INFO )
  if(INFO .ne. 0) then
    print*, 'dgeevx failed !!', INFO
    stop
  endif

  deallocate( WORK, SCALE_array, RCONDE, RCONDV, IWORK )
  deallocate( VL, Atmp )


  allocate( energy_loc(n), V_loc(n,n) )
  allocate( blk_key(n), blk_first(n), blk_n(n) )
  energy_loc = 0.d0
  V_loc = 0.d0
  n_blk = 0

  i = 1
  do while(i .le. n)

!    print*, i, WR(i), WI(i)

    n_blk = n_blk + 1
    blk_first(n_blk) = i
    blk_key(n_blk)   = WR(i)

    if (WI(i) /= 0.d0) then

      print*, ' Found an imaginary component to eigenvalue'
      print*, ' Re(i) + Im(i)', i, WR(i), WI(i)

      energy_loc(i) = WR(i)
      do j = 1, n
        V_loc(j,i) = WR(i) * VR(j,i) - WI(i) * VR(j,i+1)
      enddo
      energy_loc(i+1) = WI(i)
      do j = 1, n
        V_loc(j,i+1) = WR(i) * VR(j,i+1) + WI(i) * VR(j,i)
      enddo
      blk_n(n_blk) = 2
      i = i + 2

    else

      energy_loc(i) = WR(i)
      do j = 1, n
        V_loc(j,i) = VR(j,i)
      enddo
      blk_n(n_blk) = 1
      i = i + 1

    endif

  enddo

  deallocate(WR, WI, VR)


  ! ordering: a complex pair is ONE sort unit keyed on Re(lambda), so its
  ! two columns stay consecutive; real modes keep the increasing order.
  ! (The former sort ran on energy_loc, which holds (a, b) for a pair, so
  ! a real eigenvalue between a and b could separate the two columns.)
  allocate( iorder(n_blk) )
  do i = 1, n_blk
    iorder(i) = i
  enddo
  call dsort_big(blk_key, iorder, n_blk)

  ib = 0
  do k = 1, n_blk
    i = blk_first(iorder(k))
    do j = 0, blk_n(iorder(k)) - 1
      ib = ib + 1
      energy(ib) = energy_loc(i+j)
      do ie = 1, n
        V(ie,ib) = V_loc(ie,i+j)
      enddo
    enddo
  enddo
  deallocate( iorder, blk_key, blk_first, blk_n )
  deallocate(V_loc, energy_loc)

end subroutine diag_nonsym_right

! ---

logical function diag_nonsym_bi_finite(x)
  implicit none
  BEGIN_DOC
  ! Return .false. for a NaN or an infinity in IEEE-754 binary64. The
  ! exponent-bit test is intentional: QP is built with -ffast-math, under
  ! which ieee_is_finite may be optimized to .true..
  END_DOC

  double precision, intent(in) :: x
  integer(8) :: bits
  integer(8), parameter :: exponent_mask = 9218868437227405312_8

  bits = transfer(x, 0_8)
  diag_nonsym_bi_finite = iand(bits, exponent_mask) /= exponent_mask

end function diag_nonsym_bi_finite

! ---

subroutine diag_nonsym_bi(n, A, A_ldim, Vr, Vr_ldim, Vl, Vl_ldim &
                        , energy, E_ldim, rconde, rcondv, col_pair)
  use sizet

  implicit none
  BEGIN_DOC
  ! Left and right eigenvectors of the nonsymmetric real n by n matrix A
  ! (A(A_ldim, n)) with LAPACK dgeevx: JOBVL='V', JOBVR='V',
  ! BALANC='B', SENSE='B'. A is copied, never modified.
  !
  ! The first seven arguments, the ordering and the storage of `energy`
  ! and of the right eigenvectors are those of `diag_nonsym_right`:
  ! `energy(i)` and `Vr(:,i)` hold the eigenvalues and right
  ! eigenvectors sorted in increasing order of Re(lambda), and a complex
  ! pair (any nonzero Im(lambda)) is stored as two consecutive columns.
  ! No absolute imaginary-part filter is applied: a tiny nonzero pair is
  ! still a pair, and `col_pair` is the explicit mode-classification map.
  !
  ! Storage of a complex pair. Let lambda = a + i b with b > 0, let
  ! z = x + i y be LAPACK's right eigenvector (A z = lambda z) and
  ! vl = p + i q the left one (vl^H A = lambda vl^H). The four stored
  ! columns are
  !
  !   Vr(:,i)   = Re(lambda z)  = a x - b y
  !   Vr(:,i+1) = Im(lambda z)  = b x + a y
  !   Vl(:,i)   = Re(lambda vl) = a p - b q
  !   Vl(:,i+1) = Im(lambda vl) = b p + a q
  !
  ! The right pair is `diag_nonsym_right`'s convention, unchanged. The
  ! left pair follows from the requirement that the stored columns
  ! reproduce u_i^T v_j = delta_ij in the bilinear (transpose, not
  ! conjugate-transpose) sense. A being real, w = conj(vl) is a left
  ! eigenvector in that sense, w^T A = lambda w^T. With s = Re(vl^H z)
  ! > 0, the biorthogonality of the eigenvectors of the distinct
  ! eigenvalues lambda and conj(lambda) gives vl^H conj(z) = 0, i.e.
  !
  !   p^T x = q^T y = s/2 ,    p^T y = q^T x = 0 .                (1)
  !
  ! Inserting (1) in the four scalar products of the stored columns:
  !
  !   Vl(:,i)^T   Vr(:,i)   = a^2 (p^T x) + b^2 (q^T y) = |l|^2 s/2
  !   Vl(:,i)^T   Vr(:,i+1) = a b (p^T x) - a b (q^T y) = 0
  !   Vl(:,i+1)^T Vr(:,i)   = a b (p^T x) - a b (q^T y) = 0
  !   Vl(:,i+1)^T Vr(:,i+1) = b^2 (p^T x) + a^2 (q^T y) = |l|^2 s/2
  !
  ! with |l|^2 = |lambda|^2, so the 2 by 2 block is
  ! sigma = |lambda|^2 s / 2 times the identity. The same lambda scaling
  ! on both sides is what keeps it scalar and diagonal; scaling conj(vl)
  ! instead would not. Blocks of different eigenvalues vanish for the
  ! same reason. The routine divides the left block by that scalar,
  ! computed as Vl_block <- Vl_block (Vl_block^T Vr_block)^{-1}, which is
  ! the division whenever the block is sigma times the identity and
  ! stays exact otherwise, so that on exit
  !
  !   u_i^T v_j = Vl(:,i)^T Vr(:,j) = delta_ij
  !
  ! to machine precision. A real mode is treated alike with
  ! s = vl^T vr: only its left vector is divided by s, its right vector
  ! is LAPACK's, untouched. Compared with a raw dgeevx output only the
  ! scaling of the left vectors changes, never their direction.
  !
  ! rconde(1:n) and rcondv(1:n) are dgeevx's RCONDE and RCONDV for
  ! SENSE='B', in the stored order, like the columns; the two columns of
  ! a pair carry the same value.
  !
  ! The optional col_pair(1:n) makes the pair structure explicit, which
  ! `energy` alone does not: col_pair(i) = 0 for a real mode, 1 for the
  ! first and 2 for the second column of a complex pair. A caller that
  ! keeps the real modes only (a TC or CI Hamiltonian, where the
  ! spectrum is real by construction) selects the columns with
  ! col_pair = 0 rather than guessing from `energy`.
  !
  ! The scaling of the left vectors is NOT reversible: a caller that
  ! needs LAPACK's own normalisation must renormalise what comes out
  ! (see `non_hrmt_real_diag`, which applies unit Euclidean norm and a
  ! positive largest component, the rule measured for this LAPACK's
  ! dgeev/dgeevx on both left and right vectors).
  ! Conditioning is REPORTED, never fatal. A WARNING is printed when
  ! min(rconde) or min(rcondv) is below 1.d-8, and the vectors are
  ! returned as computed. A block whose bilinear overlap is singular
  ! (|s| < 1.d-14 for a real mode, |det| < 1.d-280 for a pair) is left
  ! unscaled with a WARNING naming the column: u^T v = 1 is then not
  ! achievable and the caller must test it, see `bi_ortho_check`. If
  ! dgeevx returns INFO /= 0 a WARNING carries INFO, every output is
  ! zero and rconde = rcondv = 0; an optional col_pair is zeroed too.
  ! Non-finite input or raw LAPACK output follows the same zeroing path
  ! with a WARNING, so no NaN or infinity reaches the stored columns.
  !
  ! Cost: one dgeevx, O(n^3), then O(n^2) for the scaling and the
  ! permutation; memory is six n by n matrices, six n-vectors and
  ! dgeevx's workspace. n >= 1 for a solve; n = 0 is used by the regression
  ! to exercise LAPACK's INFO path.
  END_DOC

  double precision, parameter   :: thr_rcond = 1.d-8
  double precision, parameter   :: thr_s     = 1.d-14
  double precision, parameter   :: thr_det   = 1.d-280

  integer(size_t), intent(in)   :: n, A_ldim, Vr_ldim, Vl_ldim, E_ldim
  double precision, intent(in)  :: A(A_ldim,n)
  double precision, intent(out) :: Vr(Vr_ldim,n), Vl(Vl_ldim,n)
  double precision, intent(out) :: energy(E_ldim), rconde(n), rcondv(n)
  integer, intent(out), optional :: col_pair(n)

  character*1                   :: JOBVL, JOBVR, BALANC, SENSE
  integer                       :: ILO, IHI, lda, ldvl, ldvr, LWORK, INFO
  double precision              :: ABNRM
  integer,          allocatable :: IWORK(:)
  double precision, allocatable :: WORK(:), SCALE_array(:)
  double precision, allocatable :: Atmp(:,:), WR(:), WI(:)
  double precision, allocatable :: VLr(:,:), VRr(:,:)
  double precision, allocatable :: RCDE(:), RCDV(:)
  double precision, allocatable :: energy_lap(:), Vr_lap(:,:), Vl_lap(:,:)
  double precision, allocatable :: blk_key(:), u_tmp(:), v_tmp(:)
  integer(size_t),  allocatable :: blk_first(:), blk_n(:), iorder(:)
  integer(size_t)               :: i, j, k, n_blk, ib, ie, iv
  double precision              :: lam_r, lam_i, s, b11, b12, b21, b22, det
  double precision              :: rce_min, rcv_min
  logical                       :: finite_ok
  logical, external             :: diag_nonsym_bi_finite

  ! Reject non-finite input before LAPACK. The exponent-bit helper remains
  ! valid under the production -ffast-math flags.

  finite_ok = .True.
  do j = 1, n
    do i = 1, n
      if (.not. diag_nonsym_bi_finite(A(i,j))) finite_ok = .False.
    enddo
  enddo
  if (.not. finite_ok) then
    print *, ' WARNING diag_nonsym_bi: non-finite input matrix'
    print *, '   outputs are zero'
    Vr = 0.d0
    Vl = 0.d0
    energy = 0.d0
    rconde = 0.d0
    rcondv = 0.d0
    if (present(col_pair)) col_pair = 0
    return
  endif

  ! --- LAPACK

  allocate( Atmp(n,n), WR(n), WI(n), VLr(n,n), VRr(n,n) )
  do j = 1, n
    do i = 1, n
      Atmp(i,j) = A(i,j)
    enddo
  enddo

  JOBVL  = 'V' ! compute the left  eigenvectors
  JOBVR  = 'V' ! compute the right eigenvectors
  BALANC = 'B' ! diagonal scaling and permutation
  SENSE  = 'B' ! both RCONDE and RCONDV
  lda    = int(n,4)
  ldvl   = int(n,4)
  ldvr   = int(n,4)

  ! dgeevx with SENSE='B' wants IWORK of size N+6, not the 2*N-2 of
  ! diag_nonsym_right. IWORK is not referenced when SENSE='N' or 'E'.

  allocate( WORK(1), SCALE_array(n), RCDE(n), RCDV(n), IWORK(n+6) )

  LWORK = -1 ! ask for the optimal size of WORK
  call dgeevx( BALANC, JOBVL, JOBVR, SENSE                  &
             , int(n,4), Atmp, lda                          &
             , WR, WI                                       &
             , VLr, ldvl, VRr, ldvr                         &
             , ILO, IHI, SCALE_array, ABNRM, RCDE, RCDV     &
             , WORK, LWORK, IWORK, INFO )
  if (INFO == 0) then
    LWORK = max(int(WORK(1)), 1)
    deallocate(WORK)
    allocate(WORK(LWORK))
    call dgeevx( BALANC, JOBVL, JOBVR, SENSE                &
               , int(n,4), Atmp, lda                        &
               , WR, WI                                     &
               , VLr, ldvl, VRr, ldvr                       &
               , ILO, IHI, SCALE_array, ABNRM, RCDE, RCDV   &
               , WORK, LWORK, IWORK, INFO )
  endif
  deallocate( WORK, SCALE_array, IWORK, Atmp )

  if (INFO /= 0) then
    print *, ' WARNING diag_nonsym_bi: dgeevx returned INFO = ', INFO
    print *, '   the eigenproblem is not solved, outputs are zero'
    Vr     = 0.d0
    Vl     = 0.d0
    energy = 0.d0
    rconde = 0.d0
    rcondv = 0.d0
    if (present(col_pair)) col_pair = 0
    deallocate( WR, WI, VLr, VRr, RCDE, RCDV )
    return
  endif

  ! Check the raw LAPACK outputs before any scaling or sorting. Finite
  ! input can still overflow, and NaNs must not reach the stored arrays.

  finite_ok = .True.
  do i = 1, n
    if (.not. diag_nonsym_bi_finite(WR(i)) .or. &
        .not. diag_nonsym_bi_finite(WI(i))) finite_ok = .False.
    if (.not. diag_nonsym_bi_finite(RCDE(i)) .or. &
        .not. diag_nonsym_bi_finite(RCDV(i))) finite_ok = .False.
    do j = 1, n
      if (.not. diag_nonsym_bi_finite(VLr(j,i)) .or. &
          .not. diag_nonsym_bi_finite(VRr(j,i))) finite_ok = .False.
    enddo
  enddo
  if (.not. finite_ok) then
    print *, ' WARNING diag_nonsym_bi: non-finite LAPACK output'
    print *, '   outputs are zero'
    Vr = 0.d0
    Vl = 0.d0
    energy = 0.d0
    rconde = 0.d0
    rcondv = 0.d0
    if (present(col_pair)) col_pair = 0
    deallocate( WR, WI, VLr, VRr, RCDE, RCDV )
    return
  endif

  ! --- stored columns, in LAPACK's order

  allocate( energy_lap(n), Vr_lap(n,n), Vl_lap(n,n) )
  allocate( blk_key(n), blk_first(n), blk_n(n) )
  allocate( u_tmp(n), v_tmp(n) )

  energy_lap = 0.d0
  Vr_lap     = 0.d0
  Vl_lap     = 0.d0
  n_blk      = 0

  i = 1
  do while (i <= n)

    if (WI(i) /= 0.d0) then

      ! complex pair, lambda = a + i b

      lam_r = WR(i)
      lam_i = WI(i)
      do j = 1, n
        Vr_lap(j,i  ) = lam_r * VRr(j,i) - lam_i * VRr(j,i+1)
        Vr_lap(j,i+1) = lam_i * VRr(j,i) + lam_r * VRr(j,i+1)
        Vl_lap(j,i  ) = lam_r * VLr(j,i) - lam_i * VLr(j,i+1)
        Vl_lap(j,i+1) = lam_i * VLr(j,i) + lam_r * VLr(j,i+1)
      enddo
      energy_lap(i  ) = lam_r
      energy_lap(i+1) = lam_i

      ! the 2 by 2 overlap is sigma times the identity, divide it out

      b11 = 0.d0
      b12 = 0.d0
      b21 = 0.d0
      b22 = 0.d0
      do j = 1, n
        b11 = b11 + Vl_lap(j,i  ) * Vr_lap(j,i  )
        b12 = b12 + Vl_lap(j,i  ) * Vr_lap(j,i+1)
        b21 = b21 + Vl_lap(j,i+1) * Vr_lap(j,i  )
        b22 = b22 + Vl_lap(j,i+1) * Vr_lap(j,i+1)
      enddo
      det = b11 * b22 - b12 * b21
      if (dabs(det) < thr_det) then
        print *, ' WARNING diag_nonsym_bi: singular biorthogonal block'
        print *, '   columns', i, i+1, 'det = ', det
        print *, '   left vectors left unscaled, u^T v = 1 is lost'
      else
        do j = 1, n
          u_tmp(j) = ( b22 * Vl_lap(j,i  ) &
                     - b21 * Vl_lap(j,i+1) ) / det
          v_tmp(j) = ( b11 * Vl_lap(j,i+1) &
                     - b12 * Vl_lap(j,i  ) ) / det
        enddo
        do j = 1, n
          Vl_lap(j,i  ) = u_tmp(j)
          Vl_lap(j,i+1) = v_tmp(j)
        enddo
      endif

      n_blk = n_blk + 1
      blk_first(n_blk) = i
      blk_n(n_blk)     = 2
      blk_key(n_blk)   = lam_r
      i = i + 2

    else

      ! real mode

      energy_lap(i) = WR(i)
      s = 0.d0
      do j = 1, n
        Vr_lap(j,i) = VRr(j,i)
        Vl_lap(j,i) = VLr(j,i)
        s = s + VLr(j,i) * VRr(j,i)
      enddo
      if (dabs(s) < thr_s) then
        print *, ' WARNING diag_nonsym_bi: biorthogonally singular mode'
        print *, '   column', i, 'energy', WR(i), 'u^T v = ', s
        print *, '   left vector left unscaled, u^T v = 1 is lost'
      else
        do j = 1, n
          Vl_lap(j,i) = Vl_lap(j,i) / s
        enddo
      endif

      n_blk = n_blk + 1
      blk_first(n_blk) = i
      blk_n(n_blk)     = 1
      blk_key(n_blk)   = WR(i)
      i = i + 1

    endif

  enddo

  deallocate( VLr, VRr )

  ! --- ordering: sort the blocks on Re(lambda), a pair staying on its
  ! --- two consecutive columns

  allocate( iorder(n_blk) )
  do k = 1, n_blk
    iorder(k) = k
  enddo
  call dsort_big(blk_key, iorder, n_blk)

  ib = 0
  do k = 1, n_blk
    i = blk_first(iorder(k))
    do j = 0, blk_n(iorder(k)) - 1
      ib = ib + 1
      energy(ib) = energy_lap(i+j)
      rconde(ib) = RCDE(i+j)
      rcondv(ib) = RCDV(i+j)
      do ie = 1, n
        Vr(ie,ib) = Vr_lap(ie,i+j)
        Vl(ie,ib) = Vl_lap(ie,i+j)
      enddo
      if (present(col_pair)) then
        if (blk_n(iorder(k)) == 1) then
          col_pair(ib) = 0
        else
          col_pair(ib) = int(j,4) + 1
        endif
      endif
    enddo
  enddo

  deallocate( iorder, blk_key, blk_first, blk_n )
  deallocate( energy_lap, Vr_lap, Vl_lap, u_tmp, v_tmp )

  ! --- conditioning report, never fatal

  rce_min = huge(1.d0)
  rcv_min = huge(1.d0)
  ie = 1
  iv = 1
  do i = 1, n
    if (rconde(i) < rce_min) then
      rce_min = rconde(i)
      ie = i
    endif
    if (rcondv(i) < rcv_min) then
      rcv_min = rcondv(i)
      iv = i
    endif
  enddo

  if ((rce_min < thr_rcond) .or. (rcv_min < thr_rcond)) then
    print *, ' WARNING diag_nonsym_bi: ill-conditioned eigenproblem'
    print *, '   n, min(RCONDE), min(RCONDV)', n, rce_min, rcv_min
    print *, '   eigenvalue ', ie, energy(ie), ' RCONDE ', rconde(ie)
    print *, '   eigenvector', iv, energy(iv), ' RCONDV ', rcondv(iv)
    print *, '   vectors returned as computed, u^T v = 1 may be lost'
  endif

  deallocate( WR, WI, RCDE, RCDV )

end subroutine diag_nonsym_bi

! ---

! Taken from GammCor thanks to Michal Hapka :-)


subroutine pivoted_cholesky( A, rank, tol, ndim, U)
 use sizet
BEGIN_DOC
! Cholesky factorization with complete pivoting (LAPACK dpstrf).
! On exit, A is destroyed and A = U * U**T, where U(ndim, 1:rank)
! is the unpermuted (rows restored to the original order) factor.
!
! rank: on input, the number of columns of U; on output, the rank
! found for the given tol (tol < 0: LAPACK default).
END_DOC
!
! A = U**T * U
!
! matrix A is destroyed inside this subroutine
! Cholesky vectors are stored in U
! dimension of U: U(1:n, 1:rank)
! U is allocated inside this subroutine
! rank is the number of Cholesky vectors depending on tol
!
integer(size_t)                  :: ndim
integer(size_t), intent(inout)   :: rank
double precision, intent(inout)  :: A(ndim, ndim)
double precision, intent(out)    :: U(ndim, rank)
double precision, intent(in)     :: tol

integer, dimension(:), allocatable          :: piv
double precision, dimension(:), allocatable :: work
character, parameter :: uplo = 'L'
integer :: LDA
integer :: info
integer :: rank4
integer(size_t) :: k, rank0
integer :: l

rank0 = rank
LDA = int(ndim,4)
allocate(piv(ndim))
allocate(work(2*ndim))
rank4 = int(rank, 4)
call dpstrf(uplo, int(ndim,4), A, LDA, piv, rank4, tol, work, info)
rank = int(rank4, size_t)

if (rank > rank0) then
  print *, 'Bug: rank > rank0 in pivoted cholesky. Increase rank before calling'
  stop
end if

do k = 1, ndim
  A(k,k+1:ndim) = 0.00D+0
end do
! TODO: It should be possible to use only one vector of size (1:rank) as a buffer
! to do the swapping in-place
U(:,:) = 0.00D+0
do k = 1, ndim
  l = piv(k)
  U(l, 1:rank) = A(k,1:rank)
end do

end subroutine pivoted_cholesky

subroutine exp_matrix(X,n,exp_X)
 use sizet
 implicit none
 double precision, intent(in) :: X(n,n)
 integer(size_t), intent(in):: n
 double precision, intent(out):: exp_X(n,n)
 BEGIN_DOC
 ! exponential of the matrix X: X has to be ANTI HERMITIAN !! 
 ! 
 ! taken from Hellgaker, jorgensen, Olsen book
 !
 ! section evaluation of matrix exponential (Eqs. 3.1.29 to 3.1.31)
 END_DOC
 integer(size_t) :: i
 double precision, allocatable :: r2_mat(:,:),eigvalues(:),eigvectors(:,:)
 double precision, allocatable :: matrix_tmp1(:,:),eigvalues_mat(:,:),matrix_tmp2(:,:)
 include 'constants.include.F'
 allocate(r2_mat(n,n),eigvalues(n),eigvectors(n,n))
 allocate(eigvalues_mat(n,n),matrix_tmp1(n,n),matrix_tmp2(n,n))

 ! r2_mat = X^2 in the 3.1.30 
 call get_A_squared(X,n,r2_mat)
 call lapack_diagd(eigvalues,eigvectors,r2_mat,n,n) 
 eigvalues=-eigvalues
 do i = 1,n
  ! t = dsqrt(t^2) where t^2 are eigenvalues of X^2
  eigvalues(i) = dsqrt(eigvalues(i)) 
 enddo

 if(.false.)then
 !!! For debugging and following the book intermediate
   ! rebuilding the matrix : X^2 = -W t^2 W^T as in 3.1.30 
   ! matrix_tmp1 = W t^2 
   print*,'eigvalues = '
   do i = 1, n
    print*,i,eigvalues(i)
    write(*,'(100(F16.10,X))')eigvectors(:,i)
   enddo
   eigvalues_mat=0.d0
   do i = 1,n
    eigvalues_mat(i,i) = eigvalues(i)*eigvalues(i)
   enddo
   call dgemm('N','N',int(n,4),int(n,4),int(n,4),1.d0, &
   eigvectors,size(eigvectors,1),eigvalues_mat,size(eigvalues_mat,1), &
   0.d0,matrix_tmp1,size(matrix_tmp1,1))
   call dgemm('N','T',int(n,4),int(n,4),int(n,4),-1.d0, &
   matrix_tmp1,size(matrix_tmp1,1),eigvectors,size(eigvectors,1), &
   0.d0,matrix_tmp2,size(matrix_tmp2,1))
   print*,'r2_mat = '
   do i = 1, n
    write(*,'(100(F16.10,X))')r2_mat(:,i)
   enddo
   print*,'r2_mat new = '
   do i = 1, n
    write(*,'(100(F16.10,X))')matrix_tmp2(:,i)
   enddo
 endif

 ! building the exponential 
 ! exp(X) = W cos(t) W^T + W t^-1 sin(t) W^T X as in Eq. 3.1.31
 ! matrix_tmp1 = W cos(t) 
 do i = 1,n
  eigvalues_mat(i,i) = dcos(eigvalues(i))
 enddo
 ! matrix_tmp2 = W cos(t)
 call dgemm('N','N',int(n,4),int(n,4),int(n,4),1.d0, &
 eigvectors,size(eigvectors,1),eigvalues_mat,size(eigvalues_mat,1), &
 0.d0,matrix_tmp1,size(matrix_tmp1,1))
 ! matrix_tmp2 = W cos(t) W^T
 call dgemm('N','T',int(n,4),int(n,4),int(n,4),-1.d0, &
 matrix_tmp1,size(matrix_tmp1,1),eigvectors,size(eigvectors,1), &
 0.d0,matrix_tmp2,size(matrix_tmp2,1))
 exp_X = matrix_tmp2
 ! matrix_tmp2 = W t^-1 sin(t) W^T X
 do i = 1,n
  if(dabs(eigvalues(i)).gt.1.d-4)then
   eigvalues_mat(i,i) = dsin(eigvalues(i))/eigvalues(i)
  else ! Taylor development of sin(x)/x near x=0 = 1 - x^2/6
   eigvalues_mat(i,i) = 1.d0 - eigvalues(i)*eigvalues(i)*c_1_3*0.5d0 &
                             + eigvalues(i)*eigvalues(i)*eigvalues(i)*eigvalues(i)*c_1_3*0.025d0
  endif
 enddo
 ! matrix_tmp1 = W t^-1 sin(t) 
 call dgemm('N','N',int(n,4),int(n,4),int(n,4),1.d0, &
 eigvectors,size(eigvectors,1),eigvalues_mat,size(eigvalues_mat,1), &
 0.d0,matrix_tmp1,size(matrix_tmp1,1))
 ! matrix_tmp2 = W t^-1 sin(t) W^T 
 call dgemm('N','T',int(n,4),int(n,4),int(n,4),-1.d0, &
 matrix_tmp1,size(matrix_tmp1,1),eigvectors,size(eigvectors,1), &
 0.d0,matrix_tmp2,size(matrix_tmp2,1))
 ! exp_X += matrix_tmp2 X 
 call dgemm('N','N',int(n,4),int(n,4),int(n,4),1.d0, &
 matrix_tmp2,size(matrix_tmp2,1),X,size(X,1), &
 1.d0,exp_X,size(exp_X,1))
 
end


subroutine exp_matrix_taylor(X,n,exp_X,converged)
 use sizet
 implicit none
 BEGIN_DOC
 ! exponential of a general real matrix X using the Taylor expansion of exp(X) 
 ! 
 ! returns the logical converged which checks the convergence 
 END_DOC
 double precision, intent(in) :: X(n,n)
 integer(size_t), intent(in):: n
 double precision, intent(out):: exp_X(n,n)
 logical :: converged
 double precision :: f
 integer(size_t) :: i
 integer :: iter
 double precision, allocatable :: Tpotmat(:,:),Tpotmat2(:,:)
 allocate(Tpotmat(n,n),Tpotmat2(n,n))
 BEGIN_DOC
 ! exponential of X using Taylor expansion 
 END_DOC
 Tpotmat(:,:)=0.D0
 exp_X(:,:)  =0.D0
 do i=1,n
   Tpotmat(i,i)=1.D0
   exp_X(i,i)  =1.d0
 end do
 iter=0
 converged=.false.
 do while (.not.converged)
   iter+=1
   f = 1.d0 / dble(iter)
   Tpotmat2(:,:) = Tpotmat(:,:) * f
   call dgemm('N','N', int(n,4),int(n,4),int(n,4),1.d0, &
       Tpotmat2, size(Tpotmat2,1),                                  &
       X, size(X,1), 0.d0,                                    &
       Tpotmat, size(Tpotmat,1))
   exp_X(:,:) = exp_X(:,:) + Tpotmat(:,:)
   
   converged = ( sum(abs(Tpotmat(:,:))) < 1.d-6).or.(iter>30)
 end do
 if(.not.converged)then
  print*,'Warning !! exp_matrix_taylor did not converge !'
 endif
  
end

subroutine get_A_squared(A,n,A2)
 use sizet
 implicit none
 BEGIN_DOC
! A2 = A A where A is n x n matrix. Use the dgemm routine 
 END_DOC
 double precision, intent(in) :: A(n,n)
 integer(size_t), intent(in) :: n
 double precision, intent(out):: A2(n,n) 
 call dgemm('N','N',int(n,4),int(n,4),int(n,4),1.d0, &
     A,size(A,1),A,size(A,1),0.d0,A2,size(A2,1))
end

subroutine get_AB_prod(A,n,m,B,l,AB)
 use sizet
 implicit none
 BEGIN_DOC
! AB = A B where A is n x m, B is m x l. Use the dgemm routine 
 END_DOC
 double precision, intent(in) :: A(n,m),B(m,l)
 integer(size_t), intent(in) :: n,m,l
 double precision, intent(out):: AB(n,l) 
 if(size(A,2).ne.m.or.size(B,1).ne.m)then
  print*,'error in get_AB_prod ! '
  print*,'matrices do not have the good dimension '
  print*,'size(A,2) = ',size(A,2)
  print*,'size(B,1) = ',size(B,1)
  print*,'m         = ',m
  stop
 endif
 call dgemm('N','N',int(n,4),int(l,4),int(m,4),1.d0, &
     A,size(A,1),B,size(B,1),0.d0,AB,size(AB,1))
end
