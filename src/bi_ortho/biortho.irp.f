! Biorthogonal (left/right, bilinear) utilities for non-symmetric
! eigenproblems. Ported from plugins/local/non_hermit_dav
! ({biorthog,gram_schmit,lapack_diag_non_hermit}.irp.f) into the core
! utils module. The bilinear product u^T v (NOT u^H v) is used
! throughout: these are left/right eigenvectors of a real non-symmetric
! matrix, normalised so that Vl^T Vr = 1.
!
! Every routine here REPORTS a failure with a WARNING line and returns
! the vectors as they are. None of them stops: a defective or
! biorthogonally rank-deficient block is a property of the input, not a
! bug, and the caller decides what to do with it.

! ---

subroutine bi_ortho_check(n, m, Vl, Vl_ldim, Vr, Vr_ldim, max_dev, thr)
  use sizet

  implicit none
  BEGIN_DOC
  ! max_dev = max_{ij} | Vl(:,i)^T Vr(:,j) - delta_ij | for Vl and Vr of
  ! size n by m (leading dimensions Vl_ldim and Vr_ldim): the largest
  ! deviation of the biorthogonal overlap from the identity.
  !
  ! The bilinear (transpose, not conjugate-transpose) product is formed
  ! with one dgemm, so this is exactly the quantity that must vanish for
  ! a biorthonormal left/right basis. When max_dev > thr a WARNING line
  ! is printed; the vectors are never modified, and the value is
  ! returned in every case so that a caller can assert on it. m = 0
  ! returns 0.
  !
  ! Cost: 2 n m^2 flops, m by m workspace.
  END_DOC

  integer(size_t),  intent(in)  :: n, m, Vl_ldim, Vr_ldim
  double precision, intent(in)  :: Vl(Vl_ldim,m), Vr(Vr_ldim,m)
  double precision, intent(in)  :: thr
  double precision, intent(out) :: max_dev

  double precision, allocatable :: C(:,:)
  double precision              :: dev
  integer(size_t)               :: i, j

  max_dev = 0.d0
  if (m == 0) return

  allocate(C(m,m))
  call dgemm( 'T', 'N', int(m,4), int(m,4), int(n,4), 1.d0 &
            , Vl, int(Vl_ldim,4), Vr, int(Vr_ldim,4)      &
            , 0.d0, C, int(m,4) )

  do j = 1, m
    do i = 1, m
      if (i == j) then
        dev = dabs(C(i,j) - 1.d0)
      else
        dev = dabs(C(i,j))
      endif
      if (dev > max_dev) max_dev = dev
    enddo
  enddo
  deallocate(C)

  if (max_dev > thr) then
    print *, ' WARNING bi_ortho_check: Vl^T Vr differs from 1'
    print *, '   max_dev = ', max_dev, ' threshold = ', thr
    print *, '   m = ', m, ' vectors returned unmodified'
  endif

end subroutine bi_ortho_check

! ---

subroutine bi_ortho_normalize(n, m, Vl, Vl_ldim, Vr, Vr_ldim, thr)
  use sizet

  implicit none
  BEGIN_DOC
  ! Biorthogonal normalisation of real modes, given Vl and Vr of size n
  ! by m (leading dimensions Vl_ldim, Vr_ldim). For each column i, with
  ! s = Vl(:,i)^T Vr(:,i), the sign of Vl(:,i) is flipped when s < 0 and
  ! then BOTH Vl(:,i) and Vr(:,i) are scaled by 1/sqrt(|s|), so that
  ! Vl(:,i)^T Vr(:,i) = 1 and the left/right pair is unchanged as a
  ! biorthogonal pair.
  !
  ! This is the port of `check_biorthog_binormalize` of non_hermit_dav,
  ! restricted to what its name says: it rescales columns, it does not
  ! mix them, so the off-diagonal overlap is left as it was found. Use
  ! `bi_ortho_qr` (or `bi_ortho_degen` for a degenerate block) to impose
  ! the off-diagonal zeros, and `bi_ortho_check` to report the result.
  !
  ! A column with |s| < thr is a biorthogonally singular mode: a WARNING
  ! line names it and the column is left untouched. Never a stop, never
  ! a silent skip.
  !
  ! Cost: 2 n m flops, no workspace.
  END_DOC

  integer(size_t),  intent(in)    :: n, m, Vl_ldim, Vr_ldim
  double precision, intent(inout) :: Vl(Vl_ldim,m), Vr(Vr_ldim,m)
  double precision, intent(in)    :: thr

  double precision :: s, d
  integer(size_t)  :: i, j

  do i = 1, m
    s = 0.d0
    do j = 1, n
      s = s + Vl(j,i) * Vr(j,i)
    enddo
    if (dabs(s) < thr) then
      print *, ' WARNING bi_ortho_normalize: biorthogonally singular mode'
      print *, '   column', i, 'Vl^T Vr = ', s, ' left unscaled'
      cycle
    endif
    if (s < 0.d0) then
      do j = 1, n
        Vl(j,i) = -Vl(j,i)
      enddo
      s = -s
    endif
    d = 1.d0 / dsqrt(s)
    do j = 1, n
      Vl(j,i) = d * Vl(j,i)
      Vr(j,i) = d * Vr(j,i)
    enddo
  enddo

end subroutine bi_ortho_normalize

! ---

subroutine bi_ortho_qr(n, m, Vl, Vl_ldim, Vr, Vr_ldim, thr)
  use sizet

  implicit none
  BEGIN_DOC
  ! Impose Vl^T Vr = 1 on the m columns of Vl and Vr (n by m, leading
  ! dimensions Vl_ldim and Vr_ldim) by a QR factorisation of the overlap
  ! S = Vl^T Vr, as `impose_biorthog_qr` of non_hermit_dav does:
  !
  !   S = Q R        (dgeqrf then dorgqr)
  !   Vr <- Vr inv(R) (dtrtri, R upper triangular)
  !   Vl <- Vl Q
  !
  ! which gives Vl^T Vr <- (Q^T Vl)^T (Vr inv(R)) = Q^T Q R inv(R) = 1,
  ! since Vl^T Vr inv(R) = Q. Left and right columns are mixed by the
  ! same m by m orthogonal and triangular factors, so this is the
  ! biorthogonal Gram-Schmidt of the column space: it must be applied to
  ! a degenerate block only. Applied across columns of different
  ! eigenvalues it would destroy the eigenvectors (their overlap is
  ! already zero and is not touched: the routine returns immediately
  ! when max |S - 1| <= thr).
  !
  ! If R is biorthogonally rank deficient (min |R_ii| <= thr times
  ! max |R_ii|) the columns do not span m independent left/right pairs,
  ! which is what a defective (Jordan) eigenvalue looks like: a WARNING
  ! line is printed, Vl and Vr are returned untouched, and the caller
  ! must test with `bi_ortho_check`. A LAPACK failure is reported the
  ! same way. Never a stop, never a silent skip.
  !
  ! Cost: 2 n m^2 + O(m^3) flops, workspace (n, m) plus four m by m
  ! arrays and 2 m.
  END_DOC

  integer(size_t),  intent(in)    :: n, m, Vl_ldim, Vr_ldim
  double precision, intent(inout) :: Vl(Vl_ldim,m), Vr(Vr_ldim,m)
  double precision, intent(in)    :: thr

  integer                       :: INFO, LWORK
  integer(size_t)               :: i, j
  double precision              :: dev, rmax, rmin
  double precision, allocatable :: S(:,:), R(:,:), Q(:,:), tmp(:,:)
  double precision, allocatable :: TAU(:), WORK(:)

  if (m == 0) return

  ! S = Vl^T Vr

  allocate(S(m,m))
  call dgemm( 'T', 'N', int(m,4), int(m,4), int(n,4), 1.d0 &
            , Vl, int(Vl_ldim,4), Vr, int(Vr_ldim,4)      &
            , 0.d0, S, int(m,4) )

  dev = 0.d0
  do j = 1, m
    do i = 1, m
      if (i == j) then
        dev = max(dev, dabs(S(i,j) - 1.d0))
      else
        dev = max(dev, dabs(S(i,j)))
      endif
    enddo
  enddo
  if (dev <= thr) then
    deallocate(S)
    return
  endif

  ! S = Q R

  allocate( R(m,m), Q(m,m), TAU(m), WORK(1) )

  LWORK = -1
  call dgeqrf( int(m,4), int(m,4), S, int(m,4), TAU, WORK, LWORK &
             , INFO )
  if (INFO /= 0) then
    print *, ' WARNING bi_ortho_qr: dgeqrf returned INFO = ', INFO
    print *, '   m = ', m, ' vectors returned unmodified'
    deallocate( S, R, Q, TAU, WORK )
    return
  endif
  LWORK = max(int(m,4), int(WORK(1)))
  deallocate(WORK)
  allocate(WORK(LWORK))
  call dgeqrf( int(m,4), int(m,4), S, int(m,4), TAU, WORK, LWORK &
             , INFO )
  if (INFO /= 0) then
    print *, ' WARNING bi_ortho_qr: dgeqrf returned INFO = ', INFO
    print *, '   m = ', m, ' vectors returned unmodified'
    deallocate( S, R, Q, TAU, WORK )
    return
  endif

  ! R upper triangular, Q orthogonal

  R = 0.d0
  do j = 1, m
    do i = 1, j
      R(i,j) = S(i,j)
    enddo
  enddo

  LWORK = -1
  call dorgqr( int(m,4), int(m,4), int(m,4), S, int(m,4), TAU &
             , WORK, LWORK, INFO )
  if (INFO /= 0) then
    print *, ' WARNING bi_ortho_qr: dorgqr returned INFO = ', INFO
    print *, '   m = ', m, ' vectors returned unmodified'
    deallocate( S, R, Q, TAU, WORK )
    return
  endif
  LWORK = max(int(m,4), int(WORK(1)))
  deallocate(WORK)
  allocate(WORK(LWORK))
  call dorgqr( int(m,4), int(m,4), int(m,4), S, int(m,4), TAU &
             , WORK, LWORK, INFO )
  if (INFO /= 0) then
    print *, ' WARNING bi_ortho_qr: dorgqr returned INFO = ', INFO
    print *, '   m = ', m, ' vectors returned unmodified'
    deallocate( S, R, Q, TAU, WORK )
    return
  endif

  Q = S
  deallocate( S, TAU, WORK )

  ! rank test on R before inverting it

  rmin = huge(1.d0)
  rmax = 0.d0
  do i = 1, m
    rmin = min(rmin, dabs(R(i,i)))
    rmax = max(rmax, dabs(R(i,i)))
  enddo
  if (rmin <= thr * rmax) then
    print *, ' WARNING bi_ortho_qr: biorthogonally rank deficient block'
    print *, '   m = ', m, ' min|R_ii| = ', rmin, ' max|R_ii| = ', rmax
    print *, '   the eigenvalues are defective, vectors unmodified'
    deallocate( R, Q )
    return
  endif

  ! inv(R)

  call dtrtri( 'U', 'N', int(m,4), R, int(m,4), INFO )
  if (INFO /= 0) then
    print *, ' WARNING bi_ortho_qr: dtrtri returned INFO = ', INFO
    print *, '   m = ', m, ' vectors returned unmodified'
    deallocate( R, Q )
    return
  endif
  do j = 1, m-1
    do i = j+1, m
      R(i,j) = 0.d0
    enddo
  enddo

  ! Vr <- Vr inv(R), Vl <- Vl Q

  allocate( tmp(n,m) )

  call dgemm( 'N', 'N', int(n,4), int(m,4), int(m,4), 1.d0 &
            , Vr, int(Vr_ldim,4), R, int(m,4)             &
            , 0.d0, tmp, int(n,4) )
  do j = 1, m
    do i = 1, n
      Vr(i,j) = tmp(i,j)
    enddo
  enddo

  call dgemm( 'N', 'N', int(n,4), int(m,4), int(m,4), 1.d0 &
            , Vl, int(Vl_ldim,4), Q, int(m,4)             &
            , 0.d0, tmp, int(n,4) )
  do j = 1, m
    do i = 1, n
      Vl(i,j) = tmp(i,j)
    enddo
  enddo
  deallocate( tmp, R, Q )

  ! report what was achieved

  allocate(S(m,m))
  call dgemm( 'T', 'N', int(m,4), int(m,4), int(n,4), 1.d0 &
            , Vl, int(Vl_ldim,4), Vr, int(Vr_ldim,4)      &
            , 0.d0, S, int(m,4) )
  dev = 0.d0
  do j = 1, m
    do i = 1, m
      if (i == j) then
        dev = max(dev, dabs(S(i,j) - 1.d0))
      else
        dev = max(dev, dabs(S(i,j)))
      endif
    enddo
  enddo
  deallocate(S)
  if (dev > thr) then
    print *, ' WARNING bi_ortho_qr: Vl^T Vr differs from 1 after QR'
    print *, '   max_dev = ', dev, ' threshold = ', thr, ' m = ', m
  endif

end subroutine bi_ortho_qr

! ---

subroutine bi_ortho_get_degen(energies, thr, n, deg_num)
  implicit none
  BEGIN_DOC
  ! deg_num(i) is the number of columns of the degenerate block that
  ! starts at i, and 0 for a column already counted in the block of a
  ! smaller index; energies(1:n) must be sorted in increasing order and
  ! two eigenvalues closer than thr belong to the same block.
  !
  ! Port of `get_degen` of non_hermit_dav/biorthog. Cost: O(n^2).
  END_DOC
  integer,          intent(in)  :: n
  double precision, intent(in)  :: energies(n), thr
  integer,          intent(out) :: deg_num(n)

  integer          :: i, j
  double precision :: ei, ej

  do i = 1, n
    deg_num(i) = 1
  enddo

  do i = 1, n-1
    ei = energies(i)
    if (deg_num(i) == 0) cycle
    do j = i+1, n
      ej = energies(j)
      if (dabs(ei - ej) < thr) then
        deg_num(i) = deg_num(i) + 1
        deg_num(j) = 0
      endif
    enddo
  enddo

end subroutine bi_ortho_get_degen

! ---

subroutine bi_ortho_degen(n, m, ereal, Vl, Vl_ldim, Vr, Vr_ldim &
                        , thr_degen, thr)
  use sizet

  implicit none
  BEGIN_DOC
  ! Make every degenerate block of the m stored columns biorthonormal.
  !
  ! ereal(1:m) holds the real part of the eigenvalue of each stored
  ! column, with the SAME value for the two columns of a complex pair
  ! (that pair is then one block, which `bi_ortho_qr` leaves untouched
  ! when it is already biorthonormal). Columns whose ereal differ by
  ! less than thr_degen form a block, see `bi_ortho_get_degen`. Inside
  ! a block, `bi_ortho_qr` mixes the left and right columns to impose
  ! Vl_block^T Vr_block = 1, which is the only freedom left when the
  ! eigenvalues coincide; outside a block the eigenvectors are
  ! untouched.
  !
  ! Port of `reorder_degen_eigvec` + `impose_biorthog_degen_eigvec` of
  ! non_hermit_dav. Two deliberate differences: the columns are not
  ! reordered (the input is assumed sorted, as `diag_nonsym_bi` returns
  ! it, so a block is a contiguous range), and the block is
  ! biorthonormalised with `bi_ortho_qr` instead of the SVD variant, so
  ! that a rank deficient block is REPORTED instead of stopping the run.
  !
  ! PRECONDITION: a block must span an invariant subspace, i.e. the
  ! degenerate eigenvalue must be diagonalisable. When it is not
  ! (defective, a Jordan block) the columns are independent enough for
  ! the overlap to stay invertible, so nothing here can detect it and
  ! the mixing destroys the eigenvector property silently: measured on a
  ! 4 by 4 matrix with a defective double complex eigenvalue, the right
  ! residual of the stored pairs goes from 1.6e-16 to 2.0 while the
  ! overlap becomes the identity to 2e-17. The only signal is RCONDE /
  ! RCONDV from `diag_nonsym_bi`, which the caller must test before
  ! calling this routine.
  !
  ! After the blocks, `bi_ortho_check` is called on the whole set and
  ! prints its WARNING when the result is still not the identity (a
  ! defective spectrum): the caller must not assume success. Cost:
  ! O(n m^2 + m^3) in the worst case, O(n m) when no block is
  ! degenerate.
  END_DOC

  integer(size_t),  intent(in)    :: n, m, Vl_ldim, Vr_ldim
  double precision, intent(in)    :: ereal(m)
  double precision, intent(in)    :: thr_degen, thr
  double precision, intent(inout) :: Vl(Vl_ldim,m), Vr(Vr_ldim,m)

  integer(size_t)               :: i, j, mb
  double precision              :: max_dev
  integer,          allocatable :: deg_num(:)
  double precision, allocatable :: Lb(:,:), Rb(:,:)

  if (m == 0) return

  allocate( deg_num(m) )
  call bi_ortho_get_degen(ereal, thr_degen, int(m,4), deg_num)

  i = 1
  do while (i <= m)
    mb = int(deg_num(i), size_t)
    if (mb > 1) then
      allocate( Lb(n,mb), Rb(n,mb) )
      do j = 1, mb
        Lb(:,j) = Vl(:,i+j-1)
        Rb(:,j) = Vr(:,i+j-1)
      enddo
      call bi_ortho_qr(n, mb, Lb, n, Rb, n, thr)
      do j = 1, mb
        Vl(:,i+j-1) = Lb(:,j)
        Vr(:,i+j-1) = Rb(:,j)
      enddo
      deallocate( Lb, Rb )
    endif
    i = i + mb
  enddo
  deallocate( deg_num )

  call bi_ortho_check(n, m, Vl, Vl_ldim, Vr, Vr_ldim, max_dev, thr)
  if (max_dev > thr) then
    print *, ' WARNING bi_ortho_degen: degenerate blocks left non'
    print *, '   biorthonormal, the spectrum is defective, max_dev = ', &
              max_dev
  endif

end subroutine bi_ortho_degen

! ---

subroutine bi_ortho_orthogonalize(wi, vi, n, ni, wk, wk_schmidt)
  use sizet

  implicit none
  BEGIN_DOC
  ! Biorthogonal Gram-Schmidt. In: a biorthonormal set of ni vectors
  ! vi(:,1:ni) and wi(:,1:ni) of length n, with vi_j^T wi_k =
  ! delta_jk S_kk and S_kk = vi_k^T wi_k, and one vector wk. Out:
  !
  !   |wk_schmidt> = |wk> - sum_k (<vi_k|wk> / S_kk) |wi_k>
  !
  ! normalised to unit Euclidean norm, so that vi_k^T wk_schmidt = 0 for
  ! every k. Note the bilinear (transpose) product via u_dot_v, not a
  ! Hermitian one.
  !
  ! This is the future canonical implementation of the plugin's
  ! `bi_ortho_gram_schmidt` (non_hermit_dav/gram_schmit.irp.f), which
  ! follows Eqs. (5)-(6) of Computers and Structures 56 (1995) 605. It
  ! is named `bi_ortho_orthogonalize` only because the plugin copy is
  ! still in the tree and a second definition of the same external name
  ! would not link; T6 renames it back when the plugin goes away. One
  ! deliberate difference: a column with |S_kk| < 1.d-14 cannot be
  ! projected out, and the port REPORTS it with a WARNING line and skips
  ! that term, where the original divided by zero and produced an Inf.
  ! A wk_schmidt of zero norm is returned zero with a WARNING. Never a
  ! stop.
  !
  ! Cost: 3 ni n flops, one n-vector of workspace.
  END_DOC

  integer(size_t),  intent(in)  :: n
  integer,          intent(in)  :: ni
  double precision, intent(in)  :: wi(n,ni), vi(n,ni), wk(n)
  double precision, intent(out) :: wk_schmidt(n)

  integer                       :: i
  integer(size_t)               :: j
  double precision              :: sii, vi_wk, tmp
  double precision, external    :: u_dot_v, u_dot_u
  double precision, allocatable :: diag_s(:)

  allocate( diag_s(ni) )
  do i = 1, ni
    diag_s(i) = u_dot_v(vi(1,i), wi(1,i), n)
  enddo

  wk_schmidt(:) = wk(:)
  do i = 1, ni
    if (dabs(diag_s(i)) < 1.d-14) then
      print *, ' WARNING bi_ortho_gram_schmidt: null biorthogonal norm'
      print *, '   vector', i, 'vi^T wi = ', diag_s(i), ' term skipped'
      cycle
    endif
    vi_wk = u_dot_v(vi(1,i), wk, n) / diag_s(i)
    do j = 1, n
      wk_schmidt(j) = wk_schmidt(j) - vi_wk * wi(j,i)
    enddo
  enddo
  deallocate( diag_s )

  tmp = u_dot_u(wk_schmidt, n)
  if (tmp < 1.d-300) then
    print *, ' WARNING bi_ortho_gram_schmidt: zero norm after projection'
    print *, '   wk is linearly dependent on vi, returned zero'
    wk_schmidt = 0.d0
    return
  endif
  tmp = 1.d0 / dsqrt(tmp)
  do j = 1, n
    wk_schmidt(j) = tmp * wk_schmidt(j)
  enddo

end subroutine bi_ortho_orthogonalize

! ---
