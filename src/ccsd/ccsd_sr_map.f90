!! Table II of Szalay and Gauss for a high-spin doublet.
!!
!! The independent amplitudes are dimensionless.  Array indices follow
!! srtab.py: (i,a), (i,a,b), (i,j,a), and (i,j,a,b), with Fortran's first
!! index fastest.  Antisymmetric pairs are strict (i<j or a<b); symmetric
!! pairs are inclusive (i<=j or a<=b).  The spin-orbital type has fourteen
!! arrays because Table II(b) has twelve rows and rows 7 and 9 fill two
!! ordered slots each.
module ccsd_sr_map
  use ieee_arithmetic, only: ieee_is_finite
  implicit none

  private :: independent_shape_ok, spin_orbital_shape_ok, sr_build_impl
  private :: independent_finite_ok

  !! Independent spin-adapted amplitudes, with the full cube allocated for
  !! each block.  Entries outside the independent masks are ignored by build.
  type :: sr_independent_blocks
    double precision, allocatable :: s(:)
    double precision, allocatable :: u(:)
    double precision, allocatable :: d1(:,:)
    double precision, allocatable :: d2(:,:)
    double precision, allocatable :: e1(:,:,:)
    double precision, allocatable :: e2(:,:,:)
    double precision, allocatable :: f1(:,:,:)
    double precision, allocatable :: f2(:,:,:)
    double precision, allocatable :: g1(:,:,:,:)
    double precision, allocatable :: g2(:,:,:,:)
  end type sr_independent_blocks

  !! Paper-convention spin-orbital blocks.  tB3(i,a,b) and tC3(i,j,a)
  !! are the transposed slots used by Blocks.extract, not extra independent
  !! amplitudes.
  type :: sr_spin_orbital_blocks
    double precision, allocatable :: t1_t(:)
    double precision, allocatable :: t1_tb(:)
    double precision, allocatable :: tA3(:,:)
    double precision, allocatable :: tA1(:,:)
    double precision, allocatable :: tA2(:,:)
    double precision, allocatable :: tB1(:,:,:)
    double precision, allocatable :: tB2(:,:,:)
    double precision, allocatable :: tB3(:,:,:)
    double precision, allocatable :: tC1(:,:,:)
    double precision, allocatable :: tC2(:,:,:)
    double precision, allocatable :: tC3(:,:,:)
    double precision, allocatable :: tD1(:,:,:,:)
    double precision, allocatable :: tD2(:,:,:,:)
    double precision, allocatable :: tD3(:,:,:,:)
  end type sr_spin_orbital_blocks

  !! Dense spin-orbital positions of the paper's spatial-orbital blocks.
  !! All positions are one-based and follow the QP3 dense ordering: alpha
  !! occupied, beta occupied, alpha virtual, beta virtual.
  type :: sr_index_map
    integer :: n, m, nO, nV
    integer :: ot, vt
    integer, allocatable :: oA(:), oB(:), vA(:), vB(:)
  end type sr_index_map

  public :: sr_independent_blocks, sr_spin_orbital_blocks
  public :: sr_index_map, sr_index_map_build, sr_index_map_destroy
  public :: sr_independent_allocate, sr_spin_orbital_allocate
  public :: sr_build, sr_build_linear, sr_project
  public :: sr_dense_fill, sr_dense_extract
  public :: sr_independent_size, sr_pack, sr_unpack
  public :: sr_independent_denominators

  !! Short aliases matching the Table II(a)/(b) operation names.
  interface build
    module procedure sr_build
  end interface build
  interface project
    module procedure sr_project
  end interface project
  public :: build, project

contains

  !! Allocate and zero the ten independent blocks.
  !! ierr is zero on success, one for invalid dimensions or allocation.
  subroutine sr_independent_allocate(n, m, tp, ierr)
    integer, intent(in) :: n, m
    type(sr_independent_blocks), intent(out) :: tp
    integer, intent(out) :: ierr

    ierr = 0
    if (n < 0 .or. m < 0) then
      ierr = 1
      return
    end if
    allocate(tp%s(m), tp%u(n), tp%d1(n,m), tp%d2(n,m), &
             tp%e1(n,m,m), tp%e2(n,m,m), tp%f1(n,n,m), &
             tp%f2(n,n,m), tp%g1(n,n,m,m), tp%g2(n,n,m,m), stat=ierr)
    if (ierr /= 0) return

    tp%s = 0.d0
    tp%u = 0.d0
    tp%d1 = 0.d0
    tp%d2 = 0.d0
    tp%e1 = 0.d0
    tp%e2 = 0.d0
    tp%f1 = 0.d0
    tp%f2 = 0.d0
    tp%g1 = 0.d0
    tp%g2 = 0.d0
  end subroutine sr_independent_allocate

  !! Allocate and zero the fourteen spin-orbital blocks.
  !! ierr is zero on success, one for invalid dimensions or allocation.
  subroutine sr_spin_orbital_allocate(n, m, t, ierr)
    integer, intent(in) :: n, m
    type(sr_spin_orbital_blocks), intent(out) :: t
    integer, intent(out) :: ierr

    ierr = 0
    if (n < 0 .or. m < 0) then
      ierr = 1
      return
    end if
    allocate(t%t1_t(m), t%t1_tb(n), t%tA3(n,m), t%tA1(n,m), &
             t%tA2(n,m), t%tB1(n,m,m), t%tB2(n,m,m), &
             t%tB3(n,m,m), t%tC1(n,n,m), t%tC2(n,n,m), &
             t%tC3(n,n,m), t%tD1(n,n,m,m), t%tD2(n,n,m,m), &
             t%tD3(n,n,m,m), stat=ierr)
    if (ierr /= 0) return

    t%t1_t = 0.d0
    t%t1_tb = 0.d0
    t%tA3 = 0.d0
    t%tA1 = 0.d0
    t%tA2 = 0.d0
    t%tB1 = 0.d0
    t%tB2 = 0.d0
    t%tB3 = 0.d0
    t%tC1 = 0.d0
    t%tC2 = 0.d0
    t%tC3 = 0.d0
    t%tD1 = 0.d0
    t%tD2 = 0.d0
    t%tD3 = 0.d0
  end subroutine sr_spin_orbital_allocate

  !! Table II(b): independent t~ to spin-orbital amplitudes.
  !! The input must have been allocated with sr_independent_allocate.  The
  !! output is allocated here.  ierr is zero on success, one for allocation
  !! failure, and two for an inconsistent input shape.
  subroutine sr_build(tp, t, ierr)
    type(sr_independent_blocks), intent(in) :: tp
    type(sr_spin_orbital_blocks), intent(out) :: t
    integer, intent(out) :: ierr

    call sr_build_impl(tp, t, ierr, .false.)
  end subroutine sr_build

  !! Linear PSA map: the same expansions as sr_build, without Table II
  !! quadratic products.  In addition to the sr_build errors, ierr=3 rejects
  !! NaN or infinite input values.
  subroutine sr_build_linear(tp, t, ierr)
    type(sr_independent_blocks), intent(in) :: tp
    type(sr_spin_orbital_blocks), intent(out) :: t
    integer, intent(out) :: ierr

    call sr_build_impl(tp, t, ierr, .true.)
  end subroutine sr_build_linear

  !! Shared implementation of the full SR and linear PSA maps.
  subroutine sr_build_impl(tp, t, ierr, linear)
    type(sr_independent_blocks), intent(in) :: tp
    type(sr_spin_orbital_blocks), intent(out) :: t
    integer, intent(out) :: ierr
    logical, intent(in) :: linear

    integer :: i, j, a, b, n, m
    double precision :: pi_b, pi_c, pp, q, c1, c2
    double precision, allocatable :: e1f(:,:,:), e2f(:,:,:)
    double precision, allocatable :: f1f(:,:,:), f2f(:,:,:)
    double precision, allocatable :: g1f(:,:,:,:), g2f(:,:,:,:)
    double precision, allocatable :: z(:,:,:,:)
    double precision :: r2, r3, r6

    if (.not. independent_shape_ok(tp)) then
      ierr = 2
      return
    end if
    if (linear) then
      if (.not. independent_finite_ok(tp)) then
        ierr = 3
        return
      end if
    end if
    n = size(tp%u)
    m = size(tp%s)
    call sr_spin_orbital_allocate(n, m, t, ierr)
    if (ierr /= 0) return

    allocate(e1f(n,m,m), e2f(n,m,m), f1f(n,n,m), f2f(n,n,m), &
             g1f(n,n,m,m), g2f(n,n,m,m), z(n,n,m,m), stat=ierr)
    if (ierr /= 0) return

    e1f = 0.d0
    e2f = 0.d0
    f1f = 0.d0
    f2f = 0.d0
    g1f = 0.d0
    g2f = 0.d0
    z = 0.d0
    r2 = sqrt(2.d0)
    r3 = sqrt(3.d0)
    r6 = sqrt(6.d0)

    ! Expand e1 antisymmetrically in (a,b), and e2 symmetrically without
    ! arithmetic duplication on the diagonal.
    do i = 1, n
      do a = 1, m-1
        do b = a+1, m
          e1f(i,a,b) = tp%e1(i,a,b)
          e1f(i,b,a) = -tp%e1(i,a,b)
        end do
      end do
      do a = 1, m
        do b = a, m
          e2f(i,a,b) = tp%e2(i,a,b)
          if (b > a) e2f(i,b,a) = tp%e2(i,a,b)
        end do
      end do
    end do

    ! Expand f1 antisymmetrically in (i,j), and f2 symmetrically.
    do a = 1, m
      do i = 1, n-1
        do j = i+1, n
          f1f(i,j,a) = tp%f1(i,j,a)
          f1f(j,i,a) = -tp%f1(i,j,a)
        end do
      end do
      do i = 1, n
        do j = i, n
          f2f(i,j,a) = tp%f2(i,j,a)
          if (j > i) f2f(j,i,a) = tp%f2(i,j,a)
        end do
      end do
    end do

    ! Expand g1 with both antisymmetric pairs, and g2 with both symmetric
    ! pairs.  Repeated assignments on diagonal pairs assign the same value;
    ! they never add it to itself.
    do i = 1, n-1
      do j = i+1, n
        do a = 1, m-1
          do b = a+1, m
            g1f(i,j,a,b) = tp%g1(i,j,a,b)
            g1f(j,i,a,b) = -tp%g1(i,j,a,b)
            g1f(i,j,b,a) = -tp%g1(i,j,a,b)
            g1f(j,i,b,a) = tp%g1(i,j,a,b)
          end do
        end do
      end do
    end do
    do i = 1, n
      do j = i, n
        do a = 1, m
          do b = a, m
            g2f(i,j,a,b) = tp%g2(i,j,a,b)
            g2f(j,i,a,b) = tp%g2(i,j,a,b)
            g2f(i,j,b,a) = tp%g2(i,j,a,b)
            g2f(j,i,b,a) = tp%g2(i,j,a,b)
          end do
        end do
      end do
    end do

    t%t1_t = tp%s
    t%t1_tb = tp%u

    if (linear) then
      ! Linear PSA rows 3, 4, and 5: space A.
      do i = 1, n
        do a = 1, m
          t%tA3(i,a) = (r2/r3)*tp%d2(i,a)
          t%tA1(i,a) = tp%d1(i,a)/r2 - tp%d2(i,a)/r6
          t%tA2(i,a) = tp%d1(i,a)/r2 + tp%d2(i,a)/r6
        end do
      end do

      ! Linear PSA rows 6 and 7: space B.
      do i = 1, n
        do a = 1, m
          do b = 1, m
            t%tB1(i,a,b) = (2.d0/r6)*e1f(i,a,b)
            t%tB2(i,a,b) = e1f(i,a,b)/r6 + e2f(i,a,b)/r2
            t%tB3(i,a,b) = -e1f(i,a,b)/r6 + e2f(i,a,b)/r2
          end do
        end do
      end do

      ! Linear PSA rows 8 and 9: space C.
      do i = 1, n
        do j = 1, n
          do a = 1, m
            t%tC1(i,j,a) = (2.d0/r6)*f1f(i,j,a)
            t%tC2(i,j,a) = -f1f(i,j,a)/r6 + f2f(i,j,a)/r2
            t%tC3(i,j,a) = f1f(i,j,a)/r6 + f2f(i,j,a)/r2
          end do
        end do
      end do

      ! Linear PSA rows 10--12: space D, with no quadratic terms.
      do i = 1, n
        do j = 1, n
          do a = 1, m
            do b = 1, m
              t%tD1(i,j,a,b) = g1f(i,j,a,b)/r3
              t%tD2(i,j,a,b) = g1f(i,j,a,b)/r3
              t%tD3(i,j,a,b) = (r3/6.d0)*g1f(i,j,a,b) &
                               + 0.5d0*g2f(i,j,a,b)
            end do
          end do
        end do
      end do
      return
    end if

    ! Rows 3, 4, and 5: space A.
    do i = 1, n
      do a = 1, m
        t%tA3(i,a) = (r2/r3)*tp%d2(i,a) &
                     - tp%u(i)*tp%s(a)/3.d0
        t%tA1(i,a) = tp%d1(i,a)/r2 - tp%d2(i,a)/r6 &
                     - tp%u(i)*tp%s(a)/3.d0
        t%tA2(i,a) = tp%d1(i,a)/r2 + tp%d2(i,a)/r6 &
                     + tp%u(i)*tp%s(a)/3.d0
      end do
    end do

    ! Rows 6 and 7: space B, including Pi_B = P(a,b) s*tA3.
    do i = 1, n
      do a = 1, m
        do b = 1, m
          pi_b = tp%s(b)*t%tA3(i,a) - tp%s(a)*t%tA3(i,b)
          t%tB1(i,a,b) = (2.d0/r6)*e1f(i,a,b) - pi_b/3.d0
          t%tB2(i,a,b) = e1f(i,a,b)/r6 + e2f(i,a,b)/r2 &
                         + pi_b/3.d0
          t%tB3(i,a,b) = -e1f(i,a,b)/r6 + e2f(i,a,b)/r2 &
                         - pi_b/3.d0
        end do
      end do
    end do

    ! Rows 8 and 9: space C, including Pi_C = P(i,j) u*tA3.
    do i = 1, n
      do j = 1, n
        do a = 1, m
          pi_c = tp%u(j)*t%tA3(i,a) - tp%u(i)*t%tA3(j,a)
          t%tC1(i,j,a) = (2.d0/r6)*f1f(i,j,a) + pi_c/3.d0
          t%tC2(i,j,a) = -f1f(i,j,a)/r6 + f2f(i,j,a)/r2 &
                         + pi_c/3.d0
          t%tC3(i,j,a) = f1f(i,j,a)/r6 + f2f(i,j,a)/r2 &
                         - pi_c/3.d0
        end do
      end do
    end do

    ! Rows 10 and 11: z = X1-X2 +/- X3, followed by the four-term
    ! antisymmetriser PP.  Reuse z for the two signs of X3.
    ! [gpu-candidate] Space-D PP map, n^2*m^2 elements; gathered
    ! quadratics may pay off at CN size n=6,m=53 after profiling.
    do i = 1, n
      do j = 1, n
        do a = 1, m
          do b = 1, m
            z(i,j,a,b) = tp%s(b)*t%tC2(i,j,a) &
                         - tp%u(j)*t%tB2(i,a,b) &
                         + tp%u(j)*tp%s(b)*t%tA3(i,a)/3.d0
          end do
        end do
      end do
    end do
    do i = 1, n
      do j = 1, n
        do a = 1, m
          do b = 1, m
            pp = z(i,j,a,b) - z(j,i,a,b) - z(i,j,b,a) + z(j,i,b,a)
            t%tD1(i,j,a,b) = g1f(i,j,a,b)/r3 - 0.5d0*pp
          end do
        end do
      end do
    end do
    do i = 1, n
      do j = 1, n
        do a = 1, m
          do b = 1, m
            z(i,j,a,b) = tp%s(b)*t%tC2(i,j,a) &
                         - tp%u(j)*t%tB2(i,a,b) &
                         - tp%u(j)*tp%s(b)*t%tA3(i,a)/3.d0
          end do
        end do
      end do
    end do
    do i = 1, n
      do j = 1, n
        do a = 1, m
          do b = 1, m
            pp = z(i,j,a,b) - z(j,i,a,b) - z(i,j,b,a) + z(j,i,b,a)
            t%tD2(i,j,a,b) = g1f(i,j,a,b)/r3 + 0.5d0*pp
          end do
        end do
      end do
    end do

    ! Row 12: the mixed-spin double block, with all quadratic terms.
    do i = 1, n
      do j = 1, n
        do a = 1, m
          do b = 1, m
            q = 0.5d0*(tp%s(b)*t%tC2(i,j,a) &
                       - tp%s(a)*t%tC2(j,i,b) &
                       + tp%u(j)*t%tB3(i,a,b) &
                       - tp%u(i)*t%tB2(j,a,b))
            c1 = (tp%u(j)*tp%s(b)*t%tA3(i,a) &
                  + tp%u(i)*tp%s(a)*t%tA3(j,b))/6.d0
            c2 = -(2.d0/3.d0)*tp%u(j)*tp%s(a)*t%tA3(i,b) &
                 + tp%u(i)*tp%s(b)*t%tA3(j,a)/3.d0
            t%tD3(i,j,a,b) = (r3/6.d0)*g1f(i,j,a,b) &
                             + 0.5d0*g2f(i,j,a,b) + q + c1 + c2
          end do
        end do
      end do
    end do
  end subroutine sr_build_impl

  !! Table II(a): spin-orbital residuals to independent residuals.
  !! The input must have the shapes produced by sr_build.  The output is
  !! allocated here.  ierr is zero on success, one for allocation failure,
  !! and two for an inconsistent input shape.
  subroutine sr_project(t, tp, ierr)
    type(sr_spin_orbital_blocks), intent(in) :: t
    type(sr_independent_blocks), intent(out) :: tp
    integer, intent(out) :: ierr

    integer :: i, j, a, b, n, m
    double precision :: d3a, d3s
    double precision :: r2, r3, r6

    if (.not. spin_orbital_shape_ok(t)) then
      ierr = 2
      return
    end if
    n = size(t%t1_tb)
    m = size(t%t1_t)
    call sr_independent_allocate(n, m, tp, ierr)
    if (ierr /= 0) return

    r2 = sqrt(2.d0)
    r3 = sqrt(3.d0)
    r6 = sqrt(6.d0)
    tp%s = t%t1_t
    tp%u = t%t1_tb

    do i = 1, n
      do a = 1, m
        tp%d1(i,a) = (t%tA1(i,a) + t%tA2(i,a))/r2
        tp%d2(i,a) = (-t%tA1(i,a) + t%tA2(i,a) &
                      + 2.d0*t%tA3(i,a))/r6
      end do
    end do

    do i = 1, n
      do a = 1, m
        do b = 1, m
          tp%e1(i,a,b) = (2.d0/r6)*t%tB1(i,a,b) &
                         + (t%tB2(i,a,b) - t%tB3(i,a,b))/r6
          tp%e2(i,a,b) = (t%tB2(i,a,b) + t%tB3(i,a,b))/r2
        end do
      end do
    end do

    do i = 1, n
      do j = 1, n
        do a = 1, m
          tp%f1(i,j,a) = (2.d0/r6)*t%tC1(i,j,a) &
                         - (t%tC2(i,j,a) - t%tC3(i,j,a))/r6
          tp%f2(i,j,a) = (t%tC2(i,j,a) + t%tC3(i,j,a))/r2
        end do
      end do
    end do

    ! [gpu-candidate] Space-D projection, n^2*m^2 elements; four
    ! gathered tD3 values per element may pay off at CN size.
    do i = 1, n
      do j = 1, n
        do a = 1, m
          do b = 1, m
            d3a = t%tD3(i,j,a,b) - t%tD3(i,j,b,a) &
                  - t%tD3(j,i,a,b) + t%tD3(j,i,b,a)
            d3s = t%tD3(i,j,a,b) + t%tD3(i,j,b,a) &
                  + t%tD3(j,i,a,b) + t%tD3(j,i,b,a)
            tp%g1(i,j,a,b) = (t%tD1(i,j,a,b) + t%tD2(i,j,a,b))/r3 &
                             + d3a/(2.d0*r3)
            tp%g2(i,j,a,b) = 0.5d0*d3s
          end do
        end do
      end do
    end do
  end subroutine sr_project

  !! Return false if any independent input is NaN or infinite.
  logical function independent_finite_ok(tp)
    type(sr_independent_blocks), intent(in) :: tp

    independent_finite_ok = all(ieee_is_finite(tp%s)) .and. &
         all(ieee_is_finite(tp%u)) .and. all(ieee_is_finite(tp%d1)) .and. &
         all(ieee_is_finite(tp%d2)) .and. all(ieee_is_finite(tp%e1)) .and. &
         all(ieee_is_finite(tp%e2)) .and. all(ieee_is_finite(tp%f1)) .and. &
         all(ieee_is_finite(tp%f2)) .and. all(ieee_is_finite(tp%g1)) .and. &
         all(ieee_is_finite(tp%g2))
  end function independent_finite_ok

  !! Check allocation and all shapes before any size or array access.
  logical function independent_shape_ok(tp)
    type(sr_independent_blocks), intent(in) :: tp
    integer :: n, m

    independent_shape_ok = .false.
    if (.not. allocated(tp%s)) return
    if (.not. allocated(tp%u)) return
    if (.not. allocated(tp%d1)) return
    if (.not. allocated(tp%d2)) return
    if (.not. allocated(tp%e1)) return
    if (.not. allocated(tp%e2)) return
    if (.not. allocated(tp%f1)) return
    if (.not. allocated(tp%f2)) return
    if (.not. allocated(tp%g1)) return
    if (.not. allocated(tp%g2)) return
    n = size(tp%u)
    m = size(tp%s)
    if (size(tp%d1,1) /= n .or. size(tp%d1,2) /= m) return
    if (size(tp%d2,1) /= n .or. size(tp%d2,2) /= m) return
    if (size(tp%e1,1) /= n .or. size(tp%e1,2) /= m) return
    if (size(tp%e1,3) /= m .or. size(tp%e2,1) /= n) return
    if (size(tp%e2,2) /= m .or. size(tp%e2,3) /= m) return
    if (size(tp%f1,1) /= n .or. size(tp%f1,2) /= n) return
    if (size(tp%f1,3) /= m .or. size(tp%f2,1) /= n) return
    if (size(tp%f2,2) /= n .or. size(tp%f2,3) /= m) return
    if (size(tp%g1,1) /= n .or. size(tp%g1,2) /= n) return
    if (size(tp%g1,3) /= m .or. size(tp%g1,4) /= m) return
    if (size(tp%g2,1) /= n .or. size(tp%g2,2) /= n) return
    if (size(tp%g2,3) /= m .or. size(tp%g2,4) /= m) return
    independent_shape_ok = .true.
  end function independent_shape_ok

  !! Check allocation and all shapes before any size or array access.
  logical function spin_orbital_shape_ok(t)
    type(sr_spin_orbital_blocks), intent(in) :: t
    integer :: n, m

    spin_orbital_shape_ok = .false.
    if (.not. allocated(t%t1_t)) return
    if (.not. allocated(t%t1_tb)) return
    if (.not. allocated(t%tA3)) return
    if (.not. allocated(t%tA1)) return
    if (.not. allocated(t%tA2)) return
    if (.not. allocated(t%tB1)) return
    if (.not. allocated(t%tB2)) return
    if (.not. allocated(t%tB3)) return
    if (.not. allocated(t%tC1)) return
    if (.not. allocated(t%tC2)) return
    if (.not. allocated(t%tC3)) return
    if (.not. allocated(t%tD1)) return
    if (.not. allocated(t%tD2)) return
    if (.not. allocated(t%tD3)) return
    n = size(t%t1_tb)
    m = size(t%t1_t)
    if (size(t%tA3,1) /= n .or. size(t%tA3,2) /= m) return
    if (size(t%tA1,1) /= n .or. size(t%tA1,2) /= m) return
    if (size(t%tA2,1) /= n .or. size(t%tA2,2) /= m) return
    if (size(t%tB1,1) /= n .or. size(t%tB1,2) /= m) return
    if (size(t%tB1,3) /= m .or. size(t%tB2,1) /= n) return
    if (size(t%tB2,2) /= m .or. size(t%tB2,3) /= m) return
    if (size(t%tB3,1) /= n .or. size(t%tB3,2) /= m) return
    if (size(t%tB3,3) /= m .or. size(t%tC1,1) /= n) return
    if (size(t%tC1,2) /= n .or. size(t%tC1,3) /= m) return
    if (size(t%tC2,1) /= n .or. size(t%tC2,2) /= n) return
    if (size(t%tC2,3) /= m .or. size(t%tC3,1) /= n) return
    if (size(t%tC3,2) /= n .or. size(t%tC3,3) /= m) return
    if (size(t%tD1,1) /= n .or. size(t%tD1,2) /= n) return
    if (size(t%tD1,3) /= m .or. size(t%tD1,4) /= m) return
    if (size(t%tD2,1) /= n .or. size(t%tD2,2) /= n) return
    if (size(t%tD2,3) /= m .or. size(t%tD2,4) /= m) return
    if (size(t%tD3,1) /= n .or. size(t%tD3,2) /= n) return
    if (size(t%tD3,3) /= m .or. size(t%tD3,4) /= m) return
    spin_orbital_shape_ok = .true.
  end function spin_orbital_shape_ok

  !! Build the dense-index map for a high-spin doublet.
  !! occ_spin and vir_spin use the QP3 (orbital, spin) layout.  The closed,
  !! SOMO, and virtual lists contain spatial MO indices.  ierr is zero on
  !! success, one for invalid dimensions, and two for an inconsistent map.
  subroutine sr_index_map_build(n, m, nOa, nOb, nVa, nVb, &
       occ_spin, vir_spin, closed, somo, virt, map, ierr)
    integer, intent(in) :: n, m, nOa, nOb, nVa, nVb
    integer, intent(in) :: occ_spin(:,:), vir_spin(:,:)
    integer, intent(in) :: closed(:), somo, virt(:)
    type(sr_index_map), intent(out) :: map
    integer, intent(out) :: ierr

    integer :: i

    ierr = 0
    if (n < 0 .or. m < 0) then
      ierr = 1
      return
    end if
    if (size(closed) /= n .or. size(virt) /= m) then
      ierr = 2
      return
    end if
    if (nOa /= n+1 .or. nOb /= n .or. nVa /= m .or. nVb /= m+1) then
      ierr = 2
      return
    end if
    if (size(occ_spin,2) /= 2 .or. size(vir_spin,2) /= 2) then
      ierr = 2
      return
    end if
    if (size(occ_spin,1) < nOa .or. size(occ_spin,1) < nOb) then
      ierr = 2
      return
    end if
    if (size(vir_spin,1) < nVa .or. size(vir_spin,1) < nVb) then
      ierr = 2
      return
    end if

    map%n = n
    map%m = m
    map%nO = nOa + nOb
    map%nV = nVa + nVb
    allocate(map%oA(n), map%oB(n), map%vA(m), map%vB(m), stat=ierr)
    if (ierr /= 0) return

    map%ot = find_spin_mo(occ_spin(1:nOa,1), somo)
    map%vt = nVa + find_spin_mo(vir_spin(1:nVb,2), somo)
    if (map%ot == 0 .or. map%vt <= nVa) then
      ierr = 2
      return
    end if
    do i = 1, n
      map%oA(i) = find_spin_mo(occ_spin(1:nOa,1), closed(i))
      map%oB(i) = nOa + find_spin_mo(occ_spin(1:nOb,2), closed(i))
      if (map%oA(i) == 0 .or. map%oB(i) <= nOa) then
        ierr = 2
        return
      end if
    end do
    do i = 1, m
      map%vA(i) = find_spin_mo(vir_spin(1:nVa,1), virt(i))
      map%vB(i) = nVa + find_spin_mo(vir_spin(1:nVb,2), virt(i))
      if (map%vA(i) == 0 .or. map%vB(i) <= nVa) then
        ierr = 2
        return
      end if
    end do
  end subroutine sr_index_map_build

  !! Release the allocatable components of an index map.
  subroutine sr_index_map_destroy(map)
    type(sr_index_map), intent(inout) :: map

    if (allocated(map%oA)) deallocate(map%oA)
    if (allocated(map%oB)) deallocate(map%oB)
    if (allocated(map%vA)) deallocate(map%vA)
    if (allocated(map%vB)) deallocate(map%vB)
  end subroutine sr_index_map_destroy

  !! Return the one-based position of mo in list, or zero if it is absent.
  integer function find_spin_mo(list, mo)
    integer, intent(in) :: list(:), mo
    integer :: i

    find_spin_mo = 0
    do i = 1, size(list)
      if (list(i) == mo) then
        find_spin_mo = i
        return
      end if
    end do
  end function find_spin_mo

  !! Fill dense spin-orbital t1/t2 from the fourteen Table II(b) blocks.
  !! [gpu-candidate] Dense fill and six-family completion are memory-bound
  !! gathers/scatters; CN has about 1.93M t2 elements, so profile before
  !! offload.
  !! The six completion families reproduce Blocks._complete_tensor in
  !! srccsd.py, including its assignment order on overlapping index sets.
  subroutine sr_dense_fill(t, map, t1, t2, ierr)
    type(sr_spin_orbital_blocks), intent(in) :: t
    type(sr_index_map), intent(in) :: map
    double precision, intent(out) :: t1(map%nO,map%nV)
    double precision, intent(out) :: t2(map%nO,map%nO,map%nV,map%nV)
    integer, intent(out) :: ierr

    integer :: i, j, a, b
    integer, allocatable :: al(:), bv(:), i_ot(:), i_vt(:)
    double precision, allocatable :: x(:,:,:,:)

    ierr = 0
    t1 = 0.d0
    t2 = 0.d0

    do a = 1, map%m
      t1(map%ot,map%vA(a)) = t%t1_t(a)
    end do
    do i = 1, map%n
      t1(map%oB(i),map%vt) = t%t1_tb(i)
      do a = 1, map%m
        t1(map%oA(i),map%vA(a)) = t%tA1(i,a)
        t1(map%oB(i),map%vB(a)) = t%tA2(i,a)
        t2(map%ot,map%oB(i),map%vA(a),map%vt) = t%tA3(i,a)
        do b = 1, map%m
          t2(map%ot,map%oA(i),map%vA(a),map%vA(b)) = &
               t%tB1(i,a,b)
          t2(map%ot,map%oB(i),map%vA(a),map%vB(b)) = &
               t%tB2(i,a,b)
        end do
      end do
    end do

    do i = 1, map%n
      do j = 1, map%n
        do a = 1, map%m
          t2(map%oB(i),map%oB(j),map%vt,map%vB(a)) = &
               t%tC1(i,j,a)
          t2(map%oA(i),map%oB(j),map%vA(a),map%vt) = &
               t%tC2(i,j,a)
          do b = 1, map%m
            t2(map%oA(i),map%oA(j),map%vA(a),map%vA(b)) = &
                 t%tD1(i,j,a,b)
            t2(map%oB(i),map%oB(j),map%vB(a),map%vB(b)) = &
                 t%tD2(i,j,a,b)
            t2(map%oA(i),map%oB(j),map%vA(a),map%vB(b)) = &
                 t%tD3(i,j,a,b)
          end do
        end do
      end do
    end do

    allocate(x(max(1,map%n+1),max(1,map%n),max(1,map%m),max(1,map%m)), &
         al(map%n+1), bv(map%m+1), i_ot(1), i_vt(1), stat=ierr)
    if (ierr /= 0) return
    al(1) = map%ot
    bv(1) = map%vt
    i_ot(1) = map%ot
    i_vt(1) = map%vt
    do i = 1, map%n
      al(i+1) = map%oA(i)
    end do
    do i = 1, map%m
      bv(i+1) = map%vB(i)
    end do

    call sr_complete_family(t2, al, map%oA, map%vA, map%vA, x)
    call sr_complete_family(t2, map%oB, map%oB, i_vt, map%vB, x)
    call sr_complete_family(t2, i_ot, map%oB, map%vA, i_vt, x)
    call sr_complete_family(t2, i_ot, map%oB, map%vA, map%vB, x)
    call sr_complete_family(t2, map%oA, map%oB, map%vA, i_vt, x)
    call sr_complete_family(t2, map%oA, map%oB, map%vA, map%vB, x)

    deallocate(x, al, bv, i_ot, i_vt)
  end subroutine sr_dense_fill

  !! Complete one dense family with the three missing index orders.
  !! x is a work array large enough for the family; only its leading
  !! li*lj*la*lb entries are used.
  subroutine sr_complete_family(t2, I, J, A, B, x)
    double precision, intent(inout) :: t2(:,:,:,:)
    integer, intent(in) :: I(:), J(:), A(:), B(:)
    double precision, intent(inout) :: x(:,:,:,:)

    integer :: ii, jj, aa, bb
    integer :: li, lj, la, lb

    li = size(I)
    lj = size(J)
    la = size(A)
    lb = size(B)

    do bb = 1, lb
      do aa = 1, la
        do jj = 1, lj
          do ii = 1, li
            x(ii,jj,aa,bb) = t2(I(ii),J(jj),A(aa),B(bb))
          end do
        end do
      end do
    end do

    do bb = 1, lb
      do aa = 1, la
        do jj = 1, lj
          do ii = 1, li
            t2(J(jj),I(ii),A(aa),B(bb)) = -x(ii,jj,aa,bb)
          end do
        end do
      end do
    end do
    do bb = 1, lb
      do aa = 1, la
        do jj = 1, lj
          do ii = 1, li
            t2(I(ii),J(jj),B(bb),A(aa)) = -x(ii,jj,aa,bb)
          end do
        end do
      end do
    end do
    do bb = 1, lb
      do aa = 1, la
        do jj = 1, lj
          do ii = 1, li
            t2(J(jj),I(ii),B(bb),A(aa)) = x(ii,jj,aa,bb)
          end do
        end do
      end do
    end do
  end subroutine sr_complete_family

  !! Extract the twelve paper-convention blocks from dense residuals.
  !! The output is allocated with sr_spin_orbital_allocate.  ierr is zero
  !! on success and one for an allocation failure.
  subroutine sr_dense_extract(t1, t2, map, r, ierr)
    type(sr_index_map), intent(in) :: map
    double precision, intent(in) :: t1(map%nO,map%nV)
    double precision, intent(in) :: &
         t2(map%nO,map%nO,map%nV,map%nV)
    type(sr_spin_orbital_blocks), intent(out) :: r
    integer, intent(out) :: ierr

    integer :: i, j, a, b

    call sr_spin_orbital_allocate(map%n, map%m, r, ierr)
    if (ierr /= 0) return

    do a = 1, map%m
      r%t1_t(a) = t1(map%ot,map%vA(a))
    end do
    do i = 1, map%n
      r%t1_tb(i) = t1(map%oB(i),map%vt)
      do a = 1, map%m
        r%tA1(i,a) = t1(map%oA(i),map%vA(a))
        r%tA2(i,a) = t1(map%oB(i),map%vB(a))
        r%tA3(i,a) = t2(map%ot,map%oB(i),map%vA(a),map%vt)
        do b = 1, map%m
          r%tB1(i,a,b) = t2(map%ot,map%oA(i),map%vA(a),map%vA(b))
          r%tB2(i,a,b) = t2(map%ot,map%oB(i),map%vA(a),map%vB(b))
        end do
      end do
    end do
    do i = 1, map%n
      do j = 1, map%n
        do a = 1, map%m
          r%tC1(i,j,a) = t2(map%oB(i),map%oB(j),map%vt,map%vB(a))
          r%tC2(i,j,a) = t2(map%oA(i),map%oB(j),map%vA(a),map%vt)
          do b = 1, map%m
            r%tD1(i,j,a,b) = &
                 t2(map%oA(i),map%oA(j),map%vA(a),map%vA(b))
            r%tD2(i,j,a,b) = &
                 t2(map%oB(i),map%oB(j),map%vB(a),map%vB(b))
            r%tD3(i,j,a,b) = &
                 t2(map%oA(i),map%oB(j),map%vA(a),map%vB(b))
          end do
        end do
      end do
    end do
    do i = 1, map%n
      do a = 1, map%m
        do b = 1, map%m
          r%tB3(i,a,b) = r%tB2(i,b,a)
        end do
      end do
    end do
    do i = 1, map%n
      do j = 1, map%n
        do a = 1, map%m
          r%tC3(i,j,a) = r%tC2(j,i,a)
        end do
      end do
    end do
  end subroutine sr_dense_extract

  !! Number of independent amplitudes in the ten Table II(a) blocks.
  integer function sr_independent_size(n, m)
    integer, intent(in) :: n, m
    integer :: c2n, c2m, n2n, n2m

    c2n = n*(n-1)/2
    c2m = m*(m-1)/2
    n2n = n*(n+1)/2
    n2m = m*(m+1)/2
    sr_independent_size = m + n + 2*n*m + n*m*m + m*n*n + &
         c2n*c2m + n2n*n2m
  end function sr_independent_size

  !! Pack independent entries in the Python Space.pack order.
  !! Within each full cube the last Fortran index is the fastest varying
  !! index, matching NumPy's C-order boolean-mask traversal.  ierr is zero
  !! on success and two for an inconsistent vector or block shape.
  subroutine sr_pack(tp, vec, ierr)
    type(sr_independent_blocks), intent(in) :: tp
    double precision, intent(out) :: vec(:)
    integer, intent(out) :: ierr

    integer :: n, m, k, i, j, a, b

    ierr = 0
    if (.not. independent_shape_ok(tp)) then
      ierr = 2
      if (size(vec) > 0) vec = 0.d0
      return
    end if
    n = size(tp%u)
    m = size(tp%s)
    if (size(vec) /= sr_independent_size(n,m)) then
      ierr = 2
      return
    end if
    vec = 0.d0
    k = 0

    do a = 1, m
      k = k+1
      vec(k) = tp%s(a)
    end do
    do i = 1, n
      k = k+1
      vec(k) = tp%u(i)
    end do
    do i = 1, n
      do a = 1, m
        k = k+1
        vec(k) = tp%d1(i,a)
      end do
    end do
    do i = 1, n
      do a = 1, m
        k = k+1
        vec(k) = tp%d2(i,a)
      end do
    end do
    do i = 1, n
      do a = 1, m
        do b = 1, m
          if (a < b) then
            k = k+1
            vec(k) = tp%e1(i,a,b)
          end if
        end do
      end do
    end do
    do i = 1, n
      do a = 1, m
        do b = 1, m
          if (a <= b) then
            k = k+1
            vec(k) = tp%e2(i,a,b)
          end if
        end do
      end do
    end do
    do i = 1, n
      do j = 1, n
        do a = 1, m
          if (i < j) then
            k = k+1
            vec(k) = tp%f1(i,j,a)
          end if
        end do
      end do
    end do
    do i = 1, n
      do j = 1, n
        do a = 1, m
          if (i <= j) then
            k = k+1
            vec(k) = tp%f2(i,j,a)
          end if
        end do
      end do
    end do
    do i = 1, n
      do j = 1, n
        do a = 1, m
          do b = 1, m
            if (i < j .and. a < b) then
              k = k+1
              vec(k) = tp%g1(i,j,a,b)
            end if
          end do
        end do
      end do
    end do
    do i = 1, n
      do j = 1, n
        do a = 1, m
          do b = 1, m
            if (i <= j .and. a <= b) then
              k = k+1
              vec(k) = tp%g2(i,j,a,b)
            end if
          end do
        end do
      end do
    end do
    if (k /= size(vec)) ierr = 2
  end subroutine sr_pack

  !! Unpack a Python-ordered vector into zero-filled full independent
  !! cubes.  Entries outside the strict/inclusive masks remain zero.
  subroutine sr_unpack(vec, n, m, tp, ierr)
    double precision, intent(in) :: vec(:)
    integer, intent(in) :: n, m
    type(sr_independent_blocks), intent(out) :: tp
    integer, intent(out) :: ierr

    integer :: k, i, j, a, b

    call sr_independent_allocate(n, m, tp, ierr)
    if (ierr /= 0) return
    if (size(vec) /= sr_independent_size(n,m)) then
      ierr = 2
      return
    end if
    k = 0

    do a = 1, m
      k = k+1
      tp%s(a) = vec(k)
    end do
    do i = 1, n
      k = k+1
      tp%u(i) = vec(k)
    end do
    do i = 1, n
      do a = 1, m
        k = k+1
        tp%d1(i,a) = vec(k)
      end do
    end do
    do i = 1, n
      do a = 1, m
        k = k+1
        tp%d2(i,a) = vec(k)
      end do
    end do
    do i = 1, n
      do a = 1, m
        do b = 1, m
          if (a < b) then
            k = k+1
            tp%e1(i,a,b) = vec(k)
          end if
        end do
      end do
    end do
    do i = 1, n
      do a = 1, m
        do b = 1, m
          if (a <= b) then
            k = k+1
            tp%e2(i,a,b) = vec(k)
          end if
        end do
      end do
    end do
    do i = 1, n
      do j = 1, n
        do a = 1, m
          if (i < j) then
            k = k+1
            tp%f1(i,j,a) = vec(k)
          end if
        end do
      end do
    end do
    do i = 1, n
      do j = 1, n
        do a = 1, m
          if (i <= j) then
            k = k+1
            tp%f2(i,j,a) = vec(k)
          end if
        end do
      end do
    end do
    do i = 1, n
      do j = 1, n
        do a = 1, m
          do b = 1, m
            if (i < j .and. a < b) then
              k = k+1
              tp%g1(i,j,a,b) = vec(k)
            end if
          end do
        end do
      end do
    end do
    do i = 1, n
      do j = 1, n
        do a = 1, m
          do b = 1, m
            if (i <= j .and. a <= b) then
              k = k+1
              tp%g2(i,j,a,b) = vec(k)
            end if
          end do
        end do
      end do
    end do
    if (k /= size(vec)) ierr = 2
  end subroutine sr_unpack

  !! Form diag(c D c^T) for the independent amplitudes.
  !! The formulas are diag_m in srccsd.py, evaluated with the dense index
  !! map.  The full cubes are filled; packing applies the independent masks.
  subroutine sr_independent_denominators(map, f_o, f_v, D, ierr)
    type(sr_index_map), intent(in) :: map
    double precision, intent(in) :: f_o(map%nO), f_v(map%nV)
    type(sr_independent_blocks), intent(out) :: D
    integer, intent(out) :: ierr

    integer :: i, j, a, b
    double precision :: dA1, dA2, dA3, dbaa, dbab
    double precision :: dCbb, dCab, dDaa, dDbb, dDab1, dDab2

    call sr_independent_allocate(map%n, map%m, D, ierr)
    if (ierr /= 0) return

    do a = 1, map%m
      D%s(a) = f_o(map%ot) - f_v(map%vA(a))
    end do
    do i = 1, map%n
      D%u(i) = f_o(map%oB(i)) - f_v(map%vt)
    end do
    do i = 1, map%n
      do a = 1, map%m
        dA1 = f_o(map%oA(i)) - f_v(map%vA(a))
        dA2 = f_o(map%oB(i)) - f_v(map%vB(a))
        dA3 = f_o(map%ot) + f_o(map%oB(i)) - &
             f_v(map%vA(a)) - f_v(map%vt)
        D%d1(i,a) = 0.5d0*(dA1+dA2)
        D%d2(i,a) = (dA1+dA2)/6.d0 + (4.d0/6.d0)*dA3
      end do
    end do
    do i = 1, map%n
      do a = 1, map%m
        do b = 1, map%m
          dbaa = f_o(map%ot) + f_o(map%oA(i)) - &
               f_v(map%vA(a)) - f_v(map%vA(b))
          dbab = f_o(map%ot) + f_o(map%oB(i)) - &
               f_v(map%vA(a)) - f_v(map%vB(b))
          D%e1(i,a,b) = (4.d0/6.d0)*dbaa + (2.d0/6.d0)*dbab
          D%e2(i,a,b) = dbab
        end do
      end do
    end do
    do i = 1, map%n
      do j = 1, map%n
        do a = 1, map%m
          dCbb = f_o(map%oB(i)) + f_o(map%oB(j)) - &
               f_v(map%vt) - f_v(map%vB(a))
          dCab = f_o(map%oA(i)) + f_o(map%oB(j)) - &
               f_v(map%vA(a)) - f_v(map%vt)
          D%f1(i,j,a) = (4.d0/6.d0)*dCbb + (2.d0/6.d0)*dCab
          D%f2(i,j,a) = dCab
        end do
      end do
    end do
    do i = 1, map%n
      do j = 1, map%n
        do a = 1, map%m
          do b = 1, map%m
            dDaa = f_o(map%oA(i)) + f_o(map%oA(j)) - &
                 f_v(map%vA(a)) - f_v(map%vA(b))
            dDbb = f_o(map%oB(i)) + f_o(map%oB(j)) - &
                 f_v(map%vB(a)) - f_v(map%vB(b))
            dDab1 = f_o(map%oA(i)) + f_o(map%oB(j)) - &
                 f_v(map%vA(a)) - f_v(map%vB(b))
            dDab2 = f_o(map%oA(i)) + f_o(map%oB(j)) - &
                 f_v(map%vB(a)) - f_v(map%vA(b))
            D%g1(i,j,a,b) = (2.d0/6.d0)*(dDaa+dDbb) + &
                 (2.d0/12.d0)*(dDab1+dDab2)
            D%g2(i,j,a,b) = 0.5d0*(dDab1+dDab2)
          end do
        end do
      end do
    end do
  end subroutine sr_independent_denominators

end module ccsd_sr_map
