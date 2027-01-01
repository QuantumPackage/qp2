! Fortran iso_c_binding interfaces for the three generic C dispatcher
! functions:
!
!   get_all_spin_singles
!   get_all_spin_doubles
!   get_all_spin_singles_and_doubles
!
! Memory layout note:
!   The C functions expect buffer in column-major order:
!     buffer[k + N_int * i]  = word k of determinant i
!   This is identical to Fortran's natural layout for
!     buffer(N_int, size_buffer)
!   so no transposition is needed.
!
! Index convention:
!   idx contains 1-based Fortran indices; the C functions treat them
!   as opaque values and copy them straight into the output arrays,
!   so no adjustment is needed on either side.
!
! Usage example:
!   use spin_excitations_c
!   integer(c_int64_t), allocatable :: buffer(:,:), spindet(:)
!   integer(c_int64_t), allocatable :: idx(:), doubles(:), singles(:)
!   integer(c_int64_t) :: n_singles, n_doubles, Nint, size_buffer
!   ...
!   call get_all_spin_singles(buffer, idx, spindet, Nint, size_buffer,
!                               singles, n_singles)
!   call get_all_spin_singles_and_doubles(buffer, idx, spindet, Nint,
!                               size_buffer, singles, doubles,
!                               n_singles, n_doubles)

module spin_excitations
  use iso_c_binding
  implicit none


  ! ------------------------------------------------------------------
  ! Raw C interfaces (not intended to be called directly from user code)
  ! ------------------------------------------------------------------
  interface

    subroutine c_get_all_spin_singles_raw(          &
          buffer, idx, spindet,                     &
          N_int, size_buffer,                       &
          singles, n_singles)                       &
        bind(C, name="get_all_spin_singles")
      import :: c_int64_t, c_int
      implicit none
      integer(c_int64_t), intent(in)  :: buffer(*)
      integer(c_int),     intent(in)  :: idx(*)
      integer(c_int64_t), intent(in)  :: spindet(*)
      integer(c_int),     value       :: N_int
      integer(c_int),     value       :: size_buffer
      integer(c_int),     intent(out) :: singles(*)
      integer(c_int),     intent(out) :: n_singles
    end subroutine

    subroutine c_get_all_spin_doubles_raw(          &
          buffer, idx, spindet,                     &
          N_int, size_buffer,                       &
          doubles, n_doubles)                       &
        bind(C, name="get_all_spin_doubles")
      import :: c_int64_t, c_int
      implicit none
      integer(c_int64_t), intent(in)  :: buffer(*)
      integer(c_int),     intent(in)  :: idx(*)
      integer(c_int64_t), intent(in)  :: spindet(*)
      integer(c_int),     value       :: N_int
      integer(c_int),     value       :: size_buffer
      integer(c_int),     intent(out) :: doubles(*)
      integer(c_int),     intent(out) :: n_doubles
    end subroutine

    subroutine c_get_all_spin_singles_and_doubles_raw( &
          buffer, idx, spindet,                        &
          N_int, size_buffer,                          &
          singles, doubles,                            &
          n_singles, n_doubles)                        &
        bind(C, name="get_all_spin_singles_and_doubles")
      import :: c_int64_t, c_int
      implicit none
      integer(c_int64_t), intent(in)  :: buffer(*)
      integer(c_int),     intent(in)  :: idx(*)
      integer(c_int64_t), intent(in)  :: spindet(*)
      integer(c_int),     value       :: N_int
      integer(c_int),     value       :: size_buffer
      integer(c_int),     intent(out) :: singles(*)
      integer(c_int),     intent(out) :: doubles(*)
      integer(c_int),     intent(out) :: n_singles
      integer(c_int),     intent(out) :: n_doubles
    end subroutine

    subroutine c_get_all_spin_singles_raw_1(        &
          buffer, idx, spindet,                     &
          size_buffer,                              &
          singles, n_singles)                       &
        bind(C, name="get_all_spin_singles_1")
      import :: c_int64_t, c_int
      implicit none
      integer(c_int64_t), intent(in)  :: buffer(*)
      integer(c_int),     intent(in)  :: idx(*)
      integer(c_int64_t), intent(in)  :: spindet(1)
      integer(c_int),     value       :: size_buffer
      integer(c_int),     intent(out) :: singles(*)
      integer(c_int),     intent(out) :: n_singles
    end subroutine

    subroutine c_get_all_spin_doubles_raw_1(        &
          buffer, idx, spindet,                     &
          size_buffer,                              &
          doubles, n_doubles)                       &
        bind(C, name="get_all_spin_doubles_1")
      import :: c_int64_t, c_int
      implicit none
      integer(c_int64_t), intent(in)  :: buffer(*)
      integer(c_int),     intent(in)  :: idx(*)
      integer(c_int64_t), intent(in)  :: spindet(1)
      integer(c_int),     value       :: size_buffer
      integer(c_int),     intent(out) :: doubles(*)
      integer(c_int),     intent(out) :: n_doubles
    end subroutine

    subroutine c_get_all_spin_singles_and_doubles_raw_1( &
          buffer, idx, spindet,                        &
          size_buffer,                          &
          singles, doubles,                            &
          n_singles, n_doubles)                        &
        bind(C, name="get_all_spin_singles_and_doubles_1")
      import :: c_int64_t, c_int
      implicit none
      integer(c_int64_t), intent(in)  :: buffer(*)
      integer(c_int),     intent(in)  :: idx(*)
      integer(c_int64_t), intent(in)  :: spindet(1)
      integer(c_int),     value       :: size_buffer
      integer(c_int),     intent(out) :: singles(*)
      integer(c_int),     intent(out) :: doubles(*)
      integer(c_int),     intent(out) :: n_singles
      integer(c_int),     intent(out) :: n_doubles
    end subroutine


    subroutine c_get_all_spin_singles_raw_2(        &
          buffer, idx, spindet,                     &
          size_buffer,                              &
          singles, n_singles)                       &
        bind(C, name="get_all_spin_singles_2")
      import :: c_int64_t, c_int
      implicit none
      integer(c_int64_t), intent(in)  :: buffer(*)
      integer(c_int),     intent(in)  :: idx(*)
      integer(c_int64_t), intent(in)  :: spindet(*)
      integer(c_int),     value       :: size_buffer
      integer(c_int),     intent(out) :: singles(*)
      integer(c_int),     intent(out) :: n_singles
    end subroutine

    subroutine c_get_all_spin_doubles_raw_2(        &
          buffer, idx, spindet,                     &
          size_buffer,                              &
          doubles, n_doubles)                       &
        bind(C, name="get_all_spin_doubles_2")
      import :: c_int64_t, c_int
      implicit none
      integer(c_int64_t), intent(in)  :: buffer(*)
      integer(c_int),     intent(in)  :: idx(*)
      integer(c_int64_t), intent(in)  :: spindet(*)
      integer(c_int),     value       :: size_buffer
      integer(c_int),     intent(out) :: doubles(*)
      integer(c_int),     intent(out) :: n_doubles
    end subroutine

    subroutine c_get_all_spin_singles_and_doubles_raw_2( &
          buffer, idx, spindet,                        &
          size_buffer,                                 &
          singles, doubles,                            &
          n_singles, n_doubles)                        &
        bind(C, name="get_all_spin_singles_and_doubles_2")
      import :: c_int64_t, c_int
      implicit none
      integer(c_int64_t), intent(in)  :: buffer(*)
      integer(c_int),     intent(in)  :: idx(*)
      integer(c_int64_t), intent(in)  :: spindet(*)
      integer(c_int),     value       :: size_buffer
      integer(c_int),     intent(out) :: singles(*)
      integer(c_int),     intent(out) :: doubles(*)
      integer(c_int),     intent(out) :: n_singles
      integer(c_int),     intent(out) :: n_doubles
    end subroutine


    subroutine c_get_all_spin_singles_raw_3(        &
          buffer, idx, spindet,                     &
          size_buffer,                              &
          singles, n_singles)                       &
        bind(C, name="get_all_spin_singles_3")
      import :: c_int64_t, c_int
      implicit none
      integer(c_int64_t), intent(in)  :: buffer(*)
      integer(c_int),     intent(in)  :: idx(*)
      integer(c_int64_t), intent(in)  :: spindet(*)
      integer(c_int),     value       :: size_buffer
      integer(c_int),     intent(out) :: singles(*)
      integer(c_int),     intent(out) :: n_singles
    end subroutine

    subroutine c_get_all_spin_doubles_raw_3(        &
          buffer, idx, spindet,                     &
          size_buffer,                              &
          doubles, n_doubles)                       &
        bind(C, name="get_all_spin_doubles_3")
      import :: c_int64_t, c_int
      implicit none
      integer(c_int64_t), intent(in)  :: buffer(*)
      integer(c_int),     intent(in)  :: idx(*)
      integer(c_int64_t), intent(in)  :: spindet(*)
      integer(c_int),     value       :: size_buffer
      integer(c_int),     intent(out) :: doubles(*)
      integer(c_int),     intent(out) :: n_doubles
    end subroutine

    subroutine c_get_all_spin_singles_and_doubles_raw_3( &
          buffer, idx, spindet,                        &
          size_buffer,                                 &
          singles, doubles,                            &
          n_singles, n_doubles)                        &
        bind(C, name="get_all_spin_singles_and_doubles_3")
      import :: c_int64_t, c_int
      implicit none
      integer(c_int64_t), intent(in)  :: buffer(*)
      integer(c_int),     intent(in)  :: idx(*)
      integer(c_int64_t), intent(in)  :: spindet(*)
      integer(c_int),     value       :: size_buffer
      integer(c_int),     intent(out) :: singles(*)
      integer(c_int),     intent(out) :: doubles(*)
      integer(c_int),     intent(out) :: n_singles
      integer(c_int),     intent(out) :: n_doubles
    end subroutine


    subroutine c_get_all_spin_singles_raw_4(        &
          buffer, idx, spindet,                     &
          size_buffer,                              &
          singles, n_singles)                       &
        bind(C, name="get_all_spin_singles_4")
      import :: c_int64_t, c_int
      implicit none
      integer(c_int64_t), intent(in)  :: buffer(*)
      integer(c_int),     intent(in)  :: idx(*)
      integer(c_int64_t), intent(in)  :: spindet(*)
      integer(c_int),     value       :: size_buffer
      integer(c_int),     intent(out) :: singles(*)
      integer(c_int),     intent(out) :: n_singles
    end subroutine

    subroutine c_get_all_spin_doubles_raw_4(        &
          buffer, idx, spindet,                     &
          size_buffer,                              &
          doubles, n_doubles)                       &
        bind(C, name="get_all_spin_doubles_4")
      import :: c_int64_t, c_int
      implicit none
      integer(c_int64_t), intent(in)  :: buffer(*)
      integer(c_int),     intent(in)  :: idx(*)
      integer(c_int64_t), intent(in)  :: spindet(*)
      integer(c_int),     value       :: size_buffer
      integer(c_int),     intent(out) :: doubles(*)
      integer(c_int),     intent(out) :: n_doubles
    end subroutine

    subroutine c_get_all_spin_singles_and_doubles_raw_4( &
          buffer, idx, spindet,                        &
          size_buffer,                                 &
          singles, doubles,                            &
          n_singles, n_doubles)                        &
        bind(C, name="get_all_spin_singles_and_doubles_4")
      import :: c_int64_t, c_int
      implicit none
      integer(c_int64_t), intent(in)  :: buffer(*)
      integer(c_int),     intent(in)  :: idx(*)
      integer(c_int64_t), intent(in)  :: spindet(*)
      integer(c_int),     value       :: size_buffer
      integer(c_int),     intent(out) :: singles(*)
      integer(c_int),     intent(out) :: doubles(*)
      integer(c_int),     intent(out) :: n_singles
      integer(c_int),     intent(out) :: n_doubles
    end subroutine


  end interface

  ! The public interface uses 64-bit integers, while the C ABI uses
  ! C int.  Validate every value before allocating workspace or narrowing.
  integer(c_int64_t), parameter :: c_int_min_64 = &
      int(-huge(1_c_int), c_int64_t) - 1_c_int64_t
  integer(c_int64_t), parameter :: c_int_max_64 = &
      int(huge(1_c_int), c_int64_t)

contains

  logical function c_int_fits(value)
    implicit none
    integer(c_int64_t), intent(in) :: value
    c_int_fits = value >= c_int_min_64 .and. value <= c_int_max_64
  end function c_int_fits

  integer(c_int) function c_int_from_i64(value)
    implicit none
    integer(c_int64_t), intent(in) :: value
    if (.not. c_int_fits(value)) then
      error stop 'spin_exc: value outside C int range'
    endif
    c_int_from_i64 = int(value, c_int)
  end function c_int_from_i64

  subroutine check_spin_exc_args(Nint, size_buffer, idx)
    implicit none
    integer(c_int64_t), intent(in) :: Nint, size_buffer
    integer(c_int64_t), intent(in) :: idx(*)
    integer(c_int64_t) :: i

    if (.not. c_int_fits(Nint) .or. &
        .not. c_int_fits(size_buffer)) then
      error stop 'spin_exc: Nint or size_buffer outside C int range'
    endif
    if (Nint < 1_c_int64_t .or. size_buffer < 0_c_int64_t) then
      error stop 'spin_exc: invalid determinant dimensions'
    endif
    do i = 1_c_int64_t, size_buffer
      if (.not. c_int_fits(idx(i)) .or. idx(i) < 1_c_int64_t) then
        error stop 'spin_exc: invalid determinant index'
      endif
    enddo
  end subroutine check_spin_exc_args

  ! ------------------------------------------------------------------
  ! get_all_spin_singles
  !
  ! Returns the indices of all single excitations (degree == 2) in
  ! buffer relative to spindet.
  !
  ! Arguments:
  !   buffer(Nint, size_buffer)  [in]  – packed determinant list
  !   idx(size_buffer)           [in]  – caller-supplied indices
  !   spindet(Nint)              [in]  – reference spin-determinant
  !   Nint                       [in]  – number of 64-bit words per det
  !   size_buffer                [in]  – number of determinants
  !   singles(size_buffer)       [out] – indices of single excitations
  !   n_singles                  [out] – number of single excitations
  ! ------------------------------------------------------------------
  subroutine get_all_spin_singles(                 &
        buffer, idx, spindet,                        &
        Nint, size_buffer,                           &
        singles, n_singles)
    implicit none
    integer(c_int64_t), intent(in)  :: Nint, size_buffer
    integer(c_int64_t), intent(in)  :: buffer(Nint, size_buffer)
    integer(c_int64_t), intent(in)  :: idx(size_buffer)
    integer(c_int64_t), intent(in)  :: spindet(Nint)
    integer(c_int64_t), intent(out) :: singles(size_buffer)
    integer(c_int64_t), intent(out) :: n_singles
    integer(c_int), allocatable :: idx_tmp_4(:), singles_tmp_4(:)
    integer(c_int) :: n_singles_tmp_4, Nint_4, size_buffer_4
    integer :: alloc_stat
    integer(c_int64_t) :: i

    call check_spin_exc_args(Nint, size_buffer, idx)
    Nint_4 = c_int_from_i64(Nint)
    size_buffer_4 = c_int_from_i64(size_buffer)

    allocate(idx_tmp_4(size_buffer), singles_tmp_4(size_buffer), &
        stat=alloc_stat)
    if (alloc_stat /= 0) then
      if (allocated(idx_tmp_4)) deallocate(idx_tmp_4)
      if (allocated(singles_tmp_4)) deallocate(singles_tmp_4)
      error stop 'spin_exc: workspace allocation failed'
    endif

    do i = 1_c_int64_t, size_buffer
      idx_tmp_4(i) = c_int_from_i64(idx(i))
    enddo
    call c_get_all_spin_singles_raw(           &
          buffer, idx_tmp_4, spindet,            &
          Nint_4, size_buffer_4,                 &
          singles_tmp_4, n_singles_tmp_4)
    n_singles = int(n_singles_tmp_4, c_int64_t)
    singles(1:n_singles) = &
        int(singles_tmp_4(1:n_singles), c_int64_t)
    deallocate(idx_tmp_4, singles_tmp_4)
  end subroutine

  ! ------------------------------------------------------------------
  ! get_all_spin_doubles
  !
  ! Returns the indices of all double excitations (degree == 4) in
  ! buffer relative to spindet.
  !
  ! Arguments:
  !   buffer(Nint, size_buffer)  [in]  – packed determinant list
  !   idx(size_buffer)           [in]  – caller-supplied indices
  !   spindet(Nint)              [in]  – reference spin-determinant
  !   Nint                       [in]  – number of 64-bit words per det
  !   size_buffer                [in]  – number of determinants
  !   doubles(size_buffer)       [out] – indices of double excitations
  !   n_doubles                  [out] – number of double excitations
  ! ------------------------------------------------------------------
  subroutine get_all_spin_doubles(                 &
        buffer, idx, spindet,                        &
        Nint, size_buffer,                           &
        doubles, n_doubles)
    implicit none
    integer(c_int64_t), intent(in)  :: Nint, size_buffer
    integer(c_int64_t), intent(in)  :: buffer(Nint, size_buffer)
    integer(c_int64_t), intent(in)  :: idx(size_buffer)
    integer(c_int64_t), intent(in)  :: spindet(Nint)
    integer(c_int64_t), intent(out) :: doubles(size_buffer)
    integer(c_int64_t), intent(out) :: n_doubles
    integer(c_int), allocatable :: idx_tmp_4(:), doubles_tmp_4(:)
    integer(c_int) :: n_doubles_tmp_4, Nint_4, size_buffer_4
    integer :: alloc_stat
    integer(c_int64_t) :: i

    call check_spin_exc_args(Nint, size_buffer, idx)
    Nint_4 = c_int_from_i64(Nint)
    size_buffer_4 = c_int_from_i64(size_buffer)

    allocate(idx_tmp_4(size_buffer), doubles_tmp_4(size_buffer), &
        stat=alloc_stat)
    if (alloc_stat /= 0) then
      if (allocated(idx_tmp_4)) deallocate(idx_tmp_4)
      if (allocated(doubles_tmp_4)) deallocate(doubles_tmp_4)
      error stop 'spin_exc: workspace allocation failed'
    endif

    do i = 1_c_int64_t, size_buffer
      idx_tmp_4(i) = c_int_from_i64(idx(i))
    enddo
    call c_get_all_spin_doubles_raw(           &
          buffer, idx_tmp_4, spindet,            &
          Nint_4, size_buffer_4,                 &
          doubles_tmp_4, n_doubles_tmp_4)
    n_doubles = int(n_doubles_tmp_4, c_int64_t)
    doubles(1:n_doubles) = &
        int(doubles_tmp_4(1:n_doubles), c_int64_t)
    deallocate(idx_tmp_4, doubles_tmp_4)
  end subroutine

  ! ------------------------------------------------------------------
  ! get_all_spin_singles_and_doubles
  !
  ! Returns the indices of all single (degree == 2) and double
  ! (degree == 4) excitations in buffer relative to spindet.
  !
  ! Arguments:
  !   buffer(Nint, size_buffer)  [in]  – packed determinant list
  !   idx(size_buffer)           [in]  – caller-supplied indices
  !   spindet(Nint)              [in]  – reference spin-determinant
  !   Nint                       [in]  – number of 64-bit words per det
  !   size_buffer                [in]  – number of determinants
  !   singles(size_buffer)       [out] – indices of single excitations
  !   doubles(size_buffer)       [out] – indices of double excitations
  !   n_singles                  [out] – number of single excitations
  !   n_doubles                  [out] – number of double excitations
  ! ------------------------------------------------------------------
  subroutine get_all_spin_singles_and_doubles(     &
        buffer, idx, spindet,                        &
        Nint, size_buffer,                           &
        singles, doubles,                            &
        n_singles, n_doubles)
    implicit none
    integer(c_int64_t), intent(in)  :: Nint, size_buffer
    integer(c_int64_t), intent(in)  :: buffer(Nint, size_buffer)
    integer(c_int64_t), intent(in)  :: idx(size_buffer)
    integer(c_int64_t), intent(in)  :: spindet(Nint)
    integer(c_int64_t), intent(out) :: singles(size_buffer)
    integer(c_int64_t), intent(out) :: doubles(size_buffer)
    integer(c_int64_t), intent(out) :: n_singles
    integer(c_int64_t), intent(out) :: n_doubles
    integer(c_int), allocatable :: idx_tmp_4(:), singles_tmp_4(:), &
        doubles_tmp_4(:)
    integer(c_int) :: n_singles_tmp_4, n_doubles_tmp_4
    integer(c_int) :: Nint_4, size_buffer_4
    integer :: alloc_stat
    integer(c_int64_t) :: i

    call check_spin_exc_args(Nint, size_buffer, idx)
    Nint_4 = c_int_from_i64(Nint)
    size_buffer_4 = c_int_from_i64(size_buffer)

    allocate(idx_tmp_4(size_buffer), singles_tmp_4(size_buffer), &
        doubles_tmp_4(size_buffer), stat=alloc_stat)
    if (alloc_stat /= 0) then
      if (allocated(idx_tmp_4)) deallocate(idx_tmp_4)
      if (allocated(singles_tmp_4)) deallocate(singles_tmp_4)
      if (allocated(doubles_tmp_4)) deallocate(doubles_tmp_4)
      error stop 'spin_exc: workspace allocation failed'
    endif

    do i = 1_c_int64_t, size_buffer
      idx_tmp_4(i) = c_int_from_i64(idx(i))
    enddo
    call c_get_all_spin_singles_and_doubles_raw( &
          buffer, idx_tmp_4, spindet,              &
          Nint_4, size_buffer_4,                   &
          singles_tmp_4, doubles_tmp_4,            &
          n_singles_tmp_4, n_doubles_tmp_4)
    n_singles = int(n_singles_tmp_4, c_int64_t)
    n_doubles = int(n_doubles_tmp_4, c_int64_t)
    singles(1:n_singles) = &
        int(singles_tmp_4(1:n_singles), c_int64_t)
    doubles(1:n_doubles) = &
        int(doubles_tmp_4(1:n_doubles), c_int64_t)
    deallocate(idx_tmp_4, singles_tmp_4, doubles_tmp_4)
  end subroutine

end module spin_excitations

