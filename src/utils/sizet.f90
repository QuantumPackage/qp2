module sizet
! 64-bit integer kind, the Fortran counterpart of the C size_t on all
! platforms QP3 builds on (x86-64, arm64; gfortran, ifort, nvfortran,
! flang, Cray). Used for array sizes, counts and loop indices that scale
! with system size.
  integer, parameter :: size_t = 8

contains

  integer function int4_from_size_t(x)
    use iso_fortran_env, only: error_unit
    integer(size_t), intent(in) :: x
    if (x > huge(1_4) .or. x < -huge(1_4)-1_8) then
      write(error_unit,*) 'int4_from_size_t: value out of 32-bit range: ', x
      stop 1
    end if
    int4_from_size_t = int(x,4)
  end function int4_from_size_t
end module sizet
