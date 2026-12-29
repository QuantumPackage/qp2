!! Standalone driver for the native Table II map.
!! Usage: test_ccsd_sr_map INPUT OUTPUT [sr|linear]
!! INPUT contains n, m and the ten independent arrays in srtab.py order.
!! OUTPUT contains the fourteen built arrays followed by the ten projected
!! arrays.  The Python driver supplies and checks the reference values.
program test_ccsd_sr_map
  use ccsd_sr_map
  implicit none

  character(len=4096) :: input_file, output_file
  character(len=16) :: mode
  integer :: unit, ios, ierr, n, m
  logical :: linear
  type(sr_independent_blocks) :: tp, projected
  type(sr_spin_orbital_blocks) :: built

  if (command_argument_count() < 2 .or. command_argument_count() > 3) then
    write(*,*) 'usage: test_ccsd_sr_map INPUT OUTPUT [sr|linear]'
    stop 1
  end if
  call get_command_argument(1, input_file)
  call get_command_argument(2, output_file)
  linear = .false.
  if (command_argument_count() == 3) then
    call get_command_argument(3, mode)
    if (trim(mode) == 'linear') then
      linear = .true.
    else if (trim(mode) /= 'sr') then
      call fail('mode must be sr or linear')
    end if
  end if

  open(newunit=unit, file=trim(input_file), status='old', &
       action='read', iostat=ios)
  if (ios /= 0) call fail('cannot open input')
  read(unit, *, iostat=ios) n, m
  if (ios /= 0) call fail('cannot read n and m')
  call sr_independent_allocate(n, m, tp, ierr)
  if (ierr /= 0) call fail('input allocation failed')
  call read_independent(unit, tp)
  close(unit)

  if (linear) then
    call sr_build_linear(tp, built, ierr)
    if (ierr /= 0) call fail('sr_build_linear failed')
  else
    call sr_build(tp, built, ierr)
    if (ierr /= 0) call fail('sr_build failed')
  end if
  call sr_project(built, projected, ierr)
  if (ierr /= 0) call fail('sr_project failed')

  open(newunit=unit, file=trim(output_file), status='replace', &
       action='write', iostat=ios)
  if (ios /= 0) call fail('cannot open output')
  write(unit, *) n, m
  call write_spin(unit, built)
  call write_independent(unit, projected)
  close(unit)

contains

  subroutine fail(message)
    character(len=*), intent(in) :: message
    write(*, *) 'test_ccsd_sr_map: ', trim(message)
    stop 1
  end subroutine fail

  subroutine read_name(unit, expected)
    integer, intent(in) :: unit
    character(len=*), intent(in) :: expected
    character(len=64) :: got
    integer :: ios

    read(unit, '(A)', iostat=ios) got
    if (ios /= 0) call fail('cannot read array name')
    if (trim(got) /= trim(expected)) then
      write(*, *) 'expected array ', trim(expected), ' got ', trim(got)
      call fail('array order mismatch')
    end if
  end subroutine read_name

  subroutine read_1(unit, name, a)
    integer, intent(in) :: unit
    character(len=*), intent(in) :: name
    double precision, intent(inout) :: a(:)
    integer :: ios
    call read_name(unit, name)
    read(unit, *, iostat=ios) a
    if (ios /= 0) call fail('cannot read rank-1 array '//trim(name))
  end subroutine read_1

  subroutine read_2(unit, name, a)
    integer, intent(in) :: unit
    character(len=*), intent(in) :: name
    double precision, intent(inout) :: a(:,:)
    integer :: ios
    call read_name(unit, name)
    read(unit, *, iostat=ios) a
    if (ios /= 0) call fail('cannot read rank-2 array '//trim(name))
  end subroutine read_2

  subroutine read_3(unit, name, a)
    integer, intent(in) :: unit
    character(len=*), intent(in) :: name
    double precision, intent(inout) :: a(:,:,:)
    integer :: ios
    call read_name(unit, name)
    read(unit, *, iostat=ios) a
    if (ios /= 0) call fail('cannot read rank-3 array '//trim(name))
  end subroutine read_3

  subroutine read_4(unit, name, a)
    integer, intent(in) :: unit
    character(len=*), intent(in) :: name
    double precision, intent(inout) :: a(:,:,:,:)
    integer :: ios
    call read_name(unit, name)
    read(unit, *, iostat=ios) a
    if (ios /= 0) call fail('cannot read rank-4 array '//trim(name))
  end subroutine read_4

  subroutine read_independent(unit, tp)
    integer, intent(in) :: unit
    type(sr_independent_blocks), intent(inout) :: tp
    call read_1(unit, 's', tp%s)
    call read_1(unit, 'u', tp%u)
    call read_2(unit, 'd1', tp%d1)
    call read_2(unit, 'd2', tp%d2)
    call read_3(unit, 'e1', tp%e1)
    call read_3(unit, 'e2', tp%e2)
    call read_3(unit, 'f1', tp%f1)
    call read_3(unit, 'f2', tp%f2)
    call read_4(unit, 'g1', tp%g1)
    call read_4(unit, 'g2', tp%g2)
  end subroutine read_independent

  subroutine write_name(unit, name)
    integer, intent(in) :: unit
    character(len=*), intent(in) :: name
    write(unit, '(A)') trim(name)
  end subroutine write_name

  subroutine write_1(unit, name, a)
    integer, intent(in) :: unit
    character(len=*), intent(in) :: name
    double precision, intent(in) :: a(:)
    call write_name(unit, name)
    write(unit, *) a
  end subroutine write_1

  subroutine write_2(unit, name, a)
    integer, intent(in) :: unit
    character(len=*), intent(in) :: name
    double precision, intent(in) :: a(:,:)
    call write_name(unit, name)
    write(unit, *) a
  end subroutine write_2

  subroutine write_3(unit, name, a)
    integer, intent(in) :: unit
    character(len=*), intent(in) :: name
    double precision, intent(in) :: a(:,:,:)
    call write_name(unit, name)
    write(unit, *) a
  end subroutine write_3

  subroutine write_4(unit, name, a)
    integer, intent(in) :: unit
    character(len=*), intent(in) :: name
    double precision, intent(in) :: a(:,:,:,:)
    call write_name(unit, name)
    write(unit, *) a
  end subroutine write_4

  subroutine write_independent(unit, tp)
    integer, intent(in) :: unit
    type(sr_independent_blocks), intent(in) :: tp
    call write_1(unit, 's', tp%s)
    call write_1(unit, 'u', tp%u)
    call write_2(unit, 'd1', tp%d1)
    call write_2(unit, 'd2', tp%d2)
    call write_3(unit, 'e1', tp%e1)
    call write_3(unit, 'e2', tp%e2)
    call write_3(unit, 'f1', tp%f1)
    call write_3(unit, 'f2', tp%f2)
    call write_4(unit, 'g1', tp%g1)
    call write_4(unit, 'g2', tp%g2)
  end subroutine write_independent

  subroutine write_spin(unit, t)
    integer, intent(in) :: unit
    type(sr_spin_orbital_blocks), intent(in) :: t
    call write_1(unit, 't1_t', t%t1_t)
    call write_1(unit, 't1_tb', t%t1_tb)
    call write_2(unit, 'tA3', t%tA3)
    call write_2(unit, 'tA1', t%tA1)
    call write_2(unit, 'tA2', t%tA2)
    call write_3(unit, 'tB1', t%tB1)
    call write_3(unit, 'tB2', t%tB2)
    call write_3(unit, 'tB3', t%tB3)
    call write_3(unit, 'tC1', t%tC1)
    call write_3(unit, 'tC2', t%tC2)
    call write_3(unit, 'tC3', t%tC3)
    call write_4(unit, 'tD1', t%tD1)
    call write_4(unit, 'tD2', t%tD2)
    call write_4(unit, 'tD3', t%tD3)
  end subroutine write_spin

end program test_ccsd_sr_map
