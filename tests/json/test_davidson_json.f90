program test_davidson_json
  use iso_c_binding, only: c_int
  use qp_json
  use davidson_json
  implicit none

  character(len=4096) :: output_path
  integer :: status, abort_status
  double precision :: energy(2), residual(2), s2(2)

  interface
    subroutine qp_json_test_fail_write(enabled) &
        bind(C, name='qp_json_test_fail_write')
      use iso_c_binding, only: c_int
      integer(c_int), value, intent(in) :: enabled
    end subroutine qp_json_test_fail_write
  end interface

  call get_command_argument(1, output_path)
  if (len_trim(output_path) == 0) then
    write(*, '(A)') 'usage: test_davidson_json OUTPUT.json'
    stop 1
  end if

  call qp_json_begin('davidson_rollback', trim(output_path), &
      '/scratch.ezfio', 1_c_int)
  call json_add('/results/test/sentinel', 42)
  call davidson_json_begin('rollback', 2, 0.d0)

  ! Commit the first step, including optional S2 data.
  energy = [1.d0, 2.d0]
  residual = [0.1d0, 0.2d0]
  s2 = [0.01d0, 0.02d0]
  call davidson_json_step(0, energy, residual, 2, s2)
  call davidson_json_step_commit()
  call require_state(1, [1.d0, 2.d0], [0.01d0, 0.02d0])

  ! Force the outer commit's file write to fail.  This step has S2 data;
  ! rollback must remove it without touching the earlier committed values.
  energy = [10.d0, 20.d0]
  residual = [1.d0, 2.d0]
  s2 = [0.1d0, 0.2d0]
  call davidson_json_step(1, energy, residual, 2, s2)
  call qp_json_test_fail_write(1_c_int)
  call davidson_json_step_commit()
  call qp_json_test_fail_write(0_c_int)
  call require_state(1, [1.d0, 2.d0], [0.01d0, 0.02d0])
  call assert_file_contains(trim(output_path), '"history_length": 1')
  call assert_file_not_contains(trim(output_path), '"history_length": 2')

  ! Force a nested transaction-begin failure by dooming an outer transaction
  ! with a reserved run-field write.  The pending step must again be removed.
  call json_txn_begin(status)
  call require_success(status)
  call json_add('/run/status', 'doomed')
  energy = [100.d0, 200.d0]
  residual = [10.d0, 20.d0]
  call davidson_json_step(2, energy, residual, 2)
  call davidson_json_step_commit()
  call require_state(1, [1.d0, 2.d0], [0.01d0, 0.02d0])
  call json_txn_abort(abort_status)
  call require_success(abort_status)
  call assert_file_contains(trim(output_path), '"history_length": 1')
  call assert_file_not_contains(trim(output_path), '"history_length": 2')

  ! The next committed step and finalization must contain only steps 0 and 3.
  energy = [3.d0, 4.d0]
  residual = [0.3d0, 0.4d0]
  s2 = [0.03d0, 0.04d0]
  call davidson_json_step(3, energy, residual, 2, s2)
  call davidson_json_step_commit()
  call require_state(2, [1.d0, 2.d0, 3.d0, 4.d0], &
      [0.01d0, 0.02d0, 0.03d0, 0.04d0])
  call davidson_json_end(1, .true.)
  call json_finalize('completed', '', status)
  call require_success(status)

contains

  subroutine require_success(code)
    integer, intent(in) :: code
    call require(code == 0, 'JSON wrapper error')
  end subroutine require_success

  subroutine require(condition, message)
    logical, intent(in) :: condition
    character(len=*), intent(in) :: message
    if (.not. condition) then
      write(*, '(A)') trim(message)
      stop 1
    end if
  end subroutine require

  subroutine require_state(expected_nstep, expected_e, expected_s2)
    integer, intent(in) :: expected_nstep
    double precision, intent(in) :: expected_e(:), expected_s2(:)

    call require(nstep == expected_nstep, 'nstep was not rolled back')
    call require(size(e) == size(expected_e), 'energy length mismatch')
    call require(size(res) == size(expected_e), 'residual length mismatch')
    call require(size(it) == size(expected_e), 'iteration length mismatch')
    call require(all(abs(e - expected_e) <= 1.d-12), 'energy history mismatch')
    call require(size(s2v) == size(expected_s2), 'S2 length mismatch')
    call require(all(abs(s2v - expected_s2) <= 1.d-12), 'S2 history mismatch')
  end subroutine require_state

  subroutine assert_file_contains(path, needle)
    character(len=*), intent(in) :: path, needle
    character(len=4096) :: line
    character(len=65536) :: text
    integer :: unit, ios

    text = ''
    open(newunit=unit, file=trim(path), status='old', action='read')
    do
      read(unit, '(A)', iostat=ios) line
      if (ios /= 0) exit
      text = trim(text) // trim(line)
    end do
    close(unit)
    call require(index(text, trim(needle)) > 0, 'missing expected JSON text')
  end subroutine assert_file_contains

  subroutine assert_file_not_contains(path, needle)
    character(len=*), intent(in) :: path, needle
    character(len=4096) :: line
    character(len=65536) :: text
    integer :: unit, ios

    text = ''
    open(newunit=unit, file=trim(path), status='old', action='read')
    do
      read(unit, '(A)', iostat=ios) line
      if (ios /= 0) exit
      text = trim(text) // trim(line)
    end do
    close(unit)
    call require(index(text, trim(needle)) == 0, 'uncommitted JSON was published')
  end subroutine assert_file_not_contains

end program test_davidson_json
