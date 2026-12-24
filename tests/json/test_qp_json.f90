program test_qp_json
  use iso_c_binding, only: c_int, c_int64_t, c_long_long
  use qp_json
  implicit none

  character(len=4096) :: output_path
  integer :: status_code
  integer(c_long_long) :: large_iteration
  integer(c_long_long) :: large_history
  integer(c_int64_t) :: strided_values(2, 3)

  call get_command_argument(1, output_path)
  if (len_trim(output_path) == 0) then
    write(*, '(A)') 'usage: test_qp_json OUTPUT.json'
    stop 1
  end if

  call qp_json_begin('fortran', trim(output_path), '/example.ezfio', 1_c_int)
  call json_add('/results/fortran/legacy', 9)

  strided_values = reshape( &
      (/ 11_c_int64_t, 12_c_int64_t, 21_c_int64_t, 22_c_int64_t, &
        31_c_int64_t, 32_c_int64_t /), (/ 2, 3 /))
  call json_add('/results/fortran/strided', strided_values(1, :))

  call json_txn_begin(status_code)
  call require_success(status_code)
  call json_add('/results/fortran/value', 7)

  call json_txn_begin(status_code)
  call require_success(status_code)
  call json_add('/results/fortran/nested', 8)
  call json_txn_commit('/results/fortran/inner', 2, -1, .true., status_code)
  call require_success(status_code)
  call json_txn_commit('/results/fortran', 1, 3, .true., status_code)
  call require_success(status_code)

  large_iteration = huge(1_c_long_long)
  large_history = 5000000000_c_long_long
  call json_txn_begin(status_code)
  call require_success(status_code)
  call json_txn_commit('/results/fortran/int64', large_iteration, &
      large_history, .false., status_code)
  call require_success(status_code)

  large_iteration = -huge(1_c_long_long) - 1_c_long_long
  large_history = large_iteration
  call json_txn_begin(status_code)
  call require_success(status_code)
  call json_txn_commit('/results/fortran/int64_min', large_iteration, &
      large_history, .true., status_code)
  call require_success(status_code)

  call json_run_status('completed', 'done', status_code)
  call require_success(status_code)
  call json_run_status('failed', 'ignored', status_code)
  call require_success(status_code)
  call json_finalize('stopped', 'ignored', status_code)
  call require_success(status_code)

contains

  subroutine require_success(code)
    integer, intent(in) :: code

    if (code /= 0) then
      write(*, '(A,I0)') 'JSON wrapper error: ', code
      stop 1
    end if
  end subroutine require_success

end program test_qp_json
