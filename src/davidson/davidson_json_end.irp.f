subroutine davidson_json_step_commit
  use davidson_json
  use qp_json, only: json_txn_begin, json_txn_commit, json_txn_abort
  implicit none
  BEGIN_DOC
! Publish the history accumulated by davidson_json_step as one atomic
! generation.  A failed transaction is aborted without a legacy fallback and
! the pending step is rolled back to the last committed array state.
  END_DOC
  character(64) :: base
  integer :: json_status, abort_status

  call davidson_json_base(base)
  call json_txn_begin(json_status)
  if (json_status /= 0) then
    call davidson_json_rollback
    return
  endif

  call davidson_json_write_current()
  call json_txn_commit(trim(base), nstep-1, nstep, .false., json_status)
  if (json_status /= 0) then
    call json_txn_abort(abort_status)
    call davidson_json_rollback
  else
    call davidson_json_step_committed
  endif
end subroutine davidson_json_step_commit


subroutine davidson_json_end(itertot, converged)
  use davidson_json
  use qp_json, only: json_add, json_txn_begin, json_txn_commit, json_txn_abort
  use c_functions, only: qp_epoch_c
  implicit none
  BEGIN_DOC
! Finish the JSON block of the Davidson solve opened by
! :c:func:`davidson_json_begin` and filled by :c:func:`davidson_json_step`.
! The final fields and the complete=converged commit metadata are published in
! one transaction, including when no step was recorded.
!
! This is a plain procedure of an `.irp.f` file so that it may use `qp_json`
! and `c_functions`: its state module `davidson_json` is a plain `.f90` module,
! and a plain module may not use another project module because the build does
! not order plain objects against each other.
  END_DOC
  integer, intent(in) :: itertot
  logical, intent(in) :: converged
  character(64) :: base
  double precision :: wall
  integer :: json_status, abort_status, history_row

  call davidson_json_base(base)
  call json_txn_begin(json_status)
  if (json_status /= 0) return

  call davidson_json_write_current()
  wall = qp_epoch_c() - epoch
  call json_add(trim(base)//'/itertot', itertot)
  call json_add(trim(base)//'/converged', converged)
  call json_add(trim(base)//'/wall_time', wall)
  if (nstep > 0) then
    history_row = nstep - 1
  else
    history_row = -1
  endif
  call json_txn_commit(trim(base), history_row, nstep, converged, json_status)
  if (json_status /= 0) then
    call json_txn_abort(abort_status)
  endif
end subroutine davidson_json_end


subroutine davidson_json_write_current
  use davidson_json
  use qp_json, only: json_add
  implicit none
  BEGIN_DOC
! Stage the header and all accumulated arrays in the open JSON transaction.
! The arrays remain flat with the state index fastest.
  END_DOC
  character(64) :: base

  call davidson_json_base(base)
  call json_add(trim(base)//'/algorithm', trim(algorithm))
  call json_add(trim(base)//'/n_state', nst)
  call json_add(trim(base)//'/epoch', epoch)
  if (nstep > 0) then
    call json_add(trim(base)//'/shape', (/ nst, nstep /))
    call json_add(trim(base)//'/iteration', it)
    call json_add(trim(base)//'/energy', e)
    call json_add(trim(base)//'/residual', res)
    if (size(s2v) > 0) call json_add(trim(base)//'/s2', s2v)
  endif
end subroutine davidson_json_write_current
