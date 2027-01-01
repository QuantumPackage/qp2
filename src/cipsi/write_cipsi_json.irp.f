subroutine write_cipsi_json_full_energy(pt2_data, pt2_data_err, &
    history_length, rollback, energy_in)
    use selection_types
    use qp_json, only: json_add
    use c_functions, only: qp_epoch_c
    use sizet
    implicit none
    BEGIN_DOC
! Log the current CIPSI iteration with a required energy snapshot.
! The caller owns the outer JSON transaction.  Rollback discards the last
! uncommitted history row.
    END_DOC
    type(pt2_type), intent(in) :: pt2_data, pt2_data_err
    integer, intent(out) :: history_length
    logical, intent(in) :: rollback
    double precision, intent(in) :: energy_in(N_states)

    ! One row per committed call, appended to SAVE arrays.  The arrays can
    ! retain unused entries after a rollback; nh is the authoritative length.
    integer, save :: nst = 0, nh = 0
    double precision, allocatable, save :: h_energy(:), h_s2(:), h_pt2(:), h_rpt2(:), &
        h_var(:), h_perr(:), h_rperr(:), h_varerr(:), h_extrapolated(:), &
        h_samp(:), h_epoch(:), h_wall(:), h_mem(:), h_ptime(:), h_pstart(:), h_pend(:)
    integer(size_t), allocatable, save :: h_ndet(:), h_ncfg(:)
    integer, allocatable, save :: h_win(:), h_task(:)

    integer :: n
    double precision :: wt, mem
    double precision :: energy_snapshot(N_states)

    history_length = 0

    if (rollback) then
      if (nh > 0) nh = nh - 1
      return
    endif

    n = int(min(N_states,N_det), 4)
    if (n < 1) return

    energy_snapshot = energy_in

    if (nst /= n) then                 ! a different CI space: new series
        if (allocated(h_energy)) deallocate(h_energy, h_s2, h_pt2, h_rpt2, h_var, &
             h_perr, h_rperr, h_varerr, h_extrapolated, h_samp, h_epoch, h_wall, &
             h_mem, h_ptime, h_pstart, h_pend, h_ndet, h_ncfg, h_win, h_task)
        nh = 0
        nst = n
    endif
    if (.not. allocated(h_energy)) then
        allocate(h_energy(0), h_s2(0), h_pt2(0), h_rpt2(0), h_var(0), &
            h_perr(0), h_rperr(0), h_varerr(0), h_extrapolated(0), h_samp(0), &
            h_epoch(0), h_wall(0), h_mem(0), h_ptime(0), h_pstart(0), h_pend(0), &
            h_ndet(0), h_ncfg(0), h_win(0), h_task(0))
    endif

    nh = nh + 1
    h_energy = [h_energy(1:(nh-1)*n), energy_snapshot(1:n)]
    h_s2     = [h_s2(1:(nh-1)*n), psi_s2(1:n)]
    h_pt2    = [h_pt2(1:(nh-1)*n), pt2_data % pt2(1:n)]
    h_rpt2   = [h_rpt2(1:(nh-1)*n), pt2_data % rpt2(1:n)]
    h_var    = [h_var(1:(nh-1)*n), pt2_data % variance(1:n)]
    h_perr   = [h_perr(1:(nh-1)*n), pt2_data_err % pt2(1:n)]
    h_rperr  = [h_rperr(1:(nh-1)*n), pt2_data_err % rpt2(1:n)]
    h_varerr = [h_varerr(1:(nh-1)*n), pt2_data_err % variance(1:n)]
    if (N_iter > 0) then
      h_extrapolated = [h_extrapolated(1:(nh-1)*n), &
          extrapolated_energy(N_iter,1:n)]
    else
      h_extrapolated = [h_extrapolated(1:(nh-1)*n), &
          energy_snapshot(1:n) + pt2_data % rpt2(1:n)]
    endif
    h_samp   = [h_samp(1:nh-1),   pt2_data % samples]
    h_ndet   = [h_ndet(1:nh-1),   N_det]
    h_ncfg   = [h_ncfg(1:nh-1),   merge(N_Configuration, int(0,size_t), s2_eig)]
    h_win    = [h_win(1:nh-1),    pt2_data % windows]
    h_task   = [h_task(1:nh-1),   pt2_data % tasks]
    h_ptime  = [h_ptime(1:nh-1),  pt2_data % time]
    h_pstart = [h_pstart(1:nh-1), pt2_data % epoch_start]
    h_pend   = [h_pend(1:nh-1),   pt2_data % epoch_end]
    h_epoch  = [h_epoch(1:nh-1),  qp_epoch_c()]
    call wall_time(wt)
    h_wall   = [h_wall(1:nh-1),   wt - human_t0]
    call resident_memory(mem)
    h_mem    = [h_mem(1:nh-1),    mem]

    history_length = nh

    call json_add('/results/cipsi/n_det', N_det)
    if (s2_eig) call json_add('/results/cipsi/n_cfg', N_Configuration)
    call json_add('/results/cipsi/states/energy', energy_snapshot(1:n))
    call json_add('/results/cipsi/states/s2', psi_s2(1:n))
    call json_add('/results/cipsi/states/pt2', pt2_data % pt2(1:n))
    call json_add('/results/cipsi/states/pt2_err', pt2_data_err % pt2(1:n))
    call json_add('/results/cipsi/states/rpt2', pt2_data % rpt2(1:n))
    call json_add('/results/cipsi/states/rpt2_err', pt2_data_err % rpt2(1:n))
    call json_add('/results/cipsi/states/variance', pt2_data % variance(1:n))
    call json_add('/results/cipsi/states/variance_err', pt2_data_err % variance(1:n))
    if (N_iter > 0) then
      call json_add('/results/cipsi/history/n_iter', N_iter)
      call json_add('/results/cipsi/history/n_iter_max', N_iter_max)
      call json_add('/results/cipsi/states/extrapolated_energy', &
                    extrapolated_energy(N_iter,1:n))
    else
      call json_add('/results/cipsi/states/extrapolated_energy', &
          energy_snapshot(1:n) + pt2_data % rpt2(1:n))
    endif
    call json_add('/results/cipsi/history/shape', (/ n, nh /))
    call json_add('/results/cipsi/history/energy', h_energy(1:nh*n))
    call json_add('/results/cipsi/history/s2', h_s2(1:nh*n))
    call json_add('/results/cipsi/history/pt2', h_pt2(1:nh*n))
    call json_add('/results/cipsi/history/rpt2', h_rpt2(1:nh*n))
    call json_add('/results/cipsi/history/variance', h_var(1:nh*n))
    call json_add('/results/cipsi/history/pt2_err', h_perr(1:nh*n))
    call json_add('/results/cipsi/history/rpt2_err', h_rperr(1:nh*n))
    call json_add('/results/cipsi/history/variance_err', h_varerr(1:nh*n))
    call json_add('/results/cipsi/history/extrapolated_energy', &
        h_extrapolated(1:nh*n))
    call json_add('/results/cipsi/history/n_det', h_ndet(1:nh))
    if (s2_eig) call json_add('/results/cipsi/history/n_cfg', h_ncfg(1:nh))
    call json_add('/results/cipsi/history/pt2_windows', h_win(1:nh))
    call json_add('/results/cipsi/history/pt2_tasks', h_task(1:nh))
    call json_add('/results/cipsi/history/samples', h_samp(1:nh))
    call json_add('/results/cipsi/history/pt2_time', h_ptime(1:nh))
    call json_add('/results/cipsi/history/pt2_epoch_start', h_pstart(1:nh))
    call json_add('/results/cipsi/history/pt2_epoch_end', h_pend(1:nh))
    call json_add('/results/cipsi/history/epoch', h_epoch(1:nh))
    call json_add('/results/cipsi/history/wall_time', h_wall(1:nh))
    call json_add('/results/cipsi/history/memory', h_mem(1:nh))
end subroutine write_cipsi_json_full_energy


subroutine write_cipsi_json_full(pt2_data, pt2_data_err, &
    history_length, rollback)
  use selection_types
  implicit none
  BEGIN_DOC
! Legacy entry point using the provider energy snapshot.
  END_DOC
  type(pt2_type), intent(in) :: pt2_data, pt2_data_err
  integer, intent(out) :: history_length
  logical, intent(in) :: rollback
  call write_cipsi_json_full_energy(pt2_data, pt2_data_err, &
      history_length, rollback, psi_energy_with_nucl_rep)
end subroutine write_cipsi_json_full


subroutine write_cipsi_json(pt2_data, pt2_data_err)
  use selection_types
  implicit none
  BEGIN_DOC
! Legacy entry point for callers that do not own a JSON transaction.
  END_DOC
  type(pt2_type), intent(in) :: pt2_data, pt2_data_err
  integer :: history_length
  logical :: rollback
  rollback = .false.
  call write_cipsi_json_full(pt2_data, pt2_data_err, history_length, rollback)
end subroutine write_cipsi_json


subroutine cipsi_json_iteration_energy(algorithm, pt2_data, pt2_data_err, &
    converged, istat, energy_in)
  use selection_types
  use qp_json, only: json_add, json_txn_begin, json_txn_commit, json_txn_abort
  implicit none
  BEGIN_DOC
! Publish one complete CIPSI iteration in a single outer transaction.
  END_DOC
  character(len=*), intent(in) :: algorithm
  type(pt2_type), intent(in) :: pt2_data, pt2_data_err
  logical, intent(in) :: converged
  integer, intent(out) :: istat
  double precision, intent(in) :: energy_in(N_states)
  integer :: nh, json_status, abort_status

  call json_txn_begin(json_status)
  if (json_status /= 0) then
    istat = json_status
    return
  endif

  call json_add('/results/cipsi/algorithm', algorithm)
  call json_add('/results/cipsi/converged', converged)
  call write_cipsi_json_full_energy(pt2_data, pt2_data_err, nh, .false., &
      energy_in)
  if (nh < 1) then
    call json_txn_abort(abort_status)
    istat = -1
    return
  endif

  ! The reader uses a zero-based history row for last_committed_row.
  call json_txn_commit('/results/cipsi', nh-1, nh, converged, json_status)
  if (json_status /= 0) then
    istat = json_status
    call json_txn_abort(abort_status)
    call write_cipsi_json_full_energy(pt2_data, pt2_data_err, nh, .true., &
        energy_in)
  else
    istat = 0
  endif
end subroutine cipsi_json_iteration_energy


subroutine cipsi_json_iteration(algorithm, pt2_data, pt2_data_err, converged, istat)
  use selection_types
  implicit none
  BEGIN_DOC
! Legacy entry point using the provider energy snapshot.
  END_DOC
  character(len=*), intent(in) :: algorithm
  type(pt2_type), intent(in) :: pt2_data, pt2_data_err
  logical, intent(in) :: converged
  integer, intent(out) :: istat
  call cipsi_json_iteration_energy(algorithm, pt2_data, pt2_data_err, &
      converged, istat, psi_energy_with_nucl_rep)
end subroutine cipsi_json_iteration
