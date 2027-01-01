subroutine write_cipsi_json_tc_bi_ortho_full_energy(pt2_data, pt2_data_err, &
    history_length, rollback, energy_in)
    use selection_types
    use qp_json, only: json_add
    use c_functions, only: qp_epoch_c
    use sizet
    implicit none
    BEGIN_DOC
! Write the current TC-CIPSI snapshot with a required energy snapshot.
! The caller owns the outer JSON transaction.
    END_DOC
    type(pt2_type), intent(in) :: pt2_data, pt2_data_err
    integer, intent(out) :: history_length
    logical, intent(in) :: rollback
    double precision, intent(in) :: energy_in(N_states)

    integer, save :: nst = 0, nh = 0
    double precision, allocatable, save :: h_energy(:), h_s2(:), h_pt2(:), h_pt2_err(:), &
        h_rpt2(:), h_rpt2_err(:), h_plus(:), h_minus(:), h_abs(:), &
        h_plus_err(:), h_minus_err(:), h_abs_err(:), h_extrapolated(:), &
        h_samp(:), h_epoch(:), h_wall(:), h_mem(:), h_ptime(:), h_pstart(:), h_pend(:)
    integer(size_t), allocatable, save :: h_ndet(:), h_ncfg(:)
    integer, allocatable, save :: h_win(:), h_task(:)

    integer :: k, n, N_iter_p
    character*(64) :: prefix
    double precision :: pt2_minus, pt2_plus, pt2_tot, pt2_abs
    double precision :: error_pt2_minus, error_pt2_plus, error_pt2_tot, error_pt2_abs
    double precision :: wt, mem
    double precision :: energy_snapshot(N_states)

    history_length = 0
    if (rollback) then
      if (nh > 0) nh = nh - 1
      return
    endif

    n = int(min(N_states,N_det), 4)
    if (n < 1) return
    N_iter_p = min(N_iter,8)

    energy_snapshot = energy_in

    if (nst /= n) then
      if (allocated(h_energy)) deallocate(h_energy, h_s2, h_pt2, h_pt2_err, &
          h_rpt2, h_rpt2_err, h_plus, h_minus, h_abs, h_plus_err, h_minus_err, &
          h_abs_err, h_extrapolated, h_samp, h_epoch, h_wall, h_mem, h_ptime, &
          h_pstart, h_pend, h_ndet, h_ncfg, h_win, h_task)
      nh = 0
      nst = n
    endif
    if (.not. allocated(h_energy)) then
      allocate(h_energy(0), h_s2(0), h_pt2(0), h_pt2_err(0), h_rpt2(0), &
          h_rpt2_err(0), h_plus(0), h_minus(0), h_abs(0), h_plus_err(0), &
          h_minus_err(0), h_abs_err(0), h_extrapolated(0), h_samp(0), h_epoch(0), &
          h_wall(0), h_mem(0), h_ptime(0), h_pstart(0), h_pend(0), h_ndet(0), &
          h_ncfg(0), h_win(0), h_task(0))
    endif

    nh = nh + 1
    h_energy = [h_energy(1:(nh-1)*n), energy_snapshot(1:n)]
    h_s2 = [h_s2(1:(nh-1)*n), psi_s2(1:n)]
    h_pt2 = [h_pt2(1:(nh-1)*n), &
        pt2_data % variance(1:n) + pt2_data % pt2(1:n)]
    h_pt2_err = [h_pt2_err(1:(nh-1)*n), &
        sqrt(pt2_data_err % pt2(1:n)**2 + pt2_data_err % variance(1:n)**2)]
    h_rpt2 = [h_rpt2(1:(nh-1)*n), pt2_data % rpt2(1:n)]
    h_rpt2_err = [h_rpt2_err(1:(nh-1)*n), pt2_data_err % rpt2(1:n)]
    h_plus = [h_plus(1:(nh-1)*n), pt2_data % variance(1:n)]
    h_minus = [h_minus(1:(nh-1)*n), pt2_data % pt2(1:n)]
    h_abs = [h_abs(1:(nh-1)*n), &
        pt2_data % variance(1:n) - pt2_data % pt2(1:n)]
    h_plus_err = [h_plus_err(1:(nh-1)*n), pt2_data_err % variance(1:n)]
    h_minus_err = [h_minus_err(1:(nh-1)*n), pt2_data_err % pt2(1:n)]
    h_abs_err = [h_abs_err(1:(nh-1)*n), &
        sqrt(pt2_data_err % pt2(1:n)**2 + pt2_data_err % variance(1:n)**2)]
    if (N_iter > 0) then
      h_extrapolated = [h_extrapolated(1:(nh-1)*n), &
          extrapolated_energy(N_iter,1:n)]
    else
      h_extrapolated = [h_extrapolated(1:(nh-1)*n), &
          energy_snapshot(1:n) + pt2_data % rpt2(1:n)]
    endif
    h_samp = [h_samp(1:nh-1), pt2_data % samples]
    h_ndet = [h_ndet(1:nh-1), N_det]
    h_ncfg = [h_ncfg(1:nh-1), merge(N_Configuration, int(0,size_t), s2_eig)]
    h_win = [h_win(1:nh-1), pt2_data % windows]
    h_task = [h_task(1:nh-1), pt2_data % tasks]
    h_ptime = [h_ptime(1:nh-1), pt2_data % time]
    h_pstart = [h_pstart(1:nh-1), pt2_data % epoch_start]
    h_pend = [h_pend(1:nh-1), pt2_data % epoch_end]
    h_epoch = [h_epoch(1:nh-1), qp_epoch_c()]
    call wall_time(wt)
    h_wall = [h_wall(1:nh-1), wt - human_t0]
    call resident_memory(mem)
    h_mem = [h_mem(1:nh-1), mem]
    history_length = nh

    call lock_io
    call json_add('/results/cipsi_tc/n_det', N_det)
    if (s2_eig) then
      call json_add('/results/cipsi_tc/n_cfg', N_configuration)
      if (only_expected_s2) then
        call json_add('/results/cipsi_tc/n_csf', N_csf)
      endif
    endif
    do k=1,n
      write(prefix,'("/results/cipsi_tc/states/",I0)') k
      pt2_plus  = pt2_data % variance(k)
      pt2_minus = pt2_data % pt2(k)
      pt2_abs   = pt2_plus - pt2_minus
      pt2_tot   = pt2_plus + pt2_minus
      error_pt2_minus = pt2_data_err % pt2(k)
      error_pt2_plus  = pt2_data_err % variance(k)
      error_pt2_tot = dsqrt(error_pt2_minus**2+error_pt2_plus**2)
      error_pt2_abs = error_pt2_tot
      call json_add(trim(prefix)//'/energy', energy_snapshot(k))
      call json_add(trim(prefix)//'/s2', psi_s2(k))
      call json_add(trim(prefix)//'/pt2', pt2_tot)
      call json_add(trim(prefix)//'/pt2_err', error_pt2_tot)
      call json_add(trim(prefix)//'/pt2_minus', pt2_minus)
      call json_add(trim(prefix)//'/pt2_minus_err', error_pt2_minus)
      call json_add(trim(prefix)//'/pt2_abs', pt2_abs)
      call json_add(trim(prefix)//'/pt2_abs_err', error_pt2_abs)
      call json_add(trim(prefix)//'/pt2_plus', pt2_plus)
      call json_add(trim(prefix)//'/pt2_plus_err', error_pt2_plus)
      call json_add(trim(prefix)//'/rpt2', pt2_data % rpt2(k))
      call json_add(trim(prefix)//'/rpt2_err', pt2_data_err % rpt2(k))
      call json_add(trim(prefix)//'/extrapolated_energy', &
          extrapolated_energy(2:N_iter_p,k))
    enddo

    if (N_iter > 0) then
      call json_add('/results/cipsi_tc/history/n_iter', N_iter)
      call json_add('/results/cipsi_tc/history/n_iter_max', N_iter_max)
    endif
    call json_add('/results/cipsi_tc/history/shape', (/ n, nh /))
    call json_add('/results/cipsi_tc/history/energy', h_energy(1:nh*n))
    call json_add('/results/cipsi_tc/history/s2', h_s2(1:nh*n))
    call json_add('/results/cipsi_tc/history/pt2', h_pt2(1:nh*n))
    call json_add('/results/cipsi_tc/history/pt2_err', h_pt2_err(1:nh*n))
    call json_add('/results/cipsi_tc/history/rpt2', h_rpt2(1:nh*n))
    call json_add('/results/cipsi_tc/history/rpt2_err', h_rpt2_err(1:nh*n))
    call json_add('/results/cipsi_tc/history/pt2_plus', h_plus(1:nh*n))
    call json_add('/results/cipsi_tc/history/pt2_minus', h_minus(1:nh*n))
    call json_add('/results/cipsi_tc/history/pt2_abs', h_abs(1:nh*n))
    call json_add('/results/cipsi_tc/history/pt2_plus_err', h_plus_err(1:nh*n))
    call json_add('/results/cipsi_tc/history/pt2_minus_err', &
        h_minus_err(1:nh*n))
    call json_add('/results/cipsi_tc/history/pt2_abs_err', h_abs_err(1:nh*n))
    call json_add('/results/cipsi_tc/history/extrapolated_energy', &
        h_extrapolated(1:nh*n))
    call json_add('/results/cipsi_tc/history/n_det', h_ndet(1:nh))
    if (s2_eig) call json_add('/results/cipsi_tc/history/n_cfg', h_ncfg(1:nh))
    call json_add('/results/cipsi_tc/history/pt2_windows', h_win(1:nh))
    call json_add('/results/cipsi_tc/history/pt2_tasks', h_task(1:nh))
    call json_add('/results/cipsi_tc/history/samples', h_samp(1:nh))
    call json_add('/results/cipsi_tc/history/pt2_time', h_ptime(1:nh))
    call json_add('/results/cipsi_tc/history/pt2_epoch_start', h_pstart(1:nh))
    call json_add('/results/cipsi_tc/history/pt2_epoch_end', h_pend(1:nh))
    call json_add('/results/cipsi_tc/history/epoch', h_epoch(1:nh))
    call json_add('/results/cipsi_tc/history/wall_time', h_wall(1:nh))
    call json_add('/results/cipsi_tc/history/memory', h_mem(1:nh))
    call unlock_io
end subroutine write_cipsi_json_tc_bi_ortho_full_energy


subroutine write_cipsi_json_tc_bi_ortho_full(pt2_data, pt2_data_err, &
    history_length, rollback)
  use selection_types
  implicit none
  BEGIN_DOC
! Legacy entry point using the provider energy snapshot.
  END_DOC
  type(pt2_type), intent(in) :: pt2_data, pt2_data_err
  integer, intent(out) :: history_length
  logical, intent(in) :: rollback
  call write_cipsi_json_tc_bi_ortho_full_energy(pt2_data, pt2_data_err, &
      history_length, rollback, psi_energy_with_nucl_rep)
end subroutine write_cipsi_json_tc_bi_ortho_full


subroutine write_cipsi_json_tc_bi_ortho(pt2_data, pt2_data_err)
  use selection_types
  implicit none
  BEGIN_DOC
! Legacy entry point for callers that do not own a JSON transaction.
  END_DOC
  type(pt2_type), intent(in) :: pt2_data, pt2_data_err
  integer :: history_length
  logical :: rollback
  rollback = .false.
  call write_cipsi_json_tc_bi_ortho_full(pt2_data, pt2_data_err, history_length, rollback)
end subroutine write_cipsi_json_tc_bi_ortho


subroutine cipsi_tc_json_iteration_energy(algorithm, pt2_data, pt2_data_err, &
    converged, istat, energy_in)
  use selection_types
  use qp_json, only: json_add, json_txn_begin, json_txn_commit, json_txn_abort
  implicit none
  BEGIN_DOC
! Publish one complete TC-CIPSI iteration in one outer transaction.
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
  call json_add('/results/cipsi_tc/algorithm', algorithm)
  call json_add('/results/cipsi_tc/converged', converged)
  call write_cipsi_json_tc_bi_ortho_full_energy(pt2_data, pt2_data_err, nh, &
      .false., energy_in)
  if (nh < 1) then
    call json_txn_abort(abort_status)
    istat = -1
    return
  endif
  call json_txn_commit('/results/cipsi_tc', nh-1, nh, converged, json_status)
  if (json_status /= 0) then
    istat = json_status
    call json_txn_abort(abort_status)
    call write_cipsi_json_tc_bi_ortho_full_energy(pt2_data, pt2_data_err, nh, &
        .true., energy_in)
  else
    istat = 0
  endif
end subroutine cipsi_tc_json_iteration_energy


subroutine cipsi_tc_json_iteration(algorithm, pt2_data, pt2_data_err, converged, istat)
  use selection_types
  implicit none
  BEGIN_DOC
! Legacy entry point using the provider energy snapshot.
  END_DOC
  character(len=*), intent(in) :: algorithm
  type(pt2_type), intent(in) :: pt2_data, pt2_data_err
  logical, intent(in) :: converged
  integer, intent(out) :: istat
  call cipsi_tc_json_iteration_energy(algorithm, pt2_data, pt2_data_err, &
      converged, istat, psi_energy_with_nucl_rep)
end subroutine cipsi_tc_json_iteration
