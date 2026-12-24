
subroutine run_optimization_mos_CIPSI(status, reason)
  BEGIN_DOC
  ! Orbital optimization with a wave function that grows as the
  ! optimization proceeds: each cycle runs a stochastic CIPSI step
  ! (run_stochastic_cipsi) then an orbital optimization
  ! (run_orb_opt_trust_v2), and doubles N_det_max. Each cycle writes
  ! n_det, the energy before and after the optimization and their
  ! difference to /results/mo_opt of the JSON result document.
  END_DOC

  implicit none

  character(len=32), intent(out) :: status, reason
  integer :: json_status
  double precision :: e_cipsi, e_opt, delta_e
  double precision, allocatable :: Ev(:),PT2(:)
  integer :: nb_iter,i
  logical :: not_converged
  logical :: stop_requested, json_error, energy_error, normal_exit
  character(len=32) :: cipsi_status, cipsi_reason
  logical, external :: qp_stop

  status = 'failed'
  reason = 'mo_opt_not_finished'
  stop_requested = .false.
  json_error = .false.
  energy_error = .false.
  normal_exit = .false.

  PROVIDE psi_det psi_coef all_mo_integrals ao_pseudo_integrals
  allocate(Ev(N_states),PT2(N_states))

  not_converged = .True.
  nb_iter = 0

  ! To start from the wf
  N_det_max = int(max(n_det,5), 4)
  TOUCH N_det_max

  ! State average energy of the wave function we start from
  call state_average_energy(e_cipsi)

  do while (not_converged)
      print*,''
      print*,'======================'
      print*,' Cipsi step:', nb_iter
      print*,'======================'
      print*,''
      print*,'********** cipsi step **********'
      ! cispi calculation
      call run_stochastic_cipsi_status(Ev,PT2,cipsi_status,cipsi_reason)
      if (cipsi_status == 'stopped') stop_requested = .true.
      if (cipsi_reason == 'json_transaction') json_error = .true.

      ! State average energy after the cipsi step
      call state_average_energy(e_cipsi)

      print*,''
      print*,'********** optimization step **********'
      ! orbital optimization
      call run_orb_opt_trust_v2

      ! State average energy after the orbital optimization
      call state_average_energy(e_opt)

      print*,''
      print*,'********** diff step **********'
      ! Gain in energy
      delta_e = e_opt - e_cipsi
      print*, 'Gain in energy during the orbital optimization:', delta_e

      ! A MO cycle has no separate convergence flag.  It is complete once
      ! both energies and their difference have been evaluated.
      call mo_opt_json_iteration(nb_iter,n_det,e_cipsi,e_opt,delta_e,.true., &
          json_status)
      if (json_status /= 0) json_error = .true.

      ! Exit only after the current cycle has been committed.
      if (delta_e > 1d-12) then
          print*, 'WARNING, something wrong happened'
          print*, 'The gain (delta_e) in energy during the optimization process'
          print*, 'is > 0, but it must be < 0'
          print*, 'The program will exit'
          energy_error = .true.
          if (.not.stop_requested) stop_requested = qp_stop()
          exit
      endif

      if (n_det > n_det_max_opt) then
          print*, 'The number of determinants in the wf > n_det_max_opt'
          print*, 'The program will exit'
          normal_exit = .true.
          if (.not.stop_requested) stop_requested = qp_stop()
          exit
      endif

      ! To double the number of determinants in the wf
      N_det_max = int(dble(n_det * 2)*0.9)
      TOUCH N_det_max

      nb_iter = nb_iter + 1
      if (.not.stop_requested) stop_requested = qp_stop()
      if (stop_requested) exit
  enddo

  if (.not.stop_requested) stop_requested = qp_stop()
  if (stop_requested) then
    status = 'stopped'
    reason = 'qp_stop'
  else if (json_error) then
    status = 'failed'
    reason = 'json_transaction'
  else if (energy_error) then
    status = 'failed'
    reason = 'energy_increase'
  else if (normal_exit) then
    status = 'completed'
    reason = ''
  else
    status = 'failed'
    reason = 'mo_opt_not_converged'
  endif

end subroutine run_optimization_mos_CIPSI


subroutine mo_opt_json_iteration(iteration,n_det_value,e_cipsi,e_opt,delta_e,complete, &
    istat)
  use sizet
  use qp_json, only: json_add, json_txn_begin, json_txn_commit, json_txn_abort
  implicit none
  BEGIN_DOC
  ! Publish one complete MO-optimization cycle and its committed history
  ! in a single outer transaction.  Failed transactions are aborted and
  ! their history row is rolled back; numerical execution continues.
  END_DOC
  integer, intent(in) :: iteration
  integer(size_t), intent(in) :: n_det_value
  double precision, intent(in) :: e_cipsi, e_opt, delta_e
  logical, intent(in) :: complete
  integer, intent(out) :: istat
  integer, save :: nh = 0
  integer, allocatable, save :: h_iteration(:), h_complete(:)
  integer(size_t), allocatable, save :: h_n_det(:)
  double precision, allocatable, save :: h_energy_cipsi(:), h_energy_opt(:), &
      h_delta_energy(:)
  integer :: json_status, abort_status

  if (.not.allocated(h_iteration)) then
    allocate(h_iteration(0), h_complete(0), h_n_det(0), h_energy_cipsi(0), &
        h_energy_opt(0), h_delta_energy(0))
  endif

  nh = nh + 1
  h_iteration = [h_iteration(1:nh-1), iteration]
  h_complete = [h_complete(1:nh-1), merge(1,0,complete)]
  h_n_det = [h_n_det(1:nh-1), n_det_value]
  h_energy_cipsi = [h_energy_cipsi(1:nh-1), e_cipsi]
  h_energy_opt = [h_energy_opt(1:nh-1), e_opt]
  h_delta_energy = [h_delta_energy(1:nh-1), delta_e]

  call json_txn_begin(json_status)
  if (json_status /= 0) then
    nh = nh - 1
    istat = json_status
    return
  endif

  call json_add('/results/mo_opt/iteration', iteration)
  call json_add('/results/mo_opt/n_det', n_det_value)
  call json_add('/results/mo_opt/energy_cipsi', e_cipsi)
  call json_add('/results/mo_opt/energy_opt', e_opt)
  call json_add('/results/mo_opt/delta_energy', delta_e)
  call json_add('/results/mo_opt/history/iteration', h_iteration(1:nh))
  call json_add('/results/mo_opt/history/n_det', h_n_det(1:nh))
  call json_add('/results/mo_opt/history/energy_cipsi', h_energy_cipsi(1:nh))
  call json_add('/results/mo_opt/history/energy_opt', h_energy_opt(1:nh))
  call json_add('/results/mo_opt/history/delta_energy', h_delta_energy(1:nh))
  call json_add('/results/mo_opt/history/complete', h_complete(1:nh))

  ! The reader uses a zero-based history row for last_committed_row.
  call json_txn_commit('/results/mo_opt',nh-1,nh,complete,json_status)
  if (json_status /= 0) then
    istat = json_status
    call json_txn_abort(abort_status)
    nh = nh - 1
  else
    istat = 0
  endif
end subroutine mo_opt_json_iteration
