use sizet

subroutine run_stochastic_cipsi_status(Ev,PT2,status,reason)
 use sizet
  use selection_types
  implicit none
  BEGIN_DOC
! Selected Full Configuration Interaction with Stochastic selection and PT2.
!
! The only stochastic CIPSI loop implementation (T6a).  The
! transcorrelated blocks of the fork live in per-closure bodies of the
! kernel_cipsi_* hooks, like kernel_weight/kernel_accumulate (Ruling 5):
! this body keeps no physics branch, and the Hermitian bodies it links
! are in src/selectors_kernel/cipsi_loop_hooks.irp.f.
  END_DOC
  character(len=*), intent(out) :: status, reason
  integer                        :: i,j,k
  integer                        :: json_status
  logical                        :: stop_requested, converged, json_error
  logical                        :: final_iteration
  character(len=32)              :: final_status, final_reason
  double precision, intent(out)  :: Ev(*), PT2(*)
  integer(size_t)                :: to_select
  type(pt2_type)                 :: pt2_data, pt2_data_err
  logical, external              :: qp_stop


  double precision :: rss
  double precision, external :: memory_of_double
  double precision :: E_denom(N_states), E_tc(N_states), norm(N_states)
  integer(size_t)  :: ndet
  PROVIDE H_apply_buffer_allocated

  call kernel_cipsi_stochastic_setup()

  status = 'failed'
  reason = 'cipsi_not_finished'
  stop_requested = .false.
  converged = .false.
  json_error = .false.

  threshold_generators = 1.d0
  SOFT_TOUCH threshold_generators

  rss = memory_of_double(int(N_states, size_t))*4.d0
  call check_mem(rss,irp_here)

  call pt2_alloc(pt2_data, N_states)
  call pt2_alloc(pt2_data_err, N_states)

  double precision               :: hf_energy_ref
  logical                        :: has
  double precision               :: relative_error

  relative_error=PT2_relative_error

  pt2_data % pt2   = -huge(1.e0)
  pt2_data % rpt2  = -huge(1.e0)
  pt2_data % overlap= 0.d0
  pt2_data % variance = huge(1.e0)

  call kernel_cipsi_diag_first(ndet, E_tc, norm)

  call ezfio_has_hartree_fock_energy(has)
  if (has) then
    call ezfio_get_hartree_fock_energy(hf_energy_ref)
  else
    hf_energy_ref = ref_bitmask_energy
  endif

  call kernel_cipsi_truncate(ndet, E_tc, norm)

  double precision :: correlation_energy_ratio

  correlation_energy_ratio = 0.d0

  ! Task 5a: number of consecutive rounds that ended "below
  ! target", before the loop stops.  The counter replaces the two
  ! threshold terms of the loop condition, counted at the end of
  ! each round from the same pt2_data the condition used to read.
  ! "Below target" here is the OR of the two threshold tests,
  ! exactly mirroring the historical stop: the old loop CONTINUED
  ! only while pt2 > pt2_max AND variance > variance_max, i.e. it
  ! STOPPED when either term fell below its target.  n_target = 1
  ! (the default) therefore reproduces the historical exit exactly:
  ! n_below becomes 1 after the very round the old condition would
  ! have failed, and the loop stops before the next round.
  integer :: n_below, n_target
  n_target = max(consecutive_target_rounds, 1)
  n_below  = 0

  do while (                                                         &
        (N_det < N_det_max) .and.                                    &
        (n_below < n_target) .and.                                   &
        (correlation_energy_ratio <= correlation_energy_ratio_max)   &
        )
      write(*,'(A)')  '--------------------------------------------------------------------------------'

    to_select = int(sqrt(dble(N_states))*dble(N_det)*selection_factor, size_t)
    to_select = max(int(N_states_diag, size_t), to_select)


    call pt2_dealloc(pt2_data)
    call pt2_dealloc(pt2_data_err)
    call pt2_alloc(pt2_data, N_states)
    call pt2_alloc(pt2_data_err, N_states)
    call kernel_cipsi_prepare_pt2(pt2_data, ndet, E_tc, E_denom)
    Ev(1:N_states) = E_denom(1:N_states)
    call pt2_stochastic(E_denom,pt2_data,pt2_data_err,relative_error,to_select) ! Stochastic PT2 and selection

    PT2(1:N_states) = pt2_data % pt2(1:N_states)
    call kernel_cipsi_print_summary(E_denom, hf_energy_ref, &
        correlation_energy_ratio, pt2_data, pt2_data_err)

    call save_energy(E_denom, pt2_data % pt2)

    call increment_n_iter(E_denom, pt2_data)
    call print_extrapolated_energy()
    call kernel_cipsi_after_iter(pt2_data, pt2_data_err)
    converged = (maxval(abs(pt2_data % pt2(1:N_states))) <= pt2_max) .or. &
                (maxval(abs(pt2_data % variance(1:N_states))) <= variance_max) .or. &
                (correlation_energy_ratio > correlation_energy_ratio_max)
    call cipsi_json_iteration_energy('stochastic', pt2_data, pt2_data_err, &
        converged, json_status, E_denom)
    if (json_status /= 0) json_error = .true.

    if (qp_stop()) then
      stop_requested = .true.
      exit
    endif

    ! Add selected determinants
    call kernel_cipsi_copy()

    call kernel_cipsi_diag(ndet, E_tc, norm)
    ! Task 5a: count this round's estimate against the targets.
    ! pt2_data here is the same estimate the next condition
    ! evaluation would have read.  The .or. mirrors the historical
    ! stop disjunction (the old loop stopped when pt2 fell below
    ! pt2_max OR the variance fell below variance_max), so at
    ! n_target = 1 the stop round is unchanged.  The counter
    ! resets when neither term is below target.
    if ( (maxval(abs(pt2_data % pt2(1:N_states))) <= pt2_max) .or. &
         (maxval(abs(pt2_data % variance(1:N_states))) <= variance_max) ) then
      n_below = n_below + 1
    else
      n_below = 0
    endif
    if (qp_stop()) then
      stop_requested = .true.
      exit
    endif
  enddo

  if (.not. stop_requested) stop_requested = qp_stop()

  call kernel_cipsi_final_pt2(stop_requested, relative_error, &
      correlation_energy_ratio, ndet, E_tc, norm, E_denom, pt2_data, &
      pt2_data_err, final_iteration)

  if (final_iteration) then
    call save_energy(E_denom, pt2_data % pt2)
    call kernel_cipsi_print_summary(E_denom, hf_energy_ref, &
        correlation_energy_ratio, pt2_data, pt2_data_err)
    call increment_n_iter(E_denom, pt2_data)
    call print_extrapolated_energy()
    call kernel_cipsi_after_iter(pt2_data, pt2_data_err)
    converged = (maxval(abs(pt2_data % pt2(1:N_states))) <= pt2_max) .or. &
                (maxval(abs(pt2_data % variance(1:N_states))) <= variance_max) .or. &
                (correlation_energy_ratio > correlation_energy_ratio_max)
    call cipsi_json_iteration_energy('stochastic', pt2_data, pt2_data_err, &
        converged, json_status, E_denom)
    if (json_status /= 0) then
      json_error = .true.
    else
      call kernel_cipsi_final_json(E_denom, psi_s2, norm, pt2_data, &
          pt2_data_err, converged, json_status)
      if (json_status /= 0) json_error = .true.
    endif
  endif

  if (.not. stop_requested) stop_requested = qp_stop()

  converged = (maxval(abs(pt2_data % pt2(1:N_states))) <= pt2_max) .or. &
              (maxval(abs(pt2_data % variance(1:N_states))) <= variance_max) .or. &
              (correlation_energy_ratio > correlation_energy_ratio_max)
  final_status = 'failed'
  final_reason = 'cipsi_not_converged'
  if (stop_requested) then
    final_status = 'stopped'
    final_reason = 'qp_stop'
  else if (json_error) then
    final_reason = 'json_transaction'
  else if (converged) then
    final_status = 'completed'
    final_reason = ''
  else if (N_det >= N_det_max) then
    final_reason = 'n_det_max'
  endif
  status = trim(final_status)
  reason = trim(final_reason)

  call pt2_dealloc(pt2_data)
  call pt2_dealloc(pt2_data_err)

end subroutine run_stochastic_cipsi_status


subroutine run_stochastic_cipsi(Ev,PT2)
  implicit none
  BEGIN_DOC
! Legacy entry point; status is available through run_stochastic_cipsi_status.
  END_DOC
  double precision, intent(out) :: Ev(*), PT2(*)
  character(len=32) :: status, reason
  call run_stochastic_cipsi_status(Ev,PT2,status,reason)
end subroutine run_stochastic_cipsi
