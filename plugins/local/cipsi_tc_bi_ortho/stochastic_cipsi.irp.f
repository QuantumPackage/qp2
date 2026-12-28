use sizet


! ---

subroutine run_pouet
  use sizet

  BEGIN_DOC
  ! Selected Full Configuration Interaction with Stochastic selection and PT2.
  END_DOC

  use selection_types
  implicit none
  integer                       :: j, k, ndet
  integer(size_t)                 :: i
  integer                       :: to_select
  logical                       :: has
  type(pt2_type)                :: pt2_data, pt2_data_err
  double precision              :: rss
  double precision              :: correlation_energy_ratio
  double precision              :: hf_energy_ref
  double precision              :: relative_error
  double precision, allocatable :: zeros(:),E_tc(:), norm(:)

  logical,          external    :: qp_stop
  double precision, external    :: memory_of_double

  PROVIDE mo_l_coef mo_r_coef
  PROVIDE H_apply_buffer_allocated

  print*, ' Diagonal elements of the Fock matrix '
  do i = 1, mo_num
    write(*,*) i, Fock_matrix_tc_mo_tot(i,i)
  enddo
end
! ---

subroutine run_stochastic_cipsi_tc_bi_ortho_status(status, reason)
  use sizet

  BEGIN_DOC
  ! Selected Full Configuration Interaction with Stochastic selection and PT2.
  END_DOC

  use selection_types
  implicit none
  character(len=*), intent(out) :: status, reason
  integer                       :: j, k
  integer                       :: json_status
  logical                       :: stop_requested, converged, json_error
  character(len=32)             :: final_status, final_reason
  integer(size_t)                 :: i, ndet
  integer(size_t)                 :: to_select
  logical                       :: has
  type(pt2_type)                :: pt2_data, pt2_data_err
  double precision              :: rss
  double precision              :: correlation_energy_ratio
  double precision              :: hf_energy_ref
  double precision              :: relative_error
  double precision, allocatable :: zeros(:),E_tc(:), norm(:)

  logical,          external    :: qp_stop
  double precision, external    :: memory_of_double

  PROVIDE mo_l_coef mo_r_coef
  PROVIDE H_apply_buffer_allocated

  status = 'failed'
  reason = 'cipsi_not_finished'
  stop_requested = .false.
  converged = .false.
  json_error = .false.

  print*, ' Diagonal elements of the Fock matrix and Left/Right angles'
  do i = 1, mo_num
    write(*,*) i, Fock_matrix_tc_mo_tot(i,i), angle_left_right(i)
  enddo

  threshold_generators = 1.d0
  SOFT_TOUCH threshold_generators

  rss = memory_of_double(N_states)*4.d0
  call check_mem(rss, irp_here)

  allocate(zeros(N_states),E_tc(N_states), norm(N_states))
  call pt2_alloc(pt2_data, N_states)
  call pt2_alloc(pt2_data_err, N_states)

  relative_error = PT2_relative_error

  zeros               = 0.d0
  pt2_data % pt2      = -huge(1.e0)
  pt2_data % rpt2     = -huge(1.e0)
  pt2_data % overlap  = 0.d0
  pt2_data % variance = huge(1.e0)

  !!!! WARNING  !!!! SEEMS TO BE PROBLEM WTH make_s2_eigenfunction !!!! THE DETERMINANTS CAN APPEAR TWICE IN THE WFT DURING SELECTION
!  if (s2_eig) then
!    call make_s2_eigenfunction
!  endif
  call diagonalize_CI_tc_bi_ortho(ndet, E_tc, norm)


!  if (N_det > N_det_max) then
!    psi_det(1:N_int,1:2,1:N_det) = psi_det_generators(1:N_int,1:2,1:N_det)
!    psi_coef(1:N_det,1:N_states) = psi_coef_sorted_gen(1:N_det,1:N_states)
!    N_det = N_det_max
!    soft_touch N_det psi_det psi_coef
!   if (s2_eig) then
!     call make_s2_eigenfunction
!   endif
!    call diagonalize_CI_tc_bi_ortho(ndet, E_tc,norm)
!    call routine_save_right
!  endif


  correlation_energy_ratio = 0.d0

! thresh_it_dav  = 5.d-5
! soft_touch thresh_it_dav

  do while( (N_det < N_det_max) .and. &
            (maxval(abs(pt2_data % pt2(1:N_states))) > pt2_max))

    print*,'maxval(abs(pt2_data % pt2(1:N_states)))',maxval(abs(pt2_data % pt2(1:N_states)))
    print*,pt2_max
    write(*,'(A)')  '--------------------------------------------------------------------------------'

    to_select = int(sqrt(dble(N_states))*dble(N_det)*selection_factor)
    to_select = max(int(N_states_diag, size_t), to_select)

    print*,'E_tc = ',E_tc
    call pt2_dealloc(pt2_data)
    call pt2_dealloc(pt2_data_err)
    call pt2_alloc(pt2_data, N_states)
    call pt2_alloc(pt2_data_err, N_states)
    if(transpose_two_e_int)then
     provide mo_bi_ortho_tc_two_e_transp tc_2e_3idx_coulomb_integrals_transp
    endif
    call provide_for_tc_pt2
    call pt2_stochastic(E_tc, pt2_data, pt2_data_err, relative_error,to_select) ! Stochastic PT2 and selection
!    stop

    ! E_tc = TC eigenvalue (with the nuclear repulsion) of the current
    ! wave function. psi_energy_with_nucl_rep is not used: psi_energy may
    ! be re-provided (non-TC expectation value) after diagonalize_CI_tc.
    call print_summary_tc(E_tc, pt2_data, pt2_data_err, &
         int(N_det,4), int(N_configuration,4), N_states, psi_s2)

    call save_energy(E_tc, pt2_data % pt2)

    call increment_n_iter(E_tc, pt2_data)
    call print_extrapolated_energy()
!    call print_mol_properties()
    converged = maxval(abs(pt2_data % pt2(1:N_states))) <= pt2_max
    call cipsi_tc_json_iteration('stochastic', pt2_data, pt2_data_err, converged, json_status)
    if (json_status /= 0) json_error = .true.

    if (qp_stop()) then
      stop_requested = .true.
      exit
    endif

    ! Add selected determinants
    call copy_H_apply_buffer_to_wf_tc()

    PROVIDE psi_l_coef_bi_ortho psi_r_coef_bi_ortho
    PROVIDE psi_det
    PROVIDE psi_det_sorted_tc

    call diagonalize_CI_tc_bi_ortho(ndet, E_tc, norm)
!    stop
    if (qp_stop()) then
      stop_requested = .true.
      exit
    endif
  enddo

  if (.not. stop_requested) stop_requested = qp_stop()

  if (.not. stop_requested) then
  call pt2_dealloc(pt2_data)
  call pt2_dealloc(pt2_data_err)
  call pt2_alloc(pt2_data, N_states)
  call pt2_alloc(pt2_data_err, N_states)
  call provide_for_tc_pt2
  call pt2_stochastic(E_tc, pt2_data, pt2_data_err, &
       relative_error, int(0, size_t)) ! Stochastic PT2 and selection
  ! E_tc = TC eigenvalue (with the nuclear repulsion) of the current
  ! wave function: psi_energy_with_nucl_rep may be re-provided (non-TC
  ! expectation value) after diagonalize_CI_tc.
  call print_summary_tc(E_tc, pt2_data, pt2_data_err, &
       int(N_det,4), int(N_configuration,4), N_states, psi_s2)
  call increment_n_iter(E_tc, pt2_data)
  call print_extrapolated_energy()
  converged = maxval(abs(pt2_data % pt2(1:N_states))) <= pt2_max
  call cipsi_tc_json_iteration('stochastic', pt2_data, pt2_data_err, converged, json_status)
  if (json_status /= 0) json_error = .true.
  if (.not. stop_requested) stop_requested = qp_stop()
  call diagonalize_CI_tc_bi_ortho(ndet, E_tc,norm)
  endif

  converged = maxval(abs(pt2_data % pt2(1:N_states))) <= pt2_max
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

end subroutine run_stochastic_cipsi_tc_bi_ortho_status


subroutine run_stochastic_cipsi_tc_bi_ortho
  implicit none
  BEGIN_DOC
! Legacy entry point; status is available through the TC status routine.
  END_DOC
  character(len=32) :: status, reason
  call run_stochastic_cipsi_tc_bi_ortho_status(status, reason)
end subroutine run_stochastic_cipsi_tc_bi_ortho

