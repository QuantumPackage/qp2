use sizet

subroutine tc_pt2_status(status, reason)
  use selection_types
  use sizet
  implicit none
  BEGIN_DOC
! Selected Full Configuration Interaction with Stochastic selection and PT2.
  END_DOC
  character(len=*), intent(out) :: status, reason
  integer                        :: j, k
  integer                        :: json_status
  logical                        :: stop_requested, json_error
  character(len=10)              :: algorithm
  character(len=32)              :: final_status, final_reason
  integer(size_t)                  :: i, ndet
  double precision, allocatable  :: zeros(:)
  integer                        :: to_select
  type(pt2_type)                 :: pt2_data, pt2_data_err
  logical, external              :: qp_stop
  logical                        :: print_pt2

  double precision :: rss
  double precision, external :: memory_of_double
  double precision :: correlation_energy_ratio
  double precision :: E_denom(N_states), E_tc(N_states), norm(N_states)
  double precision, allocatable :: ept2(:), pt1(:),extrap_energy(:)
  PROVIDE H_apply_buffer_allocated

  print*,'Diagonal elements of the Fock matrix '
  do i = 1, mo_num
   write(*,*)i,Fock_matrix_tc_mo_tot(i,i)
  enddo
  status = 'failed'
  reason = 'pt2_not_finished'
  stop_requested = .false.
  json_error = .false.
  if (do_pt2) then
    algorithm = 'stochastic'
  else
    algorithm = 'deterministic'
  endif

  threshold_generators = 1.d0
  SOFT_TOUCH threshold_generators

  rss = memory_of_double(int(N_states,size_t))*4.d0
  call check_mem(rss,irp_here)

  allocate (zeros(N_states))
  call pt2_alloc(pt2_data, N_states)
  call pt2_alloc(pt2_data_err, N_states)

  double precision               :: hf_energy_ref
  logical                        :: has
  double precision               :: relative_error

  relative_error=PT2_relative_error

  zeros = 0.d0
  pt2_data % pt2   = -huge(1.e0)
  pt2_data % rpt2  = -huge(1.e0)
  pt2_data % overlap= 0.d0
  pt2_data % variance = huge(1.e0)

  !!!! WARNING  !!!! SEEMS TO BE PROBLEM WTH make_s2_eigenfunction !!!! THE DETERMINANTS CAN APPEAR TWICE IN THE WFT DURING SELECTION
!  if (s2_eig) then
!    call make_s2_eigenfunction
!  endif
  print_pt2 = .False.
  call diagonalize_CI_tc_bi_ortho(ndet, E_tc,norm)
!  call routine_save_right


  allocate(ept2(1000),pt1(1000),extrap_energy(100))

  correlation_energy_ratio = 0.d0

! thresh_it_dav  = 5.d-5
! soft_touch thresh_it_dav

  print_pt2 = .True.
  call pt2_dealloc(pt2_data)
  call pt2_dealloc(pt2_data_err)
  call pt2_alloc(pt2_data, N_states)
  call pt2_alloc(pt2_data_err, N_states)
  if(transpose_two_e_int)then
   provide mo_bi_ortho_tc_two_e_transp tc_2e_3idx_coulomb_integrals_transp
  endif
  call provide_for_tc_pt2
  call pt2_stochastic(E_tc, pt2_data, pt2_data_err, &
       relative_error, int(0, size_t)) ! Stochastic PT2 and selection
  call print_summary_tc(E_tc, pt2_data, pt2_data_err, &
       int(N_det,4), int(N_configuration,4), N_states, psi_s2)
  call increment_n_iter(E_tc, pt2_data)
  call print_extrapolated_energy()
  call cipsi_tc_json_iteration_energy(trim(algorithm), pt2_data, pt2_data_err, &
       .true., json_status, E_tc)
  if (json_status /= 0) json_error = .true.
  stop_requested = qp_stop()
  call diagonalize_CI_tc_bi_ortho(ndet, E_tc,norm)

  if (stop_requested) then
    final_status = 'stopped'
    final_reason = 'qp_stop'
  else if (json_error) then
    final_status = 'failed'
    final_reason = 'json_transaction'
  else
    final_status = 'completed'
    final_reason = ''
  endif
  status = trim(final_status)
  reason = trim(final_reason)

  call pt2_dealloc(pt2_data)
  call pt2_dealloc(pt2_data_err)

end subroutine tc_pt2_status


subroutine tc_pt2
  implicit none
  BEGIN_DOC
! Legacy entry point; status is available through tc_pt2_status.
  END_DOC
  character(len=32) :: status, reason
  call tc_pt2_status(status, reason)
end subroutine tc_pt2
