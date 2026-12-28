! --- The CIPSI loop hooks ---------------------------------------------
!
! T6a: run_cipsi and run_stochastic_cipsi are the only CIPSI loop
! implementations.  The transcorrelated blocks they grew in the fork
! (plugins/local/cipsi_tc_bi_ortho, renamed loops) live in per-closure
! body sets of the same ten names, exactly like kernel_weight and
! kernel_accumulate (Ruling 5): the shared loop bodies keep no physics
! branch, and each closure links its own bodies.  This file holds the
! Hermitian bodies: ports of the code that stood inline
! in the two core loops.  The transcorrelated bodies are in
! plugins/local/fci_tc_bi/kernel_loop_tc.irp.f.
!
! Closure resolution: selectors_kernel is NEEDed by the four Hermitian
! consumers of cipsi (fci, mrci, casscf_cipsi, mo_optimization) and by
! nothing in the TC closure, whose TC bodies come with fci_tc_bi.

subroutine kernel_cipsi_diag_first(ndet, E_tc, norm)
  use sizet
  implicit none
  BEGIN_DOC
  ! Initial diagonalization of the CIPSI loop: the spin eigenfunction
  ! when :option:`determinants s2_eig`, then diagonalize_CI, then save.
  ! ndet, E_tc and norm are the transcorrelated loop's plumbing
  ! (unused here); the TC body set fills them from
  ! diagonalize_CI_tc_bi_ortho.
  END_DOC
  integer(size_t), intent(inout)  :: ndet
  double precision, intent(inout) :: E_tc(N_states), norm(N_states)
  if (s2_eig) then
    call make_s2_eigenfunction
  endif
  call diagonalize_CI
  call save_wavefunction
end

subroutine kernel_cipsi_diag(ndet, E_tc, norm)
  use sizet
  implicit none
  BEGIN_DOC
  ! Re-diagonalization of the CIPSI loop after the selection: the
  ! diagonalization, the save, and the zero-PT2 save_energy of the loop
  ! body.  The TC body set only re-diagonalizes with the TC eigensolver.
  END_DOC
  integer(size_t), intent(inout)  :: ndet
  double precision, intent(inout) :: E_tc(N_states), norm(N_states)
  double precision                :: zeros(N_states)
  call diagonalize_CI
  call save_wavefunction
  zeros = 0.d0
  call save_energy(psi_energy_with_nucl_rep, zeros)
end

subroutine kernel_cipsi_truncate(ndet, E_tc, norm)
  use sizet
  implicit none
  BEGIN_DOC
  ! Pre-loop truncation when the stored wavefunction is larger than
  ! :option:`determinants n_det_max`: keep the best N_det_max
  ! determinants of the sorted space, re-adapt the spin and
  ! re-diagonalize.
  END_DOC
  integer(size_t), intent(inout)  :: ndet
  double precision, intent(inout) :: E_tc(N_states), norm(N_states)
  if (N_det > N_det_max) then
    psi_det = psi_det_sorted
    psi_coef = psi_coef_sorted
    N_det = N_det_max
    soft_touch N_det psi_det psi_coef
    if (s2_eig) then
      call make_s2_eigenfunction
    endif
    call diagonalize_CI
    call save_wavefunction
  endif
end

subroutine kernel_cipsi_prepare_pt2(pt2_data, ndet, E_tc, E_denom)
  use selection_types
  use sizet
  implicit none
  BEGIN_DOC
  ! Prepares the zeroth-order energy passed to pt2_stochastic: a
  ! snapshot of psi_energy_with_nucl_rep (the argument is intent(in),
  ! so the snapshot is bit-identical to passing the provider).  The TC
  ! body set provides the transcorrelated integral providers and
  ! snapshots E_tc, the eigenvalue of the last diagonalization.
  END_DOC
  type(pt2_type), intent(in)      :: pt2_data
  integer(size_t), intent(in)     :: ndet
  double precision, intent(in)    :: E_tc(N_states)
  double precision, intent(out)   :: E_denom(N_states)
  E_denom(1:N_states) = psi_energy_with_nucl_rep(1:N_states)
end

subroutine kernel_cipsi_print_summary(E, hf_energy_ref, &
    correlation_energy_ratio, pt2_data, pt2_data_err)
  use selection_types
  implicit none
  BEGIN_DOC
  ! One CIPSI round's summary: updates the correlation-energy ratio from
  ! this round's rpt2, prints it, then the summary table.  The TC body
  ! set prints print_summary_tc and never updates the ratio (the fork's
  ! loops kept it at zero, so the ratio stopping term never fired).
  END_DOC
  double precision, intent(in)    :: E(N_states)
  double precision, intent(in)    :: hf_energy_ref
  double precision, intent(inout) :: correlation_energy_ratio
  type(pt2_type), intent(in)      :: pt2_data, pt2_data_err
  correlation_energy_ratio = (E(1) - hf_energy_ref) /             &
      (E(1) + pt2_data % rpt2(1) - hf_energy_ref)
  correlation_energy_ratio = min(1.d0,correlation_energy_ratio)

  call write_double(6,correlation_energy_ratio, 'Correlation ratio')
  call print_summary(E, pt2_data, pt2_data_err, int(N_det,4),     &
      int(N_configuration,4),N_states,psi_s2)
end

subroutine kernel_cipsi_stochastic_setup()
  implicit none
  BEGIN_DOC
  ! Providers needed by the shared stochastic CIPSI driver.
  END_DOC
  PROVIDE all_mo_integrals
end

subroutine kernel_cipsi_after_iter(pt2_data, pt2_data_err)
  use selection_types
  implicit none
  BEGIN_DOC
  ! Per-iteration extras between increment_n_iter and the JSON write:
  ! the molecular properties on the Hermitian path.  The shared driver
  ! prints the extrapolated-energy table; the TC body set is a no-op.
  END_DOC
  type(pt2_type), intent(in)      :: pt2_data, pt2_data_err
  call print_mol_properties()
end

subroutine kernel_cipsi_copy()
  implicit none
  BEGIN_DOC
  ! Adds the selected determinants to the wavefunction: the buffer
  ! copy, the optional mid-run save
  ! (:option:`cipsi save_wf_after_selection`), and the PROVIDEs of the
  ! objects the re-diagonalization reads.  The TC body set calls the TC
  ! buffer copy instead, which maintains the left/right coefficients.
  END_DOC
  call copy_H_apply_buffer_to_wf()

  if (save_wf_after_selection) then
    call save_wavefunction
  endif

  PROVIDE  psi_coef
  PROVIDE  psi_det
  PROVIDE  psi_det_sorted
end

subroutine kernel_cipsi_final_pt2(stop_requested, relative_error, &
    correlation_energy_ratio, ndet, E_tc, norm, E_denom, pt2_data, &
    pt2_data_err, final_iteration)
  use selection_types
  use sizet
  implicit none
  BEGIN_DOC
  ! Optional final PT2/report iteration on the Hermitian path.  The
  ! shared driver owns JSON publication and final PT2 deallocation.
  END_DOC
  logical, intent(in)             :: stop_requested
  double precision, intent(in)    :: relative_error
  double precision, intent(in)    :: correlation_energy_ratio
  integer(size_t), intent(inout)  :: ndet
  double precision, intent(inout) :: E_tc(N_states), norm(N_states)
  double precision, intent(out)   :: E_denom(N_states)
  type(pt2_type), intent(inout)   :: pt2_data, pt2_data_err
  logical, intent(out)            :: final_iteration

  final_iteration = .false.

  ! If stopped because N_det > N_det_max, do an extra iteration to
  ! compute the PT2.
  if ((.not.stop_requested) .and.                                 &
        (N_det > N_det_max) .and.                                 &
        (maxval(abs(pt2_data % pt2(1:N_states))) > pt2_max) .and. &
        (maxval(abs(pt2_data % variance(1:N_states))) > variance_max) .and. &
        (correlation_energy_ratio <= correlation_energy_ratio_max)) then
    final_iteration = .true.
    if (do_pt2) then
      threshold_generators = 1d0
      SOFT_TOUCH threshold_generators
      call pt2_stochastic(psi_energy_with_nucl_rep, pt2_data,     &
          pt2_data_err, relative_error, int(0,size_t))
      SOFT_TOUCH threshold_generators
    endif

  endif
  E_denom(1:N_states) = psi_energy_with_nucl_rep(1:N_states)
end

subroutine kernel_cipsi_final_json(energy, s2, lr, pt2_data, &
    pt2_data_err, converged, istat)
  use selection_types
  implicit none
  BEGIN_DOC
  ! The shared Hermitian CIPSI driver owns final JSON publication.
  END_DOC
  double precision, intent(in) :: energy(N_states), s2(N_states)
  double precision, intent(in) :: lr(N_states)
  type(pt2_type), intent(in)   :: pt2_data, pt2_data_err
  logical, intent(in)          :: converged
  integer, intent(out)         :: istat
  istat = 0
end
