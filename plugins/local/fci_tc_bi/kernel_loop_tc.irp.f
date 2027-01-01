! --- The TC bodies of the CIPSI loop hooks ----------------------------
!
! T6a: the transcorrelated bodies of the ten kernel_cipsi_* loop
! hooks, ported from the deleted fork loops
! plugins/local/cipsi_tc_bi_ortho/{cipsi,stochastic_cipsi}.irp.f.  Like
! kernel_tc.irp.f (Ruling 5), there is one body set per closure: this
! file is linked only by the fci_tc_bi_ortho executable; the Hermitian
! bodies are src/selectors_kernel/cipsi_loop_hooks.irp.f.
!
! The fork's do_pt2-keyed asymmetries are preserved: its deterministic
! loop ran the spin adaptation, truncated from the generators' space and
! used the core buffer copy, while its stochastic loop skipped the spin
! adaptation (the fork's WARNING: determinants can appear twice during
! selection), had no truncation and used the TC buffer copy.  The summary
! hook runs on both arms: the fork's deterministic loop had no report
! block at all, an omission with no effect on any energy.

subroutine kernel_cipsi_diag_first(ndet, E_tc, norm)
  use sizet
  implicit none
  BEGIN_DOC
  ! Initial diagonalization, transcorrelated body: the fork prints the
  ! TC Fock diagonal (with the left/right angles on the stochastic
  ! path), runs the spin adaptation only on the deterministic path,
  ! then diagonalize_CI_tc_bi_ortho, which saves the TC wavefunction
  ! itself.
  END_DOC
  integer(size_t), intent(inout)  :: ndet
  double precision, intent(inout) :: E_tc(N_states), norm(N_states)
  integer(size_t)                 :: i
  PROVIDE mo_l_coef mo_r_coef
  if (do_pt2) then
    print*, ' Diagonal elements of the Fock matrix and Left/Right angles'
    do i = 1, mo_num
      write(*,*) i, Fock_matrix_tc_mo_tot(i,i), angle_left_right(i)
    enddo
  else
    print*,'Diagonal elements of the Fock matrix '
    do i = 1, mo_num
     write(*,*)i,Fock_matrix_tc_mo_tot(i,i)
    enddo
  endif
  if (s2_eig .and. .not. do_pt2) then
    call make_s2_eigenfunction
  endif
  call diagonalize_CI_tc_bi_ortho(ndet, E_tc, norm)
end

subroutine kernel_cipsi_diag(ndet, E_tc, norm)
  use sizet
  implicit none
  BEGIN_DOC
  ! Re-diagonalization, transcorrelated body: diagonalize_CI_tc_bi_ortho
  ! (which saves the TC wavefunction).  The fork adds no save and no
  ! zero-PT2 save_energy here.
  END_DOC
  integer(size_t), intent(inout)  :: ndet
  double precision, intent(inout) :: E_tc(N_states), norm(N_states)
  call diagonalize_CI_tc_bi_ortho(ndet, E_tc, norm)
end

subroutine kernel_cipsi_truncate(ndet, E_tc, norm)
  use sizet
  implicit none
  BEGIN_DOC
  ! Pre-loop truncation, transcorrelated body: the fork's stochastic
  ! loop has none (the block is commented out there); the deterministic
  ! loop truncates from the generators' space.
  END_DOC
  integer(size_t), intent(inout)  :: ndet
  double precision, intent(inout) :: E_tc(N_states), norm(N_states)
  if (.not. do_pt2) then
    if (N_det > N_det_max) then
      psi_det(1:N_int,1:2,1:N_det) = psi_det_generators(1:N_int,1:2,1:N_det)
      psi_coef(1:N_det,1:N_states) = psi_coef_sorted_gen(1:N_det,1:N_states)
      N_det = N_det_max
      soft_touch N_det psi_det psi_coef
      if (s2_eig) then
        call make_s2_eigenfunction
      endif
      call diagonalize_CI_tc_bi_ortho(ndet, E_tc,norm)
    endif
  endif
end

subroutine kernel_cipsi_prepare_pt2(pt2_data, ndet, E_tc, E_denom)
  use selection_types
  use sizet
  implicit none
  BEGIN_DOC
  ! Zeroth-order energy and provider preparation, transcorrelated body:
  ! the fork's per-iteration prints, the transposed two-electron
  ! integrals when :option:`tc_keywords transpose_two_e_int` (stochastic
  ! path only, as in the fork), then provide_for_tc_pt2, and the
  ! denominator is E_tc, the snapshot of the current TC eigenvalue taken
  ! at the last diagonalization.
  END_DOC
  type(pt2_type), intent(in)      :: pt2_data
  integer(size_t), intent(in)     :: ndet
  double precision, intent(in)    :: E_tc(N_states)
  double precision, intent(out)   :: E_denom(N_states)
  if (do_pt2) then
    print*,'maxval(abs(pt2_data % pt2(1:N_states)))',maxval(abs(pt2_data % pt2(1:N_states)))
    print*,pt2_max
  endif
  write(*,'(A)')  '--------------------------------------------------------------------------------'
  if (do_pt2 .and. transpose_two_e_int) then
   provide mo_bi_ortho_tc_two_e_transp tc_2e_3idx_coulomb_integrals_transp
  endif
  call provide_for_tc_pt2
  E_denom = E_tc
  if (do_pt2) then
    print*,'E_tc = ',E_tc
  endif
end

subroutine kernel_cipsi_print_summary(E, hf_energy_ref, &
    correlation_energy_ratio, pt2_data, pt2_data_err)
  use selection_types
  implicit none
  BEGIN_DOC
  ! One CIPSI round's summary, transcorrelated body: print_summary_tc.
  ! The fork never updates the correlation-energy ratio, so the ratio
  ! stopping term never fires on the TC path.
  END_DOC
  double precision, intent(in)    :: E(N_states)
  double precision, intent(in)    :: hf_energy_ref
  double precision, intent(inout) :: correlation_energy_ratio
  type(pt2_type), intent(in)      :: pt2_data, pt2_data_err
  call print_summary_tc(E, pt2_data, pt2_data_err,                 &
      int(N_det,4), int(N_configuration,4), N_states, psi_s2)
end

subroutine kernel_cipsi_stochastic_setup()
  implicit none
  BEGIN_DOC
  ! No additional TC providers are needed by the stochastic driver.
  END_DOC
end

subroutine kernel_cipsi_after_iter(pt2_data, pt2_data_err)
  use selection_types
  implicit none
  BEGIN_DOC
  ! Per-iteration extras, transcorrelated body: the shared driver prints
  ! the extrapolated-energy table, so this body has no extra work.
  END_DOC
  type(pt2_type), intent(in)      :: pt2_data, pt2_data_err
end

subroutine kernel_cipsi_copy()
  implicit none
  BEGIN_DOC
  ! Buffer copy, transcorrelated body: the stochastic path uses
  ! copy_H_apply_buffer_to_wf_tc (left/right bookkeeping,
  ! bi_normalize) and provides the left/right coefficients; the
  ! deterministic path used the core copy and provides
  ! psi_coef/psi_det/psi_det_sorted_tc, as in the fork.
  END_DOC
  if (do_pt2) then
    call copy_H_apply_buffer_to_wf_tc()

    PROVIDE psi_l_coef_bi_ortho psi_r_coef_bi_ortho
    PROVIDE psi_det
    PROVIDE psi_det_sorted_tc
  else
    call copy_H_apply_buffer_to_wf()

    if (save_wf_after_selection) then
      call save_wavefunction
    endif

    PROVIDE  psi_coef
    PROVIDE  psi_det
    PROVIDE  psi_det_sorted_tc
  endif
end

subroutine kernel_cipsi_final_pt2(stop_requested, relative_error, &
    correlation_energy_ratio, ndet, E_tc, norm, E_denom, pt2_data, &
    pt2_data_err, final_iteration)
  use selection_types
  use sizet
  implicit none
  BEGIN_DOC
  ! Tail, transcorrelated body: when not stopped, re-estimate the PT2
  ! with E_tc as the denominator and re-diagonalize.  The shared driver
  ! owns JSON publication and final PT2 deallocation.
  END_DOC
  logical, intent(in)             :: stop_requested
  double precision, intent(in)    :: relative_error
  double precision, intent(in)    :: correlation_energy_ratio
  integer(size_t), intent(inout)  :: ndet
  double precision, intent(inout) :: E_tc(N_states), norm(N_states)
  double precision, intent(out)   :: E_denom(N_states)
  type(pt2_type), intent(inout)   :: pt2_data, pt2_data_err
  logical, intent(out)            :: final_iteration

  final_iteration = .not.stop_requested
  if (.not.stop_requested) then
    call provide_for_tc_pt2
    call pt2_stochastic(E_tc, pt2_data, pt2_data_err,             &
        relative_error, int(0, size_t))
    call diagonalize_CI_tc_bi_ortho(ndet, E_tc, norm)
  endif
  E_denom = E_tc
end

subroutine kernel_cipsi_final_json(energy, s2, lr, pt2_data, &
    pt2_data_err, converged, istat)
  use selection_types
  use qp_json, only: json_txn_begin, json_txn_commit, json_txn_abort
  implicit none
  BEGIN_DOC
  ! Write the final TC summary in its own JSON transaction.  The shared
  ! CIPSI history is not extended here.
  END_DOC
  double precision, intent(in) :: energy(N_states), s2(N_states)
  double precision, intent(in) :: lr(N_states)
  type(pt2_type), intent(in)   :: pt2_data, pt2_data_err
  logical, intent(in)          :: converged
  integer, intent(out)         :: istat
  double precision             :: angles(mo_num)
  double precision             :: max_angle
  integer                      :: abort_status

  call json_txn_begin(istat)
  if (istat /= 0) return

  angles = angle_left_right
  max_angle = max_angle_left_right
  call write_tc_cipsi_json(pt2_data, pt2_data_err, energy, s2, lr, &
      angles, max_angle)
  call json_txn_commit('/results/tc_bi_ortho', -1, -1, converged, istat)
  if (istat /= 0) then
    call json_txn_abort(abort_status)
  endif
end

! --- The final TC summary record (T6c) --------------------------------

subroutine write_tc_cipsi_json(pt2_data, pt2_data_err, energy, s2, lr, &
    angles, max_angle)
  use selection_types
  use qp_json, only: json_add
  use c_functions, only: qp_epoch_c
  implicit none
  BEGIN_DOC
  ! Log the final TC CIPSI summary from already-computed arrays.  The TC
  ! summary uses PT2 + variance and its overlap-renormalized form; passing
  ! the arrays avoids re-providing the TC eigensolver in this routine.
  END_DOC
  type(pt2_type), intent(in) :: pt2_data, pt2_data_err
  double precision, intent(in) :: energy(N_states), s2(N_states)
  double precision, intent(in) :: lr(N_states), angles(mo_num)
  double precision, intent(in) :: max_angle
  integer :: k, n
  double precision :: pt2_tot(N_states), rpt2_tot(N_states)
  double precision :: extrapolated(N_states), error_tot(N_states)
  double precision :: abs_lr(N_states)

  n = min(N_states,N_det)
  if (n < 1) return

  do k = 1,n
    pt2_tot(k) = pt2_data % variance(k) + pt2_data % pt2(k)
    rpt2_tot(k) = pt2_tot(k) / (1.d0 + pt2_data % overlap(k,k))
    extrapolated(k) = energy(k) + rpt2_tot(k)
    error_tot(k) = dsqrt(pt2_data_err % pt2(k)**2 + &
                         pt2_data_err % variance(k)**2)
    abs_lr(k) = dabs(lr(k))
  enddo

  call json_add('/results/tc_bi_ortho/n_det', N_det)
  call json_add('/results/tc_bi_ortho/epoch', qp_epoch_c())
  call json_add('/results/tc_bi_ortho/states/energy', energy(1:n))
  call json_add('/results/tc_bi_ortho/states/s2', s2(1:n))
  call json_add('/results/tc_bi_ortho/states/pt2', pt2_tot(1:n))
  call json_add('/results/tc_bi_ortho/states/rpt2', rpt2_tot(1:n))
  call json_add('/results/tc_bi_ortho/states/variance', &
                pt2_data % variance(1:n))
  call json_add('/results/tc_bi_ortho/states/extrapolated_energy', &
                extrapolated(1:n))
  call json_add('/results/tc_bi_ortho/states/pt2_err', error_tot(1:n))
  call json_add('/results/tc_bi_ortho/states/rpt2_err', error_tot(1:n))
  call json_add('/results/tc_bi_ortho/states/variance_err', &
                pt2_data_err % variance(1:n))
  call json_add('/results/tc_bi_ortho/states/pt2_minus', &
                pt2_data % pt2(1:n))
  call json_add('/results/tc_bi_ortho/states/pt2_plus', &
                pt2_data % variance(1:n))
  call json_add('/results/tc_bi_ortho/states/rpt2_raw', &
                pt2_data % rpt2(1:n))
  call json_add('/results/tc_bi_ortho/states/lr_overlap', lr(1:n))
  call json_add('/results/tc_bi_ortho/states/abs_lr_overlap', abs_lr(1:n))
  call json_add('/results/tc_bi_ortho/angles/left_right', angles)
  call json_add('/results/tc_bi_ortho/angles/max_left_right', max_angle)
end
