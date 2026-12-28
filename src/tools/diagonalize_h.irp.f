program diagonalize_h
 implicit none
 BEGIN_DOC
! Program that extracts the :option:`determinants n_states` lowest
! states of the Hamiltonian within the set of Slater determinants stored
! in the |EZFIO| directory.
!
! If :option:`determinants s2_eig` = |true|, it will retain only states
! which correspond to the desired value of
! :option:`determinants expected_s2`.
!
 END_DOC
 read_wf = .True.
 touch read_wf
 call json_init('diagonalize_h')
 call routine
end

subroutine routine
 use sizet
 use qp_json, only: json_finalize
 implicit none
 BEGIN_DOC
 ! Replaces the coefficients of the CI states by the eigenstates
 ! of the CI matrix (diagonalize_CI), saves the resulting
 ! N_states wave functions into the |EZFIO| directory and prints
 ! the molecular properties of the states.
 END_DOC
 integer :: json_status
 logical :: ci_ok
 logical, external :: qp_stop
 character(len=32) :: diagonalize_status, diagonalize_reason

 call diagonalize_CI
 ci_ok = CI_converged
 print*,'N_det = ',N_det
  call save_wavefunction_general(N_det, N_states, psi_det_sorted, &
                                int(size(psi_coef_sorted,1),size_t), &
                                psi_coef_sorted)
 call print_mol_properties

 if (qp_stop()) then
   diagonalize_status = 'stopped'
   diagonalize_reason = 'qp_stop'
 else if (ci_ok) then
   diagonalize_status = 'completed'
   diagonalize_reason = ''
 else
   diagonalize_status = 'failed'
   diagonalize_reason = 'diagonalize_h_not_converged'
 endif
 call json_finalize(diagonalize_status, diagonalize_reason, json_status)
 if (json_status /= 0) then
   write(6,'(A,I0)') 'diagonalize_h: JSON finalization failed, status=', &
        json_status
   stop 1
 endif
end
