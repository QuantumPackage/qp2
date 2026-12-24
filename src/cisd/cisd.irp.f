program cisd
  implicit none
  BEGIN_DOC
  ! Configuration Interaction with Single and Double excitations.
  !
  ! This program takes a reference Slater determinant of ROHF-like occupancy,
  !
  ! and performs all single and double excitations on top of it, disregarding
  ! spatial symmetry and compute the "n_states" lowest eigenstates of that CI
  ! matrix (see :option:`determinants n_states`).
  !
  ! This program can be useful in many cases:
  !
  ! * **Ground state calculation**: if even after a :c:func:`cis` calculation, natural
  !   orbitals (see :c:func:`save_natorb`) and then :c:func:`scf` optimization, you are not sure to have the lowest scf
  !   solution,
  !   do the same strategy with the :c:func:`cisd` executable instead of the :c:func:`cis` exectuable to generate the natural
  !   orbitals as a guess for the :c:func:`scf`.
  !
  !
  !
  ! * **Excited states calculations**: the lowest excited states are much likely to
  !   be dominanted by single- or double-excitations.
  !   Therefore, running a :c:func:`cisd` will save the "n_states" lowest states within
  !   the CISD space
  !   in the |EZFIO| directory, which can afterward be used as guess wave functions
  !   for a further multi-state fci calculation if you specify "read_wf" = True
  !   before running the fci executable (see :option:`determinants read_wf`).
  !   Also, if you specify "s2_eig" = True, the cisd will only retain states
  !   having the good value :math:`S^2` value
  !   (see :option:`determinants expected_s2` and :option:`determinants s2_eig`).
  !   If "s2_eig" = False, it will take the lowest n_states, whatever
  !   multiplicity they are.
  !
  !
  !
  !   Note: if you would like to discard some orbitals, use
  !   :ref:`qp_set_mo_class` to specify:
  !
  !   * "core" orbitals which will be always doubly occupied
  !
  !   * "act" orbitals where an electron can be either excited from or to
  !
  !   * "del" orbitals which will be never occupied
  !
  END_DOC
  PROVIDE N_states
  read_wf = .False.
  SOFT_TOUCH read_wf
  call run
end

subroutine run
  use qp_json, only: json_finalize
  implicit none
  BEGIN_DOC
  ! Builds the CISD space (H_apply_cisd, or H_apply_cisd_sym when
  ! pseudo_sym), diagonalizes the CI matrix (CI_eigenvectors
  ! provider), saves wave functions and energies in the |EZFIO|
  ! file, and prints the state and excitation energies; with 4+
  ! electrons it also prints the "CISD+Q" energies cisdq(i).
  ! cisdq(i) is the Davidson correction (CISD+Q(Davidson)):
  ! CI_energy(i) + (CI_energy(i) - <D_k|H|D_k>) * (1 - c_k^2), k
  ! the dominant determinant; it estimates the missing
  ! disconnected-quadruples contribution (Jensen, Introduction to
  ! Computational Chemistry, 2nd ed., sec. 4.10, eq. (4.70)).
  END_DOC
  integer                        :: i,k
  integer                        :: json_status
  logical                        :: ci_ok
  logical, external              :: qp_stop
  character(len=32)              :: cisd_status, cisd_reason
  double precision               :: cisdq(N_states), delta_e
  double precision,external      :: diag_h_mat_elem

  call json_init('cisd')

  if(pseudo_sym)then
   call H_apply_cisd_sym
  else
   call H_apply_cisd
  endif
  ci_ok = CI_converged
  psi_coef = ci_eigenvectors
  SOFT_TOUCH psi_coef
  call save_wavefunction_truncated(save_threshold)
  call ezfio_set_cisd_energy(CI_energy)
  ! Replace the symmetry-forbidden roundoff by exact zeros and save again,
  ! so the EZFIO vector is exact; the state report at the end describes
  ! the cleaned vector.
  call pg_zero_state_irreps()
  SOFT_TOUCH psi_coef
  call save_wavefunction_truncated(save_threshold)

  do i = 1,N_states
    k = maxloc(dabs(psi_coef_sorted(1:N_det,i)),dim=1)
    ! delta_E: energy of state i minus the diagonal H element of k
    delta_E  = CI_electronic_energy(i) - diag_h_mat_elem(psi_det_sorted(1,1,k),N_int)
    if (elec_alpha_num + elec_beta_num >= 4) then
      cisdq(i) = CI_energy(i) + delta_E * (1.d0 - psi_coef_sorted(k,i)**2)
    endif
  enddo
  print *,  'N_det = ', N_det
  print*,''
  print*,'******************************'
  print *,  'CISD Energies'
  do i = 1,N_states
    print *,  i, CI_energy(i)
  enddo
  if (elec_alpha_num + elec_beta_num >= 4) then
    print*,''
    print*,'******************************'
    print *,  'CISD+Q Energies'
    do i = 1,N_states
      print *,  i, cisdq(i)
    enddo
  endif
  if (N_states > 1) then
    if (elec_alpha_num + elec_beta_num >= 4) then
      print*,''
      print*,'******************************'
      print*,'Excitation energies (au)    (CISD+Q)'
      do i = 2, N_states
        print*, i ,CI_energy(i) - CI_energy(1), cisdq(i) - cisdq(1)
      enddo
      print*,''
      print*,'******************************'
      print*,'Excitation energies (eV)    (CISD+Q)'
      do i = 2, N_states
        print*, i ,(CI_energy(i) - CI_energy(1)) * ha_to_ev, &
          (cisdq(i) - cisdq(1)) * ha_to_ev
      enddo
    else
      print*,''
      print*,'******************************'
      print*,'Excitation energies (au)    (CISD)'
      do i = 2, N_states
        print*, i ,CI_energy(i) - CI_energy(1)
      enddo
      print*,''
      print*,'******************************'
      print*,'Excitation energies (eV)    (CISD)'
      do i = 2, N_states
        print*, i ,(CI_energy(i) - CI_energy(1)) * ha_to_ev
      enddo
    endif
  endif

  call pg_print_state_irreps(CI_energy, CI_s2)

  if (qp_stop()) then
    cisd_status = 'stopped'
    cisd_reason = 'qp_stop'
  else if (ci_ok) then
    cisd_status = 'completed'
    cisd_reason = ''
  else
    cisd_status = 'failed'
    cisd_reason = 'cisd_not_converged'
  endif
  call json_finalize(cisd_status, cisd_reason, json_status)

end
