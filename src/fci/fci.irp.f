program fci
  use qp_json, only: json_finalize
  implicit none
  BEGIN_DOC
  ! Selected Full Configuration Interaction with stochastic selection
  ! and PT2.
  !
  ! This program performs a |CIPSI|-like selected |CI| using a
  ! stochastic scheme for both the selection of the important Slater
  ! determinants and the computation of the |PT2| correction. This
  ! |CIPSI|-like algorithm will be performed for the lowest states of
  ! the variational space (see :option:`determinants n_states`). The
  ! |FCI| program will stop when reaching at least one the two following
  ! conditions:
  !
  ! * number of Slater determinants > :option:`determinants n_det_max`
  ! * abs(|PT2|) less than :option:`perturbation pt2_max`
  !
  ! The following other options can be of interest:
  !
  ! :option:`determinants read_wf`
  !   When set to |false|, the program starts with a ROHF-like Slater
  !   determinant as a guess wave function. When set to |true|, the
  !   program starts with the wave function(s) stored in the |EZFIO|
  !   directory as guess wave function(s).
  !
  ! :option:`determinants s2_eig`
  !   When set to |true|, the selection will systematically add all the
  !   necessary Slater determinants in order to have a pure spin wave
  !   function with an |S^2| value corresponding to
  !   :option:`determinants expected_s2`.
  !
  ! For excited states calculations, it is recommended to start with
  ! :ref:`cis` or :ref:`cisd` guess wave functions, eventually in
  ! a restricted set of |MOs|, and to set :option:`determinants s2_eig`
  ! to |true|.
  !
  END_DOC

  call json_init('fci')

  PROVIDE all_mo_integrals
  PROVIDE psi_det psi_coef

  double precision, allocatable :: Ev(:),PT2(:)
  character(len=32) :: cipsi_status, cipsi_reason
  integer :: json_status
  allocate(Ev(N_states), PT2(N_states))
  cipsi_status = 'failed'
  cipsi_reason = 'cipsi_not_finished'
  if (do_pt2) then
    call run_stochastic_cipsi_status(Ev,PT2,cipsi_status,cipsi_reason)
  else
    call run_cipsi_status(cipsi_status,cipsi_reason)
  endif

  ! run_*_cipsi has already saved the vector as diagonalized; zero the
  ! symmetry-forbidden roundoff and save once more, then report.
  call pg_zero_state_irreps()
  call save_wavefunction
  call pg_print_state_irreps(psi_energy_with_nucl_rep, psi_s2)
  call json_finalize(cipsi_status, cipsi_reason, json_status)

end
