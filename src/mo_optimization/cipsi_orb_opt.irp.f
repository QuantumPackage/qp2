program cipsi_orb_opt
  use qp_json, only: json_finalize
  implicit none
  
  BEGIN_DOC
  ! Full orbital optimization in which the wave function grows as the
  ! optimization proceeds. Sets read_wf so that the wave function is
  ! read from the EZFIO file, then calls run_optimization_mos_CIPSI,
  ! which alternates stochastic CIPSI steps and orbital optimizations,
  ! doubling N_det_max after each cycle, until the wave function
  ! contains more than n_det_max_opt determinants.
  END_DOC
  character(len=32) :: mo_status, mo_reason
  integer :: json_status
  mo_status = 'failed'
  mo_reason = 'mo_opt_not_finished'
  read_wf = .true. ! must be True for the orbital optimization !!!
  TOUCH read_wf 
  call json_init('cipsi_orb_opt')
  call run_optimization_mos_CIPSI(mo_status,mo_reason)
  call json_finalize(mo_status,mo_reason,json_status)

end

