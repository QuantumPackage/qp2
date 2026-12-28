
program casscf
  use qp_json, only: json_finalize
  implicit none
  BEGIN_DOC
! TODO : Put the documentation of the program here
  END_DOC
  character(len=32) :: casscf_status, casscf_reason
  integer :: json_status
  casscf_status = 'failed'
  casscf_reason = 'casscf_not_finished'
  call reorder_orbitals_for_casscf
!  no_vvvv_integrals = .True.
!  touch no_vvvv_integrals
  n_det_max_full = 500
  touch n_det_max_full
  if(small_active_space)then
   pt2_relative_error = 0.00001
  else
   thresh_scf = max(1.d-4,thresh_scf)
   pt2_relative_error = 0.04
  endif
  touch pt2_relative_error
  call run(casscf_status,casscf_reason)
  call json_finalize(casscf_status,casscf_reason,json_status)
end

subroutine run(status, reason)
 use sizet
  BEGIN_DOC
  ! CASSCF iterations. Each iteration calls run_stochastic_cipsi and
  ! then replaces the orbitals by NewOrbs (mo_label "MCSCF"). The
  ! convergence is decided by criterion_casscf: "energy" compares the
  ! change of the state-average energy with thresh_scf, "gradients"
  ! compares norm_grad_vec2 with thresh_scf, "e_pt2" compares the
  ! variation of the E+PT2 energies with thresh_casscf.
  END_DOC
  implicit none
  character(len=32), intent(out) :: status, reason
  integer                        :: json_status
  double precision               :: energy_old, energy, pt2_max_before,delta_E
  double precision               :: e_av, delta_E_istate
  logical                        :: converged,state_following_casscf_cipsi_save
  logical                        :: stop_requested, json_error
  character(len=32)              :: cipsi_status, cipsi_reason
  integer                        :: iteration,istate
  double precision, allocatable :: E_PT2(:), PT2(:), Ev(:), ept2_before(:)
  logical, external              :: qp_stop

  status = 'failed'
  reason = 'casscf_not_finished'
  stop_requested = .false.
  json_error = .false.
  call json_init('casscf')
  allocate(E_PT2(N_states), PT2(N_states), Ev(N_states), ept2_before(N_states))
  converged = .False.

  energy = 0.d0
  mo_label = "MCSCF"
  iteration = 1
  state_following_casscf_cipsi_save = state_following_casscf
  state_following_casscf = .True.
  touch state_following_casscf
  ept2_before = 0.d0
  if(small_active_space)then
   pt2_max = 1.d-10
   SOFT_TOUCH pt2_max
  else
   if(adaptive_pt2_max)then
    pt2_max = 0.005
    SOFT_TOUCH pt2_max
   endif
  endif
  do while (.not.converged)
    print*,'pt2_max = ',pt2_max
    call run_stochastic_cipsi_status(Ev,PT2,cipsi_status,cipsi_reason)
    if (cipsi_status == 'stopped') stop_requested = .true.
    if (cipsi_reason == 'json_transaction') json_error = .true.
!    if(act_mos_opt)then DOES NOT WORK
!     call run_orb_opt_trust_v2
!     call run_stochastic_cipsi(Ev,PT2)
!    endif
    if(.True.)then
     print*,'Ev,PT2',Ev(1),PT2(1)
     E_PT2(1:N_states) = Ev(1:N_states) + PT2(1:N_states)
     energy_old = energy
     energy = eone+etwo+ecore
     pt2_max_before = pt2_max
     e_av = 0.d0
     do istate=1,N_states
      e_av += state_average_weight(istate) * Ev(istate)
     enddo

     if (nMonoEx == 0) then
      print*,''
      print*,'CASSCF: nMonoEx = 0 (no inactive->virtual or active->virtual'
      print*,'excitations exist). Orbital optimization is not possible;'
      print*,'the orbitals are kept fixed and the CIPSI energy above is'
      print*,'the CASSCF energy.'
      ! Persist the (fixed) MOs: CIPSI saved the determinants group with
      ! mo_label "MCSCF", but without a save_mos the mo_basis label stays
      ! "Canonical" and the N_det provider's label check falls back to a
      ! 1-determinant reference wave function for every later program.
      call save_mos
      converged = .True.
     endif

     if (.not.converged) then
     call write_time(6)
     call write_int(6,iteration,'CAS-SCF iteration = ')
     call write_double(6,energy,'State-average CAS-SCF energy = ')
!!    if(n_states == 1)then
!!     call ezfio_get_casscf_cipsi_energy_pt2(E_PT2)
!!     call ezfio_get_casscf_cipsi_energy(PT2)
      do istate=1,N_states
       if(istate.gt.1)then
        delta_E_istate = E_PT2(istate)  - E_PT2(1)
       write(*,'(A6,I2,A18,F16.10)')'state ',istate,' Delta E+PT2    = ',delta_E_istate
       endif
       write(*,'(A6,I2,A18,F16.10)')'state ',istate,' E + PT2 energy = ',E_PT2(istate)
       write(*,'(A6,I2,A18,F16.10)')'state ',istate,'     PT2 energy = ',PT2(istate)
!!      call write_double(6,E_PT2(istate),'E + PT2 energy = ')
!!      call write_double(6,PT2(istate),'  PT2          = ')
      enddo
      call write_double(6,e_av,'State-average CAS-SCF energy bis = ')
      call write_double(6,pt2_max,' PT2_MAX       = ')
!!    endif

     print*,''
     call write_double(6,norm_grad_vec2,'Norm of gradients = ')
     call write_double(6,norm_grad_vec2_tab(1), '     Core-active  gradients = ')
     call write_double(6,norm_grad_vec2_tab(2), '     Core-virtual gradients = ')
     call write_double(6,norm_grad_vec2_tab(3), '   Active-virtual gradients = ')
     print*,''
     call write_double(6,energy_improvement, 'Predicted energy improvement = ')

     if(criterion_casscf == "energy")then
      converged = dabs(energy - energy_old) < thresh_scf
     else if (criterion_casscf == "gradients")then
      converged = norm_grad_vec2 < thresh_scf
     else if (criterion_casscf == "e_pt2")then
      delta_E = 0.d0
      do istate = 1, N_states
       delta_E += dabs(E_PT2(istate) - ept2_before(istate))
      enddo
      converged = dabs(delta_E) < thresh_casscf
     endif
     endif

     ! Publish the current values and the complete committed history in
     ! one transaction.  A failed transaction is aborted and the numerical
     ! iteration continues without a legacy partial JSON write.
     call casscf_json_iteration(iteration,e_av,Ev,E_PT2,PT2,norm_grad_vec2, &
         converged,json_status)
     if (json_status /= 0) json_error = .true.

     if(.not.converged)then
      ept2_before = E_PT2
      if(.not.small_active_space)then
       if(adaptive_pt2_max)then
        pt2_max = dabs(energy_improvement / (pt2_relative_error))
        pt2_max = min(pt2_max, pt2_max_before)
        if(n_act_orb.ge.n_big_act_orb)then
         pt2_max = max(pt2_max,pt2_min_casscf)
        endif
       endif
      endif
      print*,''
      call write_double(6,pt2_max, 'PT2_MAX for next iteration = ')

      mo_coef = NewOrbs
      mo_occ  = occnum
     endif
     if(.not.converged)then
      call save_mos
      call save_energy(Ev,PT2)
      iteration += 1
      if(norm_grad_vec2.gt.0.01d0)then
       N_det = N_states
      else
       N_det = max(N_det/8 ,N_states)
      endif
      psi_det = psi_det_sorted
      psi_coef = psi_coef_sorted
      read_wf = .True.
      call clear_mo_map
      SOFT_TOUCH mo_coef N_det psi_det psi_coef
      if(.not.small_active_space)then
       if(adaptive_pt2_max)then
         SOFT_TOUCH pt2_max
       endif
      endif
      if(iteration .gt. 3)then
       state_following_casscf = state_following_casscf_cipsi_save
       soft_touch state_following_casscf
      endif
     endif
     ! The current CASSCF generation has been committed.  Only now may a
     ! clean stop end the outer iteration loop.
     if (.not.stop_requested) stop_requested = qp_stop()
     if (stop_requested) exit
    endif

  enddo
  call save_energy(Ev,PT2)
  if(.True.)then
     integer(size_t) :: i
    print*,'Converged CASSCF '
    print*,'--------------------------'
    write(6,*) ' Occupation numbers of orbitals     Fock matrix diagonal'
    do i=1,mo_num
        write(6,*) i,occnum(i),mcscf_fock_diag_mo(i)
    end do
    print*,'--------------'
!
!     write(6,*)
!     write(6,*) ' the diagonal of the inactive effective Fock matrix '
!     write(6,'(5(i3,F12.5))') (i,Fipq(i,i),i=1,mo_num)
!     write(6,*)

 endif

  if (.not.stop_requested) stop_requested = qp_stop()
  if (stop_requested) then
    status = 'stopped'
    reason = 'qp_stop'
  else if (json_error) then
    status = 'failed'
    reason = 'json_transaction'
  else if (converged) then
    status = 'completed'
    reason = ''
  else
    status = 'failed'
    reason = 'casscf_not_converged'
  endif

end


subroutine casscf_json_iteration(iteration,e_av,Ev,E_PT2,PT2,norm_grad, &
    converged,istat)
  use qp_json, only: json_add, json_txn_begin, json_txn_commit, json_txn_abort
  implicit none
  BEGIN_DOC
  ! Publish one complete CASSCF iteration and its committed history in a
  ! single outer transaction.  Uncommitted rows are rolled back without
  ! changing the numerical iteration.
  END_DOC
  integer, intent(in) :: iteration
  double precision, intent(in) :: e_av, norm_grad
  double precision, intent(in) :: Ev(*), E_PT2(*), PT2(*)
  logical, intent(in) :: converged
  integer, intent(out) :: istat
  integer, save :: nst = 0, nh = 0
  integer, allocatable, save :: h_iteration(:), h_converged(:)
  double precision, allocatable, save :: h_energy(:), h_norm_grad(:), &
      h_state_energy(:), h_state_energy_pt2(:), h_state_pt2(:)
  integer :: n, json_status, abort_status

  n = N_states
  if (n < 1) then
    istat = -1
    return
  endif

  if (nst /= n) then
    if (allocated(h_iteration)) deallocate(h_iteration, h_converged, h_energy, &
        h_norm_grad, h_state_energy, h_state_energy_pt2, h_state_pt2)
    nh = 0
    nst = n
  endif
  if (.not.allocated(h_iteration)) then
    allocate(h_iteration(0), h_converged(0), h_energy(0), h_norm_grad(0), &
        h_state_energy(0), h_state_energy_pt2(0), h_state_pt2(0))
  endif

  nh = nh + 1
  h_iteration = [h_iteration(1:nh-1), iteration]
  h_energy = [h_energy(1:nh-1), e_av]
  h_norm_grad = [h_norm_grad(1:nh-1), norm_grad]
  h_converged = [h_converged(1:nh-1), merge(1,0,converged)]
  h_state_energy = [h_state_energy(1:(nh-1)*n), Ev(1:n)]
  h_state_energy_pt2 = [h_state_energy_pt2(1:(nh-1)*n), E_PT2(1:n)]
  h_state_pt2 = [h_state_pt2(1:(nh-1)*n), PT2(1:n)]

  call json_txn_begin(json_status)
  if (json_status /= 0) then
    nh = nh - 1
    istat = json_status
    return
  endif

  call json_add('/results/casscf/iteration', iteration)
  call json_add('/results/casscf/energy', e_av)
  call json_add('/results/casscf/states/energy', Ev(1:n))
  call json_add('/results/casscf/states/energy_pt2', E_PT2(1:n))
  call json_add('/results/casscf/states/pt2', PT2(1:n))
  call json_add('/results/casscf/norm_grad', norm_grad)
  call json_add('/results/casscf/converged', converged)
  call json_add('/results/casscf/history/shape', (/ n, nh /))
  call json_add('/results/casscf/history/iteration', h_iteration(1:nh))
  call json_add('/results/casscf/history/energy', h_energy(1:nh))
  call json_add('/results/casscf/history/norm_grad', h_norm_grad(1:nh))
  call json_add('/results/casscf/history/converged', h_converged(1:nh))
  call json_add('/results/casscf/history/states/energy', h_state_energy(1:nh*n))
  call json_add('/results/casscf/history/states/energy_pt2', &
      h_state_energy_pt2(1:nh*n))
  call json_add('/results/casscf/history/states/pt2', h_state_pt2(1:nh*n))

  ! The reader uses a zero-based history row for last_committed_row.
  call json_txn_commit('/results/casscf',nh-1,nh,converged,json_status)
  if (json_status /= 0) then
    istat = json_status
    call json_txn_abort(abort_status)
    nh = nh - 1
  else
    istat = 0
  endif
end subroutine casscf_json_iteration
