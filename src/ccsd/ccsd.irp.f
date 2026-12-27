program ccsd

  implicit none

  BEGIN_DOC
  ! CCSD program.
  ! A closed-shell reference runs the spatial-orbital code
  ! (run_ccsd_space_orb). An open-shell reference goes through
  ! run_ccsd_open_shell, which prints the (core, open, virtual)
  ! partition of the CC space and dispatches on the cc_open_shell
  ! |EZFIO| character: SPIN_ORBITAL (default) runs the spin-orbital
  ! code unchanged. SR runs the spin-adapted doublet driver; PSA retains
  ! its explicit not-implemented guard.
  END_DOC

  read_wf = .True.
  touch read_wf

  if (.not. cc_ref_is_open_shell) then
    call run_ccsd_space_orb
  else
    call run_ccsd_open_shell
  endif

end


subroutine run_ccsd_open_shell

  implicit none

  BEGIN_DOC
  ! Open-shell branch of the CCSD program. Prints the (core, open,
  ! virtual) partition of the CC space (print_cc_partition) and
  ! dispatches on cc_open_shell:
  ! SPIN_ORBITAL, the default, runs the spin-orbital code that has
  ! always been used for open shells -- unchanged, with no guard, so
  ! that its numbers and its accepted inputs do not move;
  ! PSA and SR name the spin-restricted spatial-orbital variants:
  ! they are the only ones that need the high-spin reference, the
  ! nOo<=3 and the no-Cholesky guards (check_cc_open_shell), which
  ! therefore run here, after the method is known and before the
  ! variant is entered. SR then enters its doublet driver; PSA stops
  ! with an explicit not-implemented message.
  END_DOC

  call print_cc_partition

  if (trim(cc_open_shell) == 'SPIN_ORBITAL') then
    call run_ccsd_spin_orb
  else if (trim(cc_open_shell) == 'PSA') then
    call run_ccsd_sr_space(trim(cc_open_shell))
  else if (trim(cc_open_shell) == 'SR') then
    call run_ccsd_sr_space(trim(cc_open_shell))
  else
    write(*,'(A)') 'ERROR: unknown value of the EZFIO parameter'
    write(*,'(A)') 'utils_cc/cc_open_shell:'
    write(*,'(A)') '  '//trim(cc_open_shell)
    write(*,'(A)') 'Allowed values: SPIN_ORBITAL, PSA, SR.'
    call abort
  endif

end


subroutine abort_cc_open_shell_not_implemented(method)

  implicit none

  BEGIN_DOC
  ! Aborts for a spin-restricted spatial-orbital CCSD variant whose
  ! driver is not implemented yet. It never falls through to another
  ! method.
  END_DOC

  character*(*), intent(in) :: method

  write(*,'(A)') 'ERROR: cc_open_shell = '//trim(method)// &
      ' is not implemented yet.'
  write(*,'(A)') 'This spin-restricted spatial-orbital variant is not'
  write(*,'(A)') 'implemented yet, and this program never falls back to'
  write(*,'(A)') 'another method.'
  write(*,'(A)') 'Use the spin-orbital path meanwhile:'
  write(*,'(A)') '  qp set utils_cc cc_open_shell SPIN_ORBITAL'
  call abort

end
