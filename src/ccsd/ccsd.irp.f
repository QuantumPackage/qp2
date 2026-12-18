program ccsd

  implicit none

  BEGIN_DOC
  ! CCSD program.
  ! A closed-shell reference runs the spatial-orbital code
  ! (run_ccsd_space_orb). An open-shell reference goes through
  ! run_ccsd_open_shell, which prints the (core, open, virtual)
  ! partition of the CC space and dispatches on the cc_open_shell
  ! |EZFIO| character: SPIN_ORBITAL (default) runs the spin-orbital
  ! code unchanged, PSA and SR run the guards of the spin-restricted
  ! spatial-orbital path and then abort until their driver exists.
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
  ! variant is entered. Their driver does not exist yet, so they abort
  ! instead of running another method.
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


subroutine run_ccsd_sr_space(method)

  implicit none

  BEGIN_DOC
  ! Entry point of the spin-restricted spatial-orbital CCSD (PSA or
  ! SR). Runs the guards of that path, prints the c and o blocks of
  ! the CC space and, until the driver of task T4 exists, aborts with
  ! a message naming the facet that is missing. It never falls
  ! through to another method.
  END_DOC

  character*(*), intent(in) :: method

  call check_cc_open_shell
  call print_cc_blocks
  call abort_cc_open_shell_not_implemented(trim(method))

end


subroutine check_cc_open_shell

  implicit none

  BEGIN_DOC
  ! Guards of the spin-restricted spatial-orbital CCSD (PSA, SR), and
  ! of that path only: the spin-orbital code accepts all of these
  ! references and must keep accepting them. They only read cheap
  ! quantities (the reference determinant, the partition counts and
  ! the Cholesky flag), so they abort before any two-electron
  ! integral is computed:
  ! 1) the reference must be a high-spin single determinant,
  ! 2) $n_{Oo}\le 3$: high-spin doublet, triplet or quartet, as in
  !    the active-orbital detection of CFour (osinic2.f),
  ! 3) do_mo_cholesky must be false: the spin-restricted
  !    spatial-orbital path has no Cholesky variant,
  ! 4) $n_V>0$: there must be a virtual orbital to correlate.
  END_DOC

  if (.not. cc_ref_is_high_spin) then
    write(*,'(A)') 'ERROR: the CC reference determinant (utils_cc/'
    write(*,'(A)') 'cc_ref) is not a high-spin single determinant: an'
    write(*,'(A)') 'orbital occupied in beta is empty in alpha, so the'
    write(*,'(A)') 'reference is not the M_S=S component of a'
    write(*,'(A)') 'high-spin state. A spin-restricted spatial-orbital'
    write(*,'(A)') 'CCSD (PSA, SR) is not defined for it. The'
    write(*,'(A)') 'spin-orbital path is:'
    write(*,'(A)') '  qp set utils_cc cc_open_shell SPIN_ORBITAL'
    call abort
  endif

  if (cc_nOo > 3) then
    write(*,'(A,I0,A)') 'ERROR: nOo=',cc_nOo,' singly occupied'
    write(*,'(A)') 'orbitals, beyond the quartet limit (nOo <= 3) of'
    write(*,'(A)') 'the spin-restricted spatial-orbital CCSD (PSA,'
    write(*,'(A)') 'SR); CFour detects doublet, triplet and quartet'
    write(*,'(A)') 'only. The spin-orbital path handles it:'
    write(*,'(A)') '  qp set utils_cc cc_open_shell SPIN_ORBITAL'
    call abort
  endif

  if (do_mo_cholesky) then
    write(*,'(A)') 'ERROR: do_mo_cholesky = .true. with an open-shell'
    write(*,'(A)') 'reference: the spin-restricted spatial-orbital'
    write(*,'(A)') 'CCSD (PSA, SR) has no Cholesky MO-integral'
    write(*,'(A)') 'variant, only the spin-orbital path has one. Set'
    write(*,'(A)') 'either'
    write(*,'(A)') '  qp set mo_two_e_ints do_mo_cholesky false'
    write(*,'(A)') 'or'
    write(*,'(A)') '  qp set utils_cc cc_open_shell SPIN_ORBITAL'
    call abort
  endif

  if (cc_nV <= 0) then
    write(*,'(A,I0,A)') 'ERROR: nV=',cc_nV,': no virtual orbital in'
    write(*,'(A)') 'the CC space, all the MOs are occupied or deleted.'
    write(*,'(A)') 'Nothing to correlate.'
    call abort
  endif

end


subroutine abort_cc_open_shell_not_implemented(method)

  implicit none

  BEGIN_DOC
  ! Aborts for a cc_open_shell value naming a spin-restricted
  ! spatial-orbital CCSD variant (PSA or SR) whose driver does not
  ! exist yet. It never falls through to another method.
  END_DOC

  character*(*), intent(in) :: method

  write(*,'(A)') 'ERROR: cc_open_shell = '//trim(method)// &
      ' is not implemented yet.'
  write(*,'(A)') 'The spin-restricted spatial-orbital driver'
  write(*,'(A)') '(src/ccsd/ccsd_sr_space_sub.irp.f) does not exist yet,'
  write(*,'(A)') 'and this program never falls back to another method.'
  write(*,'(A)') 'Use the spin-orbital path meanwhile:'
  write(*,'(A)') '  qp set utils_cc cc_open_shell SPIN_ORBITAL'
  call abort

end
