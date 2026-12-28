program ks_scf
  BEGIN_DOC
! Produce `Kohn_Sham` MO orbital
! output: mo_basis.mo_num mo_basis.mo_label mo_basis.ao_md5 mo_basis.mo_coef mo_basis.mo_occ
! output: kohn_sham.energy
! optional: mo_basis.mo_coef
  END_DOC

  io_mo_one_e_integrals = "None"
  touch io_mo_one_e_integrals
  io_ao_one_e_integrals = "None"
  touch io_ao_one_e_integrals
  density_for_dft ="KS"
  touch density_for_dft
  print*, '**************************'
  print*, 'mu_erf_dft = ',mu_erf_dft
  print*, '**************************'
  call check_coherence_functional
  call create_guess
  call orthonormalize_mos
  call run
end

subroutine check_coherence_functional
  BEGIN_DOC
  ! ks_scf start-up check: stop with a diagnostic if
  ! exchange_functional or correlation_functional names a
  ! range-separated functional, that is, contains the substring
  ! "sr" (the in-tree range-separated functionals are sr_lda and
  ! sr_pbe). The regular KS program builds the full-range Coulomb
  ! operator, so a short-range functional would be combined with
  ! the wrong electron-electron interaction. The null functional
  ! (none) is allowed.
  ! The range-separated twin kohn_sham_rs/rs_ks_scf.irp.f performs
  ! the opposite check.
  END_DOC
 implicit none
 integer :: ifound_x,ifound_c
 ifound_x = index(exchange_functional,"sr")
 ifound_c = index(correlation_functional,"sr")

 if(ifound_x .ne.0 .or. ifound_c .ne. 0)then
  print*,'YOU ARE USING THE KS_SCF PROGRAM THAT USES FULL-RANGE FUNCTIONALS BUT YOUR INPUT KEYWORD FOR'
  print*,'exchange_functional is ',exchange_functional
  print*,'correlation_functional is ',correlation_functional
  print*,'CHANGE THE exchange_functional and correlation_functional keywords to full-range functionals'
  print*,'or switch to the RS_KS_SCF program that uses range separated functionals'
  stop 1
 endif

end



subroutine create_guess
  use sizet
  implicit none
  BEGIN_DOC
!   Create a MO guess if no MOs are present in the EZFIO directory
  END_DOC
  logical                        :: exists
  PROVIDE ezfio_filename
  call ezfio_has_mo_basis_mo_coef(exists)
  if (.not.exists) then
    if (mo_guess_type == "HCore") then
      mo_coef = ao_ortho_lowdin_coef
      TOUCH mo_coef
      mo_label = 'Guess'
      call mo_as_eigvectors_of_mo_matrix( &
         mo_one_e_integrals, int(size(mo_one_e_integrals,1),size_t), &
         int(size(mo_one_e_integrals,2),size_t), mo_label, 1, .false.)
      SOFT_TOUCH mo_coef mo_label
    else if (mo_guess_type == "Huckel") then
      call huckel_guess
    else
      print *,  'Unrecognized MO guess type : '//mo_guess_type
      stop 1
    endif
  endif
end

subroutine run

  BEGIN_DOC
!   Run SCF calculation
  END_DOC

  use bitmasks
  use sizet
  use qp_json, only: json_add, json_finalize
  implicit none

  double precision               :: EHF
  integer                        :: json_status
  character(len=16)              :: scf_status, scf_reason

  call json_init('ks_scf')

  EHF = KS_energy

  mo_label = "Orthonormalized"

! Choose SCF algorithm

  call Roothaan_Hall_SCF(scf_status, scf_reason)

  call json_add('/results/ks/one_e_energy', one_e_energy)
  call json_add('/results/ks/two_e_energy', two_e_energy)
  call json_add('/results/ks/exchange_dft', e_exchange_dft)
  call json_add('/results/ks/correlation_dft', e_correlation_dft)

  call pg_print_mo_energies(Fock_matrix_diag_mo, int(mo_num, size_t))
  call pg_report_mo_symmetry()
  call json_finalize(scf_status, scf_reason, json_status)
end


