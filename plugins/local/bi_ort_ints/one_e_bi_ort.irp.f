
! ---

BEGIN_PROVIDER [double precision, ao_one_e_integrals_tc_tot, (ao_num,ao_num)]

  implicit none
  integer :: i, j

  ao_one_e_integrals_tc_tot = ao_one_e_integrals

END_PROVIDER

! ---

subroutine check_tc_three_e_keywords()

  BEGIN_DOC
  ! Stop if three_body_h_tc and noL_standard are both true: the
  ! three-electron term would then enter the TC Hamiltonian twice,
  ! explicitly and through its normal-ordered parts noL_0e, noL_1e and
  ! noL_2e.
  END_DOC

  implicit none

  if(three_body_h_tc .and. noL_standard) then
    print *, ' Error: three_body_h_tc and noL_standard are both true.'
    print *, ' The three-electron term would be counted twice.'
    print *, ' Set one of them to false.'
    stop 1
  endif

end

! ---

BEGIN_PROVIDER [double precision, mo_bi_ortho_tc_one_e, (mo_num, mo_num)]

  BEGIN_DOC
  !
  ! mo_bi_ortho_tc_one_e(k,i) = <MO^L_k | h_c | MO^R_i>
  !
  END_DOC

  implicit none
 
  call check_tc_three_e_keywords()

  call ao_to_mo_bi_ortho(ao_one_e_integrals_tc_tot, ao_num, mo_bi_ortho_tc_one_e, mo_num)

  if(noL_standard) then
    PROVIDE noL_1e
    mo_bi_ortho_tc_one_e = mo_bi_ortho_tc_one_e + noL_1e
  endif
  

END_PROVIDER 

! ---

 BEGIN_PROVIDER [double precision, mo_bi_orth_bipole_x , (mo_num,mo_num)]
&BEGIN_PROVIDER [double precision, mo_bi_orth_bipole_y , (mo_num,mo_num)]
&BEGIN_PROVIDER [double precision, mo_bi_orth_bipole_z , (mo_num,mo_num)]

  BEGIN_DOC
  ! array of the integrals of Left MO_i * x Right MO_j
  ! array of the integrals of Left MO_i * y Right MO_j
  ! array of the integrals of Left MO_i * z Right MO_j
  END_DOC
 
  implicit none

  call ao_to_mo_bi_ortho(                                                     &
      ao_dipole_x,                                                   &
      size(ao_dipole_x,1),                                           &
      mo_bi_orth_bipole_x,                                                   &
      size(mo_bi_orth_bipole_x,1)                                            &
      )
  call ao_to_mo_bi_ortho(                                                     &
      ao_dipole_y,                                                   &
      size(ao_dipole_y,1),                                           &
      mo_bi_orth_bipole_y,                                                   &
      size(mo_bi_orth_bipole_y,1)                                            &
      )
  call ao_to_mo_bi_ortho(                                                     &
      ao_dipole_z,                                                   &
      size(ao_dipole_z,1),                                           &
      mo_bi_orth_bipole_z,                                                   &
      size(mo_bi_orth_bipole_z,1)                                            &
      )

END_PROVIDER

