! ---

BEGIN_PROVIDER [logical, tc_scf_three_e]

  BEGIN_DOC
  ! If |true|, the three-electron term of the TC Hamiltonian is part of
  ! the functional made stationary by TC-SCF, i.e. both of the energy
  ! (TC_HF_three_e_energy = noL_0e) and of the Fock matrix (fock_3e_mo).
  !
  ! It is the case whenever the Hamiltonian used afterwards contains it,
  ! explicitly (three_body_h_tc) or through normal ordering
  ! (noL_standard): for a single determinant both give the same energy,
  ! so the same orbitals.
  END_DOC

  implicit none

  tc_scf_three_e = three_body_h_tc .or. noL_standard

END_PROVIDER


 BEGIN_PROVIDER [double precision, TC_HF_energy        ]
&BEGIN_PROVIDER [double precision, TC_HF_one_e_energy  ]
&BEGIN_PROVIDER [double precision, TC_HF_two_e_energy  ]
&BEGIN_PROVIDER [double precision, TC_HF_three_e_energy]

  BEGIN_DOC
  ! TC Hartree-Fock energy containing the nuclear repulsion, and its one- and two-body components.
  END_DOC

  implicit none
  integer          :: i, j
  double precision :: t0, t1

  PROVIDE mo_l_coef mo_r_coef
  PROVIDE two_e_tc_integral_alpha two_e_tc_integral_beta

  TC_HF_energy = nuclear_repulsion
  TC_HF_one_e_energy = 0.d0
  TC_HF_two_e_energy = 0.d0

  do j = 1, ao_num
    do i = 1, ao_num
      TC_HF_two_e_energy += 0.5d0 * ( two_e_tc_integral_alpha(i,j) * TCSCF_density_matrix_ao_alpha(i,j) &
                                    + two_e_tc_integral_beta (i,j) * TCSCF_density_matrix_ao_beta (i,j) )
      TC_HF_one_e_energy += ao_one_e_integrals_tc_tot(i,j) &
                          * (TCSCF_density_matrix_ao_alpha(i,j) + TCSCF_density_matrix_ao_beta (i,j) )
    enddo
  enddo
  if(core_tc_op)then
   do j = 1, ao_num
    do i = 1, ao_num
     ! core-core
     TC_HF_two_e_energy += 0.5d0 * ao_two_e_core_integral(i,j) * TCSCF_bi_ort_core_dm_ao(i,j)
     ! core-valence
     TC_HF_two_e_energy += ao_two_e_valence_integral_alpha(i,j) * 0.5d0 * TCSCF_bi_ort_core_dm_ao(i,j)
     TC_HF_two_e_energy += ao_two_e_valence_integral_beta(i,j) * 0.5d0 * TCSCF_bi_ort_core_dm_ao(i,j)
     TC_HF_one_e_energy += ao_one_e_integrals_tc_tot(i,j) * TCSCF_bi_ort_core_dm_ao(i,j)
    enddo
   enddo
  endif

  if(tc_scf_three_e) then
    TC_HF_three_e_energy = noL_0e
  else
    TC_HF_three_e_energy = 0.d0
  endif

  TC_HF_energy += TC_HF_one_e_energy + TC_HF_two_e_energy + TC_HF_three_e_energy

END_PROVIDER

! ---

