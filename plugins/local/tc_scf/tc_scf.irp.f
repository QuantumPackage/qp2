! ---

program tc_scf

  BEGIN_DOC
  ! TODO : Put the documentation of the program here
  END_DOC

  implicit none

  my_grid_becke = .True.
  PROVIDE tc_grid1_a tc_grid1_r
  my_n_pt_r_grid = tc_grid1_r
  my_n_pt_a_grid = tc_grid1_a
  touch my_grid_becke my_n_pt_r_grid my_n_pt_a_grid

  pruning = -1.d0
  touch pruning
  call write_int(6, my_n_pt_r_grid, 'radial  external grid over')
  call write_int(6, my_n_pt_a_grid, 'angular external grid over')

  if(tc_integ_type .eq. "numeric") then
    my_extra_grid_becke  = .True.
    PROVIDE tc_grid2_a tc_grid2_r
    my_n_pt_r_extra_grid = tc_grid2_r
    my_n_pt_a_extra_grid = tc_grid2_a
    touch my_extra_grid_becke my_n_pt_r_extra_grid my_n_pt_a_extra_grid

    call write_int(6, my_n_pt_r_extra_grid, 'radial  internal grid over')
    call write_int(6, my_n_pt_a_extra_grid, 'angular internal grid over')
  endif

  call main()

end

! ---

subroutine main()

  use qp_json, only: json_finalize
  implicit none

  integer :: i, json_status
  logical :: good_angles
  character(len=16) :: tc_scf_status, tc_scf_reason

  print *, ' TC-SCF with: '
  print *, ' j2e_type   = ', j2e_type
  print *, ' j1e_type   = ', j1e_type
  print *, ' env_type   = ', env_type
  print *, ' core_tc_op = ',core_tc_op
  print *, ' three-e term in TC-SCF (tc_scf_three_e) = ', tc_scf_three_e
  call check_tc_three_e_keywords()

  call json_init('tc_scf')

  call rh_tcscf_diis(tc_scf_status, tc_scf_reason)

  PROVIDE Fock_matrix_tc_diag_mo_tot
  print*, ' Eigenvalues:' 
  do i = 1, mo_num
    print*, i, Fock_matrix_tc_diag_mo_tot(i)
  enddo

  if(minimize_lr_angles) then
   call minimize_tc_orb_angles()
  endif
  call print_energy_and_mos(good_angles)
  call json_finalize(tc_scf_status, tc_scf_reason, json_status)


end

! ---

subroutine create_guess()

  use sizet
  implicit none
  logical :: exists

  PROVIDE ezfio_filename
  !call ezfio_has_mo_basis_mo_coef(exists)
  exists = .false.

  if(.not.exists) then
    mo_label = 'Guess'
    if(mo_guess_type == "HCore") then
      mo_coef = ao_ortho_lowdin_coef
      call restore_symmetry(int(ao_num,size_t), int(mo_num,size_t), &
         mo_coef, int(size(mo_coef,1),size_t), 1.d-10)
      TOUCH mo_coef
      call mo_as_eigvectors_of_mo_matrix(mo_one_e_integrals, &
         int(size(mo_one_e_integrals,1),size_t), &
         int(size(mo_one_e_integrals,2),size_t), mo_label, 1, .false.)
      call restore_symmetry(int(ao_num,size_t), int(mo_num,size_t), &
         mo_coef, int(size(mo_coef,1),size_t), 1.d-10)
      SOFT_TOUCH mo_coef
    elseif (mo_guess_type == "Huckel") then
      call huckel_guess
    else
      print *,  'Unrecognized MO guess type : '//mo_guess_type
      stop 1
    endif
    SOFT_TOUCH mo_label
  endif

end

! ---

