! ---

program tc_jastopt_eval

  BEGIN_DOC
  ! Evaluate the transcorrelated first-order (MP1) vector for a frozen Jastrow.
  !
  ! For a wavefunction EZFIO containing the singles+doubles determinant list
  ! (e.g. produced by `qp run cisd`), print and dump, for every determinant I,
  !   V_I0 = <Phi_I|H_TC|Phi_0>   and   h_II = <Phi_I|H_TC|Phi_I>
  ! plus the four compactness numbers of the tc-jastopt project:
  !   sigma2_ref = sum_{I/=0} V_I0^2
  !   ||Psi^(1)||^2 = sum_{I/=0} (V_I0 / (E00 - h_II))^2
  !   E^(2) = +sum_{I/=0} V_I0^2 / (E00 - h_II)     (E00 - h_II < 0 here)
  !   max_I |c_I|, #{|c_I| > eps}
  !
  ! The frozen-denominator variants are computed afterwards from the dump
  ! (see research/tc-jastopt/scripts/analyze.py), which allows re-using the
  ! gaps of the J=0 run: at J=0, H_TC = H, so those gaps are the bare ones.
  END_DOC

  implicit none

  my_grid_becke = .True.
  PROVIDE tc_grid1_a tc_grid1_r
  my_n_pt_r_grid = tc_grid1_r
  my_n_pt_a_grid = tc_grid1_a
  touch  my_grid_becke my_n_pt_r_grid my_n_pt_a_grid

  pruning = -1.d0
  touch pruning

  if(tc_integ_type .eq. "numeric") then
    my_extra_grid_becke  = .True.
    PROVIDE tc_grid2_a tc_grid2_r
    my_n_pt_r_extra_grid = tc_grid2_r
    my_n_pt_a_extra_grid = tc_grid2_a
    touch my_extra_grid_becke my_n_pt_r_extra_grid my_n_pt_a_extra_grid
  endif

  read_wf = .True.
  touch read_wf

  call run_tc_jastopt_eval()

end

! ---

subroutine run_tc_jastopt_eval()

  implicit none

  use bitmasks

  integer                      :: i, degree
  integer                      :: n_single, n_double, n_other
  integer                      :: n_eps3, n_eps4, n_eps5
  double precision             :: hmono, htwoe, hthree
  double precision             :: e00, hii, hij, delta, c
  double precision             :: e3_dup
  double precision             :: sigma2, psi1_sq, e2, cmax
  double precision             :: eps3, eps4, eps5
  double precision             :: time0, time1

  PROVIDE psi_det psi_coef N_det mo_bi_ortho_tc_one_e mo_bi_ortho_tc_two_e

  if((elec_alpha_num + elec_beta_num >= 3) .and. three_body_h_tc) then
    call provide_all_three_ints_bi_ortho()
  endif

  call htilde_mu_mat_opt_bi_ortho(HF_bitmask, HF_bitmask, N_int, hmono, htwoe, hthree, e00)

  ! Every DIAGONAL of htilde_mu_mat_opt_bi_ortho (slater_tc_opt_diag.irp.f)
  ! carries `+= noL_0e` on top of the brute-force three-electron Slater sum,
  ! which already equals noL_0e = <HF|-L|HF>. The three-electron zero-body
  ! term is therefore counted twice; remove the duplicate here.
  e3_dup = 0.d0
  if(three_body_h_tc .and. noL_standard) then
    PROVIDE noL_0e
    e3_dup = noL_0e
  endif
  e00 = e00 - e3_dup

  sigma2  = 0.d0
  psi1_sq = 0.d0
  e2      = 0.d0
  cmax    = 0.d0
  n_single = 0
  n_double = 0
  n_other  = 0
  n_eps3 = 0
  n_eps4 = 0
  n_eps5 = 0
  eps3 = 1.d-3
  eps4 = 1.d-4
  eps5 = 1.d-5

  open(unit = 20, file = 'tc_jastopt_V.tsv', form = 'formatted', status = 'unknown', action = 'write')
  write(20, '(A)') '# i  degree  V_I0  h_II'
  write(20, '(A,ES24.15)') '# e00  ', e00
  write(20, '(A,I0)')      '# n_det ', N_det

  call wall_time(time0)

  do i = 1, N_det
    call get_excitation_degree(HF_bitmask, psi_det(1,1,i), degree, N_int)
    call htilde_mu_mat_opt_bi_ortho(psi_det(1,1,i), HF_bitmask, N_int, hmono, htwoe, hthree, hij)
    if(degree == 0) then
      hii = e00
    else
      call htilde_mu_mat_opt_bi_ortho(psi_det(1,1,i), psi_det(1,1,i), N_int, hmono, htwoe, hthree, hii)
      hii = hii - e3_dup
    endif

    write(20, '(I8,1X,I2,2(1X,ES24.15))') i, degree, hij, hii

    if(degree == 0) cycle

    if(degree == 1) then
      n_single += 1
    else if(degree == 2) then
      n_double += 1
    else
      n_other += 1
    endif

    sigma2 += hij * hij
    delta   = e00 - hii
    if(dabs(delta) > 1.d-12) then
      c = hij / delta
      psi1_sq += c * c
      ! With c_I = V_I0 / Delta_I and Delta_I = E00 - h_II < 0 for every
      ! determinant here, E^(2) = sum_I V_I0 c_I = sum_I V_I0^2 / Delta_I < 0.
      e2      = e2 + c * hij
      if(dabs(c) > cmax) cmax = dabs(c)
      if(dabs(c) > eps3) then
        n_eps3 = n_eps3 + 1
      endif
      if(dabs(c) > eps4) then
        n_eps4 = n_eps4 + 1
      endif
      if(dabs(c) > eps5) then
        n_eps5 = n_eps5 + 1
      endif
    else
      print *, ' WARNING: quasi-degenerate determinant, |delta| < 1e-12 :', i, degree, hii
    endif
  enddo

  close(20)

  call wall_time(time1)

  print *, ''
  print *, '================ tc_jastopt_eval ================'
  print *, ' j2e_type        = ', j2e_type
  print *, ' tc_integ_type   = ', tc_integ_type
  print *, ' three_body_h_tc = ', three_body_h_tc
  if(three_body_h_tc) print *, ' core_tc_op      = ', core_tc_op
  print *, ' N_det           = ', N_det
  print *, '   single        = ', n_single
  print *, '   double        = ', n_double
  print *, '   other         = ', n_other
  print *, ' E00 (1-)        = ', e00
  print *, ' E_HF            = ', hf_energy
  print *, ' E00 - E_HF      = ', e00 - hf_energy
  print *, ' noL_0e removed  = ', e3_dup
  ! e00 already contains nuclear_repulsion (slater_tc_opt_diag.irp.f:120) and
  ! the duplicated noL_0e has been subtracted above: it is the total TC energy
  print *, ' E_TC (total)    = ', e00
  print *, ' sigma2_ref      = ', sigma2
  print *, ' ||Psi^(1)||^2   = ', psi1_sq
  print *, ' E^(2)           = ', e2
  print *, ' E_TC + E^(2)    = ', e00 + e2
  print *, ' max |c_I|       = ', cmax
  print *, ' #|c|>1e-3       = ', n_eps3
  print *, ' #|c|>1e-4       = ', n_eps4
  print *, ' #|c|>1e-5       = ', n_eps5
  print *, ' wall time (s)   = ', time1 - time0
  print *, '================================================='

end

! ---
