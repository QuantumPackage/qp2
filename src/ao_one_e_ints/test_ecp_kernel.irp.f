program test_ecp_kernel

  implicit none

  BEGIN_DOC
  ! Unit checks of the factored ECP kernel: $s_\lambda = i_\lambda(z) e^{-z}$
  ! and the $G^{lm}_{\lambda\mu p}$ table of $module\ ecp\_integrals$.
  !
  ! Every line is machine readable:
  !
  !     INFO <key> <value>   configuration and measured maxima
  !     FAIL <check> <detail>   one per failed check
  !
  ! and the program exits with status 1 when any check failed, so a bats
  ! file can assert a zero exit status. `FAIL` lines start at column 1 on
  ! purpose: the acceptance check counts `^FAIL`.
  !
  ! After the checks it ALWAYS prints the three matrices of the EZFIO in
  ! use as
  !
  !     ECPL  i j value
  !     ECPNL i j value
  !     ECP   i j value
  !
  ! in `test_ecp`'s exact field widths, so that ONE invocation under the
  ! standard calling convention -- `qp_run test_ecp_kernel <ezfio>` -- is
  ! both the self-check and the golden diff of acceptance B. There is no
  ! output mode: under `qp_run <prog> <ezfio>` the first command-line
  ! argument IS the EZFIO directory, so a mode keyed on argv(1) is
  ! unreachable by construction (an earlier version of this program had
  ! exactly that defect: `qp_run test_ecp_kernel dump` made the EZFIO
  ! layer read the directory named `dump` and die, and a direct binary
  ! call with `dump` printed no tagged line at all). The rule: a
  ! conditional output mode in a QP program may key on an EZFIO keyword
  ! or on the environment, never on argv.
  !
  ! The one optional diagnostic keys on the ENVIRONMENT: with
  ! `ECP_GOLDEN=<file>` exported, the tagged run also compares its two
  ! matrices with that golden fixture and prints the classification table
  ! of the spec's task 6 -- the worst 20 elements, each with |d| next to
  ! 2 alpha |A'-C| and alpha A'^2 and the AO / centre indices. It only
  ! ADDS `INFO` lines, so a diff never sees it.
  !
  ! The Lebedev rule comes from the utils providers
  ! ($theta\_/phi\_/weights\_angular\_integration\_lebedev$, in degrees),
  ! raised from the DFT default (degree 15) to degree 21 = 170 points,
  ! which covers $gdeg = 18$ (cu) and $20$ (i). Nothing else in the tree
  ! reads that degree.
  !
  ! $G$ itself is analytic (the moved legacy $bigI$), so it has no degree
  ! limit; the rule only serves the independent quadrature check, which
  ! skips the entries above its degree and reports how far it reached.
  ! The legacy $bigI$ is compared entry by entry as well, which is the
  ! real check of the move and is the only one that can reach
  ! $|p|+l+\lambda > 21$. That comparison exists only while
  ! $pseudopot.f90$ is in the tree (task 5 deletes it).
  END_DOC

  integer :: nfail

  nfail = 0
  ! The grid degree has to be raised before the grid providers are first
  ! provided, hence a scope of its own with nothing else in it.
  call ecp_set_lebedev_21
  call ecp_kernel_run(nfail)
  ! ONE output path, no mode: the checks above (their `INFO` and `FAIL`
  ! lines, and the timings, which are printed before this), then always
  ! the three tagged matrices of the EZFIO in use, in `test_ecp`'s exact
  ! field widths. So `qp_run test_ecp_kernel <ezfio>` is at once the
  ! self-check and the acceptance-B golden diff, with no second calling
  ! convention to get wrong.
  call ecp_tagged_dump
  if (nfail /= 0) then
    stop 1
  endif

end program test_ecp_kernel


subroutine ecp_set_lebedev_21

  implicit none

  BEGIN_DOC
  ! Raise the Lebedev rule from the DFT default (degree 15, 86 points) to
  ! degree 21 (170 points).
  !
  ! $degree\_max\_integration\_lebedev$ is a provider with a hard coded
  ! value, so it is assigned here and then $TOUCH$ed: TOUCH is the IRPF90
  ! idiom for a value assigned by hand outside its provider. It flags the
  ! dependents ($n\_points\_integration\_angular\_lebedev$ and the three
  ! grid arrays) stale and marks the touched entity built, so the
  ! dependents rebuild at degree 21 and no later provide resets it to 15.
  ! `git grep degree_max_integration_lebedev src/` finds no other reader,
  ! so this cannot change another module's behaviour.
  END_DOC

  degree_max_integration_lebedev = 21
  TOUCH degree_max_integration_lebedev

end subroutine ecp_set_lebedev_21


subroutine ecp_grid_from_utils(nmax, n, u, w, wraw)

  implicit none

  BEGIN_DOC
  ! The Lebedev grid of the utils providers as unit vectors $u$ and
  ! weights normalised so that $\int d\Omega f = 4\pi \sum_i w_i f_i$.
  !
  ! MEASURED convention of the utils provider (nothing in the tree read
  ! these arrays before, so it was undocumented): the two columns are
  ! DEGREES and the first one is the AZIMUTH, the second the POLAR angle,
  ! i.e. $u = (\sin\varphi\cos\theta, \sin\varphi\sin\theta,
  ! \cos\varphi)$ with $\theta$ = theta_... and $\varphi$ = phi_...
  ! Taking the names at face value ($z = \cos\theta$) gives a distorted
  ! set whose moments are wrong by 2.2 instead of 3e-14; with the pairing
  ! above the rule integrates $\Omega_p$ to 3e-14 for $|p| \le 8$.
  END_DOC

  integer, intent(in) :: nmax
  integer, intent(out) :: n
  double precision, intent(out) :: u(3,nmax), w(nmax)
  double precision, intent(out) :: wraw

  integer :: i
  double precision :: pi, th, ph

  PROVIDE theta_angular_integration_lebedev
  PROVIDE phi_angular_integration_lebedev
  PROVIDE weights_angular_integration_lebedev
  PROVIDE n_points_integration_angular_lebedev

  n = n_points_integration_angular_lebedev
  if (n > nmax) then
    n = 0
    wraw = 0.d0
    return
  endif
  pi = acos(-1.d0)
  wraw = 0.d0
  do i = 1, n
    th = theta_angular_integration_lebedev(i)*pi/180.d0
    ph = phi_angular_integration_lebedev(i)*pi/180.d0
    u(1,i) = sin(ph)*cos(th)
    u(2,i) = sin(ph)*sin(th)
    u(3,i) = cos(ph)
    w(i) = weights_angular_integration_lebedev(i)
    wraw = wraw + w(i)
  end do
  if (wraw /= 0.d0) then
    w(:) = w(:)/wraw
  endif

end subroutine ecp_grid_from_utils


subroutine ecp_truncation_from_ezfio(lmax_ao, l_nl, lam_max, l_loc, pmax)

  implicit none

  BEGIN_DOC
  ! The truncation of the EZFIO in use: $l_{max}(AO) = \max_i |a_i|$
  ! from $ao\_power$, $L = pseudo\_lmax$, $|p| \le l_{max}(AO)$, and
  ! $(\lambda_{max}, L_{loc}, nr)$ from $ecp\_defaults$, i.e. criterion
  ! (A) plus the l-content bound $L_{loc} = \lambda_{max}+l_{max}(AO)$
  ! (see the module header).
  END_DOC

  integer, intent(out) :: lmax_ao, l_nl, lam_max, l_loc, pmax

  integer :: nr, lam_capped
  double precision :: rcf, scr

  PROVIDE pseudo_lmax

  l_nl = pseudo_lmax
  call ecp_defaults(lam_max, l_loc, nr, rcf, scr, lam_capped, lmax_ao)
  pmax = lmax_ao

end subroutine ecp_truncation_from_ezfio


subroutine ecp_criterion_report(nfail)

  use ecp_integrals

  implicit none

  BEGIN_DOC
  ! Criterion (A) as the data sees it, printed before anything is
  ! computed: the lambda it asks for, the l content it implies, whether
  ! it hit the cap, the tolerance it was asked to meet, and the
  ! (AO, centre, primitive) triple that SET the value, with its
  ! $\alpha$, $|A'-C|$, $z = 2\alpha|A'|R_C$ and $\alpha A'^2$.
  !
  ! The binding triple is the whole point of printing it: on CuH it is an
  ! H 1s primitive seen from the Cu centre, not the Cu f AO seen from the
  ! H centre, and $\alpha A'^2$ ranks those two the other way round. A
  ! criterion that is only asserted cannot be checked against the system
  ! it was calibrated on.
  !
  ! The tolerance is also run at $10^{-15}$ and reported
  ! ($ecp\_lambda\_max\_at\_1e-15$): if a fixture needed the tighter
  ! value, the CONSTANT would be tightened, not the sweep. The check is
  ! that the four fixtures converge at $10^{-14}$ with margin.
  END_DOC

  integer, intent(inout) :: nfail

  integer :: lmax_ao, lam, iloc, nrm, capped, capped15, npair
  integer :: ib, ic, ip, npair15
  double precision :: rcf, scr
  double precision :: al, dA, z, aa2, rc, sv
  double precision :: al15, dA15, z15, aa215, rc15, sv15

  PROVIDE ao_num ao_nucl ao_power ao_prim_num ao_prim_num_max
  PROVIDE ao_expo_ordered_transp ao_coef_normalized_ordered_transp
  PROVIDE nucl_num nucl_coord
  PROVIDE pseudo_klocmax pseudo_kmax pseudo_lmax
  PROVIDE pseudo_v_k_transp pseudo_n_k_transp pseudo_dz_k_transp
  PROVIDE pseudo_v_kl_transp pseudo_n_kl_transp pseudo_dz_kl_transp

  call ecp_defaults(lam, iloc, nrm, rcf, scr, capped, lmax_ao)
  write(6,'(A,1X,I0)') 'INFO ecp_lambda_max', lam
  write(6,'(A,1X,I0)') 'INFO ecp_l_loc', iloc
  write(6,'(A,1X,I0)') 'INFO ecp_lambda_capped', capped
  write(6,'(A,1X,I0)') 'INFO ecp_lam_cap', ecp_def_lam_cap
  write(6,'(A,1X,ES12.5)') 'INFO ecp_tol_lambda', ecp_def_tol_lambda
  write(6,'(A,1X,I0,1X,A,1X,I0)') 'INFO ecp_lmax_ao', lmax_ao, &
      'ecp_lambda_nr', nrm
  if (capped /= 0) then
    write(6,'(A,1X,A,I0)') 'FAIL', 'ecp_lambda_capped', ecp_def_lam_cap
    nfail = nfail+1
  endif

  call ecp_lambda_criterion(ao_num, ao_nucl, ao_power, ao_prim_num, &
      ao_expo_ordered_transp, ao_coef_normalized_ordered_transp, &
      ao_prim_num_max, nucl_num, nucl_coord, pseudo_klocmax, &
      pseudo_v_k_transp, pseudo_dz_k_transp, pseudo_kmax, pseudo_lmax, &
      pseudo_v_kl_transp, pseudo_dz_kl_transp, ecp_def_rc_factor, &
      ecp_def_tol_lambda, ecp_def_lam_cap, lam, capped, ib, ic, ip, al, &
      dA, z, aa2, rc, sv, npair)
  write(6,'(A,1X,I0)') 'INFO ecp_lambda_npair', npair
  write(6,'(A,1X,A,I0,1X,A,I0,1X,A,I0,1X,A,ES12.5,1X,A,ES12.5,'// &
      '1X,A,ES12.5,1X,A,ES12.5,1X,A,ES12.5,1X,A,ES12.5)') &
      'INFO ecp_lambda_binding', 'ao', ib, 'centre', ic, 'prim', ip, &
      'alpha', al, 'dA', dA, 'z', z, 'alpha_dA2', aa2, 'rc', rc, &
      's_lambda', sv

  ! the same criterion at 1e-15: does any fixture need it?
  call ecp_lambda_criterion(ao_num, ao_nucl, ao_power, ao_prim_num, &
      ao_expo_ordered_transp, ao_coef_normalized_ordered_transp, &
      ao_prim_num_max, nucl_num, nucl_coord, pseudo_klocmax, &
      pseudo_v_k_transp, pseudo_dz_k_transp, pseudo_kmax, pseudo_lmax, &
      pseudo_v_kl_transp, pseudo_dz_kl_transp, ecp_def_rc_factor, &
      1.d-15, ecp_def_lam_cap, lam, capped15, ib, ic, ip, al15, dA15, &
      z15, aa215, rc15, sv15, npair15)
  write(6,'(A,1X,I0,1X,A,I0,1X,A,ES12.5,1X,A,ES12.5)') &
      'INFO ecp_lambda_max_at_1e-15', lam, 'capped', capped15, &
      's_lambda', sv15, 'tol', 1.d-15
  write(6,'(A,1X,ES12.5)') 'INFO ecp_lambda_tol_check', 1.d-15

end subroutine ecp_criterion_report

subroutine ecp_set_g_builder()

  use ecp_integrals

  implicit none

  BEGIN_DOC
  ! The G builder of this run: the route (0 = the moved legacy $bigI$,
  ! 1 = the angular PRODUCT rule, 2 = hybrid) and the hybrid hand-over
  ! degree, both overridable from the environment:
  !
  !     ECP_G_BUILDER=0|1|2      ECP_G_DEG_MAX=<n>
  !
  ! Defaults are the module's $ecp\_def\_g\_mode$ /
  ! $ecp\_def\_g\_deg\_max$. The program prints what it used
  ! ($INFO\ g\_builder$, $INFO\ g\_deg\_max$), so a run is
  ! self-describing and the arbitration can be re-measured without a
  ! rebuild. Stateless by design: $ecp\_set\_g\_builder\_restore$ is
  ! the same code path.
  END_DOC

  integer :: mode, dmax, nct, nphi, v, ios
  character(len=64) :: s

  mode = ecp_def_g_mode
  dmax = ecp_def_g_deg_max
  nct = 0
  nphi = 0
  call get_environment_variable('ECP_G_BUILDER', s)
  if (len_trim(s) > 0) then
    read(s,*,iostat=ios) v
    if (ios == 0) mode = v
  end if
  call get_environment_variable('ECP_G_DEG_MAX', s)
  if (len_trim(s) > 0) then
    read(s,*,iostat=ios) v
    if (ios == 0) dmax = v
  end if
  call ecp_g_set_builder(mode, dmax, nct, nphi)
  call ecp_g_get_builder(mode, dmax, nct, nphi)
  write(6,'(A,1X,I0)') 'INFO g_builder', mode
  write(6,'(A,1X,I0)') 'INFO g_deg_max', dmax
  write(6,'(A,1X,I0,1X,A,I0)') 'INFO g_nct_nphi_override', nct, nphi

end subroutine ecp_set_g_builder


subroutine ecp_set_g_builder_restore()

  implicit none

  BEGIN_DOC
  ! Put back the builder this run was started with (the same
  ! environment-driven code path, no printed line).
  END_DOC

  call ecp_set_g_builder()

end subroutine ecp_set_g_builder_restore


subroutine ecp_selfref_report(nfail)

  use ecp_integrals

  implicit none

  BEGIN_DOC
  ! The SELF-REFERENTIAL lambda criterion (user decision 2026-12-15), on
  ! this EZFIO's own data: grow lambda until the weighted projection
  ! stops moving at $ecp\_def\_tol\_lambda$, measured on the radial
  ! grid, the ECP weight and the (AO, centre) pairs
  ! $ecp\_ao\_matrix$ itself uses.
  !
  ! It brings its own probe table (the ladder needs
  ! $l \le \lambda + l_{max}(AO)$) and prints
  ! $ecp\_lambda\_max\_selfref$, the l content it implies, the binding
  ! pair, the top rung the table allowed, and the cost of that table.
  ! It does NOT change the defaults in this round: the numbers are the
  ! arbitration evidence, and which criterion the defaults freeze is the
  ! user's decision.
  END_DOC

  integer, intent(inout) :: nfail

  integer, parameter :: lam_probe = 16
  integer :: lam, iloc, capped, iab, icb, npair, ntest, status, nq
  integer :: np, nblk, nval, gl, glm, gp, lmax_ao, lam_a, iloc_a
  integer :: capped_a, nrm, ib, ic, ip, npair_a, mode, dmax, nct, nphi
  integer :: pmax, ia, k
  double precision :: rel, t1, t2, t3, rcf, scr, al, dA, z, aa2, rc, sv
  double precision, allocatable :: ml(:,:), mnl(:,:)

  PROVIDE ao_num ao_nucl ao_power ao_prim_num ao_prim_num_max
  PROVIDE ao_expo_ordered_transp ao_coef_normalized_ordered_transp
  PROVIDE nucl_num nucl_coord
  PROVIDE pseudo_klocmax pseudo_kmax pseudo_lmax
  PROVIDE pseudo_v_k_transp pseudo_n_k_transp pseudo_dz_k_transp
  PROVIDE pseudo_v_kl_transp pseudo_n_kl_transp pseudo_dz_kl_transp

  pmax = 0
  do ia = 1, ao_num
    k = ao_power(ia,1)+ao_power(ia,2)+ao_power(ia,3)
    pmax = max(pmax,k)
  end do
  call ecp_defaults(lam_a, iloc_a, nrm, rcf, scr, capped_a, lmax_ao)
  call ecp_g_get_builder(mode, dmax, nct, nphi)

  ! the probe table: the widest rung the ladder will test
  call wall_time(t1)
  call ecp_build_g_table_ex(lam_probe+lmax_ao, lam_probe, pmax, mode, &
      dmax, 0, 0, status, nq)
  call wall_time(t2)
  if (status /= 0) then
    write(6,'(A,1X,A)') 'FAIL', 'selfref_probe_table'
    nfail = nfail+1
    return
  endif
  call ecp_g_info(np, nblk, nval, gl, glm, gp)
  write(6,'(A,1X,I0,1X,A,I0)') 'INFO ecp_lam_selfref_probe_lam', &
      lam_probe, 'lmax_ao', lmax_ao
  write(6,'(A,1X,I0,1X,A,I0)') 'INFO ecp_lam_selfref_probe_nval', nval, &
      'bytes', 8*nval
  write(6,'(A,1X,ES12.5)') 'INFO ecp_lam_selfref_probe_time', t2-t1
  write(6,'(A,1X,I0)') 'INFO ecp_lam_selfref_probe_nquad', nq

  call wall_time(t1)
  call ecp_lambda_selfref(ao_num, ao_nucl, ao_power, ao_prim_num, &
      ao_expo_ordered_transp, ao_coef_normalized_ordered_transp, &
      ao_prim_num_max, nucl_num, nucl_coord, pseudo_klocmax, &
      pseudo_v_k_transp, pseudo_n_k_transp, pseudo_dz_k_transp, &
      pseudo_kmax, pseudo_lmax, pseudo_v_kl_transp, pseudo_n_kl_transp, &
      pseudo_dz_kl_transp, ecp_def_nr_max, ecp_def_rc_factor, &
      ecp_def_screen, ecp_def_tol_lambda, ecp_def_lam_cap, lam, capped, &
      iab, icb, rel, npair, ntest, .false.)
  call wall_time(t2)
  write(6,'(A,1X,I0)') 'INFO ecp_lambda_max_selfref', lam
  write(6,'(A,1X,I0)') 'INFO ecp_l_loc_selfref', lam+lmax_ao
  write(6,'(A,1X,I0)') 'INFO ecp_lam_selfref_capped', capped
  write(6,'(A,1X,I0)') 'INFO ecp_lam_selfref_ntest', ntest
  write(6,'(A,1X,I0)') 'INFO ecp_lam_selfref_npair', npair
  write(6,'(A,1X,A,I0,1X,A,I0,1X,A,ES12.5)') &
      'INFO ecp_lam_selfref_binding', 'ao', iab, 'centre', icb, &
      'rel', rel
  write(6,'(A,1X,ES12.5)') 'INFO ecp_lam_selfref_time', t2-t1
  ! the criterion (A) value, for the comparison
  call ecp_lambda_criterion(ao_num, ao_nucl, ao_power, ao_prim_num, &
      ao_expo_ordered_transp, ao_coef_normalized_ordered_transp, &
      ao_prim_num_max, nucl_num, nucl_coord, pseudo_klocmax, &
      pseudo_v_k_transp, pseudo_dz_k_transp, pseudo_kmax, pseudo_lmax, &
      pseudo_v_kl_transp, pseudo_dz_kl_transp, ecp_def_rc_factor, &
      ecp_def_tol_lambda, ecp_def_lam_cap, lam, capped, ib, ic, ip, al, &
      dA, z, aa2, rc, sv, npair_a)
  write(6,'(A,1X,I0,1X,A,I0)') 'INFO ecp_lambda_max_criterion_a', lam, &
      'l_loc_criterion_a', lam+lmax_ao
  if (capped /= 0) then
    write(6,'(A,1X,A,I0)') 'FAIL', 'ecp_lam_selfref_capped', ntest
    nfail = nfail+1
  endif
  ! the cost of the table the self-referential criterion would need, and
  ! the assembly time at its parameters: the (accuracy, cost) pair of the
  ! physics' degree, not of criterion (A)'s
  call wall_time(t1)
  call ecp_build_g_table_ex(lam+lmax_ao+2, lam+8, pmax, mode, dmax, &
      0, 0, status, nq)
  call wall_time(t2)
  call ecp_g_info(np, nblk, nval, gl, glm, gp)
  write(6,'(A,1X,I0,1X,A,I0,1X,A,ES12.5,1X,A,I0)') &
      'INFO ecp_lam_selfref_g_table_nval', nval, 'bytes', 8*nval, &
      'build_time', t2-t1, 'nquad', nq
  allocate(ml(ao_num,ao_num), mnl(ao_num,ao_num))
  iloc = lam+lmax_ao
  nrm = min(ecp_def_nr_max, ecp_def_nr_base+ecp_def_nr_per_l*iloc)
  call wall_time(t2)
  call ecp_ao_matrix(ao_num, ao_nucl, ao_power, ao_prim_num, &
      ao_expo_ordered_transp, ao_coef_normalized_ordered_transp, &
      ao_prim_num_max, nucl_num, nucl_coord, pseudo_klocmax, &
      pseudo_v_k_transp, pseudo_n_k_transp, pseudo_dz_k_transp, &
      pseudo_kmax, pseudo_lmax, pseudo_v_kl_transp, pseudo_n_kl_transp, &
      pseudo_dz_kl_transp, lam, iloc, nrm, ecp_def_screen, &
      ecp_def_rc_factor, ml, mnl, status, nq, nblk, np, ib)
  call wall_time(t3)
  write(6,'(A,1X,ES12.5,1X,A,I0,1X,A,I0,1X,A,I0)') &
      'INFO selfref_time_ao_matrix', t3-t2, 'status', status, &
      'lambda', lam, 'l_loc', iloc
  deallocate(ml, mnl)

end subroutine ecp_selfref_report


subroutine ecp_gdeg_required(lmax_l, lambda_max, pmax, gdeg)

  implicit none

  BEGIN_DOC
  ! The largest $|p|+l+\lambda$ that the selection rule of $G$ actually
  ! reaches over the ranges $l \le L$, $\lambda \le \lambda_{max}$,
  ! $|p| \le p_{max}$: computed from the data, not from a formula.
  ! $G$ vanishes unless $l+\lambda+|p|$ is even and $|l-\lambda| \le |p|$.
  END_DOC

  integer, intent(in) :: lmax_l, lambda_max, pmax
  integer, intent(out) :: gdeg

  integer :: l, lam, k

  gdeg = -1
  do k = 0, pmax
    do l = 0, lmax_l
      do lam = 0, lambda_max
        if (mod(l+lam+k,2) /= 0) cycle
        if (iabs(l-lam) > k) cycle
        gdeg = max(gdeg,k+l+lam)
      end do
    end do
  end do

end subroutine ecp_gdeg_required


subroutine ecp_kernel_run(nfail)

  use ecp_integrals

  implicit none

  BEGIN_DOC
  ! Run every check of task 2 and print the `INFO`/`FAIL` lines.
  END_DOC

  integer, intent(out) :: nfail

  integer :: n, status, ncmp, nbad, gdegchk, np, nblk, nval, lmaxt
  integer :: lmt, pmt, ngt21, ibad, mbad, lmbbad, mubad, p1b, p2b, p3b
  integer :: nstored
  integer :: lmax_ao, l_nl, lam_max, l_loc, pmax, gdeg_req
  integer :: gl_pre, glam_pre
  integer, parameter :: ecp_proof_lam_max = 30
  integer, parameter :: nmax = 170
  double precision, allocatable :: u(:,:), w(:)
  ! fixed-size grid workspace: IRPF90 emits external subroutines without
  ! an interface, so a dummy argument cannot be allocatable

  double precision :: wraw, t1, t2, m0, m1, mreg, md0, md1, mleg, morth
  double precision :: m8, m16, mg, mgc, mdiag, msym, mrel, mabs, mlg20
  double precision :: mlg100, mfix, moment

  nfail = 0

  ! ------------------------------------------------------------------
  ! the G builder of this run (arbitration round): the route and the
  ! hybrid hand-over degree may be overridden from the environment, so
  ! that the user's decision can be measured without a rebuild. INFO
  ! g_builder / g_deg_max / g_nquad print what was used.
  ! ------------------------------------------------------------------
  call ecp_set_g_builder()

  ! ------------------------------------------------------------------
  ! the rule
  ! ------------------------------------------------------------------
  allocate(u(3,nmax), w(nmax))
  call ecp_grid_from_utils(nmax, n, u, w, wraw)
  write(6,'(A,1X,I0)') 'INFO n_ang', n
  if (n <= 0) then
    write(6,'(A,1X,A)') 'FAIL', 'lebedev_grid unreadable'
    nfail = nfail+1
    return
  endif
  write(6,'(A,1X,I0)') 'INFO lebedev_degree', degree_max_integration_lebedev
  write(6,'(A,1X,ES12.5)') 'INFO lebedev_sum_weights_raw', wraw

  ! the rule integrates Omega_p exactly up to its degree: this is what
  ! makes the quadrature check meaningful
  call ecp_rule_moment(n, u, w, 12, moment)
  write(6,'(A,1X,ES12.5)') 'INFO maxabs_lebedev_omega', moment
  if (moment > 1.d-13) then
    write(6,'(A,1X,A,1X,A,ES12.5)') 'FAIL', 'lebedev_omega', &
        'maxabs', moment
    nfail = nfail+1
  endif

  ! ------------------------------------------------------------------
  ! a: s_0, s_1 against the closed forms; f: the z = 0 values
  ! ------------------------------------------------------------------
  call ecp_check_s_lambda(1.d-14, m0, m1, nbad)
  write(6,'(A,1X,ES12.5)') 'INFO maxrel_s0_analytic', m0
  write(6,'(A,1X,ES12.5)') 'INFO maxrel_s1_analytic', m1
  if (nbad > 0) then
    write(6,'(A,1X,A,1X,A,ES12.5,1X,A,ES12.5)') 'FAIL', 's_closed_form', &
        'maxrel0', m0, 'maxrel1', m1
    nfail = nfail+1
  endif

  ! the two engines agree to 2.4e-13 with -Ofast (8e-14 at -O2), which is
  ! the fast-math reassociation level, hence the 1e-12 bound here
  call ecp_check_s_regimes(1.d-12, mreg, nbad)
  write(6,'(A,1X,ES12.5)') 'INFO maxrel_s_regimes', mreg
  if (nbad > 0) then
    write(6,'(A,1X,A,1X,A,ES12.5)') 'FAIL', 's_regimes', 'maxrel', mreg
    nfail = nfail+1
  endif

  ! the two closed forms of the spec, measured: s_0 is the one written
  ! there, s_1 differs (the spec's expression equals -z*s_1)
  call ecp_check_s_spec_form(md0, md1)
  write(6,'(A,1X,ES12.5)') 'INFO maxdev_spec_s0', md0
  write(6,'(A,1X,ES12.5)') 'INFO maxdev_spec_s1_vs_minus_z_s1', md1

  ! ------------------------------------------------------------------
  ! b: s_l (l = 0..12) against the legacy bessel_mod = i_l (unscaled)
  ! ------------------------------------------------------------------
  ! (a) every l, on the truncated-series branch (x <= 0.75)
  call ecp_check_s_legacy(12, 1.d-13, 0.75d0, mlg20, ncmp, nbad)
  write(6,'(A,1X,ES12.5)') 'INFO maxrel_s_l_legacy', mlg20
  write(6,'(A,1X,I0)') 'INFO n_compared_s_legacy', ncmp
  if (nbad > 0) then
    write(6,'(A,1X,A,1X,A,ES12.5,1X,A,I0)') 'FAIL', 's_l_legacy', &
        'maxrel', mlg20, 'nbad', nbad
    nfail = nfail+1
  endif

  ! (b) l <= 2 up to z = 300 (i_l(300) is still finite; past ~700 the
  ! legacy overflows and -Ofast then turns its Inf*0 into a NaN that no
  ! guard can stop, so the range stops short of it; the upward recursion is exact
  ! enough only there: see the measured table in ecp_check_s_legacy)
  call ecp_check_s_legacy(2, 1.d-13, 3.d2, mlg100, ncmp, nbad)
  write(6,'(A,1X,ES12.5)') 'INFO maxrel_s_l_legacy_l2', mlg100
  write(6,'(A,1X,I0)') 'INFO n_compared_s_legacy_l2', ncmp
  if (nbad > 0) then
    write(6,'(A,1X,A,1X,A,ES12.5,1X,A,I0)') 'FAIL', 's_l_legacy_l2', &
        'maxrel', mlg100, 'nbad', nbad
    nfail = nfail+1
  endif

  ! (c) l = 3..12 over the whole range: REPORTED, never gated, it measures
  ! how far the legacy recursion survives (O(1) error from l = 8 on)
  call ecp_check_s_legacy(12, 1.d99, 3.d2, mleg, ncmp, nbad)
  write(6,'(A,1X,ES12.5)') 'INFO maxrel_s_l_legacy_l12_ungated', mleg
  write(6,'(A,1X,I0)') 'INFO n_compared_s_legacy_l12', ncmp

  ! ------------------------------------------------------------------
  ! c, d, e, symmetry and the legacy copy check, on a WIDE table:
  ! l <= 12, lambda <= 10, |p| <= 4, i.e. degrees up to 26, so that the
  ! legacy comparison and the symmetry test cover |p|+l+lambda > 21.
  ! ------------------------------------------------------------------
  ! The copy check compares G with the legacy bigI, so THIS table must be
  ! the analytic route whatever the production builder is.
  call ecp_g_set_builder(mode=ecp_g_mode_analytic)
  call wall_time(t1)
  call ecp_build_g_table(12, 10, 4, status)
  call wall_time(t2)
  call ecp_g_info(np, nblk, nval, lmaxt, lmt, pmt)
  write(6,'(A,1X,I0)') 'INFO g_table_wide_status', status
  write(6,'(A,1X,I0)') 'INFO g_table_wide_np', np
  write(6,'(A,1X,I0)') 'INFO g_table_wide_nblk', nblk
  write(6,'(A,1X,I0)') 'INFO g_table_wide_nval', nval
  write(6,'(A,1X,ES12.5)') 'INFO g_table_wide_build_time', t2-t1
  write(6,'(A,1X,I0)') 'INFO g_table_wide_full_range', &
      np*(lmaxt+1)**2*(lmt+1)**2
  if (status /= 0) then
    write(6,'(A,1X,A,1X,A,I0)') 'FAIL', 'g_table_wide', 'status', status
    nfail = nfail+1
  endif

  ! ------------------------------------------------------------------
  ! the check route's Y_lm, before it is used to judge G (after the
  ! table exists: the orthonormality part needs its l range)
  ! ------------------------------------------------------------------
  call ecp_check_ylm(n, u, w, mleg, morth, nbad)
  write(6,'(A,1X,ES12.5)') 'INFO maxabs_ylm_explicit', mleg
  write(6,'(A,1X,ES12.5)') 'INFO maxabs_ylm_orthonormality', morth
  if (nbad > 0) then
    write(6,'(A,1X,A,1X,A,ES12.5,1X,A,ES12.5)') 'FAIL', 'ylm', &
        'maxexp', mleg, 'maxorth', morth
    nfail = nfail+1
  endif


  ! c: independent quadrature, up to the rule's degree
  call ecp_check_g_lebedev(n, u, w, degree_max_integration_lebedev, &
      m8, m16, mg, ncmp, nbad, gdegchk)
  write(6,'(A,1X,ES12.5)') 'INFO maxabs_G_lebedev_deg8', m8
  write(6,'(A,1X,ES12.5)') 'INFO maxabs_G_lebedev_deg16', m16
  write(6,'(A,1X,ES12.5)') 'INFO maxabs_G_lebedev_deg21', mg
  write(6,'(A,1X,I0)') 'INFO n_compared_G_lebedev', ncmp
  write(6,'(A,1X,I0)') 'INFO g_degree_max_checked', gdegchk
  if (nbad > 0) then
    write(6,'(A,1X,A,1X,A,ES12.5,1X,A,I0)') 'FAIL', 'g_lebedev', &
        'maxabs', max(m8,max(m16,mg)), 'nbad', nbad
    nfail = nfail+1
  endif

  ! d: the lam = mu = 0 closed form at any degree
  call ecp_check_g_closed(24, mgc, ncmp, nbad)
  write(6,'(A,1X,ES12.5)') 'INFO maxabs_G_closed_omega', mgc
  write(6,'(A,1X,I0)') 'INFO n_compared_G_closed', ncmp
  if (nbad > 0) then
    write(6,'(A,1X,A,1X,A,ES12.5)') 'FAIL', 'g_closed_omega', &
        'maxabs', mgc
    nfail = nfail+1
  endif

  ! e: exact zeros and the |p| = 0 identity
  call ecp_check_g_zeros(nbad, ncmp, nstored, mdiag)
  write(6,'(A,1X,I0)') 'INFO nbad_zeros', nbad
  write(6,'(A,1X,I0)') 'INFO n_compared_zeros', ncmp
  write(6,'(A,1X,I0)') 'INFO g_table_wide_nstored_zero', nstored
  write(6,'(A,1X,ES12.5)') 'INFO maxabs_G_p0_identity', mdiag
  if (nbad > 0) then
    write(6,'(A,1X,A,1X,A,I0)') 'FAIL', 'g_zeros', 'nbad', nbad
    nfail = nfail+1
  endif

  ! the nine sign branches against each other, any degree
  call ecp_check_g_symmetry(msym, ncmp, nbad)
  write(6,'(A,1X,ES12.5)') 'INFO maxabs_G_symmetry', msym
  write(6,'(A,1X,I0)') 'INFO n_compared_G_symmetry', ncmp
  if (nbad > 0) then
    write(6,'(A,1X,A,1X,A,ES12.5,1X,A,I0)') 'FAIL', 'g_symmetry', &
        'maxabs', msym, 'nbad', nbad
    nfail = nfail+1
  endif

  ! the copy check against the legacy bigI (dies with pseudopot.f90)
  call ecp_check_g_legacy(1.d-14, mrel, mabs, ncmp, nbad, ngt21, &
      ibad, mbad, lmbbad, mubad, p1b, p2b, p3b)
  write(6,'(A,1X,ES12.5)') 'INFO maxrel_G_vs_legacy_bigI', mrel
  write(6,'(A,1X,ES12.5)') 'INFO maxabs_G_vs_legacy_bigI', mabs
  write(6,'(A,1X,I0)') 'INFO n_compared_G_legacy', ncmp
  write(6,'(A,1X,I0)') 'INFO n_blocks_G_legacy_deg_gt_21', ngt21
  if (nbad > 0) then
    write(6,'(A,1X,A,1X,A,ES12.5,1X,A,I0)') 'FAIL', 'g_vs_legacy', &
        'maxrel', mrel, 'nbad', nbad
    write(6,'(A,1X,A,4I4)') 'INFO g_vs_legacy_first_bad_lmlammu', &
        'l,m,lam,mu =', ibad, mbad, lmbbad, mubad
    write(6,'(A,1X,A,3I4)') 'INFO g_vs_legacy_first_bad_p', 'p =', &
        p1b, p2b, p3b
    nfail = nfail+1
  endif

  ! ------------------------------------------------------------------
  ! task 4: the radial rule, the projection against the Lebedev rule,
  ! the same-centre closed forms, and the gate self-test
  ! ------------------------------------------------------------------
  call ecp_set_g_builder_restore()
  call ecp_task4_checks(nfail, n, u, w)

  ! ------------------------------------------------------------------
  ! the table the production kernel will build, from this EZFIO
  ! ------------------------------------------------------------------
  call ecp_truncation_from_ezfio(lmax_ao, l_nl, lam_max, l_loc, pmax)
  call ecp_gdeg_required(l_loc, lam_max, pmax, gdeg_req)
  write(6,'(A,1X,I0)') 'INFO lmax_ao', lmax_ao
  write(6,'(A,1X,I0)') 'INFO pseudo_lmax', l_nl
  write(6,'(A,1X,I0)') 'INFO lambda_max', lam_max
  write(6,'(A,1X,I0)') 'INFO l_loc', l_loc
  write(6,'(A,1X,I0)') 'INFO pmax', pmax
  write(6,'(A,1X,I0)') 'INFO g_degree_required', gdeg_req

  ! criterion (A) and the configuration that sets it, before anything is
  ! assembled
  call ecp_criterion_report(nfail)

  ! ------------------------------------------------------------------
  ! the arbitration round: the self-referential lambda criterion, on
  ! this EZFIO's own grid, weights and (AO, centre) pairs. It brings its
  ! own probe table (the ladder needs l <= lam+l_max(AO)) and prints the
  ! numbers; the production parameters are NOT changed by it in this
  ! round (the user decides which criterion the defaults freeze).
  ! ------------------------------------------------------------------
  call ecp_selfref_report(nfail)

  ! ONE table for the whole run, at the largest ranges any call below
  ! asks for (l_loc+2 and lambda+4: the reference and the two truncation
  ! sweeps). At criterion (A)'s defaults the build costs MINUTES -- the
  ! moved bigI is evaluated entry by entry and its cost per entry grows
  ! like (l+lambda)^3, so the table, not the assembly, is the cost of the
  ! high-lambda defaults (CuH: ~20 min for 3.6e6 entries, against a 3 s
  ! assembly; see the module header) -- and rebuilding it per sweep would
  ! dominate the run. ecp_bench_run reuses any table that covers its
  ! request.
  gl_pre = l_loc+2
  glam_pre = lam_max+4
  ! and the table of the convergence proof, when that proof will run, so
  ! that the run needs ONE build: the proof pushes lambda to lam_max+8
  if (lam_max+8 <= ecp_proof_lam_max) glam_pre = lam_max+8
  call wall_time(t1)
  call ecp_build_g_table(gl_pre, glam_pre, pmax, status)
  call wall_time(t2)
  write(6,'(A,1X,A,1X,I0,1X,A,1X,I0,1X,A,1X,I0)') &
      'INFO g_table_ranges', 'l_pre', gl_pre, 'lam_pre', glam_pre, &
      'pmax', pmax
  call ecp_g_info(np, nblk, nval, lmaxt, lmt, pmt)
  write(6,'(A,1X,I0)') 'INFO g_table_np', np
  write(6,'(A,1X,I0)') 'INFO g_table_nblk', nblk
  write(6,'(A,1X,I0)') 'INFO g_table_nval', nval
  write(6,'(A,1X,I0)') 'INFO g_table_bytes', 8*nval
  write(6,'(A,1X,I0)') 'INFO g_table_full_range', &
      np*(lmaxt+1)**2*(lmt+1)**2
  write(6,'(A,1X,ES12.5)') 'INFO g_table_build_time', t2-t1
  if (status /= 0) then
    write(6,'(A,1X,A,1X,A,I0)') 'FAIL', 'g_table', 'status', status
    nfail = nfail+1
  endif

  ! every entry of the production table, against the rule (gdeg_req must
  ! be within the rule's degree for this check to be complete)
  call ecp_check_g_lebedev(n, u, w, degree_max_integration_lebedev, &
      m8, m16, mfix, ncmp, nbad, gdegchk)
  write(6,'(A,1X,ES12.5)') 'INFO maxabs_G_lebedev_fixture', mfix
  write(6,'(A,1X,ES12.5)') 'INFO maxabs_G_lebedev_fixture_deg16', m16
  write(6,'(A,1X,I0)') 'INFO n_compared_G_lebedev_fixture', ncmp
  write(6,'(A,1X,I0)') 'INFO g_degree_checked_fixture', gdegchk
  if (nbad > 0) then
    write(6,'(A,1X,A,1X,A,ES12.5,1X,A,I0)') 'FAIL', 'g_lebedev_fixture', &
        'maxabs', max(m16,mfix), 'nbad', nbad
    nfail = nfail+1
  endif
  if (gdeg_req > degree_max_integration_lebedev) then
    write(6,'(A,1X,A,1X,I0,1X,I0)') 'INFO g_degree_over_rule', &
        'required,rule_degree =', gdeg_req, &
        degree_max_integration_lebedev
  endif

  ! ------------------------------------------------------------------
  ! task 4: time and truncation sensitivity of the assembled matrix
  ! ------------------------------------------------------------------
  call ecp_bench(nfail)

  ! ------------------------------------------------------------------
  ! task 3: the truncation / radial-grid / screen study, and the
  ! defaults it fixes (ecp_default_params)
  ! ------------------------------------------------------------------
  call ecp_task3_study(nfail)

  write(6,'(A,1X,I0)') 'INFO nfail', nfail

end subroutine ecp_kernel_run


subroutine ecp_rule_moment(n, u, w, pmax, maxdev)

  use ecp_integrals, only: ecp_omega_p

  implicit none

  BEGIN_DOC
  ! The rule against the only closed form valid at any degree:
  ! $4\pi \sum_i w_i u_i^p = \Omega_p$ for every $|p| \le p_{max}$.
  END_DOC

  integer, intent(in) :: n, pmax
  double precision, intent(in) :: u(3,n), w(n)
  double precision, intent(out) :: maxdev

  integer :: i, p1, p2, p3
  double precision :: accu

  maxdev = 0.d0
  do p1 = 0, pmax
    do p2 = 0, pmax-p1
      do p3 = 0, pmax-p1-p2
        accu = 0.d0
        do i = 1, n
          accu = accu + w(i)*u(1,i)**p1*u(2,i)**p2*u(3,i)**p3
        end do
        accu = accu*4.d0*acos(-1.d0)
        maxdev = max(maxdev,abs(accu-ecp_omega_p(p1,p2,p3)))
      end do
    end do
  end do

end subroutine ecp_rule_moment

! ======================================================================
! task 4: the projection, the radial rule, the same-centre closed forms,
! and the accuracy/cost pair of the assembled matrix
! ======================================================================

subroutine ecp_task4_checks(nfail, n, u, w)

  use ecp_integrals

  implicit none

  BEGIN_DOC
  ! The task-4 checks that need no EZFIO data: the gate self-test of the
  ! legacy copy check, the Gauss-Legendre rule, the projection against
  ! the Lebedev rule, and the same-centre closed forms. Each builds the
  ! $G$ table it needs, so this runs before the production table.
  END_DOC

  integer, intent(inout) :: nfail
  integer, intent(in) :: n
  double precision, intent(in) :: u(3,n), w(n)

  integer :: nbad, ncmpg, ndet, ntol, nmiss, ifirst, ncmp
  double precision :: f_m, f_mr

  ! ---- the gate of the legacy copy check, exercised on purpose ----
  call ecp_check_g_legacy_negative(1.d-14, ndet, ntol, nmiss, ncmpg, &
      ifirst)
  write(6,'(A,1X,I0,1X,I0,1X,I0)') 'INFO g_vs_legacy_negative_cases', &
      ndet, ntol, ncmpg
  if (nmiss == 0) then
    write(6,'(A,1X,A)') 'INFO g_vs_legacy_negative_test', 'detected'
  else
    write(6,'(A,1X,A,1X,I0)') 'INFO g_vs_legacy_negative_test', &
        'MISSED', ifirst
    write(6,'(A,1X,A,1X,A,I0)') 'FAIL', 'g_vs_legacy_negative', 'nmiss', &
        nmiss
    nfail = nfail+1
  endif

  ! ---- the radial rule ----
  call ecp_check_gl_moments(190, f_m, nbad)
  write(6,'(A,1X,ES12.5)') 'INFO maxabs_gl_moments', f_m
  if (nbad > 0) then
    write(6,'(A,1X,A,1X,A,ES12.5,1X,A,I0)') 'FAIL', 'gl_moments', &
        'maxabs', f_m, 'nbad', nbad
    nfail = nfail+1
  endif
  call ecp_check_gl_gauss(190, 12, 0.4d0, f_m, f_mr, nbad)
  write(6,'(A,1X,ES12.5)') 'INFO maxabs_gl_gaussint', f_m
  write(6,'(A,1X,ES12.5)') 'INFO maxrel_gl_gaussint', f_mr
  if (nbad > 0) then
    write(6,'(A,1X,A,1X,A,ES12.5,1X,A,ES12.5)') 'FAIL', 'gl_gaussint', &
        'maxabs', f_m, 'maxrel', f_mr
    nfail = nfail+1
  endif

  ! ---- the projection against the Lebedev rule ----
  ! a dedicated table: the check reaches l = |a|+4 = 8 and |p| = 6, and
  ! lam_max = 24 keeps the angular truncation converged (the check stays
  ! in z = 2 alpha dA r <= 5, see the module header)
  call ecp_build_g_table(8, 24, 6, nbad)
  if (nbad /= 0) then
    write(6,'(A,1X,A,1X,A,I0)') 'FAIL', 'phi_g_table', 'status', nbad
    nfail = nfail+1
  endif
  call ecp_check_phi_quad(n, u, w, 24, 20, ecp_tol_phi_quad, f_m, ncmp, &
      nbad)
  write(6,'(A,1X,ES12.5)') 'INFO maxabs_Phi_vs_lebedev', f_m
  write(6,'(A,1X,I0)') 'INFO n_compared_Phi', ncmp
  if (nbad > 0) then
    write(6,'(A,1X,A,1X,A,ES12.5,1X,A,I0)') 'FAIL', 'phi_vs_lebedev', &
        'maxabs', f_m, 'nbad', nbad
    nfail = nfail+1
  endif

  call ecp_samecentre_check(nfail)

end subroutine ecp_task4_checks


subroutine ecp_samecentre_check(nfail)

  use ecp_integrals

  implicit none

  BEGIN_DOC
  ! The spec's closed-form section, for one primitive per AO on the ECP
  ! centre itself ($A = B = C$). No EZFIO data: the system is built here.
  !
  !   local    <a,alpha|V_loc|b,beta> = sum_k v_k Omega_(a+b)
  !              I(|a+b|+n_k+2, alpha+beta+zeta_k)
  !   nonlocal <a,alpha|V_l P_l|b,beta> = sum_k v_kl sum_m A_lm(a) A_lm(b)
  !              I(|a+b|+n_kl+2, alpha+beta+zeta_kl)
  !   A_lm(p) = int dOmega u^p Y_lm(u) = sqrt(4 pi) G^{lm}_{00p}
  !
  ! With $A' = 0$ only $\lambda = 0$ survives, so any lam_max is exact
  ! here and the check isolates the operator normalization (the 4 pi,
  ! 2l+1 and sqrt(4 pi) bookkeeping) that no golden diff can see.
  END_DOC

  integer, intent(inout) :: nfail

  integer, parameter :: f_nao = 4
  integer, parameter :: f_nnu = 2
  integer, parameter :: f_kloc = 3
  integer, parameter :: f_kmax = 1
  integer, parameter :: f_lnl = 2
  integer :: i_so_a(3)
  integer :: f_ao_nucl(f_nao), f_ao_pow(f_nao,3), f_ao_pn(f_nao)
  integer :: f_nk(f_kloc,f_nnu), f_nkl(f_kmax,0:f_lnl,f_nnu)
  integer :: f_ia, f_ib, f_k, f_l, f_mm, f_status, f_nq, f_peak
  integer :: f_ncen, f_ngemm, f_pm(3), f_mtot, f_nbad
  double precision :: f_coef(1,f_nao), f_expo(1,f_nao), f_coord(f_nnu,3)
  double precision :: f_vk(f_kloc,f_nnu), f_dzk(f_kloc,f_nnu)
  double precision :: f_vkl(f_kmax,0:f_lnl,f_nnu), f_dzkl(f_kmax,0:f_lnl,f_nnu)
  double precision :: f_ml(f_nao,f_nao), f_mnl(f_nao,f_nao)
  double precision :: f_ref, f_t, f_err, f_mx, f_gam
  double precision :: f_a4p, f_mxa

  f_a4p = 4.d0*dacos(-1.d0)
  f_ao_pow(1,:) = (/0,0,0/)
  f_ao_pow(2,:) = (/1,0,0/)
  f_ao_pow(3,:) = (/1,1,0/)
  f_ao_pow(4,:) = (/2,1,0/)
  f_ao_nucl = 1
  f_ao_pn = 1
  f_expo(1,:) = (/0.7d0,1.3d0,2.1d0,0.9d0/)
  f_coef(1,:) = 1.d0
  f_coord = 0.d0
  f_coord(2,:) = (/0.d0,0.d0,6.d0/)
  f_vk(1:f_kloc,1) = (/0.8d0,-0.35d0,0.12d0/)
  f_nk(1:f_kloc,1) = (/-1,0,1/)
  f_dzk(1:f_kloc,1) = (/2.5d0,1.1d0,0.4d0/)
  f_vk(:,2) = 0.d0
  f_nk(:,2) = 0
  f_dzk(:,2) = 0.d0
  f_vkl(:,:,1) = 0.d0
  f_vkl(f_kmax,0,1) = 0.3d0
  f_vkl(f_kmax,1,1) = -0.25d0
  f_vkl(f_kmax,2,1) = 0.15d0
  f_nkl(:,:,1) = 0
  f_nkl(f_kmax,0,1) = -1
  f_nkl(f_kmax,1,1) = 0
  f_nkl(f_kmax,2,1) = 1
  f_dzkl(:,:,1) = 0.d0
  f_dzkl(f_kmax,0,1) = 1.5d0
  f_dzkl(f_kmax,1,1) = 0.8d0
  f_dzkl(f_kmax,2,1) = 3.0d0
  f_vkl(:,:,2) = 0.d0
  f_nkl(:,:,2) = 0
  f_dzkl(:,:,2) = 0.d0

  call ecp_build_g_table(6, 2, 3, f_status)
  call ecp_ao_matrix(f_nao, f_ao_nucl, f_ao_pow, f_ao_pn, f_expo, &
      f_coef, 1, f_nnu, f_coord, f_kloc, f_vk, f_nk, f_dzk, f_kmax, &
      f_lnl, f_vkl, f_nkl, f_dzkl, 2, 6, 300, 40.d0, 45.d0, f_ml, &
      f_mnl, f_status, f_nq, f_peak, f_ncen, f_ngemm)
  write(6,'(A,1X,I0,1X,A,I0,1X,A,I0)') 'INFO ao_matrix_samecentre', &
      f_status, 'n_gemm', f_ngemm, 'ncentre', f_ncen
  if (f_status /= 0) then
    write(6,'(A,1X,A,1X,A,I0)') 'FAIL', 'ao_matrix_samecentre', 'f_status', &
        f_status
    nfail = nfail+1
    return
  endif

  f_mx = 0.d0
  f_mxa = 0.d0
  f_nbad = 0
  do f_ia = 1, f_nao
    do f_ib = 1, f_nao
      f_pm = f_ao_pow(f_ia,:)+f_ao_pow(f_ib,:)
      f_mtot = f_pm(1)+f_pm(2)+f_pm(3)
      f_ref = 0.d0
      do f_k = 1, f_kloc
        if (f_dzk(f_k,1) <= 0.d0) cycle
        f_gam = f_expo(1,f_ia)+f_expo(1,f_ib)+f_dzk(f_k,1)
        f_ref = f_ref+f_vk(f_k,1)*ecp_omega_p(f_pm(1),f_pm(2),f_pm(3)) &
            *ecp_gauss_moment(f_mtot+f_nk(f_k,1)+2, f_gam)
      end do
      f_mx = max(f_mx,abs(f_ref))
      f_err = abs(f_ml(f_ia,f_ib)-f_ref)
      if (f_err > 1.d-12*max(1.d-3,abs(f_ref))) then
        f_nbad = f_nbad+1
        write(6,'(A,2I3,1X,ES12.5,1X,ES12.5)') 'INFO sc_local_bad', f_ia, &
            f_ib, f_ml(f_ia,f_ib), f_ref
      endif
      f_ref = 0.d0
      do f_l = 0, f_lnl
        if (f_dzkl(f_kmax,f_l,1) <= 0.d0) cycle
        f_gam = f_expo(1,f_ia)+f_expo(1,f_ib)+f_dzkl(f_kmax,f_l,1)
        f_t = 0.d0
        do f_mm = -f_l, f_l
          f_t = f_t+sqrt(f_a4p)*ecp_g_get(f_l,f_mm,0,0,f_ao_pow(f_ia,1), &
              f_ao_pow(f_ia,2),f_ao_pow(f_ia,3)) &
              *sqrt(f_a4p)*ecp_g_get(f_l,f_mm,0,0,f_ao_pow(f_ib,1), &
              f_ao_pow(f_ib,2),f_ao_pow(f_ib,3))
        end do
        f_ref = f_ref+f_vkl(f_kmax,f_l,1)*f_t &
            *ecp_gauss_moment(f_mtot+f_nkl(f_kmax,f_l,1)+2, f_gam)
      end do
      f_mx = max(f_mx,abs(f_ref))
      f_err = abs(f_mnl(f_ia,f_ib)-f_ref)
      if (f_err > 1.d-12*max(1.d-3,abs(f_ref))) then
        f_nbad = f_nbad+1
        write(6,'(A,2I3,1X,ES12.5,1X,ES12.5)') 'INFO sc_nonlocal_bad', &
            f_ia, f_ib, f_mnl(f_ia,f_ib), f_ref
      endif
      do f_l = 0, 3
        do f_mm = -f_l, f_l
          i_so_a = f_ao_pow(f_ia,:)
          f_mxa = max(f_mxa,abs(sqrt(f_a4p)*ecp_g_get(f_l,f_mm,0,0, &
              i_so_a(1), &
              f_ao_pow(f_ia,2),f_ao_pow(f_ia,3))))
        end do
      end do
    end do
  end do
  write(6,'(A,1X,ES12.5)') 'INFO maxabs_ao_matrix_samecentre', f_mx
  write(6,'(A,1X,ES12.5)') 'INFO maxabs_A_lm_table', f_mxa
  if (f_nbad > 0) then
    write(6,'(A,1X,A,1X,A,I0)') 'FAIL', 'ao_matrix_samecentre', 'f_nbad', &
        f_nbad
    nfail = nfail+1
  endif

end subroutine ecp_samecentre_check


subroutine ecp_bench_run(lam, iloc, nrm, rcf, scr, ml, mnl, status, nq, &
    peak, ncen, ngemm, tsec)

  use ecp_integrals

  implicit none

  BEGIN_DOC
  ! One timed $ecp\_ao\_matrix$ call on the EZFIO's own data, with the
  ! $G$ table rebuilt for the requested truncation. A callee of its own
  ! so that the wall-time brackets hold only the assembly: IRPF90
  ! provides every provider this scope reads at its entry, before the
  ! first statement.
  END_DOC

  integer, intent(in) :: lam, iloc, nrm
  double precision, intent(in) :: rcf, scr
  double precision, intent(out) :: ml(ao_num,ao_num), mnl(ao_num,ao_num)
  integer, intent(out) :: status, nq, peak, ncen, ngemm
  double precision, intent(out) :: tsec

  integer :: ia, pmax_ao
  integer :: np, nblk, nval, glt, lmt, gpmt
  double precision :: t1, t2

  PROVIDE ao_num ao_nucl ao_power ao_prim_num ao_prim_num_max
  PROVIDE ao_expo_ordered_transp ao_coef_normalized_ordered_transp
  PROVIDE nucl_num nucl_coord
  PROVIDE pseudo_klocmax pseudo_kmax pseudo_lmax
  PROVIDE pseudo_v_k_transp pseudo_n_k_transp pseudo_dz_k_transp
  PROVIDE pseudo_v_kl_transp pseudo_n_kl_transp pseudo_dz_kl_transp

  pmax_ao = 0
  do ia = 1, ao_num
    pmax_ao = max(pmax_ao,ao_power(ia,1)+ao_power(ia,2)+ao_power(ia,3))
  end do
  ! The table is a function of (l_loc, lambda_max, |p|) only -- not of nr,
  ! rc_factor or the screen -- so a table that already covers the request
  ! is REUSED. This matters at the criterion-(A) defaults: the G table at
  ! CuH's (l 35, lambda 32) costs minutes to build (the moved bigI is
  ! evaluated entry by entry), while the assembly it feeds costs a second.
  ! Reusing a superset is exact: ecp_g_get returns 0 outside the table and
  ! every caller bounds its own ranges.
  call ecp_g_info(np, nblk, nval, glt, lmt, gpmt)
  if (glt < iloc .or. lmt < lam .or. gpmt < pmax_ao) then
    call ecp_build_g_table(iloc, lam, pmax_ao, status)
    if (status /= 0) then
      tsec = 0.d0
      nq = 0
      peak = 0
      ncen = 0
      ngemm = 0
      return
    endif
  end if
  ml = 0.d0
  mnl = 0.d0
  call wall_time(t1)
  call ecp_ao_matrix(ao_num, ao_nucl, ao_power, ao_prim_num, &
      ao_expo_ordered_transp, ao_coef_normalized_ordered_transp, &
      ao_prim_num_max, nucl_num, nucl_coord, &
      pseudo_klocmax, pseudo_v_k_transp, pseudo_n_k_transp, &
      pseudo_dz_k_transp, pseudo_kmax, pseudo_lmax, pseudo_v_kl_transp, &
      pseudo_n_kl_transp, pseudo_dz_kl_transp, lam, iloc, nrm, scr, &
      rcf, ml, mnl, status, nq, peak, ncen, ngemm)
  call wall_time(t2)
  tsec = t2-t1

end subroutine ecp_bench_run


subroutine ecp_defaults(lam, iloc, nrm, rcf, scr, capped, lmax_ao)

  use ecp_integrals

  implicit none

  BEGIN_DOC
  ! The calibrated parameter set of the module, called with the EZFIO's
  ! own data: criterion (A) needs the AO exponents, the AO centres, the
  ! AO powers and every ECP term, so this is the one place where the
  ! program knows the interface of $ecp\_default\_params$.
  !
  ! $stop\_if\_capped = .false.$: a capped criterion is a $FAIL$ that this
  ! program reports with its numbers (lambda, the binding pair, the cap)
  ! and then exits on, not a silent abort inside the module. A production
  ! caller leaves the optional argument out and gets the explicit
  ! $error\ stop$ instead.
  END_DOC

  integer, intent(out) :: lam, iloc, nrm, capped, lmax_ao
  double precision, intent(out) :: rcf, scr

  PROVIDE ao_num ao_nucl ao_power ao_prim_num ao_prim_num_max
  PROVIDE ao_expo_ordered_transp ao_coef_normalized_ordered_transp
  PROVIDE nucl_num nucl_coord
  PROVIDE pseudo_klocmax pseudo_kmax pseudo_lmax
  PROVIDE pseudo_v_k_transp pseudo_n_k_transp pseudo_dz_k_transp
  PROVIDE pseudo_v_kl_transp pseudo_n_kl_transp pseudo_dz_kl_transp

  call ecp_default_params(ao_num, ao_nucl, ao_power, ao_prim_num, &
      ao_expo_ordered_transp, ao_coef_normalized_ordered_transp, &
      ao_prim_num_max, nucl_num, nucl_coord, pseudo_klocmax, &
      pseudo_v_k_transp, pseudo_dz_k_transp, pseudo_kmax, pseudo_lmax, &
      pseudo_v_kl_transp, pseudo_dz_kl_transp, lam, iloc, nrm, rcf, scr, &
      capped, lmax_ao, .false.)

end subroutine ecp_defaults


subroutine ecp_mat_maxdiff(ml0, mnl0, ml1, mnl1, dl, dnl, mxe)

  implicit none

  BEGIN_DOC
  ! max |difference| of two $ao\_num \times ao\_num$ matrices, local and
  ! non-local separately, and the largest element of the reference.
  END_DOC

  double precision, intent(in) :: ml0(ao_num,ao_num), mnl0(ao_num,ao_num)
  double precision, intent(in) :: ml1(ao_num,ao_num), mnl1(ao_num,ao_num)
  double precision, intent(out) :: dl, dnl, mxe

  integer :: i, j

  dl = 0.d0
  dnl = 0.d0
  mxe = 0.d0
  do i = 1, ao_num
    do j = 1, ao_num
      dl = max(dl,abs(ml0(i,j)-ml1(i,j)))
      dnl = max(dnl,abs(mnl0(i,j)-mnl1(i,j)))
      mxe = max(mxe,abs(ml0(i,j)),abs(mnl0(i,j)))
    end do
  end do

end subroutine ecp_mat_maxdiff


subroutine ecp_bench(nfail)

  use ecp_integrals

  implicit none

  BEGIN_DOC
  ! The accuracy/cost pair of the assembled matrix on this EZFIO:
  ! $time\_ao\_matrix$ with the parameters actually used, and the
  ! measured sensitivity to the truncation ($L \to L+2$, $\lambda \to
  ! \lambda + 2$, $nr \to 2nr$) and to $L$ itself, each as
  ! $max|\Delta|$ per matrix part, next to the wall time it costs.
  ! All timings are single threaded runs of the same call.
  END_DOC

  integer, intent(inout) :: nfail

  integer :: lmax_ao, lam, iloc, nrm, status, nq, peak, ncen, ngemm
  integer :: iloop, ia, lam_capped, istep, ilast
  integer, parameter :: ecp_tab_lmax = 20
  double precision :: tsec, dl, dnl, mxe, t0, rcf, scr
  double precision, allocatable :: m0l(:,:), m0n(:,:), m1l(:,:), m1n(:,:)

  PROVIDE ao_num ao_power
  PROVIDE pseudo_lmax

  call ecp_defaults(lam, iloc, nrm, rcf, scr, lam_capped, lmax_ao)
  allocate(m0l(ao_num,ao_num), m0n(ao_num,ao_num))
  allocate(m1l(ao_num,ao_num), m1n(ao_num,ao_num))

  call ecp_bench_run(lam, iloc, nrm, rcf, scr, m0l, m0n, status, nq, &
      peak, ncen, ngemm, tsec)
  write(6,'(A,1X,I0)') 'INFO ao_matrix_lmax_ao', lmax_ao
  write(6,'(A,1X,I0)') 'INFO ao_matrix_lambda_max', lam
  write(6,'(A,1X,I0)') 'INFO ao_matrix_l_loc', iloc
  write(6,'(A,1X,I0)') 'INFO ao_matrix_nr', nrm
  write(6,'(A,1X,I0)') 'INFO ao_matrix_n_gemm', ngemm
  write(6,'(A,1X,ES12.5)') 'INFO ao_matrix_workspace_mb', 1.d-6*dble(peak)
  write(6,'(A,1X,I0,1X,A,I0)') 'INFO ao_matrix_nq', nq, 'ncentre', ncen
  write(6,'(A,1X,ES12.5)') 'INFO time_ao_matrix', tsec
  if (status /= 0) then
    write(6,'(A,1X,A,1X,A,I0)') 'FAIL', 'ao_matrix', 'status', status
    nfail = nfail+1
    deallocate(m0l, m0n, m1l, m1n)
    return
  endif
  call ecp_mat_maxdiff(m0l, m0n, m0l, m0n, dl, dnl, mxe)
  write(6,'(A,1X,ES12.5)') 'INFO max_element_ao_matrix', mxe
  t0 = tsec

  call ecp_bench_run(lam, iloc+2, nrm, rcf, scr, m1l, m1n, status, nq, &
      peak, ncen, ngemm, tsec)
  call ecp_mat_maxdiff(m0l, m0n, m1l, m1n, dl, dnl, mxe)
  write(6,'(A,1X,ES12.5,1X,A,ES12.5)') 'INFO maxabs_dl2_local', dl, &
      'nonlocal', dnl
  write(6,'(A,1X,ES12.5)') 'INFO time_ao_matrix_l2', tsec
  if (mxe > 0.d0) then
    write(6,'(A,1X,ES12.5)') 'INFO maxrel_dl2', max(dl,dnl)/mxe
  endif

  call ecp_bench_run(lam+2, iloc, nrm, rcf, scr, m1l, m1n, status, nq, &
      peak, ncen, ngemm, tsec)
  call ecp_mat_maxdiff(m0l, m0n, m1l, m1n, dl, dnl, mxe)
  write(6,'(A,1X,ES12.5,1X,A,ES12.5)') 'INFO maxabs_dlam2_local', dl, &
      'nonlocal', dnl
  write(6,'(A,1X,ES12.5)') 'INFO time_ao_matrix_lam2', tsec
  if (mxe > 0.d0) then
    write(6,'(A,1X,ES12.5)') 'INFO maxrel_dlam2', max(dl,dnl)/mxe
  endif

  call ecp_bench_run(lam, iloc, 2*nrm, rcf, scr, m1l, m1n, status, nq, &
      peak, ncen, ngemm, tsec)
  call ecp_mat_maxdiff(m0l, m0n, m1l, m1n, dl, dnl, mxe)
  write(6,'(A,1X,ES12.5,1X,A,ES12.5)') 'INFO maxabs_dnr2_local', dl, &
      'nonlocal', dnl
  write(6,'(A,1X,ES12.5)') 'INFO time_ao_matrix_nr2', tsec

  ! the L table: (L_loc, change against L_loc+2, seconds). The reference
  ! of each row is the L+2 run of the same row, so the numbers are the
  ! convergence of the local part at that L, not against the default.
  iloop = 0
  if (iloc > ecp_tab_lmax) then
    write(6,'(A,1X,A,1X,I0,1X,A,1X,I0)') &
        'INFO bench_ltable_skipped', 'l_loc', iloc, 'l_loc_max', &
        ecp_tab_lmax
  end if
  do iloop = 2, iloc, 2
    if (iloc > ecp_tab_lmax) exit
    call ecp_bench_run(lam, iloop, nrm, rcf, scr, m0l, m0n, status, nq, &
        peak, ncen, ngemm, tsec)
    t0 = tsec
    call ecp_bench_run(lam, iloop+2, nrm, rcf, scr, m1l, m1n, status, &
        nq, peak, ncen, ngemm, tsec)
    call ecp_mat_maxdiff(m0l, m0n, m1l, m1n, dl, dnl, mxe)
    write(6,'(A,1X,I0,1X,A,ES12.5,1X,A,ES12.5)') 'INFO sweep_l_loc', &
        iloop, 'maxabs_local', dl, 'nonlocal', dnl
    write(6,'(A,1X,I0,1X,A,ES12.5)') 'INFO sweep_l_loc_time', iloop, 's', &
        t0
  end do

  deallocate(m0l, m0n, m1l, m1n)

end subroutine ecp_bench


! ======================================================================
! task 3: the truncation / radial-grid / screen study that fixes the
! default parameter set of the module
! ======================================================================

subroutine ecp_mat_rel(ml0, mnl0, ml1, mnl1, rl, rn)

  implicit none

  BEGIN_DOC
  ! $max|d|/max|element|$ of two matrix pairs, separately for the local
  ! and the non-local part. Each part is normalised by its own largest
  ! element, which is what makes the numbers comparable between a
  ! single-atom fixture and the 316-AO timing system.
  END_DOC

  double precision, intent(in) :: ml0(ao_num,ao_num), mnl0(ao_num,ao_num)
  double precision, intent(in) :: ml1(ao_num,ao_num), mnl1(ao_num,ao_num)
  double precision, intent(out) :: rl, rn

  integer :: i, j
  double precision :: dl, dn, el, en

  PROVIDE ao_num

  dl = 0.d0
  dn = 0.d0
  el = 0.d0
  en = 0.d0
  do j = 1, ao_num
    do i = 1, ao_num
      dl = max(dl,abs(ml0(i,j)-ml1(i,j)))
      dn = max(dn,abs(mnl0(i,j)-mnl1(i,j)))
      el = max(el,abs(ml1(i,j)))
      en = max(en,abs(mnl1(i,j)))
    end do
  end do
  rl = dl/max(el,1.d-300)
  rn = dn/max(en,1.d-300)

end subroutine ecp_mat_rel


subroutine ecp_zero_check(tag, ml, mnl, nfail)

  implicit none

  BEGIN_DOC
  ! An all-electron system (no ECP data at all) must give BITWISE zero
  ! matrices, not merely small ones: there is no term to multiply, so no
  ! truncation, grid or screen parameter may move a single bit. One
  ! $FAIL$ per violated run.
  END_DOC

  character(len=*), intent(in) :: tag
  double precision, intent(in) :: ml(ao_num,ao_num), mnl(ao_num,ao_num)
  integer, intent(inout) :: nfail

  integer :: i, j
  double precision :: m

  PROVIDE ao_num

  m = 0.d0
  do j = 1, ao_num
    do i = 1, ao_num
      m = max(m,abs(ml(i,j)),abs(mnl(i,j)))
    end do
  end do
  if (m /= 0.d0) then
    write(6,'(A,1X,A,1X,A,ES12.5)') 'FAIL', 'ecp_zero', trim(tag), m
    nfail = nfail+1
  endif

end subroutine ecp_zero_check


subroutine ecp_worst_vs_ref(tag, m, rf)

  implicit none

  BEGIN_DOC
  ! The element of $m-rf$ with the largest $|d|$ on one part, printed as
  ! a classification row: this is the BINDING PAIR of the default
  ! truncation on this system, and its $\alpha A'^2$ and $2\alpha A'$
  ! are what makes two systems comparable.
  END_DOC

  character(len=*), intent(in) :: tag
  double precision, intent(in) :: m(ao_num,ao_num)
  double precision, intent(in) :: rf(ao_num,ao_num)

  integer :: i, j, ih, jh
  double precision :: d, dmax

  PROVIDE ao_num

  dmax = 0.d0
  ih = 0
  jh = 0
  do j = 1, ao_num
    do i = 1, ao_num
      d = abs(m(i,j)-rf(i,j))
      if (d > dmax) then
        dmax = d
        ih = i
        jh = j
      endif
    end do
  end do
  write(6,'(A,1X,A,1X,A,ES12.5)') 'INFO worst_vs_ref', trim(tag), &
      'maxabs', dmax
  if (ih >= 1) then
    call ecp_cls_line('worst_'//trim(tag), 1, ih, jh, dmax)
  endif

end subroutine ecp_worst_vs_ref


subroutine ecp_task3_study(nfail)

  use ecp_integrals

  implicit none

  BEGIN_DOC
  ! The task-3 study, on the EZFIO in use and through the arguments-only
  ! interface of $ecp\_ao\_matrix$:
  !
  !  - the converged reference: $\lambda_{max}+4$, $L_{loc} = L_{ref}$,
  !    $2nr$, $rc\_factor = 60$, $screen = 60$, AND the proof that it is
  !    converged: $L_{ref}$ against $L_{ref}+4$ has to be below
  !    $10^{-12}$ before any plateau of the table below is called a
  !    convergence. (Both out-of-tree estimates of $l\_loc$ in this
  !    project were void -- one on a wrong $G$ zero rule and a wrong
  !    lambda lower bound -- so the reference is measured, never
  !    assumed.)
  !  - the accuracy of the calibrated defaults and of the provisional
  !    bound $L_{loc} = \lambda_{max}+l_{max}(AO)$, both against it;
  !  - one parameter at a time away from the defaults ($\lambda+4$,
  !    $L+2$, $nr\times 2$, $rc\_factor$ 60 and 30, $screen$ 60 and 30),
  !    each as $max|d|/max|element|$ of the local and of the non-local
  !    matrix;
  !  - the $L_{loc}$ table, $2 \le L \le 20$, each row giving the change
  !    to $L+2$, the change to the reference, and the wall time of the
  !    $L$ run, on BOTH matrix parts;
  !  - the binding pair: the largest $\alpha A'^2$ (and $2\alpha A'$)
  !    among the (AO, primitive, centre) triples that survive the screen,
  !    and the worst element of the default truncation against the
  !    reference, with the same geometry next to it -- the two tables,
  !    from two systems, are then comparable configuration by
  !    configuration;
  !  - bitwise zeros for an all-electron EZFIO, under every one of those
  !    parameter sets.
  !
  ! Any relative change above $ecp\_tol\_sweep$ is a $FAIL$: the defaults
  ! are accepted only if every AO element is stable to 1e-12.
  END_DOC

  integer, intent(inout) :: nfail

  integer :: lmax_ao, l_nl, lam, iloc, nrm, prov, status, nq, peak, ncen
  integer :: ngemm, ilo, ilam, ia, npr, lam_capped, istep, ilam_max
  integer :: ilo_max, lref, lamref
  integer, parameter :: ltab = 20
  integer, parameter :: lamtab = 16
  integer, parameter :: ecp_tab_lmax = 20
  integer, parameter :: ecp_proof_lam_max = 30
  double precision :: rcf, scr, tsec, rl, rn
  double precision, allocatable :: m0l(:,:), m0n(:,:), m1l(:,:)
  double precision, allocatable :: m1n(:,:), rfl(:,:), rfn(:,:)

  PROVIDE ao_num
  PROVIDE ao_power
  PROVIDE pseudo_lmax pseudo_klocmax pseudo_kmax

  lmax_ao = 0
  do ia = 1, ao_num
    lmax_ao = max(lmax_ao,ao_power(ia,1)+ao_power(ia,2)+ao_power(ia,3))
  end do
  l_nl = pseudo_lmax
  call ecp_defaults(lam, iloc, nrm, rcf, scr, lam_capped, lmax_ao)
  prov = lam+lmax_ao
  lref = iloc+2
  lamref = lam+4

  write(6,'(A,1X,I0,1X,A,I0,1X,A,I0)') 'INFO default_lambda_max', lam, &
      'l_loc', iloc, 'nr', nrm
  write(6,'(A,1X,ES12.5,1X,A,ES12.5)') 'INFO default_rc_factor', rcf, &
      'screen', scr
  ! the l_loc form is checked, not assumed: it must be the l content of
  ! Phi, |a_i| + lambda_max, with nothing added
  write(6,'(A,1X,I0,1X,A,1X,I0)') 'INFO l_loc_content_bound', prov, &
      'l_loc_default', iloc
  if (prov /= iloc) then
    write(6,'(A,1X,A,1X,A,I0,1X,A,I0)') 'FAIL', 'l_loc_form', &
        'lambda_plus_lmax', prov, 'l_loc', iloc
    nfail = nfail+1
  endif

  allocate(m0l(ao_num,ao_num), m0n(ao_num,ao_num), m1l(ao_num,ao_num))
  allocate(m1n(ao_num,ao_num), rfl(ao_num,ao_num), rfn(ao_num,ao_num))

  ! ---- the converged reference, and its own convergence proof ------
  ! Every knob at once: lambda+4 (l_loc follows it, since the l content
  ! is lambda+l_max(AO)), 2nr, the big box and no screen.
  call ecp_bench_run(lamref, lref, 2*nrm, 60.d0, 60.d0, rfl, rfn, &
      status, nq, peak, ncen, ngemm, tsec)
  write(6,'(A,1X,A,1X,I0,1X,A,1X,I0,1X,A,1X,ES12.5,1X,A,1X,I0)') &
      'INFO ref_trunc', 'lambda_ref', lamref, 'l_ref', lref, &
      'ref_time', tsec, 'n_gemm', ngemm
  if (status /= 0) then
    write(6,'(A,1X,A,1X,A,I0)') 'FAIL', 'task3_ref', 'status', status
    nfail = nfail+1
  endif
  ! The reference is (lambda+4, l_loc+2, 2nr, rc 60, screen 60): lambda+4
  ! is the direction criterion (A) controls, and l_loc+2 covers the l
  ! content of that extra lambda for every AO (lmax_i is clamped to
  ! |a_i|+lambda_max, so pushing l alone above it is a no-op by
  ! construction). The reference against lambda_ref+4 is the plateau
  ! proof.
  ! The proof needs a G table above lambda_ref+4, and at criterion (A)'s
  ! defaults that table costs minutes (the moved bigI is O((l+lambda)^3)
  ! per entry); it is run when lambda_ref+4 <= ecp_proof_lam_max and
  ! otherwise the run SAYS it did not run it and relies on the lambda+4
  ! and l_loc+2 sweeps below, which are the same comparison one step
  ! narrower. A skipped proof is printed, never implied.
  if (lamref+4 <= ecp_proof_lam_max) then
    call ecp_bench_run(lamref+4, lref, 2*nrm, 60.d0, 60.d0, m1l, m1n, &
        status, nq, peak, ncen, ngemm, tsec)
    call ecp_mat_rel(rfl, rfn, m1l, m1n, rl, rn)
    write(6,'(A,1X,A,I0,1X,A,I0,1X,A,ES12.5,1X,A,ES12.5)') &
        'INFO ref_conv', 'lambda_ref', lamref, 'lambda_ref_plus4', &
        lamref+4, 'local', rl, 'nonlocal', rn
    if (max(rl,rn) > ecp_tol_sweep) then
      write(6,'(A,1X,A,1X,A,ES12.5)') 'FAIL', 'ref_convergence', &
          'maxrel', max(rl,rn)
      nfail = nfail+1
    endif
  else
    write(6,'(A,1X,A,1X,I0,1X,A,1X,I0)') 'INFO ref_conv_skipped', &
        'lambda_ref_plus4', lamref+4, 'proof_lam_max', &
        ecp_proof_lam_max
  endif
  ! The converged reference against the golden fixture, when one is
  ! named: with the default against the same golden (printed by
  ! $ecp\_tagged\_dump$) the two numbers decide the spec's task-6 row --
  ! if the REFERENCE is the one that disagrees with legacy, the golden
  ! difference is legacy's truncation; if the reference agrees and the
  ! default does not, it is the default's. Silent when ECP_GOLDEN is
  ! unset.
  call ecp_golden_classify('golden_ref', rfl, rfn)

  ! ---- the calibrated defaults, and the provisional bound ----------
  call ecp_bench_run(lam, iloc, nrm, rcf, scr, m0l, m0n, status, nq, &
      peak, ncen, ngemm, tsec)
  write(6,'(A,1X,ES12.5)') 'INFO default_maxabs_local', &
      maxval(abs(m0l))
  write(6,'(A,1X,ES12.5)') 'INFO default_maxabs_nonlocal', &
      maxval(abs(m0n))
  call ecp_mat_rel(m0l, m0n, rfl, rfn, rl, rn)
  write(6,'(A,1X,A,1X,ES12.5,1X,A,1X,ES12.5)') &
      'INFO acc_vs_ref_default', 'local', rl, 'nonlocal', rn
  write(6,'(A,1X,ES12.5,1X,A,I0)') 'INFO default_time_ao_matrix', tsec, &
      'n_gemm', ngemm
  write(6,'(A,1X,I0,1X,A,I0)') 'INFO default_nq', nq, 'ncentre', ncen
  if (status /= 0) then
    write(6,'(A,1X,A,1X,A,I0)') 'FAIL', 'task3_default', 'status', status
    nfail = nfail+1
  endif
  if (max(rl,rn) > ecp_tol_sweep) then
    write(6,'(A,1X,A,1X,A,ES12.5)') 'FAIL', 'acc_vs_ref_default', &
        'maxrel', max(rl,rn)
    nfail = nfail+1
  endif

  ! ---- the all-electron case, under every parameter set below ------
  ! (klocmax = kmax = 0: nothing to multiply, so every element of both
  ! matrices must stay a bitwise zero under any parameter)
  if (pseudo_klocmax == 0 .and. pseudo_kmax == 0) then
    call ecp_zero_check('default', m0l, m0n, nfail)
    call ecp_zero_check('reference', rfl, rfn, nfail)
  endif

  ! ---- one parameter at a time -------------------------------------
  call ecp_sweep('lambda_plus4', lam+4, iloc, nrm, rcf, scr, m0l, m0n, &
      m1l, m1n, nfail)
  call ecp_sweep('l_loc_plus2', lam, iloc+2, nrm, rcf, scr, m0l, m0n, &
      m1l, m1n, nfail)
  call ecp_sweep('nr_x2', lam, iloc, 2*nrm, rcf, scr, m0l, m0n, m1l, &
      m1n, nfail)
  call ecp_sweep('rc_factor_60', lam, iloc, nrm, 60.d0, scr, m0l, m0n, &
      m1l, m1n, nfail)
  call ecp_sweep('rc_factor_30', lam, iloc, nrm, 30.d0, scr, m0l, m0n, &
      m1l, m1n, nfail)
  call ecp_sweep('screen_60', lam, iloc, nrm, rcf, 60.d0, m0l, m0n, &
      m1l, m1n, nfail)
  call ecp_sweep('screen_30', lam, iloc, nrm, rcf, 30.d0, m0l, m0n, &
      m1l, m1n, nfail)

  ! ---- the lambda_max table, measured like the L one ---------------
  ! the second truncation: the change to lambda+2 and to the converged
  ! reference, with the time of the lambda run.
  !
  ! Both tables are SAMPLED and, above l_loc = ecp_tab_lmax, SKIPPED: at
  ! criterion (A)'s defaults a call costs (l_loc+1)^2 x (lambda+1) x nr,
  ! so the full 2..l_loc catalogue is affordable on the single-atom
  ! fixtures and not on CuH or on the 316-AO timing system. What the
  ! acceptance needs is the sweep table above (lambda+4, l_loc+2, nr x2,
  ! rc and screen), which is never sampled; the tables are the extra
  ! information, and the INFO line below says when they are missing.
  ! the binding-pair enumeration is data only and costs nothing, so it is
  ! printed even when the two tables below are skipped
  call ecp_binding_pairs(5)
  if (iloc > ecp_tab_lmax) then
    write(6,'(A,1X,A,1X,I0,1X,A,1X,I0)') 'INFO tables_skipped', &
        'l_loc', iloc, 'l_loc_max', ecp_tab_lmax
  else
  ilam_max = min(lam,lamtab)
  istep = max(1,ilam_max/4)
  do ilam = 2, ilam_max, istep
    call ecp_bench_run(ilam, iloc, nrm, rcf, scr, m0l, m0n, status, nq, &
        peak, ncen, ngemm, tsec)
    write(6,'(A,1X,I0,1X,A,ES12.5,1X,A,I0)') 'INFO lamtable_time', ilam, &
        's', tsec, 'n_gemm', ngemm
    call ecp_bench_run(ilam+2, iloc, nrm, rcf, scr, m1l, m1n, status, &
        nq, peak, ncen, ngemm, tsec)
    call ecp_mat_rel(m0l, m0n, m1l, m1n, rl, rn)
    write(6,'(A,1X,I0,1X,A,ES12.5,1X,A,ES12.5)') 'INFO lamtable', ilam, &
        'rel_local_vs_lamp2', rl, 'rel_nonlocal_vs_lamp2', rn
    call ecp_mat_rel(m0l, m0n, rfl, rfn, rl, rn)
    write(6,'(A,1X,I0,1X,A,ES12.5,1X,A,ES12.5)') 'INFO lamtable_vs_ref', &
        ilam, 'rel_local', rl, 'rel_nonlocal', rn
    if (ilam == lam) then
      call ecp_worst_vs_ref('lam_local', m0l, rfl)
    endif
  end do

  ! ---- the L_loc table ---------------------------------------------
  ilo_max = min(iloc,ltab)
  istep = max(2,ilo_max/4)
  do ilo = 2, ilo_max, istep
    call ecp_bench_run(lam, ilo, nrm, rcf, scr, m0l, m0n, status, nq, &
        peak, ncen, ngemm, tsec)
    write(6,'(A,1X,I0,1X,A,ES12.5,1X,A,I0)') 'INFO ltable_time', ilo, &
        's', tsec, 'n_gemm', ngemm
    call ecp_bench_run(lam, ilo+2, nrm, rcf, scr, m1l, m1n, status, nq, &
        peak, ncen, ngemm, tsec)
    call ecp_mat_rel(m0l, m0n, m1l, m1n, rl, rn)
    write(6,'(A,1X,I0,1X,A,ES12.5,1X,A,ES12.5)') 'INFO ltable', ilo, &
        'rel_local_vs_Lp2', rl, 'rel_nonlocal_vs_Lp2', rn
    call ecp_mat_rel(m0l, m0n, rfl, rfn, rl, rn)
    write(6,'(A,1X,I0,1X,A,ES12.5,1X,A,ES12.5)') 'INFO ltable_vs_ref', &
        ilo, 'rel_local', rl, 'rel_nonlocal', rn
    ! the binding pair of the DEFAULT truncation: the element that moves
    ! most between the default and the converged reference
    if (ilo == iloc) then
      call ecp_worst_vs_ref('local', m0l, rfl)
      call ecp_worst_vs_ref('nonlocal', m0n, rfn)
    endif
  end do
  end if
  ! the binding pair of the DEFAULT truncation, against the reference:
  ! printed with or without the tables
  call ecp_worst_vs_ref('local', m0l, rfl)
  call ecp_worst_vs_ref('nonlocal', m0n, rfn)

  ! ---- acceptance (b): new vs golden, with the exception list -------
  call ecp_golden_check(m0l, m0n, rfl, rfn, nfail)

  deallocate(m0l, m0n, m1l, m1n, rfl, rfn)

end subroutine ecp_task3_study


subroutine ecp_sweep(tag, lam, iloc, nrm, rcf, scr, m0l, m0n, m1l, &
    m1n, nfail)

  use ecp_integrals

  implicit none

  BEGIN_DOC
  ! One run of the study, against the default run: the parameter set is
  ! the default one with a single value changed, and the report is
  ! $max|d|/max|element|$ of the local and the non-local matrix, the
  ! wall time, and the number of dgemm calls.
  END_DOC

  character(len=*), intent(in) :: tag
  integer, intent(in) :: lam, iloc, nrm
  double precision, intent(in) :: rcf, scr
  double precision, intent(in) :: m0l(ao_num,ao_num), m0n(ao_num,ao_num)
  double precision, intent(out) :: m1l(ao_num,ao_num), m1n(ao_num,ao_num)
  integer, intent(inout) :: nfail

  integer :: status, nq, peak, ncen, ngemm
  double precision :: tsec, rl, rn

  PROVIDE ao_num
  PROVIDE pseudo_klocmax pseudo_kmax

  call ecp_bench_run(lam, iloc, nrm, rcf, scr, m1l, m1n, status, nq, &
      peak, ncen, ngemm, tsec)
  call ecp_mat_rel(m0l, m0n, m1l, m1n, rl, rn)
  write(6,'(A,1X,A,1X,A,ES12.5,1X,A,ES12.5,1X,A,ES12.5,1X,A,I0)') &
      'INFO sweep', trim(tag), 'rel_local', rl, 'rel_nonlocal', rn, &
      's', tsec, 'n_gemm', ngemm
  if (max(rl,rn) > ecp_tol_sweep) then
    write(6,'(A,1X,A,1X,A,ES12.5)') 'FAIL', 'sweep_'//trim(tag), &
        'maxrel', max(rl,rn)
    nfail = nfail+1
  endif
  if (pseudo_klocmax == 0 .and. pseudo_kmax == 0) then
    call ecp_zero_check('sweep_'//trim(tag), m1l, m1n, nfail)
  endif

end subroutine ecp_sweep


subroutine ecp_centre_rc(ic, rcf, rc, nterm)

  implicit none

  BEGIN_DOC
  ! The box radius of one centre, $R_C = \max_k \sqrt{rcf/\zeta_k}$ over
  ! its Gaussian terms with a non-zero coefficient, built exactly as
  ! $ecp\_ao\_matrix$ builds it, plus the number of such terms:
  ! $nterm = 0$ means the centre carries no ECP at all.
  END_DOC

  integer, intent(in) :: ic
  double precision, intent(in) :: rcf
  double precision, intent(out) :: rc
  integer, intent(out) :: nterm

  integer :: k, l

  PROVIDE pseudo_klocmax pseudo_kmax pseudo_lmax
  PROVIDE pseudo_v_k_transp pseudo_dz_k_transp
  PROVIDE pseudo_v_kl_transp pseudo_dz_kl_transp

  rc = 0.d0
  nterm = 0
  do k = 1, pseudo_klocmax
    if (pseudo_v_k_transp(k,ic) /= 0.d0) then
      if (pseudo_dz_k_transp(k,ic) > 0.d0) then
        nterm = nterm+1
        rc = max(rc,sqrt(rcf/pseudo_dz_k_transp(k,ic)))
      endif
    endif
  end do
  do l = 0, pseudo_lmax
    do k = 1, pseudo_kmax
      if (pseudo_v_kl_transp(k,l,ic) /= 0.d0) then
        if (pseudo_dz_kl_transp(k,l,ic) > 0.d0) then
          nterm = nterm+1
          rc = max(rc,sqrt(rcf/pseudo_dz_kl_transp(k,l,ic)))
        endif
      endif
    end do
  end do

end subroutine ecp_centre_rc


subroutine ecp_ao_ecp_geom(i, l_ao, al_min, al_max, ic_best, dist, &
    two_ad, ad2, scrval)

  use ecp_integrals, only: ecp_def_rc_factor

  implicit none

  BEGIN_DOC
  ! Geometry of one AO against the ECP centres: its angular momentum
  ! $|a_i|$, its smallest and largest primitive exponent, and the centre
  ! that MAXIMISES $2\alpha_{max}|A'-C|$ -- the number the spec's symptom
  ! table classifies on -- with that centre's $|A'-C|$, $2\alpha|A'-C|$,
  ! $\alpha A'^2$ and the screen argument
  ! $\alpha_{min}\max(0,|A'-C|-R_C)^2$ of the (AO, centre) pair.
  END_DOC

  integer, intent(in) :: i
  integer, intent(out) :: l_ao, ic_best
  double precision, intent(out) :: al_min, al_max, dist, two_ad, ad2
  double precision, intent(out) :: scrval

  integer :: ip, ic, nterm
  double precision :: ac(3), t, rc, dd, best

  PROVIDE ao_num ao_nucl ao_power ao_prim_num
  PROVIDE ao_expo_ordered_transp
  PROVIDE nucl_num nucl_coord

  l_ao = ao_power(i,1)+ao_power(i,2)+ao_power(i,3)
  al_min = 0.d0
  al_max = 0.d0
  do ip = 1, ao_prim_num(i)
    t = ao_expo_ordered_transp(ip,i)
    if (t <= 0.d0) cycle
    if (al_min == 0.d0) then
      al_min = t
    else
      al_min = min(al_min,t)
    endif
    al_max = max(al_max,t)
  end do
  ic_best = 0
  dist = 0.d0
  two_ad = 0.d0
  ad2 = 0.d0
  scrval = 0.d0
  best = -1.d0
  do ic = 1, nucl_num
    call ecp_centre_rc(ic, ecp_def_rc_factor, rc, nterm)
    if (nterm == 0) cycle
    ac(1) = nucl_coord(ao_nucl(i),1)-nucl_coord(ic,1)
    ac(2) = nucl_coord(ao_nucl(i),2)-nucl_coord(ic,2)
    ac(3) = nucl_coord(ao_nucl(i),3)-nucl_coord(ic,3)
    dd = sqrt(ac(1)*ac(1)+ac(2)*ac(2)+ac(3)*ac(3))
    t = 2.d0*al_max*dd
    if (t > best) then
      best = t
      ic_best = ic
      dist = dd
      two_ad = t
      ad2 = al_max*dd*dd
      scrval = al_min*max(0.d0,dd-rc)**2
    endif
  end do

end subroutine ecp_ao_ecp_geom


subroutine ecp_cls_line(tag, rank, i, j, idev)

  implicit none

  BEGIN_DOC
  ! One row of the spec's task-6 classification table: the element
  ! $(i,j)$, its deviation, and for each of the two AOs the numbers that
  ! say which row of the symptom table it belongs to -- the angular
  ! momentum, the largest primitive exponent, the binding centre, its
  ! $|A'-C|$, $2\alpha|A'-C|$ and $\alpha A'^2$.
  !
  ! The centre reported is, per AO, the one that maximises
  ! $2\alpha|A'-C|$: an element of a molecule with several ECP centres
  ! mixes them, so there is no single centre for the pair, and reporting
  ! each AO's own worst centre is the information the classification
  ! needs.
  END_DOC

  character(len=*), intent(in) :: tag
  integer, intent(in) :: rank, i, j
  double precision, intent(in) :: idev

  integer :: li, lj, ci, cj
  double precision :: aim, ai, ajm, aj, di, dj, ti, tj, a2i, a2j, si, sj

  call ecp_ao_ecp_geom(i, li, aim, ai, ci, di, ti, a2i, si)
  call ecp_ao_ecp_geom(j, lj, ajm, aj, cj, dj, tj, a2j, sj)

  write(6,'(A,1X,I0,1X,A,I5,1X,A,I5,1X,A,ES12.5,1X,A,ES12.5,'// &
      '1X,A,I2,1X,A,I4,1X,A,ES12.5,1X,A,ES12.5,1X,A,ES12.5,1X,'// &
      'A,ES12.5,1X,A,I2,1X,A,I4,1X,A,ES12.5,1X,A,ES12.5,1X,A,'// &
      'ES12.5)') 'INFO cls_'//trim(tag), rank, 'i', i, 'j', j, &
      'd', idev, 'ai', ai, 'li', li, 'ci', ci, 'di', di, 'two_adi', ti, &
      'ad2i', a2i, 'aj', aj, 'lj', lj, 'cj', cj, 'dj', dj, 'two_adj', &
      tj, 'ad2j', a2j

end subroutine ecp_cls_line


subroutine ecp_binding_pairs(nshow)

  use ecp_integrals, only: ecp_def_rc_factor, ecp_def_screen

  implicit none

  BEGIN_DOC
  ! The pairs the l truncation actually has to resolve, enumerated from
  ! the data instead of summarised: the $nshow$ largest $\alpha A'^2$
  ! over the (AO, primitive, ECP centre) triples that SURVIVE the
  ! screen, with $2\alpha A'$ next to them. A triple survives when
  ! $\alpha_{min}\max(0,|A-C|-R_C)^2 \le screen$, exactly the test of
  ! $ecp\_ao\_matrix$.
  !
  ! $A' = A_i - C$ and $\alpha$ is a primitive exponent. The centre's
  ! own AOs have $A' = 0$ and cannot bind (they are exact at any l);
  ! what binds is an AO away from the centre, so this table is the
  ! configuration-by-configuration comparison between two systems --
  ! cu4big's largest $\alpha A'^2$ against CuH's.
  END_DOC

  integer, intent(in) :: nshow

  integer :: i, ip, ic, nterm
  integer :: bi(nshow), bic(nshow), bprim(nshow), bli(nshow)
  double precision :: bd(nshow), bda(nshow), b2a(nshow), bal(nshow)
  double precision :: ac(3), dd, rc, al, aim, scr, key
  integer :: ntry, nsurv, kk, ipos

  PROVIDE ao_num ao_nucl ao_power ao_prim_num
  PROVIDE ao_expo_ordered_transp
  PROVIDE nucl_num nucl_coord

  ntry = 0
  nsurv = 0
  do kk = 1, nshow
    bd(kk) = -1.d0
    bi(kk) = 0
    bic(kk) = 0
    bprim(kk) = 0
    bli(kk) = 0
    bda(kk) = 0.d0
    b2a(kk) = 0.d0
    bal(kk) = 0.d0
  end do
  do ic = 1, nucl_num
    call ecp_centre_rc(ic, ecp_def_rc_factor, rc, nterm)
    if (nterm == 0) cycle
    do i = 1, ao_num
      ac(1) = nucl_coord(ao_nucl(i),1)-nucl_coord(ic,1)
      ac(2) = nucl_coord(ao_nucl(i),2)-nucl_coord(ic,2)
      ac(3) = nucl_coord(ao_nucl(i),3)-nucl_coord(ic,3)
      dd = sqrt(ac(1)*ac(1)+ac(2)*ac(2)+ac(3)*ac(3))
      aim = 0.d0
      do ip = 1, ao_prim_num(i)
        al = ao_expo_ordered_transp(ip,i)
        if (al <= 0.d0) cycle
        if (aim == 0.d0) then
          aim = al
        else
          aim = min(aim,al)
        endif
      end do
      scr = aim*max(0.d0,dd-rc)**2
      if (scr > ecp_def_screen) cycle
      nsurv = nsurv+1
      do ip = 1, ao_prim_num(i)
        al = ao_expo_ordered_transp(ip,i)
        if (al <= 0.d0) cycle
        ntry = ntry+1
        key = al*dd*dd
        if (key <= bd(nshow)) cycle
        ipos = nshow
        do while (ipos > 1)
          if (bd(ipos-1) >= key) exit
          ipos = ipos-1
        end do
        do kk = nshow, ipos+1, -1
          bd(kk) = bd(kk-1)
          bi(kk) = bi(kk-1)
          bic(kk) = bic(kk-1)
          bprim(kk) = bprim(kk-1)
          bli(kk) = bli(kk-1)
          bda(kk) = bda(kk-1)
          b2a(kk) = b2a(kk-1)
          bal(kk) = bal(kk-1)
        end do
        bd(ipos) = key
        bi(ipos) = i
        bic(ipos) = ic
        bprim(ipos) = ip
        bli(ipos) = ao_power(i,1)+ao_power(i,2)+ao_power(i,3)
        bda(ipos) = dd
        b2a(ipos) = 2.d0*al*dd
        bal(ipos) = al
      end do
    end do
  end do
  write(6,'(A,1X,I0,1X,A,I0)') 'INFO bind_pairs_tried', ntry, &
      'ao_centre_pairs_kept', nsurv
  do kk = 1, nshow
    if (bi(kk) == 0) cycle
    write(6,'(A,1X,I0,1X,A,I5,1X,A,I2,1X,A,I4,1X,A,I3,1X,A,ES12.5,'// &
        '1X,A,ES12.5,1X,A,ES12.5,1X,A,ES12.5)') 'INFO bind_pair', kk, &
        'ao', bi(kk), 'l', bli(kk), 'centre', bic(kk), 'prim', &
        bprim(kk), 'alpha', bal(kk), 'dA', bda(kk), 'two_alpha_dA', &
        b2a(kk), 'alpha_dA2', bd(kk)
  end do

end subroutine ecp_binding_pairs


subroutine ecp_tagged_dump()

  use ecp_integrals, only: ecp_default_params

  implicit none

  BEGIN_DOC
  ! The three tagged matrices of the EZFIO in use, ALWAYS printed, in
  ! `test_ecp`'s exact field widths, so that one invocation under the
  ! standard convention -- `qp_run test_ecp_kernel <ezfio>` -- is both
  ! the self-check and the acceptance-B golden diff. See the note in the
  ! doc of $test\_ecp\_kernel$: an output mode keyed on argv(1) cannot
  ! work, because argv(1) is the EZFIO directory.
  !
  ! The matrices are the production kernel's, at the calibrated defaults
  ! ($ecp\_default\_params$). Every timing and sweep table is printed
  ! before this, so filtering the tagged lines out of a long run loses
  ! none of the numbers.
  END_DOC

  integer :: lmax_ao, lam, iloc, nrm, status, nq, peak, ncen, ngemm
  integer :: i, j, ia, lam_capped
  double precision :: rcf, scr, tsec
  double precision, allocatable :: ml(:,:), mnl(:,:)

  PROVIDE ao_num
  PROVIDE ao_power
  PROVIDE pseudo_lmax

  call ecp_defaults(lam, iloc, nrm, rcf, scr, lam_capped, lmax_ao)
  allocate(ml(ao_num,ao_num), mnl(ao_num,ao_num))
  call ecp_bench_run(lam, iloc, nrm, rcf, scr, ml, mnl, status, nq, peak, &
      ncen, ngemm, tsec)
  write(6,'(A,1X,I0)') 'INFO dump_lambda_max', lam
  write(6,'(A,1X,I0)') 'INFO dump_l_loc', iloc
  write(6,'(A,1X,I0)') 'INFO dump_nr', nrm
  write(6,'(A,1X,I0)') 'INFO dump_status', status
  write(6,'(A,1X,ES12.5)') 'INFO dump_time_ao_matrix', tsec

  do j = 1, ao_num
    do i = 1, ao_num
      write(6,'(A,1X,I5,1X,I5,1X,ES24.16)') 'ECPL', i, j, ml(i,j)
    enddo
  enddo
  do j = 1, ao_num
    do i = 1, ao_num
      write(6,'(A,1X,I5,1X,I5,1X,ES24.16)') 'ECPNL', i, j, mnl(i,j)
    enddo
  enddo
  ! the sum too: the golden fixture carries all three tags, and a diff
  ! that compares only two of them reports the third as golden-only
  do j = 1, ao_num
    do i = 1, ao_num
      write(6,'(A,1X,I5,1X,I5,1X,ES24.16)') 'ECP', i, j, &
          ml(i,j)+mnl(i,j)
    enddo
  enddo

  call ecp_golden_classify('golden', ml, mnl)

  deallocate(ml, mnl)

end subroutine ecp_tagged_dump


subroutine ecp_golden_check(ml, mnl, rfl, rfn, nfail)

  implicit none

  BEGIN_DOC
  ! Acceptance (b), the golden fixture with an ENUMERATED exception list.
  !
  ! Two assertions, in this order:
  !
  !  (a) PRIMARY, and independent of the golden: the default truncation
  !      against the converged reference (lambda_ref, L_ref, 2nr, rc 60,
  !      screen 60) must agree to $10^{-12}$ relative. That is the check
  !      that says the kernel is right; the golden only says how far the
  !      legacy kernel is from it.
  !  (b) new against the golden: every element must agree to
  !      $10^{-8}$ EXCEPT the ones listed in the fixtures
  !      `<golden>.exceptions` file, which are the elements where the
  !      LEGACY truncation is measurably off the converged answer. On a
  !      listed element the requirement is not "small" but "ours equals
  !      the reference": $|new-ref| \le 10^{-12}$ and the observed
  !      $|new-golden|$ equal to the $|ref-golden|$ stored in the list
  !      within 20%. The list is evidence, so it is neither widened nor
  !      deleted: an unlisted element above the tolerance is a $FAIL$, and
  !      so is a listed element that no longer disagrees (a stale list
  !      would hide a regression), and so is a listed element whose
  !      stored deviation no longer matches the measurement.
  !
  ! The exception file is derived from ECP_GOLDEN (suffix .golden ->
  ! .exceptions) and may be absent: then the list is empty, which is what
  ! the cu / i / h2o fixtures use. Format, free form, '#' comments:
  !
  !     ECPNL  i  j  |ref-golden|   <reason, ignored>
  !
  ! The same key as the tagged dump ($tag$, $i$, $j$), so the list is
  ! checked against the file it excuses, not against a matrix index.
  END_DOC

  double precision, intent(in) :: ml(ao_num,ao_num)
  double precision, intent(in) :: mnl(ao_num,ao_num)
  double precision, intent(in) :: rfl(ao_num,ao_num)
  double precision, intent(in) :: rfn(ao_num,ao_num)
  integer, intent(inout) :: nfail

  integer, parameter :: nexcmax = 64
  integer, parameter :: nkeep = 20
  integer :: nex, nused, nunexp, i, j, k, kk, st, lg, igold
  integer :: exi(nexcmax), exj(nexcmax)
  integer :: bi(nkeep), bj(nkeep), bk(nkeep), nb, ipos
  double precision :: exd(nexcmax), d, dl, dn, rl, rn, mx
  double precision :: bd(nkeep), vgold, vnew
  double precision, parameter :: tol = 1.d-8
  double precision, parameter :: tol_ref = 1.d-12
  double precision, parameter :: tol_reld = 0.2d0
  double precision, allocatable :: gl(:,:), gnl(:,:)
  character(len=512) :: path, epath, line
  character(len=8) :: ltag, etag(nexcmax)
  logical :: excused, used(nexcmax)

  PROVIDE ao_num

  call get_environment_variable('ECP_GOLDEN', path, length=lg, &
      status=st)
  if (st /= 0 .or. lg == 0) then
    write(6,'(A)') 'INFO golden_check SKIPPED_no_ECP_GOLDEN'
    return
  endif

  ! ---- (a) the default against the converged reference -------------
  ! normalised by the largest element of the reference, so the number is
  ! comparable between a single-atom fixture and a molecule
  dl = 0.d0
  dn = 0.d0
  mx = 0.d0
  do j = 1, ao_num
    do i = 1, ao_num
      dl = max(dl,abs(ml(i,j)-rfl(i,j)))
      dn = max(dn,abs(mnl(i,j)-rfn(i,j)))
      mx = max(mx,abs(rfl(i,j)),abs(rfn(i,j)))
    end do
  end do
  rl = dl/max(mx,1.d-300)
  rn = dn/max(mx,1.d-300)
  write(6,'(A,1X,A,1X,ES12.5,1X,A,1X,ES12.5)') 'INFO golden_vs_ref', &
      'rel_local', rl, 'rel_nonlocal', rn
  if (max(rl,rn) > tol_ref) then
    write(6,'(A,1X,A,1X,A,ES12.5)') 'FAIL', 'default_vs_ref', 'maxrel', &
        max(rl,rn)
    nfail = nfail+1
  endif

  allocate(gl(ao_num,ao_num), gnl(ao_num,ao_num))
  gl = 0.d0
  gnl = 0.d0
  open(unit=17, file=trim(path), status='old', action='read', &
      iostat=st)
  if (st /= 0) then
    write(6,'(A,1X,A)') 'FAIL', 'golden_unreadable '//trim(path)
    nfail = nfail+1
    deallocate(gl, gnl)
    return
  endif
  igold = 0
  do
    read(17,'(A)',iostat=st) line
    if (st /= 0) exit
    read(line,*,iostat=st) ltag, i, j, vgold
    if (st /= 0) cycle
    if (i < 1 .or. i > ao_num .or. j < 1 .or. j > ao_num) cycle
    if (ltag == 'ECPL') then
      gl(i,j) = vgold
      igold = igold+1
    elseif (ltag == 'ECPNL') then
      gnl(i,j) = vgold
      igold = igold+1
    endif
  end do
  close(17)
  if (igold /= 2*ao_num*ao_num) then
    write(6,'(A,1X,I0,1X,A,I0)') 'FAIL', 'golden_incomplete lines', &
        igold, 'expected', 2*ao_num*ao_num
    nfail = nfail+1
  endif

  ! ---- the exception list, when the fixture carries one ------------
  nex = 0
  epath = trim(path)
  k = 0
  do i = len_trim(epath), 1, -1
    if (epath(i:i) == '.') then
      k = i
      exit
    endif
  end do
  if (k > 0) then
    epath = epath(1:k-1)//'.exceptions'
  else
    epath = trim(epath)//'.exceptions'
  endif
  open(unit=18, file=trim(epath), status='old', action='read', &
      iostat=st)
  if (st == 0) then
    do
      read(18,'(A)',iostat=st) line
      if (st /= 0) exit
      line = adjustl(line)
      if (line(1:1) == '#' .or. len_trim(line) == 0) cycle
      if (nex >= nexcmax) then
        write(6,'(A,1X,A,I0)') 'FAIL', 'golden_exceptions_toomany', &
            nexcmax
        nfail = nfail+1
        exit
      endif
      read(line,*,iostat=st) ltag, i, j, d
      if (st /= 0) cycle
      nex = nex+1
      etag(nex) = ltag
      exi(nex) = i
      exj(nex) = j
      exd(nex) = abs(d)
    end do
    close(18)
  endif
  write(6,'(A,1X,I0,1X,A)') 'INFO golden_exception_list', nex, &
      trim(epath)
  used = .false.

  ! ---- (b) the diff, with the enumerated exceptions ----------------
  nunexp = 0
  nused = 0
  nb = 0
  bd = 0.d0
  bi = 0
  bj = 0
  bk = 0
  do kk = 1, 2
    do j = 1, ao_num
      do i = 1, ao_num
        if (kk == 1) then
          d = abs(ml(i,j)-gl(i,j))
          mx = abs(rfl(i,j)-gl(i,j))
          vnew = ml(i,j)
          ltag = 'ECPL'
          rl = abs(ml(i,j)-rfl(i,j))
        else
          d = abs(mnl(i,j)-gnl(i,j))
          mx = abs(rfn(i,j)-gnl(i,j))
          vnew = mnl(i,j)
          ltag = 'ECPNL'
          rl = abs(mnl(i,j)-rfn(i,j))
        endif
        excused = .false.
        if (d > tol .and. d > 1.d-12*abs(vnew)) then
          do k = 1, nex
            if (etag(k) == ltag .and. exi(k) == i .and. exj(k) == j) then
              excused = .true.
              used(k) = .true.
              nused = nused+1
              exit
            endif
          end do
          if (excused) then
            ! ours must equal the reference, and the stored deviation
            ! must still describe the golden
            if (rl > tol_ref .or. mx <= 0.d0) then
              write(6,'(A,1X,A,1X,A,I0,1X,I0,1X,A,ES12.5)') 'FAIL', &
                  'golden_exception_not_ref', trim(ltag), i, j, &
                  'new_minus_ref', rl
              nfail = nfail+1
            endif
            if (abs(mx-exd(k)) > tol_reld*exd(k)+1.d-14) then
              write(6,'(A,1X,A,1X,A,I0,1X,I0,1X,A,ES12.5,1X,A,ES12.5)&
                  ') 'FAIL', 'golden_exception_stale', trim(ltag), i, j, &
                  'stored', exd(k), 'measured', mx
              nfail = nfail+1
            endif
          else
            nunexp = nunexp+1
            if (nb < nkeep) then
              nb = nb+1
              bi(nb) = i
              bj(nb) = j
              bk(nb) = kk
              bd(nb) = d
            endif
          endif
        endif
      end do
    end do
  end do

  write(6,'(A,1X,I0,1X,A,I0,1X,A,I0)') 'INFO golden_unexpected', &
      nunexp, 'excused', nused, 'listed', nex
  if (nunexp > 0) then
    write(6,'(A,1X,A,1X,A,I0,1X,A,ES12.5)') 'FAIL', 'golden_unexpected', &
        'n', nunexp, 'worst', maxval(bd)
    do kk = 1, nb
      write(6,'(A,1X,I0,1X,I0,1X,I0,1X,ES12.5)') 'INFO golden_unexpected_elem', &
          bk(kk), bi(kk), bj(kk), bd(kk)
    end do
    nfail = nfail+1
  endif
  do k = 1, nex
    if (used(k)) cycle
    write(6,'(A,1X,A,1X,A,I0,1X,I0,1X,A,ES12.5)') 'FAIL', &
        'golden_exception_unused', trim(etag(k)), exi(k), exj(k), &
        'stored', exd(k)
    nfail = nfail+1
  end do

  deallocate(gl, gnl)

end subroutine ecp_golden_check


subroutine ecp_golden_classify(tag, ml, mnl)

  implicit none

  BEGIN_DOC
  ! The spec's task-6 classification table, on request: with the
  ! ENVIRONMENT variable $ECP\_GOLDEN$ set to a golden fixture,
  ! $test\_ecp\_kernel$ compares its two matrices with that file (its
  ! $ECPL$/$ECPNL$ lines; $ECP$ is their sum and adds nothing) and
  ! prints
  !
  !   - the raw $max|d|$ of each part and the number of elements the
  !     acceptance rule ($|d| > tol$ and $> 10^{-12}|new|$) rejects,
  !   - the 20 largest deviations, local and non-local together, each
  !     with the numbers of the spec's symptom table: $|d|$ next to
  !     $2\alpha|A'-C|$ and $\alpha A'^2$ of both AOs, their angular
  !     momentum and the binding centre index.
  !
  ! $tag$ prefixes every line, so the same table can be printed for the
  ! default matrices ($golden$), for the converged reference
  ! ($golden\_ref$: that is the number that says whether a golden
  ! difference is legacy's truncation or the default's), and for any
  ! other pair.
  !
  ! The environment is the only key an optional diagnostic may use: argv
  ! belongs to $qp\_run$, whose argv(1) is the EZFIO. This block only
  ! ADDS $INFO$ lines, so no diff ever sees it.
  END_DOC

  character(len=*), intent(in) :: tag
  double precision, intent(in) :: ml(ao_num,ao_num)
  double precision, intent(in) :: mnl(ao_num,ao_num)

  integer, parameter :: nkeep = 20
  integer :: i, j, kk, ipos, nb, kpart, igold, nover, ncmp
  integer :: bi(nkeep), bj(nkeep), bk(nkeep)
  double precision :: d, dl, dn, vgold, bd(nkeep)
  double precision, parameter :: tol = 1.d-8
  double precision, allocatable :: gl(:,:), gnl(:,:)
  character(len=512) :: path, line
  character(len=8) :: ltag
  integer :: st, lg
  logical :: donel, donen

  PROVIDE ao_num

  call get_environment_variable('ECP_GOLDEN', path, length=lg, &
      status=st)
  if (st /= 0 .or. lg == 0) return

  allocate(gl(ao_num,ao_num), gnl(ao_num,ao_num))
  gl = 0.d0
  gnl = 0.d0
  open(unit=17, file=trim(path), status='old', action='read', &
      iostat=st)
  if (st /= 0) then
    write(6,'(A,1X,A,1X,A)') 'INFO '//trim(tag), 'UNREADABLE', &
        trim(path)
    deallocate(gl, gnl)
    return
  endif
  igold = 0
  do
    read(17,'(A)',iostat=st) line
    if (st /= 0) exit
    read(line,*,iostat=st) ltag, i, j, vgold
    if (st /= 0) cycle
    if (i < 1 .or. i > ao_num .or. j < 1 .or. j > ao_num) cycle
    if (ltag == 'ECPL') then
      gl(i,j) = vgold
      igold = igold+1
    elseif (ltag == 'ECPNL') then
      gnl(i,j) = vgold
      igold = igold+1
    endif
  end do
  close(17)
  write(6,'(A,1X,I0,1X,A,I0,1X,A,I0)') 'INFO '//trim(tag)//'_lines', &
      igold, 'expected', 2*ao_num*ao_num, 'ao_num', ao_num

  ! ---- the raw maxima and the acceptance count ----------------------
  dl = 0.d0
  dn = 0.d0
  nover = 0
  ncmp = 0
  do j = 1, ao_num
    do i = 1, ao_num
      dl = max(dl,abs(ml(i,j)-gl(i,j)))
      dn = max(dn,abs(mnl(i,j)-gnl(i,j)))
      ncmp = ncmp+2
      if (abs(ml(i,j)-gl(i,j)) > tol) then
        if (abs(ml(i,j)-gl(i,j)) > 1.d-12*abs(ml(i,j))) then
          nover = nover+1
        endif
      endif
      if (abs(mnl(i,j)-gnl(i,j)) > tol) then
        if (abs(mnl(i,j)-gnl(i,j)) > 1.d-12*abs(mnl(i,j))) then
          nover = nover+1
        endif
      endif
    end do
  end do
  write(6,'(A,1X,ES12.5,1X,A,ES12.5)') 'INFO '//trim(tag)// &
      '_maxabs_local', dl, 'maxabs_nonlocal', dn
  write(6,'(A,1X,I0,1X,A,I0,1X,A,ES12.5)') 'INFO '//trim(tag)// &
      '_compared', ncmp, 'over_tol', nover, 'tol', tol

  ! ---- the 20 largest deviations, both parts together ---------------
  nb = 0
  bd = 0.d0
  bi = 0
  bj = 0
  bk = 0
  do kpart = 1, 2
    do j = 1, ao_num
      do i = 1, ao_num
        if (kpart == 1) then
          d = abs(ml(i,j)-gl(i,j))
        else
          d = abs(mnl(i,j)-gnl(i,j))
        endif
        if (nb >= nkeep) then
          if (d <= bd(nkeep)) cycle
        endif
        ipos = nkeep
        do while (ipos > 1)
          if (bd(ipos-1) >= d) exit
          ipos = ipos-1
        end do
        do kk = nkeep, ipos+1, -1
          bd(kk) = bd(kk-1)
          bi(kk) = bi(kk-1)
          bj(kk) = bj(kk-1)
          bk(kk) = bk(kk-1)
        end do
        bd(ipos) = d
        bi(ipos) = i
        bj(ipos) = j
        bk(ipos) = kpart
        nb = nb+1
        if (nb > nkeep) nb = nkeep
      end do
    end do
  end do

  donel = .false.
  donen = .false.
  do kk = 1, nb
    if (bk(kk) == 1) then
      if (.not. donel) then
        donel = .true.
        write(6,'(A,1X,I0,1X,I0,1X,A,ES12.5,1X,A,ES12.5)') &
            'INFO '//trim(tag)//'_worst_local', bi(kk), bj(kk), &
            'golden', &
            gl(bi(kk),bj(kk)), 'new', ml(bi(kk),bj(kk))
      endif
    elseif (bk(kk) == 2) then
      if (.not. donen) then
        donen = .true.
        write(6,'(A,1X,I0,1X,I0,1X,A,ES12.5,1X,A,ES12.5)') &
            'INFO '//trim(tag)//'_worst_nonlocal', bi(kk), bj(kk), &
            'golden', &
            gnl(bi(kk),bj(kk)), 'new', mnl(bi(kk),bj(kk))
      endif
    endif
  end do

  do kk = 1, nb
    if (bi(kk) == 0) cycle
    if (bk(kk) == 1) then
      call ecp_cls_line(trim(tag)//'_local', kk, bi(kk), bj(kk), &
          bd(kk))
    else
      call ecp_cls_line(trim(tag)//'_nonlocal', kk, bi(kk), bj(kk), &
          bd(kk))
    endif
  end do

  deallocate(gl, gnl)

end subroutine ecp_golden_classify
