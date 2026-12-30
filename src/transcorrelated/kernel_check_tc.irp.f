! ---

program kernel_check_tc
 use sizet
 use bitmasks
 use selection_types
 implicit none
 BEGIN_DOC
 ! Unit check of the transcorrelated body set of the CIPSI selection
 ! kernel (cipsi_tc_bi_ortho/kernel_tc.irp.f), on the wave function
 ! stored in the EZFIO directory given to `qp run kernel_check_tc
 ! <ezfio>`; see tests/tc/tools/kernel_check.bats.
 !
 ! It is meant for a tau=0 run: `jastrow env_type = Prod_Gauss` with
 ! `env_expo = 0` at every nucleus, which makes the Jastrow factor 1 and
 ! H_tc = H (the protocol of the energy-level tau=0 check,
 ! tests/tc/tools/tau0_check.py). On that file, with the fixed list of
 ! the first 10 determinants of psi_det and for every ordered pair
 ! (generator i, candidate j):
 !
 !  * kernel_elem_l == kernel_elem_r, to 1e-14 relative: at u = 0 the
 !    Hamiltonian is symmetric again, and this is the check an
 !    energy-only tau=0 test cannot make, an energy being quadratic in
 !    the element and blind to a swapped side;
 !  * each element equals the value the fork accumulates today, i.e. the
 !    two outputs of
 !    htilde_mu_mat_opt_bi_ortho_no_3e_both(det_j, det_i, ...), the call
 !    of get_d0_transp.irp.f:53 and get_d1_transp.irp.f:352, whose first
 !    output feeds mat_r and whose second feeds mat_l;
 !  * kernel_diag equals diag_htilde_mu_mat_fock_bi_ortho(det_j), the
 !    call of selection.irp.f:922;
 !  * kernel_e0 equals eigval_right_tc_bi_orth, the array the fork
 !    installs as pt2_E0_denominator (energy.irp.f:16);
 !  * psi_selectors_coef_l/_r equal the two slabs of
 !    psi_selectors_coef_transp_tc, the array the fork passes to get_d*,
 !    and sum_i l_i r_i = 1 for every state, the bi-orthonormality the
 !    selection assumes;
 !  * the data-source audit of the T5b rewire: the core driver reads
 !    psi_det_sorted where the fork read psi_det_sorted_tc, and pairs it
 !    with psi_selectors_coef_l; at tau = 0 with N_states = 1 the two
 !    sort keys are monotone transforms of each other, so the two
 !    permutations must be identical. For N_states > 1, determinant
 !    identity and both sort keys are checked through their order maps;
 !  * the singles route of splash_p (T5b, D-SING option b): with a
 !    one-hole mask of det_i and one particle p, the values the
 !    transcorrelated arm accumulates are kernel_elem_l/_r(det_i,
 !    alpha), equal element-wise at tau = 0 and equal to the fork's
 !    htilde ..._both outputs;
 !  * the Ruling 5 hooks: kernel_accumulate reproduces the fork's split
 !    of the two-sided quotient by sign (plain root) and core's
 !    accounting (shifted root, pinned by flipping the
 !    tc_keywords/pt2_en_root key in place), and kernel_weight
 !    reproduces the fork's weight_selection cases, all bit for bit.
 !
 ! The measured maxima and the per-pair values are printed; the exit
 ! status is 0 only when every check passes (`stop 1` otherwise).
 END_DOC

 integer, parameter :: n_check = 10

 integer(size_t) :: i, j, n, pos
 integer :: k, n_fail, n_map
 integer :: kw, kb, n_sing
 integer(size_t) :: h1, p1
 integer(bit_kind), allocatable :: dets(:,:,:)
 integer(bit_kind) :: mask_s(N_int,2), det_a(N_int,2)
 double precision, allocatable :: fock_diag_tmp(:,:)
 double precision :: vl, vr, fl, fr, vd, fd, s
 double precision :: hmono, htwoe, hthree
 double precision :: err, max_lr, max_fl, max_fr, max_diag
 double precision :: max_e0, max_cl, max_cr, max_norm
 double precision :: max_sl, max_sfl, max_sfr
 double precision :: max_map_tc, max_map_generic, max_cross_key
 integer :: n_perm
 logical :: ok
 type(pt2_type) :: pt2_ref, pt2_hook
 double precision :: e_pert(N_states), coef(N_states)
 double precision :: psi_h_alpha, alpha_h_psi, s_weight(N_states,N_states)
 double precision :: c0(N_states), w_hook, w_ref
 logical :: is_cfg
 integer :: ws, icfg, ws_save
 logical :: en_root_save

 ! the wave function stored in the EZFIO file, not a fresh one
 read_wf = .True.
 touch read_wf
 PROVIDE N_int N_states mo_num
 PROVIDE N_det psi_det
 PROVIDE eigval_right_tc_bi_orth
 PROVIDE psi_selectors_coef_l psi_selectors_coef_r kernel_e0
 PROVIDE psi_selectors_coef_transp_tc
 PROVIDE psi_det_sorted psi_det_sorted_tc
 PROVIDE psi_det_sorted_order psi_det_sorted_tc_order
 PROVIDE psi_average_norm_contrib psi_average_norm_contrib_tc
 PROVIDE psi_average_norm_contrib_sorted psi_average_norm_contrib_sorted_tc
 PROVIDE N_states weight_selection c0_weight pt2_en_root

 if (N_det < 1) then
   print *, 'FAIL kernel_check_tc: no determinant in the EZFIO file'
   stop 1
 endif

 n_fail = 0
 n = min(N_det, int(n_check,size_t))
 allocate(dets(N_int,2,n))
 allocate(fock_diag_tmp(2,mo_num+1))
 do i = 1, n
   dets(:,:,i) = psi_det(:,:,i)
 enddo
 ! the transcorrelated kernel_diag must ignore its Fock argument, so a
 ! zero array is the sharpest probe: a body that read it would return 0
 fock_diag_tmp = 0.d0

 max_lr = 0.d0
 max_fl = 0.d0
 max_fr = 0.d0
 do i = 1, n
   do j = 1, n
     call kernel_elem_l(dets(1,1,i), dets(1,1,j), vl)
     call kernel_elem_r(dets(1,1,i), dets(1,1,j), vr)
     ! the fork's call: key_j = det_j on the left, so the first output
     ! is the value of mat_r and the second the value of mat_l
     call htilde_mu_mat_opt_bi_ortho_no_3e_both(dets(1,1,j), &
       dets(1,1,i), N_int, fr, fl)
     print '(A,I2,1X,I2,4(1X,ES24.16))', 'pair ', int(i,4), int(j,4), &
       fl, vl, fr, vr
     err = dabs(vl-vr) / max(1.d0, dabs(vl), dabs(vr))
     max_lr = max(max_lr, err)
     err = dabs(fl-vl) / max(1.d0, dabs(fl), dabs(vl))
     max_fl = max(max_fl, err)
     err = dabs(fr-vr) / max(1.d0, dabs(fr), dabs(vr))
     max_fr = max(max_fr, err)
   enddo
 enddo

 max_diag = 0.d0
 do i = 1, n
   do j = 1, n
     call kernel_diag(dets(1,1,i), dets(1,1,j), fock_diag_tmp, vd)
     call diag_htilde_mu_mat_fock_bi_ortho(N_int, dets(1,1,j), &
       hmono, htwoe, hthree, fd)
     err = dabs(vd-fd) / max(1.d0, dabs(fd))
     max_diag = max(max_diag, err)
   enddo
 enddo

 max_e0 = 0.d0
 do k = 1, N_states
   err = dabs(kernel_e0(k)-eigval_right_tc_bi_orth(k)) &
     / max(1.d0, dabs(eigval_right_tc_bi_orth(k)))
   max_e0 = max(max_e0, err)
 enddo

 ! the fork passes psi_selectors_coef_transp_tc(1,1,interesting(i)) as a
 ! (N_states,2) actual: slab 1 is the left coefficient, slab 2 the right
 max_cl = 0.d0
 max_cr = 0.d0
 max_norm = 0.d0
 do k = 1, N_states
   s = 0.d0
   do i = 1, N_det
     err = dabs(psi_selectors_coef_l(k,i)-psi_selectors_coef_transp_tc(k,1,i))
     max_cl = max(max_cl, err)
     err = dabs(psi_selectors_coef_r(k,i)-psi_selectors_coef_transp_tc(k,2,i))
     max_cr = max(max_cr, err)
     s = s + psi_selectors_coef_l(k,i) * psi_selectors_coef_r(k,i)
   enddo
   max_norm = max(max_norm, dabs(s-1.d0))
 enddo

  ! T5b data-source audit: the rewired driver reads psi_det_sorted
  ! (core provider, key psi_coef**2) where the fork read
  ! psi_det_sorted_tc (key |l.r|). For N_states = 1 at tau = 0 the
  ! keys are monotone transforms and the permutations must coincide.
  ! For multiple states we instead check each order map and its keys.
  n_perm = 0
  n_map = 0
  max_map_tc = 0.d0
  max_map_generic = 0.d0
  max_cross_key = 0.d0
  do i = 1, N_det
    do k = 1, N_int
      if (psi_det_sorted(k,1,i) /= psi_det_sorted_tc(k,1,i)) then
        n_perm = n_perm + 1
      endif
      if (psi_det_sorted(k,2,i) /= psi_det_sorted_tc(k,2,i)) then
        n_perm = n_perm + 1
      endif
    enddo
    max_cross_key = max(max_cross_key, dabs(&
      psi_average_norm_contrib_sorted(i) - &
      psi_average_norm_contrib_sorted_tc(i)))
  enddo

  ! The order arrays map original determinant i to sorted position pos.
  ! Check bit identity and the key transported by that map explicitly.
  do i = 1, N_det
    pos = int(psi_det_sorted_tc_order(i), size_t)
    if (pos < 1_size_t .or. pos > N_det) then
      n_map = n_map + 1
      cycle
    endif
    do k = 1, N_int
      if (psi_det_sorted_tc(k,1,pos) /= psi_det(k,1,i)) n_map = n_map + 1
      if (psi_det_sorted_tc(k,2,pos) /= psi_det(k,2,i)) n_map = n_map + 1
    enddo
    err = dabs(psi_average_norm_contrib_sorted_tc(pos) - &
      psi_average_norm_contrib_tc(i))
    max_map_tc = max(max_map_tc, err)
    if (err > 1.d-12) n_map = n_map + 1
  enddo
  do i = 1, N_det
    pos = psi_det_sorted_order(i)
    if (pos < 1_size_t .or. pos > N_det) then
      n_map = n_map + 1
      cycle
    endif
    do k = 1, N_int
      if (psi_det_sorted(k,1,pos) /= psi_det(k,1,i)) n_map = n_map + 1
      if (psi_det_sorted(k,2,pos) /= psi_det(k,2,i)) n_map = n_map + 1
    enddo
    err = dabs(psi_average_norm_contrib_sorted(pos) - &
      psi_average_norm_contrib(i))
    max_map_generic = max(max_map_generic, err)
    if (err > 1.d-12) n_map = n_map + 1
  enddo

  ! T5b, D-SING option b: the singles route of splash_p.  A one-hole
  ! mask of det_i (the shape select_singles builds) plus one particle
  ! p: the transcorrelated arm accumulates kernel_elem_l/_r(det_i,
  ! alpha); at tau = 0 they must be equal element-wise and equal to the
  ! fork's htilde ..._both outputs, as in the pair check above.
  max_sl = 0.d0
  max_sfl = 0.d0
  max_sfr = 0.d0
  n_sing = 0
  do i = 1, n
    ! the hole: the lowest occupied orbital of spin 1 of det_i
    if (dets(1,1,i) == 0_bit_kind) cycle
    h1 = trailz(dets(1,1,i)) + 1_size_t
    call apply_hole(dets(1,1,i), 1, h1, mask_s, ok, N_int)
    ! the second particle: the next orbital unoccupied in the mask
    p1 = 0_size_t
    do j = 1, mo_num
      kw = int(shiftr(j-1_size_t, bit_kind_shift), 4) + 1
      kb = int(j - shiftl(int(kw-1,8), bit_kind_shift) - 1_size_t, 4)
      if (iand(mask_s(kw,1), shiftl(1_bit_kind, kb)) == 0_bit_kind) then
        if (p1 == 0_size_t) then
          p1 = j
        else
          call apply_particle(mask_s, 1, j, det_a, ok, N_int)
          call kernel_elem_l(dets(1,1,i), det_a, vl)
          call kernel_elem_r(dets(1,1,i), det_a, vr)
          call htilde_mu_mat_opt_bi_ortho_no_3e_both(det_a, &
            dets(1,1,i), N_int, fr, fl)
          err = dabs(vl-vr) / max(1.d0, dabs(vl), dabs(vr))
          max_sl = max(max_sl, err)
          err = dabs(fl-vl) / max(1.d0, dabs(fl), dabs(vl))
          max_sfl = max(max_sfl, err)
          err = dabs(fr-vr) / max(1.d0, dabs(fr), dabs(vr))
          max_sfr = max(max_sfr, err)
          n_sing = n_sing + 1
          exit
        endif
      endif
    enddo
  enddo

 print '(A,I0,A,I0)', 'pairs checked : ', int(n*n,4), &
   '   determinants : ', int(n,4)
 print '(A,ES24.16)', 'max |kernel_elem_l - kernel_elem_r|       = ', max_lr
 print '(A,ES24.16)', 'max |fork mat_l - kernel_elem_l|          = ', max_fl
 print '(A,ES24.16)', 'max |fork mat_r - kernel_elem_r|          = ', max_fr
 print '(A,ES24.16)', 'max |kernel_diag - fork diagonal|         = ', max_diag
 print '(A,ES24.16)', 'max |kernel_e0 - eigval_right_tc_bi_orth|= ', max_e0
 print '(A,ES24.16)', 'max |coef_l - transp_tc slab 1|           = ', max_cl
 print '(A,ES24.16)', 'max |coef_r - transp_tc slab 2|           = ', max_cr
  print '(A,ES24.16)', 'max |sum_i l_i r_i - 1|                   = ', max_norm
  print '(A,I0,A)', 'psi_det_sorted /= psi_det_sorted_tc at ', &
    n_perm, ' positions'
  print '(A,ES24.16)', 'max TC order-map key error = ', max_map_tc
  print '(A,ES24.16)', 'max generic order-map key error = ', &
    max_map_generic
  print '(A,ES24.16)', 'max cross-source sort-key difference = ', &
    max_cross_key
  print '(A,I0,A)', 'singles-element pairs checked              = ', n_sing
  print '(A,ES24.16)', 'max |sing elem_l - elem_r|                 = ', max_sl
  print '(A,ES24.16)', 'max |sing fork mat_l - elem_l|             = ', max_sfl
  print '(A,ES24.16)', 'max |sing fork mat_r - elem_r|             = ', max_sfr

 if (max_lr > 1.d-14) then
   print *, 'FAIL kernel_elem_l /= kernel_elem_r'
   n_fail = n_fail + 1
 endif
 if (max_fl > 1.d-14) then
   print *, 'FAIL kernel_elem_l /= the fork mat_l value'
   n_fail = n_fail + 1
 endif
 if (max_fr > 1.d-14) then
   print *, 'FAIL kernel_elem_r /= the fork mat_r value'
   n_fail = n_fail + 1
 endif
 if (max_diag > 1.d-14) then
   print *, 'FAIL kernel_diag /= the fork diagonal'
   n_fail = n_fail + 1
 endif
 if (max_e0 > 1.d-14) then
   print *, 'FAIL kernel_e0 /= eigval_right_tc_bi_orth'
   n_fail = n_fail + 1
 endif
 if (max_cl > 1.d-14 .or. max_cr > 1.d-14) then
   print *, 'FAIL the metric coefficients are not the fork arrays'
   n_fail = n_fail + 1
 endif
 if (max_norm > 1.d-12) then
   print *, 'FAIL sum_i l_i r_i /= 1'
   n_fail = n_fail + 1
 endif
  if (N_states == 1 .and. n_perm > 0) then
    print *, 'FAIL psi_det_sorted is not psi_det_sorted_tc'
    n_fail = n_fail + 1
  endif
  if (n_map > 0) then
    print *, 'FAIL determinant identity or sort-key order map'
    n_fail = n_fail + 1
  endif
  if (max_sl > 1.d-14 .or. max_sfl > 1.d-14 .or. max_sfr > 1.d-14) then
    print *, 'FAIL the splash_p singles elements are not the fork values'
    n_fail = n_fail + 1
  endif

 if (n_fail > 0) then
   print *, 'FAIL kernel_check_tc: ', n_fail, ' check(s) failed'
   stop 1
 endif
 print *, 'PASS kernel_elem_l == kernel_elem_r at tau=0'
 print *, 'PASS the kernel reproduces the fork values'
 if (N_states == 1) then
   print *, 'PASS psi_det_sorted == psi_det_sorted_tc and the singles ' // &
     'elements reproduce the fork values'
 else
   print *, 'PASS determinant and sort-key maps for N_states > 1'
   print *, 'PASS the singles elements reproduce the fork values'
 endif

 ! Ruling 5: the two hooks the driver calls per candidate and state.
 ! The transcorrelated bodies must reproduce the fork's block, bit for
 ! bit: the references below are the fork's own code (deleted
 ! cipsi_tc_bi_ortho/selection.irp.f) evaluated on the same inputs.
 call pt2_alloc(pt2_ref, N_states)
 call pt2_alloc(pt2_hook, N_states)
 e_pert = 0.d0
 e_pert(1) = -1.2345678901234d-3
 if (N_states > 1) e_pert(2) = 5.d-8
 coef = 0.d0
 coef(1) = 0.37d0
 psi_h_alpha = 0.111d0
 alpha_h_psi = 0.222d0
 s_weight = 0.d0
 s_weight(1,1) = 1.3d0
 c0 = 0.d0
 c0(1) = 2.1d0
 ws_save = weight_selection
 en_root_save = pt2_en_root

 ! accumulate, plain root (the fork's split by sign, token for token)
 weight_selection = 1
 touch weight_selection
 pt2_ref % pt2 = 0.d0
 pt2_ref % variance = 0.d0
 pt2_hook % pt2 = 0.d0
 pt2_hook % variance = 0.d0
 if(e_pert(1).gt.0.d0)then
  pt2_ref % variance(1) = pt2_ref % variance(1) + e_pert(1)
 else
  pt2_ref % pt2(1)      = pt2_ref % pt2(1)      + e_pert(1)
 endif
 call kernel_accumulate(1, e_pert, alpha_h_psi, pt2_hook)
 if (pt2_hook % pt2(1) /= pt2_ref % pt2(1) .or. &
     pt2_hook % variance(1) /= pt2_ref % variance(1)) then
   print *, 'FAIL kernel_check_tc: kernel_accumulate /= the fork split'
   stop 1
 endif

 ! accumulate, shifted root: assign the provider by hand and touch it
 ! (the tree's own SOFT_TOUCH pattern); core's accounting is the
 ! reference. A touch marks the hand-set value valid and does not
 ! re-run the provider body, so the assignment survives the read.
 pt2_en_root = .True.
 touch pt2_en_root
 if (.not. pt2_en_root) then
   print *, 'FAIL kernel_check_tc: could not flip pt2_en_root'
   stop 1
 endif
 pt2_ref % pt2 = 0.d0
 pt2_ref % variance = 0.d0
 pt2_hook % pt2 = 0.d0
 pt2_hook % variance = 0.d0
 pt2_ref % variance(1) = pt2_ref % variance(1) + alpha_h_psi * alpha_h_psi
 pt2_ref % pt2(1)      = pt2_ref % pt2(1)      + e_pert(1)
 call kernel_accumulate(1, e_pert, alpha_h_psi, pt2_hook)
 if (pt2_hook % pt2(1) /= pt2_ref % pt2(1) .or. &
     pt2_hook % variance(1) /= pt2_ref % variance(1)) then
   print *, 'FAIL kernel_check_tc: kernel_accumulate /= core accounting on the shifted root'
   stop 1
 endif
 pt2_en_root = en_root_save
 touch pt2_en_root

 ! weight: the fork's cases, CFG and not; no force-include
 do ws = 0, 6
   weight_selection = ws
   touch weight_selection
   do icfg = 0, 1
     is_cfg = (icfg == 1)
     w_hook = -0.5d0
     call kernel_weight(1, e_pert, coef, psi_h_alpha, alpha_h_psi, &
         s_weight, c0, is_cfg, w_hook)
     w_ref = -0.5d0
     select case (ws)
       case(5)
         if (is_cfg) then
           w_ref = min(w_ref, - psi_h_alpha * alpha_h_psi * s_weight(1,1)) &
             / c0(1)
         else
           w_ref = min(w_ref, - psi_h_alpha * alpha_h_psi * s_weight(1,1))
         endif
       case(6)
         if (is_cfg) then
           w_ref = min(w_ref,- coef(1) * coef(1) * s_weight(1,1)) &
             / c0(1)
         else
           w_ref = min(w_ref,- coef(1) * coef(1) * s_weight(1,1))
         endif
       case default
         if (is_cfg) then
           w_ref = min(w_ref, -dabs(e_pert(1)) * s_weight(1,1)) / c0(1)
         else
           w_ref = min(w_ref, -dabs( e_pert(1) ) * s_weight(1,1))
         endif
     end select
     if (w_hook /= w_ref) then
       print *, 'FAIL kernel_check_tc: kernel_weight /= the fork weight, case ', ws
       stop 1
     endif
   enddo
 enddo
 weight_selection = ws_save
 touch weight_selection
 print *, 'PASS kernel_accumulate == the fork split (plain) and core accounting (shifted)'
 print *, 'PASS kernel_weight == the fork weight (cases 0-6, CFG on/off, no force-include)'

end
