! ---

program kernel_check_h
 use sizet
 use bitmasks
 use selection_types
 implicit none
 BEGIN_DOC
 ! Unit check of the Hermitian body set of the CIPSI selection kernel
 ! (src/selectors_kernel), on the wave function stored in the EZFIO
 ! directory given to `qp run kernel_check_h <ezfio>`; see
 ! tests/tc/tools/kernel_check.bats.
 !
 ! The fixed list is the first 10 determinants of psi_det, and the checks
 ! are, for every ordered pair (generator i, candidate j) of that list:
 !
 !  * kernel_elem_l(det_i,det_j) == kernel_elem_r(det_i,det_j), to 1e-14
 !    relative. For a Hermitian Hamiltonian left and right are one
 !    function, and this is the element-wise twin of an energy-only
 !    tau=0 check: an energy is quadratic in the element and cannot see
 !    a swapped left/right side, an element can.
 !  * kernel_diag(det_i,det_j) == <det_j|H|det_j> computed by i_H_j, to
 !    1e-14 relative, the generator's Fock diagonal being rebuilt for
 !    each i. The Fock route and i_H_j sum the same quantity in two
 !    different orders, so they agree to rounding, not bit for bit.
 !    diag_H_mat_elem_fock STOPs beyond a double excitation
 !    (slater_rules.irp.f:1784), so the pairs with degree > 2 are skipped
 !    and counted: that is the routine's precondition, and it is also the
 !    driver's domain, get_d0/get_d1/get_d2 building candidates by
 !    applying at most two particles to the generator.
 !
 ! Exit status 0 only when both hold (`stop 1` otherwise), so the bats
 ! wrapper is a gate. Nothing is written to the EZFIO directory.
 END_DOC

 integer, parameter :: n_check = 10

 integer(size_t) :: i, j, n
 integer :: degree, n_skip
 integer :: ws, icfg, ws_save
 integer(bit_kind), allocatable :: dets(:,:,:)
 double precision, allocatable :: fock_diag_tmp(:,:)
 double precision :: vl, vr, vd, vh
 double precision :: err, max_lr, max_diag
 type(pt2_type) :: pt2_ref, pt2_hook
 double precision :: e_pert(N_states), coef(N_states)
 double precision :: psi_h_alpha, alpha_h_psi, s_weight(N_states,N_states)
 double precision :: c0(N_states), w_hook, w_ref
 logical :: is_cfg

 ! the wave function stored in the EZFIO file, not a fresh one
 read_wf = .True.
 touch read_wf
 PROVIDE N_int mo_num
 PROVIDE N_det psi_det
 PROVIDE N_states weight_selection c0_weight

 if (N_det < 1) then
   print *, 'FAIL kernel_check_h: no determinant in the EZFIO file'
   stop 1
 endif

 n = min(N_det, int(n_check,size_t))
 allocate(dets(N_int,2,n))
 allocate(fock_diag_tmp(2,mo_num+1))
 do i = 1, n
   dets(:,:,i) = psi_det(:,:,i)
 enddo

 max_lr = 0.d0
 do i = 1, n
   do j = 1, n
     call kernel_elem_l(dets(1,1,i), dets(1,1,j), vl)
     call kernel_elem_r(dets(1,1,i), dets(1,1,j), vr)
     err = dabs(vl-vr) / max(1.d0, dabs(vl), dabs(vr))
     max_lr = max(max_lr, err)
   enddo
 enddo

 max_diag = 0.d0
 n_skip = 0
 do i = 1, n
   call build_fock_tmp(fock_diag_tmp, dets(1,1,i), N_int)
   do j = 1, n
     call get_excitation_degree(dets(1,1,j), dets(1,1,i), degree, N_int)
     if (degree > 2) then
       n_skip = n_skip + 1
       cycle
     endif
     call kernel_diag(dets(1,1,i), dets(1,1,j), fock_diag_tmp, vd)
     call i_H_j(dets(1,1,j), dets(1,1,j), N_int, vh)
     err = dabs(vd-vh) / max(1.d0, dabs(vh))
     max_diag = max(max_diag, err)
   enddo
 enddo

 do i = 1, n
   call kernel_elem_l(dets(1,1,i), dets(1,1,i), vl)
   print '(A,I3,A,ES24.16)', 'diagonal element ', int(i,4), ' : ', vl
 enddo
 print '(A,I0,A,I0)', 'pairs checked : ', int(n*n,4), &
   '   determinants : ', int(n,4)
 print '(A,I0,A,I0)', 'diag pairs skipped (degree > 2) : ', n_skip, &
   '   of ', int(n*n,4)
 print '(A,ES24.16)', 'max |kernel_elem_l - kernel_elem_r|      = ', max_lr
 print '(A,ES24.16)', 'max |kernel_diag - i_H_j diagonal|      = ', max_diag

 if (n_skip >= int(n*n,4)) then
   print *, 'FAIL kernel_check_h: no pair within a double excitation'
   stop 1
 endif

 if (max_lr > 1.d-14) then
   print *, 'FAIL kernel_check_h: kernel_elem_l /= kernel_elem_r'
   stop 1
 endif
 print *, 'PASS kernel_elem_l == kernel_elem_r'
 if (max_diag > 1.d-14) then
   print *, 'FAIL kernel_check_h: kernel_diag /= i_H_j diagonal'
   stop 1
 endif
 print *, 'PASS kernel_diag == i_H_j diagonal'

 ! Ruling 5: the two hooks the driver calls per candidate and state.
 ! The Hermitian bodies must reproduce, bit for bit, the code that
 ! stood inline in fill_buffer_$DOUBLE; the references below are that
 ! same code evaluated on the same inputs.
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

 ! accumulate: the variance term alpha_h_psi^2 and the whole e_pert
 pt2_ref % pt2 = 0.d0
 pt2_ref % variance = 0.d0
 pt2_hook % pt2 = 0.d0
 pt2_hook % variance = 0.d0
 pt2_ref % variance(1) = pt2_ref % variance(1) + alpha_h_psi * alpha_h_psi
 pt2_ref % pt2(1)      = pt2_ref % pt2(1)      + e_pert(1)
 call kernel_accumulate(1, e_pert, alpha_h_psi, pt2_hook)
 if (pt2_hook % pt2(1) /= pt2_ref % pt2(1) .or. &
     pt2_hook % variance(1) /= pt2_ref % variance(1)) then
   print *, 'FAIL kernel_check_h: kernel_accumulate /= the inline accounting'
   stop 1
 endif

 ! weight: every case, CFG and not, plus both force-include branches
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
           w_ref = min(w_ref, - alpha_h_psi * alpha_h_psi * s_weight(1,1)) &
             / c0(1)
         else
           w_ref = min(w_ref, - alpha_h_psi * alpha_h_psi * s_weight(1,1))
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
           w_ref = min(w_ref, e_pert(1) * s_weight(1,1)) / c0(1)
         else
           w_ref = min(w_ref, e_pert(1) * s_weight(1,1))
         endif
     end select
     if (e_pert(1) > 1d-8) then
       w_ref = -huge(1.0)
     endif
     if (w_hook /= w_ref) then
       print *, 'FAIL kernel_check_h: kernel_weight /= the inline weight, case ', ws
       stop 1
     endif
   enddo
 enddo
 weight_selection = ws_save
 touch weight_selection
 print *, 'PASS kernel_accumulate == the inline accounting'
 print *, 'PASS kernel_weight == the inline weight (cases 0-6, CFG on/off, force-include both branches)'

end
