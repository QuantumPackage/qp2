! ---

program kernel_check_tc
 use sizet
 use bitmasks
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
 !    selection assumes.
 !
 ! The measured maxima and the per-pair values are printed; the exit
 ! status is 0 only when every check passes (`stop 1` otherwise).
 END_DOC

 integer, parameter :: n_check = 10

 integer(size_t) :: i, j, n
 integer :: k, n_fail
 integer(bit_kind), allocatable :: dets(:,:,:)
 double precision, allocatable :: fock_diag_tmp(:,:)
 double precision :: vl, vr, fl, fr, vd, fd, s
 double precision :: hmono, htwoe, hthree
 double precision :: err, max_lr, max_fl, max_fr, max_diag
 double precision :: max_e0, max_cl, max_cr, max_norm

 ! the wave function stored in the EZFIO file, not a fresh one
 read_wf = .True.
 touch read_wf
 PROVIDE N_int N_states mo_num
 PROVIDE N_det psi_det
 PROVIDE eigval_right_tc_bi_orth
 PROVIDE psi_selectors_coef_l psi_selectors_coef_r kernel_e0
 PROVIDE psi_selectors_coef_transp_tc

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
 if (n_fail > 0) then
   print *, 'FAIL kernel_check_tc: ', n_fail, ' check(s) failed'
   stop 1
 endif
 print *, 'PASS kernel_elem_l == kernel_elem_r at tau=0'
 print *, 'PASS the kernel reproduces the fork values'

end
