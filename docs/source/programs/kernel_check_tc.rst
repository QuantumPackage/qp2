.. _kernel_check_tc:

.. program:: kernel_check_tc

================
kernel_check_tc
================




 Unit check of the transcorrelated body set of the CIPSI selection
 kernel (cipsi_tc_bi_ortho/kernel_tc.irp.f), on the wave function
 stored in the EZFIO directory given to `qp run kernel_check_tc
 <ezfio>`; see tests/tc/tools/kernel_check.bats.

 It is meant for a tau=0 run: `jastrow env_type = Prod_Gauss` with
 `env_expo = 0` at every nucleus, which makes the Jastrow factor 1 and
 H_tc = H (the protocol of the energy-level tau=0 check,
 tests/tc/tools/tau0_check.py). On that file, with the fixed list of
 the first 10 determinants of psi_det and for every ordered pair
 (generator i, candidate j):

  * kernel_elem_l == kernel_elem_r, to 1e-14 relative: at u = 0 the
    Hamiltonian is symmetric again, and this is the check an
    energy-only tau=0 test cannot make, an energy being quadratic in
    the element and blind to a swapped side;
  * each element equals the value the fork accumulates today, i.e. the
    two outputs of
    htilde_mu_mat_opt_bi_ortho_no_3e_both(det_j, det_i, ...), the call
    of get_d0_transp.irp.f:53 and get_d1_transp.irp.f:352, whose first
    output feeds mat_r and whose second feeds mat_l;
  * kernel_diag equals diag_htilde_mu_mat_fock_bi_ortho(det_j), the
    call of selection.irp.f:922;
  * kernel_e0 equals eigval_right_tc_bi_orth, the array the fork
    installs as pt2_E0_denominator (energy.irp.f:16);
  * psi_selectors_coef_l/_r equal the two slabs of
    psi_selectors_coef_transp_tc, the array the fork passes to get_d*,
    and sum_i l_i r_i = 1 for every state, the bi-orthonormality the
    selection assumes;
  * the data-source audit of the T5b rewire: the core driver reads
    psi_det_sorted where the fork read psi_det_sorted_tc, and pairs it
    with psi_selectors_coef_l; at tau = 0 with N_states = 1 the two
    sort keys are monotone transforms of each other, so the two
    permutations must be identical. For N_states > 1, determinant
    identity and both sort keys are checked through their order maps;
  * the singles route of splash_p (T5b, D-SING option b): with a
    one-hole mask of det_i and one particle p, the values the
    transcorrelated arm accumulates are kernel_elem_l/_r(det_i,
    alpha), equal element-wise at tau = 0 and equal to the fork's
    htilde ..._both outputs;
  * the Ruling 5 hooks: kernel_accumulate reproduces the fork's split
    of the two-sided quotient by sign (plain root) and core's
    accounting (shifted root, pinned by flipping the
    tc_keywords/pt2_en_root key in place), and kernel_weight
    reproduces the fork's weight_selection cases, all bit for bit.

 The measured maxima and the per-pair values are printed; the exit
 status is 0 only when every check passes (`stop 1` otherwise).

 Needs:

 .. hlist::
    :columns: 3

    * :c:data:`c0_weight`
    * :c:data:`eigval_right_tc_bi_orth`
    * :c:data:`kernel_e0`
    * :c:data:`mo_num`
    * :c:data:`n_det`
    * :c:data:`n_int`
    * :c:data:`n_states`
    * :c:data:`psi_average_norm_contrib`
    * :c:data:`psi_det_sorted`
    * :c:data:`psi_det_sorted_tc`
    * :c:data:`psi_average_norm_contrib_tc`
    * :c:data:`psi_det`
    * :c:data:`psi_det_sorted`
    * :c:data:`psi_det_sorted`
    * :c:data:`psi_det_sorted_tc`
    * :c:data:`psi_det_sorted_tc`
    * :c:data:`psi_selectors_coef_l`
    * :c:data:`psi_selectors_coef_r`
    * :c:data:`psi_selectors_coef_transp`
    * :c:data:`psi_selectors_coef_transp`
    * :c:data:`pt2_en_root`
    * :c:data:`read_wf`
    * :c:data:`weight_selection`

 Calls:

 .. hlist::
    :columns: 3

    * :c:func:`apply_hole`
    * :c:func:`apply_particle`
    * :c:func:`diag_htilde_mu_mat_fock_bi_ortho`
    * :c:func:`htilde_mu_mat_opt_bi_ortho_no_3e_both`
    * :c:func:`kernel_accumulate`
    * :c:func:`kernel_diag`
    * :c:func:`kernel_elem_l`
    * :c:func:`kernel_elem_r`
    * :c:func:`kernel_weight`
    * :c:func:`pt2_alloc`

 Touches:

 .. hlist::
    :columns: 3

    * :c:data:`pt2_en_root`
    * :c:data:`read_wf`
    * :c:data:`weight_selection`
