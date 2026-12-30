.. _lifecycle_check_tc:

.. program:: lifecycle_check_tc

===================
lifecycle_check_tc
===================




 T6d wavefunction-lifecycle check on a copy of a TC EZFIO directory.
 The program deliberately calls the legacy diagonalize_CI_tc_bi_ortho
 path; it does not replace the eigensolver caller. Immediately after
 that call it checks psi_coef = abs(l*r), then reads the saved EZFIO
 arrays and checks the determinant and right-coefficient artefacts.
 The in-memory check is made when the legacy routine returns, before the
 saved artifact is read back; audit_sorted_tc performs the restart check
 in a separate process.

 Needs:

 .. hlist::
    :columns: 3

    * :c:data:`n_det`
    * :c:data:`n_int`
    * :c:data:`n_states`
    * :c:data:`psi_coef`
    * :c:data:`psi_det`
    * :c:data:`psi_det_sorted_tc`
    * :c:data:`psi_l_coef_bi_ortho`
    * :c:data:`psi_det_sorted_tc`
    * :c:data:`psi_r_coef_bi_ortho`
    * :c:data:`psi_det_sorted_tc`
    * :c:data:`read_wf`
    * :c:data:`save_sorted_tc_wf`

 Calls:

 .. hlist::
    :columns: 3

    * :c:func:`diagonalize_ci_tc_bi_ortho`
    * :c:func:`ezfio_get_bi_ortho_psi_l_coef_bi_ortho`
    * :c:func:`ezfio_get_bi_ortho_psi_r_coef_bi_ortho`
    * :c:func:`ezfio_get_determinants_psi_coef`
    * :c:func:`ezfio_has_determinants_psi_coef`
    * :c:func:`read_dets`

 Touches:

 .. hlist::
    :columns: 3

    * :c:data:`eigval_right_tc_bi_orth`
    * :c:data:`eigval_right_tc_bi_orth`
    * :c:data:`eigval_right_tc_bi_orth`
    * :c:data:`eigval_right_tc_bi_orth`
    * :c:data:`psi_coef`
    * :c:data:`psi_energy`
    * :c:data:`psi_l_coef_bi_ortho`
    * :c:data:`psi_r_coef_bi_ortho`
    * :c:data:`psi_energy`
    * :c:data:`read_wf`
    * :c:data:`eigval_right_tc_bi_orth`
