.. _audit_sorted_tc:

.. program:: audit_sorted_tc

================
audit_sorted_tc
================




 T6d restart audit of the wave function stored in the EZFIO directory
 given to `qp run audit_sorted_tc <ezfio>` (read_wf = True).

 The saved determinants/psi_coef artefact is the right vector, whereas
 the in-memory diagonalization contract is psi_coef = abs(l*r). This
 program checks the restart arrays and both sort maps explicitly, then
 reports that restart as UNSUPPORTED rather than silently accepting the
 different coefficient semantics. Exit 0 is reserved for a supported
 restart; exit 2 means the structural checks passed but the known
 restart mismatch remains unsupported; exit 1 means a structural check
 failed. With the current save format, a structurally valid audit exits 2.

 For each sorted array, the order provider maps an original determinant
 to its sorted position. The checks below compare determinant bitmasks
 and sort keys through that map, so they remain meaningful for N_states
 > 1, where the generic and TC keys need not be monotone transforms.

 Needs:

 .. hlist::
    :columns: 3

    * :c:data:`n_det`
    * :c:data:`n_det_selectors`
    * :c:data:`n_int`
    * :c:data:`n_states`
    * :c:data:`psi_average_norm_contrib`
    * :c:data:`psi_det_sorted`
    * :c:data:`psi_det_sorted_tc`
    * :c:data:`psi_average_norm_contrib_tc`
    * :c:data:`psi_coef`
    * :c:data:`psi_det_sorted`
    * :c:data:`psi_det_sorted_tc`
    * :c:data:`psi_det`
    * :c:data:`psi_det_sorted`
    * :c:data:`psi_det_sorted`
    * :c:data:`psi_det_sorted_tc`
    * :c:data:`psi_det_sorted_tc`
    * :c:data:`psi_l_coef_bi_ortho`
    * :c:data:`psi_r_coef_bi_ortho`
    * :c:data:`psi_selectors`
    * :c:data:`read_wf`

 Calls:

 .. hlist::
    :columns: 3

    * :c:func:`ezfio_get_bi_ortho_psi_l_coef_bi_ortho`
    * :c:func:`ezfio_get_bi_ortho_psi_r_coef_bi_ortho`
    * :c:func:`ezfio_get_determinants_psi_coef`
    * :c:func:`ezfio_has_bi_ortho_psi_l_coef_bi_ortho`
    * :c:func:`ezfio_has_bi_ortho_psi_r_coef_bi_ortho`
    * :c:func:`ezfio_has_determinants_psi_coef`
    * :c:func:`read_dets`

 Touches:

 .. hlist::
    :columns: 3

    * :c:data:`read_wf`
