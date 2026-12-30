.. _consumer_check_tc:

.. program:: consumer_check_tc

==================
consumer_check_tc
==================




 T6d bilinear wavefunction consumer check, test-only.

 The program freezes the current left/right contract without changing
 any production consumer or eigensolver caller:
  C1 MO transition matrices vs an independent determinant loop and traces
  C2 AO transition matrices vs L * T_mo * R^T
  C3 TC natural-orbital eigenvectors and overlap invariants (Hermitian
     fixtures only)
  C4 QMC left export permutation vs psi_l_coef_bi_ortho, including the
     N_det=1 shortcut
  C5 generic one-body density (psi_coef/right-only) reported as unsupported

 On a synthetic non-Hermitian fixture (max|l-r| > 1e-6) the bilinear
 checks must also differ from their right-only references by more than
 1e-4, otherwise the fixture did not exercise the consumer.

 Exit codes: 0 all supported checks pass and no unsupported consumer,
 1 invariant failure, 2 supported checks pass with unsupported consumer(s).

 Needs:

 .. hlist::
    :columns: 3

    * :c:data:`ao_num`
    * :c:data:`elec_alpha_num`
    * :c:data:`elec_beta_num`
    * :c:data:`fock_diag_sorted_r_natorb`
    * :c:data:`fock_diag_sorted_r_natorb`
    * :c:data:`fock_diag_sorted_r_natorb`
    * :c:data:`mo_l_coef`
    * :c:data:`mo_num`
    * :c:data:`mo_r_coef`
    * :c:data:`n_det`
    * :c:data:`n_int`
    * :c:data:`n_states`
    * :c:data:`natorb_tc_reigvec_mo`
    * :c:data:`natorb_tc_reigvec_ao`
    * :c:data:`natorb_tc_reigvec_mo`
    * :c:data:`natorb_tc_reigvec_ao`
    * :c:data:`natorb_tc_reigvec_mo`
    * :c:data:`one_e_dm_mo_alpha`
    * :c:data:`one_e_dm_mo_alpha`
    * :c:data:`natorb_tc_reigvec_ao`
    * :c:data:`psi_bilinear_matrix_values`
    * :c:data:`psi_bilinear_matrix_values`
    * :c:data:`psi_bitcleft_bilinear_matrix_values`
    * :c:data:`psi_coef`
    * :c:data:`psi_det`
    * :c:data:`psi_l_coef_bi_ortho`
    * :c:data:`psi_r_coef_bi_ortho`
    * :c:data:`read_wf`
    * :c:data:`tc_spin_transition_matrix_ao`
    * :c:data:`tc_spin_transition_matrix_mo`
    * :c:data:`tc_transition_matrix_ao`
    * :c:data:`tc_transition_matrix_mo`
    * :c:data:`tc_transition_matrix_mo_beta`
    * :c:data:`tc_transition_matrix_mo_beta`

 Calls:

 .. hlist::
    :columns: 3

    * :c:func:`bitstring_to_list_ab`
    * :c:func:`get_excitation_degree`
    * :c:func:`get_single_excitation`

 Touches:

 .. hlist::
    :columns: 3

    * :c:data:`read_wf`
