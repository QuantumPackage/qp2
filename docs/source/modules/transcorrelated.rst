.. _module_transcorrelated:

.. program:: transcorrelated

.. default-role:: option

==================
transcorrelated
==================

Driver module (T6b, D4): thin drivers over the core FCI/CIPSI/casscf,
the TC selector/space-class providers, TC PT2 routines, and the TC
property/natorb/QMC-interface drivers.

Scope (per docs/specs/t6b-movement-manifest.md section 1d):

- the TC driver programs (``fci_tc_bi_ortho``, ``diagonalize_tc_h``,
  ``pt2_tc``, ``kernel_check_tc``, ``audit_sorted_tc``, ``bi_ort_ints``,
  ``spher_harm``, …);
- the TC selector/space-class providers (after the ``tc_`` renames of
  ``fci_tc_bi/class.irp.f`` and ``fci_tc_bi/selectors.irp.f``);
- TC PT2 routines and the TC property/natorb/QMC-interface drivers.

Body-set invariant (manifest section 3a, binding): this module hosts NO
body-set file. The two TC body sets (``kernel_tc.irp.f`` in plugin
``cipsi_tc_bi_ortho``, ``kernel_loop_tc.irp.f`` in plugin ``fci_tc_bi``)
stay in their plugin modules and may enter only closures that exclude
``src/selectors_kernel``. NEED is finalized at the move step so that the
TC program closures carry exactly the TC body set and no Hermitian one.

EZFIO groups owned (after the step-6 key distribution): the
driver/eigensolver/PT2 subset of ``tc_keywords`` keys (rename
``tc_keywords`` → ``transcorrelated``), ``tc_gs_energy``/``tc_gs_var``
(from ``tc_bi_ortho``), and the ``fci_tc_bi`` driver keys (pending the
``save_energy.irp.f`` verdict — see the T6b ledger: the caller-grep found
live callers, so that file STAYS in the plugin and its keys keep their
group). Defaults carried verbatim (inert).



EZFIO parameters
----------------

.. option:: tc_gs_energy

    TC GS Energy


.. option:: tc_gs_var

    TC GS VAR



Programs
--------

 * :ref:`audit_sorted_tc`
 * :ref:`bi_ort_ints`
 * :ref:`consumer_check_tc`
 * :ref:`diagonalize_tc_h`
 * :ref:`fci_tc_bi_ortho`
 * :ref:`kernel_check_tc`
 * :ref:`lifecycle_check_tc`
 * :ref:`pt2_tc`
 * :ref:`spher_harm`

Providers
---------

.. c:var:: double coef_pt1_bi_ortho


    File : :file:`e_corr_bi_ortho.irp.f`

    .. code:: fortran

        double precision, allocatable	:: coef_pt1_bi_ortho	(N_det)



    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`e_tilde_00`
       * :c:data:`hf_bitmask`
       * :c:data:`n_det`
       * :c:data:`n_int`
       * :c:data:`psi_det`
       * :c:data:`pure_three_body_h_tc`



.. c:var:: bool do_ddci


    File : :file:`class.irp.f`

    .. code:: fortran

        logical	:: do_only_1h1p
        logical	:: do_only_cas
        logical	:: do_ddci


    In the FCI case, all those are always false



.. c:var:: bool do_only_1h1p


    File : :file:`class.irp.f`

    .. code:: fortran

        logical	:: do_only_1h1p
        logical	:: do_only_cas
        logical	:: do_ddci


    In the FCI case, all those are always false



.. c:var:: bool do_only_cas


    File : :file:`class.irp.f`

    .. code:: fortran

        logical	:: do_only_1h1p
        logical	:: do_only_cas
        logical	:: do_ddci


    In the FCI case, all those are always false



.. c:var:: double e_corr_bi_orth


    File : :file:`e_corr_bi_ortho.irp.f`

    .. code:: fortran

        double precision	:: e_corr_bi_orth
        double precision	:: e_corr_bi_orth_proj
        double precision	:: e_corr_single_bi_orth
        double precision	:: e_corr_double_bi_orth
        double precision	:: e_corr_bi_orth_proj_abs
        double precision	:: e_corr_single_bi_orth_abs
        double precision	:: e_corr_double_bi_orth_abs



    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`e_tilde_bi_orth_00`
       * :c:data:`eigval_right_tc_bi_orth`
       * :c:data:`hf_bitmask`
       * :c:data:`n_det`
       * :c:data:`n_int`
       * :c:data:`psi_det`
       * :c:data:`pure_three_body_h_tc`



.. c:var:: double e_corr_bi_orth_proj


    File : :file:`e_corr_bi_ortho.irp.f`

    .. code:: fortran

        double precision	:: e_corr_bi_orth
        double precision	:: e_corr_bi_orth_proj
        double precision	:: e_corr_single_bi_orth
        double precision	:: e_corr_double_bi_orth
        double precision	:: e_corr_bi_orth_proj_abs
        double precision	:: e_corr_single_bi_orth_abs
        double precision	:: e_corr_double_bi_orth_abs



    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`e_tilde_bi_orth_00`
       * :c:data:`eigval_right_tc_bi_orth`
       * :c:data:`hf_bitmask`
       * :c:data:`n_det`
       * :c:data:`n_int`
       * :c:data:`psi_det`
       * :c:data:`pure_three_body_h_tc`



.. c:var:: double e_corr_bi_orth_proj_abs


    File : :file:`e_corr_bi_ortho.irp.f`

    .. code:: fortran

        double precision	:: e_corr_bi_orth
        double precision	:: e_corr_bi_orth_proj
        double precision	:: e_corr_single_bi_orth
        double precision	:: e_corr_double_bi_orth
        double precision	:: e_corr_bi_orth_proj_abs
        double precision	:: e_corr_single_bi_orth_abs
        double precision	:: e_corr_double_bi_orth_abs



    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`e_tilde_bi_orth_00`
       * :c:data:`eigval_right_tc_bi_orth`
       * :c:data:`hf_bitmask`
       * :c:data:`n_det`
       * :c:data:`n_int`
       * :c:data:`psi_det`
       * :c:data:`pure_three_body_h_tc`



.. c:var:: double e_corr_double_bi_orth


    File : :file:`e_corr_bi_ortho.irp.f`

    .. code:: fortran

        double precision	:: e_corr_bi_orth
        double precision	:: e_corr_bi_orth_proj
        double precision	:: e_corr_single_bi_orth
        double precision	:: e_corr_double_bi_orth
        double precision	:: e_corr_bi_orth_proj_abs
        double precision	:: e_corr_single_bi_orth_abs
        double precision	:: e_corr_double_bi_orth_abs



    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`e_tilde_bi_orth_00`
       * :c:data:`eigval_right_tc_bi_orth`
       * :c:data:`hf_bitmask`
       * :c:data:`n_det`
       * :c:data:`n_int`
       * :c:data:`psi_det`
       * :c:data:`pure_three_body_h_tc`



.. c:var:: double e_corr_double_bi_orth_abs


    File : :file:`e_corr_bi_ortho.irp.f`

    .. code:: fortran

        double precision	:: e_corr_bi_orth
        double precision	:: e_corr_bi_orth_proj
        double precision	:: e_corr_single_bi_orth
        double precision	:: e_corr_double_bi_orth
        double precision	:: e_corr_bi_orth_proj_abs
        double precision	:: e_corr_single_bi_orth_abs
        double precision	:: e_corr_double_bi_orth_abs



    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`e_tilde_bi_orth_00`
       * :c:data:`eigval_right_tc_bi_orth`
       * :c:data:`hf_bitmask`
       * :c:data:`n_det`
       * :c:data:`n_int`
       * :c:data:`psi_det`
       * :c:data:`pure_three_body_h_tc`



.. c:var:: double e_corr_single_bi_orth


    File : :file:`e_corr_bi_ortho.irp.f`

    .. code:: fortran

        double precision	:: e_corr_bi_orth
        double precision	:: e_corr_bi_orth_proj
        double precision	:: e_corr_single_bi_orth
        double precision	:: e_corr_double_bi_orth
        double precision	:: e_corr_bi_orth_proj_abs
        double precision	:: e_corr_single_bi_orth_abs
        double precision	:: e_corr_double_bi_orth_abs



    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`e_tilde_bi_orth_00`
       * :c:data:`eigval_right_tc_bi_orth`
       * :c:data:`hf_bitmask`
       * :c:data:`n_det`
       * :c:data:`n_int`
       * :c:data:`psi_det`
       * :c:data:`pure_three_body_h_tc`



.. c:var:: double e_corr_single_bi_orth_abs


    File : :file:`e_corr_bi_ortho.irp.f`

    .. code:: fortran

        double precision	:: e_corr_bi_orth
        double precision	:: e_corr_bi_orth_proj
        double precision	:: e_corr_single_bi_orth
        double precision	:: e_corr_double_bi_orth
        double precision	:: e_corr_bi_orth_proj_abs
        double precision	:: e_corr_single_bi_orth_abs
        double precision	:: e_corr_double_bi_orth_abs



    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`e_tilde_bi_orth_00`
       * :c:data:`eigval_right_tc_bi_orth`
       * :c:data:`hf_bitmask`
       * :c:data:`n_det`
       * :c:data:`n_int`
       * :c:data:`psi_det`
       * :c:data:`pure_three_body_h_tc`



.. c:var:: double e_pt2_tc_bi_orth


    File : :file:`e_corr_bi_ortho.irp.f`

    .. code:: fortran

        double precision	:: e_pt2_tc_bi_orth
        double precision	:: e_pt2_tc_bi_orth_single
        double precision	:: e_pt2_tc_bi_orth_double



    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`e_tilde_00`
       * :c:data:`hf_bitmask`
       * :c:data:`n_det`
       * :c:data:`n_int`
       * :c:data:`psi_det`
       * :c:data:`pure_three_body_h_tc`



.. c:var:: double e_pt2_tc_bi_orth_double


    File : :file:`e_corr_bi_ortho.irp.f`

    .. code:: fortran

        double precision	:: e_pt2_tc_bi_orth
        double precision	:: e_pt2_tc_bi_orth_single
        double precision	:: e_pt2_tc_bi_orth_double



    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`e_tilde_00`
       * :c:data:`hf_bitmask`
       * :c:data:`n_det`
       * :c:data:`n_int`
       * :c:data:`psi_det`
       * :c:data:`pure_three_body_h_tc`



.. c:var:: double e_pt2_tc_bi_orth_single


    File : :file:`e_corr_bi_ortho.irp.f`

    .. code:: fortran

        double precision	:: e_pt2_tc_bi_orth
        double precision	:: e_pt2_tc_bi_orth_single
        double precision	:: e_pt2_tc_bi_orth_double



    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`e_tilde_00`
       * :c:data:`hf_bitmask`
       * :c:data:`n_det`
       * :c:data:`n_int`
       * :c:data:`psi_det`
       * :c:data:`pure_three_body_h_tc`



.. c:var:: double e_tc_left_right


    File : :file:`e_corr_bi_ortho.irp.f`

    .. code:: fortran

        double precision	:: e_tc_left_right



    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`eigval_right_tc_bi_orth`
       * :c:data:`n_det`
       * :c:data:`n_int`
       * :c:data:`nuclear_repulsion`
       * :c:data:`psi_det`
       * :c:data:`pure_three_body_h_tc`



.. c:var:: double e_tilde_00


    File : :file:`e_corr_bi_ortho.irp.f`

    .. code:: fortran

        double precision	:: e_tilde_00



    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`hf_bitmask`
       * :c:data:`n_int`
       * :c:data:`pure_three_body_h_tc`

    Needed by:

    .. hlist::
       :columns: 3

       * :c:data:`coef_pt1_bi_ortho`
       * :c:data:`e_pt2_tc_bi_orth`


.. c:var:: double e_tilde_bi_orth_00


    File : :file:`e_corr_bi_ortho.irp.f`

    .. code:: fortran

        double precision	:: e_tilde_bi_orth_00



    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`hf_bitmask`
       * :c:data:`n_int`
       * :c:data:`nuclear_repulsion`
       * :c:data:`pure_three_body_h_tc`

    Needed by:

    .. hlist::
       :columns: 3

       * :c:data:`e_corr_bi_orth`


.. c:var:: double fock_diag_sorted_l_natorb


    File : :file:`tc_natorb.irp.f`

    .. code:: fortran

        double precision, allocatable	:: fock_diag_sorted_r_natorb	(mo_num,mo_num)
        double precision, allocatable	:: fock_diag_sorted_l_natorb	(mo_num,mo_num)
        double precision, allocatable	:: fock_diag_sorted_v_natorb	(mo_num)



    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`fock_matrix_tc_mo_tot`
       * :c:data:`mo_num`
       * :c:data:`natorb_tc_reigvec_mo`

    Needed by:

    .. hlist::
       :columns: 3

       * :c:data:`natorb_tc_reigvec_ao`


.. c:var:: double fock_diag_sorted_r_natorb


    File : :file:`tc_natorb.irp.f`

    .. code:: fortran

        double precision, allocatable	:: fock_diag_sorted_r_natorb	(mo_num,mo_num)
        double precision, allocatable	:: fock_diag_sorted_l_natorb	(mo_num,mo_num)
        double precision, allocatable	:: fock_diag_sorted_v_natorb	(mo_num)



    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`fock_matrix_tc_mo_tot`
       * :c:data:`mo_num`
       * :c:data:`natorb_tc_reigvec_mo`

    Needed by:

    .. hlist::
       :columns: 3

       * :c:data:`natorb_tc_reigvec_ao`


.. c:var:: double fock_diag_sorted_v_natorb


    File : :file:`tc_natorb.irp.f`

    .. code:: fortran

        double precision, allocatable	:: fock_diag_sorted_r_natorb	(mo_num,mo_num)
        double precision, allocatable	:: fock_diag_sorted_l_natorb	(mo_num,mo_num)
        double precision, allocatable	:: fock_diag_sorted_v_natorb	(mo_num)



    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`fock_matrix_tc_mo_tot`
       * :c:data:`mo_num`
       * :c:data:`natorb_tc_reigvec_mo`

    Needed by:

    .. hlist::
       :columns: 3

       * :c:data:`natorb_tc_reigvec_ao`


.. c:var:: double mo_r_coef_normalized


    File : :file:`test_spin_dens.irp.f`

    .. code:: fortran

        double precision, allocatable	:: mo_r_coef_normalized	(ao_num,mo_num)



    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`ao_num`
       * :c:data:`ao_overlap`
       * :c:data:`mo_num`
       * :c:data:`mo_r_coef`

    Needed by:

    .. hlist::
       :columns: 3

       * :c:data:`tc_spin_dens_right_only`


.. c:var:: int n_det_selectors


    File : :file:`selectors.irp.f`

    .. code:: fortran

        integer(size_t)	:: n_det_selectors


    For Single reference wave functions, the number of selectors is 1 : the
    Hartree-Fock determinant

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`human_t0`
       * :c:data:`mpi_master`
       * :c:data:`n_det`
       * :c:data:`output_wall_time_0`

    Needed by:

    .. hlist::
       :columns: 3

       * :c:data:`psi_selectors`
       * :c:data:`psi_selectors_coef_transp`


.. c:var:: double natorb_tc_eigval


    File : :file:`tc_natorb.irp.f`

    .. code:: fortran

        double precision, allocatable	:: natorb_tc_reigvec_mo	(mo_num,mo_num)
        double precision, allocatable	:: natorb_tc_leigvec_mo	(mo_num,mo_num)
        double precision, allocatable	:: natorb_tc_eigval	(mo_num)



    natorb_tc_reigvec_mo : RIGHT eigenvectors of the ground state transition matrix (equivalent of natural orbitals)
    natorb_tc_leigvec_mo : LEFT  eigenvectors of the ground state transition matrix (equivalent of natural orbitals)
    natorb_tc_eigval     : eigenvalues of the ground state transition matrix (equivalent of the occupation numbers). WARNINING :: can be negative !!


    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`ao_num`
       * :c:data:`fock_matrix_tc_mo_tot`
       * :c:data:`im_thresh_tc`
       * :c:data:`mo_num`
       * :c:data:`tc_transition_matrix_ao`
       * :c:data:`tc_transition_matrix_mo`
       * :c:data:`thresh_biorthog_diag`
       * :c:data:`thresh_biorthog_nondiag`

    Needed by:

    .. hlist::
       :columns: 3

       * :c:data:`fock_diag_sorted_r_natorb`


.. c:var:: double natorb_tc_leigvec_ao


    File : :file:`tc_natorb.irp.f`

    .. code:: fortran

        double precision, allocatable	:: natorb_tc_reigvec_ao	(ao_num,mo_num)
        double precision, allocatable	:: natorb_tc_leigvec_ao	(ao_num,mo_num)
        double precision, allocatable	:: overlap_natorb_tc_eigvec_ao	(mo_num,mo_num)


    EIGENVECTORS OF FOCK MATRIX ON THE AO BASIS and their OVERLAP

    THE OVERLAP SHOULD BE THE SAME AS overlap_natorb_tc_eigvec_mo

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`ao_num`
       * :c:data:`ao_overlap`
       * :c:data:`fock_diag_sorted_r_natorb`
       * :c:data:`mo_l_coef`
       * :c:data:`mo_num`
       * :c:data:`mo_r_coef`



.. c:var:: double natorb_tc_leigvec_mo


    File : :file:`tc_natorb.irp.f`

    .. code:: fortran

        double precision, allocatable	:: natorb_tc_reigvec_mo	(mo_num,mo_num)
        double precision, allocatable	:: natorb_tc_leigvec_mo	(mo_num,mo_num)
        double precision, allocatable	:: natorb_tc_eigval	(mo_num)



    natorb_tc_reigvec_mo : RIGHT eigenvectors of the ground state transition matrix (equivalent of natural orbitals)
    natorb_tc_leigvec_mo : LEFT  eigenvectors of the ground state transition matrix (equivalent of natural orbitals)
    natorb_tc_eigval     : eigenvalues of the ground state transition matrix (equivalent of the occupation numbers). WARNINING :: can be negative !!


    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`ao_num`
       * :c:data:`fock_matrix_tc_mo_tot`
       * :c:data:`im_thresh_tc`
       * :c:data:`mo_num`
       * :c:data:`tc_transition_matrix_ao`
       * :c:data:`tc_transition_matrix_mo`
       * :c:data:`thresh_biorthog_diag`
       * :c:data:`thresh_biorthog_nondiag`

    Needed by:

    .. hlist::
       :columns: 3

       * :c:data:`fock_diag_sorted_r_natorb`


.. c:var:: double natorb_tc_reigvec_ao


    File : :file:`tc_natorb.irp.f`

    .. code:: fortran

        double precision, allocatable	:: natorb_tc_reigvec_ao	(ao_num,mo_num)
        double precision, allocatable	:: natorb_tc_leigvec_ao	(ao_num,mo_num)
        double precision, allocatable	:: overlap_natorb_tc_eigvec_ao	(mo_num,mo_num)


    EIGENVECTORS OF FOCK MATRIX ON THE AO BASIS and their OVERLAP

    THE OVERLAP SHOULD BE THE SAME AS overlap_natorb_tc_eigvec_mo

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`ao_num`
       * :c:data:`ao_overlap`
       * :c:data:`fock_diag_sorted_r_natorb`
       * :c:data:`mo_l_coef`
       * :c:data:`mo_num`
       * :c:data:`mo_r_coef`



.. c:var:: double natorb_tc_reigvec_mo


    File : :file:`tc_natorb.irp.f`

    .. code:: fortran

        double precision, allocatable	:: natorb_tc_reigvec_mo	(mo_num,mo_num)
        double precision, allocatable	:: natorb_tc_leigvec_mo	(mo_num,mo_num)
        double precision, allocatable	:: natorb_tc_eigval	(mo_num)



    natorb_tc_reigvec_mo : RIGHT eigenvectors of the ground state transition matrix (equivalent of natural orbitals)
    natorb_tc_leigvec_mo : LEFT  eigenvectors of the ground state transition matrix (equivalent of natural orbitals)
    natorb_tc_eigval     : eigenvalues of the ground state transition matrix (equivalent of the occupation numbers). WARNINING :: can be negative !!


    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`ao_num`
       * :c:data:`fock_matrix_tc_mo_tot`
       * :c:data:`im_thresh_tc`
       * :c:data:`mo_num`
       * :c:data:`tc_transition_matrix_ao`
       * :c:data:`tc_transition_matrix_mo`
       * :c:data:`thresh_biorthog_diag`
       * :c:data:`thresh_biorthog_nondiag`

    Needed by:

    .. hlist::
       :columns: 3

       * :c:data:`fock_diag_sorted_r_natorb`


.. c:var:: double overlap_natorb_tc_eigvec_ao


    File : :file:`tc_natorb.irp.f`

    .. code:: fortran

        double precision, allocatable	:: natorb_tc_reigvec_ao	(ao_num,mo_num)
        double precision, allocatable	:: natorb_tc_leigvec_ao	(ao_num,mo_num)
        double precision, allocatable	:: overlap_natorb_tc_eigvec_ao	(mo_num,mo_num)


    EIGENVECTORS OF FOCK MATRIX ON THE AO BASIS and their OVERLAP

    THE OVERLAP SHOULD BE THE SAME AS overlap_natorb_tc_eigvec_mo

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`ao_num`
       * :c:data:`ao_overlap`
       * :c:data:`fock_diag_sorted_r_natorb`
       * :c:data:`mo_l_coef`
       * :c:data:`mo_num`
       * :c:data:`mo_r_coef`



.. c:var:: double psi_bitcleft_bilinear_matrix_values


    File : :file:`psi_left_qmc.irp.f`

    .. code:: fortran

        double precision, allocatable	:: psi_bitcleft_bilinear_matrix_values	(N_det,N_states)


    Sparse coefficient matrix if the wave function is expressed in a bilinear form :
     :math:`D_\alpha^\dagger.C.D_\beta`

    Rows are :math:`\alpha`  determinants and columns are :math:`\beta` .

    Order refers to psi_det

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`n_det`
       * :c:data:`n_states`
       * :c:data:`psi_bilinear_matrix_values`
       * :c:data:`psi_bilinear_matrix_values`
       * :c:data:`psi_l_coef_bi_ortho`



.. c:var:: int psi_selectors


    File : :file:`selectors.irp.f`

    .. code:: fortran

        integer(bit_kind), allocatable	:: psi_selectors	(N_int,2,psi_selectors_size)
        double precision, allocatable	:: psi_selectors_coef	(psi_selectors_size,N_states)
        double precision, allocatable	:: psi_selectors_coef_tc	(psi_selectors_size,2,N_states)


    Determinants on which we apply <i|H|psi> for perturbation.
    psi_selectors_coef_tc(iii,1,istate) = left  coefficient of the iii determinant
    psi_selectors_coef_tc(iii,2,istate) = right coefficient of the iii determinant

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`n_det_selectors`
       * :c:data:`n_int`
       * :c:data:`n_states`
       * :c:data:`psi_det_sorted_gen`
       * :c:data:`psi_det_sorted_tc`
       * :c:data:`psi_selectors_size`

    Needed by:

    .. hlist::
       :columns: 3

       * :c:data:`psi_selectors_coef_transp`


.. c:var:: double psi_selectors_coef


    File : :file:`selectors.irp.f`

    .. code:: fortran

        integer(bit_kind), allocatable	:: psi_selectors	(N_int,2,psi_selectors_size)
        double precision, allocatable	:: psi_selectors_coef	(psi_selectors_size,N_states)
        double precision, allocatable	:: psi_selectors_coef_tc	(psi_selectors_size,2,N_states)


    Determinants on which we apply <i|H|psi> for perturbation.
    psi_selectors_coef_tc(iii,1,istate) = left  coefficient of the iii determinant
    psi_selectors_coef_tc(iii,2,istate) = right coefficient of the iii determinant

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`n_det_selectors`
       * :c:data:`n_int`
       * :c:data:`n_states`
       * :c:data:`psi_det_sorted_gen`
       * :c:data:`psi_det_sorted_tc`
       * :c:data:`psi_selectors_size`

    Needed by:

    .. hlist::
       :columns: 3

       * :c:data:`psi_selectors_coef_transp`


.. c:var:: double psi_selectors_coef_tc


    File : :file:`selectors.irp.f`

    .. code:: fortran

        integer(bit_kind), allocatable	:: psi_selectors	(N_int,2,psi_selectors_size)
        double precision, allocatable	:: psi_selectors_coef	(psi_selectors_size,N_states)
        double precision, allocatable	:: psi_selectors_coef_tc	(psi_selectors_size,2,N_states)


    Determinants on which we apply <i|H|psi> for perturbation.
    psi_selectors_coef_tc(iii,1,istate) = left  coefficient of the iii determinant
    psi_selectors_coef_tc(iii,2,istate) = right coefficient of the iii determinant

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`n_det_selectors`
       * :c:data:`n_int`
       * :c:data:`n_states`
       * :c:data:`psi_det_sorted_gen`
       * :c:data:`psi_det_sorted_tc`
       * :c:data:`psi_selectors_size`

    Needed by:

    .. hlist::
       :columns: 3

       * :c:data:`psi_selectors_coef_transp`


.. c:var:: double psi_selectors_coef_transp


    File : :file:`selectors.irp.f`

    .. code:: fortran

        double precision, allocatable	:: psi_selectors_coef_transp	(N_states,psi_selectors_size)
        double precision, allocatable	:: psi_selectors_coef_transp_tc	(N_states,2,psi_selectors_size)


    Transposed psi_selectors

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`n_det_selectors`
       * :c:data:`n_states`
       * :c:data:`psi_selectors`
       * :c:data:`psi_selectors_size`



.. c:var:: double psi_selectors_coef_transp_tc


    File : :file:`selectors.irp.f`

    .. code:: fortran

        double precision, allocatable	:: psi_selectors_coef_transp	(N_states,psi_selectors_size)
        double precision, allocatable	:: psi_selectors_coef_transp_tc	(N_states,2,psi_selectors_size)


    Transposed psi_selectors

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`n_det_selectors`
       * :c:data:`n_states`
       * :c:data:`psi_selectors`
       * :c:data:`psi_selectors_size`



.. c:var:: int psi_selectors_size


    File : :file:`selectors.irp.f`

    .. code:: fortran

        integer(size_t)	:: psi_selectors_size



    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`psi_det_size`

    Needed by:

    .. hlist::
       :columns: 3

       * :c:data:`psi_selectors`
       * :c:data:`psi_selectors_coef_l`
       * :c:data:`psi_selectors_coef_lr`
       * :c:data:`psi_selectors_coef_r`
       * :c:data:`psi_selectors_coef_transp`


.. c:var:: double tc_bi_ortho_dipole


    File : :file:`tc_prop.irp.f`

    .. code:: fortran

        double precision, allocatable	:: tc_bi_ortho_dipole	(3,N_states)



    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`mo_bi_orth_bipole_x`
       * :c:data:`mo_num`
       * :c:data:`n_states`
       * :c:data:`nucl_charge`
       * :c:data:`nucl_coord`
       * :c:data:`nucl_num`
       * :c:data:`tc_transition_matrix_mo`



.. c:var:: double tc_mulliken_spin_densities


    File : :file:`spin_mulliken.irp.f`

    .. code:: fortran

        double precision, allocatable	:: tc_mulliken_spin_densities	(nucl_num,N_states)


    ATOMIC SPIN POPULATION (ALPHA MINUS BETA)

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`ao_nucl`
       * :c:data:`ao_num`
       * :c:data:`n_states`
       * :c:data:`nucl_num`
       * :c:data:`tc_spin_gross_orbital_product`



.. c:var:: double tc_spin_dens_right_only


    File : :file:`test_spin_dens.irp.f`

    .. code:: fortran

        double precision, allocatable	:: tc_spin_dens_right_only	(ao_num,ao_num)



    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`ao_num`
       * :c:data:`elec_alpha_num`
       * :c:data:`elec_beta_num`
       * :c:data:`mo_r_coef_normalized`

    Needed by:

    .. hlist::
       :columns: 3

       * :c:data:`tc_spin_population`


.. c:var:: double tc_spin_gross_orbital_product


    File : :file:`spin_mulliken.irp.f`

    .. code:: fortran

        double precision, allocatable	:: tc_spin_gross_orbital_product	(ao_num,N_states)


    gross orbital product for the spin population

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`ao_num`
       * :c:data:`n_states`
       * :c:data:`tc_spin_population`

    Needed by:

    .. hlist::
       :columns: 3

       * :c:data:`tc_mulliken_spin_densities`
       * :c:data:`tc_spin_population_angular_momentum`


.. c:var:: double tc_spin_population


    File : :file:`spin_mulliken.irp.f`

    .. code:: fortran

        double precision, allocatable	:: tc_spin_population	(ao_num,ao_num,N_states)


    spin population on the ao basis :
    tc_spin_population(i,j) = rho_AO(alpha)(i,j) - rho_AO(beta)(i,j) * <AO_i|AO_j>

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`ao_num`
       * :c:data:`ao_overlap`
       * :c:data:`n_states`
       * :c:data:`only_spin_tc_right`
       * :c:data:`tc_spin_dens_right_only`
       * :c:data:`tc_spin_transition_matrix_ao`

    Needed by:

    .. hlist::
       :columns: 3

       * :c:data:`tc_spin_gross_orbital_product`


.. c:var:: double tc_spin_population_angular_momentum


    File : :file:`spin_mulliken.irp.f`

    .. code:: fortran

        double precision, allocatable	:: tc_spin_population_angular_momentum	(0:ao_l_max,N_states)
        double precision, allocatable	:: tc_spin_population_angular_momentum_per_atom	(0:ao_l_max,nucl_num,N_states)



    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`ao_l`
       * :c:data:`ao_nucl`
       * :c:data:`ao_num`
       * :c:data:`n_states`
       * :c:data:`nucl_num`
       * :c:data:`tc_spin_gross_orbital_product`



.. c:var:: double tc_spin_population_angular_momentum_per_atom


    File : :file:`spin_mulliken.irp.f`

    .. code:: fortran

        double precision, allocatable	:: tc_spin_population_angular_momentum	(0:ao_l_max,N_states)
        double precision, allocatable	:: tc_spin_population_angular_momentum_per_atom	(0:ao_l_max,nucl_num,N_states)



    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`ao_l`
       * :c:data:`ao_nucl`
       * :c:data:`ao_num`
       * :c:data:`n_states`
       * :c:data:`nucl_num`
       * :c:data:`tc_spin_gross_orbital_product`



.. c:var:: double tc_spin_transition_matrix_ao


    File : :file:`tc_prop.irp.f`

    .. code:: fortran

        double precision, allocatable	:: tc_spin_transition_matrix_ao	(ao_num,ao_num,N_states,N_states)


    tc_spin_transition_matrix_ao(p,h,istate,jstate) in the AO basis

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`ao_num`
       * :c:data:`mo_l_coef`
       * :c:data:`mo_num`
       * :c:data:`mo_r_coef`
       * :c:data:`n_states`
       * :c:data:`tc_spin_transition_matrix_mo`

    Needed by:

    .. hlist::
       :columns: 3

       * :c:data:`tc_spin_population`


.. c:var:: double tc_spin_transition_matrix_mo


    File : :file:`tc_prop.irp.f`

    .. code:: fortran

        double precision, allocatable	:: tc_spin_transition_matrix_mo	(mo_num,mo_num,N_states,N_states)


    tc_spin_transition_matrix_mo = tc_transition_matrix_mo_alpha - tc_transition_matrix_mo_beta

    where <Chi_istate| and |Phi_jstate> are the left/right eigenvectors on a bi-ortho basis

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`mo_num`
       * :c:data:`n_states`
       * :c:data:`tc_transition_matrix_mo_beta`

    Needed by:

    .. hlist::
       :columns: 3

       * :c:data:`tc_spin_transition_matrix_ao`


.. c:var:: double tc_transition_matrix_ao


    File : :file:`tc_prop.irp.f`

    .. code:: fortran

        double precision, allocatable	:: tc_transition_matrix_ao	(ao_num,ao_num,N_states,N_states)


    tc_transition_matrix(p,h,istate,jstate) in the AO basis

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`ao_num`
       * :c:data:`mo_l_coef`
       * :c:data:`mo_num`
       * :c:data:`mo_r_coef`
       * :c:data:`n_states`
       * :c:data:`tc_transition_matrix_mo`

    Needed by:

    .. hlist::
       :columns: 3

       * :c:data:`natorb_tc_reigvec_mo`


.. c:var:: double tc_transition_matrix_mo


    File : :file:`tc_prop.irp.f`

    .. code:: fortran

        double precision, allocatable	:: tc_transition_matrix_mo	(mo_num,mo_num,N_states,N_states)


    tc_transition_matrix_mo(p,h,istate,jstate) = \sum_{sigma=alpha,beta} <Chi_istate| a^\dagger_p,sigma a_h,sigma |Phi_jstate>

    where <Chi_istate| and |Phi_jstate> are the left/right eigenvectors on a bi-ortho basis

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`mo_num`
       * :c:data:`n_states`
       * :c:data:`tc_transition_matrix_mo_beta`

    Needed by:

    .. hlist::
       :columns: 3

       * :c:data:`natorb_tc_reigvec_mo`
       * :c:data:`tc_bi_ortho_dipole`
       * :c:data:`tc_transition_matrix_ao`


.. c:var:: double tc_transition_matrix_mo_alpha


    File : :file:`tc_prop.irp.f`

    .. code:: fortran

        double precision, allocatable	:: tc_transition_matrix_mo_beta	(mo_num,mo_num,N_states,N_states)
        double precision, allocatable	:: tc_transition_matrix_mo_alpha	(mo_num,mo_num,N_states,N_states)


    tc_transition_matrix_mo_alpha(p,h,istate,jstate) = <Chi_istate| a^\dagger_p,alpha a_h,alpha |Phi_jstate>

    tc_transition_matrix_mo_beta(p,h,istate,jstate) = <Chi_istate| a^\dagger_p,beta a_h,beta |Phi_jstate>

    where <Chi_istate| and |Phi_jstate> are the left/right eigenvectors on a bi-ortho basis

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`mo_num`
       * :c:data:`n_det`
       * :c:data:`n_int`
       * :c:data:`n_states`
       * :c:data:`psi_det`
       * :c:data:`psi_l_coef_bi_ortho`
       * :c:data:`psi_r_coef_bi_ortho`

    Needed by:

    .. hlist::
       :columns: 3

       * :c:data:`tc_spin_transition_matrix_mo`
       * :c:data:`tc_transition_matrix_mo`


.. c:var:: double tc_transition_matrix_mo_beta


    File : :file:`tc_prop.irp.f`

    .. code:: fortran

        double precision, allocatable	:: tc_transition_matrix_mo_beta	(mo_num,mo_num,N_states,N_states)
        double precision, allocatable	:: tc_transition_matrix_mo_alpha	(mo_num,mo_num,N_states,N_states)


    tc_transition_matrix_mo_alpha(p,h,istate,jstate) = <Chi_istate| a^\dagger_p,alpha a_h,alpha |Phi_jstate>

    tc_transition_matrix_mo_beta(p,h,istate,jstate) = <Chi_istate| a^\dagger_p,beta a_h,beta |Phi_jstate>

    where <Chi_istate| and |Phi_jstate> are the left/right eigenvectors on a bi-ortho basis

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`mo_num`
       * :c:data:`n_det`
       * :c:data:`n_int`
       * :c:data:`n_states`
       * :c:data:`psi_det`
       * :c:data:`psi_l_coef_bi_ortho`
       * :c:data:`psi_r_coef_bi_ortho`

    Needed by:

    .. hlist::
       :columns: 3

       * :c:data:`tc_spin_transition_matrix_mo`
       * :c:data:`tc_transition_matrix_mo`


.. c:var:: double threshold_selectors


    File : :file:`selectors.irp.f`

    .. code:: fortran

        double precision	:: threshold_selectors


    Thresholds on selectors (fraction of the square of the norm)

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`threshold_generators`




Subroutines / functions
-----------------------

.. c:function:: void diagonalize_ci_tc_bi_ortho(void)


    File : :file:`diagonalize_ci.irp.f`

    .. code:: fortran

        subroutine diagonalize_CI_tc_bi_ortho(ndet, E_tc, norm )


    Replace the coefficients of the CI states by the coefficients of the
    eigenstates of the CI matrix

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`eigval_right_tc_bi_orth`
       * :c:data:`eigval_right_tc_bi_orth`
       * :c:data:`eigval_right_tc_bi_orth`
       * :c:data:`mo_l_coef`
       * :c:data:`mo_r_coef`
       * :c:data:`n_det`
       * :c:data:`n_states`
       * :c:data:`eigval_right_tc_bi_orth`
       * :c:data:`nuclear_repulsion`
       * :c:data:`psi_coef`
       * :c:data:`psi_energy`
       * :c:data:`psi_l_coef_bi_ortho`
       * :c:data:`psi_r_coef_bi_ortho`
       * :c:data:`psi_energy`
       * :c:data:`eigval_right_tc_bi_orth`

    Called by:

    .. hlist::
       :columns: 3

       * :c:func:`kernel_cipsi_diag`
       * :c:func:`kernel_cipsi_diag_first`
       * :c:func:`kernel_cipsi_final_pt2`
       * :c:func:`kernel_cipsi_truncate`
       * :c:func:`lifecycle_check_tc`
       * :c:func:`tc_pt2_status`

    Calls:

    .. hlist::
       :columns: 3

       * :c:func:`save_tc_bi_ortho_wavefunction`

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
       * :c:data:`eigval_right_tc_bi_orth`


.. c:function:: void provide_for_tc_pt2(void)


    File : :file:`pt2_stoch_routines.irp.f`

    .. code:: fortran

        subroutine provide_for_tc_pt2



    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`dominant_dets_of_cfgs`
       * :c:data:`n_dominant_dets_of_cfgs`
       * :c:data:`psi_det_sorted_tc`
       * :c:data:`psi_det_sorted_tc`
       * :c:data:`psi_selectors_coef_transp`

    Called by:

    .. hlist::
       :columns: 3

       * :c:func:`kernel_cipsi_final_pt2`
       * :c:func:`kernel_cipsi_prepare_pt2`
       * :c:func:`tc_pt2_status`


.. c:function:: void routine_diag(void)


    File : :file:`diagonalize_tc_h.irp.f`

    .. code:: fortran

        subroutine routine_diag()



    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`angle_left_right`
       * :c:data:`eigval_right_tc_bi_orth`
       * :c:data:`n_det`
       * :c:data:`n_states`
       * :c:data:`nol_0e`
       * :c:data:`nol_1e`
       * :c:data:`nol_standard`

    Called by:

    .. hlist::
       :columns: 3

       * :c:func:`diagonalize_tc_h`

    Calls:

    .. hlist::
       :columns: 3

       * :c:func:`write_tc_bi_ortho_json`


.. c:function:: void run_cipsi_tc(void)


    File : :file:`fci_tc_bi_ortho.irp.f`

    .. code:: fortran

        subroutine run_cipsi_tc()



    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`do_pt2`
       * :c:data:`elec_alpha_num`
       * :c:data:`elec_beta_num`
       * :c:data:`fock_matrix_tc_mo_tot`
       * :c:data:`mo_bi_ortho_tc_one_e`
       * :c:data:`mo_bi_ortho_tc_two_e`
       * :c:data:`n_states`
       * :c:data:`psi_coef`
       * :c:data:`psi_det`
       * :c:data:`three_body_h_tc`

    Called by:

    .. hlist::
       :columns: 3

       * :c:func:`fci_tc_bi_ortho`

    Calls:

    .. hlist::
       :columns: 3

       * :c:func:`json_finalize`
       * :c:func:`provide_all_three_ints_bi_ortho`
       * :c:func:`run_cipsi_status`
       * :c:func:`run_stochastic_cipsi_status`

    Touches:

    .. hlist::
       :columns: 3

       * :c:data:`psi_configuration`
       * :c:data:`n_det`
       * :c:data:`c0_weight`
       * :c:data:`eigval_right_tc_bi_orth`
       * :c:data:`eigval_right_tc_bi_orth`
       * :c:data:`eigval_right_tc_bi_orth`
       * :c:data:`eigval_right_tc_bi_orth`
       * :c:data:`psi_coef`
       * :c:data:`psi_det_sorted_bit`
       * :c:data:`psi_det_sorted_bit`
       * :c:data:`psi_configuration`
       * :c:data:`psi_det`
       * :c:data:`psi_det_size`
       * :c:data:`psi_det_sorted_bit`
       * :c:data:`psi_det_sorted_bit_tc`
       * :c:data:`psi_energy`
       * :c:data:`psi_l_coef_bi_ortho`
       * :c:data:`psi_det_sorted_bit_tc`
       * :c:data:`psi_r_coef_bi_ortho`
       * :c:data:`psi_det_sorted_bit_tc`
       * :c:data:`psi_energy`
       * :c:data:`pt2_match_weight`
       * :c:data:`pt2_overlap`
       * :c:data:`pt2_stoch_istate`
       * :c:data:`eigval_right_tc_bi_orth`
       * :c:data:`selection_weight`
       * :c:data:`state_average_weight`
       * :c:data:`threshold_davidson_pt2`
       * :c:data:`threshold_generators`
       * :c:data:`variance_match_weight`


.. c:function:: void run_pt2_tc(void)


    File : :file:`pt2_tc.irp.f`

    .. code:: fortran

        subroutine run_pt2_tc()



    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`elec_alpha_num`
       * :c:data:`elec_beta_num`
       * :c:data:`mo_bi_ortho_tc_one_e`
       * :c:data:`mo_bi_ortho_tc_two_e`
       * :c:data:`psi_coef`
       * :c:data:`psi_det`
       * :c:data:`three_body_h_tc`

    Called by:

    .. hlist::
       :columns: 3

       * :c:func:`pt2_tc`

    Calls:

    .. hlist::
       :columns: 3

       * :c:func:`json_finalize`
       * :c:func:`json_init`
       * :c:func:`provide_all_three_ints_bi_ortho`
       * :c:func:`tc_pt2_status`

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
       * :c:data:`pt2_match_weight`
       * :c:data:`pt2_overlap`
       * :c:data:`pt2_stoch_istate`
       * :c:data:`eigval_right_tc_bi_orth`
       * :c:data:`selection_weight`
       * :c:data:`state_average_weight`
       * :c:data:`threshold_davidson_pt2`
       * :c:data:`threshold_generators`
       * :c:data:`variance_match_weight`


.. c:function:: void tc_print_mulliken_sd(void)


    File : :file:`spin_mulliken.irp.f`

    .. code:: fortran

        subroutine tc_print_mulliken_sd



    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`ao_l`
       * :c:data:`ao_nucl`
       * :c:data:`ao_num`
       * :c:data:`element_name`
       * :c:data:`l_to_character`
       * :c:data:`nucl_charge`
       * :c:data:`nucl_num`
       * :c:data:`tc_mulliken_spin_densities`
       * :c:data:`tc_spin_gross_orbital_product`
       * :c:data:`tc_spin_population_angular_momentum`


.. c:function:: void tc_pt2(void)


    File : :file:`pt2.irp.f`

    .. code:: fortran

        subroutine tc_pt2


    Legacy entry point; status is available through tc_pt2_status.

    Calls:

    .. hlist::
       :columns: 3

       * :c:func:`tc_pt2_status`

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
       * :c:data:`pt2_match_weight`
       * :c:data:`pt2_overlap`
       * :c:data:`pt2_stoch_istate`
       * :c:data:`eigval_right_tc_bi_orth`
       * :c:data:`selection_weight`
       * :c:data:`state_average_weight`
       * :c:data:`threshold_davidson_pt2`
       * :c:data:`threshold_generators`
       * :c:data:`variance_match_weight`


.. c:function:: void tc_pt2_status(void)


    File : :file:`pt2.irp.f`

    .. code:: fortran

        subroutine tc_pt2_status(status, reason)


    Selected Full Configuration Interaction with Stochastic selection and PT2.

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`do_pt2`
       * :c:data:`fock_matrix_tc_mo_tot`
       * :c:data:`h_apply_buffer_allocated`
       * :c:data:`mo_bi_ortho_tc_two_e_transp`
       * :c:data:`mo_num`
       * :c:data:`n_det`
       * :c:data:`n_states`
       * :c:data:`psi_configuration`
       * :c:data:`psi_energy`
       * :c:data:`pt2_relative_error`
       * :c:data:`tc_2e_3idx_coulomb_integrals_transp`
       * :c:data:`threshold_generators`
       * :c:data:`transpose_two_e_int`

    Called by:

    .. hlist::
       :columns: 3

       * :c:func:`run_pt2_tc`
       * :c:func:`tc_pt2`

    Calls:

    .. hlist::
       :columns: 3

       * :c:func:`check_mem`
       * :c:func:`cipsi_tc_json_iteration_energy`
       * :c:func:`diagonalize_ci_tc_bi_ortho`
       * :c:func:`increment_n_iter`
       * :c:func:`print_extrapolated_energy`
       * :c:func:`print_summary_tc`
       * :c:func:`provide_for_tc_pt2`
       * :c:func:`pt2_alloc`
       * :c:func:`pt2_dealloc`
       * :c:func:`pt2_stochastic`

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
       * :c:data:`pt2_match_weight`
       * :c:data:`pt2_overlap`
       * :c:data:`pt2_stoch_istate`
       * :c:data:`eigval_right_tc_bi_orth`
       * :c:data:`selection_weight`
       * :c:data:`state_average_weight`
       * :c:data:`threshold_davidson_pt2`
       * :c:data:`threshold_generators`
       * :c:data:`variance_match_weight`


.. c:function:: void test_3e(void)


    File : :file:`bi_ort_ints.irp.f`

    .. code:: fortran

        subroutine test_3e



    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`mo_num`

    Calls:

    .. hlist::
       :columns: 3

       * :c:func:`give_integrals_3_body_bi_ort`
       * :c:func:`give_integrals_3_body_bi_ort_old`


.. c:function:: void test_4idx(void)


    File : :file:`bi_ort_ints.irp.f`

    .. code:: fortran

        subroutine test_4idx()



    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`mo_num`
       * :c:data:`three_e_4_idx_direct_bi_ort`
       * :c:data:`three_e_4_idx_cycle_1_bi_ort_old`
       * :c:data:`three_e_4_idx_direct_bi_ort`
       * :c:data:`three_e_4_idx_direct_bi_ort_old`
       * :c:data:`three_e_4_idx_direct_bi_ort`
       * :c:data:`three_e_4_idx_exch13_bi_ort_old`
       * :c:data:`three_e_4_idx_direct_bi_ort`
       * :c:data:`three_e_4_idx_exch23_bi_ort_old`


.. c:function:: void test_4idx2(void)


    File : :file:`bi_ort_ints.irp.f`

    .. code:: fortran

        subroutine test_4idx2()



    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`three_e_4_idx_direct_bi_ort`


.. c:function:: void test_4idx_n4(void)


    File : :file:`bi_ort_ints.irp.f`

    .. code:: fortran

        subroutine test_4idx_n4()



    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`mo_num`
       * :c:data:`three_e_4_idx_direct_bi_ort_n4`
       * :c:data:`three_e_4_idx_cycle_1_bi_ort_old`
       * :c:data:`three_e_4_idx_direct_bi_ort_n4`
       * :c:data:`three_e_4_idx_direct_bi_ort_old`
       * :c:data:`three_e_4_idx_direct_bi_ort_n4`
       * :c:data:`three_e_4_idx_exch13_bi_ort_old`
       * :c:data:`three_e_4_idx_exch23_bi_ort_n4`
       * :c:data:`three_e_4_idx_exch23_bi_ort_old`


.. c:function:: void test_5idx(void)


    File : :file:`bi_ort_ints.irp.f`

    .. code:: fortran

        subroutine test_5idx



    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`mo_num`
       * :c:data:`three_e_5_idx_direct_bi_ort`
       * :c:data:`three_e_5_idx_direct_bi_ort_old`


.. c:function:: void test_5idx2(void)


    File : :file:`bi_ort_ints.irp.f`

    .. code:: fortran

        subroutine test_5idx2



    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`three_e_5_idx_direct_bi_ort`


.. c:function:: void test_int2_grad1_u12_bimo_t(void)


    File : :file:`bi_ort_ints.irp.f`

    .. code:: fortran

        subroutine test_int2_grad1_u12_bimo_t()



    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`int2_grad1_u12_bimo_t`
       * :c:data:`int2_grad1_u12_bimo_t_old`
       * :c:data:`mo_num`
       * :c:data:`n_points_final_grid`


.. c:function:: void test_mos_in_r(void)


    File : :file:`bi_ort_ints.irp.f`

    .. code:: fortran

        subroutine test_mos_in_r()



    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`mo_num`
       * :c:data:`mos_l_in_r_array_transp`
       * :c:data:`mos_l_in_r_array_transp_old`
       * :c:data:`mos_l_in_r_array_transp`
       * :c:data:`mos_r_in_r_array_transp_old`
       * :c:data:`n_points_final_grid`


.. c:function:: void test_nol_fc(void)


    File : :file:`bi_ort_ints.irp.f`

    .. code:: fortran

        subroutine test_nol_fc



    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`mo_num`
       * :c:data:`nol_0e`
       * :c:data:`nol_0e_v0`
       * :c:data:`nol_1e`
       * :c:data:`nol_1e_v0`
       * :c:data:`nol_2e`
       * :c:data:`nol_2e_v0`


.. c:function:: void test_total_fc(void)


    File : :file:`bi_ort_ints.irp.f`

    .. code:: fortran

        subroutine test_total_fc



    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`mo_bi_ortho_tc_two_e_chemist`
       * :c:data:`mo_num`

    Called by:

    .. hlist::
       :columns: 3

       * :c:func:`bi_ort_ints`


.. c:function:: void write_tc_bi_ortho_json(void)


    File : :file:`diagonalize_tc_h.irp.f`

    .. code:: fortran

        subroutine write_tc_bi_ortho_json(energy, s2, lr, angles, max_angle)


    Log already-computed states and TC diagnostics.  Passing the arrays
    avoids re-providing the TC eigensolver from inside the JSON writer.

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`mo_num`
       * :c:data:`n_det`
       * :c:data:`n_states`

    Called by:

    .. hlist::
       :columns: 3

       * :c:func:`routine_diag`

    Calls:

    .. hlist::
       :columns: 3

       * :c:func:`json_add`


.. c:function:: void write_tc_energy(void)


    File : :file:`tc_utils.irp.f`

    .. code:: fortran

        subroutine write_tc_energy()



    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`n_det`
       * :c:data:`n_int`
       * :c:data:`n_states`
       * :c:data:`psi_det`
       * :c:data:`psi_l_coef_bi_ortho`
       * :c:data:`psi_r_coef_bi_ortho`

    Calls:

    .. hlist::
       :columns: 3

       * :c:func:`ezfio_set_transcorrelated_tc_gs_energy`
       * :c:func:`htilde_mu_mat_opt_bi_ortho`


.. c:function:: void write_tc_gs_var_hf(void)


    File : :file:`tc_utils.irp.f`

    .. code:: fortran

        subroutine write_tc_gs_var_HF()



    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`n_det`
       * :c:data:`n_int`
       * :c:data:`psi_det`

    Calls:

    .. hlist::
       :columns: 3

       * :c:func:`ezfio_set_transcorrelated_tc_gs_var`
       * :c:func:`htilde_mu_mat_opt_bi_ortho`


.. c:function:: void write_tc_var(void)


    File : :file:`tc_utils.irp.f`

    .. code:: fortran

        subroutine write_tc_var()



    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`n_det`
       * :c:data:`n_int`
       * :c:data:`n_states`
       * :c:data:`psi_det`

    Calls:

    .. hlist::
       :columns: 3

       * :c:func:`htilde_mu_mat_opt_bi_ortho`
