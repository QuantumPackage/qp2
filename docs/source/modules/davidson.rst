.. _module_davidson: 
 
.. program:: davidson 
 
.. default-role:: option 
 
========
davidson
========

Abstract module for Davidson's diagonalization.
It contains everything required for the Davidson algorithm, dressed or
not. If a dressing is used, the dressing column should be defined and
the :ref:`module_davidson_dressed` module should be used. If no dressing
is required, the :ref:`module_davidson` module should be used, and it
has a default zero dressing vector.

The important providers for that module are:

#. :c:data:`psi_energy` which is the expectation value over the wave
   function (:c:data:`psi_det`, :c:data:`psi_coef`) of the Hamiltonian,
   dressed or not. It uses the general subroutine :c:func:`u_0_H_u_0`.

#. :c:data:`psi_energy_two_e` which is the expectation value over the
   wave function (:c:data:`psi_det`, :c:data:`psi_coef`) of the standard
   two-electron Coulomb operator. It uses the general routine
   :c:func:`u_0_H_u_0_two_e`.
 
 
 
Providers 
--------- 
 
.. c:var:: double ci_eigenvectors


    File : :file:`davidson/diagonalize_ci.irp.f`

    .. code:: fortran

        double precision, allocatable	:: ci_electronic_energy	(N_states_diag)
        double precision, allocatable	:: ci_eigenvectors	(N_det,N_states_diag)
        double precision, allocatable	:: ci_s2	(N_states_diag)


    Eigenvectors/values of the |CI| matrix

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`all_mo_integrals`
       * :c:data:`csf_based`
       * :c:data:`diag_algorithm`
       * :c:data:`distributed_davidson`
       * :c:data:`dressing_column_h`
       * :c:data:`expected_s2`
       * :c:data:`h_matrix_all_dets`
       * :c:data:`human_quiet`
       * :c:data:`mpi_master`
       * :c:data:`n_csf`
       * :c:data:`n_det`
       * :c:data:`n_int`
       * :c:data:`n_states`
       * :c:data:`n_states_diag`
       * :c:data:`nthreads_davidson`
       * :c:data:`only_expected_s2`
       * :c:data:`pg_irrep_allowed`
       * :c:data:`pg_irrep_filter`
       * :c:data:`pg_label_ierr`
       * :c:data:`pg_n_col`
       * :c:data:`pg_n_col`
       * :c:data:`pg_thresh`
       * :c:data:`psi_coef`
       * :c:data:`psi_det`
       * :c:data:`s2_eig`
       * :c:data:`s2_matrix_all_dets`
       * :c:data:`state_following`
       * :c:data:`threshold_davidson`

    Needed by:

    .. hlist::
       :columns: 3

       * :c:data:`ci_energy`

 
.. c:var:: double ci_electronic_energy


    File : :file:`davidson/diagonalize_ci.irp.f`

    .. code:: fortran

        double precision, allocatable	:: ci_electronic_energy	(N_states_diag)
        double precision, allocatable	:: ci_eigenvectors	(N_det,N_states_diag)
        double precision, allocatable	:: ci_s2	(N_states_diag)


    Eigenvectors/values of the |CI| matrix

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`all_mo_integrals`
       * :c:data:`csf_based`
       * :c:data:`diag_algorithm`
       * :c:data:`distributed_davidson`
       * :c:data:`dressing_column_h`
       * :c:data:`expected_s2`
       * :c:data:`h_matrix_all_dets`
       * :c:data:`human_quiet`
       * :c:data:`mpi_master`
       * :c:data:`n_csf`
       * :c:data:`n_det`
       * :c:data:`n_int`
       * :c:data:`n_states`
       * :c:data:`n_states_diag`
       * :c:data:`nthreads_davidson`
       * :c:data:`only_expected_s2`
       * :c:data:`pg_irrep_allowed`
       * :c:data:`pg_irrep_filter`
       * :c:data:`pg_label_ierr`
       * :c:data:`pg_n_col`
       * :c:data:`pg_n_col`
       * :c:data:`pg_thresh`
       * :c:data:`psi_coef`
       * :c:data:`psi_det`
       * :c:data:`s2_eig`
       * :c:data:`s2_matrix_all_dets`
       * :c:data:`state_following`
       * :c:data:`threshold_davidson`

    Needed by:

    .. hlist::
       :columns: 3

       * :c:data:`ci_energy`

 
.. c:var:: double ci_energy


    File : :file:`davidson/diagonalize_ci.irp.f`

    .. code:: fortran

        double precision, allocatable	:: ci_energy	(N_states_diag)


    :c:data:`n_states` lowest eigenvalues of the |CI| matrix

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`ci_electronic_energy`
       * :c:data:`distributed_davidson`
       * :c:data:`human_quiet`
       * :c:data:`mpi_master`
       * :c:data:`n_det`
       * :c:data:`n_states`
       * :c:data:`n_states_diag`
       * :c:data:`nuclear_repulsion`
       * :c:data:`output_wall_time_0`
       * :c:data:`pg_n_col`


 
.. c:var:: double ci_s2


    File : :file:`davidson/diagonalize_ci.irp.f`

    .. code:: fortran

        double precision, allocatable	:: ci_electronic_energy	(N_states_diag)
        double precision, allocatable	:: ci_eigenvectors	(N_det,N_states_diag)
        double precision, allocatable	:: ci_s2	(N_states_diag)


    Eigenvectors/values of the |CI| matrix

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`all_mo_integrals`
       * :c:data:`csf_based`
       * :c:data:`diag_algorithm`
       * :c:data:`distributed_davidson`
       * :c:data:`dressing_column_h`
       * :c:data:`expected_s2`
       * :c:data:`h_matrix_all_dets`
       * :c:data:`human_quiet`
       * :c:data:`mpi_master`
       * :c:data:`n_csf`
       * :c:data:`n_det`
       * :c:data:`n_int`
       * :c:data:`n_states`
       * :c:data:`n_states_diag`
       * :c:data:`nthreads_davidson`
       * :c:data:`only_expected_s2`
       * :c:data:`pg_irrep_allowed`
       * :c:data:`pg_irrep_filter`
       * :c:data:`pg_label_ierr`
       * :c:data:`pg_n_col`
       * :c:data:`pg_n_col`
       * :c:data:`pg_thresh`
       * :c:data:`psi_coef`
       * :c:data:`psi_det`
       * :c:data:`s2_eig`
       * :c:data:`s2_matrix_all_dets`
       * :c:data:`state_following`
       * :c:data:`threshold_davidson`

    Needed by:

    .. hlist::
       :columns: 3

       * :c:data:`ci_energy`

 
.. c:var:: char diag_algorithm


    File : :file:`davidson/diagonalization_hs2_dressed.irp.f`

    .. code:: fortran

        character*(64)	:: diag_algorithm	


    Diagonalization algorithm (Davidson or Lapack)

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`n_det`
       * :c:data:`n_det_max_full`
       * :c:data:`n_states`

    Needed by:

    .. hlist::
       :columns: 3

       * :c:data:`ci_electronic_energy`

 
.. c:var:: int dressed_column_idx


    File : :file:`davidson/diagonalization_hs2_dressed.irp.f`

    .. code:: fortran

        integer(size_t), allocatable	:: dressed_column_idx	(N_states)


    Index of the dressed columns

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`n_det`
       * :c:data:`n_states`
       * :c:data:`psi_coef`


 
.. c:var:: double overlap_states


    File : :file:`davidson/overlap_states.irp.f`

    .. code:: fortran

        double precision, allocatable	:: overlap_states	(N_states,N_states)
        double precision, allocatable	:: overlap_states_inv	(N_states,N_states)


    
    S_kl = ck.T x cl
         = psi_coef(:,k).T x psi_coef(:,l)
    

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`n_det`
       * :c:data:`n_states`
       * :c:data:`psi_coef`


 
.. c:var:: double overlap_states_inv


    File : :file:`davidson/overlap_states.irp.f`

    .. code:: fortran

        double precision, allocatable	:: overlap_states	(N_states,N_states)
        double precision, allocatable	:: overlap_states_inv	(N_states,N_states)


    
    S_kl = ck.T x cl
         = psi_coef(:,k).T x psi_coef(:,l)
    

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`n_det`
       * :c:data:`n_states`
       * :c:data:`psi_coef`


 
.. c:var:: double psi_energy


    File : :file:`davidson/u0_hs2_u0.irp.f`

    .. code:: fortran

        double precision, allocatable	:: psi_energy	(N_states)
        double precision, allocatable	:: psi_s2	(N_states)


    psi_energy(i) = :math:`\langle \Psi_i | H | \Psi_i \rangle` 
    
    psi_s2(i) = :math:`\langle \Psi_i | S^2 | \Psi_i \rangle` 

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`distributed_davidson`
       * :c:data:`h_matrix_all_dets`
       * :c:data:`n_det`
       * :c:data:`n_det_max_full`
       * :c:data:`n_int`
       * :c:data:`n_states`
       * :c:data:`n_states_diag`
       * :c:data:`psi_coef`
       * :c:data:`psi_det`
       * :c:data:`psi_det_size`
       * :c:data:`s2_matrix_all_dets`

    Needed by:

    .. hlist::
       :columns: 3

       * :c:data:`psi_energy_with_nucl_rep`

 
.. c:var:: double psi_energy_two_e


    File : :file:`davidson/u0_wee_u0.irp.f`

    .. code:: fortran

        double precision, allocatable	:: psi_energy_two_e	(N_states)


    Energy of the current wave function

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`n_det`
       * :c:data:`n_int`
       * :c:data:`n_states`
       * :c:data:`psi_coef`
       * :c:data:`psi_det`
       * :c:data:`psi_det_size`


 
.. c:var:: double psi_energy_two_e_trans


    File : :file:`davidson/u0_wee_u0.irp.f`

    .. code:: fortran

        double precision, allocatable	:: psi_energy_two_e_trans	(N_states,N_states)


    psi_energy_two_e_trans(istate,jstate) = <Psi_istate\|W_ee \|Psi_jstate>

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`all_mo_integrals`
       * :c:data:`big_array_coulomb_integrals`
       * :c:data:`mo_integrals_map`
       * :c:data:`n_det`
       * :c:data:`n_int`
       * :c:data:`n_states`
       * :c:data:`psi_coef`
       * :c:data:`psi_det`
       * :c:data:`ref_bitmask_two_e_energy`


 
.. c:var:: double psi_energy_with_nucl_rep


    File : :file:`davidson/u0_hs2_u0.irp.f`

    .. code:: fortran

        double precision, allocatable	:: psi_energy_with_nucl_rep	(N_states)


    Energy of the wave function with the nuclear repulsion energy.

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`n_states`
       * :c:data:`nuclear_repulsion`
       * :c:data:`psi_energy`


 
.. c:var:: double psi_s2


    File : :file:`davidson/u0_hs2_u0.irp.f`

    .. code:: fortran

        double precision, allocatable	:: psi_energy	(N_states)
        double precision, allocatable	:: psi_s2	(N_states)


    psi_energy(i) = :math:`\langle \Psi_i | H | \Psi_i \rangle` 
    
    psi_s2(i) = :math:`\langle \Psi_i | S^2 | \Psi_i \rangle` 

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`distributed_davidson`
       * :c:data:`h_matrix_all_dets`
       * :c:data:`n_det`
       * :c:data:`n_det_max_full`
       * :c:data:`n_int`
       * :c:data:`n_states`
       * :c:data:`n_states_diag`
       * :c:data:`psi_coef`
       * :c:data:`psi_det`
       * :c:data:`psi_det_size`
       * :c:data:`s2_matrix_all_dets`

    Needed by:

    .. hlist::
       :columns: 3

       * :c:data:`psi_energy_with_nucl_rep`

 
 
Subroutines / functions 
----------------------- 
 
.. c:function:: void davidson_diag_csf_hjj(void)


    File : :file:`davidson/diagonalization_hcsf_dressed.irp.f`

    .. code:: fortran

        subroutine davidson_diag_csf_hjj(dets_in,u_in,H_jj,energies,dim_in,sze,sze_csf,N_st,N_st_diag_in,Nint,dressing_state,converged)


    Davidson diagonalization with specific diagonal elements of the H matrix
    
    H_jj : specific diagonal H matrix elements to diagonalize de Davidson
    
    dets_in : bitmasks corresponding to determinants
    
    u_in : guess coefficients on the various states. Overwritten
      on exit
    
    dim_in : leftmost dimension of u_in
    
    sze : Number of determinants
    
    N_st : Number of eigenstates
    
    N_st_diag_in : Number of states in which H is diagonalized. Assumed > sze
    
    Initial guess vectors are not necessarily orthonormal

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`davidson_sze_max`
       * :c:data:`disk_based_davidson`
       * :c:data:`distributed_davidson`
       * :c:data:`dressed_column_idx`
       * :c:data:`dressing_column_h`
       * :c:data:`expected_s2`
       * :c:data:`human_quiet`
       * :c:data:`n_csf`
       * :c:data:`n_det`
       * :c:data:`n_int`
       * :c:data:`nproc`
       * :c:data:`nthreads_davidson`
       * :c:data:`nuclear_repulsion`
       * :c:data:`psi_bilinear_matrix_values`
       * :c:data:`psi_bilinear_matrix_order_reverse`
       * :c:data:`psi_coef`
       * :c:data:`psi_det_alpha_unique`
       * :c:data:`psi_det_beta_unique`
       * :c:data:`qp_max_mem`
       * :c:data:`state_following`
       * :c:data:`threshold_davidson`
       * :c:data:`threshold_davidson_from_pt2`
       * :c:data:`threshold_davidson_pt2`

    Called by:

    .. hlist::
       :columns: 3

       * :c:func:`davidson_diag_h_csf`

    Calls:

    .. hlist::
       :columns: 3

       * :c:func:`check_mem`
       * :c:func:`convertwffromcsftodet`
       * :c:func:`convertwffromdettocsf`
       * :c:func:`davidson_json_begin`
       * :c:func:`davidson_json_end`
       * :c:func:`davidson_json_step`
       * :c:func:`dgemm`
       * :c:func:`dswap`
       * :c:func:`dsygv`
       * :c:func:`h_u_0_nstates`
       * :c:func:`h_u_0_nstates_openmp`
       * :c:func:`mmap_create_d`
       * :c:func:`mmap_destroy`
       * :c:func:`normalize`
       * :c:func:`nullify_small_elements`
       * :c:func:`qp_bug`
       * :c:func:`random_number`
       * :c:func:`resident_memory`
       * :c:func:`write_double`
       * :c:func:`write_int`
       * :c:func:`write_time`

    Touches:

    .. hlist::
       :columns: 3

       * :c:data:`nthreads_davidson`

 
.. c:function:: void davidson_diag_h_csf(void)


    File : :file:`davidson/diagonalization_hcsf_dressed.irp.f`

    .. code:: fortran

        subroutine davidson_diag_h_csf(dets_in,u_in,dim_in,energies,sze,sze_csf,N_st,N_st_diag,Nint,dressing_state,converged)


    Davidson diagonalization.
    
    dets_in : bitmasks corresponding to determinants
    
    u_in : guess coefficients on the various states. Overwritten
      on exit
    
    dim_in : leftmost dimension of u_in
    
    sze : Number of determinants
    
    N_st : Number of eigenstates
    
    Initial guess vectors are not necessarily orthonormal

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`all_mo_integrals`
       * :c:data:`dressing_column_h`

    Called by:

    .. hlist::
       :columns: 3

       * :c:data:`ci_electronic_energy`

    Calls:

    .. hlist::
       :columns: 3

       * :c:func:`davidson_diag_csf_hjj`

    Touches:

    .. hlist::
       :columns: 3

       * :c:data:`nthreads_davidson`

 
.. c:function:: void davidson_diag_hjj_sjj(void)


    File : :file:`davidson/diagonalization_hs2_dressed.irp.f`

    .. code:: fortran

        subroutine davidson_diag_hjj_sjj(dets_in,u_in,H_jj,s2_out,energies,dim_in,sze,N_st,N_st_diag_in,Nint,dressing_state,converged)


    Davidson diagonalization with specific diagonal elements of the H matrix
    
    H_jj : specific diagonal H matrix elements to diagonalize de Davidson
    
    S2_out : Output : s^2
    
    dets_in : bitmasks corresponding to determinants
    
    u_in : guess coefficients on the various states. Overwritten
      on exit
    
    dim_in : leftmost dimension of u_in
    
    sze : Number of determinants
    
    N_st : Number of eigenstates
    
    N_st_diag_in : Number of states in which H is diagonalized. Assumed > sze
    
    Initial guess vectors are not necessarily orthonormal

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`davidson_sze_max`
       * :c:data:`disk_based_davidson`
       * :c:data:`distributed_davidson`
       * :c:data:`do_mo_cholesky`
       * :c:data:`dressed_column_idx`
       * :c:data:`dressing_column_h`
       * :c:data:`expected_s2`
       * :c:data:`human_quiet`
       * :c:data:`mo_integrals_cache_shift`
       * :c:data:`mo_num`
       * :c:data:`n_det`
       * :c:data:`n_int`
       * :c:data:`nproc`
       * :c:data:`nthreads_davidson`
       * :c:data:`nuclear_repulsion`
       * :c:data:`only_expected_s2`
       * :c:data:`psi_bilinear_matrix_values`
       * :c:data:`psi_bilinear_matrix_order_reverse`
       * :c:data:`psi_coef`
       * :c:data:`psi_det_alpha_unique`
       * :c:data:`psi_det_beta_unique`
       * :c:data:`qp_max_mem`
       * :c:data:`state_following`
       * :c:data:`store_h`
       * :c:data:`threshold_davidson`
       * :c:data:`threshold_davidson_from_pt2`
       * :c:data:`threshold_davidson_pt2`

    Called by:

    .. hlist::
       :columns: 3

       * :c:func:`davidson_diag_hs2`

    Calls:

    .. hlist::
       :columns: 3

       * :c:func:`check_mem`
       * :c:func:`davidson_apply_stats_add`
       * :c:func:`davidson_apply_stats_driver_enter`
       * :c:func:`davidson_apply_stats_driver_exit`
       * :c:func:`davidson_json_begin`
       * :c:func:`davidson_json_end`
       * :c:func:`davidson_json_step`
       * :c:func:`dgemm`
       * :c:func:`dswap`
       * :c:func:`dsygv`
       * :c:func:`h_s2_u_0_nstates`
       * :c:func:`h_s2_u_0_nstates_openmp`
       * :c:func:`h_store_davidson_enter`
       * :c:func:`h_store_davidson_exit`
       * :c:func:`mmap_create_d`
       * :c:func:`mmap_create_s`
       * :c:func:`mmap_destroy`
       * :c:func:`normalize`
       * :c:func:`nullify_small_elements`
       * :c:func:`pg_det_state_labels`
       * :c:func:`qp_bug`
       * :c:func:`random_number`
       * :c:func:`resident_memory`
       * :c:func:`sgemm`
       * :c:func:`wall_time`
       * :c:func:`write_double`
       * :c:func:`write_int`
       * :c:func:`write_time`

    Touches:

    .. hlist::
       :columns: 3

       * :c:data:`nthreads_davidson`

 
.. c:function:: void davidson_diag_hs2(void)


    File : :file:`davidson/diagonalization_hs2_dressed.irp.f`

    .. code:: fortran

        subroutine davidson_diag_hs2(dets_in,u_in,s2_out,dim_in,energies,sze,N_st,N_st_diag,Nint,dressing_state,converged)


    Davidson diagonalization.
    
    dets_in : bitmasks corresponding to determinants
    
    u_in : guess coefficients on the various states. Overwritten
      on exit
    
    dim_in : leftmost dimension of u_in
    
    sze : Number of determinants
    
    N_st : Number of eigenstates
    
    Initial guess vectors are not necessarily orthonormal

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`all_mo_integrals`
       * :c:data:`dressing_column_h`

    Called by:

    .. hlist::
       :columns: 3

       * :c:data:`ci_electronic_energy`

    Calls:

    .. hlist::
       :columns: 3

       * :c:func:`davidson_diag_hjj_sjj`

    Touches:

    .. hlist::
       :columns: 3

       * :c:data:`nthreads_davidson`

 
.. c:function:: void davidson_diag_nonsym_h(void)


    File : :file:`davidson/diagonalization_nonsym_h_dressed.irp.f`

    .. code:: fortran

        subroutine davidson_diag_nonsym_h(dets_in, u_in, dim_in, energies, sze, N_st, N_st_diag, Nint, dressing_state, converged)


    
    non-sym Davidson diagonalization.
    
    dets_in : bitmasks corresponding to determinants
    
    u_in : guess coefficients on the various states. Overwritten on exit
    
    dim_in : leftmost dimension of u_in
    
    sze : Number of determinants
    
    N_st : Number of eigenstates
    
    Initial guess vectors are not necessarily orthonormal
    

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`all_mo_integrals`
       * :c:data:`dressing_column_h`
       * :c:data:`overlap_states`

    Calls:

    .. hlist::
       :columns: 3

       * :c:func:`davidson_diag_nonsym_hjj`

    Touches:

    .. hlist::
       :columns: 3

       * :c:data:`nthreads_davidson`

 
.. c:function:: void davidson_diag_nonsym_hjj(void)


    File : :file:`davidson/diagonalization_nonsym_h_dressed.irp.f`

    .. code:: fortran

        subroutine davidson_diag_nonsym_hjj(dets_in, u_in, H_jj, energies, dim_in, sze, N_st, N_st_diag_in, Nint, dressing_state, converged)


    
    non-sym Davidson diagonalization with specific diagonal elements of the H matrix
    
    H_jj : specific diagonal H matrix elements to diagonalize de Davidson
    
    dets_in : bitmasks corresponding to determinants
    
    u_in : guess coefficients on the various states. Overwritten on exit
    
    dim_in : leftmost dimension of u_in
    
    sze : Number of determinants
    
    N_st : Number of eigenstates
    
    N_st_diag_in : Number of states in which H is diagonalized. Assumed > sze
    
    Initial guess vectors are not necessarily orthonormal
    

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`davidson_sze_max`
       * :c:data:`disk_based_davidson`
       * :c:data:`distributed_davidson`
       * :c:data:`dressing_column_h`
       * :c:data:`expected_s2`
       * :c:data:`ezfio_work_dir`
       * :c:data:`human_quiet`
       * :c:data:`n_det`
       * :c:data:`n_int`
       * :c:data:`nproc`
       * :c:data:`nthreads_davidson`
       * :c:data:`nuclear_repulsion`
       * :c:data:`overlap_states`
       * :c:data:`psi_bilinear_matrix_values`
       * :c:data:`psi_bilinear_matrix_order_reverse`
       * :c:data:`psi_coef`
       * :c:data:`psi_det_alpha_unique`
       * :c:data:`psi_det_beta_unique`
       * :c:data:`qp_max_mem`
       * :c:data:`state_following`
       * :c:data:`threshold_davidson_from_pt2`
       * :c:data:`threshold_davidson_pt2`
       * :c:data:`threshold_nonsym_davidson`

    Called by:

    .. hlist::
       :columns: 3

       * :c:func:`davidson_diag_nonsym_h`

    Calls:

    .. hlist::
       :columns: 3

       * :c:func:`c_f_pointer`
       * :c:func:`check_mem`
       * :c:func:`davidson_json_begin`
       * :c:func:`davidson_json_end`
       * :c:func:`davidson_json_step`
       * :c:func:`dgemm`
       * :c:func:`diag_nonsym_right`
       * :c:func:`h_u_0_nstates`
       * :c:func:`h_u_0_nstates_openmp`
       * :c:func:`mmap`
       * :c:func:`munmap`
       * :c:func:`normalize`
       * :c:func:`nullify_small_elements`
       * :c:func:`ortho_qr`
       * :c:func:`random_number`
       * :c:func:`resident_memory`
       * :c:func:`write_double`
       * :c:func:`write_int`
       * :c:func:`write_time`

    Touches:

    .. hlist::
       :columns: 3

       * :c:data:`nthreads_davidson`

 
.. c:function:: void davidson_json_end(void)


    File : :file:`davidson/davidson_json_end.irp.f`

    .. code:: fortran

        subroutine davidson_json_end(itertot, converged)


    Writes the JSON block of the Davidson solve opened by
    :c:func:`davidson_json_begin` and filled by :c:func:`davidson_json_step`.
    
    `itertot` is the final value of the routine's outer-loop counter and
    `converged` its exit status.  The step arrays are written only when at least
    one step was recorded; the header keys (`algorithm`, `n_state`, `epoch`) and
    `itertot`, `converged`, `wall_time` always are.
    
    This is a plain procedure of an `.irp.f` file so that it may use `qp_json`
    and `c_functions`: its state module `davidson_json` is a plain `.f90` module,
    and a plain module may not use another project module because the build does
    not order plain objects against each other.

    Called by:

    .. hlist::
       :columns: 3

       * :c:func:`davidson_diag_csf_hjj`
       * :c:func:`davidson_diag_hjj_sjj`
       * :c:func:`davidson_diag_nonsym_hjj`

    Calls:

    .. hlist::
       :columns: 3

       * :c:func:`davidson_json_base`
       * :c:func:`json_add`

 
.. c:function:: void diagonalize_ci(void)


    File : :file:`davidson/diagonalize_ci.irp.f`

    .. code:: fortran

        subroutine diagonalize_CI


    Replace the coefficients of the |CI| states by the coefficients of the
    eigenstates of the |CI| matrix.

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`ci_electronic_energy`
       * :c:data:`ci_electronic_energy`
       * :c:data:`ci_energy`
       * :c:data:`ci_electronic_energy`
       * :c:data:`distributed_davidson`
       * :c:data:`n_det`
       * :c:data:`n_states`
       * :c:data:`psi_coef`
       * :c:data:`psi_energy`
       * :c:data:`psi_energy`

    Touches:

    .. hlist::
       :columns: 3

       * :c:data:`ci_electronic_energy`
       * :c:data:`ci_electronic_energy`
       * :c:data:`ci_energy`
       * :c:data:`ci_electronic_energy`
       * :c:data:`psi_coef`
       * :c:data:`psi_energy`
       * :c:data:`psi_energy`

 
.. c:function:: void h_s2_u_0_nstates(void)


    File : :file:`davidson/davidson_parallel.irp.f`

    .. code:: fortran

        subroutine H_S2_u_0_nstates(v_0,s_0,u_0,N_st,sze)


    Computes $v_0 = H | u_0\rangle$ and $s_0 = S^2  | u_0\rangle$
    
    n : number of determinants
    
    H_jj : array of $\langle j | H | j \rangle$
    
    S2_jj : array of $\langle j | S^2 | j \rangle$
    
    In-process port of the former distributed variant of
    `H_S2_u_0_nstates' (the task server was removed, 2026-11-12): the
    work is the
    same stream of (imin, imax, ishift, istep) column chunks (tasksize
    20000, istep = 2 on the first half of the determinant space) that
    the single in-process worker consumed from the task server; each
    chunk is computed by `H_S2_u_0_nstates_openmp_work', which carries
    its own `NUM_THREADS(nthreads_davidson)' OpenMP team - the
    parallelism the former layer only mediated. The chunks touch
    disjoint columns, so the accumulation is order-independent: the
    result is bit-identical for any thread count. The outputs are
    zeroed over the full (sze, N_st) block first, exactly as the former
    collector did before accumulating the worker results (the callers,
    e.g. u0_hs2_u0, pass freshly allocated, not pre-zeroed arrays).

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`do_mo_cholesky`
       * :c:data:`mpi_initialized`
       * :c:data:`n_det`
       * :c:data:`n_det_max_full`
       * :c:data:`nproc`
       * :c:data:`psi_bilinear_matrix_columns_loc`
       * :c:data:`psi_bilinear_matrix_order_reverse`
       * :c:data:`psi_bilinear_matrix_order_transp_reverse`
       * :c:data:`psi_bilinear_matrix_transp_values`
       * :c:data:`psi_bilinear_matrix_values`
       * :c:data:`psi_det_alpha_unique`
       * :c:data:`psi_det_beta_unique`
       * :c:data:`qp_max_mem`
       * :c:data:`ref_bitmask_energy`

    Called by:

    .. hlist::
       :columns: 3

       * :c:func:`davidson_diag_hjj_sjj`
       * :c:func:`u_0_hs2_u_0`

    Calls:

    .. hlist::
       :columns: 3

       * :c:func:`dset_order_big`
       * :c:func:`dtranspose`
       * :c:func:`h_s2_u_0_nstates_openmp_work`
       * :c:func:`h_store_apply_finish`
       * :c:func:`h_store_conn_acc_add`

 
.. c:function:: void h_s2_u_0_nstates_openmp(void)


    File : :file:`davidson/u0_hs2_u0.irp.f`

    .. code:: fortran

        subroutine H_S2_u_0_nstates_openmp(v_0,s_0,u_0,N_st,sze)


    Computes $v_0 = H | u_0\rangle$ and $s_0 = S^2  | u_0\rangle$.
    
    Assumes that the determinants are in psi_det
    
    istart, iend, ishift, istep split the work between the OpenMP threads.

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`do_mo_cholesky`
       * :c:data:`n_det`
       * :c:data:`n_det_max_full`
       * :c:data:`psi_bilinear_matrix_order_reverse`
       * :c:data:`psi_bilinear_matrix_values`
       * :c:data:`qp_max_mem`

    Called by:

    .. hlist::
       :columns: 3

       * :c:func:`davidson_diag_hjj_sjj`
       * :c:func:`u_0_hs2_u_0`

    Calls:

    .. hlist::
       :columns: 3

       * :c:func:`davidson_apply_stats_add`
       * :c:func:`dset_order_big`
       * :c:func:`dtranspose`
       * :c:func:`h_s2_u_0_nstates_openmp_work`
       * :c:func:`h_store_apply_finish`
       * :c:func:`h_store_conn_acc_add`
       * :c:func:`wall_time`

 
.. c:function:: void h_s2_u_0_nstates_openmp_work(void)


    File : :file:`davidson/u0_hs2_u0.irp.f`

    .. code:: fortran

        subroutine H_S2_u_0_nstates_openmp_work(v_t,s_t,u_t,N_st,sze,istart,iend,ishift,istep)


    Computes $v_t = H | u_t\rangle$ and $s_t = S^2  | u_t\rangle$
    
    Default should be 1,N_det,0,1

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`all_mo_integrals`
       * :c:data:`n_det`
       * :c:data:`n_int`
       * :c:data:`ref_bitmask_energy`

    Called by:

    .. hlist::
       :columns: 3

       * :c:func:`h_s2_u_0_nstates`
       * :c:func:`h_s2_u_0_nstates_openmp`

    Calls:

    .. hlist::
       :columns: 3

       * :c:func:`h_s2_u_0_nstates_openmp_work_1`
       * :c:func:`h_s2_u_0_nstates_openmp_work_2`
       * :c:func:`h_s2_u_0_nstates_openmp_work_3`
       * :c:func:`h_s2_u_0_nstates_openmp_work_4`
       * :c:func:`h_s2_u_0_nstates_openmp_work_n_int`

 
.. c:function:: void h_s2_u_0_nstates_openmp_work_1(void)


    File : :file:`davidson/u0_hs2_u0.irp.f_template_1732`

    .. code:: fortran

        subroutine H_S2_u_0_nstates_openmp_work_1(v_t,s_t,u_t,N_st,sze,istart,iend,ishift,istep)


    Computes $v_t = H | u_t \rangle$ and $s_t = S^2 | u_t\rangle$
    
    Default should be 1,N_det,0,1

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`do_mo_cholesky`
       * :c:data:`n_det`
       * :c:data:`n_int`
       * :c:data:`nthreads_davidson`
       * :c:data:`psi_bilinear_matrix_columns_loc`
       * :c:data:`psi_bilinear_matrix_order_transp_reverse`
       * :c:data:`psi_bilinear_matrix_transp_rows_loc`
       * :c:data:`psi_bilinear_matrix_transp_values`
       * :c:data:`psi_bilinear_matrix_values`
       * :c:data:`psi_det_alpha_unique`
       * :c:data:`psi_det_beta_unique`
       * :c:data:`singles_alpha_csc`
       * :c:data:`singles_alpha_csc_idx`
       * :c:data:`singles_beta_csc`
       * :c:data:`singles_beta_csc_idx`

    Called by:

    .. hlist::
       :columns: 3

       * :c:func:`h_s2_u_0_nstates_openmp_work`

    Calls:

    .. hlist::
       :columns: 3

       * :c:func:`get_all_spin_singles`
       * :c:func:`get_all_spin_singles_and_doubles`
       * :c:func:`h_s2_u_0_nstates_openmp_work_1_cholesky`
       * :c:func:`h_store_apply_work`
       * :c:func:`i_h_j_double_alpha_beta_s2`
       * :c:func:`i_h_j_double_spin`
       * :c:func:`i_h_j_single_spin`

 
.. c:function:: void h_s2_u_0_nstates_openmp_work_1_cholesky(void)


    File : :file:`davidson/u0_hs2_u0.irp.f_template_1732`

    .. code:: fortran

        subroutine H_S2_u_0_nstates_openmp_work_1_cholesky(v_t,s_t,u_t,N_st,sze,istart,iend,ishift,istep)


    Computes $v_t = H | u_t \rangle$ and $s_t = S^2 | u_t\rangle$
    
    Default should be 1,N_det,0,1

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`cholesky_mo_num`
       * :c:data:`mo_integrals_map`
       * :c:data:`mo_num`
       * :c:data:`n_det`
       * :c:data:`n_int`
       * :c:data:`nthreads_davidson`
       * :c:data:`psi_bilinear_matrix_columns_loc`
       * :c:data:`psi_bilinear_matrix_order_transp_reverse`
       * :c:data:`psi_bilinear_matrix_transp_rows_loc`
       * :c:data:`psi_bilinear_matrix_transp_values`
       * :c:data:`psi_bilinear_matrix_values`
       * :c:data:`psi_det_alpha_unique`
       * :c:data:`psi_det_beta_unique`
       * :c:data:`singles_alpha_csc`
       * :c:data:`singles_alpha_csc_idx`
       * :c:data:`singles_beta_csc`
       * :c:data:`singles_beta_csc_idx`

    Called by:

    .. hlist::
       :columns: 3

       * :c:func:`h_s2_u_0_nstates_openmp_work_1`

    Calls:

    .. hlist::
       :columns: 3

       * :c:func:`bitstring_to_list`
       * :c:func:`davidson_apply_stats_add`
       * :c:func:`davidson_apply_stats_begin`
       * :c:func:`davidson_apply_stats_bytes`
       * :c:func:`davidson_apply_stats_census`
       * :c:func:`davidson_apply_stats_col_occ`
       * :c:func:`davidson_apply_stats_conn`
       * :c:func:`davidson_apply_stats_end_work`
       * :c:func:`davidson_apply_stats_kcol`
       * :c:func:`get_all_spin_doubles`
       * :c:func:`get_all_spin_singles`
       * :c:func:`get_double_excitation_spin`
       * :c:func:`get_mo_two_e_integrals_ij`
       * :c:func:`get_single_excitation_spin`
       * :c:func:`h_store_add`
       * :c:func:`h_store_deg`
       * :c:func:`h_store_diag`
       * :c:func:`i_h_j_single_spin`
       * :c:func:`wall_time`

 
.. c:function:: void h_s2_u_0_nstates_openmp_work_2(void)


    File : :file:`davidson/u0_hs2_u0.irp.f_template_1732`

    .. code:: fortran

        subroutine H_S2_u_0_nstates_openmp_work_2(v_t,s_t,u_t,N_st,sze,istart,iend,ishift,istep)


    Computes $v_t = H | u_t \rangle$ and $s_t = S^2 | u_t\rangle$
    
    Default should be 1,N_det,0,1

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`do_mo_cholesky`
       * :c:data:`n_det`
       * :c:data:`n_int`
       * :c:data:`nthreads_davidson`
       * :c:data:`psi_bilinear_matrix_columns_loc`
       * :c:data:`psi_bilinear_matrix_order_transp_reverse`
       * :c:data:`psi_bilinear_matrix_transp_rows_loc`
       * :c:data:`psi_bilinear_matrix_transp_values`
       * :c:data:`psi_bilinear_matrix_values`
       * :c:data:`psi_det_alpha_unique`
       * :c:data:`psi_det_beta_unique`
       * :c:data:`singles_alpha_csc`
       * :c:data:`singles_alpha_csc_idx`
       * :c:data:`singles_beta_csc`
       * :c:data:`singles_beta_csc_idx`

    Called by:

    .. hlist::
       :columns: 3

       * :c:func:`h_s2_u_0_nstates_openmp_work`

    Calls:

    .. hlist::
       :columns: 3

       * :c:func:`get_all_spin_singles`
       * :c:func:`get_all_spin_singles_and_doubles`
       * :c:func:`h_s2_u_0_nstates_openmp_work_2_cholesky`
       * :c:func:`h_store_apply_work`
       * :c:func:`i_h_j_double_alpha_beta_s2`
       * :c:func:`i_h_j_double_spin`
       * :c:func:`i_h_j_single_spin`

 
.. c:function:: void h_s2_u_0_nstates_openmp_work_2_cholesky(void)


    File : :file:`davidson/u0_hs2_u0.irp.f_template_1732`

    .. code:: fortran

        subroutine H_S2_u_0_nstates_openmp_work_2_cholesky(v_t,s_t,u_t,N_st,sze,istart,iend,ishift,istep)


    Computes $v_t = H | u_t \rangle$ and $s_t = S^2 | u_t\rangle$
    
    Default should be 1,N_det,0,1

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`cholesky_mo_num`
       * :c:data:`mo_integrals_map`
       * :c:data:`mo_num`
       * :c:data:`n_det`
       * :c:data:`n_int`
       * :c:data:`nthreads_davidson`
       * :c:data:`psi_bilinear_matrix_columns_loc`
       * :c:data:`psi_bilinear_matrix_order_transp_reverse`
       * :c:data:`psi_bilinear_matrix_transp_rows_loc`
       * :c:data:`psi_bilinear_matrix_transp_values`
       * :c:data:`psi_bilinear_matrix_values`
       * :c:data:`psi_det_alpha_unique`
       * :c:data:`psi_det_beta_unique`
       * :c:data:`singles_alpha_csc`
       * :c:data:`singles_alpha_csc_idx`
       * :c:data:`singles_beta_csc`
       * :c:data:`singles_beta_csc_idx`

    Called by:

    .. hlist::
       :columns: 3

       * :c:func:`h_s2_u_0_nstates_openmp_work_2`

    Calls:

    .. hlist::
       :columns: 3

       * :c:func:`bitstring_to_list`
       * :c:func:`davidson_apply_stats_add`
       * :c:func:`davidson_apply_stats_begin`
       * :c:func:`davidson_apply_stats_bytes`
       * :c:func:`davidson_apply_stats_census`
       * :c:func:`davidson_apply_stats_col_occ`
       * :c:func:`davidson_apply_stats_conn`
       * :c:func:`davidson_apply_stats_end_work`
       * :c:func:`davidson_apply_stats_kcol`
       * :c:func:`get_all_spin_doubles`
       * :c:func:`get_all_spin_singles`
       * :c:func:`get_double_excitation_spin`
       * :c:func:`get_mo_two_e_integrals_ij`
       * :c:func:`get_single_excitation_spin`
       * :c:func:`h_store_add`
       * :c:func:`h_store_deg`
       * :c:func:`h_store_diag`
       * :c:func:`i_h_j_single_spin`
       * :c:func:`wall_time`

 
.. c:function:: void h_s2_u_0_nstates_openmp_work_3(void)


    File : :file:`davidson/u0_hs2_u0.irp.f_template_1732`

    .. code:: fortran

        subroutine H_S2_u_0_nstates_openmp_work_3(v_t,s_t,u_t,N_st,sze,istart,iend,ishift,istep)


    Computes $v_t = H | u_t \rangle$ and $s_t = S^2 | u_t\rangle$
    
    Default should be 1,N_det,0,1

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`do_mo_cholesky`
       * :c:data:`n_det`
       * :c:data:`n_int`
       * :c:data:`nthreads_davidson`
       * :c:data:`psi_bilinear_matrix_columns_loc`
       * :c:data:`psi_bilinear_matrix_order_transp_reverse`
       * :c:data:`psi_bilinear_matrix_transp_rows_loc`
       * :c:data:`psi_bilinear_matrix_transp_values`
       * :c:data:`psi_bilinear_matrix_values`
       * :c:data:`psi_det_alpha_unique`
       * :c:data:`psi_det_beta_unique`
       * :c:data:`singles_alpha_csc`
       * :c:data:`singles_alpha_csc_idx`
       * :c:data:`singles_beta_csc`
       * :c:data:`singles_beta_csc_idx`

    Called by:

    .. hlist::
       :columns: 3

       * :c:func:`h_s2_u_0_nstates_openmp_work`

    Calls:

    .. hlist::
       :columns: 3

       * :c:func:`get_all_spin_singles`
       * :c:func:`get_all_spin_singles_and_doubles`
       * :c:func:`h_s2_u_0_nstates_openmp_work_3_cholesky`
       * :c:func:`h_store_apply_work`
       * :c:func:`i_h_j_double_alpha_beta_s2`
       * :c:func:`i_h_j_double_spin`
       * :c:func:`i_h_j_single_spin`

 
.. c:function:: void h_s2_u_0_nstates_openmp_work_3_cholesky(void)


    File : :file:`davidson/u0_hs2_u0.irp.f_template_1732`

    .. code:: fortran

        subroutine H_S2_u_0_nstates_openmp_work_3_cholesky(v_t,s_t,u_t,N_st,sze,istart,iend,ishift,istep)


    Computes $v_t = H | u_t \rangle$ and $s_t = S^2 | u_t\rangle$
    
    Default should be 1,N_det,0,1

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`cholesky_mo_num`
       * :c:data:`mo_integrals_map`
       * :c:data:`mo_num`
       * :c:data:`n_det`
       * :c:data:`n_int`
       * :c:data:`nthreads_davidson`
       * :c:data:`psi_bilinear_matrix_columns_loc`
       * :c:data:`psi_bilinear_matrix_order_transp_reverse`
       * :c:data:`psi_bilinear_matrix_transp_rows_loc`
       * :c:data:`psi_bilinear_matrix_transp_values`
       * :c:data:`psi_bilinear_matrix_values`
       * :c:data:`psi_det_alpha_unique`
       * :c:data:`psi_det_beta_unique`
       * :c:data:`singles_alpha_csc`
       * :c:data:`singles_alpha_csc_idx`
       * :c:data:`singles_beta_csc`
       * :c:data:`singles_beta_csc_idx`

    Called by:

    .. hlist::
       :columns: 3

       * :c:func:`h_s2_u_0_nstates_openmp_work_3`

    Calls:

    .. hlist::
       :columns: 3

       * :c:func:`bitstring_to_list`
       * :c:func:`davidson_apply_stats_add`
       * :c:func:`davidson_apply_stats_begin`
       * :c:func:`davidson_apply_stats_bytes`
       * :c:func:`davidson_apply_stats_census`
       * :c:func:`davidson_apply_stats_col_occ`
       * :c:func:`davidson_apply_stats_conn`
       * :c:func:`davidson_apply_stats_end_work`
       * :c:func:`davidson_apply_stats_kcol`
       * :c:func:`get_all_spin_doubles`
       * :c:func:`get_all_spin_singles`
       * :c:func:`get_double_excitation_spin`
       * :c:func:`get_mo_two_e_integrals_ij`
       * :c:func:`get_single_excitation_spin`
       * :c:func:`h_store_add`
       * :c:func:`h_store_deg`
       * :c:func:`h_store_diag`
       * :c:func:`i_h_j_single_spin`
       * :c:func:`wall_time`

 
.. c:function:: void h_s2_u_0_nstates_openmp_work_4(void)


    File : :file:`davidson/u0_hs2_u0.irp.f_template_1732`

    .. code:: fortran

        subroutine H_S2_u_0_nstates_openmp_work_4(v_t,s_t,u_t,N_st,sze,istart,iend,ishift,istep)


    Computes $v_t = H | u_t \rangle$ and $s_t = S^2 | u_t\rangle$
    
    Default should be 1,N_det,0,1

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`do_mo_cholesky`
       * :c:data:`n_det`
       * :c:data:`n_int`
       * :c:data:`nthreads_davidson`
       * :c:data:`psi_bilinear_matrix_columns_loc`
       * :c:data:`psi_bilinear_matrix_order_transp_reverse`
       * :c:data:`psi_bilinear_matrix_transp_rows_loc`
       * :c:data:`psi_bilinear_matrix_transp_values`
       * :c:data:`psi_bilinear_matrix_values`
       * :c:data:`psi_det_alpha_unique`
       * :c:data:`psi_det_beta_unique`
       * :c:data:`singles_alpha_csc`
       * :c:data:`singles_alpha_csc_idx`
       * :c:data:`singles_beta_csc`
       * :c:data:`singles_beta_csc_idx`

    Called by:

    .. hlist::
       :columns: 3

       * :c:func:`h_s2_u_0_nstates_openmp_work`

    Calls:

    .. hlist::
       :columns: 3

       * :c:func:`get_all_spin_singles`
       * :c:func:`get_all_spin_singles_and_doubles`
       * :c:func:`h_s2_u_0_nstates_openmp_work_4_cholesky`
       * :c:func:`h_store_apply_work`
       * :c:func:`i_h_j_double_alpha_beta_s2`
       * :c:func:`i_h_j_double_spin`
       * :c:func:`i_h_j_single_spin`

 
.. c:function:: void h_s2_u_0_nstates_openmp_work_4_cholesky(void)


    File : :file:`davidson/u0_hs2_u0.irp.f_template_1732`

    .. code:: fortran

        subroutine H_S2_u_0_nstates_openmp_work_4_cholesky(v_t,s_t,u_t,N_st,sze,istart,iend,ishift,istep)


    Computes $v_t = H | u_t \rangle$ and $s_t = S^2 | u_t\rangle$
    
    Default should be 1,N_det,0,1

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`cholesky_mo_num`
       * :c:data:`mo_integrals_map`
       * :c:data:`mo_num`
       * :c:data:`n_det`
       * :c:data:`n_int`
       * :c:data:`nthreads_davidson`
       * :c:data:`psi_bilinear_matrix_columns_loc`
       * :c:data:`psi_bilinear_matrix_order_transp_reverse`
       * :c:data:`psi_bilinear_matrix_transp_rows_loc`
       * :c:data:`psi_bilinear_matrix_transp_values`
       * :c:data:`psi_bilinear_matrix_values`
       * :c:data:`psi_det_alpha_unique`
       * :c:data:`psi_det_beta_unique`
       * :c:data:`singles_alpha_csc`
       * :c:data:`singles_alpha_csc_idx`
       * :c:data:`singles_beta_csc`
       * :c:data:`singles_beta_csc_idx`

    Called by:

    .. hlist::
       :columns: 3

       * :c:func:`h_s2_u_0_nstates_openmp_work_4`

    Calls:

    .. hlist::
       :columns: 3

       * :c:func:`bitstring_to_list`
       * :c:func:`davidson_apply_stats_add`
       * :c:func:`davidson_apply_stats_begin`
       * :c:func:`davidson_apply_stats_bytes`
       * :c:func:`davidson_apply_stats_census`
       * :c:func:`davidson_apply_stats_col_occ`
       * :c:func:`davidson_apply_stats_conn`
       * :c:func:`davidson_apply_stats_end_work`
       * :c:func:`davidson_apply_stats_kcol`
       * :c:func:`get_all_spin_doubles`
       * :c:func:`get_all_spin_singles`
       * :c:func:`get_double_excitation_spin`
       * :c:func:`get_mo_two_e_integrals_ij`
       * :c:func:`get_single_excitation_spin`
       * :c:func:`h_store_add`
       * :c:func:`h_store_deg`
       * :c:func:`h_store_diag`
       * :c:func:`i_h_j_single_spin`
       * :c:func:`wall_time`

 
.. c:function:: void h_s2_u_0_nstates_openmp_work_n_int(void)


    File : :file:`davidson/u0_hs2_u0.irp.f_template_1732`

    .. code:: fortran

        subroutine H_S2_u_0_nstates_openmp_work_N_int(v_t,s_t,u_t,N_st,sze,istart,iend,ishift,istep)


    Computes $v_t = H | u_t \rangle$ and $s_t = S^2 | u_t\rangle$
    
    Default should be 1,N_det,0,1

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`do_mo_cholesky`
       * :c:data:`n_det`
       * :c:data:`n_int`
       * :c:data:`nthreads_davidson`
       * :c:data:`psi_bilinear_matrix_columns_loc`
       * :c:data:`psi_bilinear_matrix_order_transp_reverse`
       * :c:data:`psi_bilinear_matrix_transp_rows_loc`
       * :c:data:`psi_bilinear_matrix_transp_values`
       * :c:data:`psi_bilinear_matrix_values`
       * :c:data:`psi_det_alpha_unique`
       * :c:data:`psi_det_beta_unique`
       * :c:data:`singles_alpha_csc`
       * :c:data:`singles_alpha_csc_idx`
       * :c:data:`singles_beta_csc`
       * :c:data:`singles_beta_csc_idx`

    Called by:

    .. hlist::
       :columns: 3

       * :c:func:`h_s2_u_0_nstates_openmp_work`

    Calls:

    .. hlist::
       :columns: 3

       * :c:func:`get_all_spin_singles`
       * :c:func:`get_all_spin_singles_and_doubles`
       * :c:func:`h_s2_u_0_nstates_openmp_work_n_int_cholesky`
       * :c:func:`h_store_apply_work`
       * :c:func:`i_h_j_double_alpha_beta_s2`
       * :c:func:`i_h_j_double_spin`
       * :c:func:`i_h_j_single_spin`

 
.. c:function:: void h_s2_u_0_nstates_openmp_work_n_int_cholesky(void)


    File : :file:`davidson/u0_hs2_u0.irp.f_template_1732`

    .. code:: fortran

        subroutine H_S2_u_0_nstates_openmp_work_N_int_cholesky(v_t,s_t,u_t,N_st,sze,istart,iend,ishift,istep)


    Computes $v_t = H | u_t \rangle$ and $s_t = S^2 | u_t\rangle$
    
    Default should be 1,N_det,0,1

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`cholesky_mo_num`
       * :c:data:`mo_integrals_map`
       * :c:data:`mo_num`
       * :c:data:`n_det`
       * :c:data:`n_int`
       * :c:data:`nthreads_davidson`
       * :c:data:`psi_bilinear_matrix_columns_loc`
       * :c:data:`psi_bilinear_matrix_order_transp_reverse`
       * :c:data:`psi_bilinear_matrix_transp_rows_loc`
       * :c:data:`psi_bilinear_matrix_transp_values`
       * :c:data:`psi_bilinear_matrix_values`
       * :c:data:`psi_det_alpha_unique`
       * :c:data:`psi_det_beta_unique`
       * :c:data:`singles_alpha_csc`
       * :c:data:`singles_alpha_csc_idx`
       * :c:data:`singles_beta_csc`
       * :c:data:`singles_beta_csc_idx`

    Called by:

    .. hlist::
       :columns: 3

       * :c:func:`h_s2_u_0_nstates_openmp_work_n_int`

    Calls:

    .. hlist::
       :columns: 3

       * :c:func:`bitstring_to_list`
       * :c:func:`davidson_apply_stats_add`
       * :c:func:`davidson_apply_stats_begin`
       * :c:func:`davidson_apply_stats_bytes`
       * :c:func:`davidson_apply_stats_census`
       * :c:func:`davidson_apply_stats_col_occ`
       * :c:func:`davidson_apply_stats_conn`
       * :c:func:`davidson_apply_stats_end_work`
       * :c:func:`davidson_apply_stats_kcol`
       * :c:func:`get_all_spin_doubles`
       * :c:func:`get_all_spin_singles`
       * :c:func:`get_double_excitation_spin`
       * :c:func:`get_mo_two_e_integrals_ij`
       * :c:func:`get_single_excitation_spin`
       * :c:func:`h_store_add`
       * :c:func:`h_store_deg`
       * :c:func:`h_store_diag`
       * :c:func:`i_h_j_single_spin`
       * :c:func:`wall_time`

 
.. c:function:: void h_s2_u_0_two_e_nstates_openmp(void)


    File : :file:`davidson/u0_wee_u0.irp.f`

    .. code:: fortran

        subroutine H_S2_u_0_two_e_nstates_openmp(v_0,s_0,u_0,N_st,sze)


    Computes $v_0 = H | u_0\rangle$ and $s_0 = S^2 | u_0\rangle$
    
    Assumes that the determinants are in psi_det
    
    istart, iend, ishift, istep split the work between the OpenMP threads.

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`n_det`
       * :c:data:`psi_bilinear_matrix_order_reverse`
       * :c:data:`psi_bilinear_matrix_values`

    Called by:

    .. hlist::
       :columns: 3

       * :c:func:`u_0_h_u_0_two_e`

    Calls:

    .. hlist::
       :columns: 3

       * :c:func:`dset_order_big`
       * :c:func:`dtranspose`
       * :c:func:`h_s2_u_0_two_e_nstates_openmp_work`

 
.. c:function:: void h_s2_u_0_two_e_nstates_openmp_work(void)


    File : :file:`davidson/u0_wee_u0.irp.f`

    .. code:: fortran

        subroutine H_S2_u_0_two_e_nstates_openmp_work(v_t,s_t,u_t,N_st,sze,istart,iend,ishift,istep)


    Computes $v_t = H | u_t\rangle$ and $s_t = S^2 | u_t\rangle$
    
    Default should be 1,N_det,0,1

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`n_det`
       * :c:data:`n_int`
       * :c:data:`ref_bitmask_energy`

    Called by:

    .. hlist::
       :columns: 3

       * :c:func:`h_s2_u_0_two_e_nstates_openmp`

    Calls:

    .. hlist::
       :columns: 3

       * :c:func:`h_s2_u_0_two_e_nstates_openmp_work_1`
       * :c:func:`h_s2_u_0_two_e_nstates_openmp_work_2`
       * :c:func:`h_s2_u_0_two_e_nstates_openmp_work_3`
       * :c:func:`h_s2_u_0_two_e_nstates_openmp_work_4`
       * :c:func:`h_s2_u_0_two_e_nstates_openmp_work_n_int`

 
.. c:function:: void h_s2_u_0_two_e_nstates_openmp_work_1(void)


    File : :file:`davidson/u0_wee_u0.irp.f_template_471`

    .. code:: fortran

        subroutine H_S2_u_0_two_e_nstates_openmp_work_1(v_t,s_t,u_t,N_st,sze,istart,iend,ishift,istep)


    Computes $v_t = H | u_t \rangle$ and $s_t = S^2  | u_t \rangle$
    
    Default should be 1,N_det,0,1

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`n_det`
       * :c:data:`n_int`
       * :c:data:`nthreads_davidson`
       * :c:data:`psi_bilinear_matrix_columns_loc`
       * :c:data:`psi_bilinear_matrix_order_transp_reverse`
       * :c:data:`psi_bilinear_matrix_transp_rows_loc`
       * :c:data:`psi_bilinear_matrix_transp_values`
       * :c:data:`psi_bilinear_matrix_values`
       * :c:data:`psi_det_alpha_unique`
       * :c:data:`psi_det_beta_unique`

    Called by:

    .. hlist::
       :columns: 3

       * :c:func:`h_s2_u_0_two_e_nstates_openmp_work`

    Calls:

    .. hlist::
       :columns: 3

       * :c:func:`get_all_spin_singles`
       * :c:func:`get_all_spin_singles_and_doubles`
       * :c:func:`get_s2`
       * :c:func:`i_h_j_double_alpha_beta`
       * :c:func:`i_h_j_double_spin`
       * :c:func:`i_wee_j_single`

 
.. c:function:: void h_s2_u_0_two_e_nstates_openmp_work_2(void)


    File : :file:`davidson/u0_wee_u0.irp.f_template_471`

    .. code:: fortran

        subroutine H_S2_u_0_two_e_nstates_openmp_work_2(v_t,s_t,u_t,N_st,sze,istart,iend,ishift,istep)


    Computes $v_t = H | u_t \rangle$ and $s_t = S^2  | u_t \rangle$
    
    Default should be 1,N_det,0,1

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`n_det`
       * :c:data:`n_int`
       * :c:data:`nthreads_davidson`
       * :c:data:`psi_bilinear_matrix_columns_loc`
       * :c:data:`psi_bilinear_matrix_order_transp_reverse`
       * :c:data:`psi_bilinear_matrix_transp_rows_loc`
       * :c:data:`psi_bilinear_matrix_transp_values`
       * :c:data:`psi_bilinear_matrix_values`
       * :c:data:`psi_det_alpha_unique`
       * :c:data:`psi_det_beta_unique`

    Called by:

    .. hlist::
       :columns: 3

       * :c:func:`h_s2_u_0_two_e_nstates_openmp_work`

    Calls:

    .. hlist::
       :columns: 3

       * :c:func:`get_all_spin_singles`
       * :c:func:`get_all_spin_singles_and_doubles`
       * :c:func:`get_s2`
       * :c:func:`i_h_j_double_alpha_beta`
       * :c:func:`i_h_j_double_spin`
       * :c:func:`i_wee_j_single`

 
.. c:function:: void h_s2_u_0_two_e_nstates_openmp_work_3(void)


    File : :file:`davidson/u0_wee_u0.irp.f_template_471`

    .. code:: fortran

        subroutine H_S2_u_0_two_e_nstates_openmp_work_3(v_t,s_t,u_t,N_st,sze,istart,iend,ishift,istep)


    Computes $v_t = H | u_t \rangle$ and $s_t = S^2  | u_t \rangle$
    
    Default should be 1,N_det,0,1

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`n_det`
       * :c:data:`n_int`
       * :c:data:`nthreads_davidson`
       * :c:data:`psi_bilinear_matrix_columns_loc`
       * :c:data:`psi_bilinear_matrix_order_transp_reverse`
       * :c:data:`psi_bilinear_matrix_transp_rows_loc`
       * :c:data:`psi_bilinear_matrix_transp_values`
       * :c:data:`psi_bilinear_matrix_values`
       * :c:data:`psi_det_alpha_unique`
       * :c:data:`psi_det_beta_unique`

    Called by:

    .. hlist::
       :columns: 3

       * :c:func:`h_s2_u_0_two_e_nstates_openmp_work`

    Calls:

    .. hlist::
       :columns: 3

       * :c:func:`get_all_spin_singles`
       * :c:func:`get_all_spin_singles_and_doubles`
       * :c:func:`get_s2`
       * :c:func:`i_h_j_double_alpha_beta`
       * :c:func:`i_h_j_double_spin`
       * :c:func:`i_wee_j_single`

 
.. c:function:: void h_s2_u_0_two_e_nstates_openmp_work_4(void)


    File : :file:`davidson/u0_wee_u0.irp.f_template_471`

    .. code:: fortran

        subroutine H_S2_u_0_two_e_nstates_openmp_work_4(v_t,s_t,u_t,N_st,sze,istart,iend,ishift,istep)


    Computes $v_t = H | u_t \rangle$ and $s_t = S^2  | u_t \rangle$
    
    Default should be 1,N_det,0,1

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`n_det`
       * :c:data:`n_int`
       * :c:data:`nthreads_davidson`
       * :c:data:`psi_bilinear_matrix_columns_loc`
       * :c:data:`psi_bilinear_matrix_order_transp_reverse`
       * :c:data:`psi_bilinear_matrix_transp_rows_loc`
       * :c:data:`psi_bilinear_matrix_transp_values`
       * :c:data:`psi_bilinear_matrix_values`
       * :c:data:`psi_det_alpha_unique`
       * :c:data:`psi_det_beta_unique`

    Called by:

    .. hlist::
       :columns: 3

       * :c:func:`h_s2_u_0_two_e_nstates_openmp_work`

    Calls:

    .. hlist::
       :columns: 3

       * :c:func:`get_all_spin_singles`
       * :c:func:`get_all_spin_singles_and_doubles`
       * :c:func:`get_s2`
       * :c:func:`i_h_j_double_alpha_beta`
       * :c:func:`i_h_j_double_spin`
       * :c:func:`i_wee_j_single`

 
.. c:function:: void h_s2_u_0_two_e_nstates_openmp_work_n_int(void)


    File : :file:`davidson/u0_wee_u0.irp.f_template_471`

    .. code:: fortran

        subroutine H_S2_u_0_two_e_nstates_openmp_work_N_int(v_t,s_t,u_t,N_st,sze,istart,iend,ishift,istep)


    Computes $v_t = H | u_t \rangle$ and $s_t = S^2  | u_t \rangle$
    
    Default should be 1,N_det,0,1

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`n_det`
       * :c:data:`n_int`
       * :c:data:`nthreads_davidson`
       * :c:data:`psi_bilinear_matrix_columns_loc`
       * :c:data:`psi_bilinear_matrix_order_transp_reverse`
       * :c:data:`psi_bilinear_matrix_transp_rows_loc`
       * :c:data:`psi_bilinear_matrix_transp_values`
       * :c:data:`psi_bilinear_matrix_values`
       * :c:data:`psi_det_alpha_unique`
       * :c:data:`psi_det_beta_unique`

    Called by:

    .. hlist::
       :columns: 3

       * :c:func:`h_s2_u_0_two_e_nstates_openmp_work`

    Calls:

    .. hlist::
       :columns: 3

       * :c:func:`get_all_spin_singles`
       * :c:func:`get_all_spin_singles_and_doubles`
       * :c:func:`get_s2`
       * :c:func:`i_h_j_double_alpha_beta`
       * :c:func:`i_h_j_double_spin`
       * :c:func:`i_wee_j_single`

 
.. c:function:: void h_u_0_nstates(void)


    File : :file:`davidson/davidson_parallel_nos2.irp.f`

    .. code:: fortran

        subroutine H_u_0_nstates(v_0,u_0,N_st,sze)


    Computes $v_0 = H | u_0\rangle$
    
    n : number of determinants
    
    H_jj : array of $\langle j | H | j \rangle$
    
    In-process port of the former distributed variant of
    `H_u_0_nstates' (the task server was removed, 2026-11-12): the
    work is the
    same stream of (imin, imax, ishift, istep) column chunks (tasksize
    20000, istep = 2 only on the first chunk) that the single in-process
    worker consumed from the task server; each chunk is computed by
    `H_u_0_nstates_openmp_work', which carries its own
    `NUM_THREADS(nthreads_davidson)' OpenMP team - the parallelism the
    former layer only mediated. The chunks touch disjoint columns, so
    the accumulation is order-independent: the result is bit-identical
    for any thread count. The output is zeroed over the full (sze,
    N_st) block first, exactly as the former collector did before
    accumulating the worker results.

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`mpi_initialized`
       * :c:data:`n_det`
       * :c:data:`nproc`
       * :c:data:`psi_bilinear_matrix_columns_loc`
       * :c:data:`psi_bilinear_matrix_order_reverse`
       * :c:data:`psi_bilinear_matrix_order_transp_reverse`
       * :c:data:`psi_bilinear_matrix_transp_values`
       * :c:data:`psi_bilinear_matrix_values`
       * :c:data:`psi_det_alpha_unique`
       * :c:data:`psi_det_beta_unique`
       * :c:data:`ref_bitmask_energy`

    Called by:

    .. hlist::
       :columns: 3

       * :c:func:`davidson_diag_csf_hjj`
       * :c:func:`davidson_diag_nonsym_hjj`
       * :c:func:`u_0_h_u_0`

    Calls:

    .. hlist::
       :columns: 3

       * :c:func:`dset_order_big`
       * :c:func:`dtranspose`
       * :c:func:`h_u_0_nstates_openmp_work`

 
.. c:function:: void h_u_0_nstates_openmp(void)


    File : :file:`davidson/u0_h_u0.irp.f`

    .. code:: fortran

        subroutine H_u_0_nstates_openmp(v_0,u_0,N_st,sze)


    Computes $v_0 = H | u_0\rangle$.
    
    Assumes that the determinants are in psi_det
    
    istart, iend, ishift, istep split the work between the OpenMP threads.

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`n_det`
       * :c:data:`psi_bilinear_matrix_order_reverse`
       * :c:data:`psi_bilinear_matrix_values`

    Called by:

    .. hlist::
       :columns: 3

       * :c:func:`davidson_diag_csf_hjj`
       * :c:func:`davidson_diag_nonsym_hjj`
       * :c:func:`u_0_h_u_0`

    Calls:

    .. hlist::
       :columns: 3

       * :c:func:`dset_order_big`
       * :c:func:`dtranspose`
       * :c:func:`h_u_0_nstates_openmp_work`

 
.. c:function:: void h_u_0_nstates_openmp_work(void)


    File : :file:`davidson/u0_h_u0.irp.f`

    .. code:: fortran

        subroutine H_u_0_nstates_openmp_work(v_t,u_t,N_st,sze,istart,iend,ishift,istep)


    Computes $v_t = H | u_t\rangle$
    
    Default should be 1,N_det,0,1

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`n_det`
       * :c:data:`n_int`
       * :c:data:`ref_bitmask_energy`

    Called by:

    .. hlist::
       :columns: 3

       * :c:func:`h_u_0_nstates`
       * :c:func:`h_u_0_nstates_openmp`

    Calls:

    .. hlist::
       :columns: 3

       * :c:func:`h_u_0_nstates_openmp_work_1`
       * :c:func:`h_u_0_nstates_openmp_work_2`
       * :c:func:`h_u_0_nstates_openmp_work_3`
       * :c:func:`h_u_0_nstates_openmp_work_4`
       * :c:func:`h_u_0_nstates_openmp_work_n_int`

 
.. c:function:: void h_u_0_nstates_openmp_work_1(void)


    File : :file:`davidson/u0_h_u0.irp.f_template_779`

    .. code:: fortran

        subroutine H_u_0_nstates_openmp_work_1(v_t,u_t,N_st,sze,istart,iend,ishift,istep)


    Computes $v_t = H | u_t \rangle$
    
    Default should be 1,N_det,0,1

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`n_det`
       * :c:data:`n_int`
       * :c:data:`nthreads_davidson`
       * :c:data:`psi_bilinear_matrix_columns_loc`
       * :c:data:`psi_bilinear_matrix_order_transp_reverse`
       * :c:data:`psi_bilinear_matrix_transp_rows_loc`
       * :c:data:`psi_bilinear_matrix_transp_values`
       * :c:data:`psi_bilinear_matrix_values`
       * :c:data:`psi_det_alpha_unique`
       * :c:data:`psi_det_beta_unique`
       * :c:data:`singles_alpha_csc`
       * :c:data:`singles_alpha_csc_idx`
       * :c:data:`singles_beta_csc`
       * :c:data:`singles_beta_csc_idx`

    Called by:

    .. hlist::
       :columns: 3

       * :c:func:`h_u_0_nstates_openmp_work`

    Calls:

    .. hlist::
       :columns: 3

       * :c:func:`get_all_spin_singles`
       * :c:func:`get_all_spin_singles_and_doubles`
       * :c:func:`i_h_j_double_alpha_beta`
       * :c:func:`i_h_j_double_spin`
       * :c:func:`i_h_j_single_spin`

 
.. c:function:: void h_u_0_nstates_openmp_work_2(void)


    File : :file:`davidson/u0_h_u0.irp.f_template_779`

    .. code:: fortran

        subroutine H_u_0_nstates_openmp_work_2(v_t,u_t,N_st,sze,istart,iend,ishift,istep)


    Computes $v_t = H | u_t \rangle$
    
    Default should be 1,N_det,0,1

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`n_det`
       * :c:data:`n_int`
       * :c:data:`nthreads_davidson`
       * :c:data:`psi_bilinear_matrix_columns_loc`
       * :c:data:`psi_bilinear_matrix_order_transp_reverse`
       * :c:data:`psi_bilinear_matrix_transp_rows_loc`
       * :c:data:`psi_bilinear_matrix_transp_values`
       * :c:data:`psi_bilinear_matrix_values`
       * :c:data:`psi_det_alpha_unique`
       * :c:data:`psi_det_beta_unique`
       * :c:data:`singles_alpha_csc`
       * :c:data:`singles_alpha_csc_idx`
       * :c:data:`singles_beta_csc`
       * :c:data:`singles_beta_csc_idx`

    Called by:

    .. hlist::
       :columns: 3

       * :c:func:`h_u_0_nstates_openmp_work`

    Calls:

    .. hlist::
       :columns: 3

       * :c:func:`get_all_spin_singles`
       * :c:func:`get_all_spin_singles_and_doubles`
       * :c:func:`i_h_j_double_alpha_beta`
       * :c:func:`i_h_j_double_spin`
       * :c:func:`i_h_j_single_spin`

 
.. c:function:: void h_u_0_nstates_openmp_work_3(void)


    File : :file:`davidson/u0_h_u0.irp.f_template_779`

    .. code:: fortran

        subroutine H_u_0_nstates_openmp_work_3(v_t,u_t,N_st,sze,istart,iend,ishift,istep)


    Computes $v_t = H | u_t \rangle$
    
    Default should be 1,N_det,0,1

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`n_det`
       * :c:data:`n_int`
       * :c:data:`nthreads_davidson`
       * :c:data:`psi_bilinear_matrix_columns_loc`
       * :c:data:`psi_bilinear_matrix_order_transp_reverse`
       * :c:data:`psi_bilinear_matrix_transp_rows_loc`
       * :c:data:`psi_bilinear_matrix_transp_values`
       * :c:data:`psi_bilinear_matrix_values`
       * :c:data:`psi_det_alpha_unique`
       * :c:data:`psi_det_beta_unique`
       * :c:data:`singles_alpha_csc`
       * :c:data:`singles_alpha_csc_idx`
       * :c:data:`singles_beta_csc`
       * :c:data:`singles_beta_csc_idx`

    Called by:

    .. hlist::
       :columns: 3

       * :c:func:`h_u_0_nstates_openmp_work`

    Calls:

    .. hlist::
       :columns: 3

       * :c:func:`get_all_spin_singles`
       * :c:func:`get_all_spin_singles_and_doubles`
       * :c:func:`i_h_j_double_alpha_beta`
       * :c:func:`i_h_j_double_spin`
       * :c:func:`i_h_j_single_spin`

 
.. c:function:: void h_u_0_nstates_openmp_work_4(void)


    File : :file:`davidson/u0_h_u0.irp.f_template_779`

    .. code:: fortran

        subroutine H_u_0_nstates_openmp_work_4(v_t,u_t,N_st,sze,istart,iend,ishift,istep)


    Computes $v_t = H | u_t \rangle$
    
    Default should be 1,N_det,0,1

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`n_det`
       * :c:data:`n_int`
       * :c:data:`nthreads_davidson`
       * :c:data:`psi_bilinear_matrix_columns_loc`
       * :c:data:`psi_bilinear_matrix_order_transp_reverse`
       * :c:data:`psi_bilinear_matrix_transp_rows_loc`
       * :c:data:`psi_bilinear_matrix_transp_values`
       * :c:data:`psi_bilinear_matrix_values`
       * :c:data:`psi_det_alpha_unique`
       * :c:data:`psi_det_beta_unique`
       * :c:data:`singles_alpha_csc`
       * :c:data:`singles_alpha_csc_idx`
       * :c:data:`singles_beta_csc`
       * :c:data:`singles_beta_csc_idx`

    Called by:

    .. hlist::
       :columns: 3

       * :c:func:`h_u_0_nstates_openmp_work`

    Calls:

    .. hlist::
       :columns: 3

       * :c:func:`get_all_spin_singles`
       * :c:func:`get_all_spin_singles_and_doubles`
       * :c:func:`i_h_j_double_alpha_beta`
       * :c:func:`i_h_j_double_spin`
       * :c:func:`i_h_j_single_spin`

 
.. c:function:: void h_u_0_nstates_openmp_work_n_int(void)


    File : :file:`davidson/u0_h_u0.irp.f_template_779`

    .. code:: fortran

        subroutine H_u_0_nstates_openmp_work_N_int(v_t,u_t,N_st,sze,istart,iend,ishift,istep)


    Computes $v_t = H | u_t \rangle$
    
    Default should be 1,N_det,0,1

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`n_det`
       * :c:data:`n_int`
       * :c:data:`nthreads_davidson`
       * :c:data:`psi_bilinear_matrix_columns_loc`
       * :c:data:`psi_bilinear_matrix_order_transp_reverse`
       * :c:data:`psi_bilinear_matrix_transp_rows_loc`
       * :c:data:`psi_bilinear_matrix_transp_values`
       * :c:data:`psi_bilinear_matrix_values`
       * :c:data:`psi_det_alpha_unique`
       * :c:data:`psi_det_beta_unique`
       * :c:data:`singles_alpha_csc`
       * :c:data:`singles_alpha_csc_idx`
       * :c:data:`singles_beta_csc`
       * :c:data:`singles_beta_csc_idx`

    Called by:

    .. hlist::
       :columns: 3

       * :c:func:`h_u_0_nstates_openmp_work`

    Calls:

    .. hlist::
       :columns: 3

       * :c:func:`get_all_spin_singles`
       * :c:func:`get_all_spin_singles_and_doubles`
       * :c:func:`i_h_j_double_alpha_beta`
       * :c:func:`i_h_j_double_spin`
       * :c:func:`i_h_j_single_spin`

 
.. c:function:: void u_0_h_u_0(void)


    File : :file:`davidson/u0_h_u0.irp.f`

    .. code:: fortran

        subroutine u_0_H_u_0(e_0,u_0,n,keys_tmp,Nint,N_st,sze)


    Computes $E_0 = \frac{\langle u_0 | H | u_0 \rangle}{\langle u_0 | u_0 \rangle}$
    
    n : number of determinants
    

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`distributed_davidson`
       * :c:data:`h_matrix_all_dets`
       * :c:data:`n_det_max_full`
       * :c:data:`n_states_diag`

    Calls:

    .. hlist::
       :columns: 3

       * :c:func:`h_u_0_nstates`
       * :c:func:`h_u_0_nstates_openmp`

 
.. c:function:: void u_0_h_u_0_two_e(void)


    File : :file:`davidson/u0_wee_u0.irp.f`

    .. code:: fortran

        subroutine u_0_H_u_0_two_e(e_0,u_0,n,keys_tmp,Nint,N_st,sze)


    Computes $E_0 = \frac{ \langle u_0 | H | u_0\rangle}{\langle u_0 | u_0 \rangle}$.
    
    n : number of determinants
    

    Called by:

    .. hlist::
       :columns: 3

       * :c:data:`psi_energy_two_e`

    Calls:

    .. hlist::
       :columns: 3

       * :c:func:`h_s2_u_0_two_e_nstates_openmp`

 
.. c:function:: void u_0_hs2_u_0(void)


    File : :file:`davidson/u0_hs2_u0.irp.f`

    .. code:: fortran

        subroutine u_0_HS2_u_0(e_0,s_0,u_0,n,keys_tmp,Nint,N_st,sze)


    Computes $E_0 = \frac{\langle u_0 | H | u_0 \rangle}{\langle u_0 | u_0 \rangle}$
    
    and      $S_0 = \frac{\langle u_0 | S^2 | u_0 \rangle}{\langle u_0 | u_0 \rangle}$
    
    n : number of determinants
    

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`distributed_davidson`
       * :c:data:`h_matrix_all_dets`
       * :c:data:`n_det_max_full`
       * :c:data:`n_states_diag`
       * :c:data:`s2_matrix_all_dets`

    Called by:

    .. hlist::
       :columns: 3

       * :c:data:`psi_energy`

    Calls:

    .. hlist::
       :columns: 3

       * :c:func:`h_s2_u_0_nstates`
       * :c:func:`h_s2_u_0_nstates_openmp`

