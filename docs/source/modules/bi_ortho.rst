.. _module_bi_ortho:

.. program:: bi_ortho

.. default-role:: option

==========
bi_ortho
==========

Library module (T6b, D4): bi-orthogonal left/right MOs and CI vectors and
biorthogonalisation utilities. The thin D4 eigensolver wrapper is deferred to
T6d; it is not implemented here.

Scope (per docs/specs/t6b-movement-manifest.md section 1a):

- bi-orthogonal left/right MO coefficients (``mo_l_coef``, ``mo_r_coef``)
  and the bi-orthogonal overlap;
- the TC wavefunction's left/right CI vector view (``psi_coef = |l·r|`` in
  memory, right vector on disk — T6d consumer audit pending);
- the sorted TC determinant list (``psi_det_sorted_tc`` family);
- biorthogonalisation utilities (``bi_ortho_check/normalize/qr/get_degen``),
  moved from ``src/utils/biortho.irp.f``;
- the old MO grid providers in ``bi_ort_mos_in_r_old.irp.f``, whose only
  reader is the ``bi_ort_ints`` driver in ``src/transcorrelated``.

``diag_nonsym_bi`` and the general linear-algebra routines stay in
``src/utils/linear_algebra.irp.f``; they were not moved by step 7.
``tc_h_eigvectors.irp.f`` remains in the ``cipsi_tc_bi_ortho`` plugin module
until T7 under the provider placement rule (see manifest §3a1).

EZFIO groups owned (after the step-6 key distribution): ``mo_r_coef``,
``mo_l_coef``, ``mo_r_coef_read``, ``mo_l_coef_read`` (group rename
``bi_ortho_mos`` → ``bi_ortho``) and ``psi_l_coef_bi_ortho``,
``psi_r_coef_bi_ortho`` (rename ``tc_bi_ortho`` → ``bi_ortho``).

Kept separate from ``src/biortho`` (the T3a *test* module, program
``test_biortho``, gate ``05.biortho.bats``): the test module's separation
from ``src/utils`` was deliberate (utils↔ezfio_files NEED cycle), and the
gate path must not move.

NEED is finalized at each move step (manifest "finalize at move time").



EZFIO parameters
----------------

.. option:: mo_r_coef

    right-coefficient of the i-th |AO| on the j-th |MO|


.. option:: mo_l_coef

    right-coefficient of the i-th |AO| on the j-th |MO|


.. option:: mo_r_coef_read

    right-coefficient of the i-th |AO| on the j-th |MO|


.. option:: mo_l_coef_read

    right-coefficient of the i-th |AO| on the j-th |MO|


.. option:: psi_l_coef_bi_ortho

    Coefficients for the left wave function


.. option:: psi_r_coef_bi_ortho

    Coefficients for the right wave function



Providers
---------

.. c:var:: double angle_left_right


    File : :file:`bi_ortho/overlap.irp.f`

    .. code:: fortran

        double precision, allocatable	:: angle_left_right	(mo_num)
        double precision	:: max_angle_left_right


    angle_left_right(i) = angle between the left-eigenvector chi_i and the right-eigenvector phi_i

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`mo_num`
       * :c:data:`overlap_bi_ortho`
       * :c:data:`overlap_mo_r`



.. c:var:: double max_angle_left_right


    File : :file:`bi_ortho/overlap.irp.f`

    .. code:: fortran

        double precision, allocatable	:: angle_left_right	(mo_num)
        double precision	:: max_angle_left_right


    angle_left_right(i) = angle between the left-eigenvector chi_i and the right-eigenvector phi_i

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`mo_num`
       * :c:data:`overlap_bi_ortho`
       * :c:data:`overlap_mo_r`



.. c:var:: double mo_l_coef


    File : :file:`bi_ortho/mos_rl.irp.f`

    .. code:: fortran

        double precision, allocatable	:: mo_l_coef	(ao_num,mo_num)



    Molecular left-orbital coefficients on |AO| basis set


    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`ao_num`
       * :c:data:`ezfio_filename`
       * :c:data:`mo_coef`
       * :c:data:`mo_num`
       * :c:data:`mpi_master`

    Needed by:

    .. hlist::
       :columns: 3

       * :c:data:`fock_3e_mo_a`
       * :c:data:`fock_3e_mo_a_os`
       * :c:data:`fock_3e_mo_b`
       * :c:data:`fock_3e_mo_cs`
       * :c:data:`fock_a_tmp1_bi_ortho`
       * :c:data:`fock_a_tmp2_bi_ortho`
       * :c:data:`fock_a_tot_3e_bi_orth`
       * :c:data:`fock_b_tmp1_bi_ortho`
       * :c:data:`fock_b_tmp2_bi_ortho`
       * :c:data:`fock_b_tot_3e_bi_orth`
       * :c:data:`fock_cs_3e_bi_orth`
       * :c:data:`fock_matrix_alpha_tc_mo_valence_eri`
       * :c:data:`fock_matrix_beta_tc_mo_valence_eri`
       * :c:data:`fock_matrix_tc_ao_tot`
       * :c:data:`fock_matrix_tc_mo_alpha`
       * :c:data:`fock_matrix_tc_mo_beta`
       * :c:data:`fock_matrix_tc_mo_core_eri`
       * :c:data:`fock_tc_reigvec_ao`
       * :c:data:`fqs_sqf_mo`
       * :c:data:`int2_grad1_u12_bimo_t`
       * :c:data:`int2_grad1_u12_bimo_t_old`
       * :c:data:`int2_grad1_u12_bimo_transp`
       * :c:data:`mo_bi_orth_bipole_x`
       * :c:data:`mo_bi_ortho_eri_two_e_chemist`
       * :c:data:`mo_bi_ortho_one_e`
       * :c:data:`mo_bi_ortho_tc_one_e`
       * :c:data:`mo_bi_ortho_tc_two_e_chemist`
       * :c:data:`mo_l_coef_transp`
       * :c:data:`mo_l_core_coef`
       * :c:data:`mo_l_valence_coef`
       * :c:data:`mo_v_ki_bi_ortho_erf_rk_cst_mu`
       * :c:data:`mo_x_v_ki_bi_ortho_erf_rk_cst_mu`
       * :c:data:`mos_l_in_r_array_transp`
       * :c:data:`natorb_tc_reigvec_ao`
       * :c:data:`nol_0e_naive`
       * :c:data:`nol_0e_v0`
       * :c:data:`nol_1e_naive`
       * :c:data:`nol_1e_v0`
       * :c:data:`nol_2e_naive`
       * :c:data:`nol_2e_v0`
       * :c:data:`overlap_bi_ortho`
       * :c:data:`overlap_mo_r`
       * :c:data:`overlap_mo_r_mo`
       * :c:data:`overlap_mo_read_r`
       * :c:data:`q_alpha`
       * :c:data:`q_beta`
       * :c:data:`ref_tc_energy_tot`
       * :c:data:`tc_hf_energy`
       * :c:data:`tc_spin_transition_matrix_ao`
       * :c:data:`tc_transition_matrix_ao`
       * :c:data:`tcscf_bi_ort_dm_ao`
       * :c:data:`tcscf_bi_ort_dm_ao_alpha`
       * :c:data:`tcscf_bi_ort_dm_ao_beta`
       * :c:data:`tcscf_density_matrix_ao_alpha`
       * :c:data:`tcscf_density_matrix_ao_beta`
       * :c:data:`three_body_ints_bi_ort`
       * :c:data:`three_e_3_idx_cycle_1_bi_ort`
       * :c:data:`three_e_3_idx_cycle_2_bi_ort`
       * :c:data:`three_e_3_idx_direct_bi_ort`
       * :c:data:`three_e_3_idx_exch12_bi_ort`
       * :c:data:`three_e_3_idx_exch12_bi_ort_new`
       * :c:data:`three_e_3_idx_exch13_bi_ort`
       * :c:data:`three_e_3_idx_exch23_bi_ort`
       * :c:data:`three_e_4_idx_cycle_1_bi_ort_old`
       * :c:data:`three_e_4_idx_cycle_2_bi_ort_old`
       * :c:data:`three_e_4_idx_direct_bi_ort_old`
       * :c:data:`three_e_4_idx_exch12_bi_ort_old`
       * :c:data:`three_e_4_idx_exch13_bi_ort_old`
       * :c:data:`three_e_4_idx_exch23_bi_ort_old`
       * :c:data:`three_e_5_idx_cycle_1_bi_ort_old`
       * :c:data:`three_e_5_idx_cycle_2_bi_ort_old`
       * :c:data:`three_e_5_idx_direct_bi_ort`
       * :c:data:`three_e_5_idx_direct_bi_ort_old`
       * :c:data:`three_e_5_idx_exch12_bi_ort_old`
       * :c:data:`three_e_5_idx_exch13_bi_ort_old`
       * :c:data:`three_e_5_idx_exch23_bi_ort_old`
       * :c:data:`three_e_diag_parrallel_spin_prov`
       * :c:data:`two_e_tc_integral_alpha`


.. c:var:: double mo_l_coef_transp


    File : :file:`bi_ortho/mos_rl.irp.f`

    .. code:: fortran

        double precision, allocatable	:: mo_l_coef_transp	(mo_num,ao_num)



    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`ao_num`
       * :c:data:`mo_l_coef`
       * :c:data:`mo_num`

    Needed by:

    .. hlist::
       :columns: 3

       * :c:data:`mo_bi_ortho_coul_e_chemist`
       * :c:data:`mos_l_in_r_array`


.. c:var:: double mo_l_core_coef


    File : :file:`bi_ortho/mos_rl.irp.f`

    .. code:: fortran

        double precision, allocatable	:: mo_l_core_coef	(ao_num,mo_num)


    mo_l_core_coef(i,j) = coefficient of the jth right MO on the ith AO

    BUT ONLY FOR THE n_core_orb FIRST ORBITALS

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`ao_num`
       * :c:data:`mo_l_coef`
       * :c:data:`mo_num`
       * :c:data:`n_core_orb`

    Needed by:

    .. hlist::
       :columns: 3

       * :c:data:`tcscf_bi_ort_core_dm_ao`


.. c:var:: double mo_l_valence_coef


    File : :file:`bi_ortho/mos_rl.irp.f`

    .. code:: fortran

        double precision, allocatable	:: mo_l_valence_coef	(ao_num,mo_num)


    mo_l_valence_coef(i,j) = coefficient of the jth right MO on the ith AO

    BUT WHERE THE FIRST n_core_orb COLUMNS ARE ZERO

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`ao_num`
       * :c:data:`mo_l_coef`
       * :c:data:`mo_num`
       * :c:data:`n_core_orb`

    Needed by:

    .. hlist::
       :columns: 3

       * :c:data:`tcscf_bi_ort_valence_dm_ao_alpha`
       * :c:data:`tcscf_bi_ort_valence_dm_ao_beta`


.. c:var:: double mo_r_coef


    File : :file:`bi_ortho/mos_rl.irp.f`

    .. code:: fortran

        double precision, allocatable	:: mo_r_coef	(ao_num,mo_num)



    Molecular right-orbital coefficients on |AO| basis set


    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`ao_num`
       * :c:data:`ezfio_filename`
       * :c:data:`mo_coef`
       * :c:data:`mo_num`
       * :c:data:`mpi_master`

    Needed by:

    .. hlist::
       :columns: 3

       * :c:data:`fock_3e_mo_a`
       * :c:data:`fock_3e_mo_a_os`
       * :c:data:`fock_3e_mo_b`
       * :c:data:`fock_3e_mo_cs`
       * :c:data:`fock_a_tmp1_bi_ortho`
       * :c:data:`fock_a_tmp2_bi_ortho`
       * :c:data:`fock_a_tot_3e_bi_orth`
       * :c:data:`fock_b_tmp1_bi_ortho`
       * :c:data:`fock_b_tmp2_bi_ortho`
       * :c:data:`fock_b_tot_3e_bi_orth`
       * :c:data:`fock_cs_3e_bi_orth`
       * :c:data:`fock_matrix_alpha_tc_mo_valence_eri`
       * :c:data:`fock_matrix_beta_tc_mo_valence_eri`
       * :c:data:`fock_matrix_tc_ao_tot`
       * :c:data:`fock_matrix_tc_mo_alpha`
       * :c:data:`fock_matrix_tc_mo_beta`
       * :c:data:`fock_matrix_tc_mo_core_eri`
       * :c:data:`fock_tc_reigvec_ao`
       * :c:data:`fqs_sqf_mo`
       * :c:data:`int2_grad1_u12_bimo_t`
       * :c:data:`int2_grad1_u12_bimo_t_old`
       * :c:data:`int2_grad1_u12_bimo_transp`
       * :c:data:`mo_bi_orth_bipole_x`
       * :c:data:`mo_bi_ortho_eri_two_e_chemist`
       * :c:data:`mo_bi_ortho_one_e`
       * :c:data:`mo_bi_ortho_tc_one_e`
       * :c:data:`mo_bi_ortho_tc_two_e_chemist`
       * :c:data:`mo_r_coef_normalized`
       * :c:data:`mo_r_coef_transp`
       * :c:data:`mo_r_core_coef`
       * :c:data:`mo_r_valence_coef`
       * :c:data:`mo_v_ki_bi_ortho_erf_rk_cst_mu`
       * :c:data:`mo_x_v_ki_bi_ortho_erf_rk_cst_mu`
       * :c:data:`mos_l_in_r_array_transp`
       * :c:data:`natorb_tc_reigvec_ao`
       * :c:data:`nol_0e_naive`
       * :c:data:`nol_0e_v0`
       * :c:data:`nol_1e_naive`
       * :c:data:`nol_1e_v0`
       * :c:data:`nol_2e_naive`
       * :c:data:`nol_2e_v0`
       * :c:data:`overlap_bi_ortho`
       * :c:data:`overlap_mo_r`
       * :c:data:`overlap_mo_r_mo`
       * :c:data:`overlap_mo_read_r`
       * :c:data:`q_alpha`
       * :c:data:`q_beta`
       * :c:data:`ref_tc_energy_tot`
       * :c:data:`tc_hf_energy`
       * :c:data:`tc_spin_transition_matrix_ao`
       * :c:data:`tc_transition_matrix_ao`
       * :c:data:`tcscf_bi_ort_dm_ao`
       * :c:data:`tcscf_bi_ort_dm_ao_alpha`
       * :c:data:`tcscf_bi_ort_dm_ao_beta`
       * :c:data:`tcscf_density_matrix_ao_alpha`
       * :c:data:`tcscf_density_matrix_ao_beta`
       * :c:data:`three_body_ints_bi_ort`
       * :c:data:`three_e_3_idx_cycle_1_bi_ort`
       * :c:data:`three_e_3_idx_cycle_2_bi_ort`
       * :c:data:`three_e_3_idx_direct_bi_ort`
       * :c:data:`three_e_3_idx_exch12_bi_ort`
       * :c:data:`three_e_3_idx_exch12_bi_ort_new`
       * :c:data:`three_e_3_idx_exch13_bi_ort`
       * :c:data:`three_e_3_idx_exch23_bi_ort`
       * :c:data:`three_e_4_idx_cycle_1_bi_ort_old`
       * :c:data:`three_e_4_idx_cycle_2_bi_ort_old`
       * :c:data:`three_e_4_idx_direct_bi_ort_old`
       * :c:data:`three_e_4_idx_exch12_bi_ort_old`
       * :c:data:`three_e_4_idx_exch13_bi_ort_old`
       * :c:data:`three_e_4_idx_exch23_bi_ort_old`
       * :c:data:`three_e_5_idx_cycle_1_bi_ort_old`
       * :c:data:`three_e_5_idx_cycle_2_bi_ort_old`
       * :c:data:`three_e_5_idx_direct_bi_ort`
       * :c:data:`three_e_5_idx_direct_bi_ort_old`
       * :c:data:`three_e_5_idx_exch12_bi_ort_old`
       * :c:data:`three_e_5_idx_exch13_bi_ort_old`
       * :c:data:`three_e_5_idx_exch23_bi_ort_old`
       * :c:data:`three_e_diag_parrallel_spin_prov`
       * :c:data:`two_e_tc_integral_alpha`


.. c:var:: double mo_r_coef_transp


    File : :file:`bi_ortho/mos_rl.irp.f`

    .. code:: fortran

        double precision, allocatable	:: mo_r_coef_transp	(mo_num,ao_num)



    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`ao_num`
       * :c:data:`mo_num`
       * :c:data:`mo_r_coef`

    Needed by:

    .. hlist::
       :columns: 3

       * :c:data:`mo_bi_ortho_coul_e_chemist`
       * :c:data:`mos_l_grad_in_r_array`
       * :c:data:`mos_r_grad_in_r_array`
       * :c:data:`mos_r_in_r_array`


.. c:var:: double mo_r_core_coef


    File : :file:`bi_ortho/mos_rl.irp.f`

    .. code:: fortran

        double precision, allocatable	:: mo_r_core_coef	(ao_num,mo_num)


    mo_r_core_coef(i,j) = coefficient of the jth right MO on the ith AO

    BUT ONLY FOR THE n_core_orb FIRST ORBITALS

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`ao_num`
       * :c:data:`mo_num`
       * :c:data:`mo_r_coef`
       * :c:data:`n_core_orb`

    Needed by:

    .. hlist::
       :columns: 3

       * :c:data:`tcscf_bi_ort_core_dm_ao`


.. c:var:: double mo_r_valence_coef


    File : :file:`bi_ortho/mos_rl.irp.f`

    .. code:: fortran

        double precision, allocatable	:: mo_r_valence_coef	(ao_num,mo_num)


    mo_r_valence_coef(i,j) = coefficient of the jth right MO on the ith AO

    BUT WHERE THE FIRST n_core_orb COLUMNS ARE ZERO

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`ao_num`
       * :c:data:`mo_num`
       * :c:data:`mo_r_coef`
       * :c:data:`n_core_orb`

    Needed by:

    .. hlist::
       :columns: 3

       * :c:data:`tcscf_bi_ort_valence_dm_ao_alpha`
       * :c:data:`tcscf_bi_ort_valence_dm_ao_beta`


.. c:var:: double mos_l_grad_in_r_array


    File : :file:`bi_ortho/grad_bi_ort_mos_in_r.irp.f`

    .. code:: fortran

        double precision, allocatable	:: mos_l_grad_in_r_array	(mo_num,n_points_final_grid,3)


    mos_l_grad_in_r_array(i,j,k)          = value of the kth component of the gradient of ith RIGHT mo on the jth grid point

    k = 1 : x, k= 2, y, k  3, z

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`ao_num`
       * :c:data:`aos_grad_in_r_array`
       * :c:data:`mo_num`
       * :c:data:`mo_r_coef_transp`
       * :c:data:`n_points_final_grid`

    Needed by:

    .. hlist::
       :columns: 3

       * :c:data:`mos_l_grad_in_r_array_transp`
       * :c:data:`mos_l_grad_in_r_array_transp_bis`


.. c:var:: double mos_l_grad_in_r_array_transp


    File : :file:`bi_ortho/grad_bi_ort_mos_in_r.irp.f`

    .. code:: fortran

        double precision, allocatable	:: mos_l_grad_in_r_array_transp	(3,mo_num,n_points_final_grid)


    mos_l_grad_in_r_array_transp(i,j,k)   = value of the kth component of the gradient of jth RIGHT mo on the ith grid point

    k = 1 : x, k= 2, y, k  3, z

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`mo_num`
       * :c:data:`mos_l_grad_in_r_array`
       * :c:data:`n_points_final_grid`



.. c:var:: double mos_l_grad_in_r_array_transp_bis


    File : :file:`bi_ortho/grad_bi_ort_mos_in_r.irp.f`

    .. code:: fortran

        double precision, allocatable	:: mos_l_grad_in_r_array_transp_bis	(3,n_points_final_grid,mo_num)


    mos_l_grad_in_r_array_transp(i,j,k)   = value of the ith component of the gradient on the jth grid point of jth RIGHT MO

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`mo_num`
       * :c:data:`mos_l_grad_in_r_array`
       * :c:data:`n_points_final_grid`



.. c:var:: double mos_l_in_r_array


    File : :file:`bi_ortho/bi_ort_mos_in_r_old.irp.f`

    .. code:: fortran

        double precision, allocatable	:: mos_l_in_r_array	(mo_num,n_points_final_grid)


    mos_in_r_array(i,j) = value of the ith LEFT mo on the jth grid point

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`ao_num`
       * :c:data:`final_grid_points`
       * :c:data:`mo_l_coef_transp`
       * :c:data:`mo_num`
       * :c:data:`n_points_final_grid`

    Needed by:

    .. hlist::
       :columns: 3

       * :c:data:`mos_l_in_r_array_transp_old`


.. c:var:: double mos_l_in_r_array_transp


    File : :file:`bi_ortho/bi_ort_mos_in_r.irp.f`

    .. code:: fortran

        double precision, allocatable	:: mos_l_in_r_array_transp	(n_points_final_grid,mo_num)
        double precision, allocatable	:: mos_r_in_r_array_transp	(n_points_final_grid,mo_num)



    mos_l_in_r_array_transp(i,j) = value of the jth left-mo  on the ith grid point
    mos_r_in_r_array_transp(i,j) = value of the jth right-mo on the ith grid point


    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`ao_coef_normalized_ordered_transp_per_nucl`
       * :c:data:`ao_expo_ordered_transp_per_nucl`
       * :c:data:`ao_num`
       * :c:data:`ao_power_ordered_transp_per_nucl`
       * :c:data:`ao_prim_num`
       * :c:data:`final_grid_points`
       * :c:data:`mo_l_coef`
       * :c:data:`mo_num`
       * :c:data:`mo_r_coef`
       * :c:data:`n_points_final_grid`
       * :c:data:`nucl_aos_transposed`
       * :c:data:`nucl_coord`
       * :c:data:`nucl_n_aos`
       * :c:data:`nucl_num`
       * :c:data:`use_cgtos`

    Needed by:

    .. hlist::
       :columns: 3

       * :c:data:`fock_3e_mo_a_os`
       * :c:data:`fock_3e_mo_cs`
       * :c:data:`fock_a_tmp1_bi_ortho`
       * :c:data:`fock_b_tmp1_bi_ortho`
       * :c:data:`fock_cs_3e_bi_orth`
       * :c:data:`no_aaa_contraction`
       * :c:data:`no_aaa_contraction_v0`
       * :c:data:`no_aab_contraction`
       * :c:data:`no_aab_contraction_v0`
       * :c:data:`no_aba_contraction`
       * :c:data:`no_aba_contraction_v0`
       * :c:data:`nol_0e`
       * :c:data:`nol_0e_naive`
       * :c:data:`nol_0e_v0`
       * :c:data:`nol_1e`
       * :c:data:`nol_1e_naive`
       * :c:data:`nol_1e_v0`
       * :c:data:`nol_2e`
       * :c:data:`nol_2e_naive`
       * :c:data:`nol_2e_v0`
       * :c:data:`normal_two_body_bi_orth`
       * :c:data:`three_body_ints_bi_ort`
       * :c:data:`three_e_3_idx_cycle_1_bi_ort`
       * :c:data:`three_e_3_idx_cycle_2_bi_ort`
       * :c:data:`three_e_3_idx_direct_bi_ort`
       * :c:data:`three_e_3_idx_exch12_bi_ort`
       * :c:data:`three_e_3_idx_exch12_bi_ort_new`
       * :c:data:`three_e_3_idx_exch13_bi_ort`
       * :c:data:`three_e_3_idx_exch23_bi_ort`
       * :c:data:`three_e_4_idx_cycle_1_bi_ort_old`
       * :c:data:`three_e_4_idx_cycle_2_bi_ort_old`
       * :c:data:`three_e_4_idx_direct_bi_ort`
       * :c:data:`three_e_4_idx_direct_bi_ort_n4`
       * :c:data:`three_e_4_idx_direct_bi_ort_old`
       * :c:data:`three_e_4_idx_exch12_bi_ort_old`
       * :c:data:`three_e_4_idx_exch13_bi_ort_old`
       * :c:data:`three_e_4_idx_exch23_bi_ort_n4`
       * :c:data:`three_e_4_idx_exch23_bi_ort_old`
       * :c:data:`three_e_5_idx_cycle_1_bi_ort_old`
       * :c:data:`three_e_5_idx_cycle_2_bi_ort_old`
       * :c:data:`three_e_5_idx_direct_bi_ort`
       * :c:data:`three_e_5_idx_direct_bi_ort_old`
       * :c:data:`three_e_5_idx_exch12_bi_ort_old`
       * :c:data:`three_e_5_idx_exch13_bi_ort_old`
       * :c:data:`three_e_5_idx_exch23_bi_ort_old`


.. c:var:: double mos_l_in_r_array_transp_old


    File : :file:`bi_ortho/bi_ort_mos_in_r_old.irp.f`

    .. code:: fortran

        double precision, allocatable	:: mos_l_in_r_array_transp_old	(n_points_final_grid,mo_num)


    mos_l_in_r_array_transp_old(i,j) = value of the jth mo on the ith grid point

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`mo_num`
       * :c:data:`mos_l_in_r_array`
       * :c:data:`n_points_final_grid`



.. c:var:: double mos_r_grad_in_r_array


    File : :file:`bi_ortho/grad_bi_ort_mos_in_r.irp.f`

    .. code:: fortran

        double precision, allocatable	:: mos_r_grad_in_r_array	(mo_num,n_points_final_grid,3)


    mos_r_grad_in_r_array(i,j,k)          = value of the kth component of the gradient of ith RIGHT mo on the jth grid point

    k = 1 : x, k= 2, y, k  3, z

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`ao_num`
       * :c:data:`aos_grad_in_r_array`
       * :c:data:`mo_num`
       * :c:data:`mo_r_coef_transp`
       * :c:data:`n_points_final_grid`

    Needed by:

    .. hlist::
       :columns: 3

       * :c:data:`mos_r_grad_in_r_array_transp`
       * :c:data:`mos_r_grad_in_r_array_transp_bis`


.. c:var:: double mos_r_grad_in_r_array_transp


    File : :file:`bi_ortho/grad_bi_ort_mos_in_r.irp.f`

    .. code:: fortran

        double precision, allocatable	:: mos_r_grad_in_r_array_transp	(3,mo_num,n_points_final_grid)


    mos_r_grad_in_r_array_transp(i,j,k)   = value of the kth component of the gradient of jth RIGHT mo on the ith grid point

    k = 1 : x, k= 2, y, k  3, z

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`mo_num`
       * :c:data:`mos_r_grad_in_r_array`
       * :c:data:`n_points_final_grid`



.. c:var:: double mos_r_grad_in_r_array_transp_bis


    File : :file:`bi_ortho/grad_bi_ort_mos_in_r.irp.f`

    .. code:: fortran

        double precision, allocatable	:: mos_r_grad_in_r_array_transp_bis	(3,n_points_final_grid,mo_num)


    mos_r_grad_in_r_array_transp(i,j,k)   = value of the ith component of the gradient on the jth grid point of jth RIGHT MO

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`mo_num`
       * :c:data:`mos_r_grad_in_r_array`
       * :c:data:`n_points_final_grid`



.. c:var:: double mos_r_in_r_array


    File : :file:`bi_ortho/bi_ort_mos_in_r_old.irp.f`

    .. code:: fortran

        double precision, allocatable	:: mos_r_in_r_array	(mo_num,n_points_final_grid)


    mos_in_r_array(i,j) = value of the ith RIGHT mo on the jth grid point

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`ao_num`
       * :c:data:`final_grid_points`
       * :c:data:`mo_num`
       * :c:data:`mo_r_coef_transp`
       * :c:data:`n_points_final_grid`

    Needed by:

    .. hlist::
       :columns: 3

       * :c:data:`mos_r_in_r_array_transp_old`


.. c:var:: double mos_r_in_r_array_transp


    File : :file:`bi_ortho/bi_ort_mos_in_r.irp.f`

    .. code:: fortran

        double precision, allocatable	:: mos_l_in_r_array_transp	(n_points_final_grid,mo_num)
        double precision, allocatable	:: mos_r_in_r_array_transp	(n_points_final_grid,mo_num)



    mos_l_in_r_array_transp(i,j) = value of the jth left-mo  on the ith grid point
    mos_r_in_r_array_transp(i,j) = value of the jth right-mo on the ith grid point


    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`ao_coef_normalized_ordered_transp_per_nucl`
       * :c:data:`ao_expo_ordered_transp_per_nucl`
       * :c:data:`ao_num`
       * :c:data:`ao_power_ordered_transp_per_nucl`
       * :c:data:`ao_prim_num`
       * :c:data:`final_grid_points`
       * :c:data:`mo_l_coef`
       * :c:data:`mo_num`
       * :c:data:`mo_r_coef`
       * :c:data:`n_points_final_grid`
       * :c:data:`nucl_aos_transposed`
       * :c:data:`nucl_coord`
       * :c:data:`nucl_n_aos`
       * :c:data:`nucl_num`
       * :c:data:`use_cgtos`

    Needed by:

    .. hlist::
       :columns: 3

       * :c:data:`fock_3e_mo_a_os`
       * :c:data:`fock_3e_mo_cs`
       * :c:data:`fock_a_tmp1_bi_ortho`
       * :c:data:`fock_b_tmp1_bi_ortho`
       * :c:data:`fock_cs_3e_bi_orth`
       * :c:data:`no_aaa_contraction`
       * :c:data:`no_aaa_contraction_v0`
       * :c:data:`no_aab_contraction`
       * :c:data:`no_aab_contraction_v0`
       * :c:data:`no_aba_contraction`
       * :c:data:`no_aba_contraction_v0`
       * :c:data:`nol_0e`
       * :c:data:`nol_0e_naive`
       * :c:data:`nol_0e_v0`
       * :c:data:`nol_1e`
       * :c:data:`nol_1e_naive`
       * :c:data:`nol_1e_v0`
       * :c:data:`nol_2e`
       * :c:data:`nol_2e_naive`
       * :c:data:`nol_2e_v0`
       * :c:data:`normal_two_body_bi_orth`
       * :c:data:`three_body_ints_bi_ort`
       * :c:data:`three_e_3_idx_cycle_1_bi_ort`
       * :c:data:`three_e_3_idx_cycle_2_bi_ort`
       * :c:data:`three_e_3_idx_direct_bi_ort`
       * :c:data:`three_e_3_idx_exch12_bi_ort`
       * :c:data:`three_e_3_idx_exch12_bi_ort_new`
       * :c:data:`three_e_3_idx_exch13_bi_ort`
       * :c:data:`three_e_3_idx_exch23_bi_ort`
       * :c:data:`three_e_4_idx_cycle_1_bi_ort_old`
       * :c:data:`three_e_4_idx_cycle_2_bi_ort_old`
       * :c:data:`three_e_4_idx_direct_bi_ort`
       * :c:data:`three_e_4_idx_direct_bi_ort_n4`
       * :c:data:`three_e_4_idx_direct_bi_ort_old`
       * :c:data:`three_e_4_idx_exch12_bi_ort_old`
       * :c:data:`three_e_4_idx_exch13_bi_ort_old`
       * :c:data:`three_e_4_idx_exch23_bi_ort_n4`
       * :c:data:`three_e_4_idx_exch23_bi_ort_old`
       * :c:data:`three_e_5_idx_cycle_1_bi_ort_old`
       * :c:data:`three_e_5_idx_cycle_2_bi_ort_old`
       * :c:data:`three_e_5_idx_direct_bi_ort`
       * :c:data:`three_e_5_idx_direct_bi_ort_old`
       * :c:data:`three_e_5_idx_exch12_bi_ort_old`
       * :c:data:`three_e_5_idx_exch13_bi_ort_old`
       * :c:data:`three_e_5_idx_exch23_bi_ort_old`


.. c:var:: double mos_r_in_r_array_transp_old


    File : :file:`bi_ortho/bi_ort_mos_in_r_old.irp.f`

    .. code:: fortran

        double precision, allocatable	:: mos_r_in_r_array_transp_old	(n_points_final_grid,mo_num)


    mos_r_in_r_array_transp_old(i,j) = value of the jth mo on the ith grid point

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`mo_num`
       * :c:data:`mos_r_in_r_array`
       * :c:data:`n_points_final_grid`



.. c:var:: double overlap_bi_ortho


    File : :file:`bi_ortho/overlap.irp.f`

    .. code:: fortran

        double precision, allocatable	:: overlap_bi_ortho	(mo_num,mo_num)
        double precision, allocatable	:: overlap_diag_bi_ortho	(mo_num)


    Overlap matrix between the RIGHT and LEFT MOs. Should be the identity matrix

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`ao_num`
       * :c:data:`ao_overlap`
       * :c:data:`mo_l_coef`
       * :c:data:`mo_num`
       * :c:data:`mo_r_coef`

    Needed by:

    .. hlist::
       :columns: 3

       * :c:data:`angle_left_right`


.. c:var:: double overlap_diag_bi_ortho


    File : :file:`bi_ortho/overlap.irp.f`

    .. code:: fortran

        double precision, allocatable	:: overlap_bi_ortho	(mo_num,mo_num)
        double precision, allocatable	:: overlap_diag_bi_ortho	(mo_num)


    Overlap matrix between the RIGHT and LEFT MOs. Should be the identity matrix

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`ao_num`
       * :c:data:`ao_overlap`
       * :c:data:`mo_l_coef`
       * :c:data:`mo_num`
       * :c:data:`mo_r_coef`

    Needed by:

    .. hlist::
       :columns: 3

       * :c:data:`angle_left_right`


.. c:var:: double overlap_mo_l


    File : :file:`bi_ortho/overlap.irp.f`

    .. code:: fortran

        double precision, allocatable	:: overlap_mo_r	(mo_num,mo_num)
        double precision, allocatable	:: overlap_mo_l	(mo_num,mo_num)


    overlap_mo_r_mo(j,i) = <MO_i|MO_R_j>

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`ao_num`
       * :c:data:`ao_overlap`
       * :c:data:`mo_l_coef`
       * :c:data:`mo_num`
       * :c:data:`mo_r_coef`

    Needed by:

    .. hlist::
       :columns: 3

       * :c:data:`angle_left_right`
       * :c:data:`fock_tc_reigvec_mo`
       * :c:data:`overlap_mo_r_read_read`
       * :c:data:`overlap_mo_read_r`


.. c:var:: double overlap_mo_l_mo


    File : :file:`bi_ortho/overlap.irp.f`

    .. code:: fortran

        double precision, allocatable	:: overlap_mo_r_mo	(mo_num,mo_num)
        double precision, allocatable	:: overlap_mo_l_mo	(mo_num,mo_num)


    overlap_mo_r_mo(j,i) = <MO_j|MO_R_i>

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`ao_num`
       * :c:data:`ao_overlap`
       * :c:data:`mo_coef`
       * :c:data:`mo_l_coef`
       * :c:data:`mo_num`
       * :c:data:`mo_r_coef`



.. c:var:: double overlap_mo_l_read_read


    File : :file:`bi_ortho/overlap.irp.f`

    .. code:: fortran

        double precision, allocatable	:: overlap_mo_r_read_read	(mo_num,mo_num)
        double precision, allocatable	:: overlap_mo_l_read_read	(mo_num,mo_num)


    overlap_mo_r_mo(j,i) = <MO_i|MO_R_j> over between reads

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`ao_num`
       * :c:data:`ao_overlap`
       * :c:data:`mo_l_coef_read`
       * :c:data:`mo_num`
       * :c:data:`mo_r_coef_read`
       * :c:data:`overlap_mo_r`

    Needed by:

    .. hlist::
       :columns: 3

       * :c:data:`overlap_mo_read_r`


.. c:var:: double overlap_mo_r


    File : :file:`bi_ortho/overlap.irp.f`

    .. code:: fortran

        double precision, allocatable	:: overlap_mo_r	(mo_num,mo_num)
        double precision, allocatable	:: overlap_mo_l	(mo_num,mo_num)


    overlap_mo_r_mo(j,i) = <MO_i|MO_R_j>

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`ao_num`
       * :c:data:`ao_overlap`
       * :c:data:`mo_l_coef`
       * :c:data:`mo_num`
       * :c:data:`mo_r_coef`

    Needed by:

    .. hlist::
       :columns: 3

       * :c:data:`angle_left_right`
       * :c:data:`fock_tc_reigvec_mo`
       * :c:data:`overlap_mo_r_read_read`
       * :c:data:`overlap_mo_read_r`


.. c:var:: double overlap_mo_r_mo


    File : :file:`bi_ortho/overlap.irp.f`

    .. code:: fortran

        double precision, allocatable	:: overlap_mo_r_mo	(mo_num,mo_num)
        double precision, allocatable	:: overlap_mo_l_mo	(mo_num,mo_num)


    overlap_mo_r_mo(j,i) = <MO_j|MO_R_i>

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`ao_num`
       * :c:data:`ao_overlap`
       * :c:data:`mo_coef`
       * :c:data:`mo_l_coef`
       * :c:data:`mo_num`
       * :c:data:`mo_r_coef`



.. c:var:: double overlap_mo_r_read_read


    File : :file:`bi_ortho/overlap.irp.f`

    .. code:: fortran

        double precision, allocatable	:: overlap_mo_r_read_read	(mo_num,mo_num)
        double precision, allocatable	:: overlap_mo_l_read_read	(mo_num,mo_num)


    overlap_mo_r_mo(j,i) = <MO_i|MO_R_j> over between reads

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`ao_num`
       * :c:data:`ao_overlap`
       * :c:data:`mo_l_coef_read`
       * :c:data:`mo_num`
       * :c:data:`mo_r_coef_read`
       * :c:data:`overlap_mo_r`

    Needed by:

    .. hlist::
       :columns: 3

       * :c:data:`overlap_mo_read_r`


.. c:var:: double overlap_mo_read_l


    File : :file:`bi_ortho/overlap.irp.f`

    .. code:: fortran

        double precision, allocatable	:: overlap_mo_read_r	(mo_num,mo_num)
        double precision, allocatable	:: overlap_mo_read_l	(mo_num,mo_num)


    overlap_mo_read_r_mo(j,i) = <MO_i|MO_R_j>

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`ao_num`
       * :c:data:`ao_overlap`
       * :c:data:`mo_l_coef`
       * :c:data:`mo_l_coef_read`
       * :c:data:`mo_num`
       * :c:data:`mo_r_coef`
       * :c:data:`mo_r_coef_read`
       * :c:data:`overlap_mo_r`
       * :c:data:`overlap_mo_r_read_read`



.. c:var:: double overlap_mo_read_r


    File : :file:`bi_ortho/overlap.irp.f`

    .. code:: fortran

        double precision, allocatable	:: overlap_mo_read_r	(mo_num,mo_num)
        double precision, allocatable	:: overlap_mo_read_l	(mo_num,mo_num)


    overlap_mo_read_r_mo(j,i) = <MO_i|MO_R_j>

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`ao_num`
       * :c:data:`ao_overlap`
       * :c:data:`mo_l_coef`
       * :c:data:`mo_l_coef_read`
       * :c:data:`mo_num`
       * :c:data:`mo_r_coef`
       * :c:data:`mo_r_coef_read`
       * :c:data:`overlap_mo_r`
       * :c:data:`overlap_mo_r_read_read`



.. c:var:: double psi_average_norm_contrib_sorted_tc


    File : :file:`bi_ortho/psi_det_tc_sorted.irp.f`

    .. code:: fortran

        integer(bit_kind), allocatable	:: psi_det_sorted_tc	(N_int,2,psi_det_size)
        double precision, allocatable	:: psi_coef_sorted_tc	(psi_det_size,N_states)
        double precision, allocatable	:: psi_average_norm_contrib_sorted_tc	(psi_det_size)
        integer, allocatable	:: psi_det_sorted_tc_order	(psi_det_size)
        double precision, allocatable	:: psi_r_coef_sorted_bi_ortho	(psi_det_size,N_states)
        double precision, allocatable	:: psi_l_coef_sorted_bi_ortho	(psi_det_size,N_states)


    Wave function sorted by determinants contribution to the norm (state-averaged)

    psi_det_sorted_tc_order(i) -> k : index in psi_det

    psi_r_coef_sorted_bi_ortho : right coefficients corresponding to psi_det_sorted_tc

    psi_l_coef_sorted_bi_ortho : left  coefficients corresponding to psi_det_sorted_tc

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`n_det`
       * :c:data:`n_int`
       * :c:data:`n_states`
       * :c:data:`psi_average_norm_contrib_tc`
       * :c:data:`psi_det`
       * :c:data:`psi_det_size`
       * :c:data:`psi_l_coef_bi_ortho`
       * :c:data:`psi_r_coef_bi_ortho`

    Needed by:

    .. hlist::
       :columns: 3

       * :c:data:`n_det_generators`
       * :c:data:`psi_det_generators`
       * :c:data:`psi_det_sorted_gen`
       * :c:data:`psi_selectors`
       * :c:data:`psi_selectors_coef_l`
       * :c:data:`psi_selectors_coef_lr`
       * :c:data:`psi_selectors_coef_r`


.. c:var:: double psi_average_norm_contrib_tc


    File : :file:`bi_ortho/psi_det_tc_sorted.irp.f`

    .. code:: fortran

        double precision, allocatable	:: psi_average_norm_contrib_tc	(psi_det_size)


    Contribution of determinants to the state-averaged density.

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`n_det`
       * :c:data:`n_states`
       * :c:data:`psi_det_size`
       * :c:data:`psi_l_coef_bi_ortho`
       * :c:data:`psi_r_coef_bi_ortho`
       * :c:data:`state_average_weight`

    Needed by:

    .. hlist::
       :columns: 3

       * :c:data:`psi_det_sorted_tc`


.. c:var:: double psi_coef_sorted_tc


    File : :file:`bi_ortho/psi_det_tc_sorted.irp.f`

    .. code:: fortran

        integer(bit_kind), allocatable	:: psi_det_sorted_tc	(N_int,2,psi_det_size)
        double precision, allocatable	:: psi_coef_sorted_tc	(psi_det_size,N_states)
        double precision, allocatable	:: psi_average_norm_contrib_sorted_tc	(psi_det_size)
        integer, allocatable	:: psi_det_sorted_tc_order	(psi_det_size)
        double precision, allocatable	:: psi_r_coef_sorted_bi_ortho	(psi_det_size,N_states)
        double precision, allocatable	:: psi_l_coef_sorted_bi_ortho	(psi_det_size,N_states)


    Wave function sorted by determinants contribution to the norm (state-averaged)

    psi_det_sorted_tc_order(i) -> k : index in psi_det

    psi_r_coef_sorted_bi_ortho : right coefficients corresponding to psi_det_sorted_tc

    psi_l_coef_sorted_bi_ortho : left  coefficients corresponding to psi_det_sorted_tc

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`n_det`
       * :c:data:`n_int`
       * :c:data:`n_states`
       * :c:data:`psi_average_norm_contrib_tc`
       * :c:data:`psi_det`
       * :c:data:`psi_det_size`
       * :c:data:`psi_l_coef_bi_ortho`
       * :c:data:`psi_r_coef_bi_ortho`

    Needed by:

    .. hlist::
       :columns: 3

       * :c:data:`n_det_generators`
       * :c:data:`psi_det_generators`
       * :c:data:`psi_det_sorted_gen`
       * :c:data:`psi_selectors`
       * :c:data:`psi_selectors_coef_l`
       * :c:data:`psi_selectors_coef_lr`
       * :c:data:`psi_selectors_coef_r`


.. c:var:: double psi_coef_sorted_tc_bit


    File : :file:`bi_ortho/psi_det_tc_sorted.irp.f`

    .. code:: fortran

        integer(bit_kind), allocatable	:: psi_det_sorted_tc_bit	(N_int,2,psi_det_size)
        double precision, allocatable	:: psi_coef_sorted_tc_bit	(psi_det_size,N_states)


    Determinants on which we apply :math:`\langle i|H|psi \rangle`  for perturbation.
    They are sorted by determinants interpreted as integers. Useful
    to accelerate the search of a random determinant in the wave
    function.

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`n_det`
       * :c:data:`n_int`
       * :c:data:`n_states`
       * :c:data:`psi_coef`
       * :c:data:`psi_det`
       * :c:data:`psi_det_size`



.. c:var:: int psi_det_sorted_tc


    File : :file:`bi_ortho/psi_det_tc_sorted.irp.f`

    .. code:: fortran

        integer(bit_kind), allocatable	:: psi_det_sorted_tc	(N_int,2,psi_det_size)
        double precision, allocatable	:: psi_coef_sorted_tc	(psi_det_size,N_states)
        double precision, allocatable	:: psi_average_norm_contrib_sorted_tc	(psi_det_size)
        integer, allocatable	:: psi_det_sorted_tc_order	(psi_det_size)
        double precision, allocatable	:: psi_r_coef_sorted_bi_ortho	(psi_det_size,N_states)
        double precision, allocatable	:: psi_l_coef_sorted_bi_ortho	(psi_det_size,N_states)


    Wave function sorted by determinants contribution to the norm (state-averaged)

    psi_det_sorted_tc_order(i) -> k : index in psi_det

    psi_r_coef_sorted_bi_ortho : right coefficients corresponding to psi_det_sorted_tc

    psi_l_coef_sorted_bi_ortho : left  coefficients corresponding to psi_det_sorted_tc

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`n_det`
       * :c:data:`n_int`
       * :c:data:`n_states`
       * :c:data:`psi_average_norm_contrib_tc`
       * :c:data:`psi_det`
       * :c:data:`psi_det_size`
       * :c:data:`psi_l_coef_bi_ortho`
       * :c:data:`psi_r_coef_bi_ortho`

    Needed by:

    .. hlist::
       :columns: 3

       * :c:data:`n_det_generators`
       * :c:data:`psi_det_generators`
       * :c:data:`psi_det_sorted_gen`
       * :c:data:`psi_selectors`
       * :c:data:`psi_selectors_coef_l`
       * :c:data:`psi_selectors_coef_lr`
       * :c:data:`psi_selectors_coef_r`


.. c:var:: int psi_det_sorted_tc_bit


    File : :file:`bi_ortho/psi_det_tc_sorted.irp.f`

    .. code:: fortran

        integer(bit_kind), allocatable	:: psi_det_sorted_tc_bit	(N_int,2,psi_det_size)
        double precision, allocatable	:: psi_coef_sorted_tc_bit	(psi_det_size,N_states)


    Determinants on which we apply :math:`\langle i|H|psi \rangle`  for perturbation.
    They are sorted by determinants interpreted as integers. Useful
    to accelerate the search of a random determinant in the wave
    function.

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`n_det`
       * :c:data:`n_int`
       * :c:data:`n_states`
       * :c:data:`psi_coef`
       * :c:data:`psi_det`
       * :c:data:`psi_det_size`



.. c:var:: int psi_det_sorted_tc_left


    File : :file:`bi_ortho/psi_det_tc_sorted.irp.f`

    .. code:: fortran

        integer(bit_kind), allocatable	:: psi_det_sorted_tc_left	(N_int,2,N_det)
        double precision, allocatable	:: psi_l_coef_sorted_bi_ortho_left	(N_det)


    psi_det_sorted_tc_left : Slater determinants sorted by decreasing value of |LEFTt- coefficients|

    psi_r_coef_sorted_bi_ortho_left : LEFT wave function according to psi_det_sorted_tc_left

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`n_det`
       * :c:data:`n_int`
       * :c:data:`psi_det`
       * :c:data:`psi_l_coef_bi_ortho`
       * :c:data:`psi_r_coef_bi_ortho`



.. c:var:: int psi_det_sorted_tc_order


    File : :file:`bi_ortho/psi_det_tc_sorted.irp.f`

    .. code:: fortran

        integer(bit_kind), allocatable	:: psi_det_sorted_tc	(N_int,2,psi_det_size)
        double precision, allocatable	:: psi_coef_sorted_tc	(psi_det_size,N_states)
        double precision, allocatable	:: psi_average_norm_contrib_sorted_tc	(psi_det_size)
        integer, allocatable	:: psi_det_sorted_tc_order	(psi_det_size)
        double precision, allocatable	:: psi_r_coef_sorted_bi_ortho	(psi_det_size,N_states)
        double precision, allocatable	:: psi_l_coef_sorted_bi_ortho	(psi_det_size,N_states)


    Wave function sorted by determinants contribution to the norm (state-averaged)

    psi_det_sorted_tc_order(i) -> k : index in psi_det

    psi_r_coef_sorted_bi_ortho : right coefficients corresponding to psi_det_sorted_tc

    psi_l_coef_sorted_bi_ortho : left  coefficients corresponding to psi_det_sorted_tc

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`n_det`
       * :c:data:`n_int`
       * :c:data:`n_states`
       * :c:data:`psi_average_norm_contrib_tc`
       * :c:data:`psi_det`
       * :c:data:`psi_det_size`
       * :c:data:`psi_l_coef_bi_ortho`
       * :c:data:`psi_r_coef_bi_ortho`

    Needed by:

    .. hlist::
       :columns: 3

       * :c:data:`n_det_generators`
       * :c:data:`psi_det_generators`
       * :c:data:`psi_det_sorted_gen`
       * :c:data:`psi_selectors`
       * :c:data:`psi_selectors_coef_l`
       * :c:data:`psi_selectors_coef_lr`
       * :c:data:`psi_selectors_coef_r`


.. c:var:: int psi_det_sorted_tc_right


    File : :file:`bi_ortho/psi_det_tc_sorted.irp.f`

    .. code:: fortran

        integer(bit_kind), allocatable	:: psi_det_sorted_tc_right	(N_int,2,N_det)
        double precision, allocatable	:: psi_r_coef_sorted_bi_ortho_right	(N_det)


    psi_det_sorted_tc_right : Slater determinants sorted by decreasing value of |right- coefficients|

    psi_r_coef_sorted_bi_ortho_right : right wave function according to psi_det_sorted_tc_right

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`n_det`
       * :c:data:`n_int`
       * :c:data:`psi_det`
       * :c:data:`psi_r_coef_bi_ortho`



.. c:var:: double psi_l_coef_bi_ortho


    File : :file:`bi_ortho/psi_r_l_prov.irp.f`

    .. code:: fortran

        double precision, allocatable	:: psi_l_coef_bi_ortho	(N_det,N_states)


    The wave function coefficients. Initialized with Hartree-Fock if the |EZFIO| file
    is empty.

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`ezfio_filename`
       * :c:data:`mo_label`
       * :c:data:`mpi_master`
       * :c:data:`n_det`
       * :c:data:`n_states`
       * :c:data:`nproc`
       * :c:data:`psi_coef`
       * :c:data:`read_wf`

    Needed by:

    .. hlist::
       :columns: 3

       * :c:data:`eigval_right_tc_bi_orth`
       * :c:data:`psi_average_norm_contrib_tc`
       * :c:data:`psi_bitcleft_bilinear_matrix_values`
       * :c:data:`psi_det_sorted_bit_tc`
       * :c:data:`psi_det_sorted_tc`
       * :c:data:`psi_det_sorted_tc_left`
       * :c:data:`tc_transition_matrix_mo_beta`


.. c:var:: double psi_l_coef_sorted_bi_ortho


    File : :file:`bi_ortho/psi_det_tc_sorted.irp.f`

    .. code:: fortran

        integer(bit_kind), allocatable	:: psi_det_sorted_tc	(N_int,2,psi_det_size)
        double precision, allocatable	:: psi_coef_sorted_tc	(psi_det_size,N_states)
        double precision, allocatable	:: psi_average_norm_contrib_sorted_tc	(psi_det_size)
        integer, allocatable	:: psi_det_sorted_tc_order	(psi_det_size)
        double precision, allocatable	:: psi_r_coef_sorted_bi_ortho	(psi_det_size,N_states)
        double precision, allocatable	:: psi_l_coef_sorted_bi_ortho	(psi_det_size,N_states)


    Wave function sorted by determinants contribution to the norm (state-averaged)

    psi_det_sorted_tc_order(i) -> k : index in psi_det

    psi_r_coef_sorted_bi_ortho : right coefficients corresponding to psi_det_sorted_tc

    psi_l_coef_sorted_bi_ortho : left  coefficients corresponding to psi_det_sorted_tc

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`n_det`
       * :c:data:`n_int`
       * :c:data:`n_states`
       * :c:data:`psi_average_norm_contrib_tc`
       * :c:data:`psi_det`
       * :c:data:`psi_det_size`
       * :c:data:`psi_l_coef_bi_ortho`
       * :c:data:`psi_r_coef_bi_ortho`

    Needed by:

    .. hlist::
       :columns: 3

       * :c:data:`n_det_generators`
       * :c:data:`psi_det_generators`
       * :c:data:`psi_det_sorted_gen`
       * :c:data:`psi_selectors`
       * :c:data:`psi_selectors_coef_l`
       * :c:data:`psi_selectors_coef_lr`
       * :c:data:`psi_selectors_coef_r`


.. c:var:: double psi_l_coef_sorted_bi_ortho_left


    File : :file:`bi_ortho/psi_det_tc_sorted.irp.f`

    .. code:: fortran

        integer(bit_kind), allocatable	:: psi_det_sorted_tc_left	(N_int,2,N_det)
        double precision, allocatable	:: psi_l_coef_sorted_bi_ortho_left	(N_det)


    psi_det_sorted_tc_left : Slater determinants sorted by decreasing value of |LEFTt- coefficients|

    psi_r_coef_sorted_bi_ortho_left : LEFT wave function according to psi_det_sorted_tc_left

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`n_det`
       * :c:data:`n_int`
       * :c:data:`psi_det`
       * :c:data:`psi_l_coef_bi_ortho`
       * :c:data:`psi_r_coef_bi_ortho`



.. c:var:: double psi_r_coef_bi_ortho


    File : :file:`bi_ortho/psi_r_l_prov.irp.f`

    .. code:: fortran

        double precision, allocatable	:: psi_r_coef_bi_ortho	(N_det,N_states)


    The wave function coefficients. Initialized with Hartree-Fock if the |EZFIO| file
    is empty.

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`ezfio_filename`
       * :c:data:`mo_label`
       * :c:data:`mpi_master`
       * :c:data:`n_det`
       * :c:data:`n_states`
       * :c:data:`nproc`
       * :c:data:`psi_coef`
       * :c:data:`read_wf`

    Needed by:

    .. hlist::
       :columns: 3

       * :c:data:`eigval_right_tc_bi_orth`
       * :c:data:`psi_average_norm_contrib_tc`
       * :c:data:`psi_det_sorted_bit_tc`
       * :c:data:`psi_det_sorted_tc`
       * :c:data:`psi_det_sorted_tc_left`
       * :c:data:`psi_det_sorted_tc_right`
       * :c:data:`tc_transition_matrix_mo_beta`


.. c:var:: double psi_r_coef_sorted_bi_ortho


    File : :file:`bi_ortho/psi_det_tc_sorted.irp.f`

    .. code:: fortran

        integer(bit_kind), allocatable	:: psi_det_sorted_tc	(N_int,2,psi_det_size)
        double precision, allocatable	:: psi_coef_sorted_tc	(psi_det_size,N_states)
        double precision, allocatable	:: psi_average_norm_contrib_sorted_tc	(psi_det_size)
        integer, allocatable	:: psi_det_sorted_tc_order	(psi_det_size)
        double precision, allocatable	:: psi_r_coef_sorted_bi_ortho	(psi_det_size,N_states)
        double precision, allocatable	:: psi_l_coef_sorted_bi_ortho	(psi_det_size,N_states)


    Wave function sorted by determinants contribution to the norm (state-averaged)

    psi_det_sorted_tc_order(i) -> k : index in psi_det

    psi_r_coef_sorted_bi_ortho : right coefficients corresponding to psi_det_sorted_tc

    psi_l_coef_sorted_bi_ortho : left  coefficients corresponding to psi_det_sorted_tc

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`n_det`
       * :c:data:`n_int`
       * :c:data:`n_states`
       * :c:data:`psi_average_norm_contrib_tc`
       * :c:data:`psi_det`
       * :c:data:`psi_det_size`
       * :c:data:`psi_l_coef_bi_ortho`
       * :c:data:`psi_r_coef_bi_ortho`

    Needed by:

    .. hlist::
       :columns: 3

       * :c:data:`n_det_generators`
       * :c:data:`psi_det_generators`
       * :c:data:`psi_det_sorted_gen`
       * :c:data:`psi_selectors`
       * :c:data:`psi_selectors_coef_l`
       * :c:data:`psi_selectors_coef_lr`
       * :c:data:`psi_selectors_coef_r`


.. c:var:: double psi_r_coef_sorted_bi_ortho_right


    File : :file:`bi_ortho/psi_det_tc_sorted.irp.f`

    .. code:: fortran

        integer(bit_kind), allocatable	:: psi_det_sorted_tc_right	(N_int,2,N_det)
        double precision, allocatable	:: psi_r_coef_sorted_bi_ortho_right	(N_det)


    psi_det_sorted_tc_right : Slater determinants sorted by decreasing value of |right- coefficients|

    psi_r_coef_sorted_bi_ortho_right : right wave function according to psi_det_sorted_tc_right

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`n_det`
       * :c:data:`n_int`
       * :c:data:`psi_det`
       * :c:data:`psi_r_coef_bi_ortho`



.. c:var:: double tcscf_bi_ort_core_dm_ao


    File : :file:`bi_ortho/bi_density.irp.f`

    .. code:: fortran

        double precision, allocatable	:: tcscf_bi_ort_core_dm_ao	(ao_num,ao_num)



    core density matrix = density matrix built with only the doubly occupied core orbitals

    contains both alpha and beta electrons


    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`ao_num`
       * :c:data:`mo_l_core_coef`
       * :c:data:`mo_r_core_coef`
       * :c:data:`n_core_orb`

    Needed by:

    .. hlist::
       :columns: 3

       * :c:data:`ao_two_e_core_integral`
       * :c:data:`ao_two_e_core_integral_chol`
       * :c:data:`tc_hf_energy`


.. c:var:: double tcscf_bi_ort_dm_ao


    File : :file:`bi_ortho/bi_density.irp.f`

    .. code:: fortran

        double precision, allocatable	:: tcscf_bi_ort_dm_ao	(ao_num,ao_num)


    TCSCF_bi_ort_dm_ao(i,j) = <Chi_0| a^dagger_i,beta+alpha a_j,beta+alpha |Phi_0> where i,j are AO basis.

    This is the equivalent of the total electronic density of the HF Slater determinant, but with a couple of bi-orthonormal Slater determinant |Chi_0> and |Phi_0>

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`ao_num`
       * :c:data:`elec_alpha_num`
       * :c:data:`elec_beta_num`
       * :c:data:`mo_l_coef`
       * :c:data:`mo_r_coef`
       * :c:data:`tcscf_bi_ort_dm_ao_alpha`
       * :c:data:`tcscf_bi_ort_dm_ao_beta`



.. c:var:: double tcscf_bi_ort_dm_ao_alpha


    File : :file:`bi_ortho/bi_density.irp.f`

    .. code:: fortran

        double precision, allocatable	:: tcscf_bi_ort_dm_ao_alpha	(ao_num,ao_num)


    TCSCF_bi_ort_dm_ao_alpha(i,j) = <Chi_0| a^dagger_i,alpha a_j,alpha |Phi_0> where i,j are AO basis.

    This is the equivalent of the alpha density of the HF Slater determinant, but with a couple of bi-orthonormal Slater determinant |Chi_0> and |Phi_0>

    WARNING : if core_tc_op then only the valence orbitals are considered

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`ao_num`
       * :c:data:`core_tc_op`
       * :c:data:`elec_alpha_num`
       * :c:data:`mo_l_coef`
       * :c:data:`mo_r_coef`
       * :c:data:`tcscf_bi_ort_valence_dm_ao_alpha`

    Needed by:

    .. hlist::
       :columns: 3

       * :c:data:`tcscf_bi_ort_dm_ao`
       * :c:data:`tcscf_density_matrix_ao_alpha`


.. c:var:: double tcscf_bi_ort_dm_ao_beta


    File : :file:`bi_ortho/bi_density.irp.f`

    .. code:: fortran

        double precision, allocatable	:: tcscf_bi_ort_dm_ao_beta	(ao_num,ao_num)


    TCSCF_bi_ort_dm_ao_beta(i,j) = <Chi_0| a^dagger_i,beta a_j,beta |Phi_0> where i,j are AO basis.

    This is the equivalent of the beta density of the HF Slater determinant, but with a couple of bi-orthonormal Slater determinant |Chi_0> and |Phi_0>

    WARNING : if core_tc_op then only the valence orbitals are considered

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`ao_num`
       * :c:data:`core_tc_op`
       * :c:data:`elec_beta_num`
       * :c:data:`mo_l_coef`
       * :c:data:`mo_r_coef`
       * :c:data:`tcscf_bi_ort_valence_dm_ao_beta`

    Needed by:

    .. hlist::
       :columns: 3

       * :c:data:`tcscf_bi_ort_dm_ao`
       * :c:data:`tcscf_density_matrix_ao_beta`


.. c:var:: double tcscf_bi_ort_valence_dm_ao_alpha


    File : :file:`bi_ortho/bi_density.irp.f`

    .. code:: fortran

        double precision, allocatable	:: tcscf_bi_ort_valence_dm_ao_alpha	(ao_num,ao_num)



    VALENCE ONLY alpha density matrix = density matrix built with only the NOT CORE ALPHA occupied orbitals


    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`ao_num`
       * :c:data:`elec_alpha_num`
       * :c:data:`mo_l_valence_coef`
       * :c:data:`mo_r_valence_coef`

    Needed by:

    .. hlist::
       :columns: 3

       * :c:data:`ao_two_e_valence_integral_alpha`
       * :c:data:`ao_two_e_valence_integral_alpha_chol`
       * :c:data:`tcscf_bi_ort_dm_ao_alpha`
       * :c:data:`tcscf_bi_ort_valence_dm_ao_full`


.. c:var:: double tcscf_bi_ort_valence_dm_ao_beta


    File : :file:`bi_ortho/bi_density.irp.f`

    .. code:: fortran

        double precision, allocatable	:: tcscf_bi_ort_valence_dm_ao_beta	(ao_num,ao_num)



    VALENCE ONLY beta density matrix = density matrix built with only the NOT CORE BETA occupied orbitals


    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`ao_num`
       * :c:data:`elec_beta_num`
       * :c:data:`mo_l_valence_coef`
       * :c:data:`mo_r_valence_coef`

    Needed by:

    .. hlist::
       :columns: 3

       * :c:data:`ao_two_e_valence_integral_alpha`
       * :c:data:`ao_two_e_valence_integral_alpha_chol`
       * :c:data:`tcscf_bi_ort_dm_ao_beta`
       * :c:data:`tcscf_bi_ort_valence_dm_ao_full`


.. c:var:: double tcscf_bi_ort_valence_dm_ao_full


    File : :file:`bi_ortho/bi_density.irp.f`

    .. code:: fortran

        double precision, allocatable	:: tcscf_bi_ort_valence_dm_ao_full	(ao_num,ao_num)



    VALENCE ONLY alpha+beta density matrix = density matrix built with only the NOT CORE ALPHA+BETA occupied orbitals


    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`ao_num`
       * :c:data:`tcscf_bi_ort_valence_dm_ao_alpha`
       * :c:data:`tcscf_bi_ort_valence_dm_ao_beta`

    Needed by:

    .. hlist::
       :columns: 3

       * :c:data:`ao_two_e_valence_integral_alpha_chol`



Subroutines / functions
-----------------------

.. c:function:: void ao_to_mo_bi_ortho(void)


    File : :file:`bi_ortho/mos_rl.irp.f`

    .. code:: fortran

        subroutine ao_to_mo_bi_ortho(A_ao, LDA_ao, A_mo, LDA_mo)



    Transform A from the |AO| basis to the BI ORTHONORMAL MOS

    $C_L^\dagger.A_{ao}.C_R$ where C_L and C_R are the LEFT and RIGHT MO coefs


    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`ao_num`
       * :c:data:`mo_l_coef`
       * :c:data:`mo_num`
       * :c:data:`mo_r_coef`

    Called by:

    .. hlist::
       :columns: 3

       * :c:func:`ao_to_mo_bi_ortho_chemist`
       * :c:data:`fock_matrix_alpha_tc_mo_valence_eri`
       * :c:data:`fock_matrix_beta_tc_mo_valence_eri`
       * :c:data:`fock_matrix_tc_mo_alpha`
       * :c:data:`fock_matrix_tc_mo_beta`
       * :c:data:`fock_matrix_tc_mo_core_eri`
       * :c:data:`fqs_sqf_mo`
       * :c:data:`int2_grad1_u12_bimo_t`
       * :c:data:`int2_grad1_u12_bimo_transp`
       * :c:data:`mo_bi_orth_bipole_x`
       * :c:data:`mo_bi_ortho_one_e`
       * :c:data:`mo_bi_ortho_tc_one_e`
       * :c:data:`mo_v_ki_bi_ortho_erf_rk_cst_mu`
       * :c:data:`mo_x_v_ki_bi_ortho_erf_rk_cst_mu`
       * :c:func:`rh_tcscf_diis`

    Calls:

    .. hlist::
       :columns: 3

       * :c:func:`dgemm`


.. c:function:: void bi_ortho_s_inv_half(void)


    File : :file:`bi_ortho/utils.irp.f`

    .. code:: fortran

        subroutine bi_ortho_s_inv_half(n,leigvec,reigvec,S_nh_inv_half)


    bi-orthonormalization of left and right vectors

    S = VL^T VR

    S^{-1/2} S S^{-1/2} = 1 = S^{-1/2} VL^T VR S^{-1/2} = VL_new^T VR_new

    VL_new = VL (S^{-1/2})^T

    VR_new = VR S^{^{-1/2}}

    Called by:

    .. hlist::
       :columns: 3

       * :c:func:`impose_unique_biorthog_degen_eigvec`

    Calls:

    .. hlist::
       :columns: 3

       * :c:func:`check_biorthog`
       * :c:func:`dgemm`


.. c:function:: void check_bi_ortho(void)


    File : :file:`bi_ortho/biorthog.irp.f`

    .. code:: fortran

        subroutine check_bi_ortho(reigvec, leigvec, n, S, accu_nd)


    retunrs the overlap matrix S = Leigvec^T Reigvec

    and the square root of the sum of the squared off-diagonal elements of S

    Calls:

    .. hlist::
       :columns: 3

       * :c:func:`dgemm`


.. c:function:: void exp_tau_h(void)


    File : :file:`bi_ortho/project.irp.f`

    .. code:: fortran

        subroutine exp_tau_H(u,v,hmat,tau,et,N_st,sze)


    realises v = (1 - tau (H - et)) u

    Calls:

    .. hlist::
       :columns: 3

       * :c:func:`h_non_hermite`


.. c:function:: void get_degen(void)


    File : :file:`bi_ortho/biorthog.irp.f`

    .. code:: fortran

        subroutine get_degen(energies, thr, n, deg_num)


    you enter with energies which are sorted and you get out with

    deg_num(i) = degeneraci of the corresponding eigenvalue


    Called by:

    .. hlist::
       :columns: 3

       * :c:func:`non_hrmt_bieig_degen`


.. c:function:: void get_inv_half_nonsymmat_diago(void)


    File : :file:`bi_ortho/utils.irp.f`

    .. code:: fortran

        subroutine get_inv_half_nonsymmat_diago(matrix, n, matrix_inv_half, complex_root)


    input:  S = matrix
    output: S^{-1/2} = matrix_inv_half obtained by diagonalization

    S = VR D VL^T
      = VR D^{1/2} D^{1/2} VL^T
      = VR D^{1/2} VL^T VR D^{1/2} VL^T
      = S^{1/2} S^{1/2} with S = VR D^{1/2} VL^T

    == > S^{-1/2} = VR D^{-1/2} VL^T


    Called by:

    .. hlist::
       :columns: 3

       * :c:func:`impose_unique_biorthog_degen_eigvec`

    Calls:

    .. hlist::
       :columns: 3

       * :c:func:`check_biorthog`
       * :c:func:`dgemm`
       * :c:func:`lapack_diag_non_sym`


.. c:function:: void get_inv_half_svd(void)


    File : :file:`bi_ortho/utils.irp.f`

    .. code:: fortran

        subroutine get_inv_half_svd(matrix, n, matrix_inv_half)


    :math:`X = S^{-1/2}` obtained by SVD

    Calls:

    .. hlist::
       :columns: 3

       * :c:func:`dgemm`
       * :c:func:`get_pseudo_inverse`
       * :c:func:`lapack_diag_non_sym`
       * :c:func:`svd`


.. c:function:: void give_all_mos_l_at_r(void)


    File : :file:`bi_ortho/bi_ort_mos_in_r_old.irp.f`

    .. code:: fortran

        subroutine give_all_mos_l_at_r(r, mos_l_array)


    mos_l_array(i) = ith LEFT MO function evaluated at "r"

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`ao_num`
       * :c:data:`mo_l_coef_transp`
       * :c:data:`mo_num`

    Called by:

    .. hlist::
       :columns: 3

       * :c:data:`mos_l_in_r_array`

    Calls:

    .. hlist::
       :columns: 3

       * :c:func:`dgemv`
       * :c:func:`give_all_aos_at_r`


.. c:function:: void give_all_mos_r_at_r(void)


    File : :file:`bi_ortho/bi_ort_mos_in_r_old.irp.f`

    .. code:: fortran

        subroutine give_all_mos_r_at_r(r, mos_r_array)


    mos_r_array(i) = ith RIGHT MO function evaluated at "r"

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`ao_num`
       * :c:data:`mo_num`
       * :c:data:`mo_r_coef_transp`

    Called by:

    .. hlist::
       :columns: 3

       * :c:data:`mos_r_in_r_array`

    Calls:

    .. hlist::
       :columns: 3

       * :c:func:`dgemv`
       * :c:func:`give_all_aos_at_r`


.. c:function:: void h_non_hermite(void)


    File : :file:`bi_ortho/project.irp.f`

    .. code:: fortran

        subroutine h_non_hermite(v,u,Hmat,a,N_st,sze)


    Template of routine for the application of H

    Here, it is done with the Hamiltonian matrix

    on the set of determinants of psi_det

    Computes $v = a * H | u \rangle$


    Called by:

    .. hlist::
       :columns: 3

       * :c:func:`exp_tau_h`


.. c:function:: void mo_to_ao_bi_ortho(void)


    File : :file:`bi_ortho/mos_rl.irp.f`

    .. code:: fortran

        subroutine mo_to_ao_bi_ortho(A_mo, LDA_mo, A_ao, LDA_ao)



    mo_l_coef.T x     A_ao   x mo_r_coef = A_mo
    mo_l_coef.T x ao_overlap x mo_r_coef =  I

    ==> A_ao = (ao_overlap x mo_r_coef) x A_mo x (ao_overlap x mo_l_coef).T


    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`ao_num`
       * :c:data:`ao_overlap`
       * :c:data:`mo_l_coef`
       * :c:data:`mo_num`
       * :c:data:`mo_r_coef`

    Called by:

    .. hlist::
       :columns: 3

       * :c:data:`fock_matrix_tc_ao_tot`

    Calls:

    .. hlist::
       :columns: 3

       * :c:func:`dgemm`


.. c:function:: void non_hrmt_bieig(void)


    File : :file:`bi_ortho/biorthog.irp.f`

    .. code:: fortran

        subroutine non_hrmt_bieig(n, A, thr_d, thr_nd, leigvec, reigvec, n_real_eigv, eigval)



    routine which returns the sorted REAL EIGENVALUES ONLY and corresponding LEFT/RIGHT eigenvetors
    of a non hermitian matrix A(n,n)

    n_real_eigv is the number of real eigenvalues, which might be smaller than the dimension "n"


    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`im_thresh_tc`

    Called by:

    .. hlist::
       :columns: 3

       * :c:func:`diag_mat_per_fock_degen`
       * :c:func:`diag_mat_per_fock_degen_core`
       * :c:data:`natorb_tc_reigvec_mo`

    Calls:

    .. hlist::
       :columns: 3

       * :c:func:`check_biorthog`
       * :c:func:`check_biorthog_binormalize`
       * :c:func:`check_eigvec`
       * :c:func:`dsort`
       * :c:func:`impose_biorthog_degen_eigvec`
       * :c:func:`lapack_diag_non_sym`
       * :c:func:`reorder_degen_eigvec`


.. c:function:: void non_hrmt_bieig_degen(void)


    File : :file:`bi_ortho/biorthog.irp.f`

    .. code:: fortran

        subroutine non_hrmt_bieig_degen(n, A, s_right_in, thr_d, thr_nd, leigvec, reigvec, n_real_eigv, eigval)



    routine which returns the EIGENVALUES and corresponding LEFT/RIGHT eigenvetors
    of a non hermitian matrix A(n,n).

    IT ALSO TAKES AS INPUT THE OVERLAP MATRIX BETWEEN THE RIGHT BASIS: s_right_in(i,j) = <phi_i|phi_j> where phi_i is a right basis vector

    n_real_eigv is the number of real eigenvalues, which might be smaller than the dimension "n"

    It also orthogonalizes right degenerate eigenvectors

    the left vectors are taken as the inverse of the right eigenvectors in order to have bi orthonormality

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`thr_degen_tc`

    Called by:

    .. hlist::
       :columns: 3

       * :c:data:`fock_tc_reigvec_mo`

    Calls:

    .. hlist::
       :columns: 3

       * :c:func:`check_biorthog`
       * :c:func:`dsort`
       * :c:func:`get_degen`
       * :c:func:`get_inverse`
       * :c:func:`lapack_diag_non_sym`
       * :c:func:`lapack_diagd`
       * :c:func:`qp_bug`


.. c:function:: void project_phi0(void)


    File : :file:`bi_ortho/project.irp.f`

    .. code:: fortran

        double precision function project_phi0(u,Hmat0,N_st,sze)




.. c:function:: void routine_save_left_right_sorted_bi_ortho(void)


    File : :file:`bi_ortho/psi_r_l_prov.irp.f`

    .. code:: fortran

        subroutine routine_save_left_right_sorted_bi_ortho()



    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`n_det`
       * :c:data:`psi_det`
       * :c:data:`psi_l_coef_bi_ortho`
       * :c:data:`psi_r_coef_bi_ortho`

    Calls:

    .. hlist::
       :columns: 3

       * :c:func:`save_wavefunction_general_unormalized`


.. c:function:: void routine_save_right_bi_ortho(void)


    File : :file:`bi_ortho/psi_r_l_prov.irp.f`

    .. code:: fortran

        subroutine routine_save_right_bi_ortho()



    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`n_det`
       * :c:data:`n_states`
       * :c:data:`psi_det`
       * :c:data:`psi_r_coef_bi_ortho`

    Called by:

    .. hlist::
       :columns: 3

       * :c:func:`save_tc_bi_ortho_wavefunction`

    Calls:

    .. hlist::
       :columns: 3

       * :c:func:`save_wavefunction_general_unormalized`


.. c:function:: void routine_save_right_sorted_bi_ortho(void)


    File : :file:`bi_ortho/psi_r_l_prov.irp.f`

    .. code:: fortran

        subroutine routine_save_right_sorted_bi_ortho()



    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`n_det`
       * :c:data:`n_states`
       * :c:data:`psi_det_sorted_tc`

    Called by:

    .. hlist::
       :columns: 3

       * :c:func:`save_tc_bi_ortho_wavefunction`

    Calls:

    .. hlist::
       :columns: 3

       * :c:func:`save_wavefunction_general_unormalized`


.. c:function:: void save_tc_bi_ortho_wavefunction(void)


    File : :file:`bi_ortho/psi_r_l_prov.irp.f`

    .. code:: fortran

        subroutine save_tc_bi_ortho_wavefunction()



    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`n_det`
       * :c:data:`n_states`
       * :c:data:`psi_det`
       * :c:data:`psi_det_sorted_tc`
       * :c:data:`psi_l_coef_bi_ortho`
       * :c:data:`psi_r_coef_bi_ortho`
       * :c:data:`save_sorted_tc_wf`

    Called by:

    .. hlist::
       :columns: 3

       * :c:func:`diagonalize_ci_tc_bi_ortho`

    Calls:

    .. hlist::
       :columns: 3

       * :c:func:`routine_save_right_bi_ortho`
       * :c:func:`routine_save_right_sorted_bi_ortho`
       * :c:func:`save_tc_wavefunction_general`


.. c:function:: void save_tc_wavefunction_general(void)


    File : :file:`bi_ortho/psi_r_l_prov.irp.f`

    .. code:: fortran

        subroutine save_tc_wavefunction_general(ndet, nstates, psidet, sze, dim_psicoef, psilcoef, psircoef)


    Save the wave function into the |EZFIO| file

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`mo_label`
       * :c:data:`mpi_master`
       * :c:data:`n_det_qp_edit`
       * :c:data:`n_int`

    Called by:

    .. hlist::
       :columns: 3

       * :c:func:`save_tc_bi_ortho_wavefunction`

    Calls:

    .. hlist::
       :columns: 3

       * :c:func:`ezfio_set_bi_ortho_psi_l_coef_bi_ortho`
       * :c:func:`ezfio_set_bi_ortho_psi_r_coef_bi_ortho`
       * :c:func:`ezfio_set_determinants_bit_kind`
       * :c:func:`ezfio_set_determinants_mo_label`
       * :c:func:`ezfio_set_determinants_n_det`
       * :c:func:`ezfio_set_determinants_n_det_qp_edit`
       * :c:func:`ezfio_set_determinants_n_int`
       * :c:func:`ezfio_set_determinants_n_states`
       * :c:func:`ezfio_set_determinants_psi_det`
       * :c:func:`ezfio_set_determinants_psi_det_qp_edit`
       * :c:func:`write_int`
