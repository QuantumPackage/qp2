.. _module_tc_hamiltonian:

.. program:: tc_hamiltonian

.. default-role:: option

===============
tc_hamiltonian
===============

Library module (T6b, D4): the transcorrelated Hamiltonian's integral
pieces — one-/effective two-/three-body pieces and the sigma apply.

Scope (per docs/specs/t6b-movement-manifest.md section 1b):

- effective potential maps (``ao_tc_eff_map``) and AO one-electron
  integrals (``ao_many_one_e_ints``);
- Jastrow/μ-of-r one- and two-electron integrals and derivatives
  (``non_h_ints_mu``, ``jastrow``);
- bi-orthogonal and normal-ordered three-body pieces (``bi_ort_ints``,
  ``ortho_three_e_ints``, ``normal_order_old`` live files);
- Slater-determinant TC matrix elements and the sigma apply (``slater_tc``,
  ``tc_bi_ortho/h_tc_u0``, ``non_hermit_dav/htilde_mat``,
  ``fci_tc_bi/copy_wf``) and the TC ``get_d*`` matrix-element support
  routines;
- spherical-harmonic pieces (``spher_harm`` library files).

EZFIO groups owned (after the step-6 key distribution): all 37 ``jastrow``
keys (rename ``jastrow`` → ``tc_hamiltonian``) and the integral/grid subset
of ``tc_keywords`` keys (rename ``tc_keywords`` → ``tc_hamiltonian``;
key-by-key split confirmed at move time). Defaults carried verbatim —
non-TC runs never read these keys.

One-way D3: core modules only. NEED is finalized at each move step.



EZFIO parameters
----------------

.. option:: log_jpsi

    If |true|, the Jpsi is taken as log(1+psi_cor)

    Default: False

.. option:: mu_of_r_tc

    type of the mu(r): [ Standard | Erfmu | Erfmugauss ]

    Default: Standard

.. option:: mu_of_r_av

    If |true|, take the second formula for mu(r)

    Default: False

.. option:: j2e_type

    type of the 2e-Jastrow: [ None | Mu | Mugauss | Mu_Nu | Mur | Murgauss | Bump | Boys | Boys_Handy | Qmckl ]

    Default: Mu

.. option:: j1e_type

    type of the 1e-Jastrow: [ None | Gauss | Charge_Harmonizer | Charge_Harmonizer_AO ]

    Default: None

.. option:: env_type

    type of envelop for Jastrow: [ None | Prod_Gauss | Sum_Gauss | Sum_Slat | Sum_Quartic ]

    Default: Sum_Gauss

.. option:: jast_qmckl_type_nucl_num

    Number of different nuclei types in QMCkl jastrow


.. option:: jast_qmckl_type_nucl_vector

    Nucleus type in QMCkl jastrow


.. option:: jast_qmckl_rescale_ee

    Rescaling factor for electron-electron in QMCkl Jastrow


.. option:: jast_qmckl_rescale_en

    Rescaling factor for electron-nucleus in QMCkl Jastrow


.. option:: jast_qmckl_aord_num

    Order of polynomials in e-n parameters of QMCkl jastrow


.. option:: jast_qmckl_bord_num

    Order of polynomials in e-e parameters of QMCkl jastrow


.. option:: jast_qmckl_cord_num

    Order of polynomials in e-e-n parameters of QMCkl jastrow


.. option:: jast_qmckl_c_vector_size

    Number of parameters for c_vector


.. option:: jast_qmckl_a_vector

    electron-nucleus parameters in QMCkl Jastrow


.. option:: jast_qmckl_b_vector

    electron-electron parameters in QMCkl Jastrow


.. option:: jast_qmckl_c_vector

    electron-electron-nucleus parameters in QMCkl Jastrow


.. option:: jast_qmckl_spin_independent

    If True, cusp is 0.25 for same-spin pairs and 0.5 for opposite. Otherwise, 0.5 for both

    Default: True

.. option:: j1e_size

    number of functions per atom in 1e-Jastrow

    Default: 1

.. option:: j1e_coef

    linear coef of functions in 1e-Jastrow


.. option:: j1e_coef_ao

    coefficients of the 1-electrob Jastrow in AOs


.. option:: j1e_coef_ao2

    coefficients of the 1-electron Jastrow in AOsxAOs


.. option:: j1e_coef_ao3

    coefficients of the 1-electron Jastrow in AOsxAOs


.. option:: j1e_expo

    exponenets of functions in 1e-Jastrow


.. option:: env_expo

    exponents of the envelop for Jastrow


.. option:: env_coef

    coefficients of the envelop for Jastrow


.. option:: murho_type

    type of mu(rho) Jastrow

    Default: 0

.. option:: ng_fit_jast

    nb of Gaussians used to fit Jastrow fcts

    Default: 20

.. option:: a_boys

    cutting of the interaction in the range separated model

    Default: 1.0

.. option:: nu_erf

    e-e correlation in the core

    Default: 1.0

.. option:: jBH_size

    number of terms per atom in Boys-Handy-Jastrow

    Default: 1

.. option:: jBH_c

    coefficients of terms in Boys-Handy-Jastrow


.. option:: jBH_m

    powers of terms in Boys-Handy-Jastrow


.. option:: jBH_n

    powers of terms in Boys-Handy-Jastrow


.. option:: jBH_o

    powers of terms in Boys-Handy-Jastrow


.. option:: jBH_ee

    parameters of e-e terms in Boys-Handy-Jastrow


.. option:: jBH_en

    parameters of e-n terms in Boys-Handy-Jastrow


.. option:: three_body_h_tc

    If |true|, three-body terms are included

    Default: False

.. option:: three_e_3_idx_term

    If |true|, the diagonal 3-idx terms of the 3-e interaction are taken

    Default: True

.. option:: three_e_4_idx_term

    If |true|, the off-diagonal 4-idx terms of the 3-e interaction are taken

    Default: True

.. option:: three_e_5_idx_term

    If |true|, the off-diagonal 5-idx terms of the 3-e interaction are taken

    Default: True

.. option:: double_normal_ord

    If |true|, contracted double excitation three-body terms are included

    Default: False

.. option:: noL_standard

    If |true|, standard normal-ordering for L (to be used with three_body_h_tc |false|)

    Default: True

.. option:: mu_r_ct

    a parameter used to define mu(r)

    Default: 1.5

.. option:: beta_rho_power

    a parameter used to define mu(r)

    Default: 0.33333

.. option:: zeta_erf_mu_of_r

    a parameter used to define mu(r)

    Default: 1.

.. option:: io_tc_integ

    Read/Write integrals int2_grad1_u12_ao, tc_grad_square_ao and tc_grad_and_lapl_ao from/to disk [ Write | Read | None ]

    Default: None

.. option:: io_tc_norm_ord

    Read/Write normal_two_body_bi_orth from/to disk [ Write | Read | None ]

    Default: None

.. option:: tc_grid1_a

    size of angular grid over r1: [ 6 | 14 | 26 | 38 | 50 | 74 | 86 | 110 | 146 | 170 | 194 | 230 | 266 | 302 | 350 | 434 | 590 | 770 | 974 | 1202 | 1454 | 1730 | 2030 | 2354 | 2702 | 3074 | 3470 | 3890 | 4334 | 4802 | 5294 | 5810 ]

    Default: 50

.. option:: tc_grid1_r

    size of radial grid over r1

    Default: 30

.. option:: tc_grid2_a

    size of angular grid over r2: [ 6 | 14 | 26 | 38 | 50 | 74 | 86 | 110 | 146 | 170 | 194 | 230 | 266 | 302 | 350 | 434 | 590 | 770 | 974 | 1202 | 1454 | 1730 | 2030 | 2354 | 2702 | 3074 | 3470 | 3890 | 4334 | 4802 | 5294 | 5810 ]

    Default: 266

.. option:: tc_grid2_r

    size of radial grid over r2

    Default: 70

.. option:: tc_integ_type

    approach used to evaluate TC integrals [ analytic | numeric | semi-analytic ]

    Default: numeric

.. option:: ao_to_mo_tc_n3

    If |true|, memory scale of TC ao -> mo: O(N3)

    Default: False

.. option:: tc_save_mem_loops

    If |true|, use loops to save memory TC

    Default: False


Programs
--------

 * :ref:`deb_aos`
 * :ref:`deb_deriv_mu`
 * :ref:`deb_j_bump`
 * :ref:`deb_j_gauss`
 * :ref:`deb_j_mu_of_r`
 * :ref:`deb_j_psi`
 * :ref:`deb_mos`
 * :ref:`debug_fit`
 * :ref:`debug_integ_jmu_modif`
 * :ref:`plot_j_gauss`
 * :ref:`plot_mo`
 * :ref:`plot_mu_of_r`
 * :ref:`print_j1ecoef_info`
 * :ref:`print_jastrow_psi`
 * :ref:`test_mu_of_r_tc`
 * :ref:`test_non_h_ints`

Providers
---------

.. c:var:: double ao_abs_comb_b2_env


    File : :file:`listj1b_sorted.irp.f`

    .. code:: fortran

        double precision, allocatable	:: list_comb_thr_b2_coef	(max_List_comb_thr_b2_size,ao_num,ao_num)
        double precision, allocatable	:: list_comb_thr_b2_expo	(max_List_comb_thr_b2_size,ao_num,ao_num)
        double precision, allocatable	:: list_comb_thr_b2_cent	(3,max_List_comb_thr_b2_size,ao_num,ao_num)
        double precision, allocatable	:: ao_abs_comb_b2_env	(max_List_comb_thr_b2_size,ao_num,ao_num)



    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`ao_num`
       * :c:data:`aos_in_r_array_extra_transp`
       * :c:data:`final_grid_points_extra`
       * :c:data:`list_comb_thr_b2_size`
       * :c:data:`list_env1s_coef`
       * :c:data:`list_env1s_size`
       * :c:data:`n_points_extra_final_grid`
       * :c:data:`thrsh_cycle_tc`

    Needed by:

    .. hlist::
       :columns: 3

       * :c:data:`v_ij_erf_rk_cst_mu_env_test`
       * :c:data:`v_ij_u_cst_mu_env_ng_1_test`
       * :c:data:`v_ij_u_cst_mu_env_test`
       * :c:data:`x_v_ij_erf_rk_cst_mu_env_test`


.. c:var:: double ao_abs_comb_b3_env


    File : :file:`listj1b_sorted.irp.f`

    .. code:: fortran

        double precision, allocatable	:: list_comb_thr_b3_coef	(max_List_comb_thr_b3_size,ao_num,ao_num)
        double precision, allocatable	:: list_comb_thr_b3_expo	(max_List_comb_thr_b3_size,ao_num,ao_num)
        double precision, allocatable	:: list_comb_thr_b3_cent	(3,max_List_comb_thr_b3_size,ao_num,ao_num)
        double precision, allocatable	:: ao_abs_comb_b3_env	(max_List_comb_thr_b3_size,ao_num,ao_num)



    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`ao_num`
       * :c:data:`aos_in_r_array_extra_transp`
       * :c:data:`final_grid_points_extra`
       * :c:data:`list_comb_thr_b3_size`
       * :c:data:`list_env1s_square_coef`
       * :c:data:`list_env1s_square_size`
       * :c:data:`n_points_extra_final_grid`
       * :c:data:`thrsh_cycle_tc`

    Needed by:

    .. hlist::
       :columns: 3

       * :c:data:`int2_grad1u2_grad2u2_env2_test`
       * :c:data:`int2_grad1u2_grad2u2_env2_test_v`
       * :c:data:`int2_u2_env2_test`
       * :c:data:`int2_u_grad1u_env2_test`
       * :c:data:`int2_u_grad1u_x_env2_test`


.. c:var:: double ao_coef_ord_grad_transp


    File : :file:`xyz_grad_xyz_ao_pol.irp.f`

    .. code:: fortran

        double precision, allocatable	:: ao_coef_ord_grad_transp	(2,3,ao_prim_num_max,ao_num)
        integer, allocatable	:: power_ord_grad_transp	(2,3,ao_num)


    grad AO in terms of polynoms and coefficients

    WARNING !!!! SOME polynoms might be negative !!!!!

    WHEN IT IS THE CASE, coefficients are ZERO

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`ao_coef_normalized_ordered`
       * :c:data:`ao_expo_ordered_transp`
       * :c:data:`ao_num`
       * :c:data:`ao_power`
       * :c:data:`ao_prim_num_max`



.. c:var:: double ao_coef_ord_xyz_grad_transp


    File : :file:`xyz_grad_xyz_ao_pol.irp.f`

    .. code:: fortran

        double precision, allocatable	:: ao_coef_ord_xyz_grad_transp	(4,3,ao_prim_num_max,ao_num)
        integer, allocatable	:: power_ord_xyz_grad_transp	(4,3,ao_num)


    x * d/dx of an AO in terms of polynoms and coefficients

    WARNING !!!! SOME polynoms might be negative !!!!!

    WHEN IT IS THE CASE, coefficients are ZERO

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`ao_coef_normalized_ordered`
       * :c:data:`ao_expo_ordered_transp`
       * :c:data:`ao_nucl`
       * :c:data:`ao_num`
       * :c:data:`ao_power`
       * :c:data:`ao_prim_num_max`
       * :c:data:`nucl_coord`

    Needed by:

    .. hlist::
       :columns: 3

       * :c:data:`x_d_dx_v_ij_erf_rk_cst_mu_tmp`


.. c:var:: double ao_non_hermit_term_chemist


    File : :file:`grad_tc_int.irp.f`

    .. code:: fortran

        double precision, allocatable	:: ao_non_hermit_term_chemist	(ao_num,ao_num,ao_num,ao_num)


                               1 1 2 2      1 2                                1 2

    ao_non_hermit_term_chemist(k,i,l,j) = < k l | [erf( mu r12) - 1] d/d_r12 | i j > on the AO basis


    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`ao_num`
       * :c:data:`aos_grad_in_r_array_transp_bis`
       * :c:data:`aos_in_r_array_transp`
       * :c:data:`final_grid_points`
       * :c:data:`n_points_final_grid`
       * :c:data:`v_ij_erf_rk_cst_mu`
       * :c:data:`x_v_ij_erf_rk_cst_mu`

    Needed by:

    .. hlist::
       :columns: 3

       * :c:data:`mo_non_hermit_term_chemist`


.. c:var:: double ao_one_e_integrals_tc_tot


    File : :file:`one_e_bi_ort.irp.f`

    .. code:: fortran

        double precision, allocatable	:: ao_one_e_integrals_tc_tot	(ao_num,ao_num)



    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`ao_num`
       * :c:data:`ao_one_e_integrals`

    Needed by:

    .. hlist::
       :columns: 3

       * :c:data:`mo_bi_ortho_tc_one_e`


.. c:var:: double ao_tc_sym_two_e_pot_cache


    File : :file:`map_integrals_eff_pot.irp.f`

    .. code:: fortran

        double precision, allocatable	:: ao_tc_sym_two_e_pot_cache	(0:64*64*64*64)


    Cache of |AO| integrals for fast access

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`ao_tc_sym_two_e_pot_cache_min`
       * :c:data:`ao_tc_sym_two_e_pot_in_map`
       * :c:data:`ao_tc_sym_two_e_pot_map`



.. c:var:: int ao_tc_sym_two_e_pot_cache_max


    File : :file:`map_integrals_eff_pot.irp.f`

    .. code:: fortran

        integer	:: ao_tc_sym_two_e_pot_cache_min
        integer	:: ao_tc_sym_two_e_pot_cache_max


    Min and max values of the AOs for which the integrals are in the cache

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`ao_num`

    Needed by:

    .. hlist::
       :columns: 3

       * :c:data:`ao_tc_sym_two_e_pot_cache`


.. c:var:: int ao_tc_sym_two_e_pot_cache_min


    File : :file:`map_integrals_eff_pot.irp.f`

    .. code:: fortran

        integer	:: ao_tc_sym_two_e_pot_cache_min
        integer	:: ao_tc_sym_two_e_pot_cache_max


    Min and max values of the AOs for which the integrals are in the cache

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`ao_num`

    Needed by:

    .. hlist::
       :columns: 3

       * :c:data:`ao_tc_sym_two_e_pot_cache`


.. c:var:: bool ao_tc_sym_two_e_pot_in_map


    File : :file:`providers_ao_eff_pot.irp.f`

    .. code:: fortran

        logical	:: ao_tc_sym_two_e_pot_in_map


     Map of Atomic integrals
        i(r1) j(r2) 1/r12 k(r1) l(r2)

    In-process port (2026-11-12, the distributed layer was removed):
    the former task-server
    dispatch (one task per column l = 1..ao_num, nproc workers each
    computing the first pair of the task string and pushing the result
    to a collector that appended to the map) is replaced by one OpenMP
    team of nproc threads running a parallel-do over l, each thread
    computing with its own buffer and appending to the map under a
    named critical region (the map is not thread-safe; the legacy
    serialized the same append through the collector). The computed
    set is exactly the legacy one: for each l, compute_ao_tc_sym_two_e_
    pot_jl is called on the first pair of the column task, i.e.
    (j,l) = (1,l) [legacy quirk, kept faithfully: the worker read
    only the first pair of each task string].

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`ao_coef_normalized_ordered_transp`
       * :c:data:`ao_expo_ordered_transp`
       * :c:data:`ao_integrals_threshold`
       * :c:data:`ao_nucl`
       * :c:data:`ao_num`
       * :c:data:`ao_power`
       * :c:data:`ao_prim_num`
       * :c:data:`ao_tc_sym_two_e_pot_map`
       * :c:data:`ao_two_e_integral_erf_schwartz`
       * :c:data:`n_pt_max_integrals`
       * :c:data:`nproc`
       * :c:data:`nucl_coord`

    Needed by:

    .. hlist::
       :columns: 3

       * :c:data:`ao_tc_sym_two_e_pot_cache`


.. c:var:: int ao_tc_sym_two_e_pot_map


    File : :file:`map_integrals_eff_pot.irp.f`

    .. code:: fortran

        type(map_type)	:: ao_tc_sym_two_e_pot_map


    |AO| integrals

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`ao_num`

    Needed by:

    .. hlist::
       :columns: 3

       * :c:data:`ao_tc_sym_two_e_pot_cache`
       * :c:data:`ao_tc_sym_two_e_pot_in_map`


.. c:var:: double ao_two_e_coul


    File : :file:`biorthog_mo_for_h.irp.f`

    .. code:: fortran

        double precision, allocatable	:: ao_two_e_coul	(ao_num,ao_num,ao_num,ao_num)



    ao_two_e_coul(k,i,l,j) = ( k i | 1/r12 | l j ) = < l k | 1/r12 | j i >


    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`ao_integrals_cache`
       * :c:data:`ao_integrals_cache_min`
       * :c:data:`ao_integrals_map`
       * :c:data:`ao_num`
       * :c:data:`ao_two_e_integrals_in_map`

    Needed by:

    .. hlist::
       :columns: 3

       * :c:data:`mo_bi_ortho_coul_e_chemist`


.. c:var:: double ao_two_e_tc_tot


    File : :file:`total_tc_int.irp.f`

    .. code:: fortran

        double precision, allocatable	:: ao_two_e_tc_tot	(ao_num,ao_num,ao_num,ao_num)



    CHEMIST NOTATION IS USED

    ao_two_e_tc_tot(k,i,l,j) = (ki|V^TC(r_12)|lj)
                             = <lk| V^TC(r_12) |ji> where V^TC(r_12) is the total TC operator
                             = tc_grad_and_lapl_ao(k,i,l,j) + tc_grad_square_ao(k,i,l,j) + ao_two_e_coul(k,i,l,j)
    AND IF(var_tc):

    ao_two_e_tot(k,i,l,j) = (ki|V^TC(r_12) + [(V^TC)(r_12)]^\dagger|lj) / 2.0
                          = tc_grad_square_ao(k,i,l,j) + ao_two_e_coul(k,i,l,j)


    where:

    tc_grad_and_lapl_ao(k,i,l,j) = < k l | -1/2 \Delta_1 u(r1,r2) - \grad_1 u(r1,r2) . \grad_1 | ij >
                                 = -1/2 \int dr1 (phi_k(r1) \grad_r1 phi_i(r1) - phi_i(r1) \grad_r1 phi_k(r1)) . \int dr2      \grad_r1 u(r1,r2) \phi_l(r2) \phi_j(r2)
                                 =  1/2 \int dr1 (phi_k(r1) \grad_r1 phi_i(r1) - phi_i(r1) \grad_r1 phi_k(r1)) . \int dr2 (-1) \grad_r1 u(r1,r2) \phi_l(r2) \phi_j(r2)

    tc_grad_square_ao(k,i,l,j) = -1/2 <kl | |\grad_1 u(r1,r2)|^2 + |\grad_2 u(r1,r2)|^2 | ij>

    ao_two_e_coul(k,i,l,j) = < l k | 1/r12 | j i > = ( k i | 1/r12 | l j )


    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`ao_coef_normalized_ordered_transp`
       * :c:data:`ao_expo_ordered_transp`
       * :c:data:`ao_integrals_threshold`
       * :c:data:`ao_nucl`
       * :c:data:`ao_num`
       * :c:data:`ao_overlap_abs`
       * :c:data:`ao_power`
       * :c:data:`ao_prim_num`
       * :c:data:`ao_two_e_integral_schwartz`
       * :c:data:`ao_two_e_integral_schwartz_cgtos`
       * :c:data:`aos_grad_in_r_array_transp_bis`
       * :c:data:`aos_in_r_array_transp`
       * :c:data:`cholesky_ao_num`
       * :c:data:`cholesky_ao_transp`
       * :c:data:`env_square_grad`
       * :c:data:`env_type`
       * :c:data:`ezfio_filename`
       * :c:data:`final_grid_points`
       * :c:data:`int2_grad1_u12_ao`
       * :c:data:`int2_grad1_u12_square_ao`
       * :c:data:`int2_u2_env2`
       * :c:data:`is_periodic`
       * :c:data:`j1e_type`
       * :c:data:`j2e_type`
       * :c:data:`mpi_master`
       * :c:data:`n_points_final_grid`
       * :c:data:`read_ao_two_e_integrals`
       * :c:data:`read_tc_integ`
       * :c:data:`tc_integ_type`
       * :c:data:`tc_save_mem`
       * :c:data:`tc_save_mem_loops`
       * :c:data:`use_cgtos`
       * :c:data:`use_ipp`
       * :c:data:`use_libcint_effective`
       * :c:data:`use_only_lr`
       * :c:data:`var_tc`

    Needed by:

    .. hlist::
       :columns: 3

       * :c:data:`mo_bi_ortho_tc_two_e_chemist`


.. c:var:: double aos_grad_in_r_array_qmckl


    File : :file:`qmckl.irp.f`

    .. code:: fortran

        double precision, allocatable	:: aos_in_r_array_qmckl	(ao_num,n_points_final_grid)
        double precision, allocatable	:: aos_grad_in_r_array_qmckl	(ao_num,n_points_final_grid,3)
        double precision, allocatable	:: aos_lapl_in_r_array_qmckl	(ao_num,n_points_final_grid)


    AOS computed with qmckl

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`ao_num`
       * :c:data:`final_grid_points`
       * :c:data:`n_points_final_grid`
       * :c:data:`trexio_file`
       * :c:data:`trexio_filename`



.. c:var:: double aos_in_r_array_qmckl


    File : :file:`qmckl.irp.f`

    .. code:: fortran

        double precision, allocatable	:: aos_in_r_array_qmckl	(ao_num,n_points_final_grid)
        double precision, allocatable	:: aos_grad_in_r_array_qmckl	(ao_num,n_points_final_grid,3)
        double precision, allocatable	:: aos_lapl_in_r_array_qmckl	(ao_num,n_points_final_grid)


    AOS computed with qmckl

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`ao_num`
       * :c:data:`final_grid_points`
       * :c:data:`n_points_final_grid`
       * :c:data:`trexio_file`
       * :c:data:`trexio_filename`



.. c:var:: double aos_lapl_in_r_array_qmckl


    File : :file:`qmckl.irp.f`

    .. code:: fortran

        double precision, allocatable	:: aos_in_r_array_qmckl	(ao_num,n_points_final_grid)
        double precision, allocatable	:: aos_grad_in_r_array_qmckl	(ao_num,n_points_final_grid,3)
        double precision, allocatable	:: aos_lapl_in_r_array_qmckl	(ao_num,n_points_final_grid)


    AOS computed with qmckl

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`ao_num`
       * :c:data:`final_grid_points`
       * :c:data:`n_points_final_grid`
       * :c:data:`trexio_file`
       * :c:data:`trexio_filename`



.. c:var:: double c_ij_ab_jastrow


    File : :file:`jastrow_psi.irp.f`

    .. code:: fortran

        double precision, allocatable	:: c_ij_ab_jastrow	(mo_num,mo_num,elec_alpha_num,elec_beta_num)



    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`elec_alpha_num`
       * :c:data:`elec_beta_num`
       * :c:data:`ezfio_work_dir`
       * :c:data:`mo_num`



.. c:var:: double coef_fit_slat_gauss


    File : :file:`fit_slat_gauss.irp.f`

    .. code:: fortran

        double precision, allocatable	:: coef_fit_slat_gauss	(n_max_fit_slat)
        double precision, allocatable	:: expo_fit_slat_gauss	(n_max_fit_slat)


    fit the exp(-x) as

    \sum_{i = 1, n_max_fit_slat} coef_fit_slat_gauss(i) * exp(-expo_fit_slat_gauss(i) * x**2)

    The coefficient are taken from the program bassto.f

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`n_max_fit_slat`

    Needed by:

    .. hlist::
       :columns: 3

       * :c:data:`expo_gauss_1_erf_x`
       * :c:data:`expo_gauss_1_erf_x_2`
       * :c:data:`expo_gauss_j_mu_1_erf`
       * :c:data:`expo_gauss_j_mu_x`
       * :c:data:`expo_gauss_j_mu_x_2`


.. c:var:: double coef_gauss_1_erf_x


    File : :file:`fit_potential.irp.f`

    .. code:: fortran

        double precision, allocatable	:: expo_gauss_1_erf_x	(n_max_fit_slat)
        double precision, allocatable	:: coef_gauss_1_erf_x	(n_max_fit_slat)



    (1 - erf(mu*x)) = \sum_i coef_gauss_1_erf_x(i) * exp(-expo_gauss_1_erf_x(i) * x^2)

    This is based on a fit of (1 - erf(mu*x)) by exp(-alpha * x) exp(-beta*mu^2x^2)

    and the slater function exp(-alpha * x) is fitted with n_max_fit_slat gaussians

    See Appendix 2 of JCP 154, 084119 (2021)


    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`coef_fit_slat_gauss`
       * :c:data:`expos_slat_gauss_1_erf_x`
       * :c:data:`mu_erf`
       * :c:data:`n_max_fit_slat`



.. c:var:: double coef_gauss_1_erf_x_2


    File : :file:`fit_potential.irp.f`

    .. code:: fortran

        double precision, allocatable	:: expo_gauss_1_erf_x_2	(ng_fit_jast)
        double precision, allocatable	:: coef_gauss_1_erf_x_2	(ng_fit_jast)



    (1 - erf(mu*x))^2 = \sum_i coef_gauss_1_erf_x_2(i) * exp(-expo_gauss_1_erf_x_2(i) * x^2)

    This is based on a fit of (1 - erf(mu*x)) by exp(-alpha * x) exp(-beta*mu^2x^2)

    and the slater function exp(-alpha * x) is fitted with n_max_fit_slat gaussians


    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`coef_fit_slat_gauss`
       * :c:data:`expos_slat_gauss_1_erf_x`
       * :c:data:`mu_erf`
       * :c:data:`n_max_fit_slat`
       * :c:data:`ng_fit_jast`

    Needed by:

    .. hlist::
       :columns: 3

       * :c:data:`expo_gauss_eff_pot`
       * :c:data:`int2_grad1u2_grad2u2`
       * :c:data:`int2_grad1u2_grad2u2_env2`
       * :c:data:`int2_grad1u2_grad2u2_env2_test`
       * :c:data:`int2_grad1u2_grad2u2_env2_test_v`
       * :c:data:`ir2_mu_short_du2_0`


.. c:var:: double coef_gauss_eff_pot


    File : :file:`fit_potential.irp.f`

    .. code:: fortran

        double precision, allocatable	:: expo_gauss_eff_pot	(n_gauss_eff_pot)
        double precision, allocatable	:: coef_gauss_eff_pot	(n_gauss_eff_pot)



    Coefficients and exponents of the Fit on Gaussians of V(X) = -(1 - erf(mu*X))^2 + 1/(\sqrt(pi)mu) * exp(-(mu*X)^2)

    V(X) = \sum_{i=1,n_gauss_eff_pot} coef_gauss_eff_pot(i) * exp(-expo_gauss_eff_pot(i) * X^2)

    Relies on the fit proposed in Eqs A11-A20 in JCP 154, 084119 (2021)


    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`expo_gauss_1_erf_x_2`
       * :c:data:`mu_erf`
       * :c:data:`n_gauss_eff_pot`
       * :c:data:`ng_fit_jast`



.. c:var:: double coef_gauss_j_mu_1_erf


    File : :file:`fit_j.irp.f`

    .. code:: fortran

        double precision, allocatable	:: expo_gauss_j_mu_1_erf	(ng_fit_jast)
        double precision, allocatable	:: coef_gauss_j_mu_1_erf	(ng_fit_jast)



    J(mu,r12) x \frac{1 - erf(mu * r12)}{2} =

    - \frac{1}{4 \sqrt{\pi} \mu} \exp(-(alpha1 + alpha2) * mu * r12 - (beta1 + beta2) * mu^2 * r12^2)


    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`coef_fit_slat_gauss`
       * :c:data:`mu_erf`
       * :c:data:`n_max_fit_slat`
       * :c:data:`ng_fit_jast`

    Needed by:

    .. hlist::
       :columns: 3

       * :c:data:`int2_u_grad1u_env2`
       * :c:data:`int2_u_grad1u_env2_test`
       * :c:data:`int2_u_grad1u_x_env2`
       * :c:data:`int2_u_grad1u_x_env2_test`


.. c:var:: double coef_gauss_j_mu_x


    File : :file:`fit_j.irp.f`

    .. code:: fortran

        double precision, allocatable	:: expo_gauss_j_mu_x	(ng_fit_jast)
        double precision, allocatable	:: coef_gauss_j_mu_x	(ng_fit_jast)



    J(mu,r12) = 1/2 r12 * (1 - erf(mu*r12)) - 1/(2 sqrt(pi)*mu) exp(-(mu*r12)^2) is expressed as

    J(mu,r12) = 0.5/mu * F(r12*mu) where F(x) =  x * (1 - erf(x)) - 1/sqrt(pi) * exp(-x**2)

    F(x) is fitted by - 1/sqrt(pi) * exp(-alpha * x) exp(-beta * x^2) (see expo_j_xmu)

    The slater function exp(-alpha * x) is fitted with n_max_fit_slat gaussians

    See Appendix 2 of JCP 154, 084119 (2021)


    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`coef_fit_slat_gauss`
       * :c:data:`expo_j_xmu`
       * :c:data:`mu_erf`
       * :c:data:`n_max_fit_slat`
       * :c:data:`ng_fit_jast`

    Needed by:

    .. hlist::
       :columns: 3

       * :c:data:`v_ij_u_cst_mu_env_fit`
       * :c:data:`v_ij_u_cst_mu_env_test`


.. c:var:: double coef_gauss_j_mu_x_2


    File : :file:`fit_j.irp.f`

    .. code:: fortran

        double precision, allocatable	:: expo_gauss_j_mu_x_2	(ng_fit_jast)
        double precision, allocatable	:: coef_gauss_j_mu_x_2	(ng_fit_jast)



    J(mu,r12)^2 = 0.25/mu^2 F(r12*mu)^2

    F(x)^2 = 1/pi * exp(-2 * alpha * x) exp(-2 * beta * x^2)

    The slater function exp(-2 * alpha * x) is fitted with n_max_fit_slat gaussians

    See Appendix 2 of JCP 154, 084119 (2021)


    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`coef_fit_slat_gauss`
       * :c:data:`mu_erf`
       * :c:data:`n_max_fit_slat`
       * :c:data:`ng_fit_jast`

    Needed by:

    .. hlist::
       :columns: 3

       * :c:data:`int2_u2_env2`
       * :c:data:`int2_u2_env2_test`


.. c:var:: double coef_good_j_mu_1gauss


    File : :file:`fit_j.irp.f`

    .. code:: fortran

        double precision	:: expo_good_j_mu_1gauss
        double precision	:: coef_good_j_mu_1gauss



    exponent of Gaussian in order to obtain an upper bound of J(r12,mu)

    Can be used to scree integrals with J(r12,mu)


    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`expo_j_xmu_1gauss`
       * :c:data:`mu_erf`

    Needed by:

    .. hlist::
       :columns: 3

       * :c:data:`n_pts_grid_ao_prod`
       * :c:data:`v_ij_u_cst_mu_env_ng_1_test`


.. c:var:: double coef_j_xmu_1gauss


    File : :file:`fit_j.irp.f`

    .. code:: fortran

        double precision	:: expo_j_xmu_1gauss
        double precision	:: coef_j_xmu_1gauss


    Upper bound long range fit of F(x) = x * (1 - erf(x)) - 1/sqrt(pi) * exp(-x**2)

    with a single gaussian.

    Such a function can be used to screen integrals with F(x).

    Needed by:

    .. hlist::
       :columns: 3

       * :c:data:`expo_good_j_mu_1gauss`


.. c:var:: double coef_xyz_ao


    File : :file:`xyz_grad_xyz_ao_pol.irp.f`

    .. code:: fortran

        double precision, allocatable	:: coef_xyz_ao	(2,3,ao_num)
        integer, allocatable	:: power_xyz_ao	(2,3,ao_num)


    coefficient for the basis function :: (x * phi_i(r), y * phi_i(r), * z_phi(r))

    x * (x - A_x)^a_x = A_x (x - A_x)^a_x + 1 * (x - A_x)^{a_x+1}

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`ao_nucl`
       * :c:data:`ao_num`
       * :c:data:`ao_power`
       * :c:data:`nucl_coord`



.. c:var:: double d_dx_v_ij_erf_rk_cst_mu


    File : :file:`grad_related_ints.irp.f`

    .. code:: fortran

        double precision, allocatable	:: d_dx_v_ij_erf_rk_cst_mu	(n_points_final_grid,ao_num,ao_num,3)



    d_dx_v_ij_erf_rk_cst_mu_tmp(j,i,R,m) = int dr phi_j(r)) (erf(mu(R) |r - R|) - 1)/|r - R| d/dx (phi_i(r)

    with m == 1 -> d/dx , m == 2 -> d/dy , m == 3 -> d/dz


    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`ao_num`
       * :c:data:`d_dx_v_ij_erf_rk_cst_mu_tmp`
       * :c:data:`n_points_final_grid`



.. c:var:: double d_dx_v_ij_erf_rk_cst_mu_tmp


    File : :file:`grad_related_ints.irp.f`

    .. code:: fortran

        double precision, allocatable	:: d_dx_v_ij_erf_rk_cst_mu_tmp	(3,n_points_final_grid,ao_num,ao_num)


    d_dx_v_ij_erf_rk_cst_mu_tmp(m,R,j,i) = int dr phi_j(r)) (erf(mu(R) |r - R|) - 1)/|r - R| d/dx (phi_i(r)

    with m == 1 -> d/dx , m == 2 -> d/dy , m == 3 -> d/dz

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`ao_coef_normalized_ordered_transp`
       * :c:data:`ao_expo_ordered_transp`
       * :c:data:`ao_nucl`
       * :c:data:`ao_num`
       * :c:data:`ao_overlap_abs`
       * :c:data:`ao_power`
       * :c:data:`ao_prim_num`
       * :c:data:`final_grid_points`
       * :c:data:`mu_erf`
       * :c:data:`n_points_final_grid`
       * :c:data:`n_pt_max_integrals`
       * :c:data:`nucl_coord`

    Needed by:

    .. hlist::
       :columns: 3

       * :c:data:`d_dx_v_ij_erf_rk_cst_mu`


.. c:var:: double eff_2_e_from_3_e_aa


    File : :file:`slater_tc_opt_double.irp.f`

    .. code:: fortran

        double precision, allocatable	:: eff_2_e_from_3_e_aa	(mo_num,mo_num,mo_num,mo_num)


    eff_2_e_from_3_e_ab(p2,p1,h2,h1) = Effective Two-electron operator for alpha/alpha double excitations

    from contractionelec_alpha_num with HF density = a^{dagger}_p1_alpha a^{dagger}_p2_alpha a_h2_alpha a_h1_alpha

    WARNING :: to be coherent with the phase convention used in the Hamiltonian matrix elements, you must fulfill

    ||||    h2>h1, p2>p1   ||||

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`list_act`
       * :c:data:`mo_num`
       * :c:data:`n_act_orb`
       * :c:data:`n_int`
       * :c:data:`ref_bitmask`
       * :c:data:`three_e_5_idx_direct_bi_ort`
       * :c:data:`three_e_double_parrallel_spin_prov`



.. c:var:: double eff_2_e_from_3_e_ab


    File : :file:`slater_tc_opt_double.irp.f`

    .. code:: fortran

        double precision, allocatable	:: eff_2_e_from_3_e_ab	(mo_num,mo_num,mo_num,mo_num)


    eff_2_e_from_3_e_ab(p2,p1,h2,h1) = Effective Two-electron operator for alpha/beta double excitations

    from contraction with HF density = a^{dagger}_p1_alpha a^{dagger}_p2_beta a_h2_beta a_h1_alpha

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`list_act`
       * :c:data:`mo_num`
       * :c:data:`n_act_orb`
       * :c:data:`n_int`
       * :c:data:`ref_bitmask`
       * :c:data:`three_e_5_idx_direct_bi_ort`



.. c:var:: double eff_2_e_from_3_e_bb


    File : :file:`slater_tc_opt_double.irp.f`

    .. code:: fortran

        double precision, allocatable	:: eff_2_e_from_3_e_bb	(mo_num,mo_num,mo_num,mo_num)


    eff_2_e_from_3_e_ab(p2,p1,h2,h1) = Effective Two-electron operator for beta/beta double excitations

    from contractionelec_beta_num with HF density = a^{dagger}_p1_beta a^{dagger}_p2_beta a_h2_beta a_h1_beta

    WARNING :: to be coherent with the phase convention used in the Hamiltonian matrix elements, you must fulfill

    ||||    h2>h1, p2>p1   ||||

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`list_act`
       * :c:data:`mo_num`
       * :c:data:`n_act_orb`
       * :c:data:`n_int`
       * :c:data:`ref_bitmask`
       * :c:data:`three_e_5_idx_direct_bi_ort`
       * :c:data:`three_e_double_parrallel_spin_prov`



.. c:var:: double eigval_ht


    File : :file:`htilde_mat.irp.f`

    .. code:: fortran

        double precision, allocatable	:: h_non_hermit	(n_mat,n_mat)
        double precision, allocatable	:: h_non_hermit_transp	(n_mat,n_mat)
        double precision, allocatable	:: reigvec_ht	(n_mat,n_mat)
        double precision, allocatable	:: leigvec_ht	(n_mat,n_mat)
        double precision, allocatable	:: eigval_ht	(n_mat)
        integer	:: n_real_ht



    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`n_mat`



.. c:var:: double energy_1e_nol_hf


    File : :file:`no_dressing_energy.irp.f`

    .. code:: fortran

        double precision	:: energy_1e_nol_hf



    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`elec_alpha_num`
       * :c:data:`elec_beta_num`
       * :c:data:`mo_bi_ortho_tc_one_e`



.. c:var:: double energy_2e_nol_hf


    File : :file:`no_dressing_energy.irp.f`

    .. code:: fortran

        double precision	:: energy_2e_nol_hf



    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`elec_alpha_num`
       * :c:data:`elec_beta_num`
       * :c:data:`mo_bi_ortho_tc_two_e`



.. c:var:: double env_coef


    File : :file:`env_param.irp.f`

    .. code:: fortran

        double precision, allocatable	:: env_expo	(nucl_num)
        double precision, allocatable	:: env_coef	(nucl_num)



    parameters of the env of the 2e-Jastrow


    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`ezfio_filename`
       * :c:data:`mpi_master`
       * :c:data:`nucl_charge`
       * :c:data:`nucl_num`

    Needed by:

    .. hlist::
       :columns: 3

       * :c:data:`env_gauss_hermi`
       * :c:data:`env_gauss_hermii`
       * :c:data:`env_gauss_nonherm`
       * :c:data:`env_grad`
       * :c:data:`env_val`
       * :c:data:`grad1_u12_num`
       * :c:data:`list_env1s_coef`
       * :c:data:`list_env1s_square_coef`
       * :c:data:`v_ij_erf_rk_cst_mu_env`
       * :c:data:`v_ij_u_cst_mu_env_an`
       * :c:data:`v_ij_u_cst_mu_env_an_old`
       * :c:data:`v_ij_u_cst_mu_env_fit`


.. c:var:: double env_expo


    File : :file:`env_param.irp.f`

    .. code:: fortran

        double precision, allocatable	:: env_expo	(nucl_num)
        double precision, allocatable	:: env_coef	(nucl_num)



    parameters of the env of the 2e-Jastrow


    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`ezfio_filename`
       * :c:data:`mpi_master`
       * :c:data:`nucl_charge`
       * :c:data:`nucl_num`

    Needed by:

    .. hlist::
       :columns: 3

       * :c:data:`env_gauss_hermi`
       * :c:data:`env_gauss_hermii`
       * :c:data:`env_gauss_nonherm`
       * :c:data:`env_grad`
       * :c:data:`env_val`
       * :c:data:`grad1_u12_num`
       * :c:data:`list_env1s_coef`
       * :c:data:`list_env1s_square_coef`
       * :c:data:`v_ij_erf_rk_cst_mu_env`
       * :c:data:`v_ij_u_cst_mu_env_an`
       * :c:data:`v_ij_u_cst_mu_env_an_old`
       * :c:data:`v_ij_u_cst_mu_env_fit`


.. c:var:: double env_gauss_hermi


    File : :file:`one_e_1bgauss_lap.irp.f`

    .. code:: fortran

        double precision, allocatable	:: env_gauss_hermi	(ao_num,ao_num)



    :math:`\langle \chi_A | -0.5 \Delta \tau_{env} | \chi_B \rangle`


    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`ao_coef_normalized_ordered_transp`
       * :c:data:`ao_expo_ordered_transp`
       * :c:data:`ao_nucl`
       * :c:data:`ao_num`
       * :c:data:`ao_power`
       * :c:data:`ao_prim_num`
       * :c:data:`env_expo`
       * :c:data:`nucl_coord`
       * :c:data:`nucl_num`



.. c:var:: double env_gauss_hermii


    File : :file:`one_e_1bgauss_grad2.irp.f`

    .. code:: fortran

        double precision, allocatable	:: env_gauss_hermii	(ao_num,ao_num)



    :math:`\langle \chi_A | -0.5 \grad \tau_{env} \cdot \grad \tau_{env} | \chi_B \rangle`


    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`ao_coef_normalized_ordered_transp`
       * :c:data:`ao_expo_ordered_transp`
       * :c:data:`ao_nucl`
       * :c:data:`ao_num`
       * :c:data:`ao_power`
       * :c:data:`ao_prim_num`
       * :c:data:`env_expo`
       * :c:data:`nucl_coord`
       * :c:data:`nucl_num`



.. c:var:: double env_gauss_nonherm


    File : :file:`one_e_1bgauss_nonherm.irp.f`

    .. code:: fortran

        double precision, allocatable	:: env_gauss_nonherm	(ao_num,ao_num)



    env_gauss_nonherm(i,j) = \langle \chi_j | - grad \tau_{env} \cdot grad | \chi_i \rangle


    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`ao_coef_normalized_ordered_transp`
       * :c:data:`ao_expo_ordered_transp`
       * :c:data:`ao_nucl`
       * :c:data:`ao_num`
       * :c:data:`ao_power`
       * :c:data:`ao_prim_num`
       * :c:data:`env_expo`
       * :c:data:`nucl_coord`
       * :c:data:`nucl_num`



.. c:var:: double env_grad


    File : :file:`j12_nucl_utils.irp.f`

    .. code:: fortran

        double precision, allocatable	:: env_grad	(3,n_points_final_grid)



    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`env_expo`
       * :c:data:`env_type`
       * :c:data:`final_grid_points`
       * :c:data:`list_env1s`
       * :c:data:`list_env1s_size`
       * :c:data:`n_points_final_grid`
       * :c:data:`nucl_coord`
       * :c:data:`nucl_num`

    Needed by:

    .. hlist::
       :columns: 3

       * :c:data:`int2_grad1_u12_ao_test`
       * :c:data:`int2_grad1_u12_square_ao`
       * :c:data:`int2_grad1_u2e_ao`
       * :c:data:`u12_grad1_u12_env_grad1_env`
       * :c:data:`u12_grad1_u12_env_grad1_env_test`
       * :c:data:`u12sq_envsq`
       * :c:data:`u12sq_envsq_test`


.. c:var:: double env_square_grad


    File : :file:`j12_nucl_utils.irp.f`

    .. code:: fortran

        double precision, allocatable	:: env_square_grad	(n_points_final_grid,3)
        double precision, allocatable	:: env_square_lapl	(n_points_final_grid)



    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`env_type`
       * :c:data:`final_grid_points`
       * :c:data:`list_env1s_square_coef`
       * :c:data:`list_env1s_square_coef`
       * :c:data:`list_env1s_square_coef`
       * :c:data:`list_env1s_square_size`
       * :c:data:`n_points_final_grid`

    Needed by:

    .. hlist::
       :columns: 3

       * :c:data:`ao_two_e_tc_tot`
       * :c:data:`tc_grad_square_ao_new`


.. c:var:: double env_square_lapl


    File : :file:`j12_nucl_utils.irp.f`

    .. code:: fortran

        double precision, allocatable	:: env_square_grad	(n_points_final_grid,3)
        double precision, allocatable	:: env_square_lapl	(n_points_final_grid)



    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`env_type`
       * :c:data:`final_grid_points`
       * :c:data:`list_env1s_square_coef`
       * :c:data:`list_env1s_square_coef`
       * :c:data:`list_env1s_square_coef`
       * :c:data:`list_env1s_square_size`
       * :c:data:`n_points_final_grid`

    Needed by:

    .. hlist::
       :columns: 3

       * :c:data:`ao_two_e_tc_tot`
       * :c:data:`tc_grad_square_ao_new`


.. c:var:: double env_val


    File : :file:`j12_nucl_utils.irp.f`

    .. code:: fortran

        double precision, allocatable	:: env_val	(n_points_final_grid)



    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`env_expo`
       * :c:data:`env_type`
       * :c:data:`final_grid_points`
       * :c:data:`n_points_final_grid`
       * :c:data:`nucl_coord`
       * :c:data:`nucl_num`

    Needed by:

    .. hlist::
       :columns: 3

       * :c:data:`grad12_j12`
       * :c:data:`grad12_j12_test`
       * :c:data:`int2_grad1_u12_ao_test`
       * :c:data:`int2_grad1_u12_square_ao`
       * :c:data:`int2_grad1_u2e_ao`
       * :c:data:`int2_u2e_ao`
       * :c:data:`u12_grad1_u12_env_grad1_env`
       * :c:data:`u12_grad1_u12_env_grad1_env_test`


.. c:var:: double expo_erfc_gauss


    File : :file:`fit_j.irp.f`

    .. code:: fortran

        double precision	:: expo_erfc_gauss



    Needed by:

    .. hlist::
       :columns: 3

       * :c:data:`expo_erfc_mu_gauss`


.. c:var:: double expo_erfc_mu_gauss


    File : :file:`fit_j.irp.f`

    .. code:: fortran

        double precision	:: expo_erfc_mu_gauss



    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`expo_erfc_gauss`
       * :c:data:`mu_erf`

    Needed by:

    .. hlist::
       :columns: 3

       * :c:data:`x_v_ij_erf_rk_cst_mu_env_test`


.. c:var:: double expo_fit_slat_gauss


    File : :file:`fit_slat_gauss.irp.f`

    .. code:: fortran

        double precision, allocatable	:: coef_fit_slat_gauss	(n_max_fit_slat)
        double precision, allocatable	:: expo_fit_slat_gauss	(n_max_fit_slat)


    fit the exp(-x) as

    \sum_{i = 1, n_max_fit_slat} coef_fit_slat_gauss(i) * exp(-expo_fit_slat_gauss(i) * x**2)

    The coefficient are taken from the program bassto.f

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`n_max_fit_slat`

    Needed by:

    .. hlist::
       :columns: 3

       * :c:data:`expo_gauss_1_erf_x`
       * :c:data:`expo_gauss_1_erf_x_2`
       * :c:data:`expo_gauss_j_mu_1_erf`
       * :c:data:`expo_gauss_j_mu_x`
       * :c:data:`expo_gauss_j_mu_x_2`


.. c:var:: double expo_gauss_1_erf_x


    File : :file:`fit_potential.irp.f`

    .. code:: fortran

        double precision, allocatable	:: expo_gauss_1_erf_x	(n_max_fit_slat)
        double precision, allocatable	:: coef_gauss_1_erf_x	(n_max_fit_slat)



    (1 - erf(mu*x)) = \sum_i coef_gauss_1_erf_x(i) * exp(-expo_gauss_1_erf_x(i) * x^2)

    This is based on a fit of (1 - erf(mu*x)) by exp(-alpha * x) exp(-beta*mu^2x^2)

    and the slater function exp(-alpha * x) is fitted with n_max_fit_slat gaussians

    See Appendix 2 of JCP 154, 084119 (2021)


    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`coef_fit_slat_gauss`
       * :c:data:`expos_slat_gauss_1_erf_x`
       * :c:data:`mu_erf`
       * :c:data:`n_max_fit_slat`



.. c:var:: double expo_gauss_1_erf_x_2


    File : :file:`fit_potential.irp.f`

    .. code:: fortran

        double precision, allocatable	:: expo_gauss_1_erf_x_2	(ng_fit_jast)
        double precision, allocatable	:: coef_gauss_1_erf_x_2	(ng_fit_jast)



    (1 - erf(mu*x))^2 = \sum_i coef_gauss_1_erf_x_2(i) * exp(-expo_gauss_1_erf_x_2(i) * x^2)

    This is based on a fit of (1 - erf(mu*x)) by exp(-alpha * x) exp(-beta*mu^2x^2)

    and the slater function exp(-alpha * x) is fitted with n_max_fit_slat gaussians


    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`coef_fit_slat_gauss`
       * :c:data:`expos_slat_gauss_1_erf_x`
       * :c:data:`mu_erf`
       * :c:data:`n_max_fit_slat`
       * :c:data:`ng_fit_jast`

    Needed by:

    .. hlist::
       :columns: 3

       * :c:data:`expo_gauss_eff_pot`
       * :c:data:`int2_grad1u2_grad2u2`
       * :c:data:`int2_grad1u2_grad2u2_env2`
       * :c:data:`int2_grad1u2_grad2u2_env2_test`
       * :c:data:`int2_grad1u2_grad2u2_env2_test_v`
       * :c:data:`ir2_mu_short_du2_0`


.. c:var:: double expo_gauss_eff_pot


    File : :file:`fit_potential.irp.f`

    .. code:: fortran

        double precision, allocatable	:: expo_gauss_eff_pot	(n_gauss_eff_pot)
        double precision, allocatable	:: coef_gauss_eff_pot	(n_gauss_eff_pot)



    Coefficients and exponents of the Fit on Gaussians of V(X) = -(1 - erf(mu*X))^2 + 1/(\sqrt(pi)mu) * exp(-(mu*X)^2)

    V(X) = \sum_{i=1,n_gauss_eff_pot} coef_gauss_eff_pot(i) * exp(-expo_gauss_eff_pot(i) * X^2)

    Relies on the fit proposed in Eqs A11-A20 in JCP 154, 084119 (2021)


    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`expo_gauss_1_erf_x_2`
       * :c:data:`mu_erf`
       * :c:data:`n_gauss_eff_pot`
       * :c:data:`ng_fit_jast`



.. c:var:: double expo_gauss_j_mu_1_erf


    File : :file:`fit_j.irp.f`

    .. code:: fortran

        double precision, allocatable	:: expo_gauss_j_mu_1_erf	(ng_fit_jast)
        double precision, allocatable	:: coef_gauss_j_mu_1_erf	(ng_fit_jast)



    J(mu,r12) x \frac{1 - erf(mu * r12)}{2} =

    - \frac{1}{4 \sqrt{\pi} \mu} \exp(-(alpha1 + alpha2) * mu * r12 - (beta1 + beta2) * mu^2 * r12^2)


    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`coef_fit_slat_gauss`
       * :c:data:`mu_erf`
       * :c:data:`n_max_fit_slat`
       * :c:data:`ng_fit_jast`

    Needed by:

    .. hlist::
       :columns: 3

       * :c:data:`int2_u_grad1u_env2`
       * :c:data:`int2_u_grad1u_env2_test`
       * :c:data:`int2_u_grad1u_x_env2`
       * :c:data:`int2_u_grad1u_x_env2_test`


.. c:var:: double expo_gauss_j_mu_x


    File : :file:`fit_j.irp.f`

    .. code:: fortran

        double precision, allocatable	:: expo_gauss_j_mu_x	(ng_fit_jast)
        double precision, allocatable	:: coef_gauss_j_mu_x	(ng_fit_jast)



    J(mu,r12) = 1/2 r12 * (1 - erf(mu*r12)) - 1/(2 sqrt(pi)*mu) exp(-(mu*r12)^2) is expressed as

    J(mu,r12) = 0.5/mu * F(r12*mu) where F(x) =  x * (1 - erf(x)) - 1/sqrt(pi) * exp(-x**2)

    F(x) is fitted by - 1/sqrt(pi) * exp(-alpha * x) exp(-beta * x^2) (see expo_j_xmu)

    The slater function exp(-alpha * x) is fitted with n_max_fit_slat gaussians

    See Appendix 2 of JCP 154, 084119 (2021)


    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`coef_fit_slat_gauss`
       * :c:data:`expo_j_xmu`
       * :c:data:`mu_erf`
       * :c:data:`n_max_fit_slat`
       * :c:data:`ng_fit_jast`

    Needed by:

    .. hlist::
       :columns: 3

       * :c:data:`v_ij_u_cst_mu_env_fit`
       * :c:data:`v_ij_u_cst_mu_env_test`


.. c:var:: double expo_gauss_j_mu_x_2


    File : :file:`fit_j.irp.f`

    .. code:: fortran

        double precision, allocatable	:: expo_gauss_j_mu_x_2	(ng_fit_jast)
        double precision, allocatable	:: coef_gauss_j_mu_x_2	(ng_fit_jast)



    J(mu,r12)^2 = 0.25/mu^2 F(r12*mu)^2

    F(x)^2 = 1/pi * exp(-2 * alpha * x) exp(-2 * beta * x^2)

    The slater function exp(-2 * alpha * x) is fitted with n_max_fit_slat gaussians

    See Appendix 2 of JCP 154, 084119 (2021)


    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`coef_fit_slat_gauss`
       * :c:data:`mu_erf`
       * :c:data:`n_max_fit_slat`
       * :c:data:`ng_fit_jast`

    Needed by:

    .. hlist::
       :columns: 3

       * :c:data:`int2_u2_env2`
       * :c:data:`int2_u2_env2_test`


.. c:var:: double expo_good_j_mu_1gauss


    File : :file:`fit_j.irp.f`

    .. code:: fortran

        double precision	:: expo_good_j_mu_1gauss
        double precision	:: coef_good_j_mu_1gauss



    exponent of Gaussian in order to obtain an upper bound of J(r12,mu)

    Can be used to scree integrals with J(r12,mu)


    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`expo_j_xmu_1gauss`
       * :c:data:`mu_erf`

    Needed by:

    .. hlist::
       :columns: 3

       * :c:data:`n_pts_grid_ao_prod`
       * :c:data:`v_ij_u_cst_mu_env_ng_1_test`


.. c:var:: double expo_j_xmu


    File : :file:`fit_j.irp.f`

    .. code:: fortran

        double precision, allocatable	:: expo_j_xmu	(n_fit_1_erf_x)


    F(x) = x * (1 - erf(x)) - 1/sqrt(pi) * exp(-x**2) is fitted with a gaussian and a Slater

         \approx - 1/sqrt(pi) * exp(-alpha * x ) exp(-beta * x**2)

    where alpha = expo_j_xmu(1) and beta = expo_j_xmu(2)

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`n_fit_1_erf_x`

    Needed by:

    .. hlist::
       :columns: 3

       * :c:data:`expo_gauss_j_mu_x`


.. c:var:: double expo_j_xmu_1gauss


    File : :file:`fit_j.irp.f`

    .. code:: fortran

        double precision	:: expo_j_xmu_1gauss
        double precision	:: coef_j_xmu_1gauss


    Upper bound long range fit of F(x) = x * (1 - erf(x)) - 1/sqrt(pi) * exp(-x**2)

    with a single gaussian.

    Such a function can be used to screen integrals with F(x).

    Needed by:

    .. hlist::
       :columns: 3

       * :c:data:`expo_good_j_mu_1gauss`


.. c:var:: double expos_slat_gauss_1_erf_x


    File : :file:`fit_potential.irp.f`

    .. code:: fortran

        double precision, allocatable	:: expos_slat_gauss_1_erf_x	(n_fit_1_erf_x)



    1 - erf(mu*x) is fitted with a Slater and gaussian as in Eq.A15 of  JCP 154, 084119 (2021)

    1 - erf(mu*x) = e^{-expos_slat_gauss_1_erf_x(1) * mu *x} * e^{-expos_slat_gauss_1_erf_x(2) * mu^2 * x^2}


    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`n_fit_1_erf_x`

    Needed by:

    .. hlist::
       :columns: 3

       * :c:data:`expo_gauss_1_erf_x`
       * :c:data:`expo_gauss_1_erf_x_2`


.. c:var:: double fock_a_tmp1_bi_ortho


    File : :file:`fock_three_bi_ortho.irp.f`

    .. code:: fortran

        double precision, allocatable	:: fock_a_tmp1_bi_ortho	(mo_num,mo_num)



    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`elec_alpha_num`
       * :c:data:`elec_beta_num`
       * :c:data:`final_grid_points`
       * :c:data:`int2_grad1_u12_bimo_t`
       * :c:data:`mo_l_coef`
       * :c:data:`mo_num`
       * :c:data:`mo_r_coef`
       * :c:data:`mos_l_in_r_array_transp`
       * :c:data:`n_points_final_grid`

    Needed by:

    .. hlist::
       :columns: 3

       * :c:data:`fock_a_tot_3e_bi_orth`


.. c:var:: double fock_a_tmp2_bi_ortho


    File : :file:`fock_three_bi_ortho.irp.f`

    .. code:: fortran

        double precision, allocatable	:: fock_a_tmp2_bi_ortho	(mo_num,mo_num)



    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`elec_alpha_num`
       * :c:data:`elec_beta_num`
       * :c:data:`mo_l_coef`
       * :c:data:`mo_num`
       * :c:data:`mo_r_coef`

    Needed by:

    .. hlist::
       :columns: 3

       * :c:data:`fock_a_tot_3e_bi_orth`


.. c:var:: double fock_a_tot_3e_bi_orth


    File : :file:`fock_three_bi_ortho.irp.f`

    .. code:: fortran

        double precision, allocatable	:: fock_a_tot_3e_bi_orth	(mo_num,mo_num)



    Alpha part of the Fock matrix from three-electron terms

    WARNING :: non hermitian if bi-ortho MOS used

    This calculation becomes the dominant part one the integrals are provided


    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`fock_a_tmp1_bi_ortho`
       * :c:data:`fock_a_tmp2_bi_ortho`
       * :c:data:`fock_cs_3e_bi_orth`
       * :c:data:`mo_l_coef`
       * :c:data:`mo_num`
       * :c:data:`mo_r_coef`



.. c:var:: double fock_b_tmp1_bi_ortho


    File : :file:`fock_three_bi_ortho.irp.f`

    .. code:: fortran

        double precision, allocatable	:: fock_b_tmp1_bi_ortho	(mo_num,mo_num)



    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`elec_alpha_num`
       * :c:data:`elec_beta_num`
       * :c:data:`final_grid_points`
       * :c:data:`int2_grad1_u12_bimo_t`
       * :c:data:`mo_l_coef`
       * :c:data:`mo_num`
       * :c:data:`mo_r_coef`
       * :c:data:`mos_l_in_r_array_transp`
       * :c:data:`n_points_final_grid`

    Needed by:

    .. hlist::
       :columns: 3

       * :c:data:`fock_b_tot_3e_bi_orth`


.. c:var:: double fock_b_tmp2_bi_ortho


    File : :file:`fock_three_bi_ortho.irp.f`

    .. code:: fortran

        double precision, allocatable	:: fock_b_tmp2_bi_ortho	(mo_num,mo_num)



    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`elec_alpha_num`
       * :c:data:`elec_beta_num`
       * :c:data:`mo_l_coef`
       * :c:data:`mo_num`
       * :c:data:`mo_r_coef`

    Needed by:

    .. hlist::
       :columns: 3

       * :c:data:`fock_b_tot_3e_bi_orth`


.. c:var:: double fock_b_tot_3e_bi_orth


    File : :file:`fock_three_bi_ortho.irp.f`

    .. code:: fortran

        double precision, allocatable	:: fock_b_tot_3e_bi_orth	(mo_num,mo_num)



    Beta part of the Fock matrix from three-electron terms

    WARNING :: non hermitian if bi-ortho MOS used

    This calculation becomes the dominant part one the integrals are provided


    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`fock_b_tmp1_bi_ortho`
       * :c:data:`fock_b_tmp2_bi_ortho`
       * :c:data:`fock_cs_3e_bi_orth`
       * :c:data:`mo_l_coef`
       * :c:data:`mo_num`
       * :c:data:`mo_r_coef`



.. c:var:: double fock_cs_3e_bi_orth


    File : :file:`fock_three_bi_ortho.irp.f`

    .. code:: fortran

        double precision, allocatable	:: fock_cs_3e_bi_orth	(mo_num,mo_num)



    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`elec_beta_num`
       * :c:data:`final_grid_points`
       * :c:data:`int2_grad1_u12_bimo_t`
       * :c:data:`mo_l_coef`
       * :c:data:`mo_num`
       * :c:data:`mo_r_coef`
       * :c:data:`mos_l_in_r_array_transp`
       * :c:data:`n_points_final_grid`

    Needed by:

    .. hlist::
       :columns: 3

       * :c:data:`fock_a_tot_3e_bi_orth`
       * :c:data:`fock_b_tot_3e_bi_orth`


.. c:var:: double fock_op_2_e_tc_closed_shell


    File : :file:`slater_tc_opt_single.irp.f`

    .. code:: fortran

        double precision, allocatable	:: fock_op_2_e_tc_closed_shell	(mo_num,mo_num)


    Closed-shell part of the Fock operator for the TC operator

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`full_ijkl_bitmask`
       * :c:data:`mo_num`
       * :c:data:`n_int`
       * :c:data:`ref_closed_shell_bitmask`
       * :c:data:`tc_2e_3idx_coulomb_integrals`



.. c:var:: double grad12_j12


    File : :file:`grad_squared.irp.f`

    .. code:: fortran

        double precision, allocatable	:: grad12_j12	(ao_num,ao_num,n_points_final_grid)



    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`ao_num`
       * :c:data:`env_val`
       * :c:data:`int2_grad1u2_grad2u2_env2`
       * :c:data:`n_points_final_grid`

    Needed by:

    .. hlist::
       :columns: 3

       * :c:data:`int2_grad1_u12_square_ao`


.. c:var:: double grad12_j12_test


    File : :file:`grad_squared_manu.irp.f`

    .. code:: fortran

        double precision, allocatable	:: grad12_j12_test	(ao_num,ao_num,n_points_final_grid)



    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`ao_num`
       * :c:data:`env_type`
       * :c:data:`env_val`
       * :c:data:`int2_grad1u2_grad2u2_env2_test`
       * :c:data:`j2e_type`
       * :c:data:`n_points_final_grid`

    Needed by:

    .. hlist::
       :columns: 3

       * :c:data:`tc_grad_square_ao_test`
       * :c:data:`tc_grad_square_ao_test_ref`


.. c:var:: double grad1_u12_num


    File : :file:`jast_deriv.irp.f`

    .. code:: fortran

        double precision, allocatable	:: grad1_u12_num	(n_points_extra_final_grid,n_points_final_grid,3)
        double precision, allocatable	:: grad1_u12_squared_num	(n_points_extra_final_grid,n_points_final_grid)




    grad_1 u(r1,r2)
    numerical integration over r1 & r2


    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`elec_num`
       * :c:data:`env_expo`
       * :c:data:`env_type`
       * :c:data:`final_grid_points`
       * :c:data:`final_grid_points_extra`
       * :c:data:`j2e_type`
       * :c:data:`list_env1s`
       * :c:data:`list_env1s_size`
       * :c:data:`mu_erf`
       * :c:data:`n_points_extra_final_grid`
       * :c:data:`n_points_final_grid`
       * :c:data:`nucl_coord`
       * :c:data:`nucl_num`
       * :c:data:`qmckl_ctx_jastrow`

    Needed by:

    .. hlist::
       :columns: 3

       * :c:data:`int2_grad1_u12_ao_num_1shot`


.. c:var:: double grad1_u12_squared_num


    File : :file:`jast_deriv.irp.f`

    .. code:: fortran

        double precision, allocatable	:: grad1_u12_num	(n_points_extra_final_grid,n_points_final_grid,3)
        double precision, allocatable	:: grad1_u12_squared_num	(n_points_extra_final_grid,n_points_final_grid)




    grad_1 u(r1,r2)
    numerical integration over r1 & r2


    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`elec_num`
       * :c:data:`env_expo`
       * :c:data:`env_type`
       * :c:data:`final_grid_points`
       * :c:data:`final_grid_points_extra`
       * :c:data:`j2e_type`
       * :c:data:`list_env1s`
       * :c:data:`list_env1s_size`
       * :c:data:`mu_erf`
       * :c:data:`n_points_extra_final_grid`
       * :c:data:`n_points_final_grid`
       * :c:data:`nucl_coord`
       * :c:data:`nucl_num`
       * :c:data:`qmckl_ctx_jastrow`

    Needed by:

    .. hlist::
       :columns: 3

       * :c:data:`int2_grad1_u12_ao_num_1shot`


.. c:var:: double h_non_hermit


    File : :file:`htilde_mat.irp.f`

    .. code:: fortran

        double precision, allocatable	:: h_non_hermit	(n_mat,n_mat)
        double precision, allocatable	:: h_non_hermit_transp	(n_mat,n_mat)
        double precision, allocatable	:: reigvec_ht	(n_mat,n_mat)
        double precision, allocatable	:: leigvec_ht	(n_mat,n_mat)
        double precision, allocatable	:: eigval_ht	(n_mat)
        integer	:: n_real_ht



    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`n_mat`



.. c:var:: double h_non_hermit_transp


    File : :file:`htilde_mat.irp.f`

    .. code:: fortran

        double precision, allocatable	:: h_non_hermit	(n_mat,n_mat)
        double precision, allocatable	:: h_non_hermit_transp	(n_mat,n_mat)
        double precision, allocatable	:: reigvec_ht	(n_mat,n_mat)
        double precision, allocatable	:: leigvec_ht	(n_mat,n_mat)
        double precision, allocatable	:: eigval_ht	(n_mat)
        integer	:: n_real_ht



    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`n_mat`



.. c:var:: double htilde_matrix_elmt_bi_ortho


    File : :file:`tc_hmat.irp.f`

    .. code:: fortran

        double precision, allocatable	:: htilde_matrix_elmt_bi_ortho	(N_det,N_det)



    htilde_matrix_elmt_bi_ortho(j,i) = <J| H^tilde |I>

    WARNING !!!!!!!!! IT IS NOT HERMITIAN !!!!!!!!!


    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`double_normal_ord`
       * :c:data:`mo_bi_ortho_tc_one_e`
       * :c:data:`mo_bi_ortho_tc_two_e`
       * :c:data:`n_det`
       * :c:data:`n_int`
       * :c:data:`nol_0e`
       * :c:data:`nol_standard`
       * :c:data:`normal_two_body_bi_orth`
       * :c:data:`psi_det`
       * :c:data:`pure_three_body_h_tc`
       * :c:data:`three_body_h_tc`
       * :c:data:`three_body_ints_bi_ort`
       * :c:data:`three_e_3_idx_cycle_1_bi_ort`
       * :c:data:`three_e_3_idx_cycle_2_bi_ort`
       * :c:data:`three_e_3_idx_direct_bi_ort`
       * :c:data:`three_e_3_idx_exch12_bi_ort`
       * :c:data:`three_e_3_idx_exch13_bi_ort`
       * :c:data:`three_e_3_idx_exch23_bi_ort`
       * :c:data:`three_e_3_idx_term`
       * :c:data:`three_e_4_idx_direct_bi_ort`
       * :c:data:`three_e_4_idx_direct_bi_ort`
       * :c:data:`three_e_4_idx_direct_bi_ort`
       * :c:data:`three_e_4_idx_direct_bi_ort`
       * :c:data:`three_e_4_idx_term`
       * :c:data:`three_e_5_idx_direct_bi_ort`
       * :c:data:`three_e_5_idx_term`

    Needed by:

    .. hlist::
       :columns: 3

       * :c:data:`htilde_matrix_elmt_bi_ortho_tranp`


.. c:var:: double htilde_matrix_elmt_bi_ortho_tranp


    File : :file:`tc_hmat.irp.f`

    .. code:: fortran

        double precision, allocatable	:: htilde_matrix_elmt_bi_ortho_tranp	(N_det,N_det)



    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`htilde_matrix_elmt_bi_ortho`
       * :c:data:`n_det`



.. c:var:: double int2_grad1_u12_ao


    File : :file:`tc_integ.irp.f`

    .. code:: fortran

        double precision, allocatable	:: int2_grad1_u12_ao	(ao_num,ao_num,n_points_final_grid,3)



    int2_grad1_u12_ao(i,j,ipoint,:) = \int dr2 [\grad_r1 J(r1,r2)] \phi_i(r2) \phi_j(r2)

    where r1 = r(ipoint)


    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`ao_num`
       * :c:data:`ao_overlap`
       * :c:data:`elec_num`
       * :c:data:`env_type`
       * :c:data:`ezfio_filename`
       * :c:data:`int2_grad1_u12_ao_num`
       * :c:data:`int2_grad1_u12_ao_num_1shot`
       * :c:data:`int2_grad1_u12_square_ao`
       * :c:data:`int2_grad1_u2e_ao`
       * :c:data:`j1e_gradx`
       * :c:data:`j1e_gradx`
       * :c:data:`j1e_gradx`
       * :c:data:`j1e_type`
       * :c:data:`j2e_type`
       * :c:data:`mpi_master`
       * :c:data:`n_points_final_grid`
       * :c:data:`read_tc_integ`
       * :c:data:`tc_integ_num_seq`
       * :c:data:`tc_integ_type`

    Needed by:

    .. hlist::
       :columns: 3

       * :c:data:`ao_two_e_tc_tot`
       * :c:data:`int2_grad1_u12_ao_t`
       * :c:data:`int2_grad1_u12_ao_transp`
       * :c:data:`int2_grad1_u12_bimo_t`
       * :c:data:`tc_grad_and_lapl_ao_new`


.. c:var:: double int2_grad1_u12_ao_num


    File : :file:`tc_integ_num.irp.f`

    .. code:: fortran

        double precision, allocatable	:: int2_grad1_u12_ao_num	(ao_num,ao_num,n_points_final_grid,3)
        double precision, allocatable	:: int2_grad1_u12_square_ao_num	(ao_num,ao_num,n_points_final_grid)



    int2_grad1_u12_ao_num(i,j,ipoint,:) = \int dr2 [\grad_r1 J(r1,r2)] \phi_i(r2) \phi_j(r2)

    int2_grad1_u12_square_ao_num = -(1/2) x int dr2 chi_l(r2) chi_j(r2) [grad_1 u(r1,r2)]^2


    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`a_boys`
       * :c:data:`ao_num`
       * :c:data:`aos_in_r_array_extra`
       * :c:data:`aos_in_r_array_extra_transp`
       * :c:data:`elec_num`
       * :c:data:`env_type`
       * :c:data:`final_grid_points`
       * :c:data:`final_grid_points_extra`
       * :c:data:`final_grid_points_extra`
       * :c:data:`j1e_gradx`
       * :c:data:`j1e_gradx`
       * :c:data:`j1e_gradx`
       * :c:data:`j1e_type`
       * :c:data:`j2e_type`
       * :c:data:`jbh_ee`
       * :c:data:`jbh_ee`
       * :c:data:`jbh_ee`
       * :c:data:`jbh_ee`
       * :c:data:`jbh_ee`
       * :c:data:`jbh_ee`
       * :c:data:`jbh_size`
       * :c:data:`mpi_master`
       * :c:data:`mu_erf`
       * :c:data:`n_points_extra_final_grid`
       * :c:data:`n_points_final_grid`
       * :c:data:`nu_erf`
       * :c:data:`qmckl_ctx_jastrow`
       * :c:data:`qp_max_mem`

    Needed by:

    .. hlist::
       :columns: 3

       * :c:data:`int2_grad1_u12_ao`
       * :c:data:`int2_grad1_u12_square_ao`


.. c:var:: double int2_grad1_u12_ao_num_1shot


    File : :file:`tc_integ_num.irp.f`

    .. code:: fortran

        double precision, allocatable	:: int2_grad1_u12_ao_num_1shot	(ao_num,ao_num,n_points_final_grid,3)
        double precision, allocatable	:: int2_grad1_u12_square_ao_num_1shot	(ao_num,ao_num,n_points_final_grid)



    int2_grad1_u12_ao_num_1shot(i,j,ipoint,:) = \int dr2 [\grad_r1 J(r1,r2)] \phi_i(r2) \phi_j(r2)

    int2_grad1_u12_square_ao_num_1shot = -(1/2) x int dr2 chi_l(r2) chi_j(r2) [grad_1 u(r1,r2)]^2


    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`ao_num`
       * :c:data:`aos_in_r_array_extra`
       * :c:data:`aos_in_r_array_extra_transp`
       * :c:data:`final_grid_points_extra`
       * :c:data:`final_grid_points_extra`
       * :c:data:`grad1_u12_num`
       * :c:data:`grad1_u12_num`
       * :c:data:`n_points_extra_final_grid`
       * :c:data:`n_points_final_grid`

    Needed by:

    .. hlist::
       :columns: 3

       * :c:data:`int2_grad1_u12_ao`
       * :c:data:`int2_grad1_u12_square_ao`


.. c:var:: double int2_grad1_u12_ao_t


    File : :file:`semi_num_ints_mo_old.irp.f`

    .. code:: fortran

        double precision, allocatable	:: int2_grad1_u12_ao_t	(n_points_final_grid,3,ao_num,ao_num)



    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`ao_num`
       * :c:data:`int2_grad1_u12_ao`
       * :c:data:`n_points_final_grid`



.. c:var:: double int2_grad1_u12_ao_test


    File : :file:`new_grad_tc_manu.irp.f`

    .. code:: fortran

        double precision, allocatable	:: int2_grad1_u12_ao_test	(ao_num,ao_num,n_points_final_grid,3)



                                           !!!!!! WARNING !!!!!!!!!

                                             DEFINED WITH - SIGN

                                      FOR 3e-iontegrals this doesn't matter

                                           !!!!!! WARNING !!!!!!!!!


    int2_grad1_u12_ao_test(i,j,ipoint,:) = \int dr2 [-1 * \grad_r1 J(r1,r2)] \phi_i(r2) \phi_j(r2)

    where r1 = r(ipoint)

    if J(r1,r2) = u12:

    int2_grad1_u12_ao_test(i,j,ipoint,:) = 0.5 x \int dr2 [(r1 - r2) (erf(mu * r12)-1)r_12] \phi_i(r2) \phi_j(r2)
                                    = 0.5 * [ v_ij_erf_rk_cst_mu(i,j,ipoint) * r(:) - x_v_ij_erf_rk_cst_mu(i,j,ipoint,:) ]

    if J(r1,r2) = u12 x v1 x v2

    int2_grad1_u12_ao_test(i,j,ipoint,:) =      v1    x [ 0.5 x \int dr2 [(r1 - r2) (erf(mu * r12)-1)r_12] v2 \phi_i(r2) \phi_j(r2) ]
                                    - \grad_1 v1 x [       \int dr2                  u12              v2 \phi_i(r2) \phi_j(r2) ]
                                    =  0.5 env_val(ipoint) * v_ij_erf_rk_cst_mu_env(i,j,ipoint) * r(:)
                                    -  0.5 env_val(ipoint) * x_v_ij_erf_rk_cst_mu_env(i,j,ipoint,:)
                                    -  env_grad[:,ipoint] * v_ij_u_cst_mu_env(i,j,ipoint)



    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`ao_num`
       * :c:data:`env_grad`
       * :c:data:`env_type`
       * :c:data:`env_val`
       * :c:data:`ezfio_filename`
       * :c:data:`final_grid_points`
       * :c:data:`j2e_type`
       * :c:data:`mpi_master`
       * :c:data:`n_points_final_grid`
       * :c:data:`read_tc_integ`
       * :c:data:`v_ij_erf_rk_cst_mu_env_test`
       * :c:data:`v_ij_u_cst_mu_env_test`
       * :c:data:`x_v_ij_erf_rk_cst_mu_env_test`

    Needed by:

    .. hlist::
       :columns: 3

       * :c:data:`int2_grad1_u12_ao_transp`
       * :c:data:`tc_grad_and_lapl_ao_test`


.. c:var:: double int2_grad1_u12_ao_transp


    File : :file:`semi_num_ints_mo_old.irp.f`

    .. code:: fortran

        double precision, allocatable	:: int2_grad1_u12_ao_transp	(ao_num,ao_num,3,n_points_final_grid)



    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`ao_num`
       * :c:data:`int2_grad1_u12_ao`
       * :c:data:`int2_grad1_u12_ao_test`
       * :c:data:`n_points_final_grid`
       * :c:data:`test_cycle_tc`

    Needed by:

    .. hlist::
       :columns: 3

       * :c:data:`int2_grad1_u12_bimo_transp`
       * :c:data:`three_body_ints_bi_ort`


.. c:var:: double int2_grad1_u12_bimo_t


    File : :file:`semi_num_ints_mo.irp.f`

    .. code:: fortran

        double precision, allocatable	:: int2_grad1_u12_bimo_t	(n_points_final_grid,3,mo_num,mo_num)



    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`ao_num`
       * :c:data:`int2_grad1_u12_ao`
       * :c:data:`mo_l_coef`
       * :c:data:`mo_num`
       * :c:data:`mo_r_coef`
       * :c:data:`n_points_final_grid`

    Needed by:

    .. hlist::
       :columns: 3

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


.. c:var:: double int2_grad1_u12_bimo_t_old


    File : :file:`semi_num_ints_mo_old.irp.f`

    .. code:: fortran

        double precision, allocatable	:: int2_grad1_u12_bimo_t_old	(n_points_final_grid,3,mo_num,mo_num)



    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`int2_grad1_u12_bimo_transp`
       * :c:data:`mo_l_coef`
       * :c:data:`mo_num`
       * :c:data:`mo_r_coef`
       * :c:data:`n_points_final_grid`



.. c:var:: double int2_grad1_u12_bimo_transp


    File : :file:`semi_num_ints_mo_old.irp.f`

    .. code:: fortran

        double precision, allocatable	:: int2_grad1_u12_bimo_transp	(mo_num,mo_num,3,n_points_final_grid)



    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`ao_num`
       * :c:data:`int2_grad1_u12_ao_transp`
       * :c:data:`mo_l_coef`
       * :c:data:`mo_num`
       * :c:data:`mo_r_coef`
       * :c:data:`n_points_final_grid`

    Needed by:

    .. hlist::
       :columns: 3

       * :c:data:`int2_grad1_u12_bimo_t_old`


.. c:var:: double int2_grad1_u12_square_ao


    File : :file:`tc_integ.irp.f`

    .. code:: fortran

        double precision, allocatable	:: int2_grad1_u12_square_ao	(ao_num,ao_num,n_points_final_grid)



    int2_grad1_u12_square_ao = -(1/2) x int dr2 chi_l(r2) chi_j(r2) [grad_1 u(r1,r2)]^2


    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`ao_num`
       * :c:data:`ao_overlap`
       * :c:data:`elec_num`
       * :c:data:`env_grad`
       * :c:data:`env_type`
       * :c:data:`env_val`
       * :c:data:`grad12_j12`
       * :c:data:`int2_grad1_u12_ao_num`
       * :c:data:`int2_grad1_u12_ao_num_1shot`
       * :c:data:`int2_grad1_u12_ao_num`
       * :c:data:`int2_grad1_u12_ao_num_1shot`
       * :c:data:`int2_grad1_u2e_ao`
       * :c:data:`int2_grad1u2_grad2u2`
       * :c:data:`int2_grad1u2_grad2u2_env2`
       * :c:data:`int2_u2_env2`
       * :c:data:`j1e_gradx`
       * :c:data:`j1e_gradx`
       * :c:data:`j1e_gradx`
       * :c:data:`j1e_type`
       * :c:data:`j2e_type`
       * :c:data:`mu_erf`
       * :c:data:`n_points_final_grid`
       * :c:data:`tc_integ_num_seq`
       * :c:data:`tc_integ_type`
       * :c:data:`u12_grad1_u12_env_grad1_env`
       * :c:data:`u12sq_envsq`
       * :c:data:`use_ipp`
       * :c:data:`var_tc`

    Needed by:

    .. hlist::
       :columns: 3

       * :c:data:`ao_two_e_tc_tot`
       * :c:data:`int2_grad1_u12_ao`
       * :c:data:`tc_grad_square_ao_new`


.. c:var:: double int2_grad1_u12_square_ao_num


    File : :file:`tc_integ_num.irp.f`

    .. code:: fortran

        double precision, allocatable	:: int2_grad1_u12_ao_num	(ao_num,ao_num,n_points_final_grid,3)
        double precision, allocatable	:: int2_grad1_u12_square_ao_num	(ao_num,ao_num,n_points_final_grid)



    int2_grad1_u12_ao_num(i,j,ipoint,:) = \int dr2 [\grad_r1 J(r1,r2)] \phi_i(r2) \phi_j(r2)

    int2_grad1_u12_square_ao_num = -(1/2) x int dr2 chi_l(r2) chi_j(r2) [grad_1 u(r1,r2)]^2


    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`a_boys`
       * :c:data:`ao_num`
       * :c:data:`aos_in_r_array_extra`
       * :c:data:`aos_in_r_array_extra_transp`
       * :c:data:`elec_num`
       * :c:data:`env_type`
       * :c:data:`final_grid_points`
       * :c:data:`final_grid_points_extra`
       * :c:data:`final_grid_points_extra`
       * :c:data:`j1e_gradx`
       * :c:data:`j1e_gradx`
       * :c:data:`j1e_gradx`
       * :c:data:`j1e_type`
       * :c:data:`j2e_type`
       * :c:data:`jbh_ee`
       * :c:data:`jbh_ee`
       * :c:data:`jbh_ee`
       * :c:data:`jbh_ee`
       * :c:data:`jbh_ee`
       * :c:data:`jbh_ee`
       * :c:data:`jbh_size`
       * :c:data:`mpi_master`
       * :c:data:`mu_erf`
       * :c:data:`n_points_extra_final_grid`
       * :c:data:`n_points_final_grid`
       * :c:data:`nu_erf`
       * :c:data:`qmckl_ctx_jastrow`
       * :c:data:`qp_max_mem`

    Needed by:

    .. hlist::
       :columns: 3

       * :c:data:`int2_grad1_u12_ao`
       * :c:data:`int2_grad1_u12_square_ao`


.. c:var:: double int2_grad1_u12_square_ao_num_1shot


    File : :file:`tc_integ_num.irp.f`

    .. code:: fortran

        double precision, allocatable	:: int2_grad1_u12_ao_num_1shot	(ao_num,ao_num,n_points_final_grid,3)
        double precision, allocatable	:: int2_grad1_u12_square_ao_num_1shot	(ao_num,ao_num,n_points_final_grid)



    int2_grad1_u12_ao_num_1shot(i,j,ipoint,:) = \int dr2 [\grad_r1 J(r1,r2)] \phi_i(r2) \phi_j(r2)

    int2_grad1_u12_square_ao_num_1shot = -(1/2) x int dr2 chi_l(r2) chi_j(r2) [grad_1 u(r1,r2)]^2


    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`ao_num`
       * :c:data:`aos_in_r_array_extra`
       * :c:data:`aos_in_r_array_extra_transp`
       * :c:data:`final_grid_points_extra`
       * :c:data:`final_grid_points_extra`
       * :c:data:`grad1_u12_num`
       * :c:data:`grad1_u12_num`
       * :c:data:`n_points_extra_final_grid`
       * :c:data:`n_points_final_grid`

    Needed by:

    .. hlist::
       :columns: 3

       * :c:data:`int2_grad1_u12_ao`
       * :c:data:`int2_grad1_u12_square_ao`


.. c:var:: double int2_grad1_u2e_ao


    File : :file:`jast_2e_utils.irp.f`

    .. code:: fortran

        double precision, allocatable	:: int2_grad1_u2e_ao	(ao_num,ao_num,n_points_final_grid,3)



    int2_grad1_u2e_ao(i,j,ipoint,:) = \int dr2 [\grad_r1 J_2e(r1,r2)] \phi_i(r2) \phi_j(r2)

    where r1 = r(ipoint)


    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`ao_num`
       * :c:data:`aos_in_r_array_extra`
       * :c:data:`aos_in_r_array_extra_transp`
       * :c:data:`env_grad`
       * :c:data:`env_type`
       * :c:data:`env_val`
       * :c:data:`final_grid_points`
       * :c:data:`final_grid_points_extra`
       * :c:data:`final_grid_points_extra`
       * :c:data:`ir2_mu_gauss_du`
       * :c:data:`ir2_mu_long_du_0`
       * :c:data:`ir2_mu_long_du_0`
       * :c:data:`ir2_mu_long_du_0`
       * :c:data:`ir2_mu_long_du_0`
       * :c:data:`ir2_mu_long_du_0`
       * :c:data:`j1e_type`
       * :c:data:`j2e_type`
       * :c:data:`mpi_master`
       * :c:data:`mu_erf`
       * :c:data:`n_points_extra_final_grid`
       * :c:data:`n_points_final_grid`
       * :c:data:`nu_erf`
       * :c:data:`qp_max_mem`
       * :c:data:`tc_integ_type`

    Needed by:

    .. hlist::
       :columns: 3

       * :c:data:`int2_grad1_u12_ao`
       * :c:data:`int2_grad1_u12_square_ao`
       * :c:data:`j1e_gradx`


.. c:var:: double int2_grad1u2_grad2u2


    File : :file:`grad2_jmu_modif.irp.f`

    .. code:: fortran

        double precision, allocatable	:: int2_grad1u2_grad2u2	(ao_num,ao_num,n_points_final_grid)



    \frac{1}{4} x int dr2 phi_i(r2) phi_j(r2) [1 - erf(mu r12)]^2


    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`ao_coef_normalized_ordered_transp`
       * :c:data:`ao_expo_ordered_transp`
       * :c:data:`ao_nucl`
       * :c:data:`ao_num`
       * :c:data:`ao_overlap_abs`
       * :c:data:`ao_power`
       * :c:data:`ao_prim_num`
       * :c:data:`expo_gauss_1_erf_x_2`
       * :c:data:`final_grid_points`
       * :c:data:`mu_erf`
       * :c:data:`n_points_final_grid`
       * :c:data:`ng_fit_jast`
       * :c:data:`nucl_coord`

    Needed by:

    .. hlist::
       :columns: 3

       * :c:data:`int2_grad1_u12_square_ao`


.. c:var:: double int2_grad1u2_grad2u2_env2


    File : :file:`grad2_jmu_modif.irp.f`

    .. code:: fortran

        double precision, allocatable	:: int2_grad1u2_grad2u2_env2	(ao_num,ao_num,n_points_final_grid)



    -\frac{1}{4} x int dr2 phi_i(r2) phi_j(r2) 1s_env(r2)^2 [1 - erf(mu r12)]^2


    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`ao_coef_normalized_ordered_transp`
       * :c:data:`ao_expo_ordered_transp`
       * :c:data:`ao_nucl`
       * :c:data:`ao_num`
       * :c:data:`ao_overlap_abs`
       * :c:data:`ao_power`
       * :c:data:`ao_prim_num`
       * :c:data:`expo_gauss_1_erf_x_2`
       * :c:data:`final_grid_points`
       * :c:data:`list_env1s_square_coef`
       * :c:data:`list_env1s_square_size`
       * :c:data:`mu_erf`
       * :c:data:`n_points_final_grid`
       * :c:data:`ng_fit_jast`
       * :c:data:`nucl_coord`

    Needed by:

    .. hlist::
       :columns: 3

       * :c:data:`grad12_j12`
       * :c:data:`int2_grad1_u12_square_ao`


.. c:var:: double int2_grad1u2_grad2u2_env2_test


    File : :file:`grad2_jmu_manu.irp.f`

    .. code:: fortran

        double precision, allocatable	:: int2_grad1u2_grad2u2_env2_test	(ao_num,ao_num,n_points_final_grid)



    -\frac{1}{4} x int dr2 phi_i(r2) phi_j(r2) 1s_env(r2)^2 [1 - erf(mu r12)]^2


    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`ao_coef_normalized_ordered_transp`
       * :c:data:`ao_expo_ordered_transp`
       * :c:data:`ao_nucl`
       * :c:data:`ao_num`
       * :c:data:`ao_overlap_abs`
       * :c:data:`ao_power`
       * :c:data:`ao_prim_num`
       * :c:data:`expo_gauss_1_erf_x_2`
       * :c:data:`final_grid_points`
       * :c:data:`final_grid_points_transp`
       * :c:data:`list_comb_thr_b3_coef`
       * :c:data:`list_comb_thr_b3_size`
       * :c:data:`mu_erf`
       * :c:data:`n_points_final_grid`
       * :c:data:`ng_fit_jast`
       * :c:data:`nucl_coord`
       * :c:data:`thrsh_cycle_tc`

    Needed by:

    .. hlist::
       :columns: 3

       * :c:data:`grad12_j12_test`


.. c:var:: double int2_grad1u2_grad2u2_env2_test_v


    File : :file:`grad2_jmu_manu.irp.f`

    .. code:: fortran

        double precision, allocatable	:: int2_grad1u2_grad2u2_env2_test_v	(ao_num,ao_num,n_points_final_grid)



    -\frac{1}{4} x int dr2 phi_i(r2) phi_j(r2) 1s_env(r2)^2 [1 - erf(mu r12)]^2


    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`ao_coef_normalized_ordered_transp`
       * :c:data:`ao_expo_ordered_transp`
       * :c:data:`ao_nucl`
       * :c:data:`ao_num`
       * :c:data:`ao_overlap_abs`
       * :c:data:`ao_power`
       * :c:data:`ao_prim_num`
       * :c:data:`expo_gauss_1_erf_x_2`
       * :c:data:`final_grid_points_transp`
       * :c:data:`list_comb_thr_b3_coef`
       * :c:data:`list_comb_thr_b3_size`
       * :c:data:`mu_erf`
       * :c:data:`n_points_final_grid`
       * :c:data:`ng_fit_jast`
       * :c:data:`nucl_coord`
       * :c:data:`thrsh_cycle_tc`



.. c:var:: double int2_u2_env2


    File : :file:`grad2_jmu_modif.irp.f`

    .. code:: fortran

        double precision, allocatable	:: int2_u2_env2	(ao_num,ao_num,n_points_final_grid)



    int dr2 phi_i(r2) phi_j(r2) 1s_env(r2)^2 [u_12^mu]^2


    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`ao_coef_normalized_ordered_transp`
       * :c:data:`ao_expo_ordered_transp`
       * :c:data:`ao_nucl`
       * :c:data:`ao_num`
       * :c:data:`ao_overlap_abs`
       * :c:data:`ao_power`
       * :c:data:`ao_prim_num`
       * :c:data:`expo_gauss_j_mu_x_2`
       * :c:data:`final_grid_points`
       * :c:data:`list_env1s_square_coef`
       * :c:data:`list_env1s_square_size`
       * :c:data:`mu_erf`
       * :c:data:`n_points_final_grid`
       * :c:data:`ng_fit_jast`
       * :c:data:`nucl_coord`

    Needed by:

    .. hlist::
       :columns: 3

       * :c:data:`ao_two_e_tc_tot`
       * :c:data:`int2_grad1_u12_square_ao`
       * :c:data:`tc_grad_square_ao_new`
       * :c:data:`u12sq_envsq`


.. c:var:: double int2_u2_env2_test


    File : :file:`grad2_jmu_manu.irp.f`

    .. code:: fortran

        double precision, allocatable	:: int2_u2_env2_test	(ao_num,ao_num,n_points_final_grid)



    int dr2 phi_i(r2) phi_j(r2) 1s_env(r2)^2 [u_12^mu]^2


    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`ao_coef_normalized_ordered_transp`
       * :c:data:`ao_expo_ordered_transp`
       * :c:data:`ao_nucl`
       * :c:data:`ao_num`
       * :c:data:`ao_overlap_abs`
       * :c:data:`ao_power`
       * :c:data:`ao_prim_num`
       * :c:data:`expo_gauss_j_mu_x_2`
       * :c:data:`final_grid_points`
       * :c:data:`list_comb_thr_b3_coef`
       * :c:data:`list_comb_thr_b3_size`
       * :c:data:`mu_erf`
       * :c:data:`n_points_final_grid`
       * :c:data:`ng_fit_jast`
       * :c:data:`nucl_coord`
       * :c:data:`thrsh_cycle_tc`

    Needed by:

    .. hlist::
       :columns: 3

       * :c:data:`u12sq_envsq_test`


.. c:var:: double int2_u2e_ao


    File : :file:`jast_2e_utils.irp.f`

    .. code:: fortran

        double precision, allocatable	:: int2_u2e_ao	(ao_num,ao_num,n_points_final_grid)



    int2_u2e_ao(i,j,ipoint,:) = \int dr2 J_2e(r1,r2) \phi_i(r2) \phi_j(r2)

    where r1 = r(ipoint)


    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`ao_num`
       * :c:data:`aos_in_r_array_extra`
       * :c:data:`aos_in_r_array_extra_transp`
       * :c:data:`env_type`
       * :c:data:`env_val`
       * :c:data:`final_grid_points`
       * :c:data:`final_grid_points_extra`
       * :c:data:`final_grid_points_extra`
       * :c:data:`ir2_mu_gauss_du`
       * :c:data:`ir2_mu_long_du_0`
       * :c:data:`ir2_mu_long_du_0`
       * :c:data:`ir2_mu_long_du_0`
       * :c:data:`ir2_mu_long_du_0`
       * :c:data:`ir2_mu_long_du_0`
       * :c:data:`j1e_type`
       * :c:data:`j2e_type`
       * :c:data:`mpi_master`
       * :c:data:`mu_erf`
       * :c:data:`n_points_extra_final_grid`
       * :c:data:`n_points_final_grid`
       * :c:data:`nu_erf`
       * :c:data:`qp_max_mem`
       * :c:data:`tc_integ_type`

    Needed by:

    .. hlist::
       :columns: 3

       * :c:data:`j1e_gradx`


.. c:var:: double int2_u_grad1u_env2


    File : :file:`grad2_jmu_modif.irp.f`

    .. code:: fortran

        double precision, allocatable	:: int2_u_grad1u_env2	(ao_num,ao_num,n_points_final_grid)



    int dr2 phi_i(r2) phi_j(r2) 1s_env(r2)^2 u_12^mu [\grad_1 u_12^mu]


    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`ao_coef_normalized_ordered_transp`
       * :c:data:`ao_expo_ordered_transp`
       * :c:data:`ao_nucl`
       * :c:data:`ao_num`
       * :c:data:`ao_power`
       * :c:data:`ao_prim_num`
       * :c:data:`expo_gauss_j_mu_1_erf`
       * :c:data:`final_grid_points`
       * :c:data:`list_env1s_square_coef`
       * :c:data:`list_env1s_square_size`
       * :c:data:`mu_erf`
       * :c:data:`n_points_final_grid`
       * :c:data:`n_pt_max_integrals`
       * :c:data:`ng_fit_jast`
       * :c:data:`nucl_coord`

    Needed by:

    .. hlist::
       :columns: 3

       * :c:data:`u12_grad1_u12_env_grad1_env`


.. c:var:: double int2_u_grad1u_env2_test


    File : :file:`grad2_jmu_manu.irp.f`

    .. code:: fortran

        double precision, allocatable	:: int2_u_grad1u_env2_test	(ao_num,ao_num,n_points_final_grid)



    int dr2 phi_i(r2) phi_j(r2) 1s_env(r2)^2 u_12^mu [\grad_1 u_12^mu]


    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`ao_coef_normalized_ordered_transp`
       * :c:data:`ao_expo_ordered_transp`
       * :c:data:`ao_nucl`
       * :c:data:`ao_num`
       * :c:data:`ao_overlap_abs`
       * :c:data:`ao_overlap_abs_grid`
       * :c:data:`ao_power`
       * :c:data:`ao_prim_num`
       * :c:data:`expo_gauss_j_mu_1_erf`
       * :c:data:`final_grid_points`
       * :c:data:`list_comb_thr_b3_coef`
       * :c:data:`list_comb_thr_b3_coef`
       * :c:data:`list_comb_thr_b3_size`
       * :c:data:`mu_erf`
       * :c:data:`n_points_final_grid`
       * :c:data:`n_pt_max_integrals`
       * :c:data:`ng_fit_jast`
       * :c:data:`nucl_coord`
       * :c:data:`thrsh_cycle_tc`

    Needed by:

    .. hlist::
       :columns: 3

       * :c:data:`u12_grad1_u12_env_grad1_env_test`


.. c:var:: double int2_u_grad1u_x_env2


    File : :file:`grad2_jmu_modif.irp.f`

    .. code:: fortran

        double precision, allocatable	:: int2_u_grad1u_x_env2	(ao_num,ao_num,n_points_final_grid,3)



    int dr2 phi_i(r2) phi_j(r2) 1s_env(r2)^2 u_12^mu [\grad_1 u_12^mu] r2


    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`ao_coef_normalized_ordered_transp`
       * :c:data:`ao_expo_ordered_transp`
       * :c:data:`ao_nucl`
       * :c:data:`ao_num`
       * :c:data:`ao_power`
       * :c:data:`ao_prim_num`
       * :c:data:`expo_gauss_j_mu_1_erf`
       * :c:data:`final_grid_points`
       * :c:data:`list_env1s_square_coef`
       * :c:data:`list_env1s_square_size`
       * :c:data:`mu_erf`
       * :c:data:`n_points_final_grid`
       * :c:data:`n_pt_max_integrals`
       * :c:data:`ng_fit_jast`
       * :c:data:`nucl_coord`

    Needed by:

    .. hlist::
       :columns: 3

       * :c:data:`u12_grad1_u12_env_grad1_env`


.. c:var:: double int2_u_grad1u_x_env2_test


    File : :file:`grad2_jmu_manu.irp.f`

    .. code:: fortran

        double precision, allocatable	:: int2_u_grad1u_x_env2_test	(ao_num,ao_num,n_points_final_grid,3)



    int dr2 phi_i(r2) phi_j(r2) 1s_env(r2)^2 u_12^mu [\grad_1 u_12^mu] r2


    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`ao_coef_normalized_ordered_transp`
       * :c:data:`ao_expo_ordered_transp`
       * :c:data:`ao_nucl`
       * :c:data:`ao_num`
       * :c:data:`ao_power`
       * :c:data:`ao_prim_num`
       * :c:data:`expo_gauss_j_mu_1_erf`
       * :c:data:`final_grid_points`
       * :c:data:`list_comb_thr_b3_coef`
       * :c:data:`list_comb_thr_b3_size`
       * :c:data:`mu_erf`
       * :c:data:`n_points_final_grid`
       * :c:data:`n_pt_max_integrals`
       * :c:data:`ng_fit_jast`
       * :c:data:`nucl_coord`
       * :c:data:`thrsh_cycle_tc`

    Needed by:

    .. hlist::
       :columns: 3

       * :c:data:`u12_grad1_u12_env_grad1_env_test`


.. c:var:: double ir2_mu_gauss_du


    File : :file:`lin_fc_rsdft.irp.f`

    .. code:: fortran

        double precision, allocatable	:: ir2_mu_gauss_du	(ao_num,ao_num,n_points_final_grid)



    Ir2_Mu_gauss_Du = int dr2 phi_i(r2) phi_j(r2) fc_env(r2) e^{-(mu r_12)^2}


    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`ao_coef_normalized_ordered_transp`
       * :c:data:`ao_expo_ordered_transp`
       * :c:data:`ao_nucl`
       * :c:data:`ao_num`
       * :c:data:`ao_overlap_abs`
       * :c:data:`ao_power`
       * :c:data:`ao_prim_num`
       * :c:data:`final_grid_points`
       * :c:data:`list_env1s_coef`
       * :c:data:`list_env1s_coef`
       * :c:data:`list_env1s_coef`
       * :c:data:`list_env1s_size`
       * :c:data:`mu_erf`
       * :c:data:`n_points_final_grid`
       * :c:data:`nucl_coord`

    Needed by:

    .. hlist::
       :columns: 3

       * :c:data:`int2_grad1_u2e_ao`
       * :c:data:`int2_u2e_ao`


.. c:var:: double ir2_mu_gauss_du2


    File : :file:`lin_fc_rsdft.irp.f`

    .. code:: fortran

        double precision, allocatable	:: ir2_mu_gauss_du2	(ao_num,ao_num,n_points_final_grid)



    Ir2_Mu_gauss_Du2 = int dr2 phi_i(r2) phi_j(r2) [fc_env(r2)]^2 e^{-(mu r_12)^2}


    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`ao_coef_normalized_ordered_transp`
       * :c:data:`ao_expo_ordered_transp`
       * :c:data:`ao_nucl`
       * :c:data:`ao_num`
       * :c:data:`ao_overlap_abs`
       * :c:data:`ao_power`
       * :c:data:`ao_prim_num`
       * :c:data:`final_grid_points`
       * :c:data:`list_env1s_square_coef`
       * :c:data:`list_env1s_square_coef`
       * :c:data:`list_env1s_square_coef`
       * :c:data:`list_env1s_square_size`
       * :c:data:`mu_erf`
       * :c:data:`n_points_final_grid`
       * :c:data:`nucl_coord`



.. c:var:: double ir2_mu_long_du2_0


    File : :file:`lin_fc_rsdft.irp.f`

    .. code:: fortran

        double precision, allocatable	:: ir2_mu_long_du2_0	(ao_num,ao_num,n_points_final_grid)
        double precision, allocatable	:: ir2_mu_long_du2_x	(ao_num,ao_num,n_points_final_grid)
        double precision, allocatable	:: ir2_mu_long_du2_y	(ao_num,ao_num,n_points_final_grid)
        double precision, allocatable	:: ir2_mu_long_du2_z	(ao_num,ao_num,n_points_final_grid)
        double precision, allocatable	:: ir2_mu_long_du2_2	(ao_num,ao_num,n_points_final_grid)



    Ir2_Mu_long_Du2_0 = int dr2 phi_i(r2) phi_j(r2) [fc_env(r2)]^2 [(1 - erf(mu r_12) / r_12]

    Ir2_Mu_long_Du2_x = int dr2 phi_i(r2) phi_j(r2) [fc_env(r2)]^2 [(1 - erf(mu r_12) / r_12] * x2
    Ir2_Mu_long_Du2_y = int dr2 phi_i(r2) phi_j(r2) [fc_env(r2)]^2 [(1 - erf(mu r_12) / r_12] * y2
    Ir2_Mu_long_Du2_z = int dr2 phi_i(r2) phi_j(r2) [fc_env(r2)]^2 [(1 - erf(mu r_12) / r_12] * z2

    Ir2_Mu_long_Du2_2 = int dr2 phi_i(r2) phi_j(r2) [fc_env(r2)]^2 [(1 - erf(mu r_12) / r_12] * r2^2


    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`ao_coef_normalized_ordered_transp`
       * :c:data:`ao_expo_ordered_transp`
       * :c:data:`ao_nucl`
       * :c:data:`ao_num`
       * :c:data:`ao_power`
       * :c:data:`ao_prim_num`
       * :c:data:`final_grid_points`
       * :c:data:`list_env1s_square_coef`
       * :c:data:`list_env1s_square_coef`
       * :c:data:`list_env1s_square_coef`
       * :c:data:`list_env1s_square_size`
       * :c:data:`mu_erf`
       * :c:data:`n_points_final_grid`
       * :c:data:`n_pt_max_integrals`
       * :c:data:`nucl_coord`



.. c:var:: double ir2_mu_long_du2_2


    File : :file:`lin_fc_rsdft.irp.f`

    .. code:: fortran

        double precision, allocatable	:: ir2_mu_long_du2_0	(ao_num,ao_num,n_points_final_grid)
        double precision, allocatable	:: ir2_mu_long_du2_x	(ao_num,ao_num,n_points_final_grid)
        double precision, allocatable	:: ir2_mu_long_du2_y	(ao_num,ao_num,n_points_final_grid)
        double precision, allocatable	:: ir2_mu_long_du2_z	(ao_num,ao_num,n_points_final_grid)
        double precision, allocatable	:: ir2_mu_long_du2_2	(ao_num,ao_num,n_points_final_grid)



    Ir2_Mu_long_Du2_0 = int dr2 phi_i(r2) phi_j(r2) [fc_env(r2)]^2 [(1 - erf(mu r_12) / r_12]

    Ir2_Mu_long_Du2_x = int dr2 phi_i(r2) phi_j(r2) [fc_env(r2)]^2 [(1 - erf(mu r_12) / r_12] * x2
    Ir2_Mu_long_Du2_y = int dr2 phi_i(r2) phi_j(r2) [fc_env(r2)]^2 [(1 - erf(mu r_12) / r_12] * y2
    Ir2_Mu_long_Du2_z = int dr2 phi_i(r2) phi_j(r2) [fc_env(r2)]^2 [(1 - erf(mu r_12) / r_12] * z2

    Ir2_Mu_long_Du2_2 = int dr2 phi_i(r2) phi_j(r2) [fc_env(r2)]^2 [(1 - erf(mu r_12) / r_12] * r2^2


    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`ao_coef_normalized_ordered_transp`
       * :c:data:`ao_expo_ordered_transp`
       * :c:data:`ao_nucl`
       * :c:data:`ao_num`
       * :c:data:`ao_power`
       * :c:data:`ao_prim_num`
       * :c:data:`final_grid_points`
       * :c:data:`list_env1s_square_coef`
       * :c:data:`list_env1s_square_coef`
       * :c:data:`list_env1s_square_coef`
       * :c:data:`list_env1s_square_size`
       * :c:data:`mu_erf`
       * :c:data:`n_points_final_grid`
       * :c:data:`n_pt_max_integrals`
       * :c:data:`nucl_coord`



.. c:var:: double ir2_mu_long_du2_x


    File : :file:`lin_fc_rsdft.irp.f`

    .. code:: fortran

        double precision, allocatable	:: ir2_mu_long_du2_0	(ao_num,ao_num,n_points_final_grid)
        double precision, allocatable	:: ir2_mu_long_du2_x	(ao_num,ao_num,n_points_final_grid)
        double precision, allocatable	:: ir2_mu_long_du2_y	(ao_num,ao_num,n_points_final_grid)
        double precision, allocatable	:: ir2_mu_long_du2_z	(ao_num,ao_num,n_points_final_grid)
        double precision, allocatable	:: ir2_mu_long_du2_2	(ao_num,ao_num,n_points_final_grid)



    Ir2_Mu_long_Du2_0 = int dr2 phi_i(r2) phi_j(r2) [fc_env(r2)]^2 [(1 - erf(mu r_12) / r_12]

    Ir2_Mu_long_Du2_x = int dr2 phi_i(r2) phi_j(r2) [fc_env(r2)]^2 [(1 - erf(mu r_12) / r_12] * x2
    Ir2_Mu_long_Du2_y = int dr2 phi_i(r2) phi_j(r2) [fc_env(r2)]^2 [(1 - erf(mu r_12) / r_12] * y2
    Ir2_Mu_long_Du2_z = int dr2 phi_i(r2) phi_j(r2) [fc_env(r2)]^2 [(1 - erf(mu r_12) / r_12] * z2

    Ir2_Mu_long_Du2_2 = int dr2 phi_i(r2) phi_j(r2) [fc_env(r2)]^2 [(1 - erf(mu r_12) / r_12] * r2^2


    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`ao_coef_normalized_ordered_transp`
       * :c:data:`ao_expo_ordered_transp`
       * :c:data:`ao_nucl`
       * :c:data:`ao_num`
       * :c:data:`ao_power`
       * :c:data:`ao_prim_num`
       * :c:data:`final_grid_points`
       * :c:data:`list_env1s_square_coef`
       * :c:data:`list_env1s_square_coef`
       * :c:data:`list_env1s_square_coef`
       * :c:data:`list_env1s_square_size`
       * :c:data:`mu_erf`
       * :c:data:`n_points_final_grid`
       * :c:data:`n_pt_max_integrals`
       * :c:data:`nucl_coord`



.. c:var:: double ir2_mu_long_du2_y


    File : :file:`lin_fc_rsdft.irp.f`

    .. code:: fortran

        double precision, allocatable	:: ir2_mu_long_du2_0	(ao_num,ao_num,n_points_final_grid)
        double precision, allocatable	:: ir2_mu_long_du2_x	(ao_num,ao_num,n_points_final_grid)
        double precision, allocatable	:: ir2_mu_long_du2_y	(ao_num,ao_num,n_points_final_grid)
        double precision, allocatable	:: ir2_mu_long_du2_z	(ao_num,ao_num,n_points_final_grid)
        double precision, allocatable	:: ir2_mu_long_du2_2	(ao_num,ao_num,n_points_final_grid)



    Ir2_Mu_long_Du2_0 = int dr2 phi_i(r2) phi_j(r2) [fc_env(r2)]^2 [(1 - erf(mu r_12) / r_12]

    Ir2_Mu_long_Du2_x = int dr2 phi_i(r2) phi_j(r2) [fc_env(r2)]^2 [(1 - erf(mu r_12) / r_12] * x2
    Ir2_Mu_long_Du2_y = int dr2 phi_i(r2) phi_j(r2) [fc_env(r2)]^2 [(1 - erf(mu r_12) / r_12] * y2
    Ir2_Mu_long_Du2_z = int dr2 phi_i(r2) phi_j(r2) [fc_env(r2)]^2 [(1 - erf(mu r_12) / r_12] * z2

    Ir2_Mu_long_Du2_2 = int dr2 phi_i(r2) phi_j(r2) [fc_env(r2)]^2 [(1 - erf(mu r_12) / r_12] * r2^2


    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`ao_coef_normalized_ordered_transp`
       * :c:data:`ao_expo_ordered_transp`
       * :c:data:`ao_nucl`
       * :c:data:`ao_num`
       * :c:data:`ao_power`
       * :c:data:`ao_prim_num`
       * :c:data:`final_grid_points`
       * :c:data:`list_env1s_square_coef`
       * :c:data:`list_env1s_square_coef`
       * :c:data:`list_env1s_square_coef`
       * :c:data:`list_env1s_square_size`
       * :c:data:`mu_erf`
       * :c:data:`n_points_final_grid`
       * :c:data:`n_pt_max_integrals`
       * :c:data:`nucl_coord`



.. c:var:: double ir2_mu_long_du2_z


    File : :file:`lin_fc_rsdft.irp.f`

    .. code:: fortran

        double precision, allocatable	:: ir2_mu_long_du2_0	(ao_num,ao_num,n_points_final_grid)
        double precision, allocatable	:: ir2_mu_long_du2_x	(ao_num,ao_num,n_points_final_grid)
        double precision, allocatable	:: ir2_mu_long_du2_y	(ao_num,ao_num,n_points_final_grid)
        double precision, allocatable	:: ir2_mu_long_du2_z	(ao_num,ao_num,n_points_final_grid)
        double precision, allocatable	:: ir2_mu_long_du2_2	(ao_num,ao_num,n_points_final_grid)



    Ir2_Mu_long_Du2_0 = int dr2 phi_i(r2) phi_j(r2) [fc_env(r2)]^2 [(1 - erf(mu r_12) / r_12]

    Ir2_Mu_long_Du2_x = int dr2 phi_i(r2) phi_j(r2) [fc_env(r2)]^2 [(1 - erf(mu r_12) / r_12] * x2
    Ir2_Mu_long_Du2_y = int dr2 phi_i(r2) phi_j(r2) [fc_env(r2)]^2 [(1 - erf(mu r_12) / r_12] * y2
    Ir2_Mu_long_Du2_z = int dr2 phi_i(r2) phi_j(r2) [fc_env(r2)]^2 [(1 - erf(mu r_12) / r_12] * z2

    Ir2_Mu_long_Du2_2 = int dr2 phi_i(r2) phi_j(r2) [fc_env(r2)]^2 [(1 - erf(mu r_12) / r_12] * r2^2


    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`ao_coef_normalized_ordered_transp`
       * :c:data:`ao_expo_ordered_transp`
       * :c:data:`ao_nucl`
       * :c:data:`ao_num`
       * :c:data:`ao_power`
       * :c:data:`ao_prim_num`
       * :c:data:`final_grid_points`
       * :c:data:`list_env1s_square_coef`
       * :c:data:`list_env1s_square_coef`
       * :c:data:`list_env1s_square_coef`
       * :c:data:`list_env1s_square_size`
       * :c:data:`mu_erf`
       * :c:data:`n_points_final_grid`
       * :c:data:`n_pt_max_integrals`
       * :c:data:`nucl_coord`



.. c:var:: double ir2_mu_long_du_0


    File : :file:`lin_fc_rsdft.irp.f`

    .. code:: fortran

        double precision, allocatable	:: ir2_mu_long_du_0	(ao_num,ao_num,n_points_final_grid)
        double precision, allocatable	:: ir2_mu_long_du_x	(ao_num,ao_num,n_points_final_grid)
        double precision, allocatable	:: ir2_mu_long_du_y	(ao_num,ao_num,n_points_final_grid)
        double precision, allocatable	:: ir2_mu_long_du_z	(ao_num,ao_num,n_points_final_grid)
        double precision, allocatable	:: ir2_mu_long_du_2	(ao_num,ao_num,n_points_final_grid)



    Ir2_Mu_long_Du_0 = int dr2 phi_i(r2) phi_j(r2) fc_env(r2) [(1 - erf(mu r_12) / r_12]

    Ir2_Mu_long_Du_x = int dr2 phi_i(r2) phi_j(r2) fc_env(r2) [(1 - erf(mu r_12) / r_12] * x2
    Ir2_Mu_long_Du_y = int dr2 phi_i(r2) phi_j(r2) fc_env(r2) [(1 - erf(mu r_12) / r_12] * y2
    Ir2_Mu_long_Du_z = int dr2 phi_i(r2) phi_j(r2) fc_env(r2) [(1 - erf(mu r_12) / r_12] * z2

    Ir2_Mu_long_Du_2 = int dr2 phi_i(r2) phi_j(r2) fc_env(r2) [(1 - erf(mu r_12) / r_12] * r2^2


    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`ao_coef_normalized_ordered_transp`
       * :c:data:`ao_expo_ordered_transp`
       * :c:data:`ao_nucl`
       * :c:data:`ao_num`
       * :c:data:`ao_power`
       * :c:data:`ao_prim_num`
       * :c:data:`final_grid_points`
       * :c:data:`list_env1s_coef`
       * :c:data:`list_env1s_coef`
       * :c:data:`list_env1s_coef`
       * :c:data:`list_env1s_size`
       * :c:data:`mu_erf`
       * :c:data:`n_points_final_grid`
       * :c:data:`n_pt_max_integrals`
       * :c:data:`nucl_coord`

    Needed by:

    .. hlist::
       :columns: 3

       * :c:data:`int2_grad1_u2e_ao`
       * :c:data:`int2_u2e_ao`


.. c:var:: double ir2_mu_long_du_2


    File : :file:`lin_fc_rsdft.irp.f`

    .. code:: fortran

        double precision, allocatable	:: ir2_mu_long_du_0	(ao_num,ao_num,n_points_final_grid)
        double precision, allocatable	:: ir2_mu_long_du_x	(ao_num,ao_num,n_points_final_grid)
        double precision, allocatable	:: ir2_mu_long_du_y	(ao_num,ao_num,n_points_final_grid)
        double precision, allocatable	:: ir2_mu_long_du_z	(ao_num,ao_num,n_points_final_grid)
        double precision, allocatable	:: ir2_mu_long_du_2	(ao_num,ao_num,n_points_final_grid)



    Ir2_Mu_long_Du_0 = int dr2 phi_i(r2) phi_j(r2) fc_env(r2) [(1 - erf(mu r_12) / r_12]

    Ir2_Mu_long_Du_x = int dr2 phi_i(r2) phi_j(r2) fc_env(r2) [(1 - erf(mu r_12) / r_12] * x2
    Ir2_Mu_long_Du_y = int dr2 phi_i(r2) phi_j(r2) fc_env(r2) [(1 - erf(mu r_12) / r_12] * y2
    Ir2_Mu_long_Du_z = int dr2 phi_i(r2) phi_j(r2) fc_env(r2) [(1 - erf(mu r_12) / r_12] * z2

    Ir2_Mu_long_Du_2 = int dr2 phi_i(r2) phi_j(r2) fc_env(r2) [(1 - erf(mu r_12) / r_12] * r2^2


    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`ao_coef_normalized_ordered_transp`
       * :c:data:`ao_expo_ordered_transp`
       * :c:data:`ao_nucl`
       * :c:data:`ao_num`
       * :c:data:`ao_power`
       * :c:data:`ao_prim_num`
       * :c:data:`final_grid_points`
       * :c:data:`list_env1s_coef`
       * :c:data:`list_env1s_coef`
       * :c:data:`list_env1s_coef`
       * :c:data:`list_env1s_size`
       * :c:data:`mu_erf`
       * :c:data:`n_points_final_grid`
       * :c:data:`n_pt_max_integrals`
       * :c:data:`nucl_coord`

    Needed by:

    .. hlist::
       :columns: 3

       * :c:data:`int2_grad1_u2e_ao`
       * :c:data:`int2_u2e_ao`


.. c:var:: double ir2_mu_long_du_x


    File : :file:`lin_fc_rsdft.irp.f`

    .. code:: fortran

        double precision, allocatable	:: ir2_mu_long_du_0	(ao_num,ao_num,n_points_final_grid)
        double precision, allocatable	:: ir2_mu_long_du_x	(ao_num,ao_num,n_points_final_grid)
        double precision, allocatable	:: ir2_mu_long_du_y	(ao_num,ao_num,n_points_final_grid)
        double precision, allocatable	:: ir2_mu_long_du_z	(ao_num,ao_num,n_points_final_grid)
        double precision, allocatable	:: ir2_mu_long_du_2	(ao_num,ao_num,n_points_final_grid)



    Ir2_Mu_long_Du_0 = int dr2 phi_i(r2) phi_j(r2) fc_env(r2) [(1 - erf(mu r_12) / r_12]

    Ir2_Mu_long_Du_x = int dr2 phi_i(r2) phi_j(r2) fc_env(r2) [(1 - erf(mu r_12) / r_12] * x2
    Ir2_Mu_long_Du_y = int dr2 phi_i(r2) phi_j(r2) fc_env(r2) [(1 - erf(mu r_12) / r_12] * y2
    Ir2_Mu_long_Du_z = int dr2 phi_i(r2) phi_j(r2) fc_env(r2) [(1 - erf(mu r_12) / r_12] * z2

    Ir2_Mu_long_Du_2 = int dr2 phi_i(r2) phi_j(r2) fc_env(r2) [(1 - erf(mu r_12) / r_12] * r2^2


    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`ao_coef_normalized_ordered_transp`
       * :c:data:`ao_expo_ordered_transp`
       * :c:data:`ao_nucl`
       * :c:data:`ao_num`
       * :c:data:`ao_power`
       * :c:data:`ao_prim_num`
       * :c:data:`final_grid_points`
       * :c:data:`list_env1s_coef`
       * :c:data:`list_env1s_coef`
       * :c:data:`list_env1s_coef`
       * :c:data:`list_env1s_size`
       * :c:data:`mu_erf`
       * :c:data:`n_points_final_grid`
       * :c:data:`n_pt_max_integrals`
       * :c:data:`nucl_coord`

    Needed by:

    .. hlist::
       :columns: 3

       * :c:data:`int2_grad1_u2e_ao`
       * :c:data:`int2_u2e_ao`


.. c:var:: double ir2_mu_long_du_y


    File : :file:`lin_fc_rsdft.irp.f`

    .. code:: fortran

        double precision, allocatable	:: ir2_mu_long_du_0	(ao_num,ao_num,n_points_final_grid)
        double precision, allocatable	:: ir2_mu_long_du_x	(ao_num,ao_num,n_points_final_grid)
        double precision, allocatable	:: ir2_mu_long_du_y	(ao_num,ao_num,n_points_final_grid)
        double precision, allocatable	:: ir2_mu_long_du_z	(ao_num,ao_num,n_points_final_grid)
        double precision, allocatable	:: ir2_mu_long_du_2	(ao_num,ao_num,n_points_final_grid)



    Ir2_Mu_long_Du_0 = int dr2 phi_i(r2) phi_j(r2) fc_env(r2) [(1 - erf(mu r_12) / r_12]

    Ir2_Mu_long_Du_x = int dr2 phi_i(r2) phi_j(r2) fc_env(r2) [(1 - erf(mu r_12) / r_12] * x2
    Ir2_Mu_long_Du_y = int dr2 phi_i(r2) phi_j(r2) fc_env(r2) [(1 - erf(mu r_12) / r_12] * y2
    Ir2_Mu_long_Du_z = int dr2 phi_i(r2) phi_j(r2) fc_env(r2) [(1 - erf(mu r_12) / r_12] * z2

    Ir2_Mu_long_Du_2 = int dr2 phi_i(r2) phi_j(r2) fc_env(r2) [(1 - erf(mu r_12) / r_12] * r2^2


    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`ao_coef_normalized_ordered_transp`
       * :c:data:`ao_expo_ordered_transp`
       * :c:data:`ao_nucl`
       * :c:data:`ao_num`
       * :c:data:`ao_power`
       * :c:data:`ao_prim_num`
       * :c:data:`final_grid_points`
       * :c:data:`list_env1s_coef`
       * :c:data:`list_env1s_coef`
       * :c:data:`list_env1s_coef`
       * :c:data:`list_env1s_size`
       * :c:data:`mu_erf`
       * :c:data:`n_points_final_grid`
       * :c:data:`n_pt_max_integrals`
       * :c:data:`nucl_coord`

    Needed by:

    .. hlist::
       :columns: 3

       * :c:data:`int2_grad1_u2e_ao`
       * :c:data:`int2_u2e_ao`


.. c:var:: double ir2_mu_long_du_z


    File : :file:`lin_fc_rsdft.irp.f`

    .. code:: fortran

        double precision, allocatable	:: ir2_mu_long_du_0	(ao_num,ao_num,n_points_final_grid)
        double precision, allocatable	:: ir2_mu_long_du_x	(ao_num,ao_num,n_points_final_grid)
        double precision, allocatable	:: ir2_mu_long_du_y	(ao_num,ao_num,n_points_final_grid)
        double precision, allocatable	:: ir2_mu_long_du_z	(ao_num,ao_num,n_points_final_grid)
        double precision, allocatable	:: ir2_mu_long_du_2	(ao_num,ao_num,n_points_final_grid)



    Ir2_Mu_long_Du_0 = int dr2 phi_i(r2) phi_j(r2) fc_env(r2) [(1 - erf(mu r_12) / r_12]

    Ir2_Mu_long_Du_x = int dr2 phi_i(r2) phi_j(r2) fc_env(r2) [(1 - erf(mu r_12) / r_12] * x2
    Ir2_Mu_long_Du_y = int dr2 phi_i(r2) phi_j(r2) fc_env(r2) [(1 - erf(mu r_12) / r_12] * y2
    Ir2_Mu_long_Du_z = int dr2 phi_i(r2) phi_j(r2) fc_env(r2) [(1 - erf(mu r_12) / r_12] * z2

    Ir2_Mu_long_Du_2 = int dr2 phi_i(r2) phi_j(r2) fc_env(r2) [(1 - erf(mu r_12) / r_12] * r2^2


    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`ao_coef_normalized_ordered_transp`
       * :c:data:`ao_expo_ordered_transp`
       * :c:data:`ao_nucl`
       * :c:data:`ao_num`
       * :c:data:`ao_power`
       * :c:data:`ao_prim_num`
       * :c:data:`final_grid_points`
       * :c:data:`list_env1s_coef`
       * :c:data:`list_env1s_coef`
       * :c:data:`list_env1s_coef`
       * :c:data:`list_env1s_size`
       * :c:data:`mu_erf`
       * :c:data:`n_points_final_grid`
       * :c:data:`n_pt_max_integrals`
       * :c:data:`nucl_coord`

    Needed by:

    .. hlist::
       :columns: 3

       * :c:data:`int2_grad1_u2e_ao`
       * :c:data:`int2_u2e_ao`


.. c:var:: double ir2_mu_short_du2_0


    File : :file:`lin_fc_rsdft.irp.f`

    .. code:: fortran

        double precision, allocatable	:: ir2_mu_short_du2_0	(ao_num,ao_num,n_points_final_grid)
        double precision, allocatable	:: ir2_mu_short_du2_x	(ao_num,ao_num,n_points_final_grid)
        double precision, allocatable	:: ir2_mu_short_du2_y	(ao_num,ao_num,n_points_final_grid)
        double precision, allocatable	:: ir2_mu_short_du2_z	(ao_num,ao_num,n_points_final_grid)
        double precision, allocatable	:: ir2_mu_short_du2_2	(ao_num,ao_num,n_points_final_grid)



    Ir2_Mu_short_Du2_0 = int dr2 phi_i(r2) phi_j(r2) [fc_env(r2)]^2 [(1 - erf(mu r_12)]^2

    Ir2_Mu_short_Du2_x = int dr2 phi_i(r2) phi_j(r2) [fc_env(r2)]^2 [(1 - erf(mu r_12)]^2 * x2
    Ir2_Mu_short_Du2_y = int dr2 phi_i(r2) phi_j(r2) [fc_env(r2)]^2 [(1 - erf(mu r_12)]^2 * y2
    Ir2_Mu_short_Du2_z = int dr2 phi_i(r2) phi_j(r2) [fc_env(r2)]^2 [(1 - erf(mu r_12)]^2 * z2

    Ir2_Mu_short_Du2_2 = int dr2 phi_i(r2) phi_j(r2) [fc_env(r2)]^2 [(1 - erf(mu r_12)]^2 * r2^2


    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`ao_coef_normalized_ordered_transp`
       * :c:data:`ao_expo_ordered_transp`
       * :c:data:`ao_nucl`
       * :c:data:`ao_num`
       * :c:data:`ao_overlap_abs`
       * :c:data:`ao_power`
       * :c:data:`ao_prim_num`
       * :c:data:`expo_gauss_1_erf_x_2`
       * :c:data:`expo_gauss_1_erf_x_2`
       * :c:data:`final_grid_points`
       * :c:data:`list_env1s_square_coef`
       * :c:data:`list_env1s_square_coef`
       * :c:data:`list_env1s_square_coef`
       * :c:data:`list_env1s_square_size`
       * :c:data:`n_points_final_grid`
       * :c:data:`ng_fit_jast`
       * :c:data:`nucl_coord`



.. c:var:: double ir2_mu_short_du2_2


    File : :file:`lin_fc_rsdft.irp.f`

    .. code:: fortran

        double precision, allocatable	:: ir2_mu_short_du2_0	(ao_num,ao_num,n_points_final_grid)
        double precision, allocatable	:: ir2_mu_short_du2_x	(ao_num,ao_num,n_points_final_grid)
        double precision, allocatable	:: ir2_mu_short_du2_y	(ao_num,ao_num,n_points_final_grid)
        double precision, allocatable	:: ir2_mu_short_du2_z	(ao_num,ao_num,n_points_final_grid)
        double precision, allocatable	:: ir2_mu_short_du2_2	(ao_num,ao_num,n_points_final_grid)



    Ir2_Mu_short_Du2_0 = int dr2 phi_i(r2) phi_j(r2) [fc_env(r2)]^2 [(1 - erf(mu r_12)]^2

    Ir2_Mu_short_Du2_x = int dr2 phi_i(r2) phi_j(r2) [fc_env(r2)]^2 [(1 - erf(mu r_12)]^2 * x2
    Ir2_Mu_short_Du2_y = int dr2 phi_i(r2) phi_j(r2) [fc_env(r2)]^2 [(1 - erf(mu r_12)]^2 * y2
    Ir2_Mu_short_Du2_z = int dr2 phi_i(r2) phi_j(r2) [fc_env(r2)]^2 [(1 - erf(mu r_12)]^2 * z2

    Ir2_Mu_short_Du2_2 = int dr2 phi_i(r2) phi_j(r2) [fc_env(r2)]^2 [(1 - erf(mu r_12)]^2 * r2^2


    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`ao_coef_normalized_ordered_transp`
       * :c:data:`ao_expo_ordered_transp`
       * :c:data:`ao_nucl`
       * :c:data:`ao_num`
       * :c:data:`ao_overlap_abs`
       * :c:data:`ao_power`
       * :c:data:`ao_prim_num`
       * :c:data:`expo_gauss_1_erf_x_2`
       * :c:data:`expo_gauss_1_erf_x_2`
       * :c:data:`final_grid_points`
       * :c:data:`list_env1s_square_coef`
       * :c:data:`list_env1s_square_coef`
       * :c:data:`list_env1s_square_coef`
       * :c:data:`list_env1s_square_size`
       * :c:data:`n_points_final_grid`
       * :c:data:`ng_fit_jast`
       * :c:data:`nucl_coord`



.. c:var:: double ir2_mu_short_du2_x


    File : :file:`lin_fc_rsdft.irp.f`

    .. code:: fortran

        double precision, allocatable	:: ir2_mu_short_du2_0	(ao_num,ao_num,n_points_final_grid)
        double precision, allocatable	:: ir2_mu_short_du2_x	(ao_num,ao_num,n_points_final_grid)
        double precision, allocatable	:: ir2_mu_short_du2_y	(ao_num,ao_num,n_points_final_grid)
        double precision, allocatable	:: ir2_mu_short_du2_z	(ao_num,ao_num,n_points_final_grid)
        double precision, allocatable	:: ir2_mu_short_du2_2	(ao_num,ao_num,n_points_final_grid)



    Ir2_Mu_short_Du2_0 = int dr2 phi_i(r2) phi_j(r2) [fc_env(r2)]^2 [(1 - erf(mu r_12)]^2

    Ir2_Mu_short_Du2_x = int dr2 phi_i(r2) phi_j(r2) [fc_env(r2)]^2 [(1 - erf(mu r_12)]^2 * x2
    Ir2_Mu_short_Du2_y = int dr2 phi_i(r2) phi_j(r2) [fc_env(r2)]^2 [(1 - erf(mu r_12)]^2 * y2
    Ir2_Mu_short_Du2_z = int dr2 phi_i(r2) phi_j(r2) [fc_env(r2)]^2 [(1 - erf(mu r_12)]^2 * z2

    Ir2_Mu_short_Du2_2 = int dr2 phi_i(r2) phi_j(r2) [fc_env(r2)]^2 [(1 - erf(mu r_12)]^2 * r2^2


    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`ao_coef_normalized_ordered_transp`
       * :c:data:`ao_expo_ordered_transp`
       * :c:data:`ao_nucl`
       * :c:data:`ao_num`
       * :c:data:`ao_overlap_abs`
       * :c:data:`ao_power`
       * :c:data:`ao_prim_num`
       * :c:data:`expo_gauss_1_erf_x_2`
       * :c:data:`expo_gauss_1_erf_x_2`
       * :c:data:`final_grid_points`
       * :c:data:`list_env1s_square_coef`
       * :c:data:`list_env1s_square_coef`
       * :c:data:`list_env1s_square_coef`
       * :c:data:`list_env1s_square_size`
       * :c:data:`n_points_final_grid`
       * :c:data:`ng_fit_jast`
       * :c:data:`nucl_coord`



.. c:var:: double ir2_mu_short_du2_y


    File : :file:`lin_fc_rsdft.irp.f`

    .. code:: fortran

        double precision, allocatable	:: ir2_mu_short_du2_0	(ao_num,ao_num,n_points_final_grid)
        double precision, allocatable	:: ir2_mu_short_du2_x	(ao_num,ao_num,n_points_final_grid)
        double precision, allocatable	:: ir2_mu_short_du2_y	(ao_num,ao_num,n_points_final_grid)
        double precision, allocatable	:: ir2_mu_short_du2_z	(ao_num,ao_num,n_points_final_grid)
        double precision, allocatable	:: ir2_mu_short_du2_2	(ao_num,ao_num,n_points_final_grid)



    Ir2_Mu_short_Du2_0 = int dr2 phi_i(r2) phi_j(r2) [fc_env(r2)]^2 [(1 - erf(mu r_12)]^2

    Ir2_Mu_short_Du2_x = int dr2 phi_i(r2) phi_j(r2) [fc_env(r2)]^2 [(1 - erf(mu r_12)]^2 * x2
    Ir2_Mu_short_Du2_y = int dr2 phi_i(r2) phi_j(r2) [fc_env(r2)]^2 [(1 - erf(mu r_12)]^2 * y2
    Ir2_Mu_short_Du2_z = int dr2 phi_i(r2) phi_j(r2) [fc_env(r2)]^2 [(1 - erf(mu r_12)]^2 * z2

    Ir2_Mu_short_Du2_2 = int dr2 phi_i(r2) phi_j(r2) [fc_env(r2)]^2 [(1 - erf(mu r_12)]^2 * r2^2


    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`ao_coef_normalized_ordered_transp`
       * :c:data:`ao_expo_ordered_transp`
       * :c:data:`ao_nucl`
       * :c:data:`ao_num`
       * :c:data:`ao_overlap_abs`
       * :c:data:`ao_power`
       * :c:data:`ao_prim_num`
       * :c:data:`expo_gauss_1_erf_x_2`
       * :c:data:`expo_gauss_1_erf_x_2`
       * :c:data:`final_grid_points`
       * :c:data:`list_env1s_square_coef`
       * :c:data:`list_env1s_square_coef`
       * :c:data:`list_env1s_square_coef`
       * :c:data:`list_env1s_square_size`
       * :c:data:`n_points_final_grid`
       * :c:data:`ng_fit_jast`
       * :c:data:`nucl_coord`



.. c:var:: double ir2_mu_short_du2_z


    File : :file:`lin_fc_rsdft.irp.f`

    .. code:: fortran

        double precision, allocatable	:: ir2_mu_short_du2_0	(ao_num,ao_num,n_points_final_grid)
        double precision, allocatable	:: ir2_mu_short_du2_x	(ao_num,ao_num,n_points_final_grid)
        double precision, allocatable	:: ir2_mu_short_du2_y	(ao_num,ao_num,n_points_final_grid)
        double precision, allocatable	:: ir2_mu_short_du2_z	(ao_num,ao_num,n_points_final_grid)
        double precision, allocatable	:: ir2_mu_short_du2_2	(ao_num,ao_num,n_points_final_grid)



    Ir2_Mu_short_Du2_0 = int dr2 phi_i(r2) phi_j(r2) [fc_env(r2)]^2 [(1 - erf(mu r_12)]^2

    Ir2_Mu_short_Du2_x = int dr2 phi_i(r2) phi_j(r2) [fc_env(r2)]^2 [(1 - erf(mu r_12)]^2 * x2
    Ir2_Mu_short_Du2_y = int dr2 phi_i(r2) phi_j(r2) [fc_env(r2)]^2 [(1 - erf(mu r_12)]^2 * y2
    Ir2_Mu_short_Du2_z = int dr2 phi_i(r2) phi_j(r2) [fc_env(r2)]^2 [(1 - erf(mu r_12)]^2 * z2

    Ir2_Mu_short_Du2_2 = int dr2 phi_i(r2) phi_j(r2) [fc_env(r2)]^2 [(1 - erf(mu r_12)]^2 * r2^2


    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`ao_coef_normalized_ordered_transp`
       * :c:data:`ao_expo_ordered_transp`
       * :c:data:`ao_nucl`
       * :c:data:`ao_num`
       * :c:data:`ao_overlap_abs`
       * :c:data:`ao_power`
       * :c:data:`ao_prim_num`
       * :c:data:`expo_gauss_1_erf_x_2`
       * :c:data:`expo_gauss_1_erf_x_2`
       * :c:data:`final_grid_points`
       * :c:data:`list_env1s_square_coef`
       * :c:data:`list_env1s_square_coef`
       * :c:data:`list_env1s_square_coef`
       * :c:data:`list_env1s_square_size`
       * :c:data:`n_points_final_grid`
       * :c:data:`ng_fit_jast`
       * :c:data:`nucl_coord`



.. c:var:: double j1e_coef


    File : :file:`jast_1e_param.irp.f`

    .. code:: fortran

        double precision, allocatable	:: j1e_expo	(j1e_size,nucl_num)
        double precision, allocatable	:: j1e_coef	(j1e_size,nucl_num)



    parameters of the 1e-Jastrow


    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`ezfio_filename`
       * :c:data:`j1e_size`
       * :c:data:`mpi_master`
       * :c:data:`nucl_charge`
       * :c:data:`nucl_num`

    Needed by:

    .. hlist::
       :columns: 3

       * :c:data:`j1e_gradx`
       * :c:data:`j1e_lapl`
       * :c:data:`j1e_val`


.. c:var:: double j1e_expo


    File : :file:`jast_1e_param.irp.f`

    .. code:: fortran

        double precision, allocatable	:: j1e_expo	(j1e_size,nucl_num)
        double precision, allocatable	:: j1e_coef	(j1e_size,nucl_num)



    parameters of the 1e-Jastrow


    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`ezfio_filename`
       * :c:data:`j1e_size`
       * :c:data:`mpi_master`
       * :c:data:`nucl_charge`
       * :c:data:`nucl_num`

    Needed by:

    .. hlist::
       :columns: 3

       * :c:data:`j1e_gradx`
       * :c:data:`j1e_lapl`
       * :c:data:`j1e_val`


.. c:var:: double j1e_gradx


    File : :file:`jast_1e.irp.f`

    .. code:: fortran

        double precision, allocatable	:: j1e_gradx	(n_points_final_grid)
        double precision, allocatable	:: j1e_grady	(n_points_final_grid)
        double precision, allocatable	:: j1e_gradz	(n_points_final_grid)



    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`ao_num`
       * :c:data:`aos_grad_in_r_array`
       * :c:data:`aos_in_r_array`
       * :c:data:`aos_in_r_array_transp`
       * :c:data:`elec_alpha_num`
       * :c:data:`elec_beta_num`
       * :c:data:`elec_num`
       * :c:data:`final_grid_points`
       * :c:data:`int2_grad1_u2e_ao`
       * :c:data:`int2_u2e_ao`
       * :c:data:`j1e_expo`
       * :c:data:`j1e_expo`
       * :c:data:`j1e_size`
       * :c:data:`j1e_type`
       * :c:data:`mo_coef`
       * :c:data:`mpi_master`
       * :c:data:`n_points_final_grid`
       * :c:data:`nucl_coord`
       * :c:data:`nucl_num`

    Needed by:

    .. hlist::
       :columns: 3

       * :c:data:`int2_grad1_u12_ao`
       * :c:data:`int2_grad1_u12_ao_num`
       * :c:data:`int2_grad1_u12_square_ao`


.. c:var:: double j1e_grady


    File : :file:`jast_1e.irp.f`

    .. code:: fortran

        double precision, allocatable	:: j1e_gradx	(n_points_final_grid)
        double precision, allocatable	:: j1e_grady	(n_points_final_grid)
        double precision, allocatable	:: j1e_gradz	(n_points_final_grid)



    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`ao_num`
       * :c:data:`aos_grad_in_r_array`
       * :c:data:`aos_in_r_array`
       * :c:data:`aos_in_r_array_transp`
       * :c:data:`elec_alpha_num`
       * :c:data:`elec_beta_num`
       * :c:data:`elec_num`
       * :c:data:`final_grid_points`
       * :c:data:`int2_grad1_u2e_ao`
       * :c:data:`int2_u2e_ao`
       * :c:data:`j1e_expo`
       * :c:data:`j1e_expo`
       * :c:data:`j1e_size`
       * :c:data:`j1e_type`
       * :c:data:`mo_coef`
       * :c:data:`mpi_master`
       * :c:data:`n_points_final_grid`
       * :c:data:`nucl_coord`
       * :c:data:`nucl_num`

    Needed by:

    .. hlist::
       :columns: 3

       * :c:data:`int2_grad1_u12_ao`
       * :c:data:`int2_grad1_u12_ao_num`
       * :c:data:`int2_grad1_u12_square_ao`


.. c:var:: double j1e_gradz


    File : :file:`jast_1e.irp.f`

    .. code:: fortran

        double precision, allocatable	:: j1e_gradx	(n_points_final_grid)
        double precision, allocatable	:: j1e_grady	(n_points_final_grid)
        double precision, allocatable	:: j1e_gradz	(n_points_final_grid)



    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`ao_num`
       * :c:data:`aos_grad_in_r_array`
       * :c:data:`aos_in_r_array`
       * :c:data:`aos_in_r_array_transp`
       * :c:data:`elec_alpha_num`
       * :c:data:`elec_beta_num`
       * :c:data:`elec_num`
       * :c:data:`final_grid_points`
       * :c:data:`int2_grad1_u2e_ao`
       * :c:data:`int2_u2e_ao`
       * :c:data:`j1e_expo`
       * :c:data:`j1e_expo`
       * :c:data:`j1e_size`
       * :c:data:`j1e_type`
       * :c:data:`mo_coef`
       * :c:data:`mpi_master`
       * :c:data:`n_points_final_grid`
       * :c:data:`nucl_coord`
       * :c:data:`nucl_num`

    Needed by:

    .. hlist::
       :columns: 3

       * :c:data:`int2_grad1_u12_ao`
       * :c:data:`int2_grad1_u12_ao_num`
       * :c:data:`int2_grad1_u12_square_ao`


.. c:var:: double j1e_lapl


    File : :file:`jast_1e.irp.f`

    .. code:: fortran

        double precision, allocatable	:: j1e_lapl	(n_points_final_grid)



    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`final_grid_points`
       * :c:data:`j1e_expo`
       * :c:data:`j1e_expo`
       * :c:data:`j1e_size`
       * :c:data:`j1e_type`
       * :c:data:`n_points_final_grid`
       * :c:data:`nucl_coord`
       * :c:data:`nucl_num`



.. c:var:: double j1e_val


    File : :file:`jast_1e.irp.f`

    .. code:: fortran

        double precision, allocatable	:: j1e_val	(n_points_final_grid)



    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`final_grid_points`
       * :c:data:`j1e_expo`
       * :c:data:`j1e_expo`
       * :c:data:`j1e_size`
       * :c:data:`j1e_type`
       * :c:data:`n_points_final_grid`
       * :c:data:`nucl_coord`
       * :c:data:`nucl_num`



.. c:var:: double jbh_c


    File : :file:`bh_param.irp.f`

    .. code:: fortran

        double precision, allocatable	:: jbh_ee	(nucl_num)
        double precision, allocatable	:: jbh_en	(nucl_num)
        double precision, allocatable	:: jbh_c	(jBH_size,nucl_num)
        integer, allocatable	:: jbh_m	(jBH_size,nucl_num)
        integer, allocatable	:: jbh_n	(jBH_size,nucl_num)
        integer, allocatable	:: jbh_o	(jBH_size,nucl_num)



    parameters of Boys-Handy-Jastrow


    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`ezfio_filename`
       * :c:data:`jbh_size`
       * :c:data:`mpi_master`
       * :c:data:`nucl_label`
       * :c:data:`nucl_num`

    Needed by:

    .. hlist::
       :columns: 3

       * :c:data:`int2_grad1_u12_ao_num`


.. c:var:: double jbh_ee


    File : :file:`bh_param.irp.f`

    .. code:: fortran

        double precision, allocatable	:: jbh_ee	(nucl_num)
        double precision, allocatable	:: jbh_en	(nucl_num)
        double precision, allocatable	:: jbh_c	(jBH_size,nucl_num)
        integer, allocatable	:: jbh_m	(jBH_size,nucl_num)
        integer, allocatable	:: jbh_n	(jBH_size,nucl_num)
        integer, allocatable	:: jbh_o	(jBH_size,nucl_num)



    parameters of Boys-Handy-Jastrow


    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`ezfio_filename`
       * :c:data:`jbh_size`
       * :c:data:`mpi_master`
       * :c:data:`nucl_label`
       * :c:data:`nucl_num`

    Needed by:

    .. hlist::
       :columns: 3

       * :c:data:`int2_grad1_u12_ao_num`


.. c:var:: double jbh_en


    File : :file:`bh_param.irp.f`

    .. code:: fortran

        double precision, allocatable	:: jbh_ee	(nucl_num)
        double precision, allocatable	:: jbh_en	(nucl_num)
        double precision, allocatable	:: jbh_c	(jBH_size,nucl_num)
        integer, allocatable	:: jbh_m	(jBH_size,nucl_num)
        integer, allocatable	:: jbh_n	(jBH_size,nucl_num)
        integer, allocatable	:: jbh_o	(jBH_size,nucl_num)



    parameters of Boys-Handy-Jastrow


    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`ezfio_filename`
       * :c:data:`jbh_size`
       * :c:data:`mpi_master`
       * :c:data:`nucl_label`
       * :c:data:`nucl_num`

    Needed by:

    .. hlist::
       :columns: 3

       * :c:data:`int2_grad1_u12_ao_num`


.. c:var:: int jbh_m


    File : :file:`bh_param.irp.f`

    .. code:: fortran

        double precision, allocatable	:: jbh_ee	(nucl_num)
        double precision, allocatable	:: jbh_en	(nucl_num)
        double precision, allocatable	:: jbh_c	(jBH_size,nucl_num)
        integer, allocatable	:: jbh_m	(jBH_size,nucl_num)
        integer, allocatable	:: jbh_n	(jBH_size,nucl_num)
        integer, allocatable	:: jbh_o	(jBH_size,nucl_num)



    parameters of Boys-Handy-Jastrow


    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`ezfio_filename`
       * :c:data:`jbh_size`
       * :c:data:`mpi_master`
       * :c:data:`nucl_label`
       * :c:data:`nucl_num`

    Needed by:

    .. hlist::
       :columns: 3

       * :c:data:`int2_grad1_u12_ao_num`


.. c:var:: int jbh_n


    File : :file:`bh_param.irp.f`

    .. code:: fortran

        double precision, allocatable	:: jbh_ee	(nucl_num)
        double precision, allocatable	:: jbh_en	(nucl_num)
        double precision, allocatable	:: jbh_c	(jBH_size,nucl_num)
        integer, allocatable	:: jbh_m	(jBH_size,nucl_num)
        integer, allocatable	:: jbh_n	(jBH_size,nucl_num)
        integer, allocatable	:: jbh_o	(jBH_size,nucl_num)



    parameters of Boys-Handy-Jastrow


    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`ezfio_filename`
       * :c:data:`jbh_size`
       * :c:data:`mpi_master`
       * :c:data:`nucl_label`
       * :c:data:`nucl_num`

    Needed by:

    .. hlist::
       :columns: 3

       * :c:data:`int2_grad1_u12_ao_num`


.. c:var:: int jbh_o


    File : :file:`bh_param.irp.f`

    .. code:: fortran

        double precision, allocatable	:: jbh_ee	(nucl_num)
        double precision, allocatable	:: jbh_en	(nucl_num)
        double precision, allocatable	:: jbh_c	(jBH_size,nucl_num)
        integer, allocatable	:: jbh_m	(jBH_size,nucl_num)
        integer, allocatable	:: jbh_n	(jBH_size,nucl_num)
        integer, allocatable	:: jbh_o	(jBH_size,nucl_num)



    parameters of Boys-Handy-Jastrow


    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`ezfio_filename`
       * :c:data:`jbh_size`
       * :c:data:`mpi_master`
       * :c:data:`nucl_label`
       * :c:data:`nucl_num`

    Needed by:

    .. hlist::
       :columns: 3

       * :c:data:`int2_grad1_u12_ao_num`


.. c:var:: double leigvec_ht


    File : :file:`htilde_mat.irp.f`

    .. code:: fortran

        double precision, allocatable	:: h_non_hermit	(n_mat,n_mat)
        double precision, allocatable	:: h_non_hermit_transp	(n_mat,n_mat)
        double precision, allocatable	:: reigvec_ht	(n_mat,n_mat)
        double precision, allocatable	:: leigvec_ht	(n_mat,n_mat)
        double precision, allocatable	:: eigval_ht	(n_mat)
        integer	:: n_real_ht



    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`n_mat`



.. c:var:: double list_comb_thr_b2_cent


    File : :file:`listj1b_sorted.irp.f`

    .. code:: fortran

        double precision, allocatable	:: list_comb_thr_b2_coef	(max_List_comb_thr_b2_size,ao_num,ao_num)
        double precision, allocatable	:: list_comb_thr_b2_expo	(max_List_comb_thr_b2_size,ao_num,ao_num)
        double precision, allocatable	:: list_comb_thr_b2_cent	(3,max_List_comb_thr_b2_size,ao_num,ao_num)
        double precision, allocatable	:: ao_abs_comb_b2_env	(max_List_comb_thr_b2_size,ao_num,ao_num)



    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`ao_num`
       * :c:data:`aos_in_r_array_extra_transp`
       * :c:data:`final_grid_points_extra`
       * :c:data:`list_comb_thr_b2_size`
       * :c:data:`list_env1s_coef`
       * :c:data:`list_env1s_size`
       * :c:data:`n_points_extra_final_grid`
       * :c:data:`thrsh_cycle_tc`

    Needed by:

    .. hlist::
       :columns: 3

       * :c:data:`v_ij_erf_rk_cst_mu_env_test`
       * :c:data:`v_ij_u_cst_mu_env_ng_1_test`
       * :c:data:`v_ij_u_cst_mu_env_test`
       * :c:data:`x_v_ij_erf_rk_cst_mu_env_test`


.. c:var:: double list_comb_thr_b2_coef


    File : :file:`listj1b_sorted.irp.f`

    .. code:: fortran

        double precision, allocatable	:: list_comb_thr_b2_coef	(max_List_comb_thr_b2_size,ao_num,ao_num)
        double precision, allocatable	:: list_comb_thr_b2_expo	(max_List_comb_thr_b2_size,ao_num,ao_num)
        double precision, allocatable	:: list_comb_thr_b2_cent	(3,max_List_comb_thr_b2_size,ao_num,ao_num)
        double precision, allocatable	:: ao_abs_comb_b2_env	(max_List_comb_thr_b2_size,ao_num,ao_num)



    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`ao_num`
       * :c:data:`aos_in_r_array_extra_transp`
       * :c:data:`final_grid_points_extra`
       * :c:data:`list_comb_thr_b2_size`
       * :c:data:`list_env1s_coef`
       * :c:data:`list_env1s_size`
       * :c:data:`n_points_extra_final_grid`
       * :c:data:`thrsh_cycle_tc`

    Needed by:

    .. hlist::
       :columns: 3

       * :c:data:`v_ij_erf_rk_cst_mu_env_test`
       * :c:data:`v_ij_u_cst_mu_env_ng_1_test`
       * :c:data:`v_ij_u_cst_mu_env_test`
       * :c:data:`x_v_ij_erf_rk_cst_mu_env_test`


.. c:var:: double list_comb_thr_b2_expo


    File : :file:`listj1b_sorted.irp.f`

    .. code:: fortran

        double precision, allocatable	:: list_comb_thr_b2_coef	(max_List_comb_thr_b2_size,ao_num,ao_num)
        double precision, allocatable	:: list_comb_thr_b2_expo	(max_List_comb_thr_b2_size,ao_num,ao_num)
        double precision, allocatable	:: list_comb_thr_b2_cent	(3,max_List_comb_thr_b2_size,ao_num,ao_num)
        double precision, allocatable	:: ao_abs_comb_b2_env	(max_List_comb_thr_b2_size,ao_num,ao_num)



    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`ao_num`
       * :c:data:`aos_in_r_array_extra_transp`
       * :c:data:`final_grid_points_extra`
       * :c:data:`list_comb_thr_b2_size`
       * :c:data:`list_env1s_coef`
       * :c:data:`list_env1s_size`
       * :c:data:`n_points_extra_final_grid`
       * :c:data:`thrsh_cycle_tc`

    Needed by:

    .. hlist::
       :columns: 3

       * :c:data:`v_ij_erf_rk_cst_mu_env_test`
       * :c:data:`v_ij_u_cst_mu_env_ng_1_test`
       * :c:data:`v_ij_u_cst_mu_env_test`
       * :c:data:`x_v_ij_erf_rk_cst_mu_env_test`


.. c:var:: int list_comb_thr_b2_size


    File : :file:`listj1b_sorted.irp.f`

    .. code:: fortran

        integer(size_t), allocatable	:: list_comb_thr_b2_size	(ao_num,ao_num)
        integer(size_t)	:: max_list_comb_thr_b2_size



    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`ao_num`
       * :c:data:`aos_in_r_array_extra_transp`
       * :c:data:`final_grid_points_extra`
       * :c:data:`list_env1s_coef`
       * :c:data:`list_env1s_size`
       * :c:data:`n_points_extra_final_grid`
       * :c:data:`thrsh_cycle_tc`

    Needed by:

    .. hlist::
       :columns: 3

       * :c:data:`list_comb_thr_b2_coef`
       * :c:data:`v_ij_erf_rk_cst_mu_env_test`
       * :c:data:`v_ij_u_cst_mu_env_ng_1_test`
       * :c:data:`v_ij_u_cst_mu_env_test`
       * :c:data:`x_v_ij_erf_rk_cst_mu_env_test`


.. c:var:: double list_comb_thr_b3_cent


    File : :file:`listj1b_sorted.irp.f`

    .. code:: fortran

        double precision, allocatable	:: list_comb_thr_b3_coef	(max_List_comb_thr_b3_size,ao_num,ao_num)
        double precision, allocatable	:: list_comb_thr_b3_expo	(max_List_comb_thr_b3_size,ao_num,ao_num)
        double precision, allocatable	:: list_comb_thr_b3_cent	(3,max_List_comb_thr_b3_size,ao_num,ao_num)
        double precision, allocatable	:: ao_abs_comb_b3_env	(max_List_comb_thr_b3_size,ao_num,ao_num)



    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`ao_num`
       * :c:data:`aos_in_r_array_extra_transp`
       * :c:data:`final_grid_points_extra`
       * :c:data:`list_comb_thr_b3_size`
       * :c:data:`list_env1s_square_coef`
       * :c:data:`list_env1s_square_size`
       * :c:data:`n_points_extra_final_grid`
       * :c:data:`thrsh_cycle_tc`

    Needed by:

    .. hlist::
       :columns: 3

       * :c:data:`int2_grad1u2_grad2u2_env2_test`
       * :c:data:`int2_grad1u2_grad2u2_env2_test_v`
       * :c:data:`int2_u2_env2_test`
       * :c:data:`int2_u_grad1u_env2_test`
       * :c:data:`int2_u_grad1u_x_env2_test`


.. c:var:: double list_comb_thr_b3_coef


    File : :file:`listj1b_sorted.irp.f`

    .. code:: fortran

        double precision, allocatable	:: list_comb_thr_b3_coef	(max_List_comb_thr_b3_size,ao_num,ao_num)
        double precision, allocatable	:: list_comb_thr_b3_expo	(max_List_comb_thr_b3_size,ao_num,ao_num)
        double precision, allocatable	:: list_comb_thr_b3_cent	(3,max_List_comb_thr_b3_size,ao_num,ao_num)
        double precision, allocatable	:: ao_abs_comb_b3_env	(max_List_comb_thr_b3_size,ao_num,ao_num)



    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`ao_num`
       * :c:data:`aos_in_r_array_extra_transp`
       * :c:data:`final_grid_points_extra`
       * :c:data:`list_comb_thr_b3_size`
       * :c:data:`list_env1s_square_coef`
       * :c:data:`list_env1s_square_size`
       * :c:data:`n_points_extra_final_grid`
       * :c:data:`thrsh_cycle_tc`

    Needed by:

    .. hlist::
       :columns: 3

       * :c:data:`int2_grad1u2_grad2u2_env2_test`
       * :c:data:`int2_grad1u2_grad2u2_env2_test_v`
       * :c:data:`int2_u2_env2_test`
       * :c:data:`int2_u_grad1u_env2_test`
       * :c:data:`int2_u_grad1u_x_env2_test`


.. c:var:: double list_comb_thr_b3_expo


    File : :file:`listj1b_sorted.irp.f`

    .. code:: fortran

        double precision, allocatable	:: list_comb_thr_b3_coef	(max_List_comb_thr_b3_size,ao_num,ao_num)
        double precision, allocatable	:: list_comb_thr_b3_expo	(max_List_comb_thr_b3_size,ao_num,ao_num)
        double precision, allocatable	:: list_comb_thr_b3_cent	(3,max_List_comb_thr_b3_size,ao_num,ao_num)
        double precision, allocatable	:: ao_abs_comb_b3_env	(max_List_comb_thr_b3_size,ao_num,ao_num)



    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`ao_num`
       * :c:data:`aos_in_r_array_extra_transp`
       * :c:data:`final_grid_points_extra`
       * :c:data:`list_comb_thr_b3_size`
       * :c:data:`list_env1s_square_coef`
       * :c:data:`list_env1s_square_size`
       * :c:data:`n_points_extra_final_grid`
       * :c:data:`thrsh_cycle_tc`

    Needed by:

    .. hlist::
       :columns: 3

       * :c:data:`int2_grad1u2_grad2u2_env2_test`
       * :c:data:`int2_grad1u2_grad2u2_env2_test_v`
       * :c:data:`int2_u2_env2_test`
       * :c:data:`int2_u_grad1u_env2_test`
       * :c:data:`int2_u_grad1u_x_env2_test`


.. c:var:: int list_comb_thr_b3_size


    File : :file:`listj1b_sorted.irp.f`

    .. code:: fortran

        integer(size_t), allocatable	:: list_comb_thr_b3_size	(ao_num,ao_num)
        integer(size_t)	:: max_list_comb_thr_b3_size



    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`ao_num`
       * :c:data:`aos_in_r_array_extra_transp`
       * :c:data:`final_grid_points_extra`
       * :c:data:`list_env1s_square_coef`
       * :c:data:`list_env1s_square_size`
       * :c:data:`n_points_extra_final_grid`
       * :c:data:`thrsh_cycle_tc`

    Needed by:

    .. hlist::
       :columns: 3

       * :c:data:`int2_grad1u2_grad2u2_env2_test`
       * :c:data:`int2_grad1u2_grad2u2_env2_test_v`
       * :c:data:`int2_u2_env2_test`
       * :c:data:`int2_u_grad1u_env2_test`
       * :c:data:`int2_u_grad1u_x_env2_test`
       * :c:data:`list_comb_thr_b3_coef`


.. c:var:: int list_env1s


    File : :file:`listj1b.irp.f`

    .. code:: fortran

        integer, allocatable	:: list_env1s	(nucl_num,List_env1s_size)



    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`list_env1s_size`
       * :c:data:`nucl_num`

    Needed by:

    .. hlist::
       :columns: 3

       * :c:data:`env_grad`
       * :c:data:`grad1_u12_num`
       * :c:data:`list_env1s_coef`


.. c:var:: double list_env1s_cent


    File : :file:`listj1b.irp.f`

    .. code:: fortran

        double precision, allocatable	:: list_env1s_coef	(List_env1s_size)
        double precision, allocatable	:: list_env1s_expo	(List_env1s_size)
        double precision, allocatable	:: list_env1s_cent	(3,List_env1s_size)



    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`env_expo`
       * :c:data:`env_expo`
       * :c:data:`env_type`
       * :c:data:`list_env1s`
       * :c:data:`list_env1s_size`
       * :c:data:`nucl_coord`
       * :c:data:`nucl_num`

    Needed by:

    .. hlist::
       :columns: 3

       * :c:data:`ir2_mu_gauss_du`
       * :c:data:`ir2_mu_long_du_0`
       * :c:data:`list_comb_thr_b2_coef`
       * :c:data:`list_comb_thr_b2_size`
       * :c:data:`v_ij_erf_rk_cst_mu_env`
       * :c:data:`v_ij_u_cst_mu_env_an`
       * :c:data:`v_ij_u_cst_mu_env_an_old`
       * :c:data:`v_ij_u_cst_mu_env_fit`
       * :c:data:`x_v_ij_erf_rk_cst_mu_env`


.. c:var:: double list_env1s_coef


    File : :file:`listj1b.irp.f`

    .. code:: fortran

        double precision, allocatable	:: list_env1s_coef	(List_env1s_size)
        double precision, allocatable	:: list_env1s_expo	(List_env1s_size)
        double precision, allocatable	:: list_env1s_cent	(3,List_env1s_size)



    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`env_expo`
       * :c:data:`env_expo`
       * :c:data:`env_type`
       * :c:data:`list_env1s`
       * :c:data:`list_env1s_size`
       * :c:data:`nucl_coord`
       * :c:data:`nucl_num`

    Needed by:

    .. hlist::
       :columns: 3

       * :c:data:`ir2_mu_gauss_du`
       * :c:data:`ir2_mu_long_du_0`
       * :c:data:`list_comb_thr_b2_coef`
       * :c:data:`list_comb_thr_b2_size`
       * :c:data:`v_ij_erf_rk_cst_mu_env`
       * :c:data:`v_ij_u_cst_mu_env_an`
       * :c:data:`v_ij_u_cst_mu_env_an_old`
       * :c:data:`v_ij_u_cst_mu_env_fit`
       * :c:data:`x_v_ij_erf_rk_cst_mu_env`


.. c:var:: double list_env1s_expo


    File : :file:`listj1b.irp.f`

    .. code:: fortran

        double precision, allocatable	:: list_env1s_coef	(List_env1s_size)
        double precision, allocatable	:: list_env1s_expo	(List_env1s_size)
        double precision, allocatable	:: list_env1s_cent	(3,List_env1s_size)



    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`env_expo`
       * :c:data:`env_expo`
       * :c:data:`env_type`
       * :c:data:`list_env1s`
       * :c:data:`list_env1s_size`
       * :c:data:`nucl_coord`
       * :c:data:`nucl_num`

    Needed by:

    .. hlist::
       :columns: 3

       * :c:data:`ir2_mu_gauss_du`
       * :c:data:`ir2_mu_long_du_0`
       * :c:data:`list_comb_thr_b2_coef`
       * :c:data:`list_comb_thr_b2_size`
       * :c:data:`v_ij_erf_rk_cst_mu_env`
       * :c:data:`v_ij_u_cst_mu_env_an`
       * :c:data:`v_ij_u_cst_mu_env_an_old`
       * :c:data:`v_ij_u_cst_mu_env_fit`
       * :c:data:`x_v_ij_erf_rk_cst_mu_env`


.. c:var:: int list_env1s_size


    File : :file:`listj1b.irp.f`

    .. code:: fortran

        integer	:: list_env1s_size



    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`env_type`
       * :c:data:`nucl_num`

    Needed by:

    .. hlist::
       :columns: 3

       * :c:data:`env_grad`
       * :c:data:`grad1_u12_num`
       * :c:data:`ir2_mu_gauss_du`
       * :c:data:`ir2_mu_long_du_0`
       * :c:data:`list_comb_thr_b2_coef`
       * :c:data:`list_comb_thr_b2_size`
       * :c:data:`list_env1s`
       * :c:data:`list_env1s_coef`
       * :c:data:`v_ij_erf_rk_cst_mu_env`
       * :c:data:`v_ij_u_cst_mu_env_an`
       * :c:data:`v_ij_u_cst_mu_env_an_old`
       * :c:data:`v_ij_u_cst_mu_env_fit`
       * :c:data:`x_v_ij_erf_rk_cst_mu_env`


.. c:var:: int list_env1s_square


    File : :file:`listj1b.irp.f`

    .. code:: fortran

        integer, allocatable	:: list_env1s_square	(nucl_num,List_env1s_square_size)



    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`list_env1s_square_size`
       * :c:data:`nucl_num`

    Needed by:

    .. hlist::
       :columns: 3

       * :c:data:`list_env1s_square_coef`


.. c:var:: double list_env1s_square_cent


    File : :file:`listj1b.irp.f`

    .. code:: fortran

        double precision, allocatable	:: list_env1s_square_coef	(List_env1s_square_size)
        double precision, allocatable	:: list_env1s_square_expo	(List_env1s_square_size)
        double precision, allocatable	:: list_env1s_square_cent	(3,List_env1s_square_size)



    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`env_expo`
       * :c:data:`env_expo`
       * :c:data:`env_type`
       * :c:data:`list_env1s_square`
       * :c:data:`list_env1s_square_size`
       * :c:data:`nucl_coord`
       * :c:data:`nucl_num`

    Needed by:

    .. hlist::
       :columns: 3

       * :c:data:`env_square_grad`
       * :c:data:`int2_grad1u2_grad2u2_env2`
       * :c:data:`int2_u2_env2`
       * :c:data:`int2_u_grad1u_env2`
       * :c:data:`int2_u_grad1u_x_env2`
       * :c:data:`ir2_mu_gauss_du2`
       * :c:data:`ir2_mu_long_du2_0`
       * :c:data:`ir2_mu_short_du2_0`
       * :c:data:`list_comb_thr_b3_coef`
       * :c:data:`list_comb_thr_b3_size`


.. c:var:: double list_env1s_square_coef


    File : :file:`listj1b.irp.f`

    .. code:: fortran

        double precision, allocatable	:: list_env1s_square_coef	(List_env1s_square_size)
        double precision, allocatable	:: list_env1s_square_expo	(List_env1s_square_size)
        double precision, allocatable	:: list_env1s_square_cent	(3,List_env1s_square_size)



    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`env_expo`
       * :c:data:`env_expo`
       * :c:data:`env_type`
       * :c:data:`list_env1s_square`
       * :c:data:`list_env1s_square_size`
       * :c:data:`nucl_coord`
       * :c:data:`nucl_num`

    Needed by:

    .. hlist::
       :columns: 3

       * :c:data:`env_square_grad`
       * :c:data:`int2_grad1u2_grad2u2_env2`
       * :c:data:`int2_u2_env2`
       * :c:data:`int2_u_grad1u_env2`
       * :c:data:`int2_u_grad1u_x_env2`
       * :c:data:`ir2_mu_gauss_du2`
       * :c:data:`ir2_mu_long_du2_0`
       * :c:data:`ir2_mu_short_du2_0`
       * :c:data:`list_comb_thr_b3_coef`
       * :c:data:`list_comb_thr_b3_size`


.. c:var:: double list_env1s_square_expo


    File : :file:`listj1b.irp.f`

    .. code:: fortran

        double precision, allocatable	:: list_env1s_square_coef	(List_env1s_square_size)
        double precision, allocatable	:: list_env1s_square_expo	(List_env1s_square_size)
        double precision, allocatable	:: list_env1s_square_cent	(3,List_env1s_square_size)



    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`env_expo`
       * :c:data:`env_expo`
       * :c:data:`env_type`
       * :c:data:`list_env1s_square`
       * :c:data:`list_env1s_square_size`
       * :c:data:`nucl_coord`
       * :c:data:`nucl_num`

    Needed by:

    .. hlist::
       :columns: 3

       * :c:data:`env_square_grad`
       * :c:data:`int2_grad1u2_grad2u2_env2`
       * :c:data:`int2_u2_env2`
       * :c:data:`int2_u_grad1u_env2`
       * :c:data:`int2_u_grad1u_x_env2`
       * :c:data:`ir2_mu_gauss_du2`
       * :c:data:`ir2_mu_long_du2_0`
       * :c:data:`ir2_mu_short_du2_0`
       * :c:data:`list_comb_thr_b3_coef`
       * :c:data:`list_comb_thr_b3_size`


.. c:var:: int list_env1s_square_size


    File : :file:`listj1b.irp.f`

    .. code:: fortran

        integer	:: list_env1s_square_size



    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`env_type`
       * :c:data:`nucl_num`

    Needed by:

    .. hlist::
       :columns: 3

       * :c:data:`env_square_grad`
       * :c:data:`int2_grad1u2_grad2u2_env2`
       * :c:data:`int2_u2_env2`
       * :c:data:`int2_u_grad1u_env2`
       * :c:data:`int2_u_grad1u_x_env2`
       * :c:data:`ir2_mu_gauss_du2`
       * :c:data:`ir2_mu_long_du2_0`
       * :c:data:`ir2_mu_short_du2_0`
       * :c:data:`list_comb_thr_b3_coef`
       * :c:data:`list_comb_thr_b3_size`
       * :c:data:`list_env1s_square`
       * :c:data:`list_env1s_square_coef`


.. c:var:: int max_list_comb_thr_b2_size


    File : :file:`listj1b_sorted.irp.f`

    .. code:: fortran

        integer(size_t), allocatable	:: list_comb_thr_b2_size	(ao_num,ao_num)
        integer(size_t)	:: max_list_comb_thr_b2_size



    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`ao_num`
       * :c:data:`aos_in_r_array_extra_transp`
       * :c:data:`final_grid_points_extra`
       * :c:data:`list_env1s_coef`
       * :c:data:`list_env1s_size`
       * :c:data:`n_points_extra_final_grid`
       * :c:data:`thrsh_cycle_tc`

    Needed by:

    .. hlist::
       :columns: 3

       * :c:data:`list_comb_thr_b2_coef`
       * :c:data:`v_ij_erf_rk_cst_mu_env_test`
       * :c:data:`v_ij_u_cst_mu_env_ng_1_test`
       * :c:data:`v_ij_u_cst_mu_env_test`
       * :c:data:`x_v_ij_erf_rk_cst_mu_env_test`


.. c:var:: int max_list_comb_thr_b3_size


    File : :file:`listj1b_sorted.irp.f`

    .. code:: fortran

        integer(size_t), allocatable	:: list_comb_thr_b3_size	(ao_num,ao_num)
        integer(size_t)	:: max_list_comb_thr_b3_size



    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`ao_num`
       * :c:data:`aos_in_r_array_extra_transp`
       * :c:data:`final_grid_points_extra`
       * :c:data:`list_env1s_square_coef`
       * :c:data:`list_env1s_square_size`
       * :c:data:`n_points_extra_final_grid`
       * :c:data:`thrsh_cycle_tc`

    Needed by:

    .. hlist::
       :columns: 3

       * :c:data:`int2_grad1u2_grad2u2_env2_test`
       * :c:data:`int2_grad1u2_grad2u2_env2_test_v`
       * :c:data:`int2_u2_env2_test`
       * :c:data:`int2_u_grad1u_env2_test`
       * :c:data:`int2_u_grad1u_x_env2_test`
       * :c:data:`list_comb_thr_b3_coef`


.. c:var:: int max_n_pts_grid_ao_prod


    File : :file:`list_grid.irp.f`

    .. code:: fortran

        integer(size_t), allocatable	:: n_pts_grid_ao_prod	(ao_num,ao_num)
        integer(size_t)	:: max_n_pts_grid_ao_prod



    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`ao_coef_normalized_ordered_transp`
       * :c:data:`ao_expo_ordered_transp`
       * :c:data:`ao_nucl`
       * :c:data:`ao_num`
       * :c:data:`ao_overlap_abs`
       * :c:data:`ao_overlap_abs_grid`
       * :c:data:`ao_power`
       * :c:data:`ao_prim_num`
       * :c:data:`ao_prod_center`
       * :c:data:`ao_prod_sigma`
       * :c:data:`expo_good_j_mu_1gauss`
       * :c:data:`final_grid_points`
       * :c:data:`n_points_final_grid`
       * :c:data:`nucl_coord`



.. c:var:: double mo_bi_orth_bipole_x


    File : :file:`one_e_bi_ort.irp.f`

    .. code:: fortran

        double precision, allocatable	:: mo_bi_orth_bipole_x	(mo_num,mo_num)
        double precision, allocatable	:: mo_bi_orth_bipole_y	(mo_num,mo_num)
        double precision, allocatable	:: mo_bi_orth_bipole_z	(mo_num,mo_num)


    array of the integrals of Left MO_i * x Right MO_j
    array of the integrals of Left MO_i * y Right MO_j
    array of the integrals of Left MO_i * z Right MO_j

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`ao_dipole_x`
       * :c:data:`ao_num`
       * :c:data:`mo_l_coef`
       * :c:data:`mo_num`
       * :c:data:`mo_r_coef`



.. c:var:: double mo_bi_orth_bipole_y


    File : :file:`one_e_bi_ort.irp.f`

    .. code:: fortran

        double precision, allocatable	:: mo_bi_orth_bipole_x	(mo_num,mo_num)
        double precision, allocatable	:: mo_bi_orth_bipole_y	(mo_num,mo_num)
        double precision, allocatable	:: mo_bi_orth_bipole_z	(mo_num,mo_num)


    array of the integrals of Left MO_i * x Right MO_j
    array of the integrals of Left MO_i * y Right MO_j
    array of the integrals of Left MO_i * z Right MO_j

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`ao_dipole_x`
       * :c:data:`ao_num`
       * :c:data:`mo_l_coef`
       * :c:data:`mo_num`
       * :c:data:`mo_r_coef`



.. c:var:: double mo_bi_orth_bipole_z


    File : :file:`one_e_bi_ort.irp.f`

    .. code:: fortran

        double precision, allocatable	:: mo_bi_orth_bipole_x	(mo_num,mo_num)
        double precision, allocatable	:: mo_bi_orth_bipole_y	(mo_num,mo_num)
        double precision, allocatable	:: mo_bi_orth_bipole_z	(mo_num,mo_num)


    array of the integrals of Left MO_i * x Right MO_j
    array of the integrals of Left MO_i * y Right MO_j
    array of the integrals of Left MO_i * z Right MO_j

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`ao_dipole_x`
       * :c:data:`ao_num`
       * :c:data:`mo_l_coef`
       * :c:data:`mo_num`
       * :c:data:`mo_r_coef`



.. c:var:: double mo_bi_ortho_coul_e


    File : :file:`biorthog_mo_for_h.irp.f`

    .. code:: fortran

        double precision, allocatable	:: mo_bi_ortho_coul_e	(mo_num,mo_num,mo_num,mo_num)



    mo_bi_ortho_coul_e(k,l,i,j) = < k l | 1/r12 | i j > where i,j are right MOs and k,l are left MOs


    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`mo_bi_ortho_coul_e_chemist`
       * :c:data:`mo_num`



.. c:var:: double mo_bi_ortho_coul_e_chemist


    File : :file:`biorthog_mo_for_h.irp.f`

    .. code:: fortran

        double precision, allocatable	:: mo_bi_ortho_coul_e_chemist	(mo_num,mo_num,mo_num,mo_num)



    mo_bi_ortho_coul_e_chemist(k,i,l,j) = < k l | 1/r12 | i j > where i,j are right MOs and k,l are left MOs


    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`ao_num`
       * :c:data:`ao_two_e_coul`
       * :c:data:`mo_l_coef_transp`
       * :c:data:`mo_num`
       * :c:data:`mo_r_coef_transp`

    Needed by:

    .. hlist::
       :columns: 3

       * :c:data:`mo_bi_ortho_coul_e`


.. c:var:: double mo_bi_ortho_eri_two_e_chemist


    File : :file:`total_twoe_pot.irp.f`

    .. code:: fortran

        double precision, allocatable	:: mo_bi_ortho_eri_two_e_chemist	(mo_num,mo_num,mo_num,mo_num)



    mo_bi_ortho_eri_two_e_chemist(k,i,l,j) = <k l|V(r_12)|i j> where i,j are right MOs and k,l are left MOs


    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`ao_num`
       * :c:data:`cholesky_ao_num`
       * :c:data:`cholesky_ao_transp`
       * :c:data:`mo_l_coef`
       * :c:data:`mo_num`
       * :c:data:`mo_r_coef`

    Needed by:

    .. hlist::
       :columns: 3

       * :c:data:`mo_bi_ortho_tc_two_e_chemist`


.. c:var:: double mo_bi_ortho_one_e


    File : :file:`biorthog_mo_for_h.irp.f`

    .. code:: fortran

        double precision, allocatable	:: mo_bi_ortho_one_e	(mo_num,mo_num)



    mo_bi_ortho_one_e(k,i) = < MO^L_k | h_c | MO^R_i >


    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`ao_num`
       * :c:data:`ao_one_e_integrals`
       * :c:data:`mo_l_coef`
       * :c:data:`mo_num`
       * :c:data:`mo_r_coef`



.. c:var:: double mo_bi_ortho_tc_one_e


    File : :file:`one_e_bi_ort.irp.f`

    .. code:: fortran

        double precision, allocatable	:: mo_bi_ortho_tc_one_e	(mo_num,mo_num)



    mo_bi_ortho_tc_one_e(k,i) = <MO^L_k | h_c | MO^R_i>


    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`ao_num`
       * :c:data:`ao_one_e_integrals_tc_tot`
       * :c:data:`mo_l_coef`
       * :c:data:`mo_num`
       * :c:data:`mo_r_coef`
       * :c:data:`nol_1e`
       * :c:data:`nol_standard`
       * :c:data:`three_body_h_tc`

    Needed by:

    .. hlist::
       :columns: 3

       * :c:data:`energy_1e_nol_hf`
       * :c:data:`htilde_matrix_elmt_bi_ortho`
       * :c:data:`ref_tc_energy_tot`


.. c:var:: double mo_bi_ortho_tc_two_e


    File : :file:`total_twoe_pot.irp.f`

    .. code:: fortran

        double precision, allocatable	:: mo_bi_ortho_tc_two_e	(mo_num,mo_num,mo_num,mo_num)



    mo_bi_ortho_tc_two_e(k,l,i,j) = <k l| V(r_12) |i j> where i,j are right MOs and k,l are left MOs

    the potential V(r_12) contains ALL TWO-E CONTRIBUTION OF THE TC-HAMILTONIAN


    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`mo_bi_ortho_tc_two_e_chemist`
       * :c:data:`mo_num`
       * :c:data:`nol_2e`
       * :c:data:`nol_standard`

    Needed by:

    .. hlist::
       :columns: 3

       * :c:data:`energy_2e_nol_hf`
       * :c:data:`htilde_matrix_elmt_bi_ortho`
       * :c:data:`mo_bi_ortho_tc_two_e_jj`
       * :c:data:`mo_bi_ortho_tc_two_e_transp`
       * :c:data:`ref_tc_energy_tot`
       * :c:data:`tc_2e_3idx_coulomb_integrals`


.. c:var:: double mo_bi_ortho_tc_two_e_chemist


    File : :file:`total_twoe_pot.irp.f`

    .. code:: fortran

        double precision, allocatable	:: mo_bi_ortho_tc_two_e_chemist	(mo_num,mo_num,mo_num,mo_num)



    mo_bi_ortho_tc_two_e_chemist(k,i,l,j) = <k l|V(r_12)|i j> where i,j are right MOs and k,l are left MOs


    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`ao_num`
       * :c:data:`ao_to_mo_tc_n3`
       * :c:data:`ao_two_e_tc_tot`
       * :c:data:`core_bitmask`
       * :c:data:`core_tc_op`
       * :c:data:`ezfio_filename`
       * :c:data:`mo_bi_ortho_eri_two_e_chemist`
       * :c:data:`mo_l_coef`
       * :c:data:`mo_num`
       * :c:data:`mo_r_coef`
       * :c:data:`n_int`
       * :c:data:`read_tc_integ`

    Needed by:

    .. hlist::
       :columns: 3

       * :c:data:`mo_bi_ortho_tc_two_e`


.. c:var:: double mo_bi_ortho_tc_two_e_jj


    File : :file:`total_twoe_pot.irp.f`

    .. code:: fortran

        double precision, allocatable	:: mo_bi_ortho_tc_two_e_jj	(mo_num,mo_num)
        double precision, allocatable	:: mo_bi_ortho_tc_two_e_jj_exchange	(mo_num,mo_num)
        double precision, allocatable	:: mo_bi_ortho_tc_two_e_jj_anti	(mo_num,mo_num)



    mo_bi_ortho_tc_two_e_jj         (i,j) = J_ij = <ji|W-K|ji>
    mo_bi_ortho_tc_two_e_jj_exchange(i,j) = K_ij = <ij|W-K|ji>
    mo_bi_ortho_tc_two_e_jj_anti    (i,j) = J_ij - K_ij


    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`mo_bi_ortho_tc_two_e`
       * :c:data:`mo_num`



.. c:var:: double mo_bi_ortho_tc_two_e_jj_anti


    File : :file:`total_twoe_pot.irp.f`

    .. code:: fortran

        double precision, allocatable	:: mo_bi_ortho_tc_two_e_jj	(mo_num,mo_num)
        double precision, allocatable	:: mo_bi_ortho_tc_two_e_jj_exchange	(mo_num,mo_num)
        double precision, allocatable	:: mo_bi_ortho_tc_two_e_jj_anti	(mo_num,mo_num)



    mo_bi_ortho_tc_two_e_jj         (i,j) = J_ij = <ji|W-K|ji>
    mo_bi_ortho_tc_two_e_jj_exchange(i,j) = K_ij = <ij|W-K|ji>
    mo_bi_ortho_tc_two_e_jj_anti    (i,j) = J_ij - K_ij


    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`mo_bi_ortho_tc_two_e`
       * :c:data:`mo_num`



.. c:var:: double mo_bi_ortho_tc_two_e_jj_exchange


    File : :file:`total_twoe_pot.irp.f`

    .. code:: fortran

        double precision, allocatable	:: mo_bi_ortho_tc_two_e_jj	(mo_num,mo_num)
        double precision, allocatable	:: mo_bi_ortho_tc_two_e_jj_exchange	(mo_num,mo_num)
        double precision, allocatable	:: mo_bi_ortho_tc_two_e_jj_anti	(mo_num,mo_num)



    mo_bi_ortho_tc_two_e_jj         (i,j) = J_ij = <ji|W-K|ji>
    mo_bi_ortho_tc_two_e_jj_exchange(i,j) = K_ij = <ij|W-K|ji>
    mo_bi_ortho_tc_two_e_jj_anti    (i,j) = J_ij - K_ij


    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`mo_bi_ortho_tc_two_e`
       * :c:data:`mo_num`



.. c:var:: double mo_bi_ortho_tc_two_e_transp


    File : :file:`total_twoe_pot.irp.f`

    .. code:: fortran

        double precision, allocatable	:: mo_bi_ortho_tc_two_e_transp	(mo_num,mo_num,mo_num,mo_num)



    mo_bi_ortho_tc_two_e_transp(i,j,k,l) = <k l| V(r_12) |i j> = transpose of mo_bi_ortho_tc_two_e

    the potential V(r_12) contains ALL TWO-E CONTRIBUTION OF THE TC-HAMILTONIAN


    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`mo_bi_ortho_tc_two_e`
       * :c:data:`mo_num`

    Needed by:

    .. hlist::
       :columns: 3

       * :c:data:`tc_2e_3idx_coulomb_integrals_transp`


.. c:var:: double mo_non_hermit_term


    File : :file:`grad_tc_int.irp.f`

    .. code:: fortran

        double precision, allocatable	:: mo_non_hermit_term	(mo_num,mo_num,mo_num,mo_num)


                       1 2 1 2      1 2                                1 2

    mo_non_hermit_term(k,l,i,j) = < k l | [erf( mu r12) - 1] d/d_r12 | i j > on the MO basis

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`mo_non_hermit_term_chemist`
       * :c:data:`mo_num`



.. c:var:: double mo_non_hermit_term_chemist


    File : :file:`grad_tc_int.irp.f`

    .. code:: fortran

        double precision, allocatable	:: mo_non_hermit_term_chemist	(mo_num,mo_num,mo_num,mo_num)


                               1 1 2 2      1 2                                1 2

    mo_non_hermit_term_chemist(k,i,l,j) = < k l | [erf( mu r12) - 1] d/d_r12 | i j > on the MO basis

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`ao_non_hermit_term_chemist`
       * :c:data:`ao_num`
       * :c:data:`mo_coef_transp`
       * :c:data:`mo_num`

    Needed by:

    .. hlist::
       :columns: 3

       * :c:data:`mo_non_hermit_term`


.. c:var:: double mo_v_ij_erf_rk_cst_mu


    File : :file:`mu_j_ints_usual_mos.irp.f`

    .. code:: fortran

        double precision, allocatable	:: mo_v_ij_erf_rk_cst_mu	(mo_num,mo_num,n_points_final_grid)


    int dr phi_i(r) phi_j(r) (erf(mu(R) |r - R|) - 1)/(2|r - R|) on the MO basis

    WARNING: not on the BI-ORTHO MOs

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`ao_num`
       * :c:data:`mo_coef`
       * :c:data:`mo_num`
       * :c:data:`n_points_final_grid`
       * :c:data:`v_ij_erf_rk_cst_mu`

    Needed by:

    .. hlist::
       :columns: 3

       * :c:data:`mo_v_ij_erf_rk_cst_mu_transp`


.. c:var:: double mo_v_ij_erf_rk_cst_mu_naive


    File : :file:`mu_j_ints_usual_mos.irp.f`

    .. code:: fortran

        double precision, allocatable	:: mo_v_ij_erf_rk_cst_mu_naive	(mo_num,mo_num,n_points_final_grid)


    int dr phi_i(r) phi_j(r) (erf(mu(R) |r - R|) - 1 )/(2|r - R|) on the MO basis

    WARNING: not on the BI-ORTHO MOs

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`ao_num`
       * :c:data:`mo_coef`
       * :c:data:`mo_num`
       * :c:data:`n_points_final_grid`
       * :c:data:`v_ij_erf_rk_cst_mu`



.. c:var:: double mo_v_ij_erf_rk_cst_mu_transp


    File : :file:`mu_j_ints_usual_mos.irp.f`

    .. code:: fortran

        double precision, allocatable	:: mo_v_ij_erf_rk_cst_mu_transp	(n_points_final_grid,mo_num,mo_num)


    int dr phi_i(r) phi_j(r) (erf(mu(R) |r - R|) - 1)/(2|r - R|) on the MO basis

    WARNING: not on the BI-ORTHO MOs

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`mo_num`
       * :c:data:`mo_v_ij_erf_rk_cst_mu`
       * :c:data:`n_points_final_grid`

    Needed by:

    .. hlist::
       :columns: 3

       * :c:data:`x_w_ij_erf_rk`


.. c:var:: double mo_v_ki_bi_ortho_erf_rk_cst_mu


    File : :file:`semi_num_ints_mo_old.irp.f`

    .. code:: fortran

        double precision, allocatable	:: mo_v_ki_bi_ortho_erf_rk_cst_mu	(mo_num,mo_num,n_points_final_grid)



    mo_v_ki_bi_ortho_erf_rk_cst_mu(k,i,ip) = int dr chi_k(r) phi_i(r) (erf(mu |r - R_ip|) - 1 )/(2|r - R_ip|) on the BI-ORTHO MO basis

    where phi_k(r) is a LEFT MOs and phi_i(r) is a RIGHT MO

    R_ip = the "ip"-th point of the DFT Grid


    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`ao_num`
       * :c:data:`mo_l_coef`
       * :c:data:`mo_num`
       * :c:data:`mo_r_coef`
       * :c:data:`n_points_final_grid`
       * :c:data:`v_ij_erf_rk_cst_mu`

    Needed by:

    .. hlist::
       :columns: 3

       * :c:data:`mo_v_ki_bi_ortho_erf_rk_cst_mu_transp`


.. c:var:: double mo_v_ki_bi_ortho_erf_rk_cst_mu_transp


    File : :file:`semi_num_ints_mo_old.irp.f`

    .. code:: fortran

        double precision, allocatable	:: mo_v_ki_bi_ortho_erf_rk_cst_mu_transp	(n_points_final_grid,mo_num,mo_num)



    int dr phi_i(r) phi_j(r) (erf(mu(R) |r - R|) - 1)/(2|r - R|) on the BI-ORTHO MO basis


    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`mo_num`
       * :c:data:`mo_v_ki_bi_ortho_erf_rk_cst_mu`
       * :c:data:`n_points_final_grid`

    Needed by:

    .. hlist::
       :columns: 3

       * :c:data:`x_w_ki_bi_ortho_erf_rk`
       * :c:data:`x_w_ki_bi_ortho_erf_rk_diag`


.. c:var:: double mo_x_v_ij_erf_rk_cst_mu


    File : :file:`mu_j_ints_usual_mos.irp.f`

    .. code:: fortran

        double precision, allocatable	:: mo_x_v_ij_erf_rk_cst_mu	(mo_num,mo_num,3,n_points_final_grid)


    int dr x * phi_i(r) phi_j(r) (erf(mu(R) |r - R|) - 1)/2|r - R| on the MO basis

    WARNING: not on the BI-ORTHO MOs

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`ao_num`
       * :c:data:`mo_coef`
       * :c:data:`mo_num`
       * :c:data:`n_points_final_grid`
       * :c:data:`x_v_ij_erf_rk_cst_mu_transp`

    Needed by:

    .. hlist::
       :columns: 3

       * :c:data:`mo_x_v_ij_erf_rk_cst_mu_transp`


.. c:var:: double mo_x_v_ij_erf_rk_cst_mu_naive


    File : :file:`mu_j_ints_usual_mos.irp.f`

    .. code:: fortran

        double precision, allocatable	:: mo_x_v_ij_erf_rk_cst_mu_naive	(mo_num,mo_num,3,n_points_final_grid)


    int dr  x * phi_i(r) phi_j(r) (erf(mu(R) |r - R|) - 1 )/|r - R| on the MO basis

    WARNING: not on the BI-ORTHO MOs

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`ao_num`
       * :c:data:`mo_coef`
       * :c:data:`mo_num`
       * :c:data:`n_points_final_grid`
       * :c:data:`x_v_ij_erf_rk_cst_mu_transp`



.. c:var:: double mo_x_v_ij_erf_rk_cst_mu_transp


    File : :file:`mu_j_ints_usual_mos.irp.f`

    .. code:: fortran

        double precision, allocatable	:: mo_x_v_ij_erf_rk_cst_mu_transp	(n_points_final_grid,3,mo_num,mo_num)



    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`mo_num`
       * :c:data:`mo_x_v_ij_erf_rk_cst_mu`
       * :c:data:`n_points_final_grid`

    Needed by:

    .. hlist::
       :columns: 3

       * :c:data:`x_w_ij_erf_rk`


.. c:var:: double mo_x_v_ki_bi_ortho_erf_rk_cst_mu


    File : :file:`semi_num_ints_mo_old.irp.f`

    .. code:: fortran

        double precision, allocatable	:: mo_x_v_ki_bi_ortho_erf_rk_cst_mu	(mo_num,mo_num,3,n_points_final_grid)



    mo_x_v_ki_bi_ortho_erf_rk_cst_mu(k,i,m,ip) = int dr x(m) * chi_k(r) phi_i(r) (erf(mu |r - R_ip|) - 1)/2|r - R_ip| on the BI-ORTHO MO basis

    where chi_k(r)/phi_i(r) are left/right MOs, m=1 => x(m) = x, m=2 => x(m) = y, m=3 => x(m) = z,

    R_ip = the "ip"-th point of the DFT Grid


    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`ao_num`
       * :c:data:`mo_l_coef`
       * :c:data:`mo_num`
       * :c:data:`mo_r_coef`
       * :c:data:`n_points_final_grid`
       * :c:data:`x_v_ij_erf_rk_cst_mu_transp`

    Needed by:

    .. hlist::
       :columns: 3

       * :c:data:`mo_x_v_ki_bi_ortho_erf_rk_cst_mu_transp`


.. c:var:: double mo_x_v_ki_bi_ortho_erf_rk_cst_mu_transp


    File : :file:`semi_num_ints_mo_old.irp.f`

    .. code:: fortran

        double precision, allocatable	:: mo_x_v_ki_bi_ortho_erf_rk_cst_mu_transp	(n_points_final_grid,3,mo_num,mo_num)



    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`mo_num`
       * :c:data:`mo_x_v_ki_bi_ortho_erf_rk_cst_mu`
       * :c:data:`n_points_final_grid`

    Needed by:

    .. hlist::
       :columns: 3

       * :c:data:`x_w_ki_bi_ortho_erf_rk`
       * :c:data:`x_w_ki_bi_ortho_erf_rk_diag`


.. c:var:: double mos_grad_in_r_array_qmckl


    File : :file:`qmckl.irp.f`

    .. code:: fortran

        double precision, allocatable	:: mos_in_r_array_qmckl	(mo_num,n_points_final_grid)
        double precision, allocatable	:: mos_grad_in_r_array_qmckl	(mo_num,n_points_final_grid,3)
        double precision, allocatable	:: mos_lapl_in_r_array_qmckl	(mo_num,n_points_final_grid)


    moS computed with qmckl

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`final_grid_points`
       * :c:data:`mo_num`
       * :c:data:`n_points_final_grid`
       * :c:data:`trexio_file`
       * :c:data:`trexio_filename`



.. c:var:: double mos_in_r_array_qmckl


    File : :file:`qmckl.irp.f`

    .. code:: fortran

        double precision, allocatable	:: mos_in_r_array_qmckl	(mo_num,n_points_final_grid)
        double precision, allocatable	:: mos_grad_in_r_array_qmckl	(mo_num,n_points_final_grid,3)
        double precision, allocatable	:: mos_lapl_in_r_array_qmckl	(mo_num,n_points_final_grid)


    moS computed with qmckl

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`final_grid_points`
       * :c:data:`mo_num`
       * :c:data:`n_points_final_grid`
       * :c:data:`trexio_file`
       * :c:data:`trexio_filename`



.. c:var:: double mos_lapl_in_r_array_qmckl


    File : :file:`qmckl.irp.f`

    .. code:: fortran

        double precision, allocatable	:: mos_in_r_array_qmckl	(mo_num,n_points_final_grid)
        double precision, allocatable	:: mos_grad_in_r_array_qmckl	(mo_num,n_points_final_grid,3)
        double precision, allocatable	:: mos_lapl_in_r_array_qmckl	(mo_num,n_points_final_grid)


    moS computed with qmckl

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`final_grid_points`
       * :c:data:`mo_num`
       * :c:data:`n_points_final_grid`
       * :c:data:`trexio_file`
       * :c:data:`trexio_filename`



.. c:var:: int n_fit_1_erf_x


    File : :file:`fit_potential.irp.f`

    .. code:: fortran

        integer	:: n_fit_1_erf_x



    Needed by:

    .. hlist::
       :columns: 3

       * :c:data:`expo_j_xmu`
       * :c:data:`expos_slat_gauss_1_erf_x`


.. c:var:: int n_gauss_eff_pot


    File : :file:`fit_potential.irp.f`

    .. code:: fortran

        integer	:: n_gauss_eff_pot



    number of gaussians to represent the effective potential :

    V(mu,r12) = -0.25 * (1 - erf(mu*r12))^2 + 1/(\sqrt(pi)mu) * exp(-(mu*r12)^2)

    Here (1 - erf(mu*r12))^2 is expanded in Gaussians as Eqs A11-A20 in JCP 154, 084119 (2021)


    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`ng_fit_jast`

    Needed by:

    .. hlist::
       :columns: 3

       * :c:data:`expo_gauss_eff_pot`


.. c:var:: int n_gauss_eff_pot_deriv


    File : :file:`fit_potential.irp.f`

    .. code:: fortran

        integer	:: n_gauss_eff_pot_deriv



    V(r12) = -(1 - erf(mu*r12))^2 is expanded in Gaussians as Eqs A11-A20 in JCP 154, 084119 (2021)


    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`ng_fit_jast`



.. c:var:: int n_mat


    File : :file:`htilde_mat.irp.f`

    .. code:: fortran

        integer	:: n_mat



    Needed by:

    .. hlist::
       :columns: 3

       * :c:data:`h_non_hermit`


.. c:var:: int n_max_fit_slat


    File : :file:`fit_slat_gauss.irp.f`

    .. code:: fortran

        integer	:: n_max_fit_slat


    number of gaussian to fit exp(-x)

    I took 20 gaussians from the program bassto.f

    Needed by:

    .. hlist::
       :columns: 3

       * :c:data:`coef_fit_slat_gauss`
       * :c:data:`expo_gauss_1_erf_x`
       * :c:data:`expo_gauss_1_erf_x_2`
       * :c:data:`expo_gauss_j_mu_1_erf`
       * :c:data:`expo_gauss_j_mu_x`
       * :c:data:`expo_gauss_j_mu_x_2`


.. c:var:: int n_pts_grid_ao_prod


    File : :file:`list_grid.irp.f`

    .. code:: fortran

        integer(size_t), allocatable	:: n_pts_grid_ao_prod	(ao_num,ao_num)
        integer(size_t)	:: max_n_pts_grid_ao_prod



    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`ao_coef_normalized_ordered_transp`
       * :c:data:`ao_expo_ordered_transp`
       * :c:data:`ao_nucl`
       * :c:data:`ao_num`
       * :c:data:`ao_overlap_abs`
       * :c:data:`ao_overlap_abs_grid`
       * :c:data:`ao_power`
       * :c:data:`ao_prim_num`
       * :c:data:`ao_prod_center`
       * :c:data:`ao_prod_sigma`
       * :c:data:`expo_good_j_mu_1gauss`
       * :c:data:`final_grid_points`
       * :c:data:`n_points_final_grid`
       * :c:data:`nucl_coord`



.. c:var:: int n_real_ht


    File : :file:`htilde_mat.irp.f`

    .. code:: fortran

        double precision, allocatable	:: h_non_hermit	(n_mat,n_mat)
        double precision, allocatable	:: h_non_hermit_transp	(n_mat,n_mat)
        double precision, allocatable	:: reigvec_ht	(n_mat,n_mat)
        double precision, allocatable	:: leigvec_ht	(n_mat,n_mat)
        double precision, allocatable	:: eigval_ht	(n_mat)
        integer	:: n_real_ht



    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`n_mat`



.. c:var:: double no_aaa_contraction


    File : :file:`normal_ordered_contractions.irp.f`

    .. code:: fortran

        double precision, allocatable	:: no_aaa_contraction	(mo_num,mo_num,mo_num,mo_num)



    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`core_bitmask`
       * :c:data:`core_tc_op`
       * :c:data:`final_grid_points`
       * :c:data:`int2_grad1_u12_bimo_t`
       * :c:data:`mo_num`
       * :c:data:`mos_l_in_r_array_transp`
       * :c:data:`n_int`
       * :c:data:`n_points_final_grid`
       * :c:data:`ref_bitmask`



.. c:var:: double no_aaa_contraction_v0


    File : :file:`normal_ordered_contractions.irp.f`

    .. code:: fortran

        double precision, allocatable	:: no_aaa_contraction_v0	(mo_num,mo_num,mo_num,mo_num)



    if:
       h1 < h2
       p1 > p2

      no_aaa_contraction_v0(p2,h2.p1,h1) =  0.5 [Ialpha(p2,h1,p1,h2) + Ibeta(p2,h1,p1,h2)]
                                      = -0.5 [Ialpha(p2,h2,p1,h1) + Ibeta(p2,h2,p1,h1)]

    else:

      no_aaa_contraction_v0(p2,h2.p1,h1) = 0.5 [Ialpha(p2,h2,p1,h1) + Ibeta(p2,h2,p1,h1)]


    I(p2,h2,p1,h1) = J(p2,h2,p1,h1) - J(p1,h2,p2,h1)
    J(p2,h2,p1,h1) = \sum_i [ <  i p2 p1 | i h2 h1 >
                            + < p2 p1  i | i h2 h1 >
                            + < p1  i p2 | i h2 h1 > ]



    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`core_bitmask`
       * :c:data:`core_tc_op`
       * :c:data:`final_grid_points`
       * :c:data:`int2_grad1_u12_bimo_t`
       * :c:data:`mo_num`
       * :c:data:`mos_l_in_r_array_transp`
       * :c:data:`n_int`
       * :c:data:`n_points_final_grid`
       * :c:data:`ref_bitmask`



.. c:var:: double no_aab_contraction


    File : :file:`normal_ordered_contractions.irp.f`

    .. code:: fortran

        double precision, allocatable	:: no_aab_contraction	(mo_num,mo_num,mo_num,mo_num)



    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`core_bitmask`
       * :c:data:`core_tc_op`
       * :c:data:`final_grid_points`
       * :c:data:`int2_grad1_u12_bimo_t`
       * :c:data:`mo_num`
       * :c:data:`mos_l_in_r_array_transp`
       * :c:data:`n_int`
       * :c:data:`n_points_final_grid`
       * :c:data:`ref_bitmask`



.. c:var:: double no_aab_contraction_v0


    File : :file:`normal_ordered_contractions.irp.f`

    .. code:: fortran

        double precision, allocatable	:: no_aab_contraction_v0	(mo_num,mo_num,mo_num,mo_num)



    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`core_bitmask`
       * :c:data:`core_tc_op`
       * :c:data:`final_grid_points`
       * :c:data:`int2_grad1_u12_bimo_t`
       * :c:data:`mo_num`
       * :c:data:`mos_l_in_r_array_transp`
       * :c:data:`n_int`
       * :c:data:`n_points_final_grid`
       * :c:data:`ref_bitmask`



.. c:var:: double no_aba_contraction


    File : :file:`normal_ordered_contractions.irp.f`

    .. code:: fortran

        double precision, allocatable	:: no_aba_contraction	(mo_num,mo_num,mo_num,mo_num)



    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`core_bitmask`
       * :c:data:`core_tc_op`
       * :c:data:`final_grid_points`
       * :c:data:`int2_grad1_u12_bimo_t`
       * :c:data:`mo_num`
       * :c:data:`mos_l_in_r_array_transp`
       * :c:data:`n_int`
       * :c:data:`n_points_final_grid`
       * :c:data:`ref_bitmask`



.. c:var:: double no_aba_contraction_v0


    File : :file:`normal_ordered_contractions.irp.f`

    .. code:: fortran

        double precision, allocatable	:: no_aba_contraction_v0	(mo_num,mo_num,mo_num,mo_num)



    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`core_bitmask`
       * :c:data:`core_tc_op`
       * :c:data:`final_grid_points`
       * :c:data:`int2_grad1_u12_bimo_t`
       * :c:data:`mo_num`
       * :c:data:`mos_l_in_r_array_transp`
       * :c:data:`n_int`
       * :c:data:`n_points_final_grid`
       * :c:data:`ref_bitmask`



.. c:var:: double nol_0e


    File : :file:`no_dressing.irp.f`

    .. code:: fortran

        double precision	:: nol_0e



    < Phi_left | L | Phi_right >

    ZERO-body part of the normal ordering (on HF reference) of 3-e operator

    WARNING: if core_tc_op

    then does not take into account any contribution from core orbitals

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`core_tc_op`
       * :c:data:`elec_alpha_num`
       * :c:data:`elec_beta_num`
       * :c:data:`final_grid_points`
       * :c:data:`int2_grad1_u12_bimo_t`
       * :c:data:`mos_l_in_r_array_transp`
       * :c:data:`n_core_orb`
       * :c:data:`n_points_final_grid`

    Needed by:

    .. hlist::
       :columns: 3

       * :c:data:`htilde_matrix_elmt_bi_ortho`
       * :c:data:`ref_tc_energy_tot`


.. c:var:: double nol_0e_naive


    File : :file:`no_dressing_naive.irp.f`

    .. code:: fortran

        double precision	:: nol_0e_naive



    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`elec_beta_num`
       * :c:data:`elec_num`
       * :c:data:`final_grid_points`
       * :c:data:`int2_grad1_u12_bimo_t`
       * :c:data:`mo_l_coef`
       * :c:data:`mo_r_coef`
       * :c:data:`mos_l_in_r_array_transp`
       * :c:data:`n_points_final_grid`



.. c:var:: double nol_0e_v0


    File : :file:`no_dressing.irp.f`

    .. code:: fortran

        double precision	:: nol_0e_v0



    < Phi_left | L | Phi_right > COMPUTED IN A NAIVE WAY

    ZERO-body part of the normal ordering (on HF reference) of 3-e operator

    WARNING: if core_tc_op

    then does not take into account any contribution from core orbitals

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`core_tc_op`
       * :c:data:`elec_alpha_num`
       * :c:data:`elec_beta_num`
       * :c:data:`final_grid_points`
       * :c:data:`int2_grad1_u12_bimo_t`
       * :c:data:`mo_l_coef`
       * :c:data:`mo_r_coef`
       * :c:data:`mos_l_in_r_array_transp`
       * :c:data:`n_core_orb`
       * :c:data:`n_points_final_grid`



.. c:var:: double nol_1e


    File : :file:`no_dressing.irp.f`

    .. code:: fortran

        double precision, allocatable	:: nol_1e	(mo_num,mo_num)


    one-body part of the normal ordering (on HF reference) of 3-e operator

    WARNING: if core_tc_op

    then does not take into account any contribution from core orbitals

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`core_bitmask`
       * :c:data:`core_tc_op`
       * :c:data:`elec_alpha_num`
       * :c:data:`elec_beta_num`
       * :c:data:`final_grid_points`
       * :c:data:`int2_grad1_u12_bimo_t`
       * :c:data:`mo_num`
       * :c:data:`mos_l_in_r_array_transp`
       * :c:data:`mos_l_in_r_array_transp`
       * :c:data:`n_core_orb`
       * :c:data:`n_int`
       * :c:data:`n_points_final_grid`

    Needed by:

    .. hlist::
       :columns: 3

       * :c:data:`mo_bi_ortho_tc_one_e`


.. c:var:: double nol_1e_naive


    File : :file:`no_dressing_naive.irp.f`

    .. code:: fortran

        double precision, allocatable	:: nol_1e_naive	(mo_num,mo_num)



    < p | H(1) | s > is dressed with noL_1e_naive(p,s)


    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`elec_beta_num`
       * :c:data:`elec_num`
       * :c:data:`final_grid_points`
       * :c:data:`int2_grad1_u12_bimo_t`
       * :c:data:`mo_l_coef`
       * :c:data:`mo_num`
       * :c:data:`mo_r_coef`
       * :c:data:`mos_l_in_r_array_transp`
       * :c:data:`n_points_final_grid`



.. c:var:: double nol_1e_v0


    File : :file:`no_dressing.irp.f`

    .. code:: fortran

        double precision, allocatable	:: nol_1e_v0	(mo_num,mo_num)


    one-body part of the normal ordering (on HF reference) of 3-e operator COMPUTED IN A NAIVE WAY

    WARNING: if core_tc_op

    then does not take into account any contribution from core orbitals

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`core_bitmask`
       * :c:data:`core_tc_op`
       * :c:data:`elec_alpha_num`
       * :c:data:`elec_beta_num`
       * :c:data:`final_grid_points`
       * :c:data:`int2_grad1_u12_bimo_t`
       * :c:data:`mo_l_coef`
       * :c:data:`mo_num`
       * :c:data:`mo_r_coef`
       * :c:data:`mos_l_in_r_array_transp`
       * :c:data:`n_core_orb`
       * :c:data:`n_int`
       * :c:data:`n_points_final_grid`



.. c:var:: double nol_2e


    File : :file:`no_dressing.irp.f`

    .. code:: fortran

        double precision, allocatable	:: nol_2e	(mo_num,mo_num,mo_num,mo_num)


    two-body part of the normal ordering (on HF reference) of 3-e operator

    noL_2e(p,q,s,t) = X(ps,qt) + X(qt,ps), where X is a product of two
    matrices of size (4 n_points_final_grid) x mo_num^2. X is computed by
    blocks of s: besides noL_2e and int2_grad1_u12_bimo_t, only buffers of at
    most a few GB are allocated.

    In an open shell, a singly occupied orbital has a weight 1/2.

    WARNING: if core_tc_op

    then does not take into account any contribution from core orbitals

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`core_bitmask`
       * :c:data:`core_tc_op`
       * :c:data:`elec_alpha_num`
       * :c:data:`elec_beta_num`
       * :c:data:`final_grid_points`
       * :c:data:`int2_grad1_u12_bimo_t`
       * :c:data:`mo_num`
       * :c:data:`mos_l_in_r_array_transp`
       * :c:data:`mos_l_in_r_array_transp`
       * :c:data:`n_core_orb`
       * :c:data:`n_int`
       * :c:data:`n_points_final_grid`

    Needed by:

    .. hlist::
       :columns: 3

       * :c:data:`mo_bi_ortho_tc_two_e`


.. c:var:: double nol_2e_naive


    File : :file:`no_dressing_naive.irp.f`

    .. code:: fortran

        double precision, allocatable	:: nol_2e_naive	(mo_num,mo_num,mo_num,mo_num)



    < p q | H(2) | s t > is dressed with noL_2e_naive(p,q,s,t)


    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`elec_beta_num`
       * :c:data:`elec_num`
       * :c:data:`final_grid_points`
       * :c:data:`int2_grad1_u12_bimo_t`
       * :c:data:`mo_l_coef`
       * :c:data:`mo_num`
       * :c:data:`mo_r_coef`
       * :c:data:`mos_l_in_r_array_transp`
       * :c:data:`n_points_final_grid`



.. c:var:: double nol_2e_v0


    File : :file:`no_dressing.irp.f`

    .. code:: fortran

        double precision, allocatable	:: nol_2e_v0	(mo_num,mo_num,mo_num,mo_num)


    two-body part of the normal ordering (on HF reference) of 3-e operator COMPUTED IN A NAIVE WAY

    WARNING: if core_tc_op

    then does not take into account any contribution from core orbitals

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`core_bitmask`
       * :c:data:`core_tc_op`
       * :c:data:`elec_alpha_num`
       * :c:data:`elec_beta_num`
       * :c:data:`final_grid_points`
       * :c:data:`int2_grad1_u12_bimo_t`
       * :c:data:`mo_l_coef`
       * :c:data:`mo_num`
       * :c:data:`mo_r_coef`
       * :c:data:`mos_l_in_r_array_transp`
       * :c:data:`n_core_orb`
       * :c:data:`n_int`
       * :c:data:`n_points_final_grid`



.. c:var:: double normal_two_body_bi_orth


    File : :file:`normal_ordered.irp.f`

    .. code:: fortran

        double precision, allocatable	:: normal_two_body_bi_orth	(mo_num,mo_num,mo_num,mo_num)



    Normal ordering of the three body interaction on the HF density


    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`core_bitmask`
       * :c:data:`core_tc_op`
       * :c:data:`ezfio_filename`
       * :c:data:`final_grid_points`
       * :c:data:`int2_grad1_u12_bimo_t`
       * :c:data:`list_act`
       * :c:data:`mo_class`
       * :c:data:`mo_num`
       * :c:data:`mos_l_in_r_array_transp`
       * :c:data:`mos_l_in_r_array_transp`
       * :c:data:`mpi_master`
       * :c:data:`n_act_orb`
       * :c:data:`n_int`
       * :c:data:`n_points_final_grid`
       * :c:data:`read_tc_norm_ord`
       * :c:data:`ref_bitmask`

    Needed by:

    .. hlist::
       :columns: 3

       * :c:data:`htilde_matrix_elmt_bi_ortho`


.. c:var:: int power_ord_grad_transp


    File : :file:`xyz_grad_xyz_ao_pol.irp.f`

    .. code:: fortran

        double precision, allocatable	:: ao_coef_ord_grad_transp	(2,3,ao_prim_num_max,ao_num)
        integer, allocatable	:: power_ord_grad_transp	(2,3,ao_num)


    grad AO in terms of polynoms and coefficients

    WARNING !!!! SOME polynoms might be negative !!!!!

    WHEN IT IS THE CASE, coefficients are ZERO

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`ao_coef_normalized_ordered`
       * :c:data:`ao_expo_ordered_transp`
       * :c:data:`ao_num`
       * :c:data:`ao_power`
       * :c:data:`ao_prim_num_max`



.. c:var:: int power_ord_xyz_grad_transp


    File : :file:`xyz_grad_xyz_ao_pol.irp.f`

    .. code:: fortran

        double precision, allocatable	:: ao_coef_ord_xyz_grad_transp	(4,3,ao_prim_num_max,ao_num)
        integer, allocatable	:: power_ord_xyz_grad_transp	(4,3,ao_num)


    x * d/dx of an AO in terms of polynoms and coefficients

    WARNING !!!! SOME polynoms might be negative !!!!!

    WHEN IT IS THE CASE, coefficients are ZERO

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`ao_coef_normalized_ordered`
       * :c:data:`ao_expo_ordered_transp`
       * :c:data:`ao_nucl`
       * :c:data:`ao_num`
       * :c:data:`ao_power`
       * :c:data:`ao_prim_num_max`
       * :c:data:`nucl_coord`

    Needed by:

    .. hlist::
       :columns: 3

       * :c:data:`x_d_dx_v_ij_erf_rk_cst_mu_tmp`


.. c:var:: int power_xyz_ao


    File : :file:`xyz_grad_xyz_ao_pol.irp.f`

    .. code:: fortran

        double precision, allocatable	:: coef_xyz_ao	(2,3,ao_num)
        integer, allocatable	:: power_xyz_ao	(2,3,ao_num)


    coefficient for the basis function :: (x * phi_i(r), y * phi_i(r), * z_phi(r))

    x * (x - A_x)^a_x = A_x (x - A_x)^a_x + 1 * (x - A_x)^{a_x+1}

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`ao_nucl`
       * :c:data:`ao_num`
       * :c:data:`ao_power`
       * :c:data:`nucl_coord`



.. c:var:: int psi_det_sorted_bit_tc


    File : :file:`copy_wf.irp.f`

    .. code:: fortran

        integer(bit_kind), allocatable	:: psi_det_sorted_bit_tc	(N_int,2,psi_det_size)
        double precision, allocatable	:: psi_r_coef_sorted_bit	(N_det,N_states)
        double precision, allocatable	:: psi_l_coef_sorted_bit	(N_det,N_states)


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
       * :c:data:`psi_det`
       * :c:data:`psi_det_size`
       * :c:data:`psi_l_coef_bi_ortho`
       * :c:data:`psi_r_coef_bi_ortho`



.. c:var:: double psi_l_coef_sorted_bit


    File : :file:`copy_wf.irp.f`

    .. code:: fortran

        integer(bit_kind), allocatable	:: psi_det_sorted_bit_tc	(N_int,2,psi_det_size)
        double precision, allocatable	:: psi_r_coef_sorted_bit	(N_det,N_states)
        double precision, allocatable	:: psi_l_coef_sorted_bit	(N_det,N_states)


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
       * :c:data:`psi_det`
       * :c:data:`psi_det_size`
       * :c:data:`psi_l_coef_bi_ortho`
       * :c:data:`psi_r_coef_bi_ortho`



.. c:var:: double psi_r_coef_sorted_bit


    File : :file:`copy_wf.irp.f`

    .. code:: fortran

        integer(bit_kind), allocatable	:: psi_det_sorted_bit_tc	(N_int,2,psi_det_size)
        double precision, allocatable	:: psi_r_coef_sorted_bit	(N_det,N_states)
        double precision, allocatable	:: psi_l_coef_sorted_bit	(N_det,N_states)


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
       * :c:data:`psi_det`
       * :c:data:`psi_det_size`
       * :c:data:`psi_l_coef_bi_ortho`
       * :c:data:`psi_r_coef_bi_ortho`



.. c:var:: long qmckl_ctx_jastrow


    File : :file:`qmckl.irp.f`

    .. code:: fortran

        integer*8	:: qmckl_ctx_jastrow


    Context for the QMCKL library

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`jast_qmckl_a_vector`
       * :c:data:`jast_qmckl_aord_num`
       * :c:data:`jast_qmckl_b_vector`
       * :c:data:`jast_qmckl_bord_num`
       * :c:data:`jast_qmckl_c_vector`
       * :c:data:`jast_qmckl_c_vector_size`
       * :c:data:`jast_qmckl_cord_num`
       * :c:data:`jast_qmckl_rescale_ee`
       * :c:data:`jast_qmckl_rescale_en`
       * :c:data:`jast_qmckl_spin_independent`
       * :c:data:`jast_qmckl_type_nucl_num`
       * :c:data:`jast_qmckl_type_nucl_vector`
       * :c:data:`nucl_charge`
       * :c:data:`nucl_coord`
       * :c:data:`nucl_num`

    Needed by:

    .. hlist::
       :columns: 3

       * :c:data:`grad1_u12_num`
       * :c:data:`int2_grad1_u12_ao_num`


.. c:var:: double ref_tc_energy_1e


    File : :file:`slater_tc_opt_diag.irp.f`

    .. code:: fortran

        double precision	:: ref_tc_energy_tot
        double precision	:: ref_tc_energy_1e
        double precision	:: ref_tc_energy_2e
        double precision	:: ref_tc_energy_3e



    Various component of the TC energy for the reference "HF" Slater determinant


    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`core_bitmask`
       * :c:data:`core_tc_op`
       * :c:data:`hf_bitmask`
       * :c:data:`mo_bi_ortho_tc_one_e`
       * :c:data:`mo_bi_ortho_tc_two_e`
       * :c:data:`mo_l_coef`
       * :c:data:`mo_r_coef`
       * :c:data:`n_int`
       * :c:data:`nol_0e`
       * :c:data:`nol_standard`
       * :c:data:`nuclear_repulsion`
       * :c:data:`three_body_h_tc`
       * :c:data:`three_e_3_idx_direct_bi_ort`
       * :c:data:`three_e_3_idx_exch12_bi_ort`



.. c:var:: double ref_tc_energy_2e


    File : :file:`slater_tc_opt_diag.irp.f`

    .. code:: fortran

        double precision	:: ref_tc_energy_tot
        double precision	:: ref_tc_energy_1e
        double precision	:: ref_tc_energy_2e
        double precision	:: ref_tc_energy_3e



    Various component of the TC energy for the reference "HF" Slater determinant


    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`core_bitmask`
       * :c:data:`core_tc_op`
       * :c:data:`hf_bitmask`
       * :c:data:`mo_bi_ortho_tc_one_e`
       * :c:data:`mo_bi_ortho_tc_two_e`
       * :c:data:`mo_l_coef`
       * :c:data:`mo_r_coef`
       * :c:data:`n_int`
       * :c:data:`nol_0e`
       * :c:data:`nol_standard`
       * :c:data:`nuclear_repulsion`
       * :c:data:`three_body_h_tc`
       * :c:data:`three_e_3_idx_direct_bi_ort`
       * :c:data:`three_e_3_idx_exch12_bi_ort`



.. c:var:: double ref_tc_energy_3e


    File : :file:`slater_tc_opt_diag.irp.f`

    .. code:: fortran

        double precision	:: ref_tc_energy_tot
        double precision	:: ref_tc_energy_1e
        double precision	:: ref_tc_energy_2e
        double precision	:: ref_tc_energy_3e



    Various component of the TC energy for the reference "HF" Slater determinant


    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`core_bitmask`
       * :c:data:`core_tc_op`
       * :c:data:`hf_bitmask`
       * :c:data:`mo_bi_ortho_tc_one_e`
       * :c:data:`mo_bi_ortho_tc_two_e`
       * :c:data:`mo_l_coef`
       * :c:data:`mo_r_coef`
       * :c:data:`n_int`
       * :c:data:`nol_0e`
       * :c:data:`nol_standard`
       * :c:data:`nuclear_repulsion`
       * :c:data:`three_body_h_tc`
       * :c:data:`three_e_3_idx_direct_bi_ort`
       * :c:data:`three_e_3_idx_exch12_bi_ort`



.. c:var:: double ref_tc_energy_tot


    File : :file:`slater_tc_opt_diag.irp.f`

    .. code:: fortran

        double precision	:: ref_tc_energy_tot
        double precision	:: ref_tc_energy_1e
        double precision	:: ref_tc_energy_2e
        double precision	:: ref_tc_energy_3e



    Various component of the TC energy for the reference "HF" Slater determinant


    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`core_bitmask`
       * :c:data:`core_tc_op`
       * :c:data:`hf_bitmask`
       * :c:data:`mo_bi_ortho_tc_one_e`
       * :c:data:`mo_bi_ortho_tc_two_e`
       * :c:data:`mo_l_coef`
       * :c:data:`mo_r_coef`
       * :c:data:`n_int`
       * :c:data:`nol_0e`
       * :c:data:`nol_standard`
       * :c:data:`nuclear_repulsion`
       * :c:data:`three_body_h_tc`
       * :c:data:`three_e_3_idx_direct_bi_ort`
       * :c:data:`three_e_3_idx_exch12_bi_ort`



.. c:var:: double reigvec_ht


    File : :file:`htilde_mat.irp.f`

    .. code:: fortran

        double precision, allocatable	:: h_non_hermit	(n_mat,n_mat)
        double precision, allocatable	:: h_non_hermit_transp	(n_mat,n_mat)
        double precision, allocatable	:: reigvec_ht	(n_mat,n_mat)
        double precision, allocatable	:: leigvec_ht	(n_mat,n_mat)
        double precision, allocatable	:: eigval_ht	(n_mat)
        integer	:: n_real_ht



    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`n_mat`



.. c:var:: double tc_2e_3idx_coulomb_integrals


    File : :file:`total_twoe_pot.irp.f`

    .. code:: fortran

        double precision, allocatable	:: tc_2e_3idx_coulomb_integrals	(mo_num,mo_num,mo_num)
        double precision, allocatable	:: tc_2e_3idx_exchange_integrals	(mo_num,mo_num,mo_num)


    tc_2e_3idx_coulomb_integrals (j,k,i) = <jk|ji>
    tc_2e_3idx_exchange_integrals(j,k,i) = <kj|ji>

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`mo_bi_ortho_tc_two_e`
       * :c:data:`mo_num`

    Needed by:

    .. hlist::
       :columns: 3

       * :c:data:`fock_op_2_e_tc_closed_shell`


.. c:var:: double tc_2e_3idx_coulomb_integrals_transp


    File : :file:`total_twoe_pot.irp.f`

    .. code:: fortran

        double precision, allocatable	:: tc_2e_3idx_coulomb_integrals_transp	(mo_num,mo_num,mo_num)
        double precision, allocatable	:: tc_2e_3idx_exchange_integrals_transp	(mo_num,mo_num,mo_num)


    tc_2e_3idx_coulomb_integrals_transp (j,k,i) = <jk|ji>
    tc_2e_3idx_exchange_integrals_transp(j,k,i) = <kj|ji>

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`mo_bi_ortho_tc_two_e_transp`
       * :c:data:`mo_num`



.. c:var:: double tc_2e_3idx_exchange_integrals


    File : :file:`total_twoe_pot.irp.f`

    .. code:: fortran

        double precision, allocatable	:: tc_2e_3idx_coulomb_integrals	(mo_num,mo_num,mo_num)
        double precision, allocatable	:: tc_2e_3idx_exchange_integrals	(mo_num,mo_num,mo_num)


    tc_2e_3idx_coulomb_integrals (j,k,i) = <jk|ji>
    tc_2e_3idx_exchange_integrals(j,k,i) = <kj|ji>

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`mo_bi_ortho_tc_two_e`
       * :c:data:`mo_num`

    Needed by:

    .. hlist::
       :columns: 3

       * :c:data:`fock_op_2_e_tc_closed_shell`


.. c:var:: double tc_2e_3idx_exchange_integrals_transp


    File : :file:`total_twoe_pot.irp.f`

    .. code:: fortran

        double precision, allocatable	:: tc_2e_3idx_coulomb_integrals_transp	(mo_num,mo_num,mo_num)
        double precision, allocatable	:: tc_2e_3idx_exchange_integrals_transp	(mo_num,mo_num,mo_num)


    tc_2e_3idx_coulomb_integrals_transp (j,k,i) = <jk|ji>
    tc_2e_3idx_exchange_integrals_transp(j,k,i) = <kj|ji>

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`mo_bi_ortho_tc_two_e_transp`
       * :c:data:`mo_num`



.. c:var:: double tc_grad_and_lapl_ao_new


    File : :file:`test_non_h_ints.irp.f`

    .. code:: fortran

        double precision, allocatable	:: tc_grad_and_lapl_ao_new	(ao_num,ao_num,ao_num,ao_num)



    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`ao_num`
       * :c:data:`aos_grad_in_r_array_transp_bis`
       * :c:data:`aos_in_r_array_transp`
       * :c:data:`env_type`
       * :c:data:`final_grid_points`
       * :c:data:`int2_grad1_u12_ao`
       * :c:data:`j1e_type`
       * :c:data:`j2e_type`
       * :c:data:`n_points_final_grid`
       * :c:data:`tc_integ_type`



.. c:var:: double tc_grad_and_lapl_ao_test


    File : :file:`new_grad_tc_manu.irp.f`

    .. code:: fortran

        double precision, allocatable	:: tc_grad_and_lapl_ao_test	(ao_num,ao_num,ao_num,ao_num)



    tc_grad_and_lapl_ao_test(k,i,l,j) = < k l | -1/2 \Delta_1 u(r1,r2) - \grad_1 u(r1,r2) | ij >

    = 1/2 \int dr1 (phi_k(r1) \grad_r1 phi_i(r1) - phi_i(r1) \grad_r1 phi_k(r1)) . \int dr2 \grad_r1 u(r1,r2) \phi_l(r2) \phi_j(r2)

    This is obtained by integration by parts.


    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`ao_num`
       * :c:data:`aos_grad_in_r_array_transp_bis`
       * :c:data:`aos_in_r_array_transp`
       * :c:data:`ezfio_filename`
       * :c:data:`final_grid_points`
       * :c:data:`int2_grad1_u12_ao_test`
       * :c:data:`mpi_master`
       * :c:data:`n_points_final_grid`
       * :c:data:`read_tc_integ`



.. c:var:: double tc_grad_square_ao_new


    File : :file:`test_non_h_ints.irp.f`

    .. code:: fortran

        double precision, allocatable	:: tc_grad_square_ao_new	(ao_num,ao_num,ao_num,ao_num)



    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`ao_num`
       * :c:data:`aos_grad_in_r_array_transp_bis`
       * :c:data:`aos_in_r_array_transp`
       * :c:data:`env_square_grad`
       * :c:data:`env_type`
       * :c:data:`final_grid_points`
       * :c:data:`int2_grad1_u12_square_ao`
       * :c:data:`int2_u2_env2`
       * :c:data:`j1e_type`
       * :c:data:`j2e_type`
       * :c:data:`n_points_final_grid`
       * :c:data:`tc_integ_type`
       * :c:data:`use_ipp`



.. c:var:: double tc_grad_square_ao_test


    File : :file:`grad_squared_manu.irp.f`

    .. code:: fortran

        double precision, allocatable	:: tc_grad_square_ao_test	(ao_num,ao_num,ao_num,ao_num)



    tc_grad_square_ao_test(k,i,l,j) = -1/2 <kl | |\grad_1 u(r1,r2)|^2 + |\grad_1 u(r1,r2)|^2 | ij>


    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`ao_num`
       * :c:data:`aos_in_r_array_transp`
       * :c:data:`ezfio_filename`
       * :c:data:`final_grid_points`
       * :c:data:`grad12_j12_test`
       * :c:data:`mpi_master`
       * :c:data:`n_points_final_grid`
       * :c:data:`read_tc_integ`
       * :c:data:`u12_grad1_u12_env_grad1_env_test`
       * :c:data:`u12sq_envsq_test`



.. c:var:: double tc_grad_square_ao_test_ref


    File : :file:`grad_squared_manu.irp.f`

    .. code:: fortran

        double precision, allocatable	:: tc_grad_square_ao_test_ref	(ao_num,ao_num,ao_num,ao_num)



    tc_grad_square_ao_test_ref(k,i,l,j) = -1/2 <kl | |\grad_1 u(r1,r2)|^2 + |\grad_1 u(r1,r2)|^2 | ij>


    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`ao_num`
       * :c:data:`aos_in_r_array_transp`
       * :c:data:`final_grid_points`
       * :c:data:`grad12_j12_test`
       * :c:data:`n_points_final_grid`
       * :c:data:`u12_grad1_u12_env_grad1_env_test`
       * :c:data:`u12sq_envsq_test`



.. c:var:: bool tc_integ_num_seq


    File : :file:`tc_integ.irp.f`

    .. code:: fortran

        logical	:: tc_integ_num_seq


    If |true|, the numeric TC integrals int2_grad1_u12_ao and
    int2_grad1_u12_square_ao are built point by point
    (get_grad1_u12_withsq_r1_seq), else in one shot from grad1_u12_num.
    The one-shot path gives :math:`\nabla_2 J(r_2,r_1)` , which is
    :math:`-\nabla_1 J(r_1,r_2)`  (the TC Hamiltonian of :math:`-J` , same spectrum)
    only when J depends on :math:`r_{12}`  alone, and has no one-body term:
    the point-by-point path is used whenever |tc_save_mem| is true, the
    two-body Jastrow depends on the positions (Mur, Murgauss), or a
    one-body Jastrow is present.

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`j1e_type`
       * :c:data:`j2e_type`
       * :c:data:`tc_save_mem`

    Needed by:

    .. hlist::
       :columns: 3

       * :c:data:`int2_grad1_u12_ao`
       * :c:data:`int2_grad1_u12_square_ao`


.. c:var:: double three_body_ints_bi_ort


    File : :file:`three_body_ints_bi_ort.irp.f`

    .. code:: fortran

        double precision, allocatable	:: three_body_ints_bi_ort	(mo_num,mo_num,mo_num,mo_num,mo_num,mo_num)


    matrix element of the -L  three-body operator

    notice the -1 sign: in this way three_body_ints_bi_ort can be directly used to compute Slater rules :)

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`final_grid_points`
       * :c:data:`int2_grad1_u12_ao_transp`
       * :c:data:`int2_grad1_u12_bimo_t`
       * :c:data:`mo_l_coef`
       * :c:data:`mo_num`
       * :c:data:`mo_r_coef`
       * :c:data:`mos_l_in_r_array_transp`
       * :c:data:`mos_l_in_r_array_transp`
       * :c:data:`n_points_final_grid`

    Needed by:

    .. hlist::
       :columns: 3

       * :c:data:`htilde_matrix_elmt_bi_ortho`


.. c:var:: double three_e_3_idx_cycle_1_bi_ort


    File : :file:`three_body_ijm.irp.f`

    .. code:: fortran

        double precision, allocatable	:: three_e_3_idx_cycle_1_bi_ort	(mo_num,mo_num,mo_num)



    matrix element of the -L  three-body operator ON A BI ORTHONORMAL BASIS for the first cyclic permutation

    three_e_3_idx_cycle_1_bi_ort(m,j,i) = <mji|-L|jim>

    notice the -1 sign: in this way three_e_3_idx_direct_bi_ort can be directly used to compute Slater rules with a + sign


    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`final_grid_points`
       * :c:data:`int2_grad1_u12_bimo_t`
       * :c:data:`mo_l_coef`
       * :c:data:`mo_num`
       * :c:data:`mo_r_coef`
       * :c:data:`mos_l_in_r_array_transp`
       * :c:data:`mos_l_in_r_array_transp`
       * :c:data:`n_points_final_grid`

    Needed by:

    .. hlist::
       :columns: 3

       * :c:data:`htilde_matrix_elmt_bi_ortho`
       * :c:data:`three_e_diag_parrallel_spin_prov`


.. c:var:: double three_e_3_idx_cycle_2_bi_ort


    File : :file:`three_body_ijm.irp.f`

    .. code:: fortran

        double precision, allocatable	:: three_e_3_idx_cycle_2_bi_ort	(mo_num,mo_num,mo_num)



    matrix element of the -L  three-body operator ON A BI ORTHONORMAL BASIS for the second cyclic permutation

    three_e_3_idx_direct_bi_ort(m,j,i) = <mji|-L|imj>

    notice the -1 sign: in this way three_e_3_idx_direct_bi_ort can be directly used to compute Slater rules with a + sign


    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`final_grid_points`
       * :c:data:`int2_grad1_u12_bimo_t`
       * :c:data:`mo_l_coef`
       * :c:data:`mo_num`
       * :c:data:`mo_r_coef`
       * :c:data:`mos_l_in_r_array_transp`
       * :c:data:`mos_l_in_r_array_transp`
       * :c:data:`n_points_final_grid`

    Needed by:

    .. hlist::
       :columns: 3

       * :c:data:`htilde_matrix_elmt_bi_ortho`
       * :c:data:`three_e_diag_parrallel_spin_prov`


.. c:var:: double three_e_3_idx_direct_bi_ort


    File : :file:`three_body_ijm.irp.f`

    .. code:: fortran

        double precision, allocatable	:: three_e_3_idx_direct_bi_ort	(mo_num,mo_num,mo_num)



    matrix element of the -L  three-body operator ON A BI ORTHONORMAL BASIS for the direct terms

    three_e_3_idx_direct_bi_ort(m,j,i) = <mji|-L|mji>

    notice the -1 sign: in this way three_e_3_idx_direct_bi_ort can be directly used to compute Slater rules with a + sign


    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`final_grid_points`
       * :c:data:`int2_grad1_u12_bimo_t`
       * :c:data:`mo_l_coef`
       * :c:data:`mo_num`
       * :c:data:`mo_r_coef`
       * :c:data:`mos_l_in_r_array_transp`
       * :c:data:`mos_l_in_r_array_transp`
       * :c:data:`n_points_final_grid`

    Needed by:

    .. hlist::
       :columns: 3

       * :c:data:`htilde_matrix_elmt_bi_ortho`
       * :c:data:`ref_tc_energy_tot`
       * :c:data:`three_e_diag_parrallel_spin_prov`


.. c:var:: double three_e_3_idx_exch12_bi_ort


    File : :file:`three_body_ijm.irp.f`

    .. code:: fortran

        double precision, allocatable	:: three_e_3_idx_exch12_bi_ort	(mo_num,mo_num,mo_num)



    matrix element of the -L  three-body operator ON A BI ORTHONORMAL BASIS for the permutations of particle 1 and 2

    three_e_3_idx_exch12_bi_ort(m,j,i) = <mji|-L|mij>

    notice the -1 sign: in this way three_e_3_idx_direct_bi_ort can be directly used to compute Slater rules with a + sign


    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`final_grid_points`
       * :c:data:`int2_grad1_u12_bimo_t`
       * :c:data:`mo_l_coef`
       * :c:data:`mo_num`
       * :c:data:`mo_r_coef`
       * :c:data:`mos_l_in_r_array_transp`
       * :c:data:`mos_l_in_r_array_transp`
       * :c:data:`n_points_final_grid`

    Needed by:

    .. hlist::
       :columns: 3

       * :c:data:`htilde_matrix_elmt_bi_ortho`
       * :c:data:`ref_tc_energy_tot`
       * :c:data:`three_e_diag_parrallel_spin_prov`


.. c:var:: double three_e_3_idx_exch12_bi_ort_new


    File : :file:`three_body_ijm.irp.f`

    .. code:: fortran

        double precision, allocatable	:: three_e_3_idx_exch12_bi_ort_new	(mo_num,mo_num,mo_num)



    matrix element of the -L  three-body operator ON A BI ORTHONORMAL BASIS for the permutations of particle 1 and 2

    three_e_3_idx_exch12_bi_ort_new(m,j,i) = <mji|-L|mij>

    notice the -1 sign: in this way three_e_3_idx_direct_bi_ort can be directly used to compute Slater rules with a + sign


    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`final_grid_points`
       * :c:data:`int2_grad1_u12_bimo_t`
       * :c:data:`mo_l_coef`
       * :c:data:`mo_num`
       * :c:data:`mo_r_coef`
       * :c:data:`mos_l_in_r_array_transp`
       * :c:data:`mos_l_in_r_array_transp`
       * :c:data:`n_points_final_grid`



.. c:var:: double three_e_3_idx_exch13_bi_ort


    File : :file:`three_body_ijm.irp.f`

    .. code:: fortran

        double precision, allocatable	:: three_e_3_idx_exch13_bi_ort	(mo_num,mo_num,mo_num)



    matrix element of the -L  three-body operator ON A BI ORTHONORMAL BASIS for the permutations of particle 1 and 3

    three_e_3_idx_exch13_bi_ort(m,j,i) = <mji|-L|ijm>

    notice the -1 sign: in this way three_e_3_idx_direct_bi_ort can be directly used to compute Slater rules with a + sign


    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`final_grid_points`
       * :c:data:`int2_grad1_u12_bimo_t`
       * :c:data:`mo_l_coef`
       * :c:data:`mo_num`
       * :c:data:`mo_r_coef`
       * :c:data:`mos_l_in_r_array_transp`
       * :c:data:`mos_l_in_r_array_transp`
       * :c:data:`n_points_final_grid`

    Needed by:

    .. hlist::
       :columns: 3

       * :c:data:`htilde_matrix_elmt_bi_ortho`
       * :c:data:`three_e_diag_parrallel_spin_prov`


.. c:var:: double three_e_3_idx_exch23_bi_ort


    File : :file:`three_body_ijm.irp.f`

    .. code:: fortran

        double precision, allocatable	:: three_e_3_idx_exch23_bi_ort	(mo_num,mo_num,mo_num)



    matrix element of the -L  three-body operator ON A BI ORTHONORMAL BASIS for the permutations of particle 2 and 3

    three_e_3_idx_exch23_bi_ort(m,j,i) = <mji|-L|jmi>

    notice the -1 sign: in this way three_e_3_idx_direct_bi_ort can be directly used to compute Slater rules with a + sign


    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`final_grid_points`
       * :c:data:`int2_grad1_u12_bimo_t`
       * :c:data:`mo_l_coef`
       * :c:data:`mo_num`
       * :c:data:`mo_r_coef`
       * :c:data:`mos_l_in_r_array_transp`
       * :c:data:`mos_l_in_r_array_transp`
       * :c:data:`n_points_final_grid`

    Needed by:

    .. hlist::
       :columns: 3

       * :c:data:`htilde_matrix_elmt_bi_ortho`
       * :c:data:`three_e_diag_parrallel_spin_prov`


.. c:var:: double three_e_4_idx_cycle_1_bi_ort


    File : :file:`three_body_ijmk.irp.f`

    .. code:: fortran

        double precision, allocatable	:: three_e_4_idx_direct_bi_ort	(mo_num,mo_num,mo_num,mo_num)
        double precision, allocatable	:: three_e_4_idx_exch13_bi_ort	(mo_num,mo_num,mo_num,mo_num)
        double precision, allocatable	:: three_e_4_idx_exch23_bi_ort	(mo_num,mo_num,mo_num,mo_num)
        double precision, allocatable	:: three_e_4_idx_cycle_1_bi_ort	(mo_num,mo_num,mo_num,mo_num)



    matrix element of the -L  three-body operator FOR THE DIRECT TERMS OF SINGLE EXCITATIONS AND BI ORTHO MOs

    three_e_4_idx_direct_bi_ort (m,j,k,i) = < m j k | -L | m j i > ::: notice that i is the RIGHT MO and k is the LEFT MO
    three_e_4_idx_exch13_bi_ort (m,j,k,i) = < m j k | -L | i j m > ::: notice that i is the RIGHT MO and k is the LEFT MO
    three_e_4_idx_exch23_bi_ort (m,j,k,i) = < m j k | -L | j m i > ::: notice that i is the RIGHT MO and k is the LEFT MO
    three_e_4_idx_cycle_1_bi_ort(m,j,k,i) = < m j k | -L | j i m > ::: notice that i is the RIGHT MO and k is the LEFT MO

    notice the -1 sign: in this way three_e_4_idx_direct_bi_ort can be directly used to compute Slater rules with a + sign

    three_e_4_idx_direct_bi_ort (m,j,k,i) : Lk Ri Imm Ijj + Lj Rj Imm Iki + Lm Rm Ijj Iki
    three_e_4_idx_exch13_bi_ort (m,j,k,i) : Lk Rm Imi Ijj + Lj Rj Imi Ikm + Lm Ri Ijj Ikm
    three_e_4_idx_exch23_bi_ort (m,j,k,i) : Lk Ri Imj Ijm + Lj Rm Imj Iki + Lm Rj Ijm Iki
    three_e_4_idx_cycle_1_bi_ort(m,j,k,i) : Lk Rm Imj Iji + Lj Ri Imj Ikm + Lm Rj Iji Ikm


    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`final_grid_points`
       * :c:data:`int2_grad1_u12_bimo_t`
       * :c:data:`mo_num`
       * :c:data:`mos_l_in_r_array_transp`
       * :c:data:`mos_l_in_r_array_transp`
       * :c:data:`n_points_final_grid`

    Needed by:

    .. hlist::
       :columns: 3

       * :c:data:`htilde_matrix_elmt_bi_ortho`
       * :c:data:`three_e_single_parrallel_spin_prov`


.. c:var:: double three_e_4_idx_cycle_1_bi_ort_n4


    File : :file:`three_body_ijmk_n4.irp.f`

    .. code:: fortran

        double precision, allocatable	:: three_e_4_idx_direct_bi_ort_n4	(mo_num,mo_num,mo_num,mo_num)
        double precision, allocatable	:: three_e_4_idx_exch13_bi_ort_n4	(mo_num,mo_num,mo_num,mo_num)
        double precision, allocatable	:: three_e_4_idx_cycle_1_bi_ort_n4	(mo_num,mo_num,mo_num,mo_num)



    matrix element of the -L  three-body operator FOR THE DIRECT TERMS OF SINGLE EXCITATIONS AND BI ORTHO MOs

    three_e_4_idx_direct_bi_ort_n4 (m,j,k,i) = < m j k | -L | m j i > ::: notice that i is the RIGHT MO and k is the LEFT MO
    three_e_4_idx_exch13_bi_ort_n4 (m,j,k,i) = < m j k | -L | i j m > ::: notice that i is the RIGHT MO and k is the LEFT MO
    three_e_4_idx_exch12_bi_ort_n4 (m,j,k,i) = < m j k | -L | m i j > ::: notice that i is the RIGHT MO and k is the LEFT MO
                                             = three_e_4_idx_exch13_bi_ort_n4 (j,m,k,i)
    three_e_4_idx_cycle_1_bi_ort_n4(m,j,k,i) = < m j k | -L | j i m > ::: notice that i is the RIGHT MO and k is the LEFT MO
    three_e_4_idx_cycle_2_bi_ort_n4(m,j,k,i) = < m j k | -L | i m j > ::: notice that i is the RIGHT MO and k is the LEFT MO
                                             = three_e_4_idx_cycle_1_bi_ort_n4(j,m,k,i)

    notice the -1 sign: in this way three_e_4_idx_direct_bi_ort_n4 can be directly used to compute Slater rules with a + sign

    three_e_4_idx_direct_bi_ort_n4 (m,j,k,i) : Lk Ri Imm Ijj + Lj Rj Imm Iki + Lm Rm Ijj Iki
    three_e_4_idx_exch13_bi_ort_n4 (m,j,k,i) : Lk Rm Imi Ijj + Lj Rj Imi Ikm + Lm Ri Ijj Ikm
    three_e_4_idx_cycle_1_bi_ort_n4(m,j,k,i) : Lk Rm Imj Iji + Lj Ri Imj Ikm + Lm Rj Iji Ikm


    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`final_grid_points`
       * :c:data:`int2_grad1_u12_bimo_t`
       * :c:data:`mo_num`
       * :c:data:`mos_l_in_r_array_transp`
       * :c:data:`mos_l_in_r_array_transp`
       * :c:data:`n_points_final_grid`



.. c:var:: double three_e_4_idx_cycle_1_bi_ort_old


    File : :file:`three_body_ijmk_old.irp.f`

    .. code:: fortran

        double precision, allocatable	:: three_e_4_idx_cycle_1_bi_ort_old	(mo_num,mo_num,mo_num,mo_num)



    matrix element of the -L  three-body operator FOR THE FIRST CYCLIC PERMUTATION TERMS OF SINGLE EXCITATIONS AND BI ORTHO MOs

    three_e_4_idx_cycle_1_bi_ort_old(m,j,k,i) = <mjk|-L|jim> ::: notice that i is the RIGHT MO and k is the LEFT MO

    notice the -1 sign: in this way three_e_3_idx_direct_bi_ort can be directly used to compute Slater rules with a + sign


    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`final_grid_points`
       * :c:data:`int2_grad1_u12_bimo_t`
       * :c:data:`mo_l_coef`
       * :c:data:`mo_num`
       * :c:data:`mo_r_coef`
       * :c:data:`mos_l_in_r_array_transp`
       * :c:data:`mos_l_in_r_array_transp`
       * :c:data:`n_points_final_grid`



.. c:var:: double three_e_4_idx_cycle_2_bi_ort_old


    File : :file:`three_body_ijmk_old.irp.f`

    .. code:: fortran

        double precision, allocatable	:: three_e_4_idx_cycle_2_bi_ort_old	(mo_num,mo_num,mo_num,mo_num)



    matrix element of the -L  three-body operator FOR THE FIRST CYCLIC PERMUTATION TERMS OF SINGLE EXCITATIONS AND BI ORTHO MOs

    three_e_4_idx_cycle_2_bi_ort_old(m,j,k,i) = <mjk|-L|imj> ::: notice that i is the RIGHT MO and k is the LEFT MO

    notice the -1 sign: in this way three_e_3_idx_direct_bi_ort can be directly used to compute Slater rules with a + sign


    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`final_grid_points`
       * :c:data:`int2_grad1_u12_bimo_t`
       * :c:data:`mo_l_coef`
       * :c:data:`mo_num`
       * :c:data:`mo_r_coef`
       * :c:data:`mos_l_in_r_array_transp`
       * :c:data:`mos_l_in_r_array_transp`
       * :c:data:`n_points_final_grid`



.. c:var:: double three_e_4_idx_direct_bi_ort


    File : :file:`three_body_ijmk.irp.f`

    .. code:: fortran

        double precision, allocatable	:: three_e_4_idx_direct_bi_ort	(mo_num,mo_num,mo_num,mo_num)
        double precision, allocatable	:: three_e_4_idx_exch13_bi_ort	(mo_num,mo_num,mo_num,mo_num)
        double precision, allocatable	:: three_e_4_idx_exch23_bi_ort	(mo_num,mo_num,mo_num,mo_num)
        double precision, allocatable	:: three_e_4_idx_cycle_1_bi_ort	(mo_num,mo_num,mo_num,mo_num)



    matrix element of the -L  three-body operator FOR THE DIRECT TERMS OF SINGLE EXCITATIONS AND BI ORTHO MOs

    three_e_4_idx_direct_bi_ort (m,j,k,i) = < m j k | -L | m j i > ::: notice that i is the RIGHT MO and k is the LEFT MO
    three_e_4_idx_exch13_bi_ort (m,j,k,i) = < m j k | -L | i j m > ::: notice that i is the RIGHT MO and k is the LEFT MO
    three_e_4_idx_exch23_bi_ort (m,j,k,i) = < m j k | -L | j m i > ::: notice that i is the RIGHT MO and k is the LEFT MO
    three_e_4_idx_cycle_1_bi_ort(m,j,k,i) = < m j k | -L | j i m > ::: notice that i is the RIGHT MO and k is the LEFT MO

    notice the -1 sign: in this way three_e_4_idx_direct_bi_ort can be directly used to compute Slater rules with a + sign

    three_e_4_idx_direct_bi_ort (m,j,k,i) : Lk Ri Imm Ijj + Lj Rj Imm Iki + Lm Rm Ijj Iki
    three_e_4_idx_exch13_bi_ort (m,j,k,i) : Lk Rm Imi Ijj + Lj Rj Imi Ikm + Lm Ri Ijj Ikm
    three_e_4_idx_exch23_bi_ort (m,j,k,i) : Lk Ri Imj Ijm + Lj Rm Imj Iki + Lm Rj Ijm Iki
    three_e_4_idx_cycle_1_bi_ort(m,j,k,i) : Lk Rm Imj Iji + Lj Ri Imj Ikm + Lm Rj Iji Ikm


    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`final_grid_points`
       * :c:data:`int2_grad1_u12_bimo_t`
       * :c:data:`mo_num`
       * :c:data:`mos_l_in_r_array_transp`
       * :c:data:`mos_l_in_r_array_transp`
       * :c:data:`n_points_final_grid`

    Needed by:

    .. hlist::
       :columns: 3

       * :c:data:`htilde_matrix_elmt_bi_ortho`
       * :c:data:`three_e_single_parrallel_spin_prov`


.. c:var:: double three_e_4_idx_direct_bi_ort_n4


    File : :file:`three_body_ijmk_n4.irp.f`

    .. code:: fortran

        double precision, allocatable	:: three_e_4_idx_direct_bi_ort_n4	(mo_num,mo_num,mo_num,mo_num)
        double precision, allocatable	:: three_e_4_idx_exch13_bi_ort_n4	(mo_num,mo_num,mo_num,mo_num)
        double precision, allocatable	:: three_e_4_idx_cycle_1_bi_ort_n4	(mo_num,mo_num,mo_num,mo_num)



    matrix element of the -L  three-body operator FOR THE DIRECT TERMS OF SINGLE EXCITATIONS AND BI ORTHO MOs

    three_e_4_idx_direct_bi_ort_n4 (m,j,k,i) = < m j k | -L | m j i > ::: notice that i is the RIGHT MO and k is the LEFT MO
    three_e_4_idx_exch13_bi_ort_n4 (m,j,k,i) = < m j k | -L | i j m > ::: notice that i is the RIGHT MO and k is the LEFT MO
    three_e_4_idx_exch12_bi_ort_n4 (m,j,k,i) = < m j k | -L | m i j > ::: notice that i is the RIGHT MO and k is the LEFT MO
                                             = three_e_4_idx_exch13_bi_ort_n4 (j,m,k,i)
    three_e_4_idx_cycle_1_bi_ort_n4(m,j,k,i) = < m j k | -L | j i m > ::: notice that i is the RIGHT MO and k is the LEFT MO
    three_e_4_idx_cycle_2_bi_ort_n4(m,j,k,i) = < m j k | -L | i m j > ::: notice that i is the RIGHT MO and k is the LEFT MO
                                             = three_e_4_idx_cycle_1_bi_ort_n4(j,m,k,i)

    notice the -1 sign: in this way three_e_4_idx_direct_bi_ort_n4 can be directly used to compute Slater rules with a + sign

    three_e_4_idx_direct_bi_ort_n4 (m,j,k,i) : Lk Ri Imm Ijj + Lj Rj Imm Iki + Lm Rm Ijj Iki
    three_e_4_idx_exch13_bi_ort_n4 (m,j,k,i) : Lk Rm Imi Ijj + Lj Rj Imi Ikm + Lm Ri Ijj Ikm
    three_e_4_idx_cycle_1_bi_ort_n4(m,j,k,i) : Lk Rm Imj Iji + Lj Ri Imj Ikm + Lm Rj Iji Ikm


    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`final_grid_points`
       * :c:data:`int2_grad1_u12_bimo_t`
       * :c:data:`mo_num`
       * :c:data:`mos_l_in_r_array_transp`
       * :c:data:`mos_l_in_r_array_transp`
       * :c:data:`n_points_final_grid`



.. c:var:: double three_e_4_idx_direct_bi_ort_old


    File : :file:`three_body_ijmk_old.irp.f`

    .. code:: fortran

        double precision, allocatable	:: three_e_4_idx_direct_bi_ort_old	(mo_num,mo_num,mo_num,mo_num)



    matrix element of the -L  three-body operator FOR THE DIRECT TERMS OF SINGLE EXCITATIONS AND BI ORTHO MOs

    three_e_4_idx_direct_bi_ort_old(m,j,k,i) = <mjk|-L|mji> ::: notice that i is the RIGHT MO and k is the LEFT MO

    notice the -1 sign: in this way three_e_3_idx_direct_bi_ort can be directly used to compute Slater rules with a + sign


    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`final_grid_points`
       * :c:data:`int2_grad1_u12_bimo_t`
       * :c:data:`mo_l_coef`
       * :c:data:`mo_num`
       * :c:data:`mo_r_coef`
       * :c:data:`mos_l_in_r_array_transp`
       * :c:data:`mos_l_in_r_array_transp`
       * :c:data:`n_points_final_grid`



.. c:var:: double three_e_4_idx_exch12_bi_ort_old


    File : :file:`three_body_ijmk_old.irp.f`

    .. code:: fortran

        double precision, allocatable	:: three_e_4_idx_exch12_bi_ort_old	(mo_num,mo_num,mo_num,mo_num)



    matrix element of the -L  three-body operator FOR THE DIRECT TERMS OF SINGLE EXCITATIONS AND BI ORTHO MOs

    three_e_4_idx_exch12_bi_ort_old(m,j,k,i) = <mjk|-L|mij> ::: notice that i is the RIGHT MO and k is the LEFT MO

    notice the -1 sign: in this way three_e_3_idx_direct_bi_ort can be directly used to compute Slater rules with a + sign


    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`final_grid_points`
       * :c:data:`int2_grad1_u12_bimo_t`
       * :c:data:`mo_l_coef`
       * :c:data:`mo_num`
       * :c:data:`mo_r_coef`
       * :c:data:`mos_l_in_r_array_transp`
       * :c:data:`mos_l_in_r_array_transp`
       * :c:data:`n_points_final_grid`



.. c:var:: double three_e_4_idx_exch13_bi_ort


    File : :file:`three_body_ijmk.irp.f`

    .. code:: fortran

        double precision, allocatable	:: three_e_4_idx_direct_bi_ort	(mo_num,mo_num,mo_num,mo_num)
        double precision, allocatable	:: three_e_4_idx_exch13_bi_ort	(mo_num,mo_num,mo_num,mo_num)
        double precision, allocatable	:: three_e_4_idx_exch23_bi_ort	(mo_num,mo_num,mo_num,mo_num)
        double precision, allocatable	:: three_e_4_idx_cycle_1_bi_ort	(mo_num,mo_num,mo_num,mo_num)



    matrix element of the -L  three-body operator FOR THE DIRECT TERMS OF SINGLE EXCITATIONS AND BI ORTHO MOs

    three_e_4_idx_direct_bi_ort (m,j,k,i) = < m j k | -L | m j i > ::: notice that i is the RIGHT MO and k is the LEFT MO
    three_e_4_idx_exch13_bi_ort (m,j,k,i) = < m j k | -L | i j m > ::: notice that i is the RIGHT MO and k is the LEFT MO
    three_e_4_idx_exch23_bi_ort (m,j,k,i) = < m j k | -L | j m i > ::: notice that i is the RIGHT MO and k is the LEFT MO
    three_e_4_idx_cycle_1_bi_ort(m,j,k,i) = < m j k | -L | j i m > ::: notice that i is the RIGHT MO and k is the LEFT MO

    notice the -1 sign: in this way three_e_4_idx_direct_bi_ort can be directly used to compute Slater rules with a + sign

    three_e_4_idx_direct_bi_ort (m,j,k,i) : Lk Ri Imm Ijj + Lj Rj Imm Iki + Lm Rm Ijj Iki
    three_e_4_idx_exch13_bi_ort (m,j,k,i) : Lk Rm Imi Ijj + Lj Rj Imi Ikm + Lm Ri Ijj Ikm
    three_e_4_idx_exch23_bi_ort (m,j,k,i) : Lk Ri Imj Ijm + Lj Rm Imj Iki + Lm Rj Ijm Iki
    three_e_4_idx_cycle_1_bi_ort(m,j,k,i) : Lk Rm Imj Iji + Lj Ri Imj Ikm + Lm Rj Iji Ikm


    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`final_grid_points`
       * :c:data:`int2_grad1_u12_bimo_t`
       * :c:data:`mo_num`
       * :c:data:`mos_l_in_r_array_transp`
       * :c:data:`mos_l_in_r_array_transp`
       * :c:data:`n_points_final_grid`

    Needed by:

    .. hlist::
       :columns: 3

       * :c:data:`htilde_matrix_elmt_bi_ortho`
       * :c:data:`three_e_single_parrallel_spin_prov`


.. c:var:: double three_e_4_idx_exch13_bi_ort_n4


    File : :file:`three_body_ijmk_n4.irp.f`

    .. code:: fortran

        double precision, allocatable	:: three_e_4_idx_direct_bi_ort_n4	(mo_num,mo_num,mo_num,mo_num)
        double precision, allocatable	:: three_e_4_idx_exch13_bi_ort_n4	(mo_num,mo_num,mo_num,mo_num)
        double precision, allocatable	:: three_e_4_idx_cycle_1_bi_ort_n4	(mo_num,mo_num,mo_num,mo_num)



    matrix element of the -L  three-body operator FOR THE DIRECT TERMS OF SINGLE EXCITATIONS AND BI ORTHO MOs

    three_e_4_idx_direct_bi_ort_n4 (m,j,k,i) = < m j k | -L | m j i > ::: notice that i is the RIGHT MO and k is the LEFT MO
    three_e_4_idx_exch13_bi_ort_n4 (m,j,k,i) = < m j k | -L | i j m > ::: notice that i is the RIGHT MO and k is the LEFT MO
    three_e_4_idx_exch12_bi_ort_n4 (m,j,k,i) = < m j k | -L | m i j > ::: notice that i is the RIGHT MO and k is the LEFT MO
                                             = three_e_4_idx_exch13_bi_ort_n4 (j,m,k,i)
    three_e_4_idx_cycle_1_bi_ort_n4(m,j,k,i) = < m j k | -L | j i m > ::: notice that i is the RIGHT MO and k is the LEFT MO
    three_e_4_idx_cycle_2_bi_ort_n4(m,j,k,i) = < m j k | -L | i m j > ::: notice that i is the RIGHT MO and k is the LEFT MO
                                             = three_e_4_idx_cycle_1_bi_ort_n4(j,m,k,i)

    notice the -1 sign: in this way three_e_4_idx_direct_bi_ort_n4 can be directly used to compute Slater rules with a + sign

    three_e_4_idx_direct_bi_ort_n4 (m,j,k,i) : Lk Ri Imm Ijj + Lj Rj Imm Iki + Lm Rm Ijj Iki
    three_e_4_idx_exch13_bi_ort_n4 (m,j,k,i) : Lk Rm Imi Ijj + Lj Rj Imi Ikm + Lm Ri Ijj Ikm
    three_e_4_idx_cycle_1_bi_ort_n4(m,j,k,i) : Lk Rm Imj Iji + Lj Ri Imj Ikm + Lm Rj Iji Ikm


    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`final_grid_points`
       * :c:data:`int2_grad1_u12_bimo_t`
       * :c:data:`mo_num`
       * :c:data:`mos_l_in_r_array_transp`
       * :c:data:`mos_l_in_r_array_transp`
       * :c:data:`n_points_final_grid`



.. c:var:: double three_e_4_idx_exch13_bi_ort_old


    File : :file:`three_body_ijmk_old.irp.f`

    .. code:: fortran

        double precision, allocatable	:: three_e_4_idx_exch13_bi_ort_old	(mo_num,mo_num,mo_num,mo_num)



    matrix element of the -L  three-body operator FOR THE DIRECT TERMS OF SINGLE EXCITATIONS AND BI ORTHO MOs

    three_e_4_idx_exch13_bi_ort_old(m,j,k,i) = <mjk|-L|ijm> ::: notice that i is the RIGHT MO and k is the LEFT MO

    notice the -1 sign: in this way three_e_3_idx_direct_bi_ort can be directly used to compute Slater rules with a + sign

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`final_grid_points`
       * :c:data:`int2_grad1_u12_bimo_t`
       * :c:data:`mo_l_coef`
       * :c:data:`mo_num`
       * :c:data:`mo_r_coef`
       * :c:data:`mos_l_in_r_array_transp`
       * :c:data:`mos_l_in_r_array_transp`
       * :c:data:`n_points_final_grid`



.. c:var:: double three_e_4_idx_exch23_bi_ort


    File : :file:`three_body_ijmk.irp.f`

    .. code:: fortran

        double precision, allocatable	:: three_e_4_idx_direct_bi_ort	(mo_num,mo_num,mo_num,mo_num)
        double precision, allocatable	:: three_e_4_idx_exch13_bi_ort	(mo_num,mo_num,mo_num,mo_num)
        double precision, allocatable	:: three_e_4_idx_exch23_bi_ort	(mo_num,mo_num,mo_num,mo_num)
        double precision, allocatable	:: three_e_4_idx_cycle_1_bi_ort	(mo_num,mo_num,mo_num,mo_num)



    matrix element of the -L  three-body operator FOR THE DIRECT TERMS OF SINGLE EXCITATIONS AND BI ORTHO MOs

    three_e_4_idx_direct_bi_ort (m,j,k,i) = < m j k | -L | m j i > ::: notice that i is the RIGHT MO and k is the LEFT MO
    three_e_4_idx_exch13_bi_ort (m,j,k,i) = < m j k | -L | i j m > ::: notice that i is the RIGHT MO and k is the LEFT MO
    three_e_4_idx_exch23_bi_ort (m,j,k,i) = < m j k | -L | j m i > ::: notice that i is the RIGHT MO and k is the LEFT MO
    three_e_4_idx_cycle_1_bi_ort(m,j,k,i) = < m j k | -L | j i m > ::: notice that i is the RIGHT MO and k is the LEFT MO

    notice the -1 sign: in this way three_e_4_idx_direct_bi_ort can be directly used to compute Slater rules with a + sign

    three_e_4_idx_direct_bi_ort (m,j,k,i) : Lk Ri Imm Ijj + Lj Rj Imm Iki + Lm Rm Ijj Iki
    three_e_4_idx_exch13_bi_ort (m,j,k,i) : Lk Rm Imi Ijj + Lj Rj Imi Ikm + Lm Ri Ijj Ikm
    three_e_4_idx_exch23_bi_ort (m,j,k,i) : Lk Ri Imj Ijm + Lj Rm Imj Iki + Lm Rj Ijm Iki
    three_e_4_idx_cycle_1_bi_ort(m,j,k,i) : Lk Rm Imj Iji + Lj Ri Imj Ikm + Lm Rj Iji Ikm


    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`final_grid_points`
       * :c:data:`int2_grad1_u12_bimo_t`
       * :c:data:`mo_num`
       * :c:data:`mos_l_in_r_array_transp`
       * :c:data:`mos_l_in_r_array_transp`
       * :c:data:`n_points_final_grid`

    Needed by:

    .. hlist::
       :columns: 3

       * :c:data:`htilde_matrix_elmt_bi_ortho`
       * :c:data:`three_e_single_parrallel_spin_prov`


.. c:var:: double three_e_4_idx_exch23_bi_ort_n4


    File : :file:`three_body_ijmk_n4.irp.f`

    .. code:: fortran

        double precision, allocatable	:: three_e_4_idx_exch23_bi_ort_n4	(mo_num,mo_num,mo_num,mo_num)



    matrix element of the -L  three-body operator FOR THE DIRECT TERMS OF SINGLE EXCITATIONS AND BI ORTHO MOs

    three_e_4_idx_exch23_bi_ort_n4 (m,j,k,i) = < m j k | -L | j m i > ::: notice that i is the RIGHT MO and k is the LEFT MO

    notice the -1 sign: in this way three_e_4_idx_direct_bi_ort_n4 can be directly used to compute Slater rules with a + sign

    three_e_4_idx_exch23_bi_ort_n4 (m,j,k,i) : Lk Ri Imj Ijm + Lj Rm Imj Iki + Lm Rj Ijm Iki


    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`final_grid_points`
       * :c:data:`int2_grad1_u12_bimo_t`
       * :c:data:`mo_num`
       * :c:data:`mos_l_in_r_array_transp`
       * :c:data:`mos_l_in_r_array_transp`
       * :c:data:`n_points_final_grid`



.. c:var:: double three_e_4_idx_exch23_bi_ort_old


    File : :file:`three_body_ijmk_old.irp.f`

    .. code:: fortran

        double precision, allocatable	:: three_e_4_idx_exch23_bi_ort_old	(mo_num,mo_num,mo_num,mo_num)



    matrix element of the -L  three-body operator FOR THE DIRECT TERMS OF SINGLE EXCITATIONS AND BI ORTHO MOs

    three_e_4_idx_exch23_bi_ort_old(m,j,k,i) = <mjk|-L|jmi> ::: notice that i is the RIGHT MO and k is the LEFT MO

    notice the -1 sign: in this way three_e_3_idx_direct_bi_ort can be directly used to compute Slater rules with a + sign


    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`final_grid_points`
       * :c:data:`int2_grad1_u12_bimo_t`
       * :c:data:`mo_l_coef`
       * :c:data:`mo_num`
       * :c:data:`mo_r_coef`
       * :c:data:`mos_l_in_r_array_transp`
       * :c:data:`mos_l_in_r_array_transp`
       * :c:data:`n_points_final_grid`



.. c:var:: double three_e_5_idx_cycle_1_bi_ort


    File : :file:`three_body_ijmkl.irp.f`

    .. code:: fortran

        double precision, allocatable	:: three_e_5_idx_direct_bi_ort	(mo_num,mo_num,mo_num,mo_num,mo_num)
        double precision, allocatable	:: three_e_5_idx_exch23_bi_ort	(mo_num,mo_num,mo_num,mo_num,mo_num)
        double precision, allocatable	:: three_e_5_idx_exch13_bi_ort	(mo_num,mo_num,mo_num,mo_num,mo_num)
        double precision, allocatable	:: three_e_5_idx_cycle_1_bi_ort	(mo_num,mo_num,mo_num,mo_num,mo_num)
        double precision, allocatable	:: three_e_5_idx_cycle_2_bi_ort	(mo_num,mo_num,mo_num,mo_num,mo_num)



    matrix element of the -L  three-body operator FOR THE DIRECT TERMS OF DOUBLE EXCITATIONS AND BI ORTHO MOs

    three_e_5_idx_direct_bi_ort(m,l,j,k,i) = <mlk|-L|mji> :: : notice that i is the RIGHT MO and k is the LEFT MO

    notice the -1 sign: in this way three_e_3_idx_direct_bi_ort can be directly used to compute Slater rules with a + sign


    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`final_grid_points`
       * :c:data:`int2_grad1_u12_bimo_t`
       * :c:data:`mo_l_coef`
       * :c:data:`mo_num`
       * :c:data:`mo_r_coef`
       * :c:data:`mos_l_in_r_array_transp`
       * :c:data:`mos_l_in_r_array_transp`
       * :c:data:`n_points_final_grid`

    Needed by:

    .. hlist::
       :columns: 3

       * :c:data:`eff_2_e_from_3_e_aa`
       * :c:data:`eff_2_e_from_3_e_ab`
       * :c:data:`eff_2_e_from_3_e_bb`
       * :c:data:`htilde_matrix_elmt_bi_ortho`
       * :c:data:`three_e_double_parrallel_spin_prov`


.. c:var:: double three_e_5_idx_cycle_1_bi_ort_old


    File : :file:`three_body_ijmkl_old.irp.f`

    .. code:: fortran

        double precision, allocatable	:: three_e_5_idx_cycle_1_bi_ort_old	(mo_num,mo_num,mo_num,mo_num,mo_num)



    matrix element of the -L  three-body operator FOR THE FIRST CYCLIC PERMUTATION TERMS OF DOUBLE EXCITATIONS AND BI ORTHO MOs

    three_e_5_idx_cycle_1_bi_ort_old(m,l,j,k,i) = <mlk|-L|jim> ::: notice that i is the RIGHT MO and k is the LEFT MO

    notice the -1 sign: in this way three_e_3_idx_direct_bi_ort can be directly used to compute Slater rules with a + sign


    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`final_grid_points`
       * :c:data:`int2_grad1_u12_bimo_t`
       * :c:data:`mo_l_coef`
       * :c:data:`mo_num`
       * :c:data:`mo_r_coef`
       * :c:data:`mos_l_in_r_array_transp`
       * :c:data:`mos_l_in_r_array_transp`
       * :c:data:`n_points_final_grid`



.. c:var:: double three_e_5_idx_cycle_2_bi_ort


    File : :file:`three_body_ijmkl.irp.f`

    .. code:: fortran

        double precision, allocatable	:: three_e_5_idx_direct_bi_ort	(mo_num,mo_num,mo_num,mo_num,mo_num)
        double precision, allocatable	:: three_e_5_idx_exch23_bi_ort	(mo_num,mo_num,mo_num,mo_num,mo_num)
        double precision, allocatable	:: three_e_5_idx_exch13_bi_ort	(mo_num,mo_num,mo_num,mo_num,mo_num)
        double precision, allocatable	:: three_e_5_idx_cycle_1_bi_ort	(mo_num,mo_num,mo_num,mo_num,mo_num)
        double precision, allocatable	:: three_e_5_idx_cycle_2_bi_ort	(mo_num,mo_num,mo_num,mo_num,mo_num)



    matrix element of the -L  three-body operator FOR THE DIRECT TERMS OF DOUBLE EXCITATIONS AND BI ORTHO MOs

    three_e_5_idx_direct_bi_ort(m,l,j,k,i) = <mlk|-L|mji> :: : notice that i is the RIGHT MO and k is the LEFT MO

    notice the -1 sign: in this way three_e_3_idx_direct_bi_ort can be directly used to compute Slater rules with a + sign


    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`final_grid_points`
       * :c:data:`int2_grad1_u12_bimo_t`
       * :c:data:`mo_l_coef`
       * :c:data:`mo_num`
       * :c:data:`mo_r_coef`
       * :c:data:`mos_l_in_r_array_transp`
       * :c:data:`mos_l_in_r_array_transp`
       * :c:data:`n_points_final_grid`

    Needed by:

    .. hlist::
       :columns: 3

       * :c:data:`eff_2_e_from_3_e_aa`
       * :c:data:`eff_2_e_from_3_e_ab`
       * :c:data:`eff_2_e_from_3_e_bb`
       * :c:data:`htilde_matrix_elmt_bi_ortho`
       * :c:data:`three_e_double_parrallel_spin_prov`


.. c:var:: double three_e_5_idx_cycle_2_bi_ort_old


    File : :file:`three_body_ijmkl_old.irp.f`

    .. code:: fortran

        double precision, allocatable	:: three_e_5_idx_cycle_2_bi_ort_old	(mo_num,mo_num,mo_num,mo_num,mo_num)



    matrix element of the -L  three-body operator FOR THE FIRST CYCLIC PERMUTATION TERMS OF DOUBLE EXCITATIONS AND BI ORTHO MOs

    three_e_5_idx_cycle_2_bi_ort_old(m,l,j,k,i) = <mlk|-L|imj> ::: notice that i is the RIGHT MO and k is the LEFT MO

    notice the -1 sign: in this way three_e_3_idx_direct_bi_ort can be directly used to compute Slater rules with a + sign


    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`final_grid_points`
       * :c:data:`int2_grad1_u12_bimo_t`
       * :c:data:`mo_l_coef`
       * :c:data:`mo_num`
       * :c:data:`mo_r_coef`
       * :c:data:`mos_l_in_r_array_transp`
       * :c:data:`mos_l_in_r_array_transp`
       * :c:data:`n_points_final_grid`



.. c:var:: double three_e_5_idx_direct_bi_ort


    File : :file:`three_body_ijmkl.irp.f`

    .. code:: fortran

        double precision, allocatable	:: three_e_5_idx_direct_bi_ort	(mo_num,mo_num,mo_num,mo_num,mo_num)
        double precision, allocatable	:: three_e_5_idx_exch23_bi_ort	(mo_num,mo_num,mo_num,mo_num,mo_num)
        double precision, allocatable	:: three_e_5_idx_exch13_bi_ort	(mo_num,mo_num,mo_num,mo_num,mo_num)
        double precision, allocatable	:: three_e_5_idx_cycle_1_bi_ort	(mo_num,mo_num,mo_num,mo_num,mo_num)
        double precision, allocatable	:: three_e_5_idx_cycle_2_bi_ort	(mo_num,mo_num,mo_num,mo_num,mo_num)



    matrix element of the -L  three-body operator FOR THE DIRECT TERMS OF DOUBLE EXCITATIONS AND BI ORTHO MOs

    three_e_5_idx_direct_bi_ort(m,l,j,k,i) = <mlk|-L|mji> :: : notice that i is the RIGHT MO and k is the LEFT MO

    notice the -1 sign: in this way three_e_3_idx_direct_bi_ort can be directly used to compute Slater rules with a + sign


    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`final_grid_points`
       * :c:data:`int2_grad1_u12_bimo_t`
       * :c:data:`mo_l_coef`
       * :c:data:`mo_num`
       * :c:data:`mo_r_coef`
       * :c:data:`mos_l_in_r_array_transp`
       * :c:data:`mos_l_in_r_array_transp`
       * :c:data:`n_points_final_grid`

    Needed by:

    .. hlist::
       :columns: 3

       * :c:data:`eff_2_e_from_3_e_aa`
       * :c:data:`eff_2_e_from_3_e_ab`
       * :c:data:`eff_2_e_from_3_e_bb`
       * :c:data:`htilde_matrix_elmt_bi_ortho`
       * :c:data:`three_e_double_parrallel_spin_prov`


.. c:var:: double three_e_5_idx_direct_bi_ort_old


    File : :file:`three_body_ijmkl_old.irp.f`

    .. code:: fortran

        double precision, allocatable	:: three_e_5_idx_direct_bi_ort_old	(mo_num,mo_num,mo_num,mo_num,mo_num)



    matrix element of the -L  three-body operator FOR THE DIRECT TERMS OF DOUBLE EXCITATIONS AND BI ORTHO MOs

    three_e_5_idx_direct_bi_ort_old(m,l,j,k,i) = <mlk|-L|mji> ::: notice that i is the RIGHT MO and k is the LEFT MO

    notice the -1 sign: in this way three_e_3_idx_direct_bi_ort can be directly used to compute Slater rules with a + sign

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`final_grid_points`
       * :c:data:`int2_grad1_u12_bimo_t`
       * :c:data:`mo_l_coef`
       * :c:data:`mo_num`
       * :c:data:`mo_r_coef`
       * :c:data:`mos_l_in_r_array_transp`
       * :c:data:`mos_l_in_r_array_transp`
       * :c:data:`n_points_final_grid`



.. c:var:: double three_e_5_idx_exch12_bi_ort_old


    File : :file:`three_body_ijmkl_old.irp.f`

    .. code:: fortran

        double precision, allocatable	:: three_e_5_idx_exch12_bi_ort_old	(mo_num,mo_num,mo_num,mo_num,mo_num)



    matrix element of the -L  three-body operator FOR THE DIRECT TERMS OF DOUBLE EXCITATIONS AND BI ORTHO MOs

    three_e_5_idx_exch12_bi_ort_old(m,l,j,k,i) = <mlk|-L|mij> ::: notice that i is the RIGHT MO and k is the LEFT MO

    notice the -1 sign: in this way three_e_3_idx_direct_bi_ort can be directly used to compute Slater rules with a + sign


    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`final_grid_points`
       * :c:data:`int2_grad1_u12_bimo_t`
       * :c:data:`mo_l_coef`
       * :c:data:`mo_num`
       * :c:data:`mo_r_coef`
       * :c:data:`mos_l_in_r_array_transp`
       * :c:data:`mos_l_in_r_array_transp`
       * :c:data:`n_points_final_grid`



.. c:var:: double three_e_5_idx_exch13_bi_ort


    File : :file:`three_body_ijmkl.irp.f`

    .. code:: fortran

        double precision, allocatable	:: three_e_5_idx_direct_bi_ort	(mo_num,mo_num,mo_num,mo_num,mo_num)
        double precision, allocatable	:: three_e_5_idx_exch23_bi_ort	(mo_num,mo_num,mo_num,mo_num,mo_num)
        double precision, allocatable	:: three_e_5_idx_exch13_bi_ort	(mo_num,mo_num,mo_num,mo_num,mo_num)
        double precision, allocatable	:: three_e_5_idx_cycle_1_bi_ort	(mo_num,mo_num,mo_num,mo_num,mo_num)
        double precision, allocatable	:: three_e_5_idx_cycle_2_bi_ort	(mo_num,mo_num,mo_num,mo_num,mo_num)



    matrix element of the -L  three-body operator FOR THE DIRECT TERMS OF DOUBLE EXCITATIONS AND BI ORTHO MOs

    three_e_5_idx_direct_bi_ort(m,l,j,k,i) = <mlk|-L|mji> :: : notice that i is the RIGHT MO and k is the LEFT MO

    notice the -1 sign: in this way three_e_3_idx_direct_bi_ort can be directly used to compute Slater rules with a + sign


    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`final_grid_points`
       * :c:data:`int2_grad1_u12_bimo_t`
       * :c:data:`mo_l_coef`
       * :c:data:`mo_num`
       * :c:data:`mo_r_coef`
       * :c:data:`mos_l_in_r_array_transp`
       * :c:data:`mos_l_in_r_array_transp`
       * :c:data:`n_points_final_grid`

    Needed by:

    .. hlist::
       :columns: 3

       * :c:data:`eff_2_e_from_3_e_aa`
       * :c:data:`eff_2_e_from_3_e_ab`
       * :c:data:`eff_2_e_from_3_e_bb`
       * :c:data:`htilde_matrix_elmt_bi_ortho`
       * :c:data:`three_e_double_parrallel_spin_prov`


.. c:var:: double three_e_5_idx_exch13_bi_ort_old


    File : :file:`three_body_ijmkl_old.irp.f`

    .. code:: fortran

        double precision, allocatable	:: three_e_5_idx_exch13_bi_ort_old	(mo_num,mo_num,mo_num,mo_num,mo_num)



    matrix element of the -L  three-body operator FOR THE DIRECT TERMS OF DOUBLE EXCITATIONS AND BI ORTHO MOs

    three_e_5_idx_exch13_bi_ort_old(m,l,j,k,i) = <mlk|-L|ijm> ::: notice that i is the RIGHT MO and k is the LEFT MO

    notice the -1 sign: in this way three_e_3_idx_direct_bi_ort can be directly used to compute Slater rules with a + sign


    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`final_grid_points`
       * :c:data:`int2_grad1_u12_bimo_t`
       * :c:data:`mo_l_coef`
       * :c:data:`mo_num`
       * :c:data:`mo_r_coef`
       * :c:data:`mos_l_in_r_array_transp`
       * :c:data:`mos_l_in_r_array_transp`
       * :c:data:`n_points_final_grid`



.. c:var:: double three_e_5_idx_exch23_bi_ort


    File : :file:`three_body_ijmkl.irp.f`

    .. code:: fortran

        double precision, allocatable	:: three_e_5_idx_direct_bi_ort	(mo_num,mo_num,mo_num,mo_num,mo_num)
        double precision, allocatable	:: three_e_5_idx_exch23_bi_ort	(mo_num,mo_num,mo_num,mo_num,mo_num)
        double precision, allocatable	:: three_e_5_idx_exch13_bi_ort	(mo_num,mo_num,mo_num,mo_num,mo_num)
        double precision, allocatable	:: three_e_5_idx_cycle_1_bi_ort	(mo_num,mo_num,mo_num,mo_num,mo_num)
        double precision, allocatable	:: three_e_5_idx_cycle_2_bi_ort	(mo_num,mo_num,mo_num,mo_num,mo_num)



    matrix element of the -L  three-body operator FOR THE DIRECT TERMS OF DOUBLE EXCITATIONS AND BI ORTHO MOs

    three_e_5_idx_direct_bi_ort(m,l,j,k,i) = <mlk|-L|mji> :: : notice that i is the RIGHT MO and k is the LEFT MO

    notice the -1 sign: in this way three_e_3_idx_direct_bi_ort can be directly used to compute Slater rules with a + sign


    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`final_grid_points`
       * :c:data:`int2_grad1_u12_bimo_t`
       * :c:data:`mo_l_coef`
       * :c:data:`mo_num`
       * :c:data:`mo_r_coef`
       * :c:data:`mos_l_in_r_array_transp`
       * :c:data:`mos_l_in_r_array_transp`
       * :c:data:`n_points_final_grid`

    Needed by:

    .. hlist::
       :columns: 3

       * :c:data:`eff_2_e_from_3_e_aa`
       * :c:data:`eff_2_e_from_3_e_ab`
       * :c:data:`eff_2_e_from_3_e_bb`
       * :c:data:`htilde_matrix_elmt_bi_ortho`
       * :c:data:`three_e_double_parrallel_spin_prov`


.. c:var:: double three_e_5_idx_exch23_bi_ort_old


    File : :file:`three_body_ijmkl_old.irp.f`

    .. code:: fortran

        double precision, allocatable	:: three_e_5_idx_exch23_bi_ort_old	(mo_num,mo_num,mo_num,mo_num,mo_num)



    matrix element of the -L  three-body operator FOR THE DIRECT TERMS OF DOUBLE EXCITATIONS AND BI ORTHO MOs

    three_e_5_idx_exch23_bi_ort_old(m,l,j,k,i) = <mlk|-L|jmi> ::: notice that i is the RIGHT MO and k is the LEFT MO

    notice the -1 sign: in this way three_e_3_idx_direct_bi_ort can be directly used to compute Slater rules with a + sign


    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`final_grid_points`
       * :c:data:`int2_grad1_u12_bimo_t`
       * :c:data:`mo_l_coef`
       * :c:data:`mo_num`
       * :c:data:`mo_r_coef`
       * :c:data:`mos_l_in_r_array_transp`
       * :c:data:`mos_l_in_r_array_transp`
       * :c:data:`n_points_final_grid`



.. c:var:: double three_e_diag_parrallel_spin_prov


    File : :file:`slater_tc_opt_diag.irp.f`

    .. code:: fortran

        double precision, allocatable	:: three_e_diag_parrallel_spin_prov	(mo_num,mo_num,mo_num)



    matrix element of the -L  three-body operator ON A BI ORTHONORMAL BASIS

    three_e_diag_parrallel_spin_prov(m,j,i) = All combinations of the form <mji|-L|mji> for same spin matrix elements

    notice the -1 sign: in this way three_e_diag_parrallel_spin_prov can be directly used to compute Slater rules with a + sign


    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`mo_l_coef`
       * :c:data:`mo_num`
       * :c:data:`mo_r_coef`
       * :c:data:`three_e_3_idx_cycle_1_bi_ort`
       * :c:data:`three_e_3_idx_cycle_2_bi_ort`
       * :c:data:`three_e_3_idx_direct_bi_ort`
       * :c:data:`three_e_3_idx_exch12_bi_ort`
       * :c:data:`three_e_3_idx_exch13_bi_ort`
       * :c:data:`three_e_3_idx_exch23_bi_ort`



.. c:var:: double three_e_double_parrallel_spin_prov


    File : :file:`slater_tc_opt_diag.irp.f`

    .. code:: fortran

        double precision, allocatable	:: three_e_double_parrallel_spin_prov	(mo_num,mo_num,mo_num,mo_num,mo_num)



    matrix element of the -L  three-body operator FOR THE DIRECT TERMS OF DOUBLE EXCITATIONS AND BI ORTHO MOs

    three_e_double_parrallel_spin_prov(m,l,j,k,i) = <mlk|-L|mji> ::: notice that i is the RIGHT MO and k is the LEFT MO

    notice the -1 sign: in this way three_e_3_idx_direct_bi_ort can be directly used to compute Slater rules with a + sign

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`mo_num`
       * :c:data:`three_e_5_idx_direct_bi_ort`

    Needed by:

    .. hlist::
       :columns: 3

       * :c:data:`eff_2_e_from_3_e_aa`
       * :c:data:`eff_2_e_from_3_e_bb`


.. c:var:: double three_e_single_parrallel_spin_prov


    File : :file:`slater_tc_opt_diag.irp.f`

    .. code:: fortran

        double precision, allocatable	:: three_e_single_parrallel_spin_prov	(mo_num,mo_num,mo_num,mo_num)



    matrix element of the -L  three-body operator FOR THE DIRECT TERMS OF SINGLE EXCITATIONS AND BI ORTHO MOs

    three_e_single_parrallel_spin_prov(m,j,k,i) = All combination of <mjk|-L|mji> for same spin matrix elements

    notice the -1 sign: in this way three_e_3_idx_direct_bi_ort can be directly used to compute Slater rules with a + sign


    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`mo_num`
       * :c:data:`three_e_4_idx_direct_bi_ort`



.. c:var:: double two_e_int_mf


    File : :file:`mu_of_r_mean_field.irp.f`

    .. code:: fortran

        double precision, allocatable	:: two_e_int_mf	(elec_beta_num,elec_alpha_num,elec_beta_num,elec_alpha_num)



    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`banned_excitation`
       * :c:data:`big_array_coulomb_integrals`
       * :c:data:`cholesky_mo_num`
       * :c:data:`cholesky_mo_transp`
       * :c:data:`cholesky_mo_transp_sp`
       * :c:data:`do_mo_cholesky`
       * :c:data:`elec_alpha_num`
       * :c:data:`elec_beta_num`
       * :c:data:`mo_cholesky_double`
       * :c:data:`mo_integrals_cache`
       * :c:data:`mo_integrals_cache_min`
       * :c:data:`mo_integrals_cache_shift`
       * :c:data:`mo_integrals_map`
       * :c:data:`mo_two_e_integrals_in_map`



.. c:var:: double u12_grad1_u12_env_grad1_env


    File : :file:`grad_squared.irp.f`

    .. code:: fortran

        double precision, allocatable	:: u12_grad1_u12_env_grad1_env	(ao_num,ao_num,n_points_final_grid)



    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`ao_num`
       * :c:data:`env_grad`
       * :c:data:`env_val`
       * :c:data:`final_grid_points`
       * :c:data:`int2_u_grad1u_env2`
       * :c:data:`int2_u_grad1u_x_env2`
       * :c:data:`n_points_final_grid`

    Needed by:

    .. hlist::
       :columns: 3

       * :c:data:`int2_grad1_u12_square_ao`


.. c:var:: double u12_grad1_u12_env_grad1_env_test


    File : :file:`grad_squared_manu.irp.f`

    .. code:: fortran

        double precision, allocatable	:: u12_grad1_u12_env_grad1_env_test	(ao_num,ao_num,n_points_final_grid)



    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`ao_num`
       * :c:data:`env_grad`
       * :c:data:`env_val`
       * :c:data:`final_grid_points`
       * :c:data:`int2_u_grad1u_env2_test`
       * :c:data:`int2_u_grad1u_x_env2_test`
       * :c:data:`n_points_final_grid`

    Needed by:

    .. hlist::
       :columns: 3

       * :c:data:`tc_grad_square_ao_test`
       * :c:data:`tc_grad_square_ao_test_ref`


.. c:var:: double u12sq_envsq


    File : :file:`grad_squared.irp.f`

    .. code:: fortran

        double precision, allocatable	:: u12sq_envsq	(ao_num,ao_num,n_points_final_grid)



    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`ao_num`
       * :c:data:`env_grad`
       * :c:data:`int2_u2_env2`
       * :c:data:`n_points_final_grid`

    Needed by:

    .. hlist::
       :columns: 3

       * :c:data:`int2_grad1_u12_square_ao`


.. c:var:: double u12sq_envsq_test


    File : :file:`grad_squared_manu.irp.f`

    .. code:: fortran

        double precision, allocatable	:: u12sq_envsq_test	(ao_num,ao_num,n_points_final_grid)



    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`ao_num`
       * :c:data:`env_grad`
       * :c:data:`int2_u2_env2_test`
       * :c:data:`n_points_final_grid`

    Needed by:

    .. hlist::
       :columns: 3

       * :c:data:`tc_grad_square_ao_test`
       * :c:data:`tc_grad_square_ao_test_ref`


.. c:var:: double v_ij_erf_rk_cst_mu


    File : :file:`grad_related_ints.irp.f`

    .. code:: fortran

        double precision, allocatable	:: v_ij_erf_rk_cst_mu	(ao_num,ao_num,n_points_final_grid)



    int dr phi_i(r) phi_j(r) (erf(mu(R) |r - R| - 1) / |r - R|


    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`ao_coef_normalized_ordered_transp`
       * :c:data:`ao_expo_ordered_transp`
       * :c:data:`ao_nucl`
       * :c:data:`ao_num`
       * :c:data:`ao_power`
       * :c:data:`ao_prim_num`
       * :c:data:`final_grid_points`
       * :c:data:`mu_erf`
       * :c:data:`n_points_final_grid`
       * :c:data:`n_pt_max_integrals`
       * :c:data:`nucl_coord`

    Needed by:

    .. hlist::
       :columns: 3

       * :c:data:`ao_non_hermit_term_chemist`
       * :c:data:`mo_v_ij_erf_rk_cst_mu`
       * :c:data:`mo_v_ij_erf_rk_cst_mu_naive`
       * :c:data:`mo_v_ki_bi_ortho_erf_rk_cst_mu`


.. c:var:: double v_ij_erf_rk_cst_mu_env


    File : :file:`grad_lapl_jmu_modif.irp.f`

    .. code:: fortran

        double precision, allocatable	:: v_ij_erf_rk_cst_mu_env	(ao_num,ao_num,n_points_final_grid)



    int dr phi_i(r) phi_j(r) 1s_env(r) (erf(mu(R) |r - R| - 1) / |r - R|


    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`ao_coef_normalized_ordered_transp`
       * :c:data:`ao_expo_ordered_transp`
       * :c:data:`ao_nucl`
       * :c:data:`ao_num`
       * :c:data:`ao_power`
       * :c:data:`ao_prim_num`
       * :c:data:`env_expo`
       * :c:data:`final_grid_points`
       * :c:data:`list_env1s_coef`
       * :c:data:`list_env1s_size`
       * :c:data:`mu_erf`
       * :c:data:`n_points_final_grid`
       * :c:data:`n_pt_max_integrals`
       * :c:data:`nucl_coord`



.. c:var:: double v_ij_erf_rk_cst_mu_env_test


    File : :file:`grad_lapl_jmu_manu.irp.f`

    .. code:: fortran

        double precision, allocatable	:: v_ij_erf_rk_cst_mu_env_test	(ao_num,ao_num,n_points_final_grid)



    int dr phi_i(r) phi_j(r) 1s_env(r) (erf(mu(R) |r - R| - 1) / |r - R|


    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`ao_coef_normalized_ordered_transp`
       * :c:data:`ao_expo_ordered_transp`
       * :c:data:`ao_nucl`
       * :c:data:`ao_num`
       * :c:data:`ao_overlap_abs_grid`
       * :c:data:`ao_power`
       * :c:data:`ao_prim_num`
       * :c:data:`final_grid_points`
       * :c:data:`list_comb_thr_b2_coef`
       * :c:data:`list_comb_thr_b2_size`
       * :c:data:`mu_erf`
       * :c:data:`n_points_final_grid`
       * :c:data:`n_pt_max_integrals`
       * :c:data:`nucl_coord`
       * :c:data:`thrsh_cycle_tc`

    Needed by:

    .. hlist::
       :columns: 3

       * :c:data:`int2_grad1_u12_ao_test`


.. c:var:: double v_ij_erf_rk_cst_mu_transp


    File : :file:`grad_related_ints.irp.f`

    .. code:: fortran

        double precision, allocatable	:: v_ij_erf_rk_cst_mu_transp	(n_points_final_grid,ao_num,ao_num)


    int dr phi_i(r) phi_j(r) (erf(mu(R) |r - R| - 1)/|r - R|

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`ao_coef_normalized_ordered_transp`
       * :c:data:`ao_expo_ordered_transp`
       * :c:data:`ao_nucl`
       * :c:data:`ao_num`
       * :c:data:`ao_power`
       * :c:data:`ao_prim_num`
       * :c:data:`final_grid_points`
       * :c:data:`mu_erf`
       * :c:data:`n_points_final_grid`
       * :c:data:`n_pt_max_integrals`
       * :c:data:`nucl_coord`



.. c:var:: double v_ij_u_cst_mu_env_an


    File : :file:`grad_lapl_jmu_modif.irp.f`

    .. code:: fortran

        double precision, allocatable	:: v_ij_u_cst_mu_env_an	(ao_num,ao_num,n_points_final_grid)



    int dr2 phi_i(r2) phi_j(r2) 1s_env(r2) u(mu, r12)


    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`ao_coef_normalized_ordered_transp`
       * :c:data:`ao_expo_ordered_transp`
       * :c:data:`ao_nucl`
       * :c:data:`ao_num`
       * :c:data:`ao_overlap_abs`
       * :c:data:`ao_power`
       * :c:data:`ao_prim_num`
       * :c:data:`env_expo`
       * :c:data:`final_grid_points`
       * :c:data:`list_env1s_coef`
       * :c:data:`list_env1s_coef`
       * :c:data:`list_env1s_coef`
       * :c:data:`list_env1s_size`
       * :c:data:`mu_erf`
       * :c:data:`n_points_final_grid`
       * :c:data:`n_pt_max_integrals`
       * :c:data:`nucl_coord`



.. c:var:: double v_ij_u_cst_mu_env_an_old


    File : :file:`grad_lapl_jmu_modif.irp.f`

    .. code:: fortran

        double precision, allocatable	:: v_ij_u_cst_mu_env_an_old	(ao_num,ao_num,n_points_final_grid)



    int dr2 phi_i(r2) phi_j(r2) 1s_env(r2) u(mu, r12)


    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`ao_coef_normalized_ordered_transp`
       * :c:data:`ao_expo_ordered_transp`
       * :c:data:`ao_nucl`
       * :c:data:`ao_num`
       * :c:data:`ao_overlap_abs`
       * :c:data:`ao_power`
       * :c:data:`ao_prim_num`
       * :c:data:`env_expo`
       * :c:data:`final_grid_points`
       * :c:data:`list_env1s_coef`
       * :c:data:`list_env1s_coef`
       * :c:data:`list_env1s_coef`
       * :c:data:`list_env1s_size`
       * :c:data:`mu_erf`
       * :c:data:`n_points_final_grid`
       * :c:data:`n_pt_max_integrals`
       * :c:data:`nucl_coord`



.. c:var:: double v_ij_u_cst_mu_env_fit


    File : :file:`grad_lapl_jmu_modif.irp.f`

    .. code:: fortran

        double precision, allocatable	:: v_ij_u_cst_mu_env_fit	(ao_num,ao_num,n_points_final_grid)



    int dr2 phi_i(r2) phi_j(r2) 1s_env(r2) u(mu, r12)


    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`ao_coef_normalized_ordered_transp`
       * :c:data:`ao_expo_ordered_transp`
       * :c:data:`ao_nucl`
       * :c:data:`ao_num`
       * :c:data:`ao_overlap_abs`
       * :c:data:`ao_power`
       * :c:data:`ao_prim_num`
       * :c:data:`expo_gauss_j_mu_x`
       * :c:data:`env_expo`
       * :c:data:`expo_gauss_j_mu_x`
       * :c:data:`final_grid_points`
       * :c:data:`list_env1s_coef`
       * :c:data:`list_env1s_coef`
       * :c:data:`list_env1s_coef`
       * :c:data:`list_env1s_size`
       * :c:data:`mu_erf`
       * :c:data:`n_points_final_grid`
       * :c:data:`ng_fit_jast`
       * :c:data:`nucl_coord`



.. c:var:: double v_ij_u_cst_mu_env_ng_1_test


    File : :file:`grad_lapl_jmu_manu.irp.f`

    .. code:: fortran

        double precision, allocatable	:: v_ij_u_cst_mu_env_ng_1_test	(ao_num,ao_num,n_points_final_grid)



    int dr2 phi_i(r2) phi_j(r2) 1s_env(r2) u(mu, r12) with u(mu,r12) \approx 1/2 mu e^{-2.5 * mu (r12)^2}


    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`ao_coef_normalized_ordered_transp`
       * :c:data:`ao_expo_ordered_transp`
       * :c:data:`ao_nucl`
       * :c:data:`ao_num`
       * :c:data:`ao_overlap_abs`
       * :c:data:`ao_overlap_abs_grid`
       * :c:data:`ao_power`
       * :c:data:`ao_prim_num`
       * :c:data:`expo_good_j_mu_1gauss`
       * :c:data:`final_grid_points`
       * :c:data:`list_comb_thr_b2_coef`
       * :c:data:`list_comb_thr_b2_size`
       * :c:data:`n_points_final_grid`
       * :c:data:`nucl_coord`
       * :c:data:`thrsh_cycle_tc`



.. c:var:: double v_ij_u_cst_mu_env_test


    File : :file:`grad_lapl_jmu_manu.irp.f`

    .. code:: fortran

        double precision, allocatable	:: v_ij_u_cst_mu_env_test	(ao_num,ao_num,n_points_final_grid)



    int dr2 phi_i(r2) phi_j(r2) 1s_env(r2) u(mu, r12)


    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`ao_coef_normalized_ordered_transp`
       * :c:data:`ao_expo_ordered_transp`
       * :c:data:`ao_nucl`
       * :c:data:`ao_num`
       * :c:data:`ao_overlap_abs`
       * :c:data:`ao_overlap_abs_grid`
       * :c:data:`ao_power`
       * :c:data:`ao_prim_num`
       * :c:data:`expo_gauss_j_mu_x`
       * :c:data:`final_grid_points`
       * :c:data:`list_comb_thr_b2_coef`
       * :c:data:`list_comb_thr_b2_size`
       * :c:data:`n_points_final_grid`
       * :c:data:`ng_fit_jast`
       * :c:data:`nucl_coord`
       * :c:data:`thrsh_cycle_tc`

    Needed by:

    .. hlist::
       :columns: 3

       * :c:data:`int2_grad1_u12_ao_test`


.. c:var:: double x_d_dx_v_ij_erf_rk_cst_mu


    File : :file:`grad_related_ints.irp.f`

    .. code:: fortran

        double precision, allocatable	:: x_d_dx_v_ij_erf_rk_cst_mu	(n_points_final_grid,ao_num,ao_num,3)



    x_d_dx_v_ij_erf_rk_cst_mu_tmp(j,i,R,m) = int dr x phi_j(r)) (erf(mu(R) |r - R|) - 1)/|r - R| d/dx (phi_i(r)

    with m == 1 -> d/dx , m == 2 -> d/dy , m == 3 -> d/dz


    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`ao_num`
       * :c:data:`n_points_final_grid`
       * :c:data:`x_d_dx_v_ij_erf_rk_cst_mu_tmp`



.. c:var:: double x_d_dx_v_ij_erf_rk_cst_mu_tmp


    File : :file:`grad_related_ints.irp.f`

    .. code:: fortran

        double precision, allocatable	:: x_d_dx_v_ij_erf_rk_cst_mu_tmp	(3,n_points_final_grid,ao_num,ao_num)



    x_d_dx_v_ij_erf_rk_cst_mu_tmp(m,j,i,R) = int dr x phi_j(r)) (erf(mu(R) |r - R|) - 1)/|r - R| d/dx (phi_i(r)

    with m == 1 -> d/dx , m == 2 -> d/dy , m == 3 -> d/dz


    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`ao_coef_normalized_ordered_transp`
       * :c:data:`ao_coef_ord_xyz_grad_transp`
       * :c:data:`ao_expo_ordered_transp`
       * :c:data:`ao_nucl`
       * :c:data:`ao_num`
       * :c:data:`ao_overlap_abs`
       * :c:data:`ao_power`
       * :c:data:`ao_prim_num`
       * :c:data:`final_grid_points`
       * :c:data:`mu_erf`
       * :c:data:`n_points_final_grid`
       * :c:data:`n_pt_max_integrals`
       * :c:data:`nucl_coord`

    Needed by:

    .. hlist::
       :columns: 3

       * :c:data:`x_d_dx_v_ij_erf_rk_cst_mu`


.. c:var:: double x_v_ij_erf_rk_cst_mu


    File : :file:`grad_related_ints.irp.f`

    .. code:: fortran

        double precision, allocatable	:: x_v_ij_erf_rk_cst_mu	(ao_num,ao_num,n_points_final_grid,3)


    int dr x * phi_i(r) phi_j(r) (erf(mu(R) |r - R|) - 1)/|r - R|

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`ao_num`
       * :c:data:`n_points_final_grid`
       * :c:data:`x_v_ij_erf_rk_cst_mu_tmp`

    Needed by:

    .. hlist::
       :columns: 3

       * :c:data:`ao_non_hermit_term_chemist`


.. c:var:: double x_v_ij_erf_rk_cst_mu_env


    File : :file:`grad_lapl_jmu_modif.irp.f`

    .. code:: fortran

        double precision, allocatable	:: x_v_ij_erf_rk_cst_mu_env	(ao_num,ao_num,n_points_final_grid,3)


    int dr x phi_i(r) phi_j(r) 1s_env(r) (erf(mu(R) |r - R|) - 1)/|r - R|

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`ao_coef_normalized_ordered_transp`
       * :c:data:`ao_expo_ordered_transp`
       * :c:data:`ao_nucl`
       * :c:data:`ao_num`
       * :c:data:`ao_power`
       * :c:data:`ao_prim_num`
       * :c:data:`final_grid_points`
       * :c:data:`list_env1s_coef`
       * :c:data:`list_env1s_size`
       * :c:data:`mu_erf`
       * :c:data:`n_points_final_grid`
       * :c:data:`n_pt_max_integrals`
       * :c:data:`nucl_coord`



.. c:var:: double x_v_ij_erf_rk_cst_mu_env_test


    File : :file:`grad_lapl_jmu_manu.irp.f`

    .. code:: fortran

        double precision, allocatable	:: x_v_ij_erf_rk_cst_mu_env_test	(ao_num,ao_num,n_points_final_grid,3)


    int dr x phi_i(r) phi_j(r) 1s_env(r) (erf(mu(R) |r - R|) - 1)/|r - R|

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`ao_coef_normalized_ordered_transp`
       * :c:data:`ao_expo_ordered_transp`
       * :c:data:`ao_nucl`
       * :c:data:`ao_num`
       * :c:data:`ao_overlap_abs_grid`
       * :c:data:`ao_power`
       * :c:data:`ao_prim_num`
       * :c:data:`ao_prod_center`
       * :c:data:`ao_prod_sigma`
       * :c:data:`expo_erfc_mu_gauss`
       * :c:data:`final_grid_points`
       * :c:data:`list_comb_thr_b2_coef`
       * :c:data:`list_comb_thr_b2_size`
       * :c:data:`mu_erf`
       * :c:data:`n_points_final_grid`
       * :c:data:`n_pt_max_integrals`
       * :c:data:`nucl_coord`
       * :c:data:`thrsh_cycle_tc`

    Needed by:

    .. hlist::
       :columns: 3

       * :c:data:`int2_grad1_u12_ao_test`


.. c:var:: double x_v_ij_erf_rk_cst_mu_tmp


    File : :file:`grad_related_ints.irp.f`

    .. code:: fortran

        double precision, allocatable	:: x_v_ij_erf_rk_cst_mu_tmp	(3,ao_num,ao_num,n_points_final_grid)


    int dr x * phi_i(r) phi_j(r) (erf(mu(R) |r - R|) - 1)/|r - R|

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`ao_coef_normalized_ordered_transp`
       * :c:data:`ao_expo_ordered_transp`
       * :c:data:`ao_nucl`
       * :c:data:`ao_num`
       * :c:data:`ao_power`
       * :c:data:`ao_prim_num`
       * :c:data:`final_grid_points`
       * :c:data:`mu_erf`
       * :c:data:`n_points_final_grid`
       * :c:data:`n_pt_max_integrals`
       * :c:data:`nucl_coord`

    Needed by:

    .. hlist::
       :columns: 3

       * :c:data:`x_v_ij_erf_rk_cst_mu`
       * :c:data:`x_v_ij_erf_rk_cst_mu_transp`
       * :c:data:`x_v_ij_erf_rk_cst_mu_transp_bis`


.. c:var:: double x_v_ij_erf_rk_cst_mu_transp


    File : :file:`grad_related_ints.irp.f`

    .. code:: fortran

        double precision, allocatable	:: x_v_ij_erf_rk_cst_mu_transp	(ao_num,ao_num,3,n_points_final_grid)


    int dr x * phi_i(r) phi_j(r) (erf(mu(R) |r - R|) - 1)/|r - R|

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`ao_num`
       * :c:data:`n_points_final_grid`
       * :c:data:`x_v_ij_erf_rk_cst_mu_tmp`

    Needed by:

    .. hlist::
       :columns: 3

       * :c:data:`mo_x_v_ij_erf_rk_cst_mu`
       * :c:data:`mo_x_v_ij_erf_rk_cst_mu_naive`
       * :c:data:`mo_x_v_ki_bi_ortho_erf_rk_cst_mu`


.. c:var:: double x_v_ij_erf_rk_cst_mu_transp_bis


    File : :file:`grad_related_ints.irp.f`

    .. code:: fortran

        double precision, allocatable	:: x_v_ij_erf_rk_cst_mu_transp_bis	(n_points_final_grid,ao_num,ao_num,3)


    int dr x * phi_i(r) phi_j(r) (erf(mu(R) |r - R|) - 1)/|r - R|

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`ao_num`
       * :c:data:`n_points_final_grid`
       * :c:data:`x_v_ij_erf_rk_cst_mu_tmp`



.. c:var:: double x_w_ij_erf_rk


    File : :file:`mu_j_ints_usual_mos.irp.f`

    .. code:: fortran

        double precision, allocatable	:: x_w_ij_erf_rk	(n_points_final_grid,3,mo_num,mo_num)


    W_mn^X(R) = \int dr phi_m(r) phi_n(r) (1 - erf(mu |r-R|)) (x-X)

    WARNING: not on the BI-ORTHO MOs

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`final_grid_points`
       * :c:data:`mo_num`
       * :c:data:`mo_v_ij_erf_rk_cst_mu_transp`
       * :c:data:`mo_x_v_ij_erf_rk_cst_mu_transp`
       * :c:data:`n_points_final_grid`



.. c:var:: double x_w_ki_bi_ortho_erf_rk


    File : :file:`semi_num_ints_mo_old.irp.f`

    .. code:: fortran

        double precision, allocatable	:: x_w_ki_bi_ortho_erf_rk	(n_points_final_grid,3,mo_num,mo_num)



    x_W_ki_bi_ortho_erf_rk(ip,m,k,i) = \int dr chi_k(r) \frac{(1 - erf(mu |r-R_ip|))}{2|r-R_ip|} (x(m)-R_ip(m)) phi_i(r) ON THE BI-ORTHO MO BASIS

    where chi_k(r)/phi_i(r) are left/right MOs, m=1 => X(m) = x, m=2 => X(m) = y, m=3 => X(m) = z,

    R_ip = the "ip"-th point of the DFT Grid

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`final_grid_points`
       * :c:data:`mo_num`
       * :c:data:`mo_v_ki_bi_ortho_erf_rk_cst_mu_transp`
       * :c:data:`mo_x_v_ki_bi_ortho_erf_rk_cst_mu_transp`
       * :c:data:`n_points_final_grid`



.. c:var:: double x_w_ki_bi_ortho_erf_rk_diag


    File : :file:`semi_num_ints_mo_old.irp.f`

    .. code:: fortran

        double precision, allocatable	:: x_w_ki_bi_ortho_erf_rk_diag	(n_points_final_grid,3,mo_num)


    x_W_ki_bi_ortho_erf_rk_diag(ip,m,i) = \int dr chi_i(r) (1 - erf(mu |r-R_ip|)) (x(m)-X(m)_ip) phi_i(r) ON THE BI-ORTHO MO BASIS

    where chi_k(r)/phi_i(r) are left/right MOs, m=1 => X(m) = x, m=2 => X(m) = y, m=3 => X(m) = z,

    R_ip = the "ip"-th point of the DFT Grid

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`final_grid_points`
       * :c:data:`mo_num`
       * :c:data:`mo_v_ki_bi_ortho_erf_rk_cst_mu_transp`
       * :c:data:`mo_x_v_ki_bi_ortho_erf_rk_cst_mu_transp`
       * :c:data:`n_points_final_grid`




Subroutines / functions
-----------------------

.. c:function:: void a_tc_operator(void)


    File : :file:`slater_tc_opt_diag.irp.f`

    .. code:: fortran

        subroutine a_tc_operator(iorb, ispin, key, hmono, htwoe, hthree, Nint, na, nb)



    Routine that computes one- and two-body energy corresponding

    to the REMOVAL of an electron in an orbital 'iorb' of spin 'ispin'

    onto a determinant 'key'.

    in output, the determinant key is changed by the REMOVAL of that electron

    and the quantities hmono,htwoe,hthree are INCREMENTED


    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`elec_num`
       * :c:data:`mo_bi_ortho_tc_one_e`
       * :c:data:`mo_bi_ortho_tc_two_e_jj`
       * :c:data:`three_body_h_tc`
       * :c:data:`three_e_3_idx_direct_bi_ort`
       * :c:data:`three_e_3_idx_exch12_bi_ort`
       * :c:data:`three_e_3_idx_exch23_bi_ort`
       * :c:data:`three_e_3_idx_term`
       * :c:data:`three_e_diag_parrallel_spin_prov`

    Called by:

    .. hlist::
       :columns: 3

       * :c:func:`diag_htilde_mu_mat_fock_bi_ortho`

    Calls:

    .. hlist::
       :columns: 3

       * :c:func:`bitstring_to_list_ab`


.. c:function:: void a_tc_operator_no_3e(void)


    File : :file:`slater_tc_opt_diag.irp.f`

    .. code:: fortran

        subroutine a_tc_operator_no_3e(iorb,ispin,key,hmono,htwoe,Nint,na,nb)


    Routine that computes one- and two-body energy corresponding

    to the REMOVAL of an electron in an orbital 'iorb' of spin 'ispin'

    onto a determinant 'key'.

    in output, the determinant key is changed by the REMOVAL of that electron

    and the quantities hmono,htwoe are INCREMENTED

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`mo_bi_ortho_tc_one_e`
       * :c:data:`mo_bi_ortho_tc_two_e_jj`

    Called by:

    .. hlist::
       :columns: 3

       * :c:func:`diag_htilde_mu_mat_fock_bi_ortho_no_3e`

    Calls:

    .. hlist::
       :columns: 3

       * :c:func:`bitstring_to_list_ab`


.. c:function:: void ac_tc_operator(void)


    File : :file:`slater_tc_opt_diag.irp.f`

    .. code:: fortran

        subroutine ac_tc_operator(iorb, ispin, key, hmono, htwoe, hthree, Nint, na, nb)



    Routine that computes one- and two-body energy corresponding

    to the ADDITION of an electron in an orbital 'iorb' of spin 'ispin'

    onto a determinant 'key'.

    in output, the determinant key is changed by the ADDITION of that electron

    and the quantities hmono,htwoe,hthree are INCREMENTED


    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`elec_num`
       * :c:data:`mo_bi_ortho_tc_one_e`
       * :c:data:`mo_bi_ortho_tc_two_e_jj`
       * :c:data:`mo_num`
       * :c:data:`three_body_h_tc`
       * :c:data:`three_e_3_idx_direct_bi_ort`
       * :c:data:`three_e_3_idx_exch12_bi_ort`
       * :c:data:`three_e_3_idx_exch23_bi_ort`
       * :c:data:`three_e_3_idx_term`
       * :c:data:`three_e_diag_parrallel_spin_prov`

    Called by:

    .. hlist::
       :columns: 3

       * :c:func:`diag_htilde_mu_mat_fock_bi_ortho`

    Calls:

    .. hlist::
       :columns: 3

       * :c:func:`bitstring_to_list_ab`


.. c:function:: void ac_tc_operator_no_3e(void)


    File : :file:`slater_tc_opt_diag.irp.f`

    .. code:: fortran

        subroutine ac_tc_operator_no_3e(iorb,ispin,key,hmono,htwoe,Nint,na,nb)


    Routine that computes one- and two-body energy corresponding

    to the ADDITION of an electron in an orbital 'iorb' of spin 'ispin'

    onto a determinant 'key'.

    in output, the determinant key is changed by the ADDITION of that electron

    and the quantities hmono,htwoe are INCREMENTED

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`mo_bi_ortho_tc_one_e`
       * :c:data:`mo_bi_ortho_tc_two_e_jj`
       * :c:data:`mo_num`

    Called by:

    .. hlist::
       :columns: 3

       * :c:func:`diag_htilde_mu_mat_fock_bi_ortho_no_3e`

    Calls:

    .. hlist::
       :columns: 3

       * :c:func:`bitstring_to_list_ab`


.. c:function:: void ao_pairs_to_square(void)


    File : :file:`tc_integ_num.irp.f`

    .. code:: fortran

        subroutine ao_pairs_to_square(n, A)



    In: the first ao_num (ao_num+1)/2 elements of each column of A are the
    pairs i <= j of a symmetric matrix. Out: the columns are full matrices.


    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`ao_num`

    Called by:

    .. hlist::
       :columns: 3

       * :c:data:`int2_grad1_u12_ao_num`
       * :c:data:`int2_grad1_u12_ao_num_1shot`
       * :c:data:`int2_grad1_u2e_ao`


.. c:function:: void ao_products_extra_grid(void)


    File : :file:`tc_integ_num.irp.f`

    .. code:: fortran

        subroutine ao_products_extra_grid(jj, n_j, LDA, tmp)



    tmp(jpoint,ij) = w(r2) \phi_i(r2) \phi_j(r2) for the n_j points of the
    extra grid that start at jj, and the pairs i <= j, ij = j(j-1)/2 + i


    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`ao_num`
       * :c:data:`aos_in_r_array_extra_transp`
       * :c:data:`final_grid_points_extra`
       * :c:data:`final_grid_points_extra`

    Called by:

    .. hlist::
       :columns: 3

       * :c:data:`int2_grad1_u12_ao_num`
       * :c:data:`int2_grad1_u12_ao_num_1shot`
       * :c:data:`int2_grad1_u2e_ao`


.. c:function:: void ao_tc_sym_two_e_pot(void)


    File : :file:`two_e_ints_gauss.irp.f`

    .. code:: fortran

        double precision function ao_tc_sym_two_e_pot(i,j,k,l)


     integral of the AO basis <ik|jl> or (ij|kl)
        i(r1) j(r1) (tc_pot(r12,mu)) k(r2) l(r2)

    where (tc_pot(r12,mu)) is the scalar part of the potential EXCLUDING the term erf(mu r12)/r12.

    See Eq. (32) of JCP 154, 084119 (2021).

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`ao_coef_normalized_ordered_transp`
       * :c:data:`ao_expo_ordered_transp`
       * :c:data:`ao_integrals_threshold`
       * :c:data:`ao_nucl`
       * :c:data:`ao_power`
       * :c:data:`ao_prim_num`
       * :c:data:`n_pt_max_integrals`
       * :c:data:`nucl_coord`

    Calls:

    .. hlist::
       :columns: 3

       * :c:func:`give_explicit_poly_and_gaussian`


.. c:function:: void ao_to_mo_bi_ortho_chemist(void)


    File : :file:`total_twoe_pot.irp.f`

    .. code:: fortran

        subroutine ao_to_mo_bi_ortho_chemist(A, B)



    B(k,i,l,j) = \sum_{pqrs} L(p,k) R(q,i) L(r,l) R(s,j) A(p,q,r,s)

    where L and R are the left and right |MO| coefficients. A is overwritten:
    besides A and B, only small buffers are allocated.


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

       * :c:data:`mo_bi_ortho_tc_two_e_chemist`

    Calls:

    .. hlist::
       :columns: 3

       * :c:func:`ao_to_mo_bi_ortho`


.. c:function:: void aos_ik_grad1_esquare(void)


    File : :file:`test_non_h_ints.irp.f`

    .. code:: fortran

        subroutine aos_ik_grad1_esquare(i, k, r1, val)



    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`ao_num`

    Called by:

    .. hlist::
       :columns: 3

       * :c:func:`grad1_aos_ik_grad1_esquare`

    Calls:

    .. hlist::
       :columns: 3

       * :c:func:`give_all_aos_and_grad_at_r`
       * :c:func:`grad1_env_nucl_square_num`


.. c:function:: void bi_ortho_mo_coul_ints(void)


    File : :file:`biorthog_mo_for_h.irp.f`

    .. code:: fortran

        double precision function bi_ortho_mo_coul_ints(l, k, j, i)



    < mo^L_k mo^L_l | 1/r12 | mo^R_i mo^R_j >


    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`ao_num`
       * :c:data:`ao_two_e_coul`
       * :c:data:`mo_l_coef`
       * :c:data:`mo_r_coef`


.. c:function:: void bi_ortho_mo_ints(void)


    File : :file:`total_twoe_pot.irp.f`

    .. code:: fortran

        double precision function bi_ortho_mo_ints(l, k, j, i)



    <mo^L_k mo^L_l | V^TC(r_12) | mo^R_i mo^R_j>

    WARNING :: very naive, super slow, only used to DEBUG.


    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`ao_num`
       * :c:data:`ao_two_e_tc_tot`
       * :c:data:`mo_l_coef`
       * :c:data:`mo_r_coef`


.. c:function:: void cartesian_to_spherical(void)


    File : :file:`spher_harm_func.irp.f`

    .. code:: fortran

        subroutine cartesian_to_spherical(r,theta,phi,r_abs)



    Called by:

    .. hlist::
       :columns: 3

       * :c:func:`spher_harm_func_r3`
       * :c:func:`test_cart`
       * :c:func:`test_spher_harm`


.. c:function:: void check_tc_three_e_keywords(void)


    File : :file:`one_e_bi_ort.irp.f`

    .. code:: fortran

        subroutine check_tc_three_e_keywords()


    Stop if three_body_h_tc and noL_standard are both true: the
    three-electron term would then enter the TC Hamiltonian twice,
    explicitly and through its normal-ordered parts noL_0e, noL_1e and
    noL_2e.

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`nol_standard`
       * :c:data:`three_body_h_tc`

    Called by:

    .. hlist::
       :columns: 3

       * :c:data:`mo_bi_ortho_tc_one_e`


.. c:function:: void clear_ao_tc_sym_two_e_pot_map(void)


    File : :file:`map_integrals_eff_pot.irp.f`

    .. code:: fortran

        subroutine clear_ao_tc_sym_two_e_pot_map


    Frees the memory of the |AO| map

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`ao_tc_sym_two_e_pot_map`

    Calls:

    .. hlist::
       :columns: 3

       * :c:func:`map_deinit`


.. c:function:: void compute_ao_integrals_gauss_jl(void)


    File : :file:`two_e_ints_gauss.irp.f`

    .. code:: fortran

        subroutine compute_ao_integrals_gauss_jl(j,l,n_integrals,buffer_i,buffer_value)


    Parallel client for AO integrals

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`ao_integrals_threshold`
       * :c:data:`ao_num`
       * :c:data:`ao_two_e_integral_erf_schwartz`

    Calls:

    .. hlist::
       :columns: 3

       * :c:func:`two_e_integrals_index`


.. c:function:: void compute_ao_tc_sym_two_e_pot_jl(void)


    File : :file:`compute_ints_eff_pot.irp.f`

    .. code:: fortran

        subroutine compute_ao_tc_sym_two_e_pot_jl(j, l, n_integrals, buffer_i, buffer_value)


    Parallel client for AO integrals

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`ao_integrals_threshold`
       * :c:data:`ao_num`
       * :c:data:`ao_two_e_integral_erf_schwartz`

    Called by:

    .. hlist::
       :columns: 3

       * :c:data:`ao_tc_sym_two_e_pot_in_map`

    Calls:

    .. hlist::
       :columns: 3

       * :c:func:`two_e_integrals_index`


.. c:function:: void contrib_3e_soo(void)


    File : :file:`fock_three_bi_ortho.irp.f`

    .. code:: fortran

        subroutine contrib_3e_soo(a,i,j,k,integral)


    returns the same spin / opposite spin / opposite spin contribution to F(a,i) from two orbitals j,k

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`mo_l_coef`
       * :c:data:`mo_r_coef`

    Called by:

    .. hlist::
       :columns: 3

       * :c:data:`fock_b_tmp2_bi_ortho`

    Calls:

    .. hlist::
       :columns: 3

       * :c:func:`give_integrals_3_body_bi_ort`


.. c:function:: void contrib_3e_sos(void)


    File : :file:`fock_three_bi_ortho.irp.f`

    .. code:: fortran

        subroutine contrib_3e_sos(a, i, j, k, integral)


    returns the same spin / opposite spin / same spin contribution to F(a,i) from two orbitals j,k

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`mo_l_coef`
       * :c:data:`mo_r_coef`

    Calls:

    .. hlist::
       :columns: 3

       * :c:func:`give_integrals_3_body_bi_ort`


.. c:function:: void contrib_3e_sss(void)


    File : :file:`fock_three_bi_ortho.irp.f`

    .. code:: fortran

        subroutine contrib_3e_sss(a, i, j, k, integral)


    returns the pure same spin contribution to F(a,i) from two orbitals j,k

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`mo_l_coef`
       * :c:data:`mo_r_coef`

    Called by:

    .. hlist::
       :columns: 3

       * :c:data:`fock_a_tmp2_bi_ortho`

    Calls:

    .. hlist::
       :columns: 3

       * :c:func:`give_integrals_3_body_bi_ort`


.. c:function:: void copy_h_apply_buffer_to_wf_tc(void)


    File : :file:`copy_wf.irp.f`

    .. code:: fortran

        subroutine copy_H_apply_buffer_to_wf_tc


    Copies the H_apply buffer to psi_coef.
    After calling this subroutine, N_det, psi_det and psi_coef need to be touched

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`h_apply_buffer_allocated`
       * :c:data:`n_det`
       * :c:data:`n_int`
       * :c:data:`n_states`
       * :c:data:`nproc`
       * :c:data:`psi_det`
       * :c:data:`psi_det_size`
       * :c:data:`psi_l_coef_bi_ortho`
       * :c:data:`psi_r_coef_bi_ortho`

    Calls:

    .. hlist::
       :columns: 3

       * :c:func:`bi_normalize`
       * :c:func:`remove_duplicates_in_psi_det_tc`

    Touches:

    .. hlist::
       :columns: 3

       * :c:data:`n_det`
       * :c:data:`c0_weight`
       * :c:data:`psi_det`
       * :c:data:`psi_det_size`
       * :c:data:`psi_det_sorted_bit_tc`
       * :c:data:`psi_l_coef_bi_ortho`
       * :c:data:`psi_det_sorted_bit_tc`
       * :c:data:`psi_r_coef_bi_ortho`
       * :c:data:`psi_det_sorted_bit_tc`


.. c:function:: void denom_jpsi(void)


    File : :file:`jastrow_psi.irp.f`

    .. code:: fortran

        subroutine denom_jpsi(i,j,delta,mos_array_r1,mos_grad_array_r1,mos_array_r2,denom, grad_denom)



    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`mo_num`

    Called by:

    .. hlist::
       :columns: 3

       * :c:func:`get_grad_r1_jastrow_psi`
       * :c:func:`routine_deb_denom`


.. c:function:: void diag_htc_bi_orth_2e_brute(void)


    File : :file:`slater_tc_opt_diag.irp.f`

    .. code:: fortran

        subroutine diag_htc_bi_orth_2e_brute(Nint, key_i, hmono, htwoe, htot)



    diagonal element of htilde ONLY FOR ONE- AND TWO-BODY TERMS


    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`mo_bi_ortho_tc_one_e`
       * :c:data:`mo_bi_ortho_tc_two_e`

    Called by:

    .. hlist::
       :columns: 3

       * :c:data:`ref_tc_energy_tot`

    Calls:

    .. hlist::
       :columns: 3

       * :c:func:`bitstring_to_list_ab`


.. c:function:: void diag_htc_bi_orth_3e_brute(void)


    File : :file:`slater_tc_opt_diag.irp.f`

    .. code:: fortran

        subroutine diag_htc_bi_orth_3e_brute(Nint, key_i, hthree)


    diagonal element of htilde ONLY FOR THREE-BODY TERMS WITH BI ORTHONORMAL ORBITALS

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`core_bitmask`
       * :c:data:`core_tc_op`
       * :c:data:`mo_l_coef`
       * :c:data:`mo_r_coef`
       * :c:data:`three_e_3_idx_direct_bi_ort`
       * :c:data:`three_e_3_idx_exch12_bi_ort`

    Called by:

    .. hlist::
       :columns: 3

       * :c:data:`ref_tc_energy_tot`

    Calls:

    .. hlist::
       :columns: 3

       * :c:func:`bitstring_to_list_ab`


.. c:function:: void diag_htilde_mu_mat_fock_bi_ortho(void)


    File : :file:`slater_tc_opt_diag.irp.f`

    .. code:: fortran

        subroutine diag_htilde_mu_mat_fock_bi_ortho(Nint, det_in, hmono, htwoe, hthree, htot)



    Computes $\langle i|H|i \rangle$.


    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`elec_num`
       * :c:data:`nol_0e`
       * :c:data:`nol_standard`
       * :c:data:`nuclear_repulsion`
       * :c:data:`ref_bitmask`
       * :c:data:`ref_tc_energy_tot`

    Called by:

    .. hlist::
       :columns: 3

       * :c:func:`h_tc_s2_u_0_nstates_openmp_work_1`
       * :c:func:`h_tc_s2_u_0_nstates_openmp_work_2`
       * :c:func:`h_tc_s2_u_0_nstates_openmp_work_3`
       * :c:func:`h_tc_s2_u_0_nstates_openmp_work_4`
       * :c:func:`h_tc_s2_u_0_nstates_openmp_work_n_int`
       * :c:func:`h_tc_u_0_nstates_openmp_work_1`
       * :c:func:`h_tc_u_0_nstates_openmp_work_2`
       * :c:func:`h_tc_u_0_nstates_openmp_work_3`
       * :c:func:`h_tc_u_0_nstates_openmp_work_4`
       * :c:func:`h_tc_u_0_nstates_openmp_work_n_int`
       * :c:func:`htilde_mu_mat_opt_bi_ortho`

    Calls:

    .. hlist::
       :columns: 3

       * :c:func:`a_tc_operator`
       * :c:func:`ac_tc_operator`
       * :c:func:`bitstring_to_list_ab`


.. c:function:: void diag_htilde_mu_mat_fock_bi_ortho_no_3e(void)


    File : :file:`slater_tc_opt_diag.irp.f`

    .. code:: fortran

        subroutine diag_htilde_mu_mat_fock_bi_ortho_no_3e(Nint, det_in,htot)


    Computes $\langle i|H|i \rangle$. WITHOUT ANY CONTRIBUTIONS FROM 3E TERMS

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`elec_num`
       * :c:data:`ref_bitmask`
       * :c:data:`ref_tc_energy_tot`

    Called by:

    .. hlist::
       :columns: 3

       * :c:func:`htilde_mu_mat_opt_bi_ortho_no_3e`
       * :c:func:`htilde_mu_mat_opt_bi_ortho_no_3e_both`

    Calls:

    .. hlist::
       :columns: 3

       * :c:func:`a_tc_operator_no_3e`
       * :c:func:`ac_tc_operator_no_3e`
       * :c:func:`bitstring_to_list_ab`


.. c:function:: void direct_sym_3_e_int(void)


    File : :file:`symmetrized_3_e_int.irp.f`

    .. code:: fortran

        double precision function direct_sym_3_e_int(n,l,k,m,j,i)


    returns all good combinations of permutations of integrals with the good signs

    for a given (k^dagger l^dagger n^dagger m j i)  <nlk|L|mji> when all indices have the same spins

    Calls:

    .. hlist::
       :columns: 3

       * :c:func:`give_integrals_3_body_bi_ort`


.. c:function:: void double_htilde_mu_mat_fock_bi_ortho(void)


    File : :file:`slater_tc_opt_double.irp.f`

    .. code:: fortran

        subroutine double_htilde_mu_mat_fock_bi_ortho(Nint, key_j, key_i, hmono, htwoe, hthree, htot)


     <key_j |H_tilde | key_i> for double excitation  ONLY FOR ONE- AND TWO-BODY TERMS
    !
    ! WARNING !!

     Non hermitian !!

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`double_normal_ord`
       * :c:data:`elec_num`
       * :c:data:`mo_bi_ortho_tc_two_e`
       * :c:data:`n_int`
       * :c:data:`normal_two_body_bi_orth`
       * :c:data:`ref_bitmask`
       * :c:data:`three_body_h_tc`
       * :c:data:`three_e_5_idx_term`

    Called by:

    .. hlist::
       :columns: 3

       * :c:func:`htilde_mu_mat_opt_bi_ortho`

    Calls:

    .. hlist::
       :columns: 3

       * :c:func:`decode_exc`
       * :c:func:`get_double_excitation`
       * :c:func:`get_excitation_degree`
       * :c:func:`three_comp_two_e_elem`


.. c:function:: void double_htilde_mu_mat_fock_bi_ortho_no_3e(void)


    File : :file:`slater_tc_opt_double.irp.f`

    .. code:: fortran

        subroutine double_htilde_mu_mat_fock_bi_ortho_no_3e(Nint, key_j, key_i, htot)


     <key_j |H_tilde | key_i> for double excitation  ONLY FOR ONE- AND TWO-BODY TERMS
    !
    ! WARNING !!

     Non hermitian !!

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`mo_bi_ortho_tc_two_e`
       * :c:data:`n_int`
       * :c:data:`ref_bitmask`

    Called by:

    .. hlist::
       :columns: 3

       * :c:func:`htilde_mu_mat_opt_bi_ortho_no_3e`

    Calls:

    .. hlist::
       :columns: 3

       * :c:func:`decode_exc`
       * :c:func:`get_double_excitation`
       * :c:func:`get_excitation_degree`


.. c:function:: void double_htilde_mu_mat_fock_bi_ortho_no_3e_both(void)


    File : :file:`slater_tc_opt_double.irp.f`

    .. code:: fortran

        subroutine double_htilde_mu_mat_fock_bi_ortho_no_3e_both(Nint, key_j, key_i, hji,hij)


     <key_j |H_tilde | key_i> and <key_i |H_tilde | key_j> for double excitation  ONLY FOR ONE- AND TWO-BODY TERMS
    !
    ! WARNING !!

     Non hermitian !!

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`mo_bi_ortho_tc_two_e`
       * :c:data:`mo_bi_ortho_tc_two_e_transp`
       * :c:data:`n_int`
       * :c:data:`ref_bitmask`

    Called by:

    .. hlist::
       :columns: 3

       * :c:func:`htilde_mu_mat_opt_bi_ortho_no_3e_both`

    Calls:

    .. hlist::
       :columns: 3

       * :c:func:`decode_exc`
       * :c:func:`get_double_excitation`
       * :c:func:`get_excitation_degree`


.. c:function:: void dump_ao_tc_sym_two_e_pot(void)


    File : :file:`map_integrals_eff_pot.irp.f`

    .. code:: fortran

        subroutine dump_ao_tc_sym_two_e_pot(filename)


    Save to disk the |AO| eff_pot integrals

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`ao_tc_sym_two_e_pot_map`

    Calls:

    .. hlist::
       :columns: 3

       * :c:func:`ezfio_set_work_empty`


.. c:function:: void eff_pot_fit_gauss(void)


    File : :file:`fit_potential.irp.f`

    .. code:: fortran

        double precision function eff_pot_fit_gauss(x)



    V(mu,r12) = -0.25 * (1 - erf(mu*r12))^2 + 1/(\sqrt(pi)mu) * exp(-(mu*r12)^2)

    but fitted with gaussians


    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`expo_gauss_eff_pot`
       * :c:data:`mu_erf`
       * :c:data:`n_gauss_eff_pot`


.. c:function:: void eff_pot_gauss(void)


    File : :file:`fit_potential.irp.f`

    .. code:: fortran

        double precision function eff_pot_gauss(x, mu)



    V(mu,r12) = -0.25 * (1 - erf(mu*r12))^2 + 1/(\sqrt(pi)mu) * exp(-(mu*r12)^2)



.. c:function:: void env_gauss_2e_j1(void)


    File : :file:`two_e_1bgauss_j1.irp.f`

    .. code:: fortran

        double precision function env_gauss_2e_j1(i, j, k, l)



    integral in the AO basis:
       i(r1) j(r1) f(r12) k(r2) l(r2)

    with:
       f(r12) = - [ (0.5 - 0.5 erf(mu r12)) / r12 ] (r1-r2) \cdot \sum_A (-2 a_A) [ r1A exp(-aA r1A^2) - r2A exp(-aA r2A^2) ]
              = [ (1 - erf(mu r12) / r12 ] \sum_A a_A [ (r1-RA)^2 exp(-aA r1A^2)
                                                      + (r2-RA)^2 exp(-aA r2A^2)
                                                      - (r1-RA) \cdot (r2-RA) exp(-aA r1A^2)
                                                      - (r1-RA) \cdot (r2-RA) exp(-aA r2A^2) ]


    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`ao_coef_normalized_ordered_transp`
       * :c:data:`ao_expo_ordered_transp`
       * :c:data:`ao_nucl`
       * :c:data:`ao_power`
       * :c:data:`ao_prim_num`
       * :c:data:`nucl_coord`

    Calls:

    .. hlist::
       :columns: 3

       * :c:func:`get_cxcycz_j1`
       * :c:func:`give_explicit_poly_and_gaussian`


.. c:function:: void env_gauss_2e_j1_schwartz(void)


    File : :file:`two_e_1bgauss_j1.irp.f`

    .. code:: fortran

        double precision function env_gauss_2e_j1_schwartz(i, j, k, l)



    integral in the AO basis:
       i(r1) j(r1) f(r12) k(r2) l(r2)

    with:
       f(r12) = - [ (0.5 - 0.5 erf(mu r12)) / r12 ] (r1-r2) \cdot \sum_A (-2 a_A) [ r1A exp(-aA r1A^2) - r2A exp(-aA r2A^2) ]
              = [ (1 - erf(mu r12) / r12 ] \sum_A a_A [ (r1-RA)^2 exp(-aA r1A^2)
                                                      + (r2-RA)^2 exp(-aA r2A^2)
                                                      - (r1-RA) \cdot (r2-RA) exp(-aA r1A^2)
                                                      - (r1-RA) \cdot (r2-RA) exp(-aA r2A^2) ]


    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`ao_coef_normalized_ordered_transp`
       * :c:data:`ao_expo_ordered_transp`
       * :c:data:`ao_integrals_threshold`
       * :c:data:`ao_nucl`
       * :c:data:`ao_power`
       * :c:data:`ao_prim_num`
       * :c:data:`n_pt_max_integrals`
       * :c:data:`nucl_coord`

    Calls:

    .. hlist::
       :columns: 3

       * :c:func:`get_cxcycz_j1`
       * :c:func:`give_explicit_poly_and_gaussian`


.. c:function:: void env_gauss_2e_j2(void)


    File : :file:`two_e_1bgauss_j2.irp.f`

    .. code:: fortran

        double precision function env_gauss_2e_j2(i, j, k, l)



    integral in the AO basis:
       i(r1) j(r1) f(r12) k(r2) l(r2)

    with:
       f(r12) = - [ (0.5 - 0.5 erf(mu r12)) / r12 ] (r1-r2) \cdot \sum_A (-2 a_A c_A) [ r1A exp(-aA r1A^2) - r2A exp(-aA r2A^2) ]
              = [ (1 - erf(mu r12) / r12 ] \sum_A a_A c_A [ (r1-RA)^2 exp(-aA r1A^2)
                                                          + (r2-RA)^2 exp(-aA r2A^2)
                                                          - (r1-RA) \cdot (r2-RA) exp(-aA r1A^2)
                                                          - (r1-RA) \cdot (r2-RA) exp(-aA r2A^2) ]


    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`ao_coef_normalized_ordered_transp`
       * :c:data:`ao_expo_ordered_transp`
       * :c:data:`ao_nucl`
       * :c:data:`ao_power`
       * :c:data:`ao_prim_num`
       * :c:data:`n_pt_max_integrals`
       * :c:data:`nucl_coord`

    Calls:

    .. hlist::
       :columns: 3

       * :c:func:`get_cxcycz_j2`
       * :c:func:`give_explicit_poly_and_gaussian`


.. c:function:: void env_gauss_2e_j2_schwartz(void)


    File : :file:`two_e_1bgauss_j2.irp.f`

    .. code:: fortran

        double precision function env_gauss_2e_j2_schwartz(i, j, k, l)



    integral in the AO basis:
       i(r1) j(r1) f(r12) k(r2) l(r2)

    with:
       f(r12) = - [ (0.5 - 0.5 erf(mu r12)) / r12 ] (r1-r2) \cdot \sum_A (-2 a_A c_A) [ r1A exp(-aA r1A^2) - r2A exp(-aA r2A^2) ]
              = [ (1 - erf(mu r12) / r12 ] \sum_A a_A c_A [ (r1-RA)^2 exp(-aA r1A^2)
                                                          + (r2-RA)^2 exp(-aA r2A^2)
                                                          - (r1-RA) \cdot (r2-RA) exp(-aA r1A^2)
                                                          - (r1-RA) \cdot (r2-RA) exp(-aA r2A^2) ]


    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`ao_coef_normalized_ordered_transp`
       * :c:data:`ao_expo_ordered_transp`
       * :c:data:`ao_integrals_threshold`
       * :c:data:`ao_nucl`
       * :c:data:`ao_power`
       * :c:data:`ao_prim_num`
       * :c:data:`n_pt_max_integrals`
       * :c:data:`nucl_coord`

    Calls:

    .. hlist::
       :columns: 3

       * :c:func:`get_cxcycz_j2`
       * :c:func:`give_explicit_poly_and_gaussian`


.. c:function:: void env_nucl(void)


    File : :file:`jast_deriv_utils.irp.f`

    .. code:: fortran

        double precision function env_nucl(r)



    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`env_expo`
       * :c:data:`env_type`
       * :c:data:`nucl_coord`
       * :c:data:`nucl_num`


.. c:function:: void env_nucl_r1_seq(void)


    File : :file:`jast_deriv_utils_vect.irp.f`

    .. code:: fortran

        subroutine env_nucl_r1_seq(n_grid2, res)



    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`env_expo`
       * :c:data:`env_type`
       * :c:data:`final_grid_points_extra`
       * :c:data:`n_points_extra_final_grid`
       * :c:data:`nucl_coord`
       * :c:data:`nucl_num`

    Called by:

    .. hlist::
       :columns: 3

       * :c:func:`get_grad1_u12_2e_r1_seq`
       * :c:func:`get_grad1_u12_withsq_r1_seq`
       * :c:func:`get_u12_2e_r1_seq`


.. c:function:: void env_nucl_square(void)


    File : :file:`jast_deriv_utils.irp.f`

    .. code:: fortran

        double precision function env_nucl_square(r)



    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`env_expo`
       * :c:data:`env_type`
       * :c:data:`nucl_coord`
       * :c:data:`nucl_num`


.. c:function:: void erf_mu_gauss(void)


    File : :file:`prim_int_erf_gauss.irp.f`

    .. code:: fortran

        double precision function erf_mu_gauss(D_center,delta,mu,A_center,B_center,power_A,power_B,alpha,beta,n_pt_in)


    Computes the following integral :

    .. math::

      \int dr exp(-delta (r - D)^2 ) erf(mu*|r-r'|)/ |r-r'| * (x-A_x)^a (x-B_x)^b \exp(-\alpha (x-A_x)^2 - \beta (x-B_x)^2 )


    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`n_pt_max_integrals`

    Calls:

    .. hlist::
       :columns: 3

       * :c:func:`give_explicit_poly_and_gaussian`


.. c:function:: void erf_mu_gauss_ij_ao(void)


    File : :file:`ao_erf_gauss.irp.f`

    .. code:: fortran

        subroutine erf_mu_gauss_ij_ao(i, j, mu, C_center, delta, gauss_ints)



    gauss_ints = \int dr exp(-delta (r - C)^2) * erf(mu |r-C|) / |r-C| * AO_i(r) * AO_j(r)


    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`ao_coef_normalized_ordered_transp`
       * :c:data:`ao_expo_ordered_transp`
       * :c:data:`ao_nucl`
       * :c:data:`ao_overlap_abs`
       * :c:data:`ao_power`
       * :c:data:`ao_prim_num`
       * :c:data:`n_pt_max_integrals`
       * :c:data:`nucl_coord`


.. c:function:: void erf_mu_stg_gauss(void)


    File : :file:`stg_gauss_int.irp.f`

    .. code:: fortran

        double precision function erf_mu_stg_gauss(D_center,gam,A_center,B_center,power_A,power_B,alpha,beta,C_center,mu)


    Computes the following integral :

    .. math::

      \int dr exp(-gam(r - D)) (x-A_x)^a (x-B_x)^b \exp(-\alpha (x-A_x)^2 - \beta (x-B_x)^2 )
      \frac{\erf(\mu | r - R_C | )}{ | r - R_C | }$.


    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`coef_fit_slat_gauss`
       * :c:data:`n_max_fit_slat`

    Calls:

    .. hlist::
       :columns: 3

       * :c:func:`expo_fit_slater_gam`


.. c:function:: void erf_mu_stg_gauss_int_phi_ij(void)


    File : :file:`stg_gauss_int.irp.f`

    .. code:: fortran

        double precision function erf_mu_stg_gauss_int_phi_ij(D_center,gam,delta,A_center,B_center,power_A,power_B,alpha,beta,C_center,mu)


    Computes the following integral :

    .. math::

      \int dr exp(-gam(r - D)-delta(r - D)^2) (x-A_x)^a (x-B_x)^b \exp(-\alpha (x-A_x)^2 - \beta (x-B_x)^2 )
      \frac{\erf(\mu | r - R_C | )}{ | r - R_C | }$.


    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`coef_fit_slat_gauss`
       * :c:data:`n_max_fit_slat`

    Calls:

    .. hlist::
       :columns: 3

       * :c:func:`expo_fit_slater_gam`


.. c:function:: void erfc_mu_gauss_xyz(void)


    File : :file:`prim_int_erf_gauss.irp.f`

    .. code:: fortran

        subroutine erfc_mu_gauss_xyz(D_center,delta,mu,A_center,B_center,power_A,power_B,alpha,beta,n_pt_in,xyz_ints)


    Computes the following integral :

    .. math::

      \int dr exp(-delta (r - D)^2 ) x/y/z * (1 - erf(mu |r-r'|))/ |r-r'| * (x-A_x)^a (x-B_x)^b \exp(-\alpha (x-A_x)^2 - \beta (x-B_x)^2 )

      xyz_ints(1) = x , xyz_ints(2) = y, xyz_ints(3) = z, xyz_ints(4) = x^0

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`n_pt_max_integrals`

    Called by:

    .. hlist::
       :columns: 3

       * :c:func:`erfc_mu_gauss_xyz_ij_ao`

    Calls:

    .. hlist::
       :columns: 3

       * :c:func:`give_explicit_poly_and_gaussian`


.. c:function:: void erfc_mu_gauss_xyz_ij_ao(void)


    File : :file:`ao_erf_gauss.irp.f`

    .. code:: fortran

        subroutine erfc_mu_gauss_xyz_ij_ao(i, j, mu, C_center, delta, gauss_ints)


    gauss_ints(m) =   \int dr exp(-delta (r - C)^2 ) x/y/z * ( 1 - erf(mu |r-r'|))/ |r-r'| * AO_i(r') * AO_j(r')

    with m = 1 ==> x, m = 2, m = 3 ==> z

         m = 4 ==> no x/y/z

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`ao_coef_normalized_ordered_transp`
       * :c:data:`ao_expo_ordered_transp`
       * :c:data:`ao_nucl`
       * :c:data:`ao_overlap_abs`
       * :c:data:`ao_power`
       * :c:data:`ao_prim_num`
       * :c:data:`n_pt_max_integrals`
       * :c:data:`nucl_coord`

    Calls:

    .. hlist::
       :columns: 3

       * :c:func:`erfc_mu_gauss_xyz`


.. c:function:: void exp_dl(void)


    File : :file:`taylor_exp.irp.f`

    .. code:: fortran

        double precision function exp_dl(x,n)



    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`fact_inv`


.. c:function:: void exp_dl_erf_stg_phi_ij(void)


    File : :file:`taylor_exp.irp.f`

    .. code:: fortran

        subroutine exp_dl_erf_stg_phi_ij(zeta,D_center,gam,delta,A_center,B_center,power_A,power_B,alpha,beta,C_center,mu,n_taylor,array_ints,integral_taylor)


    Computes the following integrals :

    .. math::

      array(i) = \int dr exp(-gam*i (r - D)) exp(-delta*i * (r -D)^2) (x-A_x)^a (x-B_x)^b \exp(-\alpha (x-A_x)^2 - \beta (x-B_x)^2 )
      \frac{\erf(\mu | r - R_C | )}{ | r - R_C | }$.


    and gives back the Taylor expansion of the exponential in integral_taylor

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`fact_inv`
       * :c:data:`n_pt_max_integrals`


.. c:function:: void exp_dl_ovlp_stg_phi_ij(void)


    File : :file:`taylor_exp.irp.f`

    .. code:: fortran

        subroutine exp_dl_ovlp_stg_phi_ij(zeta,D_center,gam,delta,A_center,B_center,power_A,power_B,alpha,beta,n_taylor,array_ints,integral_taylor,exponent_exp)


    Computes the following integrals :

    .. math::

      array(i) = \int dr EXP{exponent_exp * [exp(-gam*i (r - D)) exp(-delta*i * (r -D)^2)] (x-A_x)^a (x-B_x)^b \exp(-\alpha (x-A_x)^2 - \beta (x-B_x)^2 )


    and gives back the Taylor expansion of the exponential in integral_taylor

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`fact_inv`

    Calls:

    .. hlist::
       :columns: 3

       * :c:func:`overlap_gaussian_xyz`


.. c:function:: void exp_dl_rout(void)


    File : :file:`taylor_exp.irp.f`

    .. code:: fortran

        subroutine exp_dl_rout(x,n, array)



    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`fact_inv`


.. c:function:: void expo_fit_slater_gam(void)


    File : :file:`fit_slat_gauss.irp.f`

    .. code:: fortran

        subroutine expo_fit_slater_gam(gam,expos)


    returns the array of the exponents of the gaussians to fit exp(-gam*x)

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`coef_fit_slat_gauss`
       * :c:data:`n_max_fit_slat`

    Called by:

    .. hlist::
       :columns: 3

       * :c:func:`erf_mu_stg_gauss`
       * :c:func:`erf_mu_stg_gauss_int_phi_ij`
       * :c:data:`expo_gauss_1_erf_x`
       * :c:data:`expo_gauss_1_erf_x_2`
       * :c:data:`expo_gauss_j_mu_1_erf`
       * :c:data:`expo_gauss_j_mu_x`
       * :c:data:`expo_gauss_j_mu_x_2`
       * :c:func:`overlap_stg_gauss`
       * :c:func:`ovlp_stg_gauss_int_phi_ij`


.. c:function:: void f_mu_and_deriv_mu(void)


    File : :file:`jast_deriv_utils.irp.f`

    .. code:: fortran

        subroutine f_mu_and_deriv_mu(rho, alpha, mu0, beta, f_mu, d_drho_f_mu)


    function giving mu as a function of rho

    f_mu = alpha * rho**beta + mu0 * exp(-rho)

    and its derivative with respect to rho d_drho_f_mu

    Called by:

    .. hlist::
       :columns: 3

       * :c:func:`get_all_f_rho`


.. c:function:: void f_mu_and_deriv_mu_erf(void)


    File : :file:`jast_deriv_utils.irp.f`

    .. code:: fortran

        subroutine f_mu_and_deriv_mu_erf(rho,alpha,zeta,mu0,beta,f_mu,d_drho_f_mu)


    function giving mu as a function of rho

    f_mu = (alpha * rho)**zeta * erf(beta * rho) + mu0 * (1 - erf(beta*rho))

    and its derivative with respect to rho d_drho_f_mu

    d_drho_f_mu = 2 beta/sqrt(pi) * exp(-(beta*rho)**2) * ( (alpha*rho)**zeta - mu0)
                  + alpha * zeta * (alpha *rho)**(zeta-1)  * erf(beta*rho)

    Called by:

    .. hlist::
       :columns: 3

       * :c:func:`get_all_f_rho_erf`


.. c:function:: void f_mu_and_deriv_mu_simple(void)


    File : :file:`jast_deriv_utils.irp.f`

    .. code:: fortran

        subroutine f_mu_and_deriv_mu_simple(rho, alpha, mu0, beta, f_mu, d_drho_f_mu)


    function giving mu as a function of rho

    f_mu = alpha * rho**beta + mu0

    and its derivative with respect to rho d_drho_f_mu

    Called by:

    .. hlist::
       :columns: 3

       * :c:func:`get_all_f_rho_simple`


.. c:function:: void f_x_j(void)


    File : :file:`fit_j.irp.f`

    .. code:: fortran

        double precision  function F_x_j(x)



    dimension-less correlation factor:

    F_x_j(x) = x (1 - erf(x)) - 1/sqrt(pi) exp(-x^2)



.. c:function:: void fit_1_erf_x(void)


    File : :file:`fit_potential.irp.f`

    .. code:: fortran

        double precision function fit_1_erf_x(x)



    fit_1_erf_x(x) = \sum_i c_i exp (-alpha_i x^2) \approx (1 - erf(mu*x))


    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`expo_gauss_1_erf_x`
       * :c:data:`n_max_fit_slat`


.. c:function:: void fit_1_erf_x_2(void)


    File : :file:`fit_potential.irp.f`

    .. code:: fortran

        double precision function fit_1_erf_x_2(x)



    fit_1_erf_x_2(x) = \sum_i c_i exp (-alpha_i x^2) \approx (1 - erf(mu*x))^2


    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`expo_gauss_1_erf_x_2`
       * :c:data:`n_max_fit_slat`


.. c:function:: void fock_a_tc_operator(void)


    File : :file:`slater_tc_opt_single.irp.f`

    .. code:: fortran

        subroutine fock_a_tc_operator(iorb,ispin,key, h_fock,p_fock, ispin_fock,hthree,Nint,na,nb)


    Routine that computes the contribution to the three-electron part of the Fock operator

    a^dagger_{p_fock} a_{h_fock} of spin ispin_fock

    on top of a determinant 'key' on which you REMOVE an electron of spin ispin in orbital iorb

    in output, the determinant key is changed by the REMOVAL of that electron

    the output hthree is INCREMENTED

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`three_e_4_idx_direct_bi_ort`
       * :c:data:`three_e_single_parrallel_spin_prov`

    Called by:

    .. hlist::
       :columns: 3

       * :c:func:`three_comp_fock_elem`

    Calls:

    .. hlist::
       :columns: 3

       * :c:func:`bitstring_to_list_ab`


.. c:function:: void fock_ac_tc_operator(void)


    File : :file:`slater_tc_opt_single.irp.f`

    .. code:: fortran

        subroutine fock_ac_tc_operator(iorb,ispin,key, h_fock,p_fock, ispin_fock,hthree,Nint,na,nb)


    Routine that computes the contribution to the three-electron part of the Fock operator

    a^dagger_{p_fock} a_{h_fock} of spin ispin_fock

    on top of a determinant 'key' on which you ADD an electron of spin ispin in orbital iorb

    in output, the determinant key is changed by the ADDITION of that electron

    the output hthree is INCREMENTED

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`mo_num`
       * :c:data:`three_e_4_idx_direct_bi_ort`
       * :c:data:`three_e_single_parrallel_spin_prov`

    Called by:

    .. hlist::
       :columns: 3

       * :c:func:`three_comp_fock_elem`

    Calls:

    .. hlist::
       :columns: 3

       * :c:func:`bitstring_to_list_ab`


.. c:function:: void general_primitive_integral_coul_shifted(void)


    File : :file:`useful_sub.irp.f`

    .. code:: fortran

        double precision function general_primitive_integral_coul_shifted( dim                                                  &
                                                                         , P_new, P_center, fact_p, p, p_inv, iorder_p, shift_P &
                                                                         , Q_new, Q_center, fact_q, q, q_inv, iorder_q, shift_Q )



    Calls:

    .. hlist::
       :columns: 3

       * :c:func:`add_poly_multiply`
       * :c:func:`give_polynom_mult_center_x`
       * :c:func:`multiply_poly`


.. c:function:: void general_primitive_integral_erf_shifted(void)


    File : :file:`useful_sub.irp.f`

    .. code:: fortran

        double precision function general_primitive_integral_erf_shifted( dim                                                  &
                                                                        , P_new, P_center, fact_p, p, p_inv, iorder_p, shift_P &
                                                                        , Q_new, Q_center, fact_q, q, q_inv, iorder_q, shift_Q )



    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`mu_erf`

    Calls:

    .. hlist::
       :columns: 3

       * :c:func:`add_poly_multiply`
       * :c:func:`give_polynom_mult_center_x`
       * :c:func:`multiply_poly`


.. c:function:: void general_primitive_integral_gauss(void)


    File : :file:`two_e_ints_gauss.irp.f`

    .. code:: fortran

        double precision function general_primitive_integral_gauss(dim,      &
              P_new,P_center,fact_p,p,p_inv,iorder_p,                        &
              Q_new,Q_center,fact_q,q,q_inv,iorder_q)


    Computes the integral <pq|rs> where p,q,r,s are Gaussian primitives

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`ao_integrals_threshold`
       * :c:data:`expo_gauss_eff_pot`
       * :c:data:`n_gauss_eff_pot`

    Calls:

    .. hlist::
       :columns: 3

       * :c:func:`add_poly_multiply`
       * :c:func:`give_polynom_mult_center_x`
       * :c:func:`multiply_poly`


.. c:function:: void get_all_f_rho(void)


    File : :file:`jast_deriv_utils.irp.f`

    .. code:: fortran

        subroutine get_all_f_rho(rho1, rho2, alpha, mu0, beta, f_rho1, d_drho_f_rho1, f_rho2)


    returns the values f(mu(r1)), f(mu(r2)) and d/drho(1) f(mu(r1))

    Called by:

    .. hlist::
       :columns: 3

       * :c:func:`mu_r_val_and_grad`

    Calls:

    .. hlist::
       :columns: 3

       * :c:func:`f_mu_and_deriv_mu`


.. c:function:: void get_all_f_rho_erf(void)


    File : :file:`jast_deriv_utils.irp.f`

    .. code:: fortran

        subroutine get_all_f_rho_erf(rho1, rho2, alpha, zeta, mu0, beta, f_rho1, d_drho_f_rho1, f_rho2)


    returns the values f(mu(r1)), f(mu(r2)) and d/drho(1) f(mu(r1))
    with f_mu = (alpha * rho)**zeta * erf(beta * rho) + mu0 * (1 - erf(beta*rho))

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`mu_erf`

    Called by:

    .. hlist::
       :columns: 3

       * :c:func:`mu_r_val_and_grad`

    Calls:

    .. hlist::
       :columns: 3

       * :c:func:`f_mu_and_deriv_mu_erf`


.. c:function:: void get_all_f_rho_simple(void)


    File : :file:`jast_deriv_utils.irp.f`

    .. code:: fortran

        subroutine get_all_f_rho_simple(rho1,rho2,alpha,mu0,beta,f_rho1,d_drho_f_rho1,f_rho2)


    returns the values f(mu(r1)), f(mu(r2)) and d/drho(1) f(mu(r1))

    Called by:

    .. hlist::
       :columns: 3

       * :c:func:`mu_r_val_and_grad`

    Calls:

    .. hlist::
       :columns: 3

       * :c:func:`f_mu_and_deriv_mu_simple`


.. c:function:: void get_all_rho_grad_rho(void)


    File : :file:`jast_deriv_utils.irp.f`

    .. code:: fortran

        subroutine get_all_rho_grad_rho(r1, r2, rho1, rho2, grad_rho1)


    returns the density in r1,r2 and grad_rho at r1

    Called by:

    .. hlist::
       :columns: 3

       * :c:func:`mu_r_val_and_grad`

    Calls:

    .. hlist::
       :columns: 3

       * :c:func:`density_and_grad_alpha_beta`


.. c:function:: void get_ao_tc_sym_two_e_pot(void)


    File : :file:`map_integrals_eff_pot.irp.f`

    .. code:: fortran

        double precision function get_ao_tc_sym_two_e_pot(i, j, k, l, map) result(result)


    Gets one |AO| two-electron integral from the |AO| map

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`ao_tc_sym_two_e_pot_cache`
       * :c:data:`ao_tc_sym_two_e_pot_cache_min`
       * :c:data:`ao_tc_sym_two_e_pot_in_map`

    Calls:

    .. hlist::
       :columns: 3

       * :c:func:`map_get`
       * :c:func:`two_e_integrals_index`


.. c:function:: void get_ao_tc_sym_two_e_pot_map_size(void)


    File : :file:`map_integrals_eff_pot.irp.f`

    .. code:: fortran

        function get_ao_tc_sym_two_e_pot_map_size()


    Returns the number of elements in the |AO| map

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`ao_tc_sym_two_e_pot_map`


.. c:function:: void get_cxcycz_j1(void)


    File : :file:`two_e_1bgauss_j1.irp.f`

    .. code:: fortran

        subroutine get_cxcycz_j1( dim1, cx, cy, cz                                  &
                                , P1_center, P1_new, pp1, fact_p1, p1_inv, iorder_p &
                                , Q1_center, Q1_new, qq1, fact_q1, q1_inv, iorder_q )



    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`env_expo`
       * :c:data:`nucl_coord`
       * :c:data:`nucl_num`

    Called by:

    .. hlist::
       :columns: 3

       * :c:func:`env_gauss_2e_j1`
       * :c:func:`env_gauss_2e_j1_schwartz`

    Calls:

    .. hlist::
       :columns: 3

       * :c:func:`gaussian_product`
       * :c:func:`pol_modif_center`


.. c:function:: void get_cxcycz_j2(void)


    File : :file:`two_e_1bgauss_j2.irp.f`

    .. code:: fortran

        subroutine get_cxcycz_j2( dim1, cx, cy, cz                                  &
                                , P1_center, P1_new, pp1, fact_p1, p1_inv, iorder_p &
                                , Q1_center, Q1_new, qq1, fact_q1, q1_inv, iorder_q )



    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`env_expo`
       * :c:data:`nucl_coord`
       * :c:data:`nucl_num`

    Called by:

    .. hlist::
       :columns: 3

       * :c:func:`env_gauss_2e_j2`
       * :c:func:`env_gauss_2e_j2_schwartz`

    Calls:

    .. hlist::
       :columns: 3

       * :c:func:`gaussian_product`
       * :c:func:`pol_modif_center`


.. c:function:: void get_d0_new(void)


    File : :file:`get_d0_good.irp.f`

    .. code:: fortran

        subroutine get_d0_new(gen, phasemask, bannedOrb, banned, mat_l, mat_r, mask, h, p, sp, coefs)



    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`mo_bi_ortho_tc_two_e`
       * :c:data:`mo_num`
       * :c:data:`n_int`
       * :c:data:`n_states`

    Calls:

    .. hlist::
       :columns: 3

       * :c:func:`apply_particles`
       * :c:func:`htilde_mu_mat_opt_bi_ortho_no_3e`


.. c:function:: void get_d0_transp(void)


    File : :file:`get_d0_transp.irp.f`

    .. code:: fortran

        subroutine get_d0_transp(gen, phasemask, bannedOrb, banned, mat_l, mat_r, mask, h, p, sp, coefs)



    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`mo_bi_ortho_tc_two_e`
       * :c:data:`mo_bi_ortho_tc_two_e_transp`
       * :c:data:`mo_num`
       * :c:data:`n_int`
       * :c:data:`n_states`

    Calls:

    .. hlist::
       :columns: 3

       * :c:func:`apply_particles`
       * :c:func:`htilde_mu_mat_opt_bi_ortho_no_3e_both`


.. c:function:: void get_d1_new(void)


    File : :file:`get_d1_good.irp.f`

    .. code:: fortran

        subroutine get_d1_new(gen, phasemask, bannedOrb, banned, mat_l, mat_r, mask, h, p, sp, coefs)



    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`mo_bi_ortho_tc_two_e`
       * :c:data:`mo_num`
       * :c:data:`n_int`
       * :c:data:`n_states`

    Calls:

    .. hlist::
       :columns: 3

       * :c:func:`apply_particles`
       * :c:func:`htilde_mu_mat_opt_bi_ortho_no_3e`


.. c:function:: void get_d1_transp(void)


    File : :file:`get_d1_transp.irp.f`

    .. code:: fortran

        subroutine get_d1_transp(gen, phasemask, bannedOrb, banned, mat_l, mat_r, mask, h, p, sp, coefs)



    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`mo_bi_ortho_tc_two_e`
       * :c:data:`mo_bi_ortho_tc_two_e_transp`
       * :c:data:`mo_num`
       * :c:data:`n_int`
       * :c:data:`n_states`

    Calls:

    .. hlist::
       :columns: 3

       * :c:func:`apply_particles`
       * :c:func:`htilde_mu_mat_opt_bi_ortho_no_3e_both`


.. c:function:: void get_d2_new(void)


    File : :file:`get_d2_good.irp.f`

    .. code:: fortran

        subroutine get_d2_new(gen, phasemask, bannedOrb, banned, mat_l, mat_r, mask, h, p, sp, coefs)



    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`mo_bi_ortho_tc_two_e`
       * :c:data:`mo_num`
       * :c:data:`n_int`
       * :c:data:`n_states`


.. c:function:: void get_d2_new_transp(void)


    File : :file:`get_d2_transp.irp.f`

    .. code:: fortran

        subroutine get_d2_new_transp(gen, phasemask, bannedOrb, banned, mat_l, mat_r, mask, h, p, sp, coefs)



    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`mo_bi_ortho_tc_two_e`
       * :c:data:`mo_bi_ortho_tc_two_e_transp`
       * :c:data:`mo_num`
       * :c:data:`n_int`
       * :c:data:`n_states`


.. c:function:: void get_d_da_j_bump(void)


    File : :file:`j_bump.irp.f`

    .. code:: fortran

        subroutine get_d_da_j_bump(x,a,d_da)


    Derivative with respect by to the parameter "a" of the Jastrow with a bump

    j(x,a) = 1/2 * (x-a)* exp[-(x/(a*sqrt(pi)))^2]

    d/da j(x,a) = - 1/(pi*a^3) * exp[-(x/(a*sqrt(pi)))^2] * (-2 x^3 + 2 a x^2 + pi a^x3)


.. c:function:: void get_deriv_mu_j12(void)


    File : :file:`jast_deriv_utils.irp.f`

    .. code:: fortran

        subroutine get_deriv_mu_j12(x,mu,d_d_mu)


    d/dmu j(mu,r12)

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`j2e_type`

    Called by:

    .. hlist::
       :columns: 3

       * :c:func:`deb_deriv_mu`
       * :c:func:`grad_j_sum_mu_of_r`


.. c:function:: void get_deriv_r12_j12(void)


    File : :file:`jast_deriv_utils.irp.f`

    .. code:: fortran

        subroutine get_deriv_r12_j12(x,mu,d_dx_j)


    d/dr12 j(mu,r12)

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`j2e_type`

    Called by:

    .. hlist::
       :columns: 3

       * :c:func:`grad1_j12_mu`
       * :c:func:`grad_j_sum_mu_of_r`


.. c:function:: void get_f_mf_ab(void)


    File : :file:`mu_of_r_mean_field.irp.f`

    .. code:: fortran

        subroutine get_f_mf_ab(r,f_mf_ab,two_bod_dens, dm_a, dm_b)



    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`elec_alpha_num`
       * :c:data:`elec_beta_num`
       * :c:data:`mo_num`
       * :c:data:`two_e_int_mf`

    Called by:

    .. hlist::
       :columns: 3

       * :c:func:`mu_of_r_mean_field`
       * :c:func:`mu_of_r_mean_field_tc`
       * :c:func:`test_grad_f_mean_field`

    Calls:

    .. hlist::
       :columns: 3

       * :c:func:`give_all_mos_at_r`


.. c:function:: void get_grad1_u12_2e_r1_seq(void)


    File : :file:`jast_deriv_utils_vect.irp.f`

    .. code:: fortran

        subroutine get_grad1_u12_2e_r1_seq(ipoint, n_grid2, resx, resy, resz)



    grad_1 u_2e(r1,r2)

    we use grid for r1 and extra_grid for r2


    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`env_type`
       * :c:data:`final_grid_points`
       * :c:data:`final_grid_points_extra`
       * :c:data:`j1e_type`
       * :c:data:`j2e_type`
       * :c:data:`mu_erf`
       * :c:data:`n_points_extra_final_grid`
       * :c:data:`nu_erf`

    Called by:

    .. hlist::
       :columns: 3

       * :c:data:`int2_grad1_u2e_ao`

    Calls:

    .. hlist::
       :columns: 3

       * :c:func:`env_nucl_r1_seq`
       * :c:func:`grad1_env_nucl`
       * :c:func:`grad1_j12_r1_seq`
       * :c:func:`grad1_jmu_r1_seq`
       * :c:func:`j12_r1_seq`
       * :c:func:`jmu_r1_seq`


.. c:function:: void get_grad1_u12_withsq_qmckl_block(void)


    File : :file:`jast_deriv_utils_vect.irp.f`

    .. code:: fortran

        subroutine get_grad1_u12_withsq_qmckl_block(ipoint_first, n_grid1, n_grid2, resx, resy, resz, res)


    QMCkl gradient for a contiguous block of r1 grid points.
    The shared QMCkl context is updated once, outside OpenMP regions.

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`elec_num`
       * :c:data:`final_grid_points`
       * :c:data:`final_grid_points_extra`
       * :c:data:`qmckl_ctx_jastrow`

    Called by:

    .. hlist::
       :columns: 3

       * :c:data:`int2_grad1_u12_ao_num`


.. c:function:: void get_grad1_u12_withsq_r1_seq(void)


    File : :file:`jast_deriv_utils_vect.irp.f`

    .. code:: fortran

        subroutine get_grad1_u12_withsq_r1_seq(ipoint, n_grid2, resx, resy, resz, res)



    grad_1 u(r1,r2)

    we use grid for r1 and extra_grid for r2


    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`a_boys`
       * :c:data:`elec_num`
       * :c:data:`env_type`
       * :c:data:`final_grid_points`
       * :c:data:`final_grid_points_extra`
       * :c:data:`j1e_gradx`
       * :c:data:`j1e_gradx`
       * :c:data:`j1e_gradx`
       * :c:data:`j1e_type`
       * :c:data:`j2e_type`
       * :c:data:`jbh_ee`
       * :c:data:`jbh_ee`
       * :c:data:`jbh_ee`
       * :c:data:`jbh_ee`
       * :c:data:`jbh_ee`
       * :c:data:`jbh_ee`
       * :c:data:`jbh_size`
       * :c:data:`mu_erf`
       * :c:data:`n_points_extra_final_grid`
       * :c:data:`nu_erf`

    Called by:

    .. hlist::
       :columns: 3

       * :c:data:`int2_grad1_u12_ao_num`
       * :c:func:`test_grad1_u12_withsq_num`

    Calls:

    .. hlist::
       :columns: 3

       * :c:func:`env_nucl_r1_seq`
       * :c:func:`grad1_env_nucl`
       * :c:func:`grad1_j12_r1_seq`
       * :c:func:`grad1_jmu_r1_seq`
       * :c:func:`j12_r1_seq`
       * :c:func:`jmu_r1_seq`


.. c:function:: void get_grad_f_mf_ab(void)


    File : :file:`mu_of_r_mean_field.irp.f`

    .. code:: fortran

        subroutine get_grad_f_mf_ab(r,grad_f_mf_ab, grad_two_bod_dens,f_mf_ab,two_bod_dens, dm_a, dm_b,grad_dm_a, grad_dm_b)


    gradient of mu(r) mean field, together with the gradient of the one- and two-body HF density.

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`elec_alpha_num`
       * :c:data:`elec_beta_num`
       * :c:data:`mo_num`
       * :c:data:`two_e_int_mf`

    Called by:

    .. hlist::
       :columns: 3

       * :c:func:`grad_mu_of_r_mean_field`
       * :c:func:`test_grad_f_mean_field`

    Calls:

    .. hlist::
       :columns: 3

       * :c:func:`give_all_mos_and_grad_at_r`


.. c:function:: void get_grad_j_bump(void)


    File : :file:`j_bump.irp.f`

    .. code:: fortran

        subroutine get_grad_j_bump(x,a,grad)


    gradient of the Jastrow with a bump

    j(x,a) = 1/2 * (x-a)* exp[-(x/(a*sqrt(pi)))^2]

    d/dx j(x,a) = 1/(2 pi a^2) * exp[-(x/(a*sqrt(pi)))^2] * (pi a^2 + 2 a x - 2x^2)

    Called by:

    .. hlist::
       :columns: 3

       * :c:func:`get_grad_j_bump_mu_of_r`


.. c:function:: void get_grad_j_bump_mu_of_r(void)


    File : :file:`j_bump.irp.f`

    .. code:: fortran

        subroutine get_grad_j_bump_mu_of_r(r1,r2,grad_j_bump)


    d/dx1 j(x,a(r1,r2)) where j(x,a) is the Jastrow with a bump

    j(x,a) = 1/2 * (x-a)* exp[-(x/(a*sqrt(pi)))^2]

    a(r1,r2) = [rho(r1) a(r1) + rho(r2) a(r2)]/[rho(r1) + rho(r2)]

    d/dx1 j(x,a) = d/dx1 j(x,a(r1,r2))

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`a_boys`

    Called by:

    .. hlist::
       :columns: 3

       * :c:func:`grad1_j12_mu`
       * :c:func:`grad1_j12_r1_seq`

    Calls:

    .. hlist::
       :columns: 3

       * :c:func:`get_grad_j_bump`


.. c:function:: void get_grad_r1_jastrow_psi(void)


    File : :file:`jastrow_psi.irp.f`

    .. code:: fortran

        subroutine get_grad_r1_jastrow_psi(r1,r2,grad_j_psi_r1,jast)



    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`a_boys`
       * :c:data:`c_ij_ab_jastrow`
       * :c:data:`elec_alpha_num`
       * :c:data:`elec_beta_num`
       * :c:data:`log_jpsi`
       * :c:data:`mo_num`

    Called by:

    .. hlist::
       :columns: 3

       * :c:func:`grad1_j12_r1_seq`
       * :c:func:`routine_deb_j_psi`

    Calls:

    .. hlist::
       :columns: 3

       * :c:func:`denom_jpsi`
       * :c:func:`give_all_mos_and_grad_at_r`
       * :c:func:`numerator_psi`


.. c:function:: void get_h_tc_s2_l0_r0(void)


    File : :file:`h_tc_s2_u0.irp.f`

    .. code:: fortran

        subroutine get_H_tc_s2_l0_r0(l_0, r_0, N_st, sze, energies, s2)


    Computes $e_0 = \langle l_0 | H | r_0\rangle$.

    Computes $s_0 = \langle l_0 | S^2 | r_0\rangle$.

    Assumes that the determinants are in psi_det

    istart, iend, ishift, istep split the work between the OpenMP threads.

    Calls:

    .. hlist::
       :columns: 3

       * :c:func:`h_tc_s2_u_0_opt`


.. c:function:: void get_j1e_coef_fit_ao(void)


    File : :file:`jast_1e_utils.irp.f`

    .. code:: fortran

        subroutine get_j1e_coef_fit_ao(dim_fit, coef_fit)



    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`ao_num`
       * :c:data:`ao_overlap`
       * :c:data:`aos_in_r_array_transp`
       * :c:data:`elec_alpha_num`
       * :c:data:`elec_beta_num`
       * :c:data:`elec_num`
       * :c:data:`final_grid_points`
       * :c:data:`int2_u2e_ao`
       * :c:data:`j1e_type`
       * :c:data:`mo_coef`
       * :c:data:`n_points_final_grid`

    Called by:

    .. hlist::
       :columns: 3

       * :c:func:`test_j1e_fit_ao`

    Calls:

    .. hlist::
       :columns: 3

       * :c:func:`dgemm`
       * :c:func:`dgemv`
       * :c:func:`get_inverse`
       * :c:func:`wall_time`


.. c:function:: void get_j1e_coef_fit_ao2(void)


    File : :file:`jast_1e_utils.irp.f`

    .. code:: fortran

        subroutine get_j1e_coef_fit_ao2(dim_fit, coef_fit)



    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`ao_num`
       * :c:data:`aos_in_r_array_transp`
       * :c:data:`elec_alpha_num`
       * :c:data:`elec_beta_num`
       * :c:data:`elec_num`
       * :c:data:`final_grid_points`
       * :c:data:`int2_u2e_ao`
       * :c:data:`j1e_type`
       * :c:data:`mo_coef`
       * :c:data:`n_points_final_grid`

    Called by:

    .. hlist::
       :columns: 3

       * :c:data:`j1e_gradx`
       * :c:func:`print_j1ecoef`

    Calls:

    .. hlist::
       :columns: 3

       * :c:func:`dgemm`
       * :c:func:`dgemv`
       * :c:func:`dgesvd`
       * :c:func:`wall_time`


.. c:function:: void get_j1e_coef_fit_ao3(void)


    File : :file:`jast_1e_utils.irp.f`

    .. code:: fortran

        subroutine get_j1e_coef_fit_ao3(dim_fit, coef_fit)



    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`ao_num`
       * :c:data:`ao_overlap`
       * :c:data:`aos_in_r_array_transp`
       * :c:data:`elec_alpha_num`
       * :c:data:`elec_beta_num`
       * :c:data:`elec_num`
       * :c:data:`final_grid_points`
       * :c:data:`int2_grad1_u2e_ao`
       * :c:data:`j1e_type`
       * :c:data:`mo_coef`
       * :c:data:`n_points_final_grid`

    Calls:

    .. hlist::
       :columns: 3

       * :c:func:`dgemm`
       * :c:func:`dgemv`
       * :c:func:`get_inverse`
       * :c:func:`wall_time`


.. c:function:: void get_j_sum_mu_of_r(void)


    File : :file:`jast_deriv_mu_of_r.irp.f`

    .. code:: fortran

        subroutine get_j_sum_mu_of_r(r1,r2,jast)



    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`a_boys`
       * :c:data:`murho_type`
       * :c:data:`nu_erf`

    Called by:

    .. hlist::
       :columns: 3

       * :c:func:`j12_r1_seq`
       * :c:func:`routine_test_mu_of_r_tot`

    Calls:

    .. hlist::
       :columns: 3

       * :c:func:`grad_mu_of_r_mean_field`


.. c:function:: void get_many_ao_tc_sym_two_e_pot(void)


    File : :file:`map_integrals_eff_pot.irp.f`

    .. code:: fortran

        subroutine get_many_ao_tc_sym_two_e_pot(j,k,l,sze,out_val)


    Gets multiple |AO| two-electron integral from the |AO| map .
    All i are retrieved for j,k,l fixed.

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`ao_integrals_threshold`
       * :c:data:`ao_tc_sym_two_e_pot_in_map`
       * :c:data:`ao_tc_sym_two_e_pot_map`


.. c:function:: void get_many_ao_tc_sym_two_e_pot_non_zero(void)


    File : :file:`map_integrals_eff_pot.irp.f`

    .. code:: fortran

        subroutine get_many_ao_tc_sym_two_e_pot_non_zero(j,k,l,sze,out_val,out_val_index,non_zero_int)


    Gets multiple |AO| two-electron integrals from the |AO| map .
    All non-zero i are retrieved for j,k,l fixed.

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`ao_integrals_threshold`
       * :c:data:`ao_tc_sym_two_e_pot_in_map`
       * :c:data:`ao_tc_sym_two_e_pot_map`

    Calls:

    .. hlist::
       :columns: 3

       * :c:func:`map_get`
       * :c:func:`two_e_integrals_index`


.. c:function:: void get_phase_bi(void)


    File : :file:`get_d.irp.f`

    .. code:: fortran

        double precision function get_phase_bi(phasemask, s1, s2, h1, p1, h2, p2, Nint)




.. c:function:: void get_single_excitation_from_fock_tc(void)


    File : :file:`slater_tc_opt_single.irp.f`

    .. code:: fortran

        subroutine get_single_excitation_from_fock_tc(Nint, key_i, key_j, h, p, spin, phase, hmono, htwoe, hthree, htot)



    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`elec_num`
       * :c:data:`fock_op_2_e_tc_closed_shell`
       * :c:data:`mo_bi_ortho_tc_one_e`
       * :c:data:`mo_num`
       * :c:data:`ref_closed_shell_bitmask`
       * :c:data:`tc_2e_3idx_coulomb_integrals`
       * :c:data:`three_body_h_tc`
       * :c:data:`three_e_4_idx_term`

    Called by:

    .. hlist::
       :columns: 3

       * :c:func:`single_htilde_mu_mat_fock_bi_ortho`

    Calls:

    .. hlist::
       :columns: 3

       * :c:func:`bitstring_to_list_ab`
       * :c:func:`three_comp_fock_elem`


.. c:function:: void get_single_excitation_from_fock_tc_no_3e(void)


    File : :file:`slater_tc_opt_single.irp.f`

    .. code:: fortran

        subroutine get_single_excitation_from_fock_tc_no_3e(Nint, key_i, key_j, h, p, spin, phase, hmono, htwoe, htot)



    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`fock_op_2_e_tc_closed_shell`
       * :c:data:`mo_bi_ortho_tc_one_e`
       * :c:data:`mo_num`
       * :c:data:`ref_closed_shell_bitmask`
       * :c:data:`tc_2e_3idx_coulomb_integrals`

    Called by:

    .. hlist::
       :columns: 3

       * :c:func:`single_htilde_mu_mat_fock_bi_ortho_no_3e`

    Calls:

    .. hlist::
       :columns: 3

       * :c:func:`bitstring_to_list_ab`


.. c:function:: void get_single_excitation_from_fock_tc_no_3e_both(void)


    File : :file:`slater_tc_opt_single.irp.f`

    .. code:: fortran

        subroutine get_single_excitation_from_fock_tc_no_3e_both(Nint, key_i, key_j, h, p, spin, phase, hji,hij)



    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`fock_op_2_e_tc_closed_shell`
       * :c:data:`mo_bi_ortho_tc_one_e`
       * :c:data:`mo_num`
       * :c:data:`ref_closed_shell_bitmask`
       * :c:data:`tc_2e_3idx_coulomb_integrals`
       * :c:data:`tc_2e_3idx_coulomb_integrals_transp`

    Called by:

    .. hlist::
       :columns: 3

       * :c:func:`single_htilde_mu_mat_fock_bi_ortho_no_3e_both`

    Calls:

    .. hlist::
       :columns: 3

       * :c:func:`bitstring_to_list_ab`


.. c:function:: void get_u12_2e_r1_seq(void)


    File : :file:`jast_deriv_utils_vect.irp.f`

    .. code:: fortran

        subroutine get_u12_2e_r1_seq(ipoint, n_grid2, res)



    u_2e(r1,r2)

    we use grid for r1 and extra_grid for r2


    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`env_type`
       * :c:data:`final_grid_points`
       * :c:data:`final_grid_points_extra`
       * :c:data:`j1e_type`
       * :c:data:`j2e_type`
       * :c:data:`mu_erf`
       * :c:data:`n_points_extra_final_grid`
       * :c:data:`nu_erf`

    Called by:

    .. hlist::
       :columns: 3

       * :c:data:`int2_u2e_ao`

    Calls:

    .. hlist::
       :columns: 3

       * :c:func:`env_nucl_r1_seq`
       * :c:func:`j12_r1_seq`
       * :c:func:`jmu_r1_seq`


.. c:function:: void give_all_perm_for_three_e(void)


    File : :file:`symmetrized_3_e_int.irp.f`

    .. code:: fortran

        subroutine give_all_perm_for_three_e(n,l,k,m,j,i,idx_list,phase)


    returns all the list of permutting indices for the antimmetrization of

    (k^dagger l^dagger n^dagger m j i)  <nlk|L|mji>   when all indices have the same spins

    idx_list(:,i) == list of the 6 indices corresponding the permutation "i"

    phase(i) == phase of the permutation "i"

    there are in total 6 permutations with different indices


.. c:function:: void give_contrib_for_aaaa(void)


    File : :file:`slater_tc_opt_double.irp.f`

    .. code:: fortran

        subroutine give_contrib_for_aaaa(h1,h2,p1,p2,occ,Ne,contrib)


    gives the contribution for a double excitation (h1,p1)_alpha (h2,p2)_alpha

    on top of a determinant whose occupied orbitals is in (occ, Ne)

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`n_int`
       * :c:data:`three_e_5_idx_direct_bi_ort`
       * :c:data:`three_e_double_parrallel_spin_prov`

    Called by:

    .. hlist::
       :columns: 3

       * :c:data:`eff_2_e_from_3_e_aa`


.. c:function:: void give_contrib_for_abab(void)


    File : :file:`slater_tc_opt_double.irp.f`

    .. code:: fortran

        subroutine give_contrib_for_abab(h1,h2,p1,p2,occ,Ne,contrib)


    gives the contribution for a double excitation (h1,p1)_alpha (h2,p2)_beta

    on top of a determinant whose occupied orbitals is in (occ, Ne)

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`n_int`
       * :c:data:`three_e_5_idx_direct_bi_ort`

    Called by:

    .. hlist::
       :columns: 3

       * :c:data:`eff_2_e_from_3_e_ab`


.. c:function:: void give_contrib_for_bbbb(void)


    File : :file:`slater_tc_opt_double.irp.f`

    .. code:: fortran

        subroutine give_contrib_for_bbbb(h1,h2,p1,p2,occ,Ne,contrib)


    gives the contribution for a double excitation (h1,p1)_beta (h2,p2)_beta

    on top of a determinant whose occupied orbitals is in (occ, Ne)

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`n_int`
       * :c:data:`three_e_5_idx_direct_bi_ort`
       * :c:data:`three_e_double_parrallel_spin_prov`

    Called by:

    .. hlist::
       :columns: 3

       * :c:data:`eff_2_e_from_3_e_bb`


.. c:function:: void give_integrals_3_body(void)


    File : :file:`mu_j_ints_usual_mos.irp.f`

    .. code:: fortran

        subroutine give_integrals_3_body(i,j,m,k,l,n,integral)


    <ijm|L|kln>

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`final_grid_points`
       * :c:data:`mos_in_r_array_transp`
       * :c:data:`n_points_final_grid`
       * :c:data:`x_w_ij_erf_rk`


.. c:function:: void give_integrals_3_body_bi_ort(void)


    File : :file:`three_body_ints_bi_ort.irp.f`

    .. code:: fortran

        subroutine give_integrals_3_body_bi_ort(n, l, k, m, j, i, integral)



    < n l k | L | m j i > with a BI-ORTHONORMAL MOLECULAR ORBITALS

    /!\ L is defined without the 1/6 factor


    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`final_grid_points`
       * :c:data:`int2_grad1_u12_bimo_t`
       * :c:data:`mo_l_coef`
       * :c:data:`mo_r_coef`
       * :c:data:`mos_l_in_r_array_transp`
       * :c:data:`n_points_final_grid`

    Called by:

    .. hlist::
       :columns: 3

       * :c:func:`contrib_3e_soo`
       * :c:func:`contrib_3e_sos`
       * :c:func:`contrib_3e_sss`
       * :c:func:`direct_sym_3_e_int`
       * :c:data:`fock_a_tmp1_bi_ortho`
       * :c:data:`fock_b_tmp1_bi_ortho`
       * :c:data:`fock_cs_3e_bi_orth`
       * :c:data:`nol_0e_v0`
       * :c:data:`nol_1e_v0`
       * :c:data:`nol_2e_v0`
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
       * :c:data:`three_e_5_idx_direct_bi_ort_old`
       * :c:data:`three_e_5_idx_exch12_bi_ort_old`
       * :c:data:`three_e_5_idx_exch13_bi_ort_old`
       * :c:data:`three_e_5_idx_exch23_bi_ort_old`


.. c:function:: void give_integrals_3_body_bi_ort_ao(void)


    File : :file:`three_body_ints_bi_ort.irp.f`

    .. code:: fortran

        subroutine give_integrals_3_body_bi_ort_ao(n, l, k, m, j, i, integral)



    < n l k | L | m j i > with a BI-ORTHONORMAL ATOMIC ORBITALS

    /!\ L is defined without the 1/6 factor


    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`aos_in_r_array_transp`
       * :c:data:`final_grid_points`
       * :c:data:`int2_grad1_u12_ao_t`
       * :c:data:`n_points_final_grid`


.. c:function:: void give_integrals_3_body_bi_ort_old(void)


    File : :file:`three_body_ints_bi_ort.irp.f`

    .. code:: fortran

        subroutine give_integrals_3_body_bi_ort_old(n, l, k, m, j, i, integral)



    < n l k | L | m j i > with a BI-ORTHONORMAL MOLECULAR ORBITALS

    /!\ L is defined without the 1/6 factor


    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`final_grid_points`
       * :c:data:`int2_grad1_u12_bimo_transp`
       * :c:data:`mos_l_in_r_array_transp`
       * :c:data:`n_points_final_grid`


.. c:function:: void give_integrals_3_body_bi_ort_spin(void)


    File : :file:`three_body_ints_bi_ort.irp.f`

    .. code:: fortran

        subroutine give_integrals_3_body_bi_ort_spin( n, sigma_n, l, sigma_l, k, sigma_k &
                                                    , m, sigma_m, j, sigma_j, i, sigma_i &
                                                    , integral)



    < n l k | L | m j i > with a BI-ORTHONORMAL SPIN-ORBITALS

    /!\ L is defined without the 1/6 factor


    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`final_grid_points`
       * :c:data:`int2_grad1_u12_bimo_t`
       * :c:data:`mo_l_coef`
       * :c:data:`mo_r_coef`
       * :c:data:`mos_l_in_r_array_transp`
       * :c:data:`n_points_final_grid`

    Called by:

    .. hlist::
       :columns: 3

       * :c:data:`nol_0e_naive`
       * :c:data:`nol_1e_naive`
       * :c:data:`nol_2e_naive`


.. c:function:: void grad1_aos_ik_grad1_esquare(void)


    File : :file:`test_non_h_ints.irp.f`

    .. code:: fortran

        subroutine grad1_aos_ik_grad1_esquare(i, k, r1, grad)



    Called by:

    .. hlist::
       :columns: 3

       * :c:func:`i_grade_gradu_naive3`

    Calls:

    .. hlist::
       :columns: 3

       * :c:func:`aos_ik_grad1_esquare`


.. c:function:: void grad1_env_nucl(void)


    File : :file:`jast_deriv_utils.irp.f`

    .. code:: fortran

        subroutine grad1_env_nucl(r, grad)



    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`env_expo`
       * :c:data:`env_type`
       * :c:data:`list_env1s`
       * :c:data:`list_env1s_size`
       * :c:data:`nucl_coord`
       * :c:data:`nucl_num`

    Called by:

    .. hlist::
       :columns: 3

       * :c:func:`get_grad1_u12_2e_r1_seq`
       * :c:func:`get_grad1_u12_withsq_r1_seq`
       * :c:data:`grad1_u12_num`
       * :c:func:`i_grade_gradu_naive1`


.. c:function:: void grad1_env_nucl_square_num(void)


    File : :file:`jast_deriv_utils.irp.f`

    .. code:: fortran

        subroutine grad1_env_nucl_square_num(r1, grad)



    Called by:

    .. hlist::
       :columns: 3

       * :c:func:`aos_ik_grad1_esquare`
       * :c:func:`i_grade_gradu_naive2`


.. c:function:: void grad1_j12_mu(void)


    File : :file:`jast_deriv_utils.irp.f`

    .. code:: fortran

        subroutine grad1_j12_mu(r1, r2, grad)



     gradient of j(mu(r1,r2),r12) form of jastrow.

    if mu(r1,r2) = cst --->

     d/dx1 j(mu,r12) = 0.5 * (1 - erf(mu *r12))/r12 * (x1 - x2)

    if mu(r1,r2) /= cst --->

    d/dx1 j(mu(r1,r2),r12) = exp(-(mu(r1,r2)*r12)**2) /(2 *sqrt(pi) * mu(r1,r2)**2 ) d/dx1 mu(r1,r2)
                           + 0.5 * (1 - erf(mu(r1,r2) *r12))/r12 * (x1 - x2)


    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`j2e_type`
       * :c:data:`mu_erf`

    Called by:

    .. hlist::
       :columns: 3

       * :c:func:`grad1_jmu_modif_num`
       * :c:data:`grad1_u12_num`
       * :c:func:`i_grade_gradu_naive1`
       * :c:func:`num_grad12_j12`
       * :c:func:`num_u12_grad1_u12_env_grad1_env`
       * :c:func:`num_u12sq_envsq`
       * :c:func:`test_fit_ugradu`

    Calls:

    .. hlist::
       :columns: 3

       * :c:func:`get_deriv_r12_j12`
       * :c:func:`get_grad_j_bump_mu_of_r`
       * :c:func:`grad_j_sum_mu_of_r`


.. c:function:: void grad1_j12_mu_square_num(void)


    File : :file:`jast_deriv_utils.irp.f`

    .. code:: fortran

        subroutine grad1_j12_mu_square_num(r1, r2, grad)



    Called by:

    .. hlist::
       :columns: 3

       * :c:func:`i_grade_gradu_naive2`


.. c:function:: void grad1_j12_r1_seq(void)


    File : :file:`jast_deriv_utils_vect.irp.f`

    .. code:: fortran

        subroutine grad1_j12_r1_seq(r1, n_grid2, gradx, grady, gradz)



    d/dx1 j_2e(1,2)
    d/dy1 j_2e(1,2)
    d/dz1 j_2e(1,2)


    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`a_boys`
       * :c:data:`final_grid_points_extra`
       * :c:data:`j2e_type`
       * :c:data:`jbh_ee`
       * :c:data:`jbh_size`
       * :c:data:`mu_erf`
       * :c:data:`n_points_extra_final_grid`
       * :c:data:`nucl_coord`
       * :c:data:`nucl_num`

    Called by:

    .. hlist::
       :columns: 3

       * :c:func:`get_grad1_u12_2e_r1_seq`
       * :c:func:`get_grad1_u12_withsq_r1_seq`

    Calls:

    .. hlist::
       :columns: 3

       * :c:func:`get_grad_j_bump_mu_of_r`
       * :c:func:`get_grad_r1_jastrow_psi`
       * :c:func:`grad_j_sum_mu_of_r`
       * :c:func:`jbh_elem_fct_grad`


.. c:function:: void grad1_jmu_modif_num(void)


    File : :file:`j12_nucl_utils.irp.f`

    .. code:: fortran

        subroutine grad1_jmu_modif_num(r1, r2, grad)



    Called by:

    .. hlist::
       :columns: 3

       * :c:func:`num_int2_grad1_u12_ao`

    Calls:

    .. hlist::
       :columns: 3

       * :c:func:`grad1_j12_mu`


.. c:function:: void grad1_jmu_r1_seq(void)


    File : :file:`jast_deriv_utils_vect.irp.f`

    .. code:: fortran

        subroutine grad1_jmu_r1_seq(mu, r1, n_grid2, gradx, grady, gradz)



    d/dx1 jmu(r12) = 0.5 * [(1 - erf(mu * r12)) / r12] * (x1 - x2)
    d/dy1 jmu(r12) = 0.5 * [(1 - erf(mu * r12)) / r12] * (y1 - y2)
    d/dz1 jmu(r12) = 0.5 * [(1 - erf(mu * r12)) / r12] * (z1 - z2)


    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`final_grid_points_extra`
       * :c:data:`n_points_extra_final_grid`

    Called by:

    .. hlist::
       :columns: 3

       * :c:func:`get_grad1_u12_2e_r1_seq`
       * :c:func:`get_grad1_u12_withsq_r1_seq`


.. c:function:: void grad1_x_j12_mu_num(void)


    File : :file:`j12_nucl_utils.irp.f`

    .. code:: fortran

        double precision function grad1_x_j12_mu_num(r1, r2)




.. c:function:: void grad1_x_jmu_modif(void)


    File : :file:`j12_nucl_utils.irp.f`

    .. code:: fortran

        double precision function grad1_x_jmu_modif(r1, r2)




.. c:function:: void grad1_y_j12_mu_num(void)


    File : :file:`j12_nucl_utils.irp.f`

    .. code:: fortran

        double precision function grad1_y_j12_mu_num(r1, r2)




.. c:function:: void grad1_y_jmu_modif(void)


    File : :file:`j12_nucl_utils.irp.f`

    .. code:: fortran

        double precision function grad1_y_jmu_modif(r1, r2)




.. c:function:: void grad1_z_j12_mu_num(void)


    File : :file:`j12_nucl_utils.irp.f`

    .. code:: fortran

        double precision function grad1_z_j12_mu_num(r1, r2)




.. c:function:: void grad1_z_jmu_modif(void)


    File : :file:`j12_nucl_utils.irp.f`

    .. code:: fortran

        double precision function grad1_z_jmu_modif(r1, r2)




.. c:function:: void grad_j12_mu_input(void)


    File : :file:`jast_deriv_mu_of_r.irp.f`

    .. code:: fortran

        subroutine grad_j12_mu_input(r1, r2, mu, grad_jmu,r12)


    grad_jmu = d/dx1 j(mu,r12) assuming mu=cst(r1)

             = 0.5/r_12 * (x_1 - x_2) * [1 - erf(mu*r12)]

    Called by:

    .. hlist::
       :columns: 3

       * :c:func:`grad_j_sum_mu_of_r`


.. c:function:: void grad_j_mu_of_r_1(void)


    File : :file:`jast_deriv_mu_of_r.irp.f`

    .. code:: fortran

        subroutine grad_j_mu_of_r_1(r1,r2,jast, grad_jast, dm_r1, grad_dm_r1)


    grad_r1 of j(mu(r1),r12)


    d/dx1 j(mu(r1),r12) = exp(-(mu(r1)*r12)**2) /(2 *sqrt(pi) * mu(r1)**2 ) d/dx1 mu(r1)
                        + d/dx1 j(mu(r1),r12)

    with

              j(mu,r12) = 1/2 r12 (1 - erf(mu r12)) - 1/2 (sqrt(pi) * mu) e^{-(mu*r12)^2}

    and d/dx1 j(mu,r12) = 0.5 * (1 - erf(mu *r12))/r12 * (x1 - x2)

        d/d mu j(mu,r12) = e^{-(r12*mu)^2}/(2 sqrt(pi) * mu^2)

    here mu(r1) is obtained by MU MEAN FIELD

    Called by:

    .. hlist::
       :columns: 3

       * :c:func:`grad_j_sum_mu_of_r`

    Calls:

    .. hlist::
       :columns: 3

       * :c:func:`grad_mu_of_r_mean_field`


.. c:function:: void grad_j_sum_mu_of_r(void)


    File : :file:`jast_deriv_mu_of_r.irp.f`

    .. code:: fortran

        subroutine grad_j_sum_mu_of_r(r1,r2,jast,grad_jast)



    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`a_boys`
       * :c:data:`murho_type`
       * :c:data:`nu_erf`

    Called by:

    .. hlist::
       :columns: 3

       * :c:func:`grad1_j12_mu`
       * :c:func:`grad1_j12_r1_seq`
       * :c:func:`routine_test_mu_of_r_tot`

    Calls:

    .. hlist::
       :columns: 3

       * :c:func:`get_deriv_mu_j12`
       * :c:func:`get_deriv_r12_j12`
       * :c:func:`grad_j12_mu_input`
       * :c:func:`grad_j_mu_of_r_1`
       * :c:func:`grad_mu_of_r_mean_field`


.. c:function:: void grad_mu_of_r_mean_field(void)


    File : :file:`mu_of_r.irp.f`

    .. code:: fortran

        subroutine grad_mu_of_r_mean_field(r,mu_mf, dm, grad_mu_mf, grad_dm)


    returns the value and gradients of the mu(r) mean field, together with the HF density and its gradients.

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`mu_of_r_tc`

    Called by:

    .. hlist::
       :columns: 3

       * :c:func:`get_j_sum_mu_of_r`
       * :c:func:`grad_j_mu_of_r_1`
       * :c:func:`grad_j_sum_mu_of_r`
       * :c:func:`mu_r_val_and_grad`
       * :c:func:`routine_print`
       * :c:func:`routine_test_mu_of_r`
       * :c:func:`test_grad_mu_mf`

    Calls:

    .. hlist::
       :columns: 3

       * :c:func:`get_grad_f_mf_ab`


.. c:function:: void grad_phi_ao(void)


    File : :file:`xyz_grad_xyz_ao_pol.irp.f`

    .. code:: fortran

        subroutine grad_phi_ao(r,i_ao,grad_xyz_phi)



    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`ao_coef_ord_grad_transp`
       * :c:data:`ao_expo_ordered_transp`
       * :c:data:`ao_nucl`
       * :c:data:`ao_power`
       * :c:data:`ao_prim_num`
       * :c:data:`nucl_coord`

    Called by:

    .. hlist::
       :columns: 3

       * :c:func:`test_pol_xyz`


.. c:function:: void grad_x_env_nucl_num(void)


    File : :file:`j12_nucl_utils.irp.f`

    .. code:: fortran

        double precision function grad_x_env_nucl_num(r)




.. c:function:: void grad_y_env_nucl_num(void)


    File : :file:`j12_nucl_utils.irp.f`

    .. code:: fortran

        double precision function grad_y_env_nucl_num(r)




.. c:function:: void grad_z_env_nucl_num(void)


    File : :file:`j12_nucl_utils.irp.f`

    .. code:: fortran

        double precision function grad_z_env_nucl_num(r)




.. c:function:: void h_tc_dagger_u_0_opt(void)


    File : :file:`h_tc_u0.irp.f`

    .. code:: fortran

        subroutine H_tc_dagger_u_0_opt(v_0,u_0,N_st,sze)


    Computes $v_0 = H | u_0\rangle$.

    Assumes that the determinants are in psi_det

    istart, iend, ishift, istep split the work between the OpenMP threads.

    Calls:

    .. hlist::
       :columns: 3

       * :c:func:`h_tc_u_0_nstates_openmp`


.. c:function:: void h_tc_s2_dagger_u_0_opt(void)


    File : :file:`h_tc_s2_u0.irp.f`

    .. code:: fortran

        subroutine H_tc_s2_dagger_u_0_opt(v_0, s_0, u_0, N_st, sze)


    Computes $v_0 = H | u_0\rangle$.

    Assumes that the determinants are in psi_det

    istart, iend, ishift, istep split the work between the OpenMP threads.

    Called by:

    .. hlist::
       :columns: 3

       * :c:func:`h_tc_s2_dagger_u_0_with_pure_three`
       * :c:func:`h_tc_s2_dagger_u_0_with_pure_three_omp`

    Calls:

    .. hlist::
       :columns: 3

       * :c:func:`h_tc_s2_u_0_nstates_openmp`


.. c:function:: void h_tc_s2_dagger_u_0_with_pure_three(void)


    File : :file:`h_mat_triple.irp.f`

    .. code:: fortran

        subroutine H_tc_s2_dagger_u_0_with_pure_three(v_0, s_0, u_0, N_st, sze)


    Computes $v_0 = (H^TC)^dagger | u_0\rangle$ WITH PURE TRIPLE EXCITATION TERMS

    Assumes that the determinants are in psi_det

    istart, iend, ishift, istep split the work between the OpenMP threads.

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`n_det`
       * :c:data:`n_int`
       * :c:data:`psi_det`

    Calls:

    .. hlist::
       :columns: 3

       * :c:func:`get_excitation_degree`
       * :c:func:`h_tc_s2_dagger_u_0_opt`
       * :c:func:`triple_htilde_mu_mat_fock_bi_ortho`


.. c:function:: void h_tc_s2_dagger_u_0_with_pure_three_omp(void)


    File : :file:`h_mat_triple.irp.f`

    .. code:: fortran

        subroutine H_tc_s2_dagger_u_0_with_pure_three_omp(v_0, s_0, u_0, N_st, sze)


    Computes $v_0 = (H^TC)^dagger | u_0\rangle$ WITH PURE TRIPLE EXCITATION TERMS

    Assumes that the determinants are in psi_det

    istart, iend, ishift, istep split the work between the OpenMP threads.

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`n_det`
       * :c:data:`n_int`
       * :c:data:`psi_det`

    Calls:

    .. hlist::
       :columns: 3

       * :c:func:`get_excitation_degree`
       * :c:func:`h_tc_s2_dagger_u_0_opt`
       * :c:func:`triple_htilde_mu_mat_fock_bi_ortho`


.. c:function:: void h_tc_s2_u_0_nstates_openmp(void)


    File : :file:`h_tc_s2_u0.irp.f`

    .. code:: fortran

        subroutine H_tc_s2_u_0_nstates_openmp(v_0, s_0, u_0, N_st, sze, do_right)


    Computes $v_0 = H | u_0\rangle$.

    Assumes that the determinants are in psi_det

    istart, iend, ishift, istep split the work between the OpenMP threads.

    if do_right == True then you compute H_TC |Psi>, else H_TC^T |Psi>

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`n_det`
       * :c:data:`psi_bilinear_matrix_order_reverse`
       * :c:data:`psi_bilinear_matrix_values`

    Called by:

    .. hlist::
       :columns: 3

       * :c:func:`h_tc_s2_dagger_u_0_opt`
       * :c:func:`h_tc_s2_u_0_opt`

    Calls:

    .. hlist::
       :columns: 3

       * :c:func:`dset_order_big`
       * :c:func:`dtranspose`
       * :c:func:`h_tc_s2_u_0_nstates_openmp_work`


.. c:function:: void h_tc_s2_u_0_nstates_openmp_work(void)


    File : :file:`h_tc_s2_u0.irp.f`

    .. code:: fortran

        subroutine H_tc_s2_u_0_nstates_openmp_work(v_t,s_t,u_t,N_st,sze,istart,iend,ishift,istep, do_right)


    Computes $v_t = H | u_t\rangle$

    Default should be 1,N_det,0,1

    if do_right == True then you compute H_TC |Psi>, else H_TC^T |Psi>

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`n_det`
       * :c:data:`n_int`
       * :c:data:`ref_bitmask_energy`

    Called by:

    .. hlist::
       :columns: 3

       * :c:func:`h_tc_s2_u_0_nstates_openmp`

    Calls:

    .. hlist::
       :columns: 3

       * :c:func:`h_tc_s2_u_0_nstates_openmp_work_1`
       * :c:func:`h_tc_s2_u_0_nstates_openmp_work_2`
       * :c:func:`h_tc_s2_u_0_nstates_openmp_work_3`
       * :c:func:`h_tc_s2_u_0_nstates_openmp_work_4`
       * :c:func:`h_tc_s2_u_0_nstates_openmp_work_n_int`


.. c:function:: void h_tc_s2_u_0_nstates_openmp_work_1(void)


    File : :file:`h_tc_s2_u0.irp.f_template_810`

    .. code:: fortran

        subroutine H_tc_s2_u_0_nstates_openmp_work_1(v_t,s_t,u_t,N_st,sze,istart,iend,ishift,istep,do_right)


    Computes $v_t = H | u_t \rangle$ and $s_t = S^2 | u_t\rangle$

    Default should be 1,N_det,0,1

    if do_right == True then you compute H_TC |Psi>, else H_TC^T |Psi>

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
       * :c:data:`singles_beta_csc`
       * :c:data:`singles_beta_csc_idx`

    Called by:

    .. hlist::
       :columns: 3

       * :c:func:`h_tc_s2_u_0_nstates_openmp_work`

    Calls:

    .. hlist::
       :columns: 3

       * :c:func:`diag_htilde_mu_mat_fock_bi_ortho`
       * :c:func:`get_all_spin_singles`
       * :c:func:`get_all_spin_singles_and_doubles`
       * :c:func:`get_s2`
       * :c:func:`htilde_mu_mat_opt_bi_ortho_tot`


.. c:function:: void h_tc_s2_u_0_nstates_openmp_work_2(void)


    File : :file:`h_tc_s2_u0.irp.f_template_810`

    .. code:: fortran

        subroutine H_tc_s2_u_0_nstates_openmp_work_2(v_t,s_t,u_t,N_st,sze,istart,iend,ishift,istep,do_right)


    Computes $v_t = H | u_t \rangle$ and $s_t = S^2 | u_t\rangle$

    Default should be 1,N_det,0,1

    if do_right == True then you compute H_TC |Psi>, else H_TC^T |Psi>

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
       * :c:data:`singles_beta_csc`
       * :c:data:`singles_beta_csc_idx`

    Called by:

    .. hlist::
       :columns: 3

       * :c:func:`h_tc_s2_u_0_nstates_openmp_work`

    Calls:

    .. hlist::
       :columns: 3

       * :c:func:`diag_htilde_mu_mat_fock_bi_ortho`
       * :c:func:`get_all_spin_singles`
       * :c:func:`get_all_spin_singles_and_doubles`
       * :c:func:`get_s2`
       * :c:func:`htilde_mu_mat_opt_bi_ortho_tot`


.. c:function:: void h_tc_s2_u_0_nstates_openmp_work_3(void)


    File : :file:`h_tc_s2_u0.irp.f_template_810`

    .. code:: fortran

        subroutine H_tc_s2_u_0_nstates_openmp_work_3(v_t,s_t,u_t,N_st,sze,istart,iend,ishift,istep,do_right)


    Computes $v_t = H | u_t \rangle$ and $s_t = S^2 | u_t\rangle$

    Default should be 1,N_det,0,1

    if do_right == True then you compute H_TC |Psi>, else H_TC^T |Psi>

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
       * :c:data:`singles_beta_csc`
       * :c:data:`singles_beta_csc_idx`

    Called by:

    .. hlist::
       :columns: 3

       * :c:func:`h_tc_s2_u_0_nstates_openmp_work`

    Calls:

    .. hlist::
       :columns: 3

       * :c:func:`diag_htilde_mu_mat_fock_bi_ortho`
       * :c:func:`get_all_spin_singles`
       * :c:func:`get_all_spin_singles_and_doubles`
       * :c:func:`get_s2`
       * :c:func:`htilde_mu_mat_opt_bi_ortho_tot`


.. c:function:: void h_tc_s2_u_0_nstates_openmp_work_4(void)


    File : :file:`h_tc_s2_u0.irp.f_template_810`

    .. code:: fortran

        subroutine H_tc_s2_u_0_nstates_openmp_work_4(v_t,s_t,u_t,N_st,sze,istart,iend,ishift,istep,do_right)


    Computes $v_t = H | u_t \rangle$ and $s_t = S^2 | u_t\rangle$

    Default should be 1,N_det,0,1

    if do_right == True then you compute H_TC |Psi>, else H_TC^T |Psi>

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
       * :c:data:`singles_beta_csc`
       * :c:data:`singles_beta_csc_idx`

    Called by:

    .. hlist::
       :columns: 3

       * :c:func:`h_tc_s2_u_0_nstates_openmp_work`

    Calls:

    .. hlist::
       :columns: 3

       * :c:func:`diag_htilde_mu_mat_fock_bi_ortho`
       * :c:func:`get_all_spin_singles`
       * :c:func:`get_all_spin_singles_and_doubles`
       * :c:func:`get_s2`
       * :c:func:`htilde_mu_mat_opt_bi_ortho_tot`


.. c:function:: void h_tc_s2_u_0_nstates_openmp_work_n_int(void)


    File : :file:`h_tc_s2_u0.irp.f_template_810`

    .. code:: fortran

        subroutine H_tc_s2_u_0_nstates_openmp_work_N_int(v_t,s_t,u_t,N_st,sze,istart,iend,ishift,istep,do_right)


    Computes $v_t = H | u_t \rangle$ and $s_t = S^2 | u_t\rangle$

    Default should be 1,N_det,0,1

    if do_right == True then you compute H_TC |Psi>, else H_TC^T |Psi>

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
       * :c:data:`singles_beta_csc`
       * :c:data:`singles_beta_csc_idx`

    Called by:

    .. hlist::
       :columns: 3

       * :c:func:`h_tc_s2_u_0_nstates_openmp_work`

    Calls:

    .. hlist::
       :columns: 3

       * :c:func:`diag_htilde_mu_mat_fock_bi_ortho`
       * :c:func:`get_all_spin_singles`
       * :c:func:`get_all_spin_singles_and_doubles`
       * :c:func:`get_s2`
       * :c:func:`htilde_mu_mat_opt_bi_ortho_tot`


.. c:function:: void h_tc_s2_u_0_opt(void)


    File : :file:`h_tc_s2_u0.irp.f`

    .. code:: fortran

        subroutine H_tc_s2_u_0_opt(v_0, s_0, u_0, N_st, sze)


    Computes $v_0 = H | u_0\rangle$.

    Assumes that the determinants are in psi_det

    istart, iend, ishift, istep split the work between the OpenMP threads.

    Called by:

    .. hlist::
       :columns: 3

       * :c:func:`get_h_tc_s2_l0_r0`
       * :c:func:`h_tc_s2_u_0_with_pure_three`
       * :c:func:`h_tc_s2_u_0_with_pure_three_omp`

    Calls:

    .. hlist::
       :columns: 3

       * :c:func:`h_tc_s2_u_0_nstates_openmp`


.. c:function:: void h_tc_s2_u_0_with_pure_three(void)


    File : :file:`h_mat_triple.irp.f`

    .. code:: fortran

        subroutine H_tc_s2_u_0_with_pure_three(v_0, s_0, u_0, N_st, sze)


    Computes $v_0 = H^TC | u_0\rangle$ WITH PURE TRIPLE EXCITATION TERMS

    Assumes that the determinants are in psi_det

    istart, iend, ishift, istep split the work between the OpenMP threads.

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`n_det`
       * :c:data:`n_int`
       * :c:data:`psi_det`

    Calls:

    .. hlist::
       :columns: 3

       * :c:func:`get_excitation_degree`
       * :c:func:`h_tc_s2_u_0_opt`
       * :c:func:`triple_htilde_mu_mat_fock_bi_ortho`


.. c:function:: void h_tc_s2_u_0_with_pure_three_omp(void)


    File : :file:`h_mat_triple.irp.f`

    .. code:: fortran

        subroutine H_tc_s2_u_0_with_pure_three_omp(v_0, s_0, u_0, N_st, sze)


    Computes $v_0 = H^TC | u_0\rangle$ WITH PURE TRIPLE EXCITATION TERMS

    Assumes that the determinants are in psi_det

    istart, iend, ishift, istep split the work between the OpenMP threads.

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`n_det`
       * :c:data:`n_int`
       * :c:data:`psi_det`

    Calls:

    .. hlist::
       :columns: 3

       * :c:func:`get_excitation_degree`
       * :c:func:`h_tc_s2_u_0_opt`
       * :c:func:`triple_htilde_mu_mat_fock_bi_ortho`


.. c:function:: void h_tc_u_0_nstates_openmp(void)


    File : :file:`h_tc_u0.irp.f`

    .. code:: fortran

        subroutine H_tc_u_0_nstates_openmp(v_0,u_0,N_st,sze, do_right)


    Computes $v_0 = H | u_0\rangle$.

    Assumes that the determinants are in psi_det

    istart, iend, ishift, istep split the work between the OpenMP threads.

    if do_right == True then you compute H_TC |Psi>, else H_TC^T |Psi>

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`n_det`
       * :c:data:`psi_bilinear_matrix_order_reverse`
       * :c:data:`psi_bilinear_matrix_values`

    Called by:

    .. hlist::
       :columns: 3

       * :c:func:`h_tc_dagger_u_0_opt`
       * :c:func:`h_tc_u_0_opt`
       * :c:func:`u_0_h_tc_u_0`

    Calls:

    .. hlist::
       :columns: 3

       * :c:func:`dset_order_big`
       * :c:func:`dtranspose`
       * :c:func:`h_tc_u_0_nstates_openmp_work`


.. c:function:: void h_tc_u_0_nstates_openmp_work(void)


    File : :file:`h_tc_u0.irp.f`

    .. code:: fortran

        subroutine H_tc_u_0_nstates_openmp_work(v_t,u_t,N_st,sze,istart,iend,ishift,istep, do_right)


    Computes $v_t = H | u_t\rangle$

    Default should be 1,N_det,0,1

    if do_right == True then you compute H_TC |Psi>, else H_TC^T |Psi>

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`n_det`
       * :c:data:`n_int`
       * :c:data:`ref_bitmask_energy`

    Called by:

    .. hlist::
       :columns: 3

       * :c:func:`h_tc_u_0_nstates_openmp`

    Calls:

    .. hlist::
       :columns: 3

       * :c:func:`h_tc_u_0_nstates_openmp_work_1`
       * :c:func:`h_tc_u_0_nstates_openmp_work_2`
       * :c:func:`h_tc_u_0_nstates_openmp_work_3`
       * :c:func:`h_tc_u_0_nstates_openmp_work_4`
       * :c:func:`h_tc_u_0_nstates_openmp_work_n_int`


.. c:function:: void h_tc_u_0_nstates_openmp_work_1(void)


    File : :file:`h_tc_u0.irp.f_template_780`

    .. code:: fortran

        subroutine H_tc_u_0_nstates_openmp_work_1(v_t,u_t,N_st,sze,istart,iend,ishift,istep,do_right)


    Computes $v_t = H | u_t \rangle$

    Default should be 1,N_det,0,1

    if do_right == True then you compute H_TC |Psi>, else H_TC^T |Psi>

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
       * :c:data:`singles_beta_csc`
       * :c:data:`singles_beta_csc_idx`

    Called by:

    .. hlist::
       :columns: 3

       * :c:func:`h_tc_u_0_nstates_openmp_work`

    Calls:

    .. hlist::
       :columns: 3

       * :c:func:`diag_htilde_mu_mat_fock_bi_ortho`
       * :c:func:`get_all_spin_singles`
       * :c:func:`get_all_spin_singles_and_doubles`
       * :c:func:`htilde_mu_mat_opt_bi_ortho_tot`


.. c:function:: void h_tc_u_0_nstates_openmp_work_2(void)


    File : :file:`h_tc_u0.irp.f_template_780`

    .. code:: fortran

        subroutine H_tc_u_0_nstates_openmp_work_2(v_t,u_t,N_st,sze,istart,iend,ishift,istep,do_right)


    Computes $v_t = H | u_t \rangle$

    Default should be 1,N_det,0,1

    if do_right == True then you compute H_TC |Psi>, else H_TC^T |Psi>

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
       * :c:data:`singles_beta_csc`
       * :c:data:`singles_beta_csc_idx`

    Called by:

    .. hlist::
       :columns: 3

       * :c:func:`h_tc_u_0_nstates_openmp_work`

    Calls:

    .. hlist::
       :columns: 3

       * :c:func:`diag_htilde_mu_mat_fock_bi_ortho`
       * :c:func:`get_all_spin_singles`
       * :c:func:`get_all_spin_singles_and_doubles`
       * :c:func:`htilde_mu_mat_opt_bi_ortho_tot`


.. c:function:: void h_tc_u_0_nstates_openmp_work_3(void)


    File : :file:`h_tc_u0.irp.f_template_780`

    .. code:: fortran

        subroutine H_tc_u_0_nstates_openmp_work_3(v_t,u_t,N_st,sze,istart,iend,ishift,istep,do_right)


    Computes $v_t = H | u_t \rangle$

    Default should be 1,N_det,0,1

    if do_right == True then you compute H_TC |Psi>, else H_TC^T |Psi>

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
       * :c:data:`singles_beta_csc`
       * :c:data:`singles_beta_csc_idx`

    Called by:

    .. hlist::
       :columns: 3

       * :c:func:`h_tc_u_0_nstates_openmp_work`

    Calls:

    .. hlist::
       :columns: 3

       * :c:func:`diag_htilde_mu_mat_fock_bi_ortho`
       * :c:func:`get_all_spin_singles`
       * :c:func:`get_all_spin_singles_and_doubles`
       * :c:func:`htilde_mu_mat_opt_bi_ortho_tot`


.. c:function:: void h_tc_u_0_nstates_openmp_work_4(void)


    File : :file:`h_tc_u0.irp.f_template_780`

    .. code:: fortran

        subroutine H_tc_u_0_nstates_openmp_work_4(v_t,u_t,N_st,sze,istart,iend,ishift,istep,do_right)


    Computes $v_t = H | u_t \rangle$

    Default should be 1,N_det,0,1

    if do_right == True then you compute H_TC |Psi>, else H_TC^T |Psi>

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
       * :c:data:`singles_beta_csc`
       * :c:data:`singles_beta_csc_idx`

    Called by:

    .. hlist::
       :columns: 3

       * :c:func:`h_tc_u_0_nstates_openmp_work`

    Calls:

    .. hlist::
       :columns: 3

       * :c:func:`diag_htilde_mu_mat_fock_bi_ortho`
       * :c:func:`get_all_spin_singles`
       * :c:func:`get_all_spin_singles_and_doubles`
       * :c:func:`htilde_mu_mat_opt_bi_ortho_tot`


.. c:function:: void h_tc_u_0_nstates_openmp_work_n_int(void)


    File : :file:`h_tc_u0.irp.f_template_780`

    .. code:: fortran

        subroutine H_tc_u_0_nstates_openmp_work_N_int(v_t,u_t,N_st,sze,istart,iend,ishift,istep,do_right)


    Computes $v_t = H | u_t \rangle$

    Default should be 1,N_det,0,1

    if do_right == True then you compute H_TC |Psi>, else H_TC^T |Psi>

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
       * :c:data:`singles_beta_csc`
       * :c:data:`singles_beta_csc_idx`

    Called by:

    .. hlist::
       :columns: 3

       * :c:func:`h_tc_u_0_nstates_openmp_work`

    Calls:

    .. hlist::
       :columns: 3

       * :c:func:`diag_htilde_mu_mat_fock_bi_ortho`
       * :c:func:`get_all_spin_singles`
       * :c:func:`get_all_spin_singles_and_doubles`
       * :c:func:`htilde_mu_mat_opt_bi_ortho_tot`


.. c:function:: void h_tc_u_0_opt(void)


    File : :file:`h_tc_u0.irp.f`

    .. code:: fortran

        subroutine H_tc_u_0_opt(v_0,u_0,N_st,sze)


    Computes $v_0 = H | u_0\rangle$.

    Assumes that the determinants are in psi_det

    istart, iend, ishift, istep split the work between the OpenMP threads.

    Calls:

    .. hlist::
       :columns: 3

       * :c:func:`h_tc_u_0_nstates_openmp`


.. c:function:: void hcalc_l_tmp(void)


    File : :file:`htilde_mat.irp.f`

    .. code:: fortran

        subroutine hcalc_l_tmp(v,u,N_st,sze)


    Template of routine for the application of H

    Here, it is done with the Hamiltonian matrix

    on the set of determinants of psi_det

    Computes $v = H | u \rangle$


    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`h_non_hermit`


.. c:function:: void hcalc_r_tmp(void)


    File : :file:`htilde_mat.irp.f`

    .. code:: fortran

        subroutine hcalc_r_tmp(v,u,N_st,sze)


    Template of routine for the application of H

    Here, it is done with the Hamiltonian matrix

    on the set of determinants of psi_det

    Computes $v = H | u \rangle$


    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`h_non_hermit`


.. c:function:: void htilde_mu_mat_opt_bi_ortho(void)


    File : :file:`slater_tc_opt.irp.f`

    .. code:: fortran

        subroutine htilde_mu_mat_opt_bi_ortho(key_j, key_i, Nint, hmono, htwoe, hthree, htot)



     <key_j |H_tilde | key_i> where |key_j> is developed on the LEFT basis and |key_i> is developed on the RIGHT basis
    !
     Returns the detail of the matrix element in terms of single, two and three electron contribution.
    ! WARNING !!

     Non hermitian !!


    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`pure_three_body_h_tc`

    Called by:

    .. hlist::
       :columns: 3

       * :c:func:`htilde_mu_mat_opt_bi_ortho_tot`

    Calls:

    .. hlist::
       :columns: 3

       * :c:func:`diag_htilde_mu_mat_fock_bi_ortho`
       * :c:func:`double_htilde_mu_mat_fock_bi_ortho`
       * :c:func:`get_excitation_degree`
       * :c:func:`single_htilde_mu_mat_fock_bi_ortho`
       * :c:func:`triple_htilde_mu_mat_fock_bi_ortho`


.. c:function:: void htilde_mu_mat_opt_bi_ortho_no_3e(void)


    File : :file:`slater_tc_opt.irp.f`

    .. code:: fortran

        subroutine htilde_mu_mat_opt_bi_ortho_no_3e(key_j, key_i, Nint, htot)



     <key_j |H_tilde | key_i> where |key_j> is developed on the LEFT basis and |key_i> is developed on the RIGHT basis
    !
     Returns the detail of the matrix element WITHOUT ANY CONTRIBUTION FROM THE THREE ELECTRON TERMS
    ! WARNING !!

     Non hermitian !!


    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`nuclear_repulsion`

    Called by:

    .. hlist::
       :columns: 3

       * :c:func:`get_d0_new`
       * :c:func:`get_d1_new`

    Calls:

    .. hlist::
       :columns: 3

       * :c:func:`diag_htilde_mu_mat_fock_bi_ortho_no_3e`
       * :c:func:`double_htilde_mu_mat_fock_bi_ortho_no_3e`
       * :c:func:`get_excitation_degree`
       * :c:func:`single_htilde_mu_mat_fock_bi_ortho_no_3e`


.. c:function:: void htilde_mu_mat_opt_bi_ortho_no_3e_both(void)


    File : :file:`slater_tc_opt.irp.f`

    .. code:: fortran

        subroutine htilde_mu_mat_opt_bi_ortho_no_3e_both(key_j, key_i, Nint, hji,hij)



     <key_j |H_tilde | key_i> where |key_j> is developed on the LEFT basis and |key_i> is developed on the RIGHT basis
    !
     Returns the detail of the matrix element WITHOUT ANY CONTRIBUTION FROM THE THREE ELECTRON TERMS
    ! WARNING !!

     Non hermitian !!


    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`nuclear_repulsion`

    Called by:

    .. hlist::
       :columns: 3

       * :c:func:`get_d0_transp`
       * :c:func:`get_d1_transp`

    Calls:

    .. hlist::
       :columns: 3

       * :c:func:`diag_htilde_mu_mat_fock_bi_ortho_no_3e`
       * :c:func:`double_htilde_mu_mat_fock_bi_ortho_no_3e_both`
       * :c:func:`get_excitation_degree`
       * :c:func:`single_htilde_mu_mat_fock_bi_ortho_no_3e_both`


.. c:function:: void htilde_mu_mat_opt_bi_ortho_tot(void)


    File : :file:`slater_tc_opt.irp.f`

    .. code:: fortran

        subroutine htilde_mu_mat_opt_bi_ortho_tot(key_j, key_i, Nint, htot)



     <key_j |H_tilde | key_i> where |key_j> is developed on the LEFT basis and |key_i> is developed on the RIGHT basis
    !
     Returns the total matrix element
    ! WARNING !!

     Non hermitian !!


    Called by:

    .. hlist::
       :columns: 3

       * :c:func:`h_tc_s2_u_0_nstates_openmp_work_1`
       * :c:func:`h_tc_s2_u_0_nstates_openmp_work_2`
       * :c:func:`h_tc_s2_u_0_nstates_openmp_work_3`
       * :c:func:`h_tc_s2_u_0_nstates_openmp_work_4`
       * :c:func:`h_tc_s2_u_0_nstates_openmp_work_n_int`
       * :c:func:`h_tc_u_0_nstates_openmp_work_1`
       * :c:func:`h_tc_u_0_nstates_openmp_work_2`
       * :c:func:`h_tc_u_0_nstates_openmp_work_3`
       * :c:func:`h_tc_u_0_nstates_openmp_work_4`
       * :c:func:`h_tc_u_0_nstates_openmp_work_n_int`
       * :c:data:`htilde_matrix_elmt_bi_ortho`

    Calls:

    .. hlist::
       :columns: 3

       * :c:func:`htilde_mu_mat_opt_bi_ortho`


.. c:function:: void i_grade_gradu_naive1(void)


    File : :file:`test_non_h_ints.irp.f`

    .. code:: fortran

        subroutine I_grade_gradu_naive1(i, j, k, l, int)



    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`aos_in_r_array_extra_transp`
       * :c:data:`aos_in_r_array_transp`
       * :c:data:`final_grid_points`
       * :c:data:`final_grid_points_extra`
       * :c:data:`n_points_extra_final_grid`
       * :c:data:`n_points_final_grid`

    Called by:

    .. hlist::
       :columns: 3

       * :c:func:`test_ipp`

    Calls:

    .. hlist::
       :columns: 3

       * :c:func:`grad1_env_nucl`
       * :c:func:`grad1_j12_mu`


.. c:function:: void i_grade_gradu_naive2(void)


    File : :file:`test_non_h_ints.irp.f`

    .. code:: fortran

        subroutine I_grade_gradu_naive2(i, j, k, l, int)



    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`aos_in_r_array_extra_transp`
       * :c:data:`aos_in_r_array_transp`
       * :c:data:`final_grid_points`
       * :c:data:`final_grid_points_extra`
       * :c:data:`n_points_extra_final_grid`
       * :c:data:`n_points_final_grid`

    Called by:

    .. hlist::
       :columns: 3

       * :c:func:`test_ipp`

    Calls:

    .. hlist::
       :columns: 3

       * :c:func:`grad1_env_nucl_square_num`
       * :c:func:`grad1_j12_mu_square_num`


.. c:function:: void i_grade_gradu_naive3(void)


    File : :file:`test_non_h_ints.irp.f`

    .. code:: fortran

        subroutine I_grade_gradu_naive3(i, j, k, l, int)



    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`aos_in_r_array_extra_transp`
       * :c:data:`final_grid_points`
       * :c:data:`final_grid_points_extra`
       * :c:data:`n_points_extra_final_grid`
       * :c:data:`n_points_final_grid`

    Called by:

    .. hlist::
       :columns: 3

       * :c:func:`test_ipp`

    Calls:

    .. hlist::
       :columns: 3

       * :c:func:`grad1_aos_ik_grad1_esquare`


.. c:function:: void i_grade_gradu_naive4(void)


    File : :file:`test_non_h_ints.irp.f`

    .. code:: fortran

        subroutine I_grade_gradu_naive4(i, j, k, l, int)



    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`aos_grad_in_r_array_transp_bis`
       * :c:data:`aos_in_r_array_extra_transp`
       * :c:data:`aos_in_r_array_transp`
       * :c:data:`env_square_grad`
       * :c:data:`final_grid_points`
       * :c:data:`final_grid_points_extra`
       * :c:data:`n_points_extra_final_grid`
       * :c:data:`n_points_final_grid`

    Called by:

    .. hlist::
       :columns: 3

       * :c:func:`test_ipp`


.. c:function:: void i_grade_gradu_seminaive(void)


    File : :file:`test_non_h_ints.irp.f`

    .. code:: fortran

        subroutine I_grade_gradu_seminaive(i, j, k, l, int)



    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`aos_grad_in_r_array_transp_bis`
       * :c:data:`aos_in_r_array_transp`
       * :c:data:`env_square_grad`
       * :c:data:`final_grid_points`
       * :c:data:`int2_u2_env2`
       * :c:data:`n_points_final_grid`

    Called by:

    .. hlist::
       :columns: 3

       * :c:func:`test_ipp`


.. c:function:: void insert_into_ao_tc_sym_two_e_pot_map(void)


    File : :file:`map_integrals_eff_pot.irp.f`

    .. code:: fortran

        subroutine insert_into_ao_tc_sym_two_e_pot_map(n_integrals, buffer_i, buffer_values)


    Create new entry into |AO| map

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`ao_tc_sym_two_e_pot_map`

    Called by:

    .. hlist::
       :columns: 3

       * :c:data:`ao_tc_sym_two_e_pot_in_map`

    Calls:

    .. hlist::
       :columns: 3

       * :c:func:`map_append`


.. c:function:: void int_gauss_4g(void)


    File : :file:`one_e_1bgauss_grad2.irp.f`

    .. code:: fortran

        double precision function int_gauss_4G( A_center, B_center, C_center1, C_center2, power_A, power_B &
                                              , alpha, beta, gama1, gama2 )



    Calls:

    .. hlist::
       :columns: 3

       * :c:func:`gaussian_product`
       * :c:func:`give_explicit_poly_and_gaussian`


.. c:function:: void int_gauss_deriv(void)


    File : :file:`one_e_1bgauss_nonherm.irp.f`

    .. code:: fortran

        double precision function int_gauss_deriv(A_center, B_center, C_center, power_A, power_B, alpha, beta, gama)



    Calls:

    .. hlist::
       :columns: 3

       * :c:func:`give_explicit_poly_and_gaussian`


.. c:function:: void int_gauss_r0(void)


    File : :file:`one_e_1bgauss_lap.irp.f`

    .. code:: fortran

        double precision function int_gauss_r0(A_center, B_center, C_center, power_A, power_B, alpha, beta, gama)



    Calls:

    .. hlist::
       :columns: 3

       * :c:func:`give_explicit_poly_and_gaussian`


.. c:function:: void int_gauss_r2(void)


    File : :file:`one_e_1bgauss_lap.irp.f`

    .. code:: fortran

        double precision function int_gauss_r2(A_center, B_center, C_center, power_A, power_B, alpha, beta, gama)



    Calls:

    .. hlist::
       :columns: 3

       * :c:func:`give_explicit_poly_and_gaussian`


.. c:function:: void inv_r_times_poly(void)


    File : :file:`useful_sub.irp.f`

    .. code:: fortran

        subroutine inv_r_times_poly(r, dist_r, dist_vec, poly)



    returns

    poly(1) = x / sqrt(x^2+y^2+z^2), poly(2) = y / sqrt(x^2+y^2+z^2), poly(3) = z / sqrt(x^2+y^2+z^2)

    with the arguments

    r(1)  = x, r(2) = y, r(3) = z, dist_r = sqrt(x^2+y^2+z^2)

    dist_vec(1) = sqrt(y^2+z^2), dist_vec(2) = sqrt(x^2+z^2), dist_vec(3) = sqrt(x^2+y^2)



.. c:function:: void j12_and_grad_j12_mu_input(void)


    File : :file:`jast_deriv_mu_of_r.irp.f`

    .. code:: fortran

        subroutine j12_and_grad_j12_mu_input(r1, r2, mu, jmu, grad_jmu)


    jmu = j(mu,r12)
    grad_jmu = d/dx1 j(mu,r12) assuming mu=cst(r1)

             = 0.5/r_12 * (x_1 - x_2) * [1 - erf(mu*r12)]


.. c:function:: void j12_mu(void)


    File : :file:`jast_deriv_utils.irp.f`

    .. code:: fortran

        double precision function j12_mu(r1, r2)


    j(mu,r12) = 1/2 r12 (1 - erf(mu r12)) - 1/2 (sqrt(pi) * mu) e^{-(mu*r12)^2}

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`j2e_type`
       * :c:data:`mu_erf`


.. c:function:: void j12_mu_gauss(void)


    File : :file:`j12_nucl_utils.irp.f`

    .. code:: fortran

        double precision function j12_mu_gauss(r1, r2)



    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`expo_gauss_j_mu_x`
       * :c:data:`n_max_fit_slat`


.. c:function:: void j12_mu_input(void)


    File : :file:`jast_deriv_mu_of_r.irp.f`

    .. code:: fortran

        double precision function j12_mu_input(r1, r2, mu)


    j(mu,r12) = 1/2 r12 (1 - erf(mu r12)) - 1/2 (sqrt(pi) * mu) e^{-(mu*r12)^2}


.. c:function:: void j12_mu_r12(void)


    File : :file:`j12_nucl_utils.irp.f`

    .. code:: fortran

        double precision function j12_mu_r12(r12)



    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`mu_erf`


.. c:function:: void j12_mu_square(void)


    File : :file:`jast_deriv_utils.irp.f`

    .. code:: fortran

        double precision function j12_mu_square(r1, r2)




.. c:function:: void j12_nucl(void)


    File : :file:`j12_nucl_utils.irp.f`

    .. code:: fortran

        double precision function j12_nucl(r1, r2)




.. c:function:: void j12_r1_seq(void)


    File : :file:`jast_deriv_utils_vect.irp.f`

    .. code:: fortran

        subroutine j12_r1_seq(r1, n_grid2, res)



    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`a_boys`
       * :c:data:`final_grid_points_extra`
       * :c:data:`j2e_type`
       * :c:data:`mu_erf`
       * :c:data:`n_points_extra_final_grid`

    Called by:

    .. hlist::
       :columns: 3

       * :c:func:`get_grad1_u12_2e_r1_seq`
       * :c:func:`get_grad1_u12_withsq_r1_seq`
       * :c:func:`get_u12_2e_r1_seq`

    Calls:

    .. hlist::
       :columns: 3

       * :c:func:`get_j_sum_mu_of_r`


.. c:function:: void j_bump(void)


    File : :file:`j_bump.irp.f`

    .. code:: fortran

        double precision function j_bump(r1,r2,a)




.. c:function:: void j_erf_gauss_deriv(void)


    File : :file:`pot_j_gauss.irp.f`

    .. code:: fortran

        double precision function j_erf_gauss_deriv(x,mu)


    d/dx (j_gauss(mu,x)+j_mu(mu,x))


.. c:function:: void j_erf_gauss_deriv_2(void)


    File : :file:`pot_j_gauss.irp.f`

    .. code:: fortran

        double precision function j_erf_gauss_deriv_2(x,mu)


    d^2/dx^2 (j_gauss(mu,x)+j_mu(mu,x))


.. c:function:: void j_gauss_deriv(void)


    File : :file:`pot_j_gauss.irp.f`

    .. code:: fortran

        double precision function j_gauss_deriv(x,mu)


    d/dx j_gauss(mu,x) = d/dx c/[4 alpha^2 mu] exp(-(alpha * mu * x)^2)
         with c = 27/(8 sqrt(pi)), alpha=3/2
                       = -0.5 * mu *  c * x * exp(-(alpha * mu * x)^2)


.. c:function:: void j_gauss_deriv_2(void)


    File : :file:`pot_j_gauss.irp.f`

    .. code:: fortran

        double precision function j_gauss_deriv_2(x,mu)


    d/dx j_gauss(mu,x) = d/dx c/[4 alpha^2 mu] exp(-(alpha * mu * x)^2)
         with c = 27/(8 sqrt(pi)), alpha=3/2
                       = 0.5 * mu *  c * exp(-(alpha * mu * x)^2) * (2 (alpha*mu*x)^2 - 1)


.. c:function:: void j_gauss_simple(void)


    File : :file:`pot_j_gauss.irp.f`

    .. code:: fortran

        double precision function j_gauss_simple(x,mu)


    j_mu(mu,x) = c/[4 alpha^2 mu] exp(-(alpha * mu * x)^2)
         with c = 27/(8 sqrt(pi)), alpha=3/2


.. c:function:: void j_mu(void)


    File : :file:`fit_j.irp.f`

    .. code:: fortran

        double precision function j_mu(x)



    correlation factor:

    j_mu(x) = 1/2 r12 * (1 - erf(mu*r12)) - 1/(2 sqrt(pi)*mu) exp(-(mu*r12)^2)


    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`mu_erf`


.. c:function:: void j_mu_deriv(void)


    File : :file:`pot_j_gauss.irp.f`

    .. code:: fortran

        double precision function j_mu_deriv(x,mu)


    d/dx j_mu(mu,x) = d/dx 0.5 x (1 - erf(mu x)) - 1/[2 sqrt(pi)mu] exp(-(x*mu)^2)
                 = 0.5*(1 - erf(mu x))


.. c:function:: void j_mu_deriv_2(void)


    File : :file:`pot_j_gauss.irp.f`

    .. code:: fortran

        double precision function j_mu_deriv_2(x,mu)


    d^2/dx^2 j_mu(mu,x) = d^2/dx^2 0.5 x (1 - erf(mu x)) - 1/[2 sqrt(pi)mu] exp(-(x*mu)^2)
                     = -mu/sqrt(pi) * exp(-(mu x)^2)


.. c:function:: void j_mu_f_x_j(void)


    File : :file:`fit_j.irp.f`

    .. code:: fortran

        double precision function j_mu_F_x_j(x)



    correlation factor:

    j_mu_F_x_j(x) = 1/2 r12 * (1 - erf(mu*r12)) - 1/(2 sqrt(pi)*mu) exp(-(mu*r12)^2)
                  = 1/(2*mu) * F_x_j(mu*x)


    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`mu_erf`


.. c:function:: void j_mu_fit_gauss(void)


    File : :file:`fit_j.irp.f`

    .. code:: fortran

        double precision function j_mu_fit_gauss(x)



    correlation factor fitted with gaussians:

    j_mu_fit_gauss(x) = 1/2 r12 * (1 - erf(mu*r12)) - 1/(2 sqrt(pi)*mu) exp(-(mu*r12)^2)



    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`expo_gauss_j_mu_x`
       * :c:data:`n_max_fit_slat`


.. c:function:: void j_mu_simple(void)


    File : :file:`pot_j_gauss.irp.f`

    .. code:: fortran

        double precision function j_mu_simple(x,mu)


    j_mu(mu,x) = 0.5 x (1 - erf(mu x)) - 1/[2 sqrt(pi)mu] exp(-(x*mu)^2)


.. c:function:: void j_simple(void)


    File : :file:`pot_j_gauss.irp.f`

    .. code:: fortran

        double precision function j_simple(x,mu)



    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`j2e_type`


.. c:function:: void jastrow_psi(void)


    File : :file:`jastrow_psi.irp.f`

    .. code:: fortran

        double precision function jastrow_psi(r1,r2)



    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`a_boys`
       * :c:data:`c_ij_ab_jastrow`
       * :c:data:`elec_alpha_num`
       * :c:data:`elec_beta_num`
       * :c:data:`mo_num`

    Calls:

    .. hlist::
       :columns: 3

       * :c:func:`give_all_mos_at_r`


.. c:function:: void jbh_elem_fct_grad(void)


    File : :file:`jast_deriv_utils_vect.irp.f`

    .. code:: fortran

        subroutine jBH_elem_fct_grad(alpha, r1, r2, fct, grad1_fct)



    Called by:

    .. hlist::
       :columns: 3

       * :c:func:`grad1_j12_r1_seq`


.. c:function:: void jmu_modif(void)


    File : :file:`j12_nucl_utils.irp.f`

    .. code:: fortran

        double precision function jmu_modif(r1, r2)




.. c:function:: void jmu_r1_seq(void)


    File : :file:`jast_deriv_utils_vect.irp.f`

    .. code:: fortran

        subroutine jmu_r1_seq(mu, r1, n_grid2, res)



    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`final_grid_points_extra`
       * :c:data:`n_points_extra_final_grid`

    Called by:

    .. hlist::
       :columns: 3

       * :c:func:`get_grad1_u12_2e_r1_seq`
       * :c:func:`get_grad1_u12_withsq_r1_seq`
       * :c:func:`get_u12_2e_r1_seq`


.. c:function:: void lapl_env_nucl(void)


    File : :file:`j12_nucl_utils.irp.f`

    .. code:: fortran

        double precision function lapl_env_nucl(r)




.. c:function:: void load_ao_tc_sym_two_e_pot(void)


    File : :file:`map_integrals_eff_pot.irp.f`

    .. code:: fortran

        integer function load_ao_tc_sym_two_e_pot(filename)


    Read from disk the |AO| eff_pot integrals

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`ao_tc_sym_two_e_pot_map`

    Calls:

    .. hlist::
       :columns: 3

       * :c:func:`cache_map_reallocate`
       * :c:func:`map_deinit`
       * :c:func:`map_sort`


.. c:function:: void mu_of_r_mean_field(void)


    File : :file:`mu_of_r_mean_field.irp.f`

    .. code:: fortran

        subroutine mu_of_r_mean_field(r,mu_mf, dm)



    Called by:

    .. hlist::
       :columns: 3

       * :c:func:`plot_mu_of_r_mf`
       * :c:func:`test_grad_mu_mf`

    Calls:

    .. hlist::
       :columns: 3

       * :c:func:`get_f_mf_ab`


.. c:function:: void mu_of_r_mean_field_tc(void)


    File : :file:`mu_of_r_mean_field.irp.f`

    .. code:: fortran

        subroutine mu_of_r_mean_field_tc(r,mu_mf, dm)



    Called by:

    .. hlist::
       :columns: 3

       * :c:func:`plot_mu_of_r_mf`

    Calls:

    .. hlist::
       :columns: 3

       * :c:func:`get_f_mf_ab`


.. c:function:: void mu_r_val_and_grad(void)


    File : :file:`jast_deriv_utils.irp.f`

    .. code:: fortran

        subroutine mu_r_val_and_grad(r1, r2, mu_val, mu_der)


    various flavours of mu(r1,r2)
    depends on essentially the density and other related quantities

    change the variable "murho_type" to change type

     murho_type == -1 :: mu(r1,r2) = (rho(r1) mu_mf(r1) + rho(r2) mu_mf(r2))/[rho(r1)+rho(r2)]

                ==  0 :: mu(r1,r2) = (sqrt(rho(r1)) mu_mf(r1) + sqrt(rho(r2)) mu_mf(r2))/[sqrt(rho(r1))+sqrt(rho(r2))]

                == -2 :: mu(r1,r2) = 0.5(mu_mf(r1) + mu_mf(r2))

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`beta_rho_power`
       * :c:data:`env_type`
       * :c:data:`mu_erf`
       * :c:data:`mu_r_ct`
       * :c:data:`murho_type`
       * :c:data:`zeta_erf_mu_of_r`

    Calls:

    .. hlist::
       :columns: 3

       * :c:func:`density_and_grad_alpha_beta`
       * :c:func:`get_all_f_rho`
       * :c:func:`get_all_f_rho_erf`
       * :c:func:`get_all_f_rho_simple`
       * :c:func:`get_all_rho_grad_rho`
       * :c:func:`grad_mu_of_r_mean_field`


.. c:function:: void nai_pol_012_mult_erf_ao(void)


    File : :file:`ao_erf_gauss.irp.f`

    .. code:: fortran

        subroutine NAI_pol_012_mult_erf_ao(i_ao, j_ao, mu_in, C_center, ints)



    Computes the following integrals :

    int(1) = $\int_{-\infty}^{infty} dr x^0 * \chi_i(r) \chi_j(r) \frac{\erf(\mu | r - R_C | )}{ | r - R_C | }$.

    int(2) = $\int_{-\infty}^{infty} dr x^1 * \chi_i(r) \chi_j(r) \frac{\erf(\mu | r - R_C | )}{ | r - R_C | }$.
    int(3) = $\int_{-\infty}^{infty} dr y^1 * \chi_i(r) \chi_j(r) \frac{\erf(\mu | r - R_C | )}{ | r - R_C | }$.
    int(4) = $\int_{-\infty}^{infty} dr z^1 * \chi_i(r) \chi_j(r) \frac{\erf(\mu | r - R_C | )}{ | r - R_C | }$.

    int(5) = $\int_{-\infty}^{infty} dr x^2 * \chi_i(r) \chi_j(r) \frac{\erf(\mu | r - R_C | )}{ | r - R_C | }$.
    int(6) = $\int_{-\infty}^{infty} dr y^2 * \chi_i(r) \chi_j(r) \frac{\erf(\mu | r - R_C | )}{ | r - R_C | }$.
    int(7) = $\int_{-\infty}^{infty} dr z^2 * \chi_i(r) \chi_j(r) \frac{\erf(\mu | r - R_C | )}{ | r - R_C | }$.


    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`ao_coef_normalized_ordered_transp`
       * :c:data:`ao_expo_ordered_transp`
       * :c:data:`ao_nucl`
       * :c:data:`ao_power`
       * :c:data:`ao_prim_num`
       * :c:data:`n_pt_max_integrals`
       * :c:data:`nucl_coord`

    Called by:

    .. hlist::
       :columns: 3

       * :c:data:`ir2_mu_long_du_0`
       * :c:func:`nai_pol_012_mult_erf_ao_with1s`


.. c:function:: void nai_pol_012_mult_erf_ao_with1s(void)


    File : :file:`ao_erf_gauss.irp.f`

    .. code:: fortran

        subroutine NAI_pol_012_mult_erf_ao_with1s(i_ao, j_ao, beta, B_center, mu_in, C_center, ints)



    Computes the following integral :

    ints(1) = $\int_{-\infty}^{infty} dr x^0 * \chi_i(r) \chi_j(r) e^{-\beta (r - B_center)^2} \frac{\erf(\mu | r - R_C | )}{ | r - R_C | }$.

    ints(2) = $\int_{-\infty}^{infty} dr x^1 * \chi_i(r) \chi_j(r) e^{-\beta (r - B_center)^2} \frac{\erf(\mu | r - R_C | )}{ | r - R_C | }$.
    ints(3) = $\int_{-\infty}^{infty} dr y^1 * \chi_i(r) \chi_j(r) e^{-\beta (r - B_center)^2} \frac{\erf(\mu | r - R_C | )}{ | r - R_C | }$.
    ints(4) = $\int_{-\infty}^{infty} dr z^1 * \chi_i(r) \chi_j(r) e^{-\beta (r - B_center)^2} \frac{\erf(\mu | r - R_C | )}{ | r - R_C | }$.

    ints(5) = $\int_{-\infty}^{infty} dr x^2 * \chi_i(r) \chi_j(r) e^{-\beta (r - B_center)^2} \frac{\erf(\mu | r - R_C | )}{ | r - R_C | }$.
    ints(6) = $\int_{-\infty}^{infty} dr y^2 * \chi_i(r) \chi_j(r) e^{-\beta (r - B_center)^2} \frac{\erf(\mu | r - R_C | )}{ | r - R_C | }$.
    ints(7) = $\int_{-\infty}^{infty} dr z^2 * \chi_i(r) \chi_j(r) e^{-\beta (r - B_center)^2} \frac{\erf(\mu | r - R_C | )}{ | r - R_C | }$.


    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`ao_coef_normalized_ordered_transp`
       * :c:data:`ao_expo_ordered_transp`
       * :c:data:`ao_nucl`
       * :c:data:`ao_power`
       * :c:data:`ao_prim_num`
       * :c:data:`n_pt_max_integrals`
       * :c:data:`nucl_coord`

    Called by:

    .. hlist::
       :columns: 3

       * :c:data:`ir2_mu_long_du2_0`
       * :c:data:`ir2_mu_long_du_0`
       * :c:data:`v_ij_u_cst_mu_env_an`

    Calls:

    .. hlist::
       :columns: 3

       * :c:func:`nai_pol_012_mult_erf_ao`


.. c:function:: void nai_pol_mult_erf_gauss_r12(void)


    File : :file:`prim_int_erf_gauss.irp.f`

    .. code:: fortran

        double precision function NAI_pol_mult_erf_gauss_r12(D_center,delta,A_center,B_center,power_A,power_B,alpha,beta,C_center,mu)


    Computes the following integral R^3 :

    .. math::

      \int dr  (x-A_x)^a (x-B_x)^b \exp(-\alpha (x-A_x)^2 - \beta (x-B_x)^2 )
      \frac{\erf(\mu | r - R_C | )}{ | r - R_C | }$ exp(-delta (r - D)^2 ).


    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`n_pt_max_integrals`

    Calls:

    .. hlist::
       :columns: 3

       * :c:func:`give_explicit_poly_and_gaussian`


.. c:function:: void nai_pol_x2_mult_erf_ao(void)


    File : :file:`ao_erf_gauss.irp.f`

    .. code:: fortran

        subroutine NAI_pol_x2_mult_erf_ao(i_ao, j_ao, mu_in, C_center, ints)



    Computes the following integral :

    $\int_{-\infty}^{infty} dr x^2 * \chi_i(r) \chi_j(r) \frac{\erf(\mu | r - R_C | )}{ | r - R_C | }$.
    $\int_{-\infty}^{infty} dr y^2 * \chi_i(r) \chi_j(r) \frac{\erf(\mu | r - R_C | )}{ | r - R_C | }$.
    $\int_{-\infty}^{infty} dr z^2 * \chi_i(r) \chi_j(r) \frac{\erf(\mu | r - R_C | )}{ | r - R_C | }$.


    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`ao_coef_normalized_ordered_transp`
       * :c:data:`ao_expo_ordered_transp`
       * :c:data:`ao_nucl`
       * :c:data:`ao_power`
       * :c:data:`ao_prim_num`
       * :c:data:`n_pt_max_integrals`
       * :c:data:`nucl_coord`

    Called by:

    .. hlist::
       :columns: 3

       * :c:func:`nai_pol_x2_mult_erf_ao_with1s`


.. c:function:: void nai_pol_x2_mult_erf_ao_with1s(void)


    File : :file:`ao_erf_gauss.irp.f`

    .. code:: fortran

        subroutine NAI_pol_x2_mult_erf_ao_with1s(i_ao, j_ao, beta, B_center, mu_in, C_center, ints)



    Computes the following integral :

    $\int_{-\infty}^{infty} dr x^2 * \chi_i(r) \chi_j(r) e^{-\beta (r - B_center)^2} \frac{\erf(\mu | r - R_C | )}{ | r - R_C | }$.
    $\int_{-\infty}^{infty} dr y^2 * \chi_i(r) \chi_j(r) e^{-\beta (r - B_center)^2} \frac{\erf(\mu | r - R_C | )}{ | r - R_C | }$.
    $\int_{-\infty}^{infty} dr z^2 * \chi_i(r) \chi_j(r) e^{-\beta (r - B_center)^2} \frac{\erf(\mu | r - R_C | )}{ | r - R_C | }$.


    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`ao_coef_normalized_ordered_transp`
       * :c:data:`ao_expo_ordered_transp`
       * :c:data:`ao_nucl`
       * :c:data:`ao_power`
       * :c:data:`ao_prim_num`
       * :c:data:`n_pt_max_integrals`
       * :c:data:`nucl_coord`

    Called by:

    .. hlist::
       :columns: 3

       * :c:data:`v_ij_u_cst_mu_env_an_old`

    Calls:

    .. hlist::
       :columns: 3

       * :c:func:`nai_pol_x2_mult_erf_ao`


.. c:function:: void nai_pol_x_mult_erf_ao(void)


    File : :file:`ao_erf_gauss.irp.f`

    .. code:: fortran

        subroutine NAI_pol_x_mult_erf_ao(i_ao, j_ao, mu_in, C_center, ints)



    Computes the following integral :

    $\int_{-\infty}^{infty} dr x * \chi_i(r) \chi_j(r) \frac{\erf(\mu | r - R_C | )}{ | r - R_C | }$.
    $\int_{-\infty}^{infty} dr y * \chi_i(r) \chi_j(r) \frac{\erf(\mu | r - R_C | )}{ | r - R_C | }$.
    $\int_{-\infty}^{infty} dr z * \chi_i(r) \chi_j(r) \frac{\erf(\mu | r - R_C | )}{ | r - R_C | }$.


    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`ao_coef_normalized_ordered_transp`
       * :c:data:`ao_expo_ordered_transp`
       * :c:data:`ao_nucl`
       * :c:data:`ao_power`
       * :c:data:`ao_prim_num`
       * :c:data:`n_pt_max_integrals`
       * :c:data:`nucl_coord`

    Called by:

    .. hlist::
       :columns: 3

       * :c:func:`nai_pol_x_mult_erf_ao_with1s`
       * :c:data:`x_v_ij_erf_rk_cst_mu_tmp`


.. c:function:: void nai_pol_x_mult_erf_ao_v(void)


    File : :file:`ao_erf_gauss.irp.f`

    .. code:: fortran

        subroutine NAI_pol_x_mult_erf_ao_v(i_ao, j_ao, mu_in, C_center, LD_C, ints, LD_ints, n_points)



    Computes the following integral :

    $\int_{-\infty}^{infty} dr x * \chi_i(r) \chi_j(r) \frac{\erf(\mu | r - R_C | )}{ | r - R_C | }$.

    $\int_{-\infty}^{infty} dr y * \chi_i(r) \chi_j(r) \frac{\erf(\mu | r - R_C | )}{ | r - R_C | }$.

    $\int_{-\infty}^{infty} dr z * \chi_i(r) \chi_j(r) \frac{\erf(\mu | r - R_C | )}{ | r - R_C | }$.


    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`ao_coef_normalized_ordered_transp`
       * :c:data:`ao_expo_ordered_transp`
       * :c:data:`ao_nucl`
       * :c:data:`ao_power`
       * :c:data:`ao_prim_num`
       * :c:data:`n_pt_max_integrals`
       * :c:data:`nucl_coord`

    Called by:

    .. hlist::
       :columns: 3

       * :c:func:`nai_pol_x_mult_erf_ao_with1s_v`

    Calls:

    .. hlist::
       :columns: 3

       * :c:func:`nai_pol_mult_erf_v`


.. c:function:: void nai_pol_x_mult_erf_ao_v0(void)


    File : :file:`ao_erf_gauss.irp.f`

    .. code:: fortran

        subroutine NAI_pol_x_mult_erf_ao_v0(i_ao, j_ao, mu_in, C_center, LD_C, ints, LD_ints, n_points)



    Computes the following integral :

    $\int_{-\infty}^{infty} dr x * \chi_i(r) \chi_j(r) \frac{\erf(\mu | r - R_C | )}{ | r - R_C | }$.
    $\int_{-\infty}^{infty} dr y * \chi_i(r) \chi_j(r) \frac{\erf(\mu | r - R_C | )}{ | r - R_C | }$.
    $\int_{-\infty}^{infty} dr z * \chi_i(r) \chi_j(r) \frac{\erf(\mu | r - R_C | )}{ | r - R_C | }$.


    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`ao_coef_normalized_ordered_transp`
       * :c:data:`ao_expo_ordered_transp`
       * :c:data:`ao_nucl`
       * :c:data:`ao_power`
       * :c:data:`ao_prim_num`
       * :c:data:`n_pt_max_integrals`
       * :c:data:`nucl_coord`

    Called by:

    .. hlist::
       :columns: 3

       * :c:func:`nai_pol_x_mult_erf_ao_with1s_v0`

    Calls:

    .. hlist::
       :columns: 3

       * :c:func:`nai_pol_mult_erf_v`


.. c:function:: void nai_pol_x_mult_erf_ao_with1s(void)


    File : :file:`ao_erf_gauss.irp.f`

    .. code:: fortran

        subroutine NAI_pol_x_mult_erf_ao_with1s(i_ao, j_ao, beta, B_center, mu_in, C_center, ints)



    Computes the following integral :

    $\int_{-\infty}^{infty} dr x * \chi_i(r) \chi_j(r) e^{-\beta (r - B_center)^2} \frac{\erf(\mu | r - R_C | )}{ | r - R_C | }$.

    $\int_{-\infty}^{infty} dr y * \chi_i(r) \chi_j(r) e^{-\beta (r - B_center)^2} \frac{\erf(\mu | r - R_C | )}{ | r - R_C | }$.

    $\int_{-\infty}^{infty} dr z * \chi_i(r) \chi_j(r) e^{-\beta (r - B_center)^2} \frac{\erf(\mu | r - R_C | )}{ | r - R_C | }$.


    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`ao_coef_normalized_ordered_transp`
       * :c:data:`ao_expo_ordered_transp`
       * :c:data:`ao_nucl`
       * :c:data:`ao_power`
       * :c:data:`ao_prim_num`
       * :c:data:`n_pt_max_integrals`
       * :c:data:`nucl_coord`

    Called by:

    .. hlist::
       :columns: 3

       * :c:data:`int2_u_grad1u_x_env2`
       * :c:data:`int2_u_grad1u_x_env2_test`
       * :c:data:`v_ij_u_cst_mu_env_an_old`
       * :c:data:`x_v_ij_erf_rk_cst_mu_env`
       * :c:data:`x_v_ij_erf_rk_cst_mu_env_test`

    Calls:

    .. hlist::
       :columns: 3

       * :c:func:`nai_pol_x_mult_erf_ao`


.. c:function:: void nai_pol_x_mult_erf_ao_with1s_v(void)


    File : :file:`ao_erf_gauss.irp.f`

    .. code:: fortran

        subroutine NAI_pol_x_mult_erf_ao_with1s_v(i_ao, j_ao, beta, B_center, LD_B, mu_in, C_center, LD_C, ints, LD_ints, n_points)



    Computes the following integral :

    $\int_{-\infty}^{infty} dr x * \chi_i(r) \chi_j(r) e^{-\beta (r - B_center)^2} \frac{\erf(\mu | r - R_C | )}{ | r - R_C | }$.

    $\int_{-\infty}^{infty} dr y * \chi_i(r) \chi_j(r) e^{-\beta (r - B_center)^2} \frac{\erf(\mu | r - R_C | )}{ | r - R_C | }$.

    $\int_{-\infty}^{infty} dr z * \chi_i(r) \chi_j(r) e^{-\beta (r - B_center)^2} \frac{\erf(\mu | r - R_C | )}{ | r - R_C | }$.


    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`ao_coef_normalized_ordered_transp`
       * :c:data:`ao_expo_ordered_transp`
       * :c:data:`ao_nucl`
       * :c:data:`ao_power`
       * :c:data:`ao_prim_num`
       * :c:data:`n_pt_max_integrals`
       * :c:data:`nucl_coord`

    Calls:

    .. hlist::
       :columns: 3

       * :c:func:`nai_pol_mult_erf_with1s_v`
       * :c:func:`nai_pol_x_mult_erf_ao_v`


.. c:function:: void nai_pol_x_mult_erf_ao_with1s_v0(void)


    File : :file:`ao_erf_gauss.irp.f`

    .. code:: fortran

        subroutine NAI_pol_x_mult_erf_ao_with1s_v0(i_ao, j_ao, beta, B_center, LD_B, mu_in, C_center, LD_C, ints, LD_ints, n_points)



    Computes the following integral :

    $\int_{-\infty}^{infty} dr x * \chi_i(r) \chi_j(r) e^{-\beta (r - B_center)^2} \frac{\erf(\mu | r - R_C | )}{ | r - R_C | }$.

    $\int_{-\infty}^{infty} dr y * \chi_i(r) \chi_j(r) e^{-\beta (r - B_center)^2} \frac{\erf(\mu | r - R_C | )}{ | r - R_C | }$.

    $\int_{-\infty}^{infty} dr z * \chi_i(r) \chi_j(r) e^{-\beta (r - B_center)^2} \frac{\erf(\mu | r - R_C | )}{ | r - R_C | }$.


    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`ao_coef_normalized_ordered_transp`
       * :c:data:`ao_expo_ordered_transp`
       * :c:data:`ao_nucl`
       * :c:data:`ao_power`
       * :c:data:`ao_prim_num`
       * :c:data:`n_pt_max_integrals`
       * :c:data:`nucl_coord`

    Calls:

    .. hlist::
       :columns: 3

       * :c:func:`nai_pol_mult_erf_with1s_v`
       * :c:func:`nai_pol_x_mult_erf_ao_v0`


.. c:function:: void nai_pol_x_mult_erf_ao_with1s_x(void)


    File : :file:`ao_erf_gauss.irp.f`

    .. code:: fortran

        double precision function NAI_pol_x_mult_erf_ao_with1s_x(i_ao, j_ao, beta, B_center, mu_in, C_center)



    Computes the following integral :

    $\int_{-\infty}^{infty} dr x * \chi_i(r) \chi_j(r) e^{-\beta (r - B_center)^2} \frac{\erf(\mu | r - R_C | )}{ | r - R_C | }$.


    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`ao_coef_normalized_ordered_transp`
       * :c:data:`ao_expo_ordered_transp`
       * :c:data:`ao_nucl`
       * :c:data:`ao_overlap_abs`
       * :c:data:`ao_power`
       * :c:data:`ao_prim_num`
       * :c:data:`n_pt_max_integrals`
       * :c:data:`nucl_coord`


.. c:function:: void nai_pol_x_mult_erf_ao_with1s_y(void)


    File : :file:`ao_erf_gauss.irp.f`

    .. code:: fortran

        double precision function NAI_pol_x_mult_erf_ao_with1s_y(i_ao, j_ao, beta, B_center, mu_in, C_center)



    Computes the following integral :

    $\int_{-\infty}^{infty} dr y * \chi_i(r) \chi_j(r) e^{-\beta (r - B_center)^2} \frac{\erf(\mu | r - R_C | )}{ | r - R_C | }$.


    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`ao_coef_normalized_ordered_transp`
       * :c:data:`ao_expo_ordered_transp`
       * :c:data:`ao_nucl`
       * :c:data:`ao_overlap_abs`
       * :c:data:`ao_power`
       * :c:data:`ao_prim_num`
       * :c:data:`n_pt_max_integrals`
       * :c:data:`nucl_coord`


.. c:function:: void nai_pol_x_mult_erf_ao_with1s_z(void)


    File : :file:`ao_erf_gauss.irp.f`

    .. code:: fortran

        double precision function NAI_pol_x_mult_erf_ao_with1s_z(i_ao, j_ao, beta, B_center, mu_in, C_center)



    Computes the following integral :

    $\int_{-\infty}^{infty} dr z * \chi_i(r) \chi_j(r) e^{-\beta (r - B_center)^2} \frac{\erf(\mu | r - R_C | )}{ | r - R_C | }$.


    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`ao_coef_normalized_ordered_transp`
       * :c:data:`ao_expo_ordered_transp`
       * :c:data:`ao_nucl`
       * :c:data:`ao_overlap_abs`
       * :c:data:`ao_power`
       * :c:data:`ao_prim_num`
       * :c:data:`n_pt_max_integrals`
       * :c:data:`nucl_coord`


.. c:function:: void nai_pol_x_mult_erf_ao_x(void)


    File : :file:`ao_erf_gauss.irp.f`

    .. code:: fortran

        double precision function NAI_pol_x_mult_erf_ao_x(i_ao, j_ao, mu_in, C_center)



    Computes the following integral :

    $\int_{-\infty}^{infty} dr x * \chi_i(r) \chi_j(r) \frac{\erf(\mu | r - R_C | )}{ | r - R_C | }$.


    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`ao_coef_normalized_ordered_transp`
       * :c:data:`ao_expo_ordered_transp`
       * :c:data:`ao_nucl`
       * :c:data:`ao_overlap_abs`
       * :c:data:`ao_power`
       * :c:data:`ao_prim_num`
       * :c:data:`n_pt_max_integrals`
       * :c:data:`nucl_coord`


.. c:function:: void nai_pol_x_mult_erf_ao_y(void)


    File : :file:`ao_erf_gauss.irp.f`

    .. code:: fortran

        double precision function NAI_pol_x_mult_erf_ao_y(i_ao, j_ao, mu_in, C_center)



    Computes the following integral :

    $\int_{-\infty}^{infty} dr y * \chi_i(r) \chi_j(r) \frac{\erf(\mu | r - R_C | )}{ | r - R_C | }$.


    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`ao_coef_normalized_ordered_transp`
       * :c:data:`ao_expo_ordered_transp`
       * :c:data:`ao_nucl`
       * :c:data:`ao_overlap_abs`
       * :c:data:`ao_power`
       * :c:data:`ao_prim_num`
       * :c:data:`n_pt_max_integrals`
       * :c:data:`nucl_coord`


.. c:function:: void nai_pol_x_mult_erf_ao_z(void)


    File : :file:`ao_erf_gauss.irp.f`

    .. code:: fortran

        double precision function NAI_pol_x_mult_erf_ao_z(i_ao, j_ao, mu_in, C_center)



    Computes the following integral :

    $\int_{-\infty}^{infty} dr z * \chi_i(r) \chi_j(r) \frac{\erf(\mu | r - R_C | )}{ | r - R_C | }$.


    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`ao_coef_normalized_ordered_transp`
       * :c:data:`ao_expo_ordered_transp`
       * :c:data:`ao_nucl`
       * :c:data:`ao_overlap_abs`
       * :c:data:`ao_power`
       * :c:data:`ao_prim_num`
       * :c:data:`n_pt_max_integrals`
       * :c:data:`nucl_coord`


.. c:function:: void nai_pol_x_specify_mult_erf_ao(void)


    File : :file:`ao_erf_gauss.irp.f`

    .. code:: fortran

        subroutine NAI_pol_x_specify_mult_erf_ao(i_ao,j_ao,mu_in,C_center,m,ints)


    Computes the following integral :
    $\int_{-\infty}^{infty} dr X(m) * \chi_i(r) \chi_j(r) \frac{\erf(\mu | r - R_C | )}{ | r - R_C | }$.

    if m == 1 X(m) = x, m == 1 X(m) = y, m == 1 X(m) = z

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`ao_coef_normalized_ordered_transp`
       * :c:data:`ao_expo_ordered_transp`
       * :c:data:`ao_nucl`
       * :c:data:`ao_overlap_abs`
       * :c:data:`ao_power`
       * :c:data:`ao_prim_num`
       * :c:data:`n_pt_max_integrals`
       * :c:data:`nucl_coord`


.. c:function:: void num_grad12_j12(void)


    File : :file:`numerical_integ.irp.f`

    .. code:: fortran

        double precision function num_grad12_j12(i, j, ipoint)



    -0.50 x \int r2 \phi_i(2) \phi_j(2) x v2^2 [v1^2 ((grad_1 u12)^2 + (grad_2 u12^2)]) ]


    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`final_grid_points`
       * :c:data:`mu_erf`
       * :c:data:`n_points_final_grid`

    Calls:

    .. hlist::
       :columns: 3

       * :c:func:`grad1_j12_mu`


.. c:function:: void num_int2_grad1_u12_ao(void)


    File : :file:`numerical_integ.irp.f`

    .. code:: fortran

        subroutine num_int2_grad1_u12_ao(i, j, ipoint, integ)



    \int dr2 [-grad_1 u12] \phi_i(r2) \phi_j(r2) x v12_env(r1, r2)


    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`final_grid_points`
       * :c:data:`n_points_final_grid`

    Called by:

    .. hlist::
       :columns: 3

       * :c:func:`test_int2_grad1_u12_ao_num`

    Calls:

    .. hlist::
       :columns: 3

       * :c:func:`grad1_jmu_modif_num`


.. c:function:: void num_int2_grad1u2_grad2u2_env2(void)


    File : :file:`numerical_integ.irp.f`

    .. code:: fortran

        double precision function num_int2_grad1u2_grad2u2_env2(i, j, ipoint)



    \int dr2 \frac{-[erf(mu r12) -1]^2}{4} \phi_i(r2) \phi_j(r2) x v_env(r2)^2


    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`final_grid_points`
       * :c:data:`mu_erf`
       * :c:data:`n_points_final_grid`


.. c:function:: void num_int2_u2_env2(void)


    File : :file:`numerical_integ.irp.f`

    .. code:: fortran

        double precision function num_int2_u2_env2(i, j, ipoint)



    \int dr2 u12^2 \phi_i(r2) \phi_j(r2) x v_env(r2)^2


    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`final_grid_points`
       * :c:data:`n_points_final_grid`


.. c:function:: void num_int2_u_grad1u_total_env2(void)


    File : :file:`numerical_integ.irp.f`

    .. code:: fortran

        subroutine num_int2_u_grad1u_total_env2(i, j, ipoint, integ)



    \int dr2 u12 (grad_1 u12) \phi_i(r2) \phi_j(r2) x v_env(r2)^2


    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`final_grid_points`
       * :c:data:`mu_erf`
       * :c:data:`n_points_final_grid`

    Called by:

    .. hlist::
       :columns: 3

       * :c:func:`test_int2_u_grad1u_total_env2`


.. c:function:: void num_u12_grad1_u12_env_grad1_env(void)


    File : :file:`numerical_integ.irp.f`

    .. code:: fortran

        double precision function num_u12_grad1_u12_env_grad1_env(i, j, ipoint)



    -0.50 x \int r2 \phi_i(2) \phi_j(2) x v2^2 [ 2 u12 v1 (grad_1 u12) . (grad_1 v1) ]


    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`final_grid_points`
       * :c:data:`mu_erf`
       * :c:data:`n_points_final_grid`

    Calls:

    .. hlist::
       :columns: 3

       * :c:func:`grad1_j12_mu`


.. c:function:: void num_u12sq_envsq(void)


    File : :file:`numerical_integ.irp.f`

    .. code:: fortran

        double precision function num_u12sq_envsq(i, j, ipoint)



    -0.50 x \int r2 \phi_i(2) \phi_j(2) x v2^2 [ u12^2 (grad_1 v1)^2 ]


    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`final_grid_points`
       * :c:data:`mu_erf`
       * :c:data:`n_points_final_grid`

    Calls:

    .. hlist::
       :columns: 3

       * :c:func:`grad1_j12_mu`


.. c:function:: void num_v_ij_erf_rk_cst_mu_env(void)


    File : :file:`numerical_integ.irp.f`

    .. code:: fortran

        double precision function num_v_ij_erf_rk_cst_mu_env(i, j, ipoint)



    \int dr2 [erf(mu r12) -1]/r12 \phi_i(r2) \phi_j(r2) x v_env(r2)


    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`final_grid_points`
       * :c:data:`mu_erf`
       * :c:data:`n_points_final_grid`


.. c:function:: void num_v_ij_u_cst_mu_env(void)


    File : :file:`numerical_integ.irp.f`

    .. code:: fortran

        double precision function num_v_ij_u_cst_mu_env(i, j, ipoint)



    \int dr2 u12 \phi_i(r2) \phi_j(r2) x v_env(r2)


    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`final_grid_points`
       * :c:data:`n_points_final_grid`


.. c:function:: void num_x_v_ij_erf_rk_cst_mu_env(void)


    File : :file:`numerical_integ.irp.f`

    .. code:: fortran

        subroutine num_x_v_ij_erf_rk_cst_mu_env(i, j, ipoint, integ)



    \int dr2 [erf(mu r12) -1]/r12 \phi_i(r2) \phi_j(r2) x v_env(r2) x r2


    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`final_grid_points`
       * :c:data:`mu_erf`
       * :c:data:`n_points_final_grid`

    Called by:

    .. hlist::
       :columns: 3

       * :c:func:`test_x_v_ij_erf_rk_cst_mu_env`


.. c:function:: void numerator_psi(void)


    File : :file:`jastrow_psi.irp.f`

    .. code:: fortran

        subroutine numerator_psi(a,b,mos_array_r1,mos_grad_array_r1,mos_array_r2,num, grad_num)



    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`mo_num`

    Called by:

    .. hlist::
       :columns: 3

       * :c:func:`get_grad_r1_jastrow_psi`


.. c:function:: void ortho_assoc_gaus_pol(void)


    File : :file:`assoc_gaus_pol.irp.f`

    .. code:: fortran

        double precision function ortho_assoc_gaus_pol(l1,m1,l2)




.. c:function:: void overlap_abs_gauss_r12(void)


    File : :file:`prim_int_gauss_gauss.irp.f`

    .. code:: fortran

        double precision function overlap_abs_gauss_r12(D_center,delta,A_center,B_center,power_A,power_B,alpha,beta)


    Computes the following integral :

    .. math                      ::

      \int dr exp(-delta (r - D)^2 ) |(x-A_x)^a (x-B_x)^b \exp(-\alpha (x-A_x)^2 - \beta (x-B_x)^2 )|


    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`n_pt_max_integrals`

    Calls:

    .. hlist::
       :columns: 3

       * :c:func:`give_explicit_poly_and_gaussian`
       * :c:func:`overlap_x_abs`


.. c:function:: void overlap_abs_gauss_r12_ao(void)


    File : :file:`ao_gaus_gauss.irp.f`

    .. code:: fortran

        double precision function overlap_abs_gauss_r12_ao(D_center, delta, i, j)


    \int dr AO_i(r) AO_j(r) e^{-delta |r-D_center|^2}

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`ao_coef_normalized_ordered_transp`
       * :c:data:`ao_expo_ordered_transp`
       * :c:data:`ao_nucl`
       * :c:data:`ao_overlap_abs`
       * :c:data:`ao_power`
       * :c:data:`ao_prim_num`
       * :c:data:`nucl_coord`


.. c:function:: void overlap_gauss_r12(void)


    File : :file:`prim_int_gauss_gauss.irp.f`

    .. code:: fortran

        double precision function overlap_gauss_r12(D_center, delta, A_center, B_center, power_A, power_B, alpha, beta)



    Computes the following integral :

    .. math                      ::

      \int dr exp(-delta (r - D)^2 ) (x-A_x)^a (x-B_x)^b \exp(-\alpha (x-A_x)^2 - \beta (x-B_x)^2 )


    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`n_pt_max_integrals`

    Calls:

    .. hlist::
       :columns: 3

       * :c:func:`give_explicit_poly_and_gaussian`
       * :c:func:`overlap_gaussian_xyz`


.. c:function:: void overlap_gauss_r12_all_ao(void)


    File : :file:`ao_gaus_gauss.irp.f`

    .. code:: fortran

        subroutine overlap_gauss_r12_all_ao(D_center,delta,aos_ints)



    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`ao_coef_normalized_ordered_transp`
       * :c:data:`ao_expo_ordered_transp`
       * :c:data:`ao_nucl`
       * :c:data:`ao_num`
       * :c:data:`ao_overlap_abs`
       * :c:data:`ao_power`
       * :c:data:`ao_prim_num`
       * :c:data:`nucl_coord`


.. c:function:: void overlap_gauss_r12_ao(void)


    File : :file:`ao_gaus_gauss.irp.f`

    .. code:: fortran

        double precision function overlap_gauss_r12_ao(D_center, delta, i, j)


    \int dr AO_i(r) AO_j(r) e^{-delta |r-D_center|^2}

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`ao_coef_normalized_ordered_transp`
       * :c:data:`ao_expo_ordered_transp`
       * :c:data:`ao_nucl`
       * :c:data:`ao_overlap_abs`
       * :c:data:`ao_power`
       * :c:data:`ao_prim_num`
       * :c:data:`nucl_coord`


.. c:function:: void overlap_gauss_r12_ao_012(void)


    File : :file:`ao_gaus_gauss.irp.f`

    .. code:: fortran

        subroutine overlap_gauss_r12_ao_012(D_center, delta, i, j, ints)



    Computes the following integrals :

    ints(1) = $\int_{-\infty}^{infty} dr x^0 * \chi_i(r) \chi_j(r) e^{-\delta (r - D_center)^2}

    ints(2) = $\int_{-\infty}^{infty} dr x^1 * \chi_i(r) \chi_j(r) e^{-\delta (r - D_center)^2}
    ints(3) = $\int_{-\infty}^{infty} dr y^1 * \chi_i(r) \chi_j(r) e^{-\delta (r - D_center)^2}
    ints(4) = $\int_{-\infty}^{infty} dr z^1 * \chi_i(r) \chi_j(r) e^{-\delta (r - D_center)^2}

    ints(5) = $\int_{-\infty}^{infty} dr x^2 * \chi_i(r) \chi_j(r) e^{-\delta (r - D_center)^2}
    ints(6) = $\int_{-\infty}^{infty} dr y^2 * \chi_i(r) \chi_j(r) e^{-\delta (r - D_center)^2}
    ints(7) = $\int_{-\infty}^{infty} dr z^2 * \chi_i(r) \chi_j(r) e^{-\delta (r - D_center)^2}


    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`ao_coef_normalized_ordered_transp`
       * :c:data:`ao_expo_ordered_transp`
       * :c:data:`ao_nucl`
       * :c:data:`ao_overlap_abs`
       * :c:data:`ao_power`
       * :c:data:`ao_prim_num`
       * :c:data:`nucl_coord`

    Called by:

    .. hlist::
       :columns: 3

       * :c:data:`ir2_mu_short_du2_0`


.. c:function:: void overlap_gauss_r12_ao_v(void)


    File : :file:`ao_gaus_gauss.irp.f`

    .. code:: fortran

        subroutine overlap_gauss_r12_ao_v(D_center, LD_D, delta, i, j, resv, LD_resv, n_points)



    \int dr AO_i(r) AO_j(r) e^{-delta |r-D_center|^2}

    n_points: nb of integrals <= min(LD_D, LD_resv)


    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`ao_coef_normalized_ordered_transp`
       * :c:data:`ao_expo_ordered_transp`
       * :c:data:`ao_nucl`
       * :c:data:`ao_overlap_abs`
       * :c:data:`ao_power`
       * :c:data:`ao_prim_num`
       * :c:data:`nucl_coord`

    Called by:

    .. hlist::
       :columns: 3

       * :c:func:`overlap_gauss_r12_ao_with1s_v`
       * :c:func:`test_vect_overlap_gauss_r12_ao`

    Calls:

    .. hlist::
       :columns: 3

       * :c:func:`overlap_gauss_r12_v`


.. c:function:: void overlap_gauss_r12_ao_with1s(void)


    File : :file:`ao_gaus_gauss.irp.f`

    .. code:: fortran

        double precision function overlap_gauss_r12_ao_with1s(B_center, beta, D_center, delta, i, j)



    \int dr AO_i(r) AO_j(r) e^{-beta |r-B_center^2|} e^{-delta |r-D_center|^2}


    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`ao_coef_normalized_ordered_transp`
       * :c:data:`ao_expo_ordered_transp`
       * :c:data:`ao_nucl`
       * :c:data:`ao_overlap_abs`
       * :c:data:`ao_power`
       * :c:data:`ao_prim_num`
       * :c:data:`nucl_coord`


.. c:function:: void overlap_gauss_r12_ao_with1s_v(void)


    File : :file:`ao_gaus_gauss.irp.f`

    .. code:: fortran

        subroutine overlap_gauss_r12_ao_with1s_v(B_center, beta, D_center, LD_D, delta, i, j, resv, LD_resv, n_points)



    \int dr AO_i(r) AO_j(r) e^{-beta |r-B_center^2|} e^{-delta |r-D_center|^2}
    using an array of D_centers.


    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`ao_coef_normalized_ordered_transp`
       * :c:data:`ao_expo_ordered_transp`
       * :c:data:`ao_nucl`
       * :c:data:`ao_overlap_abs`
       * :c:data:`ao_power`
       * :c:data:`ao_prim_num`
       * :c:data:`nucl_coord`

    Called by:

    .. hlist::
       :columns: 3

       * :c:data:`int2_grad1u2_grad2u2_env2_test_v`
       * :c:func:`test_vect_overlap_gauss_r12_ao_with1s`

    Calls:

    .. hlist::
       :columns: 3

       * :c:func:`overlap_gauss_r12_ao_v`
       * :c:func:`overlap_gauss_r12_v`


.. c:function:: void overlap_gauss_r12_v(void)


    File : :file:`prim_int_gauss_gauss.irp.f`

    .. code:: fortran

        subroutine overlap_gauss_r12_v(D_center, LD_D, delta, A_center, B_center, power_A, power_B, alpha, beta, rvec, LD_rvec, n_points)



    Computes the following integral :

      \int dr exp(-delta (r - D)^2) (x-A_x)^a (x-B_x)^b \exp(-\alpha (x-A_x)^2 - \beta (x-B_x)^2)
      using an array of D_centers

    n_points: nb of integrals


    Called by:

    .. hlist::
       :columns: 3

       * :c:func:`overlap_gauss_r12_ao_v`
       * :c:func:`overlap_gauss_r12_ao_with1s_v`

    Calls:

    .. hlist::
       :columns: 3

       * :c:func:`give_explicit_poly_and_gaussian_v`
       * :c:func:`overlap_gaussian_xyz_v`


.. c:function:: void overlap_gauss_xyz_r12(void)


    File : :file:`prim_int_gauss_gauss.irp.f`

    .. code:: fortran

        subroutine overlap_gauss_xyz_r12(D_center, delta, A_center, B_center, power_A, power_B, alpha, beta, gauss_ints)


    Computes the following integral :

    .. math::

      gauss_ints(m) = \int dr exp(-delta (r - D)^2 ) * x/y/z (x-A_x)^a (x-B_x)^b \exp(-\alpha (x-A_x)^2 - \beta (x-B_x)^2 )

    with m == 1 ==> x, m == 2 ==> y, m == 3 ==> z

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`n_pt_max_integrals`

    Called by:

    .. hlist::
       :columns: 3

       * :c:func:`overlap_gauss_xyz_r12_ao`

    Calls:

    .. hlist::
       :columns: 3

       * :c:func:`give_explicit_poly_and_gaussian`
       * :c:func:`overlap_gaussian_xyz`


.. c:function:: void overlap_gauss_xyz_r12_ao(void)


    File : :file:`ao_gaus_gauss.irp.f`

    .. code:: fortran

        subroutine overlap_gauss_xyz_r12_ao(D_center,delta,i,j,gauss_ints)


    gauss_ints(m) = \int dr AO_i(r) AO_j(r) x/y/z e^{-delta |r-D_center|^2}

    with m == 1 ==> x, m == 2 ==> y, m == 3 ==> z

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`ao_coef_normalized_ordered_transp`
       * :c:data:`ao_expo_ordered_transp`
       * :c:data:`ao_nucl`
       * :c:data:`ao_overlap_abs`
       * :c:data:`ao_power`
       * :c:data:`ao_prim_num`
       * :c:data:`nucl_coord`

    Calls:

    .. hlist::
       :columns: 3

       * :c:func:`overlap_gauss_xyz_r12`


.. c:function:: void overlap_gauss_xyz_r12_ao_specific(void)


    File : :file:`ao_gaus_gauss.irp.f`

    .. code:: fortran

        double precision function overlap_gauss_xyz_r12_ao_specific(D_center,delta,i,j,mx)


    \int dr AO_i(r) AO_j(r) x/y/z e^{-delta |r-D_center|^2}

    with mx == 1 ==> x, mx == 2 ==> y, mx == 3 ==> z

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`ao_coef_normalized_ordered_transp`
       * :c:data:`ao_expo_ordered_transp`
       * :c:data:`ao_nucl`
       * :c:data:`ao_overlap_abs`
       * :c:data:`ao_power`
       * :c:data:`ao_prim_num`
       * :c:data:`nucl_coord`


.. c:function:: void overlap_gauss_xyz_r12_specific(void)


    File : :file:`prim_int_gauss_gauss.irp.f`

    .. code:: fortran

        double precision function overlap_gauss_xyz_r12_specific(D_center,delta,A_center,B_center,power_A,power_B,alpha,beta,mx)


    Computes the following integral :

    .. math::

       \int dr exp(-delta (r - D)^2 ) * x/y/z (x-A_x)^a (x-B_x)^b \exp(-\alpha (x-A_x)^2 - \beta (x-B_x)^2 )

    with mx == 1 ==> x, mx == 2 ==> y, mx == 3 ==> z

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`n_pt_max_integrals`

    Calls:

    .. hlist::
       :columns: 3

       * :c:func:`give_explicit_poly_and_gaussian`
       * :c:func:`overlap_gaussian_xyz`


.. c:function:: void overlap_stg_gauss(void)


    File : :file:`stg_gauss_int.irp.f`

    .. code:: fortran

        double precision function overlap_stg_gauss(D_center,gam,A_center,B_center,power_A,power_B,alpha,beta)


    Computes the following integral :

    .. math::

      \int dr exp(-gam (r - D)) (x-A_x)^a (x-B_x)^b \exp(-\alpha (x-A_x)^2 - \beta (x-B_x)^2 )


    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`coef_fit_slat_gauss`
       * :c:data:`n_max_fit_slat`

    Calls:

    .. hlist::
       :columns: 3

       * :c:func:`expo_fit_slater_gam`


.. c:function:: void ovlp_stg_gauss_int_phi_ij(void)


    File : :file:`stg_gauss_int.irp.f`

    .. code:: fortran

        double precision function ovlp_stg_gauss_int_phi_ij(D_center,gam,delta,A_center,B_center,power_A,power_B,alpha,beta)


    Computes the following integral :

    .. math::

      \int dr exp(-gam (r - D)) exp(-delta * (r -D)^2) (x-A_x)^a (x-B_x)^b \exp(-\alpha (x-A_x)^2 - \beta (x-B_x)^2 )


    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`coef_fit_slat_gauss`
       * :c:data:`n_max_fit_slat`

    Calls:

    .. hlist::
       :columns: 3

       * :c:func:`expo_fit_slater_gam`


.. c:function:: void phi_j_erf_mu_r_dxyz_phi(void)


    File : :file:`ao_erf_gauss_grad.irp.f`

    .. code:: fortran

        subroutine phi_j_erf_mu_r_dxyz_phi(i,j,mu_in, C_center, dxyz_ints)


    dxyz_ints(1/2/3) = int dr phi_i(r) [erf(mu  |r - C|)/|r-C|]  d/d(x/y/z) phi_i(r)

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`ao_coef_normalized_ordered_transp`
       * :c:data:`ao_expo_ordered_transp`
       * :c:data:`ao_nucl`
       * :c:data:`ao_overlap_abs`
       * :c:data:`ao_power`
       * :c:data:`ao_prim_num`
       * :c:data:`n_pt_max_integrals`
       * :c:data:`nucl_coord`

    Called by:

    .. hlist::
       :columns: 3

       * :c:data:`d_dx_v_ij_erf_rk_cst_mu_tmp`


.. c:function:: void phi_j_erf_mu_r_dxyz_phi_bis(void)


    File : :file:`ao_erf_gauss_grad.irp.f`

    .. code:: fortran

        subroutine phi_j_erf_mu_r_dxyz_phi_bis(i,j,mu_in, C_center, dxyz_ints)


    dxyz_ints(1/2/3) = int dr phi_j(r) [erf(mu  |r - C|)/|r-C|]  d/d(x/y/z) phi_i(r)

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`ao_coef_normalized_ordered_transp`
       * :c:data:`ao_coef_ord_grad_transp`
       * :c:data:`ao_expo_ordered_transp`
       * :c:data:`ao_nucl`
       * :c:data:`ao_overlap_abs`
       * :c:data:`ao_power`
       * :c:data:`ao_prim_num`
       * :c:data:`n_pt_max_integrals`
       * :c:data:`nucl_coord`


.. c:function:: void phi_j_erf_mu_r_phi(void)


    File : :file:`ao_erf_gauss.irp.f`

    .. code:: fortran

        double precision function phi_j_erf_mu_r_phi(i, j, mu_in, C_center)


    phi_j_erf_mu_r_phi  = int dr phi_j(r) [erf(mu  |r - C|)/|r-C|]  phi_i(r)

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`ao_coef_normalized_ordered_transp`
       * :c:data:`ao_expo_ordered_transp`
       * :c:data:`ao_nucl`
       * :c:data:`ao_overlap_abs`
       * :c:data:`ao_power`
       * :c:data:`ao_prim_num`
       * :c:data:`n_pt_max_integrals`
       * :c:data:`nucl_coord`


.. c:function:: void phi_j_erf_mu_r_xyz_dxyz_phi(void)


    File : :file:`ao_erf_gauss_grad.irp.f`

    .. code:: fortran

        subroutine phi_j_erf_mu_r_xyz_dxyz_phi(i,j,mu_in, C_center, dxyz_ints)


    dxyz_ints(1/2/3) = int dr phi_j(r) x/y/z [erf(mu  |r - C|)/|r-C|]  d/d(x/y/z) phi_i(r)

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`ao_coef_normalized_ordered_transp`
       * :c:data:`ao_coef_ord_xyz_grad_transp`
       * :c:data:`ao_expo_ordered_transp`
       * :c:data:`ao_nucl`
       * :c:data:`ao_overlap_abs`
       * :c:data:`ao_power`
       * :c:data:`ao_prim_num`
       * :c:data:`n_pt_max_integrals`
       * :c:data:`nucl_coord`

    Called by:

    .. hlist::
       :columns: 3

       * :c:func:`test_ints_semi_bis`
       * :c:data:`x_d_dx_v_ij_erf_rk_cst_mu_tmp`


.. c:function:: void phi_j_erf_mu_r_xyz_phi(void)


    File : :file:`ao_erf_gauss.irp.f`

    .. code:: fortran

        subroutine phi_j_erf_mu_r_xyz_phi(i,j,mu_in, C_center, xyz_ints)


    xyz_ints(1/2/3) = int dr phi_j(r) [erf(mu  |r - C|)/|r-C|]  x/y/z phi_i(r)

    where phi_i and phi_j are AOs

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`ao_coef_normalized_ordered_transp`
       * :c:data:`ao_expo_ordered_transp`
       * :c:data:`ao_nucl`
       * :c:data:`ao_overlap_abs`
       * :c:data:`ao_power`
       * :c:data:`ao_prim_num`
       * :c:data:`n_pt_max_integrals`
       * :c:data:`nucl_coord`


.. c:function:: void plgndr(void)


    File : :file:`assoc_gaus_pol.irp.f`

    .. code:: fortran

        double precision function plgndr(l,m,x)


    associated Legenre polynom P_l,m(x). Used for the Y_lm(theta,phi)
    Taken from https://iate.oac.uncor.edu/~mario/materia/nr/numrec/f6-8.pdf


.. c:function:: void plot_mu_of_r_mf(void)


    File : :file:`test_mu_of_r_tc.irp.f`

    .. code:: fortran

        subroutine plot_mu_of_r_mf



    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`ezfio_filename`

    Called by:

    .. hlist::
       :columns: 3

       * :c:func:`test_mu_of_r_tc`

    Calls:

    .. hlist::
       :columns: 3

       * :c:func:`mu_of_r_mean_field`
       * :c:func:`mu_of_r_mean_field_tc`


.. c:function:: void pot_j_gauss(void)


    File : :file:`pot_j_gauss.irp.f`

    .. code:: fortran

        double precision function pot_j_gauss(x,mu)


    effective scalar potential associated with the erf_gauss correlation factor

    1/x( 1 - 2 * d/dx j_erf_gauss(x,mu)) - d^2/dx^2 j_erf_gauss(x,mu)) - d/dx d/dx (j_erf_gauss(x,mu))^2


.. c:function:: void pot_j_mu(void)


    File : :file:`pot_j_gauss.irp.f`

    .. code:: fortran

        double precision function pot_j_mu(x,mu)


    effective scalar potential associated with the correlation factor

    1/x( 1 - 2 * d/dx j_erf(x,mu)) - d^2/dx^2 j_erf(x,mu)) - d/dx d/dx (j_erf(x,mu))^2


.. c:function:: void print_aos(void)


    File : :file:`deb_aos.irp.f`

    .. code:: fortran

        subroutine print_aos()



    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`ao_num`
       * :c:data:`aos_grad_in_r_array`
       * :c:data:`aos_in_r_array`
       * :c:data:`aos_in_r_array_qmckl`
       * :c:data:`aos_lapl_in_r_array`
       * :c:data:`final_grid_points`
       * :c:data:`n_points_final_grid`

    Called by:

    .. hlist::
       :columns: 3

       * :c:func:`deb_aos`


.. c:function:: void print_j1ecoef(void)


    File : :file:`print_j1ecoef_info.irp.f`

    .. code:: fortran

        subroutine print_j1ecoef()



    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`ao_l`
       * :c:data:`ao_l_char_space`
       * :c:data:`ao_num`
       * :c:data:`mpi_master`

    Called by:

    .. hlist::
       :columns: 3

       * :c:func:`print_j1ecoef_info`

    Calls:

    .. hlist::
       :columns: 3

       * :c:func:`ezfio_get_tc_hamiltonian_j1e_coef_ao2`
       * :c:func:`ezfio_has_tc_hamiltonian_j1e_coef_ao2`
       * :c:func:`ezfio_set_tc_hamiltonian_j1e_coef_ao2`
       * :c:func:`get_j1e_coef_fit_ao2`


.. c:function:: void print_mos(void)


    File : :file:`deb_mos.irp.f`

    .. code:: fortran

        subroutine print_mos()



    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`final_grid_points`
       * :c:data:`mo_num`
       * :c:data:`mos_grad_in_r_array`
       * :c:data:`mos_in_r_array`
       * :c:data:`mos_in_r_array_qmckl`
       * :c:data:`mos_lapl_in_r_array`
       * :c:data:`n_points_final_grid`

    Called by:

    .. hlist::
       :columns: 3

       * :c:func:`deb_mos`


.. c:function:: void provide_all_three_ints_bi_ortho(void)


    File : :file:`slater_tc_opt.irp.f`

    .. code:: fortran

        subroutine provide_all_three_ints_bi_ortho()


    routine that provides all necessary three-electron integrals

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`double_normal_ord`
       * :c:data:`normal_two_body_bi_orth`
       * :c:data:`pure_three_body_h_tc`
       * :c:data:`three_body_h_tc`
       * :c:data:`three_body_ints_bi_ort`
       * :c:data:`three_e_3_idx_cycle_1_bi_ort`
       * :c:data:`three_e_3_idx_cycle_2_bi_ort`
       * :c:data:`three_e_3_idx_direct_bi_ort`
       * :c:data:`three_e_3_idx_exch12_bi_ort`
       * :c:data:`three_e_3_idx_exch13_bi_ort`
       * :c:data:`three_e_3_idx_exch23_bi_ort`
       * :c:data:`three_e_3_idx_term`
       * :c:data:`three_e_4_idx_direct_bi_ort`
       * :c:data:`three_e_4_idx_direct_bi_ort`
       * :c:data:`three_e_4_idx_direct_bi_ort`
       * :c:data:`three_e_4_idx_direct_bi_ort`
       * :c:data:`three_e_4_idx_term`
       * :c:data:`three_e_5_idx_direct_bi_ort`
       * :c:data:`three_e_5_idx_term`

    Called by:

    .. hlist::
       :columns: 3

       * :c:data:`htilde_matrix_elmt_bi_ortho`

    Calls:

    .. hlist::
       :columns: 3

       * :c:func:`wall_time`


.. c:function:: void read_array_6_index_tensor(void)


    File : :file:`io_6_index_tensor.irp.f`

    .. code:: fortran

        subroutine read_array_6_index_tensor(n_orb,array_tmp,name_file)



    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`ezfio_filename`


.. c:function:: void read_fcidump_3_tc(void)


    File : :file:`io_6_index_tensor.irp.f`

    .. code:: fortran

        subroutine read_fcidump_3_tc(array)



    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`mo_num`


.. c:function:: void remove_duplicates_in_psi_det_tc(void)


    File : :file:`copy_wf.irp.f`

    .. code:: fortran

        subroutine remove_duplicates_in_psi_det_tc(found_duplicates)


    Removes duplicate determinants in the wave function.

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`c0_weight`
       * :c:data:`n_det`
       * :c:data:`n_int`
       * :c:data:`psi_det`
       * :c:data:`psi_det_sorted_bit_tc`
       * :c:data:`psi_det_sorted_tc`
       * :c:data:`psi_l_coef_bi_ortho`
       * :c:data:`psi_det_sorted_bit_tc`
       * :c:data:`psi_r_coef_bi_ortho`
       * :c:data:`psi_det_sorted_bit_tc`

    Called by:

    .. hlist::
       :columns: 3

       * :c:func:`copy_h_apply_buffer_to_wf_tc`

    Touches:

    .. hlist::
       :columns: 3

       * :c:data:`n_det`
       * :c:data:`c0_weight`
       * :c:data:`psi_det`
       * :c:data:`psi_det_sorted_bit_tc`
       * :c:data:`psi_l_coef_bi_ortho`
       * :c:data:`psi_det_sorted_bit_tc`
       * :c:data:`psi_r_coef_bi_ortho`
       * :c:data:`psi_det_sorted_bit_tc`


.. c:function:: void routine_deb_denom(void)


    File : :file:`deb_j_psi.irp.f`

    .. code:: fortran

        subroutine routine_deb_denom



    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`a_boys`
       * :c:data:`final_grid_points`
       * :c:data:`mo_num`
       * :c:data:`n_points_final_grid`

    Calls:

    .. hlist::
       :columns: 3

       * :c:func:`denom_jpsi`
       * :c:func:`give_all_mos_and_grad_at_r`


.. c:function:: void routine_deb_j_psi(void)


    File : :file:`deb_j_psi.irp.f`

    .. code:: fortran

        subroutine routine_deb_j_psi



    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`final_grid_points`
       * :c:data:`n_points_final_grid`

    Called by:

    .. hlist::
       :columns: 3

       * :c:func:`deb_j_psi`

    Calls:

    .. hlist::
       :columns: 3

       * :c:func:`get_grad_r1_jastrow_psi`


.. c:function:: void routine_fit(void)


    File : :file:`test_non_h_ints.irp.f`

    .. code:: fortran

        subroutine routine_fit



    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`mu_erf`


.. c:function:: void routine_print(void)


    File : :file:`plot_mu_of_r.irp.f`

    .. code:: fortran

        subroutine routine_print



    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`ezfio_filename`

    Called by:

    .. hlist::
       :columns: 3

       * :c:func:`plot_mu_of_r`

    Calls:

    .. hlist::
       :columns: 3

       * :c:func:`grad_mu_of_r_mean_field`


.. c:function:: void routine_test_mu_of_r(void)


    File : :file:`deb_j_mu_of_r.irp.f`

    .. code:: fortran

        subroutine routine_test_mu_of_r



    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`final_grid_points`
       * :c:data:`n_points_final_grid`

    Calls:

    .. hlist::
       :columns: 3

       * :c:func:`grad_mu_of_r_mean_field`


.. c:function:: void routine_test_mu_of_r_tot(void)


    File : :file:`deb_j_mu_of_r.irp.f`

    .. code:: fortran

        subroutine routine_test_mu_of_r_tot



    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`final_grid_points`
       * :c:data:`n_points_final_grid`

    Called by:

    .. hlist::
       :columns: 3

       * :c:func:`deb_j_bump`
       * :c:func:`deb_j_gauss`
       * :c:func:`deb_j_mu_of_r`

    Calls:

    .. hlist::
       :columns: 3

       * :c:func:`get_j_sum_mu_of_r`
       * :c:func:`grad_j_sum_mu_of_r`


.. c:function:: void single_htilde_mu_mat_fock_bi_ortho(void)


    File : :file:`slater_tc_opt_single.irp.f`

    .. code:: fortran

        subroutine  single_htilde_mu_mat_fock_bi_ortho(Nint, key_j, key_i, hmono, htwoe, hthree, htot)



     <key_j |H_tilde | key_i> for single excitation ONLY FOR ONE- AND TWO-BODY TERMS
    !
    ! WARNING !!

     Non hermitian !!


    Called by:

    .. hlist::
       :columns: 3

       * :c:func:`htilde_mu_mat_opt_bi_ortho`

    Calls:

    .. hlist::
       :columns: 3

       * :c:func:`bitstring_to_list_ab`
       * :c:func:`decode_exc`
       * :c:func:`get_excitation_degree`
       * :c:func:`get_single_excitation`
       * :c:func:`get_single_excitation_from_fock_tc`


.. c:function:: void single_htilde_mu_mat_fock_bi_ortho_no_3e(void)


    File : :file:`slater_tc_opt_single.irp.f`

    .. code:: fortran

        subroutine  single_htilde_mu_mat_fock_bi_ortho_no_3e(Nint, key_j, key_i, htot)


     <key_j |H_tilde | key_i> for single excitation ONLY FOR ONE- AND TWO-BODY TERMS
    !
    ! WARNING !!

     Non hermitian !!

    Called by:

    .. hlist::
       :columns: 3

       * :c:func:`htilde_mu_mat_opt_bi_ortho_no_3e`

    Calls:

    .. hlist::
       :columns: 3

       * :c:func:`bitstring_to_list_ab`
       * :c:func:`decode_exc`
       * :c:func:`get_excitation_degree`
       * :c:func:`get_single_excitation`
       * :c:func:`get_single_excitation_from_fock_tc_no_3e`


.. c:function:: void single_htilde_mu_mat_fock_bi_ortho_no_3e_both(void)


    File : :file:`slater_tc_opt_single.irp.f`

    .. code:: fortran

        subroutine  single_htilde_mu_mat_fock_bi_ortho_no_3e_both(Nint, key_j, key_i, hji,hij)


     <key_j |H_tilde | key_i> and <key_i |H_tilde | key_j> for single excitation ONLY FOR ONE- AND TWO-BODY TERMS
    !
    ! WARNING !!

     Non hermitian !!

    Called by:

    .. hlist::
       :columns: 3

       * :c:func:`htilde_mu_mat_opt_bi_ortho_no_3e_both`

    Calls:

    .. hlist::
       :columns: 3

       * :c:func:`bitstring_to_list_ab`
       * :c:func:`decode_exc`
       * :c:func:`get_excitation_degree`
       * :c:func:`get_single_excitation`
       * :c:func:`get_single_excitation_from_fock_tc_no_3e_both`


.. c:function:: void slater_fit_gam(void)


    File : :file:`fit_slat_gauss.irp.f`

    .. code:: fortran

        double precision function slater_fit_gam(x,gam)


    fit of the function exp(-gam * x) with gaussian functions

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`coef_fit_slat_gauss`
       * :c:data:`n_max_fit_slat`


.. c:function:: void spher_harm_func(void)


    File : :file:`spher_harm_func.irp.f`

    .. code:: fortran

        subroutine spher_harm_func(l,m,theta,phi,re_ylm, im_ylm)


    Y_lm(theta,phi) with -l<m<+l


    Called by:

    .. hlist::
       :columns: 3

       * :c:func:`spher_harm_func_r3`

    Calls:

    .. hlist::
       :columns: 3

       * :c:func:`spher_harm_func_m_pos`


.. c:function:: void spher_harm_func_expl(void)


    File : :file:`spher_harm_func.irp.f`

    .. code:: fortran

        subroutine spher_harm_func_expl(l,m,theta,phi,re_ylm, im_ylm)


    Y_lm(theta,phi) with -l<m<+l and 0<= l <=2



.. c:function:: void spher_harm_func_m_pos(void)


    File : :file:`spher_harm_func.irp.f`

    .. code:: fortran

        subroutine spher_harm_func_m_pos(l,m,theta,phi,re_ylm, im_ylm)


    Y_lm(theta,phi) with m >0


    Called by:

    .. hlist::
       :columns: 3

       * :c:func:`spher_harm_func`
       * :c:func:`test_brutal_spheric`


.. c:function:: void spher_harm_func_r3(void)


    File : :file:`spher_harm_func.irp.f`

    .. code:: fortran

        subroutine spher_harm_func_r3(r,l,m,re_ylm, im_ylm)



    Called by:

    .. hlist::
       :columns: 3

       * :c:func:`test_spher_harm`

    Calls:

    .. hlist::
       :columns: 3

       * :c:func:`cartesian_to_spherical`
       * :c:func:`spher_harm_func`


.. c:function:: void sym_3_e_int_from_6_idx_tensor(void)


    File : :file:`symmetrized_3_e_int.irp.f`

    .. code:: fortran

        double precision function sym_3_e_int_from_6_idx_tensor(n, l, k, m, j, i)


    returns all good combinations of permutations of integrals with the good signs

    for a given (k^dagger l^dagger n^dagger m j i)  <nlk|L|mji> when all indices have the same spins

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`mo_l_coef`
       * :c:data:`mo_r_coef`
       * :c:data:`three_body_ints_bi_ort`


.. c:function:: void tc_grid_block_size(void)


    File : :file:`tc_integ_num.irp.f`

    .. code:: fortran

        integer*8 function tc_grid_block_size(n)



    Number of points r1 treated together when n arrays of size
    n_points_extra_final_grid are needed for each r1.

    The buffers use at most 4 GB, and less if the memory left by
    qp_max_mem is smaller.


    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`n_points_extra_final_grid`
       * :c:data:`n_points_final_grid`
       * :c:data:`qp_max_mem`

    Calls:

    .. hlist::
       :columns: 3

       * :c:func:`total_memory`


.. c:function:: void test_assoc_leg_pol(void)


    File : :file:`routines_test.irp.f`

    .. code:: fortran

        subroutine test_assoc_leg_pol


    Test for the associated Legendre Polynoms. The test is done through the orthogonality condition.


.. c:function:: void test_brutal_spheric(void)


    File : :file:`routines_test.irp.f`

    .. code:: fortran

        subroutine test_brutal_spheric


     Test for the <Y_l1,m1|Y_l2,m2> = delta_m1,m2 delta_l1,l2 using the following two dimentional integration

       \int_0^2pi d Phi \int_-1^+1 d(cos(Theta)) Y_l1,m1^*(Theta,Phi) Y_l2,m2(Theta,Phi)

    =  \int_0^2pi d Phi \int_0^pi dTheta sin(Theta)  Y_l1,m1^*(Theta,Phi) Y_l2,m2(Theta,Phi)

     Allows to test for the general functions "spher_harm_func_m_pos" with "spher_harm_func_expl"

    Calls:

    .. hlist::
       :columns: 3

       * :c:func:`spher_harm_func_m_pos`


.. c:function:: void test_cart(void)


    File : :file:`routines_test.irp.f`

    .. code:: fortran

        subroutine test_cart


    test for the cartesian --> spherical change of coordinates

    test the routine "cartesian_to_spherical" such that the polar angle theta ranges in [0,pi]

    and the asymuthal angle phi ranges in [0,2pi]

    Calls:

    .. hlist::
       :columns: 3

       * :c:func:`cartesian_to_spherical`


.. c:function:: void test_env_nucl(void)


    File : :file:`debug_fit.irp.f`

    .. code:: fortran

        subroutine test_env_nucl()



    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`env_val`
       * :c:data:`final_grid_points`
       * :c:data:`n_points_final_grid`


.. c:function:: void test_fit_coef_a1(void)


    File : :file:`test_non_h_ints.irp.f`

    .. code:: fortran

        subroutine test_fit_coef_A1()



    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`ao_num`
       * :c:data:`aos_in_r_array_transp`
       * :c:data:`final_grid_points`
       * :c:data:`n_points_final_grid`

    Calls:

    .. hlist::
       :columns: 3

       * :c:func:`dgemm`
       * :c:func:`wall_time`


.. c:function:: void test_fit_coef_inv(void)


    File : :file:`test_non_h_ints.irp.f`

    .. code:: fortran

        subroutine test_fit_coef_inv()



    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`ao_num`
       * :c:data:`aos_in_r_array_transp`
       * :c:data:`final_grid_points`
       * :c:data:`n_points_final_grid`

    Calls:

    .. hlist::
       :columns: 3

       * :c:func:`dgemm`
       * :c:func:`dgesvd`
       * :c:func:`get_pseudo_inverse`
       * :c:func:`wall_time`


.. c:function:: void test_fit_coef_testinva(void)


    File : :file:`test_non_h_ints.irp.f`

    .. code:: fortran

        subroutine test_fit_coef_testinvA()



    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`ao_num`
       * :c:data:`aos_in_r_array_transp`
       * :c:data:`final_grid_points`
       * :c:data:`n_points_final_grid`

    Called by:

    .. hlist::
       :columns: 3

       * :c:func:`test_non_h_ints`

    Calls:

    .. hlist::
       :columns: 3

       * :c:func:`get_pseudo_inverse`
       * :c:func:`wall_time`


.. c:function:: void test_fit_u(void)


    File : :file:`debug_fit.irp.f`

    .. code:: fortran

        subroutine test_fit_u()



    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`expo_gauss_j_mu_x`
       * :c:data:`final_grid_points`
       * :c:data:`n_max_fit_slat`
       * :c:data:`n_points_final_grid`


.. c:function:: void test_fit_u2(void)


    File : :file:`debug_fit.irp.f`

    .. code:: fortran

        subroutine test_fit_u2()



    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`expo_gauss_j_mu_x_2`
       * :c:data:`final_grid_points`
       * :c:data:`n_max_fit_slat`
       * :c:data:`n_points_final_grid`


.. c:function:: void test_fit_ugradu(void)


    File : :file:`debug_fit.irp.f`

    .. code:: fortran

        subroutine test_fit_ugradu()



    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`expo_gauss_j_mu_1_erf`
       * :c:data:`final_grid_points`
       * :c:data:`n_max_fit_slat`
       * :c:data:`n_points_final_grid`

    Calls:

    .. hlist::
       :columns: 3

       * :c:func:`grad1_j12_mu`


.. c:function:: void test_grad12_j12(void)


    File : :file:`debug_integ_jmu_modif.irp.f`

    .. code:: fortran

        subroutine test_grad12_j12()



    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`ao_num`
       * :c:data:`grad12_j12`
       * :c:data:`n_points_final_grid`


.. c:function:: void test_grad1_u12_withsq_num(void)


    File : :file:`debug_fit.irp.f`

    .. code:: fortran

        subroutine test_grad1_u12_withsq_num()



    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`grad1_u12_num`
       * :c:data:`grad1_u12_num`
       * :c:data:`n_points_extra_final_grid`
       * :c:data:`n_points_final_grid`

    Called by:

    .. hlist::
       :columns: 3

       * :c:func:`debug_fit`

    Calls:

    .. hlist::
       :columns: 3

       * :c:func:`get_grad1_u12_withsq_r1_seq`


.. c:function:: void test_grad_env_nucl(void)


    File : :file:`debug_fit.irp.f`

    .. code:: fortran

        subroutine test_grad_env_nucl()



    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`env_grad`
       * :c:data:`final_grid_points`
       * :c:data:`n_points_final_grid`


.. c:function:: void test_grad_f_mean_field(void)


    File : :file:`test_mu_of_r_tc.irp.f`

    .. code:: fortran

        subroutine test_grad_f_mean_field



    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`final_grid_points`
       * :c:data:`n_points_final_grid`

    Called by:

    .. hlist::
       :columns: 3

       * :c:func:`test_mu_of_r_tc`

    Calls:

    .. hlist::
       :columns: 3

       * :c:func:`get_f_mf_ab`
       * :c:func:`get_grad_f_mf_ab`


.. c:function:: void test_grad_mu_mf(void)


    File : :file:`test_mu_of_r_tc.irp.f`

    .. code:: fortran

        subroutine test_grad_mu_mf



    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`final_grid_points`
       * :c:data:`n_points_final_grid`

    Called by:

    .. hlist::
       :columns: 3

       * :c:func:`test_mu_of_r_tc`

    Calls:

    .. hlist::
       :columns: 3

       * :c:func:`grad_mu_of_r_mean_field`
       * :c:func:`mu_of_r_mean_field`


.. c:function:: void test_int2_grad1_u12_ao(void)


    File : :file:`test_non_h_ints.irp.f`

    .. code:: fortran

        subroutine test_int2_grad1_u12_ao()



    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`ao_num`
       * :c:data:`int2_grad1_u12_ao`
       * :c:data:`int2_grad1_u12_ao_num_1shot`
       * :c:data:`n_points_final_grid`


.. c:function:: void test_int2_grad1_u12_ao_num(void)


    File : :file:`debug_integ_jmu_modif.irp.f`

    .. code:: fortran

        subroutine test_int2_grad1_u12_ao_num()



    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`ao_num`
       * :c:data:`int2_grad1_u12_ao`
       * :c:data:`n_points_final_grid`

    Calls:

    .. hlist::
       :columns: 3

       * :c:func:`num_int2_grad1_u12_ao`


.. c:function:: void test_int2_grad1_u12_square_ao(void)


    File : :file:`test_non_h_ints.irp.f`

    .. code:: fortran

        subroutine test_int2_grad1_u12_square_ao()



    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`ao_num`
       * :c:data:`int2_grad1_u12_ao_num_1shot`
       * :c:data:`int2_grad1_u12_square_ao`
       * :c:data:`int2_grad1_u12_ao_num_1shot`
       * :c:data:`n_points_final_grid`


.. c:function:: void test_int2_grad1u2_grad2u2_env2(void)


    File : :file:`debug_integ_jmu_modif.irp.f`

    .. code:: fortran

        subroutine test_int2_grad1u2_grad2u2_env2()



    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`ao_num`
       * :c:data:`int2_grad1u2_grad2u2_env2`
       * :c:data:`n_points_final_grid`


.. c:function:: void test_int2_u2_env2(void)


    File : :file:`debug_integ_jmu_modif.irp.f`

    .. code:: fortran

        subroutine test_int2_u2_env2()



    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`ao_num`
       * :c:data:`int2_u2_env2`
       * :c:data:`n_points_final_grid`


.. c:function:: void test_int2_u_grad1u_total_env2(void)


    File : :file:`debug_integ_jmu_modif.irp.f`

    .. code:: fortran

        subroutine test_int2_u_grad1u_total_env2()



    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`ao_num`
       * :c:data:`final_grid_points`
       * :c:data:`int2_u_grad1u_env2`
       * :c:data:`int2_u_grad1u_x_env2`
       * :c:data:`n_points_final_grid`

    Calls:

    .. hlist::
       :columns: 3

       * :c:func:`num_int2_u_grad1u_total_env2`


.. c:function:: void test_ints_semi_bis(void)


    File : :file:`xyz_grad_xyz_ao_pol.irp.f`

    .. code:: fortran

        subroutine test_ints_semi_bis



    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`ao_num`
       * :c:data:`final_grid_points`
       * :c:data:`n_points_final_grid`

    Calls:

    .. hlist::
       :columns: 3

       * :c:func:`give_all_aos_and_grad_at_r`
       * :c:func:`phi_j_erf_mu_r_xyz_dxyz_phi`


.. c:function:: void test_ipp(void)


    File : :file:`test_non_h_ints.irp.f`

    .. code:: fortran

        subroutine test_ipp()



    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`ao_num`
       * :c:data:`aos_grad_in_r_array_transp_bis`
       * :c:data:`aos_in_r_array_transp`
       * :c:data:`env_square_grad`
       * :c:data:`final_grid_points`
       * :c:data:`int2_u2_env2`
       * :c:data:`n_points_final_grid`
       * :c:data:`u12_grad1_u12_env_grad1_env`

    Calls:

    .. hlist::
       :columns: 3

       * :c:func:`dgemm`
       * :c:func:`i_grade_gradu_naive1`
       * :c:func:`i_grade_gradu_naive2`
       * :c:func:`i_grade_gradu_naive3`
       * :c:func:`i_grade_gradu_naive4`
       * :c:func:`i_grade_gradu_seminaive`


.. c:function:: void test_ir2_mu_long_du_0(void)


    File : :file:`debug_integ_jmu_modif.irp.f`

    .. code:: fortran

        subroutine test_Ir2_Mu_long_Du_0()



    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`ao_num`
       * :c:data:`ir2_mu_long_du_0`
       * :c:data:`n_points_final_grid`
       * :c:data:`v_ij_erf_rk_cst_mu_env`


.. c:function:: void test_j1e_fit_ao(void)


    File : :file:`test_non_h_ints.irp.f`

    .. code:: fortran

        subroutine test_j1e_fit_ao()



    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`ao_num`
       * :c:data:`aos_grad_in_r_array`
       * :c:data:`elec_alpha_num`
       * :c:data:`elec_beta_num`
       * :c:data:`elec_num`
       * :c:data:`int2_grad1_u2e_ao`
       * :c:data:`mo_coef`
       * :c:data:`n_points_final_grid`

    Calls:

    .. hlist::
       :columns: 3

       * :c:func:`dgemm`
       * :c:func:`dgemv`
       * :c:func:`get_j1e_coef_fit_ao`


.. c:function:: void test_j1e_grad(void)


    File : :file:`test_non_h_ints.irp.f`

    .. code:: fortran

        subroutine test_j1e_grad()



    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`ao_num`
       * :c:data:`elec_alpha_num`
       * :c:data:`elec_beta_num`
       * :c:data:`elec_num`
       * :c:data:`int2_grad1_u2e_ao`
       * :c:data:`j1e_gradx`
       * :c:data:`mo_coef`
       * :c:data:`n_points_final_grid`

    Calls:

    .. hlist::
       :columns: 3

       * :c:func:`dgemm`


.. c:function:: void test_pol_xyz(void)


    File : :file:`xyz_grad_xyz_ao_pol.irp.f`

    .. code:: fortran

        subroutine test_pol_xyz



    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`ao_num`
       * :c:data:`final_grid_points`
       * :c:data:`n_points_final_grid`

    Calls:

    .. hlist::
       :columns: 3

       * :c:func:`give_all_aos_and_grad_at_r`
       * :c:func:`grad_phi_ao`
       * :c:func:`xyz_grad_phi_ao`
       * :c:func:`xyz_phi_ao`


.. c:function:: void test_spher_harm(void)


    File : :file:`routines_test.irp.f`

    .. code:: fortran

        subroutine test_spher_harm


    routine to test the generic spherical harmonics routine "spher_harm_func_r3" from R^3 --> C

    We test <Y_l1,m1|Y_l2,m2> = delta_m1,m2 delta_l1,l2

    The test is done through the integration on a sphere with the Lebedev grid.

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`angular_quadrature_points`
       * :c:data:`n_points_radial_grid`

    Calls:

    .. hlist::
       :columns: 3

       * :c:func:`cartesian_to_spherical`
       * :c:func:`spher_harm_func_r3`


.. c:function:: void test_tc_grad_and_lapl_ao_new(void)


    File : :file:`test_non_h_ints.irp.f`

    .. code:: fortran

        subroutine test_tc_grad_and_lapl_ao_new()



    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`ao_num`
       * :c:data:`ezfio_filename`
       * :c:data:`tc_grad_and_lapl_ao_new`


.. c:function:: void test_tc_grad_square_ao_new(void)


    File : :file:`test_non_h_ints.irp.f`

    .. code:: fortran

        subroutine test_tc_grad_square_ao_new()



    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`ao_num`
       * :c:data:`aos_grad_in_r_array_transp_bis`
       * :c:data:`aos_in_r_array_transp`
       * :c:data:`env_square_grad`
       * :c:data:`env_type`
       * :c:data:`ezfio_filename`
       * :c:data:`final_grid_points`
       * :c:data:`int2_grad1_u12_ao`
       * :c:data:`int2_grad1_u12_square_ao`
       * :c:data:`int2_u2_env2`
       * :c:data:`j1e_type`
       * :c:data:`j2e_type`
       * :c:data:`n_points_final_grid`
       * :c:data:`tc_grad_square_ao_new`
       * :c:data:`tc_integ_type`
       * :c:data:`use_ipp`


.. c:function:: void test_u12_grad1_u12_env_grad1_env(void)


    File : :file:`debug_integ_jmu_modif.irp.f`

    .. code:: fortran

        subroutine test_u12_grad1_u12_env_grad1_env()



    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`ao_num`
       * :c:data:`n_points_final_grid`
       * :c:data:`u12_grad1_u12_env_grad1_env`


.. c:function:: void test_u12sq_envsq(void)


    File : :file:`debug_integ_jmu_modif.irp.f`

    .. code:: fortran

        subroutine test_u12sq_envsq()



    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`ao_num`
       * :c:data:`n_points_final_grid`
       * :c:data:`u12sq_envsq`


.. c:function:: void test_v_ij_erf_rk_cst_mu_env(void)


    File : :file:`debug_integ_jmu_modif.irp.f`

    .. code:: fortran

        subroutine test_v_ij_erf_rk_cst_mu_env()



    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`ao_num`
       * :c:data:`n_points_final_grid`
       * :c:data:`v_ij_erf_rk_cst_mu_env`


.. c:function:: void test_v_ij_u_cst_mu_env(void)


    File : :file:`debug_integ_jmu_modif.irp.f`

    .. code:: fortran

        subroutine test_v_ij_u_cst_mu_env()



    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`ao_num`
       * :c:data:`n_points_final_grid`
       * :c:data:`v_ij_u_cst_mu_env_fit`


.. c:function:: void test_v_ij_u_cst_mu_env_an(void)


    File : :file:`test_non_h_ints.irp.f`

    .. code:: fortran

        subroutine test_v_ij_u_cst_mu_env_an()



    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`ao_num`
       * :c:data:`n_points_final_grid`
       * :c:data:`v_ij_u_cst_mu_env_an`
       * :c:data:`v_ij_u_cst_mu_env_an_old`


.. c:function:: void test_vect_overlap_gauss_r12_ao(void)


    File : :file:`debug_integ_jmu_modif.irp.f`

    .. code:: fortran

        subroutine test_vect_overlap_gauss_r12_ao()



    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`ao_num`
       * :c:data:`expo_gauss_j_mu_x_2`
       * :c:data:`final_grid_points`
       * :c:data:`final_grid_points_transp`
       * :c:data:`mu_erf`
       * :c:data:`n_points_final_grid`

    Calls:

    .. hlist::
       :columns: 3

       * :c:func:`overlap_gauss_r12_ao_v`


.. c:function:: void test_vect_overlap_gauss_r12_ao_with1s(void)


    File : :file:`debug_integ_jmu_modif.irp.f`

    .. code:: fortran

        subroutine test_vect_overlap_gauss_r12_ao_with1s()



    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`ao_num`
       * :c:data:`expo_gauss_j_mu_x_2`
       * :c:data:`final_grid_points`
       * :c:data:`final_grid_points_transp`
       * :c:data:`list_env1s_square_coef`
       * :c:data:`mu_erf`
       * :c:data:`n_points_final_grid`

    Calls:

    .. hlist::
       :columns: 3

       * :c:func:`overlap_gauss_r12_ao_with1s_v`


.. c:function:: void test_x_v_ij_erf_rk_cst_mu_env(void)


    File : :file:`debug_integ_jmu_modif.irp.f`

    .. code:: fortran

        subroutine test_x_v_ij_erf_rk_cst_mu_env()



    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`ao_num`
       * :c:data:`n_points_final_grid`
       * :c:data:`x_v_ij_erf_rk_cst_mu_env`

    Calls:

    .. hlist::
       :columns: 3

       * :c:func:`num_x_v_ij_erf_rk_cst_mu_env`


.. c:function:: void three_comp_fock_elem(void)


    File : :file:`slater_tc_opt_single.irp.f`

    .. code:: fortran

        subroutine three_comp_fock_elem(Nint, key_i, h_fock, p_fock, ispin_fock, hthree)



    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`elec_num`
       * :c:data:`fock_a_tot_3e_bi_orth`
       * :c:data:`fock_b_tot_3e_bi_orth`
       * :c:data:`ref_bitmask`

    Called by:

    .. hlist::
       :columns: 3

       * :c:func:`get_single_excitation_from_fock_tc`

    Calls:

    .. hlist::
       :columns: 3

       * :c:func:`bitstring_to_list_ab`
       * :c:func:`fock_a_tc_operator`
       * :c:func:`fock_ac_tc_operator`


.. c:function:: void three_comp_two_e_elem(void)


    File : :file:`slater_tc_opt_double.irp.f`

    .. code:: fortran

        subroutine three_comp_two_e_elem(key_i,h1,h2,p1,p2,s1,s2,hthree)



    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`eff_2_e_from_3_e_aa`
       * :c:data:`eff_2_e_from_3_e_ab`
       * :c:data:`eff_2_e_from_3_e_bb`
       * :c:data:`n_int`
       * :c:data:`ref_bitmask`
       * :c:data:`three_e_5_idx_direct_bi_ort`
       * :c:data:`three_e_double_parrallel_spin_prov`

    Called by:

    .. hlist::
       :columns: 3

       * :c:func:`double_htilde_mu_mat_fock_bi_ortho`

    Calls:

    .. hlist::
       :columns: 3

       * :c:func:`bitstring_to_list_ab`


.. c:function:: void three_e_5_idx_exch12_bi_ort(void)


    File : :file:`three_body_ijmkl.irp.f`

    .. code:: fortran

        double precision function three_e_5_idx_exch12_bi_ort(m,l,i,k,j) result(integral)



    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`three_e_5_idx_direct_bi_ort`


.. c:function:: void three_e_diag_parrallel_spin(void)


    File : :file:`symmetrized_3_e_int.irp.f`

    .. code:: fortran

        double precision function three_e_diag_parrallel_spin(m, j, i)



    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`mo_l_coef`
       * :c:data:`mo_r_coef`
       * :c:data:`three_e_3_idx_cycle_1_bi_ort`
       * :c:data:`three_e_3_idx_cycle_2_bi_ort`
       * :c:data:`three_e_3_idx_direct_bi_ort`
       * :c:data:`three_e_3_idx_exch12_bi_ort`
       * :c:data:`three_e_3_idx_exch13_bi_ort`
       * :c:data:`three_e_3_idx_exch23_bi_ort`


.. c:function:: void three_e_double_parrallel_spin(void)


    File : :file:`symmetrized_3_e_int.irp.f`

    .. code:: fortran

        double precision function three_e_double_parrallel_spin(m,l,j,k,i)



    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`three_e_5_idx_direct_bi_ort`


.. c:function:: void three_e_single_parrallel_spin(void)


    File : :file:`symmetrized_3_e_int.irp.f`

    .. code:: fortran

        double precision function three_e_single_parrallel_spin(m,j,k,i)



    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`three_e_4_idx_direct_bi_ort`


.. c:function:: void triple_htilde_mu_mat_fock_bi_ortho(void)


    File : :file:`h_mat_triple.irp.f`

    .. code:: fortran

        subroutine triple_htilde_mu_mat_fock_bi_ortho(Nint, key_j, key_i, hmono, htwoe, hthree, htot)


     <key_j | H_tilde | key_i> for triple excitation
    !
    ! WARNING !!

     Genuine triple excitations of the same spin are not yet implemented

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`n_int`
       * :c:data:`three_body_ints_bi_ort`

    Called by:

    .. hlist::
       :columns: 3

       * :c:func:`h_tc_s2_dagger_u_0_with_pure_three`
       * :c:func:`h_tc_s2_dagger_u_0_with_pure_three_omp`
       * :c:func:`h_tc_s2_u_0_with_pure_three`
       * :c:func:`h_tc_s2_u_0_with_pure_three_omp`
       * :c:func:`htilde_mu_mat_opt_bi_ortho`

    Calls:

    .. hlist::
       :columns: 3

       * :c:func:`get_excitation_general`


.. c:function:: void u_0_h_tc_u_0(void)


    File : :file:`h_tc_u0.irp.f`

    .. code:: fortran

        subroutine u_0_H_tc_u_0(e_0,u_0,n,keys_tmp,Nint,N_st,sze, do_right)


    Computes $E_0 = \frac{\langle u_0 | H_TC | u_0 \rangle}{\langle u_0 | u_0 \rangle}$

    n : number of determinants

    if do_right == True then you compute H_TC |Psi>, else H_TC^T |Psi>

    Calls:

    .. hlist::
       :columns: 3

       * :c:func:`h_tc_u_0_nstates_openmp`


.. c:function:: void wigner_radius(void)


    File : :file:`j_bump.irp.f`

    .. code:: fortran

        double precision function wigner_radius(rho)




.. c:function:: void write_array_6_index_tensor(void)


    File : :file:`io_6_index_tensor.irp.f`

    .. code:: fortran

        subroutine write_array_6_index_tensor(n_orb,array_tmp,name_file)



    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`ezfio_filename`


.. c:function:: void xyz_grad_phi_ao(void)


    File : :file:`xyz_grad_xyz_ao_pol.irp.f`

    .. code:: fortran

        subroutine xyz_grad_phi_ao(r,i_ao,xyz_grad_phi)



    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`ao_coef_ord_xyz_grad_transp`
       * :c:data:`ao_expo_ordered_transp`
       * :c:data:`ao_nucl`
       * :c:data:`ao_power`
       * :c:data:`ao_prim_num`
       * :c:data:`nucl_coord`

    Called by:

    .. hlist::
       :columns: 3

       * :c:func:`test_pol_xyz`


.. c:function:: void xyz_phi_ao(void)


    File : :file:`xyz_grad_xyz_ao_pol.irp.f`

    .. code:: fortran

        subroutine xyz_phi_ao(r,i_ao,xyz_phi)



    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`ao_coef_normalized_ordered_transp`
       * :c:data:`ao_expo_ordered_transp`
       * :c:data:`ao_nucl`
       * :c:data:`ao_power`
       * :c:data:`ao_prim_num`
       * :c:data:`coef_xyz_ao`
       * :c:data:`nucl_coord`

    Called by:

    .. hlist::
       :columns: 3

       * :c:func:`test_pol_xyz`
