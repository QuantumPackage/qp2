.. _module_dft_utils_in_r:

.. program:: dft_utils_in_r

.. default-role:: option

==============
dft_utils_in_r
==============

Quantities of the |DFT| calculation evaluated in real space, on the
Becke numerical grid.

The |AOs|, the |MOs|, the density and its derivatives are evaluated
at each point of the grid and stored, as these quantities are used
and re-used by the different |DFT| modules (see the
:ref:`module_becke_numerical_grid` module for the grid).

The main providers for this module are:

* `aos_in_r_array`: values of the |AO| basis on the grid points
  (`ao_in_r.irp.f`)
* `mos_in_r_array`: values of the |MO| basis on the grid points
  (`mo_in_r.irp.f`)
* `one_e_dm_and_grad_alpha_in_r` and
  `one_e_dm_and_grad_beta_in_r`: the spin densities and their
  gradients on the grid points (`dm_in_r.irp.f`)
* `alpha_dens_kin_in_r` and `beta_dens_kin_in_r`: the kinetic
  densities (`kin_dens.irp.f`)
* the dipole moments on the grid (`dipole_becke.irp.f`) and the
  gradient integrals (`ints_grad.irp.f`)



Providers
---------

.. c:var:: double alpha_dens_kin_in_r


    File : :file:`dft_utils_in_r/mo_in_r.irp.f`

    .. code:: fortran

        double precision, allocatable	:: alpha_dens_kin_in_r	(n_points_final_grid)
        double precision, allocatable	:: beta_dens_kin_in_r	(n_points_final_grid)


    alpha_dens_kin_in_r(i) = alpha kinetic energy density at the ith
    grid point: 0.5 * sum over j = 1, elec_alpha_num of the squared
    norm of the gradient of the jth MO

    beta_dens_kin_in_r(i) = same for j = 1, elec_beta_num

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`elec_alpha_num`
       * :c:data:`elec_beta_num`
       * :c:data:`mos_grad_in_r_array_tranp`
       * :c:data:`n_points_final_grid`



.. c:var:: double ao_abs_int_grid


    File : :file:`dft_utils_in_r/ao_prod_mlti_pl.irp.f`

    .. code:: fortran

        double precision, allocatable	:: ao_abs_int_grid	(ao_num)


    ao_abs_int_grid(i) = \int dr \|phi_i(r) \|

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`ao_num`
       * :c:data:`aos_in_r_array`
       * :c:data:`final_grid_points`
       * :c:data:`n_points_final_grid`



.. c:var:: double ao_overlap_abs_grid


    File : :file:`dft_utils_in_r/ao_prod_mlti_pl.irp.f`

    .. code:: fortran

        double precision, allocatable	:: ao_overlap_abs_grid	(ao_num,ao_num)


    ao_overlap_abs_grid(j,i) = \int dr \|phi_i(r) phi_j(r)\|

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`ao_num`
       * :c:data:`aos_in_r_array`
       * :c:data:`final_grid_points`
       * :c:data:`n_points_final_grid`

    Needed by:

    .. hlist::
       :columns: 3

       * :c:data:`ao_prod_center`
       * :c:data:`ao_prod_sigma`
       * :c:data:`int2_u_grad1u_env2_test`
       * :c:data:`n_pts_grid_ao_prod`
       * :c:data:`v_ij_erf_rk_cst_mu_env_test`
       * :c:data:`v_ij_u_cst_mu_env_ng_1_test`
       * :c:data:`v_ij_u_cst_mu_env_test`
       * :c:data:`x_v_ij_erf_rk_cst_mu_env_test`


.. c:var:: double ao_prod_abs_r


    File : :file:`dft_utils_in_r/ao_prod_mlti_pl.irp.f`

    .. code:: fortran

        double precision, allocatable	:: ao_prod_abs_r	(ao_num,ao_num)


    ao_prod_abs_r(i,j) = \int \|phi_i(r) phi_j(r)\| dsqrt((x - <\|i\|x\|j\|>)^2 + (y - <\|i\|y\|j\|>)^2 +(z - <\|i\|z\|j\|>)^2) / \int \|phi_i(r) phi_j(r)\|


    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`ao_num`
       * :c:data:`ao_prod_center`
       * :c:data:`aos_in_r_array`
       * :c:data:`final_grid_points`
       * :c:data:`n_points_final_grid`

    Needed by:

    .. hlist::
       :columns: 3

       * :c:data:`ao_prod_sigma`


.. c:var:: double ao_prod_center


    File : :file:`dft_utils_in_r/ao_prod_mlti_pl.irp.f`

    .. code:: fortran

        double precision, allocatable	:: ao_prod_center	(3,ao_num,ao_num)


    ao_prod_center(1:3,j,i) = \int dr \|phi_i(r) phi_j(r)\| x/y/z / \int \|phi_i(r) phi_j(r)\|

    if \int \|phi_i(r) phi_j(r)\| < 1.d-10 then ao_prod_center = 10000.

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`ao_num`
       * :c:data:`ao_overlap_abs_grid`
       * :c:data:`aos_in_r_array`
       * :c:data:`final_grid_points`
       * :c:data:`n_points_final_grid`

    Needed by:

    .. hlist::
       :columns: 3

       * :c:data:`ao_prod_abs_r`
       * :c:data:`ao_prod_dist_grid`
       * :c:data:`n_pts_grid_ao_prod`
       * :c:data:`x_v_ij_erf_rk_cst_mu_env_test`


.. c:var:: double ao_prod_dist_grid


    File : :file:`dft_utils_in_r/ao_prod_mlti_pl.irp.f`

    .. code:: fortran

        double precision, allocatable	:: ao_prod_dist_grid	(ao_num,ao_num,n_points_final_grid)


    ao_prod_dist_grid(j,i,ipoint) = distance between the center of \|phi_i(r) phi_j(r)\| and the grid point r(ipoint)

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`ao_num`
       * :c:data:`ao_prod_center`
       * :c:data:`final_grid_points`
       * :c:data:`n_points_final_grid`



.. c:var:: double ao_prod_sigma


    File : :file:`dft_utils_in_r/ao_prod_mlti_pl.irp.f`

    .. code:: fortran

        double precision, allocatable	:: ao_prod_sigma	(ao_num,ao_num)


    Gaussian exponent reproducing the product \|chi_i(r) chi_j(r)\|

    Therefore \|chi_i(r) chi_j(r)\|  \approx e^{-ao_prod_sigma(j,i) (r - ao_prod_center(1:3,j,i))**2}

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`ao_num`
       * :c:data:`ao_overlap_abs_grid`
       * :c:data:`ao_prod_abs_r`

    Needed by:

    .. hlist::
       :columns: 3

       * :c:data:`n_pts_grid_ao_prod`
       * :c:data:`x_v_ij_erf_rk_cst_mu_env_test`


.. c:var:: double aos_grad_in_r_array


    File : :file:`dft_utils_in_r/ao_in_r.irp.f`

    .. code:: fortran

        double precision, allocatable	:: aos_grad_in_r_array	(ao_num,n_points_final_grid,3)



    aos_grad_in_r_array(i,j,k) = value of the kth component of the gradient of ith ao on the jth grid point

    k = 1 : x, k= 2, y, k  3, z


    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`ao_coef_normalized_ordered_transp_per_nucl`
       * :c:data:`ao_expo_ordered_transp_per_nucl`
       * :c:data:`ao_num`
       * :c:data:`ao_power_ordered_transp_per_nucl`
       * :c:data:`ao_prim_num`
       * :c:data:`final_grid_points`
       * :c:data:`n_points_final_grid`
       * :c:data:`nucl_aos_transposed`
       * :c:data:`nucl_coord`
       * :c:data:`nucl_n_aos`
       * :c:data:`nucl_num`
       * :c:data:`use_cgtos`

    Needed by:

    .. hlist::
       :columns: 3

       * :c:data:`aos_grad_in_r_array_transp`
       * :c:data:`aos_grad_in_r_array_transp_3`
       * :c:data:`aos_grad_in_r_array_transp_bis`
       * :c:data:`j1e_gradx`
       * :c:data:`mos_grad_in_r_array`
       * :c:data:`mos_l_grad_in_r_array`
       * :c:data:`mos_r_grad_in_r_array`


.. c:var:: double aos_grad_in_r_array_extra


    File : :file:`dft_utils_in_r/ao_in_r.irp.f`

    .. code:: fortran

        double precision, allocatable	:: aos_grad_in_r_array_extra	(ao_num,n_points_extra_final_grid,3)


    aos_grad_in_r_array_extra(i,j,k) = value of the kth component of the
    gradient of the ith ao on the jth grid point of the EXTRA grid

    k = 1 : x, k = 2 : y, k = 3 : z

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`ao_coef_normalized_ordered_transp_per_nucl`
       * :c:data:`ao_expo_ordered_transp_per_nucl`
       * :c:data:`ao_num`
       * :c:data:`ao_power_ordered_transp_per_nucl`
       * :c:data:`ao_prim_num`
       * :c:data:`final_grid_points_extra`
       * :c:data:`n_points_extra_final_grid`
       * :c:data:`nucl_aos_transposed`
       * :c:data:`nucl_coord`
       * :c:data:`nucl_n_aos`
       * :c:data:`nucl_num`
       * :c:data:`use_cgtos`



.. c:var:: double aos_grad_in_r_array_transp


    File : :file:`dft_utils_in_r/ao_in_r.irp.f`

    .. code:: fortran

        double precision, allocatable	:: aos_grad_in_r_array_transp	(3,ao_num,n_points_final_grid)


    aos_grad_in_r_array_transp(k,i,j)   = value of the kth component of the gradient of jth ao on the ith grid point

    k = 1 : x, k= 2, y, k  3, z

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`ao_num`
       * :c:data:`aos_grad_in_r_array`
       * :c:data:`n_points_final_grid`



.. c:var:: double aos_grad_in_r_array_transp_3


    File : :file:`dft_utils_in_r/ao_in_r.irp.f`

    .. code:: fortran

        double precision, allocatable	:: aos_grad_in_r_array_transp_3	(3,n_points_final_grid,ao_num)


    Transposed gradients


    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`ao_num`
       * :c:data:`aos_grad_in_r_array`
       * :c:data:`n_points_final_grid`



.. c:var:: double aos_grad_in_r_array_transp_bis


    File : :file:`dft_utils_in_r/ao_in_r.irp.f`

    .. code:: fortran

        double precision, allocatable	:: aos_grad_in_r_array_transp_bis	(n_points_final_grid,ao_num,3)


    Transposed gradients


    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`ao_num`
       * :c:data:`aos_grad_in_r_array`
       * :c:data:`n_points_final_grid`

    Needed by:

    .. hlist::
       :columns: 3

       * :c:data:`ao_non_hermit_term_chemist`
       * :c:data:`ao_two_e_tc_tot`
       * :c:data:`tc_grad_and_lapl_ao_new`
       * :c:data:`tc_grad_and_lapl_ao_test`
       * :c:data:`tc_grad_square_ao_new`


.. c:var:: double aos_in_r_array


    File : :file:`dft_utils_in_r/ao_in_r.irp.f`

    .. code:: fortran

        double precision, allocatable	:: aos_in_r_array	(ao_num,n_points_final_grid)


    aos_in_r_array(i,j) = value of the ith ao on the jth grid point

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`ao_coef_normalized_ordered_transp_per_nucl`
       * :c:data:`ao_expo_ordered_transp_per_nucl`
       * :c:data:`ao_num`
       * :c:data:`ao_power_ordered_transp_per_nucl`
       * :c:data:`ao_prim_num`
       * :c:data:`final_grid_points`
       * :c:data:`n_points_final_grid`
       * :c:data:`nucl_aos_transposed`
       * :c:data:`nucl_coord`
       * :c:data:`nucl_n_aos`
       * :c:data:`nucl_num`
       * :c:data:`use_cgtos`

    Needed by:

    .. hlist::
       :columns: 3

       * :c:data:`ao_abs_int_grid`
       * :c:data:`ao_overlap_abs_grid`
       * :c:data:`ao_prod_abs_r`
       * :c:data:`ao_prod_center`
       * :c:data:`aos_in_r_array_transp`
       * :c:data:`f_hf_cholesky_sparse_bis`
       * :c:data:`j1e_gradx`
       * :c:data:`mu_of_r_projector_ao_prod`


.. c:var:: double aos_in_r_array_extra


    File : :file:`dft_utils_in_r/ao_in_r.irp.f`

    .. code:: fortran

        double precision, allocatable	:: aos_in_r_array_extra	(ao_num,n_points_extra_final_grid)


    aos_in_r_array_extra(i,j)        = value of the ith ao on the jth grid point of the EXTRA grid

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`ao_coef_normalized_ordered_transp_per_nucl`
       * :c:data:`ao_expo_ordered_transp_per_nucl`
       * :c:data:`ao_num`
       * :c:data:`ao_power_ordered_transp_per_nucl`
       * :c:data:`ao_prim_num`
       * :c:data:`final_grid_points_extra`
       * :c:data:`n_points_extra_final_grid`
       * :c:data:`nucl_aos_transposed`
       * :c:data:`nucl_coord`
       * :c:data:`nucl_n_aos`
       * :c:data:`nucl_num`
       * :c:data:`use_cgtos`

    Needed by:

    .. hlist::
       :columns: 3

       * :c:data:`aos_in_r_array_extra_transp`
       * :c:data:`int2_grad1_u12_ao_num`
       * :c:data:`int2_grad1_u12_ao_num_1shot`
       * :c:data:`int2_grad1_u2e_ao`
       * :c:data:`int2_u2e_ao`


.. c:var:: double aos_in_r_array_extra_transp


    File : :file:`dft_utils_in_r/ao_in_r.irp.f`

    .. code:: fortran

        double precision, allocatable	:: aos_in_r_array_extra_transp	(n_points_extra_final_grid,ao_num)


    aos_in_r_array_extra_transp(i,j) = value of the jth ao on the ith grid point of the EXTRA grid

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`ao_num`
       * :c:data:`aos_in_r_array_extra`
       * :c:data:`n_points_extra_final_grid`

    Needed by:

    .. hlist::
       :columns: 3

       * :c:data:`int2_grad1_u12_ao_num`
       * :c:data:`int2_grad1_u12_ao_num_1shot`
       * :c:data:`int2_grad1_u2e_ao`
       * :c:data:`int2_u2e_ao`
       * :c:data:`list_comb_thr_b2_coef`
       * :c:data:`list_comb_thr_b2_size`
       * :c:data:`list_comb_thr_b3_coef`
       * :c:data:`list_comb_thr_b3_size`


.. c:var:: double aos_in_r_array_transp


    File : :file:`dft_utils_in_r/ao_in_r.irp.f`

    .. code:: fortran

        double precision, allocatable	:: aos_in_r_array_transp	(n_points_final_grid,ao_num)


    aos_in_r_array_transp(i,j) = value of the jth ao on the ith grid point

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`ao_num`
       * :c:data:`aos_in_r_array`
       * :c:data:`n_points_final_grid`

    Needed by:

    .. hlist::
       :columns: 3

       * :c:data:`ao_non_hermit_term_chemist`
       * :c:data:`ao_two_e_tc_tot`
       * :c:data:`j1e_gradx`
       * :c:data:`tc_grad_and_lapl_ao_new`
       * :c:data:`tc_grad_and_lapl_ao_test`
       * :c:data:`tc_grad_square_ao_new`
       * :c:data:`tc_grad_square_ao_test`
       * :c:data:`tc_grad_square_ao_test_ref`


.. c:var:: double aos_lapl_in_r_array


    File : :file:`dft_utils_in_r/ao_in_r.irp.f`

    .. code:: fortran

        double precision, allocatable	:: aos_lapl_in_r_array	(3,ao_num,n_points_final_grid)


    aos_lapl_in_r_array(i,j,k)   = value of the kth component of the laplacian of jth ao on the ith grid point

    k = 1 : x, k= 2, y, k  3, z

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`ao_coef_normalized_ordered_transp_per_nucl`
       * :c:data:`ao_expo_ordered_transp_per_nucl`
       * :c:data:`ao_num`
       * :c:data:`ao_power_ordered_transp_per_nucl`
       * :c:data:`ao_prim_num`
       * :c:data:`final_grid_points`
       * :c:data:`n_points_final_grid`
       * :c:data:`nucl_aos_transposed`
       * :c:data:`nucl_coord`
       * :c:data:`nucl_n_aos`
       * :c:data:`nucl_num`
       * :c:data:`use_cgtos`

    Needed by:

    .. hlist::
       :columns: 3

       * :c:data:`aos_lapl_in_r_array_transp`


.. c:var:: double aos_lapl_in_r_array_transp


    File : :file:`dft_utils_in_r/ao_in_r.irp.f`

    .. code:: fortran

        double precision, allocatable	:: aos_lapl_in_r_array_transp	(ao_num,n_points_final_grid,3)


    aos_lapl_in_r_array_transp(i,j,k) = value of the kth component of the
    laplacian of the ith ao on the jth grid point

    k = 1 : x, k = 2 : y, k = 3 : z

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`ao_num`
       * :c:data:`aos_lapl_in_r_array`
       * :c:data:`n_points_final_grid`

    Needed by:

    .. hlist::
       :columns: 3

       * :c:data:`mos_lapl_in_r_array`


.. c:var:: double beta_dens_kin_in_r


    File : :file:`dft_utils_in_r/mo_in_r.irp.f`

    .. code:: fortran

        double precision, allocatable	:: alpha_dens_kin_in_r	(n_points_final_grid)
        double precision, allocatable	:: beta_dens_kin_in_r	(n_points_final_grid)


    alpha_dens_kin_in_r(i) = alpha kinetic energy density at the ith
    grid point: 0.5 * sum over j = 1, elec_alpha_num of the squared
    norm of the gradient of the jth MO

    beta_dens_kin_in_r(i) = same for j = 1, elec_beta_num

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`elec_alpha_num`
       * :c:data:`elec_beta_num`
       * :c:data:`mos_grad_in_r_array_tranp`
       * :c:data:`n_points_final_grid`



.. c:var:: double elec_alpha_num_grid_becke


    File : :file:`dft_utils_in_r/dm_in_r.irp.f`

    .. code:: fortran

        double precision, allocatable	:: elec_beta_num_grid_becke	(N_states)
        double precision, allocatable	:: elec_alpha_num_grid_becke	(N_states)
        double precision, allocatable	:: elec_num_grid_becke	(N_states)


    number of electrons when the one-e alpha/beta densities are numerically integrated on the DFT grid

    !!!!! WARNING !!!! if no_core_density = .True. then all core electrons are removed

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`final_grid_points`
       * :c:data:`n_points_final_grid`
       * :c:data:`n_states`
       * :c:data:`one_e_dm_and_grad_alpha_in_r`

    Needed by:

    .. hlist::
       :columns: 3

       * :c:data:`mu_average_proj`
       * :c:data:`mu_average_prov`


.. c:var:: double elec_beta_num_grid_becke


    File : :file:`dft_utils_in_r/dm_in_r.irp.f`

    .. code:: fortran

        double precision, allocatable	:: elec_beta_num_grid_becke	(N_states)
        double precision, allocatable	:: elec_alpha_num_grid_becke	(N_states)
        double precision, allocatable	:: elec_num_grid_becke	(N_states)


    number of electrons when the one-e alpha/beta densities are numerically integrated on the DFT grid

    !!!!! WARNING !!!! if no_core_density = .True. then all core electrons are removed

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`final_grid_points`
       * :c:data:`n_points_final_grid`
       * :c:data:`n_states`
       * :c:data:`one_e_dm_and_grad_alpha_in_r`

    Needed by:

    .. hlist::
       :columns: 3

       * :c:data:`mu_average_proj`
       * :c:data:`mu_average_prov`


.. c:var:: double elec_num_grid_becke


    File : :file:`dft_utils_in_r/dm_in_r.irp.f`

    .. code:: fortran

        double precision, allocatable	:: elec_beta_num_grid_becke	(N_states)
        double precision, allocatable	:: elec_alpha_num_grid_becke	(N_states)
        double precision, allocatable	:: elec_num_grid_becke	(N_states)


    number of electrons when the one-e alpha/beta densities are numerically integrated on the DFT grid

    !!!!! WARNING !!!! if no_core_density = .True. then all core electrons are removed

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`final_grid_points`
       * :c:data:`n_points_final_grid`
       * :c:data:`n_states`
       * :c:data:`one_e_dm_and_grad_alpha_in_r`

    Needed by:

    .. hlist::
       :columns: 3

       * :c:data:`mu_average_proj`
       * :c:data:`mu_average_prov`


.. c:var:: double kinetic_density_generalized


    File : :file:`dft_utils_in_r/kin_dens.irp.f`

    .. code:: fortran

        double precision, allocatable	:: kinetic_density_generalized	(n_points_final_grid)


    kinetic_density_generalized(p) = generalized kinetic energy density
    at the pth grid point: 0.5 times the double sum over MOs (i,j) of
    the MO density matrix element one_e_dm_mo_for_dft(j,i,1) (alpha +
    beta, state 1) times the scalar product of the MO gradients

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`mo_num`
       * :c:data:`mos_grad_in_r_array_tranp`
       * :c:data:`n_points_final_grid`
       * :c:data:`one_e_dm_mo_for_dft`



.. c:var:: double mo_dipole_x_becke


    File : :file:`dft_utils_in_r/dipole_becke.irp.f`

    .. code:: fortran

        double precision, allocatable	:: mo_dipole_x_becke	(mo_num,mo_num)
        double precision, allocatable	:: mo_dipole_y_becke	(mo_num,mo_num)
        double precision, allocatable	:: mo_dipole_z_becke	(mo_num,mo_num)


    mo_dipole_x_becke(i,j) = the x-component of the MO dipole matrix
    element between MO i and MO j, evaluated by quadrature on the
    Becke grid as sum over grid points of x * weight * MO_i * MO_j

    mo_dipole_y_becke and mo_dipole_z_becke are the y and z components

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`final_grid_points`
       * :c:data:`mo_num`
       * :c:data:`mos_in_r_array_transp`
       * :c:data:`n_points_final_grid`

    Needed by:

    .. hlist::
       :columns: 3

       * :c:data:`mo_prop_dipole_x`


.. c:var:: double mo_dipole_y_becke


    File : :file:`dft_utils_in_r/dipole_becke.irp.f`

    .. code:: fortran

        double precision, allocatable	:: mo_dipole_x_becke	(mo_num,mo_num)
        double precision, allocatable	:: mo_dipole_y_becke	(mo_num,mo_num)
        double precision, allocatable	:: mo_dipole_z_becke	(mo_num,mo_num)


    mo_dipole_x_becke(i,j) = the x-component of the MO dipole matrix
    element between MO i and MO j, evaluated by quadrature on the
    Becke grid as sum over grid points of x * weight * MO_i * MO_j

    mo_dipole_y_becke and mo_dipole_z_becke are the y and z components

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`final_grid_points`
       * :c:data:`mo_num`
       * :c:data:`mos_in_r_array_transp`
       * :c:data:`n_points_final_grid`

    Needed by:

    .. hlist::
       :columns: 3

       * :c:data:`mo_prop_dipole_x`


.. c:var:: double mo_dipole_z_becke


    File : :file:`dft_utils_in_r/dipole_becke.irp.f`

    .. code:: fortran

        double precision, allocatable	:: mo_dipole_x_becke	(mo_num,mo_num)
        double precision, allocatable	:: mo_dipole_y_becke	(mo_num,mo_num)
        double precision, allocatable	:: mo_dipole_z_becke	(mo_num,mo_num)


    mo_dipole_x_becke(i,j) = the x-component of the MO dipole matrix
    element between MO i and MO j, evaluated by quadrature on the
    Becke grid as sum over grid points of x * weight * MO_i * MO_j

    mo_dipole_y_becke and mo_dipole_z_becke are the y and z components

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`final_grid_points`
       * :c:data:`mo_num`
       * :c:data:`mos_in_r_array_transp`
       * :c:data:`n_points_final_grid`

    Needed by:

    .. hlist::
       :columns: 3

       * :c:data:`mo_prop_dipole_x`


.. c:var:: double mo_grad_ints


    File : :file:`dft_utils_in_r/ints_grad.irp.f`

    .. code:: fortran

        double precision, allocatable	:: mo_grad_ints	(mo_num,mo_num,3)


    mo_grad_ints(i,j,m) = <phi_i^MO | d/dx | phi_j^MO>

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`final_grid_points`
       * :c:data:`mo_num`
       * :c:data:`mos_grad_in_r_array`
       * :c:data:`mos_in_r_array`
       * :c:data:`n_points_final_grid`

    Needed by:

    .. hlist::
       :columns: 3

       * :c:data:`mo_grad_ints_transp`


.. c:var:: double mo_grad_ints_transp


    File : :file:`dft_utils_in_r/ints_grad.irp.f`

    .. code:: fortran

        double precision, allocatable	:: mo_grad_ints_transp	(3,mo_num,mo_num)


    mo_grad_ints(i,j,m) = <phi_i^MO | d/dx | phi_j^MO>

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`mo_grad_ints`
       * :c:data:`mo_num`



.. c:var:: double mos_grad_in_r_array


    File : :file:`dft_utils_in_r/mo_in_r.irp.f`

    .. code:: fortran

        double precision, allocatable	:: mos_grad_in_r_array	(mo_num,n_points_final_grid,3)


    mos_grad_in_r_array(i,j,k)          = value of the kth component of the gradient of ith mo on the jth grid point

    mos_grad_in_r_array_transp(i,j,k)   = value of the kth component of the gradient of jth mo on the ith grid point

    k = 1 : x, k= 2, y, k  3, z

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`ao_num`
       * :c:data:`aos_grad_in_r_array`
       * :c:data:`mo_coef_transp`
       * :c:data:`mo_num`
       * :c:data:`n_points_final_grid`

    Needed by:

    .. hlist::
       :columns: 3

       * :c:data:`core_inact_act_mos_grad_in_r_array`
       * :c:data:`mo_grad_ints`
       * :c:data:`mos_grad_in_r_array_tranp`
       * :c:data:`mos_grad_in_r_array_transp_3`
       * :c:data:`mos_grad_in_r_array_transp_bis`


.. c:var:: double mos_grad_in_r_array_tranp


    File : :file:`dft_utils_in_r/mo_in_r.irp.f`

    .. code:: fortran

        double precision, allocatable	:: mos_grad_in_r_array_tranp	(3,mo_num,n_points_final_grid)


    mos_grad_in_r_array_transp(i,j,k)   = value of the kth component of the gradient of jth mo on the ith grid point

    k = 1 : x, k= 2, y, k  3, z

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`mo_num`
       * :c:data:`mos_grad_in_r_array`
       * :c:data:`n_points_final_grid`

    Needed by:

    .. hlist::
       :columns: 3

       * :c:data:`alpha_dens_kin_in_r`
       * :c:data:`kinetic_density_generalized`


.. c:var:: double mos_grad_in_r_array_transp_3


    File : :file:`dft_utils_in_r/mo_in_r.irp.f`

    .. code:: fortran

        double precision, allocatable	:: mos_grad_in_r_array_transp_3	(3,n_points_final_grid,mo_num)


    Transposed gradients


    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`mo_num`
       * :c:data:`mos_grad_in_r_array`
       * :c:data:`n_points_final_grid`



.. c:var:: double mos_grad_in_r_array_transp_bis


    File : :file:`dft_utils_in_r/mo_in_r.irp.f`

    .. code:: fortran

        double precision, allocatable	:: mos_grad_in_r_array_transp_bis	(n_points_final_grid,mo_num,3)


    Transposed gradients


    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`mo_num`
       * :c:data:`mos_grad_in_r_array`
       * :c:data:`n_points_final_grid`



.. c:var:: double mos_in_r_array


    File : :file:`dft_utils_in_r/mo_in_r.irp.f`

    .. code:: fortran

        double precision, allocatable	:: mos_in_r_array	(mo_num,n_points_final_grid)


    mos_in_r_array(i,j)        = value of the ith mo on the jth grid point

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`ao_num`
       * :c:data:`final_grid_points`
       * :c:data:`mo_coef_transp`
       * :c:data:`mo_num`
       * :c:data:`n_points_final_grid`

    Needed by:

    .. hlist::
       :columns: 3

       * :c:data:`basis_mos_in_r_array`
       * :c:data:`mo_grad_ints`


.. c:var:: double mos_in_r_array_extra_omp


    File : :file:`dft_utils_in_r/mo_in_r.irp.f`

    .. code:: fortran

        double precision, allocatable	:: mos_in_r_array_extra_omp	(mo_num,n_points_extra_final_grid)


    mos_in_r_array_extra(i,j)        = value of the ith mo on the jth grid point on the EXTRA GRID

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`ao_num`
       * :c:data:`final_grid_points_extra`
       * :c:data:`mo_coef_transp`
       * :c:data:`mo_num`
       * :c:data:`n_points_extra_final_grid`

    Needed by:

    .. hlist::
       :columns: 3

       * :c:data:`mos_in_r_array_extra_transp`


.. c:var:: double mos_in_r_array_extra_transp


    File : :file:`dft_utils_in_r/mo_in_r.irp.f`

    .. code:: fortran

        double precision, allocatable	:: mos_in_r_array_extra_transp	(n_points_extra_final_grid,mo_num)


    mos_in_r_array_extra_transp(i,j) = value of the jth mo on the ith grid point

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`mo_num`
       * :c:data:`mos_in_r_array_extra_omp`
       * :c:data:`n_points_extra_final_grid`



.. c:var:: double mos_in_r_array_omp


    File : :file:`dft_utils_in_r/mo_in_r.irp.f`

    .. code:: fortran

        double precision, allocatable	:: mos_in_r_array_omp	(mo_num,n_points_final_grid)


    mos_in_r_array(i,j)        = value of the ith mo on the jth grid point

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`ao_num`
       * :c:data:`final_grid_points`
       * :c:data:`mo_coef_transp`
       * :c:data:`mo_num`
       * :c:data:`n_points_final_grid`

    Needed by:

    .. hlist::
       :columns: 3

       * :c:data:`f_hf_cholesky_sparse`
       * :c:data:`f_hf_cholesky_sparse_bis`
       * :c:data:`mos_in_r_array_transp`
       * :c:data:`mos_times_cholesky_r1`
       * :c:data:`mos_times_cholesky_r2`
       * :c:data:`mu_of_r_projector_mo`
       * :c:data:`on_top_hf_grid`


.. c:var:: double mos_in_r_array_transp


    File : :file:`dft_utils_in_r/mo_in_r.irp.f`

    .. code:: fortran

        double precision, allocatable	:: mos_in_r_array_transp	(n_points_final_grid,mo_num)


    mos_in_r_array_transp(i,j) = value of the jth mo on the ith grid point

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`mo_num`
       * :c:data:`mos_in_r_array_omp`
       * :c:data:`n_points_final_grid`

    Needed by:

    .. hlist::
       :columns: 3

       * :c:data:`act_mos_in_r_array`
       * :c:data:`core_inact_act_mos_in_r_array`
       * :c:data:`core_mos_in_r_array`
       * :c:data:`inact_mos_in_r_array`
       * :c:data:`mo_dipole_x_becke`
       * :c:data:`virt_mos_in_r_array`


.. c:var:: double mos_lapl_in_r_array


    File : :file:`dft_utils_in_r/mo_in_r.irp.f`

    .. code:: fortran

        double precision, allocatable	:: mos_lapl_in_r_array	(mo_num,n_points_final_grid,3)


    mos_lapl_in_r_array(i,j,k)          = value of the kth component of the laplacian of ith mo on the jth grid point

    k = 1 : x, k= 2, y, k  3, z

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`ao_num`
       * :c:data:`aos_lapl_in_r_array_transp`
       * :c:data:`mo_coef_transp`
       * :c:data:`mo_num`
       * :c:data:`n_points_final_grid`

    Needed by:

    .. hlist::
       :columns: 3

       * :c:data:`mos_lapl_in_r_array_tranp`


.. c:var:: double mos_lapl_in_r_array_tranp


    File : :file:`dft_utils_in_r/mo_in_r.irp.f`

    .. code:: fortran

        double precision, allocatable	:: mos_lapl_in_r_array_tranp	(3,mo_num,n_points_final_grid)


    mos_lapl_in_r_array_transp(i,j,k)   = value of the kth component of the laplient of jth mo on the ith grid point

    k = 1 : x, k= 2, y, k  3, z

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`mo_num`
       * :c:data:`mos_lapl_in_r_array`
       * :c:data:`n_points_final_grid`



.. c:var:: double one_e_dm_and_grad_alpha_in_r


    File : :file:`dft_utils_in_r/dm_in_r.irp.f`

    .. code:: fortran

        double precision, allocatable	:: one_e_dm_and_grad_alpha_in_r	(4,n_points_final_grid,N_states)
        double precision, allocatable	:: one_e_dm_and_grad_beta_in_r	(4,n_points_final_grid,N_states)
        double precision, allocatable	:: one_e_grad_2_dm_alpha_at_r	(n_points_final_grid,N_states)
        double precision, allocatable	:: one_e_grad_2_dm_beta_at_r	(n_points_final_grid,N_states)
        double precision, allocatable	:: scal_prod_grad_one_e_dm_ab	(n_points_final_grid,N_states)
        double precision, allocatable	:: one_e_stuff_for_pbe	(3,n_points_final_grid,N_states)


    one_e_dm_and_grad_alpha_in_r(1,i,i_state) = d\dx n_alpha(r_i,istate)

    one_e_dm_and_grad_alpha_in_r(2,i,i_state) = d\dy n_alpha(r_i,istate)

    one_e_dm_and_grad_alpha_in_r(3,i,i_state) = d\dz n_alpha(r_i,istate)

    one_e_dm_and_grad_alpha_in_r(4,i,i_state) = n_alpha(r_i,istate)

    one_e_grad_2_dm_alpha_at_r(i,istate)      = (d\dx n_alpha(r_i,istate))^2 + (d\dy n_alpha(r_i,istate))^2 + (d\dz n_alpha(r_i,istate))^2

    scal_prod_grad_one_e_dm_ab(i,istate)      = grad n_alpha(r_i) . grad n_beta(r_i)

    where r_i is the ith point of the grid and istate is the state number

    !!!!! WARNING !!!! if no_core_density = .True. then all core electrons are removed

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`ao_num`
       * :c:data:`final_grid_points`
       * :c:data:`n_points_final_grid`
       * :c:data:`n_states`
       * :c:data:`one_e_dm_alpha_ao_for_dft`

    Needed by:

    .. hlist::
       :columns: 3

       * :c:data:`effective_alpha_dm`
       * :c:data:`effective_spin_dm`
       * :c:data:`elec_beta_num_grid_becke`
       * :c:data:`mu_average_proj`
       * :c:data:`mu_average_prov`
       * :c:data:`mu_average_prov2`
       * :c:data:`mu_average_prov3`
       * :c:data:`mu_average_prov_ot`


.. c:var:: double one_e_dm_and_grad_beta_in_r


    File : :file:`dft_utils_in_r/dm_in_r.irp.f`

    .. code:: fortran

        double precision, allocatable	:: one_e_dm_and_grad_alpha_in_r	(4,n_points_final_grid,N_states)
        double precision, allocatable	:: one_e_dm_and_grad_beta_in_r	(4,n_points_final_grid,N_states)
        double precision, allocatable	:: one_e_grad_2_dm_alpha_at_r	(n_points_final_grid,N_states)
        double precision, allocatable	:: one_e_grad_2_dm_beta_at_r	(n_points_final_grid,N_states)
        double precision, allocatable	:: scal_prod_grad_one_e_dm_ab	(n_points_final_grid,N_states)
        double precision, allocatable	:: one_e_stuff_for_pbe	(3,n_points_final_grid,N_states)


    one_e_dm_and_grad_alpha_in_r(1,i,i_state) = d\dx n_alpha(r_i,istate)

    one_e_dm_and_grad_alpha_in_r(2,i,i_state) = d\dy n_alpha(r_i,istate)

    one_e_dm_and_grad_alpha_in_r(3,i,i_state) = d\dz n_alpha(r_i,istate)

    one_e_dm_and_grad_alpha_in_r(4,i,i_state) = n_alpha(r_i,istate)

    one_e_grad_2_dm_alpha_at_r(i,istate)      = (d\dx n_alpha(r_i,istate))^2 + (d\dy n_alpha(r_i,istate))^2 + (d\dz n_alpha(r_i,istate))^2

    scal_prod_grad_one_e_dm_ab(i,istate)      = grad n_alpha(r_i) . grad n_beta(r_i)

    where r_i is the ith point of the grid and istate is the state number

    !!!!! WARNING !!!! if no_core_density = .True. then all core electrons are removed

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`ao_num`
       * :c:data:`final_grid_points`
       * :c:data:`n_points_final_grid`
       * :c:data:`n_states`
       * :c:data:`one_e_dm_alpha_ao_for_dft`

    Needed by:

    .. hlist::
       :columns: 3

       * :c:data:`effective_alpha_dm`
       * :c:data:`effective_spin_dm`
       * :c:data:`elec_beta_num_grid_becke`
       * :c:data:`mu_average_proj`
       * :c:data:`mu_average_prov`
       * :c:data:`mu_average_prov2`
       * :c:data:`mu_average_prov3`
       * :c:data:`mu_average_prov_ot`


.. c:var:: double one_e_grad_2_dm_alpha_at_r


    File : :file:`dft_utils_in_r/dm_in_r.irp.f`

    .. code:: fortran

        double precision, allocatable	:: one_e_dm_and_grad_alpha_in_r	(4,n_points_final_grid,N_states)
        double precision, allocatable	:: one_e_dm_and_grad_beta_in_r	(4,n_points_final_grid,N_states)
        double precision, allocatable	:: one_e_grad_2_dm_alpha_at_r	(n_points_final_grid,N_states)
        double precision, allocatable	:: one_e_grad_2_dm_beta_at_r	(n_points_final_grid,N_states)
        double precision, allocatable	:: scal_prod_grad_one_e_dm_ab	(n_points_final_grid,N_states)
        double precision, allocatable	:: one_e_stuff_for_pbe	(3,n_points_final_grid,N_states)


    one_e_dm_and_grad_alpha_in_r(1,i,i_state) = d\dx n_alpha(r_i,istate)

    one_e_dm_and_grad_alpha_in_r(2,i,i_state) = d\dy n_alpha(r_i,istate)

    one_e_dm_and_grad_alpha_in_r(3,i,i_state) = d\dz n_alpha(r_i,istate)

    one_e_dm_and_grad_alpha_in_r(4,i,i_state) = n_alpha(r_i,istate)

    one_e_grad_2_dm_alpha_at_r(i,istate)      = (d\dx n_alpha(r_i,istate))^2 + (d\dy n_alpha(r_i,istate))^2 + (d\dz n_alpha(r_i,istate))^2

    scal_prod_grad_one_e_dm_ab(i,istate)      = grad n_alpha(r_i) . grad n_beta(r_i)

    where r_i is the ith point of the grid and istate is the state number

    !!!!! WARNING !!!! if no_core_density = .True. then all core electrons are removed

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`ao_num`
       * :c:data:`final_grid_points`
       * :c:data:`n_points_final_grid`
       * :c:data:`n_states`
       * :c:data:`one_e_dm_alpha_ao_for_dft`

    Needed by:

    .. hlist::
       :columns: 3

       * :c:data:`effective_alpha_dm`
       * :c:data:`effective_spin_dm`
       * :c:data:`elec_beta_num_grid_becke`
       * :c:data:`mu_average_proj`
       * :c:data:`mu_average_prov`
       * :c:data:`mu_average_prov2`
       * :c:data:`mu_average_prov3`
       * :c:data:`mu_average_prov_ot`


.. c:var:: double one_e_grad_2_dm_beta_at_r


    File : :file:`dft_utils_in_r/dm_in_r.irp.f`

    .. code:: fortran

        double precision, allocatable	:: one_e_dm_and_grad_alpha_in_r	(4,n_points_final_grid,N_states)
        double precision, allocatable	:: one_e_dm_and_grad_beta_in_r	(4,n_points_final_grid,N_states)
        double precision, allocatable	:: one_e_grad_2_dm_alpha_at_r	(n_points_final_grid,N_states)
        double precision, allocatable	:: one_e_grad_2_dm_beta_at_r	(n_points_final_grid,N_states)
        double precision, allocatable	:: scal_prod_grad_one_e_dm_ab	(n_points_final_grid,N_states)
        double precision, allocatable	:: one_e_stuff_for_pbe	(3,n_points_final_grid,N_states)


    one_e_dm_and_grad_alpha_in_r(1,i,i_state) = d\dx n_alpha(r_i,istate)

    one_e_dm_and_grad_alpha_in_r(2,i,i_state) = d\dy n_alpha(r_i,istate)

    one_e_dm_and_grad_alpha_in_r(3,i,i_state) = d\dz n_alpha(r_i,istate)

    one_e_dm_and_grad_alpha_in_r(4,i,i_state) = n_alpha(r_i,istate)

    one_e_grad_2_dm_alpha_at_r(i,istate)      = (d\dx n_alpha(r_i,istate))^2 + (d\dy n_alpha(r_i,istate))^2 + (d\dz n_alpha(r_i,istate))^2

    scal_prod_grad_one_e_dm_ab(i,istate)      = grad n_alpha(r_i) . grad n_beta(r_i)

    where r_i is the ith point of the grid and istate is the state number

    !!!!! WARNING !!!! if no_core_density = .True. then all core electrons are removed

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`ao_num`
       * :c:data:`final_grid_points`
       * :c:data:`n_points_final_grid`
       * :c:data:`n_states`
       * :c:data:`one_e_dm_alpha_ao_for_dft`

    Needed by:

    .. hlist::
       :columns: 3

       * :c:data:`effective_alpha_dm`
       * :c:data:`effective_spin_dm`
       * :c:data:`elec_beta_num_grid_becke`
       * :c:data:`mu_average_proj`
       * :c:data:`mu_average_prov`
       * :c:data:`mu_average_prov2`
       * :c:data:`mu_average_prov3`
       * :c:data:`mu_average_prov_ot`


.. c:var:: double one_e_stuff_for_pbe


    File : :file:`dft_utils_in_r/dm_in_r.irp.f`

    .. code:: fortran

        double precision, allocatable	:: one_e_dm_and_grad_alpha_in_r	(4,n_points_final_grid,N_states)
        double precision, allocatable	:: one_e_dm_and_grad_beta_in_r	(4,n_points_final_grid,N_states)
        double precision, allocatable	:: one_e_grad_2_dm_alpha_at_r	(n_points_final_grid,N_states)
        double precision, allocatable	:: one_e_grad_2_dm_beta_at_r	(n_points_final_grid,N_states)
        double precision, allocatable	:: scal_prod_grad_one_e_dm_ab	(n_points_final_grid,N_states)
        double precision, allocatable	:: one_e_stuff_for_pbe	(3,n_points_final_grid,N_states)


    one_e_dm_and_grad_alpha_in_r(1,i,i_state) = d\dx n_alpha(r_i,istate)

    one_e_dm_and_grad_alpha_in_r(2,i,i_state) = d\dy n_alpha(r_i,istate)

    one_e_dm_and_grad_alpha_in_r(3,i,i_state) = d\dz n_alpha(r_i,istate)

    one_e_dm_and_grad_alpha_in_r(4,i,i_state) = n_alpha(r_i,istate)

    one_e_grad_2_dm_alpha_at_r(i,istate)      = (d\dx n_alpha(r_i,istate))^2 + (d\dy n_alpha(r_i,istate))^2 + (d\dz n_alpha(r_i,istate))^2

    scal_prod_grad_one_e_dm_ab(i,istate)      = grad n_alpha(r_i) . grad n_beta(r_i)

    where r_i is the ith point of the grid and istate is the state number

    !!!!! WARNING !!!! if no_core_density = .True. then all core electrons are removed

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`ao_num`
       * :c:data:`final_grid_points`
       * :c:data:`n_points_final_grid`
       * :c:data:`n_states`
       * :c:data:`one_e_dm_alpha_ao_for_dft`

    Needed by:

    .. hlist::
       :columns: 3

       * :c:data:`effective_alpha_dm`
       * :c:data:`effective_spin_dm`
       * :c:data:`elec_beta_num_grid_becke`
       * :c:data:`mu_average_proj`
       * :c:data:`mu_average_prov`
       * :c:data:`mu_average_prov2`
       * :c:data:`mu_average_prov3`
       * :c:data:`mu_average_prov_ot`


.. c:var:: double scal_prod_grad_one_e_dm_ab


    File : :file:`dft_utils_in_r/dm_in_r.irp.f`

    .. code:: fortran

        double precision, allocatable	:: one_e_dm_and_grad_alpha_in_r	(4,n_points_final_grid,N_states)
        double precision, allocatable	:: one_e_dm_and_grad_beta_in_r	(4,n_points_final_grid,N_states)
        double precision, allocatable	:: one_e_grad_2_dm_alpha_at_r	(n_points_final_grid,N_states)
        double precision, allocatable	:: one_e_grad_2_dm_beta_at_r	(n_points_final_grid,N_states)
        double precision, allocatable	:: scal_prod_grad_one_e_dm_ab	(n_points_final_grid,N_states)
        double precision, allocatable	:: one_e_stuff_for_pbe	(3,n_points_final_grid,N_states)


    one_e_dm_and_grad_alpha_in_r(1,i,i_state) = d\dx n_alpha(r_i,istate)

    one_e_dm_and_grad_alpha_in_r(2,i,i_state) = d\dy n_alpha(r_i,istate)

    one_e_dm_and_grad_alpha_in_r(3,i,i_state) = d\dz n_alpha(r_i,istate)

    one_e_dm_and_grad_alpha_in_r(4,i,i_state) = n_alpha(r_i,istate)

    one_e_grad_2_dm_alpha_at_r(i,istate)      = (d\dx n_alpha(r_i,istate))^2 + (d\dy n_alpha(r_i,istate))^2 + (d\dz n_alpha(r_i,istate))^2

    scal_prod_grad_one_e_dm_ab(i,istate)      = grad n_alpha(r_i) . grad n_beta(r_i)

    where r_i is the ith point of the grid and istate is the state number

    !!!!! WARNING !!!! if no_core_density = .True. then all core electrons are removed

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`ao_num`
       * :c:data:`final_grid_points`
       * :c:data:`n_points_final_grid`
       * :c:data:`n_states`
       * :c:data:`one_e_dm_alpha_ao_for_dft`

    Needed by:

    .. hlist::
       :columns: 3

       * :c:data:`effective_alpha_dm`
       * :c:data:`effective_spin_dm`
       * :c:data:`elec_beta_num_grid_becke`
       * :c:data:`mu_average_proj`
       * :c:data:`mu_average_prov`
       * :c:data:`mu_average_prov2`
       * :c:data:`mu_average_prov3`
       * :c:data:`mu_average_prov_ot`



Subroutines / functions
-----------------------

.. c:function:: void dens_grad_a_b_no_core_and_aos_grad_aos_at_r(void)


    File : :file:`dft_utils_in_r/dm_in_r_routines.irp.f`

    .. code:: fortran

        subroutine dens_grad_a_b_no_core_and_aos_grad_aos_at_r(r,dm_a,dm_b, grad_dm_a, grad_dm_b, aos_array, grad_aos_array)


    input:

    * r(1) ==> r(1) = x, r(2) = y, r(3) = z

    output:

    * dm_a = alpha density evaluated at r without the core orbitals
    * dm_b = beta  density evaluated at r without the core orbitals
    * aos_array(i) = ao(i) evaluated at r without the core orbitals
    * grad_dm_a(1) = X gradient of the alpha density evaluated in r without the core orbitals
    * grad_dm_a(1) = X gradient of the beta  density evaluated in r without the core orbitals
    * grad_aos_array(1) = X gradient of the aos(i) evaluated at r


    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`ao_num`
       * :c:data:`n_states`
       * :c:data:`one_e_dm_alpha_ao_for_dft_no_core`

    Calls:

    .. hlist::
       :columns: 3

       * :c:func:`dsymv`
       * :c:func:`give_all_aos_and_grad_at_r`


.. c:function:: void density_and_grad_alpha_beta(void)


    File : :file:`dft_utils_in_r/dm_in_r_routines.irp.f`

    .. code:: fortran

        subroutine density_and_grad_alpha_beta(r,dm_a,dm_b, grad_dm_a, grad_dm_b)


    input:

    * r(1) ==> r(1) = x, r(2) = y, r(3) = z

    output:

    * dm_a = alpha density evaluated at r
    * dm_b = beta  density evaluated at r
    * grad_dm_a(1) = X gradient of the alpha density evaluated in r
    * grad_dm_a(1) = X gradient of the beta  density evaluated in r


    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`ao_num`
       * :c:data:`n_states`
       * :c:data:`one_e_dm_alpha_ao_for_dft`

    Called by:

    .. hlist::
       :columns: 3

       * :c:func:`get_all_rho_grad_rho`
       * :c:func:`mu_r_val_and_grad`

    Calls:

    .. hlist::
       :columns: 3

       * :c:func:`dsymv`
       * :c:func:`give_all_aos_and_grad_at_r`


.. c:function:: void density_and_grad_alpha_beta_and_all_aos_and_grad_aos_at_r(void)


    File : :file:`dft_utils_in_r/dm_in_r_routines.irp.f`

    .. code:: fortran

        subroutine density_and_grad_alpha_beta_and_all_aos_and_grad_aos_at_r(r,dm_a,dm_b, grad_dm_a, grad_dm_b, aos_array, grad_aos_array)


    input:

    * r(1) ==> r(1) = x, r(2) = y, r(3) = z

    output:

    * dm_a = alpha density evaluated at r
    * dm_b = beta  density evaluated at r
    * aos_array(i) = ao(i) evaluated at r
    * grad_dm_a(1) = X gradient of the alpha density evaluated in r
    * grad_dm_a(1) = X gradient of the beta  density evaluated in r
    * grad_aos_array(1) = X gradient of the aos(i) evaluated at r


    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`ao_num`
       * :c:data:`n_states`
       * :c:data:`one_e_dm_alpha_ao_for_dft`

    Called by:

    .. hlist::
       :columns: 3

       * :c:data:`one_e_dm_and_grad_alpha_in_r`

    Calls:

    .. hlist::
       :columns: 3

       * :c:func:`dsymv`
       * :c:func:`give_all_aos_and_grad_at_r`


.. c:function:: void density_and_grad_lapl_alpha_beta_and_all_aos_and_grad_aos_at_r(void)


    File : :file:`dft_utils_in_r/dm_in_r_routines.irp.f`

    .. code:: fortran

        subroutine density_and_grad_lapl_alpha_beta_and_all_aos_and_grad_aos_at_r(r,dm_a,dm_b, grad_dm_a, grad_dm_b, lapl_dm_a, lapl_dm_b, aos_array, grad_aos_array, lapl_aos_array)


    input:

    * r(1) ==> r(1) = x, r(2) = y, r(3) = z

    output:

    * dm_a = alpha density evaluated at r
    * dm_b = beta  density evaluated at r
    * aos_array(i) = ao(i) evaluated at r
    * grad_dm_a(1) = X gradient of the alpha density evaluated in r
    * grad_dm_a(1) = X gradient of the beta  density evaluated in r
    * grad_aos_array(1) = X gradient of the aos(i) evaluated at r


    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`ao_num`
       * :c:data:`n_states`
       * :c:data:`one_e_dm_alpha_ao_for_dft`

    Calls:

    .. hlist::
       :columns: 3

       * :c:func:`dsymv`
       * :c:func:`give_all_aos_and_grad_and_lapl_at_r`


.. c:function:: void dm_dft_alpha_beta_and_all_aos_at_r(void)


    File : :file:`dft_utils_in_r/dm_in_r_routines.irp.f`

    .. code:: fortran

        subroutine dm_dft_alpha_beta_and_all_aos_at_r(r,dm_a,dm_b,aos_array)


    input: r(1) ==> r(1) = x, r(2) = y, r(3) = z
    output : dm_a = alpha density evaluated at r
    output : dm_b = beta  density evaluated at r
    output : aos_array(i) = ao(i) evaluated at r

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`ao_num`
       * :c:data:`n_states`
       * :c:data:`one_e_dm_alpha_ao_for_dft`

    Calls:

    .. hlist::
       :columns: 3

       * :c:func:`dsymv`
       * :c:func:`give_all_aos_at_r`


.. c:function:: void dm_dft_alpha_beta_at_r(void)


    File : :file:`dft_utils_in_r/dm_in_r_routines.irp.f`

    .. code:: fortran

        subroutine dm_dft_alpha_beta_at_r(r,dm_a,dm_b)


    input: r(1) ==> r(1) = x, r(2) = y, r(3) = z
    output : dm_a = alpha density evaluated at r(3)
    output : dm_b = beta  density evaluated at r(3)

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`ao_num`
       * :c:data:`n_states`
       * :c:data:`one_e_dm_alpha_ao_for_dft`

    Calls:

    .. hlist::
       :columns: 3

       * :c:func:`dgemv`
       * :c:func:`give_all_aos_at_r`


.. c:function:: void dm_dft_alpha_beta_no_core_at_r(void)


    File : :file:`dft_utils_in_r/dm_in_r_routines.irp.f`

    .. code:: fortran

        subroutine dm_dft_alpha_beta_no_core_at_r(r,dm_a,dm_b)


    input: r(1) ==> r(1) = x, r(2) = y, r(3) = z
    output : dm_a = alpha density evaluated at r(3) without the core orbitals
    output : dm_b = beta  density evaluated at r(3) without the core orbitals

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`ao_num`
       * :c:data:`n_states`
       * :c:data:`one_e_dm_alpha_ao_for_dft_no_core`

    Calls:

    .. hlist::
       :columns: 3

       * :c:func:`dgemv`
       * :c:func:`give_all_aos_at_r`
