.. _module_utils: 
 
.. program:: utils 
 
.. default-role:: option 
 
=====
utils
=====

General purpose utilities.

* units conversions: :c:func:`ha_to_ev`, :c:func:`au_to_d`, and the
  constants :c:data:`light_speed`, :c:data:`planck_cte`
* mathematics: factorials and binomials (:c:func:`fact`,
  :c:func:`logfact`, :c:func:`binom`), the error function and its
  complex variants, the Boys functions (:c:func:`zboysfun` and its
  variants)
* polynomial and Gaussian products, the workhorse of the integral
  computations: :c:func:`multiply_poly` and its variants,
  :c:func:`give_explicit_poly_and_gaussian` and its variants,
  :c:func:`recentered_poly2` and its variants,
  :c:func:`overlap_gaussian_x` and its variants
* one dimensional numerical integration: :c:func:`crint_1`,
  :c:func:`crint_2` and their variants, :c:func:`v2_over_x`
* linear algebra: :c:func:`lapack_diag` and its variants,
  :c:func:`svd` and its variants, the orthonormalizations
  :c:func:`ortho_lowdin`, :c:func:`ortho_qr`,
  :c:func:`ortho_canonical`, :c:func:`pivoted_cholesky`,
  :c:func:`randomized_svd`, :c:func:`exp_matrix`,
  :c:func:`get_inverse` and its variants
* maps for the sparse storage of the integrals
  (:c:func:`map_load_from_disk`, :c:func:`map_save_to_disk`)
* the Lebedev grids for the angular integration
  (:c:data:`phi_angular_integration_lebedev`,
  :c:data:`theta_angular_integration_lebedev`,
  :c:data:`weights_angular_integration_lebedev`)
* memory management (:c:func:`check_mem`, :c:func:`total_memory`,
  :c:data:`memory_of_double` and its variants) and sorting
  (:c:func:`set_order` and its variants)
 
 
 
EZFIO parameters 
---------------- 
 
.. option:: restore_symm
 
    If true, try to find symmetry in the MO coefficient matrices
 
    Default: False
 
 
Providers 
--------- 
 
.. c:var:: double au_to_d


    File : :file:`utils/units.irp.f`

    .. code:: fortran

        double precision	:: ha_to_ev	
        double precision	:: au_to_d	
        double precision	:: planck_cte	
        double precision	:: light_speed	
        double precision	:: ha_to_j	
        double precision	:: ha_to_nm	


    Some conversion between different units


 
.. c:var:: double binom


    File : :file:`utils/util.irp.f`

    .. code:: fortran

        double precision, allocatable	:: binom	(0:40,0:40)
        double precision, allocatable	:: binom_transp	(0:40,0:40)


    Binomial coefficients

    Needed by:

    .. hlist::
       :columns: 3

       * :c:data:`binom_int`

 
.. c:var:: long binom_int


    File : :file:`utils/util.irp.f`

    .. code:: fortran

        integer*8, allocatable	:: binom_int	(0:40,0:40)
        integer*8, allocatable	:: binom_int_transp	(0:40,0:40)


    Binomial coefficients, as integers*8

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`binom`

    Needed by:

    .. hlist::
       :columns: 3

       * :c:data:`dominant_dets_of_cfgs`
       * :c:data:`n_dominant_dets_of_cfgs`
       * :c:data:`psi_configuration_to_psi_det`

 
.. c:var:: long binom_int_transp


    File : :file:`utils/util.irp.f`

    .. code:: fortran

        integer*8, allocatable	:: binom_int	(0:40,0:40)
        integer*8, allocatable	:: binom_int_transp	(0:40,0:40)


    Binomial coefficients, as integers*8

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`binom`

    Needed by:

    .. hlist::
       :columns: 3

       * :c:data:`dominant_dets_of_cfgs`
       * :c:data:`n_dominant_dets_of_cfgs`
       * :c:data:`psi_configuration_to_psi_det`

 
.. c:var:: double binom_transp


    File : :file:`utils/util.irp.f`

    .. code:: fortran

        double precision, allocatable	:: binom	(0:40,0:40)
        double precision, allocatable	:: binom_transp	(0:40,0:40)


    Binomial coefficients

    Needed by:

    .. hlist::
       :columns: 3

       * :c:data:`binom_int`

 
.. c:var:: int degree_max_integration_lebedev


    File : :file:`utils/angular_integration.irp.f`

    .. code:: fortran

        integer	:: degree_max_integration_lebedev	


    integrate correctly a polynom of order "degree_max_integration_lebedev"
    needed for the angular integration according to LEBEDEV formulae

    Needed by:

    .. hlist::
       :columns: 3

       * :c:data:`n_points_integration_angular_lebedev`
       * :c:data:`theta_angular_integration_lebedev`

 
.. c:function:: void dtranspose(void)


    File : :file:`utils/transpose.irp.f`

    .. code:: fortran

        recursive subroutine dtranspose(A,LDA,B,LDB,d1,d2)


    Transpose input matrix A into output matrix B

    Called by:

    .. hlist::
       :columns: 3

       * :c:func:`dtranspose`
       * :c:func:`h_s2_u_0_nstates`
       * :c:func:`h_s2_u_0_nstates_openmp`
       * :c:func:`h_s2_u_0_two_e_nstates_openmp`
       * :c:func:`h_u_0_nstates`
       * :c:func:`h_u_0_nstates_openmp`

    Calls:

    .. hlist::
       :columns: 3

       * :c:func:`dtranspose`

 
.. c:var:: double fact_inv


    File : :file:`utils/util.irp.f`

    .. code:: fortran

        double precision, allocatable	:: fact_inv	(128)


    1/n!


 
.. c:var:: double ha_to_ev


    File : :file:`utils/units.irp.f`

    .. code:: fortran

        double precision	:: ha_to_ev	
        double precision	:: au_to_d	
        double precision	:: planck_cte	
        double precision	:: light_speed	
        double precision	:: ha_to_j	
        double precision	:: ha_to_nm	


    Some conversion between different units


 
.. c:var:: double ha_to_j


    File : :file:`utils/units.irp.f`

    .. code:: fortran

        double precision	:: ha_to_ev	
        double precision	:: au_to_d	
        double precision	:: planck_cte	
        double precision	:: light_speed	
        double precision	:: ha_to_j	
        double precision	:: ha_to_nm	


    Some conversion between different units


 
.. c:var:: double ha_to_nm


    File : :file:`utils/units.irp.f`

    .. code:: fortran

        double precision	:: ha_to_ev	
        double precision	:: au_to_d	
        double precision	:: planck_cte	
        double precision	:: light_speed	
        double precision	:: ha_to_j	
        double precision	:: ha_to_nm	


    Some conversion between different units


 
.. c:var:: bool human_quiet


    File : :file:`utils/human.irp.f`

    .. code:: fortran

        logical	:: human_quiet	
        double precision	:: human_t0	


    Human-facing output.
    
    `human_quiet` is true unless QP_VERBOSE is set to a non-empty value.
    The summary stream (SCF table, CIPSI table, extrapolation, final box)
    is always printed; the legacy dump (startup provenance, per-iteration
    separators, MO and symmetry reports, time stamps) is printed only when
    human_quiet is false.
    
    `human_t0` is the wall-clock origin of the summary. It is built with
    human_quiet, i.e. the first time a silenced writer runs, which is the
    beginning of the program's output. Elapsed times are
    `wall_time() - human_t0`.

    Needed by:

    .. hlist::
       :columns: 3

       * :c:data:`ao_ortho_canonical_coef`
       * :c:data:`cholesky_ao_num`
       * :c:data:`cholesky_mo_transp`
       * :c:data:`ci_electronic_energy`
       * :c:data:`ci_energy`
       * :c:data:`final_grid_points`
       * :c:data:`final_grid_points_extra`
       * :c:data:`h_matrix_all_dets`
       * :c:data:`list_act`
       * :c:data:`list_core_inact`
       * :c:data:`list_core_inact_act`
       * :c:data:`list_inact_act`
       * :c:data:`mo_class`
       * :c:data:`mo_coef`
       * :c:data:`mo_coef_aux`
       * :c:data:`mo_coef_imag`
       * :c:data:`mo_integrals_cache_min`
       * :c:data:`mo_integrals_map`
       * :c:data:`mo_label`
       * :c:data:`mo_num`
       * :c:data:`mo_occ`
       * :c:data:`mo_one_e_integrals`
       * :c:data:`mo_two_e_integrals_erf_in_map`
       * :c:data:`mo_two_e_integrals_in_map`
       * :c:data:`n_act_orb`
       * :c:data:`n_core_orb`
       * :c:data:`n_del_orb`
       * :c:data:`n_det`
       * :c:data:`n_inact_orb`
       * :c:data:`n_int`
       * :c:data:`n_pts_charge`
       * :c:data:`n_virt_orb`
       * :c:data:`nthreads_davidson`
       * :c:data:`nthreads_pt2`
       * :c:data:`nucl_coord`
       * :c:data:`nuclear_repulsion`
       * :c:data:`prim_normalization_factor`
       * :c:data:`psi_cas`
       * :c:data:`psi_coef_max`
       * :c:data:`psi_det_alpha_unique`
       * :c:data:`psi_det_beta_unique`
       * :c:data:`psi_det_size`
       * :c:data:`qp_max_mem`

 
.. c:var:: double human_t0


    File : :file:`utils/human.irp.f`

    .. code:: fortran

        logical	:: human_quiet	
        double precision	:: human_t0	


    Human-facing output.
    
    `human_quiet` is true unless QP_VERBOSE is set to a non-empty value.
    The summary stream (SCF table, CIPSI table, extrapolation, final box)
    is always printed; the legacy dump (startup provenance, per-iteration
    separators, MO and symmetry reports, time stamps) is printed only when
    human_quiet is false.
    
    `human_t0` is the wall-clock origin of the summary. It is built with
    human_quiet, i.e. the first time a silenced writer runs, which is the
    beginning of the program's output. Elapsed times are
    `wall_time() - human_t0`.

    Needed by:

    .. hlist::
       :columns: 3

       * :c:data:`ao_ortho_canonical_coef`
       * :c:data:`cholesky_ao_num`
       * :c:data:`cholesky_mo_transp`
       * :c:data:`ci_electronic_energy`
       * :c:data:`ci_energy`
       * :c:data:`final_grid_points`
       * :c:data:`final_grid_points_extra`
       * :c:data:`h_matrix_all_dets`
       * :c:data:`list_act`
       * :c:data:`list_core_inact`
       * :c:data:`list_core_inact_act`
       * :c:data:`list_inact_act`
       * :c:data:`mo_class`
       * :c:data:`mo_coef`
       * :c:data:`mo_coef_aux`
       * :c:data:`mo_coef_imag`
       * :c:data:`mo_integrals_cache_min`
       * :c:data:`mo_integrals_map`
       * :c:data:`mo_label`
       * :c:data:`mo_num`
       * :c:data:`mo_occ`
       * :c:data:`mo_one_e_integrals`
       * :c:data:`mo_two_e_integrals_erf_in_map`
       * :c:data:`mo_two_e_integrals_in_map`
       * :c:data:`n_act_orb`
       * :c:data:`n_core_orb`
       * :c:data:`n_del_orb`
       * :c:data:`n_det`
       * :c:data:`n_inact_orb`
       * :c:data:`n_int`
       * :c:data:`n_pts_charge`
       * :c:data:`n_virt_orb`
       * :c:data:`nthreads_davidson`
       * :c:data:`nthreads_pt2`
       * :c:data:`nucl_coord`
       * :c:data:`nuclear_repulsion`
       * :c:data:`prim_normalization_factor`
       * :c:data:`psi_cas`
       * :c:data:`psi_coef_max`
       * :c:data:`psi_det_alpha_unique`
       * :c:data:`psi_det_beta_unique`
       * :c:data:`psi_det_size`
       * :c:data:`qp_max_mem`

 
.. c:var:: double inv_int


    File : :file:`utils/util.irp.f`

    .. code:: fortran

        double precision, allocatable	:: inv_int	(128)


    1/i


 
.. c:var:: double light_speed


    File : :file:`utils/units.irp.f`

    .. code:: fortran

        double precision	:: ha_to_ev	
        double precision	:: au_to_d	
        double precision	:: planck_cte	
        double precision	:: light_speed	
        double precision	:: ha_to_j	
        double precision	:: ha_to_nm	


    Some conversion between different units


 
.. c:var:: int n_points_integration_angular_lebedev


    File : :file:`utils/angular_integration.irp.f`

    .. code:: fortran

        integer	:: n_points_integration_angular_lebedev	


    Number of points needed for the angular integral

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`degree_max_integration_lebedev`

    Needed by:

    .. hlist::
       :columns: 3

       * :c:data:`theta_angular_integration_lebedev`

 
.. c:var:: double phi_angular_integration_lebedev


    File : :file:`utils/angular_integration.irp.f`

    .. code:: fortran

        double precision, allocatable	:: theta_angular_integration_lebedev	(n_points_integration_angular_lebedev)
        double precision, allocatable	:: phi_angular_integration_lebedev	(n_points_integration_angular_lebedev)
        double precision, allocatable	:: weights_angular_integration_lebedev	(n_points_integration_angular_lebedev)


    Theta phi values together with the weights values for the angular integration :
    integral [dphi,dtheta] f(x,y,z) = 4 * pi * sum (1<i<n_points_integration_angular_lebedev) f(xi,yi,zi)
    Note that theta and phi are in DEGREES !!

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`degree_max_integration_lebedev`
       * :c:data:`n_points_integration_angular_lebedev`


 
.. c:var:: double planck_cte


    File : :file:`utils/units.irp.f`

    .. code:: fortran

        double precision	:: ha_to_ev	
        double precision	:: au_to_d	
        double precision	:: planck_cte	
        double precision	:: light_speed	
        double precision	:: ha_to_j	
        double precision	:: ha_to_nm	


    Some conversion between different units


 
.. c:var:: int qp_max_mem


    File : :file:`utils/memory.irp.f`

    .. code:: fortran

        integer	:: qp_max_mem	


    Maximum memory in Gb

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`file_lock`
       * :c:data:`human_quiet`
       * :c:data:`mpi_master`

    Needed by:

    .. hlist::
       :columns: 3

       * :c:data:`cholesky_ao_num`
       * :c:data:`mo_two_e_integrals_erf_in_map`
       * :c:data:`mo_two_e_integrals_in_map`
       * :c:data:`multi_s_dipole_moment`
       * :c:data:`one_e_tr_dm_mo`
       * :c:data:`pair_cache_mb`
       * :c:data:`psi_configuration_to_psi_det`

 
.. c:var:: double shiftfact_op5_inv


    File : :file:`utils/util.irp.f`

    .. code:: fortran

        double precision, allocatable	:: shiftfact_op5_inv	(128)


    
    1 / Gamma(n + 0.5)
    


 
.. c:var:: double theta_angular_integration_lebedev


    File : :file:`utils/angular_integration.irp.f`

    .. code:: fortran

        double precision, allocatable	:: theta_angular_integration_lebedev	(n_points_integration_angular_lebedev)
        double precision, allocatable	:: phi_angular_integration_lebedev	(n_points_integration_angular_lebedev)
        double precision, allocatable	:: weights_angular_integration_lebedev	(n_points_integration_angular_lebedev)


    Theta phi values together with the weights values for the angular integration :
    integral [dphi,dtheta] f(x,y,z) = 4 * pi * sum (1<i<n_points_integration_angular_lebedev) f(xi,yi,zi)
    Note that theta and phi are in DEGREES !!

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`degree_max_integration_lebedev`
       * :c:data:`n_points_integration_angular_lebedev`


 
.. c:function:: void transpose(void)


    File : :file:`utils/transpose.irp.f`

    .. code:: fortran

        recursive subroutine transpose(A,LDA,B,LDB,d1,d2)


    Transpose input matrix A into output matrix B

    Called by:

    .. hlist::
       :columns: 3

       * :c:func:`transpose`

    Calls:

    .. hlist::
       :columns: 3

       * :c:func:`transpose`

 
.. c:var:: double weights_angular_integration_lebedev


    File : :file:`utils/angular_integration.irp.f`

    .. code:: fortran

        double precision, allocatable	:: theta_angular_integration_lebedev	(n_points_integration_angular_lebedev)
        double precision, allocatable	:: phi_angular_integration_lebedev	(n_points_integration_angular_lebedev)
        double precision, allocatable	:: weights_angular_integration_lebedev	(n_points_integration_angular_lebedev)


    Theta phi values together with the weights values for the angular integration :
    integral [dphi,dtheta] f(x,y,z) = 4 * pi * sum (1<i<n_points_integration_angular_lebedev) f(xi,yi,zi)
    Note that theta and phi are in DEGREES !!

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`degree_max_integration_lebedev`
       * :c:data:`n_points_integration_angular_lebedev`


 
 
Subroutines / functions 
----------------------- 
 
.. c:function:: void add_cpoly(void)


    File : :file:`utils/cgtos_utils.irp.f`

    .. code:: fortran

        subroutine add_cpoly(b, nb, c, nc, d, nd)


    Add two complex polynomials
    D(t) =! D(t) +( B(t) + C(t))

 
.. c:function:: void add_cpoly_multiply(void)


    File : :file:`utils/cgtos_utils.irp.f`

    .. code:: fortran

        subroutine add_cpoly_multiply(b, nb, cst, d, nd)


    Add a complex polynomial multiplied by a complex constant
    D(t) =! D(t) +( cst * B(t))

    Called by:

    .. hlist::
       :columns: 3

       * :c:func:`general_primitive_integral_cgtos`

 
.. c:function:: void add_poly(void)


    File : :file:`utils/integration.irp.f`

    .. code:: fortran

        subroutine add_poly(b,nb,c,nc,d,nd)


    Add two polynomials
    D(t) =! D(t) +( B(t)+C(t))

 
.. c:function:: void add_poly_multiply(void)


    File : :file:`utils/integration.irp.f`

    .. code:: fortran

        subroutine add_poly_multiply(b,nb,cst,d,nd)


    Add a polynomial multiplied by a constant
    D(t) =! D(t) +( cst * B(t))

    Called by:

    .. hlist::
       :columns: 3

       * :c:func:`general_primitive_integral`
       * :c:func:`general_primitive_integral_erf`

 
.. c:function:: void apply_rotation(void)


    File : :file:`utils/linear_algebra.irp.f`

    .. code:: fortran

        subroutine apply_rotation(A,LDA,R,LDR,B,LDB,m,n)


    Apply the rotation found by find_rotation

    Calls:

    .. hlist::
       :columns: 3

       * :c:func:`dgemm`

 
.. c:function:: void approx_dble(void)


    File : :file:`utils/util.irp.f`

    .. code:: fortran

        double precision function approx_dble(a,n)



 
.. c:function:: void binom_func(void)


    File : :file:`utils/util.irp.f`

    .. code:: fortran

        double precision function binom_func(i,j)


    .. math                       ::
    
      \frac{i!}{j!(i-j)!}
    

 
.. c:function:: void cgaussian_pair_bound(void)


    File : :file:`utils/cgtos_utils.irp.f`

    .. code:: fortran

        double precision function cgaussian_pair_bound(alpha, beta, Ap_center, Bp_center)


    Upper bound of |g_A(r) g_B(r)| / |polynomials| for two primitive cGTOs
    (x-Ap)^a exp(-alpha |r-Ap|^2 + plane wave) and (x-Bp)^b exp(-beta |r-Bp|^2 + plane wave):
      exp( - Re(alpha) Re(beta) / (Re(alpha) + Re(beta)) |Ap - Bp|^2 )
    It only depends on the real parts of the exponents and on the (real) nuclear centers.

 
.. c:function:: void cgaussian_product(void)


    File : :file:`utils/cgtos_utils.irp.f`

    .. code:: fortran

        subroutine cgaussian_product(a, xa, b, xb, k, p, xp)


    complex Gaussian product
    e^{-a (r-r_A)^2} e^{-b (r-r_B)^2} = k e^{-p (r-r_P)^2}

    Called by:

    .. hlist::
       :columns: 3

       * :c:func:`give_explicit_cpoly_and_cgaussian`

 
.. c:function:: void check_mem(void)


    File : :file:`utils/memory.irp.f`

    .. code:: fortran

        subroutine check_mem(rss_in,routine)


    Checks if n gigabytes can be allocated. If not, exit the run.

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`qp_max_mem`

    Called by:

    .. hlist::
       :columns: 3

       * :c:func:`davidson_diag_csf_hjj`
       * :c:func:`davidson_diag_hjj_sjj`
       * :c:func:`davidson_diag_nonsym_hjj`
       * :c:data:`psi_configuration_to_psi_det`

    Calls:

    .. hlist::
       :columns: 3

       * :c:func:`print_memory_usage`
       * :c:func:`resident_memory`

 
.. c:function:: void check_sym(void)


    File : :file:`utils/util.irp.f`

    .. code:: fortran

        subroutine check_sym(A, n)


    Print two diagnostics of the matrix A: the sum of squares
    of A(j,i) - A(i,j) over i < j (printed as "deviation from
    sym") and the sum of squares of A(j,i) over the same
    positions (printed as "norm"). A is not modified.

 
.. c:function:: void cpx_erf_1(void)


    File : :file:`utils/cpx_erf.irp.f`

    .. code:: fortran

        complex*16 function cpx_erf_1(x, y)


    
    compute erf(z) for z = x + i y
    
    REF: Abramowitz and Stegun
    

 
.. c:function:: void crint_1(void)


    File : :file:`utils/cpx_boys.irp.f`

    .. code:: fortran

        complex*16 function crint_1(n, rho)


    Complex Boys function $F_n(\rho) = \int_0^1 t^{2n} e^{-\rho t^2} dt$.
    
    Series (crint_smallz) if $|\rho| < 3.5$ or $n > |\rho|$ (no cancellation
    there), else $F_0$ from erf and upward recursion (stable for
    $n \le |\rho|$).

    Calls:

    .. hlist::
       :columns: 3

       * :c:func:`zboysfun00_1`

 
.. c:function:: void crint_1_vec(void)


    File : :file:`utils/cpx_boys.irp.f`

    .. code:: fortran

        subroutine crint_1_vec(n_max, rho, vals)


    Stores crint_1(n, rho) for n = 0, 1, ..., n_max in vals(0:n_max),
    where crint_1(n, rho) = $\int_0^1 t^{2n} \exp(-\rho t^2) dt$ for
    a complex argument rho.
    
    $|\rho| < 3.5$: series for $F_{n_{max}}$ and downward recursion
    (crint_smallz_vec). Otherwise: $F_0$ from erf and upward recursion for
    $n \le |\rho|$, and for $|\rho| < n \le n_{max}$ the series for
    $F_{n_{max}}$ and downward recursion. Each recursion is used only where it
    is stable, and the series only where its terms decrease from the start.

    Called by:

    .. hlist::
       :columns: 3

       * :c:func:`crint_1_vec_scaled`
       * :c:func:`crint_sum`
       * :c:func:`crint_sum_shift`

    Calls:

    .. hlist::
       :columns: 3

       * :c:func:`crint_smallz_vec`
       * :c:func:`zboysfun00_1`

 
.. c:function:: void crint_1_vec_scaled(void)


    File : :file:`utils/cpx_boys.irp.f`

    .. code:: fortran

        subroutine crint_1_vec_scaled(n_max, rho, vals)


    Scaled complex Boys functions $e^{\rho} F_n(\rho)$, $n = 0, \dots,
    n_{max}$, for $\Re\rho < 0$ (then $|e^{\rho} F_n(\rho)| \le 1$).
    
    $\Re\rho > -700$: crint_1_vec times $e^{\rho}$. Otherwise the asymptotic
    series $e^{\rho} F_n(\rho) = -\frac{1}{2\rho} \sum_{k \ge 0}
    \frac{(a-1)(a-2)\cdots(a-k)}{\rho^k}$, $a = n + 1/2$, which neglects
    $e^{\rho}\Gamma(a)/(2\rho^a)$, below $10^{-300}$ there.

    Called by:

    .. hlist::
       :columns: 3

       * :c:func:`crint_sum_shift`

    Calls:

    .. hlist::
       :columns: 3

       * :c:func:`crint_1_vec`

 
.. c:function:: void crint_2(void)


    File : :file:`utils/cpx_boys.irp.f`

    .. code:: fortran

        complex*16 function crint_2(n, rho)



    Calls:

    .. hlist::
       :columns: 3

       * :c:func:`zboysfun`
       * :c:func:`zboysfunnrp`

 
.. c:function:: void crint_2_vec(void)


    File : :file:`utils/cpx_boys.irp.f`

    .. code:: fortran

        subroutine crint_2_vec(n_max, rho, vals)


    Stores crint_2(n, rho) for n = 0, 1, ..., n_max in vals(0:n_max),
    where crint_2(n, rho) = $\int_0^1 t^{2n} \exp(-\rho t^2) dt$ for
    a complex argument rho. For |rho| < 0.35 a Taylor polynomial is
    used, for 0.35 <= |rho| < 3.5 crint_smallz_vec; for |rho| >= 3.5,
    zboysfun if Re(rho) >= 0,
    and zboysfunnrp (which returns $\exp(\rho)$ times the integral)
    followed by the $\exp(-\rho)$ rescaling if Re(rho) < 0.

    Calls:

    .. hlist::
       :columns: 3

       * :c:func:`crint_smallz_vec`
       * :c:func:`zboysfun`
       * :c:func:`zboysfunnrp`

 
.. c:function:: void crint_quad_1(void)


    File : :file:`utils/cpx_boys.irp.f`

    .. code:: fortran

        subroutine crint_quad_1(n, rho, n_quad, crint_quad)


    Approximates crint_1(n, rho) with a fixed n_quad-point quadrature
    of $\int_0^1 t^{2n} \exp(-\rho t^2) dt$: nodes t = i/n_quad,
    weights cycling 32, 12, 32, 14 with period 4 (indexed by i mod 4),
    weight 7 at the endpoint t = 1, factor 2/(45 n_quad).

 
.. c:function:: void crint_quad_12(void)


    File : :file:`utils/cpx_boys.irp.f`

    .. code:: fortran

        subroutine crint_quad_12(n, rho, n_quad, crint_quad)


    Approximates crint_1(n, rho) with a fixed n_quad-point quadrature:
    the rule of crint_quad_1 (nodes t = i/n_quad for
    $\int_0^1 t^{2n} \exp(-\rho t^2) dt$) is used for n = 0 and the
    rule of crint_quad_2 for n >= 1.

    Called by:

    .. hlist::
       :columns: 3

       * :c:func:`crint_quad_12_vec`

 
.. c:function:: void crint_quad_12_vec(void)


    File : :file:`utils/cpx_boys.irp.f`

    .. code:: fortran

        subroutine crint_quad_12_vec(n_max, rho, vals)


    Stores crint_quad_12(n, rho) for n = 0, 1, ..., n_max in
    vals(0:n_max), with n_quad fixed to 10000000.

    Calls:

    .. hlist::
       :columns: 3

       * :c:func:`crint_quad_12`

 
.. c:function:: void crint_quad_2(void)


    File : :file:`utils/cpx_boys.irp.f`

    .. code:: fortran

        subroutine crint_quad_2(n, rho, n_quad, crint_quad)


    Approximates crint_2(n, rho) with a fixed n_quad-point quadrature
    of $\frac{1}{2}\int_0^1 t^{n-1/2} \exp(-\rho t) dt$, the form
    obtained from the crint_2 integrand with the change of variable
    t = s^2: nodes t = i/n_quad, weights cycling 32, 12, 32, 14 with
    period 4, weight 7 at the endpoint t = 1, factor 1/(45 n_quad).

 
.. c:function:: void crint_smallz(void)


    File : :file:`utils/cpx_boys.irp.f`

    .. code:: fortran

        complex*16 function crint_smallz(n, rho)


    Complex Boys function by the series
    $F_n(\rho) = e^{-\rho} \sum_{k \ge 0}
      \frac{(2\rho)^k}{(2n+1)(2n+3)\cdots(2n+2k+1)}$.
    Accurate when $|\rho| < 3.5$ or $n > |\rho|$.

 
.. c:function:: void crint_smallz_vec(void)


    File : :file:`utils/cpx_boys.irp.f`

    .. code:: fortran

        subroutine crint_smallz_vec(n_max, rho, vals)


    Complex Boys functions $F_n(\rho)$, $n = 0, \dots, n_{max}$, for
    $|\rho| < 3.5$: series for $F_{n_{max}}$ (crint_smallz) and downward
    recursion
    $F_{n-1} = (2 \rho F_n + e^{-\rho}) / (2n-1)$.

    Called by:

    .. hlist::
       :columns: 3

       * :c:func:`crint_1_vec`
       * :c:func:`crint_2_vec`

 
.. c:function:: void crint_sum(void)


    File : :file:`utils/cpx_boys.irp.f`

    .. code:: fortran

        complex*16 function crint_sum(n_pt_out, rho, d1)



    Calls:

    .. hlist::
       :columns: 3

       * :c:func:`crint_1_vec`

 
.. c:function:: void crint_sum_shift(void)


    File : :file:`utils/cpx_boys.irp.f`

    .. code:: fortran

        complex*16 function crint_sum_shift(n_pt_out, rho, d1, log_fact)


    $e^{\rm log\_fact} \sum_{i\ \rm even} d_1(i) F_{i/2}(\rho)$, without
    forming $e^{\rm log\_fact}$ and $F_n(\rho)$ separately: for
    $\Re\rho < 0$ the scaled functions $e^{\rho} F_n(\rho)$ are multiplied
    by $e^{{\rm log\_fact} - \rho}$. With complex exponents $\Re\rho$ can be
    below $-709$, where $F_n(\rho)$ overflows and $e^{\rm log\_fact}$
    underflows, although their product is moderate.

    Calls:

    .. hlist::
       :columns: 3

       * :c:func:`crint_1_vec`
       * :c:func:`crint_1_vec_scaled`

 
.. c:function:: void dble_fact(void)


    File : :file:`utils/util.irp.f`

    .. code:: fortran

        double precision function dble_fact(n)



 
.. c:function:: void dble_fact_even(void)


    File : :file:`utils/util.irp.f`

    .. code:: fortran

        double precision function dble_fact_even(n) result(fact2)


    n!!

 
.. c:function:: void dble_fact_odd(void)


    File : :file:`utils/util.irp.f`

    .. code:: fortran

        double precision function dble_fact_odd(n) result(fact2)


    n!!

 
.. c:function:: void dble_logfact(void)


    File : :file:`utils/util.irp.f`

    .. code:: fortran

        double precision function dble_logfact(n) result(logfact2)


    n!!

 
.. c:function:: void derf_mu_x(void)


    File : :file:`utils/util.irp.f`

    .. code:: fortran

        double precision function derf_mu_x(mu,x)



 
.. c:function:: void diag_mat_per_fock_degen(void)


    File : :file:`utils/block_diag_degen.irp.f`

    .. code:: fortran

        subroutine diag_mat_per_fock_degen(fock_diag, mat_ref, n, thr_d, thr_nd, thr_deg, leigvec, reigvec, eigval)


    
    subroutine that diagonalizes a matrix mat_ref BY BLOCK
    
    the blocks are defined by the elements having the SAME DEGENERACIES in the entries "fock_diag"
    
    examples : all elements having degeneracy 1 in fock_diag (i.e. not being degenerated) will be treated together
    
             : all elements having degeneracy 2 in fock_diag (i.e. two elements are equal) will be treated together
    
             : all elements having degeneracy 3 in fock_diag (i.e. two elements are equal) will be treated together
    
    etc... the advantage is to guarentee no spurious mixing because of numerical problems.
    

    Calls:

    .. hlist::
       :columns: 3

       * :c:func:`dsort_big`
       * :c:func:`give_degen_full_list`
       * :c:func:`isort_big`
       * :c:func:`non_hrmt_bieig`

 
.. c:function:: void diag_mat_per_fock_degen_core(void)


    File : :file:`utils/block_diag_degen_core.irp.f`

    .. code:: fortran

        subroutine diag_mat_per_fock_degen_core(fock_diag, mat_ref, listcore,ncore, n, thr_d, thr_nd, thr_deg, leigvec, reigvec, eigval)


    
    subroutine that diagonalizes a matrix mat_ref BY BLOCK
    
    the blocks are defined by the elements having the SAME DEGENERACIES in the entries "fock_diag"
    
    the elements of listcore are untouched
    
    examples : all elements having degeneracy 1 in fock_diag (i.e. not being degenerated) will be treated together
    
             : all elements having degeneracy 2 in fock_diag (i.e. two elements are equal) will be treated together
    
             : all elements having degeneracy 3 in fock_diag (i.e. two elements are equal) will be treated together
    
    etc... the advantage is to guarentee no spurious mixing because of numerical problems.
    

    Calls:

    .. hlist::
       :columns: 3

       * :c:func:`dsort_big`
       * :c:func:`give_degen_full_listcore`
       * :c:func:`isort_big`
       * :c:func:`non_hrmt_bieig`

 
.. c:function:: void diag_nonsym_right(void)


    File : :file:`utils/linear_algebra.irp.f`

    .. code:: fortran

        subroutine diag_nonsym_right(n, A, A_ldim, V, V_ldim, energy, E_ldim)


    Diagonalizes the nonsymmetric n by n matrix A (A(A_ldim, n)) with
    LAPACK dgeevx (right eigenvectors, balancing). On exit, energy(i)
    and V(:, i) (V(V_ldim, n)) hold the eigenvalues and eigenvectors,
    sorted in increasing order of the stored eigenvalue; a complex
    pair (|Im| > 1.d-7) is stored as two columns: (Re, Im) of the
    eigenvalue and of the eigenvalue times the eigenvector.

    Called by:

    .. hlist::
       :columns: 3

       * :c:func:`davidson_diag_nonsym_hjj`

    Calls:

    .. hlist::
       :columns: 3

       * :c:func:`dgeevx`
       * :c:func:`dsort_big`

 
.. c:function:: void diagonalize_sym_matrix(void)


    File : :file:`utils/util.irp.f`

    .. code:: fortran

        subroutine diagonalize_sym_matrix(N, A, e)


    
    Diagonalize a symmetric matrix
    

    Calls:

    .. hlist::
       :columns: 3

       * :c:func:`dsyev`

 
.. c:function:: void dset_order(void)


    File : :file:`utils/sort.irp.f_template_90`

    .. code:: fortran

        subroutine dset_order(x,iorder,isize)


    array A has already been sorted, and iorder has contains the new order of
    elements of A. This subroutine changes the order of x to match the new order of A.

    Called by:

    .. hlist::
       :columns: 3

       * :c:data:`ao_coef_norm_cgtos_ord`
       * :c:data:`ao_coef_normalized_ordered`

 
.. c:function:: void dset_order_big(void)


    File : :file:`utils/sort.irp.f_template_90`

    .. code:: fortran

        subroutine dset_order_big(x,iorder,isize)


    array A has already been sorted, and iorder has contains the new order of
    elements of A. This subroutine changes the order of x to match the new order of A.
    This is a version for very large arrays where the indices need
    to be in integer*8 format

    Called by:

    .. hlist::
       :columns: 3

       * :c:func:`h_s2_u_0_nstates`
       * :c:func:`h_s2_u_0_nstates_openmp`
       * :c:func:`h_s2_u_0_two_e_nstates_openmp`
       * :c:func:`h_u_0_nstates`
       * :c:func:`h_u_0_nstates_openmp`
       * :c:data:`psi_bilinear_matrix_transp_values`
       * :c:data:`psi_bilinear_matrix_values`
       * :c:func:`restore_symmetry`

 
.. c:function:: void eigsvd(void)


    File : :file:`utils/linear_algebra.irp.f`

    .. code:: fortran

        subroutine eigSVD(A,LDA,U,LDU,D,Vt,LDVt,m,n)


    Algorithm 3 of https://arxiv.org/pdf/1810.06860.pdf
    
    A(m,n) = U(m,n) D(n) Vt(n,n) with m>n

    Calls:

    .. hlist::
       :columns: 3

       * :c:func:`dgemm`
       * :c:func:`dscal`
       * :c:func:`lapack_diagd`
       * :c:func:`svd`

 
.. c:function:: void erf_e(void)


    File : :file:`utils/cpx_erf.irp.f`

    .. code:: fortran

        complex*16 function erf_E(x, yabs)



 
.. c:function:: void erf_f(void)


    File : :file:`utils/cpx_erf.irp.f`

    .. code:: fortran

        double precision function erf_F(x, yabs)



 
.. c:function:: void erf_g(void)


    File : :file:`utils/cpx_erf.irp.f`

    .. code:: fortran

        complex*16 function erf_G(x, yabs)



 
.. c:function:: void erf_h(void)


    File : :file:`utils/cpx_erf.irp.f`

    .. code:: fortran

        complex*16 function erf_H(x, yabs)



 
.. c:function:: void exp_matrix(void)


    File : :file:`utils/linear_algebra.irp.f`

    .. code:: fortran

        subroutine exp_matrix(X,n,exp_X)


    exponential of the matrix X: X has to be ANTI HERMITIAN !!
    
    taken from Hellgaker, jorgensen, Olsen book
    
    section evaluation of matrix exponential (Eqs. 3.1.29 to 3.1.31)

    Calls:

    .. hlist::
       :columns: 3

       * :c:func:`dgemm`
       * :c:func:`get_a_squared`
       * :c:func:`lapack_diagd`

 
.. c:function:: void exp_matrix_taylor(void)


    File : :file:`utils/linear_algebra.irp.f`

    .. code:: fortran

        subroutine exp_matrix_taylor(X,n,exp_X,converged)


    exponential of a general real matrix X using the Taylor expansion of exp(X)
    
    returns the logical converged which checks the convergence
    exponential of X using Taylor expansion

    Calls:

    .. hlist::
       :columns: 3

       * :c:func:`dgemm`

 
.. c:function:: void extrapolate_data(void)


    File : :file:`utils/extrapolation.irp.f`

    .. code:: fortran

        subroutine extrapolate_data(N_data, data, pt2, output)


    Extrapolate the data to the FCI limit

    Calls:

    .. hlist::
       :columns: 3

       * :c:func:`get_pseudo_inverse`

 
.. c:function:: void f_integral(void)


    File : :file:`utils/integration.irp.f`

    .. code:: fortran

        double precision function F_integral(n,p)


    function that calculates the following integral
    \int_{\-infty}^{+\infty} x^n \exp(-p x^2) dx

 
.. c:function:: void fact(void)


    File : :file:`utils/util.irp.f`

    .. code:: fortran

        double precision function fact(n)


    n!

 
.. c:function:: void fc_integral(void)


    File : :file:`utils/cgtos_utils.irp.f`

    .. code:: fortran

        complex*16 function Fc_integral(n, inv_sq_p)


    function that calculates the following integral
    \int_{\-infty}^{+\infty} x^n \exp(-p x^2) dx
    for complex valued p

 
.. c:function:: void find_rotation(void)


    File : :file:`utils/linear_algebra.irp.f`

    .. code:: fortran

        subroutine find_rotation(A,LDA,B,m,C,n)


    Find A.C = B

    Calls:

    .. hlist::
       :columns: 3

       * :c:func:`dgemm`
       * :c:func:`get_pseudo_inverse`

 
.. c:function:: void format_w_error(void)


    File : :file:`utils/format_w_error.irp.f`

    .. code:: fortran

        subroutine format_w_error(value,error,size_nb,max_nb_digits,format_value,str_error)


    Format for double precision, value(error)

    Calls:

    .. hlist::
       :columns: 3

       * :c:func:`lock_io`
       * :c:func:`unlock_io`

 
.. c:function:: void gaussian_product(void)


    File : :file:`utils/integration.irp.f`

    .. code:: fortran

        subroutine gaussian_product(a,xa,b,xb,k,p,xp)


    Gaussian product in 1D.
    e^{-a (x-x_A)^2} e^{-b (x-x_B)^2} = K_{ab}^x e^{-p (x-x_P)^2}

    Called by:

    .. hlist::
       :columns: 3

       * :c:func:`give_explicit_poly_and_gaussian`
       * :c:func:`give_explicit_poly_and_gaussian_double`

 
.. c:function:: void gaussian_product_v(void)


    File : :file:`utils/integration.irp.f`

    .. code:: fortran

        subroutine gaussian_product_v(a, xa, LD_xa, b, xb, k, p, xp, n_points)


    
    Gaussian product in 1D.
    e^{-a (x-x_A)^2} e^{-b (x-x_B)^2} = K_{ab}^x e^{-p (x-x_P)^2}
    
    Using multiple A centers
    

    Called by:

    .. hlist::
       :columns: 3

       * :c:func:`give_explicit_poly_and_gaussian_v`

 
.. c:function:: void gaussian_product_x(void)


    File : :file:`utils/integration.irp.f`

    .. code:: fortran

        subroutine gaussian_product_x(a,xa,b,xb,k,p,xp)


    Gaussian product in 1D.
    e^{-a (x-x_A)^2} e^{-b (x-x_B)^2} = K_{ab}^x e^{-p (x-x_P)^2}

    Called by:

    .. hlist::
       :columns: 3

       * :c:func:`overlap_gaussian_xyz`

 
.. c:function:: void gaussian_product_x_v(void)


    File : :file:`utils/integration.irp.f`

    .. code:: fortran

        subroutine gaussian_product_x_v(a,xa,b,xb,k,p,xp,n_points)


    Gaussian product in 1D with multiple xa
    e^{-a (x-x_A)^2} e^{-b (x-x_B)^2} = K_{ab}^x e^{-p (x-x_P)^2}

 
.. c:function:: void get_a_squared(void)


    File : :file:`utils/linear_algebra.irp.f`

    .. code:: fortran

        subroutine get_A_squared(A,n,A2)


    A2 = A A where A is n x n matrix. Use the dgemm routine

    Called by:

    .. hlist::
       :columns: 3

       * :c:func:`exp_matrix`

    Calls:

    .. hlist::
       :columns: 3

       * :c:func:`dgemm`

 
.. c:function:: void get_ab_prod(void)


    File : :file:`utils/linear_algebra.irp.f`

    .. code:: fortran

        subroutine get_AB_prod(A,n,m,B,l,AB)


    AB = A B where A is n x m, B is m x l. Use the dgemm routine

    Calls:

    .. hlist::
       :columns: 3

       * :c:func:`dgemm`

 
.. c:function:: void get_inverse(void)


    File : :file:`utils/linear_algebra.irp.f`

    .. code:: fortran

        subroutine get_inverse(A,LDA,m,C,LDC)


    Returns the inverse of the square matrix A

    Called by:

    .. hlist::
       :columns: 3

       * :c:data:`ao_ortho_canonical_coef_inv`
       * :c:data:`overlap_states`

    Calls:

    .. hlist::
       :columns: 3

       * :c:func:`dgetrf`
       * :c:func:`dgetri`

 
.. c:function:: void get_inverse_complex(void)


    File : :file:`utils/linear_algebra.irp.f`

    .. code:: fortran

        subroutine get_inverse_complex(A,LDA,m,C,LDC)


    Returns the inverse of the square matrix A

    Calls:

    .. hlist::
       :columns: 3

       * :c:func:`zgetrf`
       * :c:func:`zgetri`

 
.. c:function:: void get_pseudo_inverse(void)


    File : :file:`utils/linear_algebra.irp.f`

    .. code:: fortran

        subroutine get_pseudo_inverse(A, LDA, m, n, C, LDC, cutoff)


    Find C = A^-1: A(m,n), C(n,m)

    Called by:

    .. hlist::
       :columns: 3

       * :c:data:`ao_cart_to_sphe_inv`
       * :c:data:`ao_cart_to_sphe_overlap_inv`
       * :c:func:`extrapolate_data`
       * :c:func:`find_rotation`
       * :c:data:`s_inv`

    Calls:

    .. hlist::
       :columns: 3

       * :c:func:`dgemm`
       * :c:func:`dgesvd`

 
.. c:function:: void get_pseudo_inverse_complex(void)


    File : :file:`utils/linear_algebra.irp.f`

    .. code:: fortran

        subroutine get_pseudo_inverse_complex(A,LDA,m,n,C,LDC,cutoff)


    Find C = A^-1

    Called by:

    .. hlist::
       :columns: 3

       * :c:data:`s_inv_complex`

    Calls:

    .. hlist::
       :columns: 3

       * :c:func:`zgesvd`

 
.. c:function:: void get_total_available_memory(void)


    File : :file:`utils/memory.irp.f`

    .. code:: fortran

        integer function get_total_available_memory() result(res)


    Returns the total available memory on the current machine

 
.. c:function:: void give_degen(void)


    File : :file:`utils/util.irp.f`

    .. code:: fortran

        subroutine give_degen(A, n, shift, list_degen, n_degen_list)


    returns n_degen_list :: the number of degenerated SET of elements (i.e. with \|A(i)-A(i+1)\| below shift)
    
    for each of these sets, list_degen(1,i) = first degenerate element of the set i,
    
                            list_degen(2,i) = last degenerate element of the set i.

 
.. c:function:: void give_degen_full_list(void)


    File : :file:`utils/block_diag_degen.irp.f`

    .. code:: fortran

        subroutine give_degen_full_list(A, n, thr, list_degen, n_degen_list)


    you enter with an array A(n) and spits out all the elements degenerated up to thr
    
    the elements of A(n) DON'T HAVE TO BE SORTED IN THE ENTRANCE: TOTALLY GENERAL
    
    list_degen(i,0) = number of degenerate entries
    
    list_degen(i,1) = index of the first degenerate entry
    
    list_degen(i,2:list_degen(i,0)) = list of all other dengenerate entries
    
    if list_degen(i,0) == 1 it means that there is no degeneracy for that element

    Called by:

    .. hlist::
       :columns: 3

       * :c:func:`diag_mat_per_fock_degen`

 
.. c:function:: void give_degen_full_listcore(void)


    File : :file:`utils/block_diag_degen_core.irp.f`

    .. code:: fortran

        subroutine give_degen_full_listcore(A, n, listcore, ncore, thr, list_degen, n_degen_list)


    you enter with an array A(n) and spits out all the elements degenerated up to thr
    
    the elements of A(n) DON'T HAVE TO BE SORTED IN THE ENTRANCE: TOTALLY GENERAL
    
    list_degen(i,0) = number of degenerate entries
    
    list_degen(i,1) = index of the first degenerate entry
    
    list_degen(i,2:list_degen(i,0)) = list of all other dengenerate entries
    
    if list_degen(i,0) == 1 it means that there is no degeneracy for that element
    
    if list_degen(i,0) >= 1000 it means that it is core orbitals

    Called by:

    .. hlist::
       :columns: 3

       * :c:func:`diag_mat_per_fock_degen_core`

 
.. c:function:: void give_explicit_cpoly_and_cgaussian(void)


    File : :file:`utils/cgtos_utils.irp.f`

    .. code:: fortran

        subroutine give_explicit_cpoly_and_cgaussian(P_new, P_center, p, fact_k, iorder, &
                       alpha, beta, a, b, Ae_center, Be_center, Ap_center, Bp_center, dim)


    
    Transforms the product of
    
      (x - x_Ap)^a(1) (x - x_Bp)^b(1) exp(-alpha (x - x_Ae)^2) exp(-beta (x - x_Be)^2) x
      (y - y_Ap)^a(2) (y - y_Bp)^b(2) exp(-alpha (y - y_Ae)^2) exp(-beta (y - y_Be)^2) x
      (z - z_Ap)^a(3) (z - z_Bp)^b(3) exp(-alpha (z - z_Ae)^2) exp(-beta (z - z_Be)^2)
    
    into
      fact_k * [sum (l_x = 0,i_order(1)) P_new(l_x,1) * (x-P_center(1))^l_x] exp (-p (x-P_center(1))^2)
             * [sum (l_y = 0,i_order(2)) P_new(l_y,2) * (y-P_center(2))^l_y] exp (-p (y-P_center(2))^2)
             * [sum (l_z = 0,i_order(3)) P_new(l_z,3) * (z-P_center(3))^l_z] exp (-p (z-P_center(3))^2)
    
    WARNING ::: IF fact_k is too smal then:
    returns a "s" function centered in zero
    with an inifinite exponent and a zero polynom coef
    

    Called by:

    .. hlist::
       :columns: 3

       * :c:func:`give_explicit_cpoly_and_cgaussian_log`
       * :c:func:`overlap_cgaussian_xyz_lpref`

    Calls:

    .. hlist::
       :columns: 3

       * :c:func:`cgaussian_product`
       * :c:func:`multiply_cpoly`
       * :c:func:`recentered_cpoly2`

 
.. c:function:: void give_explicit_cpoly_and_cgaussian_log(void)


    File : :file:`utils/cgtos_utils.irp.f`

    .. code:: fortran

        subroutine give_explicit_cpoly_and_cgaussian_log(P_new, P_center, p, log_fact_k, iorder, &
                       alpha, beta, a, b, Ae_center, Be_center, Ap_center, Bp_center, dim)


    Same as give_explicit_cpoly_and_cgaussian, but returns the exponent
    log_fact_k $= -\alpha\beta/(\alpha+\beta)\,(A_e-B_e)^2$ instead of
    fact_k $= e^{\rm log\_fact\_k}$, which can underflow although the
    integrals of the pair do not vanish (complex exponents). Negligible pairs
    are returned as in give_explicit_cpoly_and_cgaussian ($p = 10^{14}$, zero
    polynomial).

    Called by:

    .. hlist::
       :columns: 3

       * :c:func:`ao_2e_cgtos_schwartz_accel`
       * :c:func:`ao_two_e_integral_cgtos_prim`

    Calls:

    .. hlist::
       :columns: 3

       * :c:func:`give_explicit_cpoly_and_cgaussian`

 
.. c:function:: void give_explicit_poly_and_gaussian(void)


    File : :file:`utils/integration.irp.f`

    .. code:: fortran

        subroutine give_explicit_poly_and_gaussian(P_new,P_center,p,fact_k,iorder,alpha,beta,a,b,A_center,B_center,dim)


    Transforms the product of
             (x-x_A)^a(1) (x-x_B)^b(1) (x-x_A)^a(2) (y-y_B)^b(2) (z-z_A)^a(3) (z-z_B)^b(3) exp(-(r-A)^2 alpha) exp(-(r-B)^2 beta)
    into
           fact_k * [ sum (l_x = 0,i_order(1)) P_new(l_x,1) * (x-P_center(1))^l_x ] exp (- p (x-P_center(1))^2 )
                  * [ sum (l_y = 0,i_order(2)) P_new(l_y,2) * (y-P_center(2))^l_y ] exp (- p (y-P_center(2))^2 )
                  * [ sum (l_z = 0,i_order(3)) P_new(l_z,3) * (z-P_center(3))^l_z ] exp (- p (z-P_center(3))^2 )
    
    WARNING ::: IF fact_k is too smal then:
    returns a "s" function centered in zero
    with an inifinite exponent and a zero polynom coef

    Called by:

    .. hlist::
       :columns: 3

       * :c:func:`ao_two_e_integral_erf`
       * :c:func:`ao_two_e_integral_general`
       * :c:func:`ao_two_e_integral_schwartz_accel`
       * :c:func:`ao_two_e_integral_schwartz_accel_erf`
       * :c:func:`give_explicit_poly_and_gaussian_double`
       * :c:func:`overlap_gaussian_xyz`

    Calls:

    .. hlist::
       :columns: 3

       * :c:func:`gaussian_product`
       * :c:func:`multiply_poly`
       * :c:func:`recentered_poly2`

 
.. c:function:: void give_explicit_poly_and_gaussian_double(void)


    File : :file:`utils/integration.irp.f`

    .. code:: fortran

        subroutine give_explicit_poly_and_gaussian_double(P_new,P_center,p,fact_k,iorder,alpha,beta,gama,a,b,A_center,B_center,Nucl_center,dim)


    Transforms the product of
             (x-x_A)^a(1) (x-x_B)^b(1) (x-x_A)^a(2) (y-y_B)^b(2) (z-z_A)^a(3) (z-z_B)^b(3)
             exp(-(r-A)^2 alpha) exp(-(r-B)^2 beta) exp(-(r-Nucl_center)^2 gama
    
    into
           fact_k * [ sum (l_x = 0,i_order(1)) P_new(l_x,1) * (x-P_center(1))^l_x ] exp (- p (x-P_center(1))^2 )
                  * [ sum (l_y = 0,i_order(2)) P_new(l_y,2) * (y-P_center(2))^l_y ] exp (- p (y-P_center(2))^2 )
                  * [ sum (l_z = 0,i_order(3)) P_new(l_z,3) * (z-P_center(3))^l_z ] exp (- p (z-P_center(3))^2 )

    Calls:

    .. hlist::
       :columns: 3

       * :c:func:`gaussian_product`
       * :c:func:`give_explicit_poly_and_gaussian`

 
.. c:function:: void give_explicit_poly_and_gaussian_v(void)


    File : :file:`utils/integration.irp.f`

    .. code:: fortran

        subroutine give_explicit_poly_and_gaussian_v(P_new, ldp, P_center, p, fact_k, iorder, alpha, beta, a, b, A_center, LD_A, B_center, n_points)


    Transforms the product of
             (x-x_A)^a(1) (x-x_B)^b(1) (y-y_A)^a(2) (y-y_B)^b(2) (z-z_A)^a(3) (z-z_B)^b(3) exp(-(r-A)^2 alpha) exp(-(r-B)^2 beta)
    into
           fact_k * [ sum (l_x = 0,i_order(1)) P_new(l_x,1) * (x-P_center(1))^l_x ] exp (- p (x-P_center(1))^2 )
                  * [ sum (l_y = 0,i_order(2)) P_new(l_y,2) * (y-P_center(2))^l_y ] exp (- p (y-P_center(2))^2 )
                  * [ sum (l_z = 0,i_order(3)) P_new(l_z,3) * (z-P_center(3))^l_z ] exp (- p (z-P_center(3))^2 )
    
    WARNING                      :: : IF fact_k is too smal then:
    returns a "s" function centered in zero
    with an inifinite exponent and a zero polynom coef

    Called by:

    .. hlist::
       :columns: 3

       * :c:func:`overlap_gaussian_xyz_v`

    Calls:

    .. hlist::
       :columns: 3

       * :c:func:`gaussian_product_v`
       * :c:func:`multiply_poly_v`
       * :c:func:`recentered_poly2_v`
       * :c:func:`recentered_poly2_v0`

 
.. c:function:: void give_explicit_poly_and_gaussian_x(void)


    File : :file:`utils/integration.irp.f`

    .. code:: fortran

        subroutine give_explicit_poly_and_gaussian_x(P_new,P_center,p,fact_k,iorder,alpha,beta,a,b,A_center,B_center,dim)


    Transform the product of
             (x-x_A)^a(1) (x-x_B)^b(1) (x-x_A)^a(2) (y-y_B)^b(2) (z-z_A)^a(3) (z-z_B)^b(3) exp(-(r-A)^2 alpha) exp(-(r-B)^2 beta)
    into
           fact_k  (x-x_P)^iorder(1)  (y-y_P)^iorder(2)  (z-z_P)^iorder(3) exp(-p(r-P)^2)

    Called by:

    .. hlist::
       :columns: 3

       * :c:func:`overlap_gaussian_x`

    Calls:

    .. hlist::
       :columns: 3

       * :c:func:`multiply_poly`
       * :c:func:`recentered_poly2`

 
.. c:function:: void give_pol_in_r(void)


    File : :file:`utils/prim_in_r.irp.f`

    .. code:: fortran

        double precision function give_pol_in_r(r,pol,center, alpha,iorder, max_dim)



 
.. c:function:: void hermite(void)


    File : :file:`utils/integration.irp.f`

    .. code:: fortran

        double precision function hermite(n,x)


    Hermite polynomial

 
.. c:function:: void i2set_order(void)


    File : :file:`utils/sort.irp.f_template_90`

    .. code:: fortran

        subroutine i2set_order(x,iorder,isize)


    array A has already been sorted, and iorder has contains the new order of
    elements of A. This subroutine changes the order of x to match the new order of A.

 
.. c:function:: void i2set_order_big(void)


    File : :file:`utils/sort.irp.f_template_90`

    .. code:: fortran

        subroutine i2set_order_big(x,iorder,isize)


    array A has already been sorted, and iorder has contains the new order of
    elements of A. This subroutine changes the order of x to match the new order of A.
    This is a version for very large arrays where the indices need
    to be in integer*8 format

 
.. c:function:: void i8set_order(void)


    File : :file:`utils/sort.irp.f_template_90`

    .. code:: fortran

        subroutine i8set_order(x,iorder,isize)


    array A has already been sorted, and iorder has contains the new order of
    elements of A. This subroutine changes the order of x to match the new order of A.

 
.. c:function:: void i8set_order_big(void)


    File : :file:`utils/sort.irp.f_template_90`

    .. code:: fortran

        subroutine i8set_order_big(x,iorder,isize)


    array A has already been sorted, and iorder has contains the new order of
    elements of A. This subroutine changes the order of x to match the new order of A.
    This is a version for very large arrays where the indices need
    to be in integer*8 format

    Called by:

    .. hlist::
       :columns: 3

       * :c:data:`psi_bilinear_matrix_transp_values`
       * :c:data:`psi_bilinear_matrix_values`
       * :c:func:`restore_symmetry`

 
.. c:function:: void is_same_spin(void)


    File : :file:`utils/util.irp.f`

    .. code:: fortran

        logical function is_same_spin(sigma_1, sigma_2)


    
    true if sgn(sigma_1) = sgn(sigma_2)
    

 
.. c:function:: void iset_order(void)


    File : :file:`utils/sort.irp.f_template_90`

    .. code:: fortran

        subroutine iset_order(x,iorder,isize)


    array A has already been sorted, and iorder has contains the new order of
    elements of A. This subroutine changes the order of x to match the new order of A.

 
.. c:function:: void iset_order_big(void)


    File : :file:`utils/sort.irp.f_template_90`

    .. code:: fortran

        subroutine iset_order_big(x,iorder,isize)


    array A has already been sorted, and iorder has contains the new order of
    elements of A. This subroutine changes the order of x to match the new order of A.
    This is a version for very large arrays where the indices need
    to be in integer*8 format

 
.. c:function:: void isnan(void)


    File : :file:`utils/util.irp.f`

    .. code:: fortran

        logical function isnan(x)


    Return .true. if x is NaN (the test x /= x is true only for NaN).

 
.. c:function:: void kronecker_delta(void)


    File : :file:`utils/util.irp.f`

    .. code:: fortran

        function Kronecker_delta(i, j) result(delta)


    Kronecker Delta

 
.. c:function:: void lapack_diag(void)


    File : :file:`utils/linear_algebra.irp.f`

    .. code:: fortran

        subroutine lapack_diag(eigvalues,eigvectors,H,nmax,n)


    Diagonalize matrix H
    
    H is untouched between input and ouptut
    
    eigevalues(i) = ith lowest eigenvalue of the H matrix
    
    eigvectors(i,j) = <i|psi_j> where i is the basis function and psi_j is the j th eigenvector
    

    Called by:

    .. hlist::
       :columns: 3

       * :c:data:`ci_electronic_energy`
       * :c:data:`difference_dm_eigvect`
       * :c:func:`mo_as_eigvectors_of_mo_matrix`
       * :c:data:`multi_s_x_dipole_moment_eigenvec`
       * :c:data:`psi_coef_cas_diagonalized`

    Calls:

    .. hlist::
       :columns: 3

       * :c:func:`dsyev`

 
.. c:function:: void lapack_diag_complex(void)


    File : :file:`utils/linear_algebra.irp.f`

    .. code:: fortran

        subroutine lapack_diag_complex(eigvalues,eigvectors,H,nmax,n)


    Diagonalize matrix H (complex)
    
    H is untouched between input and ouptut
    
    eigevalues(i) = ith lowest eigenvalue of the H matrix
    
    eigvectors(i,j) = <i|psi_j> where i is the basis function and psi_j is the j th eigenvector
    

    Calls:

    .. hlist::
       :columns: 3

       * :c:func:`zheev`

 
.. c:function:: void lapack_diagd(void)


    File : :file:`utils/linear_algebra.irp.f`

    .. code:: fortran

        subroutine lapack_diagd(eigvalues,eigvectors,H,nmax,n)


    Diagonalize matrix H
    
    H is untouched between input and ouptut
    
    eigevalues(i) = ith lowest eigenvalue of the H matrix
    
    eigvectors(i,j) = <i|psi_j> where i is the basis function and psi_j is the j th eigenvector
    

    Called by:

    .. hlist::
       :columns: 3

       * :c:func:`eigsvd`
       * :c:func:`exp_matrix`
       * :c:data:`inertia_tensor_eigenvectors`

    Calls:

    .. hlist::
       :columns: 3

       * :c:func:`dsyevd`

 
.. c:function:: void lapack_diagd_complex(void)


    File : :file:`utils/linear_algebra.irp.f`

    .. code:: fortran

        subroutine lapack_diagd_complex(eigvalues,eigvectors,H,nmax,n)


    Diagonalize matrix H(complex)
    
    H is untouched between input and ouptut
    
    eigevalues(i) = ith lowest eigenvalue of the H matrix
    
    eigvectors(i,j) = <i|psi_j> where i is the basis function and psi_j is the j th eigenvector
    

    Calls:

    .. hlist::
       :columns: 3

       * :c:func:`zheevd`

 
.. c:function:: void lapack_diagd_diag_complex(void)


    File : :file:`utils/linear_algebra.irp.f`

    .. code:: fortran

        subroutine lapack_diagd_diag_complex(eigvalues,eigvectors,H,nmax,n)


    Diagonalize matrix H(complex)
    
    H is untouched between input and ouptut
    
    eigevalues(i) = ith lowest eigenvalue of the H matrix
    
    eigvectors(i,j) = <i|psi_j> where i is the basis function and psi_j is the j th eigenvector
    

    Calls:

    .. hlist::
       :columns: 3

       * :c:func:`zheev`
       * :c:func:`zheevd`

 
.. c:function:: void lapack_diagd_diag_in_place_complex(void)


    File : :file:`utils/linear_algebra.irp.f`

    .. code:: fortran

        subroutine lapack_diagd_diag_in_place_complex(eigvalues,eigvectors,nmax,n)


    Diagonalize matrix H(complex)
    
    H is untouched between input and ouptut
    
    eigevalues(i) = ith lowest eigenvalue of the H matrix
    
    eigvectors(i,j) = <i|psi_j> where i is the basis function and psi_j is the j th eigenvector
    

    Calls:

    .. hlist::
       :columns: 3

       * :c:func:`zheev`
       * :c:func:`zheevd`

 
.. c:function:: void logfact(void)


    File : :file:`utils/util.irp.f`

    .. code:: fortran

        double precision function logfact(n)


    n!

 
.. c:function:: void lowercase(void)


    File : :file:`utils/util.irp.f`

    .. code:: fortran

        subroutine lowercase(txt,n)


    Transform to lower case

    Called by:

    .. hlist::
       :columns: 3

       * :c:data:`pg_irrep_allowed`

 
.. c:function:: void map_load_from_disk(void)


    File : :file:`utils/map_functions.irp.f`

    .. code:: fortran

        subroutine map_load_from_disk(filename,map)


    Loads a consolidated map from the three files written by
    map_save_to_disk: the files are mapped read only with mmap and
    the key and value arrays of each block become views into them.
    The map is left in the consolidated state; the run stops if it
    is already consolidated or if a key < 0 or a value > 1.e30.

    Called by:

    .. hlist::
       :columns: 3

       * :c:data:`ao_two_e_integrals_erf_in_map`
       * :c:data:`ao_two_e_integrals_in_map`
       * :c:data:`mo_two_e_integrals_erf_in_map`
       * :c:data:`mo_two_e_integrals_in_map`

    Calls:

    .. hlist::
       :columns: 3

       * :c:func:`c_f_pointer`
       * :c:func:`mmap`

 
.. c:function:: void map_save_to_disk(void)


    File : :file:`utils/map_functions.irp.f`

    .. code:: fortran

        subroutine map_save_to_disk(filename,map)


    Consolidates the map and writes it to disk. After sorting each
    block by key, the keys and values of all blocks are copied into
    three new files (filename//'_consolidated_idx', '_key',
    '_value') mapped with mmap, and the block arrays become views
    into them. The map is left in the consolidated state. Stops if
    the map is empty or already consolidated.

    Called by:

    .. hlist::
       :columns: 3

       * :c:data:`ao_two_e_integrals_erf_in_map`
       * :c:data:`ao_two_e_integrals_in_map`
       * :c:data:`mo_two_e_integrals_erf_in_map`
       * :c:data:`mo_two_e_integrals_in_map`
       * :c:func:`save_erf_two_e_integrals_ao`
       * :c:func:`save_erf_two_e_integrals_mo`
       * :c:func:`save_erf_two_e_ints_ao_into_ints_ao`
       * :c:func:`save_erf_two_e_ints_mo_into_ints_mo`

    Calls:

    .. hlist::
       :columns: 3

       * :c:func:`c_f_pointer`
       * :c:func:`map_sort`
       * :c:func:`mmap`
       * :c:func:`msync`

 
.. c:function:: void matrix_vector_product_complex(void)


    File : :file:`utils/linear_algebra.irp.f`

    .. code:: fortran

        subroutine matrix_vector_product_complex(u0,u1,matrix,sze,lda)


    performs u1 =! performs u1 +( u0 * matrix)

    Calls:

    .. hlist::
       :columns: 3

       * :c:func:`zhemv`

 
.. c:function:: void memory_of_double(void)


    File : :file:`utils/memory.irp.f`

    .. code:: fortran

        double precision function memory_of_double(n)


    Computes the memory required for n double precision elements in gigabytes.

 
.. c:function:: void memory_of_double8(void)


    File : :file:`utils/memory.irp.f`

    .. code:: fortran

        double precision function memory_of_double8(n)


    Computes the memory required for n double precision elements in gigabytes.

 
.. c:function:: void memory_of_int(void)


    File : :file:`utils/memory.irp.f`

    .. code:: fortran

        double precision function memory_of_int(n)


    Computes the memory required for n double precision elements in gigabytes.

 
.. c:function:: void memory_of_int8(void)


    File : :file:`utils/memory.irp.f`

    .. code:: fortran

        double precision function memory_of_int8(n)


    Computes the memory required for n double precision elements in gigabytes.

 
.. c:function:: void multiply_cpoly(void)


    File : :file:`utils/cgtos_utils.irp.f`

    .. code:: fortran

        subroutine multiply_cpoly(b, nb, c, nc, d, nd)


    Multiply two complex polynomials
    D(t) =! D(t) +( B(t) * C(t))

    Called by:

    .. hlist::
       :columns: 3

       * :c:func:`general_primitive_integral_cgtos`
       * :c:func:`give_cpolynomial_mult_center_one_e`
       * :c:func:`give_explicit_cpoly_and_cgaussian`
       * :c:func:`i_x1_pol_mult_a1_cgtos`
       * :c:func:`i_x1_pol_mult_a2_cgtos`
       * :c:func:`i_x1_pol_mult_one_e_cgtos`
       * :c:func:`i_x1_pol_mult_recurs_cgtos`
       * :c:func:`i_x2_pol_mult_cgtos`
       * :c:func:`i_x2_pol_mult_one_e_cgtos`

 
.. c:function:: void multiply_poly(void)


    File : :file:`utils/integration.irp.f`

    .. code:: fortran

        subroutine multiply_poly(b,nb,c,nc,d,nd)


    Multiply two polynomials
    D(t) =! D(t) +( B(t)*C(t))

    Called by:

    .. hlist::
       :columns: 3

       * :c:func:`general_primitive_integral_erf`
       * :c:func:`give_explicit_poly_and_gaussian`
       * :c:func:`give_explicit_poly_and_gaussian_x`
       * :c:func:`give_polynomial_mult_center_one_e`
       * :c:func:`give_polynomial_mult_center_one_e_erf`
       * :c:func:`give_polynomial_mult_center_one_e_erf_opt`

    Calls:

    .. hlist::
       :columns: 3

       * :c:func:`multiply_poly_b0`
       * :c:func:`multiply_poly_b1`
       * :c:func:`multiply_poly_b2`
       * :c:func:`multiply_poly_c0`
       * :c:func:`multiply_poly_c1`
       * :c:func:`multiply_poly_c2`

 
.. c:function:: void multiply_poly_b0(void)


    File : :file:`utils/integration.irp.f`

    .. code:: fortran

        subroutine multiply_poly_b0(b,c,nc,d,nd)


    Multiply two polynomials
    D(t) =! D(t) +( B(t)*C(t))

    Called by:

    .. hlist::
       :columns: 3

       * :c:func:`multiply_poly`

 
.. c:function:: void multiply_poly_b1(void)


    File : :file:`utils/integration.irp.f`

    .. code:: fortran

        subroutine multiply_poly_b1(b,c,nc,d,nd)


    Multiply two polynomials
    D(t) =! D(t) +( B(t)*C(t))

    Called by:

    .. hlist::
       :columns: 3

       * :c:func:`multiply_poly`

 
.. c:function:: void multiply_poly_b2(void)


    File : :file:`utils/integration.irp.f`

    .. code:: fortran

        subroutine multiply_poly_b2(b,c,nc,d,nd)


    Multiply two polynomials
    D(t) =! D(t) +( B(t)*C(t))

    Called by:

    .. hlist::
       :columns: 3

       * :c:func:`multiply_poly`

 
.. c:function:: void multiply_poly_c0(void)


    File : :file:`utils/integration.irp.f`

    .. code:: fortran

        subroutine multiply_poly_c0(b,nb,c,d,nd)


    Multiply two polynomials
    D(t) =! D(t) +( B(t)*C(t))

    Called by:

    .. hlist::
       :columns: 3

       * :c:func:`multiply_poly`

 
.. c:function:: void multiply_poly_c1(void)


    File : :file:`utils/integration.irp.f`

    .. code:: fortran

        subroutine multiply_poly_c1(b,nb,c,d,nd)


    Multiply two polynomials
    D(t) =! D(t) +( B(t)*C(t))

    Called by:

    .. hlist::
       :columns: 3

       * :c:func:`multiply_poly`

 
.. c:function:: void multiply_poly_c2(void)


    File : :file:`utils/integration.irp.f`

    .. code:: fortran

        subroutine multiply_poly_c2(b,nb,c,d,nd)


    Multiply two polynomials
    D(t) =! D(t) +( B(t)*C(t))

    Called by:

    .. hlist::
       :columns: 3

       * :c:func:`i_x1_pol_mult_one_e`
       * :c:func:`i_x2_pol_mult_one_e`
       * :c:func:`multiply_poly`

 
.. c:function:: void multiply_poly_v(void)


    File : :file:`utils/integration.irp.f`

    .. code:: fortran

        subroutine multiply_poly_v(b,nb,c,nc,d,nd,n_points)


    Multiply pairs of polynomials
    D(t) =! D(t) +( B(t)*C(t))

    Called by:

    .. hlist::
       :columns: 3

       * :c:func:`give_explicit_poly_and_gaussian_v`

 
.. c:function:: void normalize(void)


    File : :file:`utils/util.irp.f`

    .. code:: fortran

        subroutine normalize(u,sze)


    Normalizes vector u

    Called by:

    .. hlist::
       :columns: 3

       * :c:func:`copy_h_apply_buffer_to_wf`
       * :c:func:`davidson_diag_csf_hjj`
       * :c:func:`davidson_diag_hjj_sjj`
       * :c:func:`davidson_diag_nonsym_hjj`
       * :c:func:`save_wavefunction_general`

    Calls:

    .. hlist::
       :columns: 3

       * :c:func:`dscal`

 
.. c:function:: void nullify_small_elements(void)


    File : :file:`utils/linear_algebra.irp.f`

    .. code:: fortran

        subroutine nullify_small_elements(m,n,A,LDA,thresh)


    Nullifies, in place, the small elements of the m by n matrix A
    (stored as A(LDA, n)). An element is set to zero if |A(i,j)| <
    1.d-99 or |A(i,j)| / amax < thresh, where amax is the largest
    modulus of the elements of A. If amax = 0, A is left unchanged.

    Called by:

    .. hlist::
       :columns: 3

       * :c:data:`ci_electronic_energy`
       * :c:func:`davidson_diag_csf_hjj`
       * :c:func:`davidson_diag_hjj_sjj`
       * :c:func:`davidson_diag_nonsym_hjj`
       * :c:data:`mo_one_e_integrals`
       * :c:func:`save_natural_mos`
       * :c:func:`save_natural_mos_canon_label`
       * :c:func:`save_natural_mos_no_ov_rot`
       * :c:func:`save_wavefunction_truncated`

 
.. c:function:: void ortho_canonical(void)


    File : :file:`utils/linear_algebra.irp.f`

    .. code:: fortran

        subroutine ortho_canonical(overlap,LDA,N,C,LDC,m,cutoff)


    Compute C_new=C_old.U.s^-1/2 canonical orthogonalization.
    
    overlap : overlap matrix
    
    LDA : leftmost dimension of overlap array
    
    N : Overlap matrix is NxN (array is (LDA,N) )
    
    C : Coefficients of the vectors to orthogonalize. On exit,
        orthogonal vectors
    
    LDC : leftmost dimension of C
    
    m : Coefficients matrix is MxN, ( array is (LDC,N) )
    

    Called by:

    .. hlist::
       :columns: 3

       * :c:data:`ao_ortho_canonical_coef`

    Calls:

    .. hlist::
       :columns: 3

       * :c:func:`dgemm`
       * :c:func:`svd`

 
.. c:function:: void ortho_canonical_complex(void)


    File : :file:`utils/linear_algebra.irp.f`

    .. code:: fortran

        subroutine ortho_canonical_complex(overlap,LDA,N,C,LDC,m,cutoff)


    Compute C_new=C_old.U.s^-1/2 canonical orthogonalization.
    
    overlap : overlap matrix
    
    LDA : leftmost dimension of overlap array
    
    N : Overlap matrix is NxN (array is (LDA,N) )
    
    C : Coefficients of the vectors to orthogonalize. On exit,
        orthogonal vectors
    
    LDC : leftmost dimension of C
    
    m : Coefficients matrix is MxN, ( array is (LDC,N) )
    

    Calls:

    .. hlist::
       :columns: 3

       * :c:func:`svd_complex`
       * :c:func:`zgemm`

 
.. c:function:: void ortho_lowdin(void)


    File : :file:`utils/linear_algebra.irp.f`

    .. code:: fortran

        subroutine ortho_lowdin(overlap,LDA,N,C,LDC,m,cutoff)


    Compute C_new=C_old.S^-1/2 orthogonalization.
    
    overlap : overlap matrix
    
    LDA : leftmost dimension of overlap array
    
    N : Overlap matrix is NxN (array is (LDA,N) )
    
    C : Coefficients of the vectors to orthogonalize. On exit,
        orthogonal vectors
    
    LDC : leftmost dimension of C
    
    M : Coefficients matrix is MxN, ( array is (LDC,N) )
    

    Called by:

    .. hlist::
       :columns: 3

       * :c:data:`mo_sphe_coef`
       * :c:func:`orthonormalize_mos`

    Calls:

    .. hlist::
       :columns: 3

       * :c:func:`dgemm`
       * :c:func:`svd`

 
.. c:function:: void ortho_lowdin_complex(void)


    File : :file:`utils/linear_algebra.irp.f`

    .. code:: fortran

        subroutine ortho_lowdin_complex(overlap,LDA,N,C,LDC,m,cutoff)


    Compute C_new=C_old.S^-1/2 orthogonalization.
    
    overlap : overlap matrix
    
    LDA : leftmost dimension of overlap array
    
    N : Overlap matrix is NxN (array is (LDA,N) )
    
    C : Coefficients of the vectors to orthogonalize. On exit,
        orthogonal vectors
    
    LDC : leftmost dimension of C
    
    M : Coefficients matrix is MxN, ( array is (LDC,N) )
    

    Calls:

    .. hlist::
       :columns: 3

       * :c:func:`svd_complex`
       * :c:func:`zgemm`

 
.. c:function:: void ortho_qr(void)


    File : :file:`utils/linear_algebra.irp.f`

    .. code:: fortran

        subroutine ortho_qr(A,LDA,m,n)


    Orthogonalization using Q.R factorization
    
    A : matrix to orthogonalize
    
    LDA : leftmost dimension of A
    
    m : Number of rows of A
    
    n : Number of columns of A
    

    Called by:

    .. hlist::
       :columns: 3

       * :c:func:`davidson_diag_nonsym_hjj`
       * :c:func:`ortho_svd`

    Calls:

    .. hlist::
       :columns: 3

       * :c:func:`dgeqrf`
       * :c:func:`dorgqr`

 
.. c:function:: void ortho_qr_complex(void)


    File : :file:`utils/linear_algebra.irp.f`

    .. code:: fortran

        subroutine ortho_qr_complex(A,LDA,m,n)


    Orthogonalization using Q.R factorization
    
    A : matrix to orthogonalize
    
    LDA : leftmost dimension of A
    
    n : Number of rows of A
    
    m : Number of columns of A
    

    Calls:

    .. hlist::
       :columns: 3

       * :c:func:`zgeqrf`
       * :c:func:`zungqr`

 
.. c:function:: void ortho_qr_unblocked(void)


    File : :file:`utils/linear_algebra.irp.f`

    .. code:: fortran

        subroutine ortho_qr_unblocked(A,LDA,m,n)


    Orthogonalization using Q.R factorization
    
    A : matrix to orthogonalize
    
    LDA : leftmost dimension of A
    
    n : Number of rows of A
    
    m : Number of columns of A
    

    Calls:

    .. hlist::
       :columns: 3

       * :c:func:`dgeqr2`
       * :c:func:`dorg2r`

 
.. c:function:: void ortho_qr_unblocked_complex(void)


    File : :file:`utils/linear_algebra.irp.f`

    .. code:: fortran

        subroutine ortho_qr_unblocked_complex(A,LDA,m,n)


    Orthogonalization using Q.R factorization
    
    A : matrix to orthogonalize
    
    LDA : leftmost dimension of A
    
    n : Number of rows of A
    
    m : Number of columns of A
    

 
.. c:function:: void ortho_svd(void)


    File : :file:`utils/linear_algebra.irp.f`

    .. code:: fortran

        subroutine ortho_svd(A,LDA,m,n)


    Orthogonalization via fast SVD
    
    A : matrix to orthogonalize
    
    LDA : leftmost dimension of A
    
    m : Number of rows of A
    
    n : Number of columns of A
    

    Called by:

    .. hlist::
       :columns: 3

       * :c:func:`randomized_svd`

    Calls:

    .. hlist::
       :columns: 3

       * :c:func:`ortho_qr`
       * :c:func:`svd`

 
.. c:function:: void overlap_cgaussian_xyz(void)


    File : :file:`utils/cgtos_one_e.irp.f`

    .. code:: fortran

        subroutine overlap_cgaussian_xyz(Ae_center, Be_center, alpha, beta, power_A, power_B, &
                                         Ap_center, Bp_center, overlap_x, overlap_y, overlap_z, overlap, dim)


    
    S_x = \int (x - Ap_x)^{a_x} exp(-\alpha (x - Ae_x)^2)
               (x - Bp_x)^{b_x} exp(-\beta  (x - Be_x)^2) dx
    
    S = S_x S_y S_z
    
    for  complex arguments
    

    Called by:

    .. hlist::
       :columns: 3

       * :c:data:`ao_deriv2_cgtos_x`

    Calls:

    .. hlist::
       :columns: 3

       * :c:func:`overlap_cgaussian_xyz_lpref`

 
.. c:function:: void overlap_cgaussian_xyz_lpref(void)


    File : :file:`utils/cgtos_one_e.irp.f`

    .. code:: fortran

        subroutine overlap_cgaussian_xyz_lpref(Ae_center, Be_center, alpha, beta, power_A, power_B, &
                                               Ap_center, Bp_center, lpref, overlap_x, overlap_y, overlap_z, overlap, dim)


    
    Same as overlap_cgaussian_xyz, each 1D factor multiplied by exp(lpref(x)):
    
      S_x = exp(lpref(x)) \int (x - Ap_x)^{a_x} exp(-\alpha (x - Ae_x)^2)
                                (x - Bp_x)^{b_x} exp(-\beta  (x - Be_x)^2) dx
    
    lpref is the logarithm of the plane-wave / phase prefactor of the pair,
    i(-phi_A -phi_B) - (k_{A,x}^2/alpha + k_{B,x}^2/beta)/4 per direction. It is added
    to the exponent of the Gaussian-product factor before exponentiation: with plane
    waves the two factors overflow / underflow separately (k^2 Re(1/zeta)/2 > 709).
    

    Called by:

    .. hlist::
       :columns: 3

       * :c:data:`ao_coef_norm_cgtos`
       * :c:data:`ao_deriv2_cgtos_x`
       * :c:data:`ao_overlap_cgtos`
       * :c:func:`overlap_cgaussian_xyz`

    Calls:

    .. hlist::
       :columns: 3

       * :c:func:`give_explicit_cpoly_and_cgaussian`

 
.. c:function:: void overlap_gaussian_x(void)


    File : :file:`utils/one_e_integration.irp.f`

    .. code:: fortran

        double precision function overlap_gaussian_x(A_center,B_center,alpha,beta,power_A,power_B,dim)


    .. math::
    
     \sum_{-infty}^{+infty} (x-A_x)^ax (x-B_x)^bx exp(-alpha(x-A_x)^2) exp(-beta(x-B_X)^2) dx
    

    Calls:

    .. hlist::
       :columns: 3

       * :c:func:`give_explicit_poly_and_gaussian_x`

 
.. c:function:: void overlap_gaussian_xyz(void)


    File : :file:`utils/one_e_integration.irp.f`

    .. code:: fortran

        subroutine overlap_gaussian_xyz(A_center, B_center, alpha, beta, power_A, power_B, overlap_x, overlap_y, overlap_z, overlap, dim)


    .. math::
    
       S_x = \int (x-A_x)^{a_x} exp(-\alpha(x-A_x)^2)  (x-B_x)^{b_x} exp(-beta(x-B_x)^2) dx \\
       S = S_x S_y S_z
    

    Called by:

    .. hlist::
       :columns: 3

       * :c:data:`ao_coef_norm_cgtos`
       * :c:data:`ao_coef_normalized`
       * :c:data:`ao_deriv2_x`
       * :c:data:`ao_deriv_1_x`
       * :c:data:`ao_dipole_x`
       * :c:data:`ao_overlap_qp2`
       * :c:data:`ao_spread_x`
       * :c:data:`prim_normalization_factor`

    Calls:

    .. hlist::
       :columns: 3

       * :c:func:`gaussian_product_x`
       * :c:func:`give_explicit_poly_and_gaussian`

 
.. c:function:: void overlap_gaussian_xyz_v(void)


    File : :file:`utils/one_e_integration.irp.f`

    .. code:: fortran

        subroutine overlap_gaussian_xyz_v(A_center, B_center, alpha, beta, power_A, power_B, overlap, n_points)


    .. math::
    
       S_x = \int (x-A_x)^{a_x} exp(-\alpha(x-A_x)^2) (x-B_x)^{b_x} exp(-beta(x-B_x)^2) dx \\
       S = S_x S_y S_z
    

    Calls:

    .. hlist::
       :columns: 3

       * :c:func:`give_explicit_poly_and_gaussian_v`

 
.. c:function:: void overlap_x_abs(void)


    File : :file:`utils/one_e_integration.irp.f`

    .. code:: fortran

        subroutine overlap_x_abs(A_center, B_center, alpha, beta, power_A, power_B, overlap_x, lower_exp_val, dx, nx)


    .. math                      ::
    
     \int_{-infty}^{+infty} (x-A_center)^(power_A) * (x-B_center)^power_B * exp(-alpha(x-A_center)^2) * exp(-beta(x-B_center)^2) dx
    

    Called by:

    .. hlist::
       :columns: 3

       * :c:data:`ao_overlap_abs`

 
.. c:function:: void pivoted_cholesky(void)


    File : :file:`utils/linear_algebra.irp.f`

    .. code:: fortran

        subroutine pivoted_cholesky( A, rank, tol, ndim, U)


    Cholesky factorization with complete pivoting (LAPACK dpstrf).
    On exit, A is destroyed and A = U * U**T, where U(ndim, 1:rank)
    is the unpermuted (rows restored to the original order) factor.
    
    rank: on input, the number of columns of U; on output, the rank
    found for the given tol (tol < 0: LAPACK default).

    Calls:

    .. hlist::
       :columns: 3

       * :c:func:`dpstrf`

 
.. c:function:: void pol_modif_center(void)


    File : :file:`utils/integration.irp.f`

    .. code:: fortran

        subroutine pol_modif_center(A_center, B_center, iorder, A_pol, B_pol)


    
    Transform the pol centerd on A:
          [ \sum_i ax_i (x-x_A)^i ] [ \sum_j ay_j (y-y_A)^j ] [ \sum_k az_k (z-z_A)^k ]
    to a pol centered on B
          [ \sum_i bx_i (x-x_B)^i ] [ \sum_j by_j (y-y_B)^j ] [ \sum_k bz_k (z-z_B)^k ]
    

    Calls:

    .. hlist::
       :columns: 3

       * :c:func:`pol_modif_center_x`

 
.. c:function:: void pol_modif_center_x(void)


    File : :file:`utils/integration.irp.f`

    .. code:: fortran

        subroutine pol_modif_center_x(A_center, B_center, iorder, A_pol, B_pol)


    
    Transform the pol centerd on A:
          [ \sum_i ax_i (x-x_A)^i ]
    to a pol centered on B
          [ \sum_i bx_i (x-x_B)^i ]
    
    bx_i = \sum_{j=i}^{iorder} ax_j (x_B - x_A)^(j-i) j! / [ i! (j-i)! ]
         = \sum_{j=i}^{iorder} ax_j (x_B - x_A)^(j-i) binom_func(j,i)
    

    Called by:

    .. hlist::
       :columns: 3

       * :c:func:`pol_modif_center`

 
.. c:function:: void primitive_value_explicit(void)


    File : :file:`utils/prim_in_r.irp.f`

    .. code:: fortran

        double precision function primitive_value_explicit(power_prim,center_prim,alpha,r)


    Evaluates at "r" a primitive of type :
    (x - center_prim(1))**power_prim(1)  (y - center_prim(2))**power_prim(2) * (z - center_prim(3))**power_prim(3)
    
    exp(-alpha * [(x - center_prim(1))**2 + (y - center_prim(2))**2 + (z - center_prim(3))**2] )

 
.. c:function:: void print_memory_usage(void)


    File : :file:`utils/memory.irp.f`

    .. code:: fortran

        subroutine print_memory_usage()


    Prints the memory usage in the output
    
    Silenced while the summary stream is on: the memory figures are legacy
    provenance noise. Callers keep calling it (the OOM path still prints its
    own message and stops).

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`human_quiet`

    Called by:

    .. hlist::
       :columns: 3

       * :c:func:`check_mem`
       * :c:data:`cholesky_ao_num`
       * :c:data:`final_grid_points`
       * :c:data:`final_grid_points_extra`
       * :c:func:`write_time`

    Calls:

    .. hlist::
       :columns: 3

       * :c:func:`resident_memory`
       * :c:func:`total_memory`

 
.. c:function:: void qp_bug(void)


    File : :file:`utils/bug.irp.f`

    .. code:: fortran

        subroutine qp_bug(from, code, message)


    This routine prints a bug report

    Called by:

    .. hlist::
       :columns: 3

       * :c:data:`ao_cart_to_sphe_coef`
       * :c:data:`cholesky_mo_transp`
       * :c:func:`davidson_diag_csf_hjj`
       * :c:func:`davidson_diag_hjj_sjj`
       * :c:func:`get_det_csf_transformation`
       * :c:func:`get_index_in_psi_det_alpha_unique`
       * :c:func:`get_index_in_psi_det_beta_unique`
       * :c:func:`get_mo_two_e_integrals_i1j1`
       * :c:func:`get_mo_two_e_integrals_ij_uncached`
       * :c:func:`get_mo_two_e_integrals_uncached`
       * :c:data:`gpu_num`
       * :c:data:`n_csf`
       * :c:data:`pair_cache`
       * :c:func:`pair_cache_verify_block`
       * :c:func:`pair_cache_verify_column`
       * :c:data:`psi_configuration_to_psi_det`

 
.. c:function:: void randomized_svd(void)


    File : :file:`utils/linear_algebra.irp.f`

    .. code:: fortran

        subroutine randomized_svd(A,LDA,U,LDU,D,Vt,LDVt,m,n,q,r)


    Randomized SVD: rank r, q power iterations
    
    1. Sample column space of A with P: Z = A.P where P is random with r+p columns.
    
    2. Power iterations : Z <- X . (Xt.Z)
    
    3. Z = Q.R
    
    4. Compute SVD on projected Qt.X = U' . S. Vt
    
    5. U = Q U'

    Calls:

    .. hlist::
       :columns: 3

       * :c:func:`dgemm`
       * :c:func:`ortho_svd`
       * :c:func:`random_number`
       * :c:func:`svd`

 
.. c:function:: void recentered_cpoly2(void)


    File : :file:`utils/cgtos_utils.irp.f`

    .. code:: fortran

        subroutine recentered_cpoly2(P_A, x_A, x_P, a, P_B, x_B, x_Q, b)


    
    write two complex polynomials (x-x_A)^a (x-x_B)^b
    as P_A(x-x_P) and P_B(x-x_Q)
    

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`binom`

    Called by:

    .. hlist::
       :columns: 3

       * :c:func:`give_explicit_cpoly_and_cgaussian`

 
.. c:function:: void recentered_poly2(void)


    File : :file:`utils/integration.irp.f`

    .. code:: fortran

        subroutine recentered_poly2(P_new, x_A, x_P, a, Q_new, x_B, x_Q, b)


    
    Recenter two polynomials:
    
      (x - x_A)^a -> \sum_{i=0}^{a} \binom{a}{i} (x_A - x_P)^{a-i} (x - x_P)^i
      (x - x_B)^b -> \sum_{i=0}^{b} \binom{b}{i} (x_B - x_Q)^{b-i} (x - x_Q)^i
    
    where:
      \binom{a}{i} = \binom{a}{a-i} = a! / [i! (a-i)!]
    

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`binom`

    Called by:

    .. hlist::
       :columns: 3

       * :c:func:`give_explicit_poly_and_gaussian`
       * :c:func:`give_explicit_poly_and_gaussian_x`

 
.. c:function:: void recentered_poly2_v(void)


    File : :file:`utils/integration.irp.f`

    .. code:: fortran

        subroutine recentered_poly2_v(P_new, lda, x_A, LD_xA, x_P, a, P_new2, ldb, x_B, x_Q, b, n_points)


    Recenter two polynomials

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`binom`

    Called by:

    .. hlist::
       :columns: 3

       * :c:func:`give_explicit_poly_and_gaussian_v`

 
.. c:function:: void recentered_poly2_v0(void)


    File : :file:`utils/integration.irp.f`

    .. code:: fortran

        subroutine recentered_poly2_v0(P_new, lda, x_A, LD_xA, x_P, a, n_points)


    
    Recenter two polynomials. Special case for b=(0,0,0)
    
    (x - A)^a (x - B)^0 = (x - P + P - A)^a  (x - Q + Q - B)^0
                        = (x - P + P - A)^a
    

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`binom`

    Called by:

    .. hlist::
       :columns: 3

       * :c:func:`give_explicit_poly_and_gaussian_v`

 
.. c:function:: void resident_memory(void)


    File : :file:`utils/memory.irp.f`

    .. code:: fortran

        subroutine resident_memory(value)


    Returns the current used memory in gigabytes used by the current process.

    Called by:

    .. hlist::
       :columns: 3

       * :c:func:`check_mem`
       * :c:data:`cholesky_ao_num`
       * :c:func:`davidson_diag_csf_hjj`
       * :c:func:`davidson_diag_hjj_sjj`
       * :c:func:`davidson_diag_nonsym_hjj`
       * :c:func:`print_memory_usage`

    Calls:

    .. hlist::
       :columns: 3

       * :c:func:`lock_io`
       * :c:func:`unlock_io`
       * :c:func:`usleep`

 
.. c:function:: void restore_symmetry(void)


    File : :file:`utils/linear_algebra.irp.f`

    .. code:: fortran

        subroutine restore_symmetry(m,n,A,LDA,thresh)


    Tries to find the matrix elements that are the same, and sets them
    to the average value.
    If restore_symm is False, only nullify small elements

    Called by:

    .. hlist::
       :columns: 3

       * :c:func:`ao_to_mo`
       * :c:func:`svd_symm`

    Calls:

    .. hlist::
       :columns: 3

       * :c:func:`dset_order_big`
       * :c:func:`dsort_big`
       * :c:func:`i8set_order_big`

 
.. c:function:: void rint(void)


    File : :file:`utils/integration.irp.f`

    .. code:: fortran

        double precision function rint(n,rho)


    .. math::
    
      \int_0^1 dx \exp(-p x^2) x^n
    

 
.. c:function:: void rint1(void)


    File : :file:`utils/integration.irp.f`

    .. code:: fortran

        double precision function rint1(n,rho)


    Standard version of rint

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`fact_inv`
       * :c:data:`inv_int`

 
.. c:function:: void rint_large_n(void)


    File : :file:`utils/integration.irp.f`

    .. code:: fortran

        double precision function rint_large_n(n,rho)


    Version of rint for large values of n

 
.. c:function:: void rint_sum(void)


    File : :file:`utils/integration.irp.f`

    .. code:: fortran

        double precision function rint_sum(n_pt_out,rho,d1)


    Needed for the calculation of two-electron integrals.

 
.. c:function:: void set_order(void)


    File : :file:`utils/sort.irp.f_template_90`

    .. code:: fortran

        subroutine set_order(x,iorder,isize)


    array A has already been sorted, and iorder has contains the new order of
    elements of A. This subroutine changes the order of x to match the new order of A.

 
.. c:function:: void set_order_big(void)


    File : :file:`utils/sort.irp.f_template_90`

    .. code:: fortran

        subroutine set_order_big(x,iorder,isize)


    array A has already been sorted, and iorder has contains the new order of
    elements of A. This subroutine changes the order of x to match the new order of A.
    This is a version for very large arrays where the indices need
    to be in integer*8 format

 
.. c:function:: void shank(void)


    File : :file:`utils/shank.irp.f`

    .. code:: fortran

        subroutine shank(array,n,nmax,shank1)


    Applies one step of the Shanks transformation to the sequence of
    partial sums array: for i = 1, ..., n-1,
    
    shank1(i-1) = array(i+1) - (array(i+1) - array(i))**2
                  / (array(i+1) - 2*array(i) + array(i-1)),
    or array(i+1) if the denominator is below 1.d-12 in modulus.

    Called by:

    .. hlist::
       :columns: 3

       * :c:func:`shank_general`

 
.. c:function:: void shank_function(void)


    File : :file:`utils/shank.irp.f`

    .. code:: fortran

        double precision function shank_function(array,i,n)



 
.. c:function:: void shank_general(void)


    File : :file:`utils/shank.irp.f`

    .. code:: fortran

        double precision function shank_general(array,n,nmax)



    Calls:

    .. hlist::
       :columns: 3

       * :c:func:`shank`

 
.. c:function:: void sorted_dnumber(void)


    File : :file:`utils/sort.irp.f_template_32`

    .. code:: fortran

        subroutine sorted_dnumber(x,isize,n)


    Returns the number of sorted elements

 
.. c:function:: void sorted_i2number(void)


    File : :file:`utils/sort.irp.f_template_32`

    .. code:: fortran

        subroutine sorted_i2number(x,isize,n)


    Returns the number of sorted elements

 
.. c:function:: void sorted_i8number(void)


    File : :file:`utils/sort.irp.f_template_32`

    .. code:: fortran

        subroutine sorted_i8number(x,isize,n)


    Returns the number of sorted elements

 
.. c:function:: void sorted_inumber(void)


    File : :file:`utils/sort.irp.f_template_32`

    .. code:: fortran

        subroutine sorted_inumber(x,isize,n)


    Returns the number of sorted elements

 
.. c:function:: void sorted_number(void)


    File : :file:`utils/sort.irp.f_template_32`

    .. code:: fortran

        subroutine sorted_number(x,isize,n)


    Returns the number of sorted elements

 
.. c:function:: void sub_a_at(void)


    File : :file:`utils/util.irp.f`

    .. code:: fortran

        subroutine sub_A_At(A, N)


    Subtract the transpose of A from A in place, without a
    temporary matrix: for i >= j, A(i,j) is first replaced by
    A(i,j) - A(j,i), which sets the diagonal to 0, then the
    lower triangle is set to the negative of the corresponding
    upper element. The loops are OpenMP-parallelized.

 
.. c:function:: void sum_a_at(void)


    File : :file:`utils/util.irp.f`

    .. code:: fortran

        subroutine sum_A_At(A, N)


    Add the transpose of A to A in place, without a temporary
    matrix: for i >= j, A(i,j) is first replaced by
    A(i,j) + A(j,i), then the lower triangle is copied from the
    upper one. The loops are OpenMP-parallelized.

 
.. c:function:: void svd(void)


    File : :file:`utils/linear_algebra.irp.f`

    .. code:: fortran

        subroutine svd(A,LDA,U,LDU,D,Vt,LDVt,m,n)


    Compute A = U.D.Vt
    
    LDx : leftmost dimension of x
    
    Dimension of A is m x n
    

    Called by:

    .. hlist::
       :columns: 3

       * :c:func:`eigsvd`
       * :c:func:`mo_as_svd_vectors_of_mo_matrix`
       * :c:func:`mo_as_svd_vectors_of_mo_matrix_eig`
       * :c:func:`mo_coef_new_as_svd_vectors_of_mo_matrix_eig`
       * :c:func:`ortho_canonical`
       * :c:func:`ortho_lowdin`
       * :c:func:`ortho_svd`
       * :c:func:`randomized_svd`
       * :c:data:`s_half`
       * :c:data:`s_half_inv`

    Calls:

    .. hlist::
       :columns: 3

       * :c:func:`dgesdd`

 
.. c:function:: void svd_complex(void)


    File : :file:`utils/linear_algebra.irp.f`

    .. code:: fortran

        subroutine svd_complex(A,LDA,U,LDU,D,Vt,LDVt,m,n)


    Compute A = U.D.Vt
    
    LDx : leftmost dimension of x
    
    Dimension of A is m x n
    A,U,Vt are complex*16
    D is double precision

    Called by:

    .. hlist::
       :columns: 3

       * :c:func:`ortho_canonical_complex`
       * :c:func:`ortho_lowdin_complex`

    Calls:

    .. hlist::
       :columns: 3

       * :c:func:`zgesvd`

 
.. c:function:: void svd_symm(void)


    File : :file:`utils/linear_algebra.irp.f`

    .. code:: fortran

        subroutine svd_symm(A,LDA,U,LDU,D,Vt,LDVt,m,n)


    Compute A = U.D.Vt
    
    LDx : leftmost dimension of x
    
    Dimension of A is m x n
    

    Calls:

    .. hlist::
       :columns: 3

       * :c:func:`dgemm`
       * :c:func:`dgesvd`
       * :c:func:`restore_symmetry`

 
.. c:function:: void total_memory(void)


    File : :file:`utils/memory.irp.f`

    .. code:: fortran

        subroutine total_memory(value)


    Returns the current used memory in gigabytes used by the current process.

    Called by:

    .. hlist::
       :columns: 3

       * :c:func:`print_memory_usage`

    Calls:

    .. hlist::
       :columns: 3

       * :c:func:`lock_io`
       * :c:func:`unlock_io`

 
.. c:function:: void u_dot_u(void)


    File : :file:`utils/util.irp.f`

    .. code:: fortran

        double precision function u_dot_u(u,sze)


    Compute <u|u>

 
.. c:function:: void u_dot_v(void)


    File : :file:`utils/util.irp.f`

    .. code:: fortran

        double precision function u_dot_v(u,v,sze)


    Compute <u|v>

 
.. c:function:: void v2_over_x(void)


    File : :file:`utils/util.irp.f`

    .. code:: fortran

        subroutine v2_over_x(v,x,res)


    Store in res the root of y**2 + x*y = v**2 with the sign of
    x (res = 0 if v = 0); the value is finite at x = 0, where
    it equals abs(v).
    res is a regularized stand-in for v**2/x (author-confirmed
    2026-10-31); it differs from v**2/x at finite x by design;
    no caller in src/ today.

 
.. c:function:: void v_phi(void)


    File : :file:`utils/integration.irp.f`

    .. code:: fortran

        double precision function V_phi(n, m)


    Computes the angular $\phi$ part of the nuclear attraction integral:
    
    $\int_{0}^{2 \pi} \cos(\phi)^n \sin(\phi)^m d\phi$.

 
.. c:function:: void v_theta(void)


    File : :file:`utils/integration.irp.f`

    .. code:: fortran

        double precision function V_theta(n, m)


    Computes the angular $\theta$ part of the nuclear attraction integral:
    
    $\int_{0}^{\pi} \cos(\theta)^n \sin(\theta)^m d\theta$

 
.. c:function:: void wall_time(void)


    File : :file:`utils/util.irp.f`

    .. code:: fortran

        subroutine wall_time(t)


    The equivalent of cpu_time, but for the wall time.

    Called by:

    .. hlist::
       :columns: 3

       * :c:func:`add_integrals_to_map`
       * :c:func:`add_integrals_to_map_erf`
       * :c:data:`ao_pseudo_integrals_local`
       * :c:data:`ao_pseudo_integrals_non_local`
       * :c:data:`ao_two_e_integrals_erf_in_map`
       * :c:data:`ao_two_e_integrals_in_map`
       * :c:data:`cholesky_ao_num`
       * :c:data:`cholesky_mo_transp`
       * :c:data:`cholesky_semi_mo_transp_simple`
       * :c:func:`davidson_diag_hjj_sjj`
       * :c:data:`final_grid_points`
       * :c:data:`final_grid_points_extra`
       * :c:func:`get_mo_two_e_integrals_ij_uncached`
       * :c:func:`get_mo_two_e_integrals_uncached`
       * :c:func:`h_s2_u_0_nstates_openmp`
       * :c:func:`h_s2_u_0_nstates_openmp_work_1_cholesky`
       * :c:func:`h_s2_u_0_nstates_openmp_work_2_cholesky`
       * :c:func:`h_s2_u_0_nstates_openmp_work_3_cholesky`
       * :c:func:`h_s2_u_0_nstates_openmp_work_4_cholesky`
       * :c:func:`h_s2_u_0_nstates_openmp_work_n_int_cholesky`
       * :c:data:`human_quiet`
       * :c:data:`mo_two_e_integrals_erf_in_map`
       * :c:data:`mo_two_e_integrals_in_map`
       * :c:data:`output_wall_time_0`
       * :c:func:`write_time`

    Calls:

    .. hlist::
       :columns: 3

       * :c:func:`system_clock`

 
.. c:function:: void wallis(void)


    File : :file:`utils/integration.irp.f`

    .. code:: fortran

        double precision function Wallis(n)


    Wallis integral:
    
    $\int_{0}^{\pi} \cos(\theta)^n d\theta$.

 
.. c:function:: void write_git_log(void)


    File : :file:`utils/util.irp.f`

    .. code:: fortran

        subroutine write_git_log(iunit)


    Write the last git commit in file iunit.

 
.. c:function:: void zboysfun(void)


    File : :file:`utils/cpx_boys.irp.f`

    .. code:: fortran

        subroutine zboysfun(n_max, x, vals)


    
    Computes values of the Boys function for n = 0, 1, ..., n_max
    for a complex valued argument
    
    Input: x --- argument, complex*16, Re(x) >= 0
    Output: vals  --- values of the Boys function, n = 0, 1, ..., n_max
    
    Beylkin & Sharma, J. Chem. Phys. 155, 174117 (2021)
    https://doi.org/10.1063/5.0062444
    

    Called by:

    .. hlist::
       :columns: 3

       * :c:func:`crint_2`
       * :c:func:`crint_2_vec`

    Calls:

    .. hlist::
       :columns: 3

       * :c:func:`zboysfun00_2`

 
.. c:function:: void zboysfun00_1(void)


    File : :file:`utils/cpx_erf.irp.f`

    .. code:: fortran

        subroutine zboysfun00_1(rho, F0)


    Computes 0.5 * sqrt(pi) * erf(sqrt(rho)) / sqrt(rho) for a complex
    argument rho, using the principal square root and the complex
    error function cpx_erf_1.
    
    This is the n = 0 value of crint_1, used as the starting value of
    the recurrence in crint_1 and crint_1_vec for |rho| >= 3.5.

    Called by:

    .. hlist::
       :columns: 3

       * :c:func:`crint_1`
       * :c:func:`crint_1_vec`

 
.. c:function:: void zboysfun00_2(void)


    File : :file:`utils/cpx_erf.irp.f`

    .. code:: fortran

        subroutine zboysfun00_2(z, val)


    
    Computes values of the Boys function for n=0
    for a complex valued argument
    
    Input: z  --- argument, complex*16, Real(z) >= 0
    Output: val  --- value of the Boys function n=0
    
    Beylkin & Sharma, J. Chem. Phys. 155, 174117 (2021)
    https://doi.org/10.1063/5.0062444
    

    Called by:

    .. hlist::
       :columns: 3

       * :c:func:`zboysfun`

 
.. c:function:: void zboysfun00nrp(void)


    File : :file:`utils/cpx_erf.irp.f`

    .. code:: fortran

        subroutine zboysfun00nrp(z, val)


    
    Computes values of the exp(z) F(0,z)
    (where F(0,z) is the Boys function)
    for a complex valued argument with Real(z)<=0
    
    Input: z  --- argument, complex*16, !!! Real(z)<=0 !!!
    Output: val  --- value of the function !!! exp(z) F(0,z) !!!, where F(0,z) is the Boys function
    
    Beylkin & Sharma, J. Chem. Phys. 155, 174117 (2021)
    https://doi.org/10.1063/5.0062444
    

    Called by:

    .. hlist::
       :columns: 3

       * :c:func:`zboysfunnrp`

 
.. c:function:: void zboysfunnrp(void)


    File : :file:`utils/cpx_boys.irp.f`

    .. code:: fortran

        subroutine zboysfunnrp(n_max, x, vals)


    
    Computes values of e^z F(n,z) for n = 0, 1, ..., n_max
    (where F(n,z) are the Boys functions)
    for a complex valued argument WITH NEGATIVE REAL PART
    
    Input: x  --- argument, complex \*16 Re(x)<=0
    Output: vals  --- values of e^z F(n,z), n = 0, 1, ..., n_max
    
    Beylkin & Sharma, J. Chem. Phys. 155, 174117 (2021)
    https://doi.org/10.1063/5.0062444
    

    Called by:

    .. hlist::
       :columns: 3

       * :c:func:`crint_2`
       * :c:func:`crint_2_vec`

    Calls:

    .. hlist::
       :columns: 3

       * :c:func:`zboysfun00nrp`

