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
* biorthogonal (left and right, bilinear ``Vl^T Vr = 1``)
  non-symmetric eigensolvers and their utilities:
  :c:func:`diag_nonsym_bi`, :c:func:`bi_ortho_check`,
  :c:func:`bi_ortho_normalize`, :c:func:`bi_ortho_qr`,
  :c:func:`bi_ortho_degen`, :c:func:`bi_ortho_get_degen`,
  :c:func:`bi_ortho_orthogonalize`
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
       * :c:data:`n_inact_orb`
       * :c:data:`n_int`
       * :c:data:`n_pts_charge`
       * :c:data:`n_virt_orb`
       * :c:data:`nthreads_davidson`
       * :c:data:`nthreads_pt2`
       * :c:data:`nucl_coord`
       * :c:data:`nuclear_repulsion`
       * :c:data:`prim_normalization_factor`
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
       * :c:data:`n_inact_orb`
       * :c:data:`n_int`
       * :c:data:`n_pts_charge`
       * :c:data:`n_virt_orb`
       * :c:data:`nthreads_davidson`
       * :c:data:`nthreads_pt2`
       * :c:data:`nucl_coord`
       * :c:data:`nuclear_repulsion`
       * :c:data:`prim_normalization_factor`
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


 
.. c:var:: long mem_available_bytes


    File : :file:`utils/memory.irp.f`

    .. code:: fortran

        integer*8	:: mem_available_bytes	




 
.. c:var:: long mem_commit_budget_bytes


    File : :file:`utils/memory.irp.f`

    .. code:: fortran

        integer*8	:: mem_commit_budget_bytes	




 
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
       * :c:data:`pair_cache_mb`

 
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



 
.. c:function:: void bi_ortho_check(void)


    File : :file:`utils/biortho.irp.f`

    .. code:: fortran

        subroutine bi_ortho_check(n, m, Vl, Vl_ldim, Vr, Vr_ldim, max_dev, thr)


    max_dev = max_{ij} | Vl(:,i)^T Vr(:,j) - delta_ij | for Vl and Vr of
    size n by m (leading dimensions Vl_ldim and Vr_ldim): the largest
    deviation of the biorthogonal overlap from the identity.
    
    The bilinear (transpose, not conjugate-transpose) product is formed
    with one dgemm, so this is exactly the quantity that must vanish for
    a biorthonormal left/right basis. When max_dev > thr a WARNING line
    is printed; the vectors are never modified, and the value is
    returned in every case so that a caller can assert on it. m = 0
    returns 0.
    
    Cost: 2 n m^2 flops, m by m workspace.

    Called by:

    .. hlist::
       :columns: 3

       * :c:func:`bi_ortho_degen`

    Calls:

    .. hlist::
       :columns: 3

       * :c:func:`dgemm`

 
.. c:function:: void bi_ortho_degen(void)


    File : :file:`utils/biortho.irp.f`

    .. code:: fortran

        subroutine bi_ortho_degen(n, m, ereal, Vl, Vl_ldim, Vr, Vr_ldim &
                                , thr_degen, thr)


    Make every degenerate block of the m stored columns biorthonormal.
    
    ereal(1:m) holds the real part of the eigenvalue of each stored
    column, with the SAME value for the two columns of a complex pair
    (that pair is then one block, which `bi_ortho_qr` leaves untouched
    when it is already biorthonormal). Columns whose ereal differ by
    less than thr_degen form a block, see `bi_ortho_get_degen`. Inside
    a block, `bi_ortho_qr` mixes the left and right columns to impose
    Vl_block^T Vr_block = 1, which is the only freedom left when the
    eigenvalues coincide; outside a block the eigenvectors are
    untouched.
    
    Port of `reorder_degen_eigvec` + `impose_biorthog_degen_eigvec` of
    non_hermit_dav. Two deliberate differences: the columns are not
    reordered (the input is assumed sorted, as `diag_nonsym_bi` returns
    it, so a block is a contiguous range), and the block is
    biorthonormalised with `bi_ortho_qr` instead of the SVD variant, so
    that a rank deficient block is REPORTED instead of stopping the run.
    
    PRECONDITION: a block must span an invariant subspace, i.e. the
    degenerate eigenvalue must be diagonalisable. When it is not
    (defective, a Jordan block) the columns are independent enough for
    the overlap to stay invertible, so nothing here can detect it and
    the mixing destroys the eigenvector property silently: measured on a
    4 by 4 matrix with a defective double complex eigenvalue, the right
    residual of the stored pairs goes from 1.6e-16 to 2.0 while the
    overlap becomes the identity to 2e-17. The only signal is RCONDE /
    RCONDV from `diag_nonsym_bi`, which the caller must test before
    calling this routine.
    
    After the blocks, `bi_ortho_check` is called on the whole set and
    prints its WARNING when the result is still not the identity (a
    defective spectrum): the caller must not assume success. Cost:
    O(n m^2 + m^3) in the worst case, O(n m) when no block is
    degenerate.

    Calls:

    .. hlist::
       :columns: 3

       * :c:func:`bi_ortho_check`
       * :c:func:`bi_ortho_get_degen`
       * :c:func:`bi_ortho_qr`

 
.. c:function:: void bi_ortho_get_degen(void)


    File : :file:`utils/biortho.irp.f`

    .. code:: fortran

        subroutine bi_ortho_get_degen(energies, thr, n, deg_num)


    deg_num(i) is the number of columns of the degenerate block that
    starts at i, and 0 for a column already counted in the block of a
    smaller index; energies(1:n) must be sorted in increasing order and
    two eigenvalues closer than thr belong to the same block.
    
    Port of `get_degen` of non_hermit_dav/biorthog. Cost: O(n^2).

    Called by:

    .. hlist::
       :columns: 3

       * :c:func:`bi_ortho_degen`

 
.. c:function:: void bi_ortho_gram_schmidt(void)


    File : :file:`utils/biortho.irp.f`

    .. code:: fortran

        subroutine bi_ortho_gram_schmidt(wi, vi, n, ni, wk, wk_schmidt)


    Biorthogonal Gram-Schmidt. In: a biorthonormal set of ni vectors
    vi(:,1:ni) and wi(:,1:ni) of length n, with vi_j^T wi_k =
    delta_jk S_kk and S_kk = vi_k^T wi_k, and one vector wk. Out:
    
      |wk_schmidt> = |wk> - sum_k (<vi_k|wk> / S_kk) |wi_k>
    
    normalised to unit Euclidean norm, so that vi_k^T wk_schmidt = 0 for
    every k. Note the bilinear (transpose) product via u_dot_v, not a
    Hermitian one.
    
    Port of `bi_ortho_gram_schmidt` of non_hermit_dav/gram_schmit, which
    follows Eqs. (5)-(6) of Computers and Structures 56 (1995) 605. One
    deliberate difference: a column with |S_kk| < 1.d-14 cannot be
    projected out, and the port REPORTS it with a WARNING line and skips
    that term, where the original divided by zero and produced an Inf.
    A wk_schmidt of zero norm is returned zero with a WARNING. Never a
    stop.
    
    Cost: 3 ni n flops, one n-vector of workspace.

 
.. c:function:: void bi_ortho_normalize(void)


    File : :file:`utils/biortho.irp.f`

    .. code:: fortran

        subroutine bi_ortho_normalize(n, m, Vl, Vl_ldim, Vr, Vr_ldim, thr)


    Biorthogonal normalisation of real modes, given Vl and Vr of size n
    by m (leading dimensions Vl_ldim, Vr_ldim). For each column i, with
    s = Vl(:,i)^T Vr(:,i), the sign of Vl(:,i) is flipped when s < 0 and
    then BOTH Vl(:,i) and Vr(:,i) are scaled by 1/sqrt(|s|), so that
    Vl(:,i)^T Vr(:,i) = 1 and the left/right pair is unchanged as a
    biorthogonal pair.
    
    This is the port of `check_biorthog_binormalize` of non_hermit_dav,
    restricted to what its name says: it rescales columns, it does not
    mix them, so the off-diagonal overlap is left as it was found. Use
    `bi_ortho_qr` (or `bi_ortho_degen` for a degenerate block) to impose
    the off-diagonal zeros, and `bi_ortho_check` to report the result.
    
    A column with |s| < thr is a biorthogonally singular mode: a WARNING
    line names it and the column is left untouched. Never a stop, never
    a silent skip.
    
    Cost: 2 n m flops, no workspace.

 
.. c:function:: void bi_ortho_orthogonalize(void)


    File : :file:`utils/biortho.irp.f`

    .. code:: fortran

        subroutine bi_ortho_orthogonalize(wi, vi, n, ni, wk, wk_schmidt)


    Biorthogonal Gram-Schmidt. In: a biorthonormal set of ni vectors
    vi(:,1:ni) and wi(:,1:ni) of length n, with vi_j^T wi_k =
    delta_jk S_kk and S_kk = vi_k^T wi_k, and one vector wk. Out:
    
      |wk_schmidt> = |wk> - sum_k (<vi_k|wk> / S_kk) |wi_k>
    
    normalised to unit Euclidean norm, so that vi_k^T wk_schmidt = 0 for
    every k. Note the bilinear (transpose) product via u_dot_v, not a
    Hermitian one.
    
    This is the future canonical implementation of the plugin's
    `bi_ortho_gram_schmidt` (non_hermit_dav/gram_schmit.irp.f), which
    follows Eqs. (5)-(6) of Computers and Structures 56 (1995) 605. It
    is named `bi_ortho_orthogonalize` only because the plugin copy is
    still in the tree and a second definition of the same external name
    would not link; T6 renames it back when the plugin goes away. One
    deliberate difference: a column with |S_kk| < 1.d-14 cannot be
    projected out, and the port REPORTS it with a WARNING line and skips
    that term, where the original divided by zero and produced an Inf.
    A wk_schmidt of zero norm is returned zero with a WARNING. Never a
    stop.
    
    Cost: 3 ni n flops, one n-vector of workspace.

 
.. c:function:: void bi_ortho_qr(void)


    File : :file:`utils/biortho.irp.f`

    .. code:: fortran

        subroutine bi_ortho_qr(n, m, Vl, Vl_ldim, Vr, Vr_ldim, thr)


    Impose Vl^T Vr = 1 on the m columns of Vl and Vr (n by m, leading
    dimensions Vl_ldim and Vr_ldim) by a QR factorisation of the overlap
    S = Vl^T Vr, as `impose_biorthog_qr` of non_hermit_dav does:
    
      S = Q R        (dgeqrf then dorgqr)
      Vr <- Vr inv(R) (dtrtri, R upper triangular)
      Vl <- Vl Q
    
    which gives Vl^T Vr <- (Q^T Vl)^T (Vr inv(R)) = Q^T Q R inv(R) = 1,
    since Vl^T Vr inv(R) = Q. Left and right columns are mixed by the
    same m by m orthogonal and triangular factors, so this is the
    biorthogonal Gram-Schmidt of the column space: it must be applied to
    a degenerate block only. Applied across columns of different
    eigenvalues it would destroy the eigenvectors (their overlap is
    already zero and is not touched: the routine returns immediately
    when max |S - 1| <= thr).
    
    If R is biorthogonally rank deficient (min |R_ii| <= thr times
    max |R_ii|) the columns do not span m independent left/right pairs,
    which is what a defective (Jordan) eigenvalue looks like: a WARNING
    line is printed, Vl and Vr are returned untouched, and the caller
    must test with `bi_ortho_check`. A LAPACK failure is reported the
    same way. Never a stop, never a silent skip.
    
    Cost: 2 n m^2 + O(m^3) flops, workspace (n, m) plus four m by m
    arrays and 2 m.

    Called by:

    .. hlist::
       :columns: 3

       * :c:func:`bi_ortho_degen`

    Calls:

    .. hlist::
       :columns: 3

       * :c:func:`dgemm`
       * :c:func:`dgeqrf`
       * :c:func:`dorgqr`
       * :c:func:`dtrtri`

 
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

 
.. c:function:: void diag_nonsym_bi(void)


    File : :file:`utils/linear_algebra.irp.f`

    .. code:: fortran

        subroutine diag_nonsym_bi(n, A, A_ldim, Vr, Vr_ldim, Vl, Vl_ldim &
                                , energy, E_ldim, rconde, rcondv, col_pair)


    Left and right eigenvectors of the nonsymmetric real n by n matrix A
    (A(A_ldim, n)) with LAPACK dgeevx: JOBVL='V', JOBVR='V',
    BALANC='B', SENSE='B'. A is copied, never modified.
    
    The first seven arguments, the ordering and the storage of `energy`
    and of the right eigenvectors are those of `diag_nonsym_right`:
    `energy(i)` and `Vr(:,i)` hold the eigenvalues and right
    eigenvectors sorted in increasing order of Re(lambda), and a complex
    pair (|Im(lambda)| > 1.d-7) is stored as two consecutive columns.
    
    Storage of a complex pair. Let lambda = a + i b with b > 0, let
    z = x + i y be LAPACK's right eigenvector (A z = lambda z) and
    vl = p + i q the left one (vl^H A = lambda vl^H). The four stored
    columns are
    
      Vr(:,i)   = Re(lambda z)  = a x - b y
      Vr(:,i+1) = Im(lambda z)  = b x + a y
      Vl(:,i)   = Re(lambda vl) = a p - b q
      Vl(:,i+1) = Im(lambda vl) = b p + a q
    
    The right pair is `diag_nonsym_right`'s convention, unchanged. The
    left pair follows from the requirement that the stored columns
    reproduce u_i^T v_j = delta_ij in the bilinear (transpose, not
    conjugate-transpose) sense. A being real, w = conj(vl) is a left
    eigenvector in that sense, w^T A = lambda w^T. With s = Re(vl^H z)
    > 0, the biorthogonality of the eigenvectors of the distinct
    eigenvalues lambda and conj(lambda) gives vl^H conj(z) = 0, i.e.
    
      p^T x = q^T y = s/2 ,    p^T y = q^T x = 0 .                (1)
    
    Inserting (1) in the four scalar products of the stored columns:
    
      Vl(:,i)^T   Vr(:,i)   = a^2 (p^T x) + b^2 (q^T y) = |l|^2 s/2
      Vl(:,i)^T   Vr(:,i+1) = a b (p^T x) - a b (q^T y) = 0
      Vl(:,i+1)^T Vr(:,i)   = a b (p^T x) - a b (q^T y) = 0
      Vl(:,i+1)^T Vr(:,i+1) = b^2 (p^T x) + a^2 (q^T y) = |l|^2 s/2
    
    with |l|^2 = |lambda|^2, so the 2 by 2 block is
    sigma = |lambda|^2 s / 2 times the identity. The same lambda scaling
    on both sides is what keeps it scalar and diagonal; scaling conj(vl)
    instead would not. Blocks of different eigenvalues vanish for the
    same reason. The routine divides the left block by that scalar,
    computed as Vl_block <- Vl_block (Vl_block^T Vr_block)^{-1}, which is
    the division whenever the block is sigma times the identity and
    stays exact otherwise, so that on exit
    
      u_i^T v_j = Vl(:,i)^T Vr(:,j) = delta_ij
    
    to machine precision. A real mode is treated alike with
    s = vl^T vr: only its left vector is divided by s, its right vector
    is LAPACK's, untouched. Compared with a raw dgeevx output only the
    scaling of the left vectors changes, never their direction.
    
    rconde(1:n) and rcondv(1:n) are dgeevx's RCONDE and RCONDV for
    SENSE='B', in the stored order, like the columns; the two columns of
    a pair carry the same value.
    
    The optional col_pair(1:n) makes the pair structure explicit, which
    `energy` alone does not: col_pair(i) = 0 for a real mode, 1 for the
    first and 2 for the second column of a complex pair. A caller that
    keeps the real modes only (a TC or CI Hamiltonian, where the
    spectrum is real by construction) selects the columns with
    col_pair = 0 rather than guessing from `energy`.
    
    The scaling of the left vectors is NOT reversible: a caller that
    needs LAPACK's own normalisation must renormalise what comes out
    (see `non_hrmt_real_diag`, which applies unit Euclidean norm and a
    positive largest component, the rule measured for this LAPACK's
    dgeev/dgeevx on both left and right vectors).
    Conditioning is REPORTED, never fatal. A WARNING is printed when
    min(rconde) or min(rcondv) is below 1.d-8, and the vectors are
    returned as computed. A block whose bilinear overlap is singular
    (|s| < 1.d-14 for a real mode, |det| < 1.d-280 for a pair) is left
    unscaled with a WARNING naming the column: u^T v = 1 is then not
    achievable and the caller must test it, see `bi_ortho_check`. If
    dgeevx returns INFO /= 0 a WARNING carries INFO, every output is
    zero and rconde = rcondv = 0.
    
    Cost: one dgeevx, O(n^3), then O(n^2) for the scaling and the
    permutation; memory is six n by n matrices, six n-vectors and
    dgeevx's workspace. n >= 1.

    Calls:

    .. hlist::
       :columns: 3

       * :c:func:`dgeevx`
       * :c:func:`dsort_big`

 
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

       * :c:func:`mo_as_eigvectors_of_mo_matrix`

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

       * :c:data:`mo_one_e_integrals`

 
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
       * :c:func:`get_mo_two_e_integrals_i1j1`
       * :c:func:`get_mo_two_e_integrals_ij_uncached`
       * :c:func:`get_mo_two_e_integrals_uncached`
       * :c:data:`gpu_num`
       * :c:data:`pair_cache`
       * :c:func:`pair_cache_verify_block`
       * :c:func:`pair_cache_verify_column`

 
.. c:function:: void qp_mem_budget(void)


    File : :file:`utils/memory.irp.f`

    .. code:: fortran

        integer*8 function qp_mem_budget(cap_bytes)



 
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

 
.. c:function:: void read_meminfo_kb(void)


    File : :file:`utils/memory.irp.f`

    .. code:: fortran

        integer*8 function read_meminfo_kb(key)



 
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

 
.. c:function:: void tb_case_a(void)


    File : :file:`utils/test_biortho.irp.f`

    .. code:: fortran

        subroutine tb_case_a(n_fail)


    Case a: diagonalisable non-symmetric matrices with the analytic
    eigenvalues 1, 3 and 2, 5. Asserts the eigenvalues, the right and
    left residual norms, Vl^T Vr = 1 to 1e-10, and that no conditioning
    warning is raised (min RCONDE and min RCONDV above 1e-8).

    Called by:

    .. hlist::
       :columns: 3

       * :c:func:`test_biortho`

    Calls:

    .. hlist::
       :columns: 3

       * :c:func:`bi_ortho_check`
       * :c:func:`bi_ortho_normalize`
       * :c:func:`diag_nonsym_bi`
       * :c:func:`tb_res_left`
       * :c:func:`tb_res_right`

 
.. c:function:: void tb_case_b(void)


    File : :file:`utils/test_biortho.irp.f`

    .. code:: fortran

        subroutine tb_case_b(n_fail)


    Case b: A = [[0,-1],[1,0]], lambda = +-i. Checks the documented
    storage: energy = (Re lambda, Im lambda) = (0, 1); the right columns
    are Re and Im of lambda z and the left columns Re and Im of
    lambda vl, so dividing them by lambda gives back the eigenvectors;
    the 2 by 2 block is the identity to 1e-10.

    Called by:

    .. hlist::
       :columns: 3

       * :c:func:`test_biortho`

    Calls:

    .. hlist::
       :columns: 3

       * :c:func:`bi_ortho_check`
       * :c:func:`diag_nonsym_bi`
       * :c:func:`tb_res_left_c`
       * :c:func:`tb_res_right_c`

 
.. c:function:: void tb_case_c(void)


    File : :file:`utils/test_biortho.irp.f`

    .. code:: fortran

        subroutine tb_case_c(n_fail)


    Case c: the defective Jordan block [[1,1],[0,1]]. Both eigenvalues
    are 1 and there is a single eigenvector, so dgeevx reports a tiny
    RCONDV, `diag_nonsym_bi` prints its WARNING, `bi_ortho_check`
    reports a large deviation, and none of them stops. Asserts the
    eigenvalues, min(RCONDV) < 1e-8, the deviation above 1e-2 and that
    the program goes on.

    Called by:

    .. hlist::
       :columns: 3

       * :c:func:`test_biortho`

    Calls:

    .. hlist::
       :columns: 3

       * :c:func:`bi_ortho_check`
       * :c:func:`diag_nonsym_bi`

 
.. c:function:: void tb_case_d(void)


    File : :file:`utils/test_biortho.irp.f`

    .. code:: fortran

        subroutine tb_case_d(n_fail)


    Case d: degenerate eigenvalues.
    
    d1: A = identity 2 by 2. The two eigenvectors are arbitrary and
    LAPACK may pair the left and right ones in either order, so the
    biorthogonality is asserted after `bi_ortho_degen`, which mixes the
    block with a QR factorisation.
    
    d2: the 4 by 4 matrix [[C,I],[0,C]] with C = [[0,-1],[1,0]], whose
    double eigenvalue +-i has a single eigenvector (a Jordan block over
    the complexes). The two conjugate pairs must stay on adjacent
    columns, `bi_ortho_get_degen` must group all four columns, and
    `bi_ortho_degen` must report a biorthogonally rank deficient block
    without stopping.

    Called by:

    .. hlist::
       :columns: 3

       * :c:func:`test_biortho`

    Calls:

    .. hlist::
       :columns: 3

       * :c:func:`bi_ortho_check`
       * :c:func:`bi_ortho_degen`
       * :c:func:`bi_ortho_get_degen`
       * :c:func:`diag_nonsym_bi`
       * :c:func:`tb_res_right`

 
.. c:function:: void tb_res_left(void)


    File : :file:`utils/test_biortho.irp.f`

    .. code:: fortran

        subroutine tb_res_left(n, A, u, lam, res)


    res = || u^T A - lambda u^T ||_2 / || u ||_2 for a real u: the
    bilinear left residual, not the conjugate-transpose one.

    Called by:

    .. hlist::
       :columns: 3

       * :c:func:`tb_case_a`

 
.. c:function:: void tb_res_left_c(void)


    File : :file:`utils/test_biortho.irp.f`

    .. code:: fortran

        subroutine tb_res_left_c(n, A, u, lam, res)


    res = || u^T A - lambda u^T ||_2 / || u ||_2 for a complex u and a
    real A: the bilinear left residual.

    Called by:

    .. hlist::
       :columns: 3

       * :c:func:`tb_case_b`

 
.. c:function:: void tb_res_right(void)


    File : :file:`utils/test_biortho.irp.f`

    .. code:: fortran

        subroutine tb_res_right(n, A, v, lam, res)


    res = || A v - lambda v ||_2 / || v ||_2 for a real v.

    Called by:

    .. hlist::
       :columns: 3

       * :c:func:`tb_case_a`
       * :c:func:`tb_case_d`

 
.. c:function:: void tb_res_right_c(void)


    File : :file:`utils/test_biortho.irp.f`

    .. code:: fortran

        subroutine tb_res_right_c(n, A, v, lam, res)


    res = || A v - lambda v ||_2 / || v ||_2 for a complex v and a real
    A.

    Called by:

    .. hlist::
       :columns: 3

       * :c:func:`tb_case_b`

 
.. c:function:: void test_biortho(void)


    File : :file:`utils/test_biortho.irp.f`

    .. code:: fortran

        subroutine test_biortho


    Standalone unit test of `diag_nonsym_bi` (in
    src/utils/linear_algebra.irp.f) and of the biorthogonal utilities of
    src/utils/biortho.irp.f. It needs no EZFIO file and reads no
    keyword: the binary is run directly, see src/utils/05.biortho.bats.
    
    Four cases, each printing one 'PASS case_x' line:
    
      a. diagonalisable non-symmetric 2 by 2 matrices ([[1,2],[0,3]] and
         [[4,2],[1,3]]): analytic eigenvalues, right and left residuals,
         and Vl^T Vr = 1 to 1e-10;
      b. a complex pair ([[0,-1],[1,0]], lambda = +-i): the stored
         columns are checked against the documented convention (Vr and
         Vl hold the real and imaginary parts of lambda times the
         eigenvector, and the block is |lambda|^2 s / 2 times the
         identity times the dividing factor) and Vl^T Vr = 1;
      c. a defective Jordan block ([[1,1],[0,1]]): RCONDV is small and
         the program does not stop;
      d. degenerate eigenvalues ([[1,0],[0,1]] and a 4 by 4 matrix with
         a defective double complex eigenvalue): the two columns of a
         complex pair stay adjacent, `bi_ortho_degen` restores
         Vl^T Vr = 1 on the diagonalisable case and reports without
         stopping on the defective one.
    
    Every WARNING printed by the routines is part of the expected output
    of cases c and d; cases a and b fail if any conditioning warning is
    raised. The exit status is 0 only when all four cases pass (`stop 1`
    otherwise), so the bats wrapper is a real gate.

    Calls:

    .. hlist::
       :columns: 3

       * :c:func:`tb_case_a`
       * :c:func:`tb_case_b`
       * :c:func:`tb_case_c`
       * :c:func:`tb_case_d`

 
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
       * :c:data:`ao_two_e_integrals_erf_in_map`
       * :c:data:`ao_two_e_integrals_in_map`
       * :c:data:`cholesky_ao_num`
       * :c:data:`cholesky_mo_transp`
       * :c:data:`cholesky_semi_mo_transp_simple`
       * :c:func:`ecp_bench_run`
       * :c:func:`ecp_kernel_run`
       * :c:func:`ecp_selfref_report`
       * :c:func:`get_mo_two_e_integrals_ij_uncached`
       * :c:func:`get_mo_two_e_integrals_uncached`
       * :c:data:`human_quiet`
       * :c:data:`mo_two_e_integrals_erf_in_map`
       * :c:data:`mo_two_e_integrals_in_map`
       * :c:data:`output_wall_time_0`
       * :c:func:`test_ecp`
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

