.. _module_ao_basis: 
 
.. program:: ao_basis 
 
.. default-role:: option 
 
========
ao_basis
========

This module describes the atomic orbitals basis set.

An |AO| :math:`\chi` centered on nucleus A is represented as:

.. math::

   \chi_i({\bf r}) = (x-X_A)^a (y-Y_A)^b (z-Z_A)^c \sum_k c_{ki} e^{-\gamma_{ki} |{\bf r} - {\bf R}_A|^2}


The |AO| coefficients are normalized as:

.. math::

  {\tilde c}_{ki} = \frac{c_{ki}}{ \int \left( (x-X_A)^a (y-Y_A)^b (z-Z_A)^c  e^{-\gamma_{ki} |{\bf r} - {\bf R}_A|^2} \right)^2 dr}


.. warning::

  `ao_coef` contains the |AO| coefficients given in input. These do not
  include the normalization constant of the |AO|. The `ao_coef_normalized`
  provider includes this normalization factor.


The |AOs| are also sorted by increasing exponent to accelerate the calculation of
the two electron integrals.



Complex Gaussian-Type Orbitals (cGTOs)
======================================

Complex Gaussian-Type Orbitals (cGTOs) are also supported:

.. math::

   \chi_i(\mathbf{r}) = x^a y^b z^c \sum_k c_{ki} \left( e^{-\alpha_{ki} \mathbf{r}^2 - \imath \mathbf{k}_{ki} \cdot \mathbf{r} - \imath \phi_{ki}} + \text{C.C.} \right)

where:
   - :math:`\alpha \in \mathbb{C}` and :math:`\Re(\alpha) > 0` (specified by ``ao_expo`` and ``ao_expo_im``),
   - :math:`\mathbf{k} = (k_x, k_y, k_z) \in \mathbb{R}^3` (specified by ``ao_expo_pw``),
   - :math:`\phi = \phi_x + \phi_y + \phi_z \in \mathbb{R}` (specified by ``ao_expo_phase``).
 
 
 
EZFIO parameters 
---------------- 
 
.. option:: ao_basis
 
    Name of the |AO| basis set
 
 
.. option:: ao_num
 
    Number of |AOs|
 
 
.. option:: ao_prim_num
 
    Number of primitives per |AO|
 
 
.. option:: ao_prim_num_max
 
    Maximum number of primitives
 
    Default: =maxval(ao_basis.ao_prim_num)
 
.. option:: ao_nucl
 
    Index of the nucleus on which the |AO| is centered
 
 
.. option:: ao_power
 
    Powers of x, y and z for each |AO|
 
 
.. option:: ao_coef
 
    Primitive coefficients, read from input. Those should not be used directly, as the MOs are expressed on the basis of **normalized** AOs.
 
 
.. option:: ao_expo
 
    Exponents for each primitive of each |AO|
 
 
.. option:: ao_md5
 
    MD5 key, specific of the |AO| basis
 
 
.. option:: ao_cartesian
 
    If |true|, use |AOs| in Cartesian coordinates (6d,10f,...)
 
    Default: false
 
.. option:: use_cgtos
 
    If true, use cgtos for AO integrals
 
    Default: False
 
.. option:: use_libcint
 
    If true, compute the AO integrals with libcint
 
    Default: True
 
.. option:: ao_expo_im
 
    imaginary part of the exponents of each primitive of each cGTO |AO| (zero if absent)
 
 
.. option:: ao_expo_pw
 
    plane-wave vector of each cGTO primitive (zero if absent)
 
 
.. option:: ao_expo_phase
 
    phase of each cGTO primitive (zero if absent)
 
 
 
Providers 
--------- 
 
.. c:var:: double ao_cart_to_sphe_coef


    File : :file:`ao_basis/spherical_to_cartesian.irp.f`

    .. code:: fortran

        double precision, allocatable	:: ao_cart_to_sphe_coef	(ao_num,ao_num)
        double precision, allocatable	:: ao_cart_to_sphe_normalization	(ao_num)


    Coefficients to go from cartesian to spherical coordinates in the current
    basis set
    
     S_cart^-1 <cart|sphe>

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`ao_cartesian`
       * :c:data:`ao_l`
       * :c:data:`ao_num`
       * :c:data:`ao_power`
       * :c:data:`ao_sphe_num`
       * :c:data:`cart_to_sphe_1`
       * :c:data:`cart_to_sphe_2`
       * :c:data:`cart_to_sphe_3`
       * :c:data:`cart_to_sphe_4`
       * :c:data:`cart_to_sphe_5`
       * :c:data:`cart_to_sphe_6`
       * :c:data:`cart_to_sphe_7`
       * :c:data:`cart_to_sphe_8`
       * :c:data:`cart_to_sphe_9`

    Needed by:

    .. hlist::
       :columns: 3

       * :c:data:`ao_cart_to_sphe_coef_transp`
       * :c:data:`ao_cart_to_sphe_inv`
       * :c:data:`ao_cart_to_sphe_overlap`
       * :c:data:`ao_ortho_canonical_coef`
       * :c:data:`mo_sphe_coef`

 
.. c:var:: double ao_cart_to_sphe_normalization


    File : :file:`ao_basis/spherical_to_cartesian.irp.f`

    .. code:: fortran

        double precision, allocatable	:: ao_cart_to_sphe_coef	(ao_num,ao_num)
        double precision, allocatable	:: ao_cart_to_sphe_normalization	(ao_num)


    Coefficients to go from cartesian to spherical coordinates in the current
    basis set
    
     S_cart^-1 <cart|sphe>

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`ao_cartesian`
       * :c:data:`ao_l`
       * :c:data:`ao_num`
       * :c:data:`ao_power`
       * :c:data:`ao_sphe_num`
       * :c:data:`cart_to_sphe_1`
       * :c:data:`cart_to_sphe_2`
       * :c:data:`cart_to_sphe_3`
       * :c:data:`cart_to_sphe_4`
       * :c:data:`cart_to_sphe_5`
       * :c:data:`cart_to_sphe_6`
       * :c:data:`cart_to_sphe_7`
       * :c:data:`cart_to_sphe_8`
       * :c:data:`cart_to_sphe_9`

    Needed by:

    .. hlist::
       :columns: 3

       * :c:data:`ao_cart_to_sphe_coef_transp`
       * :c:data:`ao_cart_to_sphe_inv`
       * :c:data:`ao_cart_to_sphe_overlap`
       * :c:data:`ao_ortho_canonical_coef`
       * :c:data:`mo_sphe_coef`

 
.. c:var:: double ao_coef_cgtos_norm_ord_transp


    File : :file:`ao_basis/cgtos.irp.f`

    .. code:: fortran

        double precision, allocatable	:: ao_coef_cgtos_norm_ord_transp	(ao_prim_num_max,ao_num)


    Transposed :c:data:`ao_coef_norm_cgtos_ord`

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`ao_coef_norm_cgtos_ord`
       * :c:data:`ao_num`
       * :c:data:`ao_prim_num_max`

    Needed by:

    .. hlist::
       :columns: 3

       * :c:data:`ao_deriv2_cgtos_x`
       * :c:data:`ao_integrals_n_e_cgtos`
       * :c:data:`ao_overlap_cgtos`
       * :c:data:`ao_two_e_integral_schwartz_cgtos`
       * :c:data:`cholesky_ao_num`

 
.. c:var:: double ao_coef_norm_cgtos


    File : :file:`ao_basis/cgtos.irp.f`

    .. code:: fortran

        double precision, allocatable	:: ao_coef_norm_cgtos	(ao_num,ao_prim_num_max)


    Coefficients of the cGTO |AO|s, including the |AO|
    normalization, as :c:data:`ao_coef_normalized` does for
    real |AO|s. The self overlap of a primitive combines two
    overlap_cgaussian_xyz integrals, one with the complex Gaussian
    and one with its conjugate. The contracted |AO| is normalized
    when ao_normalized is set.

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`ao_coef`
       * :c:data:`ao_expo`
       * :c:data:`ao_expo_im`
       * :c:data:`ao_expo_phase`
       * :c:data:`ao_expo_pw`
       * :c:data:`ao_normalized`
       * :c:data:`ao_nucl`
       * :c:data:`ao_num`
       * :c:data:`ao_power`
       * :c:data:`ao_prim_num`
       * :c:data:`ao_prim_num_max`
       * :c:data:`ao_shell`
       * :c:data:`ezfio_convention`
       * :c:data:`nucl_coord`
       * :c:data:`prim_normalization_factor`
       * :c:data:`prim_num`
       * :c:data:`primitives_normalized`
       * :c:data:`shell_index`

    Needed by:

    .. hlist::
       :columns: 3

       * :c:data:`ao_coef_norm_cgtos_ord`

 
.. c:var:: double ao_coef_norm_cgtos_ord


    File : :file:`ao_basis/cgtos.irp.f`

    .. code:: fortran

        double precision, allocatable	:: ao_coef_norm_cgtos_ord	(ao_num,ao_prim_num_max)
        complex*16, allocatable	:: ao_expo_cgtos_ord	(ao_num,ao_prim_num_max)
        double precision, allocatable	:: ao_expo_pw_ord	(4,ao_num,ao_prim_num_max)
        double precision, allocatable	:: ao_expo_phase_ord	(4,ao_num,ao_prim_num_max)


    cGTO primitives of each |AO|, sorted by increasing real part
    of the exponent. Gives the complex exponent (ao_expo +
    i*ao_expo_im), the coefficients ao_coef_norm_cgtos, the plane
    wave part and the phase; component 4 of the last two is the
    squared norm of the plane wave part and the total phase.

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`ao_coef_norm_cgtos`
       * :c:data:`ao_expo`
       * :c:data:`ao_expo_im`
       * :c:data:`ao_expo_phase`
       * :c:data:`ao_expo_pw`
       * :c:data:`ao_num`
       * :c:data:`ao_prim_num`
       * :c:data:`ao_prim_num_max`

    Needed by:

    .. hlist::
       :columns: 3

       * :c:data:`ao_coef_cgtos_norm_ord_transp`
       * :c:data:`ao_expo_cgtos_ord_transp`

 
.. c:var:: double ao_coef_normalization_factor


    File : :file:`ao_basis/aos.irp.f`

    .. code:: fortran

        double precision, allocatable	:: ao_coef_normalized	(ao_num,ao_prim_num_max)
        double precision, allocatable	:: ao_coef_normalization_factor	(ao_num)


    Coefficients including the |AO| normalization

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`ao_coef`
       * :c:data:`ao_expo`
       * :c:data:`ao_normalized`
       * :c:data:`ao_num`
       * :c:data:`ao_power`
       * :c:data:`ao_prim_num`
       * :c:data:`ao_prim_num_max`
       * :c:data:`ao_shell`
       * :c:data:`ezfio_convention`
       * :c:data:`prim_normalization_factor`
       * :c:data:`prim_num`
       * :c:data:`primitives_normalized`
       * :c:data:`shell_index`

    Needed by:

    .. hlist::
       :columns: 3

       * :c:data:`ao_coef_normalized_ordered`
       * :c:data:`libcint_atm`
       * :c:data:`libcint_available`
       * :c:data:`libcint_scale`
       * :c:data:`pg_shell_target`

 
.. c:var:: double ao_coef_normalized


    File : :file:`ao_basis/aos.irp.f`

    .. code:: fortran

        double precision, allocatable	:: ao_coef_normalized	(ao_num,ao_prim_num_max)
        double precision, allocatable	:: ao_coef_normalization_factor	(ao_num)


    Coefficients including the |AO| normalization

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`ao_coef`
       * :c:data:`ao_expo`
       * :c:data:`ao_normalized`
       * :c:data:`ao_num`
       * :c:data:`ao_power`
       * :c:data:`ao_prim_num`
       * :c:data:`ao_prim_num_max`
       * :c:data:`ao_shell`
       * :c:data:`ezfio_convention`
       * :c:data:`prim_normalization_factor`
       * :c:data:`prim_num`
       * :c:data:`primitives_normalized`
       * :c:data:`shell_index`

    Needed by:

    .. hlist::
       :columns: 3

       * :c:data:`ao_coef_normalized_ordered`
       * :c:data:`libcint_atm`
       * :c:data:`libcint_available`
       * :c:data:`libcint_scale`
       * :c:data:`pg_shell_target`

 
.. c:var:: double ao_coef_normalized_ordered


    File : :file:`ao_basis/aos.irp.f`

    .. code:: fortran

        double precision, allocatable	:: ao_coef_normalized_ordered	(ao_num,ao_prim_num_max)
        double precision, allocatable	:: ao_expo_ordered	(ao_num,ao_prim_num_max)


    Sorted primitives to accelerate 4 index |MO| transformation

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`ao_coef_normalized`
       * :c:data:`ao_expo`
       * :c:data:`ao_num`
       * :c:data:`ao_prim_num`
       * :c:data:`ao_prim_num_max`

    Needed by:

    .. hlist::
       :columns: 3

       * :c:data:`ao_coef_normalized_ordered_transp`
       * :c:data:`ao_expo_ordered_transp`
       * :c:data:`libcint_atm`
       * :c:data:`libcint_available`

 
.. c:var:: double ao_coef_normalized_ordered_transp


    File : :file:`ao_basis/aos.irp.f`

    .. code:: fortran

        double precision, allocatable	:: ao_coef_normalized_ordered_transp	(ao_prim_num_max,ao_num)


    Transposed :c:data:`ao_coef_normalized_ordered`

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`ao_coef_normalized_ordered`
       * :c:data:`ao_num`
       * :c:data:`ao_prim_num_max`

    Needed by:

    .. hlist::
       :columns: 3

       * :c:data:`ao_coef_normalized_ordered_transp_per_nucl`
       * :c:data:`ao_deriv2_x`
       * :c:data:`ao_deriv_1_x`
       * :c:data:`ao_dipole_x`
       * :c:data:`ao_integrals_n_e`
       * :c:data:`ao_integrals_n_e_per_atom`
       * :c:data:`ao_integrals_pt_chrg`
       * :c:data:`ao_overlap_abs`
       * :c:data:`ao_overlap_qp2`
       * :c:data:`ao_pseudo_integrals_local`
       * :c:data:`ao_pseudo_integrals_non_local`
       * :c:data:`ao_spread_x`
       * :c:data:`ao_two_e_integral_erf_schwartz`
       * :c:data:`ao_two_e_integral_schwartz`
       * :c:data:`ao_two_e_integrals_erf_in_map`
       * :c:data:`ao_two_e_integrals_in_map`
       * :c:data:`cholesky_ao_num`

 
.. c:var:: double ao_coef_normalized_ordered_transp_per_nucl


    File : :file:`ao_basis/aos_transp.irp.f`

    .. code:: fortran

        double precision, allocatable	:: ao_coef_normalized_ordered_transp_per_nucl	(ao_prim_num_max,N_AOs_max,nucl_num)


    Coefficients including the |AO| normalization, sorted and
    organized by atom. Index (l,j,i) is the coefficient of the
    l-th primitive of the j-th |AO| of atom i, i.e.
    ao_coef_normalized_ordered_transp(l,k) with k the global
    index of the |AO| (see :c:data:`Nucl_Aos_transposed`).
    Only j = 1 to :c:data:`Nucl_N_Aos`(i) is set.

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`ao_coef_normalized_ordered_transp`
       * :c:data:`ao_prim_num`
       * :c:data:`ao_prim_num_max`
       * :c:data:`nucl_aos_transposed`
       * :c:data:`nucl_n_aos`
       * :c:data:`nucl_num`

    Needed by:

    .. hlist::
       :columns: 3

       * :c:data:`aos_grad_in_r_array`
       * :c:data:`aos_grad_in_r_array_extra`
       * :c:data:`aos_in_r_array`
       * :c:data:`aos_in_r_array_extra`
       * :c:data:`aos_lapl_in_r_array`

 
.. c:var:: double _Complex ao_expo_cgtos_ord


    File : :file:`ao_basis/cgtos.irp.f`

    .. code:: fortran

        double precision, allocatable	:: ao_coef_norm_cgtos_ord	(ao_num,ao_prim_num_max)
        complex*16, allocatable	:: ao_expo_cgtos_ord	(ao_num,ao_prim_num_max)
        double precision, allocatable	:: ao_expo_pw_ord	(4,ao_num,ao_prim_num_max)
        double precision, allocatable	:: ao_expo_phase_ord	(4,ao_num,ao_prim_num_max)


    cGTO primitives of each |AO|, sorted by increasing real part
    of the exponent. Gives the complex exponent (ao_expo +
    i*ao_expo_im), the coefficients ao_coef_norm_cgtos, the plane
    wave part and the phase; component 4 of the last two is the
    squared norm of the plane wave part and the total phase.

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`ao_coef_norm_cgtos`
       * :c:data:`ao_expo`
       * :c:data:`ao_expo_im`
       * :c:data:`ao_expo_phase`
       * :c:data:`ao_expo_pw`
       * :c:data:`ao_num`
       * :c:data:`ao_prim_num`
       * :c:data:`ao_prim_num_max`

    Needed by:

    .. hlist::
       :columns: 3

       * :c:data:`ao_coef_cgtos_norm_ord_transp`
       * :c:data:`ao_expo_cgtos_ord_transp`

 
.. c:var:: double _Complex ao_expo_cgtos_ord_transp


    File : :file:`ao_basis/cgtos.irp.f`

    .. code:: fortran

        complex*16, allocatable	:: ao_expo_cgtos_ord_transp	(ao_prim_num_max,ao_num)
        double precision, allocatable	:: ao_expo_pw_ord_transp	(4,ao_prim_num_max,ao_num)
        double precision, allocatable	:: ao_expo_phase_ord_transp	(4,ao_prim_num_max,ao_num)


    Transposed, sorted cGTO primitive data.
    ao_expo_cgtos_ord_transp(i,j) is the complex exponent of the
    i-th primitive of the j-th |AO|. Components 1 to 3 of
    ao_expo_pw_ord_transp are the plane wave part, component 4 its
    squared norm; ao_expo_phase_ord_transp uses the same layout
    for the phase and the total phase.

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`ao_coef_norm_cgtos_ord`
       * :c:data:`ao_num`
       * :c:data:`ao_prim_num_max`

    Needed by:

    .. hlist::
       :columns: 3

       * :c:data:`ao_deriv2_cgtos_x`
       * :c:data:`ao_integrals_n_e_cgtos`
       * :c:data:`ao_overlap_cgtos`
       * :c:data:`ao_two_e_integral_schwartz_cgtos`
       * :c:data:`cholesky_ao_num`
       * :c:data:`use_pw`

 
.. c:var:: double ao_expo_im


    File : :file:`ao_basis/cgtos.irp.f`

    .. code:: fortran

        double precision, allocatable	:: ao_expo_im	(ao_num,ao_prim_num_max)


    Imaginary part :math:`b`  of the exponents :math:`a + i b`  of the cGTO primitives.
    Zero if absent from the EZFIO file.

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`ao_num`
       * :c:data:`ao_prim_num_max`
       * :c:data:`ezfio_filename`
       * :c:data:`mpi_master`

    Needed by:

    .. hlist::
       :columns: 3

       * :c:data:`ao_coef_norm_cgtos`
       * :c:data:`ao_coef_norm_cgtos_ord`

 
.. c:var:: double ao_expo_ordered


    File : :file:`ao_basis/aos.irp.f`

    .. code:: fortran

        double precision, allocatable	:: ao_coef_normalized_ordered	(ao_num,ao_prim_num_max)
        double precision, allocatable	:: ao_expo_ordered	(ao_num,ao_prim_num_max)


    Sorted primitives to accelerate 4 index |MO| transformation

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`ao_coef_normalized`
       * :c:data:`ao_expo`
       * :c:data:`ao_num`
       * :c:data:`ao_prim_num`
       * :c:data:`ao_prim_num_max`

    Needed by:

    .. hlist::
       :columns: 3

       * :c:data:`ao_coef_normalized_ordered_transp`
       * :c:data:`ao_expo_ordered_transp`
       * :c:data:`libcint_atm`
       * :c:data:`libcint_available`

 
.. c:var:: double ao_expo_ordered_transp


    File : :file:`ao_basis/aos.irp.f`

    .. code:: fortran

        double precision, allocatable	:: ao_expo_ordered_transp	(ao_prim_num_max,ao_num)


    Transposed :c:data:`ao_expo_ordered`

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`ao_coef_normalized_ordered`
       * :c:data:`ao_num`
       * :c:data:`ao_prim_num_max`

    Needed by:

    .. hlist::
       :columns: 3

       * :c:data:`ao_deriv2_x`
       * :c:data:`ao_deriv_1_x`
       * :c:data:`ao_dipole_x`
       * :c:data:`ao_expo_ordered_transp_per_nucl`
       * :c:data:`ao_integrals_n_e`
       * :c:data:`ao_integrals_n_e_per_atom`
       * :c:data:`ao_integrals_pt_chrg`
       * :c:data:`ao_overlap_abs`
       * :c:data:`ao_overlap_qp2`
       * :c:data:`ao_pseudo_integrals_local`
       * :c:data:`ao_pseudo_integrals_non_local`
       * :c:data:`ao_spread_x`
       * :c:data:`ao_two_e_integral_erf_schwartz`
       * :c:data:`ao_two_e_integral_schwartz`
       * :c:data:`ao_two_e_integrals_erf_in_map`
       * :c:data:`ao_two_e_integrals_in_map`
       * :c:data:`cholesky_ao_num`

 
.. c:var:: double ao_expo_ordered_transp_per_nucl


    File : :file:`ao_basis/aos_transp.irp.f`

    .. code:: fortran

        double precision, allocatable	:: ao_expo_ordered_transp_per_nucl	(ao_prim_num_max,N_AOs_max,nucl_num)


    Exponents of the |AO| primitives, sorted and organized by
    atom. Index (l,j,i) is the exponent of the l-th primitive of
    the j-th |AO| of atom i, i.e.
    ao_expo_ordered_transp(l,k) with k the global index of the
    |AO| (see :c:data:`Nucl_Aos_transposed`).
    Only j = 1 to :c:data:`Nucl_N_Aos`(i) is set.

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`ao_expo_ordered_transp`
       * :c:data:`ao_prim_num`
       * :c:data:`ao_prim_num_max`
       * :c:data:`nucl_aos_transposed`
       * :c:data:`nucl_n_aos`
       * :c:data:`nucl_num`

    Needed by:

    .. hlist::
       :columns: 3

       * :c:data:`aos_grad_in_r_array`
       * :c:data:`aos_grad_in_r_array_extra`
       * :c:data:`aos_in_r_array`
       * :c:data:`aos_in_r_array_extra`
       * :c:data:`aos_lapl_in_r_array`

 
.. c:var:: double ao_expo_phase


    File : :file:`ao_basis/cgtos.irp.f`

    .. code:: fortran

        double precision, allocatable	:: ao_expo_phase	(3,ao_num,ao_prim_num_max)


    Phase :math:`\varphi`  (per direction) of the cGTO primitives.
    Zero if absent from the EZFIO file.

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`ao_num`
       * :c:data:`ao_prim_num_max`
       * :c:data:`ezfio_filename`
       * :c:data:`mpi_master`

    Needed by:

    .. hlist::
       :columns: 3

       * :c:data:`ao_coef_norm_cgtos`
       * :c:data:`ao_coef_norm_cgtos_ord`

 
.. c:var:: double ao_expo_phase_ord


    File : :file:`ao_basis/cgtos.irp.f`

    .. code:: fortran

        double precision, allocatable	:: ao_coef_norm_cgtos_ord	(ao_num,ao_prim_num_max)
        complex*16, allocatable	:: ao_expo_cgtos_ord	(ao_num,ao_prim_num_max)
        double precision, allocatable	:: ao_expo_pw_ord	(4,ao_num,ao_prim_num_max)
        double precision, allocatable	:: ao_expo_phase_ord	(4,ao_num,ao_prim_num_max)


    cGTO primitives of each |AO|, sorted by increasing real part
    of the exponent. Gives the complex exponent (ao_expo +
    i*ao_expo_im), the coefficients ao_coef_norm_cgtos, the plane
    wave part and the phase; component 4 of the last two is the
    squared norm of the plane wave part and the total phase.

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`ao_coef_norm_cgtos`
       * :c:data:`ao_expo`
       * :c:data:`ao_expo_im`
       * :c:data:`ao_expo_phase`
       * :c:data:`ao_expo_pw`
       * :c:data:`ao_num`
       * :c:data:`ao_prim_num`
       * :c:data:`ao_prim_num_max`

    Needed by:

    .. hlist::
       :columns: 3

       * :c:data:`ao_coef_cgtos_norm_ord_transp`
       * :c:data:`ao_expo_cgtos_ord_transp`

 
.. c:var:: double ao_expo_phase_ord_transp


    File : :file:`ao_basis/cgtos.irp.f`

    .. code:: fortran

        complex*16, allocatable	:: ao_expo_cgtos_ord_transp	(ao_prim_num_max,ao_num)
        double precision, allocatable	:: ao_expo_pw_ord_transp	(4,ao_prim_num_max,ao_num)
        double precision, allocatable	:: ao_expo_phase_ord_transp	(4,ao_prim_num_max,ao_num)


    Transposed, sorted cGTO primitive data.
    ao_expo_cgtos_ord_transp(i,j) is the complex exponent of the
    i-th primitive of the j-th |AO|. Components 1 to 3 of
    ao_expo_pw_ord_transp are the plane wave part, component 4 its
    squared norm; ao_expo_phase_ord_transp uses the same layout
    for the phase and the total phase.

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`ao_coef_norm_cgtos_ord`
       * :c:data:`ao_num`
       * :c:data:`ao_prim_num_max`

    Needed by:

    .. hlist::
       :columns: 3

       * :c:data:`ao_deriv2_cgtos_x`
       * :c:data:`ao_integrals_n_e_cgtos`
       * :c:data:`ao_overlap_cgtos`
       * :c:data:`ao_two_e_integral_schwartz_cgtos`
       * :c:data:`cholesky_ao_num`
       * :c:data:`use_pw`

 
.. c:var:: double ao_expo_pw


    File : :file:`ao_basis/cgtos.irp.f`

    .. code:: fortran

        double precision, allocatable	:: ao_expo_pw	(3,ao_num,ao_prim_num_max)


    Plane-wave vector :math:`\mathbf{k}`  of the cGTO primitives.
    Zero (no plane wave) if absent from the EZFIO file.

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`ao_num`
       * :c:data:`ao_prim_num_max`
       * :c:data:`ezfio_filename`
       * :c:data:`mpi_master`

    Needed by:

    .. hlist::
       :columns: 3

       * :c:data:`ao_coef_norm_cgtos`
       * :c:data:`ao_coef_norm_cgtos_ord`

 
.. c:var:: double ao_expo_pw_ord


    File : :file:`ao_basis/cgtos.irp.f`

    .. code:: fortran

        double precision, allocatable	:: ao_coef_norm_cgtos_ord	(ao_num,ao_prim_num_max)
        complex*16, allocatable	:: ao_expo_cgtos_ord	(ao_num,ao_prim_num_max)
        double precision, allocatable	:: ao_expo_pw_ord	(4,ao_num,ao_prim_num_max)
        double precision, allocatable	:: ao_expo_phase_ord	(4,ao_num,ao_prim_num_max)


    cGTO primitives of each |AO|, sorted by increasing real part
    of the exponent. Gives the complex exponent (ao_expo +
    i*ao_expo_im), the coefficients ao_coef_norm_cgtos, the plane
    wave part and the phase; component 4 of the last two is the
    squared norm of the plane wave part and the total phase.

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`ao_coef_norm_cgtos`
       * :c:data:`ao_expo`
       * :c:data:`ao_expo_im`
       * :c:data:`ao_expo_phase`
       * :c:data:`ao_expo_pw`
       * :c:data:`ao_num`
       * :c:data:`ao_prim_num`
       * :c:data:`ao_prim_num_max`

    Needed by:

    .. hlist::
       :columns: 3

       * :c:data:`ao_coef_cgtos_norm_ord_transp`
       * :c:data:`ao_expo_cgtos_ord_transp`

 
.. c:var:: double ao_expo_pw_ord_transp


    File : :file:`ao_basis/cgtos.irp.f`

    .. code:: fortran

        complex*16, allocatable	:: ao_expo_cgtos_ord_transp	(ao_prim_num_max,ao_num)
        double precision, allocatable	:: ao_expo_pw_ord_transp	(4,ao_prim_num_max,ao_num)
        double precision, allocatable	:: ao_expo_phase_ord_transp	(4,ao_prim_num_max,ao_num)


    Transposed, sorted cGTO primitive data.
    ao_expo_cgtos_ord_transp(i,j) is the complex exponent of the
    i-th primitive of the j-th |AO|. Components 1 to 3 of
    ao_expo_pw_ord_transp are the plane wave part, component 4 its
    squared norm; ao_expo_phase_ord_transp uses the same layout
    for the phase and the total phase.

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`ao_coef_norm_cgtos_ord`
       * :c:data:`ao_num`
       * :c:data:`ao_prim_num_max`

    Needed by:

    .. hlist::
       :columns: 3

       * :c:data:`ao_deriv2_cgtos_x`
       * :c:data:`ao_integrals_n_e_cgtos`
       * :c:data:`ao_overlap_cgtos`
       * :c:data:`ao_two_e_integral_schwartz_cgtos`
       * :c:data:`cholesky_ao_num`
       * :c:data:`use_pw`

 
.. c:var:: int ao_first_of_shell


    File : :file:`ao_basis/aos.irp.f`

    .. code:: fortran

        integer, allocatable	:: ao_first_of_shell	(shell_num)


    Index of the shell to which the AO corresponds

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`shell_ang_mom`
       * :c:data:`shell_num`

    Needed by:

    .. hlist::
       :columns: 3

       * :c:data:`libcint_atm`
       * :c:data:`libcint_available`
       * :c:data:`libcint_scale`
       * :c:data:`pg_shell_target`

 
.. c:var:: int ao_l


    File : :file:`ao_basis/aos.irp.f`

    .. code:: fortran

        integer, allocatable	:: ao_l	(ao_num)
        integer	:: ao_l_max	
        character*(128), allocatable	:: ao_l_char	(ao_num)


    :math:`l` value of the |AO|: :math`a+b+c` in :math:`x^a y^b z^c`

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`ao_num`
       * :c:data:`ao_power`
       * :c:data:`l_to_character`

    Needed by:

    .. hlist::
       :columns: 3

       * :c:data:`ao_cart_to_sphe_coef`
       * :c:data:`ao_l_char_space`
       * :c:data:`libcint_available`
       * :c:data:`nucl_list_shell_aos`

 
.. c:var:: char ao_l_char


    File : :file:`ao_basis/aos.irp.f`

    .. code:: fortran

        integer, allocatable	:: ao_l	(ao_num)
        integer	:: ao_l_max	
        character*(128), allocatable	:: ao_l_char	(ao_num)


    :math:`l` value of the |AO|: :math`a+b+c` in :math:`x^a y^b z^c`

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`ao_num`
       * :c:data:`ao_power`
       * :c:data:`l_to_character`

    Needed by:

    .. hlist::
       :columns: 3

       * :c:data:`ao_cart_to_sphe_coef`
       * :c:data:`ao_l_char_space`
       * :c:data:`libcint_available`
       * :c:data:`nucl_list_shell_aos`

 
.. c:var:: char ao_l_char_space


    File : :file:`ao_basis/aos.irp.f`

    .. code:: fortran

        character*(4), allocatable	:: ao_l_char_space	(ao_num)


    Converts an l value to a string

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`ao_l`
       * :c:data:`ao_num`
       * :c:data:`ao_power`


 
.. c:var:: int ao_l_max


    File : :file:`ao_basis/aos.irp.f`

    .. code:: fortran

        integer, allocatable	:: ao_l	(ao_num)
        integer	:: ao_l_max	
        character*(128), allocatable	:: ao_l_char	(ao_num)


    :math:`l` value of the |AO|: :math`a+b+c` in :math:`x^a y^b z^c`

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`ao_num`
       * :c:data:`ao_power`
       * :c:data:`l_to_character`

    Needed by:

    .. hlist::
       :columns: 3

       * :c:data:`ao_cart_to_sphe_coef`
       * :c:data:`ao_l_char_space`
       * :c:data:`libcint_available`
       * :c:data:`nucl_list_shell_aos`

 
.. c:var:: int ao_power_ordered_transp_per_nucl


    File : :file:`ao_basis/aos_transp.irp.f`

    .. code:: fortran

        integer, allocatable	:: ao_power_ordered_transp_per_nucl	(3,N_AOs_max,nucl_num)


    Powers of x, y and z of the |AO|s, organized by atom.
    Index (l,j,i) is the power of the l-th coordinate
    (l = 1, 2, 3 for x, y, z) of the j-th |AO| of atom i, i.e.
    ao_power(k,l) with k the global index of the |AO| (see
    :c:data:`Nucl_Aos_transposed`).
    Only j = 1 to :c:data:`Nucl_N_Aos`(i) is set.

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`ao_power`
       * :c:data:`nucl_aos_transposed`
       * :c:data:`nucl_n_aos`
       * :c:data:`nucl_num`

    Needed by:

    .. hlist::
       :columns: 3

       * :c:data:`aos_grad_in_r_array`
       * :c:data:`aos_grad_in_r_array_extra`
       * :c:data:`aos_in_r_array`
       * :c:data:`aos_in_r_array_extra`
       * :c:data:`aos_lapl_in_r_array`

 
.. c:var:: int ao_prim_num_max


    File : :file:`ao_basis/aos.irp.f`

    .. code:: fortran

        integer	:: ao_prim_num_max	


    Max number of primitives.

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`ao_prim_num`

    Needed by:

    .. hlist::
       :columns: 3

       * :c:data:`ao_coef`
       * :c:data:`ao_coef_cgtos_norm_ord_transp`
       * :c:data:`ao_coef_norm_cgtos`
       * :c:data:`ao_coef_norm_cgtos_ord`
       * :c:data:`ao_coef_normalized`
       * :c:data:`ao_coef_normalized_ordered`
       * :c:data:`ao_coef_normalized_ordered_transp`
       * :c:data:`ao_coef_normalized_ordered_transp_per_nucl`
       * :c:data:`ao_expo`
       * :c:data:`ao_expo_cgtos_ord_transp`
       * :c:data:`ao_expo_im`
       * :c:data:`ao_expo_ordered_transp`
       * :c:data:`ao_expo_ordered_transp_per_nucl`
       * :c:data:`ao_expo_phase`
       * :c:data:`ao_expo_pw`
       * :c:data:`libcint_available`
       * :c:data:`pg_shell_target`
       * :c:data:`use_pw`

 
.. c:var:: int ao_shell


    File : :file:`ao_basis/aos.irp.f`

    .. code:: fortran

        integer, allocatable	:: ao_shell	(ao_num)


    Index of the shell to which the AO corresponds

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`ao_num`
       * :c:data:`shell_ang_mom`
       * :c:data:`shell_num`

    Needed by:

    .. hlist::
       :columns: 3

       * :c:data:`ao_coef_norm_cgtos`
       * :c:data:`ao_coef_normalized`
       * :c:data:`libcint_scale`

 
.. c:var:: double ao_sphe_coef_normalization_factor


    File : :file:`ao_basis/aos.irp.f`

    .. code:: fortran

        double precision, allocatable	:: ao_sphe_coef_normalization_factor	(ao_sphe_num)


    Normalization factor in spherical AO basis

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`ao_sphe_num`


 
.. c:var:: int ao_sphe_num


    File : :file:`ao_basis/aos.irp.f`

    .. code:: fortran

        integer	:: ao_sphe_num	


    Number of spherical AOs

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`ao_cartesian`
       * :c:data:`ao_num`
       * :c:data:`shell_ang_mom`
       * :c:data:`shell_num`

    Needed by:

    .. hlist::
       :columns: 3

       * :c:data:`ao_cart_to_sphe_coef`
       * :c:data:`ao_cart_to_sphe_coef_transp`
       * :c:data:`ao_cart_to_sphe_inv`
       * :c:data:`ao_cart_to_sphe_overlap`
       * :c:data:`ao_cart_to_sphe_overlap_inv`
       * :c:data:`ao_ortho_canonical_coef`
       * :c:data:`ao_sphe_coef_normalization_factor`
       * :c:data:`ao_sphe_integrals_n_e`
       * :c:data:`ao_sphe_kinetic_integrals`
       * :c:data:`ao_sphe_one_e_integrals`
       * :c:data:`ao_sphe_one_e_integrals_from_mo`
       * :c:data:`ao_sphe_overlap`
       * :c:data:`ao_sphe_pseudo_integrals`
       * :c:data:`ao_sphe_pseudo_integrals_local`
       * :c:data:`ao_sphe_pseudo_integrals_non_local`
       * :c:data:`ao_sphe_shell`
       * :c:data:`mo_sphe_coef`
       * :c:data:`s_mo_sphe_coef`

 
.. c:var:: int ao_sphe_shell


    File : :file:`ao_basis/aos.irp.f`

    .. code:: fortran

        integer, allocatable	:: ao_sphe_shell	(ao_sphe_num)


    Index of the shell to which the AO corresponds

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`ao_sphe_num`
       * :c:data:`shell_ang_mom`
       * :c:data:`shell_num`


 
.. c:var:: double cart_to_sphe_0


    File : :file:`ao_basis/spherical_to_cartesian.irp.f`

    .. code:: fortran

        double precision, allocatable	:: cart_to_sphe_0	(1,1)
        double precision, allocatable	:: cart_to_sphe_norm_0	(1)


    Spherical -> Cartesian Transformation matrix for l=0


 
.. c:var:: double cart_to_sphe_1


    File : :file:`ao_basis/spherical_to_cartesian.irp.f`

    .. code:: fortran

        double precision, allocatable	:: cart_to_sphe_1	(3,3)
        double precision, allocatable	:: cart_to_sphe_norm_1	(3)


    Spherical -> Cartesian Transformation matrix for l=1

    Needed by:

    .. hlist::
       :columns: 3

       * :c:data:`ao_cart_to_sphe_coef`

 
.. c:var:: double cart_to_sphe_2


    File : :file:`ao_basis/spherical_to_cartesian.irp.f`

    .. code:: fortran

        double precision, allocatable	:: cart_to_sphe_2	(6,5)
        double precision, allocatable	:: cart_to_sphe_norm_2	(6)


    Spherical -> Cartesian Transformation matrix for l=2

    Needed by:

    .. hlist::
       :columns: 3

       * :c:data:`ao_cart_to_sphe_coef`

 
.. c:var:: double cart_to_sphe_3


    File : :file:`ao_basis/spherical_to_cartesian.irp.f`

    .. code:: fortran

        double precision, allocatable	:: cart_to_sphe_3	(10,7)
        double precision, allocatable	:: cart_to_sphe_norm_3	(10)


    Spherical -> Cartesian Transformation matrix for l=3

    Needed by:

    .. hlist::
       :columns: 3

       * :c:data:`ao_cart_to_sphe_coef`

 
.. c:var:: double cart_to_sphe_4


    File : :file:`ao_basis/spherical_to_cartesian.irp.f`

    .. code:: fortran

        double precision, allocatable	:: cart_to_sphe_4	(15,9)
        double precision, allocatable	:: cart_to_sphe_norm_4	(15)


    Spherical -> Cartesian Transformation matrix for l=4

    Needed by:

    .. hlist::
       :columns: 3

       * :c:data:`ao_cart_to_sphe_coef`

 
.. c:var:: double cart_to_sphe_5


    File : :file:`ao_basis/spherical_to_cartesian.irp.f`

    .. code:: fortran

        double precision, allocatable	:: cart_to_sphe_5	(21,11)
        double precision, allocatable	:: cart_to_sphe_norm_5	(21)


    Spherical -> Cartesian Transformation matrix for l=5

    Needed by:

    .. hlist::
       :columns: 3

       * :c:data:`ao_cart_to_sphe_coef`

 
.. c:var:: double cart_to_sphe_6


    File : :file:`ao_basis/spherical_to_cartesian.irp.f`

    .. code:: fortran

        double precision, allocatable	:: cart_to_sphe_6	(28,13)
        double precision, allocatable	:: cart_to_sphe_norm_6	(28)


    Spherical -> Cartesian Transformation matrix for l=6

    Needed by:

    .. hlist::
       :columns: 3

       * :c:data:`ao_cart_to_sphe_coef`

 
.. c:var:: double cart_to_sphe_7


    File : :file:`ao_basis/spherical_to_cartesian.irp.f`

    .. code:: fortran

        double precision, allocatable	:: cart_to_sphe_7	(36,15)
        double precision, allocatable	:: cart_to_sphe_norm_7	(36)


    Spherical -> Cartesian Transformation matrix for l=7

    Needed by:

    .. hlist::
       :columns: 3

       * :c:data:`ao_cart_to_sphe_coef`

 
.. c:var:: double cart_to_sphe_8


    File : :file:`ao_basis/spherical_to_cartesian.irp.f`

    .. code:: fortran

        double precision, allocatable	:: cart_to_sphe_8	(45,17)
        double precision, allocatable	:: cart_to_sphe_norm_8	(45)


    Spherical -> Cartesian Transformation matrix for l=8

    Needed by:

    .. hlist::
       :columns: 3

       * :c:data:`ao_cart_to_sphe_coef`

 
.. c:var:: double cart_to_sphe_9


    File : :file:`ao_basis/spherical_to_cartesian.irp.f`

    .. code:: fortran

        double precision, allocatable	:: cart_to_sphe_9	(55,19)
        double precision, allocatable	:: cart_to_sphe_norm_9	(55)


    Spherical -> Cartesian Transformation matrix for l=9

    Needed by:

    .. hlist::
       :columns: 3

       * :c:data:`ao_cart_to_sphe_coef`

 
.. c:var:: double cart_to_sphe_norm_0


    File : :file:`ao_basis/spherical_to_cartesian.irp.f`

    .. code:: fortran

        double precision, allocatable	:: cart_to_sphe_0	(1,1)
        double precision, allocatable	:: cart_to_sphe_norm_0	(1)


    Spherical -> Cartesian Transformation matrix for l=0


 
.. c:var:: double cart_to_sphe_norm_1


    File : :file:`ao_basis/spherical_to_cartesian.irp.f`

    .. code:: fortran

        double precision, allocatable	:: cart_to_sphe_1	(3,3)
        double precision, allocatable	:: cart_to_sphe_norm_1	(3)


    Spherical -> Cartesian Transformation matrix for l=1

    Needed by:

    .. hlist::
       :columns: 3

       * :c:data:`ao_cart_to_sphe_coef`

 
.. c:var:: double cart_to_sphe_norm_2


    File : :file:`ao_basis/spherical_to_cartesian.irp.f`

    .. code:: fortran

        double precision, allocatable	:: cart_to_sphe_2	(6,5)
        double precision, allocatable	:: cart_to_sphe_norm_2	(6)


    Spherical -> Cartesian Transformation matrix for l=2

    Needed by:

    .. hlist::
       :columns: 3

       * :c:data:`ao_cart_to_sphe_coef`

 
.. c:var:: double cart_to_sphe_norm_3


    File : :file:`ao_basis/spherical_to_cartesian.irp.f`

    .. code:: fortran

        double precision, allocatable	:: cart_to_sphe_3	(10,7)
        double precision, allocatable	:: cart_to_sphe_norm_3	(10)


    Spherical -> Cartesian Transformation matrix for l=3

    Needed by:

    .. hlist::
       :columns: 3

       * :c:data:`ao_cart_to_sphe_coef`

 
.. c:var:: double cart_to_sphe_norm_4


    File : :file:`ao_basis/spherical_to_cartesian.irp.f`

    .. code:: fortran

        double precision, allocatable	:: cart_to_sphe_4	(15,9)
        double precision, allocatable	:: cart_to_sphe_norm_4	(15)


    Spherical -> Cartesian Transformation matrix for l=4

    Needed by:

    .. hlist::
       :columns: 3

       * :c:data:`ao_cart_to_sphe_coef`

 
.. c:var:: double cart_to_sphe_norm_5


    File : :file:`ao_basis/spherical_to_cartesian.irp.f`

    .. code:: fortran

        double precision, allocatable	:: cart_to_sphe_5	(21,11)
        double precision, allocatable	:: cart_to_sphe_norm_5	(21)


    Spherical -> Cartesian Transformation matrix for l=5

    Needed by:

    .. hlist::
       :columns: 3

       * :c:data:`ao_cart_to_sphe_coef`

 
.. c:var:: double cart_to_sphe_norm_6


    File : :file:`ao_basis/spherical_to_cartesian.irp.f`

    .. code:: fortran

        double precision, allocatable	:: cart_to_sphe_6	(28,13)
        double precision, allocatable	:: cart_to_sphe_norm_6	(28)


    Spherical -> Cartesian Transformation matrix for l=6

    Needed by:

    .. hlist::
       :columns: 3

       * :c:data:`ao_cart_to_sphe_coef`

 
.. c:var:: double cart_to_sphe_norm_7


    File : :file:`ao_basis/spherical_to_cartesian.irp.f`

    .. code:: fortran

        double precision, allocatable	:: cart_to_sphe_7	(36,15)
        double precision, allocatable	:: cart_to_sphe_norm_7	(36)


    Spherical -> Cartesian Transformation matrix for l=7

    Needed by:

    .. hlist::
       :columns: 3

       * :c:data:`ao_cart_to_sphe_coef`

 
.. c:var:: double cart_to_sphe_norm_8


    File : :file:`ao_basis/spherical_to_cartesian.irp.f`

    .. code:: fortran

        double precision, allocatable	:: cart_to_sphe_8	(45,17)
        double precision, allocatable	:: cart_to_sphe_norm_8	(45)


    Spherical -> Cartesian Transformation matrix for l=8

    Needed by:

    .. hlist::
       :columns: 3

       * :c:data:`ao_cart_to_sphe_coef`

 
.. c:var:: double cart_to_sphe_norm_9


    File : :file:`ao_basis/spherical_to_cartesian.irp.f`

    .. code:: fortran

        double precision, allocatable	:: cart_to_sphe_9	(55,19)
        double precision, allocatable	:: cart_to_sphe_norm_9	(55)


    Spherical -> Cartesian Transformation matrix for l=9

    Needed by:

    .. hlist::
       :columns: 3

       * :c:data:`ao_cart_to_sphe_coef`

 
.. c:var:: char l_to_character


    File : :file:`ao_basis/aos.irp.f`

    .. code:: fortran

        character*(128), allocatable	:: l_to_character	(0:7)


    Character corresponding to the "l" value of an |AO|

    Needed by:

    .. hlist::
       :columns: 3

       * :c:data:`ao_l`

 
.. c:var:: int n_aos_max


    File : :file:`ao_basis/aos.irp.f`

    .. code:: fortran

        integer, allocatable	:: nucl_n_aos	(nucl_num)
        integer	:: n_aos_max	


    Number of |AOs| per atom

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`ao_nucl`
       * :c:data:`ao_num`
       * :c:data:`nucl_num`

    Needed by:

    .. hlist::
       :columns: 3

       * :c:data:`ao_coef_normalized_ordered_transp_per_nucl`
       * :c:data:`ao_expo_ordered_transp_per_nucl`
       * :c:data:`ao_power_ordered_transp_per_nucl`
       * :c:data:`aos_grad_in_r_array`
       * :c:data:`aos_grad_in_r_array_extra`
       * :c:data:`aos_in_r_array`
       * :c:data:`aos_in_r_array_extra`
       * :c:data:`aos_lapl_in_r_array`
       * :c:data:`nucl_aos`
       * :c:data:`nucl_aos_transposed`
       * :c:data:`nucl_list_shell_aos`

 
.. c:var:: int n_pt_max_i_x


    File : :file:`ao_basis/dimensions_integrals.irp.f`

    .. code:: fortran

        integer	:: n_pt_max_integrals	
        integer	:: n_pt_max_i_x	


    Number of points used in the numerical integrations.

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`ao_power`

    Needed by:

    .. hlist::
       :columns: 3

       * :c:data:`ao_integrals_n_e`
       * :c:data:`ao_integrals_n_e_cgtos`
       * :c:data:`ao_integrals_n_e_per_atom`
       * :c:data:`ao_integrals_pt_chrg`
       * :c:data:`ao_two_e_integral_erf_schwartz`
       * :c:data:`ao_two_e_integral_schwartz_cgtos`
       * :c:data:`ao_two_e_integrals_erf_in_map`
       * :c:data:`cholesky_ao_num`
       * :c:data:`gauleg_t2`

 
.. c:var:: int n_pt_max_integrals


    File : :file:`ao_basis/dimensions_integrals.irp.f`

    .. code:: fortran

        integer	:: n_pt_max_integrals	
        integer	:: n_pt_max_i_x	


    Number of points used in the numerical integrations.

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`ao_power`

    Needed by:

    .. hlist::
       :columns: 3

       * :c:data:`ao_integrals_n_e`
       * :c:data:`ao_integrals_n_e_cgtos`
       * :c:data:`ao_integrals_n_e_per_atom`
       * :c:data:`ao_integrals_pt_chrg`
       * :c:data:`ao_two_e_integral_erf_schwartz`
       * :c:data:`ao_two_e_integral_schwartz_cgtos`
       * :c:data:`ao_two_e_integrals_erf_in_map`
       * :c:data:`cholesky_ao_num`
       * :c:data:`gauleg_t2`

 
.. c:var:: int nucl_aos


    File : :file:`ao_basis/aos.irp.f`

    .. code:: fortran

        integer, allocatable	:: nucl_aos	(nucl_num,N_AOs_max)


    List of |AOs| centered on each atom

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`ao_nucl`
       * :c:data:`ao_num`
       * :c:data:`nucl_n_aos`
       * :c:data:`nucl_num`

    Needed by:

    .. hlist::
       :columns: 3

       * :c:data:`nucl_list_shell_aos`

 
.. c:var:: int nucl_aos_transposed


    File : :file:`ao_basis/aos_transp.irp.f`

    .. code:: fortran

        integer, allocatable	:: nucl_aos_transposed	(N_AOs_max,nucl_num)


    List of AOs attached on each atom

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`ao_nucl`
       * :c:data:`ao_num`
       * :c:data:`nucl_n_aos`
       * :c:data:`nucl_num`

    Needed by:

    .. hlist::
       :columns: 3

       * :c:data:`ao_coef_normalized_ordered_transp_per_nucl`
       * :c:data:`ao_expo_ordered_transp_per_nucl`
       * :c:data:`ao_power_ordered_transp_per_nucl`
       * :c:data:`aos_grad_in_r_array`
       * :c:data:`aos_grad_in_r_array_extra`
       * :c:data:`aos_in_r_array`
       * :c:data:`aos_in_r_array_extra`
       * :c:data:`aos_lapl_in_r_array`

 
.. c:var:: int nucl_list_shell_aos


    File : :file:`ao_basis/aos.irp.f`

    .. code:: fortran

        integer, allocatable	:: nucl_list_shell_aos	(nucl_num,N_AOs_max)
        integer, allocatable	:: nucl_num_shell_aos	(nucl_num)


    Index of the shell type |AOs| and of the corresponding |AOs|
    By convention, for p,d,f and g |AOs|, we take the index
    of the |AO| with the the corresponding power in the x axis

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`ao_l`
       * :c:data:`ao_power`
       * :c:data:`nucl_aos`
       * :c:data:`nucl_n_aos`
       * :c:data:`nucl_num`


 
.. c:var:: int nucl_n_aos


    File : :file:`ao_basis/aos.irp.f`

    .. code:: fortran

        integer, allocatable	:: nucl_n_aos	(nucl_num)
        integer	:: n_aos_max	


    Number of |AOs| per atom

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`ao_nucl`
       * :c:data:`ao_num`
       * :c:data:`nucl_num`

    Needed by:

    .. hlist::
       :columns: 3

       * :c:data:`ao_coef_normalized_ordered_transp_per_nucl`
       * :c:data:`ao_expo_ordered_transp_per_nucl`
       * :c:data:`ao_power_ordered_transp_per_nucl`
       * :c:data:`aos_grad_in_r_array`
       * :c:data:`aos_grad_in_r_array_extra`
       * :c:data:`aos_in_r_array`
       * :c:data:`aos_in_r_array_extra`
       * :c:data:`aos_lapl_in_r_array`
       * :c:data:`nucl_aos`
       * :c:data:`nucl_aos_transposed`
       * :c:data:`nucl_list_shell_aos`

 
.. c:var:: int nucl_num_shell_aos


    File : :file:`ao_basis/aos.irp.f`

    .. code:: fortran

        integer, allocatable	:: nucl_list_shell_aos	(nucl_num,N_AOs_max)
        integer, allocatable	:: nucl_num_shell_aos	(nucl_num)


    Index of the shell type |AOs| and of the corresponding |AOs|
    By convention, for p,d,f and g |AOs|, we take the index
    of the |AO| with the the corresponding power in the x axis

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`ao_l`
       * :c:data:`ao_power`
       * :c:data:`nucl_aos`
       * :c:data:`nucl_n_aos`
       * :c:data:`nucl_num`


 
.. c:var:: bool use_cgtos


    File : :file:`ao_basis/cgtos.irp.f`

    .. code:: fortran

        logical	:: use_cgtos	


    If true, use cgtos for AO integrals

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`ezfio_filename`
       * :c:data:`mpi_master`

    Needed by:

    .. hlist::
       :columns: 3

       * :c:data:`ao_deriv2_x`
       * :c:data:`ao_dipole_x`
       * :c:data:`ao_integrals_n_e`
       * :c:data:`ao_overlap_qp2`
       * :c:data:`ao_pseudo_integrals`
       * :c:data:`ao_spread_x`
       * :c:data:`ao_two_e_integral_erf_schwartz`
       * :c:data:`ao_two_e_integral_schwartz`
       * :c:data:`ao_two_e_integrals_erf_in_map`
       * :c:data:`ao_two_e_integrals_in_map`
       * :c:data:`aos_grad_in_r_array`
       * :c:data:`aos_grad_in_r_array_extra`
       * :c:data:`aos_in_r_array`
       * :c:data:`aos_in_r_array_extra`
       * :c:data:`aos_lapl_in_r_array`
       * :c:data:`cholesky_ao_num`
       * :c:data:`libcint_available`

 
.. c:var:: bool use_libcint


    File : :file:`ao_basis/libcint.irp.f`

    .. code:: fortran

        logical	:: use_libcint	


    If true, compute the AO integrals with libcint.
    
    The request is only a preference: it is ignored when the basis or the
    Hamiltonian cannot be represented in libcint, see
    :c:data:`use_libcint_effective`.

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`ezfio_filename`
       * :c:data:`mpi_master`

    Needed by:

    .. hlist::
       :columns: 3

       * :c:data:`libcint_nuc_available`
       * :c:data:`use_libcint_effective`

 
.. c:var:: bool use_pw


    File : :file:`ao_basis/aos.irp.f`

    .. code:: fortran

        logical	:: use_pw	


    Flag set when the basis contains a plane wave part: the input
    defines ao_expo_pw and at least one plane wave vector is
    nonzero. The test checks component 4 of
    ao_expo_pw_ord_transp, the squared norm of the plane wave
    vector, against 1d-15.

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`ao_expo_cgtos_ord_transp`
       * :c:data:`ao_expo_cgtos_ord_transp`
       * :c:data:`ao_num`
       * :c:data:`ao_prim_num_max`

    Needed by:

    .. hlist::
       :columns: 3

       * :c:data:`ao_integrals_n_e_cgtos`
       * :c:data:`ao_two_e_integral_schwartz_cgtos`
       * :c:data:`cholesky_ao_num`

 
 
Subroutines / functions 
----------------------- 
 
.. c:function:: void ao_power_index(void)


    File : :file:`ao_basis/aos.irp.f`

    .. code:: fortran

        integer function ao_power_index(nx,ny,nz)


    Unique index given to a triplet of powers:
    
    :math:`\frac{1}{2} (l-n_x) (l-n_x+1) + n_z + 1`

 
.. c:function:: void ao_value(void)


    File : :file:`ao_basis/aos_in_r.irp.f`

    .. code:: fortran

        double precision function ao_value(i, r)


    Returns the value of the i-th ao at point $\textbf{r}$

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`ao_coef_normalized_ordered_transp`
       * :c:data:`ao_expo_ordered_transp`
       * :c:data:`ao_nucl`
       * :c:data:`ao_power`
       * :c:data:`ao_prim_num`
       * :c:data:`nucl_coord`
       * :c:data:`use_cgtos`

    Calls:

    .. hlist::
       :columns: 3

       * :c:func:`cgtos_not_implemented`

 
.. c:function:: void cgtos_not_implemented(void)


    File : :file:`ao_basis/cgtos.irp.f`

    .. code:: fortran

        subroutine cgtos_not_implemented(feature)


    Stops if use_cgtos is set: feature is computed with the real-Gaussian code
    (real parts of the exponents only, real normalization), which would silently
    give wrong results for cGTO AOs.

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`use_cgtos`

    Called by:

    .. hlist::
       :columns: 3

       * :c:data:`ao_dipole_x`
       * :c:data:`ao_integrals_n_e`
       * :c:data:`ao_pseudo_integrals`
       * :c:data:`ao_spread_x`
       * :c:func:`ao_two_e_integral`
       * :c:func:`ao_two_e_integral_erf`
       * :c:func:`ao_value`
       * :c:func:`give_all_aos_and_grad_and_lapl_at_r`
       * :c:func:`give_all_aos_and_grad_at_r`
       * :c:func:`give_all_aos_at_r`

 
.. c:function:: void give_all_aos_and_grad_and_lapl_at_r(void)


    File : :file:`ao_basis/aos_in_r.irp.f`

    .. code:: fortran

        subroutine give_all_aos_and_grad_and_lapl_at_r(r, aos_array, aos_grad_array, aos_lapl_array)


    
    input  : r(1) ==> r(1) = x, r(2) = y, r(3) = z
    
    output :
    
    * aos_array(i) = ao(i) evaluated at $\textbf{r}$
    * aos_grad_array(1,i) = $\nabla_x$ of the ao(i) evaluated at $\textbf{r}$
    

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`ao_coef_normalized_ordered_transp_per_nucl`
       * :c:data:`ao_expo_ordered_transp_per_nucl`
       * :c:data:`ao_num`
       * :c:data:`ao_power_ordered_transp_per_nucl`
       * :c:data:`ao_prim_num`
       * :c:data:`nucl_aos_transposed`
       * :c:data:`nucl_coord`
       * :c:data:`nucl_n_aos`
       * :c:data:`nucl_num`
       * :c:data:`use_cgtos`

    Called by:

    .. hlist::
       :columns: 3

       * :c:data:`aos_lapl_in_r_array`
       * :c:func:`density_and_grad_lapl_alpha_beta_and_all_aos_and_grad_aos_at_r`
       * :c:func:`give_all_mos_and_grad_and_lapl_at_r`

    Calls:

    .. hlist::
       :columns: 3

       * :c:func:`cgtos_not_implemented`

 
.. c:function:: void give_all_aos_and_grad_at_r(void)


    File : :file:`ao_basis/aos_in_r.irp.f`

    .. code:: fortran

        subroutine give_all_aos_and_grad_at_r(r, aos_array, aos_grad_array)


    
    input : r(1) ==> r(1) = x, r(2) = y, r(3) = z
    
    output :
    
    * aos_array(i) = ao(i) evaluated at ro
    * aos_grad_array(1,i) = gradient X of the ao(i) evaluated at $\textbf{r}$
    

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`ao_coef_normalized_ordered_transp_per_nucl`
       * :c:data:`ao_expo_ordered_transp_per_nucl`
       * :c:data:`ao_num`
       * :c:data:`ao_power_ordered_transp_per_nucl`
       * :c:data:`ao_prim_num`
       * :c:data:`nucl_aos_transposed`
       * :c:data:`nucl_coord`
       * :c:data:`nucl_n_aos`
       * :c:data:`nucl_num`
       * :c:data:`use_cgtos`

    Called by:

    .. hlist::
       :columns: 3

       * :c:data:`aos_grad_in_r_array`
       * :c:data:`aos_grad_in_r_array_extra`
       * :c:func:`dens_grad_a_b_no_core_and_aos_grad_aos_at_r`
       * :c:func:`density_and_grad_alpha_beta`
       * :c:func:`density_and_grad_alpha_beta_and_all_aos_and_grad_aos_at_r`
       * :c:func:`give_all_mos_and_grad_at_r`

    Calls:

    .. hlist::
       :columns: 3

       * :c:func:`cgtos_not_implemented`

 
.. c:function:: void give_all_aos_at_r(void)


    File : :file:`ao_basis/aos_in_r.irp.f`

    .. code:: fortran

        subroutine give_all_aos_at_r(r, tmp_array)


    
    input  : r == r(1) = x and so on
    
    output : tmp_array(i) = aos(i) evaluated in $\textbf{r}$
    

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`ao_coef_normalized_ordered_transp_per_nucl`
       * :c:data:`ao_expo_ordered_transp_per_nucl`
       * :c:data:`ao_num`
       * :c:data:`ao_power_ordered_transp_per_nucl`
       * :c:data:`ao_prim_num`
       * :c:data:`nucl_aos_transposed`
       * :c:data:`nucl_coord`
       * :c:data:`nucl_n_aos`
       * :c:data:`nucl_num`
       * :c:data:`use_cgtos`

    Called by:

    .. hlist::
       :columns: 3

       * :c:data:`aos_in_r_array`
       * :c:data:`aos_in_r_array_extra`
       * :c:func:`dm_dft_alpha_beta_and_all_aos_at_r`
       * :c:func:`dm_dft_alpha_beta_at_r`
       * :c:func:`dm_dft_alpha_beta_no_core_at_r`
       * :c:func:`give_all_mos_at_r`

    Calls:

    .. hlist::
       :columns: 3

       * :c:func:`cgtos_not_implemented`

 
.. c:function:: void primitive_value(void)


    File : :file:`ao_basis/aos_in_r.irp.f`

    .. code:: fortran

        double precision function primitive_value(i, j, r)


    Returns the value of the j-th primitive of the i-th |AO| at point $\textbf{r}
    **without the coefficient**

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`ao_expo_ordered_transp`
       * :c:data:`ao_nucl`
       * :c:data:`ao_power`
       * :c:data:`nucl_coord`

