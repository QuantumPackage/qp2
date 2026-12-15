.. _module_ao_one_e_ints: 
 
.. program:: ao_one_e_ints 
 
.. default-role:: option 
 
==================
ao_one_e_ints
==================

All the one-electron integrals in the |AO| basis.

The most important providers for usual quantum-chemistry calculations
are:

* :c:data:`ao_overlap`, the overlap matrix, with the
  :c:data:`s_inv` and :c:data:`s_half_inv` factors used to
  orthonormalize the |AOs|
* :c:data:`ao_kinetic_integrals`: the kinetic operator integrals
* :c:data:`ao_integrals_n_e`: the nuclear-electron integrals
* :c:data:`ao_one_e_integrals`: the core Hamiltonian integrals
* :c:data:`ao_pseudo_integrals`, with the local and non local parts
  :c:data:`ao_pseudo_integrals_local` and
  :c:data:`ao_pseudo_integrals_non_local`

The other files of the module provide the conversion between the
Cartesian and the spherical harmonic |AOs| (`ao_spherical.irp.f`),
the integrals of the position operator, dipole moments and spreads
(`spread_dipole_ao.irp.f`), the integrals with point charges
(`pot_pt_charges.irp.f`), the on-the-fly evaluation of the
integrals with the CGCOS scheme (`aos_cgtos.irp.f`,
`one_e_kin_integrals_cgtos.irp.f`,
`one_e_coul_integrals_cgtos.irp.f`), and the reading and writing of
the integrals in the |EZFIO| database
(`read_ao_integrals_*`, `write_ao_integrals_*`).
 
 
 
EZFIO parameters 
---------------- 
 
.. option:: ao_integrals_n_e
 
    Nucleus-electron integrals in |AO| basis set
 
 
.. option:: ao_integrals_n_e_imag
 
    Imaginary part of the nucleus-electron integrals in |AO| basis set
 
 
.. option:: io_ao_integrals_n_e
 
    Read/Write |AO| nucleus-electron attraction integrals from/to disk [ Write | Read | None ]
 
    Default: None
 
.. option:: ao_integrals_kinetic
 
    Kinetic energy integrals in |AO| basis set
 
 
.. option:: ao_integrals_kinetic_imag
 
    Imaginary part of the kinetic energy integrals in |AO| basis set
 
 
.. option:: io_ao_integrals_kinetic
 
    Read/Write |AO| kinetic integrals from/to disk [ Write | Read | None ]
 
    Default: None
 
.. option:: ao_integrals_pseudo
 
    Pseudopotential integrals in |AO| basis set
 
 
.. option:: ao_integrals_pseudo_imag
 
    Imaginary part of the pseudopotential integrals in |AO| basis set
 
 
.. option:: io_ao_integrals_pseudo
 
    Read/Write |AO| pseudopotential integrals from/to disk [ Write | Read | None ]
 
    Default: None
 
.. option:: ao_integrals_overlap
 
    Overlap integrals in |AO| basis set
 
 
.. option:: ao_integrals_overlap_imag
 
    Imaginary part of the overlap integrals in |AO| basis set
 
 
.. option:: io_ao_integrals_overlap
 
    Read/Write |AO| overlap integrals from/to disk [ Write | Read | None ]
 
    Default: None
 
.. option:: ao_one_e_integrals
 
    Combined integrals in |AO| basis set
 
 
.. option:: ao_one_e_integrals_imag
 
    Imaginary part of the combined integrals in |AO| basis set
 
 
.. option:: io_ao_one_e_integrals
 
    Read/Write |AO| one-electron integrals from/to disk [ Write | Read | None ]
 
    Default: None
 
.. option:: lin_dep_cutoff
 
    Remove linear dependencies when the eigenvalues of the overlap matrix are below this value
 
    Default: 1.e-7
 
.. option:: ao_one_e_integrals_threshold
 
    If | (p|q) | < `ao_one_e_integrals_threshold` then (p|q) is zero
 
    Default: 1.e-15
 
 
Programs 
-------- 
 
 * :ref:`test_ecp` 
 * :ref:`test_ecp_kernel` 
 
Providers 
--------- 
 
.. c:var:: double ao_cart_to_sphe_coef_transp


    File : :file:`ao_spherical.irp.f`

    .. code:: fortran

        double precision, allocatable	:: ao_cart_to_sphe_coef_transp	(ao_sphe_num,ao_num)


    Transpose of :c:data:`ao_cart_to_sphe_coef`

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`ao_cart_to_sphe_coef`
       * :c:data:`ao_num`
       * :c:data:`ao_sphe_num`


 
.. c:var:: double ao_cart_to_sphe_inv


    File : :file:`ao_ortho_canonical.irp.f`

    .. code:: fortran

        double precision, allocatable	:: ao_cart_to_sphe_inv	(ao_sphe_num,ao_num)


    Inverse of :c:data:`ao_cart_to_sphe_coef`

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`ao_cart_to_sphe_coef`
       * :c:data:`ao_num`
       * :c:data:`ao_sphe_num`

    Needed by:

    .. hlist::
       :columns: 3

       * :c:data:`ao_sphe_integrals_n_e`
       * :c:data:`ao_sphe_kinetic_integrals`
       * :c:data:`ao_sphe_overlap`
       * :c:data:`ao_sphe_pseudo_integrals_local`
       * :c:data:`ao_sphe_pseudo_integrals_non_local`

 
.. c:var:: double ao_cart_to_sphe_overlap


    File : :file:`ao_spherical.irp.f`

    .. code:: fortran

        double precision, allocatable	:: ao_cart_to_sphe_overlap	(ao_sphe_num,ao_sphe_num)


    |AO| overlap matrix in the spherical basis set obtained as
    
    :math:`(B^{sc})^T.S^c.B^{sc}`
    
    where :math:`S^c` is the overlap matrix in the cartesian AO basis

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`ao_cart_to_sphe_coef`
       * :c:data:`ao_num`
       * :c:data:`ao_overlap`
       * :c:data:`ao_sphe_num`

    Needed by:

    .. hlist::
       :columns: 3

       * :c:data:`ao_cart_to_sphe_overlap_inv`
       * :c:data:`ao_ortho_canonical_coef`

 
.. c:var:: double ao_cart_to_sphe_overlap_inv


    File : :file:`ao_spherical.irp.f`

    .. code:: fortran

        double precision, allocatable	:: ao_cart_to_sphe_overlap_inv	(ao_sphe_num,ao_sphe_num)


    Inverse of :c:data:`ao_cart_to_sphe_overlap`

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`ao_cart_to_sphe_overlap`
       * :c:data:`ao_sphe_num`
       * :c:data:`lin_dep_cutoff`


 
.. c:var:: double ao_deriv2_cgtos_x


    File : :file:`one_e_kin_integrals_cgtos.irp.f`

    .. code:: fortran

        double precision, allocatable	:: ao_deriv2_cgtos_x	(ao_num,ao_num)
        double precision, allocatable	:: ao_deriv2_cgtos_y	(ao_num,ao_num)
        double precision, allocatable	:: ao_deriv2_cgtos_z	(ao_num,ao_num)


    Second derivative matrix elements in the cgtos |AO| basis:
    
    :math:`\langle \chi_i | \frac{\partial^2}{\partial x^2} | \chi_j \rangle` 
    
    (and y, z analogously). The three arrays are combined in the
    provider ao_kinetic_integrals_cgtos as -1/2 of their sum.

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`ao_coef_cgtos_norm_ord_transp`
       * :c:data:`ao_expo_cgtos_ord_transp`
       * :c:data:`ao_nucl`
       * :c:data:`ao_num`
       * :c:data:`ao_power`
       * :c:data:`ao_prim_num`
       * :c:data:`nucl_coord`

    Needed by:

    .. hlist::
       :columns: 3

       * :c:data:`ao_deriv2_x`
       * :c:data:`ao_kinetic_integrals_cgtos`

 
.. c:var:: double ao_deriv2_cgtos_y


    File : :file:`one_e_kin_integrals_cgtos.irp.f`

    .. code:: fortran

        double precision, allocatable	:: ao_deriv2_cgtos_x	(ao_num,ao_num)
        double precision, allocatable	:: ao_deriv2_cgtos_y	(ao_num,ao_num)
        double precision, allocatable	:: ao_deriv2_cgtos_z	(ao_num,ao_num)


    Second derivative matrix elements in the cgtos |AO| basis:
    
    :math:`\langle \chi_i | \frac{\partial^2}{\partial x^2} | \chi_j \rangle` 
    
    (and y, z analogously). The three arrays are combined in the
    provider ao_kinetic_integrals_cgtos as -1/2 of their sum.

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`ao_coef_cgtos_norm_ord_transp`
       * :c:data:`ao_expo_cgtos_ord_transp`
       * :c:data:`ao_nucl`
       * :c:data:`ao_num`
       * :c:data:`ao_power`
       * :c:data:`ao_prim_num`
       * :c:data:`nucl_coord`

    Needed by:

    .. hlist::
       :columns: 3

       * :c:data:`ao_deriv2_x`
       * :c:data:`ao_kinetic_integrals_cgtos`

 
.. c:var:: double ao_deriv2_cgtos_z


    File : :file:`one_e_kin_integrals_cgtos.irp.f`

    .. code:: fortran

        double precision, allocatable	:: ao_deriv2_cgtos_x	(ao_num,ao_num)
        double precision, allocatable	:: ao_deriv2_cgtos_y	(ao_num,ao_num)
        double precision, allocatable	:: ao_deriv2_cgtos_z	(ao_num,ao_num)


    Second derivative matrix elements in the cgtos |AO| basis:
    
    :math:`\langle \chi_i | \frac{\partial^2}{\partial x^2} | \chi_j \rangle` 
    
    (and y, z analogously). The three arrays are combined in the
    provider ao_kinetic_integrals_cgtos as -1/2 of their sum.

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`ao_coef_cgtos_norm_ord_transp`
       * :c:data:`ao_expo_cgtos_ord_transp`
       * :c:data:`ao_nucl`
       * :c:data:`ao_num`
       * :c:data:`ao_power`
       * :c:data:`ao_prim_num`
       * :c:data:`nucl_coord`

    Needed by:

    .. hlist::
       :columns: 3

       * :c:data:`ao_deriv2_x`
       * :c:data:`ao_kinetic_integrals_cgtos`

 
.. c:var:: double ao_deriv2_x


    File : :file:`kin_ao_ints.irp.f`

    .. code:: fortran

        double precision, allocatable	:: ao_deriv2_x	(ao_num,ao_num)
        double precision, allocatable	:: ao_deriv2_y	(ao_num,ao_num)
        double precision, allocatable	:: ao_deriv2_z	(ao_num,ao_num)


    Second derivative matrix elements in the |AO| basis.
    
    .. math::
    
      {\tt ao\_deriv2\_x} =
      \langle \chi_i(x,y,z) | \frac{\partial^2}{\partial x^2} |\chi_j (x,y,z) \rangle
    

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`ao_coef_normalized_ordered_transp`
       * :c:data:`ao_deriv2_cgtos_x`
       * :c:data:`ao_expo_ordered_transp`
       * :c:data:`ao_nucl`
       * :c:data:`ao_num`
       * :c:data:`ao_power`
       * :c:data:`ao_prim_num`
       * :c:data:`nucl_coord`
       * :c:data:`use_cgtos`

    Needed by:

    .. hlist::
       :columns: 3

       * :c:data:`ao_kinetic_integrals`

 
.. c:var:: double ao_deriv2_y


    File : :file:`kin_ao_ints.irp.f`

    .. code:: fortran

        double precision, allocatable	:: ao_deriv2_x	(ao_num,ao_num)
        double precision, allocatable	:: ao_deriv2_y	(ao_num,ao_num)
        double precision, allocatable	:: ao_deriv2_z	(ao_num,ao_num)


    Second derivative matrix elements in the |AO| basis.
    
    .. math::
    
      {\tt ao\_deriv2\_x} =
      \langle \chi_i(x,y,z) | \frac{\partial^2}{\partial x^2} |\chi_j (x,y,z) \rangle
    

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`ao_coef_normalized_ordered_transp`
       * :c:data:`ao_deriv2_cgtos_x`
       * :c:data:`ao_expo_ordered_transp`
       * :c:data:`ao_nucl`
       * :c:data:`ao_num`
       * :c:data:`ao_power`
       * :c:data:`ao_prim_num`
       * :c:data:`nucl_coord`
       * :c:data:`use_cgtos`

    Needed by:

    .. hlist::
       :columns: 3

       * :c:data:`ao_kinetic_integrals`

 
.. c:var:: double ao_deriv2_z


    File : :file:`kin_ao_ints.irp.f`

    .. code:: fortran

        double precision, allocatable	:: ao_deriv2_x	(ao_num,ao_num)
        double precision, allocatable	:: ao_deriv2_y	(ao_num,ao_num)
        double precision, allocatable	:: ao_deriv2_z	(ao_num,ao_num)


    Second derivative matrix elements in the |AO| basis.
    
    .. math::
    
      {\tt ao\_deriv2\_x} =
      \langle \chi_i(x,y,z) | \frac{\partial^2}{\partial x^2} |\chi_j (x,y,z) \rangle
    

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`ao_coef_normalized_ordered_transp`
       * :c:data:`ao_deriv2_cgtos_x`
       * :c:data:`ao_expo_ordered_transp`
       * :c:data:`ao_nucl`
       * :c:data:`ao_num`
       * :c:data:`ao_power`
       * :c:data:`ao_prim_num`
       * :c:data:`nucl_coord`
       * :c:data:`use_cgtos`

    Needed by:

    .. hlist::
       :columns: 3

       * :c:data:`ao_kinetic_integrals`

 
.. c:var:: double ao_deriv_1_x


    File : :file:`spread_dipole_ao.irp.f`

    .. code:: fortran

        double precision, allocatable	:: ao_deriv_1_x	(ao_num,ao_num)
        double precision, allocatable	:: ao_deriv_1_y	(ao_num,ao_num)
        double precision, allocatable	:: ao_deriv_1_z	(ao_num,ao_num)


    * array of the integrals of AO_i * d/dx  AO_j
    
    * array of the integrals of AO_i * d/dy  AO_j
    
    * array of the integrals of AO_i * d/dz  AO_j

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`ao_coef_normalized_ordered_transp`
       * :c:data:`ao_expo_ordered_transp`
       * :c:data:`ao_nucl`
       * :c:data:`ao_num`
       * :c:data:`ao_power`
       * :c:data:`ao_prim_num`
       * :c:data:`nucl_coord`


 
.. c:var:: double ao_deriv_1_y


    File : :file:`spread_dipole_ao.irp.f`

    .. code:: fortran

        double precision, allocatable	:: ao_deriv_1_x	(ao_num,ao_num)
        double precision, allocatable	:: ao_deriv_1_y	(ao_num,ao_num)
        double precision, allocatable	:: ao_deriv_1_z	(ao_num,ao_num)


    * array of the integrals of AO_i * d/dx  AO_j
    
    * array of the integrals of AO_i * d/dy  AO_j
    
    * array of the integrals of AO_i * d/dz  AO_j

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`ao_coef_normalized_ordered_transp`
       * :c:data:`ao_expo_ordered_transp`
       * :c:data:`ao_nucl`
       * :c:data:`ao_num`
       * :c:data:`ao_power`
       * :c:data:`ao_prim_num`
       * :c:data:`nucl_coord`


 
.. c:var:: double ao_deriv_1_z


    File : :file:`spread_dipole_ao.irp.f`

    .. code:: fortran

        double precision, allocatable	:: ao_deriv_1_x	(ao_num,ao_num)
        double precision, allocatable	:: ao_deriv_1_y	(ao_num,ao_num)
        double precision, allocatable	:: ao_deriv_1_z	(ao_num,ao_num)


    * array of the integrals of AO_i * d/dx  AO_j
    
    * array of the integrals of AO_i * d/dy  AO_j
    
    * array of the integrals of AO_i * d/dz  AO_j

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`ao_coef_normalized_ordered_transp`
       * :c:data:`ao_expo_ordered_transp`
       * :c:data:`ao_nucl`
       * :c:data:`ao_num`
       * :c:data:`ao_power`
       * :c:data:`ao_prim_num`
       * :c:data:`nucl_coord`


 
.. c:var:: double ao_dipole_x


    File : :file:`spread_dipole_ao.irp.f`

    .. code:: fortran

        double precision, allocatable	:: ao_dipole_x	(ao_num,ao_num)
        double precision, allocatable	:: ao_dipole_y	(ao_num,ao_num)
        double precision, allocatable	:: ao_dipole_z	(ao_num,ao_num)


    * array of the integrals of AO_i * x AO_j
    
    * array of the integrals of AO_i * y AO_j
    
    * array of the integrals of AO_i * z AO_j

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`ao_coef_normalized_ordered_transp`
       * :c:data:`ao_expo_ordered_transp`
       * :c:data:`ao_nucl`
       * :c:data:`ao_num`
       * :c:data:`ao_power`
       * :c:data:`ao_prim_num`
       * :c:data:`nucl_coord`
       * :c:data:`use_cgtos`


 
.. c:var:: double ao_dipole_y


    File : :file:`spread_dipole_ao.irp.f`

    .. code:: fortran

        double precision, allocatable	:: ao_dipole_x	(ao_num,ao_num)
        double precision, allocatable	:: ao_dipole_y	(ao_num,ao_num)
        double precision, allocatable	:: ao_dipole_z	(ao_num,ao_num)


    * array of the integrals of AO_i * x AO_j
    
    * array of the integrals of AO_i * y AO_j
    
    * array of the integrals of AO_i * z AO_j

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`ao_coef_normalized_ordered_transp`
       * :c:data:`ao_expo_ordered_transp`
       * :c:data:`ao_nucl`
       * :c:data:`ao_num`
       * :c:data:`ao_power`
       * :c:data:`ao_prim_num`
       * :c:data:`nucl_coord`
       * :c:data:`use_cgtos`


 
.. c:var:: double ao_dipole_z


    File : :file:`spread_dipole_ao.irp.f`

    .. code:: fortran

        double precision, allocatable	:: ao_dipole_x	(ao_num,ao_num)
        double precision, allocatable	:: ao_dipole_y	(ao_num,ao_num)
        double precision, allocatable	:: ao_dipole_z	(ao_num,ao_num)


    * array of the integrals of AO_i * x AO_j
    
    * array of the integrals of AO_i * y AO_j
    
    * array of the integrals of AO_i * z AO_j

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`ao_coef_normalized_ordered_transp`
       * :c:data:`ao_expo_ordered_transp`
       * :c:data:`ao_nucl`
       * :c:data:`ao_num`
       * :c:data:`ao_power`
       * :c:data:`ao_prim_num`
       * :c:data:`nucl_coord`
       * :c:data:`use_cgtos`


 
.. c:var:: double ao_integrals_n_e


    File : :file:`pot_ao_ints.irp.f`

    .. code:: fortran

        double precision, allocatable	:: ao_integrals_n_e	(ao_num,ao_num)


    Nucleus-electron interaction, in the |AO| basis set.
    
    :math:`\langle \chi_i | -\sum_A \frac{1}{|r-R_A|} | \chi_j \rangle`
    
    These integrals also contain the pseudopotential integrals.

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`ao_coef_normalized_ordered_transp`
       * :c:data:`ao_expo_ordered_transp`
       * :c:data:`ao_integrals_n_e_cgtos`
       * :c:data:`ao_integrals_pt_chrg`
       * :c:data:`ao_nucl`
       * :c:data:`ao_num`
       * :c:data:`ao_power`
       * :c:data:`ao_prim_num`
       * :c:data:`ao_pseudo_integrals`
       * :c:data:`do_pseudo`
       * :c:data:`libcint_nuc_available`
       * :c:data:`n_pt_max_integrals`
       * :c:data:`nucl_charge`
       * :c:data:`nucl_coord`
       * :c:data:`nucl_num`
       * :c:data:`point_charges`
       * :c:data:`read_ao_integrals_n_e`
       * :c:data:`use_cgtos`

    Needed by:

    .. hlist::
       :columns: 3

       * :c:data:`ao_one_e_integrals`
       * :c:data:`ao_sphe_integrals_n_e`

 
.. c:var:: double ao_integrals_n_e_cgtos


    File : :file:`one_e_coul_integrals_cgtos.irp.f`

    .. code:: fortran

        double precision, allocatable	:: ao_integrals_n_e_cgtos	(ao_num,ao_num)


    
    Nucleus-electron interaction, in the cgtos |AO| basis set.
    
    :math:`\langle \chi_i | -\sum_A \frac{1}{|r-R_A|} | \chi_j \rangle`
    

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`ao_coef_cgtos_norm_ord_transp`
       * :c:data:`ao_expo_cgtos_ord_transp`
       * :c:data:`ao_nucl`
       * :c:data:`ao_num`
       * :c:data:`ao_power`
       * :c:data:`ao_prim_num`
       * :c:data:`n_pt_max_integrals`
       * :c:data:`nucl_charge`
       * :c:data:`nucl_coord`
       * :c:data:`nucl_num`
       * :c:data:`use_pw`

    Needed by:

    .. hlist::
       :columns: 3

       * :c:data:`ao_integrals_n_e`

 
.. c:var:: double ao_integrals_n_e_imag


    File : :file:`pot_ao_ints.irp.f`

    .. code:: fortran

        double precision, allocatable	:: ao_integrals_n_e_imag	(ao_num,ao_num)


    Nucleus-electron interaction, in the |AO| basis set.
    
    :math:`\langle \chi_i | -\sum_A \frac{1}{|r-R_A|} | \chi_j \rangle`

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`ao_num`
       * :c:data:`read_ao_integrals_n_e`


 
.. c:var:: double ao_integrals_n_e_per_atom


    File : :file:`pot_ao_ints.irp.f`

    .. code:: fortran

        double precision, allocatable	:: ao_integrals_n_e_per_atom	(ao_num,ao_num,nucl_num)


    Nucleus-electron interaction in the |AO| basis set, per atom A.
    
    :math:`\langle \chi_i | -\frac{1}{|r-R_A|} | \chi_j \rangle`

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`ao_coef_normalized_ordered_transp`
       * :c:data:`ao_expo_ordered_transp`
       * :c:data:`ao_nucl`
       * :c:data:`ao_num`
       * :c:data:`ao_power`
       * :c:data:`ao_prim_num`
       * :c:data:`n_pt_max_integrals`
       * :c:data:`nucl_coord`
       * :c:data:`nucl_num`


 
.. c:var:: double ao_integrals_pt_chrg


    File : :file:`pot_pt_charges.irp.f`

    .. code:: fortran

        double precision, allocatable	:: ao_integrals_pt_chrg	(ao_num,ao_num)


    Point charge-electron interaction, in the |AO| basis set.
    
    :math:`\langle \chi_i \| -\sum_charge charge * \frac{1}{\|r-R_charge\|} \| \chi_j \rangle`
    
    Notice the minus sign convention as it is supposed to be for electrons.

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`ao_coef_normalized_ordered_transp`
       * :c:data:`ao_expo_ordered_transp`
       * :c:data:`ao_nucl`
       * :c:data:`ao_num`
       * :c:data:`ao_power`
       * :c:data:`ao_prim_num`
       * :c:data:`n_pt_max_integrals`
       * :c:data:`n_pts_charge`
       * :c:data:`nucl_coord`
       * :c:data:`pts_charge_coord`
       * :c:data:`pts_charge_z`

    Needed by:

    .. hlist::
       :columns: 3

       * :c:data:`ao_integrals_n_e`

 
.. c:var:: double ao_kinetic_integrals


    File : :file:`kin_ao_ints.irp.f`

    .. code:: fortran

        double precision, allocatable	:: ao_kinetic_integrals	(ao_num,ao_num)


    Kinetic energy integrals in the |AO| basis.
    
    :math:`\langle \chi_i |\hat{T}| \chi_j \rangle` 
    

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`ao_deriv2_x`
       * :c:data:`ao_num`
       * :c:data:`read_ao_integrals_kinetic`
       * :c:data:`use_libcint_effective`

    Needed by:

    .. hlist::
       :columns: 3

       * :c:data:`ao_one_e_integrals`
       * :c:data:`ao_sphe_kinetic_integrals`

 
.. c:var:: double ao_kinetic_integrals_cgtos


    File : :file:`one_e_kin_integrals_cgtos.irp.f`

    .. code:: fortran

        double precision, allocatable	:: ao_kinetic_integrals_cgtos	(ao_num,ao_num)


    
    Kinetic energy integrals in the cgtos |AO| basis.
    
    :math:`\langle \chi_i |\hat{T}| \chi_j \rangle` 
    

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`ao_deriv2_cgtos_x`
       * :c:data:`ao_num`


 
.. c:var:: double ao_kinetic_integrals_imag


    File : :file:`kin_ao_ints.irp.f`

    .. code:: fortran

        double precision, allocatable	:: ao_kinetic_integrals_imag	(ao_num,ao_num)


    Kinetic energy integrals in the |AO| basis.
    
    :math:`\langle \chi_i |\hat{T}| \chi_j \rangle` 
    

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`ao_num`
       * :c:data:`read_ao_integrals_kinetic`


 
.. c:var:: double ao_one_e_integrals


    File : :file:`ao_one_e_ints.irp.f`

    .. code:: fortran

        double precision, allocatable	:: ao_one_e_integrals	(ao_num,ao_num)
        double precision, allocatable	:: ao_one_e_integrals_diag	(ao_num)


    One-electron Hamiltonian in the |AO| basis.

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`ao_integrals_n_e`
       * :c:data:`ao_kinetic_integrals`
       * :c:data:`ao_num`
       * :c:data:`read_ao_one_e_integrals`


 
.. c:var:: double ao_one_e_integrals_diag


    File : :file:`ao_one_e_ints.irp.f`

    .. code:: fortran

        double precision, allocatable	:: ao_one_e_integrals	(ao_num,ao_num)
        double precision, allocatable	:: ao_one_e_integrals_diag	(ao_num)


    One-electron Hamiltonian in the |AO| basis.

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`ao_integrals_n_e`
       * :c:data:`ao_kinetic_integrals`
       * :c:data:`ao_num`
       * :c:data:`read_ao_one_e_integrals`


 
.. c:var:: double ao_one_e_integrals_imag


    File : :file:`ao_one_e_ints.irp.f`

    .. code:: fortran

        double precision, allocatable	:: ao_one_e_integrals_imag	(ao_num,ao_num)


    One-electron Hamiltonian in the |AO| basis.

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`ao_num`
       * :c:data:`read_ao_one_e_integrals`


 
.. c:var:: double ao_ortho_canonical_coef


    File : :file:`ao_ortho_canonical.irp.f`

    .. code:: fortran

        double precision, allocatable	:: ao_ortho_canonical_coef	(ao_num,ao_num)
        integer(size_t)	:: ao_ortho_canonical_num	


    matrix of the coefficients of the mos generated by the
    orthonormalization by the S^{-1/2} canonical transformation of the aos
    ao_ortho_canonical_coef(i,j) = coefficient of the ith ao on the jth ao_ortho_canonical orbital

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`ao_cart_to_sphe_coef`
       * :c:data:`ao_cart_to_sphe_overlap`
       * :c:data:`ao_cartesian`
       * :c:data:`ao_num`
       * :c:data:`ao_overlap`
       * :c:data:`ao_sphe_num`
       * :c:data:`human_quiet`
       * :c:data:`lin_dep_cutoff`
       * :c:data:`mpi_master`

    Needed by:

    .. hlist::
       :columns: 3

       * :c:data:`ao_ortho_canonical_coef_inv`
       * :c:data:`ao_ortho_canonical_overlap`

 
.. c:var:: double ao_ortho_canonical_coef_inv


    File : :file:`ao_ortho_canonical.irp.f`

    .. code:: fortran

        double precision, allocatable	:: ao_ortho_canonical_coef_inv	(ao_num,ao_num)


    ao_ortho_canonical_coef^(-1)

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`ao_num`
       * :c:data:`ao_ortho_canonical_coef`


 
.. c:var:: int ao_ortho_canonical_num


    File : :file:`ao_ortho_canonical.irp.f`

    .. code:: fortran

        double precision, allocatable	:: ao_ortho_canonical_coef	(ao_num,ao_num)
        integer(size_t)	:: ao_ortho_canonical_num	


    matrix of the coefficients of the mos generated by the
    orthonormalization by the S^{-1/2} canonical transformation of the aos
    ao_ortho_canonical_coef(i,j) = coefficient of the ith ao on the jth ao_ortho_canonical orbital

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`ao_cart_to_sphe_coef`
       * :c:data:`ao_cart_to_sphe_overlap`
       * :c:data:`ao_cartesian`
       * :c:data:`ao_num`
       * :c:data:`ao_overlap`
       * :c:data:`ao_sphe_num`
       * :c:data:`human_quiet`
       * :c:data:`lin_dep_cutoff`
       * :c:data:`mpi_master`

    Needed by:

    .. hlist::
       :columns: 3

       * :c:data:`ao_ortho_canonical_coef_inv`
       * :c:data:`ao_ortho_canonical_overlap`

 
.. c:var:: double ao_ortho_canonical_overlap


    File : :file:`ao_ortho_canonical.irp.f`

    .. code:: fortran

        double precision, allocatable	:: ao_ortho_canonical_overlap	(ao_ortho_canonical_num,ao_ortho_canonical_num)


    overlap matrix of the ao_ortho_canonical.
    Expected to be the Identity

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`ao_num`
       * :c:data:`ao_ortho_canonical_coef`
       * :c:data:`ao_overlap`


 
.. c:var:: double ao_overlap


    File : :file:`ao_overlap.irp.f`

    .. code:: fortran

        double precision, allocatable	:: ao_overlap	(ao_num,ao_num)


    Overlap between atomic basis functions:
    
    :math:`\int \chi_i(r) \chi_j(r) dr`
    
    Read from disk if asked, otherwise computed by libcint when
    :c:data:`use_libcint_effective` is true, and by the built-in code
    otherwise.

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`ao_num`
       * :c:data:`ao_overlap_qp2`
       * :c:data:`read_ao_integrals_overlap`
       * :c:data:`use_libcint_effective`

    Needed by:

    .. hlist::
       :columns: 3

       * :c:data:`ao_cart_to_sphe_overlap`
       * :c:data:`ao_ortho_canonical_coef`
       * :c:data:`ao_ortho_canonical_overlap`
       * :c:data:`ao_overlap_complex`
       * :c:data:`ao_sphe_overlap`
       * :c:data:`s_half`
       * :c:data:`s_half_inv`
       * :c:data:`s_inv`

 
.. c:var:: double ao_overlap_abs


    File : :file:`ao_overlap.irp.f`

    .. code:: fortran

        double precision, allocatable	:: ao_overlap_abs	(ao_num,ao_num)


    Overlap between absolute values of atomic basis functions:
    
    :math:`\int |\chi_i(r)| |\chi_j(r)| dr`

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`ao_coef_normalized_ordered_transp`
       * :c:data:`ao_expo_ordered_transp`
       * :c:data:`ao_nucl`
       * :c:data:`ao_num`
       * :c:data:`ao_overlap_complex`
       * :c:data:`ao_power`
       * :c:data:`ao_prim_num`
       * :c:data:`is_periodic`
       * :c:data:`nucl_coord`


 
.. c:var:: double ao_overlap_cgtos


    File : :file:`aos_cgtos.irp.f`

    .. code:: fortran

        double precision, allocatable	:: ao_overlap_cgtos	(ao_num,ao_num)
        double precision, allocatable	:: ao_overlap_cgtos_x	(ao_num,ao_num)
        double precision, allocatable	:: ao_overlap_cgtos_y	(ao_num,ao_num)
        double precision, allocatable	:: ao_overlap_cgtos_z	(ao_num,ao_num)


    Overlap integrals in the cgtos |AO| basis, evaluated on the fly by
    the CGCOS scheme (primitive data in ao_expo_cgtos_ord).
    :math:`ao\_overlap\_cgtos(i,j) = \int \chi_i(r) \chi_j(r) dr` ; the
    _x/_y/_z arrays hold the x/y/z factors of the separated overlap,
    copied to ao_overlap_x/_y/_z by the ao_overlap provider.

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`ao_coef_cgtos_norm_ord_transp`
       * :c:data:`ao_expo_cgtos_ord_transp`
       * :c:data:`ao_nucl`
       * :c:data:`ao_num`
       * :c:data:`ao_power`
       * :c:data:`ao_prim_num`
       * :c:data:`nucl_coord`

    Needed by:

    .. hlist::
       :columns: 3

       * :c:data:`ao_overlap_qp2`

 
.. c:var:: double ao_overlap_cgtos_x


    File : :file:`aos_cgtos.irp.f`

    .. code:: fortran

        double precision, allocatable	:: ao_overlap_cgtos	(ao_num,ao_num)
        double precision, allocatable	:: ao_overlap_cgtos_x	(ao_num,ao_num)
        double precision, allocatable	:: ao_overlap_cgtos_y	(ao_num,ao_num)
        double precision, allocatable	:: ao_overlap_cgtos_z	(ao_num,ao_num)


    Overlap integrals in the cgtos |AO| basis, evaluated on the fly by
    the CGCOS scheme (primitive data in ao_expo_cgtos_ord).
    :math:`ao\_overlap\_cgtos(i,j) = \int \chi_i(r) \chi_j(r) dr` ; the
    _x/_y/_z arrays hold the x/y/z factors of the separated overlap,
    copied to ao_overlap_x/_y/_z by the ao_overlap provider.

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`ao_coef_cgtos_norm_ord_transp`
       * :c:data:`ao_expo_cgtos_ord_transp`
       * :c:data:`ao_nucl`
       * :c:data:`ao_num`
       * :c:data:`ao_power`
       * :c:data:`ao_prim_num`
       * :c:data:`nucl_coord`

    Needed by:

    .. hlist::
       :columns: 3

       * :c:data:`ao_overlap_qp2`

 
.. c:var:: double ao_overlap_cgtos_y


    File : :file:`aos_cgtos.irp.f`

    .. code:: fortran

        double precision, allocatable	:: ao_overlap_cgtos	(ao_num,ao_num)
        double precision, allocatable	:: ao_overlap_cgtos_x	(ao_num,ao_num)
        double precision, allocatable	:: ao_overlap_cgtos_y	(ao_num,ao_num)
        double precision, allocatable	:: ao_overlap_cgtos_z	(ao_num,ao_num)


    Overlap integrals in the cgtos |AO| basis, evaluated on the fly by
    the CGCOS scheme (primitive data in ao_expo_cgtos_ord).
    :math:`ao\_overlap\_cgtos(i,j) = \int \chi_i(r) \chi_j(r) dr` ; the
    _x/_y/_z arrays hold the x/y/z factors of the separated overlap,
    copied to ao_overlap_x/_y/_z by the ao_overlap provider.

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`ao_coef_cgtos_norm_ord_transp`
       * :c:data:`ao_expo_cgtos_ord_transp`
       * :c:data:`ao_nucl`
       * :c:data:`ao_num`
       * :c:data:`ao_power`
       * :c:data:`ao_prim_num`
       * :c:data:`nucl_coord`

    Needed by:

    .. hlist::
       :columns: 3

       * :c:data:`ao_overlap_qp2`

 
.. c:var:: double ao_overlap_cgtos_z


    File : :file:`aos_cgtos.irp.f`

    .. code:: fortran

        double precision, allocatable	:: ao_overlap_cgtos	(ao_num,ao_num)
        double precision, allocatable	:: ao_overlap_cgtos_x	(ao_num,ao_num)
        double precision, allocatable	:: ao_overlap_cgtos_y	(ao_num,ao_num)
        double precision, allocatable	:: ao_overlap_cgtos_z	(ao_num,ao_num)


    Overlap integrals in the cgtos |AO| basis, evaluated on the fly by
    the CGCOS scheme (primitive data in ao_expo_cgtos_ord).
    :math:`ao\_overlap\_cgtos(i,j) = \int \chi_i(r) \chi_j(r) dr` ; the
    _x/_y/_z arrays hold the x/y/z factors of the separated overlap,
    copied to ao_overlap_x/_y/_z by the ao_overlap provider.

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`ao_coef_cgtos_norm_ord_transp`
       * :c:data:`ao_expo_cgtos_ord_transp`
       * :c:data:`ao_nucl`
       * :c:data:`ao_num`
       * :c:data:`ao_power`
       * :c:data:`ao_prim_num`
       * :c:data:`nucl_coord`

    Needed by:

    .. hlist::
       :columns: 3

       * :c:data:`ao_overlap_qp2`

 
.. c:var:: double _Complex ao_overlap_complex


    File : :file:`ao_overlap.irp.f`

    .. code:: fortran

        complex*16, allocatable	:: ao_overlap_complex	(ao_num,ao_num)


    Overlap for complex AOs

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`ao_num`
       * :c:data:`ao_overlap`
       * :c:data:`ao_overlap_imag`

    Needed by:

    .. hlist::
       :columns: 3

       * :c:data:`ao_overlap_abs`
       * :c:data:`s_inv_complex`

 
.. c:var:: double ao_overlap_imag


    File : :file:`ao_overlap.irp.f`

    .. code:: fortran

        double precision, allocatable	:: ao_overlap_imag	(ao_num,ao_num)


    Imaginary part of the overlap

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`ao_num`

    Needed by:

    .. hlist::
       :columns: 3

       * :c:data:`ao_overlap_complex`

 
.. c:var:: double ao_overlap_qp2


    File : :file:`ao_overlap.irp.f`

    .. code:: fortran

        double precision, allocatable	:: ao_overlap_qp2	(ao_num,ao_num)
        double precision, allocatable	:: ao_overlap_x	(ao_num,ao_num)
        double precision, allocatable	:: ao_overlap_y	(ao_num,ao_num)
        double precision, allocatable	:: ao_overlap_z	(ao_num,ao_num)


    Overlap between atomic basis functions, computed by the built-in code:
    
    :math:`\int \chi_i(r) \chi_j(r) dr`
    
    Kept separate from :c:data:`ao_overlap` because the libcint engine does
    not need it, and because the derivatives along :math:`x` , :math:`y`  and :math:`z`  are
    only produced here.

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`ao_coef_normalized_ordered_transp`
       * :c:data:`ao_expo_ordered_transp`
       * :c:data:`ao_nucl`
       * :c:data:`ao_num`
       * :c:data:`ao_overlap_cgtos`
       * :c:data:`ao_power`
       * :c:data:`ao_prim_num`
       * :c:data:`nucl_coord`
       * :c:data:`use_cgtos`

    Needed by:

    .. hlist::
       :columns: 3

       * :c:data:`ao_overlap`

 
.. c:var:: double ao_overlap_x


    File : :file:`ao_overlap.irp.f`

    .. code:: fortran

        double precision, allocatable	:: ao_overlap_qp2	(ao_num,ao_num)
        double precision, allocatable	:: ao_overlap_x	(ao_num,ao_num)
        double precision, allocatable	:: ao_overlap_y	(ao_num,ao_num)
        double precision, allocatable	:: ao_overlap_z	(ao_num,ao_num)


    Overlap between atomic basis functions, computed by the built-in code:
    
    :math:`\int \chi_i(r) \chi_j(r) dr`
    
    Kept separate from :c:data:`ao_overlap` because the libcint engine does
    not need it, and because the derivatives along :math:`x` , :math:`y`  and :math:`z`  are
    only produced here.

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`ao_coef_normalized_ordered_transp`
       * :c:data:`ao_expo_ordered_transp`
       * :c:data:`ao_nucl`
       * :c:data:`ao_num`
       * :c:data:`ao_overlap_cgtos`
       * :c:data:`ao_power`
       * :c:data:`ao_prim_num`
       * :c:data:`nucl_coord`
       * :c:data:`use_cgtos`

    Needed by:

    .. hlist::
       :columns: 3

       * :c:data:`ao_overlap`

 
.. c:var:: double ao_overlap_y


    File : :file:`ao_overlap.irp.f`

    .. code:: fortran

        double precision, allocatable	:: ao_overlap_qp2	(ao_num,ao_num)
        double precision, allocatable	:: ao_overlap_x	(ao_num,ao_num)
        double precision, allocatable	:: ao_overlap_y	(ao_num,ao_num)
        double precision, allocatable	:: ao_overlap_z	(ao_num,ao_num)


    Overlap between atomic basis functions, computed by the built-in code:
    
    :math:`\int \chi_i(r) \chi_j(r) dr`
    
    Kept separate from :c:data:`ao_overlap` because the libcint engine does
    not need it, and because the derivatives along :math:`x` , :math:`y`  and :math:`z`  are
    only produced here.

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`ao_coef_normalized_ordered_transp`
       * :c:data:`ao_expo_ordered_transp`
       * :c:data:`ao_nucl`
       * :c:data:`ao_num`
       * :c:data:`ao_overlap_cgtos`
       * :c:data:`ao_power`
       * :c:data:`ao_prim_num`
       * :c:data:`nucl_coord`
       * :c:data:`use_cgtos`

    Needed by:

    .. hlist::
       :columns: 3

       * :c:data:`ao_overlap`

 
.. c:var:: double ao_overlap_z


    File : :file:`ao_overlap.irp.f`

    .. code:: fortran

        double precision, allocatable	:: ao_overlap_qp2	(ao_num,ao_num)
        double precision, allocatable	:: ao_overlap_x	(ao_num,ao_num)
        double precision, allocatable	:: ao_overlap_y	(ao_num,ao_num)
        double precision, allocatable	:: ao_overlap_z	(ao_num,ao_num)


    Overlap between atomic basis functions, computed by the built-in code:
    
    :math:`\int \chi_i(r) \chi_j(r) dr`
    
    Kept separate from :c:data:`ao_overlap` because the libcint engine does
    not need it, and because the derivatives along :math:`x` , :math:`y`  and :math:`z`  are
    only produced here.

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`ao_coef_normalized_ordered_transp`
       * :c:data:`ao_expo_ordered_transp`
       * :c:data:`ao_nucl`
       * :c:data:`ao_num`
       * :c:data:`ao_overlap_cgtos`
       * :c:data:`ao_power`
       * :c:data:`ao_prim_num`
       * :c:data:`nucl_coord`
       * :c:data:`use_cgtos`

    Needed by:

    .. hlist::
       :columns: 3

       * :c:data:`ao_overlap`

 
.. c:var:: double ao_pseudo_integrals


    File : :file:`pot_ao_pseudo_ints.irp.f`

    .. code:: fortran

        double precision, allocatable	:: ao_pseudo_integrals	(ao_num,ao_num)


    Pseudo-potential integrals in the |AO| basis set.

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`ao_num`
       * :c:data:`ao_pseudo_integrals_local`
       * :c:data:`do_pseudo`
       * :c:data:`pseudo_klocmax`
       * :c:data:`pseudo_kmax`
       * :c:data:`read_ao_integrals_pseudo`
       * :c:data:`use_cgtos`

    Needed by:

    .. hlist::
       :columns: 3

       * :c:data:`ao_integrals_n_e`

 
.. c:var:: double ao_pseudo_integrals_local


    File : :file:`pot_ao_pseudo_ints.irp.f`

    .. code:: fortran

        double precision, allocatable	:: ao_pseudo_integrals_local	(ao_num,ao_num)
        double precision, allocatable	:: ao_pseudo_integrals_non_local	(ao_num,ao_num)
        integer	:: ecp_lambda_max_used	
        integer	:: ecp_l_loc_used	
        integer	:: ecp_n_gemm	
        integer	:: ecp_lam_capped	


    Local and non-local pseudo-potential integrals in the |AO| basis, from
    the factored kernel (module ecp_integrals): both matrices in one call,
    sharing every one-centre projection. Parameters from
    ecp_default_params, whose criterion is PROVISIONAL -- see the header of
    ao_one_e_ints/ecp_integrals.f90.
    
    The kernel is the whole cost of the first use of either matrix, so
    :math:`ao\_pseudo\_integrals\_non\_local`  comes out of the same call and its
    own provider time is a copy: the two entries of :math:`test\_ecp`  are no
    longer two independent timings.

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`ao_coef_normalized_ordered_transp`
       * :c:data:`ao_expo_ordered_transp`
       * :c:data:`ao_nucl`
       * :c:data:`ao_num`
       * :c:data:`ao_power`
       * :c:data:`ao_prim_num`
       * :c:data:`ao_prim_num_max`
       * :c:data:`do_pseudo`
       * :c:data:`mpi_master`
       * :c:data:`nucl_coord`
       * :c:data:`nucl_num`
       * :c:data:`pseudo_v_k_transp`
       * :c:data:`pseudo_v_kl_transp`
       * :c:data:`pseudo_klocmax`
       * :c:data:`pseudo_kmax`
       * :c:data:`pseudo_lmax`
       * :c:data:`pseudo_v_k_transp`
       * :c:data:`pseudo_v_kl_transp`
       * :c:data:`pseudo_v_k_transp`
       * :c:data:`pseudo_v_kl_transp`
       * :c:data:`use_cgtos`

    Needed by:

    .. hlist::
       :columns: 3

       * :c:data:`ao_pseudo_integrals`
       * :c:data:`ao_sphe_pseudo_integrals_local`
       * :c:data:`ao_sphe_pseudo_integrals_non_local`

 
.. c:var:: double ao_pseudo_integrals_non_local


    File : :file:`pot_ao_pseudo_ints.irp.f`

    .. code:: fortran

        double precision, allocatable	:: ao_pseudo_integrals_local	(ao_num,ao_num)
        double precision, allocatable	:: ao_pseudo_integrals_non_local	(ao_num,ao_num)
        integer	:: ecp_lambda_max_used	
        integer	:: ecp_l_loc_used	
        integer	:: ecp_n_gemm	
        integer	:: ecp_lam_capped	


    Local and non-local pseudo-potential integrals in the |AO| basis, from
    the factored kernel (module ecp_integrals): both matrices in one call,
    sharing every one-centre projection. Parameters from
    ecp_default_params, whose criterion is PROVISIONAL -- see the header of
    ao_one_e_ints/ecp_integrals.f90.
    
    The kernel is the whole cost of the first use of either matrix, so
    :math:`ao\_pseudo\_integrals\_non\_local`  comes out of the same call and its
    own provider time is a copy: the two entries of :math:`test\_ecp`  are no
    longer two independent timings.

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`ao_coef_normalized_ordered_transp`
       * :c:data:`ao_expo_ordered_transp`
       * :c:data:`ao_nucl`
       * :c:data:`ao_num`
       * :c:data:`ao_power`
       * :c:data:`ao_prim_num`
       * :c:data:`ao_prim_num_max`
       * :c:data:`do_pseudo`
       * :c:data:`mpi_master`
       * :c:data:`nucl_coord`
       * :c:data:`nucl_num`
       * :c:data:`pseudo_v_k_transp`
       * :c:data:`pseudo_v_kl_transp`
       * :c:data:`pseudo_klocmax`
       * :c:data:`pseudo_kmax`
       * :c:data:`pseudo_lmax`
       * :c:data:`pseudo_v_k_transp`
       * :c:data:`pseudo_v_kl_transp`
       * :c:data:`pseudo_v_k_transp`
       * :c:data:`pseudo_v_kl_transp`
       * :c:data:`use_cgtos`

    Needed by:

    .. hlist::
       :columns: 3

       * :c:data:`ao_pseudo_integrals`
       * :c:data:`ao_sphe_pseudo_integrals_local`
       * :c:data:`ao_sphe_pseudo_integrals_non_local`

 
.. c:var:: double ao_sphe_integrals_n_e


    File : :file:`pot_ao_ints.irp.f`

    .. code:: fortran

        double precision, allocatable	:: ao_sphe_integrals_n_e	(ao_sphe_num,ao_sphe_num)


    |AO| VneVne  inntegrals matrix in the spherical basis set

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`ao_cart_to_sphe_inv`
       * :c:data:`ao_integrals_n_e`
       * :c:data:`ao_num`
       * :c:data:`ao_sphe_num`

    Needed by:

    .. hlist::
       :columns: 3

       * :c:data:`ao_sphe_one_e_integrals`

 
.. c:var:: double ao_sphe_kinetic_integrals


    File : :file:`kin_ao_ints.irp.f`

    .. code:: fortran

        double precision, allocatable	:: ao_sphe_kinetic_integrals	(ao_sphe_num,ao_sphe_num)


    |AO| kinetic inntegrals matrix in the spherical basis set

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`ao_cart_to_sphe_inv`
       * :c:data:`ao_kinetic_integrals`
       * :c:data:`ao_num`
       * :c:data:`ao_sphe_num`

    Needed by:

    .. hlist::
       :columns: 3

       * :c:data:`ao_sphe_one_e_integrals`

 
.. c:var:: double ao_sphe_one_e_integrals


    File : :file:`ao_one_e_ints.irp.f`

    .. code:: fortran

        double precision, allocatable	:: ao_sphe_one_e_integrals	(ao_sphe_num,ao_sphe_num)
        double precision, allocatable	:: ao_sphe_one_e_integrals_diag	(ao_sphe_num)


    One-electron Hamiltonian in the spherical |AO| basis.

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`ao_sphe_integrals_n_e`
       * :c:data:`ao_sphe_kinetic_integrals`
       * :c:data:`ao_sphe_num`


 
.. c:var:: double ao_sphe_one_e_integrals_diag


    File : :file:`ao_one_e_ints.irp.f`

    .. code:: fortran

        double precision, allocatable	:: ao_sphe_one_e_integrals	(ao_sphe_num,ao_sphe_num)
        double precision, allocatable	:: ao_sphe_one_e_integrals_diag	(ao_sphe_num)


    One-electron Hamiltonian in the spherical |AO| basis.

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`ao_sphe_integrals_n_e`
       * :c:data:`ao_sphe_kinetic_integrals`
       * :c:data:`ao_sphe_num`


 
.. c:var:: double ao_sphe_overlap


    File : :file:`ao_overlap.irp.f`

    .. code:: fortran

        double precision, allocatable	:: ao_sphe_overlap	(ao_sphe_num,ao_sphe_num)


    |AO| overlap matrix in the spherical basis set

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`ao_cart_to_sphe_inv`
       * :c:data:`ao_num`
       * :c:data:`ao_overlap`
       * :c:data:`ao_sphe_num`


 
.. c:var:: double ao_sphe_pseudo_integrals


    File : :file:`pot_ao_pseudo_ints.irp.f`

    .. code:: fortran

        double precision, allocatable	:: ao_sphe_pseudo_integrals	(ao_sphe_num,ao_sphe_num)


    Pseudo-potential integrals in the |AO| basis set.

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`ao_sphe_num`
       * :c:data:`ao_sphe_pseudo_integrals_local`
       * :c:data:`ao_sphe_pseudo_integrals_non_local`
       * :c:data:`do_pseudo`
       * :c:data:`pseudo_klocmax`
       * :c:data:`pseudo_kmax`


 
.. c:var:: double ao_sphe_pseudo_integrals_local


    File : :file:`pot_ao_pseudo_ints.irp.f`

    .. code:: fortran

        double precision, allocatable	:: ao_sphe_pseudo_integrals_local	(ao_sphe_num,ao_sphe_num)


    |AO| pseudo_integrals_local matrix in the spherical basis set

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`ao_cart_to_sphe_inv`
       * :c:data:`ao_num`
       * :c:data:`ao_pseudo_integrals_local`
       * :c:data:`ao_sphe_num`

    Needed by:

    .. hlist::
       :columns: 3

       * :c:data:`ao_sphe_pseudo_integrals`

 
.. c:var:: double ao_sphe_pseudo_integrals_non_local


    File : :file:`pot_ao_pseudo_ints.irp.f`

    .. code:: fortran

        double precision, allocatable	:: ao_sphe_pseudo_integrals_non_local	(ao_sphe_num,ao_sphe_num)


    |AO| pseudo_integrals_non_local matrix in the spherical basis set

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`ao_cart_to_sphe_inv`
       * :c:data:`ao_num`
       * :c:data:`ao_pseudo_integrals_local`
       * :c:data:`ao_sphe_num`

    Needed by:

    .. hlist::
       :columns: 3

       * :c:data:`ao_sphe_pseudo_integrals`

 
.. c:var:: double ao_spread_x


    File : :file:`spread_dipole_ao.irp.f`

    .. code:: fortran

        double precision, allocatable	:: ao_spread_x	(ao_num,ao_num)
        double precision, allocatable	:: ao_spread_y	(ao_num,ao_num)
        double precision, allocatable	:: ao_spread_z	(ao_num,ao_num)


    * array of the integrals of AO_i * x^2 AO_j
    
    * array of the integrals of AO_i * y^2 AO_j
    
    * array of the integrals of AO_i * z^2 AO_j

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`ao_coef_normalized_ordered_transp`
       * :c:data:`ao_expo_ordered_transp`
       * :c:data:`ao_nucl`
       * :c:data:`ao_num`
       * :c:data:`ao_power`
       * :c:data:`ao_prim_num`
       * :c:data:`nucl_coord`
       * :c:data:`use_cgtos`


 
.. c:var:: double ao_spread_y


    File : :file:`spread_dipole_ao.irp.f`

    .. code:: fortran

        double precision, allocatable	:: ao_spread_x	(ao_num,ao_num)
        double precision, allocatable	:: ao_spread_y	(ao_num,ao_num)
        double precision, allocatable	:: ao_spread_z	(ao_num,ao_num)


    * array of the integrals of AO_i * x^2 AO_j
    
    * array of the integrals of AO_i * y^2 AO_j
    
    * array of the integrals of AO_i * z^2 AO_j

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`ao_coef_normalized_ordered_transp`
       * :c:data:`ao_expo_ordered_transp`
       * :c:data:`ao_nucl`
       * :c:data:`ao_num`
       * :c:data:`ao_power`
       * :c:data:`ao_prim_num`
       * :c:data:`nucl_coord`
       * :c:data:`use_cgtos`


 
.. c:var:: double ao_spread_z


    File : :file:`spread_dipole_ao.irp.f`

    .. code:: fortran

        double precision, allocatable	:: ao_spread_x	(ao_num,ao_num)
        double precision, allocatable	:: ao_spread_y	(ao_num,ao_num)
        double precision, allocatable	:: ao_spread_z	(ao_num,ao_num)


    * array of the integrals of AO_i * x^2 AO_j
    
    * array of the integrals of AO_i * y^2 AO_j
    
    * array of the integrals of AO_i * z^2 AO_j

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`ao_coef_normalized_ordered_transp`
       * :c:data:`ao_expo_ordered_transp`
       * :c:data:`ao_nucl`
       * :c:data:`ao_num`
       * :c:data:`ao_power`
       * :c:data:`ao_prim_num`
       * :c:data:`nucl_coord`
       * :c:data:`use_cgtos`


 
.. c:var:: int ecp_l_loc_used


    File : :file:`pot_ao_pseudo_ints.irp.f`

    .. code:: fortran

        double precision, allocatable	:: ao_pseudo_integrals_local	(ao_num,ao_num)
        double precision, allocatable	:: ao_pseudo_integrals_non_local	(ao_num,ao_num)
        integer	:: ecp_lambda_max_used	
        integer	:: ecp_l_loc_used	
        integer	:: ecp_n_gemm	
        integer	:: ecp_lam_capped	


    Local and non-local pseudo-potential integrals in the |AO| basis, from
    the factored kernel (module ecp_integrals): both matrices in one call,
    sharing every one-centre projection. Parameters from
    ecp_default_params, whose criterion is PROVISIONAL -- see the header of
    ao_one_e_ints/ecp_integrals.f90.
    
    The kernel is the whole cost of the first use of either matrix, so
    :math:`ao\_pseudo\_integrals\_non\_local`  comes out of the same call and its
    own provider time is a copy: the two entries of :math:`test\_ecp`  are no
    longer two independent timings.

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`ao_coef_normalized_ordered_transp`
       * :c:data:`ao_expo_ordered_transp`
       * :c:data:`ao_nucl`
       * :c:data:`ao_num`
       * :c:data:`ao_power`
       * :c:data:`ao_prim_num`
       * :c:data:`ao_prim_num_max`
       * :c:data:`do_pseudo`
       * :c:data:`mpi_master`
       * :c:data:`nucl_coord`
       * :c:data:`nucl_num`
       * :c:data:`pseudo_v_k_transp`
       * :c:data:`pseudo_v_kl_transp`
       * :c:data:`pseudo_klocmax`
       * :c:data:`pseudo_kmax`
       * :c:data:`pseudo_lmax`
       * :c:data:`pseudo_v_k_transp`
       * :c:data:`pseudo_v_kl_transp`
       * :c:data:`pseudo_v_k_transp`
       * :c:data:`pseudo_v_kl_transp`
       * :c:data:`use_cgtos`

    Needed by:

    .. hlist::
       :columns: 3

       * :c:data:`ao_pseudo_integrals`
       * :c:data:`ao_sphe_pseudo_integrals_local`
       * :c:data:`ao_sphe_pseudo_integrals_non_local`

 
.. c:var:: int ecp_lam_capped


    File : :file:`pot_ao_pseudo_ints.irp.f`

    .. code:: fortran

        double precision, allocatable	:: ao_pseudo_integrals_local	(ao_num,ao_num)
        double precision, allocatable	:: ao_pseudo_integrals_non_local	(ao_num,ao_num)
        integer	:: ecp_lambda_max_used	
        integer	:: ecp_l_loc_used	
        integer	:: ecp_n_gemm	
        integer	:: ecp_lam_capped	


    Local and non-local pseudo-potential integrals in the |AO| basis, from
    the factored kernel (module ecp_integrals): both matrices in one call,
    sharing every one-centre projection. Parameters from
    ecp_default_params, whose criterion is PROVISIONAL -- see the header of
    ao_one_e_ints/ecp_integrals.f90.
    
    The kernel is the whole cost of the first use of either matrix, so
    :math:`ao\_pseudo\_integrals\_non\_local`  comes out of the same call and its
    own provider time is a copy: the two entries of :math:`test\_ecp`  are no
    longer two independent timings.

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`ao_coef_normalized_ordered_transp`
       * :c:data:`ao_expo_ordered_transp`
       * :c:data:`ao_nucl`
       * :c:data:`ao_num`
       * :c:data:`ao_power`
       * :c:data:`ao_prim_num`
       * :c:data:`ao_prim_num_max`
       * :c:data:`do_pseudo`
       * :c:data:`mpi_master`
       * :c:data:`nucl_coord`
       * :c:data:`nucl_num`
       * :c:data:`pseudo_v_k_transp`
       * :c:data:`pseudo_v_kl_transp`
       * :c:data:`pseudo_klocmax`
       * :c:data:`pseudo_kmax`
       * :c:data:`pseudo_lmax`
       * :c:data:`pseudo_v_k_transp`
       * :c:data:`pseudo_v_kl_transp`
       * :c:data:`pseudo_v_k_transp`
       * :c:data:`pseudo_v_kl_transp`
       * :c:data:`use_cgtos`

    Needed by:

    .. hlist::
       :columns: 3

       * :c:data:`ao_pseudo_integrals`
       * :c:data:`ao_sphe_pseudo_integrals_local`
       * :c:data:`ao_sphe_pseudo_integrals_non_local`

 
.. c:var:: int ecp_lambda_max_used


    File : :file:`pot_ao_pseudo_ints.irp.f`

    .. code:: fortran

        double precision, allocatable	:: ao_pseudo_integrals_local	(ao_num,ao_num)
        double precision, allocatable	:: ao_pseudo_integrals_non_local	(ao_num,ao_num)
        integer	:: ecp_lambda_max_used	
        integer	:: ecp_l_loc_used	
        integer	:: ecp_n_gemm	
        integer	:: ecp_lam_capped	


    Local and non-local pseudo-potential integrals in the |AO| basis, from
    the factored kernel (module ecp_integrals): both matrices in one call,
    sharing every one-centre projection. Parameters from
    ecp_default_params, whose criterion is PROVISIONAL -- see the header of
    ao_one_e_ints/ecp_integrals.f90.
    
    The kernel is the whole cost of the first use of either matrix, so
    :math:`ao\_pseudo\_integrals\_non\_local`  comes out of the same call and its
    own provider time is a copy: the two entries of :math:`test\_ecp`  are no
    longer two independent timings.

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`ao_coef_normalized_ordered_transp`
       * :c:data:`ao_expo_ordered_transp`
       * :c:data:`ao_nucl`
       * :c:data:`ao_num`
       * :c:data:`ao_power`
       * :c:data:`ao_prim_num`
       * :c:data:`ao_prim_num_max`
       * :c:data:`do_pseudo`
       * :c:data:`mpi_master`
       * :c:data:`nucl_coord`
       * :c:data:`nucl_num`
       * :c:data:`pseudo_v_k_transp`
       * :c:data:`pseudo_v_kl_transp`
       * :c:data:`pseudo_klocmax`
       * :c:data:`pseudo_kmax`
       * :c:data:`pseudo_lmax`
       * :c:data:`pseudo_v_k_transp`
       * :c:data:`pseudo_v_kl_transp`
       * :c:data:`pseudo_v_k_transp`
       * :c:data:`pseudo_v_kl_transp`
       * :c:data:`use_cgtos`

    Needed by:

    .. hlist::
       :columns: 3

       * :c:data:`ao_pseudo_integrals`
       * :c:data:`ao_sphe_pseudo_integrals_local`
       * :c:data:`ao_sphe_pseudo_integrals_non_local`

 
.. c:var:: int ecp_n_gemm


    File : :file:`pot_ao_pseudo_ints.irp.f`

    .. code:: fortran

        double precision, allocatable	:: ao_pseudo_integrals_local	(ao_num,ao_num)
        double precision, allocatable	:: ao_pseudo_integrals_non_local	(ao_num,ao_num)
        integer	:: ecp_lambda_max_used	
        integer	:: ecp_l_loc_used	
        integer	:: ecp_n_gemm	
        integer	:: ecp_lam_capped	


    Local and non-local pseudo-potential integrals in the |AO| basis, from
    the factored kernel (module ecp_integrals): both matrices in one call,
    sharing every one-centre projection. Parameters from
    ecp_default_params, whose criterion is PROVISIONAL -- see the header of
    ao_one_e_ints/ecp_integrals.f90.
    
    The kernel is the whole cost of the first use of either matrix, so
    :math:`ao\_pseudo\_integrals\_non\_local`  comes out of the same call and its
    own provider time is a copy: the two entries of :math:`test\_ecp`  are no
    longer two independent timings.

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`ao_coef_normalized_ordered_transp`
       * :c:data:`ao_expo_ordered_transp`
       * :c:data:`ao_nucl`
       * :c:data:`ao_num`
       * :c:data:`ao_power`
       * :c:data:`ao_prim_num`
       * :c:data:`ao_prim_num_max`
       * :c:data:`do_pseudo`
       * :c:data:`mpi_master`
       * :c:data:`nucl_coord`
       * :c:data:`nucl_num`
       * :c:data:`pseudo_v_k_transp`
       * :c:data:`pseudo_v_kl_transp`
       * :c:data:`pseudo_klocmax`
       * :c:data:`pseudo_kmax`
       * :c:data:`pseudo_lmax`
       * :c:data:`pseudo_v_k_transp`
       * :c:data:`pseudo_v_kl_transp`
       * :c:data:`pseudo_v_k_transp`
       * :c:data:`pseudo_v_kl_transp`
       * :c:data:`use_cgtos`

    Needed by:

    .. hlist::
       :columns: 3

       * :c:data:`ao_pseudo_integrals`
       * :c:data:`ao_sphe_pseudo_integrals_local`
       * :c:data:`ao_sphe_pseudo_integrals_non_local`

 
.. c:function:: void i_x1_pol_mult_one_e(void)


    File : :file:`pot_ao_ints.irp.f`

    .. code:: fortran

        recursive subroutine I_x1_pol_mult_one_e(a,c,R1x,R1xp,R2x,d,nd,n_pt_in)


    Recursive routine involved in the electron-nucleus potential

    Called by:

    .. hlist::
       :columns: 3

       * :c:func:`give_polynomial_mult_center_one_e`
       * :c:func:`give_polynomial_mult_center_one_e_erf`
       * :c:func:`give_polynomial_mult_center_one_e_erf_opt`
       * :c:func:`i_x1_pol_mult_one_e`
       * :c:func:`i_x2_pol_mult_one_e`

    Calls:

    .. hlist::
       :columns: 3

       * :c:func:`i_x1_pol_mult_one_e`
       * :c:func:`i_x2_pol_mult_one_e`
       * :c:func:`multiply_poly_c2`

 
.. c:function:: void i_x1_pol_mult_one_e_cgtos(void)


    File : :file:`one_e_coul_integrals_cgtos.irp.f`

    .. code:: fortran

        recursive subroutine I_x1_pol_mult_one_e_cgtos(a, c, R1x, R1xp, R2x, d, nd, n_pt_in)


    Recursive routine involved in the electron-nucleus potential

    Called by:

    .. hlist::
       :columns: 3

       * :c:func:`give_cpolynomial_mult_center_one_e`
       * :c:func:`i_x1_pol_mult_one_e_cgtos`
       * :c:func:`i_x2_pol_mult_one_e_cgtos`

    Calls:

    .. hlist::
       :columns: 3

       * :c:func:`i_x1_pol_mult_one_e_cgtos`
       * :c:func:`i_x2_pol_mult_one_e_cgtos`
       * :c:func:`multiply_cpoly`

 
.. c:function:: void i_x2_pol_mult_one_e(void)


    File : :file:`pot_ao_ints.irp.f`

    .. code:: fortran

        recursive subroutine I_x2_pol_mult_one_e(c,R1x,R1xp,R2x,d,nd,dim)


    Recursive routine involved in the electron-nucleus potential

    Called by:

    .. hlist::
       :columns: 3

       * :c:func:`i_x1_pol_mult_one_e`

    Calls:

    .. hlist::
       :columns: 3

       * :c:func:`i_x1_pol_mult_one_e`
       * :c:func:`multiply_poly_c2`

 
.. c:function:: void i_x2_pol_mult_one_e_cgtos(void)


    File : :file:`one_e_coul_integrals_cgtos.irp.f`

    .. code:: fortran

        recursive subroutine I_x2_pol_mult_one_e_cgtos(c, R1x, R1xp, R2x, d, nd, dim)


    Recursive routine involved in the electron-nucleus potential

    Called by:

    .. hlist::
       :columns: 3

       * :c:func:`i_x1_pol_mult_one_e_cgtos`

    Calls:

    .. hlist::
       :columns: 3

       * :c:func:`i_x1_pol_mult_one_e_cgtos`
       * :c:func:`multiply_cpoly`

 
.. c:var:: double pseudo_dz_k_transp


    File : :file:`pot_ao_pseudo_ints.irp.f`

    .. code:: fortran

        double precision, allocatable	:: pseudo_v_k_transp	(pseudo_klocmax,nucl_num)
        integer, allocatable	:: pseudo_n_k_transp	(pseudo_klocmax,nucl_num)
        double precision, allocatable	:: pseudo_dz_k_transp	(pseudo_klocmax,nucl_num)


    Transposed arrays for pseudopotentials

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`nucl_num`
       * :c:data:`pseudo_dz_k`
       * :c:data:`pseudo_klocmax`
       * :c:data:`pseudo_n_k`
       * :c:data:`pseudo_v_k`

    Needed by:

    .. hlist::
       :columns: 3

       * :c:data:`ao_pseudo_integrals_local`

 
.. c:var:: double pseudo_dz_kl_transp


    File : :file:`pot_ao_pseudo_ints.irp.f`

    .. code:: fortran

        double precision, allocatable	:: pseudo_v_kl_transp	(pseudo_kmax,0:pseudo_lmax,nucl_num)
        integer, allocatable	:: pseudo_n_kl_transp	(pseudo_kmax,0:pseudo_lmax,nucl_num)
        double precision, allocatable	:: pseudo_dz_kl_transp	(pseudo_kmax,0:pseudo_lmax,nucl_num)


    Transposed arrays for pseudopotentials

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`nucl_num`
       * :c:data:`pseudo_dz_kl`
       * :c:data:`pseudo_kmax`
       * :c:data:`pseudo_lmax`
       * :c:data:`pseudo_n_kl`
       * :c:data:`pseudo_v_kl`

    Needed by:

    .. hlist::
       :columns: 3

       * :c:data:`ao_pseudo_integrals_local`

 
.. c:var:: int pseudo_n_k_transp


    File : :file:`pot_ao_pseudo_ints.irp.f`

    .. code:: fortran

        double precision, allocatable	:: pseudo_v_k_transp	(pseudo_klocmax,nucl_num)
        integer, allocatable	:: pseudo_n_k_transp	(pseudo_klocmax,nucl_num)
        double precision, allocatable	:: pseudo_dz_k_transp	(pseudo_klocmax,nucl_num)


    Transposed arrays for pseudopotentials

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`nucl_num`
       * :c:data:`pseudo_dz_k`
       * :c:data:`pseudo_klocmax`
       * :c:data:`pseudo_n_k`
       * :c:data:`pseudo_v_k`

    Needed by:

    .. hlist::
       :columns: 3

       * :c:data:`ao_pseudo_integrals_local`

 
.. c:var:: int pseudo_n_kl_transp


    File : :file:`pot_ao_pseudo_ints.irp.f`

    .. code:: fortran

        double precision, allocatable	:: pseudo_v_kl_transp	(pseudo_kmax,0:pseudo_lmax,nucl_num)
        integer, allocatable	:: pseudo_n_kl_transp	(pseudo_kmax,0:pseudo_lmax,nucl_num)
        double precision, allocatable	:: pseudo_dz_kl_transp	(pseudo_kmax,0:pseudo_lmax,nucl_num)


    Transposed arrays for pseudopotentials

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`nucl_num`
       * :c:data:`pseudo_dz_kl`
       * :c:data:`pseudo_kmax`
       * :c:data:`pseudo_lmax`
       * :c:data:`pseudo_n_kl`
       * :c:data:`pseudo_v_kl`

    Needed by:

    .. hlist::
       :columns: 3

       * :c:data:`ao_pseudo_integrals_local`

 
.. c:var:: double pseudo_v_k_transp


    File : :file:`pot_ao_pseudo_ints.irp.f`

    .. code:: fortran

        double precision, allocatable	:: pseudo_v_k_transp	(pseudo_klocmax,nucl_num)
        integer, allocatable	:: pseudo_n_k_transp	(pseudo_klocmax,nucl_num)
        double precision, allocatable	:: pseudo_dz_k_transp	(pseudo_klocmax,nucl_num)


    Transposed arrays for pseudopotentials

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`nucl_num`
       * :c:data:`pseudo_dz_k`
       * :c:data:`pseudo_klocmax`
       * :c:data:`pseudo_n_k`
       * :c:data:`pseudo_v_k`

    Needed by:

    .. hlist::
       :columns: 3

       * :c:data:`ao_pseudo_integrals_local`

 
.. c:var:: double pseudo_v_kl_transp


    File : :file:`pot_ao_pseudo_ints.irp.f`

    .. code:: fortran

        double precision, allocatable	:: pseudo_v_kl_transp	(pseudo_kmax,0:pseudo_lmax,nucl_num)
        integer, allocatable	:: pseudo_n_kl_transp	(pseudo_kmax,0:pseudo_lmax,nucl_num)
        double precision, allocatable	:: pseudo_dz_kl_transp	(pseudo_kmax,0:pseudo_lmax,nucl_num)


    Transposed arrays for pseudopotentials

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`nucl_num`
       * :c:data:`pseudo_dz_kl`
       * :c:data:`pseudo_kmax`
       * :c:data:`pseudo_lmax`
       * :c:data:`pseudo_n_kl`
       * :c:data:`pseudo_v_kl`

    Needed by:

    .. hlist::
       :columns: 3

       * :c:data:`ao_pseudo_integrals_local`

 
.. c:var:: double s_half


    File : :file:`ao_overlap.irp.f`

    .. code:: fortran

        double precision, allocatable	:: s_half	(ao_num,ao_num)


    :math:`S^{1/2}`

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`ao_num`
       * :c:data:`ao_overlap`


 
.. c:var:: double s_half_inv


    File : :file:`ao_overlap.irp.f`

    .. code:: fortran

        double precision, allocatable	:: s_half_inv	(AO_num,AO_num)


    :math:`X = S^{-1/2}` obtained by SVD

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`ao_num`
       * :c:data:`ao_overlap`


 
.. c:var:: double s_inv


    File : :file:`ao_overlap.irp.f`

    .. code:: fortran

        double precision, allocatable	:: s_inv	(ao_num,ao_num)


    Inverse of the overlap matrix

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`ao_num`
       * :c:data:`ao_overlap`
       * :c:data:`lin_dep_cutoff`


 
.. c:var:: double _Complex s_inv_complex


    File : :file:`ao_overlap.irp.f`

    .. code:: fortran

        complex*16, allocatable	:: s_inv_complex	(ao_num,ao_num)


    Inverse of the overlap matrix

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`ao_num`
       * :c:data:`ao_overlap_complex`
       * :c:data:`lin_dep_cutoff`


 
 
Subroutines / functions 
----------------------- 
 
.. c:function:: void ao_cart_to_ao_sphe(void)


    File : :file:`ao_spherical.irp.f`

    .. code:: fortran

        subroutine ao_cart_to_ao_sphe(A_ao_cart,LDA_ao_cart,A_ao_sphe,LDA_ao_sphe)


    Transform matrix A from the |AO| cartesian basis to the |AO| spherical basis
    
    :math:`(B^{sc})^T.A^c.B^{sc}`
    
    where :math:`B^{sc}` is :c:data:`ao_cart_to_sphe_coef`,
    the matrix of coefficients from the cartesian AO basis to spherical one,
    and :math:`B^{sc}` is :c:data:`ao_cart_to_sphe_coef_transp`, its transpose.

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`ao_cart_to_sphe_coef`
       * :c:data:`ao_num`
       * :c:data:`ao_sphe_num`

    Called by:

    .. hlist::
       :columns: 3

       * :c:data:`ao_cart_to_sphe_overlap`

    Calls:

    .. hlist::
       :columns: 3

       * :c:func:`dgemm`

 
.. c:function:: void ao_one_e_integral_zero(void)


    File : :file:`screening.irp.f`

    .. code:: fortran

        logical function ao_one_e_integral_zero(i,k)


    Returns .True. if the AO integrals between the |AO|s $i$ and
    $k$ can be taken as zero. No screening when
    $io\_ao\_integrals\_overlap$ is not 'None' (overlap integrals
    read or written to the EZFIO file), when $is\_periodic$, or
    for complex AOs ($use\_cgtos$). Otherwise, zero if
    $ao\_overlap\_abs(i,k) < ao\_one\_e\_integrals\_threshold$.

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`ao_one_e_integrals_threshold`
       * :c:data:`ao_overlap_abs`
       * :c:data:`io_ao_integrals_overlap`
       * :c:data:`is_periodic`
       * :c:data:`use_cgtos`

 
.. c:function:: void ecp_ao_ecp_geom(void)


    File : :file:`test_ecp_kernel.irp.f`

    .. code:: fortran

        subroutine ecp_ao_ecp_geom(i, l_ao, al_min, al_max, ic_best, dist, &
            two_ad, ad2, scrval)


    Geometry of one AO against the ECP centres: its angular momentum
    $|a_i|$, its smallest and largest primitive exponent, and the centre
    that MAXIMISES $2\alpha_{max}|A'-C|$ -- the number the spec's symptom
    table classifies on -- with that centre's $|A'-C|$, $2\alpha|A'-C|$,
    $\alpha A'^2$ and the screen argument
    $\alpha_{min}\max(0,|A'-C|-R_C)^2$ of the (AO, centre) pair.

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`ao_expo_ordered_transp`
       * :c:data:`ao_nucl`
       * :c:data:`ao_num`
       * :c:data:`ao_power`
       * :c:data:`ao_prim_num`
       * :c:data:`nucl_coord`
       * :c:data:`nucl_num`

    Called by:

    .. hlist::
       :columns: 3

       * :c:func:`ecp_cls_line`

    Calls:

    .. hlist::
       :columns: 3

       * :c:func:`ecp_centre_rc`

 
.. c:function:: void ecp_bench(void)


    File : :file:`test_ecp_kernel.irp.f`

    .. code:: fortran

        subroutine ecp_bench(nfail)


    The accuracy/cost pair of the assembled matrix on this EZFIO:
    $time\_ao\_matrix$ with the parameters actually used, and the
    measured sensitivity to the truncation ($L \to L+2$, $\lambda \to
    \lambda + 2$, $nr \to 2nr$) and to $L$ itself, each as
    $max|\Delta|$ per matrix part, next to the wall time it costs.
    All timings are single threaded runs of the same call.

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`ao_num`
       * :c:data:`ao_power`
       * :c:data:`pseudo_lmax`

    Called by:

    .. hlist::
       :columns: 3

       * :c:func:`ecp_kernel_run`

    Calls:

    .. hlist::
       :columns: 3

       * :c:func:`ecp_bench_run`
       * :c:func:`ecp_defaults`
       * :c:func:`ecp_mat_maxdiff`
       * :c:func:`ecp_offcentre_check`

 
.. c:function:: void ecp_bench_run(void)


    File : :file:`test_ecp_kernel.irp.f`

    .. code:: fortran

        subroutine ecp_bench_run(lam, iloc, nrm, rcf, scr, ml, mnl, status, nq, &
            peak, ncen, ngemm, tsec)


    One timed $ecp\_ao\_matrix$ call on the EZFIO's own data, with the
    $G$ table rebuilt for the requested truncation. A callee of its own
    so that the wall-time brackets hold only the assembly: IRPF90
    provides every provider this scope reads at its entry, before the
    first statement.

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`ao_coef_normalized_ordered_transp`
       * :c:data:`ao_expo_ordered_transp`
       * :c:data:`ao_nucl`
       * :c:data:`ao_num`
       * :c:data:`ao_power`
       * :c:data:`ao_prim_num`
       * :c:data:`ao_prim_num_max`
       * :c:data:`nucl_coord`
       * :c:data:`nucl_num`
       * :c:data:`pseudo_v_k_transp`
       * :c:data:`pseudo_v_kl_transp`
       * :c:data:`pseudo_klocmax`
       * :c:data:`pseudo_kmax`
       * :c:data:`pseudo_lmax`
       * :c:data:`pseudo_v_k_transp`
       * :c:data:`pseudo_v_kl_transp`
       * :c:data:`pseudo_v_k_transp`
       * :c:data:`pseudo_v_kl_transp`

    Called by:

    .. hlist::
       :columns: 3

       * :c:func:`ecp_bench`
       * :c:func:`ecp_sweep`
       * :c:func:`ecp_tagged_dump`
       * :c:func:`ecp_task3_study`

    Calls:

    .. hlist::
       :columns: 3

       * :c:func:`ecp_ao_matrix`
       * :c:func:`ecp_build_g_table`
       * :c:func:`ecp_g_info`
       * :c:func:`wall_time`

 
.. c:function:: void ecp_binding_pairs(void)


    File : :file:`test_ecp_kernel.irp.f`

    .. code:: fortran

        subroutine ecp_binding_pairs(nshow)


    The pairs the l truncation actually has to resolve, enumerated from
    the data instead of summarised: the $nshow$ largest $\alpha A'^2$
    over the (AO, primitive, ECP centre) triples that SURVIVE the
    screen, with $2\alpha A'$ next to them. A triple survives when
    $\alpha_{min}\max(0,|A-C|-R_C)^2 \le screen$, exactly the test of
    $ecp\_ao\_matrix$.
    
    $A' = A_i - C$ and $\alpha$ is a primitive exponent. The centre's
    own AOs have $A' = 0$ and cannot bind (they are exact at any l);
    what binds is an AO away from the centre, so this table is the
    configuration-by-configuration comparison between two systems --
    cu4big's largest $\alpha A'^2$ against CuH's.

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`ao_expo_ordered_transp`
       * :c:data:`ao_nucl`
       * :c:data:`ao_num`
       * :c:data:`ao_power`
       * :c:data:`ao_prim_num`
       * :c:data:`nucl_coord`
       * :c:data:`nucl_num`

    Called by:

    .. hlist::
       :columns: 3

       * :c:func:`ecp_task3_study`

    Calls:

    .. hlist::
       :columns: 3

       * :c:func:`ecp_centre_rc`

 
.. c:function:: void ecp_centre_rc(void)


    File : :file:`test_ecp_kernel.irp.f`

    .. code:: fortran

        subroutine ecp_centre_rc(ic, rcf, rc, nterm)


    The box radius of one centre, $R_C = \max_k \sqrt{rcf/\zeta_k}$ over
    its Gaussian terms with a non-zero coefficient, built exactly as
    $ecp\_ao\_matrix$ builds it, plus the number of such terms:
    $nterm = 0$ means the centre carries no ECP at all.

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`pseudo_v_k_transp`
       * :c:data:`pseudo_v_kl_transp`
       * :c:data:`pseudo_klocmax`
       * :c:data:`pseudo_kmax`
       * :c:data:`pseudo_lmax`
       * :c:data:`pseudo_v_k_transp`
       * :c:data:`pseudo_v_kl_transp`

    Called by:

    .. hlist::
       :columns: 3

       * :c:func:`ecp_ao_ecp_geom`
       * :c:func:`ecp_binding_pairs`

 
.. c:function:: void ecp_cls_line(void)


    File : :file:`test_ecp_kernel.irp.f`

    .. code:: fortran

        subroutine ecp_cls_line(tag, rank, i, j, idev)


    One row of the spec's task-6 classification table: the element
    $(i,j)$, its deviation, and for each of the two AOs the numbers that
    say which row of the symptom table it belongs to -- the angular
    momentum, the largest primitive exponent, the binding centre, its
    $|A'-C|$, $2\alpha|A'-C|$ and $\alpha A'^2$.
    
    The centre reported is, per AO, the one that maximises
    $2\alpha|A'-C|$: an element of a molecule with several ECP centres
    mixes them, so there is no single centre for the pair, and reporting
    each AO's own worst centre is the information the classification
    needs.

    Called by:

    .. hlist::
       :columns: 3

       * :c:func:`ecp_golden_classify`
       * :c:func:`ecp_worst_vs_ref`

    Calls:

    .. hlist::
       :columns: 3

       * :c:func:`ecp_ao_ecp_geom`

 
.. c:function:: void ecp_compute_local(void)


    File : :file:`test_ecp.irp.f`

    .. code:: fortran

        subroutine ecp_compute_local


    Compute $ao\_pseudo\_integrals\_local$, and nothing else.
    
    Its own procedure so that the provider call stays where it is written:
    see the note on IRPF90 scoping in the doc of $test\_ecp$.

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`ao_pseudo_integrals_local`

    Called by:

    .. hlist::
       :columns: 3

       * :c:func:`test_ecp`

 
.. c:function:: void ecp_compute_nonlocal(void)


    File : :file:`test_ecp.irp.f`

    .. code:: fortran

        subroutine ecp_compute_nonlocal


    Compute $ao\_pseudo\_integrals\_non\_local$, and nothing else.

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`ao_pseudo_integrals_local`

    Called by:

    .. hlist::
       :columns: 3

       * :c:func:`test_ecp`

 
.. c:function:: void ecp_criterion_report(void)


    File : :file:`test_ecp_kernel.irp.f`

    .. code:: fortran

        subroutine ecp_criterion_report(nfail)


    Criterion (A) as the data sees it, printed before anything is
    computed: the lambda it asks for, the l content it implies, whether
    it hit the cap, the tolerance it was asked to meet, and the
    (AO, centre, primitive) triple that SET the value, with its
    $\alpha$, $|A'-C|$, $z = 2\alpha|A'|R_C$ and $\alpha A'^2$.
    
    The binding triple is the whole point of printing it: on CuH it is an
    H 1s primitive seen from the Cu centre, not the Cu f AO seen from the
    H centre, and $\alpha A'^2$ ranks those two the other way round. A
    criterion that is only asserted cannot be checked against the system
    it was calibrated on.
    
    The tolerance is also run at $10^{-15}$ and reported
    ($ecp\_lambda\_max\_at\_1e-15$): if a fixture needed the tighter
    value, the CONSTANT would be tightened, not the sweep. The check is
    that the four fixtures converge at $10^{-14}$ with margin.

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`ao_coef_normalized_ordered_transp`
       * :c:data:`ao_expo_ordered_transp`
       * :c:data:`ao_nucl`
       * :c:data:`ao_num`
       * :c:data:`ao_power`
       * :c:data:`ao_prim_num`
       * :c:data:`ao_prim_num_max`
       * :c:data:`nucl_coord`
       * :c:data:`nucl_num`
       * :c:data:`pseudo_v_k_transp`
       * :c:data:`pseudo_v_kl_transp`
       * :c:data:`pseudo_klocmax`
       * :c:data:`pseudo_kmax`
       * :c:data:`pseudo_lmax`
       * :c:data:`pseudo_v_k_transp`
       * :c:data:`pseudo_v_kl_transp`
       * :c:data:`pseudo_v_k_transp`
       * :c:data:`pseudo_v_kl_transp`

    Called by:

    .. hlist::
       :columns: 3

       * :c:func:`ecp_kernel_run`

    Calls:

    .. hlist::
       :columns: 3

       * :c:func:`ecp_defaults`
       * :c:func:`ecp_lambda_criterion`

 
.. c:function:: void ecp_defaults(void)


    File : :file:`test_ecp_kernel.irp.f`

    .. code:: fortran

        subroutine ecp_defaults(lam, iloc, nrm, rcf, scr, capped, lmax_ao)


    The calibrated parameter set of the module, called with the EZFIO's
    own data: criterion (A) needs the AO exponents, the AO centres, the
    AO powers and every ECP term, so this is the one place where the
    program knows the interface of $ecp\_default\_params$.
    
    $stop\_if\_capped = .false.$: a capped criterion is a $FAIL$ that this
    program reports with its numbers (lambda, the binding pair, the cap)
    and then exits on, not a silent abort inside the module. A production
    caller leaves the optional argument out and gets the explicit
    $error\ stop$ instead.

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`ao_coef_normalized_ordered_transp`
       * :c:data:`ao_expo_ordered_transp`
       * :c:data:`ao_nucl`
       * :c:data:`ao_num`
       * :c:data:`ao_power`
       * :c:data:`ao_prim_num`
       * :c:data:`ao_prim_num_max`
       * :c:data:`nucl_coord`
       * :c:data:`nucl_num`
       * :c:data:`pseudo_v_k_transp`
       * :c:data:`pseudo_v_kl_transp`
       * :c:data:`pseudo_klocmax`
       * :c:data:`pseudo_kmax`
       * :c:data:`pseudo_lmax`
       * :c:data:`pseudo_v_k_transp`
       * :c:data:`pseudo_v_kl_transp`
       * :c:data:`pseudo_v_k_transp`
       * :c:data:`pseudo_v_kl_transp`

    Called by:

    .. hlist::
       :columns: 3

       * :c:func:`ecp_bench`
       * :c:func:`ecp_criterion_report`
       * :c:func:`ecp_selfref_report`
       * :c:func:`ecp_tagged_dump`
       * :c:func:`ecp_task3_study`
       * :c:func:`ecp_truncation_from_ezfio`

    Calls:

    .. hlist::
       :columns: 3

       * :c:func:`ecp_default_params`

 
.. c:function:: void ecp_dump(void)


    File : :file:`test_ecp.irp.f`

    .. code:: fortran

        subroutine ecp_dump


    Print the ECP configuration as `INFO` lines and the three full square
    |AO| matrices as `TAG i j value` lines.
    
    $ecp\_centers$ counts the nuclei carrying at least one non-zero local
    or non-local coefficient. `INFO do_pseudo` is printed as the literal
    `+T` or `+F`, so that a shell test can match it with a plain `grep`.

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`ao_num`
       * :c:data:`ao_pseudo_integrals`
       * :c:data:`ao_pseudo_integrals_local`
       * :c:data:`do_pseudo`
       * :c:data:`nucl_num`
       * :c:data:`pseudo_klocmax`
       * :c:data:`pseudo_kmax`
       * :c:data:`pseudo_lmax`
       * :c:data:`pseudo_v_k`
       * :c:data:`pseudo_v_kl`

    Called by:

    .. hlist::
       :columns: 3

       * :c:func:`test_ecp`

 
.. c:function:: void ecp_gdeg_required(void)


    File : :file:`test_ecp_kernel.irp.f`

    .. code:: fortran

        subroutine ecp_gdeg_required(lmax_l, lambda_max, pmax, gdeg)


    The largest $|p|+l+\lambda$ that the selection rule of $G$ actually
    reaches over the ranges $l \le L$, $\lambda \le \lambda_{max}$,
    $|p| \le p_{max}$: computed from the data, not from a formula.
    $G$ vanishes unless $l+\lambda+|p|$ is even and $|l-\lambda| \le |p|$.

    Called by:

    .. hlist::
       :columns: 3

       * :c:func:`ecp_kernel_run`

 
.. c:function:: void ecp_golden_check(void)


    File : :file:`test_ecp_kernel.irp.f`

    .. code:: fortran

        subroutine ecp_golden_check(ml, mnl, rfl, rfn, nfail)


    Acceptance (b), the golden fixture with an ENUMERATED exception list.
    
    Two assertions, in this order:
    
     (a) PRIMARY, and independent of the golden: the default truncation
         against the converged reference (lambda_ref, L_ref, 2nr, rc 60,
         screen 60) must agree to $10^{-12}$ relative. That is the check
         that says the kernel is right; the golden only says how far the
         legacy kernel is from it.
     (b) new against the golden: every element must agree to
         $10^{-8}$ EXCEPT the ones listed in the fixtures
         `<golden>.exceptions` file, which are the elements where the
         LEGACY truncation is measurably off the converged answer. On a
         listed element the requirement is not "small" but "ours equals
         the reference": $|new-ref| \le 10^{-12}$ and the observed
         $|new-golden|$ equal to the $|ref-golden|$ stored in the list
         within 20%. The list is evidence, so it is neither widened nor
         deleted: an unlisted element above the tolerance is a $FAIL$, and
         so is a listed element that no longer disagrees (a stale list
         would hide a regression), and so is a listed element whose
         stored deviation no longer matches the measurement.
    
    The exception file is derived from ECP_GOLDEN (suffix .golden ->
    .exceptions) and may be absent: then the list is empty, which is what
    the cu / i / h2o fixtures use. Format, free form, '#' comments:
    
        ECPNL  i  j  |ref-golden|   <reason, ignored>
    
    The same key as the tagged dump ($tag$, $i$, $j$), so the list is
    checked against the file it excuses, not against a matrix index.

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`ao_num`

    Called by:

    .. hlist::
       :columns: 3

       * :c:func:`ecp_task3_study`

    Calls:

    .. hlist::
       :columns: 3

       * :c:func:`get_environment_variable`

 
.. c:function:: void ecp_golden_classify(void)


    File : :file:`test_ecp_kernel.irp.f`

    .. code:: fortran

        subroutine ecp_golden_classify(tag, ml, mnl)


    The spec's task-6 classification table, on request: with the
    ENVIRONMENT variable $ECP\_GOLDEN$ set to a golden fixture,
    $test\_ecp\_kernel$ compares its two matrices with that file (its
    $ECPL$/$ECPNL$ lines; $ECP$ is their sum and adds nothing) and
    prints
    
      - the raw $max|d|$ of each part and the number of elements the
        acceptance rule ($|d| > tol$ and $> 10^{-12}|new|$) rejects,
      - the 20 largest deviations, local and non-local together, each
        with the numbers of the spec's symptom table: $|d|$ next to
        $2\alpha|A'-C|$ and $\alpha A'^2$ of both AOs, their angular
        momentum and the binding centre index.
    
    $tag$ prefixes every line, so the same table can be printed for the
    default matrices ($golden$), for the converged reference
    ($golden\_ref$: that is the number that says whether a golden
    difference is legacy's truncation or the default's), and for any
    other pair.
    
    The environment is the only key an optional diagnostic may use: argv
    belongs to $qp\_run$, whose argv(1) is the EZFIO. This block only
    ADDS $INFO$ lines, so no diff ever sees it.

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`ao_num`

    Called by:

    .. hlist::
       :columns: 3

       * :c:func:`ecp_tagged_dump`
       * :c:func:`ecp_task3_study`

    Calls:

    .. hlist::
       :columns: 3

       * :c:func:`ecp_cls_line`
       * :c:func:`get_environment_variable`

 
.. c:function:: void ecp_grid_from_utils(void)


    File : :file:`test_ecp_kernel.irp.f`

    .. code:: fortran

        subroutine ecp_grid_from_utils(nmax, n, u, w, wraw)


    The Lebedev grid of the utils providers as unit vectors $u$ and
    weights normalised so that $\int d\Omega f = 4\pi \sum_i w_i f_i$.
    
    MEASURED convention of the utils provider (nothing in the tree read
    these arrays before, so it was undocumented): the two columns are
    DEGREES and the first one is the AZIMUTH, the second the POLAR angle,
    i.e. $u = (\sin\varphi\cos\theta, \sin\varphi\sin\theta,
    \cos\varphi)$ with $\theta$ = theta_... and $\varphi$ = phi_...
    Taking the names at face value ($z = \cos\theta$) gives a distorted
    set whose moments are wrong by 2.2 instead of 3e-14; with the pairing
    above the rule integrates $\Omega_p$ to 3e-14 for $|p| \le 8$.

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`n_points_integration_angular_lebedev`
       * :c:data:`theta_angular_integration_lebedev`
       * :c:data:`theta_angular_integration_lebedev`
       * :c:data:`theta_angular_integration_lebedev`

    Called by:

    .. hlist::
       :columns: 3

       * :c:func:`ecp_kernel_run`

 
.. c:function:: void ecp_kernel_run(void)


    File : :file:`test_ecp_kernel.irp.f`

    .. code:: fortran

        subroutine ecp_kernel_run(nfail)


    Run every check of task 2 and print the `INFO`/`FAIL` lines.

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`degree_max_integration_lebedev`

    Called by:

    .. hlist::
       :columns: 3

       * :c:func:`test_ecp_kernel`

    Calls:

    .. hlist::
       :columns: 3

       * :c:func:`ecp_bench`
       * :c:func:`ecp_build_g_table`
       * :c:func:`ecp_check_g_closed`
       * :c:func:`ecp_check_g_lebedev`
       * :c:func:`ecp_check_g_symmetry`
       * :c:func:`ecp_check_g_zeros`
       * :c:func:`ecp_check_s_lambda`
       * :c:func:`ecp_check_s_regimes`
       * :c:func:`ecp_check_s_spec_form`
       * :c:func:`ecp_check_ylm`
       * :c:func:`ecp_criterion_report`
       * :c:func:`ecp_g_info`
       * :c:func:`ecp_g_set_builder`
       * :c:func:`ecp_gdeg_required`
       * :c:func:`ecp_grid_from_utils`
       * :c:func:`ecp_rule_moment`
       * :c:func:`ecp_selfref_report`
       * :c:func:`ecp_set_g_builder`
       * :c:func:`ecp_set_g_builder_restore`
       * :c:func:`ecp_task3_study`
       * :c:func:`ecp_task4_checks`
       * :c:func:`ecp_truncation_from_ezfio`
       * :c:func:`wall_time`

 
.. c:function:: void ecp_mat_maxdiff(void)


    File : :file:`test_ecp_kernel.irp.f`

    .. code:: fortran

        subroutine ecp_mat_maxdiff(ml0, mnl0, ml1, mnl1, dl, dnl, mxe)


    max |difference| of two $ao\_num \times ao\_num$ matrices, local and
    non-local separately, and the largest element of the reference.

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`ao_num`

    Called by:

    .. hlist::
       :columns: 3

       * :c:func:`ecp_bench`

 
.. c:function:: void ecp_mat_rel(void)


    File : :file:`test_ecp_kernel.irp.f`

    .. code:: fortran

        subroutine ecp_mat_rel(ml0, mnl0, ml1, mnl1, rl, rn)


    $max|d|/max|element|$ of two matrix pairs, separately for the local
    and the non-local part. Each part is normalised by its own largest
    element, which is what makes the numbers comparable between a
    single-atom fixture and the 316-AO timing system.

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`ao_num`

    Called by:

    .. hlist::
       :columns: 3

       * :c:func:`ecp_sweep`
       * :c:func:`ecp_task3_study`

 
.. c:function:: void ecp_off_addpair(void)


    File : :file:`test_ecp_kernel.irp.f`

    .. code:: fortran

        subroutine ecp_off_addpair(pi, pj, npair, i, j)


    Add the ordered pair $(min(i,j), max(i,j))$ to the list if it is not
    already there and the list has room.

    Called by:

    .. hlist::
       :columns: 3

       * :c:func:`ecp_offcentre_check`

 
.. c:function:: void ecp_off_ao(void)


    File : :file:`test_ecp_kernel.irp.f`

    .. code:: fortran

        subroutine ecp_off_ao(r, u, ac, pw, alpha, coef, np, val)


    One contracted AO at the point $C + r u$, given $ac = A - C$ (the
    AO centre relative to the ECP centre), its powers, exponents,
    coefficients and primitive count. The same convention as the kernel:
    normalized Cartesian Gaussian, $e^{-\alpha |x-A|^2}$.

    Called by:

    .. hlist::
       :columns: 3

       * :c:func:`ecp_off_pair`

 
.. c:function:: void ecp_off_pair(void)


    File : :file:`test_ecp_kernel.irp.f`

    .. code:: fortran

        subroutine ecp_off_pair(i, j, nct, nphi, nr, rcf, vl, vnl)


    The DIRECT quadrature of one matrix element, local and non-local,
    summed over every live ECP centre. $nct$ Gauss-Legendre nodes in
    $\cos\theta$ times $nphi$ uniform trapezoid nodes in $\phi$, with
    weights $w_q = w_{GL}/(2 nphi)$ so that $\int d\Omega f = 4\pi \sum_q
    w_q f_q$; $nr$ Gauss-Legendre radial nodes on $[0,
    \sqrt{rcf/z_{min}}]$ of the centre.

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`ao_coef_normalized_ordered_transp`
       * :c:data:`ao_expo_ordered_transp`
       * :c:data:`ao_nucl`
       * :c:data:`ao_num`
       * :c:data:`ao_power`
       * :c:data:`ao_prim_num`
       * :c:data:`ao_prim_num_max`
       * :c:data:`nucl_coord`
       * :c:data:`nucl_num`
       * :c:data:`pseudo_v_k_transp`
       * :c:data:`pseudo_v_kl_transp`
       * :c:data:`pseudo_klocmax`
       * :c:data:`pseudo_kmax`
       * :c:data:`pseudo_lmax`
       * :c:data:`pseudo_v_k_transp`
       * :c:data:`pseudo_v_kl_transp`
       * :c:data:`pseudo_v_k_transp`
       * :c:data:`pseudo_v_kl_transp`

    Called by:

    .. hlist::
       :columns: 3

       * :c:func:`ecp_offcentre_check`

    Calls:

    .. hlist::
       :columns: 3

       * :c:func:`ecp_gl_nodes`
       * :c:func:`ecp_gl_rule`
       * :c:func:`ecp_off_ao`
       * :c:func:`ecp_off_zmin`

 
.. c:function:: void ecp_off_zmin(void)


    File : :file:`test_ecp_kernel.irp.f`

    .. code:: fortran

        subroutine ecp_off_zmin(ic, zmin)


    The smallest live zeta of one centre (0 when the centre has no live
    local or non-local term), the kernel's own box rule
    $r_{box} = \sqrt{rcf/z_{min}}$.

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`pseudo_v_k_transp`
       * :c:data:`pseudo_v_kl_transp`
       * :c:data:`pseudo_klocmax`
       * :c:data:`pseudo_kmax`
       * :c:data:`pseudo_lmax`
       * :c:data:`pseudo_v_k_transp`
       * :c:data:`pseudo_v_kl_transp`

    Called by:

    .. hlist::
       :columns: 3

       * :c:func:`ecp_off_pair`

 
.. c:function:: void ecp_offcentre_check(void)


    File : :file:`test_ecp_kernel.irp.f`

    .. code:: fortran

        subroutine ecp_offcentre_check(nfail, m0l, m0n)


    Direct quadrature of a few genuinely off-centre elements against the
    kernel's default matrices $m0l, m0n$ (the parameters of
    $ecp\_default\_params$). The pair selection is deterministic:
    
    - live ECP centres are the nuclei with at least one live local or
      non-local term; none -> $INFO\ offcentre\_skipped\ 1$, no failure;
    - their ECP centre icp is the live centre with the largest total
      $\sum |v|$ that has at least one AO on another centre;
    - the off-centre AO list `off` is the sorted AO indices with
      $ao\_nucl \ne icp$, and up to four ordered pairs $(i \le j)$ are
      taken: $(off_1,off_1)$, $(off_1,off_2)$, $(on_1,off_1)$ (mixed,
      $on_1$ the first AO ON icp) and $(off_1,off_n)$.
    
    Grid: 30 x 60 x 200, rcf = 60 (measured converged to ~1e-14 in the
    dev harness against 48 x 96 x 400, rcf = 90). The first pair is
    also run on the 40 x 80 x 300, rcf = 90 grid and the difference
    printed as INFO only (not a pass criterion). Pass criterion: both
    parts of EVERY selected pair within 1e-10 absolute of the kernel.

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`ao_coef_normalized_ordered_transp`
       * :c:data:`ao_expo_ordered_transp`
       * :c:data:`ao_nucl`
       * :c:data:`ao_num`
       * :c:data:`ao_power`
       * :c:data:`ao_prim_num`
       * :c:data:`ao_prim_num_max`
       * :c:data:`nucl_coord`
       * :c:data:`nucl_num`
       * :c:data:`pseudo_v_k_transp`
       * :c:data:`pseudo_v_kl_transp`
       * :c:data:`pseudo_klocmax`
       * :c:data:`pseudo_kmax`
       * :c:data:`pseudo_lmax`
       * :c:data:`pseudo_v_k_transp`
       * :c:data:`pseudo_v_kl_transp`
       * :c:data:`pseudo_v_k_transp`
       * :c:data:`pseudo_v_kl_transp`

    Called by:

    .. hlist::
       :columns: 3

       * :c:func:`ecp_bench`

    Calls:

    .. hlist::
       :columns: 3

       * :c:func:`ecp_off_addpair`
       * :c:func:`ecp_off_pair`

 
.. c:function:: void ecp_rule_moment(void)


    File : :file:`test_ecp_kernel.irp.f`

    .. code:: fortran

        subroutine ecp_rule_moment(n, u, w, pmax, maxdev)


    The rule against the only closed form valid at any degree:
    $4\pi \sum_i w_i u_i^p = \Omega_p$ for every $|p| \le p_{max}$.

    Called by:

    .. hlist::
       :columns: 3

       * :c:func:`ecp_kernel_run`

 
.. c:function:: void ecp_samecentre_check(void)


    File : :file:`test_ecp_kernel.irp.f`

    .. code:: fortran

        subroutine ecp_samecentre_check(nfail)


    The spec's closed-form section, for one primitive per AO on the ECP
    centre itself ($A = B = C$). No EZFIO data: the system is built here.
    
      local    <a,alpha|V_loc|b,beta> = sum_k v_k Omega_(a+b)
                 I(|a+b|+n_k+2, alpha+beta+zeta_k)
      nonlocal <a,alpha|V_l P_l|b,beta> = sum_k v_kl sum_m A_lm(a) A_lm(b)
                 I(|a+b|+n_kl+2, alpha+beta+zeta_kl)
      A_lm(p) = int dOmega u^p Y_lm(u) = sqrt(4 pi) G^{lm}_{00p}
    
    With $A' = 0$ only $\lambda = 0$ survives, so any lam_max is exact
    here and the check isolates the operator normalization (the 4 pi,
    2l+1 and sqrt(4 pi) bookkeeping) that no golden diff can see.

    Called by:

    .. hlist::
       :columns: 3

       * :c:func:`ecp_task4_checks`

    Calls:

    .. hlist::
       :columns: 3

       * :c:func:`ecp_ao_matrix`
       * :c:func:`ecp_build_g_table`

 
.. c:function:: void ecp_selfref_report(void)


    File : :file:`test_ecp_kernel.irp.f`

    .. code:: fortran

        subroutine ecp_selfref_report(nfail)


    The SELF-REFERENTIAL lambda criterion (user decision 2026-12-15), on
    this EZFIO's own data: grow lambda until the weighted projection
    stops moving at $ecp\_def\_tol\_lambda$, measured on the radial
    grid, the ECP weight and the (AO, centre) pairs
    $ecp\_ao\_matrix$ itself uses.
    
    It brings its own probe table (the ladder needs
    $l \le \lambda + l_{max}(AO)$) and GROWS it: the first probe is the
    first rung of $ecp\_def\_lam\_ladder$ at or above 16, and while the
    criterion is capped the table is rebuilt at the next rung
    (16 -> 18 -> 20 -> ...) and the criterion rerun, until it converges
    or the ladder reaches $ecp\_def\_lam\_cap$. On cu/i the first probe
    already converges (lambda = 2, capped = 0); on CuH, on the kernel's
    normalised AO coefficients, the ladder converges only at the cap
    (lambda = 40, l_loc = 43), worse than criterion (A)'s 32/35 -- the
    dev-harness answer 20 came from the unnormalised ao_coef.
    
    Every result has its own variables: the self-referential values are
    $lam\_s, capped\_s$ and the criterion (A) values $lam\_a,
    capped\_a$, so the capped FAIL below tests the self-referential one
    and the assembly timing uses the self-referential lambda.
    
    The LAST probe table $(lam+l_{max}(AO), lam, pmax)$ is exactly the
    table $ecp\_ao\_matrix$ needs at the self-ref parameters, so the
    assembly reuses it and no second table is built here. It does NOT
    change the defaults in this round: the numbers are the arbitration
    evidence, and which criterion the defaults freeze is the user's
    decision.

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`ao_coef_normalized_ordered_transp`
       * :c:data:`ao_expo_ordered_transp`
       * :c:data:`ao_nucl`
       * :c:data:`ao_num`
       * :c:data:`ao_power`
       * :c:data:`ao_prim_num`
       * :c:data:`ao_prim_num_max`
       * :c:data:`nucl_coord`
       * :c:data:`nucl_num`
       * :c:data:`pseudo_v_k_transp`
       * :c:data:`pseudo_v_kl_transp`
       * :c:data:`pseudo_klocmax`
       * :c:data:`pseudo_kmax`
       * :c:data:`pseudo_lmax`
       * :c:data:`pseudo_v_k_transp`
       * :c:data:`pseudo_v_kl_transp`
       * :c:data:`pseudo_v_k_transp`
       * :c:data:`pseudo_v_kl_transp`

    Called by:

    .. hlist::
       :columns: 3

       * :c:func:`ecp_kernel_run`

    Calls:

    .. hlist::
       :columns: 3

       * :c:func:`ecp_ao_matrix`
       * :c:func:`ecp_build_g_table_ex`
       * :c:func:`ecp_defaults`
       * :c:func:`ecp_g_get_builder`
       * :c:func:`ecp_g_info`
       * :c:func:`ecp_lambda_criterion`
       * :c:func:`ecp_lambda_selfref`
       * :c:func:`wall_time`

 
.. c:function:: void ecp_set_g_builder(void)


    File : :file:`test_ecp_kernel.irp.f`

    .. code:: fortran

        subroutine ecp_set_g_builder()


    The G builder of this run: the route (0 = the moved legacy $bigI$,
    1 = the angular PRODUCT rule, 2 = hybrid) and the hybrid hand-over
    degree, both overridable from the environment:
    
        ECP_G_BUILDER=0|1|2      ECP_G_DEG_MAX=<n>
    
    Defaults are the module's $ecp\_def\_g\_mode$ /
    $ecp\_def\_g\_deg\_max$. The program prints what it used
    ($INFO\ g\_builder$, $INFO\ g\_deg\_max$), so a run is
    self-describing and the arbitration can be re-measured without a
    rebuild. Stateless by design: $ecp\_set\_g\_builder\_restore$ is
    the same code path.

    Called by:

    .. hlist::
       :columns: 3

       * :c:func:`ecp_kernel_run`
       * :c:func:`ecp_set_g_builder_restore`

    Calls:

    .. hlist::
       :columns: 3

       * :c:func:`ecp_g_get_builder`
       * :c:func:`ecp_g_set_builder`
       * :c:func:`get_environment_variable`

 
.. c:function:: void ecp_set_g_builder_restore(void)


    File : :file:`test_ecp_kernel.irp.f`

    .. code:: fortran

        subroutine ecp_set_g_builder_restore()


    Put back the builder this run was started with (the same
    environment-driven code path, no printed line).

    Called by:

    .. hlist::
       :columns: 3

       * :c:func:`ecp_kernel_run`

    Calls:

    .. hlist::
       :columns: 3

       * :c:func:`ecp_set_g_builder`

 
.. c:function:: void ecp_set_lebedev_21(void)


    File : :file:`test_ecp_kernel.irp.f`

    .. code:: fortran

        subroutine ecp_set_lebedev_21


    Raise the Lebedev rule from the DFT default (degree 15, 86 points) to
    degree 21 (170 points).
    
    $degree\_max\_integration\_lebedev$ is a provider with a hard coded
    value, so it is assigned here and then $TOUCH$ed: TOUCH is the IRPF90
    idiom for a value assigned by hand outside its provider. It flags the
    dependents ($n\_points\_integration\_angular\_lebedev$ and the three
    grid arrays) stale and marks the touched entity built, so the
    dependents rebuild at degree 21 and no later provide resets it to 15.
    `git grep degree_max_integration_lebedev src/` finds no other reader,
    so this cannot change another module's behaviour.

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`degree_max_integration_lebedev`

    Called by:

    .. hlist::
       :columns: 3

       * :c:func:`test_ecp_kernel`

    Touches:

    .. hlist::
       :columns: 3

       * :c:data:`degree_max_integration_lebedev`

 
.. c:function:: void ecp_sweep(void)


    File : :file:`test_ecp_kernel.irp.f`

    .. code:: fortran

        subroutine ecp_sweep(tag, lam, iloc, nrm, rcf, scr, m0l, m0n, m1l, &
            m1n, nfail)


    One run of the study, against the default run: the parameter set is
    the default one with a single value changed, and the report is
    $max|d|/max|element|$ of the local and the non-local matrix, the
    wall time, and the number of dgemm calls.

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`ao_num`
       * :c:data:`pseudo_klocmax`
       * :c:data:`pseudo_kmax`

    Called by:

    .. hlist::
       :columns: 3

       * :c:func:`ecp_task3_study`

    Calls:

    .. hlist::
       :columns: 3

       * :c:func:`ecp_bench_run`
       * :c:func:`ecp_mat_rel`
       * :c:func:`ecp_zero_check`

 
.. c:function:: void ecp_tagged_dump(void)


    File : :file:`test_ecp_kernel.irp.f`

    .. code:: fortran

        subroutine ecp_tagged_dump()


    The three tagged matrices of the EZFIO in use, ALWAYS printed, in
    `test_ecp`'s exact field widths, so that one invocation under the
    standard convention -- `qp_run test_ecp_kernel <ezfio>` -- is both
    the self-check and the acceptance-B golden diff. See the note in the
    doc of $test\_ecp\_kernel$: an output mode keyed on argv(1) cannot
    work, because argv(1) is the EZFIO directory.
    
    The matrices are the production kernel's, at the calibrated defaults
    ($ecp\_default\_params$). Every timing and sweep table is printed
    before this, so filtering the tagged lines out of a long run loses
    none of the numbers.

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`ao_num`
       * :c:data:`ao_power`
       * :c:data:`pseudo_lmax`

    Called by:

    .. hlist::
       :columns: 3

       * :c:func:`test_ecp_kernel`

    Calls:

    .. hlist::
       :columns: 3

       * :c:func:`ecp_bench_run`
       * :c:func:`ecp_defaults`
       * :c:func:`ecp_golden_classify`

 
.. c:function:: void ecp_task3_study(void)


    File : :file:`test_ecp_kernel.irp.f`

    .. code:: fortran

        subroutine ecp_task3_study(nfail)


    The task-3 study, on the EZFIO in use and through the arguments-only
    interface of $ecp\_ao\_matrix$:
    
     - the converged reference: $\lambda_{max}+4$, $L_{loc} = L_{ref}$,
       $2nr$, $rc\_factor = 60$, $screen = 60$, AND the proof that it is
       converged: $L_{ref}$ against $L_{ref}+4$ has to be below
       $10^{-12}$ before any plateau of the table below is called a
       convergence. (Both out-of-tree estimates of $l\_loc$ in this
       project were void -- one on a wrong $G$ zero rule and a wrong
       lambda lower bound -- so the reference is measured, never
       assumed.)
     - the accuracy of the calibrated defaults and of the provisional
       bound $L_{loc} = \lambda_{max}+l_{max}(AO)$, both against it;
     - one parameter at a time away from the defaults ($\lambda+4$,
       $L+2$, $nr\times 2$, $rc\_factor$ 60 and 30, $screen$ 60 and 30),
       each as $max|d|/max|element|$ of the local and of the non-local
       matrix;
     - the $L_{loc}$ table, $2 \le L \le 20$, each row giving the change
       to $L+2$, the change to the reference, and the wall time of the
       $L$ run, on BOTH matrix parts;
     - the binding pair: the largest $\alpha A'^2$ (and $2\alpha A'$)
       among the (AO, primitive, centre) triples that survive the screen,
       and the worst element of the default truncation against the
       reference, with the same geometry next to it -- the two tables,
       from two systems, are then comparable configuration by
       configuration;
     - bitwise zeros for an all-electron EZFIO, under every one of those
       parameter sets.
    
    Any relative change above $ecp\_tol\_sweep$ is a $FAIL$: the defaults
    are accepted only if every AO element is stable to 1e-12.

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`ao_num`
       * :c:data:`ao_power`
       * :c:data:`pseudo_klocmax`
       * :c:data:`pseudo_kmax`
       * :c:data:`pseudo_lmax`

    Called by:

    .. hlist::
       :columns: 3

       * :c:func:`ecp_kernel_run`

    Calls:

    .. hlist::
       :columns: 3

       * :c:func:`ecp_bench_run`
       * :c:func:`ecp_binding_pairs`
       * :c:func:`ecp_defaults`
       * :c:func:`ecp_golden_check`
       * :c:func:`ecp_golden_classify`
       * :c:func:`ecp_mat_rel`
       * :c:func:`ecp_sweep`
       * :c:func:`ecp_worst_vs_ref`
       * :c:func:`ecp_zero_check`

 
.. c:function:: void ecp_task4_checks(void)


    File : :file:`test_ecp_kernel.irp.f`

    .. code:: fortran

        subroutine ecp_task4_checks(nfail, n, u, w)


    The task-4 checks that need no EZFIO data: the Gauss-Legendre rule,
    the projection against the Lebedev rule, and the same-centre closed
    forms. Each builds the $G$ table it needs, so this runs before the
    production table.
    
    The gate self-test of the legacy copy check (its four fabricated
    pairs, two of which must be flagged) is gone with that check and with
    pseudopot.f90.

    Called by:

    .. hlist::
       :columns: 3

       * :c:func:`ecp_kernel_run`

    Calls:

    .. hlist::
       :columns: 3

       * :c:func:`ecp_build_g_table`
       * :c:func:`ecp_check_gl_gauss`
       * :c:func:`ecp_check_gl_moments`
       * :c:func:`ecp_check_phi_quad`
       * :c:func:`ecp_samecentre_check`

 
.. c:function:: void ecp_truncation_from_ezfio(void)


    File : :file:`test_ecp_kernel.irp.f`

    .. code:: fortran

        subroutine ecp_truncation_from_ezfio(lmax_ao, l_nl, lam_max, l_loc, pmax)


    The truncation of the EZFIO in use: $l_{max}(AO) = \max_i |a_i|$
    from $ao\_power$, $L = pseudo\_lmax$, $|p| \le l_{max}(AO)$, and
    $(\lambda_{max}, L_{loc}, nr)$ from $ecp\_defaults$, i.e. criterion
    (A) plus the l-content bound $L_{loc} = \lambda_{max}+l_{max}(AO)$
    (see the module header).

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`pseudo_lmax`

    Called by:

    .. hlist::
       :columns: 3

       * :c:func:`ecp_kernel_run`

    Calls:

    .. hlist::
       :columns: 3

       * :c:func:`ecp_defaults`

 
.. c:function:: void ecp_worst_vs_ref(void)


    File : :file:`test_ecp_kernel.irp.f`

    .. code:: fortran

        subroutine ecp_worst_vs_ref(tag, m, rf)


    The element of $m-rf$ with the largest $|d|$ on one part, printed as
    a classification row: this is the BINDING PAIR of the default
    truncation on this system, and its $\alpha A'^2$ and $2\alpha A'$
    are what makes two systems comparable.

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`ao_num`

    Called by:

    .. hlist::
       :columns: 3

       * :c:func:`ecp_task3_study`

    Calls:

    .. hlist::
       :columns: 3

       * :c:func:`ecp_cls_line`

 
.. c:function:: void ecp_zero_check(void)


    File : :file:`test_ecp_kernel.irp.f`

    .. code:: fortran

        subroutine ecp_zero_check(tag, ml, mnl, nfail)


    An all-electron system (no ECP data at all) must give BITWISE zero
    matrices, not merely small ones: there is no term to multiply, so no
    truncation, grid or screen parameter may move a single bit. One
    $FAIL$ per violated run.

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`ao_num`

    Called by:

    .. hlist::
       :columns: 3

       * :c:func:`ecp_sweep`
       * :c:func:`ecp_task3_study`

 
.. c:function:: void give_all_erf_kl_ao(void)


    File : :file:`pot_ao_erf_ints.irp.f`

    .. code:: fortran

        subroutine give_all_erf_kl_ao(integrals_ao,mu_in,C_center)


    Subroutine that returns all integrals over $r$ of type
    $\frac{ \erf(\mu * | r - R_C | ) }{ | r - R_C | }$

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`ao_num`

 
.. c:function:: void give_cpolynomial_mult_center_one_e(void)


    File : :file:`one_e_coul_integrals_cgtos.irp.f`

    .. code:: fortran

        subroutine give_cpolynomial_mult_center_one_e(A_center, B_center, P_center, alpha, beta, &
                                                      power_A, power_B, C_center, n_pt_in, d, n_pt_out)


    Returns the explicit polynomial in terms of the "t" variable of the following
    
    $I_{x1}(a_x, d_x,p,q) \times I_{x1}(a_y, d_y,p,q) \times I_{x1}(a_z, d_z,p,q)$.
    
    A_center, B_center: polynomial centres; P_center: centre of the Gaussian product

    Called by:

    .. hlist::
       :columns: 3

       * :c:func:`nai_pol_mult_cgtos_lpref`

    Calls:

    .. hlist::
       :columns: 3

       * :c:func:`i_x1_pol_mult_one_e_cgtos`
       * :c:func:`multiply_cpoly`

 
.. c:function:: void give_polynomial_mult_center_one_e(void)


    File : :file:`pot_ao_ints.irp.f`

    .. code:: fortran

        subroutine give_polynomial_mult_center_one_e(A_center,B_center,alpha,beta,power_A,power_B,C_center,n_pt_in,d,n_pt_out)


    Returns the explicit polynomial in terms of the "t" variable of the following
    
    $I_{x1}(a_x, d_x,p,q) \times I_{x1}(a_y, d_y,p,q) \times I_{x1}(a_z, d_z,p,q)$.

    Called by:

    .. hlist::
       :columns: 3

       * :c:func:`nai_pol_mult`

    Calls:

    .. hlist::
       :columns: 3

       * :c:func:`i_x1_pol_mult_one_e`
       * :c:func:`multiply_poly`

 
.. c:function:: void give_polynomial_mult_center_one_e_erf(void)


    File : :file:`pot_ao_erf_ints.irp.f`

    .. code:: fortran

        subroutine give_polynomial_mult_center_one_e_erf(A_center,B_center,alpha,beta,power_A,power_B,C_center,n_pt_in,d,n_pt_out,mu_in)


    Returns the explicit polynomial in terms of the $t$ variable of the
    following polynomial:
    
    $I_{x1}(a_x, d_x,p,q) \times I_{x1}(a_y, d_y,p,q) \times I_{x1}(a_z, d_z,p,q)$.

    Calls:

    .. hlist::
       :columns: 3

       * :c:func:`i_x1_pol_mult_one_e`
       * :c:func:`multiply_poly`

 
.. c:function:: void give_polynomial_mult_center_one_e_erf_opt(void)


    File : :file:`pot_ao_erf_ints.irp.f`

    .. code:: fortran

        subroutine give_polynomial_mult_center_one_e_erf_opt(A_center, B_center, power_A, power_B, C_center, n_pt_in, d, n_pt_out, p_inv_2, p_new, P_center)


    Returns the explicit polynomial in terms of the $t$ variable of the
    following polynomial:
    
    $I_{x1}(a_x, d_x,p,q) \times I_{x1}(a_y, d_y,p,q) \times I_{x1}(a_z, d_z,p,q)$.

    Called by:

    .. hlist::
       :columns: 3

       * :c:func:`nai_pol_mult_erf`
       * :c:func:`nai_pol_mult_erf_v`
       * :c:func:`nai_pol_mult_erf_with1s`
       * :c:func:`nai_pol_mult_erf_with1s_v`

    Calls:

    .. hlist::
       :columns: 3

       * :c:func:`i_x1_pol_mult_one_e`
       * :c:func:`multiply_poly`

 
.. c:function:: void int_gaus_pol(void)


    File : :file:`pot_ao_ints.irp.f`

    .. code:: fortran

        double precision function int_gaus_pol(alpha,n)


    Computes the integral:
    
    $\int_{-\infty}^{\infty} x^n \exp(-\alpha x^2) dx$.

 
.. c:function:: void nai_pol_mult(void)


    File : :file:`pot_ao_ints.irp.f`

    .. code:: fortran

        double precision function NAI_pol_mult(A_center,B_center,power_A,power_B,alpha,beta,C_center,n_pt_in)


    Computes the electron-nucleus attraction with two primitves.
    
    :math:`\langle g_i | \frac{1}{|r-R_c|} | g_j \rangle`

    Calls:

    .. hlist::
       :columns: 3

       * :c:func:`give_polynomial_mult_center_one_e`

 
.. c:function:: void nai_pol_mult_cgtos(void)


    File : :file:`one_e_coul_integrals_cgtos.irp.f`

    .. code:: fortran

        complex*16 function NAI_pol_mult_cgtos(Ae_center, Be_center, power_A, power_B, alpha, beta, &
                                               Ap_center, Bp_center, C_center, n_pt_in)


    
    Computes the electron-nucleus attraction with two primitves cgtos.
    
    :math:`\langle g_i | \frac{1}{|r-R_c|} | g_j \rangle`
    

 
.. c:function:: void nai_pol_mult_cgtos_lpref(void)


    File : :file:`one_e_coul_integrals_cgtos.irp.f`

    .. code:: fortran

        complex*16 function NAI_pol_mult_cgtos_lpref(Ae_center, Be_center, power_A, power_B, alpha, beta, &
                                                     Ap_center, Bp_center, C_center, n_pt_in, lpref)


    
    $e^{\rm lpref} \langle g_i | \frac{1}{|r-R_c|} | g_j \rangle$ for two primitive cGTOs.
    lpref (the logarithm of the plane-wave / phase prefactor) is added to the exponent of
    the Gaussian-product factor before exponentiation, in crint_sum_shift.
    

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`use_pw`

    Calls:

    .. hlist::
       :columns: 3

       * :c:func:`give_cpolynomial_mult_center_one_e`

 
.. c:function:: void nai_pol_mult_erf(void)


    File : :file:`pot_ao_erf_ints.irp.f`

    .. code:: fortran

        double precision function NAI_pol_mult_erf(A_center, B_center, power_A, power_B, alpha, beta, C_center, n_pt_in, mu_in)


    
    Computes the following integral :
    
    .. math::
    
      \int dr (x-A_x)^a (x-B_x)^b \exp(-\alpha (x-A_x)^2 - \beta (x-B_x)^2 )
      \frac{\erf(\mu |r - R_C |)}{| r - R_C |}.
    

    Calls:

    .. hlist::
       :columns: 3

       * :c:func:`give_polynomial_mult_center_one_e_erf_opt`

 
.. c:function:: void nai_pol_mult_erf_ao(void)


    File : :file:`pot_ao_erf_ints.irp.f`

    .. code:: fortran

        double precision function NAI_pol_mult_erf_ao(i_ao, j_ao, mu_in, C_center)


    
    Computes the following integral :
    :math:`\int_{-\infty}^{infty} dr \chi_i(r) \chi_j(r) \frac{\erf(\mu \|r - R_C\|)}{\|r - R_C\|}`.
    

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

 
.. c:function:: void nai_pol_mult_erf_ao_with1s(void)


    File : :file:`pot_ao_erf_ints.irp.f`

    .. code:: fortran

        double precision function NAI_pol_mult_erf_ao_with1s(i_ao, j_ao, beta, B_center, mu_in, C_center)


    
    Computes the following integral :
    :math:`\int_{-\infty}^{infty} dr \chi_i(r) \chi_j(r) e^{-\beta (r - B_center)^2} \frac{\erf(\mu \|r - R_C\|)}{\|r - R_C\|}`.
    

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

 
.. c:function:: void nai_pol_mult_erf_v(void)


    File : :file:`pot_ao_erf_ints.irp.f`

    .. code:: fortran

        subroutine NAI_pol_mult_erf_v(A_center, B_center, power_A, power_B, alpha, beta, C_center, LD_C, n_pt_in, mu_in, res_v, LD_resv, n_points)


    
    Computes the following integral :
    
    .. math::
    
      \int dr (x-A_x)^a (x-B_x)^b \exp(-\alpha (x-A_x)^2 - \beta (x-B_x)^2 )
      \frac{\erf(\mu |r - R_C |)}{| r - R_C |}.
    

    Calls:

    .. hlist::
       :columns: 3

       * :c:func:`give_polynomial_mult_center_one_e_erf_opt`

 
.. c:function:: void nai_pol_mult_erf_with1s(void)


    File : :file:`pot_ao_erf_ints.irp.f`

    .. code:: fortran

        double precision function NAI_pol_mult_erf_with1s( A1_center, A2_center, power_A1, power_A2, alpha1, alpha2 &
                                                         , beta, B_center, C_center, n_pt_in, mu_in )


    
    Computes the following integral :
    
    .. math::
    
      \int dx (x - A1_x)^a_1 (x - B1_x)^a_2 \exp(-\alpha_1 (x - A1_x)^2 - \alpha_2 (x - A2_x)^2)
      \int dy (y - A1_y)^b_1 (y - B1_y)^b_2 \exp(-\alpha_1 (y - A1_y)^2 - \alpha_2 (y - A2_y)^2)
      \int dz (x - A1_z)^c_1 (z - B1_z)^c_2 \exp(-\alpha_1 (z - A1_z)^2 - \alpha_2 (z - A2_z)^2)
      \exp(-\beta (r - B)^2)
      \frac{\erf(\mu |r - R_C|)}{|r - R_C|}.
    

    Calls:

    .. hlist::
       :columns: 3

       * :c:func:`give_polynomial_mult_center_one_e_erf_opt`

 
.. c:function:: void nai_pol_mult_erf_with1s_v(void)


    File : :file:`pot_ao_erf_ints.irp.f`

    .. code:: fortran

        subroutine NAI_pol_mult_erf_with1s_v(A1_center, A2_center, power_A1, power_A2, alpha1, alpha2, beta, B_center, LD_B, C_center, LD_C, n_pt_in, mu_in, res_v, LD_resv, n_points)


    
    Computes the following integral :
    
    .. math                      ::
    
      \int dx (x - A1_x)^a_1 (x - B1_x)^a_2 \exp(-\alpha_1 (x - A1_x)^2 - \alpha_2 (x - A2_x)^2)
      \int dy (y - A1_y)^b_1 (y - B1_y)^b_2 \exp(-\alpha_1 (y - A1_y)^2 - \alpha_2 (y - A2_y)^2)
      \int dz (x - A1_z)^c_1 (z - B1_z)^c_2 \exp(-\alpha_1 (z - A1_z)^2 - \alpha_2 (z - A2_z)^2)
      \exp(-\beta (r - B)^2)
      \frac{\erf(\mu |r - R_C|)}{|r - R_C|}$.
    

    Calls:

    .. hlist::
       :columns: 3

       * :c:func:`give_polynomial_mult_center_one_e_erf_opt`

 
.. c:function:: void overlap_bourrin_deriv_x(void)


    File : :file:`spread_dipole_ao.irp.f`

    .. code:: fortran

        subroutine overlap_bourrin_deriv_x(i_component,A_center,B_center,alpha,beta,power_A,power_B,dx,lower_exp_val,overlap_x,nx)


    1D overlap with the first derivative of the A gaussian applied
    along coordinate i_component (1 = x, 2 = y, 3 = z):
    overlap_x = a * I(a-1) - 2 alpha * I(a+1), where a =
    power_A(i_component) and I(a) is the overlap_bourrin_x integral
    with power a for A and power_B for B; dx is the quadrature step.
    Used by the ao_deriv_1_x/_y/_z providers.

    Called by:

    .. hlist::
       :columns: 3

       * :c:data:`ao_deriv_1_x`

    Calls:

    .. hlist::
       :columns: 3

       * :c:func:`overlap_bourrin_x`

 
.. c:function:: void overlap_bourrin_dipole(void)


    File : :file:`spread_dipole_ao.irp.f`

    .. code:: fortran

        subroutine overlap_bourrin_dipole(A_center,B_center,alpha,beta,power_A,power_B,overlap_x,lower_exp_val,dx,nx)


    1D integral of (x-A)^power_A (x-B)^power_B exp(-alpha (x-A)^2
    - beta (x-B)^2) x over the whole line, by a plain sum over nx
    steps of width dx in the window of half-width sqrt(lower_exp_val/p)
    around (alpha*A + beta*B)/(alpha+beta), times the prefactor
    exp(-alpha*beta/(alpha+beta)*(A-B)^2); result in overlap_x, step
    in dx; used by the ao_dipole_x/_y/_z providers.

    Called by:

    .. hlist::
       :columns: 3

       * :c:data:`ao_dipole_x`

 
.. c:function:: void overlap_bourrin_spread(void)


    File : :file:`spread_dipole_ao.irp.f`

    .. code:: fortran

        subroutine overlap_bourrin_spread(A_center,B_center,alpha,beta,power_A,power_B,overlap_x,lower_exp_val,dx,nx)


    Computes the following integral :
     int [-infty ; +infty] of [(x-A_center)^(power_A) * (x-B_center)^power_B * exp(-alpha(x-A_center)^2) * exp(-beta(x-B_center)^2) * x^2 ]
     needed for the dipole and those things

    Called by:

    .. hlist::
       :columns: 3

       * :c:data:`ao_spread_x`

 
.. c:function:: void overlap_bourrin_x(void)


    File : :file:`spread_dipole_ao.irp.f`

    .. code:: fortran

        subroutine overlap_bourrin_x(A_center,B_center,alpha,beta,power_A,power_B,overlap_x,lower_exp_val,dx,nx)


    1D integral of (x-A)^power_A (x-B)^power_B exp(-alpha (x-A)^2
    - beta (x-B)^2) over the whole line, by a plain sum over nx
    steps of width dx in the window of half-width sqrt(lower_exp_val/p)
    around (alpha*A + beta*B)/(alpha+beta), times the prefactor
    exp(-alpha*beta/(alpha+beta)*(A-B)^2); result in overlap_x, step
    in dx (zero if a power is negative or the prefactor is below 1.d-6).

    Called by:

    .. hlist::
       :columns: 3

       * :c:func:`overlap_bourrin_deriv_x`

 
.. c:function:: void v_n_e(void)


    File : :file:`pot_ao_ints.irp.f`

    .. code:: fortran

        double precision function V_n_e(a_x,a_y,a_z,b_x,b_y,b_z,alpha,beta)


    Primitve nuclear attraction between the two primitves centered on the same atom.
    
    $p_1 = x^{a_x} y^{a_y} z^{a_z} \exp(-\alpha r^2)$
    
    $p_2 = x^{b_x} y^{b_y} z^{b_z} \exp(-\beta  r^2)$

 
.. c:function:: void v_n_e_cgtos(void)


    File : :file:`one_e_coul_integrals_cgtos.irp.f`

    .. code:: fortran

        complex*16 function V_n_e_cgtos(a_x, a_y, a_z, b_x, b_y, b_z, alpha, beta)


    Primitve nuclear attraction between the two primitves centered on the same atom.
    
    $p_1 = x^{a_x} y^{a_y} z^{a_z} \exp(-\alpha r^2)$
    
    $p_2 = x^{b_x} y^{b_y} z^{b_z} \exp(-\beta  r^2)$

 
.. c:function:: void v_r(void)


    File : :file:`pot_ao_ints.irp.f`

    .. code:: fortran

        double precision function V_r(n,alpha)


    Computes the radial part of the nuclear attraction integral:
    
    $\int_{0}^{\infty} r^n  \exp(-\alpha  r^2)  dr$
    

 
.. c:function:: void v_r_cgtos(void)


    File : :file:`one_e_coul_integrals_cgtos.irp.f`

    .. code:: fortran

        complex*16 function V_r_cgtos(n, alpha)


    Computes the radial part of the nuclear attraction integral:
    
    $\int_{0}^{\infty} r^n  \exp(-\alpha  r^2)  dr$
    

