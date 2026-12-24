.. _module_kohn_sham:

.. program:: kohn_sham

.. default-role:: option

=========
kohn_sham
=========

Quick description
-----------------

The Kohn-Sham module performs *Restricted* Kohn-Sham calculations (the
spatial part of the |MOs| is common for alpha and beta spinorbitals).
The program associated to it is the :ref:`ks_scf` executable.

.. seealso::

     The documentation of the :ref:`module_dft_keywords` module for the various keywords
     such as the exchange/correlation functionals or the amount of |HF| exchange.


.. seealso::
   To see the keywords/options associated to the |SCF| algorithm itself,
   see the documentation of the :ref:`module_scf_utils` module.


More advanced description
-------------------------

The Kohn-Sham in an SCF and therefore is based on the :ref:`module_scf_utils` structure.

The definition of the Fock matrix is in :file:`kohn_sham fock_matrix_ks.irp.f`


.. seealso::
   For a more detailed description of the |SCF| structure,
   see the documentation of the :ref:`module_scf_utils` module.





Programs
--------

 * :ref:`ks_scf`

Providers
---------

.. c:var:: double ao_potential_alpha_xc


    File : :file:`pot_functionals.irp.f`

    .. code:: fortran

        double precision, allocatable	:: ao_potential_alpha_xc	(ao_num,ao_num)
        double precision, allocatable	:: ao_potential_beta_xc	(ao_num,ao_num)


    AO-basis (ao_num x ao_num) exchange/correlation potential for
    alpha and beta electrons (both provided in this block); added to
    the KS Fock matrix in fock_matrix_ks.irp.f. If same_xc_func,
    copies potential_xc_alpha_ao / potential_xc_beta_ao at state
    index 1; otherwise sums potential_x_*_ao and potential_c_*_ao
    at state index 1.

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`ao_num`
       * :c:data:`potential_c_alpha_ao`
       * :c:data:`potential_x_alpha_ao`
       * :c:data:`potential_xc_alpha_ao`
       * :c:data:`same_xc_func`

    Needed by:

    .. hlist::
       :columns: 3

       * :c:data:`fock_matrix_ao_alpha`
       * :c:data:`ks_energy`


.. c:var:: double ao_potential_beta_xc


    File : :file:`pot_functionals.irp.f`

    .. code:: fortran

        double precision, allocatable	:: ao_potential_alpha_xc	(ao_num,ao_num)
        double precision, allocatable	:: ao_potential_beta_xc	(ao_num,ao_num)


    AO-basis (ao_num x ao_num) exchange/correlation potential for
    alpha and beta electrons (both provided in this block); added to
    the KS Fock matrix in fock_matrix_ks.irp.f. If same_xc_func,
    copies potential_xc_alpha_ao / potential_xc_beta_ao at state
    index 1; otherwise sums potential_x_*_ao and potential_c_*_ao
    at state index 1.

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`ao_num`
       * :c:data:`potential_c_alpha_ao`
       * :c:data:`potential_x_alpha_ao`
       * :c:data:`potential_xc_alpha_ao`
       * :c:data:`same_xc_func`

    Needed by:

    .. hlist::
       :columns: 3

       * :c:data:`fock_matrix_ao_alpha`
       * :c:data:`ks_energy`


.. c:var:: double ao_two_e_integral_alpha


    File : :file:`fock_matrix_ks.irp.f`

    .. code:: fortran

        double precision, allocatable	:: ao_two_e_integral_alpha	(ao_num,ao_num)
        double precision, allocatable	:: ao_two_e_integral_beta	(ao_num,ao_num)


    Alpha Fock matrix in ao basis set

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`ao_coef_normalized_ordered_transp`
       * :c:data:`ao_expo_ordered_transp`
       * :c:data:`ao_integrals_map`
       * :c:data:`ao_integrals_threshold`
       * :c:data:`ao_nucl`
       * :c:data:`ao_num`
       * :c:data:`ao_overlap_abs`
       * :c:data:`ao_power`
       * :c:data:`ao_prim_num`
       * :c:data:`ao_two_e_integral_schwartz`
       * :c:data:`ao_two_e_integral_schwartz_cgtos`
       * :c:data:`ao_two_e_integrals_in_map`
       * :c:data:`do_direct_integrals`
       * :c:data:`hf_exchange`
       * :c:data:`is_periodic`
       * :c:data:`read_ao_two_e_integrals`
       * :c:data:`scf_density_matrix_ao_alpha`
       * :c:data:`scf_density_matrix_ao_beta`
       * :c:data:`use_cgtos`
       * :c:data:`use_libcint_effective`
       * :c:data:`use_only_lr`

    Needed by:

    .. hlist::
       :columns: 3

       * :c:data:`fock_matrix_alpha_no_xc_ao`
       * :c:data:`ks_energy`


.. c:var:: double ao_two_e_integral_beta


    File : :file:`fock_matrix_ks.irp.f`

    .. code:: fortran

        double precision, allocatable	:: ao_two_e_integral_alpha	(ao_num,ao_num)
        double precision, allocatable	:: ao_two_e_integral_beta	(ao_num,ao_num)


    Alpha Fock matrix in ao basis set

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`ao_coef_normalized_ordered_transp`
       * :c:data:`ao_expo_ordered_transp`
       * :c:data:`ao_integrals_map`
       * :c:data:`ao_integrals_threshold`
       * :c:data:`ao_nucl`
       * :c:data:`ao_num`
       * :c:data:`ao_overlap_abs`
       * :c:data:`ao_power`
       * :c:data:`ao_prim_num`
       * :c:data:`ao_two_e_integral_schwartz`
       * :c:data:`ao_two_e_integral_schwartz_cgtos`
       * :c:data:`ao_two_e_integrals_in_map`
       * :c:data:`do_direct_integrals`
       * :c:data:`hf_exchange`
       * :c:data:`is_periodic`
       * :c:data:`read_ao_two_e_integrals`
       * :c:data:`scf_density_matrix_ao_alpha`
       * :c:data:`scf_density_matrix_ao_beta`
       * :c:data:`use_cgtos`
       * :c:data:`use_libcint_effective`
       * :c:data:`use_only_lr`

    Needed by:

    .. hlist::
       :columns: 3

       * :c:data:`fock_matrix_alpha_no_xc_ao`
       * :c:data:`ks_energy`


.. c:var:: double e_correlation_dft


    File : :file:`pot_functionals.irp.f`

    .. code:: fortran

        double precision	:: e_correlation_dft


    DFT correlation energy: energy_c(1), i.e. the correlation
    energy at state index 1 for the functional named by
    correlation_functional (general provider energy_c in
    dft_one_e/e_xc_general.irp.f). Added to KS_energy in
    ks_enery.irp.f.

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`energy_c`

    Needed by:

    .. hlist::
       :columns: 3

       * :c:data:`extra_e_contrib_density`
       * :c:data:`ks_energy`


.. c:var:: double e_exchange_dft


    File : :file:`pot_functionals.irp.f`

    .. code:: fortran

        double precision	:: e_exchange_dft


    DFT exchange energy: energy_x(1), i.e. the exchange energy at
    state index 1 for the functional named by exchange_functional,
    scaled by (1 - HF_exchange) (general provider energy_x in
    dft_one_e/e_xc_general.irp.f). Added to KS_energy in
    ks_enery.irp.f.

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`energy_x`

    Needed by:

    .. hlist::
       :columns: 3

       * :c:data:`extra_e_contrib_density`
       * :c:data:`ks_energy`


.. c:var:: double extra_e_contrib_density


    File : :file:`ks_enery.irp.f`

    .. code:: fortran

        double precision	:: extra_e_contrib_density


    Extra contribution to the SCF energy coming from the density.

    For a Hartree-Fock calculation: extra_e_contrib_density = 0

    For a Kohn-Sham or Range-separated Kohn-Sham: the exchange/correlation - 1/2 trace of the V_xc potential

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`e_correlation_dft`
       * :c:data:`e_exchange_dft`
       * :c:data:`ks_energy`

    Needed by:

    .. hlist::
       :columns: 3

       * :c:data:`scf_energy`


.. c:var:: double fock_matrix_alpha_no_xc_ao


    File : :file:`fock_matrix_ks.irp.f`

    .. code:: fortran

        double precision, allocatable	:: fock_matrix_alpha_no_xc_ao	(ao_num,ao_num)
        double precision, allocatable	:: fock_matrix_beta_no_xc_ao	(ao_num,ao_num)


    Mono electronic an Coulomb matrix in ao basis set

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`ao_num`
       * :c:data:`ao_one_e_integrals`
       * :c:data:`ao_two_e_integral_alpha`

    Needed by:

    .. hlist::
       :columns: 3

       * :c:data:`fock_matrix_ao_alpha`


.. c:var:: double fock_matrix_ao_alpha


    File : :file:`fock_matrix_ks.irp.f`

    .. code:: fortran

        double precision, allocatable	:: fock_matrix_ao_alpha	(ao_num,ao_num)
        double precision, allocatable	:: fock_matrix_ao_beta	(ao_num,ao_num)


    Alpha Fock matrix in ao basis set

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`ao_num`
       * :c:data:`ao_potential_alpha_xc`
       * :c:data:`fock_matrix_alpha_no_xc_ao`

    Needed by:

    .. hlist::
       :columns: 3

       * :c:data:`fock_matrix_ao`
       * :c:data:`fock_matrix_mo_alpha`
       * :c:data:`fock_matrix_mo_beta`
       * :c:data:`ks_energy`
       * :c:data:`scf_energy`


.. c:var:: double fock_matrix_ao_beta


    File : :file:`fock_matrix_ks.irp.f`

    .. code:: fortran

        double precision, allocatable	:: fock_matrix_ao_alpha	(ao_num,ao_num)
        double precision, allocatable	:: fock_matrix_ao_beta	(ao_num,ao_num)


    Alpha Fock matrix in ao basis set

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`ao_num`
       * :c:data:`ao_potential_alpha_xc`
       * :c:data:`fock_matrix_alpha_no_xc_ao`

    Needed by:

    .. hlist::
       :columns: 3

       * :c:data:`fock_matrix_ao`
       * :c:data:`fock_matrix_mo_alpha`
       * :c:data:`fock_matrix_mo_beta`
       * :c:data:`ks_energy`
       * :c:data:`scf_energy`


.. c:var:: double fock_matrix_beta_no_xc_ao


    File : :file:`fock_matrix_ks.irp.f`

    .. code:: fortran

        double precision, allocatable	:: fock_matrix_alpha_no_xc_ao	(ao_num,ao_num)
        double precision, allocatable	:: fock_matrix_beta_no_xc_ao	(ao_num,ao_num)


    Mono electronic an Coulomb matrix in ao basis set

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`ao_num`
       * :c:data:`ao_one_e_integrals`
       * :c:data:`ao_two_e_integral_alpha`

    Needed by:

    .. hlist::
       :columns: 3

       * :c:data:`fock_matrix_ao_alpha`


.. c:var:: double fock_matrix_energy


    File : :file:`ks_enery.irp.f`

    .. code:: fortran

        double precision	:: ks_energy
        double precision	:: two_e_energy
        double precision	:: one_e_energy
        double precision	:: fock_matrix_energy
        double precision	:: trace_potential_xc


    Kohn-Sham energy containing the nuclear repulsion energy, and the various components of this quantity.

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`ao_num`
       * :c:data:`ao_one_e_integrals`
       * :c:data:`ao_potential_alpha_xc`
       * :c:data:`ao_two_e_integral_alpha`
       * :c:data:`e_correlation_dft`
       * :c:data:`e_exchange_dft`
       * :c:data:`fock_matrix_ao_alpha`
       * :c:data:`nuclear_repulsion`
       * :c:data:`scf_density_matrix_ao_alpha`
       * :c:data:`scf_density_matrix_ao_beta`

    Needed by:

    .. hlist::
       :columns: 3

       * :c:data:`extra_e_contrib_density`


.. c:var:: double ks_energy


    File : :file:`ks_enery.irp.f`

    .. code:: fortran

        double precision	:: ks_energy
        double precision	:: two_e_energy
        double precision	:: one_e_energy
        double precision	:: fock_matrix_energy
        double precision	:: trace_potential_xc


    Kohn-Sham energy containing the nuclear repulsion energy, and the various components of this quantity.

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`ao_num`
       * :c:data:`ao_one_e_integrals`
       * :c:data:`ao_potential_alpha_xc`
       * :c:data:`ao_two_e_integral_alpha`
       * :c:data:`e_correlation_dft`
       * :c:data:`e_exchange_dft`
       * :c:data:`fock_matrix_ao_alpha`
       * :c:data:`nuclear_repulsion`
       * :c:data:`scf_density_matrix_ao_alpha`
       * :c:data:`scf_density_matrix_ao_beta`

    Needed by:

    .. hlist::
       :columns: 3

       * :c:data:`extra_e_contrib_density`


.. c:var:: double one_e_energy


    File : :file:`ks_enery.irp.f`

    .. code:: fortran

        double precision	:: ks_energy
        double precision	:: two_e_energy
        double precision	:: one_e_energy
        double precision	:: fock_matrix_energy
        double precision	:: trace_potential_xc


    Kohn-Sham energy containing the nuclear repulsion energy, and the various components of this quantity.

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`ao_num`
       * :c:data:`ao_one_e_integrals`
       * :c:data:`ao_potential_alpha_xc`
       * :c:data:`ao_two_e_integral_alpha`
       * :c:data:`e_correlation_dft`
       * :c:data:`e_exchange_dft`
       * :c:data:`fock_matrix_ao_alpha`
       * :c:data:`nuclear_repulsion`
       * :c:data:`scf_density_matrix_ao_alpha`
       * :c:data:`scf_density_matrix_ao_beta`

    Needed by:

    .. hlist::
       :columns: 3

       * :c:data:`extra_e_contrib_density`


.. c:var:: double trace_potential_xc


    File : :file:`ks_enery.irp.f`

    .. code:: fortran

        double precision	:: ks_energy
        double precision	:: two_e_energy
        double precision	:: one_e_energy
        double precision	:: fock_matrix_energy
        double precision	:: trace_potential_xc


    Kohn-Sham energy containing the nuclear repulsion energy, and the various components of this quantity.

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`ao_num`
       * :c:data:`ao_one_e_integrals`
       * :c:data:`ao_potential_alpha_xc`
       * :c:data:`ao_two_e_integral_alpha`
       * :c:data:`e_correlation_dft`
       * :c:data:`e_exchange_dft`
       * :c:data:`fock_matrix_ao_alpha`
       * :c:data:`nuclear_repulsion`
       * :c:data:`scf_density_matrix_ao_alpha`
       * :c:data:`scf_density_matrix_ao_beta`

    Needed by:

    .. hlist::
       :columns: 3

       * :c:data:`extra_e_contrib_density`


.. c:var:: double two_e_energy


    File : :file:`ks_enery.irp.f`

    .. code:: fortran

        double precision	:: ks_energy
        double precision	:: two_e_energy
        double precision	:: one_e_energy
        double precision	:: fock_matrix_energy
        double precision	:: trace_potential_xc


    Kohn-Sham energy containing the nuclear repulsion energy, and the various components of this quantity.

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`ao_num`
       * :c:data:`ao_one_e_integrals`
       * :c:data:`ao_potential_alpha_xc`
       * :c:data:`ao_two_e_integral_alpha`
       * :c:data:`e_correlation_dft`
       * :c:data:`e_exchange_dft`
       * :c:data:`fock_matrix_ao_alpha`
       * :c:data:`nuclear_repulsion`
       * :c:data:`scf_density_matrix_ao_alpha`
       * :c:data:`scf_density_matrix_ao_beta`

    Needed by:

    .. hlist::
       :columns: 3

       * :c:data:`extra_e_contrib_density`



Subroutines / functions
-----------------------

.. c:function:: void check_coherence_functional(void)


    File : :file:`ks_scf.irp.f`

    .. code:: fortran

        subroutine check_coherence_functional


    ks_scf start-up check: stop with a diagnostic if
    exchange_functional or correlation_functional names a
    range-separated functional, that is, contains the substring
    "sr" (the in-tree range-separated functionals are sr_lda and
    sr_pbe). The regular KS program builds the full-range Coulomb
    operator, so a short-range functional would be combined with
    the wrong electron-electron interaction. The null functional
    (none) is allowed.
    The range-separated twin kohn_sham_rs/rs_ks_scf.irp.f performs
    the opposite check.

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`correlation_functional`
       * :c:data:`exchange_functional`

    Called by:

    .. hlist::
       :columns: 3

       * :c:func:`ks_scf`


.. c:function:: void create_guess(void)


    File : :file:`ks_scf.irp.f`

    .. code:: fortran

        subroutine create_guess


    Create a MO guess if no MOs are present in the EZFIO directory

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`ao_ortho_lowdin_coef`
       * :c:data:`ezfio_filename`
       * :c:data:`mo_coef`
       * :c:data:`mo_guess_type`
       * :c:data:`mo_label`
       * :c:data:`mo_one_e_integrals`

    Called by:

    .. hlist::
       :columns: 3

       * :c:func:`ks_scf`

    Calls:

    .. hlist::
       :columns: 3

       * :c:func:`ezfio_has_mo_basis_mo_coef`
       * :c:func:`huckel_guess`
       * :c:func:`mo_as_eigvectors_of_mo_matrix`

    Touches:

    .. hlist::
       :columns: 3

       * :c:data:`fock_matrix_ao_alpha`
       * :c:data:`fock_matrix_ao_alpha`
       * :c:data:`mo_coef`
       * :c:data:`mo_label`


.. c:function:: void run(void)


    File : :file:`ks_scf.irp.f`

    .. code:: fortran

        subroutine run


    Run SCF calculation

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`e_correlation_dft`
       * :c:data:`e_exchange_dft`
       * :c:data:`fock_matrix_diag_mo`
       * :c:data:`ks_energy`
       * :c:data:`mo_label`
       * :c:data:`mo_num`

    Called by:

    .. hlist::
       :columns: 3

       * :c:func:`ks_scf`

    Calls:

    .. hlist::
       :columns: 3

       * :c:func:`json_add`
       * :c:func:`json_finalize`
       * :c:func:`json_init`
       * :c:func:`pg_print_mo_energies`
       * :c:func:`pg_report_mo_symmetry`
       * :c:func:`roothaan_hall_scf`

    Touches:

    .. hlist::
       :columns: 3

       * :c:data:`fock_matrix_ao_alpha`
       * :c:data:`fock_matrix_ao_alpha`
       * :c:data:`mo_coef`
       * :c:data:`level_shift`
       * :c:data:`mo_coef`
       * :c:data:`mo_symmetry`

