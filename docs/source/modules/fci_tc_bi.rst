.. _module_fci_tc_bi:

.. program:: fci_tc_bi

.. default-role:: option

fci_tc_bi
=========

No README.rst in this module; the providers and
subroutines below are documented from the irpf90 man pages.


EZFIO parameters
----------------

.. option:: energy

    Calculated Selected |FCI| energy


.. option:: energy_pt2

    Calculated |FCI| energy + |PT2|


.. option:: cipsi_tc

    TODO

    Default: h_tc


Providers
---------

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

.. c:function:: void audit_sorted_tc(void)


    File : :file:`audit_sorted_tc.irp.f`

    .. code:: fortran

        subroutine audit_sorted_tc


    Data-source audit of the T5b rewire, on the wave function stored in
    the EZFIO directory given to `qp run audit_sorted_tc <ezfio>` (use
    read_wf = True; typically a post-run O_tc_scf fixture, N_det ~ 32k).

    The rewired driver (core selection.irp.f) reads psi_det_sorted /
    psi_det_sorted_order / psi_selectors where the deleted fork read the
    _tc arrays. Two equalities must hold for the driver to see what the
    fork saw:

     * psi_det_sorted == psi_det_sorted_tc element-wise (the two sorts
       key on psi_coef^2 = |l.r|^2 and |l.r|; monotone transforms of
       each other for N_states = 1, so the permutations must coincide up
       to sort-stability on ties -- a differing position is a structural
       suspect for a selection-trajectory shift);
     * psi_selectors == psi_det_sorted_tc element-wise for
       i <= N_det_selectors (the fci_tc_bi/selectors.irp.f binding at
       N_det_selectors = N_det), which is the minilist alias the driver
       relies on.

    Prints the differing-position counts; exit status 0 only when both
    are zero (`stop 1` otherwise).

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`n_det`
       * :c:data:`n_det_selectors`
       * :c:data:`n_int`
       * :c:data:`psi_det`
       * :c:data:`psi_det_sorted`
       * :c:data:`psi_det_sorted_tc`
       * :c:data:`psi_selectors`
       * :c:data:`read_wf`

    Touches:

    .. hlist::
       :columns: 3

       * :c:data:`read_wf`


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

    Called by:

    .. hlist::
       :columns: 3

       * :c:func:`run_stochastic_cipsi_tc_bi_ortho_status`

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

       * :c:func:`run_cipsi_tc_bi_ortho_status`
       * :c:func:`run_stochastic_cipsi_tc_bi_ortho_status`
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


.. c:function:: void fci_tc_bi_ortho(void)


    File : :file:`fci_tc_bi_ortho.irp.f`

    .. code:: fortran

        subroutine fci_tc_bi_ortho


    Selected Full Configuration Interaction with stochastic selection
    and PT2.

    This program performs a |CIPSI|-like selected |CI| using a
    stochastic scheme for both the selection of the important Slater
    determinants and the computation of the |PT2| correction. This
    |CIPSI|-like algorithm will be performed for the lowest states of
    the variational space (see :option:`determinants n_states`). The
    |FCI| program will stop when reaching at least one the two following
    conditions:

    * number of Slater determinants > :option:`determinants n_det_max`
    * abs(|PT2|) less than :option:`perturbation pt2_max`

    The following other options can be of interest:

    :option:`determinants read_wf`
      When set to |false|, the program starts with a ROHF-like Slater
      determinant as a guess wave function. When set to |true|, the
      program starts with the wave function(s) stored in the |EZFIO|
      directory as guess wave function(s).

    :option:`determinants s2_eig`
      When set to |true|, the selection will systematically add all the
      necessary Slater determinants in order to have a pure spin wave
      function with an |S^2| value corresponding to
      :option:`determinants expected_s2`.

    For excited states calculations, it is recommended to start with
    :ref:`cis` or :ref:`cisd` guess wave functions, eventually in
    a restricted set of |MOs|, and to set :option:`determinants s2_eig`
    to |true|.


    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`my_extra_grid_becke`
       * :c:data:`my_grid_becke`
       * :c:data:`my_n_pt_a_extra_grid`
       * :c:data:`my_n_pt_a_grid`
       * :c:data:`my_n_pt_r_extra_grid`
       * :c:data:`my_n_pt_r_grid`
       * :c:data:`pruning`
       * :c:data:`tc_grid1_a`
       * :c:data:`tc_grid1_r`
       * :c:data:`tc_grid2_a`
       * :c:data:`tc_grid2_r`
       * :c:data:`tc_integ_type`

    Calls:

    .. hlist::
       :columns: 3

       * :c:func:`run_cipsi_tc`
       * :c:func:`write_int`

    Touches:

    .. hlist::
       :columns: 3

       * :c:data:`psi_configuration`
       * :c:data:`n_det`
       * :c:data:`c0_weight`
       * :c:data:`eigval_right_tc_bi_orth`
       * :c:data:`eigval_right_tc_bi_orth`
       * :c:data:`eigval_right_tc_bi_orth`
       * :c:data:`my_extra_grid_becke`
       * :c:data:`my_grid_becke`
       * :c:data:`my_n_pt_a_extra_grid`
       * :c:data:`my_n_pt_a_grid`
       * :c:data:`my_n_pt_r_extra_grid`
       * :c:data:`my_n_pt_r_grid`
       * :c:data:`eigval_right_tc_bi_orth`
       * :c:data:`pruning`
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


.. c:function:: void kernel_check_tc(void)


    File : :file:`kernel_check_tc.irp.f`

    .. code:: fortran

        subroutine kernel_check_tc


    Unit check of the transcorrelated body set of the CIPSI selection
    kernel (cipsi_tc_bi_ortho/kernel_tc.irp.f), on the wave function
    stored in the EZFIO directory given to `qp run kernel_check_tc
    <ezfio>`; see tests/tc/tools/kernel_check.bats.

    It is meant for a tau=0 run: `jastrow env_type = Prod_Gauss` with
    `env_expo = 0` at every nucleus, which makes the Jastrow factor 1 and
    H_tc = H (the protocol of the energy-level tau=0 check,
    tests/tc/tools/tau0_check.py). On that file, with the fixed list of
    the first 10 determinants of psi_det and for every ordered pair
    (generator i, candidate j):

     * kernel_elem_l == kernel_elem_r, to 1e-14 relative: at u = 0 the
       Hamiltonian is symmetric again, and this is the check an
       energy-only tau=0 test cannot make, an energy being quadratic in
       the element and blind to a swapped side;
     * each element equals the value the fork accumulates today, i.e. the
       two outputs of
       htilde_mu_mat_opt_bi_ortho_no_3e_both(det_j, det_i, ...), the call
       of get_d0_transp.irp.f:53 and get_d1_transp.irp.f:352, whose first
       output feeds mat_r and whose second feeds mat_l;
     * kernel_diag equals diag_htilde_mu_mat_fock_bi_ortho(det_j), the
       call of selection.irp.f:922;
     * kernel_e0 equals eigval_right_tc_bi_orth, the array the fork
       installs as pt2_E0_denominator (energy.irp.f:16);
     * psi_selectors_coef_l/_r equal the two slabs of
       psi_selectors_coef_transp_tc, the array the fork passes to get_d*,
       and sum_i l_i r_i = 1 for every state, the bi-orthonormality the
       selection assumes;
     * the data-source audit of the T5b rewire: the core driver reads
       psi_det_sorted where the fork read psi_det_sorted_tc, and pairs it
       with psi_selectors_coef_l; at tau = 0 with N_states = 1 the two
       sort keys are monotone transforms of each other, so the two
       permutations must be identical;
     * the singles route of splash_p (T5b, D-SING option b): with a
       one-hole mask of det_i and one particle p, the values the
       transcorrelated arm accumulates are kernel_elem_l/_r(det_i,
       alpha), equal element-wise at tau = 0 and equal to the fork's
       htilde ..._both outputs;
     * the Ruling 5 hooks: kernel_accumulate reproduces the fork's split
       of the two-sided quotient by sign (plain root) and core's
       accounting (shifted root, pinned by flipping the
       tc_keywords/pt2_en_root key in place), and kernel_weight
       reproduces the fork's weight_selection cases, all bit for bit.

    The measured maxima and the per-pair values are printed; the exit
    status is 0 only when every check passes (`stop 1` otherwise).

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`c0_weight`
       * :c:data:`eigval_right_tc_bi_orth`
       * :c:data:`kernel_e0`
       * :c:data:`mo_num`
       * :c:data:`n_det`
       * :c:data:`n_int`
       * :c:data:`n_states`
       * :c:data:`psi_det`
       * :c:data:`psi_det_sorted`
       * :c:data:`psi_det_sorted_tc`
       * :c:data:`psi_selectors_coef_l`
       * :c:data:`psi_selectors_coef_r`
       * :c:data:`psi_selectors_coef_transp`
       * :c:data:`psi_selectors_coef_transp`
       * :c:data:`pt2_en_root`
       * :c:data:`read_wf`
       * :c:data:`weight_selection`

    Calls:

    .. hlist::
       :columns: 3

       * :c:func:`apply_hole`
       * :c:func:`apply_particle`
       * :c:func:`diag_htilde_mu_mat_fock_bi_ortho`
       * :c:func:`htilde_mu_mat_opt_bi_ortho_no_3e_both`
       * :c:func:`kernel_accumulate`
       * :c:func:`kernel_diag`
       * :c:func:`kernel_elem_l`
       * :c:func:`kernel_elem_r`
       * :c:func:`kernel_weight`
       * :c:func:`pt2_alloc`

    Touches:

    .. hlist::
       :columns: 3

       * :c:data:`pt2_en_root`
       * :c:data:`read_wf`
       * :c:data:`weight_selection`


.. c:function:: void kernel_cipsi_after_iter(void)


    File : :file:`kernel_loop_tc.irp.f`

    .. code:: fortran

        subroutine kernel_cipsi_after_iter(pt2_data, pt2_data_err)


    Per-iteration extras, transcorrelated body: the fork's stochastic
    loop prints the extrapolated-energy table in-loop, after
    increment_n_iter.

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`n_det`
       * :c:data:`psi_energy_with_nucl_rep`

    Called by:

    .. hlist::
       :columns: 3

       * :c:func:`run_cipsi`
       * :c:func:`run_stochastic_cipsi`

    Calls:

    .. hlist::
       :columns: 3

       * :c:func:`print_extrapolated_energy`


.. c:function:: void kernel_cipsi_copy(void)


    File : :file:`kernel_loop_tc.irp.f`

    .. code:: fortran

        subroutine kernel_cipsi_copy()


    Buffer copy, transcorrelated body: the stochastic path uses
    copy_H_apply_buffer_to_wf_tc (left/right bookkeeping,
    bi_normalize) and provides the left/right coefficients; the
    deterministic path used the core copy and provides
    psi_coef/psi_det/psi_det_sorted_tc, as in the fork.

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`do_pt2`
       * :c:data:`psi_coef`
       * :c:data:`psi_det`
       * :c:data:`psi_det_sorted_tc`
       * :c:data:`psi_l_coef_bi_ortho`
       * :c:data:`psi_r_coef_bi_ortho`
       * :c:data:`save_wf_after_selection`

    Called by:

    .. hlist::
       :columns: 3

       * :c:func:`run_cipsi`
       * :c:func:`run_stochastic_cipsi`

    Calls:

    .. hlist::
       :columns: 3

       * :c:func:`copy_h_apply_buffer_to_wf`
       * :c:func:`copy_h_apply_buffer_to_wf_tc`
       * :c:func:`save_wavefunction`

    Touches:

    .. hlist::
       :columns: 3

       * :c:data:`n_det`
       * :c:data:`c0_weight`
       * :c:data:`psi_coef`
       * :c:data:`psi_det_sorted_bit`
       * :c:data:`psi_det_sorted_bit`
       * :c:data:`psi_det`
       * :c:data:`psi_det_size`
       * :c:data:`psi_det_sorted_bit`
       * :c:data:`psi_det_sorted_bit_tc`
       * :c:data:`psi_l_coef_bi_ortho`
       * :c:data:`psi_det_sorted_bit_tc`
       * :c:data:`psi_r_coef_bi_ortho`
       * :c:data:`psi_det_sorted_bit_tc`


.. c:function:: void kernel_cipsi_diag(void)


    File : :file:`kernel_loop_tc.irp.f`

    .. code:: fortran

        subroutine kernel_cipsi_diag(ndet, E_tc, norm)


    Re-diagonalization, transcorrelated body: diagonalize_CI_tc_bi_ortho
    (which saves the TC wavefunction).  The fork adds no save and no
    zero-PT2 save_energy here.

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`n_states`

    Called by:

    .. hlist::
       :columns: 3

       * :c:func:`run_cipsi`
       * :c:func:`run_stochastic_cipsi`

    Calls:

    .. hlist::
       :columns: 3

       * :c:func:`diagonalize_ci_tc_bi_ortho`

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


.. c:function:: void kernel_cipsi_diag_first(void)


    File : :file:`kernel_loop_tc.irp.f`

    .. code:: fortran

        subroutine kernel_cipsi_diag_first(ndet, E_tc, norm)


    Initial diagonalization, transcorrelated body: the fork prints the
    TC Fock diagonal (with the left/right angles on the stochastic
    path), runs the spin adaptation only on the deterministic path,
    then diagonalize_CI_tc_bi_ortho, which saves the TC wavefunction
    itself.

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`angle_left_right`
       * :c:data:`do_pt2`
       * :c:data:`fock_matrix_tc_mo_tot`
       * :c:data:`mo_l_coef`
       * :c:data:`mo_num`
       * :c:data:`mo_r_coef`
       * :c:data:`n_states`
       * :c:data:`s2_eig`

    Called by:

    .. hlist::
       :columns: 3

       * :c:func:`run_cipsi`
       * :c:func:`run_stochastic_cipsi`

    Calls:

    .. hlist::
       :columns: 3

       * :c:func:`diagonalize_ci_tc_bi_ortho`
       * :c:func:`make_s2_eigenfunction`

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
       * :c:data:`psi_energy`
       * :c:data:`psi_l_coef_bi_ortho`
       * :c:data:`psi_r_coef_bi_ortho`
       * :c:data:`psi_energy`
       * :c:data:`eigval_right_tc_bi_orth`


.. c:function:: void kernel_cipsi_finalize(void)


    File : :file:`kernel_loop_tc.irp.f`

    .. code:: fortran

        subroutine kernel_cipsi_finalize(relative_error, correlation_energy_ratio, &
            ndet, E_tc, norm, pt2_data, pt2_data_err)


    Tail, transcorrelated body: the fork ALWAYS re-estimates the PT2 at
    the end (to_select = 0) with E_tc as the denominator, then
    re-diagonalizes and prints the final summary.

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`n_det`
       * :c:data:`n_states`
       * :c:data:`psi_configuration`
       * :c:data:`psi_energy`
       * :c:data:`psi_energy_with_nucl_rep`

    Called by:

    .. hlist::
       :columns: 3

       * :c:func:`run_cipsi`
       * :c:func:`run_stochastic_cipsi`

    Calls:

    .. hlist::
       :columns: 3

       * :c:func:`diagonalize_ci_tc_bi_ortho`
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
       * :c:data:`variance_match_weight`


.. c:function:: void kernel_cipsi_prepare_pt2(void)


    File : :file:`kernel_loop_tc.irp.f`

    .. code:: fortran

        subroutine kernel_cipsi_prepare_pt2(pt2_data, ndet, E_tc, E_denom)


    Zeroth-order energy and provider preparation, transcorrelated body:
    the fork's per-iteration prints, the transposed two-electron
    integrals when :option:`tc_keywords transpose_two_e_int` (stochastic
    path only, as in the fork), then provide_for_tc_pt2, and the
    denominator is E_tc, the snapshot of the current TC eigenvalue taken
    at the last diagonalization.

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`do_pt2`
       * :c:data:`mo_bi_ortho_tc_two_e_transp`
       * :c:data:`n_states`
       * :c:data:`pt2_max`
       * :c:data:`tc_2e_3idx_coulomb_integrals_transp`
       * :c:data:`transpose_two_e_int`

    Called by:

    .. hlist::
       :columns: 3

       * :c:func:`run_cipsi`
       * :c:func:`run_stochastic_cipsi`

    Calls:

    .. hlist::
       :columns: 3

       * :c:func:`provide_for_tc_pt2`


.. c:function:: void kernel_cipsi_print_summary(void)


    File : :file:`kernel_loop_tc.irp.f`

    .. code:: fortran

        subroutine kernel_cipsi_print_summary(hf_energy_ref, correlation_energy_ratio, &
            pt2_data, pt2_data_err)


    One CIPSI round's summary, transcorrelated body: print_summary_tc.
    The fork never updates the correlation-energy ratio, so the ratio
    stopping term never fires on the TC path.

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`n_det`
       * :c:data:`n_states`
       * :c:data:`psi_configuration`
       * :c:data:`psi_energy`
       * :c:data:`psi_energy_with_nucl_rep`

    Called by:

    .. hlist::
       :columns: 3

       * :c:func:`run_cipsi`
       * :c:func:`run_stochastic_cipsi`

    Calls:

    .. hlist::
       :columns: 3

       * :c:func:`print_summary_tc`


.. c:function:: void kernel_cipsi_truncate(void)


    File : :file:`kernel_loop_tc.irp.f`

    .. code:: fortran

        subroutine kernel_cipsi_truncate(ndet, E_tc, norm)


    Pre-loop truncation, transcorrelated body: the fork's stochastic
    loop has none (the block is commented out there); the deterministic
    loop truncates from the generators' space.

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`do_pt2`
       * :c:data:`n_det`
       * :c:data:`n_det_max`
       * :c:data:`n_int`
       * :c:data:`n_states`
       * :c:data:`psi_coef`
       * :c:data:`psi_det`
       * :c:data:`psi_det_generators`
       * :c:data:`psi_det_sorted_gen`
       * :c:data:`s2_eig`

    Called by:

    .. hlist::
       :columns: 3

       * :c:func:`run_cipsi`
       * :c:func:`run_stochastic_cipsi`

    Calls:

    .. hlist::
       :columns: 3

       * :c:func:`diagonalize_ci_tc_bi_ortho`
       * :c:func:`make_s2_eigenfunction`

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
       * :c:data:`psi_energy`
       * :c:data:`psi_l_coef_bi_ortho`
       * :c:data:`psi_r_coef_bi_ortho`
       * :c:data:`psi_energy`
       * :c:data:`eigval_right_tc_bi_orth`


.. c:function:: void pt2_tc(void)


    File : :file:`pt2_tc.irp.f`

    .. code:: fortran

        subroutine pt2_tc



    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`my_grid_becke`
       * :c:data:`my_n_pt_a_grid`
       * :c:data:`my_n_pt_r_grid`
       * :c:data:`pruning`
       * :c:data:`read_wf`
       * :c:data:`tc_grid1_a`
       * :c:data:`tc_grid1_r`

    Calls:

    .. hlist::
       :columns: 3

       * :c:func:`run_pt2_tc`

    Touches:

    .. hlist::
       :columns: 3

       * :c:data:`eigval_right_tc_bi_orth`
       * :c:data:`eigval_right_tc_bi_orth`
       * :c:data:`eigval_right_tc_bi_orth`
       * :c:data:`my_grid_becke`
       * :c:data:`my_n_pt_a_grid`
       * :c:data:`my_n_pt_r_grid`
       * :c:data:`eigval_right_tc_bi_orth`
       * :c:data:`pruning`
       * :c:data:`psi_coef`
       * :c:data:`psi_energy`
       * :c:data:`psi_l_coef_bi_ortho`
       * :c:data:`psi_r_coef_bi_ortho`
       * :c:data:`psi_energy`
       * :c:data:`pt2_match_weight`
       * :c:data:`pt2_overlap`
       * :c:data:`pt2_stoch_istate`
       * :c:data:`read_wf`
       * :c:data:`eigval_right_tc_bi_orth`
       * :c:data:`selection_weight`
       * :c:data:`state_average_weight`
       * :c:data:`threshold_davidson_pt2`
       * :c:data:`threshold_generators`
       * :c:data:`variance_match_weight`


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
       * :c:func:`json_init`
       * :c:func:`provide_all_three_ints_bi_ortho`
       * :c:func:`run_cipsi_tc_bi_ortho_status`
       * :c:func:`run_stochastic_cipsi_tc_bi_ortho_status`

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


.. c:function:: void save_energy(void)


    File : :file:`save_energy.irp.f`

    .. code:: fortran

        subroutine save_energy(E,pt2)


    Saves the energy in |EZFIO|.

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`n_states`

    Called by:

    .. hlist::
       :columns: 3

       * :c:func:`run_cipsi_status`
       * :c:func:`run_cipsi_tc_bi_ortho_status`
       * :c:func:`run_stochastic_cipsi_status`
       * :c:func:`run_stochastic_cipsi_tc_bi_ortho_status`

    Calls:

    .. hlist::
       :columns: 3

       * :c:func:`ezfio_set_fci_tc_bi_energy`
       * :c:func:`ezfio_set_fci_tc_bi_energy_pt2`
