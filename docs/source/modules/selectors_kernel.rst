.. _module_selectors_kernel:

.. program:: selectors_kernel

.. default-role:: option

===============
selectors_kernel
===============

Body set of the CIPSI selection kernel: the four routines and the seven
entities that :c:func:`select_connected` needs so that one driver
(``src/cipsi/selection.irp.f``, called by ``src/cipsi_utils``) can serve
both the one-Hamiltonian (Hermitian) and the transcorrelated
(biorthogonal) case. This module carries the **Hermitian** bodies; the
transcorrelated ones are ``plugins/local/cipsi_tc_bi_ortho/kernel_tc.irp.f``
and define exactly the same names.

Interface (frozen by ``docs/specs/t5a-kernel-design.md``):

- ``kernel_elem_l(bra, ket, val)``:
  :math:`\langle \chi_{bra} | H | \Phi_{ket} \rangle`, ``bra`` slots on
  the left basis;
- ``kernel_elem_r(bra, ket, val)``: the transposed twin, same dummy names;
- ``kernel_diag(bra, ket, fock_diag_tmp, val)``:
  :math:`\epsilon_{ket}`, from the Fock diagonal of the generator ``bra``;
- ``kernel_e0(N_states)``: the :math:`\tilde E^{(0)}` of the PT2
  denominator;
- ``psi_selectors_coef_l`` / ``psi_selectors_coef_r``: the two metric
  coefficients, :math:`(N_{states}, psi\_selectors\_size)`;
- ``kernel_is_hermitian``, ``pt2_en_root``, ``do_singles_selection``:
  run-constant logicals.

The three logicals default to ``.True.`` here, which is the behaviour of
``src/cipsi/selection.irp.f`` before the kernel existed; the
transcorrelated bodies set all three to ``.False.``.

Why a module and not a flag: the transcorrelated bodies call
``htilde_mu_mat_opt_bi_ortho_no_3e`` and
``diag_htilde_mu_mat_fock_bi_ortho``, which a core-only closure does not
contain, so an ``if`` would still emit the unresolved reference. Two body
sets with the same names can coexist in one tree only because exactly one
of them is in any executable's link closure -- the same mechanism by
which ``cipsi_utils`` calls ``select_connected`` while its own ``NEED`` is
``determinants utils``.

Consequently this module is **not** in ``src/cipsi/NEED``: ``cipsi`` is
reached from the transcorrelated closure through ``cipsi_utils``, and a
``NEED`` from ``cipsi`` would pull the Hermitian bodies into the
transcorrelated executable beside the plugin's. The ``NEED`` above is
carried by the modules that host the programs whose closure contains
``cipsi``'s selection: ``fci`` (programs ``fci`` and ``pt2``), ``mrci``,
``casscf_cipsi`` and ``mo_optimization`` (``cipsi_orb_opt``, ``orb_opt``);
``tools`` and ``dummy`` inherit it through ``fci``.

``NEED`` lists four modules because the file names entities of four:
``determinants`` (``N_int``, ``N_states``, ``i_H_j``,
``diag_H_mat_elem_fock``), ``mo_basis`` (``mo_num``), ``cipsi``
(``pt2_E0_denominator``, the only ``h0_type`` dispatch of the tree) and
``selectors_utils`` (``psi_selectors_coef_transp``, ``psi_selectors_size``).

The kernel-level tests live outside this module: the Hermitian one is
``src/fci/kernel_check_h.irp.f`` (it needs MO integrals, so it cannot go
in ``src/biortho``, which pins "no EZFIO file, no keyword") and the
transcorrelated one is
``plugins/local/fci_tc_bi/kernel_check_tc.irp.f`` (it lives in the module
that hosts the transcorrelated executable, whose closure is the complete
one); the bats case driving both is ``tests/tc/tools/kernel_check.bats``.

The same one-body-set-per-closure mechanism carries the eight CIPSI loop
hooks (``kernel_cipsi_diag_first``, ``kernel_cipsi_diag``,
``kernel_cipsi_truncate``, ``kernel_cipsi_prepare_pt2``,
``kernel_cipsi_print_summary``, ``kernel_cipsi_after_iter``,
``kernel_cipsi_copy``, ``kernel_cipsi_finalize``): the Hermitian bodies
below are token-verbatim ports of the code inline in the core loops, the
transcorrelated bodies are in
``plugins/local/fci_tc_bi/kernel_loop_tc.irp.f`` (T6a).



Subroutines / functions
-----------------------

.. c:function:: void kernel_cipsi_finalize(void)


    File : :file:`selectors_kernel/cipsi_loop_hooks.irp.f`

    .. code:: fortran

        subroutine kernel_cipsi_finalize(relative_error, correlation_energy_ratio, &
            ndet, E_tc, norm, pt2_data, pt2_data_err)


    The loop tail: the extra PT2 estimate when the loop stopped on
    N_det_max with the thresholds unmet, the final prints, and the
    deallocations.  The TC body set always re-estimates and
    re-diagonalizes (the fork's unconditional tail).

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`correlation_energy_ratio_max`
       * :c:data:`do_pt2`
       * :c:data:`n_det`
       * :c:data:`n_det_max`
       * :c:data:`n_states`
       * :c:data:`psi_configuration`
       * :c:data:`psi_energy`
       * :c:data:`psi_energy_with_nucl_rep`
       * :c:data:`pt2_max`
       * :c:data:`threshold_generators`
       * :c:data:`variance_max`

    Called by:

    .. hlist::
       :columns: 3

       * :c:func:`run_cipsi`
       * :c:func:`run_stochastic_cipsi`

    Calls:

    .. hlist::
       :columns: 3

       * :c:func:`increment_n_iter`
       * :c:func:`print_cipsi_rule`
       * :c:func:`print_extrapolated_energy`
       * :c:func:`print_mol_properties`
       * :c:func:`print_summary`
       * :c:func:`pt2_alloc`
       * :c:func:`pt2_dealloc`
       * :c:func:`pt2_stochastic`
       * :c:func:`save_energy`
       * :c:func:`write_cipsi_json`

    Touches:

    .. hlist::
       :columns: 3

       * :c:data:`pt2_match_weight`
       * :c:data:`pt2_overlap`
       * :c:data:`pt2_stoch_istate`
       * :c:data:`selection_weight`
       * :c:data:`state_average_weight`
       * :c:data:`threshold_davidson_pt2`
       * :c:data:`threshold_generators`
       * :c:data:`variance_match_weight`
