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



Providers
---------

.. c:var:: bool do_singles_selection


    File : :file:`selectors_kernel/selection_kernel.irp.f`

    .. code:: fortran

        logical	:: do_singles_selection


    If True, the single excitations of subset 1 are offered to the
    selection (the `select_singles` block of select_connected).

    Default .True. reproduces src/cipsi/selection.irp.f:112-115. The
    transcorrelated kernel sets .False. because
    plugins/local/cipsi_tc_bi_ortho/selection.irp.f:95-98 comments that
    call out: the fork's singles were never ported.



.. c:var:: double kernel_e0


    File : :file:`selectors_kernel/selection_kernel.irp.f`

    .. code:: fortran

        double precision, allocatable	:: kernel_e0	(N_states)


    :math:`\tilde E^{(0)}_s` , the zeroth-order energy of state :math:`s` : the E0 of
    the PT2 denominator, :math:`\Delta = `  kernel_e0(istate) :math:`- \epsilon_I` .

    Hermitian: pt2_E0_denominator, whose own body dispatches on h0_type.
    Transcorrelated: eigval_right_tc_bi_orth, i.e. the right eigenvalue of
    H_tc, which is what the fork installs by *replacing*
    pt2_E0_denominator in cipsi_tc_bi_ortho/energy.irp.f:9-16.

    A provider and not an argument: the value is constant for a run, and
    select_connected() already takes E0(N_states) as a dummy, so the only
    change a driver needs is which array it passes.

    This provider is why the module NEEDs cipsi: the entity it copies is
    defined in src/cipsi/energy.irp.f, the only file of the tree that
    dispatches on h0_type.

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`n_states`
       * :c:data:`pt2_e0_denominator`



.. c:var:: bool kernel_is_hermitian


    File : :file:`selectors_kernel/selection_kernel.irp.f`

    .. code:: fortran

        logical	:: kernel_is_hermitian


    True for the one-Hamiltonian kernel: left and right functions coincide,
    so :math:`\langle I | H | J \rangle = \langle J | H | I \rangle`  and the
    coefficient pair of the metric is one array.

    False for the transcorrelated (biorthogonal) kernel.

    This is a property of the integrals the executable links, not a run
    parameter: each kernel module sets its own value and no driver writes
    it. It is what lets the caller keep a Hermitian-only shortcut (the
    `_exc` diagonal of selection.irp.f) without that shortcut ever running
    against biorthogonal integrals.



.. c:var:: double psi_selectors_coef_l


    File : :file:`selectors_kernel/selection_kernel.irp.f`

    .. code:: fortran

        double precision, allocatable	:: psi_selectors_coef_l	(N_states,psi_selectors_size)


    Left coefficient :math:`d_i`  (doc 135's :math:`\langle \chi^{(0)}|` ) of each
    selector, transposed like psi_selectors_coef_transp.

    Hermitian: the same numbers as psi_selectors_coef_transp.
    Transcorrelated: slab 1 of psi_selectors_coef_transp_tc, i.e.
    psi_l_coef_sorted_bi_ortho.

    A copy, not an alias: IRPF90 has no way to name a slice. It is
    computed lazily, so a closure that never consumes it pays nothing.

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`n_states`
       * :c:data:`psi_selectors_coef_transp`
       * :c:data:`psi_selectors_size`



.. c:var:: double psi_selectors_coef_lr


    File : :file:`selectors_kernel/selection_kernel.irp.f`

    .. code:: fortran

        double precision, allocatable	:: psi_selectors_coef_lr	(N_states,2,psi_selectors_size)


    The two metric slabs of each selector as one contiguous (N_states,2)
    block per selector: the driver passes psi_selectors_coef_lr(1,1,i) to
    get_d0/get_d1/get_d2, whose Hermitian bodies declare the dummy
    coefs(N_states) and so read the first :math:`N_\text{states}`  doubles --
    the same doubles they read through psi_selectors_coef_l before T5b,
    bit for bit -- while the transcorrelated bodies declare
    coefs(N_states,2) and read both slabs. Hermitian: both slabs are
    psi_selectors_coef_transp.

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`n_states`
       * :c:data:`psi_selectors_coef_transp`
       * :c:data:`psi_selectors_size`



.. c:var:: double psi_selectors_coef_r


    File : :file:`selectors_kernel/selection_kernel.irp.f`

    .. code:: fortran

        double precision, allocatable	:: psi_selectors_coef_r	(N_states,psi_selectors_size)


    Right coefficient :math:`c_i`  (doc 135's :math:`\Phi^{(0)}` ) of each selector.

    Hermitian: the same numbers as psi_selectors_coef_transp -- the pair
    is degenerate and a kernel must not rely on the two arrays being
    distinct objects.
    Transcorrelated: slab 2 of psi_selectors_coef_transp_tc, i.e.
    psi_r_coef_sorted_bi_ortho. Must be checked equal to the existing
    psi_selectors_coef before the two names are merged (T5b).

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`n_states`
       * :c:data:`psi_selectors_coef_transp`
       * :c:data:`psi_selectors_size`



.. c:var:: bool pt2_en_root


    File : :file:`selectors_kernel/selection_kernel.irp.f`

    .. code:: fortran

        logical	:: pt2_en_root


    If True the PT2 energy of a candidate is the Hermitian Epstein-Nesbet
    root
    :math:`\tilde E^{(2)} = \frac{1}{2}\left(\sqrt{\Delta^2+(2\alpha)^2}
    -\Delta\right):math:`, with ` \alpha = \langle \psi | H | I \rangle:math:` and
    :math:`\Delta = \tilde E^{(0)} - \epsilon_I` .

    If False it is the plain quotient of the two-sided numerator,
    :math:`\tilde E^{(2)} = \alpha_L \alpha_R / \Delta`  (doc 135, eq:pt2_sci),
    which is the transcorrelated selection criterion.

    Default .True. reproduces src/cipsi/selection.irp.f:821-828. The
    transcorrelated kernel sets .False. to reproduce
    plugins/local/cipsi_tc_bi_ortho/selection.irp.f:927-929.

    Independent of kernel_is_hermitian: the transcorrelated
    denominator-swap A/B (T5a section 6) flips this one alone, in a
    biorthogonal run, and then the Hermitian `_exc` shortcut must stay
    off.




Subroutines / functions
-----------------------

.. c:function:: void get_d0(void)


    File : :file:`selectors_kernel/selection_kernel.irp.f`

    .. code:: fortran

        subroutine get_d0(gen, phasemask, bannedOrb, banned, mat, hij_cache, mask, h, p, sp, coefs, mat_r)


    Case of splash_pq where the internal determinant has
    at most 2 orbitals not in the two-hole mask. Adds to
    mat(k, r, s) the contribution coefs(k) * <det|H|alpha>,
    alpha = mask + (r, s); the element is a two-electron
    integral signed by get_phase_bi, or i_h_j when (r, s)
    overlaps those orbitals. mat_r is accepted for signature
    parity and never written by this Hermitian body.

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`mo_integrals_map`
       * :c:data:`mo_integrals_threshold`
       * :c:data:`mo_num`
       * :c:data:`n_int`
       * :c:data:`n_states`

    Called by:

    .. hlist::
       :columns: 3

       * :c:func:`splash_pq`

    Calls:

    .. hlist::
       :columns: 3

       * :c:func:`apply_particles`
       * :c:func:`get_mo_two_e_integrals_ij`
       * :c:func:`kernel_elem_l`


.. c:function:: void get_d1(void)


    File : :file:`selectors_kernel/selection_kernel.irp.f`

    .. code:: fortran

        subroutine get_d1(gen, phasemask, bannedOrb, banned, mat, mask, h, p, sp, coefs, mat_r)


    nt == 3 case of splash_pq: the internal determinant
    occupies 3 orbitals not in the two-hole mask. Adds to
    mat(k, r, s) the contribution coefs(k) * <det|H|alpha>,
    alpha = mask + (r, s) with one of (r, s) among the 3
    orbitals; the element is a two-electron integral with
    a fixed orbital, or i_h_j when both are among them.
    mat_r is accepted for signature parity and never written
    by this Hermitian body.

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`mo_integrals_map`
       * :c:data:`mo_num`
       * :c:data:`n_int`
       * :c:data:`n_states`

    Called by:

    .. hlist::
       :columns: 3

       * :c:func:`splash_pq`

    Calls:

    .. hlist::
       :columns: 3

       * :c:func:`apply_particles`
       * :c:func:`get_mo_two_e_integrals`
       * :c:func:`kernel_elem_l`


.. c:function:: void get_d2(void)


    File : :file:`selectors_kernel/selection_kernel.irp.f`

    .. code:: fortran

        subroutine get_d2(gen, phasemask, bannedOrb, banned, mat, mask, h, p, sp, coefs, mat_r)


    nt == 4 case of splash_pq: the internal determinant
    occupies 4 orbitals not in the two-hole mask. Adds to
    mat(k, r, s) the contribution coefs(k) * <det|H|alpha>,
    alpha = mask + (r, s) with (r, s) among the 4 orbitals;
    the element is a two-electron integral (or difference
    of two) signed by get_phase_bi. mat_r is accepted for
    signature parity and never written by this Hermitian body.

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`mo_integrals_threshold`
       * :c:data:`mo_num`
       * :c:data:`n_int`
       * :c:data:`n_states`

    Called by:

    .. hlist::
       :columns: 3

       * :c:func:`splash_pq`


.. c:function:: void kernel_accumulate(void)


    File : :file:`selectors_kernel/selection_kernel.irp.f`

    .. code:: fortran

        subroutine kernel_accumulate(istate, e_pert, alpha_h_psi, pt2_data)


    Accumulates the PT2 and variance contribution of one candidate
    (state istate) into pt2_data: the Hermitian accounting exactly as
    it stood inline in fill_buffer_$DOUBLE, i.e. the variance term is
    alpha_h_psi$^2$ and the whole e_pert goes into the PT2.

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`n_states`

    Called by:

    .. hlist::
       :columns: 3

       * :c:func:`fill_buffer_double`
       * :c:func:`fill_buffer_single`
       * :c:func:`kernel_check_h`


.. c:function:: void kernel_cipsi_after_iter(void)


    File : :file:`selectors_kernel/cipsi_loop_hooks.irp.f`

    .. code:: fortran

        subroutine kernel_cipsi_after_iter(pt2_data, pt2_data_err)


    Per-iteration extras between increment_n_iter and the JSON write:
    the molecular properties on the Hermitian path.  The TC body set
    prints the extrapolated-energy table in-loop, at the fork's
    position.

    Called by:

    .. hlist::
       :columns: 3

       * :c:func:`run_cipsi`
       * :c:func:`run_stochastic_cipsi`

    Calls:

    .. hlist::
       :columns: 3

       * :c:func:`print_mol_properties`


.. c:function:: void kernel_cipsi_copy(void)


    File : :file:`selectors_kernel/cipsi_loop_hooks.irp.f`

    .. code:: fortran

        subroutine kernel_cipsi_copy()


    Adds the selected determinants to the wavefunction: the buffer
    copy, the optional mid-run save
    (:option:`cipsi save_wf_after_selection`), and the PROVIDEs of the
    objects the re-diagonalization reads.  The TC body set calls the TC
    buffer copy instead, which maintains the left/right coefficients.

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`psi_coef`
       * :c:data:`psi_det`
       * :c:data:`psi_det_sorted`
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


.. c:function:: void kernel_cipsi_diag(void)


    File : :file:`selectors_kernel/cipsi_loop_hooks.irp.f`

    .. code:: fortran

        subroutine kernel_cipsi_diag(ndet, E_tc, norm)


    Re-diagonalization of the CIPSI loop after the selection: the
    diagonalization, the save, and the zero-PT2 save_energy of the loop
    body.  The TC body set only re-diagonalizes with the TC eigensolver.

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`n_states`
       * :c:data:`psi_energy_with_nucl_rep`

    Called by:

    .. hlist::
       :columns: 3

       * :c:func:`run_cipsi`
       * :c:func:`run_stochastic_cipsi`

    Calls:

    .. hlist::
       :columns: 3

       * :c:func:`diagonalize_ci`
       * :c:func:`save_energy`
       * :c:func:`save_wavefunction`

    Touches:

    .. hlist::
       :columns: 3

       * :c:data:`ci_electronic_energy`
       * :c:data:`ci_electronic_energy`
       * :c:data:`ci_energy`
       * :c:data:`ci_electronic_energy`
       * :c:data:`psi_coef`
       * :c:data:`psi_energy`
       * :c:data:`psi_energy`


.. c:function:: void kernel_cipsi_diag_first(void)


    File : :file:`selectors_kernel/cipsi_loop_hooks.irp.f`

    .. code:: fortran

        subroutine kernel_cipsi_diag_first(ndet, E_tc, norm)


    Initial diagonalization of the CIPSI loop: the spin eigenfunction
    when :option:`determinants s2_eig`, then diagonalize_CI, then save.
    ndet, E_tc and norm are the transcorrelated loop's plumbing
    (unused here); the TC body set fills them from
    diagonalize_CI_tc_bi_ortho.

    Needs:

    .. hlist::
       :columns: 3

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

       * :c:func:`diagonalize_ci`
       * :c:func:`make_s2_eigenfunction`
       * :c:func:`save_wavefunction`

    Touches:

    .. hlist::
       :columns: 3

       * :c:data:`ci_electronic_energy`
       * :c:data:`ci_electronic_energy`
       * :c:data:`ci_energy`
       * :c:data:`ci_electronic_energy`
       * :c:data:`psi_configuration`
       * :c:data:`n_det`
       * :c:data:`c0_weight`
       * :c:data:`psi_coef`
       * :c:data:`psi_det_sorted_bit`
       * :c:data:`psi_det_sorted_bit`
       * :c:data:`psi_configuration`
       * :c:data:`psi_det`
       * :c:data:`psi_det_size`
       * :c:data:`psi_det_sorted_bit`
       * :c:data:`psi_energy`
       * :c:data:`psi_energy`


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


.. c:function:: void kernel_cipsi_prepare_pt2(void)


    File : :file:`selectors_kernel/cipsi_loop_hooks.irp.f`

    .. code:: fortran

        subroutine kernel_cipsi_prepare_pt2(pt2_data, ndet, E_tc, E_denom)


    Prepares the zeroth-order energy passed to pt2_stochastic: a
    snapshot of psi_energy_with_nucl_rep (the argument is intent(in),
    so the snapshot is bit-identical to passing the provider).  The TC
    body set provides the transcorrelated integral providers and
    snapshots E_tc, the eigenvalue of the last diagonalization.

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`n_states`
       * :c:data:`psi_energy_with_nucl_rep`

    Called by:

    .. hlist::
       :columns: 3

       * :c:func:`run_cipsi`
       * :c:func:`run_stochastic_cipsi`


.. c:function:: void kernel_cipsi_print_summary(void)


    File : :file:`selectors_kernel/cipsi_loop_hooks.irp.f`

    .. code:: fortran

        subroutine kernel_cipsi_print_summary(hf_energy_ref, correlation_energy_ratio, &
            pt2_data, pt2_data_err)


    One CIPSI round's summary: updates the correlation-energy ratio from
    this round's rpt2, prints it, then the summary table.  The TC body
    set prints print_summary_tc and never updates the ratio (the fork's
    loops kept it at zero, so the ratio stopping term never fired).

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

       * :c:func:`print_summary`
       * :c:func:`write_double`


.. c:function:: void kernel_cipsi_truncate(void)


    File : :file:`selectors_kernel/cipsi_loop_hooks.irp.f`

    .. code:: fortran

        subroutine kernel_cipsi_truncate(ndet, E_tc, norm)


    Pre-loop truncation when the stored wavefunction is larger than
    :option:`determinants n_det_max`: keep the best N_det_max
    determinants of the sorted space, re-adapt the spin and
    re-diagonalize.

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`n_det`
       * :c:data:`n_det_max`
       * :c:data:`n_states`
       * :c:data:`psi_coef`
       * :c:data:`psi_det`
       * :c:data:`psi_det_sorted`
       * :c:data:`s2_eig`

    Called by:

    .. hlist::
       :columns: 3

       * :c:func:`run_cipsi`
       * :c:func:`run_stochastic_cipsi`

    Calls:

    .. hlist::
       :columns: 3

       * :c:func:`diagonalize_ci`
       * :c:func:`make_s2_eigenfunction`
       * :c:func:`save_wavefunction`

    Touches:

    .. hlist::
       :columns: 3

       * :c:data:`ci_electronic_energy`
       * :c:data:`ci_electronic_energy`
       * :c:data:`ci_energy`
       * :c:data:`ci_electronic_energy`
       * :c:data:`psi_configuration`
       * :c:data:`n_det`
       * :c:data:`c0_weight`
       * :c:data:`psi_coef`
       * :c:data:`psi_det_sorted_bit`
       * :c:data:`psi_det_sorted_bit`
       * :c:data:`psi_configuration`
       * :c:data:`psi_det`
       * :c:data:`psi_det_size`
       * :c:data:`psi_det_sorted_bit`
       * :c:data:`psi_energy`
       * :c:data:`psi_energy`


.. c:function:: void kernel_diag(void)


    File : :file:`selectors_kernel/selection_kernel.irp.f`

    .. code:: fortran

        subroutine kernel_diag(bra, ket, fock_diag_tmp, val)


    $\epsilon_{ket} = \langle \Phi_{ket} | H | \Phi_{ket} \rangle$, the
    zeroth-order diagonal of the candidate.

    `bra` is the generator: the Hermitian implementation uses it only as
    the reference of the degree<=2 shortcut of diag_H_mat_elem_fock, and
    the biorthogonal implementation must ignore it (its own
    diag_htilde_mu_mat_fock_bi_ortho rebuilds from ref_bitmask).

    `fock_diag_tmp` is build_fock_tmp() of `bra`, declared here with its
    true (2,mo_num+1) rank so that the sequence association the callers
    currently make through a (mo_num) dummy stays correct; T5b deletes
    the plumbing, which is dead in the fork.

    Not kernel_elem_l(bra,bra): the Fock-diagonal route sums the same
    quantity in another order, and that order is what the Hermitian
    numbers were produced with.

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`mo_num`
       * :c:data:`n_int`

    Called by:

    .. hlist::
       :columns: 3

       * :c:func:`fill_buffer_double`
       * :c:func:`fill_buffer_single`
       * :c:func:`kernel_check_h`


.. c:function:: void kernel_elem_l(void)


    File : :file:`selectors_kernel/selection_kernel.irp.f`

    .. code:: fortran

        subroutine kernel_elem_l(bra, ket, val)


    $\langle \chi_{bra} | H | \Phi_{ket} \rangle$: the element whose bra
    slots carry the left function, $bra$ developed on the left basis.

    Hermitian: i_H_j, since left and right coincide.
    Transcorrelated: htilde_mu_mat_opt_bi_ortho_no_3e(bra, ket, N_int, val).

    Called by get_d1() and get_d0() where those used to call i_h_j directly:
    that is the only single-determinant element the Hermitian selection
    path evaluates (elsewhere get_d* sums two-electron integrals).

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`n_int`

    Called by:

    .. hlist::
       :columns: 3

       * :c:func:`get_d0`
       * :c:func:`get_d1`
       * :c:func:`kernel_check_h`
       * :c:func:`splash_p`

    Calls:

    .. hlist::
       :columns: 3

       * :c:func:`i_h_j`


.. c:function:: void kernel_elem_r(void)


    File : :file:`selectors_kernel/selection_kernel.irp.f`

    .. code:: fortran

        subroutine kernel_elem_r(bra, ket, val)


    The transposed twin of kernel_elem_l:
    $\langle \chi_{ket} | H | \Phi_{bra} \rangle$.

    Written once here so that the second numerator of the selection
    criterion is never a hand-written transpose at a call site: the
    transposed implementation is
    htilde_mu_mat_opt_bi_ortho_no_3e(ket, bra, N_int, val), the *argument
    order* being the whole point, and the Hermitian implementation is
    i_H_j(bra, ket, N_int, val), which is the same number because $H$ is
    symmetric.

    The tau=0 test of T5a section 5 asserts val_l == val_r element wise
    for the Hermitian kernel: this routine is what that test pins.

    Not called yet: the Hermitian path has no second numerator to build,
    and the transcorrelated accumulation (T5b) is its only caller.

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`n_int`

    Called by:

    .. hlist::
       :columns: 3

       * :c:func:`kernel_check_h`
       * :c:func:`splash_p`

    Calls:

    .. hlist::
       :columns: 3

       * :c:func:`i_h_j`


.. c:function:: void kernel_weight(void)


    File : :file:`selectors_kernel/selection_kernel.irp.f`

    .. code:: fortran

        subroutine kernel_weight(istate, e_pert, coef, psi_h_alpha, alpha_h_psi, s_weight, c0, is_cfg, w)


    Updates w with the selection weight of one candidate (state
    istate): the weight_selection cases exactly as they stood inline in
    fill_buffer_$DOUBLE (energy selection: min with e_pert weighted;
    case 5: the alpha_h_psi$^2$ variance selection; case 6: the
    coefficient selection; the CFG variants divide by c0), plus the
    force-include of candidates with e_pert > 1d-8.

    psi_h_alpha is unused by the Hermitian arms; it stays in the
    signature, which the two body sets share.

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`n_states`
       * :c:data:`weight_selection`

    Called by:

    .. hlist::
       :columns: 3

       * :c:func:`fill_buffer_double`
       * :c:func:`fill_buffer_single`
       * :c:func:`kernel_check_h`

