.. _module_cipsi_tc_bi_ortho:

.. program:: cipsi_tc_bi_ortho

.. default-role:: option

cipsi_tc_bi_ortho
=================

No README.rst in this module; the providers and
subroutines below are documented from the irpf90 man pages.


EZFIO parameters
----------------

.. option:: save_wf_after_selection

    If true, saves the wave function after the selection, before the diagonalization

    Default: False

.. option:: seniority_max

    Maximum number of allowed open shells. Using -1 selects all determinants

    Default: -1

.. option:: excitation_ref

    1: Hartree-Fock determinant, 2:All determinants of the dominant configuration

    Default: 1

.. option:: excitation_max

    Maximum number of excitation with respect to the Hartree-Fock determinant. Using -1 selects all determinants

    Default: -1

.. option:: excitation_alpha_max

    Maximum number of excitation for alpha determinants with respect to the Hartree-Fock determinant. Using -1 selects all determinants

    Default: -1

.. option:: excitation_beta_max

    Maximum number of excitation for beta determinants with respect to the Hartree-Fock determinant. Using -1 selects all determinants

    Default: -1


Providers
---------

.. c:var:: bool do_singles_selection


    File : :file:`cipsi_tc_bi_ortho/kernel_tc.irp.f`

    .. code:: fortran

        logical	:: do_singles_selection


    False: the single excitations of subset 1 are not offered to the
    selection, i.e. the `select_singles` block of select_connected is
    skipped.

    The fork never ported them: plugins/local/cipsi_tc_bi_ortho/
    selection.irp.f:95-98 carries the call out in a comment. Reproducing
    the fork with this switch on would add determinants it never
    selected.

    Same EZFIO route as pt2_en_root: the tc_keywords/do_singles_selection
    key when present, .False. otherwise.



.. c:var:: double kernel_e0


    File : :file:`cipsi_tc_bi_ortho/kernel_tc.irp.f`

    .. code:: fortran

        double precision, allocatable	:: kernel_e0	(N_states)


    :math:`\tilde E^{(0)}_s`  = the right eigenvalue of :math:`H_{tc}` , which is what
    cipsi_tc_bi_ortho/energy.irp.f:16 installs by *replacing*
    pt2_E0_denominator. In this closure pt2_E0_denominator itself would
    already hold that value, but the kernel reads the source so that the
    two definitions cannot drift apart.

    eigval_right_tc_bi_orth (tc_bi_ortho/tc_h_eigvectors.irp.f:52) is
    dimensioned by N_states, like the provider.

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`eigval_right_tc_bi_orth`
       * :c:data:`n_states`



.. c:var:: bool kernel_is_hermitian


    File : :file:`cipsi_tc_bi_ortho/kernel_tc.irp.f`

    .. code:: fortran

        logical	:: kernel_is_hermitian


    False: the transcorrelated Hamiltonian is not symmetric,
    :math:`\langle I | H_{tc} | J \rangle \neq \langle J | H_{tc} | I
    \rangle:math:`, so the element is two distinct numbers and the metric has
    two distinct coefficient arrays.

    Read by the driver to disable the Hermitian-only shortcuts: the
    `_exc` diagonal of fill_buffer_:math:`DOUBLE (the same value reached by
    another summation order) and, in T5b, the `do_diag` block.



.. c:var:: double psi_selectors_coef_l


    File : :file:`cipsi_tc_bi_ortho/kernel_tc.irp.f`

    .. code:: fortran

        double precision, allocatable	:: psi_selectors_coef_l	(N_states,psi_selectors_size)


    Left coefficient :math:`d_i`  of each selector, transposed like
    psi_selectors_coef_transp_tc's first slab.

    The fork passes psi_selectors_coef_transp_tc(1,1,interesting(i)) as
    coefs(N_states,2) to get_d0_transp/get_d1_transp/get_d2_new_transp,
    and multiplies the :math:`\langle gen | H_{tc} | det \rangle`  value by
    coefs(k,1) (get_d0_transp.irp.f:63). By
    fci_tc_bi/selectors.irp.f:45/64 that slab is exactly
    psi_l_coef_sorted_bi_ortho, which is the array copied here: it is
    read from tc_bi_ortho, i.e. from the file that already sorts the
    biorthogonal coefficients, instead of from fci_tc_bi, which is only
    in the closure of the one executable that hosts a program.

    A copy, not an alias: IRPF90 has no way to name a slice or a
    transpose. Computed lazily, so a closure that never consumes it pays
    nothing.

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`n_states`
       * :c:data:`psi_det_sorted_tc`
       * :c:data:`psi_det_sorted_tc`
       * :c:data:`psi_selectors_size`



.. c:var:: double psi_selectors_coef_lr


    File : :file:`cipsi_tc_bi_ortho/kernel_tc.irp.f`

    .. code:: fortran

        double precision, allocatable	:: psi_selectors_coef_lr	(N_states,2,psi_selectors_size)


    The two metric slabs of each selector as one contiguous (N_states,2)
    block per selector: slab 1 is psi_selectors_coef_l, slab 2 is
    psi_selectors_coef_r. The driver passes psi_selectors_coef_lr(1,1,i)
    to get_d0/get_d1/get_d2; the transcorrelated bodies of those declare
    the dummy coefs(N_states,2) and so read both slabs, which is what the
    fork's select_singles_and_doubles handed its get_d*_new/_transp twins
    as psi_selectors_coef_transp_tc(1,1,interesting(i)). In this closure
    the two slabs are psi_l_coef_sorted_bi_ortho and
    psi_r_coef_sorted_bi_ortho; they are read here from tc_bi_ortho,
    which is in this module's NEED, so that the standalone build edge of
    cipsi_tc_bi_ortho (whose closure has no fci_tc_bi) resolves them.

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`n_states`
       * :c:data:`psi_det_sorted_tc`
       * :c:data:`psi_det_sorted_tc`
       * :c:data:`psi_det_sorted_tc`
       * :c:data:`psi_selectors_size`



.. c:var:: double psi_selectors_coef_r


    File : :file:`cipsi_tc_bi_ortho/kernel_tc.irp.f`

    .. code:: fortran

        double precision, allocatable	:: psi_selectors_coef_r	(N_states,psi_selectors_size)


    Right coefficient :math:`c_i`  of each selector: the second slab of
    psi_selectors_coef_transp_tc, i.e. psi_r_coef_sorted_bi_ortho
    (fci_tc_bi/selectors.irp.f:46/65), which is what
    get_d0_transp.irp.f:62 multiplies the transposed element by.

    At u = 0 the two vectors coincide up to their normalisation and this
    array differs from psi_selectors_coef_l by that one factor; the tau=0
    test asserts sum_i l_i r_i = 1 instead, which is the bi-orthonormality
    the selection assumes.

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`n_states`
       * :c:data:`psi_det_sorted_tc`
       * :c:data:`psi_det_sorted_tc`
       * :c:data:`psi_selectors_size`



.. c:var:: bool pt2_en_root


    File : :file:`cipsi_tc_bi_ortho/kernel_tc.irp.f`

    .. code:: fortran

        logical	:: pt2_en_root


    False: the PT2 energy of a candidate is the plain quotient of the
    two-sided numerator, :math:`\tilde E^{(2)} = \alpha_L \alpha_R / \Delta` ,
    with :math:`\alpha_L = \langle \psi_L | H_{tc} | I \rangle` ,
    :math:`\alpha_R = \langle I | H_{tc} | \psi_R \rangle`  and
    :math:`\Delta = \tilde E^{(0)} - \epsilon_I`  (doc 135, eq:pt2_sci).

    Reproduces plugins/local/cipsi_tc_bi_ortho/selection.irp.f:927-929,
    where val = 4 * psi_h_alpha * alpha_h_psi and
    e_pert = 0.25 * val / delta_E, i.e. exactly alpha_L * alpha_R /
    Delta. The sqrt of the Hermitian Epstein-Nesbet root is kept there
    only as the threshold of the |alpha| > 1e-4 test.

    Independent of kernel_is_hermitian: the denominator-swap A/B (T5a
    section 6) flips this one alone, in a biorthogonal run, and then the
    Hermitian shortcut must stay off.

    The value comes from the EZFIO key tc_keywords/pt2_en_root when the
    file carries it (T5b), and falls back to .False. -- today's TC
    behaviour, i.e. the fork's plain root -- otherwise. The key is
    declared interface: ezfio,ocaml in tc_keywords/EZFIO.cfg, with no
    generated provider: that one would collide with this provider and
    stop 1 on EZFIO files predating the key.




Subroutines / functions
-----------------------

.. c:function:: void build_fock_tmp_tc(void)


    File : :file:`cipsi_tc_bi_ortho/fock_diag.irp.f`

    .. code:: fortran

        subroutine build_fock_tmp_tc(fock_diag_tmp,det_ref,Nint)


    Build the diagonal of the Fock matrix corresponding to a generator
    determinant. $F_{00}$ is $\langle i|H|i \rangle = E_0$.

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`elec_alpha_num`
       * :c:data:`elec_beta_num`
       * :c:data:`mo_num`
       * :c:data:`mo_one_e_integrals`
       * :c:data:`mo_two_e_integrals_jj`
       * :c:data:`n_int`

    Called by:

    .. hlist::
       :columns: 3

       * :c:func:`select_connected`

    Calls:

    .. hlist::
       :columns: 3

       * :c:func:`bitstring_to_list_ab`
       * :c:func:`debug_det`


.. c:function:: void cipsi_tc_json_iteration(void)


    File : :file:`cipsi_tc_bi_ortho/write_cipsi_json.irp.f`

    .. code:: fortran

        subroutine cipsi_tc_json_iteration(algorithm, pt2_data, pt2_data_err, converged, istat)


    Publish one complete TC-CIPSI iteration in one outer transaction.

    Called by:

    .. hlist::
       :columns: 3

       * :c:func:`run_cipsi_tc_bi_ortho_status`
       * :c:func:`run_stochastic_cipsi_tc_bi_ortho_status`
       * :c:func:`tc_pt2_status`

    Calls:

    .. hlist::
       :columns: 3

       * :c:func:`json_add`
       * :c:func:`json_txn_abort`
       * :c:func:`json_txn_begin`
       * :c:func:`json_txn_commit`
       * :c:func:`write_cipsi_json_tc_bi_ortho_full`


.. c:function:: void get_d0(void)


    File : :file:`cipsi_tc_bi_ortho/kernel_tc.irp.f`

    .. code:: fortran

        subroutine get_d0(gen, phasemask, bannedOrb, banned, mat, hij_cache, mask, h, p, sp, coefs, mat_r)


    Transcorrelated body of the nt <= 2 case of splash_pq (T5b rewire):
    dispatches on transpose_two_e_int to get_d0_transp/get_d0_new, which
    accumulate both numerators. `mat` is mat_l, `coefs` the
    (N_states,2) slab pair of psi_selectors_coef_lr, `hij_cache` the
    Hermitian map cache the fork has no use for and ignores.

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`mo_num`
       * :c:data:`n_int`
       * :c:data:`n_states`
       * :c:data:`transpose_two_e_int`

    Called by:

    .. hlist::
       :columns: 3

       * :c:func:`splash_pq`

    Calls:

    .. hlist::
       :columns: 3

       * :c:func:`get_d0_new`
       * :c:func:`get_d0_transp`


.. c:function:: void get_d0_new(void)


    File : :file:`cipsi_tc_bi_ortho/get_d0_good.irp.f`

    .. code:: fortran

        subroutine get_d0_new(gen, phasemask, bannedOrb, banned, mat_l, mat_r, mask, h, p, sp, coefs)



    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`mo_bi_ortho_tc_two_e`
       * :c:data:`mo_num`
       * :c:data:`n_int`
       * :c:data:`n_states`

    Called by:

    .. hlist::
       :columns: 3

       * :c:func:`get_d0`

    Calls:

    .. hlist::
       :columns: 3

       * :c:func:`apply_particles`
       * :c:func:`htilde_mu_mat_opt_bi_ortho_no_3e`


.. c:function:: void get_d0_transp(void)


    File : :file:`cipsi_tc_bi_ortho/get_d0_transp.irp.f`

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

    Called by:

    .. hlist::
       :columns: 3

       * :c:func:`get_d0`

    Calls:

    .. hlist::
       :columns: 3

       * :c:func:`apply_particles`
       * :c:func:`htilde_mu_mat_opt_bi_ortho_no_3e_both`


.. c:function:: void get_d1(void)


    File : :file:`cipsi_tc_bi_ortho/kernel_tc.irp.f`

    .. code:: fortran

        subroutine get_d1(gen, phasemask, bannedOrb, banned, mat, mask, h, p, sp, coefs, mat_r)


    Transcorrelated body of the nt == 3 case of splash_pq: dispatches on
    transpose_two_e_int to get_d1_transp/get_d1_new, which accumulate
    both numerators.

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`mo_num`
       * :c:data:`n_int`
       * :c:data:`n_states`
       * :c:data:`transpose_two_e_int`

    Called by:

    .. hlist::
       :columns: 3

       * :c:func:`splash_pq`

    Calls:

    .. hlist::
       :columns: 3

       * :c:func:`get_d1_new`
       * :c:func:`get_d1_transp`


.. c:function:: void get_d1_new(void)


    File : :file:`cipsi_tc_bi_ortho/get_d1_good.irp.f`

    .. code:: fortran

        subroutine get_d1_new(gen, phasemask, bannedOrb, banned, mat_l, mat_r, mask, h, p, sp, coefs)



    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`mo_bi_ortho_tc_two_e`
       * :c:data:`mo_num`
       * :c:data:`n_int`
       * :c:data:`n_states`

    Called by:

    .. hlist::
       :columns: 3

       * :c:func:`get_d1`

    Calls:

    .. hlist::
       :columns: 3

       * :c:func:`apply_particles`
       * :c:func:`htilde_mu_mat_opt_bi_ortho_no_3e`


.. c:function:: void get_d1_transp(void)


    File : :file:`cipsi_tc_bi_ortho/get_d1_transp.irp.f`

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

    Called by:

    .. hlist::
       :columns: 3

       * :c:func:`get_d1`

    Calls:

    .. hlist::
       :columns: 3

       * :c:func:`apply_particles`
       * :c:func:`htilde_mu_mat_opt_bi_ortho_no_3e_both`


.. c:function:: void get_d2(void)


    File : :file:`cipsi_tc_bi_ortho/kernel_tc.irp.f`

    .. code:: fortran

        subroutine get_d2(gen, phasemask, bannedOrb, banned, mat, mask, h, p, sp, coefs, mat_r)


    Transcorrelated body of the nt == 4 case of splash_pq: dispatches on
    transpose_two_e_int to get_d2_new_transp/get_d2_new, which
    accumulate both numerators.

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`mo_num`
       * :c:data:`n_int`
       * :c:data:`n_states`
       * :c:data:`transpose_two_e_int`

    Called by:

    .. hlist::
       :columns: 3

       * :c:func:`splash_pq`

    Calls:

    .. hlist::
       :columns: 3

       * :c:func:`get_d2_new`
       * :c:func:`get_d2_new_transp`


.. c:function:: void get_d2_new(void)


    File : :file:`cipsi_tc_bi_ortho/get_d2_good.irp.f`

    .. code:: fortran

        subroutine get_d2_new(gen, phasemask, bannedOrb, banned, mat_l, mat_r, mask, h, p, sp, coefs)



    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`mo_bi_ortho_tc_two_e`
       * :c:data:`mo_num`
       * :c:data:`n_int`
       * :c:data:`n_states`

    Called by:

    .. hlist::
       :columns: 3

       * :c:func:`get_d2`


.. c:function:: void get_d2_new_transp(void)


    File : :file:`cipsi_tc_bi_ortho/get_d2_transp.irp.f`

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

    Called by:

    .. hlist::
       :columns: 3

       * :c:func:`get_d2`


.. c:function:: void get_d3_h(void)


    File : :file:`cipsi_tc_bi_ortho/get_d.irp.f`

    .. code:: fortran

        subroutine get_d3_h(gen, bannedOrb, banned, mat, mask, p, sp, coefs)



    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`mo_num`
       * :c:data:`n_int`
       * :c:data:`n_states`

    Calls:

    .. hlist::
       :columns: 3

       * :c:func:`apply_particles`
       * :c:func:`i_h_j`


.. c:function:: void get_d3_htc(void)


    File : :file:`cipsi_tc_bi_ortho/get_d.irp.f`

    .. code:: fortran

        subroutine get_d3_htc(gen, bannedOrb, banned, mat_m, mat_p, mask, p, sp, rcoefs, lcoefs)



    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`mo_num`
       * :c:data:`n_int`
       * :c:data:`n_states`

    Calls:

    .. hlist::
       :columns: 3

       * :c:func:`apply_particles`
       * :c:func:`htilde_mu_mat_bi_ortho_tot`


.. c:function:: void get_phase_bi(void)


    File : :file:`cipsi_tc_bi_ortho/get_d.irp.f`

    .. code:: fortran

        double precision function get_phase_bi(phasemask, s1, s2, h1, p1, h2, p2, Nint)




.. c:function:: void kernel_accumulate(void)


    File : :file:`cipsi_tc_bi_ortho/kernel_tc.irp.f`

    .. code:: fortran

        subroutine kernel_accumulate(istate, e_pert, alpha_h_psi, pt2_data)


    Transcorrelated PT2/variance accounting of one candidate (state
    istate). Plain root: the fork's split of the two-sided quotient by
    sign -- a positive e_pert is not a PT2 lowering and is counted into
    the variance instead. Shifted root: core's accounting (the whole
    e_pert into the PT2, the variance term alpha_h_psi$^2$), which is
    sign-definite and must not be parked in the variance.

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`n_states`
       * :c:data:`pt2_en_root`

    Called by:

    .. hlist::
       :columns: 3

       * :c:func:`fill_buffer_double`
       * :c:func:`fill_buffer_single`
       * :c:func:`kernel_check_tc`


.. c:function:: void kernel_diag(void)


    File : :file:`cipsi_tc_bi_ortho/kernel_tc.irp.f`

    .. code:: fortran

        subroutine kernel_diag(bra, ket, fock_diag_tmp, val)


    $\epsilon_{ket} = \langle \Phi_{ket} | H_{tc} | \Phi_{ket} \rangle$,
    the zeroth-order diagonal of the candidate, as the fork computes it
    in selection.irp.f:922.

    `bra` and `fock_diag_tmp` are ignored: the biorthogonal diagonal is
    rebuilt from ref_bitmask by diag_htilde_mu_mat_fock_bi_ortho
    (slater_tc/slater_tc_opt_diag.irp.f:46), so there is no degree<=2
    shortcut to feed with the generator's Fock diagonal. They stay in the
    signature because the driver and the Hermitian body set share it, and
    because the driver still builds the array: T5b deletes the plumbing,
    which is dead in the fork.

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
       * :c:func:`kernel_check_tc`

    Calls:

    .. hlist::
       :columns: 3

       * :c:func:`diag_htilde_mu_mat_fock_bi_ortho`


.. c:function:: void kernel_elem_l(void)


    File : :file:`cipsi_tc_bi_ortho/kernel_tc.irp.f`

    .. code:: fortran

        subroutine kernel_elem_l(bra, ket, val)


    $\langle \chi_{bra} | H_{tc} | \Phi_{ket} \rangle$, $bra$ on the
    left basis: the value the fork accumulates into mat_l (multiplied by
    the left coefficient), i.e. the second output of the
    htilde_mu_mat_opt_bi_ortho_no_3e_both(det, gen, ...) call of
    get_d0_transp.irp.f:53 and get_d1_transp.irp.f:352.

    htilde_mu_mat_opt_bi_ortho_no_3e(key_j, key_i, Nint, htot) is
    documented as $\langle key_j | H_{tc} | key_i \rangle$ with key_j on
    the LEFT basis (slater_tc/slater_tc_opt.irp.f:143), so bra is its
    first argument. Its name says what the fork does: the selection drops
    the three-electron terms, which is why the fork calls the `_no_3e`
    routine and not a `_tot` one (the only occurrence of
    htilde_mu_mat_bi_ortho_tot in the tree is the dead get_d3_htc of
    get_d.irp.f, and there is no such definition).

    See docs/specs/t5a-kernel-design.md section 3 for the frozen
    signature; the value-by-value agreement with the fork is measured by
    kernel_check_tc.

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`n_int`

    Called by:

    .. hlist::
       :columns: 3

       * :c:func:`kernel_check_tc`
       * :c:func:`splash_p`

    Calls:

    .. hlist::
       :columns: 3

       * :c:func:`htilde_mu_mat_opt_bi_ortho_no_3e`


.. c:function:: void kernel_elem_r(void)


    File : :file:`cipsi_tc_bi_ortho/kernel_tc.irp.f`

    .. code:: fortran

        subroutine kernel_elem_r(bra, ket, val)


    $\langle \chi_{ket} | H_{tc} | \Phi_{bra} \rangle$: the transposed
    twin, the value the fork accumulates into mat_r (multiplied by the
    right coefficient), i.e. the first output of the
    htilde_mu_mat_opt_bi_ortho_no_3e_both(det, gen, ...) call of
    get_d0_transp.irp.f:53.

    The whole body is the argument order of kernel_elem_l: the second
    numerator must never be a hand-written transpose at a call site.

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`n_int`

    Called by:

    .. hlist::
       :columns: 3

       * :c:func:`kernel_check_tc`
       * :c:func:`splash_p`

    Calls:

    .. hlist::
       :columns: 3

       * :c:func:`htilde_mu_mat_opt_bi_ortho_no_3e`


.. c:function:: void kernel_weight(void)


    File : :file:`cipsi_tc_bi_ortho/kernel_tc.irp.f`

    .. code:: fortran

        subroutine kernel_weight(istate, e_pert, coef, psi_h_alpha, alpha_h_psi, s_weight, c0, is_cfg, w)


    Updates w with the transcorrelated selection weight of one
    candidate (state istate): the fork's weight_selection cases, token
    for token -- energy selection ranks by $|$e_pert$|$ whatever its
    sign; case 5 weights the product of the two numerators; case 6 the
    squared coefficient; the CFG variants divide by c0. No
    force-include: the fork has no such rule.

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
       * :c:func:`kernel_check_tc`


.. c:function:: void past_d1(void)


    File : :file:`cipsi_tc_bi_ortho/selection.irp.f`

    .. code:: fortran

        subroutine past_d1(bannedOrb, p)



    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`mo_num`

    Called by:

    .. hlist::
       :columns: 3

       * :c:func:`splash_pq`


.. c:function:: void past_d2(void)


    File : :file:`cipsi_tc_bi_ortho/selection.irp.f`

    .. code:: fortran

        subroutine past_d2(banned, p, sp)



    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`mo_num`

    Called by:

    .. hlist::
       :columns: 3

       * :c:func:`splash_pq`


.. c:function:: void provide_for_tc_pt2(void)


    File : :file:`cipsi_tc_bi_ortho/pt2_stoch_routines.irp.f`

    .. code:: fortran

        subroutine provide_for_tc_pt2



    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`dominant_dets_of_cfgs`
       * :c:data:`n_dominant_dets_of_cfgs`
       * :c:data:`psi_det_sorted_tc`
       * :c:data:`psi_det_sorted_tc`
       * :c:data:`psi_selectors_coef_transp`

    Called by:

    .. hlist::
       :columns: 3

       * :c:func:`run_cipsi_tc_bi_ortho_status`
       * :c:func:`run_stochastic_cipsi_tc_bi_ortho_status`
       * :c:func:`tc_pt2_status`


.. c:function:: void run_cipsi_tc_bi_ortho(void)


    File : :file:`cipsi_tc_bi_ortho/cipsi.irp.f`

    .. code:: fortran

        subroutine run_cipsi_tc_bi_ortho


    Legacy entry point; status is available through the TC status routine.

    Calls:

    .. hlist::
       :columns: 3

       * :c:func:`run_cipsi_tc_bi_ortho_status`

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
       * :c:data:`pt2_match_weight`
       * :c:data:`pt2_overlap`
       * :c:data:`pt2_stoch_istate`
       * :c:data:`eigval_right_tc_bi_orth`
       * :c:data:`selection_weight`
       * :c:data:`state_average_weight`
       * :c:data:`threshold_davidson_pt2`
       * :c:data:`threshold_generators`
       * :c:data:`variance_match_weight`


.. c:function:: void run_cipsi_tc_bi_ortho_status(void)


    File : :file:`cipsi_tc_bi_ortho/cipsi.irp.f`

    .. code:: fortran

        subroutine run_cipsi_tc_bi_ortho_status(status, reason)


    Selected Full Configuration Interaction with deterministic selection and
    stochastic PT2.

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`do_pt2`
       * :c:data:`fock_matrix_tc_mo_tot`
       * :c:data:`h_apply_buffer_allocated`
       * :c:data:`mo_num`
       * :c:data:`n_det`
       * :c:data:`n_det_max`
       * :c:data:`n_int`
       * :c:data:`n_states`
       * :c:data:`n_states_diag`
       * :c:data:`psi_coef`
       * :c:data:`psi_configuration`
       * :c:data:`psi_det`
       * :c:data:`psi_det_generators`
       * :c:data:`psi_det_sorted_gen`
       * :c:data:`psi_det_sorted_tc`
       * :c:data:`psi_energy`
       * :c:data:`psi_energy_with_nucl_rep`
       * :c:data:`pt2_max`
       * :c:data:`pt2_relative_error`
       * :c:data:`ref_bitmask_energy`
       * :c:data:`s2_eig`
       * :c:data:`save_wf_after_selection`
       * :c:data:`selection_factor`
       * :c:data:`threshold_generators`

    Called by:

    .. hlist::
       :columns: 3

       * :c:func:`run_cipsi_tc`
       * :c:func:`run_cipsi_tc_bi_ortho`

    Calls:

    .. hlist::
       :columns: 3

       * :c:func:`check_mem`
       * :c:func:`cipsi_tc_json_iteration`
       * :c:func:`copy_h_apply_buffer_to_wf`
       * :c:func:`diagonalize_ci_tc_bi_ortho`
       * :c:func:`ezfio_get_hartree_fock_energy`
       * :c:func:`ezfio_has_hartree_fock_energy`
       * :c:func:`increment_n_iter`
       * :c:func:`make_s2_eigenfunction`
       * :c:func:`omp_selection`
       * :c:func:`print_extrapolated_energy`
       * :c:func:`print_summary_tc`
       * :c:func:`provide_for_tc_pt2`
       * :c:func:`pt2_alloc`
       * :c:func:`pt2_dealloc`
       * :c:func:`pt2_stochastic`
       * :c:func:`save_energy`
       * :c:func:`save_wavefunction`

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
       * :c:data:`pt2_match_weight`
       * :c:data:`pt2_overlap`
       * :c:data:`pt2_stoch_istate`
       * :c:data:`eigval_right_tc_bi_orth`
       * :c:data:`selection_weight`
       * :c:data:`state_average_weight`
       * :c:data:`threshold_davidson_pt2`
       * :c:data:`threshold_generators`
       * :c:data:`variance_match_weight`


.. c:function:: void run_pouet(void)


    File : :file:`cipsi_tc_bi_ortho/stochastic_cipsi.irp.f`

    .. code:: fortran

        subroutine run_pouet


    Selected Full Configuration Interaction with Stochastic selection and PT2.

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`fock_matrix_tc_mo_tot`
       * :c:data:`h_apply_buffer_allocated`
       * :c:data:`mo_l_coef`
       * :c:data:`mo_num`
       * :c:data:`mo_r_coef`


.. c:function:: void run_stochastic_cipsi_tc_bi_ortho(void)


    File : :file:`cipsi_tc_bi_ortho/stochastic_cipsi.irp.f`

    .. code:: fortran

        subroutine run_stochastic_cipsi_tc_bi_ortho


    Legacy entry point; status is available through the TC status routine.

    Calls:

    .. hlist::
       :columns: 3

       * :c:func:`run_stochastic_cipsi_tc_bi_ortho_status`

    Touches:

    .. hlist::
       :columns: 3

       * :c:data:`n_det`
       * :c:data:`c0_weight`
       * :c:data:`eigval_right_tc_bi_orth`
       * :c:data:`eigval_right_tc_bi_orth`
       * :c:data:`eigval_right_tc_bi_orth`
       * :c:data:`eigval_right_tc_bi_orth`
       * :c:data:`psi_coef`
       * :c:data:`psi_det`
       * :c:data:`psi_det_size`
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


.. c:function:: void run_stochastic_cipsi_tc_bi_ortho_status(void)


    File : :file:`cipsi_tc_bi_ortho/stochastic_cipsi.irp.f`

    .. code:: fortran

        subroutine run_stochastic_cipsi_tc_bi_ortho_status(status, reason)


    Selected Full Configuration Interaction with Stochastic selection and PT2.

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`angle_left_right`
       * :c:data:`fock_matrix_tc_mo_tot`
       * :c:data:`h_apply_buffer_allocated`
       * :c:data:`mo_bi_ortho_tc_two_e_transp`
       * :c:data:`mo_l_coef`
       * :c:data:`mo_num`
       * :c:data:`mo_r_coef`
       * :c:data:`n_det`
       * :c:data:`n_det_max`
       * :c:data:`n_states`
       * :c:data:`n_states_diag`
       * :c:data:`psi_configuration`
       * :c:data:`psi_det`
       * :c:data:`psi_det_sorted_tc`
       * :c:data:`psi_energy`
       * :c:data:`psi_l_coef_bi_ortho`
       * :c:data:`psi_r_coef_bi_ortho`
       * :c:data:`pt2_max`
       * :c:data:`pt2_relative_error`
       * :c:data:`selection_factor`
       * :c:data:`tc_2e_3idx_coulomb_integrals_transp`
       * :c:data:`threshold_generators`
       * :c:data:`transpose_two_e_int`

    Called by:

    .. hlist::
       :columns: 3

       * :c:func:`run_cipsi_tc`
       * :c:func:`run_stochastic_cipsi_tc_bi_ortho`

    Calls:

    .. hlist::
       :columns: 3

       * :c:func:`check_mem`
       * :c:func:`cipsi_tc_json_iteration`
       * :c:func:`copy_h_apply_buffer_to_wf_tc`
       * :c:func:`diagonalize_ci_tc_bi_ortho`
       * :c:func:`increment_n_iter`
       * :c:func:`print_extrapolated_energy`
       * :c:func:`print_summary_tc`
       * :c:func:`provide_for_tc_pt2`
       * :c:func:`pt2_alloc`
       * :c:func:`pt2_dealloc`
       * :c:func:`pt2_stochastic`
       * :c:func:`save_energy`

    Touches:

    .. hlist::
       :columns: 3

       * :c:data:`n_det`
       * :c:data:`c0_weight`
       * :c:data:`eigval_right_tc_bi_orth`
       * :c:data:`eigval_right_tc_bi_orth`
       * :c:data:`eigval_right_tc_bi_orth`
       * :c:data:`eigval_right_tc_bi_orth`
       * :c:data:`psi_coef`
       * :c:data:`psi_det`
       * :c:data:`psi_det_size`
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


.. c:function:: void tc_pt2(void)


    File : :file:`cipsi_tc_bi_ortho/pt2.irp.f`

    .. code:: fortran

        subroutine tc_pt2


    Legacy entry point; status is available through tc_pt2_status.

    Calls:

    .. hlist::
       :columns: 3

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


.. c:function:: void tc_pt2_status(void)


    File : :file:`cipsi_tc_bi_ortho/pt2.irp.f`

    .. code:: fortran

        subroutine tc_pt2_status(status, reason)


    Selected Full Configuration Interaction with Stochastic selection and PT2.

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`do_pt2`
       * :c:data:`fock_matrix_tc_mo_tot`
       * :c:data:`h_apply_buffer_allocated`
       * :c:data:`mo_bi_ortho_tc_two_e_transp`
       * :c:data:`mo_num`
       * :c:data:`n_det`
       * :c:data:`n_states`
       * :c:data:`psi_configuration`
       * :c:data:`psi_energy`
       * :c:data:`psi_energy_with_nucl_rep`
       * :c:data:`pt2_relative_error`
       * :c:data:`tc_2e_3idx_coulomb_integrals_transp`
       * :c:data:`threshold_generators`
       * :c:data:`transpose_two_e_int`

    Called by:

    .. hlist::
       :columns: 3

       * :c:func:`run_pt2_tc`
       * :c:func:`tc_pt2`

    Calls:

    .. hlist::
       :columns: 3

       * :c:func:`check_mem`
       * :c:func:`cipsi_tc_json_iteration`
       * :c:func:`diagonalize_ci_tc_bi_ortho`
       * :c:func:`increment_n_iter`
       * :c:func:`print_extrapolated_energy`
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
       * :c:data:`threshold_generators`
       * :c:data:`variance_match_weight`


.. c:function:: void write_cipsi_json_tc_bi_ortho(void)


    File : :file:`cipsi_tc_bi_ortho/write_cipsi_json.irp.f`

    .. code:: fortran

        subroutine write_cipsi_json_tc_bi_ortho(pt2_data, pt2_data_err)


    Legacy entry point for callers that do not own a JSON transaction.

    Calls:

    .. hlist::
       :columns: 3

       * :c:func:`write_cipsi_json_tc_bi_ortho_full`


.. c:function:: void write_cipsi_json_tc_bi_ortho_full(void)


    File : :file:`cipsi_tc_bi_ortho/write_cipsi_json.irp.f`

    .. code:: fortran

        subroutine write_cipsi_json_tc_bi_ortho_full(pt2_data, pt2_data_err, history_length, rollback)


    Write the current TC-CIPSI snapshot and its state-fastest history.
    The caller owns the outer JSON transaction.

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`energy_iterations`
       * :c:data:`human_t0`
       * :c:data:`n_csf`
       * :c:data:`n_det`
       * :c:data:`n_iter`
       * :c:data:`n_iter_max`
       * :c:data:`n_states`
       * :c:data:`only_expected_s2`
       * :c:data:`psi_configuration`
       * :c:data:`psi_energy`
       * :c:data:`psi_energy_with_nucl_rep`
       * :c:data:`s2_eig`

    Called by:

    .. hlist::
       :columns: 3

       * :c:func:`cipsi_tc_json_iteration`
       * :c:func:`write_cipsi_json_tc_bi_ortho`

    Calls:

    .. hlist::
       :columns: 3

       * :c:func:`json_add`
       * :c:func:`lock_io`
       * :c:func:`resident_memory`
       * :c:func:`unlock_io`
       * :c:func:`wall_time`

