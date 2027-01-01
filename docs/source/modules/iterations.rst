.. _module_iterations:

.. program:: iterations

.. default-role:: option

==========
iterations
==========

Iteration counters and energy history, for the extrapolation to the
|FCI| limit.

:c:data:`n_iter` and :c:data:`n_iter_max` count the iterations
(:c:func:`increment_n_iter`), and the energies of the iterations are
stored in :c:data:`energy_iterations` (the variational energies) and
:c:data:`pt2_iterations` (the |PT2| energies).
:c:data:`extrapolated_energy` is the value extrapolated to the |FCI|
limit, computed and printed by :c:func:`print_extrapolated_energy`,
and the summary of the calculation is printed by
:c:func:`print_summary` (or :c:func:`print_summary_tc` for the
transcorrelated variant). Both printers take the state irrep labels from
:ref:`module_symmetry_det` when they are usable (a ``# Irrep`` row, with a
``# Purity`` row when a state has no definite irrep, in the summary table;
an ``Irrep:`` field in the extrapolation headings) and are unchanged
otherwise; see the ``symmetry_det`` documentation.



Providers
---------

.. c:var:: double energy_iterations


    File : :file:`iterations/iterations.irp.f`

    .. code:: fortran

        double precision, allocatable	:: energy_iterations	(n_states,N_iter_max)
        double precision, allocatable	:: pt2_iterations	(n_states,N_iter_max)
        double precision, allocatable	:: extrapolated_energy	(N_iter_max,N_states)


    The energy at each iteration for the extrapolations

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`n_iter_max`
       * :c:data:`n_states`



.. c:var:: double extrapolated_energy


    File : :file:`iterations/iterations.irp.f`

    .. code:: fortran

        double precision, allocatable	:: energy_iterations	(n_states,N_iter_max)
        double precision, allocatable	:: pt2_iterations	(n_states,N_iter_max)
        double precision, allocatable	:: extrapolated_energy	(N_iter_max,N_states)


    The energy at each iteration for the extrapolations

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`n_iter_max`
       * :c:data:`n_states`



.. c:var:: int n_iter


    File : :file:`iterations/iterations.irp.f`

    .. code:: fortran

        integer	:: n_iter


    Number of CIPSI iterations



.. c:var:: int n_iter_max


    File : :file:`iterations/iterations.irp.f`

    .. code:: fortran

        integer	:: n_iter_max


    Max number of iterations for extrapolations

    Needed by:

    .. hlist::
       :columns: 3

       * :c:data:`energy_iterations`


.. c:var:: double pt2_iterations


    File : :file:`iterations/iterations.irp.f`

    .. code:: fortran

        double precision, allocatable	:: energy_iterations	(n_states,N_iter_max)
        double precision, allocatable	:: pt2_iterations	(n_states,N_iter_max)
        double precision, allocatable	:: extrapolated_energy	(N_iter_max,N_states)


    The energy at each iteration for the extrapolations

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`n_iter_max`
       * :c:data:`n_states`




Subroutines / functions
-----------------------

.. c:function:: void increment_n_iter(void)


    File : :file:`iterations/iterations.irp.f`

    .. code:: fortran

        subroutine increment_n_iter(e, pt2_data)


    Does what is necessary to increment n_iter

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`energy_iterations`
       * :c:data:`n_det`
       * :c:data:`n_iter`
       * :c:data:`n_iter_max`
       * :c:data:`n_states`

    Called by:

    .. hlist::
       :columns: 3

       * :c:func:`run_cipsi_status`
       * :c:func:`run_stochastic_cipsi_status`
       * :c:func:`tc_pt2_status`

    Calls:

    .. hlist::
       :columns: 3

       * :c:func:`extrapolate_data`


.. c:function:: void print_cipsi_rule(void)


    File : :file:`iterations/print_summary.irp.f`

    .. code:: fortran

        subroutine print_cipsi_rule(n_st)


    Rule of the CIPSI table of the summary stream.

    The header rule and the rule that closes the table have the width of one
    row of :c:func:`print_summary`, so the two cannot drift apart.

    Called by:

    .. hlist::
       :columns: 3

       * :c:func:`kernel_cipsi_finalize`
       * :c:func:`print_summary`


.. c:function:: void print_extrapolated_energy(void)


    File : :file:`iterations/print_extrapolation.irp.f`

    .. code:: fortran

        subroutine print_extrapolated_energy


    Print the table-only extrapolated energies for the current iteration.

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`energy_iterations`
       * :c:data:`n_det`
       * :c:data:`n_iter`
       * :c:data:`n_states`

    Called by:

    .. hlist::
       :columns: 3

       * :c:func:`run_cipsi_status`
       * :c:func:`run_stochastic_cipsi_status`
       * :c:func:`tc_pt2_status`

    Calls:

    .. hlist::
       :columns: 3

       * :c:func:`pg_state_irrep_head`


.. c:function:: void print_summary(void)


    File : :file:`iterations/print_summary.irp.f`

    .. code:: fortran

        subroutine print_summary(e_,pt2_data,pt2_data_err,n_det_,n_configuration_,n_st,s2_)


    Print the full CIPSI summary for one valid iteration.

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`csf_based`
       * :c:data:`do_pt2`
       * :c:data:`n_csf`
       * :c:data:`pg_n_col`
       * :c:data:`s2_eig`


.. c:function:: void print_summary_tc(void)


    File : :file:`iterations/summary_tc.irp.f`

    .. code:: fortran

        subroutine print_summary_tc(e_,pt2_data,pt2_data_err,n_det_,n_configuration_,n_st,s2_)


    Print the extrapolated energy in the output

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`do_pt2`
       * :c:data:`n_csf`
       * :c:data:`only_expected_s2`
       * :c:data:`s2_eig`

    Called by:

    .. hlist::
       :columns: 3

       * :c:func:`kernel_cipsi_print_summary`
       * :c:func:`tc_pt2_status`
