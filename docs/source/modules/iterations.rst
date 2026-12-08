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

       * :c:func:`run_cipsi`
       * :c:func:`run_stochastic_cipsi`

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

       * :c:func:`print_summary`
       * :c:func:`run_cipsi`
       * :c:func:`run_stochastic_cipsi`

 
.. c:function:: void print_extrapolated_energy(void)


    File : :file:`iterations/print_extrapolation.irp.f`

    .. code:: fortran

        subroutine print_extrapolated_energy(e_,pt2_data,pt2_data_err,n_det_)


    Extrapolation tables and final boxes of the summary stream.
    
    Called once, at the very end of the run, after the last iteration has
    been added to the rolling window. One table per state: two columns for
    the ground state, four (with the excitation energies) for the excited
    states; then one box per state with the final numbers.
    
    The first printed row is the fit on the two points with the smallest
    |PT2|; it is the value repeated in the `extrapolated` row of the box.
    Like the historical routine, the newest point (slot N_iter_p) is not a
    table row.

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`energy_iterations`
       * :c:data:`ha_to_ev`
       * :c:data:`human_quiet`
       * :c:data:`n_iter`
       * :c:data:`n_states`
       * :c:data:`pg_n_col`

    Called by:

    .. hlist::
       :columns: 3

       * :c:func:`run_cipsi`
       * :c:func:`run_stochastic_cipsi`

    Calls:

    .. hlist::
       :columns: 3

       * :c:func:`wall_time`

 
.. c:function:: void print_summary(void)


    File : :file:`iterations/print_summary.irp.f`

    .. code:: fortran

        subroutine print_summary(e_,pt2_data,pt2_data_err,n_det_,n_configuration_,n_st,s2_)


    One row per state of the CIPSI table of the summary stream.
    
    The header and the rule are printed on the first call; each call then
    prints one row per state. The per-iteration record (Ndet, E, E+PT2,
    E+RPT2, |PT2|) is written to the JSON document by
    :c:func:`write_cipsi_json`; this table is for the human reader.
    
    `it` counts the calls, so the iteration number stays right in the
    extra-iteration block, which runs after the rolling window `N_iter` is
    full (N_iter stops at N_iter_max = 8).
    
    E_var is the variational energy of the state, the E term of E+PT2.
    dE+PT2 is the difference with the same state at the previous call, `--`
    when there is none. t(s) is the elapsed wall time of the run, printed on
    the state-1 row only.
    
    With several states a blank line separates the blocks of consecutive
    iterations, so one iteration reads as one group; single-state runs have
    one row per iteration and stay packed.

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`human_quiet`

    Called by:

    .. hlist::
       :columns: 3

       * :c:func:`run_cipsi`
       * :c:func:`run_stochastic_cipsi`

    Calls:

    .. hlist::
       :columns: 3

       * :c:func:`print_cipsi_rule`
       * :c:func:`wall_time`

 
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

