.. _cipsi_orb_opt:

.. program:: cipsi_orb_opt

==============
cipsi_orb_opt
==============




 Full orbital optimization in which the wave function grows as the
 optimization proceeds. Sets read_wf so that the wave function is
 read from the EZFIO file, then calls run_optimization_mos_CIPSI,
 which alternates stochastic CIPSI steps and orbital optimizations,
 doubling N_det_max after each cycle, until the wave function
 contains more than n_det_max_opt determinants.

 Needs:

 .. hlist::
    :columns: 3

    * :c:data:`read_wf`

 Calls:

 .. hlist::
    :columns: 3

    * :c:func:`json_finalize`
    * :c:func:`json_init`
    * :c:func:`run_optimization_mos_cipsi`

 Touches:

 .. hlist::
    :columns: 3

    * :c:data:`ci_electronic_energy`
    * :c:data:`ci_electronic_energy`
    * :c:data:`ci_electronic_energy`
    * :c:data:`ci_energy`
    * :c:data:`ci_electronic_energy`
    * :c:data:`psi_configuration`
    * :c:data:`n_det`
    * :c:data:`n_det_max`
    * :c:data:`c0_weight`
    * :c:data:`ci_energy`
    * :c:data:`mo_coef`
    * :c:data:`psi_coef`
    * :c:data:`psi_det_sorted_bit`
    * :c:data:`psi_det_sorted_bit`
    * :c:data:`psi_configuration`
    * :c:data:`psi_det`
    * :c:data:`psi_det_size`
    * :c:data:`psi_det_sorted_bit`
    * :c:data:`psi_energy`
    * :c:data:`psi_energy`
    * :c:data:`pt2_match_weight`
    * :c:data:`pt2_overlap`
    * :c:data:`pt2_stoch_istate`
    * :c:data:`read_wf`
    * :c:data:`selection_weight`
    * :c:data:`state_average_weight`
    * :c:data:`threshold_davidson_pt2`
    * :c:data:`threshold_generators`
    * :c:data:`two_e_dm_mo`
    * :c:data:`variance_match_weight`
