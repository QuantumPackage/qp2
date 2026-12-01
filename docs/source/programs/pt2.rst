.. _pt2: 
 
.. program:: pt2 
 
=== 
pt2 
=== 
 
 
 
 
 Second order perturbative correction to the wave function contained 
 in the |EZFIO| directory. 
  
 This programs runs the stochastic |PT2| correction on all 
 :option:`determinants n_states` wave functions stored in the |EZFIO| 
 directory. 
  
 The main option for the |PT2| correction is the 
 :option:`perturbation pt2_relative_error` which is the relative 
 stochastic error on the |PT2| to reach before stopping the 
 sampling. 
  
 
 Needs: 
 
 .. hlist:: 
    :columns: 3 
 
    * :c:data:`all_mo_integrals` 
    * :c:data:`ezfio_filename` 
    * :c:data:`mo_num` 
    * :c:data:`mo_two_e_integrals_jj` 
    * :c:data:`pair_cache` 
    * :c:data:`psi_energy` 
    * :c:data:`read_wf` 
    * :c:data:`threshold_generators` 
 
 Calls: 
 
 .. hlist:: 
    :columns: 3 
 
    * :c:func:`pair_block_stats_init` 
    * :c:func:`run` 
 
 Touches: 
 
 .. hlist:: 
    :columns: 3 
 
    * :c:data:`pt2_match_weight` 
    * :c:data:`pt2_overlap` 
    * :c:data:`pt2_stoch_istate` 
    * :c:data:`read_wf` 
    * :c:data:`selection_weight` 
    * :c:data:`state_average_weight` 
    * :c:data:`threshold_davidson_pt2` 
    * :c:data:`threshold_generators` 
    * :c:data:`variance_match_weight` 
