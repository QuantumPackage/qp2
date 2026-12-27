.. _kernel_check_h: 
 
.. program:: kernel_check_h 
 
============== 
kernel_check_h 
============== 
 
 
 
 
 Unit check of the Hermitian body set of the CIPSI selection kernel 
 (src/selectors_kernel), on the wave function stored in the EZFIO 
 directory given to `qp run kernel_check_h <ezfio>`; see 
 tests/tc/tools/kernel_check.bats. 
  
 The fixed list is the first 10 determinants of psi_det, and the checks 
 are, for every ordered pair (generator i, candidate j) of that list: 
  
  * kernel_elem_l(det_i,det_j) == kernel_elem_r(det_i,det_j), to 1e-14 
    relative. For a Hermitian Hamiltonian left and right are one 
    function, and this is the element-wise twin of an energy-only 
    tau=0 check: an energy is quadratic in the element and cannot see 
    a swapped left/right side, an element can. 
  * kernel_diag(det_i,det_j) == <det_j|H|det_j> computed by i_H_j, to 
    1e-14 relative, the generator's Fock diagonal being rebuilt for 
    each i. The Fock route and i_H_j sum the same quantity in two 
    different orders, so they agree to rounding, not bit for bit. 
    diag_H_mat_elem_fock STOPs beyond a double excitation 
    (slater_rules.irp.f:1784), so the pairs with degree > 2 are skipped 
    and counted: that is the routine's precondition, and it is also the 
    driver's domain, get_d0/get_d1/get_d2 building candidates by 
    applying at most two particles to the generator. 
  
 Exit status 0 only when both hold (`stop 1` otherwise), so the bats 
 wrapper is a gate. Nothing is written to the EZFIO directory. 
 
 Needs: 
 
 .. hlist:: 
    :columns: 3 
 
    * :c:data:`c0_weight` 
    * :c:data:`mo_num` 
    * :c:data:`n_det` 
    * :c:data:`n_int` 
    * :c:data:`n_states` 
    * :c:data:`psi_det` 
    * :c:data:`read_wf` 
    * :c:data:`weight_selection` 
 
 Calls: 
 
 .. hlist:: 
    :columns: 3 
 
    * :c:func:`build_fock_tmp` 
    * :c:func:`get_excitation_degree` 
    * :c:func:`i_h_j` 
    * :c:func:`kernel_accumulate` 
    * :c:func:`kernel_diag` 
    * :c:func:`kernel_elem_l` 
    * :c:func:`kernel_elem_r` 
    * :c:func:`kernel_weight` 
    * :c:func:`pt2_alloc` 
 
 Touches: 
 
 .. hlist:: 
    :columns: 3 
 
    * :c:data:`read_wf` 
    * :c:data:`weight_selection` 
