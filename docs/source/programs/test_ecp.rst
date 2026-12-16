.. _test_ecp: 
 
.. program:: test_ecp 
 
======== 
test_ecp 
======== 
 
 
 
 
 Dump the |AO| pseudopotential integrals with tags, and measure the 
 wall time of the two providers that compute them. 
  
 The first two lines are the provider times of the ECP kernel, so that 
 two runs (legacy and factored) can be compared on the same quantity: 
  
     INFO time_local <seconds>      ao_pseudo_integrals_local 
     INFO time_nonlocal <seconds>   ao_pseudo_integrals_non_local 
  
 Each one is the elapsed time of the first use of its provider, so the 
 timed region is the ECP integral computation only: not the overlap, 
 kinetic or nuclear attraction integrals, and not the process start. 
 Run with `OMP_NUM_THREADS=1` for a single-threaded number. 
  
 Since the factored kernel, the two matrices come from ONE grouped 
 provider (they share every one-centre projection), so `time_nonlocal` 
 is the time of a no-op: it is `time_local` that carries the whole ECP 
 cost now, and the two numbers of a run before this change are not 
 comparable with the two numbers of a run after it. 
  
 Then the configuration as `INFO` lines and the full square matrices as 
  
     ECPL  i j value    ao_pseudo_integrals_local(i,j) 
     ECPNL i j value    ao_pseudo_integrals_non_local(i,j) 
     ECP   i j value    ao_pseudo_integrals(i,j) 
  
 so that two runs differing only by the ECP kernel can be diffed on the 
 tagged lines (`QP3/specs/ecp_diff.awk`); the `INFO` lines are not 
 compared. When `do_pseudo` is false the matrices are exact zeros, which 
 is what the all-electron fixture asserts. 
  
 Why the ECP work lives in the three procedures below instead of in this 
 body: IRPF90 provides every entity that a scope needs at the top of 
 that scope, not at the statement where it is written. Written in this 
 body, `wall_time / PROVIDE / wall_time` measures nothing — the 
 generated `IRPF90_temp/test_ecp.irp.F90` calls 
 `provide_ao_pseudo_integrals_local` above the first `wall_time` and 
 both timings print exactly 0 for a 44-AO Cu run that takes 2 s; the 
 same happens with the block moved inside `if (ao_num > 0)`, whose needs 
 go to the top of the block. A procedure is a scope of its own, so 
 `ecp_compute_local` and `ecp_compute_nonlocal` keep their single 
 provider call between the two `wall_time` calls of the caller. 
 
 Calls: 
 
 .. hlist:: 
    :columns: 3 
 
    * :c:func:`ecp_compute_local` 
    * :c:func:`ecp_compute_nonlocal` 
    * :c:func:`ecp_dump` 
    * :c:func:`wall_time` 
