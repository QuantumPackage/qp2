.. _audit_sorted_tc:

.. program:: audit_sorted_tc

================
audit_sorted_tc
================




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
