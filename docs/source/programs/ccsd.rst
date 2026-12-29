.. _ccsd:

.. program:: ccsd

========
ccsd
========




 CCSD program.
 A closed-shell reference runs the spatial-orbital code
 (run_ccsd_space_orb). An open-shell reference goes through
 run_ccsd_open_shell, which prints the (core, open, virtual)
 partition of the CC space and dispatches on the cc_open_shell
 |EZFIO| character: SPIN_ORBITAL (default) runs the spin-orbital
 code unchanged. SR runs the full spin-adapted doublet driver; PSA runs
 the linear spin-adapted doublet driver.

 Needs:

 .. hlist::
    :columns: 3

    * :c:data:`cc_list_occ_spin`
    * :c:data:`read_wf`

 Calls:

 .. hlist::
    :columns: 3

    * :c:func:`run_ccsd_open_shell`
    * :c:func:`run_ccsd_space_orb`

 Touches:

 .. hlist::
    :columns: 3

    * :c:data:`read_wf`
