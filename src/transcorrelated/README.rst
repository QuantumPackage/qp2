==================
transcorrelated
==================

Driver module (T6b, D4): thin drivers over the core FCI/CIPSI/casscf,
the TC selector/space-class providers, TC PT2 routines, and the TC
property/natorb/QMC-interface drivers.

Scope (per docs/specs/t6b-movement-manifest.md section 1d):

- the TC driver programs (``fci_tc_bi_ortho``, ``diagonalize_tc_h``,
  ``pt2_tc``, ``kernel_check_tc``, ``audit_sorted_tc``, ``bi_ort_ints``,
  ``spher_harm``, …);
- the TC selector/space-class providers (after the ``tc_`` renames of
  ``fci_tc_bi/class.irp.f`` and ``fci_tc_bi/selectors.irp.f``);
- TC PT2 routines and the TC property/natorb/QMC-interface drivers.

Body-set invariant (manifest section 3a, binding): this module hosts NO
body-set file. The two TC body sets (``kernel_tc.irp.f`` in plugin
``cipsi_tc_bi_ortho``, ``kernel_loop_tc.irp.f`` in plugin ``fci_tc_bi``)
stay in their plugin modules and may enter only closures that exclude
``src/selectors_kernel``. NEED is finalized at the move step so that the
TC program closures carry exactly the TC body set and no Hermitian one.

EZFIO groups owned (after the step-6 key distribution): the
driver/eigensolver/PT2 subset of ``tc_keywords`` keys (rename
``tc_keywords`` → ``transcorrelated``), ``tc_gs_energy``/``tc_gs_var``
(from ``tc_bi_ortho``), and the ``fci_tc_bi`` driver keys (pending the
``save_energy.irp.f`` verdict — see the T6b ledger: the caller-grep found
live callers, so that file STAYS in the plugin and its keys keep their
group). Defaults carried verbatim (inert).
