======
tc_scf
======

Core module (T6b, D4): the TC-SCF Fock builder passed to the generic SCF
driver. Replaces the same-named plugin; the EZFIO group ``tc_scf`` is
unchanged (no fixture or bats breakage — ``qp get tc_scf tcscf_energy``
keeps working).

Scope (per docs/specs/t6b-movement-manifest.md section 1c):

- the TC-SCF Fock builder (AO and MO Fock matrices of H̃, ``fock_tc*``);
- the bi-orthogonal TC-SCF DIIS/damping loops passed to the generic SCF
  driver;
- left/right angle minimization, and the TC-SCF driver program.

Program names are unchanged (``tc_scf``, ``diis_history_qp_test``,
``minimize_tc_angles``, ``molden_lr_mos``, ``print_overlap_bi_ort``,
``write_ao_2e_tc_integ``); only their binary paths in ``data/executables``
change. EZFIO group ``tc_scf`` keys keep their paths.

Note: ``fock_three_bi_ortho.irp.f`` (the three-body bi-orthogonal Fock,
defining ``fock_a/b_tot_3e_bi_orth``) lives in ``tc_hamiltonian`` — the
mutual tc_hamiltonian↔tc_scf provider dependency found at move time makes
the module graph cyclic otherwise; this matches the one-way
``tc_scf → tc_hamiltonian`` NEED below.

NEED: hartree_fock scf_utils bi_ortho tc_hamiltonian (one-way D3).
