===============
tc_hamiltonian
===============

Library module (T6b, D4): the transcorrelated Hamiltonian's integral
pieces — one-/effective two-/three-body pieces and the sigma apply.

Scope (per docs/specs/t6b-movement-manifest.md section 1b):

- effective potential maps (``ao_tc_eff_map``) and AO one-electron
  integrals (``ao_many_one_e_ints``);
- Jastrow/μ-of-r one- and two-electron integrals and derivatives
  (``non_h_ints_mu``, ``jastrow``);
- bi-orthogonal and normal-ordered three-body pieces (``bi_ort_ints``,
  ``ortho_three_e_ints``, ``normal_order_old`` live files);
- Slater-determinant TC matrix elements and the sigma apply (``slater_tc``,
  ``tc_bi_ortho/h_tc_u0``, ``non_hermit_dav/htilde_mat``,
  ``fci_tc_bi/copy_wf``) and the TC ``get_d*`` matrix-element support
  routines;
- spherical-harmonic pieces (``spher_harm`` library files).

EZFIO groups owned (after the step-6 key distribution): all 37 ``jastrow``
keys (rename ``jastrow`` → ``tc_hamiltonian``) and the integral/grid subset
of ``tc_keywords`` keys (rename ``tc_keywords`` → ``tc_hamiltonian``;
key-by-key split confirmed at move time). Defaults carried verbatim —
non-TC runs never read these keys.

One-way D3: core modules only. NEED is finalized at each move step.
