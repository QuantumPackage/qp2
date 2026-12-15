# Documentation index

Read in this order: (1) this router, (2) `python3 ai/bin/qp_docs.py search
"<terms>"`, (3) `git grep -n "<exact string>"` for a literal. Code-entity and
dependency questions (what provides X, what changes if Y is touched) go to
`qp rag query` / `qp rag graph` (AGENTS.md §13), not here.

Every path on this page exists in the tree; the inventory block at the end is
machine-checked by `ai/bin/check_ai.py` (check C2).

## Task router

| question | primary page | secondary |
|---|---|---|
| install and build QP | `INSTALL.rst` | `docs/source/intro/install.rst` |
| configure, install a dependency | `docs/source/users_guide/configure.rst` | `INSTALL.rst` |
| first SCF, the end-to-end tutorial | `docs/source/users_guide/quickstart.rst` | `docs/source/programs/scf.rst` |
| SCF keywords, ROHF/UHF | `docs/source/programs/scf.rst` | `docs/source/modules/hartree_fock.rst` |
| Kohn-Sham SCF, range separation | `docs/source/programs/ks_scf.rst` | `docs/source/programs/rs_ks_scf.rst` |
| CIPSI selection and stopping criteria | `docs/source/users_guide/cipsi.rst` | `docs/source/programs/fci.rst` |
| excited states | `docs/source/users_guide/excited_states.rst` | `docs/source/programs/cis.rst` |
| CCSD, CCSD(T) | `docs/source/programs/ccsd.rst` | `docs/source/modules/ccsd.rst` |
| MP2, MRCI, CASSCF | `docs/source/programs/mp2.rst` | `docs/source/programs/mrci.rst` |
| EZFIO keyword syntax (`EZFIO.cfg`) | `docs/source/programmers_guide/ezfio.rst` | `docs/source/users_guide/qp_edit.rst` |
| `qp edit`, `qp reset` | `docs/source/users_guide/qp_edit.rst` | `docs/source/users_guide/qp_reset.rst` |
| parallelism, OpenMP threads | `docs/source/users_guide/parallelism.rst` | `AGENTS.md` |
| plugins | `docs/source/programmers_guide/plugins.rst` | `docs/source/users_guide/plugins.rst` |
| add a module | `docs/source/programmers_guide/programming.rst` | `AGENTS.md` |
| add a program | `docs/source/programmers_guide/programming.rst` | `AGENTS.md` |
| add a DFT functional | `docs/source/programmers_guide/new_ks.rst` | `src/README.rst` |
| IRPF90 syntax and directives | `AGENTS.md` | `docs/source/programmers_guide/conventions.rst` |
| the Rust command-line tools | `docs/source/programmers_guide/rust_tooling.rst` | `rust/README.md` |
| tests (bats, `qp_test`) | `docs/source/programmers_guide/qp_test.rst` | `tests/bats/common.bats.sh` |
| the JSON result document | `src/json/README.rst` | `src/json/DESIGN.md` |
| printing (CI vectors, integrals) | `docs/source/users_guide/printing.rst` | `docs/source/programs/print.rst` |
| interfaces (Molden, FCIDUMP, TREXIO) | `docs/source/users_guide/interfaces.rst` | `docs/source/programs/molden.rst` |
| natural orbitals | `docs/source/users_guide/natural_orbitals.rst` | `docs/source/programs/save_natorb.rst` |
| molecular symmetry | `docs/source/users_guide/symmetry.rst` | `docs/source/programs/symmetry_mo.rst` |
| `qpsh`, the `qp` shell function | `docs/source/users_guide/qpsh.rst` | `docs/source/users_guide/quickstart.rst` |
| code-model RAG (`qp rag`) | `AGENTS.md` | `scripts/rag/qp_rag.py` |
| module reference pages | `docs/source/modules/fci.rst` | `docs/source/modules/cipsi.rst` |

## Inventory

Sorted, one path per line: every `docs/source/**/*.rst` plus the non-Sphinx
pages (`AGENTS.md`, `INSTALL.rst`, `RELEASE_NOTES.org`, `README.md`,
`rust/*.md`). Generated mechanically and checked by C2; edit the tree, then
regenerate this block.

<!-- inventory:start -->
AGENTS.md
INSTALL.rst
README.md
RELEASE_NOTES.org
docs/source/_static/links.rst
docs/source/appendix/benchmarks.rst
docs/source/appendix/contributors.rst
docs/source/appendix/license.rst
docs/source/appendix/references.rst
docs/source/index.rst
docs/source/intro/install.rst
docs/source/intro/intro.rst
docs/source/intro/selected_ci.rst
docs/source/modules/ao_basis.rst
docs/source/modules/ao_basis_product.rst
docs/source/modules/ao_extra_basis.rst
docs/source/modules/ao_one_e_ints.rst
docs/source/modules/ao_two_e_ints.rst
docs/source/modules/aux_quantities.rst
docs/source/modules/basis.rst
docs/source/modules/basis_correction.rst
docs/source/modules/becke_numerical_grid.rst
docs/source/modules/bi_ort_ints.rst
docs/source/modules/bi_ortho_mos.rst
docs/source/modules/bitmask.rst
docs/source/modules/cas_based_on_top.rst
docs/source/modules/casscf_cipsi.rst
docs/source/modules/ccsd.rst
docs/source/modules/cipsi.rst
docs/source/modules/cipsi_tc_bi_ortho.rst
docs/source/modules/cipsi_utils.rst
docs/source/modules/cis.rst
docs/source/modules/cisd.rst
docs/source/modules/csf.rst
docs/source/modules/dav_general_mat.rst
docs/source/modules/davidson.rst
docs/source/modules/davidson_dressed.rst
docs/source/modules/davidson_keywords.rst
docs/source/modules/davidson_undressed.rst
docs/source/modules/density_for_dft.rst
docs/source/modules/determinants.rst
docs/source/modules/dft_keywords.rst
docs/source/modules/dft_one_e.rst
docs/source/modules/dft_utils_func.rst
docs/source/modules/dft_utils_in_r.rst
docs/source/modules/electrons.rst
docs/source/modules/extra_nuclei.rst
docs/source/modules/ezfio_files.rst
docs/source/modules/fci.rst
docs/source/modules/fci_tc_bi.rst
docs/source/modules/functionals.rst
docs/source/modules/generators_cas.rst
docs/source/modules/generators_full.rst
docs/source/modules/generators_full_tc.rst
docs/source/modules/gpu.rst
docs/source/modules/hamiltonian.rst
docs/source/modules/hartree_fock.rst
docs/source/modules/iterations.rst
docs/source/modules/json.rst
docs/source/modules/kohn_sham.rst
docs/source/modules/kohn_sham_rs.rst
docs/source/modules/libcint_ao_integrals.rst
docs/source/modules/mo_basis.rst
docs/source/modules/mo_guess.rst
docs/source/modules/mo_one_e_ints.rst
docs/source/modules/mo_optimization.rst
docs/source/modules/mo_optimization_utils.rst
docs/source/modules/mo_two_e_ints.rst
docs/source/modules/mol_properties.rst
docs/source/modules/mp2.rst
docs/source/modules/mpi.rst
docs/source/modules/mrci.rst
docs/source/modules/mu_of_r.rst
docs/source/modules/non_h_ints_mu.rst
docs/source/modules/nuclei.rst
docs/source/modules/perturbation.rst
docs/source/modules/pseudo.rst
docs/source/modules/psiref_cas.rst
docs/source/modules/psiref_utils.rst
docs/source/modules/scf_utils.rst
docs/source/modules/selectors_cassd.rst
docs/source/modules/selectors_full.rst
docs/source/modules/selectors_utils.rst
docs/source/modules/single_ref_method.rst
docs/source/modules/symmetry.rst
docs/source/modules/symmetry_det.rst
docs/source/modules/symmetry_mo.rst
docs/source/modules/tc_bi_ortho.rst
docs/source/modules/tc_keywords.rst
docs/source/modules/tc_scf.rst
docs/source/modules/tools.rst
docs/source/modules/trexio.rst
docs/source/modules/two_body_rdm.rst
docs/source/modules/two_rdm_routines.rst
docs/source/modules/utils.rst
docs/source/modules/utils_cc.rst
docs/source/modules/utils_periodic.rst
docs/source/modules/utils_trust_region.rst
docs/source/programmers_guide/conventions.rst
docs/source/programmers_guide/ezfio.rst
docs/source/programmers_guide/index.rst
docs/source/programmers_guide/index_providers.rst
docs/source/programmers_guide/new_ks.rst
docs/source/programmers_guide/plugins.rst
docs/source/programmers_guide/plugins_tuto_I.rst
docs/source/programmers_guide/plugins_tuto_intro.rst
docs/source/programmers_guide/programming.rst
docs/source/programmers_guide/qp_name.rst
docs/source/programmers_guide/qp_test.rst
docs/source/programmers_guide/rust_tooling.rst
docs/source/programs/analyze_ccsd.rst
docs/source/programs/attachement_orb.rst
docs/source/programs/basis_correction.rst
docs/source/programs/benchmark.rst
docs/source/programs/bi_ort_ints.rst
docs/source/programs/cas_based_density.rst
docs/source/programs/cas_based_on_top.rst
docs/source/programs/cas_complete.rst
docs/source/programs/casscf.rst
docs/source/programs/ccsd.rst
docs/source/programs/ccsd_space_orb.rst
docs/source/programs/ccsd_spin_orb.rst
docs/source/programs/check_orthonormality.rst
docs/source/programs/cipsi_orb_opt.rst
docs/source/programs/cis.rst
docs/source/programs/cis_read.rst
docs/source/programs/cisd.rst
docs/source/programs/deb_aos.rst
docs/source/programs/deb_deriv_mu.rst
docs/source/programs/deb_j_bump.rst
docs/source/programs/deb_j_gauss.rst
docs/source/programs/deb_j_mu_of_r.rst
docs/source/programs/deb_j_psi.rst
docs/source/programs/deb_mos.rst
docs/source/programs/debug_fit.rst
docs/source/programs/debug_gradient_list_opt.rst
docs/source/programs/debug_gradient_opt.rst
docs/source/programs/debug_hessian_list_opt.rst
docs/source/programs/debug_hessian_opt.rst
docs/source/programs/debug_integ_jmu_modif.rst
docs/source/programs/diagonalize_h.rst
docs/source/programs/diagonalize_tc_h.rst
docs/source/programs/export_trexio.rst
docs/source/programs/extra_basis.rst
docs/source/programs/extra_nuclei.rst
docs/source/programs/fci.rst
docs/source/programs/fci_tc_bi_ortho.rst
docs/source/programs/fcidump.rst
docs/source/programs/fcidump_pyscf.rst
docs/source/programs/fit_1s_basis.rst
docs/source/programs/four_idx_transform.rst
docs/source/programs/get_energy.rst
docs/source/programs/import_integrals_ao_periodic.rst
docs/source/programs/import_mo_coef_periodic.rst
docs/source/programs/import_trexio_determinants.rst
docs/source/programs/import_trexio_integrals.rst
docs/source/programs/ks_scf.rst
docs/source/programs/lccsd.rst
docs/source/programs/minimize_tc_angles.rst
docs/source/programs/molden.rst
docs/source/programs/molden_lr_mos.rst
docs/source/programs/mp2.rst
docs/source/programs/mrci.rst
docs/source/programs/orb_opt.rst
docs/source/programs/plot_j_gauss.rst
docs/source/programs/plot_mo.rst
docs/source/programs/plot_mu_of_r.rst
docs/source/programs/pouet.rst
docs/source/programs/print.rst
docs/source/programs/print_ci_vectors.rst
docs/source/programs/print_csf_map.rst
docs/source/programs/print_detweights.rst
docs/source/programs/print_dipole.rst
docs/source/programs/print_e_conv.rst
docs/source/programs/print_energy.rst
docs/source/programs/print_hamiltonian.rst
docs/source/programs/print_hmat.rst
docs/source/programs/print_j1ecoef_info.rst
docs/source/programs/print_jastrow_psi.rst
docs/source/programs/print_n2_related_stuff.rst
docs/source/programs/print_overlap_bi_ort.rst
docs/source/programs/print_sorted_wf_coef.rst
docs/source/programs/print_su_pbe_ot.rst
docs/source/programs/print_var_energy.rst
docs/source/programs/print_wf.rst
docs/source/programs/print_wf_qp_edit.rst
docs/source/programs/properties.rst
docs/source/programs/pt2.rst
docs/source/programs/pt2_tc.rst
docs/source/programs/rotate_mos.rst
docs/source/programs/rs_ks_scf.rst
docs/source/programs/save_natorb.rst
docs/source/programs/save_natorb_no_ov_rot.rst
docs/source/programs/save_natorb_no_ref.rst
docs/source/programs/save_one_e_dm.rst
docs/source/programs/save_ortho_mos.rst
docs/source/programs/scf.rst
docs/source/programs/sort_by_fock_energies.rst
docs/source/programs/sort_wf.rst
docs/source/programs/swap_mos.rst
docs/source/programs/symmetry_det.rst
docs/source/programs/symmetry_mo.rst
docs/source/programs/tc_scf.rst
docs/source/programs/test.rst
docs/source/programs/test_2_rdm.rst
docs/source/programs/test_chol.rst
docs/source/programs/test_chol_bas.rst
docs/source/programs/test_dav.rst
docs/source/programs/test_ecp.rst
docs/source/programs/test_ecp_kernel.rst
docs/source/programs/test_libcint.rst
docs/source/programs/test_mu_of_r_tc.rst
docs/source/programs/test_non_h_ints.rst
docs/source/programs/test_proj_op.rst
docs/source/programs/truncate_wf.rst
docs/source/programs/write_ao_2e_tc_integ.rst
docs/source/programs/write_extra_grid.rst
docs/source/programs/write_integrals_erf.rst
docs/source/users_guide/cipsi.rst
docs/source/users_guide/configure.rst
docs/source/users_guide/excited_states.rst
docs/source/users_guide/index.rst
docs/source/users_guide/interfaces.rst
docs/source/users_guide/natural_orbitals.rst
docs/source/users_guide/parallelism.rst
docs/source/users_guide/plugins.rst
docs/source/users_guide/printing.rst
docs/source/users_guide/qp_convert_output_to_ezfio.rst
docs/source/users_guide/qp_create_ezfio.rst
docs/source/users_guide/qp_edit.rst
docs/source/users_guide/qp_export_as_tgz.rst
docs/source/users_guide/qp_plugins.rst
docs/source/users_guide/qp_reset.rst
docs/source/users_guide/qp_run.rst
docs/source/users_guide/qp_set_frozen_core.rst
docs/source/users_guide/qp_set_mo_class.rst
docs/source/users_guide/qp_stop.rst
docs/source/users_guide/qp_update.rst
docs/source/users_guide/qpsh.rst
docs/source/users_guide/quickstart.rst
docs/source/users_guide/symmetry.rst
rust/CONTRACTS.md
rust/DESIGN-qp_edit-config.md
rust/DEVIATIONS.md
rust/README.md
<!-- inventory:end -->
