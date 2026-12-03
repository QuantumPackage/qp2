# Program pages (QP3)

One line per program, taken from the page itself (`docs/source/programs/`)
and from AGENTS.md §8. Pages are stubs for a few programs: when this table
and the page disagree, the page wins.

## Compute programs

| program | one line | page |
|---|---|---|
| `scf` | Hartree-Fock (RHF/ROHF/UHF), DIIS or damping in `scf_utils` | `docs/source/programs/scf.rst` |
| `ks_scf` | Kohn-Sham SCF; the functional comes from `dft_keywords` | `docs/source/programs/ks_scf.rst` |
| `rs_ks_scf` | range-separated Kohn-Sham SCF | `docs/source/programs/rs_ks_scf.rst` |
| `tc_scf` | transcorrelated SCF | `docs/source/programs/tc_scf.rst` |
| `fci` | selected CI / CIPSI: selection, PT2, Davidson loop | `docs/source/programs/fci.rst` |
| `pt2` | PT2 correction on the stored wave function | `docs/source/programs/pt2.rst` |
| `cis` | configuration interaction, single excitations | `docs/source/programs/cis.rst` |
| `cisd` | CIS with double excitations | `docs/source/programs/cisd.rst` |
| `ccsd` | coupled cluster singles and doubles | `docs/source/programs/ccsd.rst` |
| `lccsd` | linearized CCSD | `docs/source/programs/lccsd.rst` |
| `mp2` | MP2 correlation energy on the reference determinant | `docs/source/programs/mp2.rst` |
| `mrci` | selected MRCI with stochastic selection and PT2 | `docs/source/programs/mrci.rst` |
| `casscf` | CASSCF | `docs/source/programs/casscf.rst` |
| `cipsi_orb_opt` | orbital optimization while the CI space grows | `docs/source/programs/cipsi_orb_opt.rst` |
| `orb_opt` | orbital optimization at fixed `n_det` (trust region) | `docs/source/programs/orb_opt.rst` |
| `fci_tc_bi_ortho` | selected CI in the bi-orthogonal transcorrelated space | `docs/source/programs/fci_tc_bi_ortho.rst` |
| `pt2_tc` | PT2 in the transcorrelated space | `docs/source/programs/pt2_tc.rst` |

## Analysis, output and conversion

| program | one line | page |
|---|---|---|
| `save_natorb` | natural orbitals written back as the MO set | `docs/source/programs/save_natorb.rst` |
| `save_one_e_dm` | one-body density matrix on the AO and MO bases | `docs/source/programs/save_one_e_dm.rst` |
| `four_idx_transform` | four-index transformation of the two-electron integrals | `docs/source/programs/four_idx_transform.rst` |
| `diagonalize_h` | lowest states inside the stored determinant space | `docs/source/programs/diagonalize_h.rst` |
| `print_ci_vectors` | CI vector of the stored wave function | `docs/source/programs/print_ci_vectors.rst` |
| `print_detweights` | excitation degree of each determinant | `docs/source/programs/print_detweights.rst` |
| `print_energy` | energy of the stored wave function | `docs/source/programs/print_energy.rst` |
| `print_dipole` | dipole components of the stored wave function | `docs/source/programs/print_dipole.rst` |
| `properties` | molecular properties (dipole, spin density, ...) | `docs/source/programs/properties.rst` |
| `check_orthonormality` | deviation of the MO overlap from the identity | `docs/source/programs/check_orthonormality.rst` |
| `symmetry_mo` | symmetry report on the MOs | `docs/source/programs/symmetry_mo.rst` |
| `symmetry_det` | determinant and state symmetry driver | `docs/source/programs/symmetry_det.rst` |
| `sort_wf` | wave function amplitudes sorted by weight | `docs/source/programs/sort_wf.rst` |
| `truncate_wf` | truncate the stored wave function | `docs/source/programs/truncate_wf.rst` |
| `rotate_mos` | combine two MOs into $1/sqrt(2)(i+j)$ and $1/sqrt(2)(i-j)$ | `docs/source/programs/rotate_mos.rst` |
| `swap_mos` | swap two MO indices | `docs/source/programs/swap_mos.rst` |
| `molden` | Molden file for orbital visualization | `docs/source/programs/molden.rst` |
| `fcidump` | FCIDUMP file for an external CI solver | `docs/source/programs/fcidump.rst` |
| `fcidump_pyscf` | FCIDUMP file, PySCF flavour | `docs/source/programs/fcidump_pyscf.rst` |
| `export_trexio` | wave function in TREXIO format | `docs/source/programs/export_trexio.rst` |
| `import_trexio_integrals` | integrals read from a TREXIO file | `docs/source/programs/import_trexio_integrals.rst` |

## Command-line tools (`bin/`)

Run `qp <command> --help` (or `qp man <command>` for programs). `qp` itself
is the shell function of `etc/qp.rc`.

| tool | one line |
|---|---|
| `qp_create_ezfio` | build an EZFIO directory from xyz or z-matrix — `docs/source/users_guide/qp_create_ezfio.rst` |
| `qp_run` | run one program on an EZFIO directory — `docs/source/users_guide/qp_run.rst` |
| `qp_edit` | edit the parameters as an RST document — `docs/source/users_guide/qp_edit.rst` |
| `qp_reset` | reset parts of an EZFIO directory — `docs/source/users_guide/qp_reset.rst` |
| `qp_set_mo_class` | set the core/active/virtual/deleted MO classes — `docs/source/users_guide/qp_set_mo_class.rst` |
| `qp_set_frozen_core` | frozen-core shortcut over `qp_set_mo_class` — `docs/source/users_guide/qp_set_frozen_core.rst` |
| `qp_stop` | clean stop of a running calculation — `docs/source/users_guide/qp_stop.rst` |
| `qpsh` | interactive shell with the QP environment — `docs/source/users_guide/qpsh.rst` |
| `qp_plugins` | list/download/install/create plugins — `docs/source/users_guide/qp_plugins.rst` |
| `qp_test` | run the bats test suite — `docs/source/programmers_guide/qp_test.rst` |
| `qp_update` | update the checked-out version — `docs/source/users_guide/qp_update.rst` |
| `qp_rag` | build and query the code-model corpus — `AGENTS.md` §13 |
| `qp_convert_output_to_ezfio` | GAMESS/Gaussian output into EZFIO — `docs/source/users_guide/qp_convert_output_to_ezfio.rst` |
| `qp_basis` | install basis sets from the Basis Set Exchange |
| `qp_name` | where a provider/subroutine/function is used (and `-r` rename) |
| `qp_gaussian` | run a calculation from a Gaussian input file |
| `qp_export_as_tgz` | self-contained binary distribution — `docs/source/users_guide/qp_export_as_tgz.rst` |
| `qp_e_conv_fci` | energy-convergence helper for a CIPSI output |
