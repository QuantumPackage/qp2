# QP3 plugin integer-kind fixes

## Goal and constraints

Fix every finding from the plugin integer-kind audit on branch `fix/plugin-integer-kinds`, based on `origin/qp3` at `dd3b3341`. The main `~/qp3` worktree is dirty and must not be touched.

- `size_t = 8` (`src/utils/sizet.f90`). Default `integer` is 32-bit here.
- Do not change provider declarations or the EZFIO data model. Widen local indices/counters and procedure dummies only when their other callers remain valid.
- Use `int(x,size_t)` at 64-bit boundaries. Use `int(x,4)` only at genuine 32-bit API boundaries such as BLAS/LAPACK.
- Never edit generated `IRPF90_temp`, build manifests, `docs/source` by hand, or `external/{ezfio,irpf90,qp2-dependencies}`.
- Resolve duplicate routine names only after establishing which implementation is linked. Do not rename core APIs speculatively.
- Regenerate documentation from a fully built tree and pass `scripts/compilation/check_docs_sync.sh`.

## Decisions

- D1: the only proven same-compile-set duplicate is `get_excitation_general`, with a sibling `get_phase_general` duplicate. The `utils_cc` versions are renamed `get_excitation_general_cc` and `get_phase_general_cc`; the wrapper at `src/utils_cc/phase.irp.f:26` is updated. The determinants versions and the `slater_tc` caller are unchanged.
- D2: `splash_pq`, `run_stochastic_cipsi_status`, and `det_extract`/`det_copy` have separate core and plugin NEED closures, so they are not current cross-executable collisions. Their variant implementations are left unchanged and documented rather than renamed speculatively.
- D3: simple widening assignments from existing 32-bit values are legal and are not treated as ABI errors. Overflow-risk arithmetic is evaluated in `size_t` before assignment.
- D4: the final review also found the same `det_search_key` return-kind issue in `src/determinants/h_apply.irp.f` and default-integer BLAS products. Those are fixed with `integer*8` declarations and 64-bit products narrowed only at BLAS boundaries. Generated documentation will be regenerated after the build.
- D5: final review corrections put `use sizet` before `implicit none`, made `MIN` arguments kind-consistent, and introduced named 32-bit temporaries for grid, MO, AO, and block products so overflow is checked before narrowing.
- D6: `src/utils/sizet.f90` now provides `int4_from_size_t`, which checks the full 32-bit range and stops explicitly on overflow. The new BLAS dimension temporaries use it instead of unchecked `int(...,4)` narrowing.
- D7: the untracked CuTC nested repository was deleted and `tc_int` was uninstalled from the local Fortran-only build. Tracked GPU source files were not removed. The separate `test_e_pol_grid` rank bug was fixed by declaring `N_states` density arrays and using state 1.
- D8: `AGENTS.md` and `docs/source/programmers_guide/programming.rst` now state that QP must not contain CUDA code. GPU kernels must come from an external library with a CPU counterpart, such as `simple-gpu`, and the default build must not require a CUDA toolchain.
- D9: `plugins/local/casscf_tc_bi/NEED` now includes `slater_tc_no_opt`, which provides `i_H_tc_psi_phi` used by `grad_old.irp.f` and `test_tc_casscf.irp.f`.
- D10: `slater_tc_no_opt/test_tc_bi_ortho.irp.f` now calls `htcdag_bi_ortho_calc_tdav_slow` with its declared four arguments; the extra `do_right` actual was removed.
- D11: the `slater_tc_no_opt` implementation of `diag_htc_bi_orth_3e_brute` was renamed `diag_htc_bi_orth_3e_brute_no_opt`, with its caller updated, to avoid a duplicate symbol when both variants are linked.
- D12: bare procedures in `mo_localization/localization_sub.irp.f` now import `sizet` at their headers, and `test_h_u0` in `slater_tc_no_opt/test_tc_bi_ortho.irp.f` now provides `psi_r_coef_bi_ortho` before use. `slater_tc_no_opt/NEED` now includes `tc_bi_ortho`, which supplies that provider.

## Tasks

1. Revalidate every reported site against this base and record any upstream fixes or line-number changes.
2. Fix the definite default-integer/`integer(4)` to `size_t` call mismatches in `tc_int`, `bi_ort_ints`, `extra_basis_int`, `cipsi_tc_bi_ortho`, `ao_tc_eff_map`, `casscf_tc_bi`, `fci_tc_bi`, and `tc_scf`.
3. Fix the reverse-direction mismatches in `mo_localization` and `non_h_ints_mu`, the `det_search_key` return declaration, and the real-to-integer `memory_of_double` calls.
4. Fix the reported overflow candidates by performing arithmetic in `size_t` before assignment; fix the remaining local `integer(8)` to `integer(4)` conversions in `fock_tc_core.irp.f` without changing providers.
5. Resolve the duplicate `get_excitation_general`, `splash_pq`, `run_stochastic_cipsi_status`, and `det_extract`/`det_copy` cases according to the linkage investigation.
6. Regenerate the generated documentation and run the documentation no-diff gate.
7. Build the core and plugin closure, rerun the kind audit, and prepare the PR only after the user approves the commit.

## Rejected alternatives

- Editing generated Fortran or `IRPF90_temp`: generated files are not source of truth.
- Changing provider types globally: risks the EZFIO data model and unrelated callers.
- Suppressing `-Wconversion` or type-mismatch warnings: hides ABI errors instead of fixing them.
- Renaming core routines without checking the NEED closure and link selection: can break unrelated callers.

## Verification

- The full core build and the affected plugin closure completed successfully.
- `plugin-build.log` contains no `type mismatch`, `FAILED:`, undefined-symbol, duplicate-symbol, rank-mismatch, or undeclared-type errors.
- `src/utils/sizet.f90` passes syntax checking and a scratch test: `42` converts successfully and `2147483648` stops with the intended overflow diagnostic.
- The docs gate regenerated `determinants.rst`, `utils_cc.rst`, `index_providers.rst`, and the hand-written no-CUDA policy in `programming.rst`. Rerun it after committing the generated pages.

## Acceptance checks

Run from `/Users/scemama/OpenCode/tmp/qp3-plugin-integer-kinds` after the source edits and a full build:

```bash
git diff --check
bash -c 'source quantum_package.rc && ninja -k 0'
scripts/compilation/check_docs_sync.sh
if grep -n -i 'type mismatch' plugin-build.log; then exit 1; fi
```

Expected: `git diff --check` exits 0, the build completes without errors, the docs gate exits 0, and no `type mismatch` diagnostic remains. The final static audit must show no remaining definite kind mismatches from the report. Any configure or build step that the user has not explicitly approved must be requested before running it.
