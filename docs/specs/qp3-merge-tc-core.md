# Merge origin/qp3 into tc/core-integration (2027-01-01)

## Goal

Merge `origin/qp3` at `446eed44e3bc9aee4ebfc579c6d6c350ac96a9fb` into
`tc/core-integration` at `7bcb0dbc0d74f9361688635fedae2be71f1460b0` in
`/Users/scemama/OpenCode/tmp/qp3-tc-core`, preserving the T6 merged work and
green TC/CIPSI gates. Do not use `/Users/scemama/qp3` (dirty).

## Invariants

- Keep `stash@{0}` (`fc93c14c343d687366eb7669ef3525cf4b743bd8`) untouched.
- Do not edit or stage `external/ezfio`; do not blanket-stage untracked build
  or generated artifacts.
- Do not rewire any eigensolver production caller (T6d remains conditional
  adoption only).
- Keep the 13/O pin and empty re-pin list unchanged.

## Conflict resolutions

- `plugins/local/cipsi_tc_bi_ortho/{cipsi,selection,stochastic_cipsi}.irp.f`:
  keep HEAD deletion (functionality is in core; upstream only applied integer
  kinds).
- `docs/source/programmers_guide/index_providers.rst`: keep both
  `test_ecp_ylm` and `test_env_nucl` alphabetically.
- `11.tc_scf.bats`: combine explicit rc capture/cat with
  `check_tc_scf_run || return 1` in all four cases.
- `13.fci_tc_bi_ortho.bats`: keep the JSON-extracted T1b/T6c O test and re-pin;
  retain upstream `C singlet`, retargeted to the core T6b EZFIO groups
  (`tc_keywords`/`jastrow` -> `tc_hamiltonian`).
- `31.tc_bi_ortho.bats`: keep Ne/C/O tests, append upstream
  `Davidson complex pairs`.
- `src/cipsi/stochastic_cipsi.irp.f`: keep kernel hooks and `*_energy` JSON
  API; integrate upstream `target_reached`/`ratio_stop`/`n_below` convergence
  and final recomputation.
- `src/cipsi/write_cipsi_json.irp.f` (core and plugin): keep `energy_snapshot`
  API and apply upstream history slice `1:(nh-1)*n`.
- `src/cipsi_utils/pt2_omp.irp.f`: keep `PROVIDE kernel_e0 kernel_is_hermitian`,
  upstream `nh_budget_bytes`/`nh_phase_begin`, and `pt2_e0_denominator`.
- `src/cipsi_utils/selection_omp.irp.f`: combine `PROVIDE`s
  (`kernel_e0 kernel_is_hermitian pt2_e0_denominator nproc qp_max_mem`), with
  `PROVIDE N_det_generators pt2_F` last.

## Merge-caused fixes

1. `src/cipsi_utils/selection_buffer.irp.f` (`make_selection_buffer_s2`):
   upstream #540's whole-configuration cap returns zero determinants when the
   best spin-complete configuration is larger than `cap = b%cur` (O test at
   `N_det=6`, `to_select=6`). Keep the best configuration whole even when it
   alone exceeds `cap`; later configurations still obey the cap.
2. `src/transcorrelated/audit_sorted_tc.irp.f`: generic (`psi_coef**2`) and TC
   (`|l*r|`) sort permutations coincide only when `psi_coef = |l*r|`. On a
   restart, `psi_coef` is the saved right vector, so a permutation difference
   is part of the UNSUPPORTED restart mismatch, not a structural map failure.
   Keep both per-key map checks strict; fail cross-sort inequality only when
   `max |psi_coef - |l*r|| <= 1e-12`.
3. `docs/source/modules/cipsi_utils.rst`: regenerated with
   `docs/source/auto_generate.py` to match the corrected `BEGIN_DOC` and
   merged provider lists.

## Rejected alternatives

- Revert upstream #540 entirely: undoes the upstream cap/overshoot fix.
- Raise `selection_factor` or `to_select` in the caller: callers cannot know
  the best configuration's size; arbitrary floors do not guarantee progress.
- Truncate the best configuration to the cap: breaks `s2_eig` spin
  completeness.
- Drop the incoming `C singlet` test or keep old EZFIO group names: T6b moved
  those keys into `tc_hamiltonian`; adapting the test is the only viable path.
- Weaken `audit_sorted_tc` map/key checks: kept strict; only the cross-key
  equality condition is relaxed when the saved right vector differs from
  `|l*r|`.

## Verification (measured 2027-01-01)

- Incremental build: `ninja -f config/build.ninja` rc=0
  (`logs/fix-s2-overcap-build.log`, `logs/fix-audit-build.log`).
- Forward TC suite: `11` 4/4, `31` 4/4 (incl. Davidson complex pairs), `13`
  O + C singlet, **10/10** (`logs/merge-tc-forward.log`).
- `audit_sorted_tc` on the O restart: rc=2 (structural PASS + UNSUPPORTED)
  (`logs/merge-audit-forward.log`).
- `kernel_check.bats` 2/2, `lifecycle_check.bats` 3/3,
  `consumer_check.bats` 4/4, `src/biortho/05.biortho.bats` 8/8.
- Reverse TC suite: **10/10** (`logs/merge-tc-reverse.log`).
- O progress regression check (`n_det_max=40`, `s2_eig=True`,
  `selection_factor=1`): `1 -> 4 -> 6 -> 21 -> 41`, rc=0
  (`logs/fix-o-quick-check.log`).
- Docs regeneration: `auto_generate.py` rc=0; only `cipsi_utils.rst` differs
  from the staged merge (new `BEGIN_DOC` and merged provider lists).

## Acceptance checks

Run from `/Users/scemama/OpenCode/tmp/qp3-tc-core` after `source quantum_package.rc`:

```bash
ninja -f config/build.ninja
# expected rc 0
(cd tests/work && bats ../../plugins/local/tc_scf/11.tc_scf.bats \
  ../../plugins/local/tc_bi_ortho/31.tc_bi_ortho.bats \
  ../../plugins/local/fci_tc_bi/13.fci_tc_bi_ortho.bats)
# expected 10/10, forward order; repeat with 13, 31, 11 reversed -> 10/10
(cd tests/work && bats ../../tests/tc/tools/kernel_check.bats \
  ../../tests/tc/tools/lifecycle_check.bats \
  ../../tests/tc/tools/consumer_check.bats ../../src/biortho/05.biortho.bats)
# expected 2/2, 3/3, 4/4, 8/8
(cd tests/work && qp set_file O_tc_scf && qp run audit_sorted_tc)
# expected rc 2: PASS audit_sorted_tc ... + UNSUPPORTED restart mismatch
git diff --name-only --diff-filter=U
# expected empty after staging
git diff --check
# expected rc 0
scripts/compilation/check_docs_sync.sh
# expected rc 0 on a clean committed tree
```

## Remaining after merge approval

- Stage only the resolved tracked files and generated docs page, leaving
  `external/ezfio` and untracked artifacts untouched; ask before committing.
- T6d caller adoption remains gated on RCOND policy / restart and consumer
  restrictions; T6e/T7 plugin removal remains separate work.
