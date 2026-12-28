# TC core stash recovery after the upstream merge

## State and invariants

- Merge commit: `998b318730dd7337e65bb5f36430fccc4bdc0665` (`origin/qp3` into `tc/core-integration`).
- `stash@{0}` is `fc93c14c343d687366eb7669ef3525cf4b743bd8`; do not pop, drop, reset, clean, or apply it again.
- The partial stash apply restored 7,065 ordinary untracked files byte-identically. Two generated-doc variants are preserved in `/Users/scemama/OpenCode/tmp/qp3-tc-core-pre-stash-apply/generated-collisions/`.
- Preserve the residue backup `/Users/scemama/OpenCode/tmp/qp3-tc-core-pre-merge-residue/` and the collision manifest.
- The Hermitian and TC `kernel_cipsi_*` body sets must never share a closure.

## Decisions

1. Keep upstream public status routines and legacy wrappers. MRCI remains unchanged in this merge.
2. Use the T6 hook loops as the computational skeleton. `E_denom` is the closure-specific energy snapshot: Hermitian `psi_energy_with_nucl_rep`, TC `E_tc`.
3. Use zero-argument `print_extrapolated_energy`; core owns final status and final deallocation. Do not retain duplicate final PT2/JSON tails.
4. Add required-energy sibling routines for the CIPSI and TC JSON iteration APIs. Legacy APIs remain unchanged and provider-based; TC callers use the energy siblings with `E_denom`/`E_tc` so JSON does not reintroduce the stale Hermitian energy. Do not use OPTIONAL dummy arguments (the build requires explicit interfaces).
5. Relocate the TC JSON routines needed by `tc_pt2_status` to the surviving `plugins/local/fci_tc_bi` module, which is in both TC closures. Do not change the `/results/cipsi_tc` contract.
6. Accept upstream deletion `0a75864f` of the dedicated DIIS tests; do not restore the stash's renamed test.

## Numbered tasks

1. Restore the four ignored core-module `NEED` files from the residue backup and force-stage only those files. (Complete.)
2. Add required-energy sibling routines to core and TC JSON writers; relocate the TC writer and update `src/transcorrelated/pt2.irp.f` to use `E_tc` and final deallocation. Keep legacy APIs unchanged and do not use OPTIONAL arguments.
3. Resolve `src/cipsi/cipsi.irp.f` and `src/cipsi/stochastic_cipsi.irp.f` using upstream status skeletons and T6 hooks, including `kernel_cipsi_stochastic_setup`, `kernel_cipsi_final_pt2`, and `kernel_cipsi_final_json` as described in the architect's clarified control flow.
4. Update both hook body sets with the same interfaces; keep their closures disjoint. Remove legacy JSON writes, old extrapolation calls, and hook-side final deallocation.
5. Delete the two old TC loop drivers only after verifying their callers. Retain the TC JSON writer at its new surviving location.
6. Regenerate core and plugin docs after a successful build; review generated deletions and stage only reviewed files.
7. Run the build and standing gates, then audit remaining untracked artifacts without deleting or staging them en masse.

## Acceptance checks

```bash
cd /Users/scemama/OpenCode/tmp/qp3-tc-core
git diff --name-only --diff-filter=U
# expected: empty
git diff --check
# expected: exit 0
source quantum_package.rc
python3 scripts/compilation/qp_create_ninja update
ninja -f config/build.ninja -j 8
# expected: exit 0; no duplicate kernel_cipsi_* warnings
bats src/biortho/05.biortho.bats
# expected: 4/4, no skips
bats tests/tc/tools/kernel_check.bats
# expected: 2/2, no skips
bats plugins/local/tc_scf/11.tc_scf.bats plugins/local/tc_bi_ortho/31.tc_bi_ortho.bats plugins/local/fci_tc_bi/13.fci_tc_bi_ortho.bats
# expected: 8/8 in forward and reverse order, no skips
```

After documentation regeneration, run `scripts/compilation/check_docs_sync.sh` on a clean docs tree; expected exit 0. Confirm `HEAD` remains `998b3187` and `stash@{0}` remains `fc93c14c…` until the user approves any later commit.

## Core driver control flow

Use the upstream status routine and legacy wrapper in each core driver. In every
normal iteration, call the hooks in this order: prepare PT2, compute PT2 or
selection, `kernel_cipsi_print_summary(E_denom, ...)`, `save_energy(E_denom, ...)`,
`increment_n_iter(E_denom, ...)`, zero-argument `print_extrapolated_energy()`,
`kernel_cipsi_after_iter(...)`, evaluate `converged`, then
`cipsi_json_iteration_energy(..., E_denom)`. Check `qp_stop`, copy and re-diagonalize,
and update the stochastic `n_below` counter only from PT2/variance.

After the loop, call `kernel_cipsi_final_pt2(...)`. If `final_iteration` is true,
perform `save_energy(E_denom, ...)`, then `kernel_cipsi_print_summary(E_denom, ...)`,
then `increment_n_iter(E_denom, ...)`, zero-argument `print_extrapolated_energy()`,
and `kernel_cipsi_after_iter(...)`; evaluate `converged`, call
`cipsi_json_iteration_energy(..., E_denom)`, and only after success call
`kernel_cipsi_final_json(E_denom, psi_s2, norm, ...)`. Hermitian
`final_iteration` is the upstream conditional extra-iteration condition; TC
`final_iteration` is `.not. stop_requested`. If false, publish no additional
row or TC snapshot.

Compute final status once more without publishing a row, using precedence
`stopped` > `json_error` > `converged` > `N_det >= N_det_max`. The core routine,
not either hook, performs the only final `pt2_dealloc` pair. Do not call
`json_finalize` in the core routine; program drivers own it.

Delete `plugins/local/cipsi_tc_bi_ortho/cipsi.irp.f` and
`stochastic_cipsi.irp.f` only after verifying that no surviving caller needs
their TC-qualified loop entry points. Do not retain duplicate loop bodies.

## Rejected alternatives

- Choosing either conflict stage wholesale: loses either T6 hooks or upstream status/JSON fixes.
- Keeping both upstream and T6 final tails: duplicates PT2, JSON rows, and deallocation.
- Mixing Hermitian and TC hook body sets in one closure: duplicate definitions are silently resolved by file order.
- Reintroducing the DIIS test or editing MRCI as a mandatory part of this merge.

## Verified recovery state (2026-12-28)

- Recovery base: merge commit `998b318730dd7337e65bb5f36430fccc4bdc0665`;
  `stash@{0}` remains `fc93c14c343d687366eb7669ef3525cf4b743bd8`. This recovery
  is being committed with user approval; T6d/T6e remain separate work.
- `recovery-build3.log`: build rc=0 with zero duplicate-provider warnings.
- `recovery2-biortho.log`: 4/4; `recovery2-kernel.log`: 2/2;
  `recovery2-tc-forward.log` and `recovery2-tc-reverse.log`: 8/8 each, no skips.
- `recovery-bitid-driver.log`: energy `-76.16656203350999`, `N_det=351`, and
  content MD5s `ff5cb98e3fc3e0c7839f63a59f7d972b` / `2ffd4e4bfaf879b720a9e76438ba21f8`.
- Final core and plugin documentation regeneration returned rc=0. The full
  staged diff check and the generator reproduction check both returned 0;
  there are no unmerged paths or generated conflict markers.
- Stale generated interfaces and 23 obsolete old-plugin binaries are preserved
  under `/Users/scemama/OpenCode/tmp/qp3-tc-core-pre-stash-apply/`. The residue,
  collision, and generated-collision backups remain intact. The remaining
  untracked files are for audit, not for blanket staging.
- T6d consumer audit/eigensolver adoption and T6e plugin-removal preparation
  remain for separate, user-approved work.
