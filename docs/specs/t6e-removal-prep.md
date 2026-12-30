# T6e — plugin-removal preparation (no deletions)

## Current state

At `33c471d9`, implementation has moved for `ao_many_one_e_ints`, `ao_tc_eff_map`,
`jastrow`, `non_h_ints_mu`, `ortho_three_e_ints`, `slater_tc`, `spher_harm`,
`bi_ort_ints`, `bi_ortho_mos`, `normal_order_old`, and `tc_scf`. The directories
are not yet cleanly removable: stale `NEED`, README, EZFIO, tests, and generated
metadata remain.

Residual code/dependencies remain in `tc_keywords`, `non_hermit_dav`,
`tc_bi_ortho`, `cipsi_tc_bi_ortho`, and `fci_tc_bi`. Core still has plugin NEED
edges from `biortho`, `tc_hamiltonian`, `tc_scf`, and `transcorrelated`.
The Hermitian and TC body sets must never share a closure.

## D5 inventory

- Safe or already deleted: `cipsi_tc_bi_ortho/pouet`; the three
  `old_delta_tc_qmc` legacy files; `normal_ordered_old`, `normal_ordered_v0`, and
  `two_rdm_naive` are already deleted at HEAD.
- Coordinated legacy-island work is required for `slater_tc_no_opt`,
  `casscf_tc_bi`, and `old_delta_tc_qmc`: live or benchmark callers reference
  their providers. Delete islands together or repoint callers first.
- `semi_num_ints_mo_old` is load-bearing; `three_body_ijmk_old` and
  `three_body_ijmkl_old` occur in benchmark bodies; retain or prune them
  explicitly. `normal_ordered.irp.f` is live. `normal_ordered_contractions` is
  conditionally removable only after the dead legacy test module is removed and
  a fresh caller grep is clean.
- The 16 moved debug/test/plot programs need a separate deletion ruling; they are
  not D5-safe deletions.

## CI closure findings

The current roots are `tc_scf`, `non_h_ints_mu`, `non_hermit_dav`, `fci_tc_bi`,
and `cipsi_tc_bi_ortho`. Static recomputation gives 12 plugin symlinks, not the
stale commented 17. `non_hermit_dav` and `cipsi_tc_bi_ortho` are redundant roots.
Removing `tc_scf` or `non_h_ints_mu` roots has additional closure effects, but the
final four-module target is deferred until residual NEED edges are migrated.

The core and plugin `tc_scf/NEED` files differ and the installer overlays plugin
definitions on core definitions. This duplicate must be resolved before trusting
any new CI root or closure count. Emptying `ci/plugins.txt` is not a core-only
build.

## Preparation tasks (no deletions)

1. Resolve duplicate `tc_scf` NEED semantics and remove stale plugin NEED edges.
2. Migrate residual body sets, eigensolver code, and deferred EZFIO keys; relocate
   the three TC bats files to their core homes.
3. Recompute the installer closure and produce an atomic T7 patch plan with the
   D5 legacy-island deletions and CI root reductions.
4. Regenerate executables and docs only after a full build. Keep the core
   `docs/source/modules/tc_scf.rst`; remove plugin pages only when their plugin
   directories/NEEDs are actually removed. Regenerate man pages through Sphinx,
   never by hand-editing `man/*.1`.
5. Update or retire the hard-coded `scripts/docs/regen_plugin_pages.sh` recipe
   before using it after plugin removal; run `check_docs_sync.sh` on a clean,
   fully built tree.

## Acceptance for this preparation phase

No plugin deletions or CI root edits are made in this phase. Deliver the atomic
patch plan, closure report, D5 caller evidence, and docs/man regeneration steps.
Run the standing build and gates before any subsequent T7 implementation:
TC 8/8 in both orders, kernel check 2/2, biortho 4/4, A3/Hermitian identity checks,
and Linux A7.
