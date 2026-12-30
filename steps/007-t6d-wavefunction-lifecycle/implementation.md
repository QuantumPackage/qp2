# T6d wavefunction lifecycle/restart audit

## Scope and files

Implemented the lifecycle portion of `docs/specs/t6d-consumer-audit.md` in:

- `src/transcorrelated/lifecycle_check_tc.irp.f` (new test-only program);
- `src/transcorrelated/audit_sorted_tc.irp.f` (restart and sort-map audit);
- `src/transcorrelated/kernel_check_tc.irp.f` (explicit order/key checks for
  multiple states);
- `tests/tc/tools/lifecycle_check.bats` (new tests) and
  `tests/tc/tools/kernel_check.bats` (missing programs are failures, not
  skips).

The legacy `diagonalize_CI_tc_bi_ortho` caller path is retained. No production
eigensolver caller or provider was edited; in particular, there is no
`diag_nonsym_bi` caller swap and no production provider fix.

## What is checked

`lifecycle_check_tc` calls the legacy diagonalization and checks, before reading
back the saved artifact, `psi_coef = abs(l*r)`. It then reads the EZFIO artefact
and checks determinant identity, saved left/right arrays, and saved
`determinants/psi_coef` against the appropriate right-coefficient array. Both
sorted and unsorted save branches are exercised.

`audit_sorted_tc` runs with `read_wf=True` and checks dedicated left/right
arrays and the legacy fallback (`l=r=psi_coef`). It compares determinant
bitmasks and both sort keys through the implemented order maps, including
`N_states=2`; it does not assume that generic and TC permutations coincide for
multiple states. The known restart mismatch is intentionally **unsupported**:
the saved generic coefficient is the right vector, not generally `abs(l*r)`.
A structurally valid audit exits 2, and the Bats tests assert that status and
the `UNSUPPORTED` diagnostic rather than hiding the mismatch. Exit 1 denotes a
structural failure.

The tests cover full diagonalization, Davidson diagonalization, dedicated and
fallback restart, sorted/unsorted saves, and `N_states=2`. The two-state case
starts from the saved ten-determinant space with state-dependent arrays
regenerated in a copy; a direct fresh one-determinant/two-state start is an
existing legacy-normalization limitation and was not used as a passing case.

## Build and tests

From the repository root:

```sh
source quantum_package.rc
scripts/compilation/qp_create_ninja update
ninja -f config/build.ninja -j 8 module_transcorrelated
scripts/module/create_executables_list.sh
bats tests/tc/tools/kernel_check.bats tests/tc/tools/lifecycle_check.bats
```

Final build exit status: **0**. Final Bats exit status: **0**, with **5/5
passing and no skips**:

```text
1..5
ok 1 hermitian kernel: element symmetry and Fock diagonal
ok 2 transcorrelated kernel at tau=0
ok 3 TC lifecycle: full diagonalization, saved arrays, dedicated and fallback restart
ok 4 TC lifecycle: N_states=2 full diagonalization and kernel
ok 5 TC lifecycle: Davidson branch retains the coefficient contract
```

The new executable was registered with the project's generated-list script;
`data/executables` and other generated outputs were not staged. An initial
`make update` attempt was inapplicable in the ninja branch (no such target);
the generator was invoked directly as above.

Direct restart audits also returned the intentional status 2 for dedicated,
fallback, and two-state fixtures. Their measured maxima were:

- dedicated: saved-right/readback error `0`, restart `|psi_coef-abs(l*r)|`
  `6.4179948974064163e-02`, both sort-map errors `0`;
- fallback: saved-right/readback error `0`, restart product error
  `6.4179948974064219e-02`, both sort-map errors `0`;
- two-state: saved-right/readback error `0`, restart product error
  `8.4998257513610009e-01`, both sort-map errors `0`.

Direct full/Davidson lifecycle runs gave immediate product error `0` and saved
coefficient error about `6.94e-18`; the Davidson run reached 20 determinants
and printed both Davidson diagonalizations.

## Cost and performance

The audit loops are `O(N_det*N_int*N_states)` time with
`O(N_det*N_states + N_det*N_int)` auxiliary storage for saved arrays (provider
storage is additional). The legacy full diagonalization remains
`O(N_det^3)` time and `O(N_det^2)` matrix/eigenvector storage; Davidson remains
iterative. At the tested sizes (`N_det=10,20`, `N_states=1,2`), direct full
runs took about 27–28 s wall time on this laptop (including TC provider setup),
while restart audits took about 0.01 s. No performance pass, precision change,
threading change, or GPU marker was applied; this is test/audit code only.

## Remaining T6d items and findings

The restart coefficient contract remains unresolved and unsupported. RCOND,
eigensolver adoption, bilinear consumer audits, both TC suite orders, A3/A5/A7,
and the other T6d acceptance items remain. The order-array source documentation
says sorted-to-original, while the implementations write original-to-sorted;
the audits use and verify the implemented original-to-sorted map. No docs were
regenerated, no commit or stash operation was performed, and unrelated
worktree changes were left untouched.
