# T6d synthetic solver and adapter tests

## Scope

Implemented the synthetic portion of `docs/specs/t6d-consumer-audit.md` in:

- `src/biortho/test_biortho.irp.f`
- `src/biortho/05.biortho.bats`
- `src/biortho/README.rst` (source documentation only)
- `src/utils/linear_algebra.irp.f` (narrow solver fixes described below)

No production caller, TC driver, plugin, or generated file was edited. The
legacy `diag_nonsym_bi` caller path remains unchanged.

## Cases

The program now runs nine cases, a-i, and prints one value-checked PASS or
FAIL line per case:

- a: diagonalisable non-symmetric matrices, eigenvalues and left/right
  residuals;
- b: ordinary complex pair, storage convention, residuals and overlap;
- c: defective 2 by 2 Jordan block and conditioning warning;
- d: degenerate and defective complex blocks;
- e: `diag_nonsym_right` complex-pair adjacency;
- f: positive/negative unit `l^T r`, idempotent second normalization,
  unchanged right Euclidean norm and sign, and no double normalization of
  solver output;
- g: ordinary and `1e-9` imaginary pairs in both solvers, `col_pair`,
  adjacency, complex residuals and reconstructed right norms;
- h: sorted Jordan-plus-real spectrum, healthy/defective per-mode RCOND,
  overlap failure and sorted warning mode;
- i: safe zero-dimensional LAPACK INFO call with a nonempty energy sentinel,
  plus NaN input and zeroed outputs including `col_pair`.

The Bats file has eight tests, including the aggregate nine-case check. It
has no skips; a missing executable is a failure.

## Solver changes and regression evidence

The new tests were run before the solver edits. The pre-fix run had
`PRE_FIX_BUILD_RC=0` and `PRE_FIX_BATS_RC=1`. Its direct output showed:

- case g: `col_pair=(0,0)` and residual `2.49999999e-1` for the small pair;
- case h: the warning named energy `1` although the sorted defective energy
  is `3`;
- case i: NaN output maxima.

The narrow fixes in `linear_algebra.irp.f` are:

1. Treat every nonzero LAPACK imaginary part as a complex pair in both
   nonsymmetric solvers, rather than applying an absolute `1e-7` filter.
2. Reject non-finite input and raw LAPACK output with warnings and zeroed
   outputs. The exponent-bit finite check remains valid under the production
   `-Ofast` flags. INFO and non-finite paths also zero optional `col_pair`.
3. Compute RCOND warning minima and indices in the stored, sorted order.

The final direct run gives small-pair residuals `6.72e-26` (right) and
`4.57e-26` (left), `col_pair=(1,2)`, warning energy `3`, INFO energy `0`, and
NaN-case maxima `0`.

## Build and test

Certified commands from the repository root:

```sh
source quantum_package.rc && ninja -f config/build.ninja -j 8
bats src/biortho/05.biortho.bats
```

Intermediate compile attempts found test-source issues (the case-insensitive
`a`/`A` collision and IRPF90's `use` placement), followed by the solver
interface error `Return type mismatch ... diag_nonsym_bi_finite`; these were
corrected before the certified build. A 120-second attempt was then
interrupted by the command timeout. The certified rerun used a 600000 ms
timeout and returned:

```text
FINAL_BUILD_RC=0 FINAL_BATS_RC=0
1..8
ok 1 .. ok 8
```

All eight tests passed with no skips. `git diff --check` also passed.

## Cost and performance

Each solver call remains one `dgeevx`: `O(n^3)` time, `O(n^2)` storage for
matrices plus LAPACK workspace. The new finite checks and scaling are
`O(n^2)` with no additional allocation; block sorting is `O(n log n)`. The
synthetic matrices have `n <= 4`, so expected runtime is milliseconds and
memory is small. No timing benchmark was run.

No BLAS, precision, threading, or GPU performance pass was applied. No
`[gpu-candidate]` markers were added.

## Remaining work

The TC caller swap, lifecycle/restart checks, coefficient-consumer audits,
and adoption decision remain unmerged and untouched, including
`plugins/local/cipsi_tc_bi_ortho/tc_h_eigvectors.irp.f` and the
`src/transcorrelated` drivers. Generated documentation was not regenerated,
and no commit or stash operation was performed. Unrelated pre-existing
worktree changes were left unstaged.
