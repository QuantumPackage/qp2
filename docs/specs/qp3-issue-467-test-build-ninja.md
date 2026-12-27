# QP3 #467: remove the tracked tc_scf test Ninja manifest

Base: `de81dd0e` on `qp3`. Worktree:
`/Users/scemama/OpenCode/tmp/qp3-issue-467`.

## Goal

Remove `plugins/local/tc_scf/tests/build.ninja` without losing either standalone
Fortran test. CI must compile and run both tests directly with the existing
flags, and a layout guard must detect any tracked plugin-test `build.ninja`.
Do not include the unrelated QMCkl change from issue #466.

## Tasks

1. In `.github/workflows/compilation.yml`, replace the `ninja` invocation for
   `test_diis_history` with the two direct `gfortran` commands from the old
   Ninja rules. Keep the biorthogonal and IRPF90 integration tests unchanged.
   Add the guard `test -z "$(git ls-files -- ':(glob)plugins/**/tests/**/build.ninja')"`.
2. Delete `plugins/local/tc_scf/tests/build.ninja`.
3. Update `docs/specs/store-h-review-round3-tests.md` to name the direct CI
   compiler commands instead of the existing Ninja rules.
4. Run the checks below; do not run `./configure` or the full build.

## Acceptance checks

From the worktree root:

```bash
# The corrected pathspec detects the manifest before its deletion is staged.
git ls-files -- ':(glob)plugins/**/tests/**/build.ninja'
# Expected before deletion: plugins/local/tc_scf/tests/build.ninja

git add -u -- plugins/local/tc_scf/tests/build.ninja
test -z "$(git ls-files -- ':(glob)plugins/**/tests/**/build.ninja')"
# Expected: exit 0, no output.

cd plugins/local/tc_scf/tests
gfortran -O0 -g -fcheck=all -Wall -Wextra -J. -c ../diis_history.f90 -o diis_history.o
gfortran -O0 -g -fcheck=all -Wall -Wextra -I. diis_history.o test_diis_history.f90 -llapack -lblas -o test_diis_history
./test_diis_history
# Expected: PASS: diis_history regression tests; exit 0.

gfortran -O0 -g -fcheck=all -I. -J. -c ../biorthogonal_scaling.f90 -o biorthogonal_scaling.o
gfortran -O0 -g -fcheck=all -I. -J. test_biorthogonal_scaling.f90 \
  biorthogonal_scaling.o -llapack -lblas -o test_biorthogonal_scaling
./test_biorthogonal_scaling
# Expected: PASS: biorthogonal scaling tests; exit 0.

cd /Users/scemama/OpenCode/tmp/qp3-issue-467
python3 -c 'import yaml; yaml.safe_load(open(".github/workflows/compilation.yml"))'
git diff --check
# Expected: both exit 0.
```

## Rejected alternatives

- Keep the Ninja manifest: leaves the nonstandard tracked layout that #467 removes.
- Apply the prepared patch verbatim: it includes unrelated #466 changes and its
  original `git ls-files` patterns do not match the existing manifest.
- Add a new test-runner script: unnecessary for two direct compiler command pairs.
