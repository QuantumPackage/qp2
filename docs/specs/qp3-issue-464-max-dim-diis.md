# QP3 issue #464: reject nonpositive `max_dim_diis`

## Goal

Prevent the DIIS ring from being allocated or indexed with a zero or negative
`scf_utils/max_dim_diis`. Enforce the keyword domain in the editor and in the
Fortran driver, so hand-written EZFIO files cannot bypass validation.

## Tasks

1. Change `src/scf_utils/EZFIO.cfg` for `max_dim_diis` from `integer` to
   `Strictly_positive_int`; update the matching example in
   `docs/source/programmers_guide/ezfio.rst`.
2. In `Roothaan_Hall_SCF`, before the DIIS array allocations, reject
   `max_dim_DIIS < 1` with a clear keyword/value diagnostic and `stop 1`.
   Do not silently fall back to another SCF algorithm.
3. Add focused regression coverage for `qp edit --check` rejection of `0` and
   `-1`, runtime rejection after directly editing the EZFIO scalar, and
   successful H2 SCF runs with `max_dim_diis = 1` and `2` (including ring
   wraparound and
   the same converged energy as the default ring).
4. Add the user-visible release-note entry, build the affected tree, run the
   focused tests, and run the documentation synchronization gate.

Local verification uses a temporary config identical to
`config/gfortran_macos.cfg` except that `--interfaces` is removed. The
resolver does not index `src/utils/constants.include.F`; no tracked config or
submodule is changed for this workaround.

## Rejected alternatives

- Editor-only validation: hand-written EZFIO files bypass it.
- Expecting `qp set` to enforce fancy types: it is the raw scalar writer;
  the domain check is `qp edit --check`.
- Silent non-DIIS fallback: changes the requested algorithm without notice.
- Guard only inside `extrapolate_Fock_matrix`: its explicit-shape dummy bounds
  are evaluated before the body, and the driver is the only caller.
- Patching the IRPF90 resolver: unrelated to #464 and forbidden in the
  submodule; use the test-only no-interfaces config instead.

## Acceptance checks

Run from the QP3 worktree after sourcing `quantum_package.rc`:

0. `ninja rust_target` exits `0` (full Fortran and Rust tool build).
1. After directly writing `0` or `-1` to `max_dim_diis`, `qp edit --check`
   fails nonzero with `Strictly_positive_int` in the diagnostic and leaves
   the scalar unchanged.
2. Directly writing `0` or `-1` to `<ezfio>/scf_utils/max_dim_diis`, then
   `qp run scf <ezfio>`, exits nonzero with `scf_utils/max_dim_diis` in the
   diagnostic; no Fortran bounds/division-by-zero error occurs.
3. Fresh H2/cc-pVDZ SCF runs with `max_dim_diis = 1` and `2` exit zero,
   converge to `-1.005924963288527` within `1e-5`, and their JSON
   `dim_diis` history never exceeds the selected ring size.
4. `scripts/compilation/check_docs_sync.sh` exits `0`.
5. `/Users/scemama/qp3/bin/bats src/scf_utils/20.diis.bats` reports five
   passing tests (editor rejection, runtime zero/negative rejection, and
   ring sizes 1 and 2).
