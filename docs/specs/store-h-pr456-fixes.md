# PR #456 review round 2 — stored-H fixes

Branch `davidson-store-h-formatr`, base `qp3`, starting HEAD `e3c10d7e`.
Scope: review threads 5038406300, 5038406401, 5038406483, 5038406561 and
5038406630. Preserve unrelated working-tree changes and do not rewrite
`689d37b6`, `2bf2a515`, or `e3c10d7e`.

## Preserved decisions

- Use portable C `<errno.h>` through `qp_errno()`; do not bind glibc's
  `__errno_location`.
- Pass `nthreads_davidson` through the apply/store-begin boundary for `hbuf`
  and writer-window sizing; do not use `omp_get_max_threads()` for those sizes.
- Schedule whole `BLK_ROWS` chunks during map recording; retain ordinary
  64-row dynamic chunks elsewhere.
- Regenerate the Rust registry from all current EZFIO configs with `QP_TYPES`:
  338 attributes from 42 files. Keep `external/ezfio` at
  `66d6570c8677449da997a5b06e02da013d40c8d9` and preserve its local config
  changes.
- Construct the stored-H fingerprint in a callee owning `PROVIDE psi_det
  mo_num`, called only when `store_h=true`; IRPF90 hoists providers.
- Use `DEFAULT(NONE)` OpenMP scopes without pointer aliases. Private temporaries
  and loop indices include `j,k`; `nzero` is shared and `kk` private. CSC
  fallback uses direct provider arrays and guarded pre-region `PROVIDE`.
- Call `json_init('diagonalize_h')` before `routine`, otherwise the JSON shim
  discards Davidson results.

## Rejected alternatives

- Pointer aliases for CSC arrays: the provider arrays are not `TARGET`/`POINTER`.
- Full `fci` as the four-thread gate: unrelated CIPSI failure occurs first.
- The separately produced cached4 pair: it is not a valid frozen-input control.
- BLAS constructor/environment workarounds: diagnostic only and removed.
- Editing generated F90: inspection only; all source changes are in `.irp.f` or
  hand-written Fortran/C.

## Tasks

1. Portable errno helper and binding — done.
2. Davidson thread-count propagation — done.
3. Map recording schedule — done.
4. Registry regeneration and counts — done.
5. Disabled-store fingerprint callee — done.
6. EZFIO HDF5 compatibility checkout — done.
7. Explicit OpenMP scopes and CSC fallback — done.
8. Davidson JSON initialization — done.
9. Clean rebuild and frozen serial/four-thread controls — done; see below.

## Runtime acceptance result

The clean source has no temporary PR456 probes or Davidson BLAS constructor. The build passes.
The control script is `/home/scemama/OpenCode/tmp/pr456-fix/run_frozen_controls_tight.sh`.
It reuses the 1407-determinant one-state H2O fixture, sets `do_pt2=F` and
`threshold_davidson=1e-19` identically for every run, and changes only
`store_h` between false and true within each thread mode.

Result directory: `/home/scemama/OpenCode/tmp/pr456-fix/frozen-controls-agVgOJ`.

- `serial-false`, `serial-true`, `threaded-false`, `threaded-true`: all `rc=0`.
- All runs: `N_det=1407`; threaded true logs `threads = 4`; no row-order error.
- True runs: six stored applies each.
- Final energies from the last JSON `results.davidson.calls["0001"].energy`:
  - false: serial `-76.22679996017118`, threaded `-76.2267999601709`;
    difference `2.84e-13 Ha`.
  - true: serial `-76.2267999601711`, threaded `-76.22679996017112`;
    difference `1.42e-14 Ha`.
- Both differences are below `1e-12 Ha`.

## Static checks

```sh
git diff --check -- . ':(exclude)docs/source'
! rg -n 'pointer|csc_.*_local' src/davidson/u0_hs2_u0.irp.f
! rg -n '__errno_location|c_errno_loc' src/davidson/h_store.f90
rg -n 'qp_errno' src/utils/c_funcs.c src/davidson/h_store.f90
python3 rust/crates/qp-ezfio/tools/gen_keys.py --check
cd rust && /home/scemama/.cargo/bin/cargo test -j4 -p qp-ezfio
cd /home/scemama/qp3
source quantum_package.rc
make -f config/Makefile -j8
scripts/compilation/check_docs_sync.sh
```

Whitespace, pointer, errno, registry, and all `qp-ezfio` Rust tests pass. The
build passes. The regenerated documentation is committed, and
`check_docs_sync.sh` returns 0 with `docs/source is in sync`.
