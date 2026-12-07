# SCF DIIS ring wrap: `mod` → `modulo` in the slot mapping, and air after the Cholesky read

## Goal

`qp run scf` dies with SIGSEGV on the first SCF iteration after the DIIS ring
buffer wraps: iteration 16 with the default `max_dim_diis = 15`. The reader in
`extrapolate_Fock_matrix` maps ring slots with
`mod(index_dim_DIIS-ks, max_dim_diis)`, and Fortran `mod` keeps the sign of the
dividend: a wrapped index yields slots `0, -1, …, -13`, and `error_matrix_DIIS`
is read from before the array. Replace `mod` by `modulo` there (one line).
Second, print one blank line after `Reading Cholesky AO vectors from disk...`
(one line). No algorithm change, no new keyword, no change to the ring layout.

## Diagnosis

- Reader: `src/scf_utils/roothaan_hall_scf.irp.f:386`,
  `slot_DIIS(ks) = mod(index_dim_DIIS-ks,max_dim_diis)+1`, with
  `ks = 1..dim_DIIS` and `dim_DIIS <= max_dim_diis`.
- Writer: `Roothaan_Hall_SCF:100-101` advances
  `dim_DIIS = min(dim_DIIS+1,max)` and
  `index_dim_DIIS = mod(index_dim_DIIS,max)+1` together, inside the store
  branch (`scf_algorithm == 'DIIS'` and `|Delta_energy_SCF| > 1e-10`).
- The reported EZFIO has `scf_utils/max_dim_diis = 15` and
  `scf_algorithm = DIIS` (verified). Iterations 1–15 store into slots 1–15
  (`index = dim`); iteration 16 stores into slot 1, so `dim_DIIS = 15`,
  `index_dim_DIIS = 1`, and `mod(1-ks,15)+1 = 1, 0, -1, …, -13`. The run
  prints 15 iterations and crashes on the 16th — the first one after the wrap.
- The slot-indexed access at `roothaan_hall_scf.irp.f:400-401` then reaches up
  to `13*ao_num^2` elements before the array. In the reported run `ao_num = 133`
  and `error_matrix_DIIS` is `133*133*15*8 = 2.1 MB`, malloc'd (mmap), so the
  read goes up to ~1.8 MB before the mapping → SIGSEGV in the tree's configured
  `-Ofast` build (`config/gfortran_avx2_openblas.cfg`, no bounds checking). A
  `-fcheck` build reports the same read as `Index '0' of dimension 3 of array
  'error_matrix_diis' below lower bound of 1`; that exact error is on record for
  2026-11-18 at this statement (dev-stable `a77d7d42`, `~/qp2-fix419`).
- Fortran semantics: `mod(a,p)` has the sign of `a`; `modulo(a,p)` has the
  sign of `p`, so `modulo(x,15)` is in `[0,14]` for every `x`. The writer at
  line 101 is safe (dividend never negative) and stays on `mod`.
- The `integer(size_t)` / `integer` mix in the `extrapolate_Fock_matrix` call
  is not the cause: `size_Fock_matrix_AO` is `integer(size_t)` on both sides
  (actual `int(size(Fock_matrix_AO,1),size_t)`), `index_dim_DIIS`/`dim_DIIS`
  are default `integer` on both sides, `ok_DIIS` is `logical` on both sides,
  and each routine carries its own `use sizet` (IRPF90: a file-scope `use`
  does not reach a bare subroutine). The crash predates the size_t migration.

## Work items

1. `src/scf_utils/roothaan_hall_scf.irp.f:386`: `mod(` → `modulo(`.
2. `src/ao_two_e_ints/cholesky.irp.f`: after the
   `print *, 'Reading Cholesky AO vectors from disk...'` at line 100, add
   `print *, ''` (unguarded, like the message it follows).

## Acceptance checks

Static, in `~/qp3`:

- `grep -n 'slot_DIIS(ks) = modulo(index_dim_DIIS-ks,max_dim_diis)+1' src/scf_utils/roothaan_hall_scf.irp.f` → exactly one hit.
- `grep -nE 'slot_DIIS\(ks\) *= *mod\(' src/scf_utils/roothaan_hall_scf.irp.f` → no output.
- `grep -A1 'Reading Cholesky AO vectors from disk' src/ao_two_e_ints/cholesky.irp.f` → the message is followed by a `print *, ''` line.

Runtime, on the laptop (`dell`, Linux), after rebuilding the configured make
tree (`module load conda; module load spack; source ~/qp3/quantum_package.rc;
make -j`, under machine-reserve; logs in `~/OpenCode/tmp/`, never `/tmp`). Run
the `qp` commands below in that same shell: sourcing `~/qp3/quantum_package.rc`
redefines the `qp` function with `QP_ROOT=~/qp3`, which is what the reported
run used. Do not run `./configure` (repo rule: only the tree owner does).

- Reported case: `cd ~/Collab/Alfonso/Frame1 && qp set_file frame1.ezfio && qp run scf > ~/OpenCode/tmp/frame1-fixed.log 2>&1` → exit 0; no `SIGSEGV` and no `Fortran runtime error` in the log; `grep 'converged   E(HF)'` shows `-229.8021037` ± 1e-6. The log shows `Reading Cholesky AO vectors from disk...`, a blank line, then `SCF       guess E`. `qp set_file` is required: `qp run` forwards `$EZFIO_FILE`, which a fresh shell leaves unset. This EZFIO holds converged MOs and finishes in one iteration, so it proves only the crash is gone; the wrap itself is exercised by the next check.
- Fast wrap: in `~/qp3/tests/work` (fixture created by `bats 00.create.bats -f H2_1` in `src/ezfio_files`): `qp set_file h2_1.ezfio; qp set scf_utils max_dim_diis 2; qp set scf_utils n_it_scf_max 50; qp reset --mos; qp run scf` → exit 0, converged, `-1.005924963288527` ± 1e-5 after 6 iterations, i.e. reads after the wrap; pre-fix this is the index-0 read.
- Existing net: `cd ~/qp3/src/ezfio_files && bats 00.create.bats -f 'B-B'`, then `cd ~/qp3/src/hartree_fock && bats 10.hf.bats -f 'B-B'` → pass at `-48.9950585434279` ± 1e-5.
- CI docs gate, on the built tree: `scripts/compilation/check_docs_sync.sh -q` → exit 0 (neither patch touches a provider page).

Verified 2026-12-07 on `dell` against the build of `1dc47af9` + these two
patches: all five checks pass (frame1 `-229.80210366` in 1 iteration, H2 wrap
`-1.00592496` in 6, B-B `-48.99505854329966`, docs gate 0; logs in
`~/OpenCode/tmp/diis-*.log`).

## Rejected alternatives

- `mod(index_dim_DIIS-ks+max_dim_diis,max_dim_diis)+1`: correct only through `ks <= dim_DIIS <= max_dim_diis`, an invariant the reader must reconstruct; `modulo` is in range by construction.
- Clamping the slot into `[1,max_dim_diis]`: hides a broken mapping and pairs coefficients with the wrong Fock matrices.
- Resetting the ring (`dim_DIIS = 0`) at the wrap: drops the history every `max_dim_diis` iterations and changes the algorithm.
- Blaming the `integer(size_t)` argument: kinds match on both sides, and the crash predates the size_t migration.
- Guarding the new blank line with `human_quiet`: the message it follows is itself unguarded.
- Rebuilding `B_matrix_DIIS`/`slot_DIIS` as module or assumed-shape: nothing to fix there once the mapping is `modulo`.

## If a check fails

Stop; do not add patches. Report the log. A bounds-checked rebuild
(`config/gfortran_debug.cfg`) is the tree owner's call (repo rule: no
`./configure` by an agent), and on the fast-wrap case its first bad index names
the failing statement. If the frame1 case still crashes with a clean ring
mapping, capture the new backtrace and switch to the next alternative.

## Port

The same statement is on dev-stable
(`~/qp2/src/scf_utils/roothaan_hall_scf.irp.f:350`) and in `~/qp2-fix419`; the
ring fix `eb3537b9` was ported qp2 ↔ qp3, so this correction travels with it.
Not part of the checks above.
