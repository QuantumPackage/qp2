# CIPSI table: blank lines between the per-iteration state blocks

## Goal

The CIPSI table printed by `print_summary` runs the states of consecutive
iterations together, so a 3-state run reads as one wall of numbers. Insert one
blank line before the header and before every iteration block after the first,
**only when more than one state is printed** (`n_states > 1`). A single-state
run keeps its compact table, unchanged. Nothing else moves: no column, rule,
`--` marker or timing changes.

## Current state

`src/iterations/print_summary.irp.f` is the only writer of the table. It is
called from `n(...)` in `src/cipsi/cipsi.irp.f`, `src/cipsi/stochastic_cipsi.irp.f`
and `src/fci/pt2.irp.f`; the header and rule are printed once (`it == 1`), then
one row per state on every call. The module has a `save :: it` counter, so a
later call can see that it is not the first block.

## Work item

In `print_summary`, two additions, both guarded by `n_st > 1`:

1. at `it == 1`, before `write(6,'(A)') '  CIPSI'`: `write(6,'(A)') ''`;
2. in an `else` branch of that `if (it == 1)`: `write(6,'(A)') ''`, so the
   blank line precedes each block after the first.

The blank goes before a block, never after the last row, so the run does not
end on a stray empty line.

## Acceptance checks

Static, in `~/qp3`:

- `grep -c "write(6,'(A)') ''" src/iterations/print_summary.irp.f` → 2.

Runtime, on the laptop (`dell`), after an incremental rebuild under
machine-reserve (`source ~/qp3/quantum_package.rc; make -j`; logs in
`~/OpenCode/tmp/`):

- Multi-state, in `~/qp3/tests/work` on the H2 fixture
  (`bats 00.create.bats -f H2_1` in `src/ezfio_files`):
  `qp set_file h2_1.ezfio; qp set determinants n_states 3; qp set determinants n_det_max 1000; qp run fci`
  → exit 0, and the table shows a blank line before `  CIPSI` and before every
  iteration block: `grep -c '^$'` of the CIPSI section ≥ number of blocks,
  no blank line between the rows of one block, and no blank line after the
  last row.
- Single-state, same fixture: `qp set determinants n_states 1; qp run fci` →
  the table is byte-identical to the pre-patch layout (no blank line inside
  the CIPSI section; compare against the log of the same run on the previous
  commit).

## Rejected alternatives

- A blank line after every row: doubles the length of a 3-state table and hides the iteration grouping it is meant to show.
- A blank line after the last row of each block: leaves a trailing empty line at the end of the run.
- Gating on `human_quiet`: the table is written to unit 6 unconditionally, like the header it belongs to.
- Printing the separator from the callers (`cipsi`, `stochastic_cipsi`, `fci/pt2`): three copies of the same layout rule in three modules.
