# CIPSI summary table: variational-energy column and air between iterations

Status: implemented on the `qp3` branch, tree `/home/scemama/qp3`.
The blank-line half was already in the working tree (a parallel session
landed it before this spec was written); this spec covers it for the record
and adds the `E_var` column and the shared rule width.

## Goal

Two changes to the human CIPSI table printed by `print_summary`
(`src/iterations/print_summary.irp.f`):

1. a new column `E_var` (the variational energy of the state, `e_(k)`)
   placed **before** `E+PT2`, in both the single-state and the multi-state
   layout;
2. one blank line **between iteration blocks** so the rows of one iteration
   read as a group — only when `n_st > 1`; single-state runs stay packed
   exactly as today.

Motivating dump (multi-state, `n_st = 3`): the three rows of iterations
2..6 are today glued together and the reader cannot tell where one
iteration ends.

## Target layout (exact strings, exact widths)

Multi-state (`n_st > 1`), row format
`'(1X,I5,I3,I9,F16.8,F16.8,A,A)'`, 73 columns, header

```
    it  S    N_det           E_var           E+PT2        dE+PT2     t(s)
-------------------------------------------------------------------------
```

Single-state (`n_st <= 1`), row format `'(1X,I5,I9,F16.8,F16.8,A,A)'`,
70 columns, header

```
    it    N_det           E_var           E+PT2        dE+PT2     t(s)
----------------------------------------------------------------------
```

The two header strings are the concatenation of the fields, each header
label right-justified in the width of the column under it — the rule the
table already follows for `E+PT2`, `dE+PT2` and `t(s)`:

| field | width | header field |
|---|---|---|
| `1X` | 1 | `' '` |
| `I5` | 5 | `'   it'` |
| `I3` (multi only) | 3 | `'  S'` |
| `I9` | 9 | `'    N_det'` |
| `F16.8` | 16 | `'           E_var'` |
| `F16.8` | 16 | `'           E+PT2'` |
| `A14` | 14 | `'        dE+PT2'` |
| `A9` | 9 | `'     t(s)'` |

Multi-state block (values of the probe run used by check B; `E_var` is
`history.energy` of the `src/json` document of `h2_1.ezfio` with
`n_states 2`; iteration 1 — one determinant, one row — is separated from
iteration 2 by the same blank line):

```
    it  S    N_det           E_var           E+PT2        dE+PT2     t(s)
-------------------------------------------------------------------------
     2  1        8     -1.05894259     -1.06440732   +0.00130371      0.1
     2  2        8     -0.55213374     -0.58435106            --         

     3  1       20     -1.06397953     -1.06415348   +0.00025384      0.1
     3  2       20     -0.58110848     -0.58128490   +0.00306616         
```

- `E_var = e_(k)` is written to 8 decimals in the same 16-wide field as
  `E+PT2`; it is the same number `write_cipsi_json` records as
  `state energy` for that iteration. No change to any computed value.
- `dE+PT2`, `--` and `t(s)` semantics unchanged: `dE+PT2` is the difference
  with the same state at the previous call, `t(s)` is printed on the
  state-1 row only. `E_var` gets no delta column.
- The blank line is written when `it > 1` and `n_st > 1`, after the
  `it == 1` header block and before the first row of the block. No trailing
  blank before the closing rule.
- One more blank line sits before the `  CIPSI` title itself, on the first
  call only and also under `n_st > 1`: the motivating dump separates the
  table from the symmetry report above it. The header rule stays glued to
  the column labels.
- `N_states_p = min(n_det_, n_st)` can be smaller than `n_st`; the padding
  decision keys on `n_st > 1`, the same test that already selects the row
  format, so header, rows and blank lines can never disagree.

## The closing rule must follow the widths

`run_cipsi` and `run_stochastic_cipsi` currently print the closing rule
themselves with hard-coded widths (54 / 57) that duplicate the header rule
of `print_summary` (`src/cipsi/cipsi.irp.f:164-168`,
`src/cipsi/stochastic_cipsi.irp.f:174-178`). Adding a column breaks that
coupling, so make the widths live in exactly one place:

```fortran
subroutine print_cipsi_rule(n_st)
  implicit none
  BEGIN_DOC
  ! Rule of the CIPSI table of the summary stream: the header rule and the
  ! rule that closes the table have the width of one row of print_summary.
  END_DOC
  integer, intent(in) :: n_st
  integer, parameter :: w_multi = 73, w_single = 70
  if (n_st > 1) then
    write(6,'(A)') repeat('-',w_multi)
  else
    write(6,'(A)') repeat('-',w_single)
  endif
end subroutine
```

`print_summary` calls it for its header rule, the two drivers call it for
the closing rule; the four `repeat('-',5[47])` sites become one. Keep it
in `print_summary.irp.f` (same file, same theme) with `BEGIN_DOC` /
`END_DOC`, no tabs, <= 80 columns.

## Out of scope

- `print_summary_tc` / `src/iterations/summary_tc.irp.f` (TC plugins, own
  table, own callers).
- The stale `Summary at N_det` sample in
  `docs/source/users_guide/quickstart.rst` (pre-qp3 output, broken before
  this change).
- `docs/source/modules/iterations.rst` is generated from the source
  doc-blocks; update the `BEGIN_DOC` text and let `auto_generate.py` catch
  up, do not hand-edit it.

## Rejected alternatives

- Print the blank line *after* every block including the last: leaves a
  stray blank between the table and its closing rule.
- Keep the two hard-coded rule widths in the drivers: three-way coupling on
  a number that this change modifies, and the drift is silent.
- Label `E` alone in the 16-wide field: right-justified, a single letter
  sits over the last digit of the number below it; `E_var` (5 chars) aligns
  like `E+PT2` and says which energy it is.
- Centre the header labels: breaks the right-justify rule the table already
  uses for every column.
- Promote the widths to a provider or an EZFIO parameter: plumbing for two
  compile-time integers; one subroutine is the single owner.
- Print the table inside the drivers instead of `print_summary`: the
  per-iteration state (`it`, previous energies) lives in `print_summary`.

## Tasks

1. `src/iterations/print_summary.irp.f`: add the `E_var` field to both row
   formats and rewrite the two header strings; replace the two
   `repeat('-',...)` with `call print_cipsi_rule(n_st)`; print the blank
   line when `it > 1 .and. n_st > 1`; update the `BEGIN_DOC` text (new
   column, blank-line rule).
2. `src/iterations/print_summary.irp.f`: add `print_cipsi_rule` (above).
3. `src/cipsi/cipsi.irp.f` and `src/cipsi/stochastic_cipsi.irp.f`:
   replace the 5-line `if (N_states == 1)` rule block with
   `call print_cipsi_rule(N_states)`, same position (after the
   extra-iteration `print_summary`, before `print_extrapolated_energy`).
4. `RELEASE_NOTES.org`: one bullet under `* Version 3.0` / `** Changes`:
   the CIPSI table gains the variational-energy column and a blank line
   between iterations when several states are computed.
5. Build and run the checks below; report the captured outputs.

## Acceptance checks

Run from a shell with `source $QP_ROOT/quantum_package.rc` (QP_ROOT =
`/home/scemama/qp3`, make build system).

**A. Build.**

`iterations` has no module target of its own: it is compiled inside every
module that NEEDs it, so `module_fci` is the target that rebuilds and relinks
the CIPSI driver.

```bash
cd $QP_ROOT && make module_fci
```

Expected: exit 0, and `src/fci/IRPF90_temp/print_summary.o` newer than the
edited source.

**B. Multi-state table** (2 states, H2/STO-3G, ~1 s):

```bash
T=$HOME/OpenCode/tmp/cipsi-table-check
mkdir -p $T && rm -rf $T/* && cp -r $QP_ROOT/tests/work/h2_1.ezfio $T/multi.ezfio
source $QP_ROOT/quantum_package.rc
qp set_file $T/multi.ezfio
qp set determinants n_states 2
qp set davidson_keywords n_states_diag 4
qp set determinants n_det_max 400
qp set perturbation pt2_max 1e-12
qp run fci > $T/multi.out 2>&1
```

B1. the header line is present, byte-exact:

```bash
grep -Fx '    it  S    N_det           E_var           E+PT2        dE+PT2     t(s)' $T/multi.out
```

B2. widths, blocks and blank lines (prints `blocks=<n> blanks=<n-1>`):

```bash
awk -v w=73 '
/^  CIPSI$/ {f=1; rows=0; next}
f && /^-+$/ { if (rows>0) f=0; next }
f && NF==0 { nb++; next }
f && /^ +[0-9]/ { rows++; its[$1]=1
                  if (length($0)!=w) { print "BAD WIDTH " length($0) " it=" $1; bad=1 } }
END { n=0; for (k in its) n++
      printf "blocks=%d blanks=%d\n", n, nb
      if (n<3) { print "need >=3 iteration blocks"; bad=1 }
      if (nb!=n-1) { print "one blank line per block boundary missing"; bad=1 }
      exit bad }' $T/multi.out
```

Expected: exit 0. On this machine it printed `blocks=5 blanks=4`; the block
count depends on the stochastic PT2 trajectory, the pass condition is
`blanks == blocks - 1` with at least 3 blocks. (On the pre-change binary the
same check found `blanks=0` and exited 1.)

B3. content sanity on state 1, both facts taken from the run's own JSON
document: `E_var` is non-increasing from block to block (variational
principle: the space only grows, so the Ritz value can only fall) and
`E_var >= E+PT2` (its second-order correction is negative), equality
allowed at the final saturated iteration where PT2 is exactly zero:

```bash
awk '/^  CIPSI$/{f=1; rows=0; next}
     f && /^-+$/ { if (rows>0) f=0; next }
     f && /^ +[0-9]/ { rows++
        if ($2==1) {
          if (prev!="" && $4 > prev+1e-9) { print "E_var rose at it=" $1; bad=1 }
          if ($5 > $4+1e-9) { print "E+PT2 above E_var at it=" $1; bad=1 }
          prev=$4 } }
     END { exit bad }' $T/multi.out
```

Expected: no output, exit 0.

B4. column self-consistency: the `dE+PT2` field of a row is the difference
of the `E+PT2` field of the same state at the previous block, to the printed
precision. This catches a field shifted by the new column, and unlike the
absolute energies it does not depend on the stochastic PT2 trajectory:

```bash
awk '/^  CIPSI$/{f=1; rows=0; next}
     f && /^-+$/ { if (rows>0) f=0; next }
     f && /^ +[0-9]/ { rows++
        k=$2
        if (k in prev && $6 != "--") {
          d = ($5 - prev[k]) - $6
          if (d < 0) d = -d
          if (d > 2e-8) { printf "dE+PT2 mismatch it=%d S=%d: %s vs %s\n", $1, k, $6, $5-prev[k]; bad=1 } }
        prev[k]=$5 }
     END { exit bad }' $T/multi.out
```

Expected: no output, exit 0.

The iteration count itself is not pinned: the stochastic PT2 makes it
trajectory dependent. On this machine the check run reaches 5 blocks.

**C. Single-state table stays packed** (no blank lines, 70-wide):

```bash
cp -r $QP_ROOT/tests/work/h2_1.ezfio $T/single.ezfio
qp set_file $T/single.ezfio
qp set determinants n_states 1
qp set determinants n_det_max 400
qp set perturbation pt2_max 1e-12
qp run fci > $T/single.out 2>&1
grep -Fx '    it    N_det           E_var           E+PT2        dE+PT2     t(s)' $T/single.out
awk '/^  CIPSI$/{f=1; rows=0; next}
     f && /^-+$/ { if (rows>0) f=0; next }
     f && NF==0 { print "blank line in a single-state table"; bad=1; next }
     f && /^ +[0-9]/ { rows++; if (length($0)!=70) { print "BAD WIDTH " length($0); bad=1 } }
     END { if (rows<2) { print "need >=2 rows"; bad=1 }; exit bad }' $T/single.out
```

Expected: the exact header line, then no awk output and exit 0.

**D. No dangling hard-coded width.**

```bash
rg -n "repeat\('-',5[47]\)" $QP_ROOT/src
```

Expected: no match (the only remaining `repeat('-',7[0-9])` is `w_multi` /
`w_single` inside `print_cipsi_rule`, and `print_extrapolation.irp.f` keeps
its own unrelated `repeat('-',71)`).

## Verification run (2026-12-07)

`make module_fci` exit 0; `make module_mrci module_casscf_cipsi
module_mo_optimization module_tools` exit 0 (those four also compile
`iterations`). Checks B and C scripted in
`~/OpenCode/tmp/check-cipsi-table.sh`, all green:

```
OK   B1 multi header
B2 blocks=5 blanks=4
OK   B3 E_var monotone and below E+PT2
OK   B4 dE+PT2 consistent with E+PT2
OK   C1 single header
OK   C2 single table packed, 70 wide
=== overall: PASS ===
```
