---
name: run-qp
description: >-
  Build/configure and run Quantum Package 3 calculations — qpsh, qp
  create_ezfio, qp set_file/set, qp_run, EZFIO results in JSON, tests, and
  common failures. Use when asked to install or build QP, run an
  SCF/CIPSI/CCSD calculation, inspect results, restart a run, or debug a
  failed QP run.
---
<!-- verified: 2026-12-27 @ fb820b3b460c56ef9ef6356f8619db62672a1f69 by scemama -->

## Version check
This skill targets the QP3 development tree (branch `qp3`).
Run `cat "$QP_ROOT/VERSION"` and `git -C "$QP_ROOT" branch --show-current`.
If the branch is not `qp3` (or a later QP 3 release branch), or the
VERSION major is not 3 once a 3.x release exists, say so and verify
every command against that tree's `AGENTS.md` before acting.

## Preconditions

The `qp` command is a **shell function** defined by the tree's
`quantum_package.rc` (`etc/qp.rc`), not a binary in `bin/`: every command
below needs that environment. Two equivalent ways to get it:

```bash
source "$QP_ROOT/quantum_package.rc"
```

```bash
"$QP_ROOT"/bin/qpsh
```

`qp_run` is a separate executable and takes the EZFIO directory as its last
argument; inside `qpsh` the `qp` wrapper appends the current one.

- **Never run `./configure`** unless the user asks (AGENTS.md §1): it runs
  `git submodule init/update` and `git pull`, needs the network, and can
  leave `external/{irpf90,ezfio}` empty if interrupted.
- If the tree is not built yet, say so and stop: the build procedure is
  `INSTALL.rst` and AGENTS.md §3. Do not invent a build command.
- Check what you are running: `qp --help` lists the subcommands, `qp man
  <program>` opens the manual page.

## The minimal loop

```bash
qp create_ezfio -b "6-31g" hcn.xyz -o hcn
qp set_file hcn
qp get nuclei nucl_num
```

- `qp create_ezfio` flags, as documented in the page: `-b` basis (mandatory;
  `"cc-pvdz | H:cc-pvtz | C:6-31g"` mixes them), `-c` charge (`m1` = -1),
  `-m` multiplicity, `-p` pseudopotential, `-g` ghost atoms, `-x` Cartesian
  AOs, `-o` output directory, `-a` input in atomic units, `--` before the
  file name.
- On success `qp create_ezfio` also makes the new directory the current
  EZFIO file. In a **new shell** the first command is `qp set_file <ezfio>`:
  `qp get`, `qp has` and `qp set` read and write `$EZFIO_FILE` and have no
  other way to find the database.
- Set the parameters of a module, then run a program:

```bash
qp set determinants n_det_max 100000
qp set determinants read_wf true
qp_run scf hcn
```

`qp_run <program> <ezfio>` runs one executable; `qp run <program>` does the
same on the current database. Run one program at a time (see Traps).

## With an MCP harness configured

If the session has a `qp_mcp` server configured (`ai/mcp.md`), use its tools
instead of the shell loop below: `qp_describe` before changing inputs,
`qp_get` for one key, `qp_set` for a validated batch, `qp_run` for a job
handle, `qp_status` for the state and a labelled log tail, `qp_results` for
the record (schema qp3/1). A tool's answer is JSON; never parse stdout, with
or without the server.

## Reading the results

stdout is a human summary, never a contract: do not parse it (AGENTS.md
§9). The record is the run's JSON document, `<EZFIO>/json/NNNNN.json`:

```bash
ls <ezfio>/json/*.json | sort | tail -1
```

The names are zero-padded (`I5.5`), so `sort | tail -1` is the last run.
After a restart the highest-numbered file is the complete state; older files
are history and are never merged. Read it with the helpers of the tree
rather than by hand — `files`, `load`, `load_last` in
`scripts/utility/qp_json.py`:

```bash
python3 -c "import json,sys; print(json.dumps(json.load(open(sys.argv[1])), indent=1))" "$(ls <ezfio>/json/*.json | sort | tail -1)"
```

What is inside (AGENTS.md §9): `provenance`, `units`, `run`, the scalar
`input/<group>/<name>` values the calculation read, and `results` grouped
by method. CIPSI results are `results/cipsi/states/<s>/{energy,pt2,rpt2,
variance,extrapolated_energy}` plus a per-iteration `history`. `null` means
"not available", not zero.

## Program map

No flags here: open the page. All pages are under
`docs/source/programs/`.

| program | does | page |
|---|---|---|
| `scf` | restricted/unrestricted Hartree-Fock, DIIS or damping | `scf.rst` |
| `ks_scf` | Kohn-Sham SCF | `ks_scf.rst` |
| `rs_ks_scf` | range-separated Kohn-Sham SCF | `rs_ks_scf.rst` |
| `tc_scf` | transcorrelated SCF | `tc_scf.rst` |
| `fci` | selected CI / CIPSI driver | `fci.rst` |
| `pt2` | PT2 correction on a stored wave function | `pt2.rst` |
| `cis` | configuration interaction, single excitations | `cis.rst` |
| `cisd` | CIS with doubles | `cisd.rst` |
| `ccsd` | coupled cluster singles and doubles | `ccsd.rst` |
| `lccsd` | linearized CCSD | `lccsd.rst` |
| `mp2` | MP2 on the reference determinant | `mp2.rst` |
| `mrci` | selected MRCI | `mrci.rst` |
| `casscf` | CASSCF | `casscf.rst` |
| `cipsi_orb_opt` | orbital optimization with a growing CI space | `cipsi_orb_opt.rst` |
| `orb_opt` | orbital optimization at fixed `n_det` | `orb_opt.rst` |
| `save_natorb` | natural orbitals written back as MOs | `save_natorb.rst` |
| `save_one_e_dm` | one-body density matrix | `save_one_e_dm.rst` |
| `four_idx_transform` | four-index MO integral transformation | `four_idx_transform.rst` |
| `diagonalize_h` | lowest states in the stored determinant space | `diagonalize_h.rst` |
| `print_ci_vectors` | CI vector of the stored wave function | `print_ci_vectors.rst` |
| `print_detweights` | excitation degree of each determinant | `print_detweights.rst` |
| `properties` | molecular properties (dipole, spin density) | `properties.rst` |
| `symmetry_mo` | symmetry report on the MOs | `symmetry_mo.rst` |
| `molden` | Molden file for orbital visualization | `molden.rst` |
| `fcidump` | FCIDUMP integrals for an external CI solver | `fcidump.rst` |
| `export_trexio` | wave function in TREXIO format | `export_trexio.rst` |

The full list of programs is `ls docs/source/programs/` (one page each);
`data/executables` maps a name to the built binary of the current
configuration, so a program that has a page may be absent from a partial
build.

## Stopping and restarting

`USR1` is the clean stop; `qp_stop` writes the stop markers under the EZFIO
`work/` directory:

```bash
qp_stop <ezfio>
qp_stop -s <ezfio>
qp_stop -q <ezfio>
qp_stop -c <ezfio>
```

- no flag: kill the current step and exit;
- `-s`/`--soft`: finish the current step, then stop;
- `-q`/`--query`: was a stop requested? (exit code 0 = yes);
- `-c`/`--cancel`: cancel a pending request.

To restart, run the same program again: every program is restartable from
the EZFIO state. To *continue* a CIPSI run instead of restarting it from
scratch, set the wave-function flag first:

```bash
qp set determinants read_wf true
qp_run fci <ezfio>
```

`qp edit` clears the stale stop markers when it opens the database.

## Traps

- A Fortran run is a function of the **EZFIO state**, not of the input file
  you remember. When a number surprises you, diff the EZFIO directory
  before suspecting the code (AGENTS.md §12).
- For reproducibility, build a **fresh** EZFIO directory instead of reusing
  a modified one — the documentation states this rule (programming.rst,
  "Architecture").
- One run at a time per EZFIO directory: each program mutates the state in
  place and rewrites the whole JSON document, so two concurrent runs
  overwrite each other's record.
- The executable name is the **file** basename, not the `program` name
  (`src/m/foo.irp.f` builds `foo`). `qp_run` resolves through
  `data/executables`, which the build regenerates; after editing sources,
  rebuild rather than hunting for a stale binary.
- `qp get`/`qp set` silently need `$EZFIO_FILE`: right after a new shell,
  `qp set_file <ezfio>` comes first (see Preconditions).
- A missing `PROVIDE` in a routine yields stale or wrong values, not a
  compile error (AGENTS.md §5). If a keyword you set seems ignored, check
  that the program reads it at all — the JSON `input` block lists the
  scalars the run actually read.

## Reference files

- `references/programs.md` — the same program map with a one-line note per
  program page, plus the command-line tools of `bin/`.
- `references/troubleshooting.md` — symptom → cause → fix table, from
  AGENTS.md §12, the build/run pages, and `qp_test`.

## References (for the linter)

- `AGENTS.md`
- `INSTALL.rst`
- `etc/qp.rc`
- `bin/qp_stop`
- `bin/qp_test`
- `docs/source/users_guide/quickstart.rst`
- `docs/source/users_guide/cipsi.rst`
- `docs/source/users_guide/qp_create_ezfio.rst`
- `docs/source/users_guide/qp_run.rst`
- `docs/source/users_guide/qp_edit.rst`
- `docs/source/users_guide/qp_stop.rst`
- `docs/source/users_guide/parallelism.rst`
- `docs/source/programmers_guide/programming.rst`
- `docs/source/programmers_guide/ezfio.rst`
- `docs/source/programmers_guide/qp_test.rst`
- `src/json/README.rst`
- `scripts/utility/qp_json.py`
- `data/executables`
