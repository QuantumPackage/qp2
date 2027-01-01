# T0b — T2 inventory regenerated on `c9af922d`: row diff, seven contradictions, h2o.xyz

Detail file for `docs/specs/tc-core-inventory.md` (§"Tree facts and spec
contradictions" and §"Base c9af922d" summarise this). Static analysis only.

## 1. Regeneration record

Worktree `/Users/scemama/OpenCode/tmp/qp3-tc-core`, branch `tc/core-integration`,
base `c9af922d67dae7a5d25bc4a4a52abeda7b2017dc` ("Merge PR #452 from
feat/ecp-integrals"). Nothing built, nothing run, nothing committed.

```bash
cp -a docs/specs/tc-core-inventory.{tsv,md}  <ledger>/logs/t0b/inventory-e24b1774.{tsv,md}
cd <worktree> && LC_ALL=C python3 tests/tc/tools/tc_inventory.py          # run 1
cd <worktree> && LC_ALL=C python3 tests/tc/tools/tc_inventory.py          # run 2
cd <worktree> && LC_ALL=C python3 tests/tc/tools/tc_inventory.py --calib
```

| | e24b1774 | c9af922d |
|---|---|---|
| md5 | `c0a507167fbc79d71e1d3f61905eb1f6` | `9097704e99e9211ffc12db955312cca0` |
| data rows | 240 | 240 |
| fields/row distribution | 11 → 240 rows | 11 → 240 rows (no other arity) |
| header lines | 70 | 70 (identical except the core-candidate count) |
| stderr from the script | `240 data rows, 475 core candidates, 16 bats files` | `240 data rows, 477 core candidates, 16 bats files` |

Determinism: run 1 and run 2 are byte-identical (`md5` above; `cmp` clean). The
script is stdlib-only, sorts rows by path, and runs with `LC_ALL=C`.

## 2. Row-level diff — NO row changed

`diff <(grep -v '^#' old) <(grep -v '^#' new)` is **empty**. Per column:

| column | rows whose value changed |
|---|---|
| `classification` | 0 |
| `core_analogue` | 0 |
| `core_analogue_omp` | 0 |
| `omp_regions` | 0 |
| `lines` | 0 |
| `built_in_ci` | 0 |
| `bats_coverage` | 0 |
| `keep_archive` | 0 |
| (`zmq_refs`, `mpi_refs`, `path`) | 0 |

The **only** byte-level change in the deliverable is the header line
`# Compared against {ncore} git-tracked core src/**/*.irp.f` — 475 → 477. That
is the whole of the md5 movement.

### Why it cannot be otherwise (structural, not luck)

1. `git diff --stat e24b1774 c9af922d -- plugins/local/` is **empty**: the plugin
   tree is bit-identical, so `lines`, `keep_archive`, `omp_regions`, `zmq_refs`,
   `mpi_refs`, `built_in_ci` and `classification` (a function of the plugin text
   plus the analogue score) can only move through the analogue.
2. `src/` `.irp.f` went 475 → 477. Added: `test_ecp.irp.f` (178 l.) and
   `test_ecp_kernel.irp.f` (2975 l.). Removed: none. Non-`.irp.f`:
   `pseudopot.f90` deleted (2127 l.), `ecp_integrals.f90` added (3576 l.) — both
   invisible to the inventory, which reads `*.irp.f` only.
3. A row's analogue comes from (a) same basename, (b) the Jaccard top-5,
   (c) the FORCED table. 18 of the 240 rows have a same-basename candidate and
   **none** of those candidates is a new file (the only plugin/core basename
   shared in the ECP family is `pot_ao_ints.irp.f`, whose core twin was not
   touched by the merge: the rewritten file was `pot_ao_pseudo_ints.irp.f`, which
   has no plugin counterpart). The other 222 rows use the Jaccard shortlist, and
   **no new file enters any shortlist**: the highest word-Jaccard between a
   plugin file and `test_ecp*.irp.f` is 0.226
   (`non_h_ints_mu/print_j1ecoef_info.irp.f`), always below the fifth-ranked core
   candidate for that file. The FORCED table and the 16 tracked `*.bats` are
   unchanged.

ECP merge anatomy (for the record):

| file | change |
|---|---|
| `src/ao_one_e_ints/pseudopot.f90` | deleted, 2127 l. |
| `src/ao_one_e_ints/ecp_integrals.f90` | added, 3576 l. |
| `src/ao_one_e_ints/pot_ao_pseudo_ints.irp.f` | +78 / −233 |
| `src/ao_one_e_ints/test_ecp.irp.f` | added, 178 l. |
| `src/ao_one_e_ints/test_ecp_kernel.irp.f` | added, 2975 l. |
| `rust/`, `scripts/compilation/qp_create_ninja`, `tests/input/ecp_*`, `tests/input/h2o.xyz` | touched/added |

## 3. The seven spec contradictions, re-verified at c9af922d

Spec text checked: `/Users/scemama/qp3/docs/specs/tc-core-integration.md`
(247 l., updated since the inventory was written).

| # | claim as previously established | measured on `c9af922d` | status | absorbed by the updated spec? |
|---|---|---|---|---|
| a | `fci_tc_bi/pt2.irp.f` does not exist; the real path is `pt2_tc.irp.f` | `git ls-tree` shows `plugins/local/fci_tc_bi/pt2_tc.irp.f` (44 l., `program pt2_tc`); no `pt2.irp.f` anywhere | **RESOLVED** | yes — T4 now says "the `pt2_tc` driver shell" |
| b | `save_energy` is 0.972 char, **not** identical | 9 lines both sides, `diff` = 2 lines, both the EZFIO group (`ezfio_set_fci_energy{,_pt2}` → `ezfio_set_fci_tc_bi_energy{,_pt2}`); line 0.7778, code-only 0.6667, char 0.9720 | **CHANGED** — the substance is absorbed, the new quantification is wrong | partly — spec says "0.972 (11 lines of drift)": char 0.972 ✓, "11 lines" ✗ (the file has 9 lines total and 2 differ) |
| c | `fci_tc_bi/diagonalize_ci` 0.074 is not a copy | 0.074 raw / 0.048 code-only vs `src/davidson_dressed/diagonalize_ci.irp.f`; classification `unique`; the file carries `psi_coef = \|l*r\|` | **RESOLVED** | yes — spec quotes 0.074 and "a rewrite, not a copy" |
| d | D5's "spelling pairs" are not pairs | `bi_ort_ints/NEED:3` = `bi_ortho_mos` (both dirs in the closure, different content); `ortho_three_e_ints` 2 files `built_in_ci=yes` (closure via `tc_scf`), `tc_int` 15 files `built_in_ci=no`, no NEED consumer | **RESOLVED** | yes — D5 now says "no spelling-pair duplicates … distinct and NEED-linked … different modules" |
| e | `normal_order_old` is inside the CI closure via `slater_tc`, and `normal_ordered.irp.f` is load-bearing | `slater_tc/NEED:2` = `normal_order_old`; all 4 files `built_in_ci=yes` / `keep_archive=archive`; `normal_ordered.irp.f` (940 l.) provides `normal_two_body_bi_orth`, used in `slater_tc/slater_tc_opt.irp.f:34` and `slater_tc_opt_double.irp.f:68,96,97`; `normal_ordered_contractions.irp.f` = 2085 l. | **RESOLVED** | yes — D5 states it verbatim |
| f | TC = 21 dirs / 211 tracked files, inventory 240 rows | `git ls-files plugins/local \| grep -c '\.irp\.f$'` = **240** (both bases); 240 `.irp.f` sit in **24** module dirs (30 dirs carry any tracked file = 344 files); TC families = **211** `.irp.f`, which is 240 − (9+9+6+5) in **20** dirs, or 17-closure + `casscf_tc_bi`+`old_delta_tc_qmc`+`slater_tc_no_opt`+`tc_progs`+`tc_int` in **22** dirs | **CHANGED** — files and rows exact, dir count not reproducible | partly — spec now says "21 dirs / 211 tracked files / inventory covers all 240": 211 ✓, 240 ✓, 21 ✗ (20 or 22) |
| g | `selection.irp.f` 0.545-char vs `cipsi.irp.f` 0.667: line-level "unique" but still T5's target | `selection`: 1094 vs 1757 l., line raw 0.3774 / code 0.3947 → `unique`; `cipsi`: 145 vs 170 l., line 0.6667 | **STILL STANDS** (the only one) | **no** — see below |

(g) in detail, because the number is now explained. The spec's bullet reads
"Measured duplication (**line-granular**, `docs/specs/tc-core-inventory.tsv`):
… `cipsi.irp.f` 0.6667; `selection.irp.f` 0.545 (1094 vs 1757 lines)". Measured
on the same pair, with the shipped script:

| metric | value |
|---|---|
| line, raw (`--calib` `line_raw`) | **0.3774** |
| line, code-only (`--calib` `line_code`) | 0.3947 |
| char, code-only (`--calib` `char`, the md's definition) | **0.4800** |
| char, raw lines joined (doc blocks and comments kept) | **0.5458** (129 s) |
| char, whole files verbatim | **0.5454** (333 s) |

So 0.545 is a **character** ratio over the raw text (doc blocks included), not a
line-granular one, and it is 0.44 below the 0.99 "literal-copy" band and below
the 0.75 "near-copy" band either way. The classification column therefore says
`unique`, and it is right: `selection.irp.f` is a 65 %-shorter fork of the core
kernel, not a copy — which is exactly why T5 must be a semantic diff and not a
deletion. The contradiction is not that 0.545 is wrong as a number, it is that
the spec attributes it to the line-granular inventory and reads it as
duplication, while the inventory's own verdict (and its band) is "unique".

## 4. `tests/input/h2o.xyz`

**It exists now** (`98 bytes`, 5 lines, arrived with PR #452, commit `a03f2996`
"ECP: factored one-centre kernel, unit tests and golden fixtures (WIP)"); absent
at `e24b1774`. Its five lines (the "first six" asked for — the file ends at 5):

```
3
water
O 0.000000 0.000000 0.117300
H 0.000000 0.757200 -0.469200
H 0.000000 -0.757200 -0.469200
```

It is the **same molecule in a different frame** as the geometry the τ=0 script
writes inline (`tests/tc/tools/tau0_check.py`, `H2O_XYZ`, Å): there O is at the
origin and H at `(0, ∓0.757, 0.586)`; here O is at `z = +0.1173` and H at
`z = −0.4692`. Bond length R(O−H) = √(0.7572² + 0.5865²) = 0.9577 Å vs
0.9584 Å inline; H−O−H = 104.5° both. So the geometry **could** come from the
repo (a translation/inversion plus a 7e-4 Å bond change), but not as a
drop-in replacement: E_tc and E(FCI) would both shift (by ~1e-4 Ha, not
measured here) while the τ=0 **difference** is insensitive to it. The script was
not modified. Stale text to fix when it is next touched: the docstring
(`tau0_check.py:78-80`) and the `H2O_XYZ` comment (`:141`) both still say "There
is no `tests/input/h2o.xyz` in the tree", which is now false.

## 5. Pre-existing md↔TSV drift corrected while regenerating

All four were already wrong at `e24b1774` (the row content is unchanged), i.e.
they are md transcription errors, not rebase effects:

- T5b row count 20 → **19** (`omp_regions==0 && core_analogue_omp>0`), and
  `tc_bi_ortho/tc_prop.irp.f` (164 l. → `mol_properties/multi_s_dipole_moment`,
  2 openers) was missing from the list.
- `non_hermit_dav/lapack_diag_non_hermit`'s analogue is
  `src/dav_general_mat/dav_dressed_ext_rout.irp.f` (1 opener), not
  `dav_ext_rout_nonsym_B1space.irp.f` (also 1 opener, lower score).
- `fci_tc_bi/pt2_tc.irp.f`'s analogue is `src/utils_cc/print_wf_qp_edit.irp.f`
  at score 0.380, not "0.31 against nothing relevant".
- `selection`'s char ratio 0.5445 → 0.4800 code-only (the `--calib` value); the
  0.545 family only reproduces on raw text (0.5454/0.5458, §3(g)).

## 6. Reproduce

```bash
cd /Users/scemama/OpenCode/tmp/qp3-tc-core
LC_ALL=C python3 tests/tc/tools/tc_inventory.py --calib            # 8 anchors
LC_ALL=C python3 tests/tc/tools/tc_inventory.py --calib --char-max 2e9  # + selection pair
LC_ALL=C python3 tests/tc/tools/tc_inventory.py --dump | grep <file>    # per-file landscape
git diff --stat e24b1774 c9af922d -- plugins/local/ src/                # what moved
```

The candidate-set invariance of §2 was checked with a throwaway script in the
ledger (`logs/t0b/why-no-change.py`, output `why-no-change.summary.txt`): it
rebuilds the top-5 Jaccard shortlist per plugin file on both bases and counts
the entries that are new.
