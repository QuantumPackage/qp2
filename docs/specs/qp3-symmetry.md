# Spatial symmetry in QP3: irrep product table, CIS/CISD blocks, selection filter

## Goal

QP3 detects the point group and labels determinants, but no hot path consults it.
This spec adds four bounded pieces: a `pg_irrep_prod` irrep-product table, an
opt-in `cis`/`cisd` target-block generation, a wrong-irrep candidate filter inside
the PT2 selectors, and — deferred — a cross-block filter for multi-irrep CIPSI.
What does not change: no symmetry-adapted CI engine, no symmetry-blocked Cholesky,
and no filter in the single-irrep CIPSI Davidson walk, which visits only allowed
pairs and has no zeros to skip. Every new path defaults off, is guarded by the
existing `pg_labels_usable`, and leaves the old path byte-identical.

## Current state

- Module split: `src/symmetry` detects the group and holds the character table; `src/symmetry_mo` holds the MO labels (`pg_mo_irrep`, `pg_mo_block`, `pg_n_mo_block` in `src/symmetry_mo/mo_irrep.irp.f`); `src/symmetry_det` holds the determinant and state labels.
- `pg_det_irrep`, `pg_det_purity`, `pg_det_block`, `pg_det_family` are one provider block in `src/symmetry_det/det_irrep.irp.f` (1509-1512): each label is the `argmax_a` of a character-weighted projector diagonal `T^a_{DD}`, not a product of MO irreps, so the product table is for candidate filtering only.
- A `pg_det_irrep` of 0 means "no definite label", never "forbidden" (`det_irrep.irp.f`); those determinants must be kept.
- `pg_det_counts` (`src/symmetry_det/det_irrep.irp.f:398`) builds the per-block spin counts that define a determinant family, and `pg_family_labels` (1153) is the diagonal-only `T^a_{DD}` kernel over that family.
- `pg_labels_usable` (`src/symmetry_det/state_labels.irp.f:16`) is the single usability predicate: `N_det >= 1`, `pg_symmetry_ready()`, `pg_mo_labels_ok()`.
- `pg_state_apply` (`src/symmetry_det/state_labels.irp.f:111`) is called from `src/davidson/diagonalize_ci.irp.f` under `pg_irrep_filter` (380, 399); it only permutes columns that were diagonalized and cannot add a state.
- `irrep_states` defaults to `All`, which `pg_normalize_irrep_states` (`src/symmetry/settings.irp.f:127`) turns into an empty list, so `pg_irrep_filter` (`:152`) is false by default: the knob is already opt-in.
- `pg_irrep_allowed(pg_n_irrep)` (`src/symmetry/settings.irp.f`) is the existing pattern that turns the keyword list into one logical per irrep.
- Raw table data is one provider block in `src/symmetry/columns.irp.f`: `pg_n_irrep`, `pg_char`, `pg_col_len`, `pg_col_member`, `pg_irrep_dim`, `pg_irrep_mult`.
- `pg_irrep_mult` is 1 for a genuine real irrep and 2 only when the row is the sum of a complex-conjugate pair (`columns.irp.f`), so an irrep product is a set of rows, never one index; a real 2-D row such as E1u of `data/Symmetry/D6h` has `pg_irrep_mult = 1` with `chi(E) = 2`.
- `pg_n_elem_max = 160` stops the detection when the group order exceeds it (`src/symmetry/group.irp.f:31`), so a `pg_n_elem`-sized table is at most 160 by 160; the largest table in `data/Symmetry` is `D32h` with 38 rows.
- No `pg_irrep_prod` exists in the tree — re-verified at `007c09b2`, `4cfb53d8` and `5d9152fd`, the tip having moved under this review — so item 1 adds it.
- `src/davidson/u0_h_u0.irp.f` and `src/davidson/u0_hs2_u0.irp.f` contain no `pg_*` call at all (grep count 0 for each): the Davidson apply never consults the group.
- `src/cipsi/selection.irp.f` contains no `pg_*` call (grep count 0): every wrong-irrep candidate is scored and then discarded.
- `H_apply` generates the whole space with no irrep test — `src/determinants/h_apply.template.f` plus `scripts/generate_h_apply.py`, whose filter slots are connectivity filters such as `filter_only_connected_to_hf`.
- `src/cis/cis.irp.f` says it disregards spatial symmetry, true of the generated space (`H_apply_cis`, or `H_apply_cis_sym` when `pseudo_sym`).
- `pg_zero_state_irreps` (`src/symmetry_det/zero_forbidden.irp.f`) is already called after the diagonalization from `src/cis/cis.irp.f`, `src/cisd/cisd.irp.f` and `src/fci/fci.irp.f`: the stored vector is already cleaned.
- `maskInd` is the global hole-pair index that splits the work into `csubset` subsets; `src/cipsi/selection.irp.f` increments it unconditionally before `splash_pq` and `fill_buffer_double`.
- `fill_buffer_$DOUBLE` cycles on `val == 0d0` before `apply_particles` (`src/cipsi/selection.irp.f`), so exact zeros are already skipped one level down.
- `H_S2_u_0_nstates_openmp_work_$N_int_cholesky` (`src/davidson/u0_hs2_u0.irp.f`) walks the whole bilinear matrix, so a per-block call still traverses cross-block pairs.
- Caps are named constants, not literals: `pg_family_cap`, `pg_block_cap` (`src/symmetry_det/det_irrep.irp.f`), `pg_thresh`, `auto_symmetry` (`EZFIO.cfg` in `src/symmetry`).
- QP3 cannot run on this laptop: `src/utils/memory.irp.f` reads `/proc/meminfo`, so every figure quoted here is recorded from a benchmark, never re-run here.

## Work items

### 1. `pg_irrep_prod`: the irrep product table

- Scope: the new provider `pg_irrep_prod` and the new pure function
  `pg_irrep_prod_has(a, b, c)`, in `src/symmetry/columns.irp.f` beside `pg_char`; the
  table and its unit test only, no caller yet.
- Placement: `src/symmetry`, never `src/symmetry_mo` — the table needs only the
  character table, and `pg_irrep_filter` writes its guard out for the same reason.
- Layout: `(pg_n_elem, pg_n_elem)` 64-bit masks, one bit per irrep, the static
  dimension that file already fixes; a mask and not an index, because a product is a
  set of rows, not one row.
- Build: from `pg_char` by the character inner product over columns weighted by
  `pg_col_len`, `n_c = sum_col |col| chi_a chi_b chi_c / |G|`, rounded to the nearest
  integer and kept when non-zero: exact for every `pg_irrep_mult = 1` row of any
  dimension. Only a pair touching a `pg_irrep_mult = 2` row gets the full mask —
  that row's stored character is the sum of two conjugate ones, so the inner product
  counts rows and not components — and the table then over-approximates and never
  under-approximates. Stop when `pg_n_irrep > 64` (largest table `D32h`, 38 rows).
- Mask algebra: the product of two masks is the union of `pg_irrep_prod` over the set
  rows of each, and a full mask absorbs; `pg_irrep_prod_has(a, b, c)` is
  `btest(pg_irrep_prod(a,b), c)`.
- Guard: none here and no second predicate; `pg_labels_usable` stays the only
  usability test and is called by items 2 and 3, never from `src/symmetry`, which
  would reverse the module order.
- Unit test on Ampere: row 1 is the identity; for pairs of `pg_irrep_mult = 1` rows the
  dimension sum holds and the product contains row 1 only for a = b; the mask product
  is associative; every pair touching a `pg_irrep_mult = 2` row is the full mask.

### 2. `cis`/`cisd` target-block generation, opt-in

- Scope: a third generated routine per program, selected by a new boolean keyword
  `det_block_filter`, default `False`. `src/cis/h_apply.irp.f` and
  `src/cisd/h_apply.irp.f` already generate `H_apply_cis` with `H_apply_cis_sym`, and
  `H_apply_cisd` with `H_apply_cisd_sym`, from `scripts/generate_h_apply.py`, and the
  drivers select the `_sym` one on `pseudo_sym` (`src/cis/cis.irp.f:69-72`,
  `src/cisd/cisd.irp.f:73-76`): copy that pattern.
- Two filter slots, not one: the single-excitation routine keeps the post-excitation
  determinant in `hole`, the double-excitation one in `key`, so the class emits two
  texts, `filter_irrep_block_single` on `hole` and `filter_irrep_block_double` on
  `key`, exactly as `filter_only_connected_to_hf` does
  (`scripts/generate_h_apply.py:298-306`). The template gains one placeholder per slot:
  `$filter_irrep_block_single` beside the one at
  `src/determinants/h_apply.template.f:536` (after `hole` is complete at 517-525) and
  `$filter_irrep_block_double` beside those at 320 and 376 (after `key` is built at
  307-310). A `key` test in the single routine cannot compile: there is no `key` there.
- Rule: `H` is totally symmetric, so it cannot change the irrep, and a candidate is in
  the reference's block iff the product of the irreps of the orbitals the excitation
  changes contains the totally symmetric row 1 (validated, not conventional:
  `src/symmetry/columns.irp.f:440`, `src/symmetry/README.rst:217`). The target block is
  the irrep of the reference determinant, so the reference's own row cancels out of the
  test. The emitted code is
  `if (.not. pg_irrep_exc_ok(2, (/pg_mo_irrep(i_a), pg_mo_irrep(j_a)/))) cycle` in the
  single slot, and `pg_irrep_exc_ok(4, ...)` over `i_a, j_a, i_b, j_b` in the double
  one: those indices are in scope at both slots.
- New predicate: the new pure function `pg_irrep_exc_ok(n, ir)` returns true when the
  product mask of the `n` rows `ir` contains row 1. It lives beside the table and takes
  rows, never bitstrings, so the caller reads `pg_mo_irrep` (positive for every MO under
  the guard, `pg_mo_labels_ok`). The slots declare it
  `logical, external :: pg_irrep_exc_ok` and add `PROVIDE pg_mo_irrep` to the
  `$declarations` slot; `filter_only_connected_to_hf` needs neither because
  `connected_to_hf` is same-module (`src/determinants/slater_rules.irp.f:2598`).
- Keyword: `[det_block_filter]` in `EZFIO.cfg` under `src/determinants`, one boolean
  beside `[pseudo_sym]`. The current call stays the `else` branch, so the old path is
  byte-identical when the keyword is off.
- Guard: `pg_labels_usable()` and `pg_det_irrep(1) > 0` before the new branch. The
  reference is the `psi_det` entry that `psi_det_generators(:,:,1)` copies
  (`src/single_ref_method/generators.irp.f`; the `cis`/`cisd` space holds only that
  determinant before `H_apply` runs), and a reference with label 0 has no block to
  target. When either test fails the unfiltered routine runs and the answer is today's.
- Correctness: a totally symmetric `H` gives a block-diagonal CI matrix, so the
  block's eigenvalues are unchanged, and the stored vector was already cleaned —
  `pg_zero_state_irreps` runs after the diagonalization (`src/cis/cis.irp.f:97`). The
  filter changes the space, not the answer.
- What shrinks: the stored space and the dense diagonalization, not the excitation
  scan (the test is O(1) per candidate). The check prints `N_det` before and after
  (`src/cis/cis.irp.f:75` prints it) and the ratio is the build agent's measurement; 12x and
  34x are predictions, and 34x has no fixture in the tree.
- Out of scope: `fci`, and the `pseudo_sym` path.

### 3. PT2/selection filter inside `get_d*`

- Scope: `src/cipsi/selection.irp.f`, inside `get_d1` and `get_d2`, the nt = 3 and
  nt = 4 branches of `splash_pq`: skip an element before its per-element integral work
  when the element is exactly zero by symmetry.
- Rule: the element added at each point is `coefs * <det|H|alpha>`, and the orbitals
  that differ between `det` and `alpha` are exactly the four handed to `get_phase_bi`
  at that element (`h1, p1, h2, p2`, in every branch of both routines). Test them with
  the item 2 predicate, `pg_irrep_exc_ok(4, ...)` on their `pg_mo_irrep` rows, before
  the phase and the `mat` update: false skips the element, because a totally symmetric
  `H` cannot connect two determinants of different irrep. The `mo_num`-sized integral
  rows that `get_d1` caches once per branch are not saved; the per-element lookup,
  phase and update are.
- What is filtered: `splash_pq` calls `get_d2(det(1,1,i), ...)` and
  `get_d1(det(1,1,i), ...)` (1084, 1086); that `gen` argument is `det(i)` of the
  selector list built from `psi_det_sorted` (521-525), a determinant of the CI space,
  not `psi_det_generators(i_gen)`. The candidate `alpha` is `mask` plus the scored
  pair, generated outside the CI space: it has no stored label, which is why the test
  reads orbital irreps and not `pg_det_irrep`.
- Partition: `maskInd` is the global hole-pair index, so a `cycle` before its
  increment repartitions the work into `csubset` subsets and changes the stochastic
  estimator. The test sits inside the branches, after the pair is assigned, so the
  partition is untouched.
- Bookkeeping: the `banned` and `bannedOrb` updates precede the increment and the
  `splash_pq` call; a test inside `get_d*` cannot bypass them.
- Weakest level: `fill_buffer_$DOUBLE` already cycles on `val == 0d0` before
  `apply_particles`, so the candidate element is the last place where an exact zero is
  still scored; the hole-pair level is the weakest of the three when the virtual space
  spans all irreps.
- Correctness: every skipped element is exactly zero, and the product only
  over-approximates (a `pg_irrep_mult = 2` row returns the full mask, which contains
  row 1 and keeps the element), so no nonzero term is lost. The test reads orbital
  irreps only, so a `pg_det_irrep = 0` determinant can neither be dropped by it nor hide
  behind it. Call `pg_labels_usable()` once per invocation: it is what makes every
  `pg_mo_irrep` positive.
- Determinism: at fixed seed the deterministic anchors must be bit-identical, since
  every skipped term is exactly zero; stochastic CIPSI is judged against the
  established noise floor.
- Measurement: a candidate-counting oracle (tested, rejected, kept) beside the
  recorded PT2 profile; the dead share inside `get_d1` and `get_d2` is the unknown, and
  single-digit end-to-end on the recorded benzene run is the expectation.

### 4. Multi-irrep CIPSI cross-block filter — deferred

- Scope: none until the 4-state workflow is a target; recorded here so the deferral is
  explicit and nobody starts it under another item.
- Why bounded: `H_S2_u_0_nstates_openmp_work_$N_int_cholesky`
  (`src/davidson/u0_hs2_u0.irp.f`) loops over the whole bilinear matrix, so a
  per-block Davidson call traverses cross-block pairs that evaluate to zero.
- Size: with k of `pg_n_irrep` irreps populated, the recorded analysis put the
  cross-block fraction at (k-1)/`pg_n_irrep`; for the 4-state D6h run (A1g, B2u, B1u,
  E1u in `data/Symmetry/D6h`, k = 4, `pg_n_irrep` = 12) that is 3/12 = 25 %,
  walk-only 1/(1-0.25) = 1.33x, end-to-end 1/(0.57x0.75 + 0.43) = 1.166, about 1.17x,
  with the 0.57 walk share borrowed from the 1-state run.
- Caveat: a uniform k-block model gives the larger 1 - 1/k = 75 %, so 25 % is the
  conservative end; the 4-state run's own walk share is not recorded and 1.17x is an
  estimate, not a measurement.
- Prerequisite: a per-block space and a block-aware row range over the shared
  1 047 804-determinant space with four Davidson calls per round
  (`src/cipsi/CIPSI_OPT.md`) — a different layout, not a filter. Without the row
  range, close the item without a patch.

## Acceptance checks

Laptop checks are pure `grep` on the tree; the (Ampere) checks need a Linux node,
because QP3 reads `/proc/meminfo` (`src/utils/memory.irp.f`) and cannot start here.

### Item 1 — the product table and its unit test

- item 1: `grep -c 'pg_irrep_prod' src/symmetry/columns.irp.f` → ≥ 1, the new provider is declared there.
- item 1: `grep -q 'pg_irrep_prod_has' src/symmetry/columns.irp.f` → exit 0, the new pure function is declared there.
- item 1: `grep -nE 'pg_n_irrep *> *64|pg_n_irrep *>= *65' src/symmetry/columns.irp.f` → one hit, the 64-bit size guard.
- item 1 (Ampere): `ninja` → exit 0, the new table compiles without a new warning.
- item 1 (Ampere): `qp_run irrep_prod_check`, a new program in `src/tools` → one PASS line per item 1 property (identity row; dimension sum and product identity only for a = b, on `pg_irrep_mult = 1` rows; associativity; `pg_irrep_mult = 2` pair = full mask), exit 0.

### Item 2 — opt-in `cis`/`cisd` target-block generation

- item 2: `grep -q '^\[det_block_filter\]' EZFIO.cfg` run in `src/determinants` → exit 0, the new boolean is declared, default `False`.
- item 2: `grep -c 'filter_irrep_block' scripts/generate_h_apply.py` → ≥ 2, the class emits the single and the double slot.
- item 2: `grep -c 'filter_irrep_block' src/determinants/h_apply.template.f` → ≥ 2, both the `hole` routine and the `key` routines carry a placeholder.
- item 2 (Ampere): `qp_run cis` on a D6h benzene input (the tree ships no benzene input deck; the recorded run is D6h benzene at 114 MO, `src/davidson/H_APPLY_OPT.md:567`) with the keyword off, then `grep 'N_det'` on the output against the parent-commit output → the same value, and the final energy differs by 0.
- item 2 (Ampere): the same `qp_run cis` with the keyword on, `grep 'N_det'` → strictly below the keyword-off value.

### Item 3 — the PT2/selection filter

- item 3: `grep -n 'pg_irrep_exc_ok' src/cipsi/selection.irp.f` → ≥ 1 hit, every hit inside `get_d2` (from 1122) or `get_d1` (from 1301).
- item 3: `grep -n 'maskInd = maskInd + 1' src/cipsi/selection.irp.f` → the same two hits as today (the 377 pre-scan and the real 561), so the increment at 561 is still unconditional and still precedes `splash_pq` at 566.
- item 3 (Ampere): `qp_run pt2` (`src/fci/pt2.irp.f:2`) on the benzene fixture with the counting oracle built in, `grep -E 'tested|rejected|kept'` on the output → `rejected` above 0 and `kept` identical to the keyword-off run.
- item 3 (Ampere): two `qp_run` runs at one fixed seed → the energy spread is below the spread of two keyword-off runs at that seed.

### Item 4 — deferred

- item 4: `grep -c 'pg_' src/davidson/u0_hs2_u0.irp.f` → 0 while the item is deferred.
- item 4: `grep -c 'pg_' src/davidson/u0_h_u0.irp.f` → 0 too: item 3 must never reach the walk.

## Rejected alternatives

- A symmetry-adapted CI engine: the determinant machinery is not block-partitioned, and the gains come from the space and the candidate lists, not from a new algebra.
- Symmetry-blocked Cholesky now: a separate, larger project, and the recorded dense fill (75–95 % of the apply at 264 MO / 1 428 dets, `src/davidson/H_APPLY_OPT.md:568`) is not the production bottleneck.
- A scalar XOR irrep filter: wrong for degenerate irreps — a 2-D row's product with itself is a set of rows (E1u x E1u of `data/Symmetry/D6h` decomposes into three), and a `pg_irrep_mult = 2` row is a sum of two conjugate components.
- Dropping the `pg_det_irrep = 0` determinants: 0 means "no definite label", not "forbidden".
- Filtering the single-irrep CIPSI Davidson walk: nothing to skip there, 96–97 % of that apply being walk at 114 MO / 46 880 dets (`src/davidson/H_APPLY_OPT.md:567`).
- Silently changing `irrep_states` semantics: it changes the number and the order of the returned states, so it needs a new keyword or an explicit opt-in mode that defaults to the old behaviour.
- Filtering before the `maskInd` increment: it repartitions the work into `csubset` subsets and changes the stochastic estimator.

## Open measurements

- The real gain cap for item 3: `get_d1` 4.50 + `get_d2` 2.21 + `get_mask_phase` 2.96 + `get_phase_bi` 2.53 = 12.20 % of the profile, with `splash_pq` 4.39 % separate (`src/cipsi/CIPSI_OPT.md:289-294`); the dead share inside those routines is the unknown, and the counting oracle with the existing PT2 timers measures it.
- The `cis`/`cisd` `N_det` reduction: 12x and 34x are predictions and 34x has no fixture, so the `N_det` that `src/cis/cis.irp.f:75` prints before and after, on D6h and on a linear molecule with 17–34 irreps, produces the real ratio.
- The item 2 retained ratio: the table is exact for every `pg_irrep_mult = 1` row of any dimension,
  a real 2-D row included (E1u x E1u = A1g + A2g + E2g, 3 rows, dim 4); only a `pg_irrep_mult = 2`
  row, a conjugate-pair sum, widens to the full mask, and D6h has twelve real irreps and no such
  row, so no widening on benzene. The 12x assumes a `1/n_irrep` block share with comparable blocks;
  degenerate shells and uneven blocks move it, so the `N_det` before/after settles it — ~1x means
  the filter is not firing (e.g. `pg_labels_usable` false), not a conservative table.
- The multi-irrep 4-state benefit: 1.33x is walk-only and ≈1.17x end-to-end, and the 4-state run's own walk share is not recorded (0.57 is borrowed from the 1-state run), so a profile of that run settles it.
- The stochastic noise floor for item 3: not recorded here; repeated fixed-seed keyword-off runs establish it before any "faster" claim.
- Everything quoted here was recorded, never re-run on this laptop: QP3 reads `/proc/meminfo` (`src/utils/memory.irp.f`), so execution belongs on Ampere (LCPQ).
- The one-time cost of building the product table: unmeasured; time the new provider once on the largest fixture (`D32h`, 38 rows).
