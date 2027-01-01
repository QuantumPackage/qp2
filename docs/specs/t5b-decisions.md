# T5b — the two TC physics defaults, settled by measurement

Date: 2026-12-27. Worktree `/Users/scemama/OpenCode/tmp/qp3-tc-core`, branch
`tc/core-integration`, HEAD `150786b2ed4745639da9d25d856ccfa2bb89ccac`, measured
on the closed uncommitted E1 state (the behaviour-neutral rewire: 20 tracked
files modified + untracked `plugins/local/cipsi_tc_bi_ortho/kernel_tc.irp.f` and
`plugins/local/fci_tc_bi/audit_sorted_tc.irp.f`; nothing committed). T5b settles
the two run-constant providers T5a left without consumers — `pt2_en_root` (the
Epstein–Nesbet root) and `do_singles_selection` (singles selection) — by
measurement against the paper, not by taste. **Outcome: both TC physics defaults
are CONFIRMED by measurement, unchanged** — `pt2_en_root = .False.` (D-EN A/B)
and `do_singles_selection = .False.` (D-SING A/B); the re-pin list is empty.

## 1. The 2×2 defaults table

| kernel | `pt2_en_root` | `do_singles_selection` |
|---|---|---|
| Hermitian | `.True.` — the shifted Epstein–Nesbet root, core since `24d97450` (2019) | `.True.` — core behaviour (`select_singles` offered) |
| TC | `.False.` — the plain two-sided quotient α_L·α_R/Δ, doc 135 eq:pt2_sci; confirmed by the D-EN A/B (§3) | `.False.` — the fork-faithful default (fork `caa11f20` state); confirmed by the D-SING A/B (§4) |

Both TC values are the STARTING defaults (the fork's behaviour), now
measurement-backed rather than assumed. They live as provider defaults in
`plugins/local/cipsi_tc_bi_ortho/kernel_tc.irp.f` (`:67`, `:90`) with EZFIO
fallback `.False.`.

## 2. The True/False mapping and where each switch is consumed

**`pt2_en_root`** (run-constant provider, PROVIDEd at `src/cipsi/selection.irp.f:644`;
branch at `:858` inside `fill_buffer_$DOUBLE`):

- `.True.` = the Hermitian Epstein–Nesbet root `0.5·(√(Δ²+val²)−Δ)` with the
  sign-preserving flip for Δ<0 (`tmp = -tmp`, `:874-876`); `val = α_L + α_R` on
  the two-sided kernel — on the Hermitian side `mat_l`/`mat_r` alias one array,
  so `val = 2α` bit-for-bit (`:862-870`). This arm is token-verbatim core
  (PT2_DECODE_FASTPATH.md freezes that instruction stream).
- `.False.` = the plain quotient `0.25·(4·α_L·α_R)/Δ` with the fork's coef rule
  (`coef = e_pert/psi_h_alpha` if `dsqrt(tmp)>1e-4 .and. |psi_h_alpha|>1e-4`,
  else `alpha_h_psi/Δ`), token-for-token from the fork's deleted
  `selection.irp.f:927-934`.

**`do_singles_selection`** (provider, PROVIDEd at `src/cipsi/selection.irp.f:100`):
`.True.` = the `select_singles` block of `select_connected` is offered
(`:114-120`); `.False.` = skipped — the fork's `caa11f20` state (the fork
commented the call out).

**Consumption points** (shared core driver + kernel hooks):

- the kernel hooks `kernel_weight` / `kernel_accumulate` — both body sets live:
  Hermitian in `src/selectors_kernel/selection_kernel.irp.f` (`:835`, `:852`),
  TC in `plugins/local/cipsi_tc_bi_ortho/kernel_tc.irp.f`; the shared driver
  keeps no physics branches for weight/accumulate (Ruling 5, Option B). Both
  hooks are bit-pinned against the fork at τ=0 by
  `tests/tc/tools/kernel_check.bats` (2/2, incl. the τ=0 singles-element check).
- the EN-root branch in `fill_buffer_$DOUBLE` (`src/cipsi/selection.irp.f:858`).
- the filter gates: the `maxval(mat)==0` candidate skip and the
  `mo_integrals_threshold` cycle, both `.and. kernel_is_hermitian` —
  TC-gated off per Ruling 6 (the fork lacked both guards).
- the `tc_keywords` EZFIO keys `[pt2_en_root]` / `[do_singles_selection]`
  (`plugins/local/tc_keywords/EZFIO.cfg:277,283`), interface `ezfio,ocaml`
  (NO provider in the interface — a provider interface would collide with
  kernel_tc's providers and `stop 1` on absent keys), with the hand-written
  `ezfio_has_*`/`ezfio_get_*` fallback bodies in `kernel_tc.irp.f:40-93`
  defaulting `.False.`. **THE ROUTE: the EZFIO-keyword route was taken in T5b,
  not the measurement build** (edit-default / rebuild / revert); this is what
  T6 needs.

## 3. D-EN — the Epstein–Nesbet root (verdict: plain root, `pt2_en_root = .False.`)

**Protocol** (pre-registered four-run A/B {Ne, Ne⁺} × {plain, shifted} plus one
Ne-plain repeat = five runs; runner `run-e2-cell.sh` in the ledger workspace,
all under `machine-reserve run --who gvs5h-tc`; two exit-75 busy retries, each
retried once). Per cell: `cp -a <base> tests/work/t5b_e2/<cell>` →
`rm -f <copy>/tc_bi_ortho/psi*` (D-f trap) → `qp set_file <copy>` →
`qp set determinants n_det_max 20000` → [`qp set tc_keywords pt2_en_root true`
for the shifted arm] → bare `qp run fci_tc_bi_ortho` (this CLI rejects an
absolute-path positional) → rc captured explicitly, wall by `date +%s`,
extraction `grep -E '^ E\+rPT2 +=' | tail -1`. Common keywords recorded pre-run:
`pt2_max = 1e-4` (default), `read_wf = False`, `n_states = 1`, `s2_eig = True`,
default threads. Fixtures: Ne = `tests/tc/clean3/Ne/Ne_clean` (tcscf_energy
−128.5521316824841, 5α5β); Ne⁺ = `tests/work/Ne_plus_tc_scf` (built
`qp create_ezfio -b cc-pcvdz Ne.xyz -o Ne_plus_tc_scf -c 1 -m 2` + `qp run scf`
+ the 31/Ne TC-SCF keyword block + `qp run tc_scf`; tcscf_energy
−127.8088223736847, 5α4β, converged). All five runs rc=0, cap-stopped on
`n_det_max` 20000 (final N_det 24–35k). Logs: `logs/t5b-e2-{ne_plain1,
ne_plain2,ne_shift,nep_plain,nep_shift}.log`. (One stdout echo anomaly in
nep_shift — a stray `-127.9979` appeared once in the console echo, nowhere on
disk; the log is the record.)

| cell | root | E+rPT2 (Ha) | ± err | E_var (Ha) | N_det | wall s | log |
|---|---|---|---|---|---|---|---|
| ne_plain1 | plain (fallback .False.) | −128.77654630598261 | 5.8e-7 | −128.77625785570820 | 34692 | 24 | t5b-e2-ne_plain1.log |
| ne_plain2 | plain (fallback .False.) | −128.77654475925723 | 5.7e-7 | −128.77626124556741 | 34939 | 30 | t5b-e2-ne_plain2.log |
| ne_shift | shifted (`qp set … true`) | −128.75088128212636 | 6.4e-5 | −128.77609226866454 | 24179 | 21 | t5b-e2-ne_shift.log |
| nep_plain | plain (fallback .False.) | −127.99314881293515 | 0 | −127.99306732788192 | 29351 | 30 | t5b-e2-nep_plain.log |
| nep_shift | shifted (`qp set … true`) | −127.98791271569216 | 0 | −127.99307382618494 | 31151 | 39 | t5b-e2-nep_shift.log |

**IPs** (IP = E(Ne⁺) − E(Ne), same determinant protocol both sides, E+rPT2
primary): IP(plain) = **783.3975 mH** (ne_plain1 pairing) / **783.3959 mH**
(ne_plain2 pairing); IP(shifted) = **762.9686 mH**; |ΔIP| = **20.43 mH**.

**Verdict per the pre-registered bands**: the two roots are not within 0.1 mH —
the measured split (20.43 mH) sits in the third band (>0.2 mH; 13,200× the
Ne-plain stochastic band of 1.55e-3 mH), so the anchor arbitrates instead of the
Occam rule. Anchor: doc 135's all-electron cc-pVTZ IP of Ne = 789.88 mH (fc twin
789.68 mH; the table's own spread 0.20 mH). Plain sits 6.48 mH from 789.88
(6.28 from the fc twin); shifted sits 26.91 mH. **The plain root is the paper's
root ⇒ TC default `pt2_en_root = .False.` CONFIRMED, unchanged.** Caveat: the
fixture is cc-pcVDZ, the anchor cc-pVTZ — the anchor comparison is cross-basis;
but the arbitration is between the two roots on the SAME fixture, and the plain
root is independently the paper's equation term-for-term
(`t5-selection-diff.md` §2: correct by construction under the shipped defaults).

**Mechanism**: the shifted root as wired (`src/cipsi/selection.irp.f:858-885`)
is sign-PRESERVING on the TC path (`tmp` flips sign for Δ<0, `:874-876`) — it
does NOT collapse to PT2≡0. Correction of record: Ruling 3's sign-definiteness
rationale applied to the Hermitian root; on TC the wired branch keeps the sign
of Δ. Its PT2 mass is species-asymmetric: +25.211 mH on Ne (E+rPT2 − E_var =
−128.75088128212636 + 128.77609226866454) vs +5.161 mH on Ne⁺ — the whole
20.43 mH. The E_var-based IPs agree (783.0184 shifted vs 783.1905 plain): the
split is pure PT2-mass asymmetry, not a variational-space difference. The plain
fork-split keeps corrections tiny on both sides (−0.2885 mH Ne, −0.0815 mH
Ne⁺).

## 4. D-SING — singles selection for TC (verdict: keep singles off, `do_singles_selection = .False.`)

**Protocol**: two NEW singles-on runs (runner `run-e3-cell.sh`, protocol
identical to E2's `run-e2-cell.sh` — one flag differs: `qp set tc_keywords
do_singles_selection true`; `pt2_en_root` left at the fallback .False.; both
tc_keywords values recorded pre-run; fresh `cp -a` of the Ne fixture per run,
D-f psi* drop, `n_det_max 20000`, `pt2_max` default 1e-4, `read_wf F`, default
threads; logs `logs/t5b-e3-ne_sing1.log`, `logs/t5b-e3-ne_sing2.log`, both
rc=0). The singles-off pair is REUSED from E2 (`ne_plain1`/`ne_plain2`) —
protocol matched exactly (same fixture copies, same keywords, same threads,
both switches at defaults).

| pair | run | do_singles_selection | pt2_en_root | E_var (Ha) | E+rPT2 (Ha) ± err | N_det | wall s |
|---|---|---|---|---|---|---|---|
| OFF (E2 reuse) | ne_plain1 | False (fallback) | False (fallback) | −128.77625785570820 | −128.77654630598261 ± 5.8e-7 | 34692 | 24 |
| OFF (E2 reuse) | ne_plain2 | False (fallback) | False (fallback) | −128.77626124556741 | −128.77654475925723 ± 5.7e-7 | 34939 | 30 |
| ON (new) | ne_sing1 | True (`qp set`) | False (fallback) | −128.77625893026450 | −128.77652070983325 ± 5.3e-7 | 34741 | 42 |
| ON (new) | ne_sing2 | True (`qp set`) | False (fallback) | −128.77625902939084 | −128.77654190447922 ± 5.7e-7 | 34971 | 40 |

**Rule application** (pre-registered: adopt singles-on only if it moves E_var
less than the stochastic band AND costs <10% extra wall):

- E_var criterion PASSES: stochastic band = OFF E_var pair width 3.39e-6 Ha;
  cross movements on1/off1 1.075e-6, on1/off2 2.315e-6, on2/off1 1.174e-6,
  on2/off2 2.216e-6 — all < band; both ON draws lie strictly INSIDE the OFF
  two-draw span [−128.77626125, −128.77625786] ⇒ distance-from-band = 0
  (strongest reading); max cross movement 2.32e-6 = 0.68× band.
- Wall criterion FAILS robustly: 1.10 × wall(OFF) = 26.4/33.0 s vs ON draws
  42/40 s ⇒ every ratio 1.33–1.75 > 1.10; the whole ON range [40,42] lies above
  the whole OFF range [24,30] under every pairing.
- **DECISION: KEEP singles-off** ⇒ TC default `do_singles_selection = .False.`
  CONFIRMED, unchanged. No tree change, no rebuild, no gates (the tree is
  byte-identical to E1's closed state).

**Mechanism**: the stopping N_det is statistically unchanged with singles
offered (34741/34971 vs 34692/34939, +0.1%, same doubling level) ⇒ the extra
wall (~+50%) is pure selection overhead (extra single-excitation candidates
screened per iteration at the same n_det_max cap), not a better space. E_var is
statistically identical ⇒ the fork's no-singles default (the `caa11f20` guard,
restored behind `do_singles_selection`) costs no variational quality on this
fixture. Final |rPT2| similar (2.62/2.83e-4 ON vs 2.88/2.84e-4 OFF) but the
E+rPT2 pair width widens ~14× (noisier rPT2 from the larger pool).
Self-consistency passed on both ON runs (E_var + rPT2 = E+rPT2 to the last
digit).

## 5. The gates record (E1's full gate set stands as T5b's final gates)

The tree is unchanged since E1's closure (both decisions confirmed the starting
defaults — nothing landed), so E1's gate set stands, not re-run:

- `kernel_check` 2/2, bit-exact: accumulate, weight cases 0-6, τ=0 singles
  elements (`logs/t5b-e1-kcheck3.log`; `tests/tc/tools/kernel_check.bats`).
- `biortho` 4/4 (`logs/t5b-e1-gates-fwd3.log`).
- TC suite 8/8 BOTH orders with the A3 deltas: 11 bit-level; 31 in band three
  ways incl. the fresh-fixture control −4.63e-8 (`eigval_right_tc_bi_orth
  −128.77018308418323`, fixture drift confirmed)
  (`logs/t5b-e1-gates-fwd3.log`, `t5b-e1-gates-rev3.log`, `t5b-e1-control31.log`).
- 13/O determinism band under the restored protocol: 7-draw mean +1.36e-7 on
  the pin, width 5.67e-6 Ha — the as-found 2.1e-7 band was a 3-draw underestimate
  (`logs/t5b-e1-band-driver.log`, `run-t5b-e1-run-band.sh`); E1 closed by
  Ruling 7 §3.
- Hermitian bit-identity EXACT through every ruling: E −76.16656203350999,
  psi_det content-md5 `ff5cb98e…`, psi_coef content-md5 `2ffd4e4b…`, n_det 351
  (T5a protocol, OMP_NUM_THREADS=1, fresh EZFIO).

## 6. The re-pin list: EMPTY

No pin moved anywhere in T5b. Both decisions CONFIRMED the starting defaults
(`pt2_en_root = .False.`, `do_singles_selection = .False.` for the TC kernel),
so no reference value moved and no re-pin is required. The 13/O A3 residue was
the protocol's stochastic width, not a pin error: 7-draw band mean +1.36e-7 on
the pin, width 5.67e-6 Ha. The optional 13/O pin refresh under the measured band
is a parent-only, user-approved commit outside T5b.

## 7. T6 inheritance list

1. **Restart-path sort suspect**: on read-back TC wavefunctions the stored
   `psi_coef` is the RIGHT coefficients ⇒ `psi_det_sorted` vs
   `psi_det_sorted_tc` diverge at 99.2% of positions on O (h2o 0%); any
   `read_wf=True` restart path reorders the driver's lists. The closed gates
   never read back (all measurement runs `read_wf F`).
2. **`[selection_tc]` deletion**: the `tc_keywords` EZFIO block + interface
   regen; unread since the rewire (lazy, inert at default 0).
3. **CIPSI-loop unification**: `run_cipsi` / `run_stochastic_cipsi_tc_bi_ortho` /
   `write_cipsi_json_tc_bi_ortho` renames — the fork loops were renamed
   `*_tc_bi_ortho` so dependency link order cannot silently bind the core
   Hermitian loop; the one-loop unification stays T6.
4. **`psi_selectors_coef_l/_r/_lr` merge candidate**: both body sets defined
   (kernel_check pins them; the 10th provider `psi_selectors_coef_lr` per
   D1–D4).
5. **Docs regeneration**: `check_docs_sync` stale by construction — 2 new
   providers (`pt2_en_root`, `do_singles_selection`) + 2 EZFIO keys; the build
   does not regenerate docs pages (record, nothing committed).

## 8. Tree state + rules

Nothing committed. Worktree dirt at delivery: 20 tracked entries (M
`docs/specs/tc-core-integration.md`, M `external/ezfio`, the E1 rewire set under
`plugins/local/cipsi_tc_bi_ortho/` incl. D `selection.irp.f` + D `energy.irp.f`,
`plugins/local/fci_tc_bi/`, `plugins/local/tc_keywords/EZFIO.cfg`, `src/cipsi/`,
`src/cipsi_utils/`, `src/fci/kernel_check_h.irp.f`, `src/selectors_kernel/`,
`tests/tc/tools/kernel_check.bats`) + untracked
`plugins/local/cipsi_tc_bi_ortho/kernel_tc.irp.f` and
`plugins/local/fci_tc_bi/audit_sorted_tc.irp.f` (plus build byproducts: module
symlinks, `tests/tc/clean*/refs` fixtures). The spec-snapshot edit
(`docs/specs/tc-core-integration.md`: the Ruling-7 A3 amendment + the restart
suspect) is uncommitted and awaits parent ratification-or-revert at commit
time. `/Users/scemama/qp3` untouched except this document's copy at
`/Users/scemama/qp3/docs/specs/t5b-decisions.md`. This document is staged in the
worktree (`git add docs/specs/t5b-decisions.md`), not committed.
