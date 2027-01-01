# T5 — semantic diff: `cipsi_tc_bi_ortho/selection.irp.f` vs `cipsi/selection.irp.f`

Worktree `/Users/scemama/OpenCode/tmp/qp3-tc-core`, branch `tc/core-integration`,
HEAD `709ffd79`. Core file **1757** lines (`src/cipsi/selection.irp.f`), plugin file
**1096** (`plugins/local/cipsi_tc_bi_ortho/selection.irp.f`). Every line number below
was read out of the two files at that commit; every commit id comes from
`git log --follow`/`-S` on the **core** file.

Anchor that makes the whole diff decidable: the plugin's selection file last moved
*algorithmically* at `a38bf009` (2024-05-08). The **twelve** core commits that
touched `src/cipsi/selection.irp.f` after that date — `bce68e74`/`70ad9f31`
(2025-02-13) through `f8277ff5`/`7c8d25c7` (2026-12-04) — are **drift the fork never
received**, except the two already ported (`a7ad6d74`, `709ffd79`). `cipsi_tc_bi_ortho` does not NEED `cipsi` (`plugins/local/cipsi_tc_bi_ortho/NEED`);
it is a *replacement* module in the TC closure only (`fci_tc_bi` NEEDs it), which
is why it may legally redefine `get_phase_bi`, `splash_pq`, `spot_isinwf`, etc.

## 1. Semantic diff

Structural, not linewise. Raw `diff -u` gives +468/−1129 lines, inflated by the
re-indented `fill_buffer` body; whitespace-insensitive and comment-stripped the real
count is **1055 changed code lines**: 554 the three `get_d*` routines, 212 inside
`fill_buffer`, 78 `past_d1/past_d2` inlining, ~200 the rest of
`select_singles_and_doubles`/`splash_pq`/`spot_isinwf`, ~11 cosmetic-only.

**Sizes.** (a) TC physics: **6 items, ~90 lines** in the pair of files — but the
physics actually straddles the file boundary: core keeps `get_d2`/`get_d1`/`get_d0`
inline (`src/cipsi/selection.irp.f:1122-1675`, 554 lines) while the plugin moved them
to `get_d.irp.f` (1933 lines, mostly dead: `get_d2` ends `print*`+`stop` at :238-239,
`get_d1` at :443, `get_d0` at :813, `get_pm1`/`get_pm2` fully commented out) plus six
`get_d{0,1,2}_{good,transp}.irp.f` — **3564 lines** total, of which the live kernel is
`get_d2_new`:3, `get_d1_new`:3, `get_d0_new`:3 and their `_transp` twins.
(b) Drift: **9 items, ~82 lines** in the file, plus **812 lines** in two files the
plugin lacks entirely (`selection_singles`, `selection_old`).
(c) Cosmetic: **~120 lines** — 12 `BEGIN_DOC` lines (`b16ac4b3`), `enddo`↔`end do`
(~50 sites), `use` order, declaration alignment, `end`↔`end subroutine <name>`, and
the `minilist` copy loop (row 16, an alias).

| # | difference | class | core file:line | fork file:line | git commit (drift) |
|---|---|---|---|---|---|
| 1 | `BEGIN_TEMPLATE … SUBST [DOUBLE,…IS_DOUBLE]` (instantiates **both** `fill_buffer_single` and `fill_buffer_double`) vs a bare `fill_buffer_double` | b | 585-998 (SUBST 993) | 745-1008 | `0618372b` (2024-03-12) commented out the `select_singles` call in the fork; the singles body was never ported |
| 2 | `selection_singles.irp.f` (432 l.) and `selection_old.irp.f` (380 l.) exist in core, are absent from the plugin | b | 114 (`call select_singles`) | 95-98 (commented) | `caa11f20` (2023-06-10), `f8167731` (2024-03-12) |
| 3 | `selection_neighbourhood_mod` PT2 cache (`nh_lookup`/`nh_fill`/`nh_store`, forced off) + `use selection_neighbourhood_mod` | b | 241, 358, `src/cipsi/selection.irp.f` head | — | `0b5558d6` (2026-11-27) |
| 4 | `monoBdo = monoBdo_save` **before** `if (.not.found) cycle` (subset-partition determinism) | b | 392-394 | 358-360 | `08ce0a2c` (2026-11-11) |
| 5 | `int(x,4)` on the four bit indices of `get_phase_bi` | b | 139,142,145,148 | 123,126,129,132 | `f8277ff5` (2026-12-03), `7c8d25c7` (2026-12-04) |
| 6 | `past_d1`/`past_d2` inlined into `splash_pq` | b | 1090-1116 | 733, 737, 1013-1059 | `acc0b97f` (2024-06-13) |
| 7 | `hij_cache(mo_num,mo_num)` threaded through `splash_pq`→`get_d0` (+`dgemm` Cholesky path) | b | 211, 364, 566, 582, 1088, 1584 | — | `7ecc086c` (2024-06-12), `d77f48b6` (2024-10-18), `bce68e74` (2025-02-13), `70ad9f31` (2025-02-13) |
| 8 | `i8sort_noidx_big` on `integer(size_t)` — the fork's int32 sort on a 64-bit array was a CRASH; and `build_fock_tmp` now calls the core routine instead of a rename-only copy | b, **both already fixed in the fork** | 305; 88 | 279 (+comment 277-278); 88 | `a7ad6d74` (2026-12-17); `709ffd79` (2026-12-18) |
| 9 | two-sided numerator: `mat_l`, `mat_r` allocated/filled/passed alongside `mat` | a | 211 (`mat`, `hij_cache`), 818 | 217, 364-366, 534, 541, 754-755, 925-926 | — |
| 10 | `diag_htilde_mu_mat_fock_bi_ortho(N_int,det,…,hii)` in place of `diag_H_mat_elem_fock*` | a | 800-807 | 922 | — |
| 11 | `e_pert = 0.25*val/delta_E` with `val = 4·ψ_h_α·α_h_ψ` in place of the Hermitian Epstein–Nesbet root `0.5*(sqrt(Δ²+(2α)²)−Δ)` | a | 821-828 | 927-929 | **not drift**: the root is in core since `24d97450` (2019) and was already there in `b258a2f1` (2023-02-07), the fork's own base — so the fork *replaced* it deliberately |
| 12 | the `do_diag` 2×2-block `DSYEV` re-diagonalisation for `N_states>1` is **absent**; `eigvalues/work/iwork/do_diag` are declared and never used | a | 837-871 | 769, 775-777, 906 | `ef086467` (2026-11-26) / issue #433 is core-only; its TC analogue was never written |
| 13 | `selection_tc` sign filter (`+1` keep positive Ẽ⁽²⁾, `−1` keep negative) | a | — | 936-944 | fork `c6b50d5f` (2023-08-07); keyword `tc_keywords/EZFIO.cfg:109`, default 0 = faithful |
| 14 | `transpose_two_e_int` 6-way dispatch `get_d*_new` vs `get_d*_transp` | a | — | 711-729 | fork `18fd70f1` (2024-05-07); default `False` |
| 15 | data sources `psi_det_sorted*`→`psi_det_sorted_tc*`, `psi_selectors_coef_transp`→`…_tc`, `psi_det_sorted_order`→`psi_det_sorted_tc_order` | a | 268, 278, 314-320, 409-431, 450-460, 521, 525, 1024, 1082 | 199, 236-260, 388-437, 449-460, 487-499, 648, 710 | — |
| 16 | `minilist`/`fullminilist` from `psi_selectors` instead of `psi_det_sorted`; `BEGIN_DOC` blocks | c (alias + docs) | 521, 525; 20 markers | 487-499; 8 markers | `fci_tc_bi/selectors.irp.f:36-39` copies `psi_selectors(:,:,i)=psi_det_sorted_tc(:,:,i)` and `:21` sets `N_det_selectors = N_det`, so the arrays are element-wise identical — same numbers, 4× slower loop; docs `b16ac4b3` |

**Dead weight the diff exposes (a defect, not a difference):** in the fork
`fock_diag_tmp` is allocated `(2,mo_num+1)` (:86), filled by a full `build_fock_tmp`
per generator (:88), passed down two levels (:100, :541, :757) and **never read** —
`diag_H_mat_elem_fock` is declared `external` at :782 and never called; `mat` (:364)
is read only inside commented lines (:821, :828). The dummy is declared `(mo_num)`
at :163/:757 against an actual `(2,mo_num+1)` — the rank trap
`src/cipsi/PT2_DECODE_FASTPATH.md` warns about, harmless only because unread.

## 2. The denominator question

### Sources, verbatim from the local RAG (`chunks_fts_content`, `c0`=doc_id, `c1`=position)

Doc **135** (2023, JCP, bi-orthonormal + three-body factor), pos **40**, label
`eq:pt2_sci` — the selection criterion:

```
\tilde{E}^{(2)}_\rmi = \frac{\elemm{\Chi^{(0)}}{\htc}{\Phi_\rmi} \elemm{\Chi_\rmi}{\htc}{\Phi^{(0)}} }{\tilde{E}^{(0)} - \epsilon_\rmi},
 where \epsilon_\rmi = \elemm{\Chi_\rmi}{\htc}{\Phi_\rmi}.
```

Doc **135**, pos **37**, label `eq:def_pt2` — same equation from the derivation:

```
\tilde{E}^{(2)}_i & = \frac{\elemm{\Chi_0}{\vtc}{\Phi_i} \elemm{\Chi_i}{\vtc}{\Phi^{(0)}} }{\tilde{E}^{(0)} - \epsilon_i}.
```

Doc **135** pos **39** names the zeroth-order Hamiltonian: *"using an ac EN
zeroth-order Hamiltonian"* (`ac` is a stray macro); pos **43** truncates: *"we
neglect all contributions from the three-electron operator in Eqs. [ref] and [ref]"*
— the Ẽ⁽²⁾ equations, hence ε_i.

Doc **132** (2022, orthonormal vs bi-orthonormal), pos **17**, label `eq:def_pt2`:

```
\tilde{E}^{(2)}_i & = \frac{\elemm{\chi_0^{(0)}}{\vtc}{\phi_i} \elemm{\chi_i}{\vtc}{\Phi^{(0)}} }{\tilde{E}^{(0)} - \epsilon_i}.
```

Doc **132** pos **15** defines ε: `\htcz \ket{\Phi_i^{(0)}} = \tilde{\epsilon}_i^{(0)} \ket{\Phi_i^{(0)}}`
and `(\htcz)^\dagger \ket{\chi_i^{(0)}} = \tilde{\epsilon}_i^{(0)} \ket{\chi_i^{(0)}}` —
ε_i is the **zeroth-order (Epstein–Nesbet) diagonal of H_tc**, shared by both
eigenvectors. Doc **132** pos **18** repeats the ordering remark: *"The first-order
coefficient … is computed using \elemm{\chi_i}{\vtc}{\Phi^{(0)}}, implying therefore the
use of the left-function \chi_i."*

Both papers prescribe **denominator = Ẽ⁽⁰⁾ − ⟨χ_i|H_tc|Φ_i⟩**, the *first* numerator
factor's bra being the zeroth-order **left** function and the *second*'s the
**candidate's left** function.

### The code, re-verified line by line

- `plugins/local/cipsi_tc_bi_ortho/selection.irp.f:805`
  `E_shift = psi_det_Hii(i_generator) - psi_configuration_Hii(j)`, reached only under
  `if (h0_type == 'CFG')` (`:803`). `psi_det_Hii` is core `determinants.irp.f:1058`
  (`= diag_H_mat_elem(psi_det(1,1,i),N_int)`, `:1068`) — the **Hermitian** diagonal of
  the bare H; `psi_configuration_Hii` (`src/csf/configurations.irp.f:419`) is
  *"the minimum H_ii"* over a configuration's determinants (`:429-432`). `E_shift` is
  thus doubly Hermitian and is in **neither** paper.
- `:922` `call diag_htilde_mu_mat_fock_bi_ortho(N_int, det, hmono, htwoe, hthree, hii)`
  — the **TC** diagonal of the candidate; definition
  `slater_tc/slater_tc_opt_diag.irp.f:46`, which rebuilds the determinant from
  `ref_bitmask` with `ac_tc_operator`/`a_tc_operator`. Its `BEGIN_DOC` says ⟨i|H|i⟩ —
  a doc slip, the body is H_tc. *(The hand-off said 923; the call is **922**,
  `delta_E` **924**.)*
- `:924` `delta_E = E0(istate) - Hii + E_shift`, and `E0` is `pt2_E0_denominator`
  (`cipsi_utils/selection_omp.irp.f:367`), which the plugin *overrides*
  unconditionally at `plugins/local/cipsi_tc_bi_ortho/energy.irp.f:9-16`:
  `pt2_E0_denominator = eigval_right_tc_bi_orth` — Ẽ⁽⁰⁾, the TC right eigenvalue.
  `h0_type` never reaches it; here it drives only `E_shift` and the `weight_selection`
  branches.

**Trap, stated explicitly.** `Hii` is *declared* at `:770`
(`double precision :: delta_E, val, Hii, w, tmp, alpha_h_psi`) and `hii` is *passed*
at `:922`. Fortran is case-insensitive: **one variable**, an `intent(out)` of that
call and assigned **nowhere else** (`grep -n "Hii\|hii"` returns exactly :770, :922,
:924). Reading `Hii` alone, or grepping only the upper-case spelling, makes it look
like an uninitialised Hermitian leftover. It is not: the denominator **does** use the
TC bi-orthogonal diagonal. The mirror-image error is available for `fock_diag_tmp` —
Hermitian, but dead (§1).

### Verdict

**(i) correct by construction** for the leading term; **(ii)** reachable only by an
explicit non-default keyword; **(iii) no.** With the shipped defaults (`h0_type = EN`,
`perturbation/EZFIO.cfg:55-59`; `three_body_h_tc = False`,
`tc_keywords/EZFIO.cfg:13-17`) the code computes `Δ = Ẽ⁽⁰⁾ − ⟨χ_i|H_tc|Φ_i⟩` and
`e_pert = ψ_h_α · α_h_ψ / Δ` — `eq:pt2_sci` term for term, including the paper's
truncation of the three-electron operator in ε_i (`hthree` is then zero). `E_shift`
sits inside `if (h0_type == 'CFG')`: zero unless a user sets the keyword, and when
set the denominator gains a Hermitian det-minus-configuration shift that neither
paper contains — **(ii) an approximation**, not an error, and *opt-in*.

**What would settle the shift**, since the sources do not: a one-case A/B with
`E_shift` forced to 0 vs `h0_type='CFG'`, arbitrated by doc 135 `tab:ip` (pos **53**)
— the **all-electron cc-pVTZ IP of Ne, 789.88 mH** (TC-SCI@BiO; the fc value of the
same row is 789.68 mH, so the table's own fc/all-e spread here is 0.20 mH). Protocol:
two fresh EZFIOs (Ne, Ne⁺), cc-pVTZ, BiO orbitals, `s2_eig` as in the paper,
`three_body_h_tc False`, once `h0_type=EN` and once `CFG`, extrapolating Ẽ⁽⁰⁾ vs Ẽ⁽²⁾.
**Pre-registered rule:** |IP(EN) − IP(CFG)| < 0.1 mH ⇒ the table cannot arbitrate and
the CFG branch should be dropped from the TC path (the paper's equation wins by
Occam); above 0.2 mH ⇒ the setting reproducing 789.88 mH is the paper's.

## 3. Numerator / denominator consistency

Naming from `fci_tc_bi/selectors.irp.f:36-65`:
`psi_selectors_coef_transp_tc(k,1,i) = psi_l_coef_sorted_bi_ortho(i,k)` (paper's
`d_i`) and `(k,2,i) = psi_r_coef_sorted_bi_ortho(i,k)` (paper's `c_i`). From
`mo_bi_ortho_tc_two_e(k,l,i,j) = <k l|V|i j>` with *k,l left MOs, i,j right MOs*
(`bi_ort_ints/total_twoe_pot.irp.f:173-177`):

| quantity | built as | identifies as | paper factor |
|---|---|---|---|
| `mat_l(k,puti,putj)` | `coefs(k,1)·hij`, `hij = mo_bi_ortho_tc_two_e(h1,h2,p1,p2) − (h1,h2,p2,p1)` (`get_d2_good.irp.f:73-76`) | Σ_i d_i ⟨χ_i\|H_tc\|Φ_α⟩ = **⟨χ⁽⁰⁾\|H_tc\|Φ_α⟩** | first ✔ |
| `mat_r(k,puti,putj)` | `coefs(k,2)·hji`, `hji = mo_bi_ortho_tc_two_e(p1,p2,h1,h2) − (p2,p1,h1,h2)` | Σ_j c_j ⟨χ_α\|H_tc\|Φ_j⟩ = **⟨χ_α\|H_tc\|Φ⁽⁰⁾⟩** | second ✔ |
| `delta_E` | `E0 − Hii + E_shift`, `Hii` = `diag_htilde_mu_mat_fock_bi_ortho` | **Ẽ⁽⁰⁾ − ⟨χ_i\|H_tc\|Φ_i⟩** (+ Hermitian shift off by default) | denominator ✔ |

The left/right pairing is the non-obvious half and it is right: `d_i` is contracted
with the element whose *bra* slots are the hole orbitals (left-MO slots 1,2), `c_i`
with the element whose *bra* slots are the particles — the candidate's left function
in the bra, precisely `⟨χ_i|H_tc|Φ⁽⁰⁾⟩` and not its transpose. The `val=4·ψ_h_α·α_h_ψ`
/ `0.25·val` factor is a leftover of the Hermitian `val = 2α`; it cancels.

**Consistency verdict: the three quantities are mutually consistent with
`eq:pt2_sci`**; no Hermitian/TC mixing survives under the defaults. Two narrow
caveats: (a) `E_shift` puts Hermitian `psi_det_Hii`/`psi_configuration_Hii` into the
denominator when `h0_type='CFG'`, and is then reused, likewise Hermitian, in the
`weight_selection` branches `:965, :972, :980, :990`; (b) the `do_diag` multi-state
re-diagonalisation (§1 row 12) is absent, so for `N_states>1` each state is scored
independently with its own Ẽ⁽²⁾ — a state-decoupled variant the paper never writes
down.

## 4. Proposed unification design (no code)

**What the core algorithm must expose** — four hooks, and nothing else is TC-specific:

1. `kernel_elem_l(bra, ket, val)` — the left-bra matrix element: `i_h_j` /
   `htilde_mu_mat_bi_ortho_tot(bra, ket, …)`.
2. `kernel_elem_r(bra, ket, val)` — its transposed twin, so the second numerator is
   never a hand-written transpose: the same `i_h_j` / `htilde_mu_mat_bi_ortho_tot(ket, bra, …)`.
3. `kernel_diag(det, val)` — the zeroth-order diagonal ε: `diag_H_mat_elem_fock(det, det, fock_diag_tmp)`
   / `diag_htilde_mu_mat_fock_bi_ortho`.
4. `kernel_coefs` — the "metric", whose only job is to decide which coefficient
   multiplies which element, so the honest minimum is **two** coefficient arrays
   `psi_selectors_coef_l`/`_r` (Hermitian: both are `psi_selectors_coef`, same
   pointer). Plus `kernel_e0` (`pt2_e0_denominator` / `eigval_right_tc_bi_orth`) and a
   logical `kernel_is_biorthogonal` for the two gates below.

**What the TC module supplies:** the integrals (`bi_ort_ints`, `slater_tc`), the
`get_d*_new`/`_transp` kernels and the `transpose_two_e_int` dispatch, `psi_l/psi_r`
bookkeeping, the three-body terms and TC grids, `selection_tc`, the TC-SCF and the
bi-orthogonal Davidson — i.e. everything that needs `mo_l_coef ≠ mo_r_coef`, and
that stays plugin-side. **No new linear algebra**: the bi-orthogonal eigensolver is
already in core from T3a (`diag_nonsym_bi`, `src/utils/linear_algebra.irp.f`;
`bi_ortho_*`, `src/utils/biortho.irp.f`).

**How core `selection.irp.f` would consume them:** keep one `fill_buffer_$DOUBLE`
body; `mat_l`/`mat_r` become arguments the Hermitian caller aliases to a single `mat`;
only two places branch — (i) the numerator, `val = 4·f_l·f_r` and
`e_pert = 0.25·val/Δ` under `kernel_is_biorthogonal`; (ii) the EN root,
`e_pert = 0.5·(tmp−Δ)` and the `do_diag` block strictly under
`.not.kernel_is_biorthogonal`. `Δ` becomes one line,
`Δ = kernel_e0(istate) − kernel_diag(det) [+ shift]`, where the whole §2 argument
collapses to three symbols.

**Test plan.** (1) **τ=0**: at zero Jastrow assert the *kernel*, not just the energy
— `|htilde_mu_mat_bi_ortho_tot(d1,d2) − i_h_j(d1,d2)| < 1e-12` on a sample of
interacting pairs and `|mat_l − mat_r| < 1e-12`; an energy-only τ=0 test (what T1
has) cannot see a wrong left/right side, a kernel test names it. (2) **Reference
invariance**: the 8 curated TC references inside T1b's measured determinism band
(forward 11 |d|≤3e-14, 31 Ne −3.83e-8; reverse 31 Ne −1.01e-7) with core consuming
the plugin's kernel — bit-identity, not a tolerance. (3) The **EN-denominator swap
A/B** of §2 (Ne IP all-e, 789.88 mH, 4 runs) as arbiter for `E_shift`.

**Size / risk.** Core: `fill_buffer_$DOUBLE` +15 lines under the gate, `splash_pq` +2
arguments (`mat_l`/`mat_r`), a new `src/selectors_kernel` module (~150 lines: NEED, README, four hooks,
two coefficient arrays) — **~200 lines**, nothing else in `src/cipsi/`. Plugin:
`selection.irp.f` (1096) deleted whole, the 3,564 lines of `get_d*.irp.f` pruned to
the live ~1,000. Net ≈ **−1,100 plugin / +200 core, ~35 routines**. Three
silent-change classes, none detectable by the 8 existing TC bats:
(1) the EN-root gate perturbing the *Hermitian* arithmetic — under `-Ofast` a
re-associated sum is a 1e-11-class row move, which is why `PT2_DECODE_FASTPATH.md`
freezes that instruction stream, so the gate must not reorder the existing
expression; (2) `psi_selectors` vs `psi_det_sorted` — an alias today only because
`fci_tc_bi/selectors.irp.f:21` pins `N_det_selectors = N_det`; enable a selector
threshold (`selectors_full/selectors.irp.f:26`) and the fork's copy silently reads
zeros; (3) enabling `do_diag` for TC would move every `N_states>1` number with no
reference to catch it — gate it explicitly **off**, with a comment saying why (the
2×2 block is symmetric; the bi-orthogonal analogue needs a non-symmetric eigensolve
of size `N_states+1`).

## 5. What I could not settle

- **Which diagonal** `diag_htilde_mu_mat_fock_bi_ortho` returns: ⟨χ_i|H_tc|Φ_i⟩ or
  its transpose. For one determinant they differ only if `Σ⟨ij|w|ij⟩ ≠ Σ⟨ji|w|ji⟩`
  over the same occupied set — possible for the TC integrals. Settling it needs
  `ac_tc_operator`'s 2e slot ordering (`plugins/local/slater_tc/`), which I did not
  read to the end; a 3-line check does instead — compare it with
  `htilde_mu_mat_bi_ortho_tot(d,d)` and with the `_transp` twin.
- **Whether the paper's production runs used `h0_type='CFG'`.** Doc 135 pos 42 says
  CSFs are included automatically — the `s2_eig`/`csf` path, *independent* of
  `h0_type`; no paper names the keyword. With the default, `E_shift = 0` and the
  sub-question is moot: the likely reading, but an inference, not a citation.
- **The `0.25`/`4` factors' provenance** beyond "leftover of `val=2α`": they cancel
  in `e_pert` but are still used at `:928` to build `tmp` for the branch test
  `if(dsqrt(tmp) > 1.d-4 …)`, where they do *not* cancel — a threshold whose scale was
  never re-derived for the two-sided case.
- The plugin's `pt2.irp.f`/`pt2_stoch_routines.irp.f` are out of scope (T4 owns
  them); `src/cipsi_utils/pt2_omp.irp.f` with its OpenMP tasking is **shared, not
  forked** — the plugin does not NEED `cipsi`, so it inherits that file unchanged.
