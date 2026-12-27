# T5a — selection kernel interface (design only; no port, no number moves)
`qp3-tc-core` @ `d3b9a38f`; evidence `docs/specs/t5-selection-diff.md`. `src/cipsi/selection_kernel.irp.f`: the Hermitian
bodies are wired into the driver and the numbers are bit-identical (§4); the TC bodies and the `pt2_en_root` copy are T5b.
## 1 Where it lives
Module **`selectors_kernel`** / `selection_kernel.irp.f`: flat, no OO, subroutines + IRPF90 providers, one symbol per name. It must
be a module because T5b shares core `cipsi` with the TC closure (the plugin's 1096-line `selection.irp.f` goes) while that closure
needs another body set; the plugin already collides on one *provider* (`pt2_E0_denominator`: `cipsi/energy.irp.f:11` vs
`cipsi_tc_bi_ortho/energy.irp.f:9`), so only a `NEED`-chosen module boundary lets two bodies coexist. Today in `src/cipsi/` (budget:
one `.irp.f`, no generated page); T5b adds `src/selectors_kernel/{NEED,README.rst}` + the provider index. **D4/T6**: bodies move under
`src/tc_hamiltonian`, `kernel_*` forwards, signatures frozen.
## 2 Flag or explicit arguments — two axes, both answered
*Structure* (which H): **link-time `NEED`**, never a flag — not for speed, for linkability: the TC bodies call
`htilde_mu_mat_bi_ortho_tot` (`cipsi_tc_bi_ortho/get_d.irp.f:85`) and `diag_htilde_mu_mat_fock_bi_ortho`, absent from a core-only
closure, so an `if` still emits the unresolved reference. Precedent: `cipsi_utils/selection_omp.irp.f:367` calls `select_connected`
while `cipsi_utils/NEED` is `determinants utils`. 8 names, one body each, no duplicate symbol, no branch.
*Physics* (two run-constant booleans): **providers**, not arguments — arguments would thread them through
`select_singles_and_doubles`→`splash_pq`→`fill_buffer`→`get_d*` (9 signatures, 5 files), and IRPF90 has no default arguments,
generics or overloading, so a provider is its only "one name, two values", owned by the kernel module so no driver can forget it.
Hot path (`-Ofast`): unswitching needs the branch outside the loop, and the file already hand-hoists for that reason
(`selection.irp.f:622-625`), so the EN-root gate is hand-unswitched (§7).
## 3 Signatures (BEGIN_DOC'd in the skeleton)
    kernel_elem_l(bra, ket, val)          ! <chi_bra|H|Phi_ket>, left bra
    kernel_elem_r(bra, ket, val)          ! transposed twin
    kernel_diag(bra, ket, fock_diag_tmp, val)       ! eps_ket
    kernel_e0(N_states)                             ! provider
    psi_selectors_coef_l/_r(N_states,psi_selectors_size)     ! providers
    kernel_is_hermitian, pt2_en_root, do_singles_selection   ! logical, provider
`bra,ket :: integer(bit_kind) (N_int,2) in`; `val` out; `fock_diag_tmp` `(2,mo_num+1)`. `_r` keeps the second numerator from ever
being a hand-written transpose: TC body `htilde_mu_mat_bi_ortho_tot(ket, bra, N_int, val)` — the argument order is the hook;
Hermitian, both are `i_H_j`. ε_i keeps `bra` (the generator, degree≤2 reference of `diag_H_mat_elem_fock`), and the caller keeps the
`_exc` fast path behind `kernel_is_hermitian`, since it is the same value by another summation order — hence a structural *and* a
physics flag: §6 flips `pt2_en_root` alone, inside a biorthogonal run. Metric: `_l` = the paper's `d_i`, `_r` = `c_i`; TC `_l` =
`psi_selectors_coef_transp_tc(:,1,:)`, `_r` = slab 2 (`psi_r_coef_sorted_bi_ortho`, to be checked against `psi_selectors_coef`);
Hermitian, both = `psi_selectors_coef_transp`. Copies, not aliases (IRPF90 cannot name a slice), and lazy. Defaults
`.True./.True./.True.` in the kernel module's provider bodies keep Hermitian numbers intact; the TC kernel sets the first two
`.False.` (plain root, singles off). Not EZFIO keywords yet: one name cannot carry two closure-dependent defaults, and a keyword
would freeze a choice §6 has not made.
## 4 Call sites in `src/cipsi/selection.irp.f` (HEAD lines) and the proof
**Wired:** :621 `PROVIDE kernel_is_hermitian kernel_e0`; :800-807 doubles ε_i (`kernel_diag`); :817/856/875 `kernel_e0`;
:818-828 `psi_h_alpha=mat_l`/`alpha_h_psi=mat_r`, `val=psi_h_alpha+alpha_h_psi` (binds both to `mat`: :568, `select_singles`:63);
:891 `mat_r`; :1030/1090-1094 `psi_selectors_coef_l`; :1578/:1637/:1663 `kernel_elem_l`, replacing `i_h_j`.
**Frozen (T5b):** :112-115 `do_singles_selection .and.`; `+mat_r` in get_d0/1/2 (so `mat_r` is bound to `mat`, never
filled); :837-871 `do_diag … .and. kernel_is_hermitian`; the hand-unswitched `pt2_en_root` copy; `kernel_elem_r`.
Proof, one EZFIO (h2o/cc-pVDZ): `qp create_ezfio -b cc-pVDZ …; qp run scf; qp set determinants n_det_max 300; qp set perturbation
do_pt2 False; cp -a base.ezfio run.ezfio; OMP_NUM_THREADS=1 qp run fci` (one thread: the task merge is the only non-deterministic
step). Before/after: `results.cipsi` `states/{energy,pt2,rpt2,variance,s2,extrapolated_energy}` equal and bit-exact (`energy =
-76.16656203350999`), `history/*` equal except clocks/memory, determinant list `gzip -dc determinants/psi_det.gz | md5` =
`ff5cb98e3fc3e0c7839f63a59f7d972b`, `psi_coef.gz` = `2ffd4e4bfaf879b720a9e76438ba21f8`, `n_det = 351`. `qp_test -a` is unmeasurable
here (macOS `qp_reset`/BSD-`getopt`), hence this run; plus `05.biortho` 4/4 and the 3 TC bats.
## 5 Kernel-level τ=0 test
Energy-only τ=0 cannot see a swapped left/right (it is quadratic): on a fixed 10-determinant list assert `kernel_elem_l ==
kernel_elem_r` element-wise for the Hermitian kernel, and `|Σ_i l_i r_i − 1| < 1e-12` for the TC one at u≡0. Not `src/biortho`
(README pins "no EZFIO file, no keyword"; the kernel needs MO integrals): `tests/tc/tools/kernel_check.*` + a bats case.
## 6 EN-swap A/B
Ne/cc-pVTZ all-electron, doc 135 pos 53: IP 789.88 mH (fc twin 789.68 ⇒ 0.20 mH of table spread). Four runs, {Ne, Ne⁺} ×
{`h0_type=EN`, `CFG`}, `pt2_en_root=.False.` throughout; `h0_type` is a keyword, `pt2_en_root` is flipped by editing the TC kernel
body and rebuilding — a *measurement build* logged under `tests/tc/`, never committed. Pre-registered: < 0.1 mH ⇒ cannot
arbitrate, drop `E_shift` by Occam; > 0.2 mH ⇒ the setting giving 789.88 mH wins.
## 7 Line movement and risks
T5a: one file (~210 lines, 4 executable) + 15 net lines in `selection.irp.f` and 2 in `selection_singles.irp.f` (the
`fill_buffer_single` actual list). T5b: `fill_buffer` +~30 (two hand-unswitched `istate` loops), 4 signatures `+mat_r`
(splash_pq, get_d0/1/2), one allocation, 2 `cipsi_utils` call sites; plugin −1096 +~120 ⇒ ≈ −900. Risks, most likely first:
**(1)** the gate perturbing the `-Ofast` stream of the *Hermitian* path (`PT2_DECODE_FASTPATH.md` freezes it) — unswitched,
measured by §4; **(2)** `psi_selectors` vs `psi_det_sorted`, an alias only while `N_det_selectors = N_det`
(`fci_tc_bi/selectors.irp.f:21`) — a selector threshold makes the fork read zeros (our coef copies cut this to the determinant
list); **(3)** `do_diag` at `N_states > 1`, gated off for TC (symmetric 2×2 vs a non-symmetric biorthogonal analogue, no
reference to catch a move); **(4)** the spec's "alias `mat_l`/`mat_r` to one `mat`" is non-conforming Fortran (two `intent(inout)`
dummies) — the Hermitian body must leave `mat_r` untouched; **(5)** `fock_diag_tmp` is `(mo_num)` at `:180/:605` against a
`(2,mo_num+1)` actual.
