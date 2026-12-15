! ECP integrals: factored semi-analytic kernel (spec
! QP3/specs/qp3-ecp-integrals.md, task 2).
!
! This file is plain Fortran on purpose: no IRPF90 directive (no
! BEGIN_PROVIDER, BEGIN_DOC, PROVIDE), no I/O, no global state besides
! the G table. Every routine takes explicit dummy arguments, so the
! callers (IRPF90 files) own the providers and the grid.
!
! ==================== conventions ====================
!
! Y_lm: real, normalised (int dOmega |Y_lm|^2 = 1), no Condon-Shortley
! phase, cos(m phi) for m > 0 and sin(|m| phi) for m < 0. That is
! exactly the convention of the legacy ylm of pseudopot.f90
! (Y_1-1 = sqrt(3/4pi) y/r, Y_10 = sqrt(3/4pi) z/r,
!  Y_11 = sqrt(3/4pi) x/r, Y_2-2 = 1/2 sqrt(15/pi) xy/r^2, ...), so the
! G table is interchangeable with the legacy bigI and with the legacy
! golden fixtures.
!
!   G^{lm}_{lam mu p} = int dOmega u^p Y_lm(u) Y_{lam mu}(u)
!   u^p = ux^p1 uy^p2 uz^p3,  p_d >= 0,  k = |p| = p1+p2+p3
!
! G is symmetric in (l,m) <-> (lam,mu). It vanishes unless
!   l+lam+k even   and   |l-lam| <= k
! (parity, and the triangle rule of the degree-k polynomial u^p). Note
! that k <= l+lam is NOT required: u^p contains every Y_LM with L <= k
! of the parity of k, so the L that couples l and lam exists as soon as
! |l-lam| <= k. Example: G^{00}_{00 (2,0,0)} = 1/3.
!
! ==================== G is analytic, not quadrature ====================
!
! u^p Y_lm Y_lam mu is a polynomial of degree k+l+lam on the sphere, so
! G is obtained by expanding the product in monomials and integrating
! each monomial in closed form with
!
!   Omega_p = int dOmega u^p
!           = 4 pi (p1-1)!! (p2-1)!! (p3-1)!! / (k+1)!!
!           = 0 if any p_d is odd.
!
! The nine sign branches of this expansion are moved verbatim from the
! legacy bigI of pseudopot.f90 (with its helpers coef_pm and binom_gen),
! as the spec requires: they carry the historical validation, and they
! stay under the names ecp_bigI / ecp_bigA / ecp_coef_pm / ecp_binom_gen,
! all PRIVATE to this module. pseudopot.f90 still exists and is
! compiled until task 5, so the names must differ or the link would see
! two definitions of the same external symbol. The moved lines are
! verbatim, so a few of them exceed 80 columns: the module is compiled
! with -ffree-line-length-none, exactly like pseudopot.f90 itself.
!
! ==================== table layout ====================
!
! The table is sparse in (p, l, lam): only the triangle/parity blocks
! exist. Each existing block is stored DENSE over (m, mu), as one
! contiguous column-major (2l+1) x (2lam+1) rectangle, because that is
! what the assembly of task 5 needs: for one AO and one r, the
! contraction over (lam, mu) of a block with the vector
! V(lam,mu) = s_lam(2 alpha A' r) Y_lam mu(A'hat) is a dgemv producing
! the (l,m) row, and consecutive blocks of the same p give the sum over
! lam. Layout:
!
!   block ib holds  g_val(g_off(ib) + (m+l) + (2l+1)*(mu+lam))
!   blocks are grouped by p: g_pstart(ip-1)+1 .. g_pstart(ip) are the
!   blocks of p triple g_ptri(:,ip); within a p they are ordered by
!   (l, lam) so a lookup is a short scan.
!
! Full range would be np * nlm(lmax) * nlm(lammax) doubles; the
! triangle/parity rules keep roughly a 1/(2k+1) fraction of it.
!
! ==================== degree budget ====================
!
! The analytic route has no degree limit (0 <= k+l+lam is all it
! needs). The INDEPENDENT check of G is a Lebedev rule, and a rule of
! degree dG integrates u^p Y_lm Y_lam mu exactly only when
! dG >= k+l+lam; the tree's utils provider
! (angular_integration.irp.f) offers degree 21 = 170 points, the DFT
! default being degree 15. `ecp_build_g_table` therefore does not care
! about any grid; `ecp_check_g_lebedev` takes the rule degree as an
! argument, skips the entries above it, and reports the largest degree
! it actually reached. Nothing in the production path is refused or
! truncated because of the rule degree.
!
! ==================== the two s_lambda engines ====================
!
!   s_l(z) = i_l(z) e^{-z},   l = 0..12,   z >= 0
!
! (i)  series, used for 0 <= z <= 32:
!        i_l(z) = sum_{k>=0} z^(l+2k) / (2^k k! (2l+2k+1)!!)
!      all terms positive, no cancellation, term ratio
!      t_k/t_{k-1} = z^2/(2k(2l+2k+1)); the largest term is ~e^z/(2z),
!      so the series is overflow-free up to z ~ 700 (fp max 1e308).
! (ii) closed form, used for z > 32:
!        i_l(z) = e^z/(2z) A_l - (-1)^l e^{-z}/(2z) B_l
!        A_l = sum_{k=0}^{l} (-1)^k C(l,k) (2z)^-k
!        B_l = sum_{k=0}^{l}       C(l,k) (2z)^-k,  C(l,k)=(l+k)!/(k!(l-k)!)
!      which is exact (a finite sum), not asymptotic, so
!        s_l(z) = ( A_l + (-1)^(l+1) e^{-2z} B_l ) / (2z).
!      l=0 gives (1-e^-2z)/(2z), l=1 gives
!      (1+e^-2z)/(2z) - (1-e^-2z)/(2 z^2). The cancellation in A_l grows
!      like (2z)^-l/2, hence the switch at z = 32 well below it: at
!      z = 32, l = 12 the largest term of A_l is ~1.5 and A_l ~ 0.82.
!      e^{-2z} underflows to 0 for z > 354, where it is negligible
!      (its coefficient is a few units and s_l ~ 1/(2z)).
! The two engines are compared over their overlap by
! ecp_check_s_regimes.
!
! The two closed forms of the spec are
!   s_0(z) = (1-e^-2z)/(2z)                        (used as a check)
!   s_1(z) = (1+e^-2z)/(2z) - (1-e^-2z)/(2 z^2)    (see ecp_ref_s1)
! The spec writes the s_1 form as (1-e^-2z)/(2z) - (1+e^-2z)/2, which
! equals -z*s_1(z): amplitude and sign both wrong (z=1 gives -e^-2
! instead of +e^-2). Verified against i_1 = (z cosh z - sinh z)/z^2,
! against the exact closed form above and against bessel_mod; see
! ecp_check_s_spec_form.
!
! ==================== the default parameter set (task 3) ====================
!
! Fixed by criterion (A), a USER DECISION of 2026-12-15 that replaces the
! two formulas of the spec. The formulas
!
!   lambda_max = l_max(AO) + l_nl + 2,      l_loc = lambda_max + 1
!
! were falsified by the CuH fixture (Cu at the origin, H at 1.5 bohr,
! cc-pvdz_ecp_ccecp + ccecp, 49 AO, 7203 golden elements): with them the
! local matrix of CuH was 1.53e-6 relative away from a converged
! reference, five orders above the 1e-12 the defaults have to meet, and
! the binding element was (44,44), a Cu f AO (alpha 2.74) 1.5 bohr from
! the H centre. The reason is structural, not a bad constant: the
! lambda expansion of a Gaussian whose centre is displaced by A' about
! the ECP centre needs lambda >= 2 alpha |A'| R_C, and the old formula
! could not see the basis at all.
!
! The criterion, computed at startup from the data alone:
!
!   lambda_max = the smallest lambda such that
!       max over (AO i, primitive p, ECP centre C) of
!         exp(-alpha_p |A_i-C|^2) |s_lambda(2 alpha_p |A_i-C| R_C)|
!       <  ecp_def_tol_lambda = 1e-14
!   l_loc = lambda_max + l_max(AO)        the l content of Phi, unchanged
!   nr    = min(400, 100 + 10*l_loc)
!   R_C   = sqrt(45/zeta) per term, screen = 40   (unchanged, see below)
!
! s_lambda is evaluated at the first index the truncation drops (the
! last-term estimate of the tail), R_C is the box the radial rule
! integrates on, and the max runs over the PRIMITIVES of each AO. The
! criterion names no grid and no screen, so it is a property of the
! AO/ECP data, comparable between systems -- which is the whole point.
!
! The values it returns, measured on every system this project has
! (INFO ecp_lambda_max, ecp_l_loc, ecp_lambda_binding, ecp_tol_lambda):
!
!   system   AO  centres  lambda_max  l_loc  nr   binding triple
!   cu       44     1          1        4   140  every A' = 0
!   i        34     1          1        4   140  every A' = 0
!   h2o      25     0          0        2   120  no ECP centre
!   cuh      49     2         32       35   400  H 1s ao 45 alpha 4.374,
!                                                |A'-C(Cu)| 1.5, z 24.9,
!                                                alpha A'^2 9.84
!   cu4big  316     4         21       25   350  ao 161 alpha 0.464,
!                                                |A'-C| 5.669, z 14.1,
!                                                alpha A'^2 14.9
!
! "Every A' = 0" is why cu and i are unconstrained: an AO on its own ECP
! centre has A' = 0, s_lambda(0) = delta(lam,0), so lambda = 1 is exact
! for them and any larger value is bitwise identical -- those two
! fixtures cannot rank a lambda rule at all, and only CuH and cu4big can.
!
! Why alpha A'^2 does NOT rank the requirement (measured, and the reason
! the criterion is not written on it). cu4big's largest alpha A'^2 is
! 510-1790, against 6.16 for CuH's binding pair, and yet cu4big's matrix
! converges at L = 6 while CuH's did not converge at the old default: a
! large alpha A'^2 is a NARROW Gaussian far away, whose density at the
! centre -- exp(-alpha A'^2) -- is what kills the whole expansion, while
! CuH sits at alpha A'^2 = 6.16-11.6, where that factor is still 1e-3 to
! 1e-5 and only the lambda sum can resolve it. Any ranking on alpha A'^2
! alone ranks the two systems backwards. The criterion keeps both
! factors, exp(-alpha A'^2) AND s_lambda(2 alpha A' R_C).
!
! It is also the reason the criterion's binding pair is NOT the one the
! old defaults failed on: it is an H 1s primitive (AO 45, primitive 6,
! alpha 4.374) seen from the Cu centre, 1.5 bohr away, not the Cu f AO
! (alpha 2.74) seen from the H centre. Both are in the same regime; the
! criterion takes the larger of the two, and the values above are the
! ones the program prints, not an estimate.
!
! The cap, ecp_def_lam_cap = 40, and the rule that goes with it: if the
! criterion wants a lambda above the cap the kernel STOPS with an
! explicit message (error stop in ecp_default_params, and a FAIL line in
! the check program). It never truncates silently. 40 is four times what
! the widest measured system needs (CuH 32); the cost is quadratic in
! lambda+1 and the G degree grows as l_loc+lambda+|p|, so an uncapped
! criterion would turn a data-dependent parameter into an unbounded bill.
!
! The tolerance is 1e-14, not a knob: it is two orders tighter than the
! 1e-12 the matrix needs, so the truncation is not what the accuracy
! budget is spent on. At 1e-15 the criterion asks for lambda 35 on CuH
! and 23 on cu4big (INFO ecp_lambda_max_at_1e-15); no fixture needs that
! to reach 1e-12, so the constant stays at 1e-14 and the sweeps below
! show the margin.
!
! THE COST OF CRITERION (A), measured, and it is the G table, not the
! assembly. The moved bigI costs O((l+lambda)^3) per entry, and criterion
! (A) doubles l+lambda: on CuH the test program builds one table
! (l <= 37, lambda <= 36, |p| <= 3) of 4.24e6 entries = 34 MB, and it
! took 2650 s = 44 MIN; the assembly of the two matrices at
! (l 35, lambda 32, nr 400) took 3.2 s. cu4big's (l 29, lambda 29) is
! 2.14e6 entries and tens of minutes. The old defaults (l 7-8,
! lambda 6-7) needed 4e5 entries, 3 MB and 1 s. So under (A) the one-off
! table build dominates every run by four orders of magnitude over the
! work it feeds. ecp_bench_run now REUSES any table that covers its
! request (a superset is exact) and the check program builds ONE table
! per run, or the sweeps alone would multiply that cost.
!
! Criterion (A) IS WITHDRAWN (user decision of 2026-12-15, arbitration
! round). Read this before trusting any lambda above ~8.
!
! WHY IT IS WITHDRAWN. (A) tests s_lambda at z = 2 alpha |A'| R_C, i.e.
! AT THE EDGE of the ECP box, where the weight it multiplies is
! exp(-45) (R_C is DEFINED by exp(-45)). The bound is therefore
! evaluated where the integrand is dead, and it asked for lambda = 32 on
! CuH (gdeg = l_loc+lambda+|p| = 70) to make a quantity that multiplies
! 3e-20 smaller. That is the same failure class as the void L figures
! of the first round: a bound on a term nobody integrates. On the one
! centre fixtures (A' = 0 bitwise) it cannot be seen at all.
!
! THE MEASURED G CEILING, which is the reason (A) could not be rescued
! by raising lambda. The moved bigI is algebraically exact at any
! degree but numerically it does not survive: measured against the
! product rule of ecp_build_g_table_ex (which is exact for
! |p|+l+lam <= its rule degree, and which reproduces its own 2x
! refinement to 5.2e-14 over the 1.36e6 entries of the (24,24,3) table),
! entry by entry, over every m, mu and every |p| <= 3, at the index
! l = lam = N:
!
!   N      2      4      6      8      9     10     12     16     20     24
!   rel  1e-14  2e-14  6e-13  9e-13  1e-11  2e-10  3e-9  4e-6  8e-3   1e1
!
! (max over the block; rms 3-10x smaller). So gdeg_max = 8: the last
! index where bigI agrees with the exact product rule to 1e-12. Above
! it the entries are not merely slow, they are wrong, and by index 24
! they are wrong by an order of magnitude. The earlier "gdeg 24-28"
! bound came from SPOT CHECKS with the degree-21 Lebedev rule and is
! superseded by this full-block sweep.
!
! CONSEQUENCE, and it is the arbitration's main finding: at ANY lambda
! a real off-centre ECP system needs (CuH needs about 10, i.e.
! gdeg ~ 26), the legacy algebra cannot supply G. The product rule can,
! at any degree, and it is cheaper per entry than bigI already at
! degree ~20. So the DEFAULT BUILDER OF THIS FILE IS THE PRODUCT RULE
! (ecp_def_g_mode = ecp_g_mode_quad, PROVISIONAL: the user decides, and
! ecp_g_set_builder flips it in one call, ECP_G_BUILDER in the check
! program). The moved bigI stays in the file for two reasons only: it
! generated the legacy golden fixtures, and the copy check of task 2
! (ecp_check_g_legacy, 1e-14) is the fidelity test of the move. That
! check now runs on an explicitly analytic table.
!
! WHAT IS NOT SETTLED HERE. `ecp_default_params` still returns criterion
! (A)'s lambda, deliberately: the arbitration prints the criterion it
! believes (ecp_lambda_selfref, below) next to (A) in the check program
! (INFO ecp_lambda_max_selfref / ecp_lambda_max_criterion_a) and the
! user decides which one the defaults freeze. With an exact G the
! matrix is CORRECT under either, (A) being merely wasteful.
!
! THE SELF-REFERENTIAL CRITERION (ecp_lambda_selfref) is what replaces
! (A) as the measurement: grow lambda until the weighted projection
! N_i(lam) = sum_{l<=l_loc} sum_m sum_ir |w(ir)| Phi_i,lm(r_ir)^2
! stops moving at 1e-14, on the actual Gauss-Legendre nodes, the actual
! ECP weights and the actual (AO, centre) pairs of ecp_ao_matrix, with
! l_loc = lambda + l_max(AO) as the kernel builds it. No radius, no
! asymptotic estimate, no model: the weight IS the one the integral
! uses. Its ladder, cap-and-stop discipline and binding pair are in the
! routine's own documentation; its numbers on the fixtures are printed
! by the check program and recorded in the ledger (notes.md).
!
! The Phi CHECK IS A DIFFERENT MATTER and it is the headline validation
! for CuH: Phi_i,lm against a direct angular quadrature uses the
! degree-119 PRODUCT rule of the dev harness (60x60 points, no degree
! ceiling of its own for the angular content it integrates), so it
! covers CuH's z ~ 12-29 regime, which the degree-21 Lebedev rule of the
! in-tree check cannot reach (that one is gated to z <= 1.5 and
! l <= 8-|a_i|, where it holds at 1.7e-14). MEASURED, dev/dev_phi.f90
! (60x60 and 90x90 agree to 1e-4 relative, so the rule is converged):
!
!   Cu f AO (alpha 2.74) about the H centre,  z <= 12     2.3e-12
!   H 1s (alpha 4.374) about the Cu centre,   z <= 24.9   9.4e-11
!   H 1s (alpha 5.174) about the Cu centre,   z <= 29.4   1.5e-10
!
! and, per r, |d| <= 5e-16 for r <= 0.5 bohr -- where the ECP weight
! lives -- 7e-13 at r = 1, 1.7e-11 only at r -> R_C where w(r) ~ e^-45.
! So the projection itself is right in the CuH regime: what fails there
! is G, not Phi.
!
! The truncation, grid and screen constants are swept one at a time away
! from the defaults (lambda+4, l_loc+2, nr x 2, rc_factor 60 and 30,
! screen 60 and 30) on all four fixtures, each as
! max|d|/max|element| separately on the LOCAL and the NON-LOCAL matrix.
! The reference of that comparison is the default with lambda+4, l_loc+2,
! 2nr, rc_factor 60 and screen 60 -- the direction criterion (A)
! controls is lambda, and l_loc+2 covers its l content. Measured:
!
!   cu, i, h2o   every sweep <= 1.6e-15 (cu), 9.1e-16 (i), 0 (h2o);
!                default vs reference 8.2e-16 / 6.8e-17 / 0; h2o stays
!                bitwise zero; goldens 5808/3468/1875 compared, 0
!                mismatched.
!   cu4big       1.8e-14 against the reference; lambda+4 1.4e-28,
!                l_loc+2 0, nr x 2 2.1e-14, rc 60 6.3e-15, rc 30 3.1e-14,
!                screen 60 2.6e-34, screen 30 0. CONVERGED.
!   cuh          FAILS, and not because of the grid or the screen: see
!                the G degree ceiling above. lambda+4 3.5e-1, rc 60
!                1.2e-7, rc 30 9.5e-5, nr x 2 3.9e-14, screen 0.
!
! The numbers that fix the CONSTANTS are:
!
!   nr = min(400, 100+10*l_loc)
!       Gauss-Legendre on [0, R_C], integrand entire in r, geometric
!       convergence; nr -> 2nr is 2.1e-14 or better on every fixture
!       where the sweep is meaningful, and the 400 cap binds from
!       l_loc = 30 (CuH sits exactly on it).
!   R_C = sqrt(rc_factor/zeta), rc_factor = 45
!       the box holds every Gaussian to e^-45 = 3e-20 of its peak.
!       rc_factor 60 moves cu4big by 6.3e-15; rc_factor 30
!       (e^-30 = 9e-14) moves it by 3.1e-14, the size of the tail it
!       starts to lose. 45 leaves 8 orders of margin on the e^-rc law.
!       NOTE: R_C is calibrated on the ECP's zeta, not on the AO's l
!       content; that is one of the two reasons CuH fails above.
!   screen = 40
!       an (AO, centre) pair is dropped when alpha_min (|A-C|-R_C)^2
!       exceeds it, i.e. below e^-40 = 4e-18 of its own scale. Measured:
!       screen 60 changes 2.6e-34 on cu4big, screen 30 changes exactly 0
!       there and on every other fixture.
!
! A DOCUMENTED LIMITATION of the criterion: it does not know the radial
! weight. It uses exp(-alpha A'^2), the AO density AT the centre, and
! R_C, the EDGE of the ECP box, whereas the matrix element is dominated
! by r ~ 1/sqrt(zeta+alpha) INSIDE that box; and its last-term estimate
! assumes a tail that decays, which for z = 2 alpha A' R_C > lambda it
! does not (s_lambda ~ 1/(2z) for lambda << z, so many terms of the
! tail are comparable). On a one-centre fixture both effects are
! invisible (A' = 0); on CuH they are the difference between lambda 32
! and the ~10 that the sweep at fixed l_loc shows is enough. It is
! therefore neither a proof of sufficiency (see the CuH failure above)
! nor a proof of necessity: it is a data-driven scale, and it is the
! reason the option-B optimisation (a lambda per (AO, centre) pair)
! would have to be measured again from scratch.
!
! POSTPONED, explicitly: per-pair lambda cutoffs (a different lambda for
! each (AO, centre) pair, option B of the 2026-12-15 decision). They are
! NOT built here, and the measurements above say they would not be the
! first thing to do anyway: what binds on CuH is the G degree ceiling
! and the radial box, both of which a per-pair lambda would still hit.
! The first thing to do is a G construction valid above degree ~28.
!
! The accuracy of this kernel is validated here and checked there, not
! proven in between: the in-closure Lebedev rule (degree 21) validates
! the projection and G for z <= 1.5 and l <= 8-|a_i| at 1.7e-14; outside
! that range the evidence is the degree-119 product rule of the dev
! harness, plus the golden fixtures, the same-centre closed forms, the
! cu/i/h2o bitwise agreement and the four-fixture sweeps.
!
! The CuH golden fixture carries an ENUMERATED exception list,
! tests/input/ecp_cuh.exceptions: five ECPNL elements (all H-H pairs,
! 2 alpha |A-C| = 71.5) on which the LEGACY kernel is the one that is
! wrong, by 1.4e-8 to 5.0e-8. The check asserts the converged reference
! first (1e-12) and the golden second (1e-8 everywhere except the listed
! elements), prints INFO golden_unexpected / golden_excused and fails on
! anything unlisted. The list is evidence: it is neither widened nor
! deleted.

module ecp_integrals

  implicit none

  private

  double precision, parameter :: ecp_pi = 3.14159265358979323846d0
  double precision, parameter :: ecp_fourpi = 1.25663706143591729539d1
  double precision, parameter :: ecp_sqrt2 = 1.41421356237309504880d0
  double precision, parameter :: ecp_twopi = 6.28318530717958647692d0

  ! z where the series engine hands over to the closed form
  double precision, parameter :: ecp_z_series_max = 50.d0

  ! largest l the two engines are documented and checked for
  integer, parameter :: ecp_lmax_s = 12

  ! converged when the running term is this small relative to the sum
  double precision, parameter :: ecp_series_eps = 1.d-17

  ! tolerances of the self-checks (never to be moved to make a test pass)
  double precision, parameter :: ecp_tol_s_closed = 1.d-14
  double precision, parameter :: ecp_tol_s_regimes = 1.d-13
  double precision, parameter :: ecp_tol_s_legacy = 1.d-12
  ! the Lebedev check tolerance is banded in the degree, because the
  ! moved legacy expansion loses digits as l+lam+k grows (measured with
  ! a 60x60 product rule that is exact to degree 119: 1.8e-14 up to
  ! degree 8, 8e-13 at 16, 2.2e-11 at 20, 2.4e-10 at 24). This is the
  ! accuracy of the legacy bigI itself, i.e. of the golden fixtures.
  double precision, parameter :: ecp_tol_g_leb8 = 1.d-13
  double precision, parameter :: ecp_tol_g_leb16 = 1.d-12
  double precision, parameter :: ecp_tol_g_leb = 1.d-9
  double precision, parameter :: ecp_tol_g_closed = 1.d-13
  ! The copy check against the legacy bigI compares two compilation
  ! units built from the same source text, so it is bit-identical at -O2
  ! and differs by a couple of ulp at -Ofast, where each unit may
  ! reassociate its own expression tree (measured: one entry of 7581 at
  ! 2.1e-15, the p = 0 identity G = 1). 1e-14 is the -Ofast
  ! reassociation bound; a transcription slip is O(1) or an exact zero,
  ! so the check keeps all its power with it.
  double precision, parameter :: ecp_tol_g_legacy = 1.d-14
  ! tolerance of the projection check against the angular quadrature
  double precision, parameter :: ecp_tol_phi_quad = 1.d-12
  ! tolerance of the task-3 parameter sweeps: the requirement that fixes
  ! the defaults is that no AO element of any tested system moves by more
  ! than this under one parameter at a time (measured margins are in the
  ! module header; the value is a requirement, never a knob)
  double precision, parameter :: ecp_tol_sweep = 1.d-12
  ! workspace budget of ecp_ao_matrix (bytes); it selects the r-chunk
  ! width, so the peak allocation of the assembly stays under it
  double precision, parameter :: ecp_ws_budget = 8.d6

  ! ---------------- the default parameter set (task 3) ----------------
  !
  ! The truncation, grid and screen constants the tree uses, and their
  ! measured justification: see the "default parameter set" section of
  ! the module header. ecp_default_params turns them into the actual
  ! integer and real parameters for a given AO/ECP data set; every one of
  ! them is also an argument of ecp_ao_matrix, so a caller who knows
  ! better (a diffuse AO far from a broad ECP centre, say) overrides it
  ! without touching this module.
  !
  ! lambda_max = criterion (A)   ecp_lambda_criterion, tolerance
  !                              ecp_def_tol_lambda, cap ecp_def_lam_cap
  ! l_loc      = lambda_max + l_max(AO)
  ! nr         = min(ecp_def_nr_max, ecp_def_nr_base + ecp_def_nr_per_l*l_loc)
  !
  ! The criterion, and the tolerance it is asked to meet. 1e-14 is the
  ! value the user decision names; it is NOT a sweep knob. It is tighter
  ! than the 1e-12 requirement of the matrix by two orders, so that the
  ! truncation is not what the accuracy budget is spent on, and the
  ! measured effect of tightening it to 1e-15 is in the module header.
  double precision, parameter :: ecp_def_tol_lambda = 1.d-14
  ! The cap. It turns "this system would cost (lambda+1)^2 per
  ! projection and a G table of degree l_loc+lambda+|p|" into a decision
  ! instead of a silent bill: above it the kernel stops with a message.
  ! 40 is set by the criterion's own scale rather than by a cost model,
  ! and it does NOT make the result trustworthy: the MEASURED limit of
  ! this kernel is the G degree ceiling, gdeg ~ 24-28 (see the module
  ! header: above it the moved bigI's entries are not merely slow but
  ! wrong, and CuH at gdeg 70 fails by O(1)). A caller that means to use
  ! a lambda above ~12 must first show that G is valid at the resulting
  ! gdeg; the cap only stops the unbounded case.
  integer, parameter :: ecp_def_lam_cap = 40
  ! The lambda ladder of the self-referential criterion: fine where the
  ! answer lives (1..8), coarse above it (nothing measured needs above
  ! 16). Capped by ecp_def_lam_cap and by the G table's own range.
  integer, parameter :: ecp_def_lam_ladder_n = 19
  integer, parameter :: ecp_def_lam_ladder(ecp_def_lam_ladder_n) = &
      (/1, 2, 3, 4, 5, 6, 7, 8, 10, 12, 14, 16, 18, 20, 24, 28, 32, &
        36, 40/)
  integer, parameter :: ecp_def_nr_base = 100
  integer, parameter :: ecp_def_nr_per_l = 10
  integer, parameter :: ecp_def_nr_max = 400
  double precision, parameter :: ecp_def_rc_factor = 45.d0
  double precision, parameter :: ecp_def_screen = 40.d0

  ! ---------------- the G builder (arbitration of 2026-12-15) ----------------
  !
  ! Three routes to the same table:
  !   ecp_g_mode_analytic  the expansion moved from the legacy bigI
  !   ecp_g_mode_quad      an angular PRODUCT rule: Gauss-Legendre in
  !                        cos(theta), trapezoid in phi. Exact for
  !                        |p|+l+lam <= its degree, no ceiling, and its
  !                        cost per entry does not grow with the degree
  !   ecp_g_mode_hybrid    analytic for |p|+l+lam <= deg_max, product
  !                        rule above (deg_max = the measured ceiling of
  !                        the analytic route)
  ! Every call site goes through ecp_build_g_table, which reads the
  ! state below, so switching production to another route is one
  ! constant (or one ecp_g_set_builder call). PROVISIONAL: the measured
  ! comparison is in the module header and the user decides.
  integer, parameter :: ecp_g_mode_analytic = 0
  integer, parameter :: ecp_g_mode_quad = 1
  integer, parameter :: ecp_g_mode_hybrid = 2
  integer, parameter :: ecp_def_g_mode = ecp_g_mode_quad
  ! The hybrid hand-over degree = the MEASURED ceiling of the analytic
  ! route (last index within 1e-12 of the product rule; see the header).
  ! It is irrelevant while ecp_def_g_mode is the product rule, and it is
  ! what a hybrid mode must use.
  integer, parameter :: ecp_def_g_deg_max = 8
  integer :: ecp_g_mode = ecp_def_g_mode
  integer :: ecp_g_deg_max = ecp_def_g_deg_max
  integer :: ecp_g_nct = 0     ! 0 = chosen from the table's degree
  integer :: ecp_g_nphi = 0

  ! ---------------- the G table (the only module state) ----------------
  integer :: g_np = 0
  integer :: g_nblk = 0
  integer :: g_nval = 0
  integer :: g_lmax = -1
  integer :: g_lammax = -1
  integer :: g_pmax = -1
  integer, allocatable :: g_ptri(:,:)      ! (3,g_np) p triple per index
  integer, allocatable :: g_pmap(:,:,:)    ! (0:pmax,0:pmax,0:pmax) -> ip
  integer, allocatable :: g_pstart(:)      ! (0:g_np) block range per p
  integer, allocatable :: g_pidx(:)        ! (g_nblk) p index of the block
  integer, allocatable :: g_l(:)           ! (g_nblk) l of the block
  integer, allocatable :: g_lam(:)         ! (g_nblk) lam of the block
  integer, allocatable :: g_off(:)         ! (g_nblk) 1-based start in g_val
  double precision, allocatable :: g_val(:)! (g_nval) the blocks

  ! ---------------- public interface ----------------
  public :: ecp_s_lambda, ecp_s_lambda_all
  public :: ecp_s_series, ecp_s_closed
  public :: ecp_omega_p
  public :: ecp_ylm_all, ecp_ylm_unit, ecp_ylm_explicit
  public :: ecp_build_g_table, ecp_g_get, ecp_g_free
  public :: ecp_g_info, ecp_g_degree_max, ecp_g_block_count
  public :: ecp_g_block_desc
  public :: ecp_check_s_lambda, ecp_check_s_regimes
  public :: ecp_check_s_legacy, ecp_check_s_spec_form
  public :: ecp_check_ylm
  public :: ecp_check_g_lebedev, ecp_check_g_closed
  public :: ecp_check_g_zeros, ecp_check_g_legacy
  public :: ecp_check_g_legacy_negative
  public :: ecp_check_g_symmetry
  public :: ecp_nlm, ecp_lm_index
  public :: ecp_gl_nodes, ecp_gl_rule, ecp_gamma_half, ecp_gauss_moment
  public :: ecp_check_gl_moments, ecp_check_gl_gauss
  public :: ecp_proj_setup, ecp_proj_eval, ecp_check_phi_quad
  public :: ecp_ao_matrix, ecp_tol_phi_quad, ecp_ws_budget
  public :: ecp_tol_sweep
  public :: ecp_default_params, ecp_lambda_criterion
  public :: ecp_lambda_selfref, ecp_def_lam_ladder, ecp_def_lam_ladder_n
  public :: ecp_g_set_builder, ecp_g_get_builder, ecp_build_g_table_ex
  public :: ecp_g_mode_analytic, ecp_g_mode_quad, ecp_g_mode_hybrid
  public :: ecp_def_g_mode, ecp_def_g_deg_max
  public :: ecp_centre_radius, ecp_centre_terms
  public :: ecp_def_tol_lambda, ecp_def_lam_cap
  public :: ecp_def_nr_base, ecp_def_nr_per_l, ecp_def_nr_max
  public :: ecp_def_rc_factor, ecp_def_screen

contains

! ==========================================================================
!  s_lambda = i_l(z) e^{-z}
! ==========================================================================

  double precision function ecp_s_series(l, z)
    !! i_l(z) e^{-z} by the convergent power series (engine i).
    implicit none
    integer, intent(in) :: l
    double precision, intent(in) :: z

    integer :: k, kk
    double precision :: dd, t, s, z2

    ! (2l+1)!!
    dd = 1.d0
    do kk = 1, l
      dd = dd*dble(2*kk+1)
    end do

    t = (z**l)/dd
    s = t
    z2 = z*z
    do k = 1, 1000
      t = t*z2/(2.d0*dble(k)*dble(2*l+2*k+1))
      s = s + t
      if (t <= ecp_series_eps*s) exit
    end do

    ecp_s_series = s*exp(-z)
  end function ecp_s_series

  double precision function ecp_s_closed(l, z)
    !! i_l(z) e^{-z} by the exact closed form (engine ii).
    implicit none
    integer, intent(in) :: l
    double precision, intent(in) :: z

    integer :: k
    double precision :: twz, c, pw, a, b, e2, sgn

    twz = 2.d0*z
    c = 1.d0
    pw = 1.d0
    a = 0.d0
    b = 0.d0
    sgn = 1.d0
    do k = 0, l
      if (k > 0) then
        ! C(l,k) = C(l,k-1) (l+k)(l-k+1)/k
        c = c*dble(l+k)*dble(l-k+1)/dble(k)
        pw = pw/twz
        sgn = -sgn
      end if
      a = a + sgn*c*pw
      b = b + c*pw
    end do

    if (mod(l,2) == 0) then
      sgn = -1.d0
    else
      sgn = 1.d0
    end if
    e2 = 0.d0
    if (z < 350.d0) e2 = exp(-2.d0*z)

    ecp_s_closed = (a + sgn*e2*b)/twz
  end function ecp_s_closed

  double precision function ecp_s_lambda(l, z)
    !! s_l(z) = i_l(z) e^{-z}, l = 0..12, any z (three regimes).
    !!
    !! z = 0 returns exactly i_l(0) = delta_{l0}. Negative z is accepted
    !! through i_l(-z) = (-1)^l i_l(z) although the projection only ever
    !! passes z = 2 alpha |A-C| r >= 0.
    implicit none
    integer, intent(in) :: l
    double precision, intent(in) :: z

    double precision :: zz, s

    zz = z
    if (zz < 0.d0) zz = -zz
    if (zz == 0.d0) then
      if (l == 0) then
        ecp_s_lambda = 1.d0
      else
        ecp_s_lambda = 0.d0
      end if
      return
    end if
    if (zz <= ecp_z_series_max) then
      s = ecp_s_series(l, zz)
    else
      s = ecp_s_closed(l, zz)
    end if
    if (z < 0.d0 .and. mod(l,2) == 1) s = -s
    ecp_s_lambda = s
  end function ecp_s_lambda

  subroutine ecp_s_lambda_all(lmax, z, s)
    !! s(0:lmax) = s_l(z) for l = 0..lmax
    implicit none
    integer, intent(in) :: lmax
    double precision, intent(in) :: z
    double precision, intent(out) :: s(0:lmax)

    integer :: l

    do l = 0, lmax
      s(l) = ecp_s_lambda(l, z)
    end do
  end subroutine ecp_s_lambda_all

! ==========================================================================
!  Omega_p, the only closed form the analytic route needs
! ==========================================================================

  double precision function ecp_omega_p(p1, p2, p3)
    !! Omega_p = int dOmega ux^p1 uy^p2 uz^p3
    !!         = 4 pi (p1-1)!! (p2-1)!! (p3-1)!! / (p1+p2+p3+1)!!
    !! and 0 as soon as one p_d is odd.
    implicit none
    integer, intent(in) :: p1, p2, p3
    double precision, external :: dble_fact

    if (mod(p1,2) == 1) then
      ecp_omega_p = 0.d0
      return
    end if
    if (mod(p2,2) == 1) then
      ecp_omega_p = 0.d0
      return
    end if
    if (mod(p3,2) == 1) then
      ecp_omega_p = 0.d0
      return
    end if
    ecp_omega_p = ecp_fourpi*dble_fact(p1-1)*dble_fact(p2-1) &
        *dble_fact(p3-1)/dble_fact(p1+p2+p3+1)
  end function ecp_omega_p

! ==========================================================================
!  real normalised Y_lm at a unit vector (the independent check route)
! ==========================================================================

  subroutine ecp_ylm_all(lmax, u, y)
    !! y(l,m) = Y_lm(u) for l = 0..lmax, m = -l..l, real normalised,
    !! no Condon-Shortley phase, cos for m > 0 and sin for m < 0.
    !! u may have any norm; only its direction is used.
    implicit none
    integer, intent(in) :: lmax
    double precision, intent(in) :: u(3)
    double precision, intent(out) :: y(0:lmax, -lmax:lmax)

    integer :: l, m
    double precision :: x, yy, zz, rho, pm(0:lmax,0:lmax)
    double precision :: cphi(-lmax:lmax), sphi(-lmax:lmax)
    double precision :: norm, rn

    x = u(1)
    yy = u(2)
    zz = u(3)
    rn = sqrt(x*x + yy*yy + zz*zz)
    if (rn > 0.d0) then
      x = x/rn
      yy = yy/rn
      zz = zz/rn
    end if
    rho = sqrt(x*x + yy*yy)

    ! cos(m phi), sin(m phi) by the addition recurrence
    cphi(0) = 1.d0
    sphi(0) = 0.d0
    if (rho > 1.d-300) then
      cphi(1) = x/rho
      sphi(1) = yy/rho
    else
      cphi(1) = 0.d0
      sphi(1) = 0.d0
    end if
    do m = 2, lmax
      cphi(m) = cphi(m-1)*cphi(1) - sphi(m-1)*sphi(1)
      sphi(m) = sphi(m-1)*cphi(1) + cphi(m-1)*sphi(1)
    end do
    do m = 1, lmax
      cphi(-m) = cphi(m)
      sphi(-m) = -sphi(m)
    end do

    ! Ptilde_l^m(cos theta), the associated Legendre function without
    ! the Condon-Shortley phase: Ptilde_m^m = (2m-1)!! sin^m theta
    do m = 0, lmax
      do l = 0, lmax
        pm(m,l) = 0.d0
      end do
    end do
    pm(0,0) = 1.d0
    do m = 1, lmax
      pm(m,m) = dble(2*m-1)*rho*pm(m-1,m-1)
    end do
    do m = 0, lmax-1
      pm(m,m+1) = dble(2*m+1)*zz*pm(m,m)
    end do
    do m = 0, lmax-2
      do l = m+2, lmax
        pm(m,l) = (dble(2*l-1)*zz*pm(m,l-1) &
            - dble(l+m-1)*pm(m,l-2))/dble(l-m)
      end do
    end do

    ! y_lm = N_lm Ptilde_l^|m| * (1, cos|m|phi, sin|m|phi)
    do l = 0, lmax
      y(l,0) = sqrt(dble(2*l+1)/ecp_fourpi)*pm(0,l)
      do m = 1, l
        ! sqrt((2l+1)/(4pi) (l-m)!/(l+m)!) * sqrt(2)
        norm = dble(2*l+1)/ecp_fourpi
        do rn = 1, m
          norm = norm/dble(l-m+rn)/dble(l+rn)
        end do
        norm = ecp_sqrt2*sqrt(norm)
        y(l,m) = norm*pm(m,l)*cphi(m)
        y(l,-m) = norm*pm(m,l)*sphi(m)
      end do
    end do
  end subroutine ecp_ylm_all

  double precision function ecp_ylm_unit(l, m, u)
    !! Y_lm(u) at a unit vector, one value.
    implicit none
    integer, intent(in) :: l, m
    double precision, intent(in) :: u(3)

    double precision :: y(0:l, -l:l)

    call ecp_ylm_all(l, u, y)
    ecp_ylm_unit = y(l,m)
  end function ecp_ylm_unit

  double precision function ecp_ylm_explicit(l, m, u)
    !! The same real normalised Y_lm, from the explicit cartesian
    !! formulas for l <= 3. An independent code path from
    !! ecp_ylm_all's recurrence, used to validate it.
    !! Returns 0 for l > 3 (and the caller counts that as a failure).
    implicit none
    integer, intent(in) :: l, m
    double precision, intent(in) :: u(3)

    double precision :: x, y, z, rn

    x = u(1)
    y = u(2)
    z = u(3)
    rn = sqrt(x*x + y*y + z*z)
    if (rn > 0.d0) then
      x = x/rn
      y = y/rn
      z = z/rn
    end if

    ecp_ylm_explicit = 0.d0
    select case (l)
    case (0)
      ecp_ylm_explicit = 0.5d0/sqrt(ecp_pi)
    case (1)
      select case (m)
      case (-1)
        ecp_ylm_explicit = sqrt(3.d0/ecp_fourpi)*y
      case (0)
        ecp_ylm_explicit = sqrt(3.d0/ecp_fourpi)*z
      case (1)
        ecp_ylm_explicit = sqrt(3.d0/ecp_fourpi)*x
      end select
    case (2)
      select case (m)
      case (-2)
        ecp_ylm_explicit = 0.5d0*sqrt(15.d0/ecp_pi)*x*y
      case (-1)
        ecp_ylm_explicit = 0.5d0*sqrt(15.d0/ecp_pi)*y*z
      case (0)
        ecp_ylm_explicit = 0.25d0*sqrt(5.d0/ecp_pi)*(3.d0*z*z - 1.d0)
      case (1)
        ecp_ylm_explicit = 0.5d0*sqrt(15.d0/ecp_pi)*x*z
      case (2)
        ecp_ylm_explicit = 0.25d0*sqrt(15.d0/ecp_pi)*(x*x - y*y)
      end select
    case (3)
      select case (m)
      case (-3)
        ecp_ylm_explicit = 0.25d0*sqrt(35.d0/ecp_twopi)*y*(3.d0*x*x - y*y)
      case (-2)
        ecp_ylm_explicit = 0.5d0*sqrt(105.d0/ecp_pi)*x*y*z
      case (-1)
        ecp_ylm_explicit = 0.25d0*sqrt(21.d0/ecp_twopi)*y*(5.d0*z*z - 1.d0)
      case (0)
        ecp_ylm_explicit = 0.25d0*sqrt(7.d0/ecp_pi)*z*(5.d0*z*z - 3.d0)
      case (1)
        ecp_ylm_explicit = 0.25d0*sqrt(21.d0/ecp_twopi)*x*(5.d0*z*z - 1.d0)
      case (2)
        ecp_ylm_explicit = 0.25d0*sqrt(105.d0/ecp_pi)*z*(x*x - y*y)
      case (3)
        ecp_ylm_explicit = 0.25d0*sqrt(35.d0/ecp_twopi)*x*(x*x - 3.d0*y*y)
      end select
    end select
  end function ecp_ylm_explicit

! ==========================================================================
!  the legacy algebra, moved verbatim from pseudopot.f90 (task 5 keeps
!  this copy and deletes the original). Names are module-scoped and
!  private; the nine sign branches are untouched.
! ==========================================================================

double precision function ecp_bigA(i,j,k)
implicit none
integer i,j,k
double precision fourpi, dble_fact
external dble_fact
fourpi=4.d0*dacos(-1.d0)
ecp_bigA=0.d0
if(mod(i,2).eq.1)return
if(mod(j,2).eq.1)return
if(mod(k,2).eq.1)return
ecp_bigA=fourpi*dble_fact(i-1)*dble_fact(j-1)*dble_fact(k-1)/dble_fact(i+j+k+1)
end

double precision function ecp_bigI(lambda,mu,l,m,k1,k2,k3)
implicit none
integer lambda,mu,l,m,k1,k2,k3
integer k,i,kp,ip
double precision pi,sum,factor1,factor2,cylm,cylmp,binom_func,fact
external binom_func, fact
double precision sgn, sgnp
pi=dacos(-1.d0)

ecp_bigI=0.d0
if(mu.gt.0.and.m.gt.0)then
sum=0.d0
factor1=dsqrt((2*lambda+1)*fact(lambda-iabs(mu))/(2.d0*pi*fact(lambda+iabs(mu))))
if (factor1== 0.d0) return
factor2=dsqrt((2*l+1)*fact(l-iabs(m))/(2.d0*pi*fact(l+iabs(m))))
if (factor2== 0.d0) return
sgn = 1.d0
do k=0,mu/2
 do i=0,lambda-mu
  if (ecp_coef_pm(lambda,i+mu) == 0.d0) cycle
  sgnp = 1.d0
  do kp=0,m/2
   do ip=0,l-m
    cylm=sgn*factor1*binom_func(mu,2*k)*fact(mu+i)/fact(i)*ecp_coef_pm(lambda,i+mu)
    if (cylm == 0.d0) cycle
    cylmp=sgnp*factor2*binom_func(m,2*kp)*fact(m+ip)/fact(ip)*ecp_coef_pm(l,ip+m)
    if (cylmp == 0.d0) cycle
    sum=sum+cylm*cylmp*ecp_bigA(mu-2*k+m-2*kp+k1,2*k+2*kp+k2,i+ip+k3)
   enddo
   sgnp = -sgnp
  enddo
 enddo
 sgn = -sgn
enddo
ecp_bigI=sum
return
endif

if(mu.eq.0.and.m.eq.0)then
factor1=dsqrt((2*lambda+1)/(4.d0*pi))
if (factor1== 0.d0) return
factor2=dsqrt((2*l+1)/(4.d0*pi))
if (factor2== 0.d0) return
sum=0.d0
do i=0,lambda
 do ip=0,l
  cylm=factor1*ecp_coef_pm(lambda,i)
  if (cylm == 0.d0) cycle
  cylmp=factor2*ecp_coef_pm(l,ip)
  if (cylmp == 0.d0) cycle
  sum=sum+cylm*cylmp*ecp_bigA(k1,k2,i+ip+k3)
 enddo
enddo
ecp_bigI=sum
return
endif

if(mu.eq.0.and.m.gt.0)then
factor1=dsqrt((2*lambda+1)/(4.d0*pi))
if (factor1== 0.d0) return
factor2=dsqrt((2*l+1)*fact(l-iabs(m))/(2.d0*pi*fact(l+iabs(m))))
if (factor2== 0.d0) return
sum=0.d0
do i=0,lambda
 sgnp = 1.d0
 do kp=0,m/2
  do ip=0,l-m
   cylm=factor1*ecp_coef_pm(lambda,i)
   if (cylm == 0.d0) cycle
   cylmp=sgnp*factor2*binom_func(m,2*kp)*fact(m+ip)/fact(ip)*ecp_coef_pm(l,ip+m)
   if (cylmp == 0.d0) cycle
   sum=sum+cylm*cylmp*ecp_bigA(m-2*kp+k1,2*kp+k2,i+ip+k3)
  enddo
  sgnp = -sgnp
 enddo
enddo
ecp_bigI=sum
return
endif

if(mu.gt.0.and.m.eq.0)then
sum=0.d0
factor1=dsqrt((2*lambda+1)*fact(lambda-iabs(mu))/(2.d0*pi*fact(lambda+iabs(mu))))
if (factor1== 0.d0) return
factor2=dsqrt((2*l+1)/(4.d0*pi))
if (factor2== 0.d0) return
sgn = 1.d0
do k=0,mu/2
 do i=0,lambda-mu
  if (ecp_coef_pm(lambda,i+mu) == 0.d0) cycle
  do ip=0,l
   cylm=sgn*factor1*binom_func(mu,2*k)*fact(mu+i)/fact(i)*ecp_coef_pm(lambda,i+mu)
   if (cylm == 0.d0) cycle
   cylmp=factor2*ecp_coef_pm(l,ip)
   if (cylmp == 0.d0) cycle
   sum=sum+cylm*cylmp*ecp_bigA(mu-2*k +k1,2*k +k2,i+ip +k3)
  enddo
 enddo
 sgn = -sgn
enddo
ecp_bigI=sum
return
endif

if(mu.lt.0.and.m.lt.0)then
mu=-mu
m=-m
factor1=dsqrt((2*lambda+1)*fact(lambda-iabs(mu))/(2.d0*pi*fact(lambda+iabs(mu))))
if (factor1== 0.d0) return
factor2=dsqrt((2*l+1)*fact(l-iabs(m))/(2.d0*pi*fact(l+iabs(m))))
if (factor2== 0.d0) return
sum=0.d0
sgn = 1.d0
do k=0,(mu-1)/2
 do i=0,lambda-mu
  if (ecp_coef_pm(lambda,i+mu) == 0.d0) cycle
  sgnp = 1.d0
  do kp=0,(m-1)/2
   do ip=0,l-m
    if (ecp_coef_pm(l,ip+m) == 0.d0) cycle
    cylm=sgn*factor1*binom_func(mu,2*k+1)*fact(mu+i)/fact(i)*ecp_coef_pm(lambda,i+mu)
    if (cylm == 0.d0) cycle
    cylmp=sgnp*factor2*binom_func(m,2*kp+1)*fact(m+ip)/fact(ip)*ecp_coef_pm(l,ip+m)
    if (cylmp == 0.d0) cycle
    sum=sum+cylm*cylmp*ecp_bigA(mu-(2*k+1)+m-(2*kp+1)+k1,(2*k+1)+(2*kp+1)+k2,i+ip+k3)
   enddo
   sgnp = -sgnp
  enddo
 enddo
 sgn = -sgn
enddo
mu=-mu
m=-m
ecp_bigI=sum
return
endif

if(mu.eq.0.and.m.lt.0)then
m=-m
factor1=dsqrt((2*lambda+1)/(4.d0*pi))
if (factor1 == 0.d0) return
factor2=dsqrt((2*l+1)*fact(l-iabs(m))/(2.d0*pi*fact(l+iabs(m))))
if (factor2 == 0.d0) return
sum=0.d0
do i=0,lambda
 sgnp = 1.d0
 do kp=0,(m-1)/2
  do ip=0,l-m
   cylm=factor1*ecp_coef_pm(lambda,i)
   if (cylm == 0.d0) cycle
   cylmp=sgnp*factor2*binom_func(m,2*kp+1)*fact(m+ip)/fact(ip)*ecp_coef_pm(l,ip+m)
   if (cylmp == 0.d0) cycle
   sum=sum+cylm*cylmp*ecp_bigA(m-(2*kp+1)+k1,2*kp+1+k2,i+ip+k3)
  enddo
  sgnp = -sgnp
 enddo
enddo
m=-m
ecp_bigI=sum
return
endif

if(mu.lt.0.and.m.eq.0)then
sum=0.d0
mu=-mu
factor1=dsqrt((2*lambda+1)*fact(lambda-iabs(mu))/(2.d0*pi*fact(lambda+iabs(mu))))
if (factor1== 0.d0) return
factor2=dsqrt((2*l+1)/(4.d0*pi))
if (factor2== 0.d0) return
sgn = 1.d0
do k=0,(mu-1)/2
 do i=0,lambda-mu
   do ip=0,l
    cylm=sgn*factor1*binom_func(mu,2*k+1)*fact(mu+i)/fact(i)*ecp_coef_pm(lambda,i+mu)
    if (cylm == 0.d0) cycle
    cylmp=factor2*ecp_coef_pm(l,ip)
    if (cylmp == 0.d0) cycle
    sum=sum+cylm*cylmp*ecp_bigA(mu-(2*k+1)+k1,2*k+1+k2,i+ip+k3)
   enddo
 enddo
 sgn = -sgn
enddo
mu=-mu
ecp_bigI=sum
return
endif

if(mu.gt.0.and.m.lt.0)then
sum=0.d0
factor1=dsqrt((2*lambda+1)*fact(lambda-iabs(mu))/(2.d0*pi*fact(lambda+iabs(mu))))
if (factor1== 0.d0) return
factor2=dsqrt((2*l+1)*fact(l-iabs(m))/(2.d0*pi*fact(l+iabs(m))))
if (factor2== 0.d0) return
m=-m
sgn=1.d0
do k=0,mu/2
 do i=0,lambda-mu
  if (ecp_coef_pm(lambda,i+mu) == 0.d0) cycle
  sgnp=1.d0
  do kp=0,(m-1)/2
   do ip=0,l-m
    if (ecp_coef_pm(l,ip+m) == 0.d0) cycle
    cylm =sgn *factor1*binom_func(mu,2*k)*fact(mu+i)/fact(i)*ecp_coef_pm(lambda,i+mu)
    if (cylm == 0.d0) cycle
    cylmp=sgnp*factor2*binom_func(m,2*kp+1)*fact(m+ip)/fact(ip)*ecp_coef_pm(l,ip+m)
    if (cylmp == 0.d0) cycle
    sum=sum+cylm*cylmp*ecp_bigA(mu-2*k+m-(2*kp+1)+k1,2*k+2*kp+1+k2,i+ip+k3)
   enddo
   sgnp = -sgnp
  enddo
 enddo
 sgn = -sgn
enddo
m=-m
ecp_bigI=sum
return
endif

if(mu.lt.0.and.m.gt.0)then
mu=-mu
factor1=dsqrt((2*lambda+1)*fact(lambda-iabs(mu))/(2.d0*pi*fact(lambda+iabs(mu))))
if (factor1== 0.d0) return
factor2=dsqrt((2*l+1)*fact(l-iabs(m))/(2.d0*pi*fact(l+iabs(m))))
if (factor2== 0.d0) return
sum=0.d0
sgn = 1.d0
do k=0,(mu-1)/2
 do i=0,lambda-mu
  if (ecp_coef_pm(lambda,i+mu) == 0.d0) cycle
  sgnp = 1.d0
  do kp=0,m/2
   do ip=0,l-m
    if (ecp_coef_pm(l,ip+m) == 0.d0) cycle
    cylm=sgn*factor1  *binom_func(mu,2*k+1)*fact(mu+i)/fact(i)*ecp_coef_pm(lambda,i+mu)
    if (cylm == 0.d0) cycle
    cylmp=sgnp*factor2*binom_func(m,2*kp)*fact(m+ip)/fact(ip)*ecp_coef_pm(l,ip+m)
    if (cylmp == 0.d0) cycle
    sum=sum+cylm*cylmp*ecp_bigA(mu-(2*k+1)+m-2*kp+k1,2*k+1+2*kp+k2,i+ip+k3)
   enddo
   sgnp = -sgnp
  enddo
 enddo
 sgn = -sgn
enddo
ecp_bigI=sum
mu=-mu
return
endif

stop 'pb in ecp_bigI!'
end

double precision function ecp_coef_pm(n,k)
implicit none
integer n,k
double precision arg,binom_func
external binom_func
if(n.eq.0.and.k.ne.0)stop 'ecp_coef_pm not defined'
if(n.eq.0.and.k.eq.0)then
ecp_coef_pm=1.d0
return
endif
arg=0.5d0*dfloat(n+k-1)
ecp_coef_pm=2.d0**n*binom_func(n,k)*ecp_binom_gen(arg,n)
end

double precision function ecp_binom_gen(alpha,n)
 implicit none
 integer :: n,k
 double precision :: fact,alpha,prod, factn_inv
 external fact
 prod=1.d0
 factn_inv = 1.d0/fact(n)
 do k=0,n-1
   prod=prod*(alpha-k)
   ecp_binom_gen = prod*factn_inv
 enddo
end

! ==========================================================================
!  the G table
! ==========================================================================

  subroutine ecp_g_free()
    !! Release the table (the module has no other state).
    implicit none

    if (allocated(g_ptri)) deallocate(g_ptri)
    if (allocated(g_pmap)) deallocate(g_pmap)
    if (allocated(g_pstart)) deallocate(g_pstart)
    if (allocated(g_pidx)) deallocate(g_pidx)
    if (allocated(g_l)) deallocate(g_l)
    if (allocated(g_lam)) deallocate(g_lam)
    if (allocated(g_off)) deallocate(g_off)
    if (allocated(g_val)) deallocate(g_val)
    g_np = 0
    g_nblk = 0
    g_nval = 0
    g_lmax = -1
    g_lammax = -1
    g_pmax = -1
  end subroutine ecp_g_free

  logical function ecp_g_allowed(l, lam, k)
    !! the selection rule of G^{lm}_{lam mu p}: G is 0 unless
    !!    l+lam+k is even  (parity)   and   |l-lam| <= k.
    !! The familiar triangle bound k <= l+lam is NOT a selection rule
    !! here: u^p expands in all the Y_LM with L <= k of the parity of k,
    !! and L = l+lam is available whenever k > l+lam, so e.g.
    !! G^{00}_{00 (2,0,0)} = Omega_(2,0,0)/(4 pi) = 1/3 is non-zero.
    implicit none
    integer, intent(in) :: l, lam, k

    ecp_g_allowed = .false.
    if (l < 0) return
    if (lam < 0) return
    if (k < 0) return
    if (mod(l+lam+k,2) /= 0) return
    if (iabs(l-lam) > k) return
    ecp_g_allowed = .true.
  end function ecp_g_allowed

  subroutine ecp_g_set_builder(mode, deg_max, nct, nphi)
    !! Choose the route ecp_build_g_table takes. All optional: a present
    !! argument sets its value, an absent one leaves it alone. mode is
    !! ecp_g_mode_analytic, _quad or _hybrid; deg_max is the hybrid
    !! hand-over degree; nct, nphi = 0 let the builder choose the
    !! product rule from the table's degree.
    implicit none
    integer, intent(in), optional :: mode, deg_max, nct, nphi

    if (present(mode)) ecp_g_mode = mode
    if (present(deg_max)) ecp_g_deg_max = deg_max
    if (present(nct)) ecp_g_nct = nct
    if (present(nphi)) ecp_g_nphi = nphi
  end subroutine ecp_g_set_builder

  subroutine ecp_g_get_builder(mode, deg_max, nct, nphi)
    !! The current builder settings (what ecp_build_g_table will do).
    implicit none
    integer, intent(out) :: mode, deg_max, nct, nphi

    mode = ecp_g_mode
    deg_max = ecp_g_deg_max
    nct = ecp_g_nct
    nphi = ecp_g_nphi
  end subroutine ecp_g_get_builder

  subroutine ecp_build_g_table(lmax_l, lambda_max, pmax, status)
    !! Build the sparse table of G^{lm}_{lam mu p} for
    !!   0 <= l <= lmax_l,  0 <= lam <= lambda_max,  |p| <= pmax,
    !! keeping only the triangle/parity blocks (dense inside a block).
    !!
    !! The route is the module's current builder setting (see
    !! ecp_g_set_builder): analytic (legacy bigI), angular product
    !! rule, or the two hand in hand at ecp_g_deg_max. status = 0 on
    !! success, 1 for an invalid range. No I/O: the caller decides what
    !! to print. Rebuilding frees the previous table.
    implicit none
    integer, intent(in) :: lmax_l, lambda_max, pmax
    integer, intent(out) :: status

    integer :: nq

    call ecp_build_g_table_ex(lmax_l, lambda_max, pmax, ecp_g_mode, &
        ecp_g_deg_max, ecp_g_nct, ecp_g_nphi, status, nq)
  end subroutine ecp_build_g_table

  subroutine ecp_build_g_table_ex(lmax_l, lambda_max, pmax, mode, &
      deg_max, nct_in, nphi_in, status, nquad)
    !! The explicit-argument builder: same table, route chosen by the
    !! caller and independent of the module state (a check program that
    !! must compare two routes uses this one).
    !!
    !! mode = ecp_g_mode_analytic: every entry by ecp_bigI (the moved
    !!        legacy algebra), exact in principle at any degree;
    !! mode = ecp_g_mode_quad: every entry by an angular product rule,
    !!        Gauss-Legendre with nct nodes in cos(theta) and nphi
    !!        trapezoid nodes in phi. The integrand of one entry,
    !!        u^p Y_lm Y_lam mu, is a polynomial of degree k+l+lam on the
    !!        sphere, so the rule is EXACT when
    !!          nct >= (k+l+lam+1)/2   and   nphi >= k+l+lam+1;
    !!        the default (nct_in or nphi_in = 0) is taken from the
    !!        table's own worst degree pmax+lmax_l+lambda_max.
    !! mode = ecp_g_mode_hybrid: ecp_bigI for k+l+lam <= deg_max, the
    !!        product rule above it.
    !!
    !! nquad is the number of product-rule points actually used (0 when
    !! no entry used it).
    implicit none
    integer, intent(in) :: lmax_l, lambda_max, pmax, mode, deg_max
    integer, intent(in) :: nct_in, nphi_in
    integer, intent(out) :: status, nquad

    integer :: p1, p2, p3, k, l, lam, m, mu, ip, ib, off, nblk, nval
    integer :: lam_lo, lam_hi, idx, npt, deg, nct, nphi, nu, iq, i, j
    integer :: lmax_y, d
    double precision :: val, t
    double precision, allocatable :: xg(:), wg(:), uq(:,:), wq(:)
    double precision, allocatable :: yq(:,:,:), upq(:,:)

    call ecp_g_free()
    status = 1
    nquad = 0
    if (lmax_l < 0 .or. lambda_max < 0 .or. pmax < 0) return
    if (mode /= ecp_g_mode_analytic .and. mode /= ecp_g_mode_quad &
        .and. mode /= ecp_g_mode_hybrid) return

    g_lmax = lmax_l
    g_lammax = lambda_max
    g_pmax = pmax

    ! p triples, p1+p2+p3 <= pmax
    g_np = (pmax+1)*(pmax+2)*(pmax+3)/6
    allocate(g_ptri(3,g_np))
    allocate(g_pmap(0:pmax,0:pmax,0:pmax))
    allocate(g_pstart(0:g_np))
    g_pmap(:,:,:) = 0
    ip = 0
    do k = 0, pmax
      do p1 = 0, k
        do p2 = 0, k-p1
          p3 = k-p1-p2
          ip = ip+1
          g_ptri(1,ip) = p1
          g_ptri(2,ip) = p2
          g_ptri(3,ip) = p3
          g_pmap(p1,p2,p3) = ip
        end do
      end do
    end do

    ! count blocks and values
    nblk = 0
    nval = 0
    do ip = 1, g_np
      k = g_ptri(1,ip)+g_ptri(2,ip)+g_ptri(3,ip)
      do l = 0, lmax_l
        lam_lo = max(l-k,0)
        lam_hi = min(l+k,lambda_max)
        do lam = lam_lo, lam_hi
          if (.not.ecp_g_allowed(l,lam,k)) cycle
          nblk = nblk+1
          nval = nval+(2*l+1)*(2*lam+1)
        end do
      end do
    end do

    g_nblk = nblk
    g_nval = nval
    allocate(g_pidx(nblk), g_l(nblk), g_lam(nblk), g_off(nblk))
    allocate(g_val(nval))

    ! ---- the product rule, when some entry will use it ----
    if (mode /= ecp_g_mode_analytic) then
      deg = pmax+lmax_l+lambda_max
      nct = (deg+3)/2
      nphi = deg+2
      if (nct_in > 0) nct = nct_in
      if (nphi_in > 0) nphi = nphi_in
      if (nct < 1) nct = 1
      if (nphi < 1) nphi = 1
      lmax_y = max(lmax_l,lambda_max)
      nu = nct*nphi
      nquad = nu
      allocate(xg(nct), wg(nct), uq(3,nu), wq(nu))
      call ecp_gl_nodes(nct, xg, wg)
      iq = 0
      do i = 1, nct
        t = max(0.d0,1.d0-xg(i)*xg(i))
        t = sqrt(t)
        do j = 1, nphi
          iq = iq+1
          uq(1,iq) = t*cos(ecp_twopi*dble(j-1)/dble(nphi))
          uq(2,iq) = t*sin(ecp_twopi*dble(j-1)/dble(nphi))
          uq(3,iq) = xg(i)
          ! sum of the weights is 1, so int dOmega f = 4 pi sum_j w_j f_j
          wq(iq) = wg(i)/dble(2*nphi)
        end do
      end do
      allocate(yq(0:lmax_y,-lmax_y:lmax_y,nu))
      do iq = 1, nu
        call ecp_ylm_all(lmax_y, uq(:,iq), yq(:,:,iq))
      end do
      allocate(upq(nu,g_np))
      do ip = 1, g_np
        do iq = 1, nu
          t = wq(iq)
          do d = 1, 3
            t = t*uq(d,iq)**g_ptri(d,ip)
          end do
          upq(iq,ip) = t
        end do
      end do
      deallocate(xg, wg, uq, wq)
    end if

    ! fill
    ib = 0
    off = 1
    do ip = 1, g_np
      p1 = g_ptri(1,ip)
      p2 = g_ptri(2,ip)
      p3 = g_ptri(3,ip)
      k = p1+p2+p3
      g_pstart(ip-1) = ib+1
      do l = 0, lmax_l
        lam_lo = max(l-k,0)
        lam_hi = min(l+k,lambda_max)
        do lam = lam_lo, lam_hi
          if (.not.ecp_g_allowed(l,lam,k)) cycle
          ib = ib+1
          g_pidx(ib) = ip
          g_l(ib) = l
          g_lam(ib) = lam
          g_off(ib) = off
          npt = (2*l+1)*(2*lam+1)
          if (mode == ecp_g_mode_analytic .or. &
              (mode == ecp_g_mode_hybrid .and. k+l+lam <= deg_max)) then
            do mu = -lam, lam
              do m = -l, l
                val = ecp_bigI(lam,mu,l,m,p1,p2,p3)
                idx = off+(m+l)+(2*l+1)*(mu+lam)
                g_val(idx) = val
              end do
            end do
          else
            do mu = -lam, lam
              do m = -l, l
                t = 0.d0
                do iq = 1, nquad
                  t = t+upq(iq,ip)*yq(l,m,iq)*yq(lam,mu,iq)
                end do
                idx = off+(m+l)+(2*l+1)*(mu+lam)
                g_val(idx) = ecp_fourpi*t
              end do
            end do
          end if
          off = off+npt
        end do
      end do
    end do
    g_pstart(g_np) = ib+1

    if (mode /= ecp_g_mode_analytic) deallocate(yq, upq)

    status = 0
  end subroutine ecp_build_g_table_ex

  integer function ecp_g_pindex(p1, p2, p3)
    !! p triple -> p index, 0 when |p| > pmax or p out of range
    implicit none
    integer, intent(in) :: p1, p2, p3

    ecp_g_pindex = 0
    if (g_np == 0) return
    if (p1 < 0 .or. p2 < 0 .or. p3 < 0) return
    if (p1 > g_pmax) return
    if (p2 > g_pmax) return
    if (p3 > g_pmax) return
    if (p1+p2+p3 > g_pmax) return
    ecp_g_pindex = g_pmap(p1,p2,p3)
  end function ecp_g_pindex

  double precision function ecp_g_get(l, m, lam, mu, p1, p2, p3)
    !! G^{lm}_{lam mu p}, 0.d0 exactly when the entry is absent
    !! (triangle/parity-forbidden, or outside the table's ranges).
    implicit none
    integer, intent(in) :: l, m, lam, mu, p1, p2, p3

    integer :: ip, ib

    ecp_g_get = 0.d0
    if (g_nblk == 0) return
    if (l < 0 .or. lam < 0) return
    if (l > g_lmax .or. lam > g_lammax) return
    if (iabs(m) > l .or. iabs(mu) > lam) return
    ip = ecp_g_pindex(p1,p2,p3)
    if (ip == 0) return
    do ib = g_pstart(ip-1), g_pstart(ip)-1
      if (g_l(ib) == l .and. g_lam(ib) == lam) then
        ecp_g_get = g_val(g_off(ib)+(m+l)+(2*l+1)*(mu+lam))
        return
      end if
    end do
  end function ecp_g_get

  subroutine ecp_g_info(np, nblk, nval, lmax_l, lambda_max, pmax)
    !! size of the table, for the configuration lines
    implicit none
    integer, intent(out) :: np, nblk, nval, lmax_l, lambda_max, pmax

    np = g_np
    nblk = g_nblk
    nval = g_nval
    lmax_l = g_lmax
    lambda_max = g_lammax
    pmax = g_pmax
  end subroutine ecp_g_info

  integer function ecp_g_degree_max()
    !! largest |p|+l+lam present in the table
    implicit none

    integer :: ib, k

    ecp_g_degree_max = -1
    do ib = 1, g_nblk
      k = g_ptri(1,g_pidx(ib))+g_ptri(2,g_pidx(ib))+g_ptri(3,g_pidx(ib))
      ecp_g_degree_max = max(ecp_g_degree_max,k+g_l(ib)+g_lam(ib))
    end do
  end function ecp_g_degree_max

  integer function ecp_g_block_count(p1, p2, p3)
    !! number of stored (l,lam) blocks for this p triple
    implicit none
    integer, intent(in) :: p1, p2, p3

    integer :: ip

    ecp_g_block_count = 0
    ip = ecp_g_pindex(p1,p2,p3)
    if (ip == 0) return
    ecp_g_block_count = g_pstart(ip)-g_pstart(ip-1)
  end function ecp_g_block_count

  subroutine ecp_g_block_desc(p1, p2, p3, ib, l, lam, off)
    !! descriptor of the ib-th block of this p triple: l, lam, and the
    !! 1-based offset of the element (m=-l,mu=-lam) of its dense
    !! (2l+1) x (2lam+1) rectangle in the module's value array; element
    !! (m,mu) sits at off + (m+l) + (2l+1)*(mu+lam). Task 5 reads the
    !! blocks through this and the layout, not through ecp_g_get.
    implicit none
    integer, intent(in) :: p1, p2, p3, ib
    integer, intent(out) :: l, lam, off

    integer :: ip, iblk

    l = -1
    lam = -1
    off = 0
    ip = ecp_g_pindex(p1,p2,p3)
    if (ip == 0) return
    if (ib < 1) return
    if (ib > g_pstart(ip)-g_pstart(ip-1)) return
    iblk = g_pstart(ip-1)+ib-1
    l = g_l(iblk)
    lam = g_lam(iblk)
    off = g_off(iblk)
  end subroutine ecp_g_block_desc

! ==========================================================================
!  self-checks. No I/O: each one returns measured maxima and a count of
!  failures, and the caller prints.
! ==========================================================================

  double precision function ecp_one_m_exp(u)
    !! 1 - e^{-u} for u >= 0, without cancellation: the alternating
    !! series for u < 0.1 (terms decrease, so the relative error stays at
    !! the rounding level), the direct expression above.
    implicit none
    double precision, intent(in) :: u

    integer :: k
    double precision :: t, s

    if (u >= 0.1d0) then
      ecp_one_m_exp = 1.d0 - exp(-u)
      return
    end if
    t = u
    s = u
    do k = 2, 40
      t = -t*u/dble(k)
      s = s + t
      if (abs(t) <= ecp_series_eps*abs(s)) exit
    end do
    ecp_one_m_exp = s
  end function ecp_one_m_exp

  double precision function ecp_ref_s0(z)
    !! (1-e^-2z)/(2z)
    implicit none
    double precision, intent(in) :: z

    ecp_ref_s0 = ecp_one_m_exp(2.d0*z)/(2.d0*z)
  end function ecp_ref_s0

  double precision function ecp_ref_s1(z)
    !! (1+e^-2z)/(2z) - (1-e^-2z)/(2 z^2)
    !!
    !! Evaluated directly for z >= 0.5. Below that the two terms cancel
    !! to O(z^3) out of O(z/2) and the direct form loses ~eps/z^2 in
    !! double precision (3e-13 at z=0.05), so the SAME closed form is
    !! evaluated through its exact power series
    !!    s_1(z) = e^-z sum_k z^(2k+1)/(2^k k! (2k+3)!!)
    !! which has only positive terms. The mathematics of the closed form
    !! is not changed; the independent validation of s_1 at small z comes
    !! from the legacy bessel_mod (ecp_check_s_legacy).
    implicit none
    double precision, intent(in) :: z

    integer :: k
    double precision :: t, s, z2, dd, e2

    if (z >= 0.5d0) then
      e2 = exp(-2.d0*z)
      ecp_ref_s1 = (1.d0+e2)/(2.d0*z)-(1.d0-e2)/(2.d0*z*z)
      return
    end if

    dd = 1.d0          ! (2k+3)!! at k = 0 is 3
    dd = 3.d0
    t = z/dd
    s = t
    z2 = z*z
    do k = 1, 200
      t = t*z2/(2.d0*dble(k)*dble(2*k+3))
      dd = dd*dble(2*k+3)
      s = s + t
      if (t <= ecp_series_eps*s) exit
    end do
    ecp_ref_s1 = s*exp(-z)
  end function ecp_ref_s1

  subroutine ecp_check_s_lambda(tol, maxrel0, maxrel1, nbad)
    !! Check a: s_0 and s_1 against their closed forms over
    !! z = logspace(1e-8,1e3,npt), plus f: the exact z = 0 values.
    implicit none
    double precision, intent(in) :: tol
    double precision, intent(out) :: maxrel0, maxrel1
    integer, intent(out) :: nbad

    integer, parameter :: npt = 200
    integer :: i, l
    double precision :: z, s, ref, err

    maxrel0 = 0.d0
    maxrel1 = 0.d0
    nbad = 0
    do i = 1, npt
      z = 10.d0**(-8.d0+11.d0*dble(i-1)/dble(npt-1))
      s = ecp_s_lambda(0,z)
      ref = ecp_ref_s0(z)
      err = abs(s-ref)/abs(ref)
      maxrel0 = max(maxrel0,err)
      if (err > tol) nbad = nbad+1
      s = ecp_s_lambda(1,z)
      ref = ecp_ref_s1(z)
      err = abs(s-ref)/abs(ref)
      maxrel1 = max(maxrel1,err)
      if (err > tol) nbad = nbad+1
    end do

    ! f: z = 0 exactly
    if (ecp_s_lambda(0,0.d0) /= 1.d0) nbad = nbad+1
    do l = 1, ecp_lmax_s
      if (ecp_s_lambda(l,0.d0) /= 0.d0) nbad = nbad+1
    end do
  end subroutine ecp_check_s_lambda

  subroutine ecp_check_s_regimes(tol, maxrel, nbad)
    !! Neither a spec check nor a duplication: the series engine and the
    !! closed form are compared over the range where both are accurate
    !! (8 <= z <= 200), which catches a wrong switch or a wrong constant
    !! in either of them.
    implicit none
    double precision, intent(in) :: tol
    double precision, intent(out) :: maxrel
    integer, intent(out) :: nbad

    integer, parameter :: npt = 60
    integer :: i, l
    double precision :: z, a, b, err

    maxrel = 0.d0
    nbad = 0
    do i = 1, npt
      z = 16.d0*25.d0**(dble(i-1)/dble(npt-1))
      do l = 0, ecp_lmax_s
        a = ecp_s_series(l,z)
        b = ecp_s_closed(l,z)
        err = abs(a-b)/max(abs(b),1.d-300)
        maxrel = max(maxrel,err)
        if (err > tol) nbad = nbad+1
      end do
    end do
  end subroutine ecp_check_s_regimes

  subroutine ecp_check_s_spec_form(maxdev0, maxdev1)
    !! The two closed forms as the spec writes them, measured against this
    !! module over z = 0.5..1e3:
    !!   maxdev0 = max | spec_s0(z)/s_0(z) - 1 |
    !!   maxdev1 = max | spec_s1(z)/(-z*s_1(z)) - 1 |
    !! spec_s0 = (1-e^-2z)/(2z) is right.
    !! spec_s1 = (1-e^-2z)/(2z)-(1+e^-2z)/2 equals -z*s_1(z): reported,
    !! never gated, and the correct statement is ecp_ref_s1's.
    implicit none
    double precision, intent(out) :: maxdev0, maxdev1

    integer, parameter :: npt = 40
    integer :: i
    double precision :: z, s, spec

    maxdev0 = 0.d0
    maxdev1 = 0.d0
    do i = 1, npt
      z = 0.5d0*2000.d0**(dble(i-1)/dble(npt-1))
      spec = (1.d0-exp(-2.d0*z))/(2.d0*z)
      maxdev0 = max(maxdev0,abs(spec/ecp_s_lambda(0,z)-1.d0))
      spec = (1.d0-exp(-2.d0*z))/(2.d0*z)-(1.d0+exp(-2.d0*z))/2.d0
      s = -z*ecp_s_lambda(1,z)
      if (abs(s) > 1.d-12) maxdev1 = max(maxdev1,abs(spec/s-1.d0))
    end do
  end subroutine ecp_check_s_spec_form

  subroutine ecp_check_s_legacy(lmax, tol, zmax, maxrel, ncmp, nbad)
    !! Check b: s_l(z) against the legacy bessel_mod, l = 0..12, over
    !! z = logspace(1e-6,zmax,npt).
    !!
    !! bessel_mod(X,N) is the UNSCALED modified spherical Bessel
    !! function i_n(x): for x <= 0.8 it sums the truncated series
    !! bessel_mod_exp = x^n sum_{k=0}^{10} (x^2/2)^k/(k! (2n+2k+1)!!)
    !! (verified: it returns i_0(0)=1 and i_1(x)~x/3), and above 0.8 it
    !! recurses UPWARDS from i_0 = sinh x/x and i_1 = (x cosh x - sinh
    !! x)/x^2. Both routes are i_n(x), with NO e^{-x} folding: the
    !! comparison is therefore against bessel_mod(z,l)*exp(-z), and it
    !! is independent of this module's series (different coefficients,
    !! different summation, and the e^{-z} applied afterwards).
    !! The upward recursion amplifies error with l and z and overflows
    !! for z >~ 700, and bessel_mod_exp is truncated at k = 10 so it is
    !! only accurate for x <= 0.8: only the points where the legacy value
    !! is finite and representable are compared, and (lmax,zmax) select
    !! the region where it is valid. MEASURED (this tree, 2026-12-14):
    !! over z = 1e-6..1e3 the legacy is accurate to 1e-15 for l <= 1,
    !! 1.6e-14 at l = 2, 7.6e-13 at l = 3, 6.3e-11 at l = 4, 1.4e-6 at
    !! l = 6 and O(1) (garbage) for l >= 8; below x = 0.8 it is the
    !! truncated series and accurate for every l (use zmax = 0.75 and not
    !! 0.8: at the branch boundary one ulp moves the point into the
    !! unstable recursion, whose error is amplified by (2n/x)^n). So the
    !! gated calls use (lmax=12, zmax=0.75) and (lmax=2, zmax=1e3); the
    !! wider call is reported, never gated.
    implicit none
    integer, intent(in) :: lmax
    double precision, intent(in) :: tol, zmax
    double precision, intent(out) :: maxrel
    integer, intent(out) :: ncmp, nbad

    integer, parameter :: npt = 60
    integer :: i, l
    double precision :: z, s, ref, err
    ! pseudopot.f90's bessel_mod(X,N): X is the argument, N the order,
    ! and it is i_N(X) UNSCALED (no e^{-X} folding)
    double precision, external :: bessel_mod

    maxrel = 0.d0
    ncmp = 0
    nbad = 0
    do i = 1, npt
      z = 10.d0**(-6.d0+(dlog10(zmax)+6.d0)*dble(i-1)/dble(npt-1))
      do l = 0, min(lmax,ecp_lmax_s)
        ref = bessel_mod(z,l)*exp(-z)
        if (.not.(ref > 0.d0)) cycle
        if (ref /= ref) cycle
        if (ref > 1.d100) cycle
        s = ecp_s_lambda(l,z)
        err = abs(s-ref)/ref
        if (err > maxrel) maxrel = err
        ncmp = ncmp+1
      end do
    end do
    ! counted after the loop: with -Ofast the two accumulations of a
    ! vectorised loop can disagree (measured), the maximum alone cannot
    if (maxrel > tol) nbad = 1
  end subroutine ecp_check_s_legacy

  subroutine ecp_check_ylm(n, u, w, maxabs_exp, maxabs_orth, nbad)
    !! Validate the check route's Y_lm before trusting it for G:
    !!  - ecp_ylm_all against the explicit cartesian formulas, l <= 3;
    !!  - orthonormality on the rule: |4 pi sum_i w_i Y_lm Y_l'm' -
    !!    delta| <= tol, which needs degree 2*l <= rule degree.
    implicit none
    integer, intent(in) :: n
    double precision, intent(in) :: u(3,n), w(n)
    double precision, intent(out) :: maxabs_exp, maxabs_orth
    integer, intent(out) :: nbad

    integer :: i, l, m, lp, mp, lmax_c
    double precision :: y(0:3,-3:3), accu, val, err

    maxabs_exp = 0.d0
    maxabs_orth = 0.d0
    nbad = 0
    do i = 1, n
      call ecp_ylm_all(3, u(:,i), y)
      do l = 0, 3
        do m = -l, l
          val = ecp_ylm_explicit(l,m,u(:,i))
          err = abs(val-y(l,m))
          maxabs_exp = max(maxabs_exp,err)
        end do
      end do
    end do
    if (maxabs_exp > 1.d-13) nbad = nbad+1

    lmax_c = min(g_lmax,g_lammax)
    lmax_c = min(lmax_c,6)
    if (lmax_c >= 0) then
      do l = 0, lmax_c
        do m = -l, l
          do lp = 0, lmax_c
            do mp = -lp, lp
              accu = 0.d0
              do i = 1, n
                accu = accu + w(i)*ecp_ylm_unit(l,m,u(:,i)) &
                    *ecp_ylm_unit(lp,mp,u(:,i))
              end do
              accu = accu*ecp_fourpi
              if (l == lp .and. m == mp) accu = accu-1.d0
              maxabs_orth = max(maxabs_orth,abs(accu))
            end do
          end do
        end do
      end do
      if (maxabs_orth > 1.d-13) nbad = nbad+1
    end if
  end subroutine ecp_check_ylm

  subroutine ecp_check_g_lebedev(n, u, w, maxdeg, maxabs8, maxabs16, &
      maxabs, ncmp, nbad, gdeg_reached)
    !! Check c: every stored entry with |p|+l+lam <= maxdeg (the rule's
    !! degree) against the independent quadrature
    !!    4 pi sum_i w_i u_i^p Y_lm(u_i) Y_lam mu(u_i)
    !! with Y_lm from ecp_ylm_all (a recurrence, while G uses the
    !! monomial algebra: genuinely different code paths). Entries above
    !! maxdeg are skipped, and gdeg_reached reports the largest degree
    !! actually compared.
    !!
    !! The maxima are reported in three degree bands (<= 8, 9..16, >= 17)
    !! because the attainable agreement degrades with the degree; see the
    !! ecp_tol_g_leb8/16/leb parameters. nbad counts the entries whose
    !! deviation exceeds their band's bound.
    implicit none
    integer, intent(in) :: n, maxdeg
    double precision, intent(in) :: u(3,n), w(n)
    double precision, intent(out) :: maxabs8, maxabs16, maxabs
    integer, intent(out) :: ncmp, nbad, gdeg_reached

    integer :: i, ip, ib, l, lam, m, mu, k, p1, p2, p3, lmax_c, il, jl
    integer :: deg
    double precision, allocatable :: yg(:,:), up(:)
    double precision, allocatable :: ytmp(:,:)
    double precision :: accu, val, err

    maxabs8 = 0.d0
    maxabs16 = 0.d0
    maxabs = 0.d0
    ncmp = 0
    nbad = 0
    gdeg_reached = -1

    lmax_c = max(g_lmax,g_lammax)
    allocate(yg(n,0:(lmax_c+1)**2-1))
    allocate(ytmp(0:lmax_c,-lmax_c:lmax_c))
    allocate(up(n))
    do i = 1, n
      call ecp_ylm_all(lmax_c, u(:,i), ytmp)
      do l = 0, lmax_c
        il = l*l+l
        do m = -l, l
          yg(i,il+m) = ytmp(l,m)
        end do
      end do
    end do

    do ip = 1, g_np
      p1 = g_ptri(1,ip)
      p2 = g_ptri(2,ip)
      p3 = g_ptri(3,ip)
      k = p1+p2+p3
      do i = 1, n
        up(i) = u(1,i)**p1*u(2,i)**p2*u(3,i)**p3
      end do
      do ib = g_pstart(ip-1), g_pstart(ip)-1
        l = g_l(ib)
        lam = g_lam(ib)
        deg = k+l+lam
        if (deg > maxdeg) cycle
        gdeg_reached = max(gdeg_reached,deg)
        il = l*l+l
        jl = lam*lam+lam
        do mu = -lam, lam
          do m = -l, l
            accu = 0.d0
            do i = 1, n
              accu = accu + w(i)*up(i)*yg(i,il+m)*yg(i,jl+mu)
            end do
            accu = accu*ecp_fourpi
            val = ecp_g_get(l,m,lam,mu,p1,p2,p3)
            err = abs(accu-val)
            if (deg <= 8) then
              maxabs8 = max(maxabs8,err)
              if (err > ecp_tol_g_leb8) nbad = nbad+1
            else if (deg <= 16) then
              maxabs16 = max(maxabs16,err)
              if (err > ecp_tol_g_leb16) nbad = nbad+1
            else
              maxabs = max(maxabs,err)
              if (err > ecp_tol_g_leb) nbad = nbad+1
            end if
            ncmp = ncmp+1
          end do
        end do
      end do
    end do

    deallocate(yg, ytmp, up)
  end subroutine ecp_check_g_lebedev

  subroutine ecp_check_g_closed(pmax_test, maxabs, ncmp, nbad)
    !! Check d: the lam = mu = 0 closed form G^{00}_{00p} = Omega_p/(4 pi)
    !! for EVERY p triple with |p| <= pmax_test, i.e. up to degree
    !! pmax_test, well past any Lebedev rule; plus the same entries as
    !! stored in the table (which checks the layout and the lookup).
    implicit none
    integer, intent(in) :: pmax_test
    double precision, intent(out) :: maxabs
    integer, intent(out) :: ncmp, nbad

    integer :: p1, p2, p3, np
    double precision :: expect, got
    double precision, allocatable :: om(:)

    maxabs = 0.d0
    ncmp = 0
    nbad = 0
    np = 0
    do p1 = 0, pmax_test
      do p2 = 0, pmax_test-p1
        do p3 = 0, pmax_test-p1-p2
          np = np+1
        end do
      end do
    end do
    allocate(om(np))

    np = 0
    do p1 = 0, pmax_test
      do p2 = 0, pmax_test-p1
        do p3 = 0, pmax_test-p1-p2
          np = np+1
          om(np) = ecp_omega_p(p1,p2,p3)
          expect = om(np)/ecp_fourpi
          got = ecp_bigI(0,0,0,0,p1,p2,p3)
          maxabs = max(maxabs,abs(got-expect))
          ncmp = ncmp+1
        end do
      end do
    end do

    ! the same entries through the table, for the |p| range it holds
    do p1 = 0, g_pmax
      do p2 = 0, g_pmax-p1
        do p3 = 0, g_pmax-p1-p2
          expect = ecp_omega_p(p1,p2,p3)/ecp_fourpi
          got = ecp_g_get(0,0,0,0,p1,p2,p3)
          maxabs = max(maxabs,abs(got-expect))
          ncmp = ncmp+1
        end do
      end do
    end do

    if (maxabs > ecp_tol_g_closed) nbad = 1
    deallocate(om)
  end subroutine ecp_check_g_closed

  subroutine ecp_check_g_zeros(nbad, ncmp, nstored_zero, maxdiag)
    !! Check e: (i) no stored block violates the selection rule;
    !! (ii) ecp_g_get is exactly 0 for a full sweep of forbidden
    !! (l,lam,k) with l,lam <= 6 and every |p| <= pmax;
    !! (iii) for |p| = 0, G^{lm}_{lam mu 0} = delta_llam delta_mmu. The
    !! lam /= l entries are structurally absent and are exactly 0; inside
    !! the lam = l block the identity holds to the rounding of the moved
    !! expansion (measured |G-delta|: 1.1e-16 at l=0, 8e-13 at l=8,
    !! 2.2e-11 at l=10, 8e-13 for an off-diagonal entry at l=10), so that
    !! block is tested against the banded bound.
    implicit none
    integer, intent(out) :: nbad, ncmp, nstored_zero
    double precision, intent(out) :: maxdiag

    integer :: ib, l, lam, m, mu, k, p1, p2, p3, lc, deg
    double precision :: val, tol

    nbad = 0
    ncmp = 0
    nstored_zero = 0
    maxdiag = 0.d0

    ! (i) the table itself
    do ib = 1, g_nblk
      k = g_ptri(1,g_pidx(ib))+g_ptri(2,g_pidx(ib))+g_ptri(3,g_pidx(ib))
      l = g_l(ib)
      lam = g_lam(ib)
      if (.not.ecp_g_allowed(l,lam,k)) nbad = nbad+1
      do mu = -lam, lam
        do m = -l, l
          ncmp = ncmp+1
          if (g_val(g_off(ib)+(m+l)+(2*l+1)*(mu+lam)) == 0.d0) then
            nstored_zero = nstored_zero+1
          end if
        end do
      end do
    end do

    ! (ii) forbidden entries read back as exact zeros
    lc = min(6,g_lmax,g_lammax)
    do p1 = 0, g_pmax
      do p2 = 0, g_pmax-p1
        do p3 = 0, g_pmax-p1-p2
          k = p1+p2+p3
          do l = 0, lc
            do lam = 0, lc
              if (ecp_g_allowed(l,lam,k)) cycle
              do m = -l, l
                do mu = -lam, lam
                  ncmp = ncmp+1
                  if (ecp_g_get(l,m,lam,mu,p1,p2,p3) /= 0.d0) then
                    nbad = nbad+1
                  end if
                end do
              end do
            end do
          end do
        end do
      end do
    end do

    ! (iii) |p| = 0 is the identity
    lc = min(g_lmax,g_lammax)
    do l = 0, lc
      deg = 2*l
      if (deg <= 8) then
        tol = ecp_tol_g_leb8
      else if (deg <= 16) then
        tol = ecp_tol_g_leb16
      else
        tol = ecp_tol_g_leb
      end if
      do m = -l, l
        ncmp = ncmp+1
        val = ecp_g_get(l,m,l,m,0,0,0)
        maxdiag = max(maxdiag,abs(val-1.d0))
        if (abs(val-1.d0) > tol) nbad = nbad+1
        do mu = -l, l
          if (mu == m) cycle
          ncmp = ncmp+1
          val = ecp_g_get(l,m,l,mu,0,0,0)
          maxdiag = max(maxdiag,abs(val))
          if (abs(val) > tol) nbad = nbad+1
        end do
      end do
      do lam = 0, g_lammax
        if (lam == l) cycle
        ncmp = ncmp+1
        if (ecp_g_get(l,0,lam,0,0,0,0) /= 0.d0) nbad = nbad+1
      end do
    end do
  end subroutine ecp_check_g_zeros

  subroutine ecp_check_g_symmetry(maxabs, ncmp, nbad)
    !! G is symmetric in (l,m) <-> (lam,mu), but the moved bigI handles
    !! the two orderings through DIFFERENT sign branches, so comparing
    !! them tests the nine branches against each other. It needs no
    !! quadrature, hence it also covers |p|+l+lam > 21.
    !! Entries: every block, with the reduced (m,mu) set, plus every
    !! (m,mu) of the blocks with l,lam <= 3 (both signs always present).
    !! Pairs whose reversed (lam,l) falls outside the table's rectangle
    !! are skipped: the table is l <= lmax_l by lam <= lambda_max, which
    !! is not symmetric in general.
    implicit none
    double precision, intent(out) :: maxabs
    integer, intent(out) :: ncmp, nbad

    integer :: ip, ib, l, lam, m, mu, k, p1, p2, p3, i, j
    integer :: msel(5), musel(5), nmsel, nmusel
    double precision :: a, b

    maxabs = 0.d0
    ncmp = 0
    nbad = 0
    do ip = 1, g_np
      p1 = g_ptri(1,ip)
      p2 = g_ptri(2,ip)
      p3 = g_ptri(3,ip)
      k = p1+p2+p3
      do ib = g_pstart(ip-1), g_pstart(ip)-1
        l = g_l(ib)
        lam = g_lam(ib)
        if (lam > g_lmax .or. l > g_lammax) cycle
        call ecp_msel(l,msel,nmsel)
        call ecp_msel(lam,musel,nmusel)
        if (l <= 3 .and. lam <= 3) then
          do mu = -lam, lam
            do m = -l, l
              a = ecp_g_get(l,m,lam,mu,p1,p2,p3)
              b = ecp_g_get(lam,mu,l,m,p1,p2,p3)
              maxabs = max(maxabs,abs(a-b))
              ncmp = ncmp+1
              if (abs(a-b) > ecp_tol_g_leb) nbad = nbad+1
            end do
          end do
        else
          do i = 1, nmsel
            do j = 1, nmusel
              a = ecp_g_get(l,msel(i),lam,musel(j),p1,p2,p3)
              b = ecp_g_get(lam,musel(j),l,msel(i),p1,p2,p3)
              maxabs = max(maxabs,abs(a-b))
              ncmp = ncmp+1
              if (abs(a-b) > ecp_tol_g_leb) nbad = nbad+1
            end do
          end do
        end if
      end do
    end do
  end subroutine ecp_check_g_symmetry

  subroutine ecp_check_g_legacy(tol, maxrel, maxabs, ncmp, nbad, &
      ngt21, ibad, mbad, lambdabad, mubad, p1bad, p2bad, p3bad)
    !! The copy check, only possible while pseudopot.f90 is alive: the
    !! table against the LEGACY bigI, entry by entry.
    !!
    !! Sample (documented selection, deterministic):
    !!  1 every stored block with k+l+lam >= 22 (only a wide table can
    !!    hold those: they are where the Lebedev check cannot follow),
    !!  2 for each total degree k = 0..pmax the representative p = (k,0,0)
    !!    and the block of largest allowed lam for every l (power classes),
    !!  3 the exhaustive corner l,lam <= 3 with every (m,mu) and every p.
    !! In 1 and 2 the (m,mu) pairs are reduced to
    !! {-l,-1,0,1,l} x {-lam,-1,0,1,lam}, which always holds both signs.
    !!
    !! The two functions are built from the same source text, so the
    !! expected agreement is bit-identity; tol = 1e-15 relative covers a
    !! compiler reassociating between the two compilation units.
    !! The first offending entry, if any, is returned for the report.
    implicit none
    double precision, intent(in) :: tol
    double precision, intent(out) :: maxrel, maxabs
    integer, intent(out) :: ncmp, nbad, ngt21
    integer, intent(out) :: ibad, mbad, lambdabad, mubad
    integer, intent(out) :: p1bad, p2bad, p3bad

    integer :: ip, ib, l, lam, m, mu, k, p1, p2, p3, i
    integer :: msel(5), musel(5), nmsel, nmusel, lammax_here
    double precision :: a, b, err
    maxrel = 0.d0
    maxabs = 0.d0
    ncmp = 0
    nbad = 0
    ngt21 = 0
    ibad = -1
    mbad = 0
    lambdabad = 0
    mubad = 0
    p1bad = 0
    p2bad = 0
    p3bad = 0

    ! ---- 3: exhaustive low-l corner
    do ip = 1, g_np
      p1 = g_ptri(1,ip)
      p2 = g_ptri(2,ip)
      p3 = g_ptri(3,ip)
      do ib = g_pstart(ip-1), g_pstart(ip)-1
        l = g_l(ib)
        lam = g_lam(ib)
        if (l > 3 .or. lam > 3) cycle
        do mu = -lam, lam
          do m = -l, l
            call ecp_cmp_entry(p1,p2,p3,l,m,lam,mu,tol,maxrel,maxabs, &
                ncmp,nbad,ibad,mbad,lambdabad,mubad,p1bad,p2bad,p3bad)
          end do
        end do
      end do
    end do

    ! ---- 1 and 2: reduced (m,mu) sets
    do ip = 1, g_np
      p1 = g_ptri(1,ip)
      p2 = g_ptri(2,ip)
      p3 = g_ptri(3,ip)
      k = p1+p2+p3
      lammax_here = -1
      do ib = g_pstart(ip-1), g_pstart(ip)-1
        l = g_l(ib)
        lam = g_lam(ib)
        if (lam > g_lmax .or. l > g_lammax) cycle
        call ecp_msel(l,msel,nmsel)
        call ecp_msel(lam,musel,nmusel)
        if (k+l+lam >= 22) then
          ngt21 = ngt21+1
          do mu = 1, nmusel
            do m = 1, nmsel
              call ecp_cmp_entry(p1,p2,p3,l,msel(m),lam,musel(mu), &
                  tol,maxrel,maxabs,ncmp,nbad,ibad,mbad,lambdabad, &
                  mubad,p1bad,p2bad,p3bad)
            end do
          end do
        end if
        ! power-class representative p = (k,0,0): the largest-lam block
        if (p1 == k .and. p2 == 0 .and. p3 == 0) then
          if (lam > lammax_here) then
            lammax_here = lam
            do mu = 1, nmusel
              do m = 1, nmsel
                call ecp_cmp_entry(p1,p2,p3,l,msel(m),lam,musel(mu), &
                    tol,maxrel,maxabs,ncmp,nbad,ibad,mbad,lambdabad, &
                    mubad,p1bad,p2bad,p3bad)
              end do
            end do
          end if
        end if
      end do
    end do
  end subroutine ecp_check_g_legacy

  subroutine ecp_msel(l, sel, nsel)
    !! {-l,-1,0,1,l}, deduplicated, both signs always present (at most
    !! 5 values: sel must be dimensioned 5, not -2:2)
    implicit none
    integer, intent(in) :: l
    integer, intent(out) :: sel(5), nsel

    integer :: i, v, j
    logical :: seen

    nsel = 0
    do i = 1, 5
      select case (i)
      case (1)
        v = -l
      case (2)
        v = -1
      case (3)
        v = 0
      case (4)
        v = 1
      case (5)
        v = l
      end select
      if (iabs(v) > l) cycle
      seen = .false.
      do j = 1, nsel
        if (sel(j) == v) seen = .true.
      end do
      if (seen) cycle
      nsel = nsel+1
      sel(nsel) = v
    end do
  end subroutine ecp_msel

  subroutine ecp_cmp_entry(p1, p2, p3, l, m, lam, mu, tol, maxrel, &
      maxabs, ncmp, nbad, ibad, mbad, lambdabad, mubad, p1bad, p2bad, &
      p3bad)
    !! one table-vs-legacy comparison
    implicit none
    integer, intent(in) :: p1, p2, p3, l, m, lam, mu
    double precision, intent(in) :: tol
    double precision, intent(inout) :: maxrel, maxabs
    integer, intent(inout) :: ncmp, nbad, ibad, mbad, lambdabad, mubad
    integer, intent(inout) :: p1bad, p2bad, p3bad

    double precision :: a, b
    integer :: nbad0
    double precision, external :: bigI

    a = ecp_g_get(l,m,lam,mu,p1,p2,p3)
    b = bigI(lam,mu,l,m,p1,p2,p3)
    nbad0 = nbad
    call ecp_cmp_values(a, b, tol, maxrel, maxabs, ncmp, nbad)
    if (nbad > nbad0 .and. ibad < 0) then
      ibad = l
      mbad = m
      lambdabad = lam
      mubad = mu
      p1bad = p1
      p2bad = p2
      p3bad = p3
    end if
  end subroutine ecp_cmp_entry

  subroutine ecp_cmp_values(a, b, tol, maxrel, maxabs, ncmp, nbad)
    !! The comparison gate of the legacy copy check, on two values.
    !!
    !! It is RELATIVE, with an absolute floor for entries that are zero
    !! to within 1e-8 (a relative test on an exact zero would be
    !! vacuous): an entry is bad when
    !!    |a-b| > tol |b|     if |b| > 1e-8
    !!    |a-b| > tol         otherwise
    !! and the reported deviation is the same normalised quantity, so a
    !! transcription slip, which is O(1) relative or turns a non-zero
    !! entry into an exact zero, is flagged, while two ulp of -Ofast
    !! reassociation between compilation units are not.
    !! ecp_check_g_legacy_negative exercises this gate on fabricated
    !! pairs, including one at the reassociation level.
    implicit none
    double precision, intent(in) :: a, b, tol
    double precision, intent(inout) :: maxrel, maxabs
    integer, intent(inout) :: ncmp, nbad

    double precision :: err, rel

    err = abs(a-b)
    maxabs = max(maxabs,err)
    if (abs(b) > 1.d-8) then
      rel = err/abs(b)
    else
      rel = err
    end if
    maxrel = max(maxrel,rel)
    ncmp = ncmp+1
    if (rel > tol) nbad = nbad+1
  end subroutine ecp_cmp_values

  subroutine ecp_check_g_legacy_negative(tol, ndetected, ntolerated, &
      nmiss, ncmp, firstbad)
    !! Self-test of the gate above, on fabricated pairs built from a real
    !! table entry (l=1,m=0,lam=1,mu=0,p=0, whose value is exactly 1 by
    !! the p = 0 identity). Four cases, two of which MUST be flagged and
    !! two of which must not:
    !!   1 the value itself                      -> tolerated
    !!   2 the value itself times (1+2e-15)      -> tolerated (ulp level,
    !!                                             the -Ofast noise band)
    !!   3 the value itself plus 1 (100 % error) -> DETECTED
    !!   4 zero instead of a non-zero entry      -> DETECTED
    !! nmiss counts the cases whose verdict is wrong; firstbad names the
    !! first one (0 when none).
    implicit none
    double precision, intent(in) :: tol
    integer, intent(out) :: ndetected, ntolerated, nmiss, ncmp, firstbad

    integer :: nbad
    double precision :: a, b, mrel, mabs

    ndetected = 0
    ntolerated = 0
    nmiss = 0
    ncmp = 0
    firstbad = 0
    a = ecp_g_get(1,0,1,0,0,0,0)
    if (a == 0.d0) then
      ! the table does not hold that entry: nothing to test
      nmiss = -1
      return
    end if

    mrel = 0.d0
    mabs = 0.d0
    nbad = 0
    b = a
    call ecp_cmp_values(a,b,tol,mrel,mabs,ncmp,nbad)
    if (nbad == 0) then
      ntolerated = ntolerated+1
    else
      nmiss = nmiss+1
      if (firstbad == 0) firstbad = 1
    end if

    mrel = 0.d0
    mabs = 0.d0
    nbad = 0
    b = a*(1.d0+2.d-15)
    call ecp_cmp_values(a,b,tol,mrel,mabs,ncmp,nbad)
    if (nbad == 0) then
      ntolerated = ntolerated+1
    else
      nmiss = nmiss+1
      if (firstbad == 0) firstbad = 2
    end if

    mrel = 0.d0
    mabs = 0.d0
    nbad = 0
    b = a+1.d0
    call ecp_cmp_values(a,b,tol,mrel,mabs,ncmp,nbad)
    if (nbad > 0) then
      ndetected = ndetected+1
    else
      nmiss = nmiss+1
      if (firstbad == 0) firstbad = 3
    end if

    mrel = 0.d0
    mabs = 0.d0
    nbad = 0
    b = 0.d0
    call ecp_cmp_values(a,b,tol,mrel,mabs,ncmp,nbad)
    if (nbad > 0) then
      ndetected = ndetected+1
    else
      nmiss = nmiss+1
      if (firstbad == 0) firstbad = 4
    end if
  end subroutine ecp_check_g_legacy_negative

! ==========================================================================
!  task 4: the one-centre projection Phi_i,lm, the radial rule, and the
!  assembly of the two AO matrices
! ==========================================================================
!
! Phi_i,lm(r) = int dOmega chi_i(r u) Y_lm(u),  u = (x - C)/r  (|u| = 1)
!
! For ONE primitive (alpha, a = ao_power(i,:)) and ONE centre C, with
! A' = A - C, dA = |A'|:
!
!   chi_i(r u) = e^{-alpha (r^2 + dA^2 - 2 r u.A')} (r u - A')^a
!              = e^{-alpha (r-dA)^2} sum_{p<=a} B_p r^|p| (-A')^{a-p} u^p
!                * e^{2 alpha dA r (u.Ahat' - 1)}
!   e^{2 alpha dA r u.Ahat'} = 4 pi sum_{lam,mu} i_lam(z) Y_lam mu(u)
!                              Y_lam mu(Ahat'),   z = 2 alpha dA r
!
! so, with s_lam = i_lam e^{-z} and G^{lm}_{lam mu p} = int u^p Y_lm Y_lam mu:
!
!   Phi_i,lm(r) = 4 pi e^{-alpha (r-dA)^2} sum_{p<=a} B_p r^|p| (-A')^{a-p}
!                 sum_lam s_lam(z) sum_mu Y_lam mu(Ahat') G^{lm}_{lam mu p}
!
! B_p = prod_d binom(a_d,p_d). This is the spec's formula, verbatim.
!
! Special case dA = 0 (the AO sits ON the centre): z = 0, so only lam = 0
! survives with s_0(0) = 1, and 4 pi s_0(0) Y_00 = sqrt(4 pi); Y_lam mu
! is NOT evaluated, Ahat' being undefined. The (-A')^{a-p} factor then
! vanishes for every p but p = a (0**0 = 1), which the code does not
! special-case: it relies on x**0 = 1 including x = 0.
!
! Factorization used by the code (same value, far fewer flops):
!
!   u2[l,m ; k,lam] = 4 pi sum_{|p| = k} B_p (-A')^{a-p}
!                     sum_mu Y_lam mu(Ahat') G^{lm}_{lam mu p}
!   X[ k,lam ; r ]  = r^k s_lam(2 alpha dA r) e^{-alpha (r-dA)^2}
!   Phi_i,lm(r)     = sum_{k,lam} u2[l,m;k,lam] X[k,lam;r]
!
! u2 depends on the geometry (A - C) only, NOT on the exponent, so it is
! built once per (AO, centre) and reused by every primitive; X depends on
! alpha, so it is built per primitive. Both are dense and tiny: u2 is
! (lmax+1)^2 x (|a|+1)(lam_max+1), X is that by the number of r nodes.
!
! Note Phi is NOT uniformly accurate in r: the angular expansion is
! truncated at lam_max and its error grows with z = 2 alpha dA r (it is
! converged only for lam_max well above z). Wherever z is large,
! e^{-alpha (r-dA)^2} is exponentially small, which is what makes the
! truncation harmless in the integral; the quadrature check therefore
! stays in the regime z <= 5, where lam_max = 24 is converged to 1e-16.
!
! Radial rule: Gauss-Legendre on [0,R_C], the integrand being entire in r
! (every ECP term is Gaussian-damped, including the r^-1 one, so r^2 w(r)
! is regular at 0). R_C = max over the centre's terms of sqrt(rc/zeta),
! where rc is the caller's parameter (the spec's 45).
!
! Assembly: for one centre, one r-chunk and one (l,m), the projections of
! all AOs are stacked in P(i, ir, lm) and the (l,m) contributes
! U diag(r^2 w) U^T, one dgemm per (l,m). "local" sums every l <= l_loc
! with w = v_loc, "non-local" sums l <= l_nl with w = v_l: the same
! projections feed both matrices. OpenMP splits the output rows only (no
! atomics, no per-thread matrices, and the summation order of every
! element is fixed inside the BLAS call, hence reproducible).

  integer function ecp_nlm(lmax)
    !! number of (l,m) pairs for l = 0..lmax
    implicit none
    integer, intent(in) :: lmax
    ecp_nlm = (lmax+1)*(lmax+1)
  end function ecp_nlm

  integer function ecp_lm_index(l, m)
    !! 1-based index of (l,m) in the packed projection arrays:
    !! idx = l*(l+1)+m+1, so 1 <= idx <= (lmax+1)^2
    implicit none
    integer, intent(in) :: l, m
    ecp_lm_index = l*(l+1)+m+1
  end function ecp_lm_index

! ==========================================================================
!  Gauss-Legendre rule
! ==========================================================================

  subroutine ecp_gl_nodes(n, x, w)
    !! n-point Gauss-Legendre rule on [-1,1] (Newton on P_n).
    implicit none
    integer, intent(in) :: n
    double precision, intent(out) :: x(n), w(n)

    integer :: i, j, iter, m
    double precision :: p1, p2, p3, pp, z, z1

    if (n < 1) return
    m = (n+1)/2
    do i = 1, m
      z = cos(ecp_pi*(dble(i)-0.25d0)/(dble(n)+0.5d0))
      pp = 1.d0
      do iter = 1, 100
        p1 = 1.d0
        p2 = 0.d0
        do j = 1, n
          p3 = p2
          p2 = p1
          p1 = ((2.d0*dble(j)-1.d0)*z*p2-(dble(j)-1.d0)*p3)/dble(j)
        end do
        pp = dble(n)*(z*p1-p2)/(z*z-1.d0)
        z1 = z
        z = z1-p1/pp
        if (abs(z-z1) <= 1.d-16) exit
      end do
      x(i) = z
      x(n+1-i) = -z
      w(i) = 2.d0/((1.d0-z*z)*pp*pp)
      w(n+1-i) = w(i)
    end do
  end subroutine ecp_gl_nodes

  subroutine ecp_gl_rule(n, a, b, r, wr)
    !! the same rule mapped to [a,b]: int_a^b f = sum_i wr(i) f(r(i))
    implicit none
    integer, intent(in) :: n
    double precision, intent(in) :: a, b
    double precision, intent(out) :: r(n), wr(n)

    integer :: i
    double precision :: c, x(n), w(n)

    call ecp_gl_nodes(n, x, w)
    c = 0.5d0*(b-a)
    do i = 1, n
      r(i) = a+c*(x(i)+1.d0)
      wr(i) = c*w(i)
    end do
  end subroutine ecp_gl_rule

  double precision function ecp_gamma_half(m)
    !! Gamma((m+1)/2) for an integer m >= 0, through the double factorial:
    !!   m = 2p   -> Gamma(p+1/2) = (2p-1)!! sqrt(pi) / 2^p
    !!   m = 2p+1 -> Gamma(p+1)   = p!
    implicit none
    integer, intent(in) :: m
    double precision, external :: dble_fact, fact

    integer :: p

    p = m/2
    if (mod(m,2) == 0) then
      ecp_gamma_half = dble_fact(2*p-1)*sqrt(ecp_pi)/2.d0**p
    else
      ecp_gamma_half = fact(p)
    end if
  end function ecp_gamma_half

  double precision function ecp_gauss_moment(m, gamma)
    !! I(M,gamma) = int_0^inf r^M e^{-gamma r^2} dr
    !!            = Gamma((M+1)/2) / (2 gamma^((M+1)/2)),  gamma > 0
    implicit none
    integer, intent(in) :: m
    double precision, intent(in) :: gamma

    ecp_gauss_moment = 0.d0
    if (gamma <= 0.d0) return
    ecp_gauss_moment = ecp_gamma_half(m)/(2.d0*gamma**(0.5d0*dble(m+1)))
  end function ecp_gauss_moment

  subroutine ecp_check_gl_moments(nr, maxabs, nbad)
    !! the nr-point rule on [0,1] is exact for x^k, k = 0..2nr-1:
    !! sum_i wr_i r_i^k = 1/(k+1)
    implicit none
    integer, intent(in) :: nr
    double precision, intent(out) :: maxabs
    integer, intent(out) :: nbad

    integer :: i, k
    double precision :: r(nr), wr(nr), s, e

    maxabs = 0.d0
    nbad = 0
    call ecp_gl_rule(nr, 0.d0, 1.d0, r, wr)
    do k = 0, 2*nr-1
      s = 0.d0
      do i = 1, nr
        s = s+wr(i)*r(i)**k
      end do
      e = abs(s-1.d0/dble(k+1))
      maxabs = max(maxabs,e)
      if (e > 1.d-14) nbad = nbad+1
    end do
  end subroutine ecp_check_gl_moments

  subroutine ecp_check_gl_gauss(nr, mmax, gamma, maxabs, maxrel, nbad)
    !! int_0^inf r^M e^{-gamma r^2} dr for M = 0..mmax against the closed
    !! form, with the rule on [0,R], R = sqrt(45/gamma) (the neglected
    !! tail is below e^{-45} ~ 3e-20, i.e. far under the tolerances,
    !! unless M is so large that r^M lifts it: M <= 12 here).
    implicit none
    integer, intent(in) :: nr, mmax
    double precision, intent(in) :: gamma
    double precision, intent(out) :: maxabs, maxrel
    integer, intent(out) :: nbad

    integer :: i, m
    double precision :: r(nr), wr(nr), s, x, e, t

    maxabs = 0.d0
    maxrel = 0.d0
    nbad = 0
    if (gamma <= 0.d0) then
      nbad = 1
      return
    end if
    call ecp_gl_rule(nr, 0.d0, sqrt(60.d0/gamma), r, wr)
    do m = 0, mmax
      s = 0.d0
      do i = 1, nr
        x = r(i)
        s = s+wr(i)*x**m*exp(-gamma*x*x)
      end do
      t = ecp_gauss_moment(m, gamma)
      e = abs(s-t)
      maxabs = max(maxabs,e)
      if (t > 0.d0) maxrel = max(maxrel,e/t)
      if (e > 1.d-14*t) nbad = nbad+1
    end do
  end subroutine ecp_check_gl_gauss

! ==========================================================================
!  the projection
! ==========================================================================

  subroutine ecp_proj_setup(lmax_out, lam_max, a, ac, u2, nlm_ld, nk, &
      nlam)
    !! u2(lm, k*nlam+lam+1) = 4 pi sum_{|p| = k} B_p (-ac)^(a-p)
    !!                       sum_mu Y_lam mu(ac_hat) G^{lm}_{lam mu p}
    !! for lm = l*(l+1)+m+1, l = 0..lmax_out, k = 0..|a|, lam = 0..lam_max.
    !! ac = A - C. ac = 0 exactly is handled: only lam = 0 survives, with
    !! 4 pi s_0(0) Y_00 = sqrt(4 pi) in place of 4 pi Y_lam mu(ac_hat),
    !! which is never evaluated. The G table must already hold the range
    !! (l <= lmax_out, lam <= lam_max, |p| <= |a|); absent entries read 0.
    implicit none
    integer, intent(in) :: lmax_out, lam_max, a(3), nlm_ld, nk, nlam
    double precision, intent(in) :: ac(3)
    double precision, intent(out) :: u2(nlm_ld, nk*nlam)

    integer :: p1, p2, p3, ib, ip, k, l, lam, m, mu, col, off
    double precision :: dA, dp, y(0:lam_max,-lam_max:lam_max)
    double precision :: yv(0:lam_max,-lam_max:lam_max)
    double precision, external :: binom_func

    u2 = 0.d0
    dA = sqrt(ac(1)*ac(1)+ac(2)*ac(2)+ac(3)*ac(3))
    yv = 0.d0
    if (dA > 0.d0) then
      call ecp_ylm_all(lam_max, ac, y)
      do lam = 0, lam_max
        do mu = -lam, lam
          yv(lam,mu) = ecp_fourpi*y(lam,mu)
        end do
      end do
    else
      yv(0,0) = sqrt(ecp_fourpi)
    end if

    do p1 = 0, a(1)
      do p2 = 0, a(2)
        do p3 = 0, a(3)
          k = p1+p2+p3
          if (k >= nk) cycle
          dp = binom_func(a(1),p1)*binom_func(a(2),p2) &
              *binom_func(a(3),p3)
          dp = dp*(-ac(1))**(a(1)-p1)*(-ac(2))**(a(2)-p2) &
              *(-ac(3))**(a(3)-p3)
          if (dp == 0.d0) cycle
          ip = ecp_g_pindex(p1,p2,p3)
          if (ip == 0) cycle
          do ib = g_pstart(ip-1), g_pstart(ip)-1
            l = g_l(ib)
            if (l > lmax_out) cycle
            lam = g_lam(ib)
            if (lam > lam_max) cycle
            off = g_off(ib)
            col = k*nlam+lam+1
            do mu = -lam, lam
              if (yv(lam,mu) == 0.d0) cycle
              do m = -l, l
                u2(l*(l+1)+m+1,col) = u2(l*(l+1)+m+1,col) &
                    + dp*yv(lam,mu)*g_val(off+(m+l)+(2*l+1)*(mu+lam))
              end do
            end do
          end do
        end do
      end do
    end do
  end subroutine ecp_proj_setup

  subroutine ecp_proj_eval(nlm, lam_max, nk, u2, nlm_ld, coef, alpha, &
      dA, nr, r, phi)
    !! phi(ir, lm) = coef * Phi_lm(r_ir) for ONE primitive, added to phi
    !! (so the caller accumulates the primitive contraction and reuses one
    !! buffer). u2 is the output of ecp_proj_setup for this (AO, centre).
    !!   X(k*nlam+lam+1, ir) = r^k s_lam(2 alpha dA r) e^{-alpha (r-dA)^2}
    !!   phi = coef * X^T u2^T
    implicit none
    integer, intent(in) :: nlm, lam_max, nk, nlm_ld, nr
    double precision, intent(in) :: u2(nlm_ld, nk*(lam_max+1))
    double precision, intent(in) :: coef, alpha, dA, r(nr)
    double precision, intent(inout) :: phi(nr, nlm)

    integer :: ir, k, lam, nlam
    double precision :: s(0:lam_max), x(nk*(lam_max+1), nr)
    double precision :: e, rk, z, c2a, d

    nlam = lam_max+1
    c2a = 2.d0*alpha*dA
    do ir = 1, nr
      d = r(ir)-dA
      e = exp(-alpha*d*d)
      z = c2a*r(ir)
      call ecp_s_lambda_all(lam_max, z, s)
      rk = 1.d0
      do k = 0, nk-1
        do lam = 0, lam_max
          x(k*nlam+lam+1,ir) = rk*s(lam)*e
        end do
        rk = rk*r(ir)
      end do
    end do
    call dgemm('T','T', nr, nlm, nk*nlam, coef, x, nk*nlam, u2, nlm_ld, &
        1.d0, phi, nr)
  end subroutine ecp_proj_eval
! ==========================================================================
!  the truncation parameters, from the data alone: criterion (A)
! ==========================================================================

  subroutine ecp_lambda_criterion(ao_num, ao_nucl, ao_power, ao_prim_num, &
      ao_expo, ao_coef, nprim_max, nucl_num, nucl_coord, klocmax, v_k, &
      dz_k, kmax, l_nl, v_kl, dz_kl, rc_factor, tol, lam_cap, &
      lambda_max, capped, i_bind, ic_bind, ip_bind, alpha_bind, &
      dA_bind, z_bind, aa2_bind, rc_bind, s_bind, npair)
    !! lambda_max by criterion (A) (user decision of 2026-12-15, replacing
    !! the formula lambda_max = l_max(AO) + l_nl + 2):
    !!
    !!   lambda_max = the smallest lambda such that
    !!     max over (AO i, primitive p, ECP centre C) of
    !!       exp(-alpha_p |A_i-C|^2) |s_lambda(2 alpha_p |A_i-C| R_C)|
    !!     < tol
    !!
    !! R_C = max_k sqrt(rc_factor/zeta_k) over the centre's live terms,
    !! i.e. the very box radius ecp_ao_matrix integrates on, so the
    !! criterion is evaluated where the projection is evaluated. s_lambda
    !! is the function being truncated, taken at the first neglected index
    !! (the usual last-term estimate of the tail of the lambda expansion).
    !! The max runs over the PRIMITIVES of each AO, not over a single
    !! alpha per AO: an AO carries exponents that differ by orders of
    !! magnitude, and the pair that binds on one system is a diffuse
    !! primitive while on another it is a tight one.
    !!
    !! The criterion names no grid and no screen -- it is a property of
    !! the AO/ECP data alone, which is what makes it comparable between
    !! systems. What it does NOT know is the radial weight: it uses
    !! exp(-alpha A'^2), the AO density at the centre, and R_C, the edge
    !! of the ECP box, whereas the matrix element is dominated by
    !! r ~ 1/sqrt(zeta+alpha) inside that box. It is therefore an upper
    !! bound of the sort the kernel needs (it cannot be too small), and on
    !! the fixtures it is conservative by a factor measured in the module
    !! header.
    !!
    !! A system with no ECP centre carrying a term gives lambda_max = 0:
    !! there is no expansion to truncate (the matrices are exact zeros).
    !! If no lambda <= lam_cap satisfies the criterion, capped is set to 1
    !! and lambda_max to lam_cap; the caller must treat that as an error
    !! (ecp_default_params stops).
    !!
    !! The binding pair is returned: i_bind, ic_bind, ip_bind and
    !! alpha_bind, dA_bind = |A_i-C|, z_bind = 2 alpha dA R_C,
    !! aa2_bind = alpha dA^2, rc_bind = R_C and s_bind = the max itself, so
    !! a caller can print the configuration that sets lambda_max instead of
    !! asserting it. npair is the number of (AO, primitive, centre)
    !! triples the max ran over.
    implicit none
    integer, intent(in) :: ao_num, nprim_max, nucl_num, klocmax, kmax
    integer, intent(in) :: l_nl, lam_cap
    integer, intent(in) :: ao_nucl(ao_num), ao_prim_num(ao_num)
    integer, intent(in) :: ao_power(ao_num,3)
    double precision, intent(in) :: ao_expo(nprim_max,ao_num)
    double precision, intent(in) :: ao_coef(nprim_max,ao_num)
    double precision, intent(in) :: nucl_coord(nucl_num,3)
    double precision, intent(in) :: v_k(klocmax,nucl_num)
    double precision, intent(in) :: dz_k(klocmax,nucl_num)
    double precision, intent(in) :: v_kl(kmax,0:l_nl,nucl_num)
    double precision, intent(in) :: dz_kl(kmax,0:l_nl,nucl_num)
    double precision, intent(in) :: rc_factor, tol
    integer, intent(out) :: lambda_max, capped, npair
    integer, intent(out) :: i_bind, ic_bind, ip_bind
    double precision, intent(out) :: alpha_bind, dA_bind, z_bind
    double precision, intent(out) :: aa2_bind, rc_bind, s_bind

    integer :: ia, ic, ip, k, l, lam, m, nterm, nalloc, j, ibest
    double precision :: rc, dd, al, coef, best, val
    double precision, allocatable :: pz(:), pa2(:), pal(:), pdd(:)
    integer, allocatable :: pai(:), pci(:), ppi(:)

    lambda_max = 0
    capped = 0
    npair = 0
    i_bind = 0
    ic_bind = 0
    ip_bind = 0
    alpha_bind = 0.d0
    dA_bind = 0.d0
    z_bind = 0.d0
    aa2_bind = 0.d0
    rc_bind = 0.d0
    s_bind = 0.d0
    if (ao_num < 1 .or. nucl_num < 1 .or. nprim_max < 1) return
    if (lam_cap < 0) return

    ! ---- the (AO, primitive, centre) table the max runs over ----
    nalloc = 0
    do ic = 1, nucl_num
      if (ecp_centre_terms(ic, nucl_num, klocmax, v_k, dz_k, kmax, l_nl, &
          v_kl, dz_kl) == 0) cycle
      do ia = 1, ao_num
        nalloc = nalloc+ao_prim_num(ia)
      end do
    end do
    if (nalloc == 0) return
    allocate(pai(nalloc), pci(nalloc), ppi(nalloc), pal(nalloc), &
        pdd(nalloc), pz(nalloc), pa2(nalloc))
    do ic = 1, nucl_num
      call ecp_centre_radius(ic, nucl_num, klocmax, v_k, dz_k, kmax, l_nl, &
          v_kl, dz_kl, rc_factor, rc, nterm)
      if (nterm == 0) cycle
      do ia = 1, ao_num
        dd = 0.d0
        do m = 1, 3
          dd = dd+(nucl_coord(ao_nucl(ia),m)-nucl_coord(ic,m))**2
        end do
        dd = sqrt(dd)
        do ip = 1, ao_prim_num(ia)
          al = ao_expo(ip,ia)
          coef = ao_coef(ip,ia)
          if (al <= 0.d0 .or. coef == 0.d0) cycle
          npair = npair+1
          pai(npair) = ia
          pci(npair) = ic
          ppi(npair) = ip
          pal(npair) = al
          pdd(npair) = dd
          pz(npair) = 2.d0*al*dd*rc
          pa2(npair) = al*dd*dd
        end do
      end do
    end do
    if (npair == 0) then
      deallocate(pai, pci, ppi, pal, pdd, pz, pa2)
      return
    end if

    ! ---- the smallest lambda whose worst pair is below the tolerance ----
    lambda_max = lam_cap
    capped = 1
    do lam = 0, lam_cap
      best = -1.d0
      ibest = 1
      do j = 1, npair
        if (pa2(j) > 700.d0) cycle
        val = exp(-pa2(j))*abs(ecp_s_lambda(lam, pz(j)))
        if (val > best) then
          best = val
          ibest = j
        end if
      end do
      if (best < tol) then
        lambda_max = lam
        capped = 0
        exit
      end if
    end do

    i_bind = pai(ibest)
    ic_bind = pci(ibest)
    ip_bind = ppi(ibest)
    alpha_bind = pal(ibest)
    dA_bind = pdd(ibest)
    z_bind = pz(ibest)
    aa2_bind = pa2(ibest)
    s_bind = best
    call ecp_centre_radius(ic_bind, nucl_num, klocmax, v_k, dz_k, kmax, &
        l_nl, v_kl, dz_kl, rc_factor, rc_bind, nterm)
    deallocate(pai, pci, ppi, pal, pdd, pz, pa2)

  end subroutine ecp_lambda_criterion

  integer function ecp_centre_terms(ic, nucl_num, klocmax, v_k, dz_k, &
      kmax, l_nl, v_kl, dz_kl)
    !! Number of live ECP terms of one centre (non-zero coefficient and a
    !! positive exponent), local and non-local together.
    implicit none
    integer, intent(in) :: ic, nucl_num, klocmax, kmax, l_nl
    double precision, intent(in) :: v_k(klocmax,nucl_num)
    double precision, intent(in) :: dz_k(klocmax,nucl_num)
    double precision, intent(in) :: v_kl(kmax,0:l_nl,nucl_num)
    double precision, intent(in) :: dz_kl(kmax,0:l_nl,nucl_num)

    integer :: k, l

    ecp_centre_terms = 0
    do k = 1, klocmax
      if (v_k(k,ic) /= 0.d0 .and. dz_k(k,ic) > 0.d0) then
        ecp_centre_terms = ecp_centre_terms+1
      end if
    end do
    do l = 0, l_nl
      do k = 1, kmax
        if (v_kl(k,l,ic) /= 0.d0 .and. dz_kl(k,l,ic) > 0.d0) then
          ecp_centre_terms = ecp_centre_terms+1
        end if
      end do
    end do

  end function ecp_centre_terms

  subroutine ecp_centre_radius(ic, nucl_num, klocmax, v_k, dz_k, kmax, &
      l_nl, v_kl, dz_kl, rc_factor, rc, nterm)
    !! The box radius of one centre, R_C = max sqrt(rc_factor/zeta) over
    !! its live terms, built exactly as ecp_ao_matrix builds it, and the
    !! number of those terms (0 means the centre carries no ECP).
    implicit none
    integer, intent(in) :: ic, nucl_num, klocmax, kmax, l_nl
    double precision, intent(in) :: v_k(klocmax,nucl_num)
    double precision, intent(in) :: dz_k(klocmax,nucl_num)
    double precision, intent(in) :: v_kl(kmax,0:l_nl,nucl_num)
    double precision, intent(in) :: dz_kl(kmax,0:l_nl,nucl_num)
    double precision, intent(in) :: rc_factor
    double precision, intent(out) :: rc
    integer, intent(out) :: nterm

    integer :: k, l

    rc = 0.d0
    nterm = 0
    do k = 1, klocmax
      if (v_k(k,ic) /= 0.d0 .and. dz_k(k,ic) > 0.d0) then
        nterm = nterm+1
        rc = max(rc,sqrt(rc_factor/dz_k(k,ic)))
      end if
    end do
    do l = 0, l_nl
      do k = 1, kmax
        if (v_kl(k,l,ic) /= 0.d0 .and. dz_kl(k,l,ic) > 0.d0) then
          nterm = nterm+1
          rc = max(rc,sqrt(rc_factor/dz_kl(k,l,ic)))
        end if
      end do
    end do

  end subroutine ecp_centre_radius

! ==========================================================================
!  assembly of the two AO matrices
! ==========================================================================

  subroutine ecp_default_params(ao_num, ao_nucl, ao_power, ao_prim_num, &
      ao_expo, ao_coef, nprim_max, nucl_num, nucl_coord, klocmax, v_k, &
      dz_k, kmax, l_nl, v_kl, dz_kl, lambda_max, l_loc, nr, rc_factor, &
      screen, lam_capped, lmax_ao, stop_if_capped)
    !! The default truncation, grid and screen parameters of the kernel,
    !! from the AO/ECP data (task 3 formula replaced by criterion (A), user
    !! decision of 2026-12-15):
    !!
    !!   lambda_max = criterion (A)            ecp_lambda_criterion
    !!   l_nl       = the caller's l_nl (= pseudo_lmax; exact)
    !!   l_loc      = lambda_max + l_max(AO)   the l content of Phi:
    !!                |a_i| + lambda, the form unchanged
    !!   nr         = min(ecp_def_nr_max, &
    !!                    ecp_def_nr_base + ecp_def_nr_per_l*l_loc)
    !!   R_C        = sqrt(ecp_def_rc_factor/zeta) per term, inside
    !!                ecp_ao_matrix
    !!   screen     = ecp_def_screen
    !!
    !! Every value is also a dummy argument of ecp_ao_matrix: this routine
    !! only names the calibration, it does not hide it. See the "default
    !! parameter set" section of the module header for the measured
    !! justification of every constant and for the cost of criterion (A).
    !!
    !! lam_capped = 1 means the criterion wanted a lambda above
    !! ecp_def_lam_cap. There is no silent truncation: unless the optional
    !! stop_if_capped is present and false, the routine aborts with an
    !! explicit message. A caller that must report the capped value rather
    !! than die (a check program) passes stop_if_capped = .false. and
    !! treats lam_capped /= 0 as a failure itself.
    implicit none
    integer, intent(in) :: ao_num, nprim_max, nucl_num, klocmax, kmax
    integer, intent(in) :: l_nl
    integer, intent(in) :: ao_nucl(ao_num), ao_prim_num(ao_num)
    integer, intent(in) :: ao_power(ao_num,3)
    double precision, intent(in) :: ao_expo(nprim_max,ao_num)
    double precision, intent(in) :: ao_coef(nprim_max,ao_num)
    double precision, intent(in) :: nucl_coord(nucl_num,3)
    double precision, intent(in) :: v_k(klocmax,nucl_num)
    double precision, intent(in) :: dz_k(klocmax,nucl_num)
    double precision, intent(in) :: v_kl(kmax,0:l_nl,nucl_num)
    double precision, intent(in) :: dz_kl(kmax,0:l_nl,nucl_num)
    integer, intent(out) :: lambda_max, l_loc, nr, lam_capped, lmax_ao
    double precision, intent(out) :: rc_factor, screen
    logical, intent(in), optional :: stop_if_capped

    integer :: i_bind, ic_bind, ip_bind, npair, ia, k
    double precision :: alpha_bind, dA_bind, z_bind, aa2_bind, rc_bind
    double precision :: s_bind
    logical :: dos

    dos = .true.
    if (present(stop_if_capped)) dos = stop_if_capped

    lmax_ao = 0
    do ia = 1, ao_num
      k = ao_power(ia,1)+ao_power(ia,2)+ao_power(ia,3)
      lmax_ao = max(lmax_ao,k)
    end do
    rc_factor = ecp_def_rc_factor
    screen = ecp_def_screen
    call ecp_lambda_criterion(ao_num, ao_nucl, ao_power, ao_prim_num, &
        ao_expo, ao_coef, nprim_max, nucl_num, nucl_coord, klocmax, v_k, &
        dz_k, kmax, l_nl, v_kl, dz_kl, rc_factor, ecp_def_tol_lambda, &
        ecp_def_lam_cap, lambda_max, lam_capped, i_bind, ic_bind, ip_bind, &
        alpha_bind, dA_bind, z_bind, aa2_bind, rc_bind, s_bind, npair)
    if (lam_capped /= 0 .and. dos) then
      error stop 'ecp_integrals: lambda_max cap reached, criterion (A)'
    end if
    l_loc = lambda_max+lmax_ao
    nr = min(ecp_def_nr_max, ecp_def_nr_base+ecp_def_nr_per_l*l_loc)

  end subroutine ecp_default_params

  subroutine ecp_ao_matrix(ao_num, ao_nucl, ao_power, ao_prim_num, &
      ao_expo, ao_coef, nprim_max, nucl_num, nucl_coord, &
      klocmax, v_k, n_k, dz_k, kmax, l_nl, v_kl, n_kl, dz_kl, &
      lambda_max, l_loc, nr, screen, rc_factor, &
      local, nonlocal, status, nq_used, peak_bytes, ncentre_used, &
      n_gemm)
    !! Both ECP matrices in one call, sharing every projection.
    !!
    !!   <i|V^C|j> = sum_{l=0}^{L} sum_{m=-l}^{l} int r^2 dr w_l(r)
    !!               Phi_i,lm(r) Phi_j,lm(r)
    !!   w_l = v_loc + [l <= l_nl] v_l
    !!
    !! "local" is the sum with w = v_loc over l <= l_loc. It is NOT the
    !! (l=0,m=0) term alone: a spherical weight still contracts with the
    !! FULL (l,m) content of the AO pair (Parseval: int dOmega chi_i chi_j
    !! = sum_{lm} Phi_i,lm Phi_j,lm), so l runs to l_loc. Keeping only
    !! (0,0) would return 1/4pi of the l=0 content and drop all the rest.
    !! "nonlocal" is the sum with w = v_l over l <= l_nl.
    !!
    !! Arguments are explicit so a caller can refine the truncation
    !! (lambda_max, l_loc, l_nl), the grid (nr, rc_factor) and the screen;
    !! ecp_default_params returns the calibrated set for a given basis.
    !! The G table must already hold l <= l_loc, lam <= lambda_max and
    !! |p| <= max_i |ao_power(i,:)|; status = 2 says it does not.
    !!
    !! status: 0 done, 1 invalid argument, 2 G table too small.
    !! nq_used is the r-chunk width actually used (it bounds the
    !! workspace), peak_bytes the peak allocation of the routine.
    !!
    !! V is hermitian, so the matrix is symmetrised once at the end; the
    !! full (i,j) block is computed once per (l,m) (no dsyrk) so that the
    !! OpenMP split over output rows stays exact and reproducible.
    implicit none
    integer, intent(in) :: ao_num, nprim_max, nucl_num, klocmax, kmax
    integer, intent(in) :: l_nl, lambda_max, l_loc, nr
    integer, intent(in) :: ao_nucl(ao_num), ao_prim_num(ao_num)
    integer, intent(in) :: ao_power(ao_num,3)
    integer, intent(in) :: n_k(klocmax,nucl_num)
    integer, intent(in) :: n_kl(kmax,0:l_nl,nucl_num)
    double precision, intent(in) :: ao_expo(nprim_max,ao_num)
    double precision, intent(in) :: ao_coef(nprim_max,ao_num)
    double precision, intent(in) :: nucl_coord(nucl_num,3)
    double precision, intent(in) :: v_k(klocmax,nucl_num)
    double precision, intent(in) :: dz_k(klocmax,nucl_num)
    double precision, intent(in) :: v_kl(kmax,0:l_nl,nucl_num)
    double precision, intent(in) :: dz_kl(kmax,0:l_nl,nucl_num)
    double precision, intent(in) :: screen, rc_factor
    double precision, intent(out) :: local(ao_num,ao_num)
    double precision, intent(out) :: nonlocal(ao_num,ao_num)
    integer, intent(out) :: status, nq_used, peak_bytes, ncentre_used
    integer, intent(out) :: n_gemm

    integer :: ia, ic, ip, ir, k, l, m, ib, kk, i0, nrow, nrowb, d
    integer :: nlam, nk_tot, nlm_tot, npad, nchunk, nloc, nnl, nq
    integer :: lmax_i, nlm_i, nk_i, col0, nkern, kdim, rb, pmax_ao
    integer :: np, nblk, nval, glmax, glam, gpmax, a(3)
    double precision :: rc, dA, almin, ac(3), coef, t1, t2
    double precision, allocatable :: r(:), wr(:), wloc(:), wnl(:,:)
    double precision, allocatable :: pp(:,:,:), us(:,:,:)
    double precision, allocatable :: u2(:,:), wq(:), wqn(:)

    status = 1
    local = 0.d0
    nonlocal = 0.d0
    nq_used = 0
    peak_bytes = 0
    ncentre_used = 0
    n_gemm = 0
    if (ao_num < 1) return
    if (nprim_max < 1) return
    if (nucl_num < 1) return
    if (l_loc < 0 .or. l_nl < 0 .or. lambda_max < 0) return
    if (nr < 1) return
    if (klocmax < 0 .or. kmax < 0) return

    pmax_ao = 0
    do ia = 1, ao_num
      k = ao_power(ia,1)+ao_power(ia,2)+ao_power(ia,3)
      pmax_ao = max(pmax_ao,k)
    end do

    status = 2
    call ecp_g_info(np, nblk, nval, glmax, glam, gpmax)
    if (glmax < l_loc) return
    if (glam < lambda_max) return
    if (gpmax < pmax_ao) return

    status = 0
    nlam = lambda_max+1
    nk_tot = pmax_ao+1
    nlm_tot = (l_loc+1)*(l_loc+1)

    ! r-chunk width: the whole workspace stays under ecp_ws_budget bytes
    nq = int(ecp_ws_budget/(16.d0*dble(nlm_tot)*dble(ao_num)))
    nq_used = max(1, min(nr, nq))
    nchunk = (nr+nq_used-1)/nq_used
    npad = nchunk*nq_used
    ! the actual peak: the two (nq, nlm, ao_num) arrays dominate
    peak_bytes = 2*8*nq_used*nlm_tot*ao_num + 8*nlm_tot*nk_tot*nlam &
        + 8*(4+l_nl)*npad + 16*nq_used

    allocate(r(npad), wr(npad), wloc(npad), wnl(0:l_nl,npad))
    allocate(pp(nq_used,nlm_tot,ao_num))
    allocate(us(nq_used,nlm_tot,ao_num))
    allocate(u2(nlm_tot,nk_tot*nlam))
    allocate(wq(nq_used), wqn(nq_used))

    nrow = max(16, (ao_num+3)/4)
    r = 0.d0
    wr = 0.d0

    do ic = 1, nucl_num
      ! ---- the centre's terms, its radius, and the weights w_l(r) ----
      nloc = 0
      do k = 1, klocmax
        if (v_k(k,ic) /= 0.d0 .and. dz_k(k,ic) > 0.d0) nloc = nloc+1
      end do
      nnl = 0
      do l = 0, l_nl
        do k = 1, kmax
          if (v_kl(k,l,ic) /= 0.d0 .and. dz_kl(k,l,ic) > 0.d0) then
            nnl = nnl+1
          end if
        end do
      end do
      if (nloc+nnl == 0) cycle

      rc = 0.d0
      do k = 1, klocmax
        if (v_k(k,ic) /= 0.d0 .and. dz_k(k,ic) > 0.d0) then
          rc = max(rc,sqrt(rc_factor/dz_k(k,ic)))
        end if
      end do
      do l = 0, l_nl
        do k = 1, kmax
          if (v_kl(k,l,ic) /= 0.d0 .and. dz_kl(k,l,ic) > 0.d0) then
            rc = max(rc,sqrt(rc_factor/dz_kl(k,l,ic)))
          end if
        end do
      end do
      if (rc <= 0.d0) cycle
      ncentre_used = ncentre_used+1

      call ecp_gl_rule(nr, 0.d0, rc, r, wr)
      do ir = nr+1, npad
        r(ir) = 0.d0
        wr(ir) = 0.d0
      end do
      ! the Gauss-Legendre weight times r^2 w(r); r^2 w(r) uses only
      ! non-negative powers, even for the centre's r^-1 term
      wloc = 0.d0
      do ir = 1, nr
        do k = 1, klocmax
          if (v_k(k,ic) == 0.d0 .or. dz_k(k,ic) <= 0.d0) cycle
          wloc(ir) = wloc(ir)+wr(ir)*v_k(k,ic)*r(ir)**(n_k(k,ic)+2) &
              *exp(-dz_k(k,ic)*r(ir)*r(ir))
        end do
      end do
      wnl = 0.d0
      do l = 0, l_nl
        do ir = 1, nr
          do k = 1, kmax
            if (v_kl(k,l,ic) == 0.d0 .or. dz_kl(k,l,ic) <= 0.d0) cycle
            wnl(l,ir) = wnl(l,ir)+wr(ir)*v_kl(k,l,ic) &
                *r(ir)**(n_kl(k,l,ic)+2)*exp(-dz_kl(k,l,ic)*r(ir)*r(ir))
          end do
        end do
      end do

      ! ---- projections, one r-chunk at a time ----
      do rb = 1, npad, nq_used
        pp = 0.d0
        do ia = 1, ao_num
          ac(1) = nucl_coord(ao_nucl(ia),1)-nucl_coord(ic,1)
          ac(2) = nucl_coord(ao_nucl(ia),2)-nucl_coord(ic,2)
          ac(3) = nucl_coord(ao_nucl(ia),3)-nucl_coord(ic,3)
          dA = sqrt(ac(1)*ac(1)+ac(2)*ac(2)+ac(3)*ac(3))
          almin = 0.d0
          do ip = 1, ao_prim_num(ia)
            if (ao_expo(ip,ia) <= 0.d0) cycle
            if (almin == 0.d0) then
              almin = ao_expo(ip,ia)
            else
              almin = min(almin,ao_expo(ip,ia))
            end if
          end do
          ! screen: the AO is negligible at the centre's radius
          if (almin*max(0.d0,dA-rc)**2 > screen) cycle
          a(1) = ao_power(ia,1)
          a(2) = ao_power(ia,2)
          a(3) = ao_power(ia,3)
          nk_i = a(1)+a(2)+a(3)+1
          lmax_i = min(l_loc,a(1)+a(2)+a(3)+lambda_max)
          nlm_i = (lmax_i+1)*(lmax_i+1)
          call ecp_proj_setup(lmax_i, lambda_max, a, ac, u2, nlm_tot, &
              nk_i, nlam)
          do ip = 1, ao_prim_num(ia)
            coef = ao_coef(ip,ia)
            if (coef == 0.d0) cycle
            if (ao_expo(ip,ia) <= 0.d0) cycle
            call ecp_proj_eval(nlm_i, lambda_max, nk_i, u2, nlm_tot, &
                coef, ao_expo(ip,ia), dA, nq_used, r(rb), pp(1,1,ia))
          end do
        end do

        ! ---- U diag(r^2 w) U^T, one dgemm per (l,m) ----
        nkern = nlm_tot*nq_used
        do l = 0, l_loc
          col0 = l*l*nq_used
          kdim = (2*l+1)*nq_used
          if (nloc > 0) then
            do ir = 1, nq_used
              wq(ir) = wloc(rb-1+ir)
            end do
            do ia = 1, ao_num
              do kk = 1, kdim
                ir = kk-((kk-1)/nq_used)*nq_used
                us(col0+kk,1,ia) = pp(col0+kk,1,ia)*wq(ir)
              end do
            end do
            n_gemm = n_gemm+(ao_num+nrow-1)/nrow
            !$OMP PARALLEL DO SCHEDULE(DYNAMIC) DEFAULT(SHARED) &
            !$OMP PRIVATE(i0,nrowb)
            do i0 = 1, ao_num, nrow
              nrowb = min(nrow,ao_num-i0+1)
              call dgemm('T','N', nrowb, ao_num, kdim, 1.d0, &
                  us(col0+1,1,i0), nkern, pp(col0+1,1,1), nkern, 1.d0, &
                  local(i0,1), ao_num)
            end do
            !$OMP END PARALLEL DO
          end if
          if (l > l_nl) cycle
          if (nnl == 0) cycle
          do ir = 1, nq_used
            wqn(ir) = wnl(l,rb-1+ir)
          end do
          do ia = 1, ao_num
            do kk = 1, kdim
              ir = kk-((kk-1)/nq_used)*nq_used
              us(col0+kk,1,ia) = pp(col0+kk,1,ia)*wqn(ir)
            end do
          end do
          n_gemm = n_gemm+(ao_num+nrow-1)/nrow
          !$OMP PARALLEL DO SCHEDULE(DYNAMIC) DEFAULT(SHARED) &
          !$OMP PRIVATE(i0,nrowb)
          do i0 = 1, ao_num, nrow
            nrowb = min(nrow,ao_num-i0+1)
            call dgemm('T','N', nrowb, ao_num, kdim, 1.d0, &
                us(col0+1,1,i0), nkern, pp(col0+1,1,1), nkern, 1.d0, &
                nonlocal(i0,1), ao_num)
          end do
          !$OMP END PARALLEL DO
        end do
      end do
    end do

    deallocate(r, wr, wloc, wnl, pp, us, u2, wq, wqn)

    ! hermitian by construction: symmetrise once (this also absorbs the
    ! rounding asymmetry of the block symmetrisation of the caller)
    do ia = 1, ao_num
      do ib = ia+1, ao_num
        t1 = 0.5d0*(local(ia,ib)+local(ib,ia))
        local(ia,ib) = t1
        local(ib,ia) = t1
        t2 = 0.5d0*(nonlocal(ia,ib)+nonlocal(ib,ia))
        nonlocal(ia,ib) = t2
        nonlocal(ib,ia) = t2
      end do
    end do

  end subroutine ecp_ao_matrix

! ==========================================================================
!  check: the projection against a direct angular quadrature
! ==========================================================================

  subroutine ecp_phi_case(icase, a, alpha, ac)
    !! the fixed table of (primitive, centre) cases of ecp_check_phi_quad
    implicit none
    integer, intent(in) :: icase
    integer, intent(out) :: a(3)
    double precision, intent(out) :: alpha, ac(3)

    a = 0
    ac = 0.d0
    alpha = 1.d0
    select case (icase)
    case (1)
      a = (/0,0,0/)
      alpha = 0.5d0
    case (2)
      a = (/1,0,0/)
      alpha = 0.5d0
    case (3)
      a = (/2,0,0/)
      alpha = 1.d0
    case (4)
      a = (/1,1,0/)
      alpha = 0.7d0
    case (5)
      a = (/3,0,0/)
      alpha = 0.8d0
    case (6)
      a = (/2,1,0/)
      alpha = 1.2d0
    case (7)
      a = (/2,1,1/)
      alpha = 0.4d0
      ac = (/0.d0,0.d0,0.d0/)
    case (8)
      a = (/0,0,0/)
      alpha = 0.5d0
      ac = (/0.6d0,0.d0,0.d0/)
    case (9)
      a = (/1,0,0/)
      alpha = 0.5d0
      ac = (/0.6d0,0.d0,0.d0/)
    case (10)
      a = (/1,1,0/)
      alpha = 0.9d0
      ac = (/0.3d0,-0.5d0,0.d0/)
    case (11)
      a = (/2,0,0/)
      alpha = 2.d0
      ac = (/0.7d0,0.2d0,0.d0/)
    case (12)
      a = (/0,1,0/)
      alpha = 1.5d0
      ac = (/0.d0,0.8d0,-0.3d0/)
    case (13)
      a = (/2,2,0/)
      alpha = 0.5d0
      ac = (/0.9d0,0.4d0,0.2d0/)
    case (14)
      a = (/3,0,0/)
      alpha = 1.d0
      ac = (/0.5d0,0.5d0,-0.5d0/)
    case (15)
      a = (/1,1,1/)
      alpha = 3.d0
      ac = (/0.35d0,0.d0,0.d0/)
    case (16)
      a = (/2,1,0/)
      alpha = 8.d0
      ac = (/0.2d0,0.d0,0.d0/)
    case (17)
      a = (/0,0,0/)
      alpha = 12.d0
      ac = (/0.1d0,0.1d0,0.d0/)
    case (18)
      a = (/2,0,0/)
      alpha = 0.35d0
      ac = (/1.2d0,0.d0,0.d0/)
    case (19)
      a = (/3,2,0/)
      alpha = 0.6d0
      ac = (/1.d0,-0.5d0,0.5d0/)
    case (20)
      a = (/1,0,0/)
      alpha = 25.d0
      ac = (/0.05d0,0.d0,0.d0/)
    end select
  end subroutine ecp_phi_case

  subroutine ecp_check_phi_quad(n, u, w, lam_max, nr, tol, maxrel, &
      ncmp, nbad)
    !! Phi_i,lm(r) = int dOmega chi_i(r u) Y_lm(u), computed analytically,
    !! against a direct quadrature on the caller's rule (weights
    !! normalised so that int dOmega f = 4 pi sum_j w_j f_j), for the
    !! fixed table of ecp_phi_case.
    !!
    !! r runs over nr points in (0,r_max], with r_max = min(5, 1.5/(2
    !! alpha dA)) so that z = 2 alpha dA r stays <= 1.5, and l <= 8-|a|, so
    !! that |a|+l+z+10 <= 21: a degree-21 Lebedev rule can then integrate
    !! the angular content of the exponential (measured: it cannot above
    !! that, a rule-limited 6e-5 instead of 1e-14). The G table must hold
    !! l <= 8, lam <= lam_max, |p| <= 6.
    !!
    !! The error is measured against the largest |Phi| of the case, so a
    !! marginal component does not dominate.
    implicit none
    integer, intent(in) :: n, lam_max, nr
    double precision, intent(in) :: u(3,n), w(n), tol
    double precision, intent(out) :: maxrel
    integer, intent(out) :: ncmp, nbad

    integer, parameter :: lmaxc = 8
    integer :: icase, j, ir, l, m, d, a(3), nk_i, nlam, lmax_out
    integer :: nlm, nlm_ld, k, np, nblk, nval, gl, glm, gp
    double precision :: alpha, ac(3), dA, rq, rmax, ec, e2, t, poly
    double precision :: acc, mx, df
    double precision, allocatable :: y(:,:,:), u2(:,:), phi(:,:)
    double precision, allocatable :: r(:), chiv(:)

    maxrel = 0.d0
    ncmp = 0
    nbad = 0
    nlm_ld = (lmaxc+1)*(lmaxc+1)
    call ecp_g_info(np, nblk, nval, gl, glm, gp)
    if (gl < lmaxc .or. glm < lam_max .or. gp < 6) then
      nbad = 1
      return
    end if

    nlam = lam_max+1
    allocate(y(0:lmaxc,-lmaxc:lmaxc,n))
    do j = 1, n
      call ecp_ylm_all(lmaxc, u(:,j), y(:,:,j))
    end do
    allocate(r(nr), chiv(n))

    do icase = 1, 20
      call ecp_phi_case(icase, a, alpha, ac)
      dA = sqrt(ac(1)*ac(1)+ac(2)*ac(2)+ac(3)*ac(3))
      ! the Lebedev rule is exact only to degree 21, and the plateau of
      ! the exponential needs lam up to ~10 past z: keep |a|+l <= 8 so the
      ! rule can follow, which is what makes this check a check of the
      ! projection and not of the rule
      lmax_out = min(5,a(1)+a(2)+a(3)+2,8-(a(1)+a(2)+a(3)))
      nk_i = a(1)+a(2)+a(3)+1
      nlm = (lmax_out+1)*(lmax_out+1)
      if (dA > 0.d0) then
        rmax = min(5.d0,1.5d0/(2.d0*alpha*dA))
      else
        rmax = 5.d0
      end if
      do ir = 1, nr
        r(ir) = rmax*dble(ir)/dble(nr)
      end do
      allocate(phi(nr,nlm), u2(nlm_ld,nk_i*nlam))
      phi = 0.d0
      phi = 0.d0
      call ecp_proj_setup(lmax_out, lam_max, a, ac, u2, nlm_ld, nk_i, &
          nlam)
      call ecp_proj_eval(nlm, lam_max, nk_i, u2, nlm_ld, 1.d0, alpha, &
          dA, nr, r, phi)
      mx = 0.d0
      do k = 1, nlm
        do ir = 1, nr
          mx = max(mx,abs(phi(ir,k)))
        end do
      end do
      if (mx <= 0.d0) then
        nbad = nbad+1
        deallocate(phi, u2)
        cycle
      end if
      do ir = 1, nr
        rq = r(ir)
        ec = exp(-alpha*(rq-dA)**2)
        do j = 1, n
          t = u(1,j)*ac(1)+u(2,j)*ac(2)+u(3,j)*ac(3)
          e2 = exp(2.d0*alpha*rq*(t-dA))
          poly = 1.d0
          do d = 1, 3
            poly = poly*(rq*u(d,j)-ac(d))**a(d)
          end do
          chiv(j) = ec*e2*poly
        end do
        do l = 0, lmax_out
          do m = -l, l
            acc = 0.d0
            do j = 1, n
              acc = acc+w(j)*chiv(j)*y(l,m,j)
            end do
            acc = ecp_fourpi*acc
            df = abs(acc-phi(ir,l*(l+1)+m+1))
            ncmp = ncmp+1
            if (df > tol*mx) nbad = nbad+1
            maxrel = max(maxrel,df/mx)
          end do
        end do
      end do
      deallocate(phi, u2)
    end do

    deallocate(y, r, chiv)
  end subroutine ecp_check_phi_quad

! ==========================================================================
!  the self-referential lambda criterion (user decision 2026-12-15)
! ==========================================================================

  subroutine ecp_lambda_selfref(ao_num, ao_nucl, ao_power, ao_prim_num, &
      ao_expo, ao_coef, nprim_max, nucl_num, nucl_coord, klocmax, v_k, &
      n_k, dz_k, kmax, l_nl, v_kl, n_kl, dz_kl, nr_max, rc_factor, &
      screen, tol, lam_cap, lambda_max, lam_capped, ia_bind, ic_bind, &
      rel_bind, npair, ntest, stop_if_capped)
    !! The lambda the kernel needs, measured on the kernel's own
    !! quantities: grow lambda until the WEIGHTED PROJECTION STOPS
    !! MOVING at tol, on the actual radial grid, with the actual ECP
    !! weight, over the actual (AO, centre) pairs.
    !!
    !! For one (AO i, centre C) and one lambda, with
    !! l_loc(lam) = lam + l_max(AO) (the kernel's own l content rule) and
    !! nr(lam) = min(nr_max, 100 + 10 l_loc):
    !!
    !!   N_i(lam) = sum_{l<=l_loc} sum_m sum_ir W(ir) Phi_i,lm(r_ir)^2
    !!   W(ir)    = |w_loc(ir)| + sum_{l<=l_nl} |w_l(ir)|
    !!
    !! r_ir are the Gauss-Legendre nodes of [0,R_C], w_loc and w_l the
    !! weights ecp_ao_matrix builds (rule weight times r^2 times the ECP
    !! term), taken in absolute value so that W >= 0 and N_i is a
    !! genuine quadratic form. N_i is the diagonal of that pair's
    !! contribution to the matrix, so the relative move of N_i bounds the
    !! relative move of every element the pair enters (Cauchy-Schwarz on
    !! the same weighted sum): the test is a test of the matrix, not of a
    !! model of it.
    !!
    !! No radius and no asymptotic estimate enters: a withdrawn criterion
    !! anchored its tail test at R_C = sqrt(45/zeta), where the ECP
    !! weight is exp(-45) and the integrand is dead, and asked for
    !! lambda = 32 on CuH. Here the weight IS the one the integral uses.
    !!
    !! lambda_max is the smallest rung of ecp_def_lam_ladder (capped at
    !! lam_cap and at what the G table covers) at which EVERY pair
    !! satisfies
    !!      |N_i(lam) - N_i(lam_prev)| <= tol*N_i(lam),
    !! lam_prev being the previous rung. lam_capped = 1 means the cap or
    !! the table was reached first: the value is NOT converged, there is
    !! no silent truncation, and unless stop_if_capped is present and
    !! false the routine aborts.
    !!
    !! The G table must already cover l <= lam+l_max(AO) and lam <= lam
    !! for every rung tested; the routine reports the top rung it
    !! actually tested in ntest and never reads outside the table.
    !! npair is the number of (AO, centre) pairs the test ran on (the
    !! screened ones are skipped, exactly as ecp_ao_matrix skips them).
    !! rel_bind, ia_bind, ic_bind are the worst pair AT the accepted
    !! rung.
    implicit none
    integer, intent(in) :: ao_num, nprim_max, nucl_num, klocmax, kmax
    integer, intent(in) :: l_nl, nr_max
    integer, intent(in) :: ao_nucl(ao_num), ao_prim_num(ao_num)
    integer, intent(in) :: ao_power(ao_num,3)
    integer, intent(in) :: n_k(klocmax,nucl_num)
    integer, intent(in) :: n_kl(kmax,0:l_nl,nucl_num)
    double precision, intent(in) :: ao_expo(nprim_max,ao_num)
    double precision, intent(in) :: ao_coef(nprim_max,ao_num)
    double precision, intent(in) :: nucl_coord(nucl_num,3)
    double precision, intent(in) :: v_k(klocmax,nucl_num)
    double precision, intent(in) :: dz_k(klocmax,nucl_num)
    double precision, intent(in) :: v_kl(kmax,0:l_nl,nucl_num)
    double precision, intent(in) :: dz_kl(kmax,0:l_nl,nucl_num)
    double precision, intent(in) :: rc_factor, screen, tol
    integer, intent(in) :: lam_cap
    integer, intent(out) :: lambda_max, lam_capped, ia_bind, ic_bind
    integer, intent(out) :: npair, ntest
    double precision, intent(out) :: rel_bind
    logical, intent(in), optional :: stop_if_capped

    integer :: ia, ic, ip, ir, k, l, m, icx, ipp, nterm
    integer :: lmax_ao, lmax_i, lmax_top, nk_i, nkmax, lam, lam_prev
    integer :: it, nit, nbad, lam_top, nr_it, nr_top, lam_last
    integer :: nlm_ld, nlm_i
    integer :: np, nblk, nval, glmax, glam, gpmax
    double precision :: ac(3), dA, almin, coef, rc, nrm, rel, t, rel_it
    double precision, allocatable :: rcx(:), r(:), wr(:), wgt(:)
    double precision, allocatable :: ph(:,:), u2(:,:), nprev(:)
    logical :: dos

    dos = .true.
    if (present(stop_if_capped)) dos = stop_if_capped

    lambda_max = 0
    lam_capped = 0
    ia_bind = 0
    ic_bind = 0
    rel_bind = 0.d0
    npair = 0
    ntest = 0
    if (lam_cap < 1) then
      lam_capped = 1
      return
    end if

    lmax_ao = 0
    do ia = 1, ao_num
      k = ao_power(ia,1)+ao_power(ia,2)+ao_power(ia,3)
      lmax_ao = max(lmax_ao,k)
    end do

    ! the rungs the G table allows: l_loc(lam) <= g_lmax and lam <= glam
    call ecp_g_info(np, nblk, nval, glmax, glam, gpmax)
    nit = 0
    do it = 1, ecp_def_lam_ladder_n
      lam = ecp_def_lam_ladder(it)
      if (lam > lam_cap) exit
      if (lam > glam) exit
      if (lam+lmax_ao > glmax) exit
      nit = it
    end do
    if (nit < 2) then
      lam_capped = 1
      if (dos) then
        error stop 'ecp_integrals: G table too small for the lambda test'
      end if
      return
    end if

    ! ---- the (AO, centre) pairs, screened as ecp_ao_matrix screens ----
    allocate(rcx(nucl_num))
    do ic = 1, nucl_num
      call ecp_centre_radius(ic, nucl_num, klocmax, v_k, dz_k, kmax, &
          l_nl, v_kl, dz_kl, rc_factor, rcx(ic), nterm)
      if (nterm == 0) rcx(ic) = 0.d0
    end do
    do ic = 1, nucl_num
      rc = rcx(ic)
      if (rc <= 0.d0) cycle
      do ia = 1, ao_num
        dA = 0.d0
        do icx = 1, 3
          t = nucl_coord(ao_nucl(ia),icx)-nucl_coord(ic,icx)
          dA = dA+t*t
        end do
        dA = sqrt(dA)
        almin = 0.d0
        do ip = 1, ao_prim_num(ia)
          if (ao_expo(ip,ia) <= 0.d0) cycle
          if (almin == 0.d0) then
            almin = ao_expo(ip,ia)
          else
            almin = min(almin,ao_expo(ip,ia))
          end if
        end do
        if (almin*max(0.d0,dA-rc)**2 > screen) cycle
        npair = npair+1
      end do
    end do
    if (npair == 0) then
      deallocate(rcx)
      return
    end if

    ! ---- buffers, sized for the top rung ----
    lam_top = ecp_def_lam_ladder(nit)
    lmax_top = lam_top+lmax_ao
    nr_top = min(nr_max, ecp_def_nr_base+ecp_def_nr_per_l*lmax_top)
    nlm_ld = (lmax_top+1)*(lmax_top+1)
    nkmax = lmax_ao+1
    allocate(r(nr_top), wr(nr_top), wgt(nr_top))
    allocate(ph(nr_top,nlm_ld), u2(nlm_ld,nkmax*(lam_top+1)))
    allocate(nprev(npair))
    nprev = 0.d0

    lam_last = ecp_def_lam_ladder(1)
    lam_prev = 0

    ! ---- the ladder ----
    do it = 1, nit
      lam = ecp_def_lam_ladder(it)
      lam_last = lam
      ntest = lam
      if (it > 1) lam_prev = ecp_def_lam_ladder(it-1)
      lmax_i = min(lam+lmax_ao,lmax_top)
      ! ONE grid for the whole ladder, the finest of the rungs: the test
      ! must move only because lambda moves
      nr_it = nr_top
      nbad = 0
      rel_it = 0.d0
      ipp = 0
      do ic = 1, nucl_num
        rc = rcx(ic)
        if (rc <= 0.d0) cycle
        call ecp_gl_rule(nr_it, 0.d0, rc, r, wr)
        ! the kernel's own weight, in absolute value
        wgt = 0.d0
        do ir = 1, nr_it
          do k = 1, klocmax
            if (v_k(k,ic) == 0.d0 .or. dz_k(k,ic) <= 0.d0) cycle
            wgt(ir) = wgt(ir)+abs(wr(ir)*v_k(k,ic) &
                *r(ir)**(n_k(k,ic)+2)*exp(-dz_k(k,ic)*r(ir)*r(ir)))
          end do
          do l = 0, l_nl
            do k = 1, kmax
              if (v_kl(k,l,ic) == 0.d0 .or. dz_kl(k,l,ic) <= 0.d0) cycle
              wgt(ir) = wgt(ir)+abs(wr(ir)*v_kl(k,l,ic) &
                  *r(ir)**(n_kl(k,l,ic)+2) &
                  *exp(-dz_kl(k,l,ic)*r(ir)*r(ir)))
            end do
          end do
        end do
        do ia = 1, ao_num
          dA = 0.d0
          almin = 0.d0
          do icx = 1, 3
            ac(icx) = nucl_coord(ao_nucl(ia),icx)-nucl_coord(ic,icx)
            dA = dA+ac(icx)*ac(icx)
          end do
          dA = sqrt(dA)
          do ip = 1, ao_prim_num(ia)
            if (ao_expo(ip,ia) <= 0.d0) cycle
            if (almin == 0.d0) then
              almin = ao_expo(ip,ia)
            else
              almin = min(almin,ao_expo(ip,ia))
            end if
          end do
          if (almin*max(0.d0,dA-rc)**2 > screen) cycle
          ipp = ipp+1
          nk_i = ao_power(ia,1)+ao_power(ia,2)+ao_power(ia,3)+1
          nlm_i = min(lmax_i,ao_power(ia,1)+ao_power(ia,2) &
              +ao_power(ia,3)+lam)
          call ecp_proj_setup(nlm_i, lam, ao_power(ia,:), ac, u2, &
              nlm_ld, nk_i, lam+1)
          ph = 0.d0
          do ip = 1, ao_prim_num(ia)
            coef = ao_coef(ip,ia)
            if (coef == 0.d0) cycle
            if (ao_expo(ip,ia) <= 0.d0) cycle
            call ecp_proj_eval((nlm_i+1)*(nlm_i+1), lam, nk_i, u2, &
                nlm_ld, coef, ao_expo(ip,ia), dA, nr_it, r, ph)
          end do
          nrm = 0.d0
          do l = 0, nlm_i
            do m = -l, l
              do ir = 1, nr_it
                t = ph(ir,l*(l+1)+m+1)
                nrm = nrm+wgt(ir)*t*t
              end do
            end do
          end do
          if (it > 1 .and. nrm > 0.d0) then
            rel = abs(nrm-nprev(ipp))/nrm
            if (rel > rel_it) rel_it = rel
            if (rel > tol) nbad = nbad+1
          end if
          nprev(ipp) = nrm
        end do
      end do
      if (it > 1 .and. nbad == 0) then
        lambda_max = lam
        rel_bind = rel_it
        deallocate(r, wr, wgt, ph, u2, nprev, rcx)
        return
      end if
    end do

    ! the ladder ran out: cap and stop (never a silent truncation)
    lambda_max = lam_last
    lam_capped = 1
    deallocate(r, wr, wgt, ph, u2, nprev, rcx)
    if (dos) then
      error stop 'ecp_integrals: lambda self-ref cap reached'
    end if
  end subroutine ecp_lambda_selfref

end module ecp_integrals
