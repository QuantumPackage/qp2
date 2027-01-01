use sizet
use bitmasks

! Transcorrelated body set of the CIPSI selection kernel.
!
! Same names, same signatures and same documentation contract as the
! Hermitian body set of src/selectors_kernel/selection_kernel.irp.f;
! only the bodies differ. Exactly one of the two files is ever in an
! executable's link closure, so the duplicate names never meet at link
! (see docs/specs/t5a-kernel-design.md).
!
! This file is the drop-in replacement for the element and metric
! expressions the fork evaluates today in selection.irp.f and get_d*.irp.f
! (plugins/local/cipsi_tc_bi_ortho): psi_h_alpha / alpha_h_psi in
! selection.irp.f:925-926, the E0 of the PT2 denominator of energy.irp.f,
! and the htilde calls of get_d0_transp.irp.f:53/89 and
! get_d1_transp.irp.f:352. Nothing in the fork calls it yet: that rewire
! is T5b, and it stays blocked until this file reproduces the fork's
! numbers value by value (tests/tc/tools/kernel_check.bats).

! --- Structural property of the implementation -----------------------

BEGIN_PROVIDER [ logical, kernel_is_hermitian ]
 implicit none
 BEGIN_DOC
 ! False: the transcorrelated Hamiltonian is not symmetric,
 ! $\langle I | H_{tc} | J \rangle \neq \langle J | H_{tc} | I
 ! \rangle$, so the element is two distinct numbers and the metric has
 ! two distinct coefficient arrays.
 !
 ! Read by the driver to disable the Hermitian-only shortcuts: the
 ! `_exc` diagonal of fill_buffer_$DOUBLE (the same value reached by
 ! another summation order) and, in T5b, the `do_diag` block.
 END_DOC
 kernel_is_hermitian = .False.
END_PROVIDER

! --- Physics switches ------------------------------------------------

BEGIN_PROVIDER [ logical, pt2_en_root ]
 implicit none
 BEGIN_DOC
 ! False: the PT2 energy of a candidate is the plain quotient of the
 ! two-sided numerator, $\tilde E^{(2)} = \alpha_L \alpha_R / \Delta$,
 ! with $\alpha_L = \langle \psi_L | H_{tc} | I \rangle$,
 ! $\alpha_R = \langle I | H_{tc} | \psi_R \rangle$ and
 ! $\Delta = \tilde E^{(0)} - \epsilon_I$ (doc 135, eq:pt2_sci).
 !
 ! Reproduces plugins/local/cipsi_tc_bi_ortho/selection.irp.f:927-929,
 ! where val = 4 * psi_h_alpha * alpha_h_psi and
 ! e_pert = 0.25 * val / delta_E, i.e. exactly alpha_L * alpha_R /
 ! Delta. The sqrt of the Hermitian Epstein-Nesbet root is kept there
 ! only as the threshold of the |alpha| > 1e-4 test.
 !
 ! Independent of kernel_is_hermitian: the denominator-swap A/B (T5a
 ! section 6) flips this one alone, in a biorthogonal run, and then the
 ! Hermitian shortcut must stay off.
 !
 ! The value comes from the EZFIO key tc_keywords/pt2_en_root when the
 ! file carries it (T5b), and falls back to .False. -- today's TC
 ! behaviour, i.e. the fork's plain root -- otherwise. The key is
 ! declared interface: ezfio,ocaml in tc_keywords/EZFIO.cfg, with no
 ! generated provider: that one would collide with this provider and
 ! stop 1 on EZFIO files predating the key.
 END_DOC
 logical :: has
 pt2_en_root = .False.
 call ezfio_has_tc_keywords_pt2_en_root(has)
 if (has) then
   call ezfio_get_tc_keywords_pt2_en_root(pt2_en_root)
 endif
END_PROVIDER

BEGIN_PROVIDER [ logical, do_singles_selection ]
 implicit none
 BEGIN_DOC
 ! False: the single excitations of subset 1 are not offered to the
 ! selection, i.e. the `select_singles` block of select_connected is
 ! skipped.
 !
 ! The fork never ported them: plugins/local/cipsi_tc_bi_ortho/
 ! selection.irp.f:95-98 carries the call out in a comment. Reproducing
 ! the fork with this switch on would add determinants it never
 ! selected.
 !
 ! Same EZFIO route as pt2_en_root: the tc_keywords/do_singles_selection
 ! key when present, .False. otherwise.
 END_DOC
 logical :: has
 do_singles_selection = .False.
 call ezfio_has_tc_keywords_do_singles_selection(has)
 if (has) then
   call ezfio_get_tc_keywords_do_singles_selection(do_singles_selection)
 endif
END_PROVIDER

! --- The zeroth-order energy ------------------------------------------

BEGIN_PROVIDER [ double precision, kernel_e0, (N_states) ]
 implicit none
 BEGIN_DOC
 ! $\tilde E^{(0)}_s$ = the right eigenvalue of $H_{tc}$, which is what
 ! cipsi_tc_bi_ortho/energy.irp.f:16 installs by *replacing*
 ! pt2_E0_denominator. In this closure pt2_E0_denominator itself would
 ! already hold that value, but the kernel reads the source so that the
 ! two definitions cannot drift apart.
 !
 ! eigval_right_tc_bi_orth (tc_bi_ortho/tc_h_eigvectors.irp.f:52) is
 ! dimensioned by N_states, like the provider.
 END_DOC
 PROVIDE eigval_right_tc_bi_orth
 kernel_e0 = eigval_right_tc_bi_orth
END_PROVIDER

! --- The metric: which coefficient multiplies which element -----------

BEGIN_PROVIDER [ double precision, psi_selectors_coef_l, (N_states,psi_selectors_size) ]
 implicit none
 BEGIN_DOC
 ! Left coefficient $d_i$ of each selector, transposed like
 ! psi_selectors_coef_transp_tc's first slab.
 !
 ! The fork passes psi_selectors_coef_transp_tc(1,1,interesting(i)) as
 ! coefs(N_states,2) to get_d0_transp/get_d1_transp/get_d2_new_transp,
 ! and multiplies the $\langle gen | H_{tc} | det \rangle$ value by
 ! coefs(k,1) (get_d0_transp.irp.f:63). By
 ! fci_tc_bi/selectors.irp.f:45/64 that slab is exactly
 ! psi_l_coef_sorted_bi_ortho, which is the array copied here: it is
 ! read from tc_bi_ortho, i.e. from the file that already sorts the
 ! biorthogonal coefficients, instead of from fci_tc_bi, which is only
 ! in the closure of the one executable that hosts a program.
 !
 ! A copy, not an alias: IRPF90 has no way to name a slice or a
 ! transpose. Computed lazily, so a closure that never consumes it pays
 ! nothing.
 END_DOC
 integer(size_t) :: i
 integer :: k
 PROVIDE psi_l_coef_sorted_bi_ortho
 do i = 1, psi_selectors_size
   do k = 1, N_states
     psi_selectors_coef_l(k,i) = psi_l_coef_sorted_bi_ortho(i,k)
   enddo
 enddo
END_PROVIDER

BEGIN_PROVIDER [ double precision, psi_selectors_coef_r, (N_states,psi_selectors_size) ]
 implicit none
 BEGIN_DOC
 ! Right coefficient $c_i$ of each selector: the second slab of
 ! psi_selectors_coef_transp_tc, i.e. psi_r_coef_sorted_bi_ortho
 ! (fci_tc_bi/selectors.irp.f:46/65), which is what
 ! get_d0_transp.irp.f:62 multiplies the transposed element by.
 !
 ! At u = 0 the two vectors coincide up to their normalisation and this
 ! array differs from psi_selectors_coef_l by that one factor; the tau=0
 ! test asserts sum_i l_i r_i = 1 instead, which is the bi-orthonormality
 ! the selection assumes.
 END_DOC
 integer(size_t) :: i
 integer :: k
 PROVIDE psi_r_coef_sorted_bi_ortho
 do i = 1, psi_selectors_size
   do k = 1, N_states
     psi_selectors_coef_r(k,i) = psi_r_coef_sorted_bi_ortho(i,k)
   enddo
 enddo
END_PROVIDER

BEGIN_PROVIDER [ double precision, psi_selectors_coef_lr, (N_states,2,psi_selectors_size) ]
 implicit none
 BEGIN_DOC
 ! The two metric slabs of each selector as one contiguous (N_states,2)
 ! block per selector: slab 1 is psi_selectors_coef_l, slab 2 is
 ! psi_selectors_coef_r. The driver passes psi_selectors_coef_lr(1,1,i)
 ! to get_d0/get_d1/get_d2; the transcorrelated bodies of those declare
 ! the dummy coefs(N_states,2) and so read both slabs, which is what the
 ! fork's select_singles_and_doubles handed its get_d*_new/_transp twins
 ! as psi_selectors_coef_transp_tc(1,1,interesting(i)). In this closure
 ! the two slabs are psi_l_coef_sorted_bi_ortho and
 ! psi_r_coef_sorted_bi_ortho; they are read here from tc_bi_ortho,
 ! which is in this module's NEED, so that the standalone build edge of
 ! cipsi_tc_bi_ortho (whose closure has no fci_tc_bi) resolves them.
 END_DOC
 integer(size_t) :: i
 integer :: k
 PROVIDE psi_l_coef_sorted_bi_ortho psi_r_coef_sorted_bi_ortho
 do i = 1, psi_selectors_size
   do k = 1, N_states
     psi_selectors_coef_lr(k,1,i) = psi_l_coef_sorted_bi_ortho(i,k)
     psi_selectors_coef_lr(k,2,i) = psi_r_coef_sorted_bi_ortho(i,k)
   enddo
 enddo
END_PROVIDER

! --- The element accumulation of splash_pq ----------------------------
!
! The driver's splash_pq calls get_d0/get_d1/get_d2 with the core
! signatures; the transcorrelated bodies below dispatch on
! transpose_two_e_int to the fork's live twins, which fill the two
! numerators: the `mat` dummy plays mat_l and `mat_r` is the second
! numerator. This is the only way the names can resolve in this
! closure: the Hermitian bodies of the same names live in
! src/selectors_kernel, which is never linked beside this file.

subroutine get_d0(gen, phasemask, bannedOrb, banned, mat, hij_cache, mask, h, p, sp, coefs, mat_r)
 use sizet
 use bitmasks
 implicit none
 BEGIN_DOC
 ! Transcorrelated body of the nt <= 2 case of splash_pq (T5b rewire):
 ! dispatches on transpose_two_e_int to get_d0_transp/get_d0_new, which
 ! accumulate both numerators. `mat` is mat_l, `coefs` the
 ! (N_states,2) slab pair of psi_selectors_coef_lr, `hij_cache` the
 ! Hermitian map cache the fork has no use for and ignores.
 END_DOC
 integer(bit_kind), intent(in) :: gen(N_int,2), mask(N_int,2)
 integer(bit_kind), intent(in) :: phasemask(N_int,2)
 logical, intent(in) :: bannedOrb(mo_num, 2), banned(mo_num, mo_num,2)
 double precision, intent(inout) :: mat(N_states, mo_num, mo_num)
 double precision, intent(inout) :: hij_cache(mo_num, mo_num)
 double precision, intent(in) :: coefs(N_states,2)
 double precision, intent(inout) :: mat_r(N_states, mo_num, mo_num)
 integer, intent(in) :: sp
 integer(size_t), intent(in) :: h(0:2,2), p(0:4,2)
 if (transpose_two_e_int) then
   call get_d0_transp(gen, phasemask, bannedOrb, banned, mat, mat_r, mask, h, p, sp, coefs)
 else
   call get_d0_new(gen, phasemask, bannedOrb, banned, mat, mat_r, mask, h, p, sp, coefs)
 endif
end

subroutine get_d1(gen, phasemask, bannedOrb, banned, mat, mask, h, p, sp, coefs, mat_r)
 use sizet
 use bitmasks
 implicit none
 BEGIN_DOC
 ! Transcorrelated body of the nt == 3 case of splash_pq: dispatches on
 ! transpose_two_e_int to get_d1_transp/get_d1_new, which accumulate
 ! both numerators.
 END_DOC
 integer(bit_kind), intent(in) :: gen(N_int,2), mask(N_int,2)
 integer(bit_kind), intent(in) :: phasemask(N_int,2)
 logical, intent(in) :: bannedOrb(mo_num, 2), banned(mo_num, mo_num,2)
 double precision, intent(inout) :: mat(N_states, mo_num, mo_num)
 double precision, intent(in) :: coefs(N_states,2)
 double precision, intent(inout) :: mat_r(N_states, mo_num, mo_num)
 integer, intent(in) :: sp
 integer(size_t), intent(in) :: h(0:2,2), p(0:4,2)
 if (transpose_two_e_int) then
   call get_d1_transp(gen, phasemask, bannedOrb, banned, mat, mat_r, mask, h, p, sp, coefs)
 else
   call get_d1_new(gen, phasemask, bannedOrb, banned, mat, mat_r, mask, h, p, sp, coefs)
 endif
end

subroutine get_d2(gen, phasemask, bannedOrb, banned, mat, mask, h, p, sp, coefs, mat_r)
 use sizet
 use bitmasks
 implicit none
 BEGIN_DOC
 ! Transcorrelated body of the nt == 4 case of splash_pq: dispatches on
 ! transpose_two_e_int to get_d2_new_transp/get_d2_new, which
 ! accumulate both numerators.
 END_DOC
 integer(bit_kind), intent(in) :: gen(N_int,2), mask(N_int,2)
 integer(bit_kind), intent(in) :: phasemask(N_int,2)
 logical, intent(in) :: bannedOrb(mo_num, 2), banned(mo_num, mo_num,2)
 double precision, intent(inout) :: mat(N_states, mo_num, mo_num)
 double precision, intent(in) :: coefs(N_states,2)
 double precision, intent(inout) :: mat_r(N_states, mo_num, mo_num)
 integer, intent(in) :: sp
 integer(size_t), intent(in) :: h(0:2,2), p(0:4,2)
 if (transpose_two_e_int) then
   call get_d2_new_transp(gen, phasemask, bannedOrb, banned, mat, mat_r, mask, h, p, sp, coefs)
 else
   call get_d2_new(gen, phasemask, bannedOrb, banned, mat, mat_r, mask, h, p, sp, coefs)
 endif
end

! --- The Hamiltonian element ------------------------------------------

subroutine kernel_elem_l(bra, ket, val)
 use sizet
 use bitmasks
 implicit none
 BEGIN_DOC
 ! $\langle \chi_{bra} | H_{tc} | \Phi_{ket} \rangle$, $bra$ on the
 ! left basis: the value the fork accumulates into mat_l (multiplied by
 ! the left coefficient), i.e. the second output of the
 ! htilde_mu_mat_opt_bi_ortho_no_3e_both(det, gen, ...) call of
 ! get_d0_transp.irp.f:53 and get_d1_transp.irp.f:352.
 !
 ! htilde_mu_mat_opt_bi_ortho_no_3e(key_j, key_i, Nint, htot) is
 ! documented as $\langle key_j | H_{tc} | key_i \rangle$ with key_j on
 ! the LEFT basis (slater_tc/slater_tc_opt.irp.f:143), so bra is its
 ! first argument. Its name says what the fork does: the selection drops
 ! the three-electron terms, which is why the fork calls the `_no_3e`
 ! routine and not a `_tot` one (the only occurrence of
 ! htilde_mu_mat_bi_ortho_tot in the tree is the dead get_d3_htc of
 ! get_d.irp.f, and there is no such definition).
 !
 ! See docs/specs/t5a-kernel-design.md section 3 for the frozen
 ! signature; the value-by-value agreement with the fork is measured by
 ! kernel_check_tc.
 END_DOC
 integer(bit_kind), intent(in) :: bra(N_int,2), ket(N_int,2)
 double precision, intent(out) :: val
 PROVIDE N_int
 call htilde_mu_mat_opt_bi_ortho_no_3e(bra, ket, N_int, val)
end

subroutine kernel_elem_r(bra, ket, val)
 use sizet
 use bitmasks
 implicit none
 BEGIN_DOC
 ! $\langle \chi_{ket} | H_{tc} | \Phi_{bra} \rangle$: the transposed
 ! twin, the value the fork accumulates into mat_r (multiplied by the
 ! right coefficient), i.e. the first output of the
 ! htilde_mu_mat_opt_bi_ortho_no_3e_both(det, gen, ...) call of
 ! get_d0_transp.irp.f:53.
 !
 ! The whole body is the argument order of kernel_elem_l: the second
 ! numerator must never be a hand-written transpose at a call site.
 END_DOC
 integer(bit_kind), intent(in) :: bra(N_int,2), ket(N_int,2)
 double precision, intent(out) :: val
 PROVIDE N_int
 call htilde_mu_mat_opt_bi_ortho_no_3e(ket, bra, N_int, val)
end

subroutine kernel_diag(bra, ket, fock_diag_tmp, val)
 use sizet
 use bitmasks
 implicit none
 BEGIN_DOC
 ! $\epsilon_{ket} = \langle \Phi_{ket} | H_{tc} | \Phi_{ket} \rangle$,
 ! the zeroth-order diagonal of the candidate, as the fork computes it
 ! in selection.irp.f:922.
 !
 ! `bra` and `fock_diag_tmp` are ignored: the biorthogonal diagonal is
 ! rebuilt from ref_bitmask by diag_htilde_mu_mat_fock_bi_ortho
 ! (slater_tc/slater_tc_opt_diag.irp.f:46), so there is no degree<=2
 ! shortcut to feed with the generator's Fock diagonal. They stay in the
 ! signature because the driver and the Hermitian body set share it, and
 ! because the driver still builds the array: T5b deletes the plumbing,
 ! which is dead in the fork.
 END_DOC
 integer(bit_kind), intent(in) :: bra(N_int,2), ket(N_int,2)
 double precision, intent(in)  :: fock_diag_tmp(2,mo_num+1)
 double precision, intent(out) :: val
 double precision :: hmono, htwoe, hthree
 PROVIDE N_int
 call diag_htilde_mu_mat_fock_bi_ortho(N_int, ket, hmono, htwoe, hthree, val)
end

! --- The PT2 accounting and the selection weight ----------------------
!
! Ruling 5: the transcorrelated bodies of the two hooks the driver
! calls once per candidate and state. The weight is the fork's
! weight_selection cases, token for token, from the deleted
! cipsi_tc_bi_ortho/selection.irp.f: the two-sided quotient is
! sign-indefinite, so the energy selection ranks by |e_pert| whatever
! its sign, and the fork has no force-include rule. The accumulation
! gates on pt2_en_root inside the body (Ruling 3): plain root, the
! fork's split by sign; shifted root, core's accounting, so the
! shifted arm behaves like the Hermitian stopping.

subroutine kernel_accumulate(istate, e_pert, alpha_h_psi, pt2_data)
  use selection_types
  implicit none
  BEGIN_DOC
  ! Transcorrelated PT2/variance accounting of one candidate (state
  ! istate). Plain root: the fork's split of the two-sided quotient by
  ! sign -- a positive e_pert is not a PT2 lowering and is counted into
  ! the variance instead. Shifted root: core's accounting (the whole
  ! e_pert into the PT2, the variance term alpha_h_psi$^2$), which is
  ! sign-definite and must not be parked in the variance.
  END_DOC
  integer, intent(in) :: istate
  double precision, intent(in) :: e_pert(N_states)
  double precision, intent(in) :: alpha_h_psi
  type(pt2_type), intent(inout) :: pt2_data
  if (.not. pt2_en_root) then
    if(e_pert(istate).gt.0.d0)then
      pt2_data % variance(istate)  = pt2_data % variance(istate) + e_pert(istate)
    else
      pt2_data % pt2(istate)       = pt2_data % pt2(istate)      + e_pert(istate)
    endif
  else
    pt2_data % variance(istate)  = pt2_data % variance(istate) + alpha_h_psi * alpha_h_psi
    pt2_data % pt2(istate)       = pt2_data % pt2(istate)      + e_pert(istate)
  endif
end

subroutine kernel_weight(istate, e_pert, coef, psi_h_alpha, alpha_h_psi, s_weight, c0, is_cfg, w)
  implicit none
  BEGIN_DOC
  ! Updates w with the transcorrelated selection weight of one
  ! candidate (state istate): the fork's weight_selection cases, token
  ! for token -- energy selection ranks by $|$e_pert$|$ whatever its
  ! sign; case 5 weights the product of the two numerators; case 6 the
  ! squared coefficient; the CFG variants divide by c0. No
  ! force-include: the fork has no such rule.
  END_DOC
  integer, intent(in) :: istate
  double precision, intent(in) :: e_pert(N_states), coef(N_states)
  double precision, intent(in) :: psi_h_alpha, alpha_h_psi
  double precision, intent(in) :: s_weight(N_states,N_states)
  double precision, intent(in) :: c0(N_states)
  logical, intent(in) :: is_cfg
  double precision, intent(inout) :: w
  PROVIDE weight_selection

  select case (weight_selection)

    case(5)
      ! Variance selection
      if (is_cfg) then
        w = min(w, - psi_h_alpha * alpha_h_psi * s_weight(istate,istate)) &
          / c0(istate)
      else
        w = min(w, - psi_h_alpha * alpha_h_psi * s_weight(istate,istate))
      endif

    case(6)
      if (is_cfg) then
        w = min(w,- coef(istate) * coef(istate) * s_weight(istate,istate)) &
          / c0(istate)
      else
        w = min(w,- coef(istate) * coef(istate) * s_weight(istate,istate))
      endif

    case default
      ! Energy selection
      if (is_cfg) then
        w = min(w, -dabs(e_pert(istate)) * s_weight(istate,istate)) / c0(istate)
      else
        w = min(w, -dabs( e_pert(istate) ) * s_weight(istate,istate))
      endif

  end select

end
