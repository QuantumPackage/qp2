use sizet
use bitmasks

! Hermitian body set of the CIPSI selection kernel.
!
! The interface below is what a Hamiltonian implementation has to supply
! so that src/cipsi/selection.irp.f can serve both the one-Hamiltonian
! (Hermitian) and the transcorrelated (biorthogonal) case. This module
! carries the Hermitian bodies; the transcorrelated ones are
! plugins/local/cipsi_tc_bi_ortho/kernel_tc.irp.f. Both body sets define
! the same names, so they must never meet in one link closure: the
! modules that need this one (the programs fci, mrci, casscf_cipsi and
! mo_optimization) must not need the plugin, and the reverse.
!
! That is why the kernel is a module and not a flag: the
! transcorrelated bodies call htilde_mu_mat_opt_bi_ortho_no_3e and
! diag_htilde_mu_mat_fock_bi_ortho, which a core-only closure does not
! contain, so an `if` would still leave the reference unresolved. The
! precedent is src/cipsi_utils: it calls select_connected while its own
! NEED is `determinants utils`, and the tree resolves the driver at link
! time. This module is NOT in src/cipsi/NEED for the same reason: cipsi
! is reached from the transcorrelated closure through cipsi_utils, and a
! NEED from cipsi would drag the Hermitian bodies in beside the
! transcorrelated ones.
!
! Nothing here is called except kernel_diag() and kernel_elem_l(), which
! reproduce the expressions they replaced token for token; the
! transcorrelated bodies are the only callers of kernel_elem_r().

! --- Structural property of the implementation -----------------------

BEGIN_PROVIDER [ logical, kernel_is_hermitian ]
 implicit none
 BEGIN_DOC
 ! True for the one-Hamiltonian kernel: left and right functions coincide,
 ! so $\langle I | H | J \rangle = \langle J | H | I \rangle$ and the
 ! coefficient pair of the metric is one array.
 !
 ! False for the transcorrelated (biorthogonal) kernel.
 !
 ! This is a property of the integrals the executable links, not a run
 ! parameter: each kernel module sets its own value and no driver writes
 ! it. It is what lets the caller keep a Hermitian-only shortcut (the
 ! `_exc` diagonal of selection.irp.f) without that shortcut ever running
 ! against biorthogonal integrals.
 END_DOC
 kernel_is_hermitian = .True.
END_PROVIDER

! --- Physics switches ------------------------------------------------

BEGIN_PROVIDER [ logical, pt2_en_root ]
 implicit none
 BEGIN_DOC
 ! If True the PT2 energy of a candidate is the Hermitian Epstein-Nesbet
 ! root
 ! $\tilde E^{(2)} = \frac{1}{2}\left(\sqrt{\Delta^2+(2\alpha)^2}
 ! -\Delta\right)$, with $\alpha = \langle \psi | H | I \rangle$ and
 ! $\Delta = \tilde E^{(0)} - \epsilon_I$.
 !
 ! If False it is the plain quotient of the two-sided numerator,
 ! $\tilde E^{(2)} = \alpha_L \alpha_R / \Delta$ (doc 135, eq:pt2_sci),
 ! which is the transcorrelated selection criterion.
 !
 ! Default .True. reproduces src/cipsi/selection.irp.f:821-828. The
 ! transcorrelated kernel sets .False. to reproduce
 ! plugins/local/cipsi_tc_bi_ortho/selection.irp.f:927-929.
 !
 ! Independent of kernel_is_hermitian: the transcorrelated
 ! denominator-swap A/B (T5a section 6) flips this one alone, in a
 ! biorthogonal run, and then the Hermitian `_exc` shortcut must stay
 ! off.
 END_DOC
 pt2_en_root = .True.
END_PROVIDER

BEGIN_PROVIDER [ logical, do_singles_selection ]
 implicit none
 BEGIN_DOC
 ! If True, the single excitations of subset 1 are offered to the
 ! selection (the `select_singles` block of select_connected).
 !
 ! Default .True. reproduces src/cipsi/selection.irp.f:112-115. The
 ! transcorrelated kernel sets .False. because
 ! plugins/local/cipsi_tc_bi_ortho/selection.irp.f:95-98 comments that
 ! call out: the fork's singles were never ported.
 END_DOC
 do_singles_selection = .True.
END_PROVIDER

! --- The zeroth-order energy ------------------------------------------

BEGIN_PROVIDER [ double precision, kernel_e0, (N_states) ]
 implicit none
 BEGIN_DOC
 ! $\tilde E^{(0)}_s$, the zeroth-order energy of state $s$: the E0 of
 ! the PT2 denominator, $\Delta = $ kernel_e0(istate) $- \epsilon_I$.
 !
 ! Hermitian: pt2_E0_denominator, whose own body dispatches on h0_type.
 ! Transcorrelated: eigval_right_tc_bi_orth, i.e. the right eigenvalue of
 ! H_tc, which is what the fork installs by *replacing*
 ! pt2_E0_denominator in cipsi_tc_bi_ortho/energy.irp.f:9-16.
 !
 ! A provider and not an argument: the value is constant for a run, and
 ! select_connected() already takes E0(N_states) as a dummy, so the only
 ! change a driver needs is which array it passes.
 !
 ! This provider is why the module NEEDs cipsi: the entity it copies is
 ! defined in src/cipsi/energy.irp.f, the only file of the tree that
 ! dispatches on h0_type.
 END_DOC
 PROVIDE pt2_E0_denominator
 kernel_e0 = pt2_E0_denominator
END_PROVIDER

! --- The metric: which coefficient multiplies which element -----------

BEGIN_PROVIDER [ double precision, psi_selectors_coef_l, (N_states,psi_selectors_size) ]
 implicit none
 BEGIN_DOC
 ! Left coefficient $d_i$ (doc 135's $\langle \chi^{(0)}|$) of each
 ! selector, transposed like psi_selectors_coef_transp.
 !
 ! Hermitian: the same numbers as psi_selectors_coef_transp.
 ! Transcorrelated: slab 1 of psi_selectors_coef_transp_tc, i.e.
 ! psi_l_coef_sorted_bi_ortho.
 !
 ! A copy, not an alias: IRPF90 has no way to name a slice. It is
 ! computed lazily, so a closure that never consumes it pays nothing.
 END_DOC
 PROVIDE psi_selectors_coef_transp
 psi_selectors_coef_l = psi_selectors_coef_transp
END_PROVIDER

BEGIN_PROVIDER [ double precision, psi_selectors_coef_r, (N_states,psi_selectors_size) ]
 implicit none
 BEGIN_DOC
 ! Right coefficient $c_i$ (doc 135's $\Phi^{(0)}$) of each selector.
 !
 ! Hermitian: the same numbers as psi_selectors_coef_transp -- the pair
 ! is degenerate and a kernel must not rely on the two arrays being
 ! distinct objects.
 ! Transcorrelated: slab 2 of psi_selectors_coef_transp_tc, i.e.
 ! psi_r_coef_sorted_bi_ortho. Must be checked equal to the existing
 ! psi_selectors_coef before the two names are merged (T5b).
 END_DOC
 PROVIDE psi_selectors_coef_transp
 psi_selectors_coef_r = psi_selectors_coef_transp
END_PROVIDER

! --- The Hamiltonian element ------------------------------------------

subroutine kernel_elem_l(bra, ket, val)
 use sizet
 use bitmasks
 implicit none
 BEGIN_DOC
 ! $\langle \chi_{bra} | H | \Phi_{ket} \rangle$: the element whose bra
 ! slots carry the left function, $bra$ developed on the left basis.
 !
 ! Hermitian: i_H_j, since left and right coincide.
 ! Transcorrelated: htilde_mu_mat_opt_bi_ortho_no_3e(bra, ket, N_int, val).
 !
 ! Called by get_d1() and get_d0() where those used to call i_h_j directly:
 ! that is the only single-determinant element the Hermitian selection
 ! path evaluates (elsewhere get_d* sums two-electron integrals).
 END_DOC
 integer(bit_kind), intent(in) :: bra(N_int,2), ket(N_int,2)
 double precision, intent(out) :: val
 PROVIDE N_int
 call i_H_j(bra, ket, N_int, val)
end

subroutine kernel_elem_r(bra, ket, val)
 use sizet
 use bitmasks
 implicit none
 BEGIN_DOC
 ! The transposed twin of kernel_elem_l:
 ! $\langle \chi_{ket} | H | \Phi_{bra} \rangle$.
 !
 ! Written once here so that the second numerator of the selection
 ! criterion is never a hand-written transpose at a call site: the
 ! transposed implementation is
 ! htilde_mu_mat_opt_bi_ortho_no_3e(ket, bra, N_int, val), the *argument
 ! order* being the whole point, and the Hermitian implementation is
 ! i_H_j(bra, ket, N_int, val), which is the same number because $H$ is
 ! symmetric.
 !
 ! The tau=0 test of T5a section 5 asserts val_l == val_r element wise
 ! for the Hermitian kernel: this routine is what that test pins.
 !
 ! Not called yet: the Hermitian path has no second numerator to build,
 ! and the transcorrelated accumulation (T5b) is its only caller.
 END_DOC
 integer(bit_kind), intent(in) :: bra(N_int,2), ket(N_int,2)
 double precision, intent(out) :: val
 PROVIDE N_int
 call i_H_j(bra, ket, N_int, val)
end

subroutine kernel_diag(bra, ket, fock_diag_tmp, val)
 use sizet
 use bitmasks
 implicit none
 BEGIN_DOC
 ! $\epsilon_{ket} = \langle \Phi_{ket} | H | \Phi_{ket} \rangle$, the
 ! zeroth-order diagonal of the candidate.
 !
 ! `bra` is the generator: the Hermitian implementation uses it only as
 ! the reference of the degree<=2 shortcut of diag_H_mat_elem_fock, and
 ! the biorthogonal implementation must ignore it (its own
 ! diag_htilde_mu_mat_fock_bi_ortho rebuilds from ref_bitmask).
 !
 ! `fock_diag_tmp` is build_fock_tmp() of `bra`, declared here with its
 ! true (2,mo_num+1) rank so that the sequence association the callers
 ! currently make through a (mo_num) dummy stays correct; T5b deletes
 ! the plumbing, which is dead in the fork.
 !
 ! Not kernel_elem_l(bra,bra): the Fock-diagonal route sums the same
 ! quantity in another order, and that order is what the Hermitian
 ! numbers were produced with.
 END_DOC
 integer(bit_kind), intent(in) :: bra(N_int,2), ket(N_int,2)
 double precision, intent(in)  :: fock_diag_tmp(2,mo_num+1)
 double precision, intent(out) :: val
 double precision, external :: diag_H_mat_elem_fock
 PROVIDE N_int
 val = diag_H_mat_elem_fock(bra, ket, fock_diag_tmp, N_int)
end
