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

BEGIN_PROVIDER [ double precision, psi_selectors_coef_lr, (N_states,2,psi_selectors_size) ]
 implicit none
 BEGIN_DOC
 ! The two metric slabs of each selector as one contiguous (N_states,2)
 ! block per selector: the driver passes psi_selectors_coef_lr(1,1,i) to
 ! get_d0/get_d1/get_d2, whose Hermitian bodies declare the dummy
 ! coefs(N_states) and so read the first $N_\text{states}$ doubles --
 ! the same doubles they read through psi_selectors_coef_l before T5b,
 ! bit for bit -- while the transcorrelated bodies declare
 ! coefs(N_states,2) and read both slabs. Hermitian: both slabs are
 ! psi_selectors_coef_transp.
 END_DOC
 integer(size_t) :: i
 integer :: k
 PROVIDE psi_selectors_coef_transp
 do i = 1, psi_selectors_size
   do k = 1, N_states
     psi_selectors_coef_lr(k,1,i) = psi_selectors_coef_transp(k,i)
     psi_selectors_coef_lr(k,2,i) = psi_selectors_coef_transp(k,i)
   enddo
 enddo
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

! --- The element accumulation of splash_pq ----------------------------
!
! The Hermitian get_d0/get_d1/get_d2 bodies of the driver's splash_pq.
! They were inline in src/cipsi/selection.irp.f until T5b; they live
! here because the transcorrelated closure links the driver too and
! defines its own bodies of the same names (kernel_tc.irp.f): two
! strong definitions of one name in one link do not resolve, so each
! body set sits in a module the other closure never links. The only
! change to the bodies themselves is the mat_r argument, which the
! Hermitian bodies accept for signature parity with the driver's call
! sites and never write: the caller binds it to mat.

subroutine get_d2(gen, phasemask, bannedOrb, banned, mat, mask, h, p, sp, coefs, mat_r)
 use sizet
  use bitmasks
  implicit none
  BEGIN_DOC
  ! nt == 4 case of splash_pq: the internal determinant
  ! occupies 4 orbitals not in the two-hole mask. Adds to
  ! mat(k, r, s) the contribution coefs(k) * <det|H|alpha>,
  ! alpha = mask + (r, s) with (r, s) among the 4 orbitals;
  ! the element is a two-electron integral (or difference
  ! of two) signed by get_phase_bi. mat_r is accepted for
  ! signature parity and never written by this Hermitian body.
  END_DOC

  integer(bit_kind), intent(in) :: mask(N_int, 2), gen(N_int, 2)
  integer(bit_kind), intent(in) :: phasemask(N_int,2)
  logical, intent(in) :: bannedOrb(mo_num, 2), banned(mo_num, mo_num,2)
  double precision, intent(in) :: coefs(N_states)
  double precision, intent(inout) :: mat(N_states, mo_num, mo_num)
  double precision, intent(in) :: mat_r(N_states, mo_num, mo_num)
  integer, intent(in) :: sp
  integer(size_t), intent(in) :: h(0:2,2), p(0:4,2)

  double precision, external :: get_phase_bi, mo_two_e_integral

  integer(size_t) :: puti, putj, tip
  integer :: i, j, k, ma, mi
  integer(size_t) :: h1, h2, p1, p2
  integer :: i1, i2
  double precision :: hij, phase

  integer, parameter:: turn2d(2,3,4) = reshape((/0,0, 0,0, 0,0,  3,4, 0,0, 0,0,  2,4, 1,4, 0,0,  2,3, 1,3, 1,2 /), (/2,3,4/))
  integer, parameter :: turn2(2) = (/2, 1/)
  integer, parameter :: turn3(2,3) = reshape((/2,3,  1,3, 1,2/), (/2,3/))

  integer :: bant
  bant = 1

  PROVIDE mo_integrals_threshold
  tip = p(0,1) * p(0,2)

  ma = sp
  if(p(0,1) > p(0,2)) ma = 1
  if(p(0,1) < p(0,2)) ma = 2
  mi = mod(ma, 2) + 1

  if(sp == 3) then
    if(ma == 2) bant = 2

    if(tip == 3) then
      puti = p(1, mi)
      if(bannedOrb(puti, mi)) return
      h1 = h(1, ma)
      h2 = h(2, ma)

      do i = 1, 3
        putj = p(i, ma)
        if(banned(putj,puti,bant)) cycle
        i1 = turn3(1,i)
        i2 = turn3(2,i)
        p1 = p(i1, ma)
        p2 = p(i2, ma)

        hij = mo_two_e_integral(p1, p2, h1, h2) - mo_two_e_integral(p2, p1, h1, h2)
        if (dabs(hij) < mo_integrals_threshold) cycle

        hij = hij * get_phase_bi(phasemask, ma, ma, h1, p1, h2, p2, N_int)

        if(ma == 1) then
          !DIR$ LOOP COUNT AVG(4)
          do k=1,N_states
            mat(k, putj, puti) = mat(k, putj, puti) + coefs(k) * hij
          enddo
        else
          !DIR$ LOOP COUNT AVG(4)
          do k=1,N_states
            mat(k, puti, putj) = mat(k, puti, putj) + coefs(k) * hij
          enddo
        end if
      end do
    else
      h1 = h(1,1)
      h2 = h(1,2)
      do j = 1,2
        putj = p(j, 2)
        if(bannedOrb(putj, 2)) cycle
        p2 = p(turn2(j), 2)
        do i = 1,2
          puti = p(i, 1)

          if(banned(puti,putj,bant) .or. bannedOrb(puti,1)) cycle
          p1 = p(turn2(i), 1)

          hij = mo_two_e_integral(p1, p2, h1, h2)
          if (dabs(hij) > mo_integrals_threshold) then
            hij = hij * get_phase_bi(phasemask, 1, 2, h1, p1, h2, p2, N_int)
            !DIR$ LOOP COUNT AVG(4)
            do k=1,N_states
              mat(k, puti, putj) = mat(k, puti, putj) + coefs(k) * hij
            enddo
          endif
        end do
      end do
    end if

  else
    if(tip == 0) then
      h1 = h(1, ma)
      h2 = h(2, ma)
      do i=1,3
        puti = p(i, ma)
        if(bannedOrb(puti,ma)) cycle
        do j=i+1,4
          putj = p(j, ma)
          if(bannedOrb(putj,ma)) cycle
          if(banned(puti,putj,1)) cycle

          i1 = turn2d(1, i, j)
          i2 = turn2d(2, i, j)
          p1 = p(i1, ma)
          p2 = p(i2, ma)
          hij = mo_two_e_integral(p1, p2, h1, h2) - mo_two_e_integral(p2,p1, h1, h2)
          if (dabs(hij) < mo_integrals_threshold) cycle

          hij = hij * get_phase_bi(phasemask, ma, ma, h1, p1, h2, p2, N_int)
          !DIR$ LOOP COUNT AVG(4)
          do k=1,N_states
            mat(k, puti, putj) = mat(k, puti, putj) +coefs(k) * hij
          enddo
        end do
      end do
    else if(tip == 3) then
      h1 = h(1, mi)
      h2 = h(1, ma)
      p1 = p(1, mi)
      do i=1,3
        puti = p(turn3(1,i), ma)
        if(bannedOrb(puti,ma)) cycle
        putj = p(turn3(2,i), ma)
        if(bannedOrb(putj,ma)) cycle
        if(banned(puti,putj,1)) cycle
        p2 = p(i, ma)

        hij = mo_two_e_integral(p1, p2, h1, h2)
        if (dabs(hij) < mo_integrals_threshold) cycle

        hij = hij * get_phase_bi(phasemask, mi, ma, h1, p1, h2, p2, N_int)
        if (puti < putj) then
          !DIR$ LOOP COUNT AVG(4)
          do k=1,N_states
            mat(k, puti, putj) = mat(k, puti, putj) + coefs(k) * hij
          enddo
        else
          !DIR$ LOOP COUNT AVG(4)
          do k=1,N_states
            mat(k, putj, puti) = mat(k, putj, puti) + coefs(k) * hij
          enddo
        endif
      end do
    else ! tip == 4
      puti = p(1, sp)
      putj = p(2, sp)
      if(.not. banned(puti,putj,1)) then
        p1 = p(1, mi)
        p2 = p(2, mi)
        h1 = h(1, mi)
        h2 = h(2, mi)
        hij = (mo_two_e_integral(p1, p2, h1, h2) - mo_two_e_integral(p2,p1, h1, h2))
        if (hij /= 0.d0) then
          hij = hij * get_phase_bi(phasemask, mi, mi, h1, p1, h2, p2, N_int)
          !DIR$ LOOP COUNT AVG(4)
          do k=1,N_states
            mat(k, puti, putj) = mat(k, puti, putj) + coefs(k) * hij
          enddo
        end if
      end if
    end if
  end if
end


subroutine get_d1(gen, phasemask, bannedOrb, banned, mat, mask, h, p, sp, coefs, mat_r)
 use sizet
  use bitmasks
  implicit none
  BEGIN_DOC
  ! nt == 3 case of splash_pq: the internal determinant
  ! occupies 3 orbitals not in the two-hole mask. Adds to
  ! mat(k, r, s) the contribution coefs(k) * <det|H|alpha>,
  ! alpha = mask + (r, s) with one of (r, s) among the 3
  ! orbitals; the element is a two-electron integral with
  ! a fixed orbital, or i_h_j when both are among them.
  ! mat_r is accepted for signature parity and never written
  ! by this Hermitian body.
  END_DOC

  integer(bit_kind), intent(in)  :: mask(N_int, 2), gen(N_int, 2)
  integer(bit_kind), intent(in)  :: phasemask(N_int,2)
  logical, intent(in)            :: bannedOrb(mo_num, 2), banned(mo_num, mo_num,2)
  integer(bit_kind)              :: det(N_int, 2)
  double precision, intent(in)   :: coefs(N_states)
  double precision, intent(inout) :: mat(N_states, mo_num, mo_num)
  double precision, intent(in)   :: mat_r(N_states, mo_num, mo_num)
  integer, intent(in)            :: sp
  integer(size_t), intent(in)    :: h(0:2,2), p(0:4,2)

  double precision, external     :: get_phase_bi, mo_two_e_integral
  logical                        :: ok

  logical, allocatable           :: lbanned(:,:)
  integer(size_t)                :: puti, putj
  integer                        :: ma, mi, s1, s2, j
  integer(size_t)                :: i, i1, i2
  integer(size_t)                :: hfix, pfix, h1, h2, p1, p2, l
  integer                        :: k
  integer(size_t)                :: ib

  integer, parameter             :: turn2(2) = (/2,1/)
  integer, parameter             :: turn3(2,3) = reshape((/2,3,  1,3, 1,2/), (/2,3/))

  integer                        :: bant
  double precision, allocatable :: hij_cache1(:,:)
  double precision               :: hij, tmp_row(N_states, mo_num), tmp_row2(N_states, mo_num)
  PROVIDE mo_integrals_map N_int

  allocate (lbanned(mo_num, 2))
  allocate (hij_cache1(mo_num,2))
  lbanned = bannedOrb

  do i=1, p(0,1)
    lbanned(p(i,1), 1) = .true.
  end do
  do i=1, p(0,2)
    lbanned(p(i,2), 2) = .true.
  end do

  ma = 1
  if(p(0,2) >= 2) ma = 2
  mi = turn2(ma)

  bant = 1

  if(sp == 3) then
    !move MA
    if(ma == 2) bant = 2
    puti = p(1,mi)
    hfix = h(1,ma)
    p1 = p(1,ma)
    p2 = p(2,ma)
    if(.not. bannedOrb(puti, mi)) then
            call get_mo_two_e_integrals(hfix, p1, p2, int(mo_num,size_t), &
                                  hij_cache1(1,1), mo_integrals_map)
            call get_mo_two_e_integrals(hfix, p2, p1, int(mo_num,size_t), &
                                  hij_cache1(1,2), mo_integrals_map)
      tmp_row = 0d0
      do putj=1, hfix-1
        if(lbanned(putj, ma)) cycle
        if(banned(putj, puti,bant)) cycle
        hij = hij_cache1(putj,1) - hij_cache1(putj,2)
        if (hij /= 0.d0) then
          hij = hij * get_phase_bi(phasemask, ma, ma, putj, p1, hfix, p2, N_int)
          !DIR$ LOOP COUNT AVG(4)
          do k=1,N_states
            tmp_row(k,putj) = tmp_row(k,putj) + hij * coefs(k)
          enddo
        endif
      end do
      do putj=hfix+1, mo_num
        if(lbanned(putj, ma)) cycle
        if(banned(putj, puti,bant)) cycle
        hij = hij_cache1(putj,2) - hij_cache1(putj,1)
        if (hij /= 0.d0) then
          hij = hij * get_phase_bi(phasemask, ma, ma, hfix, p1, putj, p2, N_int)
          !DIR$ LOOP COUNT AVG(4)
          do k=1,N_states
            tmp_row(k,putj) = tmp_row(k,putj) + hij * coefs(k)
          enddo
        endif
      end do

      if(ma == 1) then
        mat(1:N_states,1:mo_num,puti) = mat(1:N_states,1:mo_num,puti) + tmp_row(1:N_states,1:mo_num)
      else
        do l=1,mo_num
          !DIR$ LOOP COUNT AVG(4)
          do k=1,N_states
            mat(k,puti,l) = mat(k,puti,l) + tmp_row(k,l)
          enddo
        enddo
      end if
    end if

    !MOVE MI
    pfix = p(1,mi)
    tmp_row = 0d0
    tmp_row2 = 0d0
        call get_mo_two_e_integrals(hfix, pfix, p1, int(mo_num,size_t), &
                                hij_cache1(1,1), mo_integrals_map)
        call get_mo_two_e_integrals(hfix, pfix, p2, int(mo_num,size_t), &
                                hij_cache1(1,2), mo_integrals_map)
    putj = p1
    do puti=1,mo_num !HOT
      if(lbanned(puti,mi)) cycle
      !p1 fixed
      putj = p1
      if(.not. banned(putj,puti,bant)) then
        hij = hij_cache1(puti,2)
        if (hij /= 0.d0) then
          hij = hij * get_phase_bi(phasemask, ma, mi, hfix, p2, puti, pfix, N_int)
          !DIR$ LOOP COUNT AVG(4)
          do k=1,N_states
            tmp_row(k,puti) = tmp_row(k,puti) + hij * coefs(k)
          enddo
        endif
      end if
!    enddo
!
      putj = p2
!    do puti=1,mo_num !HOT
      if(.not. banned(putj,puti,bant)) then
        hij = hij_cache1(puti,1)
        if (hij /= 0.d0) then
          hij = hij * get_phase_bi(phasemask, ma, mi, hfix, p1, puti, pfix, N_int)
          do k=1,N_states
            tmp_row2(k,puti) = tmp_row2(k,puti) + hij * coefs(k)
          enddo
        endif
      end if
    end do

    if(mi == 1) then
      mat(:,:,p1) = mat(:,:,p1) + tmp_row(:,:)
      mat(:,:,p2) = mat(:,:,p2) + tmp_row2(:,:)
    else
      do l=1,mo_num
        !DIR$ LOOP COUNT AVG(4)
        do k=1,N_states
          mat(k,p1,l) = mat(k,p1,l) + tmp_row(k,l)
          mat(k,p2,l) = mat(k,p2,l) + tmp_row2(k,l)
        enddo
      enddo
    end if

  else  ! sp /= 3

    if(p(0,ma) == 3) then
      do i=1,3
        hfix = h(1,ma)
        puti = p(i, ma)
        p1 = p(turn3(1,i), ma)
        p2 = p(turn3(2,i), ma)
        call get_mo_two_e_integrals(hfix, p1, p2, int(mo_num,size_t), &
                                    hij_cache1(1,1), mo_integrals_map)
        call get_mo_two_e_integrals(hfix, p2, p1, int(mo_num,size_t), &
                                    hij_cache1(1,2), mo_integrals_map)
        tmp_row = 0d0
        do putj=1,hfix-1
          if(banned(putj,puti,1)) cycle
          if(lbanned(putj,ma)) cycle
          hij = hij_cache1(putj,1) - hij_cache1(putj,2)
          if (hij /= 0.d0) then
            hij = hij * get_phase_bi(phasemask, ma, ma, putj, p1, hfix, p2, N_int)
            tmp_row(:,putj) = tmp_row(:,putj) + hij * coefs(:)
          endif
        end do
        do putj=hfix+1,mo_num
          if(banned(putj,puti,1)) cycle
          if(lbanned(putj,ma)) cycle
          hij = hij_cache1(putj,2) - hij_cache1(putj,1)
          if (hij /= 0.d0) then
            hij = hij * get_phase_bi(phasemask, ma, ma, hfix, p1, putj, p2, N_int)
            tmp_row(:,putj) = tmp_row(:,putj) + hij * coefs(:)
          endif
        end do

        mat(:, :puti-1, puti) = mat(:, :puti-1, puti) + tmp_row(:,:puti-1)
        do l=puti,mo_num
          !DIR$ LOOP COUNT AVG(4)
          do k=1,N_states
            mat(k, puti, l) = mat(k, puti,l) + tmp_row(k,l)
          enddo
        enddo
      end do
    else
      hfix = h(1,mi)
      pfix = p(1,mi)
      p1 = p(1,ma)
      p2 = p(2,ma)
      tmp_row = 0d0
      tmp_row2 = 0d0
            call get_mo_two_e_integrals(hfix, p1, pfix, int(mo_num,size_t), &
                                  hij_cache1(1,1), mo_integrals_map)
            call get_mo_two_e_integrals(hfix, p2, pfix, int(mo_num,size_t), &
                                  hij_cache1(1,2), mo_integrals_map)
      putj = p2
      do puti=1,mo_num
        if(lbanned(puti,ma)) cycle
        putj = p2
        if(.not. banned(puti,putj,1)) then
          hij = hij_cache1(puti,1)
          if (hij /= 0.d0) then
            hij = hij * get_phase_bi(phasemask, mi, ma, hfix, pfix, puti, p1, N_int)
            !DIR$ LOOP COUNT AVG(4)
            do k=1,N_states
              tmp_row(k,puti) = tmp_row(k,puti) + hij * coefs(k)
            enddo
          endif
        end if

        putj = p1
        if(.not. banned(puti,putj,1)) then
          hij = hij_cache1(puti,2)
          if (hij /= 0.d0) then
            hij = hij * get_phase_bi(phasemask, mi, ma, hfix, pfix, puti, p2, N_int)
            do k=1,N_states
              tmp_row2(k,puti) = tmp_row2(k,puti) + hij * coefs(k)
            enddo
          endif
        end if
      end do
      mat(:,:p2-1,p2) = mat(:,:p2-1,p2) + tmp_row(:,:p2-1)
      do l=p2,mo_num
        !DIR$ LOOP COUNT AVG(4)
        do k=1,N_states
          mat(k,p2,l) = mat(k,p2,l) + tmp_row(k,l)
        enddo
      enddo
      mat(:,:p1-1,p1) = mat(:,:p1-1,p1) + tmp_row2(:,:p1-1)
      do l=p1,mo_num
        !DIR$ LOOP COUNT AVG(4)
        do k=1,N_states
          mat(k,p1,l) = mat(k,p1,l) + tmp_row2(k,l)
        enddo
      enddo
    end if
  end if
  deallocate(lbanned,hij_cache1)

 !! MONO
    if(sp == 3) then
      s1 = 1
      s2 = 2
    else
      s1 = sp
      s2 = sp
    end if

    do i1=1,p(0,s1)
      ib = 1
      if(s1 == s2) ib = i1+1
      do i2=ib,p(0,s2)
        p1 = p(i1,s1)
        p2 = p(i2,s2)
        if(bannedOrb(p1, s1) .or. bannedOrb(p2, s2) .or. banned(p1, p2, 1)) cycle
        call apply_particles(mask, s1, p1, s2, p2, det, ok, N_int)
        call kernel_elem_l(gen, det, hij)
        !DIR$ LOOP COUNT AVG(4)
        do k=1,N_states
          mat(k, p1, p2) = mat(k, p1, p2) + coefs(k) * hij
        enddo
      end do
    end do
end


subroutine get_d0(gen, phasemask, bannedOrb, banned, mat, hij_cache, mask, h, p, sp, coefs, mat_r)
 use sizet
  use bitmasks
  implicit none
  BEGIN_DOC
  ! Case of splash_pq where the internal determinant has
  ! at most 2 orbitals not in the two-hole mask. Adds to
  ! mat(k, r, s) the contribution coefs(k) * <det|H|alpha>,
  ! alpha = mask + (r, s); the element is a two-electron
  ! integral signed by get_phase_bi, or i_h_j when (r, s)
  ! overlaps those orbitals. mat_r is accepted for signature
  ! parity and never written by this Hermitian body.
  END_DOC

  integer(bit_kind), intent(in) :: gen(N_int, 2), mask(N_int, 2)
  integer(bit_kind), intent(in) :: phasemask(N_int,2)
  logical, intent(in) :: bannedOrb(mo_num, 2), banned(mo_num, mo_num,2)
  integer(bit_kind) :: det(N_int, 2)
  double precision, intent(in) :: coefs(N_states)
  double precision, intent(inout) :: mat(N_states, mo_num, mo_num)
  integer, intent(in) :: sp
  integer(size_t), intent(in) :: h(0:2,2), p(0:4,2)

  integer(size_t) :: h1, h2, p1, p2, puti, putj
  integer :: i, j, k, s
  double precision :: hij, phase
  double precision, external :: get_phase_bi, mo_two_e_integral
  logical :: ok

  integer, parameter :: bant=1

  double precision, intent(inout) :: hij_cache(mo_num, mo_num)
  double precision, intent(in) :: mat_r(N_states, mo_num, mo_num)

  PROVIDE mo_integrals_threshold

  if(sp == 3) then ! AB

    h1 = p(1,1)
    h2 = p(1,2)
        call get_mo_two_e_integrals_ij(h2, h1, int(mo_num,size_t), hij_cache, &
                                   mo_integrals_map)
    do p1=1, mo_num
      if(bannedOrb(p1, 1)) cycle
      do p2=1, mo_num
        if(bannedOrb(p2,2)) cycle
        if(banned(p1, p2, bant)) cycle ! rentable?
        if(p1 == h1 .or. p2 == h2) then
          call apply_particles(mask, 1,p1,2,p2, det, ok, N_int)
          call kernel_elem_l(gen, det, hij)
        else
          phase = get_phase_bi(phasemask, 1, 2, h1, p1, h2, p2, N_int)
          hij = hij_cache(p2,p1) * phase
        end if
        if (dabs(hij) < mo_integrals_threshold) cycle
        !DIR$ LOOP COUNT AVG(4)
        do k=1,N_states
          mat(k, p1, p2) = mat(k, p1, p2) + coefs(k) * hij  ! HOTSPOT
        enddo
      end do
    end do

  else ! AA BB

    p1 = p(1,sp)
    p2 = p(2,sp)
        call get_mo_two_e_integrals_ij(p2, p1, int(mo_num,size_t), hij_cache, &
                                   mo_integrals_map)
    do puti=1, mo_num
      if (bannedOrb(puti, sp)) cycle
      do putj=puti+1, mo_num
        if(bannedOrb(putj, sp)) cycle
        if(banned(puti, putj, bant)) cycle ! rentable?
        if(puti == p1 .or. putj == p2 .or. puti == p2 .or. putj == p1) then
          call apply_particles(mask, sp,puti,sp,putj, det, ok, N_int)
          call kernel_elem_l(gen, det, hij)
          if (dabs(hij) < mo_integrals_threshold) cycle
        else
          hij = hij_cache(putj,puti) - hij_cache(puti,putj)
          if (dabs(hij) < mo_integrals_threshold) cycle
          hij = hij * get_phase_bi(phasemask, sp, sp, puti, p1 , putj, p2, N_int)
        end if
        !DIR$ LOOP COUNT AVG(4)
        do k=1,N_states
          mat(k, puti, putj) = mat(k, puti, putj) + coefs(k) * hij
        enddo
      end do
    end do

  end if

end

! --- The PT2 accounting and the selection weight ----------------------
!
! Ruling 5: the two remaining physics branches of the driver's
! fill_buffer_$DOUBLE move into the kernel body sets, like kernel_diag
! before them. The shared driver keeps no physics branch for
! weight/accumulate: each closure links its own bodies of these names.
! The Hermitian bodies below are the token-verbatim port of the code
! that stood inline in fill_buffer_$DOUBLE; the transcorrelated ones
! (kernel_tc.irp.f) carry the fork's semantics.

subroutine kernel_accumulate(istate, e_pert, alpha_h_psi, pt2_data)
  use selection_types
  implicit none
  BEGIN_DOC
  ! Accumulates the PT2 and variance contribution of one candidate
  ! (state istate) into pt2_data: the Hermitian accounting exactly as
  ! it stood inline in fill_buffer_$DOUBLE, i.e. the variance term is
  ! alpha_h_psi$^2$ and the whole e_pert goes into the PT2.
  END_DOC
  integer, intent(in) :: istate
  double precision, intent(in) :: e_pert(N_states)
  double precision, intent(in) :: alpha_h_psi
  type(pt2_type), intent(inout) :: pt2_data
  pt2_data % variance(istate)  = pt2_data % variance(istate) + alpha_h_psi * alpha_h_psi
  pt2_data % pt2(istate)       = pt2_data % pt2(istate)      + e_pert(istate)
end

subroutine kernel_weight(istate, e_pert, coef, psi_h_alpha, alpha_h_psi, s_weight, c0, is_cfg, w)
  implicit none
  BEGIN_DOC
  ! Updates w with the selection weight of one candidate (state
  ! istate): the weight_selection cases exactly as they stood inline in
  ! fill_buffer_$DOUBLE (energy selection: min with e_pert weighted;
  ! case 5: the alpha_h_psi$^2$ variance selection; case 6: the
  ! coefficient selection; the CFG variants divide by c0), plus the
  ! force-include of candidates with e_pert > 1d-8.
  !
  ! psi_h_alpha is unused by the Hermitian arms; it stays in the
  ! signature, which the two body sets share.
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
        w = min(w, - alpha_h_psi * alpha_h_psi * s_weight(istate,istate)) &
          / c0(istate)
      else
        w = min(w, - alpha_h_psi * alpha_h_psi * s_weight(istate,istate))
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
        w = min(w, e_pert(istate) * s_weight(istate,istate)) / c0(istate)
      else
        w = min(w, e_pert(istate) * s_weight(istate,istate))
      endif

  end select

  ! To force the inclusion of determinants with a positive pt2 contribution
  if (e_pert(istate) > 1d-8) then
    w = -huge(1.0)
  endif

end
