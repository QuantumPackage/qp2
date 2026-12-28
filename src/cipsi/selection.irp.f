use bitmasks
use sizet

subroutine get_mask_phase(det1, pm, Nint)
 use sizet
  use bitmasks
  implicit none
  BEGIN_DOC
  ! Computes the phase mask pm of the determinant det1:
  ! bit b of pm(i,1) is 1 when the number of occupied
  ! orbitals of det1 with index less than or equal to the
  ! orbital of word i, bit b, is odd. Used by get_phase_bi
  ! for the sign of the matrix element of an excitation.
  END_DOC
  integer(size_t), intent(in) :: Nint
  integer(bit_kind), intent(in) :: det1(Nint,2)
  integer(bit_kind), intent(out) :: pm(Nint,2)
  integer(bit_kind) :: tmp1, tmp2
  integer(size_t) :: i
  tmp1 = 0_8
  tmp2 = 0_8
  select case (Nint)

BEGIN_TEMPLATE
    case ($Nint)
      do i=1,$Nint
        pm(i,1) = ieor(det1(i,1), shiftl(det1(i,1), 1))
        pm(i,2) = ieor(det1(i,2), shiftl(det1(i,2), 1))
        pm(i,1) = ieor(pm(i,1), shiftl(pm(i,1), 2))
        pm(i,2) = ieor(pm(i,2), shiftl(pm(i,2), 2))
        pm(i,1) = ieor(pm(i,1), shiftl(pm(i,1), 4))
        pm(i,2) = ieor(pm(i,2), shiftl(pm(i,2), 4))
        pm(i,1) = ieor(pm(i,1), shiftl(pm(i,1), 8))
        pm(i,2) = ieor(pm(i,2), shiftl(pm(i,2), 8))
        pm(i,1) = ieor(pm(i,1), shiftl(pm(i,1), 16))
        pm(i,2) = ieor(pm(i,2), shiftl(pm(i,2), 16))
        pm(i,1) = ieor(pm(i,1), shiftl(pm(i,1), 32))
        pm(i,2) = ieor(pm(i,2), shiftl(pm(i,2), 32))
        pm(i,1) = ieor(pm(i,1), tmp1)
        pm(i,2) = ieor(pm(i,2), tmp2)
        if(iand(popcnt(det1(i,1)), 1) == 1) tmp1 = not(tmp1)
        if(iand(popcnt(det1(i,2)), 1) == 1) tmp2 = not(tmp2)
      end do
SUBST [ Nint ]
1;;
2;;
3;;
4;;
END_TEMPLATE
    case default
      do i=1,Nint
        pm(i,1) = ieor(det1(i,1), shiftl(det1(i,1), 1))
        pm(i,2) = ieor(det1(i,2), shiftl(det1(i,2), 1))
        pm(i,1) = ieor(pm(i,1), shiftl(pm(i,1), 2))
        pm(i,2) = ieor(pm(i,2), shiftl(pm(i,2), 2))
        pm(i,1) = ieor(pm(i,1), shiftl(pm(i,1), 4))
        pm(i,2) = ieor(pm(i,2), shiftl(pm(i,2), 4))
        pm(i,1) = ieor(pm(i,1), shiftl(pm(i,1), 8))
        pm(i,2) = ieor(pm(i,2), shiftl(pm(i,2), 8))
        pm(i,1) = ieor(pm(i,1), shiftl(pm(i,1), 16))
        pm(i,2) = ieor(pm(i,2), shiftl(pm(i,2), 16))
        pm(i,1) = ieor(pm(i,1), shiftl(pm(i,1), 32))
        pm(i,2) = ieor(pm(i,2), shiftl(pm(i,2), 32))
        pm(i,1) = ieor(pm(i,1), tmp1)
        pm(i,2) = ieor(pm(i,2), tmp2)
        if(iand(popcnt(det1(i,1)), 1) == 1) tmp1 = not(tmp1)
        if(iand(popcnt(det1(i,2)), 1) == 1) tmp2 = not(tmp2)
      end do
  end select

end subroutine


subroutine select_connected(i_generator,E0,pt2_data,b,subset,csubset)
 use sizet
  use bitmasks
  use selection_types
  implicit none
  BEGIN_DOC
  ! CIPSI selection of the excitations of i_generator:
  ! accumulates in pt2_data the PT2 contribution, variance
  ! and overlap of each single or double excitation, and
  ! adds the determinant to the selection buffer b when
  ! its weight is below b%mini. Only excitations numbered
  ! (subset-1) mod csubset are processed.
  END_DOC
  integer(size_t), intent(in)      :: i_generator
  integer, intent(in)            :: subset, csubset
  type(selection_buffer), intent(inout) :: b
  type(pt2_type), intent(inout)   :: pt2_data
  integer(size_t) :: k
  integer         :: l
  double precision, intent(in)   :: E0(N_states)
  ! E0 is the PT2 denominator (pt2_e0_denominator)

  integer(bit_kind)              :: hole_mask(N_int,2), particle_mask(N_int,2)

  double precision, allocatable  :: fock_diag_tmp(:,:)

  PROVIDE do_singles_selection
  if (csubset == 0) return

  allocate(fock_diag_tmp(2,mo_num+1))

  call build_fock_tmp(fock_diag_tmp,psi_det_generators(1,1,i_generator),N_int)

  do k=1,N_int
      hole_mask(k,1) = iand(generators_bitmask(k,1,s_hole), psi_det_generators(k,1,i_generator))
      hole_mask(k,2) = iand(generators_bitmask(k,2,s_hole), psi_det_generators(k,2,i_generator))
      particle_mask(k,1) = iand(generators_bitmask(k,1,s_part), not(psi_det_generators(k,1,i_generator)) )
      particle_mask(k,2) = iand(generators_bitmask(k,2,s_part), not(psi_det_generators(k,2,i_generator)) )
  enddo
  if ((subset == 1).and.(sum(hole_mask(:,2)) == 0_bit_kind) &
      .and. do_singles_selection) then
     ! No beta electron to excite, and the singles are selected:
     ! do_singles_selection is .False. for the transcorrelated kernel,
     ! whose fork never ported select_singles (T5b).
     call select_singles(i_generator,hole_mask,particle_mask,fock_diag_tmp,E0,pt2_data,b)
  endif
  call select_singles_and_doubles(i_generator,hole_mask,particle_mask,fock_diag_tmp,E0,pt2_data,b,subset,csubset)
  deallocate(fock_diag_tmp)
end subroutine


double precision function get_phase_bi(phasemask, s1, s2, h1, p1, h2, p2, Nint)
 use sizet
  use bitmasks
  implicit none

  integer(size_t), intent(in) :: Nint
  integer(bit_kind), intent(in) :: phasemask(Nint,2)
  integer, intent(in) :: s1, s2
  integer(size_t), intent(in) :: h1, h2, p1, p2
  logical :: change
  integer :: np
  double precision, save :: res(0:1) = (/1d0, -1d0/)

  integer(size_t) :: h1_int, h2_int
  integer(size_t) :: p1_int, p2_int
  integer :: h1_bit, h2_bit
  integer :: p1_bit, p2_bit
  h1_int = shiftr(h1-1,bit_kind_shift)+1
  h1_bit = int(h1 - shiftl(h1_int-1,bit_kind_shift)-1, 4)

  h2_int = shiftr(h2-1,bit_kind_shift)+1
  h2_bit = int(h2 - shiftl(h2_int-1,bit_kind_shift)-1, 4)

  p1_int = shiftr(p1-1,bit_kind_shift)+1
  p1_bit = int(p1 - shiftl(p1_int-1,bit_kind_shift)-1, 4)

  p2_int = shiftr(p2-1,bit_kind_shift)+1
  p2_bit = int(p2 - shiftl(p2_int-1,bit_kind_shift)-1, 4)


  ! Put the phasemask bits at position 0, and add them all
  h1_bit = int(shiftr(phasemask(h1_int,s1),h1_bit))
  p1_bit = int(shiftr(phasemask(p1_int,s1),p1_bit))
  h2_bit = int(shiftr(phasemask(h2_int,s2),h2_bit))
  p2_bit = int(shiftr(phasemask(p2_int,s2),p2_bit))

  np = h1_bit + p1_bit + h2_bit + p2_bit

  if(p1 < h1) np = np + 1
  if(p2 < h2) np = np + 1

  if(s1 == s2 .and. max(h1, p1) > min(h2, p2)) np = np + 1
  get_phase_bi = res(iand(np,1))
end


subroutine select_singles_and_doubles(i_generator, hole_mask, particle_mask, fock_diag_tmp, E0, pt2_data, buf, subset, csubset)
 use sizet
  use bitmasks
  use selection_types
  use selection_neighbourhood_mod
  implicit none
  BEGIN_DOC
  !  WARNING /!\ : It is assumed that the generators and selectors are psi_det_sorted
  END_DOC

  integer(size_t), intent(in)      :: i_generator
  integer, intent(in)            :: subset, csubset
  integer(bit_kind), intent(in)  :: hole_mask(N_int,2), particle_mask(N_int,2)
  double precision, intent(in)   :: fock_diag_tmp(mo_num)
  double precision, intent(in)   :: E0(N_states)
  type(pt2_type), intent(inout)   :: pt2_data
  type(selection_buffer), intent(inout) :: buf

  integer(size_t) :: h1, h2, k, i, j, ii, sze
  integer         :: s1, s2, s3, i1, i2, ib, sp, nt
  integer                               :: maskInd
  integer                               :: N_holes(2), N_particles(2)
  integer(size_t)                       :: hole_list(N_int*bit_kind_size,2)
  integer(size_t)                       :: particle_list(N_int*bit_kind_size,2)
  integer(size_t)                       :: l_a, nmax, idx
  integer                               :: nb_count, maskInd_save
  integer :: nh_npre, nh_nprefull
  integer(bit_kind)                     :: hole(N_int,2), particle(N_int,2), mask(N_int, 2), pmask(N_int, 2)
  integer(bit_kind)                     :: mobMask(N_int, 2), negMask(N_int, 2)
  logical                               :: fullMatch, ok
  logical                               :: monoAdo, monoBdo
  logical                               :: monoBdo_save
  logical                               :: found

  integer(size_t), allocatable    :: preinteresting(:), prefullinteresting(:)
  integer(size_t), allocatable    :: interesting(:), fullinteresting(:)
  integer(size_t), allocatable    :: tmp_array(:)

  integer(size_t), allocatable    :: indices(:)
  integer, allocatable            :: exc_degree(:), iorder(:)
  integer(bit_kind), allocatable        :: minilist(:, :, :), fullminilist(:, :, :)
  logical, allocatable                  :: banned(:,:,:), bannedOrb(:,:)
  double precision, allocatable         :: coef_fullminilist_rev(:,:)
  double precision, allocatable, target :: mat(:,:,:), mat_r(:,:,:)
  double precision, pointer             :: mat_r_p(:,:,:)
  double precision, allocatable         :: hij_cache(:,:)


  PROVIDE psi_bilinear_matrix_columns_loc psi_det_alpha_unique psi_det_beta_unique
  PROVIDE psi_bilinear_matrix_rows psi_bilinear_matrix_order psi_bilinear_matrix_transp_order
  PROVIDE psi_bilinear_matrix_transp_rows_loc psi_bilinear_matrix_transp_columns
  PROVIDE psi_selectors_coef_transp psi_det_sorted_order
  PROVIDE banned_excitation
  PROVIDE kernel_is_hermitian

  monoAdo = .true.
  monoBdo = .true.

  if (csubset == 0) return

  do k=1,N_int
    hole    (k,1) = iand(psi_det_generators(k,1,i_generator), hole_mask(k,1))
    hole    (k,2) = iand(psi_det_generators(k,2,i_generator), hole_mask(k,2))
    particle(k,1) = iand(not(psi_det_generators(k,1,i_generator)), particle_mask(k,1))
    particle(k,2) = iand(not(psi_det_generators(k,2,i_generator)), particle_mask(k,2))
  enddo

  call bitstring_to_list_ab(hole    , hole_list    , N_holes    , N_int)
  call bitstring_to_list_ab(particle, particle_list, N_particles, N_int)

  ! Removed to avoid introducing determinants already presents in the wf
  !double precision, parameter :: norm_thr = 1.d-16

  ! Task 2b: the lines 225-335 pipeline is a pure function of
  ! i_generator for a fixed WF; hit = cached lists, miss = the
  ! build below (byte-for-byte unmodified) followed by a store.
  if (nh_lookup(i_generator, N_det, nh_npre, nh_nprefull)) then
    call nh_fill(i_generator, N_det, nh_npre, nh_nprefull, preinteresting, prefullinteresting)
    allocate(interesting(0:32), fullinteresting(0:32))
    interesting(0) = 0
    fullinteresting(0) = 0
  else
  allocate (indices(N_det), &
      exc_degree(max(N_det_alpha_unique,N_det_beta_unique)))

  ! Pre-compute excitation degrees wrt alpha determinants
  k=1
  do i=1,N_det_alpha_unique
    call get_excitation_degree_spin(psi_det_alpha_unique(1,i),       &
        psi_det_generators(1,1,i_generator), exc_degree(i), N_int)
  enddo

  ! Iterate on 0SD beta, and find alphas 0SDTQ such that exc_degree <= 4
  do j=1,N_det_beta_unique
    call get_excitation_degree_spin(psi_det_beta_unique(1,j),        &
        psi_det_generators(1,2,i_generator), nt, N_int)
    if (nt > 2) cycle
    do l_a=psi_bilinear_matrix_columns_loc(j), psi_bilinear_matrix_columns_loc(j+1)-1
      i = psi_bilinear_matrix_rows(l_a)
      if (nt + exc_degree(i) <= 4) then
        idx = psi_det_sorted_order(psi_bilinear_matrix_order(l_a))
        ! Removed to avoid introducing determinants already presents in the wf
        !if (psi_average_norm_contrib_sorted(idx) > norm_thr) then
          indices(k) = idx
          k=k+1
        !endif
      endif
    enddo
  enddo

  ! Pre-compute excitation degrees wrt beta determinants
  do i=1,N_det_beta_unique
    call get_excitation_degree_spin(psi_det_beta_unique(1,i),        &
        psi_det_generators(1,2,i_generator), exc_degree(i), N_int)
  enddo

  ! Iterate on 0S alpha, and find betas TQ such that exc_degree <= 4
  do j=1,N_det_alpha_unique
    call get_excitation_degree_spin(psi_det_alpha_unique(1,j),       &
        psi_det_generators(1,1,i_generator), nt, N_int)
    if (nt > 1) cycle
    do l_a=psi_bilinear_matrix_transp_rows_loc(j), psi_bilinear_matrix_transp_rows_loc(j+1)-1
      i = psi_bilinear_matrix_transp_columns(l_a)
      if (exc_degree(i) < 3) cycle
      if (nt + exc_degree(i) <= 4) then
        idx = psi_det_sorted_order(                                  &
            psi_bilinear_matrix_order(                               &
            psi_bilinear_matrix_transp_order(l_a)))
        ! Removed to avoid introducing determinants already presents in the wf
        !if (psi_average_norm_contrib_sorted(idx) > norm_thr) then
          indices(k) = idx
          k=k+1
        !endif
      endif
    enddo
  enddo

  deallocate(exc_degree)
  nmax=k-1

  call i8sort_noidx_big(indices,nmax)

  ! Start with 32 elements. Size will double along with the filtering.
  allocate(preinteresting(0:32), prefullinteresting(0:32),     &
      interesting(0:32), fullinteresting(0:32))
  preinteresting(:) = 0
  prefullinteresting(:) = 0

  do i=1,N_int
    negMask(i,1) = not(psi_det_generators(i,1,i_generator))
    negMask(i,2) = not(psi_det_generators(i,2,i_generator))
  end do

  do k=1,nmax
    i = indices(k)
    mobMask(1,1) = iand(negMask(1,1), psi_det_sorted(1,1,i))
    mobMask(1,2) = iand(negMask(1,2), psi_det_sorted(1,2,i))
    nt = popcnt(mobMask(1, 1)) + popcnt(mobMask(1, 2))
    do j=2,N_int
      mobMask(j,1) = iand(negMask(j,1), psi_det_sorted(j,1,i))
      mobMask(j,2) = iand(negMask(j,2), psi_det_sorted(j,2,i))
      nt = nt + popcnt(mobMask(j, 1)) + popcnt(mobMask(j, 2))
    end do

    if(nt <= 4) then
      if(i <= N_det_selectors) then
        sze = preinteresting(0)
        if (sze+1 == size(preinteresting)) then
          allocate (tmp_array(0:sze))
          tmp_array(0:sze) = preinteresting(0:sze)
          deallocate(preinteresting)
          allocate(preinteresting(0:2*sze))
          preinteresting(0:sze) = tmp_array(0:sze)
          deallocate(tmp_array)
        endif
        preinteresting(0) = sze+1
        preinteresting(sze+1) = i
      else if(nt <= 2) then
        sze = prefullinteresting(0)
        if (sze+1 == size(prefullinteresting)) then
          allocate (tmp_array(0:sze))
          tmp_array(0:sze) = prefullinteresting(0:sze)
          deallocate(prefullinteresting)
          allocate(prefullinteresting(0:2*sze))
          prefullinteresting(0:sze) = tmp_array(0:sze)
          deallocate(tmp_array)
        endif
        prefullinteresting(0) = sze+1
        prefullinteresting(sze+1) = i
      end if
    end if
  end do
  deallocate(indices)
    call nh_store(i_generator, N_det, preinteresting, prefullinteresting)
  endif


  allocate(banned(mo_num, mo_num,2), bannedOrb(mo_num, 2))
  allocate(mat(N_states, mo_num, mo_num))
  allocate(hij_cache(mo_num, mo_num))
  ! The second numerator of the selection kernel.  Hermitian: mat_r is
  ! the same object as mat (the alias is bound once, outside the hot
  ! loop) and the Hermitian get_d0/1/2 bodies never write it.
  ! Transcorrelated: the two numerators are distinct objects, both
  ! filled by the transcorrelated get_d0/1/2 bodies of kernel_tc.
  if (kernel_is_hermitian) then
    mat_r_p => mat
  else
    allocate(mat_r(N_states, mo_num, mo_num))
    mat_r_p => mat_r
  endif
  maskInd = -1

  do s1 = 1, 2
    do i1 = N_holes(s1), 1, -1   ! Generate low excitations first

      found = .False.
      monoBdo_save = monoBdo
      maskInd_save = maskInd
      do s2 = s1, 2
        ib = 1
        if(s1 == s2) ib = i1+1
        do i2 = N_holes(s2), ib, -1
          maskInd = maskInd + 1
          if(mod(maskInd, csubset) == (subset-1)) then
            found = .True.
          end if
        enddo
        if(s1 /= s2) monoBdo = .false.
      enddo
      ! The pre-scan's monoBdo side effect must not survive a skipped
      ! row (latent bug when csubset is large enough for an s1 row to
      ! have no pair in this subset).  Only monoBdo is restored before
      ! the cycle: the maskInd restore must stay after it, because a
      ! skipped row must still leave its n_R increments in maskInd
      ! (a kept row's real loop re-advances the same amount), which is
      ! what makes maskInd the global pair index and the subset
      ! partition exact.
      monoBdo = monoBdo_save
      if (.not.found) cycle
      maskInd = maskInd_save

      h1 = hole_list(i1,s1)
      call apply_hole(psi_det_generators(1,1,i_generator), s1, h1, pmask, ok, N_int)

      negMask = not(pmask)

      interesting(0) = 0
      fullinteresting(0) = 0

      do ii = 1, preinteresting(0)
        i = preinteresting(ii)
        select case (N_int)
          case (1)
            mobMask(1,1) = iand(negMask(1,1), psi_det_sorted(1,1,i))
            mobMask(1,2) = iand(negMask(1,2), psi_det_sorted(1,2,i))
            nt = popcnt(mobMask(1, 1)) + popcnt(mobMask(1, 2))
          case (2)
            mobMask(1:2,1) = iand(negMask(1:2,1), psi_det_sorted(1:2,1,i))
            mobMask(1:2,2) = iand(negMask(1:2,2), psi_det_sorted(1:2,2,i))
            nt = popcnt(mobMask(1, 1)) + popcnt(mobMask(1, 2)) +     &
                popcnt(mobMask(2, 1)) + popcnt(mobMask(2, 2))
          case (3)
            mobMask(1:3,1) = iand(negMask(1:3,1), psi_det_sorted(1:3,1,i))
            mobMask(1:3,2) = iand(negMask(1:3,2), psi_det_sorted(1:3,2,i))
            nt = 0
            do j = 3, 1, -1
              if (mobMask(j,1) /= 0_bit_kind) then
                nt = nt+ popcnt(mobMask(j, 1))
                if (nt > 4) exit
              endif
              if (mobMask(j,2) /= 0_bit_kind) then
                nt = nt+ popcnt(mobMask(j, 2))
                if (nt > 4) exit
              endif
            end do
          case (4)
            mobMask(1:4,1) = iand(negMask(1:4,1), psi_det_sorted(1:4,1,i))
            mobMask(1:4,2) = iand(negMask(1:4,2), psi_det_sorted(1:4,2,i))
            nt = 0
            do j = 4, 1, -1
              if (mobMask(j,1) /= 0_bit_kind) then
                nt = nt+ popcnt(mobMask(j, 1))
                if (nt > 4) exit
              endif
              if (mobMask(j,2) /= 0_bit_kind) then
                nt = nt+ popcnt(mobMask(j, 2))
                if (nt > 4) exit
              endif
            end do
          case default
            mobMask(1:N_int,1) = iand(negMask(1:N_int,1), psi_det_sorted(1:N_int,1,i))
            mobMask(1:N_int,2) = iand(negMask(1:N_int,2), psi_det_sorted(1:N_int,2,i))
            nt = 0
            do j = N_int, 1, -1
              if (mobMask(j,1) /= 0_bit_kind) then
                nt = nt+ popcnt(mobMask(j, 1))
                if (nt > 4) exit
              endif
              if (mobMask(j,2) /= 0_bit_kind) then
                nt = nt+ popcnt(mobMask(j, 2))
                if (nt > 4) exit
              endif
            end do
        end select

        if(nt <= 4) then
          sze = interesting(0)
          if (sze+1 == size(interesting)) then
            allocate (tmp_array(0:sze))
            tmp_array(0:sze) = interesting(0:sze)
            deallocate(interesting)
            allocate(interesting(0:2*sze))
            interesting(0:sze) = tmp_array(0:sze)
            deallocate(tmp_array)
          endif
          interesting(0) = sze+1
          interesting(sze+1) = i
          if(nt <= 2) then
            sze = fullinteresting(0)
            if (sze+1 == size(fullinteresting)) then
              allocate (tmp_array(0:sze))
              tmp_array(0:sze) = fullinteresting(0:sze)
              deallocate(fullinteresting)
              allocate(fullinteresting(0:2*sze))
              fullinteresting(0:sze) = tmp_array(0:sze)
              deallocate(tmp_array)
            endif
            fullinteresting(0) = sze+1
            fullinteresting(sze+1) = i
          end if
        end if

      end do

      do ii = 1, prefullinteresting(0)
        i = prefullinteresting(ii)
        nt = 0
        mobMask(1,1) = iand(negMask(1,1), psi_det_sorted(1,1,i))
        mobMask(1,2) = iand(negMask(1,2), psi_det_sorted(1,2,i))
        nt = popcnt(mobMask(1, 1)) + popcnt(mobMask(1, 2))
        if (nt > 2) cycle
        do j=N_int,2,-1
          mobMask(j,1) = iand(negMask(j,1), psi_det_sorted(j,1,i))
          mobMask(j,2) = iand(negMask(j,2), psi_det_sorted(j,2,i))
          nt = nt+ popcnt(mobMask(j, 1)) + popcnt(mobMask(j, 2))
          if (nt > 2) exit
        end do

        if(nt <= 2) then
          sze = fullinteresting(0)
          if (sze+1 == size(fullinteresting)) then
            allocate (tmp_array(0:sze))
            tmp_array(0:sze) = fullinteresting(0:sze)
            deallocate(fullinteresting)
            allocate(fullinteresting(0:2*sze))
            fullinteresting(0:sze) = tmp_array(0:sze)
            deallocate(tmp_array)
          endif
          fullinteresting(0) = sze+1
          fullinteresting(sze+1) = i
        end if
      end do
      allocate (fullminilist (N_int, 2, fullinteresting(0)), &
                    minilist (N_int, 2,     interesting(0)) )

      do i=1,fullinteresting(0)
        fullminilist(:,:,i) = psi_det_sorted(:,:,fullinteresting(i))
      enddo

      do i=1,interesting(0)
        minilist(:,:,i) = psi_det_sorted(:,:,interesting(i))
      enddo

      do s2 = s1, 2
        sp = s1

        if(s1 /= s2) sp = 3

        ib = 1
        if(s1 == s2) ib = i1+1
        monoAdo = .true.
        do i2 = N_holes(s2), ib, -1   ! Generate low excitations first

          h2 = hole_list(i2,s2)
          call apply_hole(pmask, s2,h2, mask, ok, N_int)
          banned(:,:,1) = banned_excitation(:,:)
          banned(:,:,2) = banned_excitation(:,:)
          do j = 1, mo_num
            bannedOrb(j, 1) = .true.
            bannedOrb(j, 2) = .true.
          enddo
          do s3 = 1, 2
            do i = 1, N_particles(s3)
              bannedOrb(particle_list(i,s3), s3) = .false.
            enddo
          enddo
          if(s1 /= s2) then
            if(monoBdo) then
              bannedOrb(h1,s1) = .false.
            endif
            if(monoAdo) then
              bannedOrb(h2,s2) = .false.
              monoAdo = .false.
            endif
          endif

          maskInd = maskInd + 1
          if(mod(maskInd, csubset) == (subset-1)) then
            call spot_isinwf(mask, fullminilist, i_generator, fullinteresting(0), banned, fullMatch, fullinteresting)
            if(fullMatch) cycle

            call splash_pq(mask, sp, minilist, i_generator, interesting(0), bannedOrb, banned, mat, hij_cache, interesting, mat_r_p)

            call fill_buffer_double(i_generator, sp, h1, h2, bannedOrb, banned, fock_diag_tmp, E0, pt2_data, mat, buf, mat, mat_r_p)
          end if


        enddo

        if(s1 /= s2) monoBdo = .false.
      enddo

      deallocate(fullminilist, minilist)

    enddo
  enddo
  deallocate(preinteresting, prefullinteresting, interesting, fullinteresting)
  deallocate(banned, bannedOrb, mat, hij_cache)
  if (.not. kernel_is_hermitian) deallocate(mat_r)
end subroutine

BEGIN_TEMPLATE

subroutine fill_buffer_$DOUBLE(i_generator, sp, h1, h2, bannedOrb, banned, fock_diag_tmp, E0, pt2_data, mat, buf, mat_l, mat_r)
 use sizet
  use bitmasks
  use selection_types
  implicit none
  BEGIN_DOC
  ! For the excitation (h1[, h2]) of i_generator, loops over
  ! the particle orbitals (p1, p2) and, using mat_l(istate,
  ! p1, p2) = <psi(istate)|H|det> and mat_r(istate, p1, p2)
  ! = <det|H|psi(istate)> (the two arrays are one in the
  ! Hermitian kernel), accumulates in pt2_data the PT2
  ! contribution, the variance and the overlap of each state;
  ! the determinant is added to buf when its selection weight
  ! is below buf%mini.
  END_DOC

  integer(size_t), intent(in) :: i_generator, h1, h2
  integer, intent(in) :: sp
  double precision, intent(in) :: mat(N_states, mo_num, mo_num)
  double precision, intent(in) :: mat_l(N_states, mo_num, mo_num)
  double precision, intent(in) :: mat_r(N_states, mo_num, mo_num)
  logical, intent(in) :: bannedOrb(mo_num, 2), banned(mo_num, mo_num)
  double precision, intent(in)    :: fock_diag_tmp(mo_num)
  double precision, intent(in)    :: E0(N_states)
  type(pt2_type), intent(inout)   :: pt2_data
  type(selection_buffer), intent(inout) :: buf
  logical :: ok, ok_h, use_exc
  integer(size_t) :: p1, p2, j
  integer(size_t) :: ib
  integer :: s1, s2, istate, jstate
  integer(bit_kind) :: mask(N_int, 2), det(N_int, 2)
  double precision :: e_pert(N_states), coef(N_states)
  double precision :: delta_E, val, Hii, w, tmp, alpha_h_psi, psi_h_alpha
  double precision, external :: diag_H_mat_elem_fock
  double precision, external :: diag_H_mat_elem_fock_exc
  double precision :: E_shift
  double precision :: s_weight(N_states,N_states)
  logical :: is_cfg
  PROVIDE dominant_dets_of_cfgs N_dominant_dets_of_cfgs thresh_sym excitation_ref hf_bitmask elec_alpha_num
  PROVIDE kernel_is_hermitian kernel_e0 pt2_en_root
  ! Hoisted out of the candidate loops.  A character comparison in the inner
  ! loops compiles to a call to _gfortran_compare_string per (p1,p2) pair and
  ! was ~5% of the PT2 walk on the benzene fixture.
  is_cfg = (h0_type == 'CFG')
  do jstate=1,N_states
    do istate=1,N_states
      s_weight(istate,jstate) = dsqrt(selection_weight(istate)*selection_weight(jstate))
    enddo
  enddo

  if(sp == 3) then
    s1 = 1
    s2 = 2
  else
    s1 = sp
    s2 = sp
  end if

  if ($IS_DOUBLE) then
    if (h2 == 0) then
       print *, 'h2=0 in '//trim(irp_here)
       stop
    endif
    call apply_holes(psi_det_generators(1,1,i_generator), s1, h1, s2, h2, mask, ok, N_int)
  else
    if (h2 /= 0) then
       print *, 'h2 /= in '//trim(irp_here)
       stop
    endif
    call apply_hole(psi_det_generators(1,1,i_generator), s1, h1, mask, ok, N_int)
  endif
  ok_h = ok
  E_shift = 0.d0

  if (is_cfg) then
    j = det_to_configuration(i_generator)
    E_shift = psi_det_Hii(i_generator) - psi_configuration_Hii(j)
  endif

  $DO_p1
! do p1=1,mo_num

    if (bannedOrb(p1, s1)) cycle
    ib = 1
    if(sp /= 3) ib = p1+1

    $DO_p2
  ! do p2=ib,mo_num

! -----
! /!\ Generating only single excited determinants doesn't work because a
! determinant generated by a single excitation may be doubly excited wrt
! to a determinant of the future. In that case, the determinant will be
! detected as already generated when generating in the future with a
! double excitation.
! -----
      if ($IS_DOUBLE) then
        if(bannedOrb(p2, s2)) cycle
        if(banned(p1,p2)) cycle
      endif

      if(pseudo_sym)then
        if(dabs(mat(1, p1, p2)).lt.thresh_sym)then
          w = 0.d0
        endif
      endif

      val = maxval(abs(mat(1:N_states, p1, p2)))
      ! Ruling 6: the fork does not skip here (its MANU comment:
      ! <I|H|J> = 0 does not imply <I|H_tc|J> = 0, and the candidate's
      ! coef = alpha_h_psi/delta_E still feeds the overlap), so the
      ! transcorrelated path keeps zero-numerator candidates.
      if( val == 0d0 .and. kernel_is_hermitian) cycle
      if ($IS_DOUBLE) then
        call apply_particles(mask, s1, p1, s2, p2, det, ok, N_int)
      else
        call apply_particle(mask, s1, p1, det, ok, N_int)
      endif

      if (do_ormas) then
        logical, external :: det_allowed_ormas
        if (.not.det_allowed_ormas(det)) cycle
      endif

      if (do_only_cas) then
        integer, external :: number_of_holes, number_of_particles
        if (number_of_particles(det)>0) then
          cycle
        endif
        if (number_of_holes(det)>0) then
          cycle
        endif
      endif

      if (do_ddci) then
        logical, external  :: is_a_two_holes_two_particles
        if (is_a_two_holes_two_particles(det)) then
          cycle
        endif
      endif

      if (do_only_1h1p) then
        logical, external :: is_a_1h1p
        if (.not.is_a_1h1p(det)) cycle
      endif

      if (seniority_max >= 0) then
        integer :: s
        s = 0
        do k=1,N_int
          s = s + popcnt(ieor(det(k,1),det(k,2)))
        enddo

        if (s > seniority_max) cycle
      endif


      integer :: degree
      logical :: do_cycle
      if (excitation_max >= 0) then
        do_cycle = .True.
        if (excitation_ref == 1) then
          call get_excitation_degree(HF_bitmask,det(1,1),degree,N_int)
          do_cycle = do_cycle .and. (degree > excitation_max)
        else if (excitation_ref == 2) then
          do k=1,N_dominant_dets_of_cfgs
            call get_excitation_degree(dominant_dets_of_cfgs(1,1,k),det(1,1),degree,N_int)
            do_cycle = do_cycle .and. (degree > excitation_max)
          enddo
        endif
        if (do_cycle) cycle
      endif


      if (excitation_alpha_max >= 0) then
        do_cycle = .True.
        if (excitation_ref == 1) then
          call get_excitation_degree_spin(HF_bitmask,det(1,1),degree,N_int)
          do_cycle = do_cycle .and. (degree > excitation_max)
        else if (excitation_ref == 2) then
          do k=1,N_dominant_dets_of_cfgs
            call get_excitation_degree_spin(dominant_dets_of_cfgs(1,1,k),det(1,1),degree,N_int)
            do_cycle = do_cycle .and. (degree > excitation_alpha_max)
          enddo
        endif
        if (do_cycle) cycle
      endif


      if (excitation_beta_max >= 0) then
        do_cycle = .True.
        if (excitation_ref == 1) then
          call get_excitation_degree_spin(HF_bitmask,det(1,2),degree,N_int)
          do_cycle = do_cycle .and. (degree > excitation_max)
        else if (excitation_ref == 2) then
          do k=1,N_dominant_dets_of_cfgs
            call get_excitation_degree(dominant_dets_of_cfgs(1,2,k),det(1,2),degree,N_int)
            do_cycle = do_cycle .and. (degree > excitation_beta_max)
          enddo
        endif
        if (do_cycle) cycle
      endif

      if (twice_hierarchy_max >= 0) then
        s = 0
        do k=1,N_int
          s = s + popcnt(ieor(det(k,1),det(k,2)))
        enddo
        if ( mod(s,2)>0 ) then
          print *, 'For now, hierarchy CI is defined only for an even ' // &
            'number of electrons'
          stop -1
        endif
        if (excitation_ref == 1) then
          call get_excitation_degree(HF_bitmask,det(1,1),degree,N_int)
        else if (excitation_ref == 2) then
          print *, 'For now, hierarchy CI is defined only for a single ' // &
            'reference determinant'
          stop -1
!         do k=1,N_dominant_dets_of_cfgs
!           call get_excitation_degree(dominant_dets_of_cfgs(1,1,k),det(1,1),degree,N_int)
!         enddo
        endif
        integer :: twice_hierarchy
        twice_hierarchy = degree + s/2
        if (twice_hierarchy > twice_hierarchy_max) cycle
      endif

      use_exc = .false.
      if ($IS_DOUBLE) use_exc = ok_h .and. ok .and. &
        p1 /= h1 .and. p1 /= h2 .and. p2 /= h1 .and. p2 /= h2
      if (use_exc .and. kernel_is_hermitian) then
        Hii = diag_H_mat_elem_fock_exc(h1,p1,h2,p2,s1,s2,fock_diag_tmp)
      else
        ! eps_i through the selection kernel (T5a).  kernel_is_hermitian is
        ! a run-constant provider, so this is one test per candidate, outside
        ! the istate loop, and the shortcut above is never taken against
        ! biorthogonal integrals.
        call kernel_diag(psi_det_generators(1,1,i_generator), det, &
          fock_diag_tmp, Hii)
      endif

      w = 0d0

      e_pert = 0.d0
      coef = 0.d0
      logical :: do_diag
      do_diag = .False.

      ! Hand-unswitched EN-root gate (T5b).  pt2_en_root is a
      ! run-constant provider, so the branch lives outside the istate
      ! loop: the .True. arm below is the shifted Epstein-Nesbet root
      ! exactly as it stood before T5b (PT2_DECODE_FASTPATH.md freezes
      ! that instruction stream), the .False. arm is the transcorrelated
      ! plain quotient of the fork's selection.irp.f:927-934, token for
      ! token.  The fork's selection_tc sign filter is deliberately NOT
      ! ported: it is a plugin-only keyword (tc_keywords/selection_tc)
      ! whose provider cannot appear in core source; it stays a lazy,
      ! unread symbol at its default 0.
      if (pt2_en_root) then
        do istate=1,N_states
          delta_E = kernel_e0(istate) - Hii + E_shift
          ! The numerator pair of the selection kernel (T5a).  The Hermitian
          ! kernel binds mat_l and mat_r to the same array, so psi_h_alpha and
          ! alpha_h_psi are the same double and their sum is twice the element,
          ! bit for bit: the arithmetic below is unchanged.
          psi_h_alpha = mat_l(istate, p1, p2)
          alpha_h_psi = mat_r(istate, p1, p2)
          ! Ruling 6: the guard is absent from the fork; the
          ! transcorrelated path keeps small-|alpha| candidates.
          if (dabs(alpha_h_psi) < mo_integrals_threshold &
              .and. kernel_is_hermitian) cycle

          val = psi_h_alpha + alpha_h_psi
          tmp = dsqrt(delta_E * delta_E + val * val)
          if (delta_E < 0.d0) then
              tmp = -tmp
          endif

          !e_pert(istate) = alpha_h_psi * alpha_h_psi / (E0(istate) - Hii)
          e_pert(istate) = 0.5d0 * (tmp - delta_E)

          if (dabs(alpha_h_psi) > 1.d-4) then
            coef(istate) = e_pert(istate) / alpha_h_psi
          else
            coef(istate) = alpha_h_psi / delta_E
          endif
        enddo
      else
        do istate=1,N_states
          delta_E = kernel_e0(istate) - Hii + E_shift
          psi_h_alpha = mat_l(istate, p1, p2)
          alpha_h_psi = mat_r(istate, p1, p2)
          val = 4.d0 * psi_h_alpha * alpha_h_psi
          tmp = dsqrt(delta_E * delta_E + val)
          e_pert(istate) = 0.25 * val / delta_E
          if(dsqrt(tmp).gt.1.d-4.and.dabs(psi_h_alpha).gt.1.d-4)then
           coef(istate)   = e_pert(istate) / psi_h_alpha
          else
           coef(istate)   = alpha_h_psi / delta_E
          endif
        enddo
      endif

      do_diag = sum(dabs(coef)) > 0.001d0 .and. N_states > 1 &
          .and. kernel_is_hermitian
      ! The 2x2 block re-diagonalisation is symmetric; its biorthogonal
      ! analogue would need a non-symmetric eigensolve of size
      ! N_states+1, and no reference pins its numbers, so it stays
      ! strictly Hermitian (T5a design, risk 3).
      !do_diag = .False.

      double precision :: eigvalues(N_states+1)
      double precision :: work(1+6*(N_states+1)+2*(N_states+1)**2)
      integer :: info, iwork(N_states+1)
      integer(size_t) :: k

      if (do_diag) then
        double precision :: pt2_matrix(N_states+1,N_states+1)
        pt2_matrix(N_states+1,N_states+1) = Hii+E_shift
        do istate=1,N_states
          pt2_matrix(:,istate) = 0.d0
          pt2_matrix(istate,istate) = kernel_e0(istate)
          pt2_matrix(istate,N_states+1) = mat(istate,p1,p2)
          pt2_matrix(N_states+1,istate) = mat(istate,p1,p2)
        enddo

        call DSYEV( 'V', 'U', N_states+1, pt2_matrix, N_states+1, eigvalues, &
                     work, size(work), info )
        if (info /= 0) then
          print *, 'error in '//irp_here
          stop -1
        endif
        pt2_matrix = dabs(pt2_matrix)
        ! pt2_matrix holds the eigenvectors in its columns (column j is the
        ! eigenvector of eigvalues(j)).  State k keeps the eigenvalue of the
        ! eigenvector whose largest component is in row k.  Reading the
        ! per-column maxloc instead mixed the eigenvector and state indices
        ! and corrupted e_pert for N_states >= 3 (issue #433).
        do k=1,N_states
          iwork(k) = maxloc(pt2_matrix(k,1:N_states+1),DIM=1)
          e_pert(k) = eigvalues(iwork(k)) - kernel_e0(k)
        enddo
      endif



!      ! Gram-Schmidt using input overlap matrix
!      do istate=1,N_states
!        do jstate=1,istate-1
!          if ( (pt2_overlap(jstate,istate) == 0.d0).or.(pt2_overlap(jstate,jstate) == 0.d0) ) cycle
!          coef(istate) = coef(istate) - pt2_overlap(jstate,istate)/pt2_overlap(jstate,jstate) * coef(jstate)
!        enddo
!      enddo

      do istate=1, N_states

        alpha_h_psi = mat_r(istate, p1, p2)

        pt2_data % overlap(:,istate) = pt2_data % overlap(:,istate) + coef(:) * coef(istate)
        ! The PT2/variance accounting and the selection weight are
        ! kernel semantics (Ruling 5, two hooks): each closure links
        ! its own bodies of the same names, as for kernel_diag. The
        ! overlap line is kernel-independent and stays here.
        call kernel_accumulate(istate, e_pert, alpha_h_psi, pt2_data)

!!!DEBUG
!        delta_E = E0(istate) - Hii + E_shift
!        pt2_data % pt2(istate) = pt2_data % pt2(istate) + alpha_h_psi**2/delta_E
!
!        integer :: k
!        double precision :: alpha_h_psi_2,hij
!        alpha_h_psi_2 = 0.d0
!        do k = 1,N_det_selectors
!         call i_H_j(det,psi_selectors(1,1,k),N_int,hij)
!         alpha_h_psi_2 = alpha_h_psi_2 + psi_selectors_coef(k,istate) * hij
!        enddo
!        if(dabs(alpha_h_psi_2 - alpha_h_psi).gt.1.d-12)then
!         call debug_det(psi_det_generators(1,1,i_generator),N_int)
!         call debug_det(det,N_int)
!         print*,'alpha_h_psi,alpha_h_psi_2 = ',alpha_h_psi,alpha_h_psi_2
!         stop
!        endif
!!!DEBUG

        call kernel_weight(istate, e_pert, coef, mat_l(istate, p1, p2), &
            alpha_h_psi, s_weight, c0_weight, is_cfg, w)

      end do

!!!BEGIN_DEBUG
!      ! To check if the pt2 is taking determinants already in the wf
!      if (is_in_wavefunction(det(N_int,1),N_int)) then
!        logical, external :: is_in_wavefunction
!        print*, 'A determinant contributing to the pt2 is already in'
!        print*, 'the wave function:'
!        call  print_det(det(N_int,1),N_int)
!        print*,'contribution to the pt2 for the states:', e_pert(:)
!        print*,'error in the filtering in'
!        print*, 'cipsi/selection.irp.f sub:  selecte_singles_and_doubles'
!        print*, 'abort'
!        call abort
!      endif
!!!END_DEBUG

      integer(bit_kind) :: occ(N_int,2), n
      integer :: n_dets
      if (is_cfg) then
        do k=1,N_int
          occ(k,1) = ieor(det(k,1),det(k,2))
          occ(k,2) = iand(det(k,1),det(k,2))
        enddo
        call configuration_to_dets_size(occ,n_dets,elec_alpha_num,int(N_int,4))
        n = n_dets
        n = max(n,1)
        w *= dsqrt(dble(n))
      endif

!      if(dabs(w).gt.1.d-5)then
!       print*,w,buf%mini
!      endif

      if(w <= buf%mini) then
        call add_to_selection_buffer(buf, det, w)
      end if
  ! enddo
    $ENDDO_p1
! enddo
  $ENDDO_p2
end

SUBST [ DOUBLE , DO_p1 , ENDDO_p1 , DO_p2 , ENDDO_p2 , IS_DOUBLE ]

double ; do p1=1,mo_num ; enddo ; do p2=ib,mo_num ; enddo ; .True.  ;;
single ; do p1=1,mo_num ; enddo ; p2=1            ;       ; .False. ;;

END_TEMPLATE

subroutine splash_pq(mask, sp, det, i_gen, N_sel, bannedOrb, banned, mat, hij_cache, interesting, mat_r)
 use sizet
  use bitmasks
  implicit none
  BEGIN_DOC
! Computes the contributions A(r,s) by
! comparing the external determinant to all the internal determinants det(i).
! an applying two particles (r,s) to the mask.
!
! mat_r carries the second numerator of a non-Hermitian kernel; the
! Hermitian get_d0/get_d1/get_d2 bodies accept it and never write it
! (the caller binds it to mat), the transcorrelated ones fill it.
  END_DOC

  integer, intent(in)            :: sp
  integer(size_t), intent(in)    :: i_gen, N_sel
  integer(size_t), intent(in)    :: interesting(0:N_sel)
  integer(bit_kind),intent(in)   :: mask(N_int, 2), det(N_int, 2, N_sel)
  logical, intent(inout)         :: bannedOrb(mo_num, 2), banned(mo_num, mo_num, 2)
  double precision, intent(inout) :: mat(N_states, mo_num, mo_num)
  double precision, intent(inout) :: hij_cache(mo_num, mo_num)
  double precision, intent(inout) :: mat_r(N_states, mo_num, mo_num)

  integer(size_t)                :: i, ii, j, k, l
  integer(size_t)                :: h(0:2,2), p(0:4,2)
  integer                        :: nt
  integer(bit_kind)              :: perMask(N_int, 2), mobMask(N_int, 2), negMask(N_int, 2)
  integer(bit_kind)             :: phasemask(N_int,2)

  PROVIDE psi_selectors_coef_lr psi_selectors_coef_transp psi_det_sorted
  mat = 0d0
  mat_r = 0d0
  p=0

  do i=1,N_int
    negMask(i,1) = not(mask(i,1))
    negMask(i,2) = not(mask(i,2))
  end do

  do i=1, N_sel
    if (interesting(i) < 0) then
      print *, 'prefetch interesting(i) and det(i)'
      stop -1
    endif

    mobMask(1,1) = iand(negMask(1,1), det(1,1,i))
    mobMask(1,2) = iand(negMask(1,2), det(1,2,i))
    nt = popcnt(mobMask(1, 1)) + popcnt(mobMask(1, 2))

    if(nt > 4) cycle

    do j=2,N_int
      mobMask(j,1) = iand(negMask(j,1), det(j,1,i))
      mobMask(j,2) = iand(negMask(j,2), det(j,2,i))
      nt = nt + popcnt(mobMask(j, 1)) + popcnt(mobMask(j, 2))
    end do

    if(nt > 4) cycle

    if (interesting(i) == i_gen) then
        if(sp == 3) then
          do k=1,mo_num
            do j=1,mo_num
              banned(j,k,2) = banned(k,j,1)
            enddo
          enddo
        else
          do k=1,mo_num
          do l=k+1,mo_num
            banned(l,k,1) = banned(k,l,1)
          end do
          end do
        end if
    end if

    if (interesting(i) >= i_gen) then
        call bitstring_to_list_in_selection(mobMask(1,1), p(1,1), p(0,1), N_int)
        call bitstring_to_list_in_selection(mobMask(1,2), p(1,2), p(0,2), N_int)

        perMask(1,1) = iand(mask(1,1), not(det(1,1,i)))
        perMask(1,2) = iand(mask(1,2), not(det(1,2,i)))
        do j=2,N_int
          perMask(j,1) = iand(mask(j,1), not(det(j,1,i)))
          perMask(j,2) = iand(mask(j,2), not(det(j,2,i)))
        end do

        call bitstring_to_list_in_selection(perMask(1,1), h(1,1), h(0,1), N_int)
        call bitstring_to_list_in_selection(perMask(1,2), h(1,2), h(0,2), N_int)

        call get_mask_phase(psi_det_sorted(1,1,interesting(i)), phasemask,N_int)
        if(nt == 4) then
          call get_d2(det(1,1,i), phasemask, bannedOrb, banned, mat, mask, h, p, sp, psi_selectors_coef_lr(1, 1, interesting(i)), mat_r)
        else if(nt == 3) then
          call get_d1(det(1,1,i), phasemask, bannedOrb, banned, mat, mask, h, p, sp, psi_selectors_coef_lr(1, 1, interesting(i)), mat_r)
        else
          call get_d0(det(1,1,i), phasemask, bannedOrb, banned, mat, hij_cache, mask, h, p, sp, psi_selectors_coef_lr(1, 1, interesting(i)), mat_r)
        end if
    else if(nt == 4) then
        call bitstring_to_list_in_selection(mobMask(1,1), p(1,1), p(0,1), N_int)
        call bitstring_to_list_in_selection(mobMask(1,2), p(1,2), p(0,2), N_int)
        if(sp == 3) then
          do j=1,p(0,2)
            do ii=1,p(0,1)
              banned(p(ii,1), p(j,2),1) = .true.
            end do
          end do
        else
          do ii=1,p(0, sp)
            do j=1,ii-1
              banned(p(j,sp), p(ii,sp),1) = .true.
              banned(p(ii,sp), p(j,sp),1) = .true.
            end do
          end do
        end if
    else if(nt == 3) then
        call bitstring_to_list_in_selection(mobMask(1,1), p(1,1), p(0,1), N_int)
        call bitstring_to_list_in_selection(mobMask(1,2), p(1,2), p(0,2), N_int)
        do ii = 1, p(0, 1)
          bannedOrb(p(ii, 1), 1) = .true.
        end do
        do ii = 1, p(0, 2)
          bannedOrb(p(ii, 2), 2) = .true.
        end do
    end if
  end do

end

subroutine spot_isinwf(mask, det, i_gen, N, banned, fullMatch, interesting)
 use sizet
  use bitmasks
  implicit none
  BEGIN_DOC
! Identify the determinants in det that are in the internal space. These are
! the determinants that can be produced by creating two particles on the mask.
  END_DOC

  integer(size_t), intent(in) :: i_gen, N
  integer(size_t), intent(in) :: interesting(0:N)
  integer(bit_kind),intent(in) :: mask(N_int, 2), det(N_int, 2, N)
  logical, intent(inout) :: banned(mo_num, mo_num)
  logical, intent(out) :: fullMatch


  integer(size_t) :: i, j
  integer(size_t) :: na, nb
  integer(size_t) :: list(3)
  integer(bit_kind) :: myMask(N_int, 2), negMask(N_int, 2)

  fullMatch = .false.

  do i=1,N_int
    negMask(i,1) = not(mask(i,1))
    negMask(i,2) = not(mask(i,2))
  end do

  genl : do i=1, N
    ! If det(i) can't be generated by the mask, cycle
    do j=1, N_int
      if(iand(det(j,1,i), mask(j,1)) /= mask(j, 1)) cycle genl
      if(iand(det(j,2,i), mask(j,2)) /= mask(j, 2)) cycle genl
    end do

    ! If det(i) < det(i_gen), it has already been considered
    if(interesting(i) < i_gen) then
      fullMatch = .true.
      return
    end if

    ! Identify the particles
    do j=1, N_int
      myMask(j, 1) = iand(det(j, 1, i), negMask(j, 1))
      myMask(j, 2) = iand(det(j, 2, i), negMask(j, 2))
    end do

    call bitstring_to_list_in_selection(myMask(1,1), list(1), na, N_int)
    call bitstring_to_list_in_selection(myMask(1,2), list(na+1), nb, N_int)
    banned(list(1), list(2)) = .true.
  end do genl
end


subroutine bitstring_to_list_in_selection( string, list, n_elements, Nint)
 use sizet
  use bitmasks
  implicit none
  BEGIN_DOC
  ! Gives the indices(+1) of the bits set to 1 in the bit string
  END_DOC
  integer(size_t), intent(in)            :: Nint
  integer(bit_kind), intent(in)  :: string(Nint)
  integer(size_t), intent(out)           :: list(Nint*bit_kind_size)
  integer(size_t), intent(out)           :: n_elements

  integer(size_t)                        :: i, ishift
  integer(bit_kind)              :: l

  n_elements = 0
  ishift = 2
  do i=1,Nint
    l = string(i)
    do while (l /= 0_bit_kind)
      n_elements = n_elements+1
      list(n_elements) = ishift+popcnt(l-1_bit_kind) - popcnt(l)
      l = iand(l,l-1_bit_kind)
    enddo
    ishift = ishift + bit_kind_size
  enddo

end
