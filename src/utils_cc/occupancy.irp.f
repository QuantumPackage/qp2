use sizet

! N spin orb

subroutine extract_n_spin(det,n)
 use sizet

  implicit none

  BEGIN_DOC
  ! Returns the number of occupied alpha, occupied beta, virtual alpha, virtual beta spin orbitals
  ! in det without counting the core and deleted orbitals in the format n(nOa,nOb,nVa,nVb)
  END_DOC

  integer(bit_kind), intent(in) :: det(N_int,2)
  
  integer, intent(out)          :: n(4)
  
  integer(bit_kind)             :: res(N_int,2)
  integer                       :: si
  integer(size_t)               :: i
  logical                       :: ok, is_core, is_del

  ! Init
  n = 0

  ! Loop over the spin
  do si = 1, 2
    do i = 1, mo_num
      call apply_hole(det, si, i, res, ok, N_int)
      
      ! in core ?
      if (is_core(i)) cycle
      ! in del ?
      if (is_del(i)) cycle
      
      if (ok) then
        ! particle
        n(si) = n(si) + 1
      else
        ! hole
        n(si+2) = n(si+2) + 1
      endif
    enddo
  enddo

  !print*,n(1),n(2),n(3),n(4)

end

! Spin

subroutine extract_list_orb_spin(det,nO_m,nV_m,list_occ,list_vir)
 use sizet

  implicit none

  BEGIN_DOC
  ! Returns the the list of occupied alpha/beta, virtual alpha/beta spin orbitals
  ! size(nO_m,1) must be max(nOa,nOb) and size(nV_m,1) must be max(nVa,nVb)
  END_DOC
  
  integer, intent(in)           :: nO_m, nV_m
  integer(bit_kind), intent(in) :: det(N_int,2)
  
  integer, intent(out)          :: list_occ(nO_m,2), list_vir(nV_m,2)
  
  integer(bit_kind)             :: res(N_int,2)
  integer                       :: si, idx_o, idx_v, idx_i, idx_b
  integer(size_t)               :: i
  logical                       :: ok, is_core, is_del

  list_occ = 0
  list_vir = 0

  ! List of occ/vir alpha/beta

  ! occ alpha -> list_occ(:,1)
  ! occ beta -> list_occ(:,2)
  ! vir alpha -> list_vir(:,1)
  ! vir beta -> list_vir(:,2)

  ! Loop over the spin 
  do si = 1, 2
    ! tmp idx
    idx_o = 1
    idx_v = 1
    do i = 1, mo_num
      call apply_hole(det, si, i, res, ok, N_int)

      ! in core ?
      if (is_core(i)) cycle
      ! in del ?
      if (is_del(i)) cycle
            
      if (ok) then
        ! particle
        list_occ(idx_o,si) = int(i, 4)
        idx_o = idx_o + 1
      else
        ! hole
        list_vir(idx_v,si) = int(i, 4)
        idx_v = idx_v + 1
      endif
    enddo
  enddo

end

! Space

subroutine extract_list_orb_space(det,nO,nV,list_occ,list_vir)
 use sizet

  implicit none

  BEGIN_DOC
  ! Returns the list of occupied and virtual spatial orbitals of det,
  ! without the core and the deleted ones.
  ! The occupied list is ordered core-first: the $n_C$ orbitals
  ! occupied in both spins come first, then the $n_{Oo}$ orbitals
  ! occupied in $\alpha$ only, each group in ascending MO index order.
  ! The $[c|o]\times[c|o]\times[v]\times[v]$ blocks of the
  ! cc_space_* integrals are then contiguous array sections.
  ! Only a high-spin single determinant is accepted (see
  ! cc_ref_is_high_spin): a closed-shell reference is the $n_{Oo}=0$
  ! case, and $\beta\subseteq\alpha$ holds for any high-spin one.
  END_DOC
  
  integer, intent(in)           :: nO, nV
  integer(bit_kind), intent(in) :: det(N_int,2)
  
  integer, intent(out)          :: list_occ(nO), list_vir(nV)
  
  integer(bit_kind)             :: res(N_int,2)
  integer                       :: idx_o, idx_v
  integer(size_t)               :: i
  logical                       :: ok_a, ok_b, is_core, is_del
  
  if (.not. cc_ref_is_high_spin) then
    print*,'Error: the reference determinant is not a high-spin single'
    print*,'determinant (a beta-occupied orbital is empty in alpha):'
    print*,'the core-first cc_list_occ cannot be built, abort'
    call abort
  endif

  list_occ = 0
  list_vir = 0

  ! Virtual orbitals: empty in alpha

  idx_v = 1
  do i = 1, mo_num
    ! in core ?
    if (is_core(i)) cycle
    ! in del ?
    if (is_del(i)) cycle
    call apply_hole(det, 1, i, res, ok_a, N_int)
    if (.not. ok_a) then
      list_vir(idx_v) = int(i, 4)
      idx_v = idx_v + 1
    endif
  enddo

  ! Occupied orbitals, core-first: the doubly occupied ones first

  idx_o = 1
  do i = 1, mo_num
    if (is_core(i)) cycle
    if (is_del(i)) cycle
    call apply_hole(det, 1, i, res, ok_a, N_int)
    if (.not. ok_a) cycle
    call apply_hole(det, 2, i, res, ok_b, N_int)
    if (ok_b) then
      list_occ(idx_o) = int(i, 4)
      idx_o = idx_o + 1
    endif
  enddo

  ! then the singly occupied ones (occupied in alpha only)

  do i = 1, mo_num
    if (is_core(i)) cycle
    if (is_del(i)) cycle
    call apply_hole(det, 1, i, res, ok_a, N_int)
    if (.not. ok_a) cycle
    call apply_hole(det, 2, i, res, ok_b, N_int)
    if (.not. ok_b) then
      list_occ(idx_o) = int(i, 4)
      idx_o = idx_o + 1
    endif
  enddo

end

! Partition

subroutine extract_partition(det,nC,nOo)
 use sizet

  implicit none

  BEGIN_DOC
  ! Returns the partition of the occupied space of det, the core and
  ! the deleted orbitals excluded: nC is the number of orbitals
  ! occupied in both spins (closed-shell ones) and nOo the number of
  ! orbitals occupied in $\alpha$ only (open-shell ones).
  ! For a high-spin single determinant (cc_ref_is_high_spin)
  ! $n_C=cc_{nOb}$ and $n_C+n_{Oo}=cc_{nOa}$.
  END_DOC

  integer(bit_kind), intent(in) :: det(N_int,2)

  integer, intent(out)          :: nC, nOo

  integer(bit_kind)             :: res(N_int,2)
  integer(size_t)               :: i
  logical                       :: ok_a, ok_b, is_core, is_del

  nC = 0
  nOo = 0
  do i = 1, mo_num
    if (is_core(i)) cycle
    if (is_del(i)) cycle
    call apply_hole(det, 1, i, res, ok_a, N_int)
    if (.not. ok_a) cycle
    call apply_hole(det, 2, i, res, ok_b, N_int)
    if (ok_b) then
      nC = nC + 1
    else
      nOo = nOo + 1
    endif
  enddo

end

! is_core

function is_core(i)
 use sizet

  implicit none

  BEGIN_DOC
  ! True if the orbital i is a core orbital
  END_DOC

  integer(size_t), intent(in) :: i
  logical             :: is_core

  integer(size_t)     :: j

  ! Init
  is_core = .False.

  ! Search
  do j = 1, dim_list_core_orb
    if (list_core(j) == i) then
      is_core = .True.
      exit
    endif
  enddo

end

! is_del

function is_del(i)
 use sizet

  implicit none

  BEGIN_DOC
  ! True if the orbital i is a deleted orbital
  END_DOC

  integer(size_t), intent(in) :: i
  logical             :: is_del

  integer(size_t)     :: j

  ! Init
  is_del = .False.

  ! Search
  do j = 1, dim_list_del_orb
    if (list_del(j) == i) then
      is_del = .True.
      exit
    endif
  enddo

end

! N orb

BEGIN_PROVIDER [integer, cc_nO_m]
&BEGIN_PROVIDER [integer, cc_nOa]
&BEGIN_PROVIDER [integer, cc_nOb]
&BEGIN_PROVIDER [integer, cc_nOab]
&BEGIN_PROVIDER [integer, cc_nV_m]
&BEGIN_PROVIDER [integer, cc_nVa]
&BEGIN_PROVIDER [integer, cc_nVb]
&BEGIN_PROVIDER [integer, cc_nVab]
&BEGIN_PROVIDER [integer, cc_n_mo]
&BEGIN_PROVIDER [integer, cc_nO_S, (2)]
&BEGIN_PROVIDER [integer, cc_nV_S, (2)]

  implicit none

  BEGIN_DOC
  ! Number of orbitals without core and deleted ones of the cc_ref det in psi_det
  ! a: alpha, b: beta
  ! nO_m: max(a,b) occupied 
  ! nOa: nb a occupied 
  ! nOb: nb b occupied 
  ! nOab: nb a+b occupied 
  ! nV_m: max(a,b) virtual 
  ! nVa: nb a virtual 
  ! nVb: nb b virtual 
  ! nVab: nb a+b virtual 
  END_DOC

  integer :: n_spin(4)

  ! Extract number of occ/vir alpha/beta spin orbitals
  call extract_n_spin(psi_det(1,1,cc_ref),n_spin)

  cc_nOa  = n_spin(1)
  cc_nOb  = n_spin(2)
  cc_nOab = cc_nOa + cc_nOb    !n_spin(1) + n_spin(2)
  cc_nO_m = max(cc_nOa,cc_nOb) !max(n_spin(1), n_spin(2))
  cc_nVa  = n_spin(3)
  cc_nVb  = n_spin(4)
  cc_nVab = cc_nVa + cc_nVb    !n_spin(3) + n_spin(4)
  cc_nV_m = max(cc_nVa,cc_nVb) !max(n_spin(3), n_spin(4))
  cc_n_mo = cc_nVa + cc_nVb    !n_spin(1) + n_spin(3)
  cc_nO_S = (/cc_nOa,cc_nOb/)
  cc_nV_S = (/cc_nVa,cc_nVb/)

END_PROVIDER

! High-spin reference

BEGIN_PROVIDER [logical, cc_ref_is_high_spin]

  implicit none

  BEGIN_DOC
  ! True if the reference determinant cc_ref of psi_det is a high-spin
  ! single determinant, i.e. its set of $\beta$ occupied orbitals is a
  ! subset of its $\alpha$ occupied one (core and deleted orbitals
  ! aside). The $n_{Oo}=n_{Oa}-n_{Ob}$ open orbitals are then singly
  ! occupied in $\alpha$ and empty in $\beta$, and the determinant is
  ! an eigenfunction of $\hat{S}^2$ with $S=S_z=n_{Oo}/2$: the
  ! $M_S=S$ component of the highest spin state. A closed-shell
  ! reference satisfies it with $n_{Oo}=0$.
  END_DOC

  integer(bit_kind) :: res(N_int,2)
  integer(size_t)   :: i
  logical           :: ok_a, ok_b, is_core, is_del

  cc_ref_is_high_spin = .True.
  do i = 1, mo_num
    if (is_core(i)) cycle
    if (is_del(i)) cycle
    ! Only the beta-occupied orbitals can break the subset property
    call apply_hole(psi_det(1,1,cc_ref), 2, i, res, ok_b, N_int)
    if (.not. ok_b) cycle
    call apply_hole(psi_det(1,1,cc_ref), 1, i, res, ok_a, N_int)
    if (.not. ok_a) then
      cc_ref_is_high_spin = .False.
      exit
    endif
  enddo

END_PROVIDER

! General

BEGIN_PROVIDER [integer, cc_list_gen, (cc_n_mo)]

  implicit none

  BEGIN_DOC
  ! List of general orbitals without core and deleted ones
  END_DOC

  integer :: j
  integer(size_t) :: i
  logical :: is_core, is_del
  
  j = 1
  do i = 1, mo_num
    ! in core ?
    if (is_core(i)) cycle
    ! in del ?
    if (is_del(i)) cycle
    cc_list_gen(j) = int(i, 4)
    j = j+1
  enddo

END_PROVIDER

! Space

BEGIN_PROVIDER [integer, cc_list_occ, (cc_nOa)]
&BEGIN_PROVIDER [integer, cc_list_vir, (cc_nVa)]

  implicit none

  BEGIN_DOC
  ! List of occupied and virtual spatial orbitals without core and deleted ones
  END_DOC

  call extract_list_orb_space(psi_det(1,1,cc_ref),cc_nOa,cc_nVa,cc_list_occ,cc_list_vir)

END_PROVIDER

! Partition of the CC space

BEGIN_PROVIDER [integer, cc_nC]
&BEGIN_PROVIDER [integer, cc_nOo]
&BEGIN_PROVIDER [integer, cc_nV]

  implicit none

  BEGIN_DOC
  ! Partition of the CC orbital space of the reference determinant
  ! cc_ref, the core and the deleted orbitals excluded:
  ! nC: number of closed-shell (doubly occupied) orbitals,
  ! nOo: number of open-shell (occupied in $\alpha$ only, singly
  ! occupied) orbitals, i.e. $2S$,
  ! nV: number of virtual orbitals ($cc_{nVa}$, unchanged).
  ! $n_C+n_{Oo}+n_V=mo_{num}-n_{core}-n_{del}$ and the number of
  ! $\alpha$ occupied orbitals $cc_{nOa}=n_C+n_{Oo}$ is unchanged.
  ! In cc_list_occ the c block occupies the positions
  ! cc_occ_c_first to cc_occ_c_last and the o block
  ! cc_occ_o_first to cc_occ_o_last; the v block is
  ! cc_list_vir(cc_vir_first:cc_vir_last).
  END_DOC

  call extract_partition(psi_det(1,1,cc_ref),cc_nC,cc_nOo)
  cc_nV = cc_nVa

END_PROVIDER

! Slices of the CC space

BEGIN_PROVIDER [integer, cc_occ_c_first]
&BEGIN_PROVIDER [integer, cc_occ_c_last]
&BEGIN_PROVIDER [integer, cc_occ_o_first]
&BEGIN_PROVIDER [integer, cc_occ_o_last]
&BEGIN_PROVIDER [integer, cc_vir_first]
&BEGIN_PROVIDER [integer, cc_vir_last]

  implicit none

  BEGIN_DOC
  ! Ranges of the (core, open, virtual) slices of the CC space, to be
  ! used as array sections of the cc_space_* integral blocks:
  ! $c$ = cc_list_occ(cc_occ_c_first:cc_occ_c_last), nC orbitals,
  ! $o$ = cc_list_occ(cc_occ_o_first:cc_occ_o_last), nOo orbitals,
  ! $v$ = cc_list_vir(cc_vir_first:cc_vir_last), nV orbitals.
  ! The o range is empty when nOo = 0 (cc_occ_o_last is then
  ! cc_occ_o_first - 1), so that every block is a contiguous
  ! $[c|o]\times[c|o]\times[v]\times[v]$ view.
  END_DOC

  cc_occ_c_first = 1
  cc_occ_c_last  = cc_nC
  cc_occ_o_first = cc_nC + 1
  cc_occ_o_last  = cc_nC + cc_nOo
  cc_vir_first   = 1
  cc_vir_last    = cc_nV

END_PROVIDER

BEGIN_PROVIDER [integer, cc_list_c, (cc_nOa)]
&BEGIN_PROVIDER [integer, cc_list_o, (cc_nOa)]

  implicit none

  BEGIN_DOC
  ! MO indices of the closed-shell (c) and open-shell (o) blocks of
  ! the CC space: cc_list_c(1:cc_nC) = cc_list_occ(1:cc_nC) holds the
  ! $n_C$ doubly occupied orbitals, cc_list_o(1:cc_nOo) holds the
  ! $n_{Oo}$ singly occupied ones, i.e. the positions
  ! $n_C+1$ to $n_C+n_{Oo}$ of cc_list_occ.
  ! Both arrays are dimensioned by $cc_{nOa}=n_C+n_{Oo}$ (not by the
  ! count they carry) because |IRPF90| splits a provider dimension on
  ! its commas, so a dimension may not contain a function call such
  ! as max(cc_nC,1). Only the first nC (resp. nOo) entries are
  ! meaningful; the array is unusable, but allocated and of size >0,
  ! when its count is zero.
  END_DOC

  cc_list_c = 0
  cc_list_o = 0
  if (cc_nC > 0) then
    cc_list_c(1:cc_nC) = cc_list_occ(1:cc_nC)
  endif
  if (cc_nOo > 0) then
    cc_list_o(1:cc_nOo) = cc_list_occ(cc_nC+1:cc_nC+cc_nOo)
  endif

END_PROVIDER

! Print the partition

subroutine print_cc_partition

  implicit none

  BEGIN_DOC
  ! Prints the (core, open, virtual) partition of the CC space of the
  ! reference determinant cc_ref, one line:
  ! ' CC partition: nC=<nC>, nOo=<nOo>, nV=<nV> (nOa=.., nOb=..)',
  ! plus a warning when the reference is not of high-spin form.
  ! It reads only the counts (extract_partition), never the core-first
  ! cc_list_occ, so it can run on any reference determinant, including
  ! a low-spin one on the spin-orbital path.
  END_DOC

  write(*,'(A,I0,A,I0,A,I0,A)') ' CC partition: nC=',cc_nC,', nOo=', &
      cc_nOo, ', nV=', cc_nV
  write(*,'(A,I0,A,I0,A,I0,A,I0,A)') ' (nOa=',cc_nOa,', nOb=',cc_nOb, &
      ', nVa=',cc_nVa,', nVb=',cc_nVb,')'
  if (.not. cc_ref_is_high_spin) then
    write(*,'(A)') ' WARNING: the reference is not a high-spin single'
    write(*,'(A)') ' determinant, so this is not a (core, open, virtual)'
    write(*,'(A)') ' decomposition: an orbital occupied in beta only is'
    write(*,'(A)') ' missing from the list. The spin-orbital path accepts'
    write(*,'(A)') ' it; the spin-restricted one does not.'
  endif

end

subroutine print_cc_blocks

  implicit none

  BEGIN_DOC
  ! Prints the MO indices of the c and o blocks of the CC space, i.e.
  ! the slices of cc_list_occ built by the core-first ordering. Only
  ! for a reference that passed the high-spin guard: cc_list_occ is
  ! not defined otherwise.
  END_DOC

  if (cc_nC > 0) then
    write(*,'(A,100(I0,1X))') ' c (doubly occupied): ',cc_list_c(1:cc_nC)
  endif
  if (cc_nOo > 0) then
    write(*,'(A,100(I0,1X))') ' o (alpha only):      ',cc_list_o(1:cc_nOo)
  endif

end

! Spin

BEGIN_PROVIDER [integer, cc_list_occ_spin, (cc_nO_m,2)]
&BEGIN_PROVIDER [integer, cc_list_vir_spin, (cc_nV_m,2)]
&BEGIN_PROVIDER [logical, cc_ref_is_open_shell]

  implicit none

  BEGIN_DOC
  ! List of occupied and virtual spin orbitals without core and deleted ones
  END_DOC

  integer :: i

  call extract_list_orb_spin(psi_det(1,1,cc_ref),cc_nO_m,cc_nV_m,cc_list_occ_spin,cc_list_vir_spin)

  cc_ref_is_open_shell = .False.
  do i = 1, cc_nO_m
    if (cc_list_occ_spin(i,1) /= cc_list_occ_spin(i,2)) then
       cc_ref_is_open_shell = .True.
    endif
  enddo


END_PROVIDER
