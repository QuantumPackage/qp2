logical function is_the_hole_in_det(key_in,ispin,i_hole)
 BEGIN_DOC
 ! Returns .True. if the bit of orbital i_hole is not set in
 ! key_in(:,ispin), i.e. if i_hole is unoccupied for spin ispin
 ! (1: alpha, 2: beta) in the determinant key_in.
 END_DOC
  use bitmasks
  use sizet
  ! returns true if the electron ispin is absent from i_hole
 implicit none
 integer(size_t), intent(in) :: i_hole
 integer, intent(in) :: ispin
 integer(bit_kind), intent(in) :: key_in(N_int,2)
 integer(bit_kind) :: key_tmp(N_int)
 integer(bit_kind) :: itest(N_int)
 integer(size_t) :: i,k
 integer(size_t) :: j
 do i = 1, N_int
  itest(i) = 0_bit_kind
 enddo
 ! k and j are the block and the bit position of orbital i_hole
 k = shiftr(i_hole-1,bit_kind_shift)+1
 j = i_hole-shiftl(k-1,bit_kind_shift)-1
 itest(k) = ibset(itest(k),j)
 j = 0
 do i = 1, N_int
  key_tmp(i) = iand(itest(i),key_in(i,ispin))
  j += popcnt(key_tmp(i))
 enddo
 if(j==0)then
  is_the_hole_in_det = .True.
 else
  is_the_hole_in_det = .False.
 endif

end

logical function is_the_particl_in_det(key_in,ispin,i_particl)
 BEGIN_DOC
 ! Returns .True. if the bit of orbital i_particl is set in
 ! key_in(:,ispin), i.e. if i_particl is occupied for spin ispin
 ! (1: alpha, 2: beta) in the determinant key_in.
 END_DOC
  use bitmasks
  use sizet
  ! returns true if the electron ispin is absent from i_particl
 implicit none
 integer(size_t), intent(in) :: i_particl
 integer, intent(in) :: ispin
 integer(bit_kind), intent(in) :: key_in(N_int,2)
 integer(bit_kind) :: key_tmp(N_int)
 integer(bit_kind) :: itest(N_int)
 integer(size_t) :: i,k
 integer(size_t) :: j
 do i = 1, N_int
  itest(i) = 0_bit_kind
 enddo
 ! k and j are the block and the bit position of orbital i_particl
 k = shiftr(i_particl-1,bit_kind_shift)+1
 j = i_particl-shiftl(k-1,bit_kind_shift)-1
 itest(k) = ibset(itest(k),j)
 j = 0
 do i = 1, N_int
  key_tmp(i) = iand(itest(i),key_in(i,ispin))
  j += popcnt(key_tmp(i))
 enddo
 if(j==0)then
  is_the_particl_in_det = .False.
 else
  is_the_particl_in_det = .True.
 endif

end
