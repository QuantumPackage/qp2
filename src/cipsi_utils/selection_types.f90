module selection_types
  type selection_buffer
    integer(8)      :: N, cur
    integer(8)      , pointer :: det(:,:,:)
    double precision, pointer :: val(:)
    double precision          :: mini
  endtype

  type pt2_type
    double precision, allocatable :: pt2(:)
    double precision, allocatable :: rpt2(:)
    double precision, allocatable :: variance(:)
    double precision, allocatable :: overlap(:,:)
    ! Per-call logging counters (JSON history); zeroed by pt2_alloc.
    integer          :: windows      ! windows walked, 0 if not run
    integer          :: tasks        ! (generator, subset) tasks, 0 if not run
    double precision :: samples      ! estimator draws, summed over states
    double precision :: time         ! seconds spent in this PT2 call
    double precision :: epoch_start  ! qp_epoch_c() at entry
    double precision :: epoch_end    ! qp_epoch_c() at exit
  endtype

  contains

  integer(8) function selection_cap(mo_num, elec_alpha_num)
    ! (elec_alpha_num*(mo_num-elec_alpha_num))**2, evaluated with
    ! checked 64-bit arithmetic.  Keep the local kind invariant here:
    ! this plain module must not gain a ninja dependency on sizet.mod.
    implicit none
    integer, intent(in) :: mo_num, elec_alpha_num
    integer(8) :: a, b, cap
    if (mo_num < 0 .or. elec_alpha_num < 0 .or. &
        elec_alpha_num > mo_num) then
       error stop 'selection_cap: invalid orbital/electron counts'
    endif
    a = int(elec_alpha_num, 8)
    b = int(mo_num - elec_alpha_num, 8)
    if (a > 0_8) then
       if (b > huge(1_8)/a) then
          error stop 'selection_cap: product overflow'
       endif
    endif
    cap = a*b
    if (cap > 0_8) then
       if (cap > huge(1_8)/cap) then
          error stop 'selection_cap: square overflow'
       endif
    endif
    selection_cap = cap*cap
  end function selection_cap

  integer function pt2_type_size(N)
    implicit none
    integer, intent(in) :: N
    pt2_type_size = (3*n + n*n)
  end function

end module

