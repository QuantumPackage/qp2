! -*- mode: f90 -*-
! Task 1 (cipsi-brief): stored sparse H for the Cholesky Davidson.
! Spec: ~/OpenCode/tmp/qp3-cipsi-brief-TASK1-SPEC.md.
!
! STEP 1 (current state of this file): the full module API and the
! state variables exist, but the machine is inert — h_mode() is
! always HS_OFF, every entry point is a no-op, and the keyword
! value is only stored, never acted on.  The recording hooks
! (step 2) and the stored apply (step 3) fill in the bodies; the
! call sites in u0_hs2_u0.irp.f / davidson_parallel.irp.f /
! diagonalization_hs2_dressed.irp.f are already wired and stay
! unchanged across steps, so each later step is a body-only diff.
!
! Plain module, not IRPF90 providers on purpose: the state is
! written from inside the parallel apply, so as providers it would
! join the provider graph and be lazily built inside a parallel
! region (same decision as utils/davidson_apply_stats.f90 and
! mo_two_e_ints/pair_block_stats.f90).  The store_h keyword value
! is passed in from the driver (diagonalization_hs2_dressed.irp.f
! references it as an implicit external; IRPF90 generates the
! provide call there).
!
! Lifetime contract (later steps): the store is built on the FIRST
! apply of one Davidson call (davidson_diag_hjj_sjj), replayed for
! the remaining applies of the call, freed + malloc_trim at the
! end of the call; it is never alive during the PT2 phase.

module h_store_mod
  implicit none
  private

  ! Hook modes (h_mode) and store states (h_state).
  integer, parameter :: HS_OFF = 0
  integer, parameter :: HS_ESTIMATE = 1
  integer, parameter :: HS_RECORD = 2

  integer, parameter :: HS_STATE_IDLE = 0
  integer, parameter :: HS_STATE_BUILDING = 1
  integer, parameter :: HS_STATE_READY = 2

  integer, save :: h_state = HS_STATE_IDLE
  logical, save :: h_in_davidson = .false.
  logical, save :: h_kw_on = .false.
  integer, save :: h_tag_ndet = -1
  integer, save :: h_tag_nst = -1

  public :: HS_OFF, HS_ESTIMATE, HS_RECORD
  public :: h_mode
  public :: h_store_davidson_enter
  public :: h_store_davidson_exit
  public :: h_store_maybe_begin
  public :: h_store_apply_finish
  public :: h_store_is_ready
  public :: h_store_add
  public :: h_store_deg
  public :: h_store_diag
  public :: h_store_apply_work

contains

  integer function h_mode()
    ! Current hook mode of the store.  Step 1: always HS_OFF.
    ! (Step 2: HS_ESTIMATE during the stride-64 estimate work call,
    ! HS_RECORD during the build apply, HS_OFF otherwise.)
    h_mode = HS_OFF
  end function h_mode

  subroutine h_store_davidson_enter(store_h)
    ! Driver (davidson_diag_hjj_sjj): at the start of the Davidson
    ! call, after its PROVIDE block.  Step 1: store the keyword and
    ! open the window; the free/trim part lands with the storage.
    logical, intent(in) :: store_h
    h_kw_on = store_h
    h_in_davidson = .true.
  end subroutine h_store_davidson_enter

  subroutine h_store_davidson_exit()
    ! Driver: right after the outer iteration loop's enddo, the
    ! single exit point of the call.  Step 1: reset the window and
    ! the tag.  (Steps 2/3: free all store arrays + per-thread
    ! buffers, qp_malloc_trim(0), then this reset.)
    h_in_davidson = .false.
    h_state = HS_STATE_IDLE
    h_tag_ndet = -1
    h_tag_nst = -1
  end subroutine h_store_davidson_exit

  logical function h_store_maybe_begin(N_st, N_det)
    ! Called by BOTH apply entries (H_S2_u_0_nstates_openmp and the
    ! chunked H_S2_u_0_nstates), after the input transpose and
    ! before the work call(s).  Returns .true. only if this apply is
    ! the BUILD apply (state goes to HS_STATE_BUILDING).
    ! Step 1: always .false. (keyword read but unused).
    integer, intent(in) :: N_st, N_det
    h_store_maybe_begin = .false.
  end function h_store_maybe_begin

  subroutine h_store_apply_finish(N_st, N_det)
    ! Called by both entries after the apply's work (chunk loop or
    ! single work call).  Step 1: no-op (state is always IDLE).
    integer, intent(in) :: N_st, N_det
  end subroutine h_store_apply_finish

  logical function h_store_is_ready(N_st)
    ! .true. iff the store is built, inside a Davidson call, and the
    ! (N_det, N_st) tag matches.  Step 1: always .false.
    integer, intent(in) :: N_st
    h_store_is_ready = .false.
  end function h_store_is_ready

  subroutine h_store_add(row, col, val, sval)
    ! Recording hook (wired in step 2): one off-diagonal element
    ! (row -> col) with its H and S^2 values, appended to the
    ! calling thread's buffer in walk order.
    integer, intent(in) :: row, col
    double precision, intent(in) :: val, sval
  end subroutine h_store_add

  subroutine h_store_deg(row)
    ! Estimate-mode hook (wired in step 2): one connection found
    ! for row; atomic degree counter.
    integer, intent(in) :: row
  end subroutine h_store_deg

  subroutine h_store_diag(row, h, s)
    ! Diagonal hook (wired in step 2): the sd section visits each
    ! row exactly once, so one writer per row.
    integer, intent(in) :: row
    double precision, intent(in) :: h, s
  end subroutine h_store_diag

  subroutine h_store_apply_work(v_t, s_t, u_t, N_st, sze, istart, iend, ishift, istep)
    ! The stored apply (wired in step 3): row-parallel SpMV over
    ! the CSR, columns istart+ishift, iend, istep.  Signature
    ! mirrors H_S2_u_0_nstates_openmp_work_$N_int.
    integer, intent(in) :: N_st, sze, istart, iend, ishift, istep
    double precision, intent(in) :: u_t(:,:)
    double precision, intent(out) :: v_t(:,:), s_t(:,:)
  end subroutine h_store_apply_work

end module h_store_mod
