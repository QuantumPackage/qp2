! -*- mode: f90 -*-
! Task 1 (cipsi-brief): stored sparse H for the Cholesky Davidson.
! Spec: ~/OpenCode/tmp/qp3-cipsi-brief-TASK1-SPEC.md.
!
! STEP 3 state of this file: everything from step 2 is live, plus
! the stored apply: h_store_apply_work is a real row-parallel CSR
! SpMV, consumed by branch (b) at the top of the per-N_int work
! entry in u0_hs2_u0.irp.f (N_int >= 5; the work_1..work_4
! subroutines have no branch -- the store gate N_det >
! n_det_max_full rules them out in practice).  The first apply of
! a Davidson call (N_det > n_det_max_full) is the BUILD apply (the
! walk records); applies 2..K replay the store; the store is freed
! + malloc_trim at the end of the call.
!
! NUMERICS (step 3; supersedes the spec's "bit-identical except
! the umax skips" note, which is NOT airtight: the walk's
! umax < 1.d-20 block skips depend on the CURRENT u_t, which
! differs between the build apply and the stored applies -- a
! block skipped at the build (sparse incoming vector) would be
! missing from the store, and a later denser apply would then
! miss O(1) contributions on it).  Fix, landed in the walk (five
! Cholesky skip sites in u0_hs2_u0.irp.f): the skip is suppressed
! while a store hook is active (h_hook_record or h_hook_estimate),
! so the build apply and the estimate pass record the COMPLETE
! connection set (the estimate must count the full degree, else
! the build overflows the estimate and the store is discarded).
! Consequences:
!   - build apply: bit-identical to store_h=F when u_is_sparse is
!     .false.; differs by <= degree x 1e-20 x max|H| ~ 1e-15 when
!     u_is_sparse is .true. (the suppressed skips);
!   - stored applies: the same bound vs the on-the-fly apply (the
!     SpMV adds the blocks the walk would skip for a sparse u);
!     bit-identical in the dense case, because the per-(l, row)
!     addition order == walk order (the CSR row order) with the
!     diagonal last;
!   - the ~1e-15 bound is far below the 1e-9 gate and below the
!     run-to-run jitter floor (~1e-13).
!
! Plain module, not IRPF90 providers on purpose: the state is written
! from inside the parallel apply, so as providers it would join the
! provider graph and be lazily built inside a parallel region (same
! decision as utils/davidson_apply_stats.f90 and
! mo_two_e_ints/pair_block_stats.f90).  Provider values the module
! needs are referenced by name the way the tree does from plain
! units (link-time binding; the using units PROVIDE them): do_mo_cholesky,
! n_det_max_full, qp_max_mem, qp_mem_budget, and the work entry
! H_S2_u_0_nstates_openmp_work (needed for the stride-64 estimate
! pass, which is run here because the entry's orchestration must stay
! three lines).  The store_h keyword value is passed in from the
! driver (diagonalization_hs2_dressed.irp.f references it as an
! implicit external; IRPF90 generates the provide call there).
!
! Lifetime contract: the store is built on the FIRST apply of one
! Davidson call (davidson_diag_hjj_sjj), replayed by applies 2..K
! of the same call, freed + malloc_trim at the end of the call;
! it is never alive during the PT2 phase.
!
! Hook-guard performance note: the six recording hooks fire in the
! walk's innermost loops.  The guards read the two PUBLIC logicals
! h_hook_record / h_hook_estimate (module data, one load each, no
! function call) instead of calling h_mode() per element, so the
! default-off cost is ~2 branch checks per element.  h_mode() is kept
! for the step-3 dispatch.
!
! Determinism: the per-row CSR entry order == the walk's within-row
! order (ab, ss-alpha, ss-beta, sd-alpha, sd-beta, diagonal); each row
! is processed by exactly one thread, so its entries live in exactly
! one buffer; the compaction (serial over buffers) therefore produces
! the same CSR regardless of the dynamic-scheduling thread assignment.
! The stored apply sums each row in that order + the diagonal
! last = the on-the-fly accumulation order, hence bit-identical
! in the dense-u case; the walk's umax < 1.d-20 skips are
! suppressed during the build (see the NUMERICS note above), so
! the bound in the sparse-u case is ~1e-15, not ~1e-17 per
! skipped block as the spec stated.

module h_store_mod
  use omp_lib
  use iso_c_binding, only: c_int
  implicit none
  private

  ! glibc malloc_trim via the C helper (src/utils/c_funcs.c); same
  ! interface as src/utils/c_functions.f90. Declared locally because
  ! h_store is a plain .f90 file: the current build generator emits
  ! no module-dep edges for plain .f90 objects, so a cross-package
  ! `use c_functions` would be a build-order hazard on a fresh
  ! checkout (CI).  The symbol links from c_funcs.c as before.
  interface
    subroutine qp_malloc_trim_c(pad) bind (C, name = "qp_malloc_trim")
      import :: c_int
      integer(c_int), value :: pad
    end subroutine qp_malloc_trim_c
  end interface

  ! The size_t kind WITHOUT `use sizet`: the merged tree's ninja
  ! manifest carries no module-dep edges for plain .f90 files (only
  ! the IRPF90-generated ones), so a use of the in-tree sizet module
  ! races its .mod in incremental builds (cisd, 2026-12-01).  Kind 8
  ! is the tree-wide invariant (src/utils/sizet.f90: x86-64/arm64 on
  ! every supported compiler).
  integer, parameter :: size_t = 8

  ! Hook modes (h_mode) and store states (h_state).
  integer, parameter :: HS_OFF = 0
  integer, parameter :: HS_ESTIMATE = 1
  integer, parameter :: HS_RECORD = 2

  integer, parameter :: HS_STATE_IDLE = 0
  integer, parameter :: HS_STATE_BUILDING = 1
  integer, parameter :: HS_STATE_READY = 2

  integer, parameter :: BUF_INIT = 65536

  ! Per-thread record buffer (grows x2 by realloc).  A row belongs to
  ! exactly one buffer (one thread per row in the walk's OMP DO).
  type :: h_store_buf
     integer :: cap = BUF_INIT
     integer :: count = 0
     integer, allocatable :: row(:), col(:)
     double precision, allocatable :: val(:), sval(:)
  end type h_store_buf

  ! --- state ---
  integer, save :: h_state_i = HS_STATE_IDLE
  integer, save :: h_mode_i = HS_OFF
  logical, save :: h_in_davidson = .false.
  logical, save :: h_kw_on = .false.
  logical, save :: h_stats_on = .false.  ! driver's stats state (see enter)
  logical, save :: h_map_msg = .false.
  integer(size_t), save :: h_tag_ndet = -1_8
  integer, save :: h_tag_nst = -1

  ! Rejection memo (per Davidson call): once the budget gate
  ! rejects a (N_det, N_st) tag, the remaining applies of the
  ! call must not re-run the estimate walk.  The tag is
  ! constant within a call and the budget is re-read per call
  ! (h_store_davidson_enter), so one gate evaluation per call
  ! is exact.  Without the memo, every apply of a rejected
  ! round pays a full stride-64 estimate walk: ~2% of one
  ! apply at N2 scale, a full apply's cost at benzene scale
  ! (would cost K walks per rejected 1e6-det round).
  logical, save :: h_reject_live = .false.
  integer(size_t), save :: h_reject_ndet = -1_8
  integer, save :: h_reject_nst = -1

  ! Hook guards, read per element in the walk's inner loops (see the
  ! performance note in the header).
  logical, save, public :: h_hook_record = .false.
  logical, save, public :: h_hook_estimate = .false.

  ! --- estimate / build bookkeeping ---
  integer*8, save :: nnz_est = 0_8
  integer*8, save :: bytes_peak = 0_8
  integer*8, save :: h_total_appended = 0_8
  integer*8, save :: h_conn_acc = 0_8
  integer, save :: h_diag_count = 0
  logical, save :: h_overflow = .false.
  double precision, save :: h_t_build = 0.d0

  ! --- storage (allocated when a build is armed) ---
  integer, allocatable, save :: deg(:)           ! sampled-row degrees (estimate pass)
  integer, allocatable, save :: hrowcount(:)     ! per-row add counts (record pass)
  integer, allocatable, save :: hcursor(:)       ! compaction cursor (temporary)
  type(h_store_buf), allocatable, save :: hbuf(:)
  integer*8, allocatable, save :: hsr_row_start(:)  ! CSR row pointers (N_det+1)
  integer, allocatable, save :: hsr_col(:)
  double precision, allocatable, save :: hsr_val(:), hsr_sval(:)
  double precision, allocatable, save :: hsr_diag_h(:), hsr_diag_s2(:)

  ! Cross-directory references (link-time binding; the using units
  ! PROVIDE/COMPILE these): qp_mem_budget (utils/memory.irp.f) and
  ! the work entry H_S2_u_0_nstates_openmp_work (u0_hs2_u0.irp.f,
  ! needed for the stride-64 estimate pass).  Provider VALUES
  ! (do_mo_cholesky, n_det_max_full, qp_max_mem) are passed as
  ! arguments by the apply entries (4a lesson: no hidden
  ! same-unit/cross-unit symbol references from plain modules).
  integer*8, external :: qp_mem_budget
  external :: H_S2_u_0_nstates_openmp_work

  public :: HS_OFF, HS_ESTIMATE, HS_RECORD
  public :: h_mode
  public :: h_store_davidson_enter
  public :: h_store_davidson_exit
  public :: h_store_maybe_begin
  public :: h_store_conn_acc_add
  public :: h_store_apply_finish
  public :: h_store_is_ready
  public :: h_store_add
  public :: h_store_deg
  public :: h_store_diag
  public :: h_store_apply_work

contains

  integer function h_mode()
    ! Current hook mode of the store.  HS_OFF outside estimate/build,
    ! HS_ESTIMATE during the stride-64 estimate work call, HS_RECORD
    ! during the build apply.  Kept for the step-3 dispatch; the hook
    ! sites use the public logicals (see header).
    h_mode = h_mode_i
  end function h_mode

  subroutine h_store_davidson_enter(store_h, stats_on)
    ! Driver (davidson_diag_hjj_sjj): at the start of the Davidson
    ! call, after its PROVIDE block.  stats_on is passed in by the
    ! driver (which may `use davidson_apply_stats_mod`) because h_store
    ! is a plain .f90 file and must not `use` in-tree modules (the
    ! build generator emits no module-dep edges for plain .f90).
    logical, intent(in) :: store_h, stats_on
    if (h_state_i /= HS_STATE_IDLE) then
       ! Defensive: the previous exit was missed (should not happen --
       ! the driver has a single exit point).
       call h_store_free_all()
    endif
    h_kw_on = store_h
    h_stats_on = stats_on
    h_in_davidson = .true.
    h_hook_record = .false.
    h_hook_estimate = .false.
    h_reject_live = .false.   ! new call: the gate re-evaluates
  end subroutine h_store_davidson_enter

  subroutine h_store_davidson_exit()
    ! Driver: right after the outer iteration loop's enddo, the
    ! single exit point of the call: free all store arrays +
    ! per-thread buffers, return the memory to the OS, reset.
    if (allocated(hbuf) .or. allocated(deg) .or. &
        allocated(hrowcount) .or. allocated(hsr_row_start) .or. &
        allocated(hsr_col)) then
       call h_store_free_all()
       call qp_malloc_trim_c(0)
    endif
    h_in_davidson = .false.
    h_stats_on = .false.
    h_state_i = HS_STATE_IDLE
    h_mode_i = HS_OFF
    h_hook_record = .false.
    h_hook_estimate = .false.
    h_tag_ndet = -1
    h_tag_nst = -1
    h_reject_live = .false.
  end subroutine h_store_davidson_exit

  logical function h_store_maybe_begin(N_st, N_det, u_t, cholesky, &
       n_det_max_full, qp_max_mem)
    ! Called by BOTH apply entries, before the apply's work, with u_t
    ! already transposed (u_t(N_st, N_det) in standard determinant
    ! order).  Returns .true. only if this apply is the BUILD apply.
    ! Conditions (all must hold):
    !   store_h .and. inside a Davidson call .and. cholesky
    !   .and. N_det > n_det_max_full          (walk regime)
    !   .and. no ready store for this (N_det, N_st) tag
    ! cholesky / n_det_max_full / qp_max_mem are the provider values
    ! of the calling entry (passed in; see the module header).
    ! On entry it performs, in order:
    !   (1) estimate pass: work call with partition (1, N_det, 0, 64)
    !       (rows 1, 65, 129, ...), hooks in ESTIMATE mode (degree
    !       count only), v/s discarded (temp arrays).  Cost ~2% of
    !       one apply (1/64 of the walk + one full integral fill).
    !   (2) budget gate:
    !         n_sampled  = (N_det+63)/64
    !         mean_deg   = sum(deg(sampled)) / n_sampled
    !         nnz_est    = int(N_det * mean_deg * 2, 8)   (2 = safety)
    !         bytes_peak = nnz_est*40_8 + N_det*32_8      (24 B/elt
    !                  buffers + 16 B/elt CSR + 8 row_start
    !                  + 16 diag + 8 slack per det)
    !         if bytes_peak > 0.5 * qp_mem_budget(int8(qp_max_mem)
    !              * 1073741824_8): log, memo the rejection for
    !              the rest of this Davidson call, state stays 0,
    !              return .false. (the gate re-evaluates at the
    !              next call; see h_reject_live)
    !   (3) allocate the per-thread buffers (size
    !       omp_get_max_threads(), 4-tuples, x2 realloc growth, start
    !       65536), zero hrowcount + the diag arrays; h_state = 1
    !       (BUILDING); mode HS_RECORD; return .true.  The entry's
    !       work call(s) that follow are the build apply.
    !
    ! Deviation from the spec signature (2 args): u_t is passed so
    ! the estimate pass can be run here (the entry pads stay three
    ! lines in both entries); the provider values are passed rather
    ! than referenced (gfortran 7 rejects variable externals here).
    integer, intent(in) :: N_st, n_det_max_full, qp_max_mem
    integer(size_t), intent(in) :: N_det
    logical, intent(in) :: cholesky
    double precision, intent(in) :: u_t(N_st, N_det)
    integer*8 :: cap_bytes, budget_bytes
    integer :: n_sampled, i, n_threads
    integer(size_t) :: r
    double precision :: mean_deg
    double precision, allocatable :: v_e(:,:), s_e(:,:)

    h_store_maybe_begin = .false.
    if (.not. h_kw_on) return
    if (.not. h_in_davidson) return
    if (h_state_i == HS_STATE_BUILDING) return
    if (.not. cholesky) then
       if (.not. h_map_msg) then
          write(6,'(A)') 'store_h: not available in map mode, ignored'
          h_map_msg = .true.
       endif
       return
    endif
    if (N_det <= n_det_max_full) return
    if (h_state_i == HS_STATE_READY .and. &
        h_tag_ndet == N_det .and. h_tag_nst == N_st) return
    ! Rejection memo: this call's budget gate already rejected
    ! this tag (deterministic for the tag + the per-call budget
    ! snapshot) -- skip the estimate walk.
    if (h_reject_live .and. h_reject_ndet == N_det .and. &
        h_reject_nst == N_st) return
    ! A stale store from an earlier build in this call is replaced.
    call h_store_free_all()

    ! (1) the estimate pass
    allocate(deg(N_det))
    deg = 0
    h_mode_i = HS_ESTIMATE
    h_hook_estimate = .true.
    allocate(v_e(N_st, N_det), s_e(N_st, N_det))
    v_e = 0.d0
    s_e = 0.d0
    call H_S2_u_0_nstates_openmp_work(v_e, s_e, u_t, N_st, N_det, &
                                      1, N_det, 0, 64)
    deallocate(v_e, s_e)
    h_hook_estimate = .false.
    h_mode_i = HS_OFF

    ! (2) the budget gate
    n_sampled = int((N_det + 63) / 64, 4)
    mean_deg = 0.d0
    do r = 1, N_det, 64
       mean_deg = mean_deg + dble(deg(r))
    enddo
    mean_deg = mean_deg / dble(n_sampled)
    nnz_est = int(dble(N_det) * mean_deg * 2.d0, 8)
    bytes_peak = nnz_est*40_8 + int(N_det, 8)*32_8
    cap_bytes = int8(qp_max_mem) * 1073741824_8
    budget_bytes = qp_mem_budget(cap_bytes)
    if (dble(bytes_peak) > 0.5d0 * dble(budget_bytes)) then
       write(6,'(A,F10.3,A,F10.3,A)') &
            'store_h: estimated ', dble(bytes_peak)/1.d9, &
            ' GB > budget ', 0.5d0*dble(budget_bytes)/1.d9, &
            ' GB - not storing'
       call h_store_free_all()
       h_reject_live = .true.
       h_reject_ndet = N_det
       h_reject_nst = N_st
       return
    endif

    ! (3) arm the record pass
    n_threads = omp_get_max_threads()
    allocate(hbuf(n_threads))
    do i = 1, n_threads
       allocate(hbuf(i)%row(BUF_INIT), hbuf(i)%col(BUF_INIT), &
                hbuf(i)%val(BUF_INIT), hbuf(i)%sval(BUF_INIT))
    enddo
    allocate(hrowcount(N_det), hsr_diag_h(N_det), hsr_diag_s2(N_det))
    hrowcount = 0
    hsr_diag_h = 0.d0
    hsr_diag_s2 = 0.d0
    h_total_appended = 0_8
    h_diag_count = 0
    h_overflow = .false.
    h_conn_acc = 0_8
    h_t_build = omp_get_wtime()
    h_state_i = HS_STATE_BUILDING
    h_mode_i = HS_RECORD
    h_hook_record = .true.
    h_store_maybe_begin = .true.
  end function h_store_maybe_begin

  subroutine h_store_conn_acc_add(conn_kept)
    ! Entry points (serial, after each work call of the build apply):
    ! accumulate the kept-connection total of the apply just run, for
    ! the finish-time revisit check.  The stats counters are reset at
    ! the START of each work call (davidson_apply_stats_begin), so the
    ! entry adds them per work call; this is a no-op unless the build
    ! apply is in progress.  0 unless the stats are on (then the
    ! finish-time check is skipped too).
    integer*8, intent(in) :: conn_kept
    if (h_state_i /= HS_STATE_BUILDING) return
    h_conn_acc = h_conn_acc + conn_kept
  end subroutine h_store_conn_acc_add

  subroutine h_store_apply_finish(N_st, N_det)
    ! Called by both entries after the apply's work (chunk loop or
    ! single work call).  No-op unless the build apply just finished
    ! (state BUILDING).  Then, in order:
    !   overflow check: total appended > nnz_est -> discard (free
    !       buffers + degree, state 0, log "store_h: overflow")
    !   revisit check (stats on only): total appended vs the
    !       conn-kept total accumulated over the build apply;
    !       mismatch -> discard + log (catches a hook placed on the
    !       wrong side of a skip, or a missing site)
    !   diagonal check: h_diag_count == N_det (the diag site visits
    !       each row exactly once)
    !   compaction (deterministic, serial over the per-thread
    !       buffers): per-row CSR in walk order (see header)
    !   h_state = 2 (READY); tag = (N_det, N_st); mode back to OFF;
    !   log "store_h: built nnz=<n> bytes=<GB> in <t> s"
    integer, intent(in) :: N_st
    integer(size_t), intent(in) :: N_det
    integer :: b, e, c
    integer(size_t) :: r
    integer*8 :: nnz, pos
    double precision :: t

    if (h_state_i /= HS_STATE_BUILDING) return

    if (h_overflow) then
       write(6,'(A)') 'store_h: overflow (appended > nnz_est) - on-the-fly'
       call h_store_discard()
       return
    endif

    if (h_stats_on) then
       if (h_total_appended /= h_conn_acc) then
          write(6,'(A)') 'store_h: revisit mismatch (appended vs conn counter) - on-the-fly'
          write(6,'(2(A,I0))') 'store_h:   appended = ', h_total_appended, &
                                '   conn     = ', h_conn_acc
          call h_store_discard()
          return
       endif
    endif

    if (h_diag_count /= N_det) then
       write(6,'(A,I0,A,I0,A)') 'store_h: diagonal mismatch - on-the-fly (count = ', &
                             h_diag_count, ', N_det = ', N_det, ')'
       call h_store_discard()
       return
    endif

    ! Compaction: row_start from the per-row counts, then one serial
    ! pass over the per-thread buffers in buffer order (a row's
    ! entries live in exactly one buffer, so the per-row order ==
    ! walk order).
    allocate(hsr_row_start(N_det+1))
    hsr_row_start(1) = 1
    do r = 1, N_det
       hsr_row_start(r+1) = hsr_row_start(r) + int(hrowcount(r), 8)
    enddo
    nnz = hsr_row_start(N_det+1) - 1_8
    allocate(hsr_col(nnz), hsr_val(nnz), hsr_sval(nnz))
    allocate(hcursor(N_det))
    hcursor = 0
    do b = 1, size(hbuf)
       if (hbuf(b)%count == 0) cycle
       do e = 1, hbuf(b)%count
          r = hbuf(b)%row(e)
          c = hcursor(r) + 1
          hcursor(r) = c
          pos = hsr_row_start(r) + c - 1_8
          hsr_col(pos) = hbuf(b)%col(e)
          hsr_val(pos) = hbuf(b)%val(e)
          hsr_sval(pos) = hbuf(b)%sval(e)
       enddo
    enddo
    deallocate(hcursor)
    deallocate(hrowcount)

    h_state_i = HS_STATE_READY
    h_tag_ndet = N_det
    h_tag_nst = N_st
    h_mode_i = HS_OFF
    h_hook_record = .false.
    t = omp_get_wtime() - h_t_build
    write(6,'(A)') 'store_h: built'
    write(6,'(2(A,I0))') 'store_h:   nnz    = ', nnz
    write(6,'(2(A,F10.3))') 'store_h:   bytes  = ', &
         dble(bytes_peak)/1.d9, ' GB (peak est)'
    write(6,'(2(A,F8.3))') 'store_h:   time   = ', t, ' s'
    ! The store is now live: applies 2..K of this Davidson call
    ! dispatch to it via branch (b); h_store_davidson_exit frees
    ! it at the end of the call.
  end subroutine h_store_apply_finish

  logical function h_store_is_ready(N_st)
    ! .true. iff the store is built, inside a Davidson call, and the
    ! (N_det, N_st) tag matches.  Consumed by branch (b) at the top
    ! of the per-N_int work entry (u0_hs2_u0.irp.f) and by
    ! h_store_maybe_begin (early return, no rebuild).
    integer, intent(in) :: N_st
    h_store_is_ready = (h_state_i == HS_STATE_READY .and. &
                        h_in_davidson .and. &
                        h_tag_nst == N_st)
  end function h_store_is_ready

  subroutine h_store_add(row, col, val, sval)
    ! Record-mode hook: one off-diagonal element (row -> col) with its
    ! H and S^2 values, appended to the calling thread's buffer in
    ! walk order.  row = the walked determinant, col = the connected
    ! determinant (standard N_det order, NEVER == row -- ASSERT).
    ! Stop appending (and flag) once the total passes nnz_est -- the
    ! values still flow through the walk (recording is a pure side
    ! effect).
    integer(size_t), intent(in) :: row, col
    double precision, intent(in) :: val, sval
    integer :: t, e

    if (h_overflow) return
    if (row == col) then
       write(6,'(A,I0)') 'store_h: ASSERT failed: row == col ', row
       stop 1
    endif
    t = omp_get_thread_num() + 1
    if (hbuf(t)%count >= hbuf(t)%cap) call h_store_buf_grow(t)
    e = hbuf(t)%count + 1
    hbuf(t)%count = e
    hbuf(t)%row(e) = int(row,4)
    hbuf(t)%col(e) = int(col,4)
    hbuf(t)%val(e) = val
    hbuf(t)%sval(e) = sval
    !$OMP ATOMIC
    hrowcount(row) = hrowcount(row) + 1
    !$OMP ATOMIC
    h_total_appended = h_total_appended + 1_8
    if (h_total_appended > nnz_est) h_overflow = .true.
  end subroutine h_store_add

  subroutine h_store_buf_grow(t)
    ! x2 realloc of one per-thread buffer (copy, deallocate, swap).
    integer, intent(in) :: t
    integer :: ncap, c
    integer, allocatable :: nrow(:), ncol(:)
    double precision, allocatable :: nval(:), nsval(:)

    c = hbuf(t)%count
    ncap = 2*hbuf(t)%cap
    allocate(nrow(ncap), ncol(ncap), nval(ncap), nsval(ncap))
    nrow(1:c) = hbuf(t)%row(1:c)
    ncol(1:c) = hbuf(t)%col(1:c)
    nval(1:c) = hbuf(t)%val(1:c)
    nsval(1:c) = hbuf(t)%sval(1:c)
    deallocate(hbuf(t)%row, hbuf(t)%col, hbuf(t)%val, hbuf(t)%sval)
    hbuf(t)%row = nrow
    hbuf(t)%col = ncol
    hbuf(t)%val = nval
    hbuf(t)%sval = nsval
    hbuf(t)%cap = ncap
  end subroutine h_store_buf_grow

  subroutine h_store_deg(row)
    ! Estimate-mode hook: one connection found for row (a sampled row
    ! in the stride-64 pass); atomic degree counter.  The diagonal
    ! site calls it too (the CSR row holds the diagonal element).
    integer(size_t), intent(in) :: row
    !$OMP ATOMIC
    deg(row) = deg(row) + 1
  end subroutine h_store_deg

  subroutine h_store_diag(row, h, s)
    ! Diagonal hook: the diag section visits each row exactly once
    ! (one writer per row for the values; the count is atomic).
    integer(size_t), intent(in) :: row
    double precision, intent(in) :: h, s
    hsr_diag_h(row) = h
    hsr_diag_s2(row) = s
    !$OMP ATOMIC
    h_diag_count = h_diag_count + 1
  end subroutine h_store_diag

  subroutine h_store_apply_work(v_t, s_t, u_t, N_st, sze, istart, iend, ishift, istep)
    ! The stored apply (applies 2..K): row-parallel CSR SpMV over
    ! the built store, columns istart+ishift, +istep ... iend.
    !
    ! Contract, exactly as the walk: the CALLER has zeroed the
    ! v_t/s_t columns this call fills (both entries do, per chunk
    ! for the chunked path); we accumulate in place and write each
    ! column (k_a) from one thread only, so the result is
    ! independent of the thread count and row-to-thread
    ! assignment.
    !
    ! Per (l, k_a) the addition sequence = the CSR row order (==
    ! the walk order, the build records with the skips suppressed)
    ! + the diagonal last; see the NUMERICS note in the header.
    integer, intent(in) :: N_st, ishift, istep
    integer(size_t), intent(in) :: sze, istart, iend
    double precision, intent(in) :: u_t(:,:)
    double precision, intent(out) :: v_t(:,:), s_t(:,:)
    integer :: c, l, n_rows
    integer(size_t) :: k_a
    integer*8 :: kk
    double precision :: t0, t1

    if (h_state_i /= HS_STATE_READY) stop 1

    n_rows = int((iend - (istart+ishift))/istep + 1, 4)
    t0 = omp_get_wtime()
    !$OMP PARALLEL DEFAULT(SHARED) PRIVATE(k_a, kk, c, l)
    !$OMP DO SCHEDULE(dynamic,64)
    do k_a = istart+ishift, iend, istep
      do kk = hsr_row_start(k_a), hsr_row_start(k_a+1)-1
        c = hsr_col(kk)
        do l = 1, N_st
          v_t(l,k_a) = v_t(l,k_a) + hsr_val(kk)*u_t(l,c)
          s_t(l,k_a) = s_t(l,k_a) + hsr_sval(kk)*u_t(l,c)
        enddo
      enddo
      do l = 1, N_st
        v_t(l,k_a) = v_t(l,k_a) + hsr_diag_h(k_a)*u_t(l,k_a)
        s_t(l,k_a) = s_t(l,k_a) + hsr_diag_s2(k_a)*u_t(l,k_a)
      enddo
    enddo
    !$OMP END DO
    !$OMP END PARALLEL
    t1 = omp_get_wtime()
    write(6,'(A,I0,A,F8.3,A)') 'store_h: apply rows = ', n_rows, &
         '  t  = ', t1-t0, ' s'
  end subroutine h_store_apply_work

  subroutine h_store_discard()
    ! Free the build state back to IDLE (overflow / revisit /
    ! diagonal mismatch): the current apply falls back to on-the-fly
    ! and the next Davidson call retries the estimate.
    h_state_i = HS_STATE_IDLE
    h_mode_i = HS_OFF
    h_hook_record = .false.
    call h_store_free_all()
  end subroutine h_store_discard

  subroutine h_store_free_all()
    ! Free every store array + the per-thread buffers (the type's
    ! allocatable components go with the parent).  Idempotent.
    if (allocated(hbuf)) deallocate(hbuf)
    if (allocated(deg)) deallocate(deg)
    if (allocated(hrowcount)) deallocate(hrowcount)
    if (allocated(hcursor)) deallocate(hcursor)
    if (allocated(hsr_row_start)) deallocate(hsr_row_start)
    if (allocated(hsr_col)) deallocate(hsr_col)
    if (allocated(hsr_val)) deallocate(hsr_val)
    if (allocated(hsr_sval)) deallocate(hsr_sval)
    if (allocated(hsr_diag_h)) deallocate(hsr_diag_h)
    if (allocated(hsr_diag_s2)) deallocate(hsr_diag_s2)
    nnz_est = 0_8
    bytes_peak = 0_8
    h_total_appended = 0_8
    h_diag_count = 0
    h_overflow = .false.
    h_conn_acc = 0_8
  end subroutine h_store_free_all

end module h_store_mod
