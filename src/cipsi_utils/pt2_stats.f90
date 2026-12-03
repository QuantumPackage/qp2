! PT2 merge-serialization statistics (Task 3, part 1).
!
! The only synchronization in the in-process OpenMP PT2/selection pass
! is the per-task merge of a worker's local selection buffer into the
! shared heap, under a named CRITICAL (pt2_omp_merge in
! pt2_omp.irp.f, omp_selection_merge in selection_omp.irp.f).  With
! QP_PT2_STATS=1 this module accumulates, per OpenMP thread, the wall
! time spent inside those CRITICAL blocks (t_crit), the number of
! merges (n_merge) and the largest post-merge shared-buffer size
! (b_cur_max).  At the end of each walk — stochastic path: one report
! per state; deterministic path: one per selection — the per-thread
! arrays are folded serially and one line is printed:
!
!   PT2STATS[stoch state=<i>]: t_critical=<s> s (<pct>% of phase)
!     n_merge=<n>  max_b_cur=<n> (cap <n>)  nthreads=<t>
!
! The counters are pure side effects: they add no arithmetic to the
! selection path and never modify a selection buffer, so a run with
! QP_PT2_STATS=1 must be bit-identical to a run with it unset
! (gated on the G0 anchor).  The module is inert (one early return)
! when the env var is unset.
module pt2_stats_mod
  implicit none
  private

  public :: pt2_stats_init
  public :: pt2_stats_count
  public :: pt2_stats_report

  ! 256 covers the machine (32 threads) with margin.  Each thread
  ! writes only its own slot (it = max(omp_get_thread_num(),0)+1, the
  ! same idiom as the b_workers indexing in the instrumented files);
  ! no atomics needed, the fold is serial at the end of the walk.
  integer, parameter, private :: PT2_STATS_MAX_THREADS = 256

  logical, save :: on = .false.
  logical, save :: armed = .false.
  integer(8), save :: n_merge(1:PT2_STATS_MAX_THREADS) = 0_8
  double precision, save :: t_crit(1:PT2_STATS_MAX_THREADS) = 0.d0
  integer(8), save :: b_cur_max(1:PT2_STATS_MAX_THREADS) = 0_8

contains

  !-------------------------------------------------------------------
  ! Read the env var once (any entry point may be the first).  Called
  ! at the top of pt2_stochastic (stochastic path) and of
  ! omp_selection (deterministic path); the two never overlap in one
  ! process and the latch makes repeat calls a no-op.
  !-------------------------------------------------------------------
  subroutine pt2_stats_init()
    character(len=16) :: env
    if (armed) return
    call get_environment_variable('QP_PT2_STATS', env)
    if (trim(env) == '1') on = .true.
    armed = .true.
  end subroutine pt2_stats_init

  !-------------------------------------------------------------------
  ! One merge counted.  it = the worker slot index (1-based, as in
  ! the b_workers indexing); dt = wall time spent inside the CRITICAL
  ! block; bcur = the shared buffer's cur AFTER the merge.
  !-------------------------------------------------------------------
  subroutine pt2_stats_count(it, dt, bcur)
    integer, intent(in) :: it
    double precision, intent(in) :: dt
    integer(8), intent(in) :: bcur
    if (.not. on) return
    if (it < 1 .or. it > PT2_STATS_MAX_THREADS) return
    n_merge(it) = n_merge(it) + 1_8
    t_crit(it) = t_crit(it) + dt
    if (bcur > b_cur_max(it)) b_cur_max(it) = bcur
  end subroutine pt2_stats_count

  !-------------------------------------------------------------------
  ! Serial fold + one report line + reset.  Called at the end of a
  ! PT2 walk, outside any parallel region: stochastic path, once per
  ! state (istate = the state index); deterministic path, once per
  ! selection (istate = 1, all states are selected in one call).
  ! nthreads = the team size (nproc_target); cap = size(b % val),
  ! the shared buffer's array capacity (2 x keep-N).
  !-------------------------------------------------------------------
  subroutine pt2_stats_report(path, istate, t_phase, nthreads, cap)
    character(len=*), intent(in) :: path
    integer, intent(in) :: istate, nthreads, cap
    double precision, intent(in) :: t_phase
    integer(8) :: n_merge_tot
    double precision :: tcrit, pct
    integer :: k
    integer(8) :: bmax
    if (.not. on) return
    n_merge_tot = 0_8
    tcrit = 0.d0
    bmax = 0_8
    do k = 1, min(nthreads, PT2_STATS_MAX_THREADS)
      n_merge_tot = n_merge_tot + n_merge(k)
      tcrit = tcrit + t_crit(k)
      if (b_cur_max(k) > bmax) bmax = b_cur_max(k)
    end do
    if (t_phase > 0.d0) then
      pct = 100.d0 * tcrit / t_phase
    else
      pct = 0.d0
    endif
    write(6,'(A,A,I6,A,F9.3,A,F6.1,A,I13,A,I9,A,I9,A,I4)') &
         'PT2STATS[', path, istate, ']: t_critical=', tcrit, &
         ' s (', pct, '% of phase)  n_merge=', n_merge_tot, &
         '  max_b_cur=', bmax, ' (cap ', cap, ')  nthreads=', nthreads
    ! Reset: each walk is a fresh parallel region, and the per-thread
    ! slots are private to their thread, so a plain serial reset here
    ! (outside the region) is race-free.
    do k = 1, PT2_STATS_MAX_THREADS
      n_merge(k) = 0_8
      t_crit(k) = 0.d0
      b_cur_max(k) = 0_8
    end do
  end subroutine pt2_stats_report

end module pt2_stats_mod
