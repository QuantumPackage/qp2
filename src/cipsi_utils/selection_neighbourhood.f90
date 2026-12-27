! Per-thread neighbourhood cache for the PT2 selection (Task 2b).
!
! select_singles_and_doubles (src/cipsi/selection.irp.f) rebuilds, for
! every (generator g, subset j) fragment, the O(N_det) "preinteresting"
! / "prefullinteresting" 0-4-excitation prefilter lists (the pipeline
! selection.irp.f:225-335: excitation-degree passes, isort, popcnt
! filter).  Within one PT2 pass the WF is fixed, so those lists are a
! pure function of g: the pt2_F(g) fragments of one generator all
! rebuild the same bits.  pt2_F (pt2_stoch_routines): the leading
! (largest-norm) generators get pt2_n_tasks_max*pt2_min_parallel_tasks,
! a middle band pt2_min_parallel_tasks, the rest 1 — so the leading
! generators rebuild the neighbourhood many times per PT2 pass.
! This module caches the two lists in a per-thread FIFO ring of
! NH_N_SLOTS slots keyed by (g, N_det); the tag is self-invalidating,
! because the WF only grows between passes, so a tag mismatch means a
! stale neighbourhood -> miss -> rebuild.  No explicit invalidation is
! needed for correctness; nh_phase_begin/nh_phase_end at phase
! entry/exit are for fresh counters and RSS.
!
! Concurrency: the PT2 passes run SCHEDULE(DYNAMIC,1) over the flat
! (position, subset) task array, so a thread revisits the same
! generator run every ~T tasks (run length pt2_F(g), T = thread
! count); a per-thread ring therefore hits on every fragment except
! the first per thread per run.  Per-thread (not shared) storage means
! zero cross-thread machinery: no CRITICAL, no polling, no atomics.
! Each thread touches only ring(thread, :); the counters are
! per-thread arrays summed serially in nh_phase_end.  The only shared
! scalar writes happen in nh_phase_begin / nh_phase_end, both called
! serially at phase entry/exit.
!
! The module is inert unless nh_phase_begin is called with the
! neighbourhood_cache keyword on: nh_lookup then returns .false. at
! the cost of one branch per fragment, and nh_store/nh_fill are no-ops
! (nh_fill is only called after a hit, which cannot happen then).
!
! Placement: src/cipsi_utils/ (not src/cipsi/) because both
! src/cipsi (selection.irp.f) and src/cipsi_utils (pt2_omp /
! selection_omp) use it, and cipsi_utils must not depend on cipsi
! (the NEED direction is cipsi -> cipsi_utils; precedent:
! selection_types.f90).

module selection_neighbourhood_mod
  use omp_lib
  implicit none
  private

  ! The size_t kind WITHOUT `use sizet`: the merged tree's ninja
  ! manifest carries no module-dep edges for plain .f90 files (only
  ! the IRPF90-generated ones), so a use of the in-tree sizet module
  ! races its .mod in incremental builds (cisd, 2026-12-01).  Kind 8
  ! is the tree-wide invariant (src/utils/sizet.f90: x86-64/arm64 on
  ! every supported compiler).
  integer, parameter :: size_t = 8

  integer, parameter, public :: NH_N_SLOTS    = 4
  integer, parameter, public :: NH_MAX_THREADS = 64
  ! Cap on the stored list length (per list, per slot).  Must reach
  ! the benzene scale: the high-pt2_F generators (leading norm quartile,
  ! the ones that rebuild pt2_F(g) ~ 150 times at 1.5M dets) are the
  ! reference-like ones, whose preinteresting lists are a large
  ! fraction of N_det (~1e6+).  A 2e5 cap would skip exactly those
  ! and nullify the cache where it matters.  Worst-case memory:
  ! NH_N_SLOTS x NH_MAX_THREADS x 2 lists x 2e6 x 4 B = 4 GB
  ! (2 GB at the 32-thread benzene runs); realistic occupancy is far
  ! lower, and everything is freed at phase end.
  integer, parameter, public :: NH_MAX_ENTRIES = 2000000  ! per list, per slot

  type, public :: nh_slot_t
     integer(size_t)    :: tag_gen  = -1_8
     integer(size_t)    :: tag_ndet = -1_8
     integer(size_t), allocatable :: li(:)     ! cached preinteresting (0:n)
     integer(size_t), allocatable :: lfull(:)  ! cached prefullinteresting (0:n)
  end type nh_slot_t

  public :: nh_phase_begin
  public :: nh_phase_end
  public :: nh_lookup
  public :: nh_fill
  public :: nh_store

  type(nh_slot_t), save :: ring(NH_MAX_THREADS, NH_N_SLOTS)
  integer, save :: ring_cursor(NH_MAX_THREADS) = 0
  logical, save :: nh_enabled = .false.
  logical, save :: nh_big_logged = .false.

  ! Per-thread counters (see the concurrency note above).
  integer, save :: nh_hits_t(NH_MAX_THREADS) = 0
  integer, save :: nh_miss_t(NH_MAX_THREADS) = 0
  integer, save :: nh_skip_t(NH_MAX_THREADS) = 0

contains

  ! The pt2_omp idiom (pt2_omp.irp.f: pt2_omp_task clamps the -1
  ! returned by omp_get_thread_num() outside a parallel region to 0,
  ! so the serial warm-up uses slot 1): thread number 1..NH_MAX.
  integer function nh_thread()
     nh_thread = max(omp_get_thread_num(), 0) + 1
  end function nh_thread

  subroutine nh_phase_begin(nthreads, kw)
    ! Serial, at PT2 phase entry (pt2_stochastic before the state
    ! loop; omp_selection after the worker allocation).  nthreads is
    ! the team-size upper bound of this phase (nthreads_pt2 /
    ! nproc_target); the ring is disabled when it exceeds the static
    ! NH_MAX_THREADS (logged once).
    integer, intent(in) :: nthreads
    logical, intent(in) :: kw
    integer :: t, s
    nh_enabled = kw .and. (nthreads <= NH_MAX_THREADS)
    if (kw .and. nthreads > NH_MAX_THREADS) then
       write(6,'(A,I0,A)') &
            'neighbourhood_cache: disabled, nthreads = ', nthreads, &
            ' > NH_MAX_THREADS'
    endif
    do t = 1, NH_MAX_THREADS
       ring_cursor(t) = 0
       nh_hits_t(t) = 0
       nh_miss_t(t) = 0
       nh_skip_t(t) = 0
       do s = 1, NH_N_SLOTS
          if (allocated(ring(t,s)%li)) deallocate(ring(t,s)%li)
          if (allocated(ring(t,s)%lfull)) deallocate(ring(t,s)%lfull)
          ring(t,s)%tag_gen = -1_8
          ring(t,s)%tag_ndet = -1_8
       enddo
    enddo
    nh_big_logged = .false.
  end subroutine nh_phase_begin

  subroutine nh_phase_end()
    ! Serial, at PT2 phase exit: one summary line, then free all slot
    ! lists (plan 4c: the cache must not outlive the phase) and clear
    ! the tags.
    integer :: t, s, hits, misses, skips
    hits = 0
    misses = 0
    skips = 0
    do t = 1, NH_MAX_THREADS
       hits   = hits   + nh_hits_t(t)
       misses = misses + nh_miss_t(t)
       skips  = skips  + nh_skip_t(t)
    enddo
    if (nh_enabled) then
       write(6,'(A,I0,A,I0,A,I0)') &
            'neighbourhood_cache: hits=', hits, &
            ' misses=', misses, ' skipped_too_big=', skips
    endif
    do t = 1, NH_MAX_THREADS
       do s = 1, NH_N_SLOTS
          if (allocated(ring(t,s)%li)) deallocate(ring(t,s)%li)
          if (allocated(ring(t,s)%lfull)) deallocate(ring(t,s)%lfull)
          ring(t,s)%tag_gen = -1_8
          ring(t,s)%tag_ndet = -1_8
       enddo
    enddo
    nh_enabled = .false.
  end subroutine nh_phase_end

  logical function nh_lookup(i_generator, N_det, npre, nprefull)
    ! Thread-private ring scan.  Returns .true. iff this thread holds
    ! a slot tagged (i_generator, N_det); npre/nprefull are the
    ! cached entry counts (the lists are stored as (0:n)).  A miss
    ! never evicts: eviction happens only in nh_store, so a
    ! hit-miss-hit interleaving within one run survives.
    integer(size_t), intent(in)  :: i_generator
    integer(size_t), intent(in)  :: N_det
    integer, intent(out) :: npre, nprefull
    integer :: t, s
    t = nh_thread()
    npre = 0
    nprefull = 0
    nh_lookup = .false.
    if (.not. nh_enabled) then
       nh_miss_t(t) = nh_miss_t(t) + 1
       return
    endif
    do s = 1, NH_N_SLOTS
       if (ring(t,s)%tag_gen == i_generator .and. &
           ring(t,s)%tag_ndet == int(N_det, 8)) then
          npre = size(ring(t,s)%li) - 1
          nprefull = size(ring(t,s)%lfull) - 1
          nh_lookup = .true.
          return
       endif
    enddo
    nh_miss_t(t) = nh_miss_t(t) + 1
  end function nh_lookup

  subroutine nh_fill(i_generator, N_det, npre, nprefull, pre, prefull)
    ! Called only when nh_lookup just returned .true. for this thread
    ! with the tag (i_generator, N_det).  Allocates the two intent(out)
    ! lists at the cached sizes and copies from the slot.  The slot is
    ! matched by TAG (two generators could in principle have equal
    ! list sizes, so sizes are not a valid match key).
    integer(size_t), intent(in)  :: i_generator
    integer(size_t), intent(in)  :: N_det
    integer, intent(in)  :: npre, nprefull
    integer(size_t), allocatable, intent(out) :: pre(:), prefull(:)
    integer :: t, s
    logical :: found
    t = nh_thread()
    s = NH_N_SLOTS + 1
    found = .false.
    do s = 1, NH_N_SLOTS
       if (ring(t,s)%tag_gen == i_generator .and. &
           ring(t,s)%tag_ndet == int(N_det, 8)) then
          found = .true.
          exit
       endif
    enddo
    if (.not. found) then
      print *, 'nh_fill: tag not found (lookup/fill race?)'
      stop -1
    endif
    allocate(pre(0:npre))
    allocate(prefull(0:nprefull))
    pre(0:npre) = ring(t,s)%li(0:npre)
    prefull(0:nprefull) = ring(t,s)%lfull(0:nprefull)
    nh_hits_t(t) = nh_hits_t(t) + 1
  end subroutine nh_fill

  subroutine nh_store(i_generator, N_det, pre, prefull)
    ! Miss path, after the build: write the two lists (counts
    ! pre(0)/prefull(0)) into the thread's FIFO slot, evicting the
    ! oldest.  Lists longer than NH_MAX_ENTRIES are not stored
    ! (skipped, logged once per phase).
    integer(size_t), intent(in) :: i_generator
    integer(size_t), intent(in) :: N_det
    integer(size_t), intent(in) :: pre(0:*), prefull(0:*)
    integer :: t, s, npre, nprefull
    if (.not. nh_enabled) return
    t = nh_thread()
    npre = int(pre(0),4)
    nprefull = int(prefull(0),4)
    if (npre > NH_MAX_ENTRIES .or. nprefull > NH_MAX_ENTRIES) then
       nh_skip_t(t) = nh_skip_t(t) + 1
       if (.not. nh_big_logged) then
          write(6,'(A,I0,A,I0,A,I0,A)') &
               'neighbourhood_cache: not storing generator ', i_generator, &
               ' (preinteresting ', npre, ' / prefull ', nprefull, &
               ' entries > NH_MAX_ENTRIES)'
          nh_big_logged = .true.
       endif
       return
    endif
    s = mod(ring_cursor(t), NH_N_SLOTS) + 1
    ring_cursor(t) = ring_cursor(t) + 1
    if (allocated(ring(t,s)%li)) deallocate(ring(t,s)%li)
    if (allocated(ring(t,s)%lfull)) deallocate(ring(t,s)%lfull)
    allocate(ring(t,s)%li(0:npre))
    allocate(ring(t,s)%lfull(0:nprefull))
    ring(t,s)%li(0:npre) = pre(0:npre)
    ring(t,s)%lfull(0:nprefull) = prefull(0:nprefull)
    ring(t,s)%tag_gen = i_generator
    ring(t,s)%tag_ndet = int(N_det, 8)
  end subroutine nh_store

end module selection_neighbourhood_mod
