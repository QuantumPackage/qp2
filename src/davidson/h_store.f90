! -*- mode: f90 -*-
! Task 1 (cipsi-brief): stored sparse H for the Cholesky Davidson.
! Spec: ~/OpenCode/tmp/qp3-cipsi-brief-TASK1-SPEC.md.
!
! STEP 3 state of this file: everything from step 2 is live, plus
! the stored apply: h_store_apply_work is a real row-parallel CSR
! SpMV, consumed by branch (b) at the top of the per-N_int work
! entry in u0_hs2_u0.irp.f.  The branch is in the single work entry
! that every apply calls, whatever N_int is: the 114-MO benzene
! production run has N_int = 2 and does build and replay the store.
! (An earlier note here claimed the branch was N_int >= 5 and that
! work_1..work_4 had none; that was wrong.)  The first apply of
! a Davidson call (N_det > n_det_max_full) is the BUILD apply (the
! walk records); applies 2..K replay the store; the store is freed
! + malloc_trim at the end of the call.
!
! R5 (2026-12-16): both integral representations build and replay.  The
! map (four-index) body of u0_hs2_u0.irp.f carries the same six hooks and
! the same u_is_sparse skip suppression as the Cholesky body, and the
! header records which representation wrote the file (hdr(17)): the two
! walks produce different connection sets for the same determinants, so a
! table written by one is refused by the other, never replayed into it.
!
! R5 single pass (2026-12-17): the map body visits each determinant
! ONCE and produces its complete row there (the alpha/beta block, which
! used to be a pass of its own, is the first section of the same body),
! so the row guard in h_store_add below is unreachable in map mode by
! construction, and the build no longer stops.
!
! Cholesky gather (2026-12-17, step 006/008): the Cholesky body cannot be
! inverted the same way -- its row loop is nested inside the MO-slab loop,
! so a row's connections are spread over ~15 slab passes -- so the build
! apply is not the walk at all: it is a row-complete GATHER
! (H_S2_u_0_nstates_openmp_work_$N_int_gather in u0_hs2_u0.irp.f) that
! enumerates row r's own connections -- the pairs a triangular walk skips
! included -- evaluates each element once with the row-batched
! i_H_j_double_alpha_beta_s2 / i_h_j_*_spin elements, accumulates v_t/s_t
! exactly as the walk does, and hands the finished row to the writer.
! Rows are visited over whole BLK_ROWS-row blocks, block-parallel, in
! determinant order inside a block, so each thread owns one open block at
! a time and the window needs f_win = threads blocks, not a few thousand.
! Cost: ~2 walk applies per build at 1 thread (the same-spin families pay
! a ddot per element instead of a slab read), paid ONCE per determinant
! space; every replay after it is unaffected.  Consequence: the diagonal
! hook that closes a map-mode row is not involved -- the gather emits each
! row's entries through h_store_add and its diagonal through h_store_diag
! inside ONE visit, so the "row changed before its diagonal" guard stays a
! map-mode guard and must never be reached from the gather (reaching it
! would mean a row's entries had been interleaved).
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
!     in the dense case the difference is NOT zero: the writer sorts
!     each row by column (h_store_sort_row, needed by Elias-Fano),
!     so the replay sums a row in ascending column order while the
!     walk sums it in connection-family order.  The dense-u
!     difference is therefore SHA random-start reassociation AND
!     this summation reordering; measured 1.1e-13 to 1.9e-13 Ha on
!     the water fixture (README, Measured effect).  Bit-identity is
!     not claimed;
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
! Determinism: the streaming writer sorts each row by column
! (h_store_sort_row, required by the Elias-Fano encoding), and each row
! is processed by exactly one thread, so its entries live in exactly one
! buffer.  In map mode one visit of a determinant produces its whole row
! (R5 single pass) and the diagonal hook that ends the visit flushes it,
! so the streaming writer's per-thread buffer never holds two rows.  The
! stored apply therefore sums each row in ascending column order with the
! diagonal last, whereas the walk sums in connection-family order (ab
! block, alpha singles, alpha doubles, beta singles, beta doubles,
! diagonal); the measured difference against the walk is 1.1e-13 to
! 1.9e-13 Ha on the water fixture (README, Measured effect), which is the
! tree's random-start reassociation plus this summation reordering --
! bit-identity is not claimed.  The walk's umax < 1.d-20 skips are
! suppressed during the build (see the NUMERICS note above), so the bound
! in the sparse-u case is ~1e-15, not ~1e-17 per skipped block as the
! spec stated.

module h_store_mod
  use omp_lib
  use iso_c_binding, only: c_int, c_int8_t, c_int32_t, c_int64_t, c_size_t, &
       c_ptr, c_null_ptr, c_char, c_null_char, c_f_pointer, c_associated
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
    function c_open3(path, flags, mode) bind(C, name="open") result(fd)
      import :: c_char, c_int
      character(kind=c_char), intent(in) :: path(*)
      integer(c_int), value :: flags, mode
      integer(c_int) :: fd
    end function c_open3
    function c_open_direct(path, flags) bind(C, name="qp_open_direct") result(fd)
      import :: c_char, c_int
      character(kind=c_char), intent(in) :: path(*)
      integer(c_int), value :: flags
      integer(c_int) :: fd
    end function c_open_direct
    function c_generation() bind(C, name="qp_generation") result(gen)
      import :: c_int64_t
      integer(c_int64_t) :: gen
    end function c_generation
    function c_fd_generation(fd) bind(C, name="qp_fd_generation") result(gen)
      import :: c_int, c_int64_t
      integer(c_int), value :: fd
      integer(c_int64_t) :: gen
    end function c_fd_generation
    function c_same_file(a, b) bind(C, name="qp_same_file") result(same)
      import :: c_int
      integer(c_int), value :: a, b
      integer(c_int) :: same
    end function c_same_file
    function c_close(fd) bind(C, name="close") result(rc)
      import :: c_int
      integer(c_int), value :: fd
      integer(c_int) :: rc
    end function c_close
    function c_pread(fd, buf, n, off) bind(C, name="pread") result(nread)
      import :: c_int, c_size_t, c_int8_t, c_int64_t
      integer(c_int), value :: fd
      integer(c_int8_t), intent(out) :: buf(*)
      integer(c_size_t), value :: n
      integer(c_int64_t), value :: off
      integer(c_int64_t) :: nread
    end function c_pread
    function c_lseek(fd, off, whence) bind(C, name="lseek") result(pos)
      import :: c_int, c_int64_t
      integer(c_int), value :: fd
      integer(c_int64_t), value :: off
      integer(c_int), value :: whence
      integer(c_int64_t) :: pos
    end function c_lseek
    function c_posix_memalign(memptr, align, sz) bind(C, name="posix_memalign") result(rc)
      import :: c_ptr, c_size_t, c_int
      type(c_ptr), intent(out) :: memptr
      integer(c_size_t), value :: align, sz
      integer(c_int) :: rc
    end function c_posix_memalign
    subroutine c_free(ptr) bind(C, name="free")
      import :: c_ptr
      type(c_ptr), value :: ptr
    end subroutine c_free
    function c_mmap(addr, len, prot, flags, fd, off) bind(C, name="mmap") result(p)
      import :: c_ptr, c_size_t, c_int, c_int64_t
      type(c_ptr), value :: addr
      integer(c_size_t), value :: len
      integer(c_int), value :: prot, flags, fd
      integer(c_int64_t), value :: off
      type(c_ptr) :: p
    end function c_mmap
    function c_munmap(addr, len) bind(C, name="munmap") result(rc)
      import :: c_ptr, c_size_t, c_int
      type(c_ptr), value :: addr
      integer(c_size_t), value :: len
      integer(c_int) :: rc
    end function c_munmap
    function c_unlink(path) bind(C, name="unlink") result(rc)
      import :: c_char, c_int
      character(kind=c_char), intent(in) :: path(*)
      integer(c_int) :: rc
    end function c_unlink
    function c_rename(oldpath, newpath) bind(C, name="rename") result(rc)
      import :: c_char, c_int
      character(kind=c_char), intent(in) :: oldpath(*)
      character(kind=c_char), intent(in) :: newpath(*)
      integer(c_int) :: rc
    end function c_rename
    function c_mkdir(path, mode) bind(C, name="mkdir") result(rc)
      import :: c_char, c_int
      character(kind=c_char), intent(in) :: path(*)
      integer(c_int), value :: mode
      integer(c_int) :: rc
    end function c_mkdir
    function c_rmdir(path) bind(C, name="rmdir") result(rc)
      import :: c_char, c_int
      character(kind=c_char), intent(in) :: path(*)
      integer(c_int) :: rc
    end function c_rmdir
    function c_errno() bind(C, name="qp_errno") result(rc)
      import :: c_int
      integer(c_int) :: rc
    end function c_errno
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

  ! Format R version 5, its IO tiers and its blocked layout.
  ! Version 3 added header slot 17 (the integral representation that
  ! wrote the table); version 4 adds slot 18 (the determinant-set
  ! fingerprint); version 5 adds slot 19 (the writer generation used to
  ! reject pathname generation mixing on every reopen).
  integer, parameter :: FMT_VERSION = 5
  integer, parameter :: HS_REPR_CHOLESKY = 1
  integer, parameter :: HS_REPR_MAP = 2
  integer, parameter :: HDR_I64 = 32
  integer, parameter :: PATH_LEN = 4096
  integer, parameter :: IO_BUF = 0, IO_MMAP = 1, IO_DIRECT = 2
  integer, parameter :: HS_SRC_CSR = 0, HS_SRC_BUF = 1
  integer, parameter :: HS_SRC_MMAP = 2, HS_SRC_DIRECT = 3
  integer(c_int), parameter :: O_RDONLY = 0
  integer(c_int), parameter :: ENOENT = 2             ! POSIX/Linux errno
  integer(c_int), parameter :: EEXIST = 17
  integer(c_int), parameter :: PROT_READ = 1, MAP_PRIVATE = 2
  integer*8, parameter :: SECTION_ALIGN = 65536_8
  integer*8, parameter :: DIRECT_ALIGN = 4096_8
  integer, parameter :: BLK_ROWS = 4096      ! rows per block
  integer, parameter :: BLK_REC = 8          ! int64 per block-table record
  integer, parameter :: WIN_DEF = 32         ! reorder window, in blocks
  ! R3: the row index stays 32-bit, deliberately, and is refused above.
  integer*8, parameter :: N_DET_INDEX_MAX = 2147483647_8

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
  integer(size_t), save :: h_tag_ndet = -1_8
  integer, save :: h_tag_nst = -1
  integer*8, save :: h_det_fp = 0_8            ! determinant-set fingerprint
  logical, save :: h_det_fp_set = .false.      ! fingerprint computed this call
  integer*8, save :: h_generation = 0_8        ! current writer generation
  integer*8, save :: f_generation = 0_8        ! validated file generation
  integer*8, save :: h_mem_budget_bytes = 0_8  ! current memory budget
  integer, save :: h_replay_threads = 1        ! Davidson replay team size
  logical, save :: h_tier_fail = .false.       ! replay tier attach failed
  logical, save :: h_writer_fail = .false.     ! mkdir/rename failed
  logical, save :: h_writer_disabled = .false. ! no further writes this call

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

  ! --- Format R version 2: one block of the reorder window ---
  type :: h_wblk
     integer :: b = 0            ! block index open in this slot (0 = free)
     integer*8 :: nb = 0_8       ! rows in the block
     integer*8 :: ndone = 0_8    ! rows already received
     integer*8 :: r0 = 0_8       ! first row of the block
     integer*8 :: last_rl = 0_8  ! last row index received in the block
     integer*8 :: ncols = 0_8, nvals = 0_8, ns2 = 0_8
     integer(c_int8_t), allocatable :: cols(:)
     double precision, allocatable :: vals(:), s2v(:)
     integer(c_int32_t), allocatable :: s2c(:)
     integer*8, allocatable :: roff(:), rlen(:)
     integer(c_int32_t), allocatable :: deg(:), s2n(:)
     integer(c_int8_t), allocatable :: Lrow(:)
     double precision, allocatable :: dh(:), ds(:)
  end type h_wblk

  ! --- Format R disk tier state (version 2, blocked layout) ---
  logical, save :: h_cfg_read = .false.
  character(len=PATH_LEN), save :: h_file_path = ''
  integer, save :: h_io_req = IO_BUF
  character(len=8), save :: h_io_name = 'buf'
  integer, save :: h_src_kind = HS_SRC_CSR
  logical, save :: h_stream = .false.        ! streaming writer armed
  logical, save :: h_auto = .false.          ! store_h_file was empty
  logical, save :: h_replay_allowed = .false. ! current call may replay its file
  logical, save :: h_attempt_published = .false. ! current attempt published
  character(len=PATH_LEN), save :: h_part_path = ''
  logical, save :: h_part_active = .false.  ! current attempt owns a part path
  character(len=PATH_LEN), save :: h_part_base = ''
  character(len=PATH_LEN), save :: h_scratch_dir = ''
  integer, save :: f_win = WIN_DEF           ! reorder window, in blocks
  logical, save :: h_win_env = .false.       ! QP_STORE_H_WINDOW was set
  integer*8, save :: h_tag_nint = 0_8
  integer, save :: f_repr = HS_REPR_CHOLESKY   ! representation of this table
  ! file-wide quantities (header)
  integer*8, save :: f_ndet = 0_8, f_nnz = 0_8, f_s2_nnz = 0_8
  integer*8, save :: f_total_bytes = 0_8, f_nblocks = 0_8
  integer*8, save :: f_blk_rows = 0_8, f_off_btab = 0_8, f_len_btab = 0_8
  integer*8, save :: f_max_blk = 0_8, f_max_c = 0_8, f_max_v = 0_8
  integer*8, save :: f_max_s2 = 0_8
  integer, save :: f_nint = 0, f_nst = 0
  integer*8, allocatable, save :: f_tab(:)        ! BLK_REC * nblocks
  integer*8, allocatable, save :: f_voff(:), f_soff(:)  ! block-local prefixes
  ! writer
  integer, save :: w_unit = -1
  logical, save :: w_unit_open = .false.
  integer*8, save :: w_cur_off = 0_8, w_nnz = 0_8, w_rows = 0_8, w_s2 = 0_8
  integer*8, save :: w_max_blk = 0_8, w_max_c = 0_8, w_max_v = 0_8
  integer*8, save :: w_max_s2 = 0_8
  ! High-water mark of the bytes the writer actually holds in its open
  ! blocks (the reorder window), sampled once per row: it is a function of
  ! the open blocks and of the block payload, never of nnz.
  integer*8, save :: w_hwm = 0_8
  type(h_wblk), allocatable, save :: wblk(:)
  ! reader: mapping, descriptors, aligned tier buffers
  type(c_ptr), save :: f_map = c_null_ptr
  integer*8, save :: f_map_len = 0_8
  integer(c_int), save :: f_fd = -1
  type(c_ptr), save :: p_rs = c_null_ptr, p_rl = c_null_ptr, p_deg = c_null_ptr
  type(c_ptr), save :: p_L = c_null_ptr, p_dh = c_null_ptr, p_ds = c_null_ptr
  type(c_ptr), save :: p_s2n = c_null_ptr, p_cols = c_null_ptr
  type(c_ptr), save :: p_vals = c_null_ptr, p_s2c = c_null_ptr
  type(c_ptr), save :: p_s2v = c_null_ptr
  integer*8, save :: h_apply_bytes = 0_8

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
  public :: h_store_set_det_fingerprint
  public :: h_store_det_fingerprint
  public :: h_store_fingerprint_needed
  public :: h_store_maybe_begin
  public :: h_store_conn_acc_add
  public :: h_store_apply_finish
  public :: h_store_is_ready
  public :: h_store_gather_armed
  public :: h_store_add
  public :: h_store_deg
  public :: h_store_diag
  public :: h_store_apply_work
  public :: h_store_apply_abort
  public :: BLK_ROWS

contains

  integer function h_mode()
    ! Current hook mode of the store.  HS_OFF outside estimate/build,
    ! HS_ESTIMATE during the stride-64 estimate work call, HS_RECORD
    ! during the build apply.  Kept for the step-3 dispatch; the hook
    ! sites use the public logicals (see header).
    h_mode = h_mode_i
  end function h_mode

  subroutine h_store_set_det_fingerprint(fp)
    ! Record the determinant-set fingerprint computed by the IRPF90 entry
    ! that owns psi_det and mo_num (h_store cannot reference them).  The
    ! writer stores it in hdr(18); h_store_load_formatr compares it.
    integer*8, intent(in) :: fp
    h_det_fp = fp
    h_det_fp_set = .true.
  end subroutine h_store_set_det_fingerprint

  logical function h_store_fingerprint_needed(N_det, n_det_max_full)
    ! Whether the IRPF90 caller must compute the determinant fingerprint
    ! before h_store_maybe_begin.  It is once per eligible Davidson call,
    ! not once per apply, and never on the disabled/outside-Davidson path.
    integer, intent(in) :: n_det_max_full
    integer(size_t), intent(in) :: N_det
    h_store_fingerprint_needed = h_kw_on .and. h_in_davidson .and. &
         .not. h_det_fp_set .and. .not. h_tier_fail .and. &
         .not. h_store_writer_disabled() .and. &
         N_det > int(n_det_max_full, size_t)
  end function h_store_fingerprint_needed

  integer*8 function h_store_det_fingerprint(keys, nint, ndet, mo_num)
    ! 64-bit FNV-1a (offset basis 0xcbf29ce484222325, prime
    ! 0x100000001b3) over mo_num, then over the raw bytes of
    ! keys(1:nint, 1:2, 1:ndet) in memory order.  Pure, no I/O: the
    ! fingerprint identifies the determinant set and the MO count, not
    ! the MO coefficients (an orbital rotation at fixed determinants is
    ! not detected -- the caller documents that).  The integer*8
    ! arithmetic wraps modulo 2^64 by design.
    integer*8, intent(in) :: keys(*)
    integer*8, intent(in) :: nint, ndet
    integer, intent(in) :: mo_num
    integer*8, parameter :: FNV_OFFSET = -3750763034362895579_8
    integer*8, parameter :: FNV_PRIME = 1099511628211_8
    integer*8 :: h, w, nwords, i
    integer :: b, k

    h = FNV_OFFSET
    w = int(mo_num, 8)
    do b = 0, 7
       k = int(iand(ishft(w, -8*b), 255_8))
       h = ieor(h, int(k, 8))
       h = h * FNV_PRIME
    enddo
    nwords = nint * 2_8 * ndet
    do i = 1, nwords
       w = keys(i)
       do b = 0, 7
          k = int(iand(ishft(w, -8*b), 255_8))
          h = ieor(h, int(k, 8))
          h = h * FNV_PRIME
       enddo
    enddo
    h_store_det_fingerprint = h
  end function h_store_det_fingerprint

  subroutine h_store_davidson_enter(store_h, stats_on, file_kw, io_kw, ezfio_dir)
    ! Driver (davidson_diag_hjj_sjj): at the start of the Davidson
    ! call, after its PROVIDE block.  stats_on is passed in by the
    ! driver (which may `use davidson_apply_stats_mod`) because h_store
    ! is a plain .f90 file and must not `use` in-tree modules (the
    ! build generator emits no module-dep edges for plain .f90).
    ! file_kw and io_kw are the EZFIO keywords of the driver
    ! (store_h_file, store_h_io) and ezfio_dir its ezfio_filename, passed
    ! in for the same reason.  Default artefacts live under
    ! <ezfio_dir>/work/; an explicit store_h_file is used verbatim.
    logical, intent(in) :: store_h, stats_on
    character(len=*), intent(in) :: file_kw, ezfio_dir
    integer, intent(in) :: io_kw
    call h_store_read_config(file_kw, io_kw, ezfio_dir)
    if (h_state_i /= HS_STATE_IDLE) then
       ! Defensive: the previous exit was missed (should not happen --
       ! the driver has a single exit point).  Clean its artifacts first.
       call h_store_cleanup_abort()
       call h_store_free_all()
    endif
    h_kw_on = store_h
    h_stats_on = stats_on
    h_in_davidson = .true.
    h_hook_record = .false.
    h_hook_estimate = .false.
    h_reject_live = .false.   ! new call: the gate re-evaluates
    h_det_fp = 0_8
    h_det_fp_set = .false.
    h_generation = 0_8
    h_replay_allowed = .false.
    h_attempt_published = .false.
    h_part_active = .false.
    h_tier_fail = .false.
    call h_store_set_writer_fail(.false.)
    call h_store_set_writer_disabled(.false.)
  end subroutine h_store_davidson_enter

  subroutine h_store_davidson_exit(abort)
    ! Driver: right after the outer iteration loop's enddo, the
    ! single exit point of the call: free all store arrays +
    ! per-thread buffers, return the memory to the OS, reset.
    ! The optional abort branch cleans artifacts without publishing success.
    logical, optional, intent(in) :: abort
    logical :: aborted
    aborted = .false.
    if (present(abort)) aborted = abort
    if (allocated(hbuf) .or. allocated(deg) .or. &
        allocated(hrowcount) .or. allocated(hsr_row_start) .or. &
        allocated(hsr_col) .or. allocated(wblk) .or. allocated(f_tab) .or. &
        h_stream .or. c_associated(f_map) .or. f_fd >= 0) then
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
    h_det_fp = 0_8
    h_det_fp_set = .false.
    h_replay_allowed = .false.
    if (aborted) then
       call h_store_cleanup_abort()
    else
       call h_store_cleanup_call()
    endif
    h_generation = 0_8
    h_attempt_published = .false.
    h_part_active = .false.
    h_tier_fail = .false.
    call h_store_set_writer_fail(.false.)
    call h_store_set_writer_disabled(.false.)
  end subroutine h_store_davidson_exit

  subroutine h_store_cleanup_call()
    ! End of the Davidson call.  Default per-call files and their scratch
    ! directory are removed only after a successful call.  Explicit files
    ! are kept, but are never reused across calls.  Disabled storage and
    ! tier failures preserve every file and temporary.
    if (.not. h_kw_on) return
    if (h_tier_fail .or. h_store_writer_stopped()) return
    if (len_trim(h_file_path) == 0) return
    if (len_trim(h_part_path) > 0) then
       call h_store_unlink_best(h_part_path)
    endif
    if (h_auto) then
       call h_store_unlink_best(h_file_path)
       call h_store_rm_dir(h_scratch_dir)
    else
       ! keep the explicit file; only drop the scratch when it is empty
       ! (nothing else in work/ is ever touched)
       call h_store_rm_dir(h_scratch_dir)
    endif
  end subroutine h_store_cleanup_call

  subroutine h_store_cleanup_abort()
    ! Abort policy: remove the current attempt's temporary and any default
    ! file it published.  Explicit store_h_file paths are preserved
    ! deliberately, as on a normal exit.  Replay is disabled for the next
    ! attempt, so they cannot be mistaken for a current store.  Each abort
    ! cleans its own generation immediately, preventing older part files
    ! from accumulating across retries.
    if (.not. h_kw_on) return
    if (h_part_active .and. len_trim(h_part_path) > 0) then
       call h_store_unlink_best(h_part_path)
    endif
    if (h_attempt_published .and. h_auto .and. len_trim(h_file_path) > 0) then
       call h_store_unlink_best(h_file_path)
    endif
    call h_store_rm_dir(h_scratch_dir)
    h_attempt_published = .false.
    h_part_active = .false.
  end subroutine h_store_cleanup_abort

  logical function h_store_maybe_begin(N_st, N_det, N_int, u_t, cholesky, &
       n_det_max_full, qp_max_mem, nthreads)
    ! Called by BOTH apply entries, before the apply's work, with u_t
    ! already transposed (u_t(N_st, N_det) in standard determinant
    ! order).  Returns .true. only if this apply is the BUILD apply.
    ! Conditions (all must hold):
    !   store_h .and. inside a Davidson call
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
    !   (3) allocate the per-thread buffers (size nthreads, 4-tuples,
    !       x2 realloc growth, start 65536), zero hrowcount + the diag
    !       arrays; h_state = 1
    !       (BUILDING); mode HS_RECORD; return .true.  The entry's
    !       work call(s) that follow are the build apply.
    !
    ! Deviation from the spec signature (2 args): u_t is passed so
    ! the estimate pass can be run here (the entry pads stay three
    ! lines in both entries); the provider values are passed rather
    ! than referenced (gfortran 7 rejects variable externals here).
    integer, intent(in) :: N_st, n_det_max_full, qp_max_mem, nthreads
    integer(size_t), intent(in) :: N_det, N_int
    logical, intent(in) :: cholesky
    logical :: f_exists
    double precision, intent(in) :: u_t(N_st, N_det)
    integer*8 :: cap_bytes, budget_bytes
    integer :: n_sampled, i, n_threads, ierr_arm, repr, ios
    integer(size_t) :: r
    double precision :: mean_deg
    double precision, allocatable :: v_e(:,:), s_e(:,:)

    h_store_maybe_begin = .false.
    repr = merge(HS_REPR_CHOLESKY, HS_REPR_MAP, cholesky)
    h_mem_budget_bytes = qp_mem_budget(int8(qp_max_mem)*1073741824_8)
    h_replay_threads = max(1, nthreads)
    if (.not. h_kw_on) return
    if (.not. h_in_davidson) return
    if (h_tier_fail) return
    if (h_store_writer_disabled()) return
    if (h_state_i == HS_STATE_BUILDING) return
    if (N_det <= n_det_max_full) return
    if (h_state_i == HS_STATE_READY .and. &
        h_tag_ndet == N_det .and. h_tag_nst == N_st) return
    ! Cholesky gather (step 006/008): a Cholesky build is a row-complete
    ! gather, not the walk, so it takes the streaming-writer path below
    ! like a map build: no estimate pass, no O(nnz) CSR, no budget gate.
    ! The integration representation is recorded in the header (repr), and
    ! the work entry dispatches to the gather while h_store_gather_armed()
    ! is true (u0_hs2_u0.irp.f).
    ! Disk tier.  A file matching this tag is loaded and replayed: no
    ! walk, no rebuild.  A file written for another expansion (the usual
    ! case while a CIPSI run grows) is ignored with a message and a new
    ! one is streamed out of this apply's single walk pass -- no estimate
    ! pass and no in-RAM CSR, since nothing here is O(nnz).
    if (len_trim(h_file_path) > 0) then
       inquire(file=trim(h_file_path), exist=f_exists)
       if (f_exists) then
          call h_store_free_all()
          if (h_store_load_formatr(N_st, N_det, N_int, repr)) return
          if (h_tier_fail) then
             call h_store_free_all()
             return
          endif
       endif
       call h_store_free_all()
       n_threads = max(1, nthreads)
       if (.not. h_win_env) f_win = max(2, n_threads)
       if (.not. h_store_streaming_cap(N_det, n_threads, f_win, cap_bytes)) then
          write(6,'(A)') 'store_h: streaming allocation size overflow'
          call h_store_set_writer_disabled(.true.)
          call h_store_free_all()
          return
       endif
       if (.not. h_store_alloc_allowed(cap_bytes)) then
          write(6,'(A,I0,A)') 'store_h: initial streaming allocation exceeds memory budget: ', cap_bytes, ' bytes'
          call h_store_set_writer_disabled(.true.)
          call h_store_free_all()
          return
       endif
       allocate(hbuf(n_threads), stat=ios)
       if (ios == 0) then
          do i = 1, n_threads
             allocate(hbuf(i)%row(BUF_INIT), hbuf(i)%col(BUF_INIT), &
                  hbuf(i)%val(BUF_INIT), hbuf(i)%sval(BUF_INIT), stat=ios)
             if (ios /= 0) exit
          enddo
       endif
       if (ios /= 0) then
          write(6,'(A,I0)') 'store_h: streaming buffer allocation failed, ios=', ios
          call h_store_set_writer_disabled(.true.)
          call h_store_free_all()
          return
       endif
       call h_store_writer_arm(N_det, N_int, N_st, repr, nthreads, ierr_arm)
       if (ierr_arm /= 0) then
          call h_store_set_writer_disabled(.true.)
          call h_store_free_all()
          return
       endif
       h_diag_count = 0
       h_t_build = omp_get_wtime()
       h_state_i = HS_STATE_BUILDING
       h_mode_i = HS_RECORD
       h_hook_record = .true.
       h_store_maybe_begin = .true.
       return
    endif
    h_tag_nint = int(N_int, 8)
    ! Rejection memo: this call's budget gate already rejected
    ! this tag (deterministic for the tag + the per-call budget
    ! snapshot) -- skip the estimate walk.
    if (h_reject_live .and. h_reject_ndet == N_det .and. &
        h_reject_nst == N_st) return
    ! A stale store from an earlier build in this call is replaced.
    call h_store_free_all()

    ! (1) the estimate pass
    cap_bytes = 4_8*int(N_det, 8) + 16_8*int(N_st, 8)*int(N_det, 8)
    if (.not. h_store_alloc_allowed(cap_bytes)) then
       write(6,'(A,I0,A)') 'store_h: estimate allocation exceeds memory budget: ', cap_bytes, ' bytes'
       h_reject_live = .true.
       h_reject_ndet = N_det
       h_reject_nst = N_st
       call h_store_free_all()
       return
    endif
    allocate(deg(N_det), v_e(N_st, N_det), s_e(N_st, N_det), stat=ios)
    if (ios /= 0) then
       write(6,'(A,I0)') 'store_h: estimate allocation failed, ios=', ios
       h_reject_live = .true.
       h_reject_ndet = N_det
       h_reject_nst = N_st
       call h_store_free_all()
       return
    endif
    deg = 0
    h_mode_i = HS_ESTIMATE
    h_hook_estimate = .true.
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
    n_threads = max(1, nthreads)
    allocate(hbuf(n_threads), stat=ios)
    if (ios == 0) then
       do i = 1, n_threads
          allocate(hbuf(i)%row(BUF_INIT), hbuf(i)%col(BUF_INIT), &
               hbuf(i)%val(BUF_INIT), hbuf(i)%sval(BUF_INIT), stat=ios)
          if (ios /= 0) exit
       enddo
    endif
    if (ios == 0) allocate(hrowcount(N_det), hsr_diag_h(N_det), hsr_diag_s2(N_det), stat=ios)
    if (ios /= 0) then
       write(6,'(A,I0)') 'store_h: build buffer allocation failed, ios=', ios
       call h_store_set_writer_disabled(.true.)
       call h_store_free_all()
       return
    endif
    hrowcount = 0
    hsr_diag_h = 0.d0
    hsr_diag_s2 = 0.d0
    h_total_appended = 0_8
    h_diag_count = 0
    call h_store_set_overflow(.false.)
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
    logical :: w_ok
    double precision :: t

    if (h_state_i /= HS_STATE_BUILDING) return

    ! Streaming disk tier: the blocks are already on disk (written as
    ! they completed), so close the file and replay it from here on --
    ! this call's remaining applies take the same tier they would in the
    ! next call, which is what the round-trip validation exercises.
    if (h_stream) then
       call h_store_writer_finish(w_ok)
       h_state_i = HS_STATE_IDLE
       h_mode_i = HS_OFF
       h_hook_record = .false.
       h_hook_estimate = .false.
       if (w_ok) then
          if (.not. h_tier_fail) then
             if (.not. h_store_load_formatr(N_st, N_det, h_tag_nint, f_repr)) then
                if (h_tier_fail) then
                   call h_store_free_all()
                else
                   write(6,'(A)') 'store_h: the file just written did not load'
                   call h_store_free_all()
                endif
             endif
          endif
       else
          write(6,'(A)') 'store_h: streamed store dropped, on-the-fly applies'
          call h_store_free_all()
       endif
       return
    endif

    if (h_store_overflowed()) then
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

  logical function h_store_gather_armed()
    ! .true. iff the apply about to run is the Cholesky GATHER build: a
    ! streaming build is armed, the writer is open, and the representation
    ! of this table is Cholesky.  The per-N_int work entry branches on it
    ! and runs the row-complete gather (u0_hs2_u0.irp.f) instead of the
    ! MO-slab walk.  False for a map build (the walk itself produces one
    ! complete row per determinant), and false during the estimate pass
    ! (which has no writer) and during every replay.
    h_store_gather_armed = (h_state_i == HS_STATE_BUILDING .and. h_stream &
                            .and. f_repr == HS_REPR_CHOLESKY)
  end function h_store_gather_armed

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

    if (h_store_record_stopped()) return
    if (row == col) then
       write(6,'(A,I0)') 'store_h: ASSERT failed: row == col ', row
       stop 1
    endif
    t = omp_get_thread_num() + 1
    if (h_stream) then
       ! Streaming writer: the per-thread buffer holds ONE row at a time
       ! and the diagonal hook flushes it, so memory is O(threads x row).
       if (hbuf(t)%count > 0) then
          if (hbuf(t)%row(1) /= int(row, 4)) then
             write(6,'(A,A,I0,A,I0,A)') 'store_h: row changed before its ', &
                  'diagonal (', hbuf(t)%row(1), ' -> ', row, &
                  ') -- the walk hook order changed'
             stop 1
          endif
       endif
       if (hbuf(t)%count >= hbuf(t)%cap) then
           if (.not. h_store_buf_grow(t)) return
        endif
       e = hbuf(t)%count + 1
       hbuf(t)%count = e
       hbuf(t)%row(e) = int(row, 4)
       hbuf(t)%col(e) = int(col, 4)
       hbuf(t)%val(e) = val
       hbuf(t)%sval(e) = sval
       return
    endif
    if (hbuf(t)%count >= hbuf(t)%cap) then
           if (.not. h_store_buf_grow(t)) return
        endif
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
    call h_store_check_overflow()
  end subroutine h_store_add

  logical function h_store_buf_grow(t)
    ! x2 realloc of one per-thread buffer.  Failure disables the optional
    ! store; the caller keeps walking without appending to the buffer.
    integer, intent(in) :: t
    integer :: ncap, c, ios
    integer, allocatable :: nrow(:), ncol(:)
    double precision, allocatable :: nval(:), nsval(:)

    h_store_buf_grow = .false.
    c = hbuf(t)%count
    if (hbuf(t)%cap > huge(1)/2) then
       call h_store_set_writer_fail(.true.)
       call h_store_set_writer_disabled(.true.)
       call h_store_set_overflow(.true.)
       return
    endif
    ncap = 2*hbuf(t)%cap
    allocate(nrow(ncap), ncol(ncap), nval(ncap), nsval(ncap), stat=ios)
    if (ios /= 0) then
       call h_store_set_writer_fail(.true.)
       call h_store_set_writer_disabled(.true.)
       call h_store_set_overflow(.true.)
       return
    endif
    nrow(1:c) = hbuf(t)%row(1:c)
    ncol(1:c) = hbuf(t)%col(1:c)
    nval(1:c) = hbuf(t)%val(1:c)
    nsval(1:c) = hbuf(t)%sval(1:c)
    deallocate(hbuf(t)%row, hbuf(t)%col, hbuf(t)%val, hbuf(t)%sval)
    call move_alloc(nrow, hbuf(t)%row)
    call move_alloc(ncol, hbuf(t)%col)
    call move_alloc(nval, hbuf(t)%val)
    call move_alloc(nsval, hbuf(t)%sval)
    hbuf(t)%cap = ncap
    h_store_buf_grow = .true.
  end function h_store_buf_grow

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
    if (h_stream) then
       ! The diagonal is the last site the walk visits for a row: flush
       ! the row into its block here (writer side).  Once the optional
       ! writer has failed, recording is disabled but the walk continues.
       if (h_store_writer_stopped()) return
       call h_store_flush_row(omp_get_thread_num() + 1, row, h, s)
       return
    endif
    hsr_diag_h(row) = h
    hsr_diag_s2(row) = s
    !$OMP ATOMIC
    h_diag_count = h_diag_count + 1
  end subroutine h_store_diag

  logical function h_store_apply_work(v_t, s_t, u_t, N_st, sze, istart, iend, ishift, istep)
    ! The stored apply (applies 2..K): row-parallel CSR SpMV over
    ! the built store, columns istart+ishift, +istep ... iend.
    ! Returns false if an optional replay tier cannot complete; the
    ! caller then zeroes its outputs, discards the store and walks.
    integer, intent(in) :: N_st, ishift, istep
    integer(size_t), intent(in) :: sze, istart, iend
    double precision, intent(in) :: u_t(:,:)
    double precision, intent(inout) :: v_t(:,:), s_t(:,:)
    integer :: c, l, n_rows
    integer(size_t) :: k_a
    integer*8 :: kk
    double precision :: t0, t1
    logical :: resident_ok

    h_store_apply_work = .false.
    if (h_state_i /= HS_STATE_READY) return

    n_rows = int((iend - (istart+ishift))/istep + 1, 4)
    h_apply_bytes = 0_8
    t0 = omp_get_wtime()
    select case (h_src_kind)
    case (HS_SRC_CSR)
      !$OMP PARALLEL DEFAULT(NONE) NUM_THREADS(h_replay_threads) &
      !$OMP SHARED(hsr_row_start, hsr_col, hsr_val, hsr_sval, hsr_diag_h, hsr_diag_s2, &
      !$OMP         u_t, v_t, s_t, N_st, istart, iend, ishift, istep, h_replay_threads) &
      !$OMP PRIVATE(k_a, kk)
      !$OMP DO SCHEDULE(dynamic,64)
      do k_a = istart+ishift, iend, istep
        kk = hsr_row_start(k_a)
        if (hsr_row_start(k_a+1) > kk) then
          call h_store_row_kernel(hsr_col(kk), hsr_val(kk), &
               hsr_sval(kk), int(hsr_row_start(k_a+1)-kk), &
               int(k_a), u_t, v_t, s_t, N_st, hsr_diag_h(k_a), hsr_diag_s2(k_a))
        else
          call h_store_row_kernel(hsr_col, hsr_val, hsr_sval, 0, &
               int(k_a), u_t, v_t, s_t, N_st, hsr_diag_h(k_a), hsr_diag_s2(k_a))
        endif
      enddo
      !$OMP END DO
      !$OMP END PARALLEL
    case (HS_SRC_BUF, HS_SRC_MMAP, HS_SRC_DIRECT)
      resident_ok = h_store_apply_resident(N_st, sze, istart, iend, ishift, istep, &
           u_t, v_t, s_t)
      if (.not. resident_ok) return
    end select
    t1 = omp_get_wtime()
    write(6,'(A,I0,A,F8.3,A)') 'store_h: apply rows = ', n_rows, &
         '  t  = ', t1-t0, ' s'
    select case (h_src_kind)
    case (HS_SRC_BUF)
      write(6,'(A,A,A,I0)') 'store_h: apply io=', trim(h_io_name), &
           ' read_bytes=', h_apply_bytes
    case (HS_SRC_MMAP)
      write(6,'(A,A,A,I0)') 'store_h: apply io=', trim(h_io_name), &
           ' read_bytes=', h_apply_bytes
    case (HS_SRC_DIRECT)
      write(6,'(A,A,A,I0)') 'store_h: apply io=', trim(h_io_name), &
           ' read_bytes=', h_apply_bytes
    case default
      write(6,'(A,I0)') 'store_h: apply io=csr read_bytes=', h_apply_bytes
    end select
    h_store_apply_work = .true.
  end function h_store_apply_work

  subroutine h_store_apply_abort()
    ! A replay tier failed after the walk had already started.  Preserve
    ! the file, disable further replay this call, and let the caller walk.
    h_tier_fail = .true.
    h_state_i = HS_STATE_IDLE
    h_mode_i = HS_OFF
    h_hook_record = .false.
    h_hook_estimate = .false.
    call h_store_free_all()
    ! This path deliberately preserves the current artifacts.  Clear the
    ! ownership flags so a later cleanup cannot mistake them for a new attempt.
    h_part_active = .false.
    h_attempt_published = .false.
  end subroutine h_store_apply_abort

  subroutine h_store_discard()
    ! Free the build state back to IDLE (overflow / revisit /
    ! diagonal mismatch): the current apply falls back to on-the-fly
    ! and the next Davidson call retries the estimate.
    h_state_i = HS_STATE_IDLE
    h_mode_i = HS_OFF
    h_hook_record = .false.
    call h_store_cleanup_abort()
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
    call h_store_free_tiers()
    f_nnz = 0_8; f_total_bytes = 0_8; f_s2_nnz = 0_8
    f_ndet = 0_8; f_nblocks = 0_8; f_blk_rows = 0_8
    f_off_btab = 0_8; f_len_btab = 0_8
    f_max_blk = 0_8; f_max_c = 0_8; f_max_v = 0_8; f_max_s2 = 0_8
    f_nst = 0; f_nint = 0
    h_apply_bytes = 0_8
    nnz_est = 0_8
    bytes_peak = 0_8
    h_total_appended = 0_8
    h_diag_count = 0
    call h_store_set_overflow(.false.)
    h_conn_acc = 0_8
  end subroutine h_store_free_all


  ! ------------------------------------------------------------------
  ! Format R, version 2 (design/format.md section 5; blocked layout).
  !
  ! The store is a file of fixed-width little-endian records grouped in
  ! blocks of BLK_ROWS rows, so that neither the writer nor the reader
  ! ever holds an array as long as the table.  Version 1 marshalled the
  ! whole table from an in-RAM CSR (O(nnz): ~136 TB at 10^9
  ! determinants against ~18 TB of file) and cast its counts to 32 bits;
  ! both are gone.
  !
  ! header, 256 B = 32 int64, written last:
  !   (1) magic 'QPRFMT03'  (2) version = 5  (3) N_det  (4) nnz
  !   (5) N_int  (6) N_st  (7) total bytes  (8) nblocks
  !   (9) rows per block  (10) offset of the block table
  !   (11) byte length of the block table  (12) s2_nnz
  !   (13..16) largest block span / cols / values / S^2 payload
  !   (17)    integral representation (1 Cholesky, 2 map/four-index)
  !   (18)    determinant-set fingerprint (h_store_det_fingerprint)
  !   (19)    writer generation (checked on every reopen)
  !   (20..32) zero
  ! block table, nblocks records of BLK_REC = 8 int64, in block order:
  !   file offset, span length, rows in block, cols bytes, values,
  !   S^2 entries, first row, 0
  ! a block span holds, each section starting on a 4096-byte boundary:
  !   rowstart(int64 nb) rowlen(int64 nb) deg(int32 nb) L(int8 nb)
  !   diag_h(f64 nb) diag_s2(f64 nb) s2cnt(int32 nb)
  !   cols(EF bytes) vals(f64) s2_col(int32) s2_val(f64)
  ! where a row's value and S^2 offsets are the prefix sums of deg and
  ! s2cnt.  A row's columns are one Elias-Fano record, as in version 1:
  ! ceil(d*L/8) bytes of L-bit low parts (LSB first) then
  ! ceil((h_last+d)/8) bytes of the high unary bit vector (bit
  ! p = h_i + i - 1 set), with L = floor(log2(N_det/d)).
  !
  ! Rows reach the writer one at a time and in determinant order.  Map
  ! recording and the Cholesky gather ship whole BLK_ROWS chunks, so the
  ! reorder window is max(2, threads) by default (QP_STORE_H_WINDOW
  ! overrides) -- and writes a block as soon as its last row lands, at the
  ! current end of the file: one walk pass, memory
  ! O(window x block), no allocation proportional to nnz.  The three
  ! replay tiers all read
  ! block by block -- buf through positioned reads on a buffered
  ! descriptor, direct through the same reads with O_DIRECT and 4 KiB
  ! aligned buffers, mmap through one mapping of the whole file -- so the
  ! table is never materialised.
  !
  ! Indices inside a record stay 32-bit (R3): columns, S^2 columns and
  ! encoded values are int32, which is what keeps the record near
  ! 9.21 B per connection.  A row index above 2^31-1 is refused by name
  ! at the writer, and nothing else is refused for size.
  ! ------------------------------------------------------------------

  subroutine h_store_read_config(file_kw, io_kw, ezfio_dir)
    ! Format R configuration, read once per process from the EZFIO
    ! keywords: store_h_file (empty: the default is
    ! <ezfio_dir>/work/store_h.fmtR; an explicit path is used verbatim) and
    ! store_h_io (0 buf, 1 mmap, 2 direct).
    ! QP_STORE_H_WINDOW, if set, only tunes the writer's reorder window:
    ! it is a performance knob, not an interface.
    character(len=*), intent(in) :: file_kw, ezfio_dir
    integer, intent(in) :: io_kw
    character(len=PATH_LEN) :: v
    integer :: ln, st
    if (h_cfg_read) return
    h_auto = .false.
    if (len_trim(file_kw) > 0) then
       h_file_path = file_kw(1:min(len_trim(file_kw), PATH_LEN))
    else
       h_file_path = trim(ezfio_dir)//'/work/store_h.fmtR'
       h_auto = .true.
    endif
    if (h_auto) then
       h_part_path = trim(ezfio_dir)//'/work/store_h.part'
    else
       h_part_path = trim(h_file_path)//'.part'
    endif
    h_part_base = h_part_path
    h_scratch_dir = ''   ! flat work/: no subdirectory at all
    call h_store_set_io(io_kw)
    f_win = WIN_DEF
    h_win_env = .false.
    v = ''
    call get_environment_variable('QP_STORE_H_WINDOW', v, length=ln, status=st)
    if (st == 0 .and. ln > 0) then
       read(v(1:min(ln, PATH_LEN)), *, iostat=st) f_win
       if (st /= 0 .or. f_win < 1) then
          f_win = WIN_DEF
       else
          h_win_env = .true.
       endif
    endif
    h_cfg_read = .true.
  end subroutine h_store_read_config

  subroutine h_store_set_io(code)
    ! Map the store_h_io keyword (0 buf, 1 mmap, 2 direct) to the tier
    ! code and its printed name.  An unknown value warns and falls back
    ! to buf, so a stale EZFIO cannot stop a run.
    integer, intent(in) :: code
    select case (code)
    case (1)
       h_io_req = IO_MMAP
       h_io_name = 'mmap'
    case (2)
       h_io_req = IO_DIRECT
       h_io_name = 'direct'
    case (0)
       h_io_req = IO_BUF
       h_io_name = 'buf'
    case default
       write(6,'(A,I0,A)') 'store_h: store_h_io = ', code, &
            ' is not 0 (buf), 1 (mmap) or 2 (direct) -- using buf'
       h_io_req = IO_BUF
       h_io_name = 'buf'
    end select
  end subroutine h_store_set_io

  character(len=24) function h_store_repr_name(r)
    ! Printable name of an integral-representation code, for the log lines
    ! and the refusal messages.  An unknown code says so rather than
    ! guessing.
    integer, intent(in) :: r
    select case (r)
    case (HS_REPR_CHOLESKY)
       h_store_repr_name = 'Cholesky'
    case (HS_REPR_MAP)
       h_store_repr_name = 'map (four-index)'
    case default
       h_store_repr_name = 'unknown-representation'
    end select
  end function h_store_repr_name

  integer*8 function h_store_al(x)
    ! Round a byte count up to the section alignment (4096 B).
    integer*8, intent(in) :: x
    h_store_al = ((x + DIRECT_ALIGN - 1_8)/DIRECT_ALIGN)*DIRECT_ALIGN
  end function h_store_al

  logical function h_store_alloc_allowed(bytes)
    ! Check the requested allocation against the cumulative retained-store
    ! budget.  A zero/negative budget refuses every positive allocation;
    ! it never silently means unlimited memory.
    integer*8, intent(in) :: bytes

    h_store_alloc_allowed = .false.
    if (bytes < 0_8) return
    if (bytes > h_mem_budget_bytes) return
    if (h_store_current_bytes() > h_mem_budget_bytes - bytes) return
    h_store_alloc_allowed = .true.
  end function h_store_alloc_allowed

  logical function h_store_writer_failed()
    ! Atomic snapshot of the sticky writer-failure flag.
    logical :: value
    !$OMP ATOMIC READ
    value = h_writer_fail
    h_store_writer_failed = value
  end function h_store_writer_failed

  logical function h_store_writer_disabled()
    ! Atomic snapshot of the sticky writer-disabled flag.
    logical :: value
    !$OMP ATOMIC READ
    value = h_writer_disabled
    h_store_writer_disabled = value
  end function h_store_writer_disabled

  logical function h_store_writer_stopped()
    ! Snapshot both writer flags without an unsynchronized read.
    logical :: fail, disabled
    !$OMP ATOMIC READ
    fail = h_writer_fail
    !$OMP ATOMIC READ
    disabled = h_writer_disabled
    h_store_writer_stopped = fail .or. disabled
  end function h_store_writer_stopped

  logical function h_store_record_stopped()
    ! Recording stops for any sticky overflow or writer failure.
    logical :: overflow
    h_store_record_stopped = h_store_writer_stopped()
    !$OMP ATOMIC READ
    overflow = h_overflow
    h_store_record_stopped = h_store_record_stopped .or. overflow
  end function h_store_record_stopped

  logical function h_store_overflowed()
    logical :: value
    !$OMP ATOMIC READ
    value = h_overflow
    h_store_overflowed = value
  end function h_store_overflowed

  subroutine h_store_set_writer_fail(value)
    logical, intent(in) :: value
    !$OMP ATOMIC WRITE
    h_writer_fail = value
  end subroutine h_store_set_writer_fail

  subroutine h_store_set_writer_disabled(value)
    logical, intent(in) :: value
    !$OMP ATOMIC WRITE
    h_writer_disabled = value
  end subroutine h_store_set_writer_disabled

  subroutine h_store_set_overflow(value)
    logical, intent(in) :: value
    !$OMP ATOMIC WRITE
    h_overflow = value
  end subroutine h_store_set_overflow

  subroutine h_store_check_overflow()
    ! The counter is incremented atomically; read it atomically before
    ! publishing the sticky overflow flag.
    integer*8 :: total
    !$OMP ATOMIC READ
    total = h_total_appended
    if (total > nnz_est) call h_store_set_overflow(.true.)
  end subroutine h_store_check_overflow

  logical function h_store_checked_add_bytes(a, b, result)
    ! Checked nonnegative int64 addition for allocation sizes.
    integer*8, intent(in) :: a, b
    integer*8, intent(out) :: result
    h_store_checked_add_bytes = .false.
    if (a < 0_8 .or. b < 0_8) return
    if (a > huge(1_8) - b) return
    result = a + b
    h_store_checked_add_bytes = .true.
  end function h_store_checked_add_bytes

  logical function h_store_checked_mul_bytes(a, b, result)
    ! Checked nonnegative int64 multiplication for allocation sizes.
    integer*8, intent(in) :: a, b
    integer*8, intent(out) :: result
    h_store_checked_mul_bytes = .false.
    if (a < 0_8 .or. b < 0_8) return
    if (a /= 0_8) then
       if (b > huge(1_8)/a) return
    endif
    result = a * b
    h_store_checked_mul_bytes = .true.
  end function h_store_checked_mul_bytes

  logical function h_store_tier_request(nm, decode_max, need)
    ! Checked size of the replay tier's retained buffers.  The header
    ! validator fixes nm to BLK_ROWS; the explicit bound also keeps the
    ! alignment arithmetic itself in range for direct callers.
    integer*8, intent(in) :: nm, decode_max
    integer*8, intent(out) :: need
    integer*8 :: term, next, decode
    h_store_tier_request = .false.
    need = 0_8
    if (nm < 1_8 .or. decode_max < 1_8) return
    if (nm > (huge(1_8)-DIRECT_ALIGN+1_8)/8_8) return

    if (.not. h_store_checked_mul_bytes(4_8, h_store_al(8_8*nm), term)) return
    if (.not. h_store_checked_add_bytes(need, term, next)) return
    need = next
    if (.not. h_store_checked_mul_bytes(2_8, h_store_al(4_8*nm), term)) return
    if (.not. h_store_checked_add_bytes(need, term, next)) return
    need = next
    if (.not. h_store_checked_add_bytes(need, h_store_al(nm), next)) return
    need = next
    if (.not. h_store_checked_add_bytes(need, &
         max(f_max_c, DIRECT_ALIGN), next)) return
    need = next
    if (.not. h_store_checked_add_bytes(need, &
         max(f_max_v, DIRECT_ALIGN), next)) return
    need = next
    if (.not. h_store_checked_mul_bytes(2_8, &
         max(f_max_s2, DIRECT_ALIGN), term)) return
    if (.not. h_store_checked_add_bytes(need, term, next)) return
    need = next

    if (.not. h_store_checked_mul_bytes(int(h_replay_threads, 8), &
         decode_max, decode)) return
    if (.not. h_store_checked_mul_bytes(decode, 20_8, term)) return
    if (.not. h_store_checked_add_bytes(need, term, next)) return
    need = next
    h_store_tier_request = .true.
  end function h_store_tier_request

  logical function h_store_streaming_cap(N_det, n_threads, window, cap_bytes)
    ! Compute the pre-arm streaming estimate without default-integer
    ! overflow.  The thread-based buffer reserve is unchanged; only fixed
    ! per-row slot storage scales with the actual window.  Dynamic payload
    ! growth remains a separate charge, as in the original budget protocol.
    integer(size_t), intent(in) :: N_det
    integer, intent(in) :: n_threads, window
    integer*8, intent(out) :: cap_bytes
    integer*8 :: nblocks_plus, nblocks
    integer*8 :: buf_total, slot_total, win_total, table_total
    integer*8 :: term, total, next_total

    h_store_streaming_cap = .false.
    cap_bytes = 0_8
    if (N_det < 1 .or. n_threads < 1 .or. window < 1) return
    if (.not. h_store_checked_add_bytes(int(N_det, 8), &
         int(BLK_ROWS - 1, 8), nblocks_plus)) return
    nblocks = nblocks_plus/int(BLK_ROWS, 8)

    term = 4_8*int(BUF_INIT, 8)*16_8
    if (.not. h_store_checked_mul_bytes(int(n_threads, 8), term, &
         buf_total)) return
    if (.not. h_store_checked_mul_bytes(int(max(2, n_threads), 8), term, &
         slot_total)) return
    term = int(BLK_ROWS, 8)*41_8
    if (.not. h_store_checked_mul_bytes(int(window, 8), term, &
         win_total)) return
    if (.not. h_store_checked_mul_bytes(int(BLK_REC, 8)*8_8, nblocks, &
         table_total)) return

    total = buf_total
    if (.not. h_store_checked_add_bytes(total, slot_total, next_total)) &
         return
    total = next_total
    if (.not. h_store_checked_add_bytes(total, win_total, next_total)) &
         return
    total = next_total
    if (.not. h_store_checked_add_bytes(total, table_total, next_total)) &
         return
    cap_bytes = next_total
    h_store_streaming_cap = .true.
  end function h_store_streaming_cap

  logical function h_store_loader_request(nblocks, request_bytes)
    ! Bytes retained by the loader's block table and two prefix arrays.
    ! The guard also protects the header validator's table-size product.
    integer*8, intent(in) :: nblocks
    integer*8, intent(out) :: request_bytes
    integer*8 :: table_bytes, prefix_bytes

    h_store_loader_request = .false.
    request_bytes = 0_8
    if (nblocks < 0_8) return
    if (nblocks > (huge(1_8) - 16_8*int(BLK_ROWS, 8))/ &
         (int(BLK_REC, 8)*8_8)) return
    if (.not. h_store_checked_mul_bytes(int(BLK_REC, 8)*8_8, &
         nblocks, table_bytes)) return
    if (.not. h_store_checked_mul_bytes(16_8, int(BLK_ROWS, 8), &
         prefix_bytes)) return
    if (.not. h_store_checked_add_bytes(table_bytes, prefix_bytes, &
         request_bytes)) return
    h_store_loader_request = .true.
  end function h_store_loader_request

  subroutine h_store_io_fail(what, ios)
    character(len=*), intent(in) :: what
    integer, intent(in) :: ios
    call h_store_set_writer_fail(.true.)
    call h_store_set_writer_disabled(.true.)
    write(6,'(A,A,A,I0)') 'store_h: write failed on section ', what, &
         ' iostat=', ios
  end subroutine h_store_io_fail

  subroutine h_store_blk_geom(nb, ncols, nvals, ns2, o_rs, o_rl, o_deg, &
       o_L, o_dh, o_ds, o_s2n, o_cols, o_vals, o_s2c, o_s2v, blen)
    ! Byte offsets of the sections of one block inside its span, and the
    ! span length.  Every section starts on a 4096-byte boundary so that
    ! the O_DIRECT tier can read them one by one.  The writer and the
    ! reader both call this, so the layout has a single definition.
    integer*8, intent(in) :: nb, ncols, nvals, ns2
    integer*8, intent(out) :: o_rs, o_rl, o_deg, o_L, o_dh, o_ds, o_s2n
    integer*8, intent(out) :: o_cols, o_vals, o_s2c, o_s2v, blen
    o_rs = 0_8
    o_rl = h_store_al(o_rs + 8_8*nb)
    o_deg = h_store_al(o_rl + 8_8*nb)
    o_L = h_store_al(o_deg + 4_8*nb)
    o_dh = h_store_al(o_L + nb)
    o_ds = h_store_al(o_dh + 8_8*nb)
    o_s2n = h_store_al(o_ds + 8_8*nb)
    o_cols = h_store_al(o_s2n + 4_8*nb)
    o_vals = h_store_al(o_cols + ncols)
    o_s2c = h_store_al(o_vals + 8_8*nvals)
    o_s2v = h_store_al(o_s2c + 4_8*ns2)
    blen = h_store_al(o_s2v + 8_8*ns2)
  end subroutine h_store_blk_geom

  ! ------------------------------------------------------------------
  ! Writer: one walk pass, blocks written as they complete
  ! ------------------------------------------------------------------

  subroutine h_store_writer_arm(N_det, N_int, N_st, repr, nthreads, ierr)
    ! Arm the streaming writer for this build: index guard, file,
    ! block table, reorder window, per-thread row buffers.  repr is the
    ! integral representation of the walk that is recording (HS_REPR_*),
    ! written into the header so a mismatched replay can be refused.
    integer(size_t), intent(in) :: N_det, N_int
    integer, intent(in) :: N_st, repr, nthreads
    integer, intent(out) :: ierr
    integer*8 :: nd, nblk
    integer :: i, ios
    character(len=PATH_LEN) :: temp_path
    ierr = 0
    if (h_store_writer_disabled()) then
       ierr = 1
       return
    endif
    call h_store_set_writer_fail(.false.)
    nd = int(N_det, 8)
    if (nd > N_DET_INDEX_MAX) then
       write(6,'(A,I0,A,I0,A)') 'store_h: refusing N_det = ', nd, &
            ' > ', N_DET_INDEX_MAX, &
            ' (the format stores row columns as int32)'
       ierr = 1
       return
    endif
    f_ndet = nd
    f_nint = int(N_int)
    f_nst = N_st
    f_repr = repr
    h_tag_ndet = nd
    h_tag_nint = int(N_int, 8)
    f_blk_rows = int(BLK_ROWS, 8)
    nblk = (nd + int(BLK_ROWS, 8) - 1_8)/int(BLK_ROWS, 8)
    if (nblk < 1_8) nblk = 1_8
    f_nblocks = nblk
    allocate(f_tab(BLK_REC*nblk), stat=ios)
    if (ios /= 0) then
       call h_store_set_writer_disabled(.true.)
       ierr = 1
       return
    endif
    f_tab = 0_8
    ! Reorder window.  A build hands rows to the writer one complete row at
    ! a time, in determinant order inside each block, so the window only
    ! has to cover the blocks in flight at any instant:
    !   map recording : rows are shipped in whole BLK_ROWS chunks, one
    !                   block per thread, hence threads;
    !   Cholesky gather: rows are shipped whole BLK_ROWS blocks at a time,
    !                   one block per thread, hence threads.
    ! That replaces the 32-block default, which existed to absorb a walk
    ! that shipped a row's connections over several passes.  Peak window
    ! memory is therefore f_win x (largest block span) and not a function
    ! of nnz (the writer prints its own high-water mark, w_hwm below); a
    ! thread stalled for longer than the frontier takes to advance f_win
    ! blocks can still exhaust it, and then the writer stops naming the
    ! knob (h_store_flush_row) instead of writing a wrong table.
    ! QP_STORE_H_WINDOW overrides both.
    if (.not. h_win_env) then
       f_win = max(2, nthreads)
       write(6,'(2(A,I0))') 'store_h: reorder window = ', f_win, &
            ' blocks, threads = ', nthreads
    endif
    allocate(wblk(f_win), stat=ios)
    if (ios /= 0) then
       call h_store_set_writer_disabled(.true.)
       ierr = 1
       return
    endif
    w_nnz = 0_8
    w_rows = 0_8
    w_s2 = 0_8
    w_cur_off = SECTION_ALIGN
    w_max_blk = 0_8
    w_max_c = 0_8
    w_max_v = 0_8
    w_max_s2 = 0_8
    w_hwm = 0_8
    ! The final path is used verbatim for an explicit store_h_file.  The
    ! payload goes to a unique <file>.part<generation> in the same
    ! directory and is renamed only when the header and block table are
    ! complete, so a killed run leaves no partially published file.
    call h_store_make_dir(h_scratch_dir)
    if (h_store_writer_failed()) then
       call h_store_set_writer_disabled(.true.)
       ierr = 2
       return
    endif
    if (len_trim(h_part_base) == 0) h_part_base = trim(h_file_path)//'.part'
    h_generation = c_generation()
    write(temp_path,'(A,I0)') trim(h_part_base), h_generation
    h_part_path = temp_path
    open(newunit=w_unit, file=trim(h_part_path), access='stream', &
         form='unformatted', status='new', action='write', iostat=ios)
    if (ios /= 0) then
       write(6,'(A,A)') 'store_h: cannot open for write ', trim(h_part_path)
       call h_store_set_writer_disabled(.true.)
       ierr = 2
       return
    endif
    write(6,'(A,A,A,A)') 'store_h: writer scratch ', trim(h_scratch_dir), &
         ' part file ', trim(h_part_path)
    w_unit_open = .true.
    h_part_active = .true.
    h_stream = .true.
  end subroutine h_store_writer_arm

  integer function h_store_slot(b)
    ! Slot of the open block b, or 0 when it is not open.  A linear scan
    ! over the window: f_win integer comparisons per row.
    integer, intent(in) :: b
    integer :: i
    h_store_slot = 0
    do i = 1, f_win
       if (wblk(i)%b == b) then
          h_store_slot = i
          return
       endif
    enddo
  end function h_store_slot

  integer function h_store_slot_free()
    ! First free slot of the window, 0 when the window is full.
    integer :: i
    h_store_slot_free = 0
    do i = 1, f_win
       if (wblk(i)%b == 0) then
          h_store_slot_free = i
          return
       endif
    enddo
  end function h_store_slot_free

  subroutine h_store_slot_open(slot, b)
    ! Give slot to block b and reset its accumulators.  The per-row and
    ! payload buffers are allocated once per slot and reused by the next
    ! block that lands in it.
    integer, intent(in) :: slot, b
    integer*8 :: nb, r0
    integer :: ios
    r0 = int(b - 1, 8)*int(BLK_ROWS, 8) + 1_8
    nb = min(int(BLK_ROWS, 8), f_ndet - r0 + 1_8)
    wblk(slot)%b = b
    wblk(slot)%r0 = r0
    wblk(slot)%nb = nb
    wblk(slot)%ndone = 0
    wblk(slot)%last_rl = 0_8
    wblk(slot)%ncols = 0_8
    wblk(slot)%nvals = 0_8
    wblk(slot)%ns2 = 0_8
    if (.not. allocated(wblk(slot)%roff)) then
       ! Allocate for a full block: slots can be reused by a later full
       ! block after opening the short final block first.
       allocate(wblk(slot)%roff(BLK_ROWS), wblk(slot)%rlen(BLK_ROWS), stat=ios)
       if (ios == 0) allocate(wblk(slot)%deg(BLK_ROWS), wblk(slot)%s2n(BLK_ROWS), stat=ios)
       if (ios == 0) allocate(wblk(slot)%Lrow(BLK_ROWS), stat=ios)
       if (ios == 0) allocate(wblk(slot)%dh(BLK_ROWS), wblk(slot)%ds(BLK_ROWS), stat=ios)
       if (ios /= 0) then
          call h_store_set_writer_fail(.true.)
          call h_store_set_writer_disabled(.true.)
          return
       endif
    endif
    wblk(slot)%roff(1:nb) = 0_8
    wblk(slot)%rlen(1:nb) = 0_8
    wblk(slot)%deg(1:nb) = 0_c_int32_t
    wblk(slot)%s2n(1:nb) = 0_c_int32_t
    wblk(slot)%Lrow(1:nb) = 0_c_int8_t
    wblk(slot)%dh(1:nb) = 0.d0
    wblk(slot)%ds(1:nb) = 0.d0
  end subroutine h_store_slot_open

  subroutine h_store_flush_row(t, row, dh, ds)
    ! OpenMP structured-block wrapper: the locked helper may return early,
    ! but this routine returns only after the critical section is closed.
    integer, intent(in) :: t
    integer(size_t), intent(in) :: row
    double precision, intent(in) :: dh, ds
    logical :: ok, retire
    integer*8 :: b

    ok = .false.
    retire = .false.
    !$OMP CRITICAL(store_h_writer)
    call h_store_flush_row_locked(t, row, dh, ds, ok, retire)
    !$OMP END CRITICAL(store_h_writer)
    if (.not. ok) then
       hbuf(t)%count = 0
       return
    endif
    b = (int(row, 8) - 1_8)/int(BLK_ROWS, 8) + 1_8
    if (retire) call h_store_block_retire(int(b))
  end subroutine h_store_flush_row

  subroutine h_store_flush_row_locked(t, row, dh, ds, ok, retire)
    ! Flush the calling thread's current row into its block: sort the
    ! row by column (required by Elias-Fano), encode its columns as one
    ! Elias-Fano record at the current end of the block's cols stream,
    ! append its H values and its S^2 entries, record the row's offsets,
    ! and retire the block when its last row arrives.  Called from the
    ! diagonal hook, which the walk visits last for every row, so the
    ! row's entries are complete.  The sort means a replay sums the row
    ! in ascending column order while the walk sums in connection-family
    ! order: the dense-u difference is SHA random-start reassociation
    ! plus this summation reordering (see the NUMERICS note).
    integer, intent(in) :: t
    integer(size_t), intent(in) :: row
    double precision, intent(in) :: dh, ds
    integer*8 :: b, rl, d, j, lowB, highB, hbase, bitoff, bytepos
    integer*8 :: base, i, x, low, h, p, pbyte, by, voff, soff, nsv
    integer :: slot, L, shift, q, pbit
    logical, intent(out) :: ok, retire
    integer*8 :: qq

    ok = .false.
    retire = .false.
    if (int(row, 8) > N_DET_INDEX_MAX) then
       write(6,'(A,I0,A)') 'store_h: refusing row ', row, ' > 2^31-1'
       stop 1
    endif
    b = (int(row, 8) - 1_8)/int(BLK_ROWS, 8) + 1_8
    rl = int(row, 8) - (b - 1_8)*int(BLK_ROWS, 8)
    d = int(hbuf(t)%count, 8)
    slot = h_store_slot(int(b))
    if (slot == 0) then
       slot = h_store_slot_free()
       if (slot == 0) then
          write(6,'(A,I0,A,I0,A)') 'store_h: reorder window full (', f_win, &
               ' blocks) at row ', row, ' -- optional store disabled'
          call h_store_set_writer_fail(.true.)
          call h_store_set_writer_disabled(.true.)
       else
          call h_store_slot_open(slot, int(b))
       endif
    endif
    if (h_store_writer_failed()) then
       ok = .false.
       return
    endif
    ! Rows must arrive in ascending order inside a block: the block
    ! table stores roff/deg/s2n by row index while the value and S^2
    ! streams are append-only, so replay reads them by row order.  The
    ! builders emit rows in determinant order; assert it here.
    if (rl /= wblk(slot)%last_rl + 1_8) then
       write(6,'(A,I0,A,I0,A,I0)') 'store_h: row out of order in block ', b, &
            ': got ', rl, ', expected ', wblk(slot)%last_rl + 1_8
       stop 1
    endif
    wblk(slot)%last_rl = rl
    call h_store_sort_row(int(d), hbuf(t)%col, hbuf(t)%val, hbuf(t)%sval)
    L = 0
    if (d > 0_8) then
       qq = f_ndet/d
       do while (qq >= 2_8)
          qq = qq/2_8
          L = L + 1
       enddo
    endif
    lowB = 0_8
    highB = 0_8
    if (d > 0_8) then
       lowB = (d*int(L, 8) + 7_8)/8_8
       hbase = ishft(int(hbuf(t)%col(d) - 1, 8), -L)
       highB = (hbase + d + 7_8)/8_8
    endif
    base = wblk(slot)%ncols
    call h_store_grow_cols(slot, base + lowB + highB)
    if (h_store_writer_failed()) then
       ok = .false.
       return
    endif
    do i = 1, lowB + highB
       wblk(slot)%cols(base + i) = 0_c_int8_t
    enddo
    if (L > 0) then
       do i = 1, d
          x = int(hbuf(t)%col(i) - 1, 8)
          low = iand(x, ishft(1_8, L) - 1_8)
          bitoff = (i - 1_8)*int(L, 8)
          bytepos = bitoff/8_8
          shift = int(mod(bitoff, 8_8))
          j = ishft(low, shift)
          do q = 0, 4
             if (bytepos + int(q, 8) < lowB) then
                by = iand(ishft(j, -8*q), 255_8)
                if (by /= 0_8) then
                   call h_store_byte_or(wblk(slot)%cols, &
                        base + bytepos + int(q, 8) + 1_8, int(by))
                endif
             endif
          enddo
       enddo
    endif
    do i = 1, d
       x = int(hbuf(t)%col(i) - 1, 8)
       h = ishft(x, -L)
       p = h + (i - 1_8)
       pbyte = p/8_8
       pbit = int(mod(p, 8_8))
       call h_store_byte_or(wblk(slot)%cols, &
            base + lowB + pbyte + 1_8, ishft(1, pbit))
    enddo
    wblk(slot)%roff(rl) = base
    wblk(slot)%rlen(rl) = lowB + highB
    wblk(slot)%deg(rl) = int(d, c_int32_t)
    wblk(slot)%Lrow(rl) = int(L, c_int8_t)
    wblk(slot)%dh(rl) = dh
    wblk(slot)%ds(rl) = ds
    wblk(slot)%ncols = base + lowB + highB
    voff = wblk(slot)%nvals
    call h_store_grow_vals(slot, voff + d)
    if (h_store_writer_failed()) then
       ok = .false.
       return
    endif
    do i = 1, d
       wblk(slot)%vals(voff + i) = hbuf(t)%val(i)
    enddo
    wblk(slot)%nvals = voff + d
    nsv = 0_8
    do j = 1, d
       if (hbuf(t)%sval(j) /= 0.d0) nsv = nsv + 1_8
    enddo
    soff = wblk(slot)%ns2
    call h_store_grow_s2(slot, soff + nsv)
    if (h_store_writer_failed()) then
       ok = .false.
       return
    endif
    wblk(slot)%s2n(rl) = int(nsv, c_int32_t)
    i = 0_8
    do j = 1, d
       if (hbuf(t)%sval(j) /= 0.d0) then
          wblk(slot)%s2c(soff + i + 1_8) = int(hbuf(t)%col(j), c_int32_t)
          wblk(slot)%s2v(soff + i + 1_8) = hbuf(t)%sval(j)
          i = i + 1_8
       endif
    enddo
    wblk(slot)%ns2 = soff + i
    w_nnz = w_nnz + d
    w_s2 = w_s2 + i
    w_rows = w_rows + 1_8
    wblk(slot)%ndone = wblk(slot)%ndone + 1
    w_hwm = max(w_hwm, h_store_held_bytes())
    retire = (wblk(slot)%ndone == wblk(slot)%nb)
    hbuf(t)%count = 0
    ok = .true.
  end subroutine h_store_flush_row_locked

  integer*8 function h_store_held_bytes()
    ! Retained bytes in every writer slot, including retired slots and
    ! per-row arrays.  Allocation capacities, not current row counts, are
    ! used so slot reuse cannot hide memory.
    integer :: i
    h_store_held_bytes = 0_8
    if (.not. allocated(wblk)) return
    do i = 1, f_win
       if (allocated(wblk(i)%roff)) h_store_held_bytes = h_store_held_bytes + 8_8*size(wblk(i)%roff, kind=8)
       if (allocated(wblk(i)%rlen)) h_store_held_bytes = h_store_held_bytes + 8_8*size(wblk(i)%rlen, kind=8)
       if (allocated(wblk(i)%deg)) h_store_held_bytes = h_store_held_bytes + 4_8*size(wblk(i)%deg, kind=8)
       if (allocated(wblk(i)%s2n)) h_store_held_bytes = h_store_held_bytes + 4_8*size(wblk(i)%s2n, kind=8)
       if (allocated(wblk(i)%Lrow)) h_store_held_bytes = h_store_held_bytes + size(wblk(i)%Lrow, kind=8)
       if (allocated(wblk(i)%dh)) h_store_held_bytes = h_store_held_bytes + 8_8*size(wblk(i)%dh, kind=8)
       if (allocated(wblk(i)%ds)) h_store_held_bytes = h_store_held_bytes + 8_8*size(wblk(i)%ds, kind=8)
       if (allocated(wblk(i)%cols)) h_store_held_bytes = h_store_held_bytes + size(wblk(i)%cols, kind=8)
       if (allocated(wblk(i)%vals)) h_store_held_bytes = h_store_held_bytes + 8_8*size(wblk(i)%vals, kind=8)
       if (allocated(wblk(i)%s2c)) h_store_held_bytes = h_store_held_bytes + 4_8*size(wblk(i)%s2c, kind=8)
       if (allocated(wblk(i)%s2v)) h_store_held_bytes = h_store_held_bytes + 8_8*size(wblk(i)%s2v, kind=8)
    enddo
  end function h_store_held_bytes

  integer*8 function h_store_current_bytes()
    ! Current retained store bytes, including per-thread buffers, block
    ! tables, writer slots and attached replay tiers.  Allocation gates use
    ! this so successive growth cannot each pass against the full budget.
    integer :: i
    integer*8 :: nm

    h_store_current_bytes = h_store_held_bytes()
    if (allocated(hbuf)) then
       do i = 1, size(hbuf)
          if (allocated(hbuf(i)%row)) h_store_current_bytes = h_store_current_bytes + 4_8*size(hbuf(i)%row, kind=8)
          if (allocated(hbuf(i)%col)) h_store_current_bytes = h_store_current_bytes + 4_8*size(hbuf(i)%col, kind=8)
          if (allocated(hbuf(i)%val)) h_store_current_bytes = h_store_current_bytes + 8_8*size(hbuf(i)%val, kind=8)
          if (allocated(hbuf(i)%sval)) h_store_current_bytes = h_store_current_bytes + 8_8*size(hbuf(i)%sval, kind=8)
       enddo
    endif
    if (allocated(deg)) h_store_current_bytes = h_store_current_bytes + 4_8*size(deg, kind=8)
    if (allocated(hrowcount)) h_store_current_bytes = h_store_current_bytes + 4_8*size(hrowcount, kind=8)
    if (allocated(hcursor)) h_store_current_bytes = h_store_current_bytes + 4_8*size(hcursor, kind=8)
    if (allocated(hsr_row_start)) h_store_current_bytes = h_store_current_bytes + 8_8*size(hsr_row_start, kind=8)
    if (allocated(hsr_col)) h_store_current_bytes = h_store_current_bytes + 4_8*size(hsr_col, kind=8)
    if (allocated(hsr_val)) h_store_current_bytes = h_store_current_bytes + 8_8*size(hsr_val, kind=8)
    if (allocated(hsr_sval)) h_store_current_bytes = h_store_current_bytes + 8_8*size(hsr_sval, kind=8)
    if (allocated(hsr_diag_h)) h_store_current_bytes = h_store_current_bytes + 8_8*size(hsr_diag_h, kind=8)
    if (allocated(hsr_diag_s2)) h_store_current_bytes = h_store_current_bytes + 8_8*size(hsr_diag_s2, kind=8)
    if (allocated(f_tab)) h_store_current_bytes = h_store_current_bytes + 8_8*size(f_tab, kind=8)
    if (allocated(f_voff)) h_store_current_bytes = h_store_current_bytes + 8_8*size(f_voff, kind=8)
    if (allocated(f_soff)) h_store_current_bytes = h_store_current_bytes + 8_8*size(f_soff, kind=8)

    nm = max(f_blk_rows, 1_8)
    if (c_associated(p_rs)) h_store_current_bytes = h_store_current_bytes + h_store_al(8_8*nm)
    if (c_associated(p_rl)) h_store_current_bytes = h_store_current_bytes + h_store_al(8_8*nm)
    if (c_associated(p_deg)) h_store_current_bytes = h_store_current_bytes + h_store_al(4_8*nm)
    if (c_associated(p_L)) h_store_current_bytes = h_store_current_bytes + h_store_al(nm)
    if (c_associated(p_dh)) h_store_current_bytes = h_store_current_bytes + h_store_al(8_8*nm)
    if (c_associated(p_ds)) h_store_current_bytes = h_store_current_bytes + h_store_al(8_8*nm)
    if (c_associated(p_s2n)) h_store_current_bytes = h_store_current_bytes + h_store_al(4_8*nm)
    if (c_associated(p_cols)) h_store_current_bytes = h_store_current_bytes + max(f_max_c, DIRECT_ALIGN)
    if (c_associated(p_vals)) h_store_current_bytes = h_store_current_bytes + max(f_max_v, DIRECT_ALIGN)
    if (c_associated(p_s2c)) h_store_current_bytes = h_store_current_bytes + max(f_max_s2, DIRECT_ALIGN)
    if (c_associated(p_s2v)) h_store_current_bytes = h_store_current_bytes + max(f_max_s2, DIRECT_ALIGN)
  end function h_store_current_bytes

  subroutine h_store_grow_cols(slot, n)
    ! x2 growth of a slot's Elias-Fano byte stream (integer*8 bounds).
    integer, intent(in) :: slot
    integer*8, intent(in) :: n
    integer*8 :: cap, c
    integer :: ios
    integer(c_int8_t), allocatable :: nc(:)
    ! A slot's payload buffers start UNALLOCATED (h_store_slot_open
    ! allocates only the per-row ones), so this is a test, not a size():
    ! the single-pass map build is the first builder that completes a row.
    c = 0_8
    if (allocated(wblk(slot)%cols)) c = size(wblk(slot)%cols, kind=8)
    if (n <= c) return
    cap = max(2_8*c, h_store_al(n))
    if (.not. h_store_alloc_allowed(cap)) then
       call h_store_set_writer_fail(.true.)
       call h_store_set_writer_disabled(.true.)
       return
    endif
    allocate(nc(1:cap), stat=ios)
    if (ios /= 0) then
       call h_store_set_writer_fail(.true.)
       call h_store_set_writer_disabled(.true.)
       return
    endif
    if (c > 0_8) nc(1:c) = wblk(slot)%cols
    nc(c + 1_8:cap) = 0_c_int8_t
    w_hwm = max(w_hwm, h_store_held_bytes() + cap)
    if (allocated(wblk(slot)%cols)) deallocate(wblk(slot)%cols)
    call move_alloc(nc, wblk(slot)%cols)
    w_hwm = max(w_hwm, h_store_held_bytes())
  end subroutine h_store_grow_cols

  subroutine h_store_grow_vals(slot, n)
    integer, intent(in) :: slot
    integer*8, intent(in) :: n
    integer*8 :: cap, c
    integer :: ios
    double precision, allocatable :: nv(:)
    c = 0_8
    if (allocated(wblk(slot)%vals)) c = size(wblk(slot)%vals, kind=8)
    if (n <= c) return
    cap = max(2_8*c, h_store_al(8_8*n)/8_8)
    if (.not. h_store_alloc_allowed(8_8*cap)) then
       call h_store_set_writer_fail(.true.)
       call h_store_set_writer_disabled(.true.)
       return
    endif
    allocate(nv(1:cap), stat=ios)
    if (ios /= 0) then
       call h_store_set_writer_fail(.true.)
       call h_store_set_writer_disabled(.true.)
       return
    endif
    if (c > 0_8) nv(1:c) = wblk(slot)%vals
    nv(c + 1_8:cap) = 0.d0
    w_hwm = max(w_hwm, h_store_held_bytes() + 8_8*cap)
    if (allocated(wblk(slot)%vals)) deallocate(wblk(slot)%vals)
    call move_alloc(nv, wblk(slot)%vals)
    w_hwm = max(w_hwm, h_store_held_bytes())
  end subroutine h_store_grow_vals

  subroutine h_store_grow_s2(slot, n)
    integer, intent(in) :: slot
    integer*8, intent(in) :: n
    integer*8 :: cap, c
    integer :: ios
    integer(c_int32_t), allocatable :: nc(:)
    double precision, allocatable :: nv(:)
    c = 0_8
    if (allocated(wblk(slot)%s2c)) c = size(wblk(slot)%s2c, kind=8)
    if (n <= c) return
    cap = max(2_8*c, h_store_al(4_8*n)/4_8)
    if (.not. h_store_alloc_allowed(8_8*cap + 4_8*cap)) then
       call h_store_set_writer_fail(.true.)
       call h_store_set_writer_disabled(.true.)
       return
    endif
    allocate(nc(1:cap), nv(1:cap), stat=ios)
    if (ios /= 0) then
       call h_store_set_writer_fail(.true.)
       call h_store_set_writer_disabled(.true.)
       return
    endif
    if (c > 0_8) then
       nc(1:c) = wblk(slot)%s2c
       nv(1:c) = wblk(slot)%s2v
    endif
    nc(c + 1_8:cap) = 0_c_int32_t
    nv(c + 1_8:cap) = 0.d0
    w_hwm = max(w_hwm, h_store_held_bytes() + 12_8*cap)
    if (allocated(wblk(slot)%s2c)) deallocate(wblk(slot)%s2c, wblk(slot)%s2v)
    call move_alloc(nc, wblk(slot)%s2c)
    call move_alloc(nv, wblk(slot)%s2v)
    w_hwm = max(w_hwm, h_store_held_bytes())
  end subroutine h_store_grow_s2

  subroutine h_store_block_retire(b)
    ! Write block b at the current end of the file and record it in the
    ! block table.  Each section goes at the offset h_store_blk_geom
    ! gives, so the alignment padding stays a sparse hole (zero) that the
    ! aligned reads of the direct tier read back as zeros.
    !
    ! The whole body runs inside the writer critical, positioned writes
    ! included: w_unit is a single shared Fortran unit, and a Fortran
    ! stream unit is not a reentrant object -- concurrent positioned
    ! writes on it from two threads are not defined.  The previous version
    ! took only the offset/block-table allocation under the critical and
    ! wrote outside it, which was safe only because every builder until now
    ! had one writer at a time (map mode at one thread); the Cholesky
    ! gather makes block retirement concurrent by construction, so the
    ! whole sequence is serialised here.  Cost: the writer's I/O is
    ! serialised too, which is what a single output stream is anyway.
    integer, intent(in) :: b
    integer*8 :: nb, ncols, nvals, ns2, o_rs, o_rl, o_deg, o_L, o_dh
    integer*8 :: o_ds, o_s2n, o_cols, o_vals, o_s2c, o_s2v, blen, base, i
    integer :: slot, ios
    !$OMP CRITICAL(store_h_writer)
    slot = h_store_slot(b)
    if (slot /= 0) then
       nb = wblk(slot)%nb
       ncols = wblk(slot)%ncols
       nvals = wblk(slot)%nvals
       ns2 = wblk(slot)%ns2
       call h_store_blk_geom(nb, ncols, nvals, ns2, o_rs, o_rl, o_deg, o_L, &
            o_dh, o_ds, o_s2n, o_cols, o_vals, o_s2c, o_s2v, blen)
       base = w_cur_off
       w_cur_off = w_cur_off + blen
       i = BLK_REC*(int(b, 8) - 1_8)
       f_tab(i + 1_8) = base
       f_tab(i + 2_8) = blen
       f_tab(i + 3_8) = nb
       f_tab(i + 4_8) = ncols
       f_tab(i + 5_8) = nvals
       f_tab(i + 6_8) = ns2
       f_tab(i + 7_8) = wblk(slot)%r0
       f_tab(i + 8_8) = 0_8
       ios = 0
       if (ios == 0) write(w_unit, pos=base + o_rs + 1_8, iostat=ios) wblk(slot)%roff(1:nb)
       if (ios /= 0) call h_store_io_fail('rowstart', ios)
       if (ios == 0) write(w_unit, pos=base + o_rl + 1_8, iostat=ios) wblk(slot)%rlen(1:nb)
       if (ios /= 0) call h_store_io_fail('rowlen', ios)
       if (ios == 0) write(w_unit, pos=base + o_deg + 1_8, iostat=ios) wblk(slot)%deg(1:nb)
       if (ios /= 0) call h_store_io_fail('deg', ios)
       if (ios == 0) write(w_unit, pos=base + o_L + 1_8, iostat=ios) wblk(slot)%Lrow(1:nb)
       if (ios /= 0) call h_store_io_fail('L', ios)
       if (ios == 0) write(w_unit, pos=base + o_dh + 1_8, iostat=ios) wblk(slot)%dh(1:nb)
       if (ios /= 0) call h_store_io_fail('diag_h', ios)
       if (ios == 0) write(w_unit, pos=base + o_ds + 1_8, iostat=ios) wblk(slot)%ds(1:nb)
       if (ios /= 0) call h_store_io_fail('diag_s2', ios)
       if (ios == 0) write(w_unit, pos=base + o_s2n + 1_8, iostat=ios) wblk(slot)%s2n(1:nb)
       if (ios /= 0) call h_store_io_fail('s2cnt', ios)
       if (ncols > 0_8) then
          if (ios == 0) write(w_unit, pos=base + o_cols + 1_8, iostat=ios) wblk(slot)%cols(1:ncols)
          if (ios /= 0) call h_store_io_fail('cols', ios)
       endif
       if (nvals > 0_8) then
          if (ios == 0) write(w_unit, pos=base + o_vals + 1_8, iostat=ios) wblk(slot)%vals(1:nvals)
          if (ios /= 0) call h_store_io_fail('vals', ios)
       endif
       if (ns2 > 0_8) then
          if (ios == 0) write(w_unit, pos=base + o_s2c + 1_8, iostat=ios) wblk(slot)%s2c(1:ns2)
          if (ios /= 0) call h_store_io_fail('s2_col', ios)
          if (ios == 0) write(w_unit, pos=base + o_s2v + 1_8, iostat=ios) wblk(slot)%s2v(1:ns2)
          if (ios /= 0) call h_store_io_fail('s2_val', ios)
       endif
        if (h_store_writer_failed()) then
           w_cur_off = base
           f_tab(i + 1_8:i + 8_8) = 0_8
        else
           w_max_blk = max(w_max_blk, blen)
           w_max_c = max(w_max_c, h_store_al(ncols))
           w_max_v = max(w_max_v, h_store_al(8_8*nvals))
           w_max_s2 = max(w_max_s2, h_store_al(8_8*ns2))
           wblk(slot)%b = 0
           wblk(slot)%nb = 0_8
           wblk(slot)%ncols = 0_8
           wblk(slot)%nvals = 0_8
           wblk(slot)%ns2 = 0_8
           wblk(slot)%ndone = 0
        endif
    endif
    !$OMP END CRITICAL(store_h_writer)
  end subroutine h_store_block_retire

  subroutine h_store_writer_finish(ok)
    ! Finalize and publish a completed store, or abandon it without
    ! stopping the Davidson walk.  All write and close failures are sticky.
    logical, intent(out) :: ok
    integer*8 :: hdr(HDR_I64), magic_i, off_tab, len_tab, total, fsize
    character(len=8) :: magic
    integer :: ios, i, pend
    integer(c_int8_t) :: z(1)
    ok = .false.
    if (h_store_writer_stopped()) then
       if (w_unit_open) then
          close(w_unit, iostat=ios)
          w_unit = -1
          w_unit_open = .false.
          if (ios /= 0) call h_store_io_fail('close', ios)
       endif
       h_stream = .false.
       call h_store_set_writer_disabled(.true.)
       call h_store_unlink_best(h_part_path)
       return
    endif
    pend = 0
    do i = 1, f_win
       if (wblk(i)%b /= 0) pend = pend + 1
    enddo
    if (pend /= 0) then
       write(6,'(A,I0,A)') 'store_h: ', pend, &
            ' block(s) never completed -- abandoning partial store'
       if (w_unit_open) then
          close(w_unit, iostat=ios)
          w_unit = -1
          w_unit_open = .false.
       endif
       h_stream = .false.
       call h_store_set_writer_disabled(.true.)
       call h_store_unlink_best(h_part_path)
       return
    endif
    if (w_rows /= f_ndet) then
       write(6,'(A,I0,A,I0,A)') 'store_h: row coverage ', w_rows, &
            ' /= ', f_ndet, ' -- abandoning incomplete store'
       if (w_unit_open) then
          close(w_unit, iostat=ios)
          w_unit = -1
          w_unit_open = .false.
       endif
       h_stream = .false.
       call h_store_set_writer_disabled(.true.)
       call h_store_unlink_best(h_part_path)
       return
    endif
    len_tab = BLK_REC*8_8*f_nblocks
    off_tab = h_store_al(w_cur_off)
    total = h_store_al(off_tab + len_tab)
    f_off_btab = off_tab
    f_len_btab = len_tab
    f_total_bytes = total
    f_nnz = w_nnz
    f_s2_nnz = w_s2
    f_max_blk = w_max_blk
    f_max_c = w_max_c
    f_max_v = w_max_v
    f_max_s2 = w_max_s2
    z = 0_c_int8_t
    ios = 0
    if (ios == 0) write(w_unit, pos=total, iostat=ios) z
    if (ios == 0) write(w_unit, pos=off_tab + 1_8, iostat=ios) f_tab(1:BLK_REC*f_nblocks)
    if (ios /= 0) call h_store_io_fail('block table', ios)
    if (w_unit_open) then
       close(w_unit, iostat=ios)
       w_unit = -1
       w_unit_open = .false.
       if (ios /= 0) call h_store_io_fail('close', ios)
    endif
    if (h_store_writer_failed()) then
       call h_store_set_writer_disabled(.true.)
       h_stream = .false.
       call h_store_unlink_best(h_part_path)
       return
    endif
    inquire(file=trim(h_part_path), size=fsize)
    if (fsize /= total) then
       write(6,'(A,I0,A,I0,A)') 'store_h: temporary size ', fsize, ' /= ', total, ' -- abandoning store'
       call h_store_set_writer_fail(.true.)
       call h_store_set_writer_disabled(.true.)
       h_stream = .false.
       call h_store_unlink_best(h_part_path)
       return
    endif
    open(newunit=w_unit, file=trim(h_part_path), access='stream', &
         form='unformatted', status='old', action='readwrite', iostat=ios)
    if (ios /= 0) then
       write(6,'(A,A)') 'store_h: cannot reopen temporary store ', trim(h_part_path)
       call h_store_set_writer_fail(.true.)
       call h_store_set_writer_disabled(.true.)
       h_stream = .false.
       call h_store_unlink_best(h_part_path)
       return
    endif
    w_unit_open = .true.
    if (.not. h_store_validate_geometry(total, fsize, w_unit, .true.)) then
       write(6,'(A)') 'store_h: invalid block geometry -- abandoning store'
       close(w_unit, iostat=ios)
       w_unit = -1
       w_unit_open = .false.
       call h_store_set_writer_fail(.true.)
       call h_store_set_writer_disabled(.true.)
       h_stream = .false.
       call h_store_unlink_best(h_part_path)
       return
    endif
    magic = 'QPRFMT03'
    magic_i = transfer(magic, magic_i)
    hdr = 0_8
    hdr(1) = magic_i
    hdr(2) = int(FMT_VERSION, 8)
    hdr(3) = f_ndet
    hdr(4) = w_nnz
    hdr(5) = int(f_nint, 8)
    hdr(6) = int(f_nst, 8)
    hdr(7) = total
    hdr(8) = f_nblocks
    hdr(9) = f_blk_rows
    hdr(10) = off_tab
    hdr(11) = len_tab
    hdr(12) = w_s2
    hdr(13) = w_max_blk
    hdr(14) = w_max_c
    hdr(15) = w_max_v
    hdr(16) = w_max_s2
    hdr(17) = int(f_repr, 8)
    hdr(18) = h_det_fp
    hdr(19) = h_generation
    ios = 0
    if (ios == 0) write(w_unit, pos=1_8, iostat=ios) hdr
    if (ios /= 0) call h_store_io_fail('header', ios)
    if (w_unit_open) then
       close(w_unit, iostat=ios)
       w_unit = -1
       w_unit_open = .false.
       if (ios /= 0) call h_store_io_fail('close', ios)
    endif
    h_stream = .false.
    if (h_store_writer_failed()) then
       call h_store_unlink_best(h_part_path)
       return
    endif
    call h_store_rename(h_part_path, h_file_path)
    if (h_store_writer_failed()) then
       call h_store_set_writer_disabled(.true.)
       call h_store_unlink_best(h_part_path)
       return
    endif
    h_replay_allowed = .true.
    h_attempt_published = .true.
    write(6,'(A,A,A,I0,A,I0,A,I0)') 'store_h: wrote ', trim(h_file_path), &
         ' blocks=', f_nblocks, ' nnz=', w_nnz, ' bytes=', total
    write(6,'(A,F10.3,A,I0,A,I0)') 'store_h: writer retained slot high-water = ', &
         dble(w_hwm)/1048576.d0, ' MB, window = ', f_win, &
         ' blocks, block span max = ', w_max_blk
    write(6,'(A,F10.3,A)') 'store_h: build time = ', &
         omp_get_wtime() - h_t_build, ' s'
    ok = .true.
  end subroutine h_store_writer_finish

  ! ------------------------------------------------------------------
  ! Reader: header, block table, three tiers
  ! ------------------------------------------------------------------

  logical function h_store_validate_header(actual_bytes)
    ! Header-only checks, before the block table is allocated.  In
    ! particular, nblocks must cover exactly N_det rows; a small nblocks
    ! value must never turn into a small allocation and a partial replay.
    integer*8, intent(in) :: actual_bytes
    integer*8 :: expected_blocks, request_bytes

    h_store_validate_header = .false.
    if (actual_bytes < 256_8) return
    if (actual_bytes > huge(1_8)/2_8) return
    if (f_ndet <= 0_8 .or. f_ndet > N_DET_INDEX_MAX) return
    if (f_blk_rows /= int(BLK_ROWS, 8)) return
    if (.not. h_store_loader_request(f_nblocks, request_bytes)) return
    expected_blocks = (f_ndet + int(BLK_ROWS, 8) - 1_8)/int(BLK_ROWS, 8)
    if (f_nblocks /= expected_blocks .or. f_nblocks < 1_8) return
    if (f_len_btab /= int(BLK_REC, 8)*8_8*f_nblocks) return
    if (f_off_btab < SECTION_ALIGN .or. f_off_btab > actual_bytes) return
    if (f_len_btab > actual_bytes - f_off_btab) return
    if (f_total_bytes /= actual_bytes) return
    if (f_nnz < 0_8 .or. f_s2_nnz < 0_8) return
    if (f_max_blk < 0_8 .or. f_max_c < 0_8 .or. &
        f_max_v < 0_8 .or. f_max_s2 < 0_8) return
    h_store_validate_header = .true.
  end function h_store_validate_header

  logical function h_store_validate_geometry(total_bytes, actual_bytes, unit, for_write)
    ! Validate the complete block table and, for a readable input file,
    ! its per-row metadata.  Physical block retirement order is irrelevant:
    ! sorting by file offset must reconstruct one gap-free payload region.
    integer*8, intent(in) :: total_bytes, actual_bytes
    integer, intent(in), optional :: unit
    logical, intent(in), optional :: for_write
    integer*8 :: i, base, span, rows, ncols, nvals, ns2, first, blen
    integer*8 :: o_rs, o_rl, o_deg, o_L, o_dh, o_ds, o_s2n
    integer*8 :: o_cols, o_vals, o_s2c, o_s2v
    integer*8 :: total_rows, total_vals, total_s2, expected_first, expected_rows
    integer*8 :: max_blk, max_c, max_v, max_s2, cursor
    integer*8, allocatable :: sort_base(:), sort_span(:), tmp_base(:), tmp_span(:)
    integer(c_int32_t) :: deg(BLK_ROWS), s2n(BLK_ROWS)
    integer(c_int8_t) :: lrow(BLK_ROWS)
    integer*8 :: roff(BLK_ROWS), rlen(BLK_ROWS)
    integer*8 :: sum_deg, sum_s2, next_off, lowB, d
    integer :: ios, j
    logical :: valid, writing

    h_store_validate_geometry = .false.
    writing = .false.
    if (present(for_write)) writing = for_write
    if (total_bytes /= actual_bytes) return
    if (.not. h_store_validate_header(actual_bytes)) return
    if (.not. h_store_alloc_allowed(32_8*f_nblocks)) then
       if (writing) then
          call h_store_set_writer_fail(.true.)
          call h_store_set_writer_disabled(.true.)
       else
          h_tier_fail = .true.
       endif
       return
    endif
    allocate(sort_base(f_nblocks), sort_span(f_nblocks), &
         tmp_base(f_nblocks), tmp_span(f_nblocks), stat=ios)
    if (ios /= 0) then
       if (writing) then
          call h_store_set_writer_fail(.true.)
          call h_store_set_writer_disabled(.true.)
       else
          h_tier_fail = .true.
       endif
       return
    endif

    valid = .true.
    total_rows = 0_8
    total_vals = 0_8
    total_s2 = 0_8
    max_blk = 0_8
    max_c = 0_8
    max_v = 0_8
    max_s2 = 0_8
    do i = 1_8, f_nblocks
       base = f_tab(BLK_REC*(i - 1_8) + 1_8)
       span = f_tab(BLK_REC*(i - 1_8) + 2_8)
       rows = f_tab(BLK_REC*(i - 1_8) + 3_8)
       ncols = f_tab(BLK_REC*(i - 1_8) + 4_8)
       nvals = f_tab(BLK_REC*(i - 1_8) + 5_8)
       ns2 = f_tab(BLK_REC*(i - 1_8) + 6_8)
       first = f_tab(BLK_REC*(i - 1_8) + 7_8)
       sort_base(i) = base
       sort_span(i) = span
       expected_first = (i - 1_8)*f_blk_rows + 1_8
       if (first /= expected_first) then
          valid = .false.
       else
          expected_rows = min(f_blk_rows, f_ndet - first + 1_8)
          if (rows /= expected_rows) valid = .false.
       endif
       if (rows < 1_8 .or. rows > f_blk_rows) valid = .false.
       if (first < 1_8 .or. first > f_ndet) then
          valid = .false.
       else if (rows > f_ndet - first + 1_8) then
          valid = .false.
       endif
       if (ncols < 0_8 .or. nvals < 0_8 .or. ns2 < 0_8) valid = .false.
       if (ncols > actual_bytes .or. nvals > actual_bytes/8_8 .or. &
           ns2 > actual_bytes/12_8) valid = .false.
       if (base < SECTION_ALIGN .or. mod(base, DIRECT_ALIGN) /= 0_8) valid = .false.
       if (span <= 0_8 .or. mod(span, DIRECT_ALIGN) /= 0_8) valid = .false.
       if (base > f_off_btab) then
          valid = .false.
       else if (span > f_off_btab - base) then
          valid = .false.
       endif
       if (rows >= 1_8 .and. rows <= f_blk_rows .and. &
           ncols >= 0_8 .and. nvals >= 0_8 .and. ns2 >= 0_8 .and. &
           ncols <= actual_bytes .and. nvals <= actual_bytes/8_8 .and. &
           ns2 <= actual_bytes/12_8) then
          call h_store_blk_geom(rows, ncols, nvals, ns2, o_rs, o_rl, o_deg, o_L, &
               o_dh, o_ds, o_s2n, o_cols, o_vals, o_s2c, o_s2v, blen)
          if (blen /= span) valid = .false.
          max_blk = max(max_blk, span)
          max_c = max(max_c, h_store_al(ncols))
          max_v = max(max_v, h_store_al(8_8*nvals))
          max_s2 = max(max_s2, h_store_al(8_8*ns2))
       else
          valid = .false.
       endif
       if (rows > 0_8 .and. total_rows <= f_ndet - rows) then
          total_rows = total_rows + rows
       else
          valid = .false.
       endif
       if (nvals >= 0_8 .and. total_vals <= f_nnz - nvals) then
          total_vals = total_vals + nvals
       else
          valid = .false.
       endif
       if (ns2 >= 0_8 .and. total_s2 <= f_s2_nnz - ns2) then
          total_s2 = total_s2 + ns2
       else
          valid = .false.
       endif
    enddo
    if (total_rows /= f_ndet .or. total_vals /= f_nnz .or. total_s2 /= f_s2_nnz) valid = .false.
    if (max_blk /= f_max_blk .or. max_c /= f_max_c .or. &
        max_v /= f_max_v .or. max_s2 /= f_max_s2) valid = .false.
    if (.not. valid) return

    call h_store_sort_intervals(sort_base, sort_span, tmp_base, tmp_span, 1, int(f_nblocks, 4))
    cursor = SECTION_ALIGN
    do i = 1_8, f_nblocks
       if (sort_base(i) /= cursor) valid = .false.
       if (sort_span(i) <= 0_8 .or. sort_base(i) > f_off_btab - sort_span(i)) then
          valid = .false.
       else
          cursor = sort_base(i) + sort_span(i)
       endif
    enddo
    if (cursor > f_off_btab) valid = .false.
    if (.not. valid) return

    if (present(unit)) then
       do i = 1_8, f_nblocks
          base = f_tab(BLK_REC*(i - 1_8) + 1_8)
          rows = f_tab(BLK_REC*(i - 1_8) + 3_8)
          ncols = f_tab(BLK_REC*(i - 1_8) + 4_8)
          nvals = f_tab(BLK_REC*(i - 1_8) + 5_8)
          ns2 = f_tab(BLK_REC*(i - 1_8) + 6_8)
          call h_store_blk_geom(rows, ncols, nvals, ns2, o_rs, o_rl, o_deg, o_L, &
               o_dh, o_ds, o_s2n, o_cols, o_vals, o_s2c, o_s2v, blen)
          read(unit, pos=base + o_deg + 1_8, iostat=ios) deg(1:int(rows, 4))
          if (ios == 0) read(unit, pos=base + o_s2n + 1_8, iostat=ios) s2n(1:int(rows, 4))
          if (ios == 0) read(unit, pos=base + o_L + 1_8, iostat=ios) lrow(1:int(rows, 4))
          if (ios == 0) read(unit, pos=base + o_rs + 1_8, iostat=ios) roff(1:int(rows, 4))
          if (ios == 0) read(unit, pos=base + o_rl + 1_8, iostat=ios) rlen(1:int(rows, 4))
          if (ios /= 0) then
             if (writing) then
                call h_store_set_writer_fail(.true.)
                call h_store_set_writer_disabled(.true.)
             else if (h_replay_allowed) then
                h_tier_fail = .true.
             endif
             return
          endif
          sum_deg = 0_8
          sum_s2 = 0_8
          next_off = 0_8
          do j = 1, int(rows, 4)
             d = int(deg(j), 8)
             if (d < 0_8 .or. int(s2n(j), 8) < 0_8 .or. &
                 roff(j) < 0_8 .or. rlen(j) < 0_8 .or. &
                 lrow(j) < 0_c_int8_t .or. lrow(j) > 63_c_int8_t) valid = .false.
             if (roff(j) /= next_off) valid = .false.
             if (next_off > ncols) then
                valid = .false.
             else if (rlen(j) > ncols - next_off) then
                valid = .false.
             else
                next_off = next_off + rlen(j)
             endif
             lowB = (d*int(lrow(j), 8) + 7_8)/8_8
             if (d > 0_8) then
                if (rlen(j) <= lowB) valid = .false.
             else if (rlen(j) /= 0_8) then
                valid = .false.
             endif
             sum_deg = sum_deg + d
             sum_s2 = sum_s2 + int(s2n(j), 8)
          enddo
          if (next_off /= ncols .or. sum_deg /= nvals .or. sum_s2 /= ns2) valid = .false.
          if (.not. valid) return
       enddo
    endif
    h_store_validate_geometry = .true.
  end function h_store_validate_geometry

  recursive subroutine h_store_sort_intervals(base, span, tmp_base, tmp_span, first, last)
    ! Merge sort block intervals by their physical file offset.  The
    ! table itself stays in determinant-block order for replay.
    integer*8, intent(inout) :: base(:), span(:), tmp_base(:), tmp_span(:)
    integer, intent(in) :: first, last
    integer :: mid, i, j, k

    if (first >= last) return
    mid = first + (last - first)/2
    call h_store_sort_intervals(base, span, tmp_base, tmp_span, first, mid)
    call h_store_sort_intervals(base, span, tmp_base, tmp_span, mid + 1, last)
    i = first
    j = mid + 1
    do k = first, last
       if (i > mid) then
          tmp_base(k) = base(j)
          tmp_span(k) = span(j)
          j = j + 1
       else if (j > last) then
          tmp_base(k) = base(i)
          tmp_span(k) = span(i)
          i = i + 1
       else if (base(i) <= base(j)) then
          tmp_base(k) = base(i)
          tmp_span(k) = span(i)
          i = i + 1
       else
          tmp_base(k) = base(j)
          tmp_span(k) = span(j)
          j = j + 1
       endif
    enddo
    base(first:last) = tmp_base(first:last)
    span(first:last) = tmp_span(first:last)
  end subroutine h_store_sort_intervals

  logical function h_store_load_formatr(N_st, N_det_in, N_int, repr_in)
    ! Read and check the header of a Format R version 5 file, load the
    ! block table, arm the replay tier.  Returns .false., after saying
    ! why, when the file is not the one for this expansion, was written
    ! by the other integral representation, or carries another
    ! determinant-set fingerprint: the file is stale, the caller walks on
    ! the fly and the next build rewrites it.  A tier attach failure
    ! (mmap, open, allocation) also returns .false., but sets h_tier_fail
    ! instead: the caller walks for the rest of this call and the file is
    ! never deleted or rewritten on a tier failure.  Versions 1--4 are
    ! refused by name and are never misread.
    integer, intent(in) :: N_st, repr_in
    integer(size_t), intent(in) :: N_det_in, N_int
    integer*8 :: hdr(HDR_I64), magic1_i, magic_i, magic2_i
    character(len=8) :: magic, magic1, magic2
    integer :: u, ios, ierr
    integer*8 :: fsize, request_bytes
    integer(c_int) :: rc, g_fd
    double precision :: t0, t1

    h_store_load_formatr = .false.
    t0 = omp_get_wtime()
    ! The streaming builder reloads the file it has just written
    ! (h_store_apply_finish), and the writer still owns the block table, the
    ! reorder window and the tier descriptors at that point: release them
    ! before the reader allocates, or the allocation of f_tab below fails on
    ! an already-allocated variable.  Idempotent, and a no-op on the
    ! h_store_maybe_begin path where no writer ever armed.
    call h_store_free_tiers()
    open(newunit=u, file=trim(h_file_path), access='stream', &
         form='unformatted', status='old', action='read', iostat=ios)
    if (ios /= 0) then
       write(6,'(A,A)') 'store_h: cannot open store file ', trim(h_file_path)
       h_tier_fail = .true.
       return
    endif
    inquire(file=trim(h_file_path), size=fsize)
    if (fsize < 0_8) then
       write(6,'(A,A)') 'store_h: cannot determine store file size ', trim(h_file_path)
       h_tier_fail = .true.
       close(u)
       return
    endif
    read(u, iostat=ios) hdr
    if (ios /= 0) then
       write(6,'(A,A)') 'store_h: header read failed in ', trim(h_file_path)
       if (h_replay_allowed) h_tier_fail = .true.
       close(u)
       return
    endif
    magic1 = 'QPRFMT01'
    magic1_i = transfer(magic1, magic1_i)
    magic2 = 'QPRFMT02'
    magic2_i = transfer(magic2, magic2_i)
    magic = 'QPRFMT03'
    magic_i = transfer(magic, magic_i)
    if (hdr(1) == magic1_i) then
       write(6,'(A,A,A)') 'store_h: ', trim(h_file_path), &
            ' is a version 1 (QPRFMT01) file, which this code does not '// &
            'read -- choose another davidson_keywords/store_h_file or delete it'
       if (h_replay_allowed) h_tier_fail = .true.
       close(u)
       return
    endif
    if (hdr(1) == magic2_i) then
       write(6,'(A,A,A)') 'store_h: ', trim(h_file_path), &
            ' is a version 2 (QPRFMT02) file, which carries no '// &
            'integral-representation tag -- this code does not read it; '// &
            'choose another davidson_keywords/store_h_file or delete it'
       if (h_replay_allowed) h_tier_fail = .true.
       close(u)
       return
    endif
    if (hdr(1) /= magic_i) then
       write(6,'(A,A)') 'store_h: not a Format R file: ', trim(h_file_path)
       if (h_replay_allowed) h_tier_fail = .true.
       close(u)
       return
    endif
    if (hdr(2) /= int(FMT_VERSION, 8)) then
       write(6,'(A,I0,A,I0)') 'store_h: file version ', hdr(2), &
            ' /= ', FMT_VERSION
       if (h_replay_allowed) h_tier_fail = .true.
       close(u)
       return
    endif
    if (hdr(3) /= int(N_det_in, 8) .or. hdr(5) /= int(N_int, 8) .or. &
        hdr(6) /= int(N_st, 8)) then
       write(6,'(A,I0,A,I0,A,I0,A)') 'store_h: file tag N_det=', hdr(3), &
            ' N_int=', hdr(5), ' N_st=', hdr(6), &
            ' -- not this expansion, file ignored'
       if (h_replay_allowed) h_tier_fail = .true.
       close(u)
       return
    endif
    if (hdr(17) /= int(repr_in, 8)) then
       write(6,'(A,A,A,A,A)') 'store_h: ', trim(h_file_path), &
            ' was written by the '//trim(h_store_repr_name(int(hdr(17),4)))// &
            ' walk and this run walks the '//trim(h_store_repr_name(repr_in))// &
            ' -- file ignored, a new one is written'
       if (h_replay_allowed) h_tier_fail = .true.
       close(u)
       return
    endif
    if (hdr(18) /= h_det_fp) then
       write(6,'(A)') 'store_h: file written for a different '// &
            'determinant set (fingerprint) -- ignored, a new one is written'
       if (h_replay_allowed) h_tier_fail = .true.
       close(u)
       return
    endif
    if (h_replay_allowed .and. hdr(19) /= h_generation) then
       write(6,'(A)') 'store_h: file generation changed during load -- ignored'
       h_tier_fail = .true.
       close(u)
       return
    endif
    f_generation = hdr(19)
    f_ndet = hdr(3)
    f_nnz = hdr(4)
    f_nint = int(hdr(5))
    f_nst = int(hdr(6))
    f_total_bytes = hdr(7)
    f_nblocks = hdr(8)
    f_blk_rows = hdr(9)
    f_off_btab = hdr(10)
    f_len_btab = hdr(11)
    f_s2_nnz = hdr(12)
    f_max_blk = hdr(13)
    f_max_c = hdr(14)
    f_max_v = hdr(15)
    f_max_s2 = hdr(16)
    if (.not. h_store_loader_request(f_nblocks, request_bytes)) then
       write(6,'(A)') 'store_h: invalid store header -- block count overflow'
       if (h_replay_allowed) h_tier_fail = .true.
       close(u)
       call h_store_free_tiers()
       return
    endif
    if (.not. h_store_validate_header(fsize)) then
       write(6,'(A)') 'store_h: invalid store header -- file ignored'
       if (h_replay_allowed) h_tier_fail = .true.
       close(u)
       return
    endif
    if (.not. h_store_alloc_allowed(request_bytes)) then
       write(6,'(A,I0,A)') &
            'store_h: loader allocation exceeds memory budget: ', &
            request_bytes, ' bytes'
       h_tier_fail = .true.
       close(u)
       call h_store_free_tiers()
       return
    endif
    allocate(f_tab(int(BLK_REC, 8)*f_nblocks), f_voff(BLK_ROWS), &
         f_soff(BLK_ROWS), stat=ios)
    if (ios /= 0) then
       write(6,'(A,I0)') 'store_h: block table allocation failed, ios=', ios
       h_tier_fail = .true.
       close(u)
       call h_store_free_tiers()
       return
    endif
    read(u, pos=f_off_btab + 1_8, iostat=ios) f_tab
    if (ios /= 0) then
       write(6,'(A)') 'store_h: block table read failed'
       if (h_replay_allowed) h_tier_fail = .true.
       close(u)
       call h_store_free_tiers()
       return
    endif
    if (.not. h_store_validate_geometry(f_total_bytes, fsize, u)) then
       write(6,'(A)') 'store_h: invalid block geometry -- file ignored'
       if (h_replay_allowed) h_tier_fail = .true.
       close(u)
       call h_store_free_tiers()
       return
    endif
    close(u)
    if (.not. h_replay_allowed) return
    select case (h_io_req)
    case (IO_MMAP)
       call h_store_map_whole(ierr)
       if (ierr /= 0) then
          h_tier_fail = .true.
          write(6,'(A,A)') 'store_h: mmap failed on ', trim(h_file_path)
          return
       endif
       h_src_kind = HS_SRC_MMAP
    case (IO_DIRECT)
       ! Validate through a buffered descriptor, then prove that the
       ! O_DIRECT descriptor is the same inode.  pread itself is not
       ! valid on an unaligned O_DIRECT descriptor.
       g_fd = c_open3(trim(h_file_path)//c_null_char, O_RDONLY, 0)
       if (g_fd < 0) then
          h_tier_fail = .true.
          write(6,'(A,A)') 'store_h: buffered validation open failed on ', trim(h_file_path)
          return
       endif
       if (.not. h_store_fd_matches(g_fd)) then
          rc = c_close(g_fd)
          h_tier_fail = .true.
          write(6,'(A)') 'store_h: file generation changed on direct open'
          return
       endif
       f_fd = c_open_direct(trim(h_file_path)//c_null_char, O_RDONLY)
       if (f_fd < 0) then
          rc = c_close(g_fd)
          h_tier_fail = .true.
          write(6,'(A,A,A)') 'store_h: O_DIRECT open failed on ', &
               trim(h_file_path), ' -- use qp set davidson_keywords store_h_io 0'
          return
       endif
       if (c_same_file(g_fd, f_fd) == 0) then
          rc = c_close(g_fd)
          rc = c_close(f_fd)
          f_fd = -1
          h_tier_fail = .true.
          write(6,'(A)') 'store_h: file generation changed on direct open'
          return
       endif
       rc = c_close(g_fd)
       call h_store_tier_alloc(ierr)
       if (ierr /= 0) then
          h_tier_fail = .true.
          write(6,'(A,A,A,I0)') 'store_h: tier allocation failed on ', &
               trim(h_file_path), ' code ', ierr
          return
       endif
       h_src_kind = HS_SRC_DIRECT
    case default
       f_fd = c_open3(trim(h_file_path)//c_null_char, O_RDONLY, 0)
       if (f_fd < 0) then
          h_tier_fail = .true.
          write(6,'(A,A)') 'store_h: open failed on ', trim(h_file_path)
          return
       endif
       if (.not. h_store_fd_matches(f_fd)) then
          rc = c_close(f_fd)
          f_fd = -1
          h_tier_fail = .true.
          write(6,'(A)') 'store_h: file generation changed on buffered open'
          return
       endif
       call h_store_tier_alloc(ierr)
       if (ierr /= 0) then
          h_tier_fail = .true.
          write(6,'(A,A,A,I0)') 'store_h: tier allocation failed on ', &
               trim(h_file_path), ' code ', ierr
          return
       endif
       h_src_kind = HS_SRC_BUF
    end select
    h_state_i = HS_STATE_READY
    h_tag_ndet = int(N_det_in, 8)
    h_tag_nst = N_st
    h_tag_nint = int(N_int, 8)
    h_mode_i = HS_OFF
    h_hook_record = .false.
    t1 = omp_get_wtime()
    write(6,'(A,A,A,A,A,I0,A,I0,A,I0,A,F8.3)') 'store_h: load file=', &
         trim(h_file_path), ' io=', trim(h_io_name), ' nnz=', f_nnz, &
         ' bytes=', f_total_bytes, ' blocks=', f_nblocks, ' load_s=', t1-t0
    h_store_load_formatr = .true.
  end function h_store_load_formatr

  logical function h_store_fd_matches(fd)
    ! Compare the generation in the opened inode with the validated header.
    integer(c_int), intent(in) :: fd
    h_store_fd_matches = (c_fd_generation(fd) == f_generation)
  end function h_store_fd_matches

  subroutine h_store_map_whole(ierr)
    ! One read-only mapping of the whole file (the mmap tier).
    integer, intent(out) :: ierr
    integer(c_int) :: fd, rc
    integer*8 :: addr, n
    type(c_ptr) :: p
    ierr = 0
    fd = c_open3(trim(h_file_path)//c_null_char, O_RDONLY, 0)
    if (fd < 0) then
       ierr = 1
       return
    endif
    if (.not. h_store_fd_matches(fd)) then
       rc = c_close(fd)
       ierr = 3
       return
    endif
    n = f_total_bytes
    p = c_mmap(c_null_ptr, int(n, c_size_t), PROT_READ, MAP_PRIVATE, fd, 0_c_int64_t)
    addr = transfer(p, addr)
    rc = c_close(fd)
    if (addr == -1_8 .or. addr == 0_8) then
       ierr = 2
       return
    endif
    f_map = p
    f_map_len = n
  end subroutine h_store_map_whole

  type(c_ptr) function h_store_ptr_at(p, off)
    ! The c_ptr at byte offset off from p (mmap tier): the mapping holds
    ! every block, so a section is just an address.
    type(c_ptr), intent(in) :: p
    integer*8, intent(in) :: off
    integer*8 :: a
    a = transfer(p, a) + off
    h_store_ptr_at = transfer(a, p)
  end function h_store_ptr_at

  subroutine h_store_tier_alloc(ierr)
    ! 4 KiB aligned buffers for the buffered and O_DIRECT tiers, sized
    ! from the largest block payloads in the header and reused for every
    ! block: one block of buffers, not one per block.
    integer, intent(out) :: ierr
    integer(c_int) :: rc
    integer*8 :: nm, need, decode_max
    ierr = 0
    nm = max(f_blk_rows, 1_8)
    decode_max = max(1_8, f_max_v/8_8)
    if (.not. h_store_tier_request(nm, decode_max, need)) then
       write(6,'(A)') 'store_h: replay allocation size overflow'
       ierr = 12
       return
    endif
    if (.not. h_store_alloc_allowed(need)) then
       ierr = 12
       write(6,'(A,I0,A)') 'store_h: replay allocation exceeds memory budget: ', need, ' bytes'
       return
    endif
    rc = c_posix_memalign(p_rs, int(DIRECT_ALIGN, c_size_t), h_store_al(8_8*nm))
    if (rc /= 0) then; ierr = 1; return; endif
    rc = c_posix_memalign(p_rl, int(DIRECT_ALIGN, c_size_t), h_store_al(8_8*nm))
    if (rc /= 0) then; ierr = 2; return; endif
    rc = c_posix_memalign(p_deg, int(DIRECT_ALIGN, c_size_t), h_store_al(4_8*nm))
    if (rc /= 0) then; ierr = 3; return; endif
    rc = c_posix_memalign(p_L, int(DIRECT_ALIGN, c_size_t), h_store_al(nm))
    if (rc /= 0) then; ierr = 4; return; endif
    rc = c_posix_memalign(p_dh, int(DIRECT_ALIGN, c_size_t), h_store_al(8_8*nm))
    if (rc /= 0) then; ierr = 5; return; endif
    rc = c_posix_memalign(p_ds, int(DIRECT_ALIGN, c_size_t), h_store_al(8_8*nm))
    if (rc /= 0) then; ierr = 6; return; endif
    rc = c_posix_memalign(p_s2n, int(DIRECT_ALIGN, c_size_t), h_store_al(4_8*nm))
    if (rc /= 0) then; ierr = 7; return; endif
    rc = c_posix_memalign(p_cols, int(DIRECT_ALIGN, c_size_t), max(f_max_c, DIRECT_ALIGN))
    if (rc /= 0) then; ierr = 8; return; endif
    rc = c_posix_memalign(p_vals, int(DIRECT_ALIGN, c_size_t), max(f_max_v, DIRECT_ALIGN))
    if (rc /= 0) then; ierr = 9; return; endif
    rc = c_posix_memalign(p_s2c, int(DIRECT_ALIGN, c_size_t), max(f_max_s2, DIRECT_ALIGN))
    if (rc /= 0) then; ierr = 10; return; endif
    rc = c_posix_memalign(p_s2v, int(DIRECT_ALIGN, c_size_t), max(f_max_s2, DIRECT_ALIGN))
    if (rc /= 0) then; ierr = 11; return; endif
  end subroutine h_store_tier_alloc

  subroutine h_store_tier_read(off, nbytes, buf, what)
    ! One positioned read of nbytes (a multiple of 4096) at the aligned
    ! offset off into the aligned buffer buf.
    integer*8, intent(in) :: off, nbytes
    type(c_ptr), intent(in) :: buf
    character(len=*), intent(in) :: what
    integer(c_int8_t), pointer :: p(:)
    integer*8 :: got
    integer :: e
    call c_f_pointer(buf, p, [max(nbytes, 1_8)])
    call h_store_pread_exact(f_fd, p, nbytes, off, got, e)
    if (e /= 0 .or. got /= nbytes) then
       write(6,'(A,A,A,I0)') 'store_h: read failed on section ', what, &
            ' code ', e
       h_tier_fail = .true.
       return
    endif
  end subroutine h_store_tier_read

  logical function h_store_views(b, rs, rl, dg, Lr, dh, ds, s2n, cb, vl, sc, sv, nb)
    ! Point rs..sv at the sections of block b: into the aligned buffers
    ! (buf, direct tiers) or into the mapping (mmap tier).
    integer, intent(in) :: b
    integer*8, pointer, intent(out) :: rs(:), rl(:)
    integer(c_int32_t), pointer, intent(out) :: dg(:), s2n(:)
    integer(c_int8_t), pointer, intent(out) :: Lr(:), cb(:)
    double precision, pointer, intent(out) :: dh(:), ds(:), vl(:), sv(:)
    integer(c_int32_t), pointer, intent(out) :: sc(:)
    integer*8, intent(out) :: nb
    integer*8 :: i, off, ncols, nvals, ns2
    integer*8 :: o_rs, o_rl, o_deg, o_L, o_dh, o_ds, o_s2n, o_cols
    integer*8 :: o_vals, o_s2c, o_s2v, blen
    h_store_views = .false.
    i = BLK_REC*(int(b, 8) - 1_8)
    off = f_tab(i + 1_8)
    nb = f_tab(i + 3_8)
    ncols = f_tab(i + 4_8)
    nvals = f_tab(i + 5_8)
    ns2 = f_tab(i + 6_8)
    call h_store_blk_geom(nb, ncols, nvals, ns2, o_rs, o_rl, o_deg, o_L, &
         o_dh, o_ds, o_s2n, o_cols, o_vals, o_s2c, o_s2v, blen)
    if (h_src_kind == HS_SRC_MMAP) then
       call c_f_pointer(h_store_ptr_at(f_map, off + o_rs), rs, [nb])
       call c_f_pointer(h_store_ptr_at(f_map, off + o_rl), rl, [nb])
       call c_f_pointer(h_store_ptr_at(f_map, off + o_deg), dg, [nb])
       call c_f_pointer(h_store_ptr_at(f_map, off + o_L), Lr, [nb])
       call c_f_pointer(h_store_ptr_at(f_map, off + o_dh), dh, [nb])
       call c_f_pointer(h_store_ptr_at(f_map, off + o_ds), ds, [nb])
       call c_f_pointer(h_store_ptr_at(f_map, off + o_s2n), s2n, [nb])
       call c_f_pointer(h_store_ptr_at(f_map, off + o_cols), cb, [max(ncols, 1_8)])
       call c_f_pointer(h_store_ptr_at(f_map, off + o_vals), vl, [max(nvals, 1_8)])
       call c_f_pointer(h_store_ptr_at(f_map, off + o_s2c), sc, [max(ns2, 1_8)])
       call c_f_pointer(h_store_ptr_at(f_map, off + o_s2v), sv, [max(ns2, 1_8)])
    else
       call h_store_tier_read(off + o_rs, h_store_al(8_8*nb), p_rs, 'rowstart')
       call h_store_tier_read(off + o_rl, h_store_al(8_8*nb), p_rl, 'rowlen')
       call h_store_tier_read(off + o_deg, h_store_al(4_8*nb), p_deg, 'deg')
       call h_store_tier_read(off + o_L, h_store_al(nb), p_L, 'L')
       call h_store_tier_read(off + o_dh, h_store_al(8_8*nb), p_dh, 'diag_h')
       call h_store_tier_read(off + o_ds, h_store_al(8_8*nb), p_ds, 'diag_s2')
       call h_store_tier_read(off + o_s2n, h_store_al(4_8*nb), p_s2n, 's2cnt')
       if (ncols > 0_8) then
          call h_store_tier_read(off + o_cols, h_store_al(ncols), p_cols, 'cols')
       else
          call c_f_pointer(p_cols, cb, [1_8])
       endif
       if (nvals > 0_8) then
          call h_store_tier_read(off + o_vals, h_store_al(8_8*nvals), p_vals, 'vals')
       endif
       if (ns2 > 0_8) then
          call h_store_tier_read(off + o_s2c, h_store_al(4_8*ns2), p_s2c, 's2_col')
          call h_store_tier_read(off + o_s2v, h_store_al(8_8*ns2), p_s2v, 's2_val')
       endif
       call c_f_pointer(p_rs, rs, [nb])
       call c_f_pointer(p_rl, rl, [nb])
       call c_f_pointer(p_deg, dg, [nb])
       call c_f_pointer(p_L, Lr, [nb])
       call c_f_pointer(p_dh, dh, [nb])
       call c_f_pointer(p_ds, ds, [nb])
       call c_f_pointer(p_s2n, s2n, [nb])
       if (ncols > 0_8) call c_f_pointer(p_cols, cb, [ncols])
       call c_f_pointer(p_vals, vl, [max(nvals, 1_8)])
       call c_f_pointer(p_s2c, sc, [max(ns2, 1_8)])
       call c_f_pointer(p_s2v, sv, [max(ns2, 1_8)])
    endif
    h_apply_bytes = h_apply_bytes + 8_8*nb*4_8 + 4_8*nb*2_8 + nb + &
         8_8*nb*2_8 + ncols + 8_8*nvals + 4_8*ns2 + 8_8*ns2
    h_store_views = .not. h_tier_fail
  end function h_store_views

  logical function h_store_apply_resident(N_st, sze, istart, iend, ishift, istep, &
       u_t, v_t, s_t)
    ! Block-by-block replay for the three file tiers.  Decode buffers are
    ! allocated once per Davidson team, not once per default OpenMP worker;
    ! an allocation/read failure returns false so the caller can walk.
    integer, intent(in) :: N_st, ishift, istep
    integer(size_t), intent(in) :: sze, istart, iend
    double precision, intent(in) :: u_t(:,:)
    double precision, intent(inout) :: v_t(:,:), s_t(:,:)
    integer*8, pointer :: rs(:), rl(:)
    integer(c_int32_t), pointer :: dg(:), s2n(:)
    integer(c_int8_t), pointer :: Lr(:), cb(:)
    double precision, pointer :: dh(:), ds(:), vl(:), sv(:)
    integer(c_int32_t), pointer :: sc(:)
    integer, allocatable :: col_s(:,:)
    double precision, allocatable :: val_s(:,:), sval_s(:,:)
    integer*8 :: b, nb, r0, r1, lo, hi, r, kr, d, voff, soff, k
    integer*8 :: rstart, istep8, decode_bytes, decode_next
    integer :: L, s2q, dmax, ios, t
    logical :: tier_failed

    h_store_apply_resident = .false.
    h_apply_bytes = 0_8
    lo = int(istart + ishift, 8)
    hi = int(iend, 8)
    istep8 = int(istep, 8)
    do b = 1, f_nblocks
       r0 = f_tab(BLK_REC*(b - 1_8) + 7_8)
       nb = f_tab(BLK_REC*(b - 1_8) + 3_8)
       r1 = r0 + nb - 1_8
       if (r1 < lo .or. r0 > hi) cycle
       if (.not. h_store_views(int(b), rs, rl, dg, Lr, dh, ds, s2n, cb, vl, sc, sv, nb)) then
          h_tier_fail = .true.
          return
       endif
       dmax = 0
       do k = 1, nb
          dmax = max(dmax, int(dg(k)))
       enddo
       f_voff(1) = 0_8
       f_soff(1) = 0_8
       do k = 1, nb - 1_8
          f_voff(k + 1_8) = f_voff(k) + int(dg(k), 8)
          f_soff(k + 1_8) = f_soff(k) + int(s2n(k), 8)
       enddo
       if (.not. h_store_checked_mul_bytes(int(h_replay_threads, 8), &
            int(max(dmax, 1), 8), decode_bytes)) then
          write(6,'(A)') 'store_h: replay decode allocation size overflow'
          h_tier_fail = .true.
          return
       endif
       if (.not. h_store_checked_mul_bytes(decode_bytes, 20_8, &
            decode_next)) then
          write(6,'(A)') 'store_h: replay decode allocation size overflow'
          h_tier_fail = .true.
          return
       endif
       decode_bytes = decode_next
       if (.not. h_store_alloc_allowed(decode_bytes)) then
          write(6,'(A,I0,A)') 'store_h: replay decode allocation exceeds memory budget: ', &
               decode_bytes, ' bytes'
          h_tier_fail = .true.
          return
       endif
       allocate(col_s(max(dmax, 1), h_replay_threads), &
            val_s(max(dmax, 1), h_replay_threads), &
            sval_s(max(dmax, 1), h_replay_threads), stat=ios)
       if (ios /= 0) then
          write(6,'(A,I0)') 'store_h: replay decode allocation failed, ios=', ios
          h_tier_fail = .true.
          return
       endif
       ! First row in the block congruent to lo modulo istep: the chunk
       ! loop passes istart+ishift as lo, so every chunk must start at
       ! the same residue class as lo (istep = 1 is unchanged).
       rstart = max(r0, lo)
       if (mod(rstart - lo, istep8) /= 0_8) then
          rstart = rstart + istep8 - mod(rstart - lo, istep8)
       endif
       !$OMP PARALLEL DEFAULT(NONE) NUM_THREADS(h_replay_threads) &
        !$OMP SHARED(f_voff, f_soff, rs, rl, dg, Lr, cb, vl, sc, sv, dh, ds, s2n, &
        !$OMP         col_s, val_s, sval_s, u_t, v_t, s_t, N_st, rstart, lo, hi, &
        !$OMP         istep8, r0, r1, nb, dmax, h_replay_threads, h_tier_fail) &
        !$OMP PRIVATE(t, r, kr, d, L, voff, soff, s2q, tier_failed)
       t = omp_get_thread_num() + 1
       !$OMP DO SCHEDULE(dynamic,64)
       do r = rstart, min(r1, hi), istep8
          kr = r - r0 + 1_8
          d = int(dg(kr), 8)
          L = int(Lr(kr))
          if (d > 0_8) then
             voff = f_voff(kr) + 1_8
             s2q = int(s2n(kr))
             soff = f_soff(kr) + 1_8
             call h_store_decode_row(rs(kr), int(d, 4), L, cb, vl, voff, &
                  sc, sv, soff, soff, s2q, col_s(:,t), val_s(:,t), sval_s(:,t))
             !$OMP ATOMIC READ
             tier_failed = h_tier_fail
             if (.not. tier_failed) then
                call h_store_row_kernel(col_s(:,t), val_s(:,t), sval_s(:,t), int(d, 4), int(r), &
                     u_t, v_t, s_t, N_st, dh(kr), ds(kr))
             endif
          else
             call h_store_row_kernel(col_s(:,t), val_s(:,t), sval_s(:,t), 0, int(r), &
                  u_t, v_t, s_t, N_st, dh(kr), ds(kr))
          endif
       enddo
       !$OMP END DO
       !$OMP END PARALLEL
       if (h_tier_fail) then
          deallocate(col_s, val_s, sval_s)
          return
       endif
       deallocate(col_s, val_s, sval_s)
    enddo
    h_store_apply_resident = .true.
  end function h_store_apply_resident

  subroutine h_store_free_tiers()
    ! Release everything the disk tier holds: the mapping, the aligned
    ! buffers, the descriptors, the writer's window and tables.  Idempotent.
    integer :: i, ios
    integer(c_int) :: rc
    if (w_unit_open) then
       close(w_unit, iostat=ios)
       w_unit = -1
       w_unit_open = .false.
       if (ios /= 0) call h_store_io_fail('close', ios)
    endif
    do i = 1, 11
       call h_store_free_one(i)
    enddo
    if (c_associated(f_map)) then
       if (f_map_len > 0_8) rc = c_munmap(f_map, int(f_map_len, c_size_t))
       f_map = c_null_ptr
       f_map_len = 0_8
    endif
    if (f_fd >= 0) then
       rc = c_close(f_fd)
       f_fd = -1
    endif
    if (allocated(wblk)) deallocate(wblk)
    if (allocated(f_tab)) deallocate(f_tab)
    if (allocated(f_voff)) deallocate(f_voff)
    if (allocated(f_soff)) deallocate(f_soff)
    h_stream = .false.
    h_src_kind = HS_SRC_CSR
  end subroutine h_store_free_tiers

  integer function h_store_errno()
    ! Current POSIX errno, returned by the portable C helper.
    h_store_errno = int(c_errno())
  end function h_store_errno

  subroutine h_store_unlink_best(path)
    ! Best-effort unlink of a scratch artefact (cleanup): ENOENT is
    ! ignored, any other failure is logged once.
    character(len=*), intent(in) :: path
    integer :: rc, e
    rc = c_unlink(trim(path)//c_null_char)
    if (rc /= 0) then
       e = h_store_errno()
       if (e /= ENOENT) then
          write(6,'(A,A,A,I0)') 'store_h: cannot remove ', trim(path), &
               ' errno=', e
       endif
    endif
  end subroutine h_store_unlink_best

  subroutine h_store_make_dir(d)
    ! mkdir -p of a scratch directory under the EZFIO's work/ (POSIX
    ! mkdir(2); 511 is mode 0777).  A prefix that already exists (EEXIST)
    ! is fine; any other failure logs once and sets the writer failure
    ! flag so the published file is never claimed.
    character(len=*), intent(in) :: d
    character(len=PATH_LEN) :: p
    integer :: rc, e, i, n
    n = len_trim(d)
    if (n == 0) return
    if (n > PATH_LEN) then
       call h_store_set_writer_fail(.true.)
       write(6,'(A,A)') 'store_h: scratch path too long: ', trim(d)
       return
    endif
    p = d(1:n)
    do i = 2, n
       if (p(i:i) == '/' .and. p(i-1:i-1) /= '/') then
          rc = c_mkdir(p(1:i-1)//c_null_char, int(511, c_int))
          if (rc /= 0) then
             e = h_store_errno()
             if (e /= EEXIST) then
                call h_store_set_writer_fail(.true.)
                write(6,'(A,A,A,I0)') 'store_h: cannot create scratch ', &
                     trim(p(1:i-1)), ' errno=', e
                return
             endif
          endif
       endif
    enddo
    if (p(n:n) /= '/') then
       rc = c_mkdir(trim(p)//c_null_char, int(511, c_int))
       if (rc /= 0) then
          e = h_store_errno()
          if (e /= EEXIST) then
             call h_store_set_writer_fail(.true.)
             write(6,'(A,A,A,I0)') 'store_h: cannot create scratch ', &
                  trim(p), ' errno=', e
          endif
       endif
    endif
  end subroutine h_store_make_dir

  subroutine h_store_rm_dir(d)
    ! rmdir of the (empty) per-call scratch directory: best-effort, it
    ! never holds anything once the payload has been renamed, and nothing
    ! else in work/ is touched.
    character(len=*), intent(in) :: d
    integer :: rc
    if (len_trim(d) == 0) return
    rc = c_rmdir(trim(d)//c_null_char)
  end subroutine h_store_rm_dir

  subroutine h_store_rename(from, to)
    ! rename(2) of the .part into place: same directory, so the publish
    ! is atomic and a reader sees either the old file or the new one.
    ! A failure logs once and sets the writer failure flag: the caller
    ! drops the store and falls back to the walk.
    character(len=*), intent(in) :: from, to
    integer :: rc, e
    rc = c_rename(trim(from)//c_null_char, trim(to)//c_null_char)
    if (rc /= 0) then
       e = h_store_errno()
       call h_store_set_writer_fail(.true.)
       call h_store_set_writer_disabled(.true.)
       write(6,'(A,A,A,A,A,I0)') 'store_h: rename ', trim(from), &
            ' -> ', trim(to), ' failed errno=', e
    endif
  end subroutine h_store_rename

  subroutine h_store_free_one(i)
    ! c_free one aligned tier buffer (kept as c_ptr so that a partially
    ! failed allocation still frees cleanly).
    integer, intent(in) :: i
    select case (i)
    case (1)
       if (c_associated(p_rs)) then; call c_free(p_rs); p_rs = c_null_ptr; endif
    case (2)
       if (c_associated(p_rl)) then; call c_free(p_rl); p_rl = c_null_ptr; endif
    case (3)
       if (c_associated(p_deg)) then; call c_free(p_deg); p_deg = c_null_ptr; endif
    case (4)
       if (c_associated(p_L)) then; call c_free(p_L); p_L = c_null_ptr; endif
    case (5)
       if (c_associated(p_dh)) then; call c_free(p_dh); p_dh = c_null_ptr; endif
    case (6)
       if (c_associated(p_ds)) then; call c_free(p_ds); p_ds = c_null_ptr; endif
    case (7)
       if (c_associated(p_s2n)) then; call c_free(p_s2n); p_s2n = c_null_ptr; endif
    case (8)
       if (c_associated(p_cols)) then; call c_free(p_cols); p_cols = c_null_ptr; endif
    case (9)
       if (c_associated(p_vals)) then; call c_free(p_vals); p_vals = c_null_ptr; endif
    case (10)
       if (c_associated(p_s2c)) then; call c_free(p_s2c); p_s2c = c_null_ptr; endif
    case (11)
       if (c_associated(p_s2v)) then; call c_free(p_s2v); p_s2v = c_null_ptr; endif
    end select
  end subroutine h_store_free_one
  subroutine h_store_byte_or(arr, idx, bits)
    integer(c_int8_t), intent(inout) :: arr(*)
    integer*8, intent(in) :: idx
    integer, intent(in) :: bits
    integer :: old
    old = int(arr(idx))
    if (old < 0) old = old + 256
    old = ior(old, iand(bits, 255))
    if (old > 127) old = old - 256
    arr(idx) = int(old, c_int8_t)
  end subroutine h_store_byte_or

  subroutine h_store_sift(col, val, sval, root, last)
    integer, intent(in) :: root, last
    integer, intent(inout) :: col(*)
    double precision, intent(inout) :: val(*), sval(*)
    integer :: r, child, tc
    double precision :: tv, ts
    r = root
    do
       child = 2*r
       if (child > last) exit
       if (child < last) then
          if (col(child+1) > col(child)) child = child + 1
       endif
       if (col(child) > col(r)) then
          tc = col(r); col(r) = col(child); col(child) = tc
          tv = val(r); val(r) = val(child); val(child) = tv
          ts = sval(r); sval(r) = sval(child); sval(child) = ts
          r = child
       else
          exit
       endif
    enddo
  end subroutine h_store_sift

  subroutine h_store_sort_row(n, col, val, sval)
    integer, intent(in) :: n
    integer, intent(inout) :: col(*)
    double precision, intent(inout) :: val(*), sval(*)
    integer :: i, last, tc
    double precision :: tv, ts
    do i = n/2, 1, -1
       call h_store_sift(col, val, sval, i, n)
    enddo
    do last = n, 2, -1
       tc = col(1); col(1) = col(last); col(last) = tc
       tv = val(1); val(1) = val(last); val(last) = tv
       ts = sval(1); sval(1) = sval(last); sval(last) = ts
       call h_store_sift(col, val, sval, 1, last-1)
    enddo
  end subroutine h_store_sort_row

  subroutine h_store_row_kernel(col, val, sval, n, k_a, u_t, v_t, s_t, &
       N_st, dh, ds)
    ! One CSR row of the stored apply: v_t(:,k_a) += sum_k val_k u_t(:,col_k),
    ! the diagonal last.  Bandwidth-bound (one gather over u_t per entry,
    ! ~9.2 B of table per connection), not FLOP-dense.
    ! [gpu-candidate] stored-H row SpMV: an irregular gather over a 9.2 B/
    ! entry stream, profitable only when the rows are batched on the device
    ! (all blocks resident) and nnz >= ~1e8, i.e. ~1 GB of table; below that
    ! the host measures 0.03-0.2 s per 1407-22539-row apply at one thread
    ! and the copy would dominate.
    integer, intent(in) :: n, k_a, N_st
    integer, intent(in) :: col(*)
    double precision, intent(in) :: val(*), sval(*)
    double precision, intent(in) :: u_t(:,:)
    double precision, intent(inout) :: v_t(:,:), s_t(:,:)
    double precision, intent(in) :: dh, ds
    integer :: kk, c, l
    do kk = 1, n
       c = col(kk)
       do l = 1, N_st
          v_t(l,k_a) = v_t(l,k_a) + val(kk)*u_t(l,c)
          s_t(l,k_a) = s_t(l,k_a) + sval(kk)*u_t(l,c)
       enddo
    enddo
    do l = 1, N_st
       v_t(l,k_a) = v_t(l,k_a) + dh*u_t(l,k_a)
       s_t(l,k_a) = s_t(l,k_a) + ds*u_t(l,k_a)
    enddo
  end subroutine h_store_row_kernel

  subroutine h_store_pread_exact(fd, buf, nbytes, offset, nread_out, ierr)
    integer(c_int), intent(in) :: fd
    integer(c_int8_t), intent(out) :: buf(*)
    integer*8, intent(in) :: nbytes, offset
    integer*8, intent(out) :: nread_out
    integer, intent(out) :: ierr
    integer*8 :: got, r
    ierr = 0
    got = 0
    do while (got < nbytes)
       r = c_pread(fd, buf(got+1), int(nbytes-got, c_size_t), int(offset+got, c_int64_t))
       if (r < 0) then
          ierr = 1
          nread_out = got
          return
       endif
       if (r == 0) then
          ierr = 2
          nread_out = got
          return
       endif
       got = got + r
    enddo
    nread_out = got
  end subroutine h_store_pread_exact

  subroutine h_store_decode_row(cb0, d, L, cols_bytes, vals_arr, val_off, &
       s2c_arr, s2v_arr, s2c_off, s2v_off, s2_n, col_out, val_out, sval_out)
    integer*8, intent(in) :: cb0, val_off, s2c_off, s2v_off
    integer, intent(in) :: d, L, s2_n
    integer(c_int8_t), intent(in) :: cols_bytes(:)
    double precision, intent(in) :: vals_arr(:)
    integer(c_int32_t), intent(in) :: s2c_arr(:)
    double precision, intent(in) :: s2v_arr(:)
    integer, intent(out) :: col_out(:)
    double precision, intent(out) :: val_out(:), sval_out(:)
    integer*8 :: lowB, i, j, p, h, x, low, bitpos, bytepos, mask, v64
    integer*8 :: jj, sc
    integer :: b, bb, tz, q, ib, colc
    integer*8 :: idx
    if (d <= 0) return
    lowB = (int(d, 8)*int(L, 8) + 7_8) / 8_8
    i = 0_8
    j = 0_8
    mask = ishft(1_8, L) - 1_8
    do while (i < int(d, 8))
       idx = cb0 + lowB + j + 1_8
       if (idx < 1_8 .or. idx > size(cols_bytes, kind=8)) then
          write(6,'(A)') 'store_h: decode high bitvector out of range'
          !$OMP ATOMIC WRITE
          h_tier_fail = .true.
          return
       endif
       b = int(cols_bytes(idx))
       if (b < 0) b = b + 256
       bb = b
       do while (bb /= 0 .and. i < int(d, 8))
          tz = trailz(bb)
          p = j*8_8 + int(tz, 8)
          i = i + 1_8
          h = p - (i - 1_8)
          bitpos = (i - 1_8)*int(L, 8)
          bytepos = bitpos / 8_8
          v64 = 0_8
          do q = 0, 4
             if (bytepos + q < lowB) then
                ib = int(cols_bytes(cb0 + bytepos + int(q, 8) + 1_8))
                if (ib < 0) ib = ib + 256
                v64 = ior(v64, ishft(int(ib, 8), 8*q))
             endif
          enddo
          if (L > 0) then
             low = iand(ishft(v64, -int(mod(bitpos, 8_8))), mask)
          else
             low = 0_8
          endif
          x = ishft(h, L) + low
          col_out(i) = int(x) + 1
          val_out(i) = vals_arr(val_off + i - 1_8)
          bb = iand(bb, bb - 1)
       enddo
       j = j + 1_8
    enddo
    do i = 1, d
       sval_out(i) = 0.d0
    enddo
    if (s2_n > 0) then
       jj = 0_8
       do i = 1, int(d, 8)
          colc = col_out(i)
          do while (jj < int(s2_n, 8))
             sc = int(s2c_arr(s2c_off + jj), 8)
             if (sc >= int(colc, 8)) exit
             jj = jj + 1_8
          enddo
          if (jj < int(s2_n, 8)) then
             if (int(s2c_arr(s2c_off + jj)) == colc) then
                sval_out(i) = s2v_arr(s2v_off + jj)
                jj = jj + 1_8
             endif
          endif
       enddo
    endif
  end subroutine h_store_decode_row

end module h_store_mod
