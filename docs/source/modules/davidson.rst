.. _module_davidson:

.. program:: davidson

.. default-role:: option

========
davidson
========

Abstract module for Davidson's diagonalization.
It contains everything required for the Davidson algorithm, dressed or
not. If a dressing is used, the dressing column should be defined and
the :ref:`module_davidson_dressed` module should be used. If no dressing
is required, the :ref:`module_davidson` module should be used, and it
has a default zero dressing vector.

The important providers for that module are:

#. :c:data:`psi_energy` which is the expectation value over the wave
   function (:c:data:`psi_det`, :c:data:`psi_coef`) of the Hamiltonian,
   dressed or not. It uses the general subroutine :c:func:`u_0_H_u_0`.

#. :c:data:`psi_energy_two_e` which is the expectation value over the
   wave function (:c:data:`psi_det`, :c:data:`psi_coef`) of the standard
   two-electron Coulomb operator. It uses the general routine
   :c:func:`u_0_H_u_0_two_e`.

Stored Hamiltonian
------------------

:davidson_keywords:

#. ``store_h`` (logical, default false) -- build the sparse Hamiltonian
   once per Davidson call and replay it.
#. ``store_h_file`` (string, default empty) -- the Format R file.  Empty
   means ``<EZFIO>/work/store_h.fmtR``; an explicit path wins.
#. ``store_h_io`` (integer, default 0) -- replay tier: ``0`` buf
   (positioned reads on a buffered descriptor), ``1`` mmap (one read-only
   mapping of the whole file), ``2`` direct (the same reads with O_DIRECT
   on 4 KiB aligned buffers).

The Davidson apply walks the connections of every determinant on every
iteration.  With ``store_h`` true, the first apply of a Davidson call
(``N_det > n_det_max_full``) records the Hamiltonian it walks, and the
remaining applies of the same call replay the table instead of walking.
The writer sorts each row by column (``h_store_sort_row``, required by
the Elias-Fano encoding), so the replay sums a row in ascending column
order while the walk sums it in connection-family order.  In the dense
case the difference against the walk is therefore the tree's
random-start reassociation -- the extra Davidson vectors start from an
unseeded ``random_number`` -- **and** this summation reordering: measured
1.1e-13 to 1.9e-13 Ha (see ``Measured effect``); bit-identity is not
claimed.  With a sparse input vector the difference is additionally
bounded by ``degree x 1e-20 x max|H|``, because the walk's
``umax < 1.d-20`` block skips are suppressed while the store records.

Both integral representations build the store, single pass, and by
different means, with the same result: one finished row per determinant.

The map (four-index) body of ``u0_hs2_u0.irp.f`` visits each determinant
**once** and produces its whole row there: the alpha/beta block, which
used to be a pass of its own ahead of the same-spin and diagonal pass, is
now the first section of the same loop body, so a row's connections
arrive in one visit, in the walk's order (alpha/beta block, alpha
singles, alpha doubles, beta singles, beta doubles, diagonal last); the
writer then sorts the finished row by column before encoding it.  The
diagonal hook that ends the visit flushes the row, which is why the
streaming writer's row guard (``store_h: row changed before its
diagonal``) is unreachable in map mode **by construction** and no longer
a bug to be met by luck.

The Cholesky body cannot be inverted that way: its row loop is nested
inside the MO-slab loop (``do iexc_loop = 1, mo_num, 8``), so one row's
connections are spread over ~15 slab passes, and inverting the nest would
refill the slab per row.  A Cholesky build is therefore not the walk at
all: it is the row-complete **gather**
(``H_S2_u_0_nstates_openmp_work_$N_int_gather``), a replacement for the
build apply that enumerates row *r*'s own connections -- the pairs a
triangular walk skips included -- evaluates each element once with the
row-batched elements (``i_H_j_double_alpha_beta_s2``, which returns the
S^2 element in the same call, and ``i_h_j_single_spin`` /
``i_H_j_double_spin``), accumulates ``v_t``/``s_t`` exactly as the walk
does, and hands the writer one finished row, diagonal last.  Rows are
visited over whole 4096-row blocks, block-parallel, in determinant order
inside a block -- that order is what keeps the single
``get_all_spin_singles`` scan of the beta space amortised per beta
column instead of per row -- so each thread owns one open block at a
time and the window is ``threads`` blocks, not thousands.

The gather costs about **one walk apply** at one thread, paid once per
determinant space and amortised over every iteration after it: measured
138.1 s (buf), 137.6 s (mmap) and 140.4 s (direct) against 143.8 s for
one walk apply on N2 -- 251081 determinants, ``mo_num`` 46,
``OMP_NUM_THREADS=1`` -- i.e. 0.96x.  Two effects cancel there: the
same-spin families read ``ddot(cholesky_mo_num)`` per element where the
walk reads a slab-resident array, while the enumerations the walk
repeats once per slab pass (beta columns, alpha columns, the two
same-spin candidate lists) happen once in the gather.  The ratio is
space-dependent -- it was estimated at ~2x before it was measured, and
this fixture has a small Cholesky rank -- so read 0.96x as the N2
number, not as a law.  The replay is unaffected: the 18.86x measured on
BeeGFS is a replay ratio, not a build ratio.

Both bodies still carry the six recording hooks and suppress the six
``u_is_sparse`` skips while a hook is active (including the whole-row
skip in front of the diagonal, which is what closes a row for the
store); the replay dispatch next to them is not gated on
``do_mo_cholesky``.

A table is refused, by name, when it was written by the other
representation.  The two walks produce different connection sets for the
same determinant list, so a Cholesky table must never be replayed by a
map-mode run, or the reverse.  The representation is written in header
slot 17 (``1`` Cholesky, ``2`` map/four-index).

Files and scratch space
.......................

Nothing is written in the current directory or in a system temporary
directory.  The default file is ``<EZFIO>/work/store_h.fmtR``, where
``<EZFIO>`` is the ``ezfio_filename`` provider that the driver passes
in.  An explicit ``store_h_file`` path is used verbatim and may be
outside ``work/``.  The writer uses a unique same-directory temporary
path, ``<file>.part<generation>`` (the default base is
``<EZFIO>/work/store_h.part``), and renames it into place only after the
header and block table are complete.  A killed run can therefore leave a
temporary file, but never a partially published ``.fmtR`` that a later
run would trust.

At the end of the Davidson call the temporary file is removed, and the
Format R file is removed too **when it sits at the default path**.  A
file named by an explicit ``store_h_file`` is **kept**, but it is not
replayed by a later Davidson call: replay is restricted to the file
published by the current call and its generation.  The replay itself is
**read-only**: ``buf``, ``mmap`` and ``direct`` only open the file for
reading and create nothing.

The file, version 5
...................

Fixed width and portable.  A 256-byte header of 32 little-endian int64
fields is written last, so a truncated file fails on the magic:
``QPRFMT03``, version, ``N_det``, ``nnz``, ``N_int``, ``N_st``, total
bytes, number of blocks, rows per block, the block table's offset and
length, ``s2_nnz``, the largest block payloads, the integral
representation, the determinant-set fingerprint
(``h_store_det_fingerprint``: 64-bit FNV-1a over ``mo_num`` and
``psi_det``), and the writer generation.  The generation occupies header
slot 19 and is checked when a published file is reopened.  Only version
5 is accepted; versions 1--4 are refused by name and are not replayed.
The magic remains ``QPRFMT03``; the numeric header version is 5.

The table holds 8 int64 per block (offset, span, rows, cols bytes,
values, S^2 entries, first row).  Rows are grouped in blocks of 4096;
each block carries its own ``rowstart``/``rowlen`` (int64), degree and
S^2 count (int32), Elias-Fano ``L`` (int8), ``H`` and ``S^2`` diagonals
(f64), the Elias-Fano columns, the ``H`` values and the S^2 (int32
columns, f64 values), each section on a 4096-byte boundary.  A row's
columns are one Elias-Fano record: ``ceil(d*L/8)`` bytes of ``L``-bit low
parts, then the high unary bit vector, with ``L = floor(log2(N_det/d))``.

Limits
......

Inside a record the columns, the S^2 columns and the Elias-Fano values
are int32, deliberately (that is what keeps the record near 9.21 B per
connection, and 10^9 determinants are inside 2^31-1 with a factor 2 of
margin).  A determinant index above 2^31-1 is refused by name at the
writer (``store_h: refusing N_det = ...``), and so is a row index.
Nothing else is refused for size: counts, offsets, row pointers, block
table entries and every allocation bound are integer*8, and a synthetic
harness (V1) checks the header arithmetic for offsets past 2^32 and an
Elias-Fano round trip with 998 columns up to 2^31-1.

Failure modes
.............

#. ``store_h`` false: no store at all, the apply walks; the numerics are
   untouched.
#. a file for another expansion (``N_det``, ``N_int`` or ``N_st``), for
   the other representation, for another determinant set (fingerprint),
   or not a Format R version 5 file: one message naming the reason, the
   file ignored.  Pre-existing explicit files are never replayed across
   Davidson calls; a new call writes its own file instead.
#. ``O_DIRECT`` unsupported by the filesystem, ``mmap`` failing, or a
   tier allocation failing: the tier diagnostic is printed once and the
   run walks on the fly for the rest of the call; the file is never
   deleted or rewritten on a tier failure.
#. malformed block geometry, an incomplete store, or an optional write
   failure: the store is discarded and the apply walks on the fly instead
   of replaying partial data.  The writer's internal row-consistency
   invariant is different: a violation is a programming error and stops
   the run rather than silently publishing a corrupt table.

The builder: one complete row per visit
.......................................

The writer assumes that the build hands it one complete row at a time:
``h_store_add`` refuses a row change while the calling thread's buffer
still holds a row whose diagonal has not arrived, and the diagonal hook
is what flushes the row into its block.  Both representations satisfy it
by different routes -- one visit per determinant in the map body, one
explicit gather visit per determinant in Cholesky mode -- so a row's
memory is one row (a per-thread buffer) and the writer's block window is
the only other store allocation: no per-row accumulator that survives
the visit, nothing proportional to ``nnz`` (requirement R2).

The Cholesky gather is a build-apply replacement, not a hook: it is
taken only while the store is armed for a Cholesky build
(``h_store_gather_armed()``), so with ``store_h`` false, and in every
apply after the build, the slab walk runs unchanged.  The gather needs
the whole determinant range and refuses anything else by name, because
every row's diagonal must reach the writer for a block to be retired.

Before the gather, the Cholesky build stopped at the first slab-pass
boundary with ``store_h: row changed before its diagonal`` (measured on
N2, 251081 determinants, ``OMP_NUM_THREADS=1``, 3 m 47 s to the stop, log
``~/OpenCode/tmp/fpe-n2/logs/arm_b_branch_shT.err``); that stop cannot
happen now, and the guard that produced it is a map-mode guard that the
gather cannot reach (it writes each row's entries inside one visit).

Measured effect
...............

All numbers below are ``OMP_NUM_THREADS=1``, on a **copy** of the
water/cc-pVDZ CIPSI fixture ``qmcchem2-cipsi/sweep/n1000/h2o.ezfio``
(``do_mo_cholesky`` false, so the map body walks), with
``n_det_max_full`` 1000 and the final space at 1407 determinants
(above the walk threshold, so the store is live).  Logs:
``~/OpenCode/tmp/r5-onepass/logs/``.

#. **Differential gate** (``store_h`` false, the merge must change
   nothing): the pristine-head binary (``a0d58d81``, saved before the
   merge) and the branch binary, same fixture, one thread, energies read
   from ``fci/energy.gz``: ``-76.226799960163376`` for both,
   ``|dE| = 0.000e+00``, reproduced twice per binary
   (``gate_premerge.log``, ``gate_new.log``, ``j_pre1.log``,
   ``j_new1.log``).  A second pair of the same two binaries differed by
   ``2.4e-13``: the tree initialises the extra Davidson vectors with an
   unseeded ``random_number`` (``diagonalization_hs2_dressed.irp.f``),
   so there is a run-level floor of a few 1e-13, three orders below the
   1e-10 gate.
#. **V2 build + replay, map mode**: ``store_h`` true, default path, all
   three tiers.  The store builds once and completes --
   ``store_h: wrote .../work/store_h.fmtR blocks=1 nnz=183144
   bytes=1789952`` -- and no run prints ``row changed before its
   diagonal``.  The five replays cost 0.025-0.032 s each for 1407 rows
   (``apply rows = 1407``).  Final energies against the walk's
   ``-76.226799960163376``:

   =========== ======================== ==========
   tier        E (Ha)                   |dE| (Ha)
   =========== ======================== ==========
   walk        -76.226799960163376       --
   buf         -76.226799960163490       1.14e-13
   mmap        -76.226799960163561       1.85e-13
   direct      -76.226799960163490       1.14e-13
   =========== ======================== ==========

   all inside the 1e-10 gate and inside the jitter floor above
   (``v2_buf.log``, ``v2_mmap.log``, ``v2_direct.log``).
#. **Placement and cleanup, observed**: after the default-path call
   ``ls -la <EZFIO>/work/`` is empty -- no ``store_h.fmtR`` and no
   ``store_h.part*`` temporary files; with an explicit ``store_h_file`` the file survives
   (``-rw-rw-r-- 1789952 .../work/explicit_store_h.fmtR``) and nothing
   else is left (``v2_file.log``).
#. **Memory**: peak RSS 81.4 MB with the store against 81.1 MB for the
   same run walking (``/usr/bin/time -v``), i.e. the store's own
   footprint is at most one block here (the whole 1407-row table is one
   block).  The writer holds only the blocks that are open at once, and
   the window slots are allocated on demand.  The default window is
   ``max(2, nthreads_davidson)`` for both representations; setting
   ``QP_STORE_H_WINDOW`` overrides it.  The historical raising of
   ``f_win`` from 2 to 32 moved peak RSS by -1.3 MB (80.2 vs 81.4 MB),
   because an idle slot costs a descriptor, not a block.  On a larger space of the same kind
   (22539 determinants, 6 blocks, ``nnz = 4684654``, 45.7 MB of file)
   the peak RSS is 128.8 MB and the writer still never holds more than
   2 blocks (2 x 7.62 MB): the table is never materialised, so the
   memory is O(open blocks x block), not O(nnz) -- an in-RAM CSR of
   4.7x10^6 connections would be ~187 MB on its own
   (``big_store.log``, ``win8.log``, ``win32.log``).
#. **Cholesky gather, validated** on the N2 copy (``N_det = 251081``,
   ``do_mo_cholesky`` true, ``N_int`` 1, ``mo_num`` 46, aug-cc-pVDZ,
   ``n_states`` 5 with ``s2_eig`` T, ``n_det_max_full`` 1000,
   ``n_det_max`` pinned to 251081 so that every arm diagonalizes the same
   space, ``OMP_NUM_THREADS=1``; logs
   ``~/OpenCode/tmp/gather-n2/logs/``).  The build completes in one pass
   and publishes ``store_h: wrote .../work/store_h.fmtR blocks=62
   nnz=233233698 bytes=2182619136`` (2.18 GB, 9.36 B per connection),
   ``store_h: writer high-water = 110.910 MB, window = 2 blocks``,
   ``store_h: build time = 138.1 s``; no arm prints ``row changed before
   its diagonal``, and ``work/`` holds only its pre-existing ``empty``
   and ``.version`` after every arm (no published store or temporary payload).  The
   five roots are identical to all 16 digits ``fci/energy.gz`` stores,
   first root:

   =========== ========================= ==========
   arm         E1 (Ha)                   |dE| (Ha)
   =========== ========================= ==========
   walk        -109.2648533889226         --
   buf         -109.2648533889226         0
   mmap        -109.2648533889226         0
   direct      -109.2648533889226         0
   =========== ========================= ==========

   that is, no difference at all -- not even the 1e-13 random-start floor of
   the water fixture, because every arm starts from the converged
   ``psi_coef`` this fixture ships.  A replay costs about 52 s against
   the 143.8 s of the walk apply it replaces at one thread -- 2.8x in
   that earlier single pass and 2.7-2.9x in the two-pass table below --
   not the 18.86x of the 16-thread BeeGFS v1 measurement.  Peak RSS is
   1.35 GB
   against 1.29 GB walking (1.05x) for buf and direct, and **3.43 GB
   (2.66x) for mmap**: a read-only mapping of the 2.18 GB file counts its
   touched pages in RSS -- page cache, not anonymous memory, but visible
   to ``/usr/bin/time -v`` and chargeable to a cgroup, so the tier to use
   under a tight memory budget is ``buf`` or ``direct``, not ``mmap``.
   ``QP_STORE_H_WINDOW=8`` on the same 2.33x10^8 connections leaves the
   high-water at exactly 110.910 MB, and the writer still opens 2 blocks:
   the window is a bound rather than an allocation, and the high-water
   follows open blocks, not ``nnz`` (``arm_win8.log``).  The
   ``store_h`` false path is gated against the pre-merge binary
   (``a0d58d81``): same 16 digits, ``|dE| = 0``
   (``arm_gate_premerge.log``).  The map body was re-run after the gather
   merge on the 1407-determinant water copy and still prints
   ``blocks=1 nnz=183144 bytes=1789952`` (``arm_map_h2o.log``).  The
   multithreaded CIPSI divergence of the fixture is unchanged and
   unrelated (see below).

   Replay ratio on the v3 format, same fixture, two passes per tier,
   ``OMP_NUM_THREADS=1`` (``v3b_walk.log``, ``v3b_[buf|mmap|direct][12].log``
   in ``~/OpenCode/tmp/gather-n2/logs/``).  The 2.18 GB file sits on local
   ext4/NVMe; its page-cache residency before the arms ranged 1.6 % to
   100 % (``resident.py``, mincore), so ``buf``/``mmap`` mix cached and
   uncached reads, while ``direct`` (O_DIRECT) bypasses the cache and is
   the honest disk tier.  ``t_walk`` is the median of the walk arm's six
   ``DAPPLY`` totals (four in-iteration applies 152.27-153.50 s, two outer
   applies 117.95-118.84 s; median 152.30 s); ``t_replay`` is the median
   of every ``store_h: apply rows`` of the two passes of that tier.

   =========== ========= ============ ============ =========== ==============
   tier        applies   t_walk (s)   t_replay (s) ratio       t_replay range
   =========== ========= ============ ============ =========== ==============
   buf         4         152.30       55.652       2.74x       53.863-121.002
   mmap        4         152.30       56.905       2.68x       56.609-71.831
   direct      5         152.30       51.887       2.94x       50.952-66.869
   =========== ========= ============ ============ =========== ==============

   At one thread the replay is decode-bound -- 2.18 GB / 233 M connections
   in ~52 s (~4.5 M connections/s) -- so its single-thread ratio against the
   walk is 2.7-2.9x, not the 18.86x of the 16-thread BeeGFS v1 measurement
   (step 004).  The two numbers answer different questions (threaded,
   I/O-bound replay against a threaded walk; one-thread decode against a
   one-thread walk) and must not be quoted as one.


The historical anchor energy of ``H_APPLY_OPT.md:414-417`` has no recorded
geometry and no geometry reproduces it, so it is replaced by a
differential gate: the pre-merge binary of this branch (``a0d58d81``,
saved before the single-pass merge; the pristine ``a8388a2f`` tree cannot
be built on this machine, see step 005) and this branch, same fixture,
same threads, ``store_h false``, must give identical energies and
``N_det``.  The map and Cholesky bodies are alternative entry paths: when
``do_mo_cholesky`` is true, the Cholesky walk or gather runs and returns
before the map body.  A map-body gate must therefore use
``do_mo_cholesky=false``; a Cholesky fixture cannot see a map-body change.

Known blocker, outside this change
..................................

Multithreaded CIPSI on the same 69-determinant LiH/STO-3G fixture
diverges: one thread converges, the default thread count prints -4.72 Ha
at ``N_det = 34`` and overflows the energy column at 69
(``~/OpenCode/tmp/qp3-validate/lih/lih_1t_nsd4.log`` versus
``lih_anchor3.log``).  It reproduces on the pristine tree with the store
code inert, so it is not this feature; validation here is done at
``OMP_NUM_THREADS=1`` until it is fixed.

Building this module (the trap)
...............................

Build with ``quantum_package.rc`` sourced, and verify the build by a
string in what it produced, never by the link's exit status:

::

  source $QP_ROOT/quantum_package.rc
  make -f config/Makefile -j8
  strings src/tools/diagonalize_h | grep 'writer high-water'

Without the rc the IRPF90 ``Begin_Shell`` blocks cannot import their
helpers (``generate_h_apply``, ``perturbations``, ``qp_path``), IRPF90
exits non-zero, the module recipes continue anyway, and the generated
``.../u0_hs2_u0.irp.F90`` is left **stale while the ``.o`` is
recompiled from it**: the binary looks rebuilt and still behaves like
the old code.  On this tree the generated sources live under each
module's ``IRPF90_temp/`` (not only at the top level), so the string in
the binary is the check that cannot be fooled.  Cost of getting it
wrong: two full rebuilds, measured twice in this work.

Extrapolation, never run (V4)
.............................

10^9 determinants means ~2x10^12 connections and ~18 TB of file at
9.2126 B per connection.  That case has **not** been run: it is an
extrapolation from the prepared V3 run below, and **no measurement in
this module implies 18 TB**.

V3 preparation
..............

The first run past the old 32-bit wall, prepared but not executed here:

::

  cp -a n2.ezfio v3.ezfio                       # N_det ~ 1.2x10^6
  cd $QP_ROOT && source quantum_package.rc
  qp set_file v3.ezfio
  qp set davidson_keywords store_h true
  qp set davidson_keywords n_det_max_full 1000  # walk regime
  qp set davidson_keywords store_h_io 2         # O_DIRECT
  OMP_NUM_THREADS=4 qp run fci                  # one BUILD apply + replays

Predicted, from the record arithmetic and the 9.2126 B/connection
measured at 375071 determinants:

#. file size, ``nnz = 2.4x10^9``: **~22 GB** (2.211x10^10 B).  Per
   connection: 8 B of H values, ~1.40 B of Elias-Fano columns
   (``L = 9``, ~2250 B of low parts and ~543 B of high bit vector for a
   degree of 2000), ~0.01 B of S^2 at the measured 0.083 % ratio; per
   row, 41 B of ``rowstart``/``rowlen``/``degree``/``L``/diagonals/S^2
   count.
#. peak RAM of the writer, at the O(open blocks x block) design point:
   at 1 thread **~78 MB** (one 4096-row block of ~78 MB at these
   degrees: both builders default to ``max(2, nthreads)`` window slots,
   but a build only opens what it ships, one open block per thread) and,
   at 16 threads, the default is 16 slots; ``QP_STORE_H_WINDOW`` can
   override that bound.  The
   reader needs **one block, ~78 MB**, plus 64 B per block of block table
   (19 kB at 293 blocks), and its per-team decode arrays are included in
   the replay budget.  Both builds meet this bound -- the map body closes
   every row, the Cholesky gather closes every row in one visit, and the
   window is a bound rather than an allocation: slots allocate on demand.
   The high-water diagnostic counts retained capacities after retirement
   as well as open slots; historical numbers predating that accounting
   are not comparable.  Measured anchor on N2 (degree 929, 62 blocks of 4096 rows):
   high-water 110.910 MB, i.e. the two window slots' blocks at ~55 MB
   each, and the same 110.910 MB with the window raised to 8 -- so the
   ``4096 x degree x ~9.3 B`` per-block estimate above stands, and 78 MB
   is the per-block figure at degree 2000, ~156 MB for the two slots a
   single-threaded build opens.
#. wall time: unknown.  The build pass is one walk; the v3 replay wall
   time at 4 threads is **unknown**, and the 18.86x replay figure is a
   16-thread BeeGFS version-1 measurement, not a prediction for this
   format on this machine.



Providers
---------

.. c:var:: bool ci_converged


    File : :file:`davidson/diagonalize_ci.irp.f`

    .. code:: fortran

        double precision, allocatable	:: ci_electronic_energy	(N_states_diag)
        double precision, allocatable	:: ci_eigenvectors	(N_det,N_states_diag)
        double precision, allocatable	:: ci_s2	(N_states_diag)
        logical	:: ci_converged


    Eigenvectors/values of the |CI| matrix and its convergence status

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`all_mo_integrals`
       * :c:data:`csf_based`
       * :c:data:`diag_algorithm`
       * :c:data:`dressing_column_h`
       * :c:data:`expected_s2`
       * :c:data:`h_matrix_all_dets`
       * :c:data:`mpi_master`
       * :c:data:`n_csf`
       * :c:data:`n_det`
       * :c:data:`n_int`
       * :c:data:`n_states`
       * :c:data:`n_states_diag`
       * :c:data:`nthreads_davidson`
       * :c:data:`only_expected_s2`
       * :c:data:`pg_irrep_allowed`
       * :c:data:`pg_irrep_filter`
       * :c:data:`pg_label_ierr`
       * :c:data:`pg_n_col`
       * :c:data:`pg_n_col`
       * :c:data:`pg_thresh`
       * :c:data:`psi_coef`
       * :c:data:`psi_det`
       * :c:data:`s2_eig`
       * :c:data:`s2_matrix_all_dets`
       * :c:data:`state_following`
       * :c:data:`threshold_davidson`

    Needed by:

    .. hlist::
       :columns: 3

       * :c:data:`ci_energy`


.. c:var:: double ci_eigenvectors


    File : :file:`davidson/diagonalize_ci.irp.f`

    .. code:: fortran

        double precision, allocatable	:: ci_electronic_energy	(N_states_diag)
        double precision, allocatable	:: ci_eigenvectors	(N_det,N_states_diag)
        double precision, allocatable	:: ci_s2	(N_states_diag)
        logical	:: ci_converged


    Eigenvectors/values of the |CI| matrix and its convergence status

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`all_mo_integrals`
       * :c:data:`csf_based`
       * :c:data:`diag_algorithm`
       * :c:data:`dressing_column_h`
       * :c:data:`expected_s2`
       * :c:data:`h_matrix_all_dets`
       * :c:data:`mpi_master`
       * :c:data:`n_csf`
       * :c:data:`n_det`
       * :c:data:`n_int`
       * :c:data:`n_states`
       * :c:data:`n_states_diag`
       * :c:data:`nthreads_davidson`
       * :c:data:`only_expected_s2`
       * :c:data:`pg_irrep_allowed`
       * :c:data:`pg_irrep_filter`
       * :c:data:`pg_label_ierr`
       * :c:data:`pg_n_col`
       * :c:data:`pg_n_col`
       * :c:data:`pg_thresh`
       * :c:data:`psi_coef`
       * :c:data:`psi_det`
       * :c:data:`s2_eig`
       * :c:data:`s2_matrix_all_dets`
       * :c:data:`state_following`
       * :c:data:`threshold_davidson`

    Needed by:

    .. hlist::
       :columns: 3

       * :c:data:`ci_energy`


.. c:var:: double ci_electronic_energy


    File : :file:`davidson/diagonalize_ci.irp.f`

    .. code:: fortran

        double precision, allocatable	:: ci_electronic_energy	(N_states_diag)
        double precision, allocatable	:: ci_eigenvectors	(N_det,N_states_diag)
        double precision, allocatable	:: ci_s2	(N_states_diag)
        logical	:: ci_converged


    Eigenvectors/values of the |CI| matrix and its convergence status

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`all_mo_integrals`
       * :c:data:`csf_based`
       * :c:data:`diag_algorithm`
       * :c:data:`dressing_column_h`
       * :c:data:`expected_s2`
       * :c:data:`h_matrix_all_dets`
       * :c:data:`mpi_master`
       * :c:data:`n_csf`
       * :c:data:`n_det`
       * :c:data:`n_int`
       * :c:data:`n_states`
       * :c:data:`n_states_diag`
       * :c:data:`nthreads_davidson`
       * :c:data:`only_expected_s2`
       * :c:data:`pg_irrep_allowed`
       * :c:data:`pg_irrep_filter`
       * :c:data:`pg_label_ierr`
       * :c:data:`pg_n_col`
       * :c:data:`pg_n_col`
       * :c:data:`pg_thresh`
       * :c:data:`psi_coef`
       * :c:data:`psi_det`
       * :c:data:`s2_eig`
       * :c:data:`s2_matrix_all_dets`
       * :c:data:`state_following`
       * :c:data:`threshold_davidson`

    Needed by:

    .. hlist::
       :columns: 3

       * :c:data:`ci_energy`


.. c:var:: double ci_energy


    File : :file:`davidson/diagonalize_ci.irp.f`

    .. code:: fortran

        double precision, allocatable	:: ci_energy	(N_states_diag)


    :c:data:`n_states` lowest eigenvalues of the |CI| matrix

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`ci_electronic_energy`
       * :c:data:`human_t0`
       * :c:data:`mpi_master`
       * :c:data:`n_det`
       * :c:data:`n_states`
       * :c:data:`n_states_diag`
       * :c:data:`nuclear_repulsion`
       * :c:data:`output_wall_time_0`
       * :c:data:`pg_n_col`



.. c:var:: double ci_s2


    File : :file:`davidson/diagonalize_ci.irp.f`

    .. code:: fortran

        double precision, allocatable	:: ci_electronic_energy	(N_states_diag)
        double precision, allocatable	:: ci_eigenvectors	(N_det,N_states_diag)
        double precision, allocatable	:: ci_s2	(N_states_diag)
        logical	:: ci_converged


    Eigenvectors/values of the |CI| matrix and its convergence status

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`all_mo_integrals`
       * :c:data:`csf_based`
       * :c:data:`diag_algorithm`
       * :c:data:`dressing_column_h`
       * :c:data:`expected_s2`
       * :c:data:`h_matrix_all_dets`
       * :c:data:`mpi_master`
       * :c:data:`n_csf`
       * :c:data:`n_det`
       * :c:data:`n_int`
       * :c:data:`n_states`
       * :c:data:`n_states_diag`
       * :c:data:`nthreads_davidson`
       * :c:data:`only_expected_s2`
       * :c:data:`pg_irrep_allowed`
       * :c:data:`pg_irrep_filter`
       * :c:data:`pg_label_ierr`
       * :c:data:`pg_n_col`
       * :c:data:`pg_n_col`
       * :c:data:`pg_thresh`
       * :c:data:`psi_coef`
       * :c:data:`psi_det`
       * :c:data:`s2_eig`
       * :c:data:`s2_matrix_all_dets`
       * :c:data:`state_following`
       * :c:data:`threshold_davidson`

    Needed by:

    .. hlist::
       :columns: 3

       * :c:data:`ci_energy`


.. c:var:: char diag_algorithm


    File : :file:`davidson/diagonalization_hs2_dressed.irp.f`

    .. code:: fortran

        character*(64)	:: diag_algorithm


    Diagonalization algorithm (Davidson or Lapack)

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`n_det`
       * :c:data:`n_det_max_full`
       * :c:data:`n_states`

    Needed by:

    .. hlist::
       :columns: 3

       * :c:data:`ci_electronic_energy`


.. c:var:: int dressed_column_idx


    File : :file:`davidson/diagonalization_hs2_dressed.irp.f`

    .. code:: fortran

        integer(size_t), allocatable	:: dressed_column_idx	(N_states)


    Index of the dressed columns

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`n_det`
       * :c:data:`n_states`
       * :c:data:`psi_coef`



.. c:var:: double overlap_states


    File : :file:`davidson/overlap_states.irp.f`

    .. code:: fortran

        double precision, allocatable	:: overlap_states	(N_states,N_states)
        double precision, allocatable	:: overlap_states_inv	(N_states,N_states)



    S_kl = ck.T x cl
         = psi_coef(:,k).T x psi_coef(:,l)


    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`n_det`
       * :c:data:`n_states`
       * :c:data:`psi_coef`



.. c:var:: double overlap_states_inv


    File : :file:`davidson/overlap_states.irp.f`

    .. code:: fortran

        double precision, allocatable	:: overlap_states	(N_states,N_states)
        double precision, allocatable	:: overlap_states_inv	(N_states,N_states)



    S_kl = ck.T x cl
         = psi_coef(:,k).T x psi_coef(:,l)


    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`n_det`
       * :c:data:`n_states`
       * :c:data:`psi_coef`



.. c:var:: double psi_energy


    File : :file:`davidson/u0_hs2_u0.irp.f`

    .. code:: fortran

        double precision, allocatable	:: psi_energy	(N_states)
        double precision, allocatable	:: psi_s2	(N_states)


    psi_energy(i) = :math:`\langle \Psi_i | H | \Psi_i \rangle`

    psi_s2(i) = :math:`\langle \Psi_i | S^2 | \Psi_i \rangle`

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`h_matrix_all_dets`
       * :c:data:`n_det`
       * :c:data:`n_det_max_full`
       * :c:data:`n_int`
       * :c:data:`n_states`
       * :c:data:`psi_coef`
       * :c:data:`psi_det`
       * :c:data:`psi_det_size`
       * :c:data:`s2_matrix_all_dets`

    Needed by:

    .. hlist::
       :columns: 3

       * :c:data:`psi_energy_with_nucl_rep`


.. c:var:: double psi_energy_two_e


    File : :file:`davidson/u0_wee_u0.irp.f`

    .. code:: fortran

        double precision, allocatable	:: psi_energy_two_e	(N_states)


    Energy of the current wave function

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`n_det`
       * :c:data:`n_int`
       * :c:data:`n_states`
       * :c:data:`psi_coef`
       * :c:data:`psi_det`
       * :c:data:`psi_det_size`



.. c:var:: double psi_energy_two_e_trans


    File : :file:`davidson/u0_wee_u0.irp.f`

    .. code:: fortran

        double precision, allocatable	:: psi_energy_two_e_trans	(N_states,N_states)


    psi_energy_two_e_trans(istate,jstate) = <Psi_istate\|W_ee \|Psi_jstate>

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`all_mo_integrals`
       * :c:data:`big_array_coulomb_integrals`
       * :c:data:`mo_integrals_map`
       * :c:data:`n_det`
       * :c:data:`n_int`
       * :c:data:`n_states`
       * :c:data:`psi_coef`
       * :c:data:`psi_det`
       * :c:data:`ref_bitmask_two_e_energy`



.. c:var:: double psi_energy_with_nucl_rep


    File : :file:`davidson/u0_hs2_u0.irp.f`

    .. code:: fortran

        double precision, allocatable	:: psi_energy_with_nucl_rep	(N_states)


    Energy of the wave function with the nuclear repulsion energy.

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`n_states`
       * :c:data:`nuclear_repulsion`
       * :c:data:`psi_energy`



.. c:var:: double psi_s2


    File : :file:`davidson/u0_hs2_u0.irp.f`

    .. code:: fortran

        double precision, allocatable	:: psi_energy	(N_states)
        double precision, allocatable	:: psi_s2	(N_states)


    psi_energy(i) = :math:`\langle \Psi_i | H | \Psi_i \rangle`

    psi_s2(i) = :math:`\langle \Psi_i | S^2 | \Psi_i \rangle`

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`h_matrix_all_dets`
       * :c:data:`n_det`
       * :c:data:`n_det_max_full`
       * :c:data:`n_int`
       * :c:data:`n_states`
       * :c:data:`psi_coef`
       * :c:data:`psi_det`
       * :c:data:`psi_det_size`
       * :c:data:`s2_matrix_all_dets`

    Needed by:

    .. hlist::
       :columns: 3

       * :c:data:`psi_energy_with_nucl_rep`



Subroutines / functions
-----------------------

.. c:function:: void davidson_diag_csf_hjj(void)


    File : :file:`davidson/diagonalization_hcsf_dressed.irp.f`

    .. code:: fortran

        subroutine davidson_diag_csf_hjj(dets_in,u_in,H_jj,energies,dim_in,sze,sze_csf,N_st,N_st_diag_in,Nint,dressing_state,converged)


    Davidson diagonalization with specific diagonal elements of the H matrix

    H_jj : specific diagonal H matrix elements to diagonalize de Davidson

    dets_in : bitmasks corresponding to determinants

    u_in : guess coefficients on the various states. Overwritten
      on exit

    dim_in : leftmost dimension of u_in

    sze : Number of determinants

    N_st : Number of eigenstates

    N_st_diag_in : Number of states in which H is diagonalized. Assumed > sze

    Initial guess vectors are not necessarily orthonormal

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`davidson_sze_max`
       * :c:data:`disk_based_davidson`
       * :c:data:`dressed_column_idx`
       * :c:data:`dressing_column_h`
       * :c:data:`expected_s2`
       * :c:data:`n_csf`
       * :c:data:`n_det`
       * :c:data:`n_int`
       * :c:data:`nproc`
       * :c:data:`nthreads_davidson`
       * :c:data:`nuclear_repulsion`
       * :c:data:`psi_bilinear_matrix_values`
       * :c:data:`psi_bilinear_matrix_order_reverse`
       * :c:data:`psi_coef`
       * :c:data:`psi_det_alpha_unique`
       * :c:data:`psi_det_beta_unique`
       * :c:data:`qp_max_mem`
       * :c:data:`state_following`
       * :c:data:`threshold_davidson`
       * :c:data:`threshold_davidson_from_pt2`
       * :c:data:`threshold_davidson_pt2`

    Called by:

    .. hlist::
       :columns: 3

       * :c:func:`davidson_diag_h_csf`

    Calls:

    .. hlist::
       :columns: 3

       * :c:func:`check_mem`
       * :c:func:`convertwffromcsftodet`
       * :c:func:`convertwffromdettocsf`
       * :c:func:`davidson_json_begin`
       * :c:func:`davidson_json_end`
       * :c:func:`davidson_json_step`
       * :c:func:`davidson_json_step_commit`
       * :c:func:`dgemm`
       * :c:func:`dswap`
       * :c:func:`dsygv`
       * :c:func:`h_u_0_nstates_openmp`
       * :c:func:`mmap_create_d`
       * :c:func:`mmap_destroy`
       * :c:func:`normalize`
       * :c:func:`nullify_small_elements`
       * :c:func:`qp_bug`
       * :c:func:`random_number`
       * :c:func:`resident_memory`
       * :c:func:`write_double`
       * :c:func:`write_int`
       * :c:func:`write_time`

    Touches:

    .. hlist::
       :columns: 3

       * :c:data:`nthreads_davidson`


.. c:function:: void davidson_diag_h_csf(void)


    File : :file:`davidson/diagonalization_hcsf_dressed.irp.f`

    .. code:: fortran

        subroutine davidson_diag_h_csf(dets_in,u_in,dim_in,energies,sze,sze_csf,N_st,N_st_diag,Nint,dressing_state,converged)


    Davidson diagonalization.

    dets_in : bitmasks corresponding to determinants

    u_in : guess coefficients on the various states. Overwritten
      on exit

    dim_in : leftmost dimension of u_in

    sze : Number of determinants

    N_st : Number of eigenstates

    Initial guess vectors are not necessarily orthonormal

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`all_mo_integrals`
       * :c:data:`dressing_column_h`

    Called by:

    .. hlist::
       :columns: 3

       * :c:data:`ci_electronic_energy`

    Calls:

    .. hlist::
       :columns: 3

       * :c:func:`davidson_diag_csf_hjj`

    Touches:

    .. hlist::
       :columns: 3

       * :c:data:`nthreads_davidson`


.. c:function:: void davidson_diag_hjj_sjj(void)


    File : :file:`davidson/diagonalization_hs2_dressed.irp.f`

    .. code:: fortran

        subroutine davidson_diag_hjj_sjj(dets_in,u_in,H_jj,s2_out,energies,dim_in,sze,N_st,N_st_diag_in,Nint,dressing_state,converged)


    Davidson diagonalization with specific diagonal elements of the H matrix

    H_jj : specific diagonal H matrix elements to diagonalize de Davidson

    S2_out : Output : s^2

    dets_in : bitmasks corresponding to determinants

    u_in : guess coefficients on the various states. Overwritten
      on exit

    dim_in : leftmost dimension of u_in

    sze : Number of determinants

    N_st : Number of eigenstates

    N_st_diag_in : Number of states in which H is diagonalized. Assumed > sze

    Initial guess vectors are not necessarily orthonormal

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`davidson_sze_max`
       * :c:data:`disk_based_davidson`
       * :c:data:`do_mo_cholesky`
       * :c:data:`dressed_column_idx`
       * :c:data:`dressing_column_h`
       * :c:data:`expected_s2`
       * :c:data:`ezfio_filename`
       * :c:data:`mo_integrals_cache_shift`
       * :c:data:`mo_num`
       * :c:data:`n_det`
       * :c:data:`n_int`
       * :c:data:`nproc`
       * :c:data:`nthreads_davidson`
       * :c:data:`nuclear_repulsion`
       * :c:data:`only_expected_s2`
       * :c:data:`psi_bilinear_matrix_values`
       * :c:data:`psi_bilinear_matrix_order_reverse`
       * :c:data:`psi_coef`
       * :c:data:`psi_det_alpha_unique`
       * :c:data:`psi_det_beta_unique`
       * :c:data:`qp_max_mem`
       * :c:data:`state_following`
       * :c:data:`store_h`
       * :c:data:`store_h_file`
       * :c:data:`store_h_io`
       * :c:data:`threshold_davidson`
       * :c:data:`threshold_davidson_from_pt2`
       * :c:data:`threshold_davidson_pt2`

    Called by:

    .. hlist::
       :columns: 3

       * :c:func:`davidson_diag_hs2`

    Calls:

    .. hlist::
       :columns: 3

       * :c:func:`check_mem`
       * :c:func:`davidson_apply_stats_add`
       * :c:func:`davidson_apply_stats_driver_enter`
       * :c:func:`davidson_apply_stats_driver_exit`
       * :c:func:`davidson_json_begin`
       * :c:func:`davidson_json_end`
       * :c:func:`davidson_json_step`
       * :c:func:`davidson_json_step_commit`
       * :c:func:`dgemm`
       * :c:func:`dswap`
       * :c:func:`dsygv`
       * :c:func:`h_s2_u_0_nstates_openmp`
       * :c:func:`h_store_davidson_enter`
       * :c:func:`h_store_davidson_exit`
       * :c:func:`mmap_create_d`
       * :c:func:`mmap_create_s`
       * :c:func:`mmap_destroy`
       * :c:func:`normalize`
       * :c:func:`nullify_small_elements`
       * :c:func:`pg_det_state_labels`
       * :c:func:`qp_bug`
       * :c:func:`random_number`
       * :c:func:`resident_memory`
       * :c:func:`sgemm`
       * :c:func:`wall_time`
       * :c:func:`write_double`
       * :c:func:`write_int`
       * :c:func:`write_time`

    Touches:

    .. hlist::
       :columns: 3

       * :c:data:`nthreads_davidson`


.. c:function:: void davidson_diag_hs2(void)


    File : :file:`davidson/diagonalization_hs2_dressed.irp.f`

    .. code:: fortran

        subroutine davidson_diag_hs2(dets_in,u_in,s2_out,dim_in,energies,sze,N_st,N_st_diag,Nint,dressing_state,converged)


    Davidson diagonalization.

    dets_in : bitmasks corresponding to determinants

    u_in : guess coefficients on the various states. Overwritten
      on exit

    dim_in : leftmost dimension of u_in

    sze : Number of determinants

    N_st : Number of eigenstates

    Initial guess vectors are not necessarily orthonormal

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`all_mo_integrals`
       * :c:data:`dressing_column_h`

    Called by:

    .. hlist::
       :columns: 3

       * :c:data:`ci_electronic_energy`

    Calls:

    .. hlist::
       :columns: 3

       * :c:func:`davidson_diag_hjj_sjj`

    Touches:

    .. hlist::
       :columns: 3

       * :c:data:`nthreads_davidson`


.. c:function:: void davidson_diag_nonsym_h(void)


    File : :file:`davidson/diagonalization_nonsym_h_dressed.irp.f`

    .. code:: fortran

        subroutine davidson_diag_nonsym_h(dets_in, u_in, dim_in, energies, sze, N_st, N_st_diag, Nint, dressing_state, converged)



    non-sym Davidson diagonalization.

    dets_in : bitmasks corresponding to determinants

    u_in : guess coefficients on the various states. Overwritten on exit

    dim_in : leftmost dimension of u_in

    sze : Number of determinants

    N_st : Number of eigenstates

    Initial guess vectors are not necessarily orthonormal


    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`all_mo_integrals`
       * :c:data:`dressing_column_h`
       * :c:data:`overlap_states`

    Calls:

    .. hlist::
       :columns: 3

       * :c:func:`davidson_diag_nonsym_hjj`

    Touches:

    .. hlist::
       :columns: 3

       * :c:data:`nthreads_davidson`


.. c:function:: void davidson_diag_nonsym_hjj(void)


    File : :file:`davidson/diagonalization_nonsym_h_dressed.irp.f`

    .. code:: fortran

        subroutine davidson_diag_nonsym_hjj(dets_in, u_in, H_jj, energies, dim_in, sze, N_st, N_st_diag_in, Nint, dressing_state, converged)



    non-sym Davidson diagonalization with specific diagonal elements of the H matrix

    H_jj : specific diagonal H matrix elements to diagonalize de Davidson

    dets_in : bitmasks corresponding to determinants

    u_in : guess coefficients on the various states. Overwritten on exit

    dim_in : leftmost dimension of u_in

    sze : Number of determinants

    N_st : Number of eigenstates

    N_st_diag_in : Number of states in which H is diagonalized. Assumed > sze

    Initial guess vectors are not necessarily orthonormal


    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`davidson_sze_max`
       * :c:data:`disk_based_davidson`
       * :c:data:`dressing_column_h`
       * :c:data:`expected_s2`
       * :c:data:`ezfio_work_dir`
       * :c:data:`n_det`
       * :c:data:`n_int`
       * :c:data:`nproc`
       * :c:data:`nthreads_davidson`
       * :c:data:`nuclear_repulsion`
       * :c:data:`overlap_states`
       * :c:data:`psi_bilinear_matrix_values`
       * :c:data:`psi_bilinear_matrix_order_reverse`
       * :c:data:`psi_coef`
       * :c:data:`psi_det_alpha_unique`
       * :c:data:`psi_det_beta_unique`
       * :c:data:`qp_max_mem`
       * :c:data:`state_following`
       * :c:data:`threshold_davidson_from_pt2`
       * :c:data:`threshold_davidson_pt2`
       * :c:data:`threshold_nonsym_davidson`

    Called by:

    .. hlist::
       :columns: 3

       * :c:func:`davidson_diag_nonsym_h`

    Calls:

    .. hlist::
       :columns: 3

       * :c:func:`c_f_pointer`
       * :c:func:`check_mem`
       * :c:func:`davidson_json_begin`
       * :c:func:`davidson_json_end`
       * :c:func:`davidson_json_step`
       * :c:func:`davidson_json_step_commit`
       * :c:func:`dgemm`
       * :c:func:`diag_nonsym_right`
       * :c:func:`h_u_0_nstates_openmp`
       * :c:func:`mmap`
       * :c:func:`munmap`
       * :c:func:`normalize`
       * :c:func:`nullify_small_elements`
       * :c:func:`ortho_qr`
       * :c:func:`random_number`
       * :c:func:`resident_memory`
       * :c:func:`write_double`
       * :c:func:`write_int`
       * :c:func:`write_time`

    Touches:

    .. hlist::
       :columns: 3

       * :c:data:`nthreads_davidson`


.. c:function:: void davidson_json_end(void)


    File : :file:`davidson/davidson_json_end.irp.f`

    .. code:: fortran

        subroutine davidson_json_end(itertot, converged)


    Finish the JSON block of the Davidson solve opened by
    :c:func:`davidson_json_begin` and filled by :c:func:`davidson_json_step`.
    The final fields and the complete=converged commit metadata are published in
    one transaction, including when no step was recorded.

    This is a plain procedure of an `.irp.f` file so that it may use `qp_json`
    and `c_functions`: its state module `davidson_json` is a plain `.f90` module,
    and a plain module may not use another project module because the build does
    not order plain objects against each other.

    Called by:

    .. hlist::
       :columns: 3

       * :c:func:`davidson_diag_csf_hjj`
       * :c:func:`davidson_diag_hjj_sjj`
       * :c:func:`davidson_diag_nonsym_hjj`

    Calls:

    .. hlist::
       :columns: 3

       * :c:func:`davidson_json_base`
       * :c:func:`davidson_json_write_current`
       * :c:func:`json_add`
       * :c:func:`json_txn_abort`
       * :c:func:`json_txn_begin`
       * :c:func:`json_txn_commit`


.. c:function:: void davidson_json_step_commit(void)


    File : :file:`davidson/davidson_json_end.irp.f`

    .. code:: fortran

        subroutine davidson_json_step_commit


    Publish the history accumulated by davidson_json_step as one atomic
    generation.  A failed transaction is aborted without a legacy fallback and
    the pending step is rolled back to the last committed array state.

    Called by:

    .. hlist::
       :columns: 3

       * :c:func:`davidson_diag_csf_hjj`
       * :c:func:`davidson_diag_hjj_sjj`
       * :c:func:`davidson_diag_nonsym_hjj`

    Calls:

    .. hlist::
       :columns: 3

       * :c:func:`davidson_json_base`
       * :c:func:`davidson_json_rollback`
       * :c:func:`davidson_json_step_committed`
       * :c:func:`davidson_json_write_current`
       * :c:func:`json_txn_abort`
       * :c:func:`json_txn_begin`
       * :c:func:`json_txn_commit`


.. c:function:: void davidson_json_write_current(void)


    File : :file:`davidson/davidson_json_end.irp.f`

    .. code:: fortran

        subroutine davidson_json_write_current


    Stage the header and all accumulated arrays in the open JSON transaction.
    The arrays remain flat with the state index fastest.

    Called by:

    .. hlist::
       :columns: 3

       * :c:func:`davidson_json_end`
       * :c:func:`davidson_json_step_commit`

    Calls:

    .. hlist::
       :columns: 3

       * :c:func:`davidson_json_base`
       * :c:func:`json_add`


.. c:function:: void diagonalize_ci(void)


    File : :file:`davidson/diagonalize_ci.irp.f`

    .. code:: fortran

        subroutine diagonalize_CI


    Replace the coefficients of the |CI| states by the coefficients of the
    eigenstates of the |CI| matrix.

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`ci_electronic_energy`
       * :c:data:`ci_electronic_energy`
       * :c:data:`ci_electronic_energy`
       * :c:data:`ci_energy`
       * :c:data:`ci_electronic_energy`
       * :c:data:`n_det`
       * :c:data:`n_states`
       * :c:data:`psi_coef`
       * :c:data:`psi_energy`
       * :c:data:`psi_energy`

    Touches:

    .. hlist::
       :columns: 3

       * :c:data:`ci_electronic_energy`
       * :c:data:`ci_electronic_energy`
       * :c:data:`ci_electronic_energy`
       * :c:data:`ci_energy`
       * :c:data:`ci_electronic_energy`
       * :c:data:`psi_coef`
       * :c:data:`psi_energy`
       * :c:data:`psi_energy`


.. c:function:: void h_s2_u_0_nstates(void)


    File : :file:`davidson/davidson_parallel.irp.f`

    .. code:: fortran

        subroutine H_S2_u_0_nstates(v_0,s_0,u_0,N_st,sze)


    Computes $v_0 = H | u_0\rangle$ and $s_0 = S^2  | u_0\rangle$

    n : number of determinants

    H_jj : array of $\langle j | H | j \rangle$

    S2_jj : array of $\langle j | S^2 | j \rangle$

    In-process port of the former distributed variant of
    `H_S2_u_0_nstates' (the task server was removed, 2026-11-12): the
    work is the
    same stream of (imin, imax, ishift, istep) column chunks (tasksize
    20000, istep = 2 on the first half of the determinant space) that
    the single in-process worker consumed from the task server; each
    chunk is computed by `H_S2_u_0_nstates_openmp_work', which carries
    its own `NUM_THREADS(nthreads_davidson)' OpenMP team - the
    parallelism the former layer only mediated. The chunks touch
    disjoint columns, so the accumulation is order-independent: the
    result is bit-identical for any thread count. The outputs are
    zeroed over the full (sze, N_st) block first, exactly as the former
    collector did before accumulating the worker results (the callers,
    e.g. u0_hs2_u0, pass freshly allocated, not pre-zeroed arrays).

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`do_mo_cholesky`
       * :c:data:`mpi_initialized`
       * :c:data:`n_det`
       * :c:data:`n_det_max_full`
       * :c:data:`nproc`
       * :c:data:`psi_bilinear_matrix_columns_loc`
       * :c:data:`psi_bilinear_matrix_order_reverse`
       * :c:data:`psi_bilinear_matrix_order_transp_reverse`
       * :c:data:`psi_bilinear_matrix_transp_values`
       * :c:data:`psi_bilinear_matrix_values`
       * :c:data:`psi_det_alpha_unique`
       * :c:data:`psi_det_beta_unique`
       * :c:data:`qp_max_mem`
       * :c:data:`ref_bitmask_energy`

    Called by:

    .. hlist::
       :columns: 3

       * :c:func:`davidson_diag_hjj_sjj`
       * :c:func:`u_0_hs2_u_0`

    Calls:

    .. hlist::
       :columns: 3

       * :c:func:`dset_order_big`
       * :c:func:`dtranspose`
       * :c:func:`h_s2_u_0_nstates_openmp_work`
       * :c:func:`h_store_apply_finish`
       * :c:func:`h_store_conn_acc_add`


.. c:function:: void h_s2_u_0_nstates_openmp(void)


    File : :file:`davidson/u0_hs2_u0.irp.f`

    .. code:: fortran

        subroutine H_S2_u_0_nstates_openmp(v_0,s_0,u_0,N_st,sze)


    Computes $v_0 = H | u_0\rangle$ and $s_0 = S^2  | u_0\rangle$.

    Assumes that the determinants are in psi_det

    istart, iend, ishift, istep split the work between the OpenMP threads.

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`do_mo_cholesky`
       * :c:data:`n_det`
       * :c:data:`n_det_max_full`
       * :c:data:`n_int`
       * :c:data:`nthreads_davidson`
       * :c:data:`psi_bilinear_matrix_order_reverse`
       * :c:data:`psi_bilinear_matrix_values`
       * :c:data:`qp_max_mem`
       * :c:data:`store_h`

    Called by:

    .. hlist::
       :columns: 3

       * :c:func:`davidson_diag_hjj_sjj`
       * :c:func:`u_0_hs2_u_0`

    Calls:

    .. hlist::
       :columns: 3

       * :c:func:`davidson_apply_stats_add`
       * :c:func:`dset_order_big`
       * :c:func:`dtranspose`
       * :c:func:`h_s2_u_0_nstates_openmp_fingerprint`
       * :c:func:`h_s2_u_0_nstates_openmp_work`
       * :c:func:`h_store_apply_finish`
       * :c:func:`h_store_conn_acc_add`
       * :c:func:`wall_time`


.. c:function:: void h_s2_u_0_nstates_openmp_fingerprint(void)


    File : :file:`davidson/u0_hs2_u0.irp.f`

    .. code:: fortran

        subroutine H_S2_u_0_nstates_openmp_fingerprint(n_int_in,n_det_in)


    Compute and record the determinant-set fingerprint for the stored-H file.
    This callee owns the determinant providers; the dispatcher calls it only
    when store_h is enabled, so the disabled path does not build psi_det.

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`mo_num`
       * :c:data:`psi_det`

    Called by:

    .. hlist::
       :columns: 3

       * :c:func:`h_s2_u_0_nstates_openmp`

    Calls:

    .. hlist::
       :columns: 3

       * :c:func:`h_store_set_det_fingerprint`


.. c:function:: void h_s2_u_0_nstates_openmp_work(void)


    File : :file:`davidson/u0_hs2_u0.irp.f`

    .. code:: fortran

        subroutine H_S2_u_0_nstates_openmp_work(v_t,s_t,u_t,N_st,sze,istart,iend,ishift,istep)


    Computes $v_t = H | u_t\rangle$ and $s_t = S^2  | u_t\rangle$

    Default should be 1,N_det,0,1

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`all_mo_integrals`
       * :c:data:`n_det`
       * :c:data:`n_int`
       * :c:data:`ref_bitmask_energy`

    Called by:

    .. hlist::
       :columns: 3

       * :c:func:`h_s2_u_0_nstates_openmp`

    Calls:

    .. hlist::
       :columns: 3

       * :c:func:`h_s2_u_0_nstates_openmp_work_1`
       * :c:func:`h_s2_u_0_nstates_openmp_work_2`
       * :c:func:`h_s2_u_0_nstates_openmp_work_3`
       * :c:func:`h_s2_u_0_nstates_openmp_work_4`
       * :c:func:`h_s2_u_0_nstates_openmp_work_n_int`


.. c:function:: void h_s2_u_0_nstates_openmp_work_1(void)


    File : :file:`davidson/u0_hs2_u0.irp.f_template_2108`

    .. code:: fortran

        subroutine H_S2_u_0_nstates_openmp_work_1(v_t,s_t,u_t,N_st,sze,istart,iend,ishift,istep)


    Computes $v_t = H | u_t \rangle$ and $s_t = S^2 | u_t\rangle$

    Default should be 1,N_det,0,1

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`do_mo_cholesky`
       * :c:data:`n_det`
       * :c:data:`n_int`
       * :c:data:`nthreads_davidson`
       * :c:data:`psi_bilinear_matrix_columns_loc`
       * :c:data:`psi_bilinear_matrix_order_transp_reverse`
       * :c:data:`psi_bilinear_matrix_transp_rows_loc`
       * :c:data:`psi_bilinear_matrix_transp_values`
       * :c:data:`psi_bilinear_matrix_values`
       * :c:data:`psi_det_alpha_unique`
       * :c:data:`psi_det_beta_unique`
       * :c:data:`singles_alpha_csc`
       * :c:data:`singles_alpha_csc_idx`
       * :c:data:`singles_beta_csc`
       * :c:data:`singles_beta_csc_idx`

    Called by:

    .. hlist::
       :columns: 3

       * :c:func:`h_s2_u_0_nstates_openmp_work`

    Calls:

    .. hlist::
       :columns: 3

       * :c:func:`get_all_spin_singles`
       * :c:func:`get_all_spin_singles_and_doubles`
       * :c:func:`h_s2_u_0_nstates_openmp_work_1_cholesky`
       * :c:func:`h_s2_u_0_nstates_openmp_work_1_gather`
       * :c:func:`h_store_add`
       * :c:func:`h_store_apply_abort`
       * :c:func:`h_store_deg`
       * :c:func:`h_store_diag`
       * :c:func:`i_h_j_double_alpha_beta_s2`
       * :c:func:`i_h_j_double_spin`
       * :c:func:`i_h_j_single_spin`


.. c:function:: void h_s2_u_0_nstates_openmp_work_1_cholesky(void)


    File : :file:`davidson/u0_hs2_u0.irp.f_template_2108`

    .. code:: fortran

        subroutine H_S2_u_0_nstates_openmp_work_1_cholesky(v_t,s_t,u_t,N_st,sze,istart,iend,ishift,istep)


    Computes $v_t = H | u_t \rangle$ and $s_t = S^2 | u_t\rangle$

    Default should be 1,N_det,0,1

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`cholesky_mo_num`
       * :c:data:`mo_integrals_map`
       * :c:data:`mo_num`
       * :c:data:`n_det`
       * :c:data:`n_int`
       * :c:data:`nthreads_davidson`
       * :c:data:`psi_bilinear_matrix_columns_loc`
       * :c:data:`psi_bilinear_matrix_order_transp_reverse`
       * :c:data:`psi_bilinear_matrix_transp_rows_loc`
       * :c:data:`psi_bilinear_matrix_transp_values`
       * :c:data:`psi_bilinear_matrix_values`
       * :c:data:`psi_det_alpha_unique`
       * :c:data:`psi_det_beta_unique`
       * :c:data:`singles_alpha_csc`
       * :c:data:`singles_alpha_csc_idx`
       * :c:data:`singles_beta_csc`
       * :c:data:`singles_beta_csc_idx`

    Called by:

    .. hlist::
       :columns: 3

       * :c:func:`h_s2_u_0_nstates_openmp_work_1`

    Calls:

    .. hlist::
       :columns: 3

       * :c:func:`bitstring_to_list`
       * :c:func:`davidson_apply_stats_add`
       * :c:func:`davidson_apply_stats_begin`
       * :c:func:`davidson_apply_stats_bytes`
       * :c:func:`davidson_apply_stats_census`
       * :c:func:`davidson_apply_stats_col_occ`
       * :c:func:`davidson_apply_stats_conn`
       * :c:func:`davidson_apply_stats_end_work`
       * :c:func:`davidson_apply_stats_kcol`
       * :c:func:`get_all_spin_doubles`
       * :c:func:`get_all_spin_singles`
       * :c:func:`get_double_excitation_spin`
       * :c:func:`get_mo_two_e_integrals_ij`
       * :c:func:`get_single_excitation_spin`
       * :c:func:`h_store_add`
       * :c:func:`h_store_deg`
       * :c:func:`h_store_diag`
       * :c:func:`i_h_j_single_spin`
       * :c:func:`wall_time`


.. c:function:: void h_s2_u_0_nstates_openmp_work_1_gather(void)


    File : :file:`davidson/u0_hs2_u0.irp.f_template_2108`

    .. code:: fortran

        subroutine H_S2_u_0_nstates_openmp_work_1_gather(v_t,s_t,u_t,N_st,sze,istart,iend,ishift,istep)


     Cholesky BUILD apply: $v_t = H|u_t
    angle$ and $s_t = S^2|u_t
    angle$
     computed as a row-complete GATHER, one finished row per determinant
     for the streaming writer of h_store.

     Same four connection families and the same elements as the Cholesky
     walk (1_cholesky), but each row's own connections are enumerated
     once, from the row itself, so the row is final when the visit ends and
     the writer never has to hold an accumulator proportional to nnz:

       alpha/beta doubles  row-batched i_H_j_double_alpha_beta_s2 over the
                           alpha partners of one beta column; it returns
                           both H and S^2 (the mutual-exchange term)
       alpha singles      i_H_j_single_spin, spin 1
       alpha doubles      i_H_j_double_spin on the alpha spin keys
       beta singles       i_H_j_single_spin, spin 2
       beta doubles       i_H_j_double_spin on the beta spin keys
       diagonal           diag_H_mat_elem / diag_S_mat_elem, emitted last

     The order above is the order the merged map body uses and the order
     the stored row documents; the diagonal is last, which is what closes
     the row at the writer (h_store_diag -> h_store_flush_row).

     Rows are visited over blocks of BLK_ROWS rows, block-parallel, in
     determinant order inside a block.  The order is required: the beta
     single-excitation list comes from one get_all_spin_singles over the
     whole beta space, amortised by keeping the previous beta column
     (kcol_prev) -- once per column instead of once per row.  It is also
     what makes the writer's window nthreads blocks wide instead of
     thousands: a thread owns one block at a time.

     Cost: ~2 walk applies per build at one thread (the same-spin families
     pay one or two ddot(cholesky_mo_num) per element where the walk reads
     a slab-resident array), paid once per determinant space; the replays
     that follow are unaffected.  Memory: the row buffers per thread, plus
     what the writer holds (open blocks x block), never O(nnz).

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`all_mo_integrals`
       * :c:data:`n_det`
       * :c:data:`n_int`
       * :c:data:`nthreads_davidson`
       * :c:data:`psi_bilinear_matrix_columns_loc`
       * :c:data:`psi_bilinear_matrix_order_transp_reverse`
       * :c:data:`psi_bilinear_matrix_transp_rows_loc`
       * :c:data:`psi_bilinear_matrix_transp_values`
       * :c:data:`psi_bilinear_matrix_values`
       * :c:data:`psi_det_alpha_unique`
       * :c:data:`psi_det_beta_unique`

    Called by:

    .. hlist::
       :columns: 3

       * :c:func:`h_s2_u_0_nstates_openmp_work_1`

    Calls:

    .. hlist::
       :columns: 3

       * :c:func:`get_all_spin_doubles`
       * :c:func:`get_all_spin_singles`
       * :c:func:`h_store_add`
       * :c:func:`h_store_diag`
       * :c:func:`i_h_j_double_alpha_beta_s2`
       * :c:func:`i_h_j_double_spin`
       * :c:func:`i_h_j_single_spin`


.. c:function:: void h_s2_u_0_nstates_openmp_work_2(void)


    File : :file:`davidson/u0_hs2_u0.irp.f_template_2108`

    .. code:: fortran

        subroutine H_S2_u_0_nstates_openmp_work_2(v_t,s_t,u_t,N_st,sze,istart,iend,ishift,istep)


    Computes $v_t = H | u_t \rangle$ and $s_t = S^2 | u_t\rangle$

    Default should be 1,N_det,0,1

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`do_mo_cholesky`
       * :c:data:`n_det`
       * :c:data:`n_int`
       * :c:data:`nthreads_davidson`
       * :c:data:`psi_bilinear_matrix_columns_loc`
       * :c:data:`psi_bilinear_matrix_order_transp_reverse`
       * :c:data:`psi_bilinear_matrix_transp_rows_loc`
       * :c:data:`psi_bilinear_matrix_transp_values`
       * :c:data:`psi_bilinear_matrix_values`
       * :c:data:`psi_det_alpha_unique`
       * :c:data:`psi_det_beta_unique`
       * :c:data:`singles_alpha_csc`
       * :c:data:`singles_alpha_csc_idx`
       * :c:data:`singles_beta_csc`
       * :c:data:`singles_beta_csc_idx`

    Called by:

    .. hlist::
       :columns: 3

       * :c:func:`h_s2_u_0_nstates_openmp_work`

    Calls:

    .. hlist::
       :columns: 3

       * :c:func:`get_all_spin_singles`
       * :c:func:`get_all_spin_singles_and_doubles`
       * :c:func:`h_s2_u_0_nstates_openmp_work_2_cholesky`
       * :c:func:`h_s2_u_0_nstates_openmp_work_2_gather`
       * :c:func:`h_store_add`
       * :c:func:`h_store_apply_abort`
       * :c:func:`h_store_deg`
       * :c:func:`h_store_diag`
       * :c:func:`i_h_j_double_alpha_beta_s2`
       * :c:func:`i_h_j_double_spin`
       * :c:func:`i_h_j_single_spin`


.. c:function:: void h_s2_u_0_nstates_openmp_work_2_cholesky(void)


    File : :file:`davidson/u0_hs2_u0.irp.f_template_2108`

    .. code:: fortran

        subroutine H_S2_u_0_nstates_openmp_work_2_cholesky(v_t,s_t,u_t,N_st,sze,istart,iend,ishift,istep)


    Computes $v_t = H | u_t \rangle$ and $s_t = S^2 | u_t\rangle$

    Default should be 1,N_det,0,1

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`cholesky_mo_num`
       * :c:data:`mo_integrals_map`
       * :c:data:`mo_num`
       * :c:data:`n_det`
       * :c:data:`n_int`
       * :c:data:`nthreads_davidson`
       * :c:data:`psi_bilinear_matrix_columns_loc`
       * :c:data:`psi_bilinear_matrix_order_transp_reverse`
       * :c:data:`psi_bilinear_matrix_transp_rows_loc`
       * :c:data:`psi_bilinear_matrix_transp_values`
       * :c:data:`psi_bilinear_matrix_values`
       * :c:data:`psi_det_alpha_unique`
       * :c:data:`psi_det_beta_unique`
       * :c:data:`singles_alpha_csc`
       * :c:data:`singles_alpha_csc_idx`
       * :c:data:`singles_beta_csc`
       * :c:data:`singles_beta_csc_idx`

    Called by:

    .. hlist::
       :columns: 3

       * :c:func:`h_s2_u_0_nstates_openmp_work_2`

    Calls:

    .. hlist::
       :columns: 3

       * :c:func:`bitstring_to_list`
       * :c:func:`davidson_apply_stats_add`
       * :c:func:`davidson_apply_stats_begin`
       * :c:func:`davidson_apply_stats_bytes`
       * :c:func:`davidson_apply_stats_census`
       * :c:func:`davidson_apply_stats_col_occ`
       * :c:func:`davidson_apply_stats_conn`
       * :c:func:`davidson_apply_stats_end_work`
       * :c:func:`davidson_apply_stats_kcol`
       * :c:func:`get_all_spin_doubles`
       * :c:func:`get_all_spin_singles`
       * :c:func:`get_double_excitation_spin`
       * :c:func:`get_mo_two_e_integrals_ij`
       * :c:func:`get_single_excitation_spin`
       * :c:func:`h_store_add`
       * :c:func:`h_store_deg`
       * :c:func:`h_store_diag`
       * :c:func:`i_h_j_single_spin`
       * :c:func:`wall_time`


.. c:function:: void h_s2_u_0_nstates_openmp_work_2_gather(void)


    File : :file:`davidson/u0_hs2_u0.irp.f_template_2108`

    .. code:: fortran

        subroutine H_S2_u_0_nstates_openmp_work_2_gather(v_t,s_t,u_t,N_st,sze,istart,iend,ishift,istep)


     Cholesky BUILD apply: $v_t = H|u_t
    angle$ and $s_t = S^2|u_t
    angle$
     computed as a row-complete GATHER, one finished row per determinant
     for the streaming writer of h_store.

     Same four connection families and the same elements as the Cholesky
     walk (2_cholesky), but each row's own connections are enumerated
     once, from the row itself, so the row is final when the visit ends and
     the writer never has to hold an accumulator proportional to nnz:

       alpha/beta doubles  row-batched i_H_j_double_alpha_beta_s2 over the
                           alpha partners of one beta column; it returns
                           both H and S^2 (the mutual-exchange term)
       alpha singles      i_H_j_single_spin, spin 1
       alpha doubles      i_H_j_double_spin on the alpha spin keys
       beta singles       i_H_j_single_spin, spin 2
       beta doubles       i_H_j_double_spin on the beta spin keys
       diagonal           diag_H_mat_elem / diag_S_mat_elem, emitted last

     The order above is the order the merged map body uses and the order
     the stored row documents; the diagonal is last, which is what closes
     the row at the writer (h_store_diag -> h_store_flush_row).

     Rows are visited over blocks of BLK_ROWS rows, block-parallel, in
     determinant order inside a block.  The order is required: the beta
     single-excitation list comes from one get_all_spin_singles over the
     whole beta space, amortised by keeping the previous beta column
     (kcol_prev) -- once per column instead of once per row.  It is also
     what makes the writer's window nthreads blocks wide instead of
     thousands: a thread owns one block at a time.

     Cost: ~2 walk applies per build at one thread (the same-spin families
     pay one or two ddot(cholesky_mo_num) per element where the walk reads
     a slab-resident array), paid once per determinant space; the replays
     that follow are unaffected.  Memory: the row buffers per thread, plus
     what the writer holds (open blocks x block), never O(nnz).

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`all_mo_integrals`
       * :c:data:`n_det`
       * :c:data:`n_int`
       * :c:data:`nthreads_davidson`
       * :c:data:`psi_bilinear_matrix_columns_loc`
       * :c:data:`psi_bilinear_matrix_order_transp_reverse`
       * :c:data:`psi_bilinear_matrix_transp_rows_loc`
       * :c:data:`psi_bilinear_matrix_transp_values`
       * :c:data:`psi_bilinear_matrix_values`
       * :c:data:`psi_det_alpha_unique`
       * :c:data:`psi_det_beta_unique`

    Called by:

    .. hlist::
       :columns: 3

       * :c:func:`h_s2_u_0_nstates_openmp_work_2`

    Calls:

    .. hlist::
       :columns: 3

       * :c:func:`get_all_spin_doubles`
       * :c:func:`get_all_spin_singles`
       * :c:func:`h_store_add`
       * :c:func:`h_store_diag`
       * :c:func:`i_h_j_double_alpha_beta_s2`
       * :c:func:`i_h_j_double_spin`
       * :c:func:`i_h_j_single_spin`


.. c:function:: void h_s2_u_0_nstates_openmp_work_3(void)


    File : :file:`davidson/u0_hs2_u0.irp.f_template_2108`

    .. code:: fortran

        subroutine H_S2_u_0_nstates_openmp_work_3(v_t,s_t,u_t,N_st,sze,istart,iend,ishift,istep)


    Computes $v_t = H | u_t \rangle$ and $s_t = S^2 | u_t\rangle$

    Default should be 1,N_det,0,1

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`do_mo_cholesky`
       * :c:data:`n_det`
       * :c:data:`n_int`
       * :c:data:`nthreads_davidson`
       * :c:data:`psi_bilinear_matrix_columns_loc`
       * :c:data:`psi_bilinear_matrix_order_transp_reverse`
       * :c:data:`psi_bilinear_matrix_transp_rows_loc`
       * :c:data:`psi_bilinear_matrix_transp_values`
       * :c:data:`psi_bilinear_matrix_values`
       * :c:data:`psi_det_alpha_unique`
       * :c:data:`psi_det_beta_unique`
       * :c:data:`singles_alpha_csc`
       * :c:data:`singles_alpha_csc_idx`
       * :c:data:`singles_beta_csc`
       * :c:data:`singles_beta_csc_idx`

    Called by:

    .. hlist::
       :columns: 3

       * :c:func:`h_s2_u_0_nstates_openmp_work`

    Calls:

    .. hlist::
       :columns: 3

       * :c:func:`get_all_spin_singles`
       * :c:func:`get_all_spin_singles_and_doubles`
       * :c:func:`h_s2_u_0_nstates_openmp_work_3_cholesky`
       * :c:func:`h_s2_u_0_nstates_openmp_work_3_gather`
       * :c:func:`h_store_add`
       * :c:func:`h_store_apply_abort`
       * :c:func:`h_store_deg`
       * :c:func:`h_store_diag`
       * :c:func:`i_h_j_double_alpha_beta_s2`
       * :c:func:`i_h_j_double_spin`
       * :c:func:`i_h_j_single_spin`


.. c:function:: void h_s2_u_0_nstates_openmp_work_3_cholesky(void)


    File : :file:`davidson/u0_hs2_u0.irp.f_template_2108`

    .. code:: fortran

        subroutine H_S2_u_0_nstates_openmp_work_3_cholesky(v_t,s_t,u_t,N_st,sze,istart,iend,ishift,istep)


    Computes $v_t = H | u_t \rangle$ and $s_t = S^2 | u_t\rangle$

    Default should be 1,N_det,0,1

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`cholesky_mo_num`
       * :c:data:`mo_integrals_map`
       * :c:data:`mo_num`
       * :c:data:`n_det`
       * :c:data:`n_int`
       * :c:data:`nthreads_davidson`
       * :c:data:`psi_bilinear_matrix_columns_loc`
       * :c:data:`psi_bilinear_matrix_order_transp_reverse`
       * :c:data:`psi_bilinear_matrix_transp_rows_loc`
       * :c:data:`psi_bilinear_matrix_transp_values`
       * :c:data:`psi_bilinear_matrix_values`
       * :c:data:`psi_det_alpha_unique`
       * :c:data:`psi_det_beta_unique`
       * :c:data:`singles_alpha_csc`
       * :c:data:`singles_alpha_csc_idx`
       * :c:data:`singles_beta_csc`
       * :c:data:`singles_beta_csc_idx`

    Called by:

    .. hlist::
       :columns: 3

       * :c:func:`h_s2_u_0_nstates_openmp_work_3`

    Calls:

    .. hlist::
       :columns: 3

       * :c:func:`bitstring_to_list`
       * :c:func:`davidson_apply_stats_add`
       * :c:func:`davidson_apply_stats_begin`
       * :c:func:`davidson_apply_stats_bytes`
       * :c:func:`davidson_apply_stats_census`
       * :c:func:`davidson_apply_stats_col_occ`
       * :c:func:`davidson_apply_stats_conn`
       * :c:func:`davidson_apply_stats_end_work`
       * :c:func:`davidson_apply_stats_kcol`
       * :c:func:`get_all_spin_doubles`
       * :c:func:`get_all_spin_singles`
       * :c:func:`get_double_excitation_spin`
       * :c:func:`get_mo_two_e_integrals_ij`
       * :c:func:`get_single_excitation_spin`
       * :c:func:`h_store_add`
       * :c:func:`h_store_deg`
       * :c:func:`h_store_diag`
       * :c:func:`i_h_j_single_spin`
       * :c:func:`wall_time`


.. c:function:: void h_s2_u_0_nstates_openmp_work_3_gather(void)


    File : :file:`davidson/u0_hs2_u0.irp.f_template_2108`

    .. code:: fortran

        subroutine H_S2_u_0_nstates_openmp_work_3_gather(v_t,s_t,u_t,N_st,sze,istart,iend,ishift,istep)


     Cholesky BUILD apply: $v_t = H|u_t
    angle$ and $s_t = S^2|u_t
    angle$
     computed as a row-complete GATHER, one finished row per determinant
     for the streaming writer of h_store.

     Same four connection families and the same elements as the Cholesky
     walk (3_cholesky), but each row's own connections are enumerated
     once, from the row itself, so the row is final when the visit ends and
     the writer never has to hold an accumulator proportional to nnz:

       alpha/beta doubles  row-batched i_H_j_double_alpha_beta_s2 over the
                           alpha partners of one beta column; it returns
                           both H and S^2 (the mutual-exchange term)
       alpha singles      i_H_j_single_spin, spin 1
       alpha doubles      i_H_j_double_spin on the alpha spin keys
       beta singles       i_H_j_single_spin, spin 2
       beta doubles       i_H_j_double_spin on the beta spin keys
       diagonal           diag_H_mat_elem / diag_S_mat_elem, emitted last

     The order above is the order the merged map body uses and the order
     the stored row documents; the diagonal is last, which is what closes
     the row at the writer (h_store_diag -> h_store_flush_row).

     Rows are visited over blocks of BLK_ROWS rows, block-parallel, in
     determinant order inside a block.  The order is required: the beta
     single-excitation list comes from one get_all_spin_singles over the
     whole beta space, amortised by keeping the previous beta column
     (kcol_prev) -- once per column instead of once per row.  It is also
     what makes the writer's window nthreads blocks wide instead of
     thousands: a thread owns one block at a time.

     Cost: ~2 walk applies per build at one thread (the same-spin families
     pay one or two ddot(cholesky_mo_num) per element where the walk reads
     a slab-resident array), paid once per determinant space; the replays
     that follow are unaffected.  Memory: the row buffers per thread, plus
     what the writer holds (open blocks x block), never O(nnz).

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`all_mo_integrals`
       * :c:data:`n_det`
       * :c:data:`n_int`
       * :c:data:`nthreads_davidson`
       * :c:data:`psi_bilinear_matrix_columns_loc`
       * :c:data:`psi_bilinear_matrix_order_transp_reverse`
       * :c:data:`psi_bilinear_matrix_transp_rows_loc`
       * :c:data:`psi_bilinear_matrix_transp_values`
       * :c:data:`psi_bilinear_matrix_values`
       * :c:data:`psi_det_alpha_unique`
       * :c:data:`psi_det_beta_unique`

    Called by:

    .. hlist::
       :columns: 3

       * :c:func:`h_s2_u_0_nstates_openmp_work_3`

    Calls:

    .. hlist::
       :columns: 3

       * :c:func:`get_all_spin_doubles`
       * :c:func:`get_all_spin_singles`
       * :c:func:`h_store_add`
       * :c:func:`h_store_diag`
       * :c:func:`i_h_j_double_alpha_beta_s2`
       * :c:func:`i_h_j_double_spin`
       * :c:func:`i_h_j_single_spin`


.. c:function:: void h_s2_u_0_nstates_openmp_work_4(void)


    File : :file:`davidson/u0_hs2_u0.irp.f_template_2108`

    .. code:: fortran

        subroutine H_S2_u_0_nstates_openmp_work_4(v_t,s_t,u_t,N_st,sze,istart,iend,ishift,istep)


    Computes $v_t = H | u_t \rangle$ and $s_t = S^2 | u_t\rangle$

    Default should be 1,N_det,0,1

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`do_mo_cholesky`
       * :c:data:`n_det`
       * :c:data:`n_int`
       * :c:data:`nthreads_davidson`
       * :c:data:`psi_bilinear_matrix_columns_loc`
       * :c:data:`psi_bilinear_matrix_order_transp_reverse`
       * :c:data:`psi_bilinear_matrix_transp_rows_loc`
       * :c:data:`psi_bilinear_matrix_transp_values`
       * :c:data:`psi_bilinear_matrix_values`
       * :c:data:`psi_det_alpha_unique`
       * :c:data:`psi_det_beta_unique`
       * :c:data:`singles_alpha_csc`
       * :c:data:`singles_alpha_csc_idx`
       * :c:data:`singles_beta_csc`
       * :c:data:`singles_beta_csc_idx`

    Called by:

    .. hlist::
       :columns: 3

       * :c:func:`h_s2_u_0_nstates_openmp_work`

    Calls:

    .. hlist::
       :columns: 3

       * :c:func:`get_all_spin_singles`
       * :c:func:`get_all_spin_singles_and_doubles`
       * :c:func:`h_s2_u_0_nstates_openmp_work_4_cholesky`
       * :c:func:`h_s2_u_0_nstates_openmp_work_4_gather`
       * :c:func:`h_store_add`
       * :c:func:`h_store_apply_abort`
       * :c:func:`h_store_deg`
       * :c:func:`h_store_diag`
       * :c:func:`i_h_j_double_alpha_beta_s2`
       * :c:func:`i_h_j_double_spin`
       * :c:func:`i_h_j_single_spin`


.. c:function:: void h_s2_u_0_nstates_openmp_work_4_cholesky(void)


    File : :file:`davidson/u0_hs2_u0.irp.f_template_2108`

    .. code:: fortran

        subroutine H_S2_u_0_nstates_openmp_work_4_cholesky(v_t,s_t,u_t,N_st,sze,istart,iend,ishift,istep)


    Computes $v_t = H | u_t \rangle$ and $s_t = S^2 | u_t\rangle$

    Default should be 1,N_det,0,1

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`cholesky_mo_num`
       * :c:data:`mo_integrals_map`
       * :c:data:`mo_num`
       * :c:data:`n_det`
       * :c:data:`n_int`
       * :c:data:`nthreads_davidson`
       * :c:data:`psi_bilinear_matrix_columns_loc`
       * :c:data:`psi_bilinear_matrix_order_transp_reverse`
       * :c:data:`psi_bilinear_matrix_transp_rows_loc`
       * :c:data:`psi_bilinear_matrix_transp_values`
       * :c:data:`psi_bilinear_matrix_values`
       * :c:data:`psi_det_alpha_unique`
       * :c:data:`psi_det_beta_unique`
       * :c:data:`singles_alpha_csc`
       * :c:data:`singles_alpha_csc_idx`
       * :c:data:`singles_beta_csc`
       * :c:data:`singles_beta_csc_idx`

    Called by:

    .. hlist::
       :columns: 3

       * :c:func:`h_s2_u_0_nstates_openmp_work_4`

    Calls:

    .. hlist::
       :columns: 3

       * :c:func:`bitstring_to_list`
       * :c:func:`davidson_apply_stats_add`
       * :c:func:`davidson_apply_stats_begin`
       * :c:func:`davidson_apply_stats_bytes`
       * :c:func:`davidson_apply_stats_census`
       * :c:func:`davidson_apply_stats_col_occ`
       * :c:func:`davidson_apply_stats_conn`
       * :c:func:`davidson_apply_stats_end_work`
       * :c:func:`davidson_apply_stats_kcol`
       * :c:func:`get_all_spin_doubles`
       * :c:func:`get_all_spin_singles`
       * :c:func:`get_double_excitation_spin`
       * :c:func:`get_mo_two_e_integrals_ij`
       * :c:func:`get_single_excitation_spin`
       * :c:func:`h_store_add`
       * :c:func:`h_store_deg`
       * :c:func:`h_store_diag`
       * :c:func:`i_h_j_single_spin`
       * :c:func:`wall_time`


.. c:function:: void h_s2_u_0_nstates_openmp_work_4_gather(void)


    File : :file:`davidson/u0_hs2_u0.irp.f_template_2108`

    .. code:: fortran

        subroutine H_S2_u_0_nstates_openmp_work_4_gather(v_t,s_t,u_t,N_st,sze,istart,iend,ishift,istep)


     Cholesky BUILD apply: $v_t = H|u_t
    angle$ and $s_t = S^2|u_t
    angle$
     computed as a row-complete GATHER, one finished row per determinant
     for the streaming writer of h_store.

     Same four connection families and the same elements as the Cholesky
     walk (4_cholesky), but each row's own connections are enumerated
     once, from the row itself, so the row is final when the visit ends and
     the writer never has to hold an accumulator proportional to nnz:

       alpha/beta doubles  row-batched i_H_j_double_alpha_beta_s2 over the
                           alpha partners of one beta column; it returns
                           both H and S^2 (the mutual-exchange term)
       alpha singles      i_H_j_single_spin, spin 1
       alpha doubles      i_H_j_double_spin on the alpha spin keys
       beta singles       i_H_j_single_spin, spin 2
       beta doubles       i_H_j_double_spin on the beta spin keys
       diagonal           diag_H_mat_elem / diag_S_mat_elem, emitted last

     The order above is the order the merged map body uses and the order
     the stored row documents; the diagonal is last, which is what closes
     the row at the writer (h_store_diag -> h_store_flush_row).

     Rows are visited over blocks of BLK_ROWS rows, block-parallel, in
     determinant order inside a block.  The order is required: the beta
     single-excitation list comes from one get_all_spin_singles over the
     whole beta space, amortised by keeping the previous beta column
     (kcol_prev) -- once per column instead of once per row.  It is also
     what makes the writer's window nthreads blocks wide instead of
     thousands: a thread owns one block at a time.

     Cost: ~2 walk applies per build at one thread (the same-spin families
     pay one or two ddot(cholesky_mo_num) per element where the walk reads
     a slab-resident array), paid once per determinant space; the replays
     that follow are unaffected.  Memory: the row buffers per thread, plus
     what the writer holds (open blocks x block), never O(nnz).

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`all_mo_integrals`
       * :c:data:`n_det`
       * :c:data:`n_int`
       * :c:data:`nthreads_davidson`
       * :c:data:`psi_bilinear_matrix_columns_loc`
       * :c:data:`psi_bilinear_matrix_order_transp_reverse`
       * :c:data:`psi_bilinear_matrix_transp_rows_loc`
       * :c:data:`psi_bilinear_matrix_transp_values`
       * :c:data:`psi_bilinear_matrix_values`
       * :c:data:`psi_det_alpha_unique`
       * :c:data:`psi_det_beta_unique`

    Called by:

    .. hlist::
       :columns: 3

       * :c:func:`h_s2_u_0_nstates_openmp_work_4`

    Calls:

    .. hlist::
       :columns: 3

       * :c:func:`get_all_spin_doubles`
       * :c:func:`get_all_spin_singles`
       * :c:func:`h_store_add`
       * :c:func:`h_store_diag`
       * :c:func:`i_h_j_double_alpha_beta_s2`
       * :c:func:`i_h_j_double_spin`
       * :c:func:`i_h_j_single_spin`


.. c:function:: void h_s2_u_0_nstates_openmp_work_n_int(void)


    File : :file:`davidson/u0_hs2_u0.irp.f_template_2108`

    .. code:: fortran

        subroutine H_S2_u_0_nstates_openmp_work_N_int(v_t,s_t,u_t,N_st,sze,istart,iend,ishift,istep)


    Computes $v_t = H | u_t \rangle$ and $s_t = S^2 | u_t\rangle$

    Default should be 1,N_det,0,1

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`do_mo_cholesky`
       * :c:data:`n_det`
       * :c:data:`n_int`
       * :c:data:`nthreads_davidson`
       * :c:data:`psi_bilinear_matrix_columns_loc`
       * :c:data:`psi_bilinear_matrix_order_transp_reverse`
       * :c:data:`psi_bilinear_matrix_transp_rows_loc`
       * :c:data:`psi_bilinear_matrix_transp_values`
       * :c:data:`psi_bilinear_matrix_values`
       * :c:data:`psi_det_alpha_unique`
       * :c:data:`psi_det_beta_unique`
       * :c:data:`singles_alpha_csc`
       * :c:data:`singles_alpha_csc_idx`
       * :c:data:`singles_beta_csc`
       * :c:data:`singles_beta_csc_idx`

    Called by:

    .. hlist::
       :columns: 3

       * :c:func:`h_s2_u_0_nstates_openmp_work`

    Calls:

    .. hlist::
       :columns: 3

       * :c:func:`get_all_spin_singles`
       * :c:func:`get_all_spin_singles_and_doubles`
       * :c:func:`h_s2_u_0_nstates_openmp_work_n_int_cholesky`
       * :c:func:`h_s2_u_0_nstates_openmp_work_n_int_gather`
       * :c:func:`h_store_add`
       * :c:func:`h_store_apply_abort`
       * :c:func:`h_store_deg`
       * :c:func:`h_store_diag`
       * :c:func:`i_h_j_double_alpha_beta_s2`
       * :c:func:`i_h_j_double_spin`
       * :c:func:`i_h_j_single_spin`


.. c:function:: void h_s2_u_0_nstates_openmp_work_n_int_cholesky(void)


    File : :file:`davidson/u0_hs2_u0.irp.f_template_2108`

    .. code:: fortran

        subroutine H_S2_u_0_nstates_openmp_work_N_int_cholesky(v_t,s_t,u_t,N_st,sze,istart,iend,ishift,istep)


    Computes $v_t = H | u_t \rangle$ and $s_t = S^2 | u_t\rangle$

    Default should be 1,N_det,0,1

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`cholesky_mo_num`
       * :c:data:`mo_integrals_map`
       * :c:data:`mo_num`
       * :c:data:`n_det`
       * :c:data:`n_int`
       * :c:data:`nthreads_davidson`
       * :c:data:`psi_bilinear_matrix_columns_loc`
       * :c:data:`psi_bilinear_matrix_order_transp_reverse`
       * :c:data:`psi_bilinear_matrix_transp_rows_loc`
       * :c:data:`psi_bilinear_matrix_transp_values`
       * :c:data:`psi_bilinear_matrix_values`
       * :c:data:`psi_det_alpha_unique`
       * :c:data:`psi_det_beta_unique`
       * :c:data:`singles_alpha_csc`
       * :c:data:`singles_alpha_csc_idx`
       * :c:data:`singles_beta_csc`
       * :c:data:`singles_beta_csc_idx`

    Called by:

    .. hlist::
       :columns: 3

       * :c:func:`h_s2_u_0_nstates_openmp_work_n_int`

    Calls:

    .. hlist::
       :columns: 3

       * :c:func:`bitstring_to_list`
       * :c:func:`davidson_apply_stats_add`
       * :c:func:`davidson_apply_stats_begin`
       * :c:func:`davidson_apply_stats_bytes`
       * :c:func:`davidson_apply_stats_census`
       * :c:func:`davidson_apply_stats_col_occ`
       * :c:func:`davidson_apply_stats_conn`
       * :c:func:`davidson_apply_stats_end_work`
       * :c:func:`davidson_apply_stats_kcol`
       * :c:func:`get_all_spin_doubles`
       * :c:func:`get_all_spin_singles`
       * :c:func:`get_double_excitation_spin`
       * :c:func:`get_mo_two_e_integrals_ij`
       * :c:func:`get_single_excitation_spin`
       * :c:func:`h_store_add`
       * :c:func:`h_store_deg`
       * :c:func:`h_store_diag`
       * :c:func:`i_h_j_single_spin`
       * :c:func:`wall_time`


.. c:function:: void h_s2_u_0_nstates_openmp_work_n_int_gather(void)


    File : :file:`davidson/u0_hs2_u0.irp.f_template_2108`

    .. code:: fortran

        subroutine H_S2_u_0_nstates_openmp_work_N_int_gather(v_t,s_t,u_t,N_st,sze,istart,iend,ishift,istep)


     Cholesky BUILD apply: $v_t = H|u_t
    angle$ and $s_t = S^2|u_t
    angle$
     computed as a row-complete GATHER, one finished row per determinant
     for the streaming writer of h_store.

     Same four connection families and the same elements as the Cholesky
     walk (N_int_cholesky), but each row's own connections are enumerated
     once, from the row itself, so the row is final when the visit ends and
     the writer never has to hold an accumulator proportional to nnz:

       alpha/beta doubles  row-batched i_H_j_double_alpha_beta_s2 over the
                           alpha partners of one beta column; it returns
                           both H and S^2 (the mutual-exchange term)
       alpha singles      i_H_j_single_spin, spin 1
       alpha doubles      i_H_j_double_spin on the alpha spin keys
       beta singles       i_H_j_single_spin, spin 2
       beta doubles       i_H_j_double_spin on the beta spin keys
       diagonal           diag_H_mat_elem / diag_S_mat_elem, emitted last

     The order above is the order the merged map body uses and the order
     the stored row documents; the diagonal is last, which is what closes
     the row at the writer (h_store_diag -> h_store_flush_row).

     Rows are visited over blocks of BLK_ROWS rows, block-parallel, in
     determinant order inside a block.  The order is required: the beta
     single-excitation list comes from one get_all_spin_singles over the
     whole beta space, amortised by keeping the previous beta column
     (kcol_prev) -- once per column instead of once per row.  It is also
     what makes the writer's window nthreads blocks wide instead of
     thousands: a thread owns one block at a time.

     Cost: ~2 walk applies per build at one thread (the same-spin families
     pay one or two ddot(cholesky_mo_num) per element where the walk reads
     a slab-resident array), paid once per determinant space; the replays
     that follow are unaffected.  Memory: the row buffers per thread, plus
     what the writer holds (open blocks x block), never O(nnz).

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`all_mo_integrals`
       * :c:data:`n_det`
       * :c:data:`n_int`
       * :c:data:`nthreads_davidson`
       * :c:data:`psi_bilinear_matrix_columns_loc`
       * :c:data:`psi_bilinear_matrix_order_transp_reverse`
       * :c:data:`psi_bilinear_matrix_transp_rows_loc`
       * :c:data:`psi_bilinear_matrix_transp_values`
       * :c:data:`psi_bilinear_matrix_values`
       * :c:data:`psi_det_alpha_unique`
       * :c:data:`psi_det_beta_unique`

    Called by:

    .. hlist::
       :columns: 3

       * :c:func:`h_s2_u_0_nstates_openmp_work_n_int`

    Calls:

    .. hlist::
       :columns: 3

       * :c:func:`get_all_spin_doubles`
       * :c:func:`get_all_spin_singles`
       * :c:func:`h_store_add`
       * :c:func:`h_store_diag`
       * :c:func:`i_h_j_double_alpha_beta_s2`
       * :c:func:`i_h_j_double_spin`
       * :c:func:`i_h_j_single_spin`


.. c:function:: void h_s2_u_0_two_e_nstates_openmp(void)


    File : :file:`davidson/u0_wee_u0.irp.f`

    .. code:: fortran

        subroutine H_S2_u_0_two_e_nstates_openmp(v_0,s_0,u_0,N_st,sze)


    Computes $v_0 = H | u_0\rangle$ and $s_0 = S^2 | u_0\rangle$

    Assumes that the determinants are in psi_det

    istart, iend, ishift, istep split the work between the OpenMP threads.

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`n_det`
       * :c:data:`psi_bilinear_matrix_order_reverse`
       * :c:data:`psi_bilinear_matrix_values`

    Called by:

    .. hlist::
       :columns: 3

       * :c:func:`u_0_h_u_0_two_e`

    Calls:

    .. hlist::
       :columns: 3

       * :c:func:`dset_order_big`
       * :c:func:`dtranspose`
       * :c:func:`h_s2_u_0_two_e_nstates_openmp_work`


.. c:function:: void h_s2_u_0_two_e_nstates_openmp_work(void)


    File : :file:`davidson/u0_wee_u0.irp.f`

    .. code:: fortran

        subroutine H_S2_u_0_two_e_nstates_openmp_work(v_t,s_t,u_t,N_st,sze,istart,iend,ishift,istep)


    Computes $v_t = H | u_t\rangle$ and $s_t = S^2 | u_t\rangle$

    Default should be 1,N_det,0,1

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`n_det`
       * :c:data:`n_int`
       * :c:data:`ref_bitmask_energy`

    Called by:

    .. hlist::
       :columns: 3

       * :c:func:`h_s2_u_0_two_e_nstates_openmp`

    Calls:

    .. hlist::
       :columns: 3

       * :c:func:`h_s2_u_0_two_e_nstates_openmp_work_1`
       * :c:func:`h_s2_u_0_two_e_nstates_openmp_work_2`
       * :c:func:`h_s2_u_0_two_e_nstates_openmp_work_3`
       * :c:func:`h_s2_u_0_two_e_nstates_openmp_work_4`
       * :c:func:`h_s2_u_0_two_e_nstates_openmp_work_n_int`


.. c:function:: void h_s2_u_0_two_e_nstates_openmp_work_1(void)


    File : :file:`davidson/u0_wee_u0.irp.f_template_471`

    .. code:: fortran

        subroutine H_S2_u_0_two_e_nstates_openmp_work_1(v_t,s_t,u_t,N_st,sze,istart,iend,ishift,istep)


    Computes $v_t = H | u_t \rangle$ and $s_t = S^2  | u_t \rangle$

    Default should be 1,N_det,0,1

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`n_det`
       * :c:data:`n_int`
       * :c:data:`nthreads_davidson`
       * :c:data:`psi_bilinear_matrix_columns_loc`
       * :c:data:`psi_bilinear_matrix_order_transp_reverse`
       * :c:data:`psi_bilinear_matrix_transp_rows_loc`
       * :c:data:`psi_bilinear_matrix_transp_values`
       * :c:data:`psi_bilinear_matrix_values`
       * :c:data:`psi_det_alpha_unique`
       * :c:data:`psi_det_beta_unique`

    Called by:

    .. hlist::
       :columns: 3

       * :c:func:`h_s2_u_0_two_e_nstates_openmp_work`

    Calls:

    .. hlist::
       :columns: 3

       * :c:func:`get_all_spin_singles`
       * :c:func:`get_all_spin_singles_and_doubles`
       * :c:func:`get_s2`
       * :c:func:`i_h_j_double_alpha_beta`
       * :c:func:`i_h_j_double_spin`
       * :c:func:`i_wee_j_single`


.. c:function:: void h_s2_u_0_two_e_nstates_openmp_work_2(void)


    File : :file:`davidson/u0_wee_u0.irp.f_template_471`

    .. code:: fortran

        subroutine H_S2_u_0_two_e_nstates_openmp_work_2(v_t,s_t,u_t,N_st,sze,istart,iend,ishift,istep)


    Computes $v_t = H | u_t \rangle$ and $s_t = S^2  | u_t \rangle$

    Default should be 1,N_det,0,1

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`n_det`
       * :c:data:`n_int`
       * :c:data:`nthreads_davidson`
       * :c:data:`psi_bilinear_matrix_columns_loc`
       * :c:data:`psi_bilinear_matrix_order_transp_reverse`
       * :c:data:`psi_bilinear_matrix_transp_rows_loc`
       * :c:data:`psi_bilinear_matrix_transp_values`
       * :c:data:`psi_bilinear_matrix_values`
       * :c:data:`psi_det_alpha_unique`
       * :c:data:`psi_det_beta_unique`

    Called by:

    .. hlist::
       :columns: 3

       * :c:func:`h_s2_u_0_two_e_nstates_openmp_work`

    Calls:

    .. hlist::
       :columns: 3

       * :c:func:`get_all_spin_singles`
       * :c:func:`get_all_spin_singles_and_doubles`
       * :c:func:`get_s2`
       * :c:func:`i_h_j_double_alpha_beta`
       * :c:func:`i_h_j_double_spin`
       * :c:func:`i_wee_j_single`


.. c:function:: void h_s2_u_0_two_e_nstates_openmp_work_3(void)


    File : :file:`davidson/u0_wee_u0.irp.f_template_471`

    .. code:: fortran

        subroutine H_S2_u_0_two_e_nstates_openmp_work_3(v_t,s_t,u_t,N_st,sze,istart,iend,ishift,istep)


    Computes $v_t = H | u_t \rangle$ and $s_t = S^2  | u_t \rangle$

    Default should be 1,N_det,0,1

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`n_det`
       * :c:data:`n_int`
       * :c:data:`nthreads_davidson`
       * :c:data:`psi_bilinear_matrix_columns_loc`
       * :c:data:`psi_bilinear_matrix_order_transp_reverse`
       * :c:data:`psi_bilinear_matrix_transp_rows_loc`
       * :c:data:`psi_bilinear_matrix_transp_values`
       * :c:data:`psi_bilinear_matrix_values`
       * :c:data:`psi_det_alpha_unique`
       * :c:data:`psi_det_beta_unique`

    Called by:

    .. hlist::
       :columns: 3

       * :c:func:`h_s2_u_0_two_e_nstates_openmp_work`

    Calls:

    .. hlist::
       :columns: 3

       * :c:func:`get_all_spin_singles`
       * :c:func:`get_all_spin_singles_and_doubles`
       * :c:func:`get_s2`
       * :c:func:`i_h_j_double_alpha_beta`
       * :c:func:`i_h_j_double_spin`
       * :c:func:`i_wee_j_single`


.. c:function:: void h_s2_u_0_two_e_nstates_openmp_work_4(void)


    File : :file:`davidson/u0_wee_u0.irp.f_template_471`

    .. code:: fortran

        subroutine H_S2_u_0_two_e_nstates_openmp_work_4(v_t,s_t,u_t,N_st,sze,istart,iend,ishift,istep)


    Computes $v_t = H | u_t \rangle$ and $s_t = S^2  | u_t \rangle$

    Default should be 1,N_det,0,1

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`n_det`
       * :c:data:`n_int`
       * :c:data:`nthreads_davidson`
       * :c:data:`psi_bilinear_matrix_columns_loc`
       * :c:data:`psi_bilinear_matrix_order_transp_reverse`
       * :c:data:`psi_bilinear_matrix_transp_rows_loc`
       * :c:data:`psi_bilinear_matrix_transp_values`
       * :c:data:`psi_bilinear_matrix_values`
       * :c:data:`psi_det_alpha_unique`
       * :c:data:`psi_det_beta_unique`

    Called by:

    .. hlist::
       :columns: 3

       * :c:func:`h_s2_u_0_two_e_nstates_openmp_work`

    Calls:

    .. hlist::
       :columns: 3

       * :c:func:`get_all_spin_singles`
       * :c:func:`get_all_spin_singles_and_doubles`
       * :c:func:`get_s2`
       * :c:func:`i_h_j_double_alpha_beta`
       * :c:func:`i_h_j_double_spin`
       * :c:func:`i_wee_j_single`


.. c:function:: void h_s2_u_0_two_e_nstates_openmp_work_n_int(void)


    File : :file:`davidson/u0_wee_u0.irp.f_template_471`

    .. code:: fortran

        subroutine H_S2_u_0_two_e_nstates_openmp_work_N_int(v_t,s_t,u_t,N_st,sze,istart,iend,ishift,istep)


    Computes $v_t = H | u_t \rangle$ and $s_t = S^2  | u_t \rangle$

    Default should be 1,N_det,0,1

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`n_det`
       * :c:data:`n_int`
       * :c:data:`nthreads_davidson`
       * :c:data:`psi_bilinear_matrix_columns_loc`
       * :c:data:`psi_bilinear_matrix_order_transp_reverse`
       * :c:data:`psi_bilinear_matrix_transp_rows_loc`
       * :c:data:`psi_bilinear_matrix_transp_values`
       * :c:data:`psi_bilinear_matrix_values`
       * :c:data:`psi_det_alpha_unique`
       * :c:data:`psi_det_beta_unique`

    Called by:

    .. hlist::
       :columns: 3

       * :c:func:`h_s2_u_0_two_e_nstates_openmp_work`

    Calls:

    .. hlist::
       :columns: 3

       * :c:func:`get_all_spin_singles`
       * :c:func:`get_all_spin_singles_and_doubles`
       * :c:func:`get_s2`
       * :c:func:`i_h_j_double_alpha_beta`
       * :c:func:`i_h_j_double_spin`
       * :c:func:`i_wee_j_single`


.. c:function:: void h_u_0_nstates(void)


    File : :file:`davidson/davidson_parallel_nos2.irp.f`

    .. code:: fortran

        subroutine H_u_0_nstates(v_0,u_0,N_st,sze)


    Computes $v_0 = H | u_0\rangle$

    n : number of determinants

    H_jj : array of $\langle j | H | j \rangle$

    In-process port of the former distributed variant of
    `H_u_0_nstates' (the task server was removed, 2026-11-12): the
    work is the
    same stream of (imin, imax, ishift, istep) column chunks (tasksize
    20000, istep = 2 only on the first chunk) that the single in-process
    worker consumed from the task server; each chunk is computed by
    `H_u_0_nstates_openmp_work', which carries its own
    `NUM_THREADS(nthreads_davidson)' OpenMP team - the parallelism the
    former layer only mediated. The chunks touch disjoint columns, so
    the accumulation is order-independent: the result is bit-identical
    for any thread count. The output is zeroed over the full (sze,
    N_st) block first, exactly as the former collector did before
    accumulating the worker results.

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`mpi_initialized`
       * :c:data:`n_det`
       * :c:data:`nproc`
       * :c:data:`psi_bilinear_matrix_columns_loc`
       * :c:data:`psi_bilinear_matrix_order_reverse`
       * :c:data:`psi_bilinear_matrix_order_transp_reverse`
       * :c:data:`psi_bilinear_matrix_transp_values`
       * :c:data:`psi_bilinear_matrix_values`
       * :c:data:`psi_det_alpha_unique`
       * :c:data:`psi_det_beta_unique`
       * :c:data:`ref_bitmask_energy`

    Called by:

    .. hlist::
       :columns: 3

       * :c:func:`davidson_diag_csf_hjj`
       * :c:func:`davidson_diag_nonsym_hjj`
       * :c:func:`u_0_h_u_0`

    Calls:

    .. hlist::
       :columns: 3

       * :c:func:`dset_order_big`
       * :c:func:`dtranspose`
       * :c:func:`h_u_0_nstates_openmp_work`


.. c:function:: void h_u_0_nstates_openmp(void)


    File : :file:`davidson/u0_h_u0.irp.f`

    .. code:: fortran

        subroutine H_u_0_nstates_openmp(v_0,u_0,N_st,sze)


    Computes $v_0 = H | u_0\rangle$.

    Assumes that the determinants are in psi_det

    istart, iend, ishift, istep split the work between the OpenMP threads.

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`n_det`
       * :c:data:`psi_bilinear_matrix_order_reverse`
       * :c:data:`psi_bilinear_matrix_values`

    Called by:

    .. hlist::
       :columns: 3

       * :c:func:`davidson_diag_csf_hjj`
       * :c:func:`davidson_diag_nonsym_hjj`
       * :c:func:`u_0_h_u_0`

    Calls:

    .. hlist::
       :columns: 3

       * :c:func:`dset_order_big`
       * :c:func:`dtranspose`
       * :c:func:`h_u_0_nstates_openmp_work`


.. c:function:: void h_u_0_nstates_openmp_work(void)


    File : :file:`davidson/u0_h_u0.irp.f`

    .. code:: fortran

        subroutine H_u_0_nstates_openmp_work(v_t,u_t,N_st,sze,istart,iend,ishift,istep)


    Computes $v_t = H | u_t\rangle$

    Default should be 1,N_det,0,1

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`n_det`
       * :c:data:`n_int`
       * :c:data:`ref_bitmask_energy`

    Called by:

    .. hlist::
       :columns: 3

       * :c:func:`h_u_0_nstates_openmp`

    Calls:

    .. hlist::
       :columns: 3

       * :c:func:`h_u_0_nstates_openmp_work_1`
       * :c:func:`h_u_0_nstates_openmp_work_2`
       * :c:func:`h_u_0_nstates_openmp_work_3`
       * :c:func:`h_u_0_nstates_openmp_work_4`
       * :c:func:`h_u_0_nstates_openmp_work_n_int`


.. c:function:: void h_u_0_nstates_openmp_work_1(void)


    File : :file:`davidson/u0_h_u0.irp.f_template_774`

    .. code:: fortran

        subroutine H_u_0_nstates_openmp_work_1(v_t,u_t,N_st,sze,istart,iend,ishift,istep)


    Computes $v_t = H | u_t \rangle$

    Default should be 1,N_det,0,1

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`n_det`
       * :c:data:`n_int`
       * :c:data:`nthreads_davidson`
       * :c:data:`psi_bilinear_matrix_columns_loc`
       * :c:data:`psi_bilinear_matrix_order_transp_reverse`
       * :c:data:`psi_bilinear_matrix_transp_rows_loc`
       * :c:data:`psi_bilinear_matrix_transp_values`
       * :c:data:`psi_bilinear_matrix_values`
       * :c:data:`psi_det_alpha_unique`
       * :c:data:`psi_det_beta_unique`
       * :c:data:`singles_alpha_csc`
       * :c:data:`singles_alpha_csc_idx`
       * :c:data:`singles_beta_csc`
       * :c:data:`singles_beta_csc_idx`

    Called by:

    .. hlist::
       :columns: 3

       * :c:func:`h_u_0_nstates_openmp_work`

    Calls:

    .. hlist::
       :columns: 3

       * :c:func:`get_all_spin_singles`
       * :c:func:`get_all_spin_singles_and_doubles`
       * :c:func:`i_h_j_double_alpha_beta`
       * :c:func:`i_h_j_double_spin`
       * :c:func:`i_h_j_single_spin`


.. c:function:: void h_u_0_nstates_openmp_work_2(void)


    File : :file:`davidson/u0_h_u0.irp.f_template_774`

    .. code:: fortran

        subroutine H_u_0_nstates_openmp_work_2(v_t,u_t,N_st,sze,istart,iend,ishift,istep)


    Computes $v_t = H | u_t \rangle$

    Default should be 1,N_det,0,1

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`n_det`
       * :c:data:`n_int`
       * :c:data:`nthreads_davidson`
       * :c:data:`psi_bilinear_matrix_columns_loc`
       * :c:data:`psi_bilinear_matrix_order_transp_reverse`
       * :c:data:`psi_bilinear_matrix_transp_rows_loc`
       * :c:data:`psi_bilinear_matrix_transp_values`
       * :c:data:`psi_bilinear_matrix_values`
       * :c:data:`psi_det_alpha_unique`
       * :c:data:`psi_det_beta_unique`
       * :c:data:`singles_alpha_csc`
       * :c:data:`singles_alpha_csc_idx`
       * :c:data:`singles_beta_csc`
       * :c:data:`singles_beta_csc_idx`

    Called by:

    .. hlist::
       :columns: 3

       * :c:func:`h_u_0_nstates_openmp_work`

    Calls:

    .. hlist::
       :columns: 3

       * :c:func:`get_all_spin_singles`
       * :c:func:`get_all_spin_singles_and_doubles`
       * :c:func:`i_h_j_double_alpha_beta`
       * :c:func:`i_h_j_double_spin`
       * :c:func:`i_h_j_single_spin`


.. c:function:: void h_u_0_nstates_openmp_work_3(void)


    File : :file:`davidson/u0_h_u0.irp.f_template_774`

    .. code:: fortran

        subroutine H_u_0_nstates_openmp_work_3(v_t,u_t,N_st,sze,istart,iend,ishift,istep)


    Computes $v_t = H | u_t \rangle$

    Default should be 1,N_det,0,1

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`n_det`
       * :c:data:`n_int`
       * :c:data:`nthreads_davidson`
       * :c:data:`psi_bilinear_matrix_columns_loc`
       * :c:data:`psi_bilinear_matrix_order_transp_reverse`
       * :c:data:`psi_bilinear_matrix_transp_rows_loc`
       * :c:data:`psi_bilinear_matrix_transp_values`
       * :c:data:`psi_bilinear_matrix_values`
       * :c:data:`psi_det_alpha_unique`
       * :c:data:`psi_det_beta_unique`
       * :c:data:`singles_alpha_csc`
       * :c:data:`singles_alpha_csc_idx`
       * :c:data:`singles_beta_csc`
       * :c:data:`singles_beta_csc_idx`

    Called by:

    .. hlist::
       :columns: 3

       * :c:func:`h_u_0_nstates_openmp_work`

    Calls:

    .. hlist::
       :columns: 3

       * :c:func:`get_all_spin_singles`
       * :c:func:`get_all_spin_singles_and_doubles`
       * :c:func:`i_h_j_double_alpha_beta`
       * :c:func:`i_h_j_double_spin`
       * :c:func:`i_h_j_single_spin`


.. c:function:: void h_u_0_nstates_openmp_work_4(void)


    File : :file:`davidson/u0_h_u0.irp.f_template_774`

    .. code:: fortran

        subroutine H_u_0_nstates_openmp_work_4(v_t,u_t,N_st,sze,istart,iend,ishift,istep)


    Computes $v_t = H | u_t \rangle$

    Default should be 1,N_det,0,1

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`n_det`
       * :c:data:`n_int`
       * :c:data:`nthreads_davidson`
       * :c:data:`psi_bilinear_matrix_columns_loc`
       * :c:data:`psi_bilinear_matrix_order_transp_reverse`
       * :c:data:`psi_bilinear_matrix_transp_rows_loc`
       * :c:data:`psi_bilinear_matrix_transp_values`
       * :c:data:`psi_bilinear_matrix_values`
       * :c:data:`psi_det_alpha_unique`
       * :c:data:`psi_det_beta_unique`
       * :c:data:`singles_alpha_csc`
       * :c:data:`singles_alpha_csc_idx`
       * :c:data:`singles_beta_csc`
       * :c:data:`singles_beta_csc_idx`

    Called by:

    .. hlist::
       :columns: 3

       * :c:func:`h_u_0_nstates_openmp_work`

    Calls:

    .. hlist::
       :columns: 3

       * :c:func:`get_all_spin_singles`
       * :c:func:`get_all_spin_singles_and_doubles`
       * :c:func:`i_h_j_double_alpha_beta`
       * :c:func:`i_h_j_double_spin`
       * :c:func:`i_h_j_single_spin`


.. c:function:: void h_u_0_nstates_openmp_work_n_int(void)


    File : :file:`davidson/u0_h_u0.irp.f_template_774`

    .. code:: fortran

        subroutine H_u_0_nstates_openmp_work_N_int(v_t,u_t,N_st,sze,istart,iend,ishift,istep)


    Computes $v_t = H | u_t \rangle$

    Default should be 1,N_det,0,1

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`n_det`
       * :c:data:`n_int`
       * :c:data:`nthreads_davidson`
       * :c:data:`psi_bilinear_matrix_columns_loc`
       * :c:data:`psi_bilinear_matrix_order_transp_reverse`
       * :c:data:`psi_bilinear_matrix_transp_rows_loc`
       * :c:data:`psi_bilinear_matrix_transp_values`
       * :c:data:`psi_bilinear_matrix_values`
       * :c:data:`psi_det_alpha_unique`
       * :c:data:`psi_det_beta_unique`
       * :c:data:`singles_alpha_csc`
       * :c:data:`singles_alpha_csc_idx`
       * :c:data:`singles_beta_csc`
       * :c:data:`singles_beta_csc_idx`

    Called by:

    .. hlist::
       :columns: 3

       * :c:func:`h_u_0_nstates_openmp_work`

    Calls:

    .. hlist::
       :columns: 3

       * :c:func:`get_all_spin_singles`
       * :c:func:`get_all_spin_singles_and_doubles`
       * :c:func:`i_h_j_double_alpha_beta`
       * :c:func:`i_h_j_double_spin`
       * :c:func:`i_h_j_single_spin`


.. c:function:: void u_0_h_u_0(void)


    File : :file:`davidson/u0_h_u0.irp.f`

    .. code:: fortran

        subroutine u_0_H_u_0(e_0,u_0,n,keys_tmp,Nint,N_st,sze)


    Computes $E_0 = \frac{\langle u_0 | H | u_0 \rangle}{\langle u_0 | u_0 \rangle}$

    n : number of determinants


    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`h_matrix_all_dets`
       * :c:data:`n_det_max_full`

    Calls:

    .. hlist::
       :columns: 3

       * :c:func:`h_u_0_nstates_openmp`


.. c:function:: void u_0_h_u_0_two_e(void)


    File : :file:`davidson/u0_wee_u0.irp.f`

    .. code:: fortran

        subroutine u_0_H_u_0_two_e(e_0,u_0,n,keys_tmp,Nint,N_st,sze)


    Computes $E_0 = \frac{ \langle u_0 | H | u_0\rangle}{\langle u_0 | u_0 \rangle}$.

    n : number of determinants


    Called by:

    .. hlist::
       :columns: 3

       * :c:data:`psi_energy_two_e`

    Calls:

    .. hlist::
       :columns: 3

       * :c:func:`h_s2_u_0_two_e_nstates_openmp`


.. c:function:: void u_0_hs2_u_0(void)


    File : :file:`davidson/u0_hs2_u0.irp.f`

    .. code:: fortran

        subroutine u_0_HS2_u_0(e_0,s_0,u_0,n,keys_tmp,Nint,N_st,sze)


    Computes $E_0 = \frac{\langle u_0 | H | u_0 \rangle}{\langle u_0 | u_0 \rangle}$

    and      $S_0 = \frac{\langle u_0 | S^2 | u_0 \rangle}{\langle u_0 | u_0 \rangle}$

    n : number of determinants


    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`h_matrix_all_dets`
       * :c:data:`n_det_max_full`
       * :c:data:`s2_matrix_all_dets`

    Called by:

    .. hlist::
       :columns: 3

       * :c:data:`psi_energy`

    Calls:

    .. hlist::
       :columns: 3

       * :c:func:`h_s2_u_0_nstates_openmp`

