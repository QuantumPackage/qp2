.. _module_json:

.. program:: json

.. default-role:: option

====
json
====

JSON result document of a calculation.

Each run of a QP3 program writes one document holding the EZFIO inputs the
calculation inspected and the numbers it produced.  Consumers (TREX2 and
friends) read that document instead of parsing the standard output.  The
file is valid JSON at every instant, including after ``kill -9``; validity
never depends on the program reaching an orderly exit.

Logging values and iterations
=============================

Once per program, before the first ``json_add``::

  call json_init('scf')

``json_init`` (``src/json/json.irp.f``) chooses the file name and writes the
envelope.  ``json_add`` is the generic of ``src/json/qp_json.f90``: default
and 64-bit integers, reals, logicals, character strings and rank-1 integer
or real arrays.  Array actuals may be strided; the wrapper copies them to
contiguous storage before calling C.  An unsupported actual argument (single
precision or a rank-2 array) is a compile error by design.

Paths are absolute, ``snake_case`` and contain no spaces.  Intermediate
objects are created on the way; logging the same path twice replaces the
value.  A malformed path prints one warning and is dropped; the run continues.

A logical iteration is published as one generation::

  call json_txn_begin(istat)
  ! Stage current values and complete history arrays with json_add.
  call json_txn_commit('/results/scf', iteration, history_length, complete, istat)

The outermost commit publishes the staged document atomically.  Nested
transactions share the same generation.  On failure, call
``json_txn_abort``; do not fall back to legacy per-field writes, which could
publish a partial iteration.  Legacy non-transactional ``json_add`` calls
retain their previous throttled behavior for final reports and other data
that is not an iteration.

The file
========

``<EZFIO>/json/NNNNN.json``, ``NNNNN`` being the first unused number.  A
restart gets the next number and never touches the previous file.  Every
write replaces the whole file, so the newest document is a complete,
self-contained record of that run: a ``program fci`` run contains the SCF
results computed in process as well as the CIPSI results.

Root keys, all written by ``qp_json_begin``:

``schema``
  ``"qp3/1"``.  Anything else is not a document of this format.

``creator``
  ``{"name": "Quantum Package", "version": ...}``.  ``version`` reads
  ``"unknown"`` until a build-time ``git describe`` string is generated.

``provenance``
  ``ezfio_file``, ``host``, ``pid``, ``started`` (UTC, seconds).

``units``
  ``energy`` in hartree, ``length`` in bohr, ``time`` in second.

``run``
  ``kind`` is the program name passed to ``json_init``.  ``status`` and
  ``stop_reason`` record the run outcome, ``commit_seq`` identifies the
  latest published generation, and ``timestamp``/``elapsed`` advance once
  per actual write.

``input``
  One object per EZFIO group, one key per scalar input actually read, for
  example ``input.determinants.n_states``.  Generated automatically: the
  EZFIO provider generator emits the ``json_add`` call next to the
  ``ezfio_get_`` call, so only inputs the calculation really read appear.

``results``
  One object per method, including ``scf``, ``ks``, ``cipsi``, ``casscf``,
  ``mo_opt``, ``davidson``, ``symmetry``, ``tc_scf`` and ``cipsi_tc``, plus
  plugin and unknown-method objects.  Iteration blocks carry commit metadata
  with sequence, iteration/history row, history length and completion flag.

TC drivers
----------
``fci_tc_bi_ortho`` initializes with ``json_init('fci_tc_bi_ortho')``.  The
shared CIPSI loop writes the usual ``/results/cipsi`` raw per-state values and
index-aligned history.  The final TC tail additionally writes
``/results/tc_bi_ortho``: ``n_det``, ``epoch``, per-state ``energy``, ``s2``,
``pt2`` (PT2 plus variance), ``rpt2`` (the TC overlap-renormalized sum),
``variance``, their errors, and ``extrapolated_energy`` (the final E+rPT2).
The raw components are retained as ``pt2_minus``, ``pt2_plus`` and
``rpt2_raw``.  This group also holds the CI left/right overlap and the MO
left/right angles; it is deliberately richer than the Hermitian record.

``diagonalize_tc_h`` initializes with ``json_init('diagonalize_tc_h')`` and
writes the same method group.  It re-diagonalizes a stored wave function and
can use either the full LAPACK path or the TC Davidson path, so a single
``/results/davidson/calls/NNNN`` record would not describe every run.  Its
contract is therefore ``/results/tc_bi_ortho/states/{energy,s2,lr_overlap,
abs_lr_overlap}``, plus ``n_det``, ``epoch`` and the angle arrays.  Energies
are in hartree and angles in degrees.  The JSON, not the human stdout table,
is the extraction contract for both drivers.

``null`` means "not finite or not available": NaN and Inf are logged as
``null``, and a consumer must treat a missing key as unavailable rather
than assume it exists.

Atomic writes and final status
==============================

Legacy writes build text in memory and write ``<path>.tmp.<pid>`` in the
same directory, then ``fflush``, ``fsync``, ``fclose`` and ``rename(2)``.
Transaction commits deep-copy the document, stage all related updates and
publish only the outermost commit through the same atomic rename path.  An
open, aborted or failed transaction leaves the previous file byte-identical;
open staging is discarded at exit and is never published by finalization.
Readers accept only ``^[0-9]{5}\.json$``; temporary files left by ``SIGKILL``
are garbage.

``QP_JSON_MIN_INTERVAL`` (seconds, floating point) controls legacy writer
staleness:

===============  =====================================================
value            behaviour
===============  =====================================================
``> 0`` (1.0)    writer thread, at most one write per interval
``0``            no thread, a synchronous write after every legacy add
invalid, < 0     default 1.0
===============  =====================================================

Transaction commits are synchronous atomic generations.  ``json_run_status``
records a run outcome and ``json_finalize`` forces the final publication after
all reports.  The first final status wins.  Drivers use ``completed`` for
convergence, ``stopped`` with reason ``qp_stop`` for a clean stop, and
``failed`` for other non-converged or error exits.  A clean stop is checked
only after the current iteration has been committed.  Non-master MPI ranks
build no document and do no I/O.

``qp_summary`` is the read-only postprocessor for these documents.  It reads
complete snapshots, renders text, JSON or JSONL, and optionally reports
consistency issues in strict mode.  ``-o FILE`` publishes a complete new file
atomically with no replacement: an existing destination, including a symlink
or hard link, is refused rather than overwritten.

Memory
======

Documents and transaction staging use yyjson's memory pools.  Memory use
depends on document size, history length and transaction depth; it is
released when the documents are freed or the process exits.  No fixed
per-iteration memory bound is promised by this interface.

Reading several files
=====================

When a calculation is restarted, several documents exist.  Enumerate
``<EZFIO>/json/[0-9][0-9][0-9][0-9][0-9].json`` in numeric order and ignore
anything that is not ``"schema": "qp3/1"``.  The highest-numbered valid file
is the current state; older files are history only.  ``qp_summary`` can select
latest, all or named documents but does not merge restart histories by
default.  ``run.kind`` identifies the program, ``provenance.ezfio_file`` the
calculation and ``run.elapsed`` its duration.

``scripts/utility/qp_json.py`` implements the legacy selection helpers
(``files``, ``load``, ``load_all``, ``load_last``); ``qp_summary`` provides the
Rust reader and renderers.

Iteration counters
==================

Consumers must not assume one numbering convention.  SCF and CASSCF current
``iteration`` fields are 1-based.  CIPSI and Davidson commit metadata uses a
zero-based history row, with a separate history length.  ``results.mo_opt``
uses its own optimization-cycle numbering.  Always read the commit metadata
rather than inferring a row from the current iteration field.

Implementation and licensing
============================

Layers: ``src/json/json.irp.f`` (IRPF90 glue), ``src/json/qp_json.f90``
(plain Fortran generic), ``src/json/qp_json_shim.c`` (document, path
resolution, envelope, throttle, writer thread) and yyjson 0.13.0 under
the MIT licence, vendored flat as ``external/yyjson/yyjson.c`` and
``external/yyjson/yyjson.h`` (the upstream licence and a pointer to the
release sit next to them; it is not a submodule).

yyjson is an external library, compiled exactly once per tree, like
ezfio: the build system compiles ``external/yyjson/yyjson.c`` with the
global ``CFLAGS`` and archives it as ``external/yyjson/libyyjson.a``,
exposed as ``$QP_ROOT/lib/libyyjson.a``.  ``src/json`` links it through
``src/json/LIB`` and finds the header through the
``-I$QP_ROOT/external/yyjson`` of ``src/json/CFLAGS``; no module compiles
yyjson itself.

yyjson's ``dtoa`` must print doubles that read back bit-exactly, and
``CFLAGS = -Ofast`` implies ``-ffast-math``.  The phase-0 gate compiled
those two files with the build's own flags and logged ``0.1d0``,
``1.d0/3.d0``, ``1.d-300``, ``1.d-308``, ``huge(1.d0)`` and ``-0.d0``;
``jq`` read every value back equal to its ``%.17g`` image.  The
measurement is why the build keeps ``-Ofast``.

The former text writers (``json_unit``, ``json_close``, the
``json_formats.irp.f`` format providers) are gone.  A calculation adds a
number with one ``json_add`` call and no open/close bookkeeping.



EZFIO parameters
----------------

.. option:: empty

    Needed to create the json directory



Providers
---------

.. c:var:: char json_filename


    File : :file:`json/json.irp.f`

    .. code:: fortran

        character*(2048)	:: json_filename


    Path of the JSON result file of this run: <EZFIO>/json/NNNNN.json

    The EZFIO setter below creates the json/ directory and marks the EZFIO
    file as carrying JSON output; it has to run before the file is opened.

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`ezfio_filename`
       * :c:data:`file_lock`




Subroutines / functions
-----------------------

.. c:function:: void json_init(void)


    File : :file:`json/json.irp.f`

    .. code:: fortran

        subroutine json_init(kind)


    Start the JSON logging of this run and write the first version of the
    file. Called once per program, before any json_add.

    Needs:

    .. hlist::
       :columns: 3

       * :c:data:`ezfio_convention`
       * :c:data:`ezfio_filename`
       * :c:data:`json_filename`
       * :c:data:`mpi_master`

    Calls:

    .. hlist::
       :columns: 3

       * :c:func:`json_add`
       * :c:func:`qp_json_begin`
