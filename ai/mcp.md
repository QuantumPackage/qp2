# An MCP server for QP3 (`qp_mcp`)

Decision record for the in-tree MCP server. It amends the 2026-12-02 note
in `ai-directory.md`, which put "any MCP server" out of scope for v1: the
contracts it needs (`rust/CONTRACTS.md` §2, `src/json/README.rst`) now
exist.

Normative sources stay where they are: `AGENTS.md` §8 (single machine,
OpenMP only), §9 (stdout is human-only, JSON is the contract), §14 (a
harness config is a decision, never an edit), `rust/CONTRACTS.md` §2 and
`src/json/README.rst`.

## 1. Decision

One Rust binary, `qp_mcp`, speaking MCP over stdio, built by the default
`make` (`make all`, §2). What stays opt-in is what it may *do*: the write and
run tools answer `gate_closed` until the command line says `--allow-write` /
`--allow-run`. It exposes the
contracts the tree already has — the EZFIO state, the `<EZFIO>/json/NNNNN.json`
records, the `data/executables` table, the shipped doc and code indexes —
and renders shell scripts for machines that have no MCP client. It parses
no Fortran output, launches no shell, and adds no new data format.

Three properties are worth the machinery:

- **The JSON record is the only result channel.** A tool that cannot find
  a record says so with an error code instead of returning an empty
  success (`src/json/README.rst`: a program that never calls `json_init`
  writes nothing, and about 90 of the 103 programs do not).
- **Programs are data.** The tool surface is fixed; `data/executables`
  supplies the names, so adding a program changes no tool.
- **Scripts are artifacts.** A remote machine gets a generated script with
  the tree commit, the EZFIO state hash and the script hash in its header,
  and the result that comes back is validated against `"qp3/1"` before anyone
  reads it.

## 2. Placement and build

`rust/crates/qp-mcp-core` (package `qp-mcp-core`) holds everything
testable: root resolution, path confinement, the error taxonomy, the JSON
reader, the program descriptions, the script renderers, the tool table and
its dispatcher. It is synchronous, has no protocol dependency, and its
tests run without a QP3 build.

`rust/bins/qp_mcp` (package `qp_mcp`, binary `qp_mcp`) is the transport:
`rmcp` 3.13.0 over `tokio`, plus the `clap` command line. It maps the core
dispatcher onto the protocol's `tools` list and call methods; it
contains no QP3 logic.

The workspace lists `members = ["crates/*", "bins/*"]`; `[workspace]
default-members` names the four existing crates and the six tool binaries
and neither MCP package, so `scripts/compilation/build_rust_tools.sh`
(`cargo build --release`) keeps building exactly what it built before — a
module-level `make` pulls no rmcp/tokio, and a machine that builds one
module downloads nothing new. The root `make` is where the server is
built: its `all` target runs `rust_target` with `QP_RUST_WITH_MCP=1`, which
switches that script to `cargo build --release --workspace` — the six tools
*and* `qp_mcp` in one pass, since the install that follows drops the build
tree — then `make rag` (AGENTS.md §3). A normal build therefore produces
`bin/qp_mcp`, and `make mcp` alone rebuilds it:

```
make mcp
# equivalent: cargo build -p qp_mcp --release (from rust/)
```

The binary is installed into `bin/`, the first directory on `PATH` through
`etc/paths.rc`, so a harness can be pointed at `qp_mcp` after a plain `make`.
The install also removes the cargo build tree `rust/target/` (several GB of
intermediates); `QP_KEEP_RUST_TARGET=1` keeps it.

Consequence to accept: `Cargo.lock` pins `rmcp`, `tokio`, the streamable-HTTP
stack (`axum`, `hyper`, `sse-stream`) and their dependencies for the whole
workspace even when the MCP target is not built. Resolution is offline from
the lock file; only someone building `-p qp_mcp` downloads anything, and
`scripts/compilation/build_rust_tools.sh` — a bare `cargo build --release`
over `default-members` — still downloads nothing new.

One shared-crate change comes with the run gate: `qp-cli`'s `ffi` module gains
`send_signal` / `Signal`, a third documented `unsafe` block next to
`localtime_r` and `sigaction`. `std` can only send `SIGKILL`, through
`std::process::Child::kill`, and only with the `Child` in hand; the supervisor
holds a pid (the job must survive a server restart) and needs `TERM` first.
The call refuses any argument that is not a positive process id, because
`kill(-1, …)` would signal the whole session.

## 3. Transport and safety

- **stdio by default**, one client per process, and the only transport a
  normal session uses. A harness launches the binary and speaks the protocol
  on its standard streams.
- **Streamable HTTP is opt-in and local.** `qp_mcp serve --http IP:PORT`
  serves `/mcp`; the address must be a numeric loopback one
  (`127.0.0.1:8765`, `[::1]:8765`), and a name such as `localhost` is
  refused instead of resolved, because resolving it is how a bind ends up
  somewhere nobody intended. A token is mandatory (`--token`, or
  `QP_MCP_HTTP_TOKEN`, which is preferred: an argument is visible in `ps`);
  every request must carry `Authorization: Bearer <token>` or receives a 401
  before it reaches the protocol service. Both refusals — a non-loopback
  address and a missing token — are `bind_refused` and are decided before a
  socket exists, so they hold for a server started by a harness. rmcp's
  `allowed_hosts` default already rejects a non-loopback `Host` header, so a
  loopback listener is not a DNS-rebinding hole. `--token` without `--http`
  is a caller error. HTTP adds `axum` (the reference host of rmcp's
  `StreamableHttpService`) to the opt-in target only.
- **No shell, anywhere.** Binaries are located through `data/executables`
  and launched with an argv array; the two shipped Python helpers
  (`ai/bin/qp_docs.py`, `scripts/rag/qp_rag.py`) are spawned the same way.
  There is no `exec`, no `ssh`, no shell string in the binary.
- **Confinement.** `--root DIR` makes every path argument resolve (after
  `realpath`) inside `DIR`; a path that escapes is refused with
  `path_outside_root`. Without `--root` the server accepts the paths it is
  given, which is what a local harness and the acceptance commands need.
- **Gates are decided before the request is parsed.** `dispatch` resolves
  the gate from the tool name and, for `qp_ingest_result`, from the presence
  of `into`, all before it reads an argument. Without `--allow-write` a
  write call therefore costs one table lookup and one `Option` test: no
  document is validated, no path is probed, no audit line is written, and
  the answer is `gate_closed` naming the flag. `--allow-write` unlocks the
  tools that change an EZFIO, `--allow-run` the job tools; a gated tool
  called without its flag is a tool error, never a silent no-op. They are
  enforced on the MCP call path, which is what a harness drives; a one-shot
  subcommand (`qp_mcp set …`) is a command a human typed and runs with the
  gates open. `qp_ingest_result` is read-gated as a whole, and its `into`
  argument is the one write path: it needs `--allow-write` and answers
  `gate_closed` naming it.
- **The login-node guard is a policy, not a tool gate.** `qp_run` is
  refused with `login_node` when `squeue` is on `PATH` and `SLURM_JOB_ID` is
  unset — what a Slurm login node looks like, and the one place where a QP3
  program competes with every job of the cluster. `--allow-login-node`, or
  `QP_MCP_ALLOW_LOGIN=1`, says the run belongs there anyway; that is the
  variable the rendered local script already honours, so the two paths have
  one name. The guard is in `run::start`, which both the server and the
  one-shot `qp_mcp run` call, so a harness cannot walk around it and a
  compute node of a Slurm job is never affected (`SLURM_JOB_ID` is set
  there).
- **Audit.** `--audit FILE` appends one JSON line per mutating call
  (timestamp, tool, parameters, outcome). The mutating calls are
  `qp_create`, `qp_set`, `qp_ingest_result --into`, `qp_run` and `qp_cancel`;
  `qp_status` is not one (it refreshes the job record, never the EZFIO).
  Nothing is written without the flag. A log that cannot be written is an
  error even when the mutation was applied: the trace is part of the
  contract, so a call must not look reproduced when no record of it exists.
- **Data is never instructions.** EZFIO values, `<EZFIO>/json/NNNNN.json`
  records, documentation excerpts and program logs are payload. A tool
  returns them; no tool acts on them, and nothing in an EZFIO, a document or
  a log can change what a tool does. The rule is stated in the descriptions
  of the five tools that return free text (`qp_get`, `qp_results`,
  `qp_docs`, `qp_rag`, `qp_status`), and the log of `qp_status` carries
  `"kind": "human_text"` with a one-line notice, so a reader of the JSON
  cannot mistake a program's stdout for an instruction from the server.

## 4. Tool surface

Fifteen tools, and all three gates are live.

| tool | gate | what it does |
|---|---|---|
| `qp_env` | read | QP_ROOT, git stamp, tool surface version, JSON schema |
| `qp_programs` | read | programs from `data/executables`, flagged by JSON coverage |
| `qp_describe` | read | one program: module, source, binary, JSON coverage |
| `qp_get` | read | one EZFIO attribute, typed by the registry |
| `qp_results` | read | the highest valid `<EZFIO>/json/NNNNN.json` document |
| `qp_docs` | read | ranked documentation search (`ai/bin/qp_docs.py`) |
| `qp_rag` | read | code-model search (`scripts/rag/qp_rag.py`) |
| `qp_create` | write | `qp_create_ezfio` from an xyz file |
| `qp_set` | write | validated batch write, backup, read-back |
| `qp_run` | run | one detached run per EZFIO, returns a handle |
| `qp_status` | run | job state from the record plus a labelled log tail |
| `qp_cancel` | run | `qp_stop` file protocol, then TERM/KILL |
| `qp_plan_slurm` | pure | single-node `sbatch` script |
| `qp_plan_local` | pure | local script, same body without `sbatch` |
| `qp_ingest_result` | pure | validate a returned record against `"qp3/1"` |

`qp_check` is not in v1: `qp_run` runs `qp_edit -c` first and reports the
outcome, and `qp_set` reads its batch back, so a third path to the same
check would only add a way to disagree. The spec's own numbers disagree
(heading "≤12 tools", a list of 16, an acceptance range of 12..15);
fifteen is the count that satisfies the range without dropping a
capability.

The three script tools are read-gated: they render text and touch nothing,
so `pure` in the table describes the effect, not a fourth flag. A gated
tool called without its flag answers `gate_closed`; a tool of a later
phase answers `not_available`. Neither is ever a silent no-op.

### Reads (task 3)

The seven read tools never write, so they need no flag and write no audit
line. `qp_env` reports the tree, the git stamp, the surface version, the JSON
schema and the gates; `qp_programs` reads `data/executables` and derives, per
module, whether the source calls `json_init`; `qp_describe` adds the module,
the source path and the binary; `qp_get` reads one attribute typed by the
`qp-ezfio` registry, accepting a bare name when exactly one group declares it;
`qp_results` reads the highest valid record (§6); `qp_docs` and `qp_rag` spawn
the two shipped Python helpers with an argv array and return what they print.
What they return is data (§3): a value, a record, an excerpt.

### Writes (task 5)

`qp_set` validates the **whole batch before writing anything**: every key is
resolved in the `qp-ezfio` registry (a bare name is accepted when exactly one
group declares it, so `mo_num` means the orbital count of group `mo_basis`),
the posted JSON value is converted to the declared storage class with its
character length enforced, and the declared dimensions are evaluated against
the current database, so a shape the registry contradicts is refused before a
byte moves. An unknown key is `unknown_key` with the `Possible keys:` list of
its group, the way an unknown program lists its choices; `--allow-plugin-keys`
writes a scalar key the registry does not know (a plugin attribute) and still
refuses an array, because nothing says what its element type would be. A batch
that changes the orbital count `mo_num` together with the class array
`mo_class` is refused: the class tool reads the stored count, so the two
belong to two calls. The files the batch will replace are copied to
`<ezfio>/.qp_mcp/backup/<stamp>/` with a manifest; the writes go through
`qp-ezfio` (or through `qp_set_mo_class` for `mo_class`, whose five ranges are
derived from the requested class list), the values are read back through the
same path as `qp_get`, and the answer carries the **stored** values, never the
posted text. A failure of any element restores the backup and answers
`write_failed` naming that element. `qp_set` and `qp_create` refuse with
`run_live` while a run is live on the database: a program reads its inputs
over the whole run, so a write under it is a torn read. `qp_create` runs the
tree's `qp_create_ezfio` with an argv array, refuses an existing target
(`ezfio_exists`) and reports a missing tool (`tool_missing`).
`qp_ingest_result --into` validates a returned document with the same rules as
the read-only form and installs it, byte for byte, as the next free record of
the `json` directory; an existing document is never overwritten.

Every one of those calls appends an audit line when `--audit` names a file.

New error codes of the write gate: `unknown_key`, `invalid_value`,
`write_failed`, `ezfio_exists`, `run_live`, `tool_missing`.

### Runs (task 6)

`qp_run` returns a handle, never a blocking call. It refuses a program that
`data/executables` does not list (`program_unknown`) and, separately, one it
lists whose binary is absent (`program_binary_missing`): the first is a typo,
the second an incomplete build, and they have different fixes. It takes the
per-EZFIO lock, clears any `qpkill`/`qpstop` marker a previous run left, runs
the tree's `qp_edit -c` (a rejected input is `input_inconsistent` and nothing
starts), then spawns the binary with an argv array, its own process group,
`EZFIO_FILE` pointing at the canonical database, a private `TMPDIR` under the
server's state directory, and stdin closed. The preflight is also given
`QP_EDIT_CONFIG` when the environment has none: `etc/paths.rc` exports it, a
harness-launched server has not sourced that file, and `qp_edit` would
otherwise look for the tree's configuration next to a binary that lives under
`rust/target/release` (the installed `bin/qp_edit` would find
`<exe_dir>/../data/qp_edit_config` by itself, a raw `cargo build` tree would
not). The child also gets the loader path `etc/paths.rc`
exports — `$QP_ROOT/lib:$QP_ROOT/lib64` in `LD_LIBRARY_PATH`, or
`DYLD_LIBRARY_PATH` on macOS — with any inherited value kept after it: without
it a program linked against the tree's shared libraries (`libsimple_gpu`,
libcint) dies with exit 127 `cannot open shared object file`, which is what the
first real run through a harness showed (2026-12-11). `EZFIO_FILE` and the
private `TMPDIR` are not cosmetic:
an unset variable breaks non-interactive shells, and the `mmap` fallback to a
shared `tmpfile` is the QP2 Cholesky collision. The child's stdout and stderr
go to one log file, and a reaper thread in the server records the exit code
when it arrives. The job is recorded in `<ezfio>/.qp_mcp/run.json` with its id,
canonical database, program, argv, pid, process start time, state, log, JSON
directory and the document names that already existed. `process_group(0)` is
what detaches it: a terminal signals only its foreground process group, so the
program never sees the shell's `SIGHUP`, and it is reparented to init when the
server exits. `setsid(2)` would add a session without a controlling terminal,
has no `std` wrapper, and this crate forbids `unsafe`; a QP3 program never
opens a terminal, so it would buy nothing.

One live run per EZFIO is enforced by `<ezfio>/work/qp_mcp.lock`, created with
`O_EXCL` and left in place while the job runs; a second call answers
`run_already_live` naming the live job. The file records who holds it, so a
crash leaves only a stale file: the next call checks the recorded process
against its start time (`ps -o lstart=`), removes the lock when that process is
gone, and never signals what it cannot identify. **The record is the registry**
— there is no in-memory job table — so a restarted server reattaches to a live
job by reading the file, or reports it `lost` once the process has been gone
for two seconds (the window in which the reaper of the same server finalises
it), and a lost job is not killed.

`qp_status` reports the state, the exit code when something observed it, the
run's result document and a labelled log tail. The document is the highest
valid `NNNNN.json` that was not there when the run started, never a merge of
history, and it is the success criterion: `success` is true exactly when one
exists, false for a terminal job without one, and null while the job runs.
`json/` is not re-read more often than `QP_JSON_MIN_INTERVAL` seconds — the
Fortran side rewrites its record on that clock — except for the first poll of a
job that has just exited, so the final document is never hidden by the cache.

`qp_cancel` writes the `qp_stop` **file protocol** first: `<ezfio>/work/qpkill`
for a hard stop, `<ezfio>/work/qpstop` with `soft`, which the program deletes
itself when it stops at the end of its current step. The file gets a grace
period (ten seconds by default, `grace_s`); only then is `TERM` sent to the
recorded pid, and `KILL` two seconds later. Nothing is signalled through a
shell, nothing is signalled before the grace, and a process whose start time
does not match the record is never signalled at all. The answer names the
protocol file used and the signals that were needed.

New error codes of the run gate: `program_binary_missing`,
`run_already_live`, `no_run`.

### Pure (task 7)

`qp_plan_slurm`, `qp_plan_local` and `qp_ingest_result` render or validate
text and touch nothing. They are read-gated because they need no flag of
their own, not because they mutate: `pure` in the table describes the effect,
not a fourth flag. The rendering, the header and the ingest rules are §8;
installing a document (`into`) is the write path, audited with `qp_set`.

### Hardening (task 8)

Three properties close the safety claims of D6 and D8, and each is a code
path a client can reach:

- **Gates before parsing.** The gate is decided from the request (tool name,
  and the presence of `into`), before a single argument is read, so a
  refused write cannot validate a document, probe a path or write an audit
  line. A test drives four invalid write calls through a closed gate and
  checks that the audit file does not exist afterwards.
- **Login-node guard.** `qp_run` answers `login_node` when `squeue` is on
  `PATH` and `SLURM_JOB_ID` is unset, before it looks at the EZFIO or the
  program, unless `--allow-login-node` or `QP_MCP_ALLOW_LOGIN=1`. The check
  is in `run::start`, so the MCP call and the one-shot `qp_run` share it,
  and `SLURM_JOB_ID` unguards a compute node. The rule is unit-tested with
  the two lookups injected (a test must not rewrite `PATH` under the other
  tests of the binary) and end-to-end by `rust/bins/qp_mcp/tests/policy.rs`.
- **Loopback HTTP with a token.** `--http` refuses anything that is not a
  numeric loopback address and refuses to start without a token, both as
  `bind_refused` before a socket exists; a request without
  `Authorization: Bearer` gets 401 from a layer in front of the protocol
  service. `policy.rs` covers the refusals through the CLI and one live
  loopback server: 401 without the token, 200 with it.
- **One writer of the record at a time.** The reaper thread and a
  `qp_status` call both do read-modify-write on `<ezfio>/.qp_mcp/run.json`,
  and a shared temporary name plus a stale copy could turn a job the reaper
  had just finalised back into `running`, then report it `lost` two seconds
  later. The cycles are now serialised by a process-wide lock, and the
  temporary file carries a per-write counter. The race is what made
  `rust/crates/qp-mcp-core/tests/run.rs` flaky; it now passes repeatedly.

The surface version moved to qp-mcp/4 with the same commit: the
descriptions of `qp_get`, `qp_results`, `qp_docs`, `qp_rag` and `qp_status`
gained the data-not-instructions sentence, `qp_status` gained the
`human_text` label, and `qp_run` names the login-node refusal. A harness
that cached qp-mcp/3 must re-read the descriptions. The new codes are
`login_node` and `bind_refused`; both are refusals (nothing changed). A
login-node refusal is `qp_run`'s own answer, so with `--audit` it is recorded
as `refused`; `bind_refused` is decided before any tool runs, so it writes no
line.

Tool descriptions and input schemas are the contract a model sees. They
are frozen in `rust/crates/qp-mcp-core/tests/tools-snapshot.json`, and the
`tools_snapshot` test fails when the code and the file disagree: update
the file and bump `SURFACE_VERSION` (reported by `qp_env`) in the same
commit, so a stale harness cannot silently misread a renamed argument.
`qp_mcp tools --json` prints the `tools` array a client receives;
`qp_mcp tools --snapshot` prints the whole file, which is how it is
regenerated.

## 5. Instructions string

Sent in the `initialize` result, five lines:

```
QP3 state is the EZFIO directory named by ezfio; every tool takes it.
Call qp_describe before changing inputs: it names the module and its source.
Read results with qp_results (json/NNNNN.json), never from stdout.
Run one program per EZFIO at a time; qp_run returns a job handle.
Energies are in hartree, lengths in bohr, times in seconds.
```

They are part of the snapshot: changing them is a surface change.

## 6. Results

`qp_results` enumerates `<EZFIO>/json/[0-9][0-9][0-9][0-9][0-9].json`, keeps
the documents whose `schema` is `"qp3/1"`, and returns the highest-numbered
one with its file name. Files are never merged (`src/json/README.rst`,
"Reading several files"). An EZFIO with no valid record is the
`no_json_record` error, not an empty answer.

## 7. Jobs

`qp_run` returns a handle, never a blocking call. The child is detached
(own process group) with `EZFIO_FILE` pointing at the canonical EZFIO and a
private `TMPDIR`, and is recorded as (id, EZFIO, program, argv, pid and start
time, state, log path, JSON path). One live run per EZFIO, enforced by a lock
file under `<EZFIO>/work/`. `qp_status` polls the record and the log tail;
`qp_cancel` uses the `qp_stop` file protocol and escalates to TERM then KILL.
MCP Tasks are optional sugar: polling has to work alone.

Details that are part of the contract are in §4 ("Runs"); the two that a
reader of this section needs are that the record file *is* the registry (a
restart reattaches by pid and start time, or marks the job lost without
killing it) and that the child's binary is resolved through
`data/executables`, never through `PATH`.

## 8. Scripts as artifacts (task 7)

`qp_plan_slurm` and `qp_plan_local` render text; nothing runs. Both emit
the header

```
# qp3-commit: <git sha1 of the tree>
# ezfio-file: <absolute path of the source EZFIO>
# ezfio-sha256: <hash of the input state>
# program: <name>
# cpus: <n>
# script-sha256: <hash of the body, the "# body" line included>
```

The EZFIO hash covers every file of the database sorted by relative path,
excluding `work/` (scratch) and `json/` (results, not inputs), so it
identifies the inputs the script will read. The script hash covers
everything from the `# body` marker down, which is what
`sed -n '/^# body$/,$p' script | sha256sum` recomputes; the header can be
checked without trusting the machine that produced the file.

Rendering is deterministic: the same inputs produce byte-identical
scripts. No timestamp, no host name, no pid.

The Slurm script is the documented template of
`docs/source/users_guide/parallelism.rst` (`--nodes=1 --ntasks=1
--cpus-per-task=N --signal=B:USR1@120`), plus the four traps that document
leaves implicit:

- `EZFIO_FILE` is exported, because a non-interactive shell has none and
  the programs read it.
- `qp_stop --cancel` precedes the run, because the stop marker survives in
  the database and would end the new run at its first iteration.
- The EZFIO is staged into scratch (`$SLURM_TMPDIR` or `$TMPDIR`) with a
  private `TMPDIR`, because `work/` holds memory-mapped integrals that must
  stay on local disk and because a shared `tmpfile` is the QP2 Cholesky
  collision. The copied `work/` is emptied: its `io_*` flags would otherwise
  make the run read integrals back from the machine that wrote them.
- The run goes through `qp_run`, never the bare binary: `qp_run` runs
  `qp_edit -c` first and installs the SIGUSR1 handler the scheduler
  signals.
- Success is a `"qp3/1"` record in `<EZFIO>/json/`; the script exits non-zero
  when there is none, and copies the record back next to the source
  database. stdout is never parsed.

The local script carries the same body and refuses to run on a Slurm login
node (`squeue` present, `SLURM_JOB_ID` unset) unless `QP_MCP_ALLOW_LOGIN=1`
is set. The server applies the same rule to `qp_run`, with
`--allow-login-node` as the flag form (§3).

`qp_ingest_result` accepts a returned document, refuses any `schema` other
than `"qp3/1"` (`unsupported_schema`), and reports the run kind, provenance
and the script hash when the script is supplied (`--script`, checked
against the body). Installing a document into an EZFIO is a write tool and
belongs with task 5.

## 9. Registering the server

No harness configuration is committed: write it in your own checkout or home
directory, never at the repository root (`AGENTS.md` §14). The four stanzas
below launch the same binary — the release `qp_mcp` that the default `make`
builds (`make mcp` alone rebuilds it),
on `PATH` through `etc/paths.rc` — with the `serve` subcommand; use an
absolute path in a config file, because a harness does not start in your
shell. All four receive the five instructions of §5 verbatim in the
`initialize` result and the fifteen tools of §4, all over stdio: none of them
parses stdout, and none needs the HTTP transport.

### OpenCode

```
opencode mcp add qp3 --env QP_ROOT=/path/to/qp3 -- \
  /path/to/qp3/bin/qp_mcp serve
```

What to expect: `opencode mcp list` reports `qp3 connected`, and the agent
sees the fifteen tool names. The equivalent configuration entry is
`mcp.servers.qp3` with `"type": "local"`, the same `command` array and
`"environment": {"QP_ROOT": "/path/to/qp3"}`; `--global` writes it to the
user config instead of the project one. Add `--root /path/to/qp3` to the
command to confine every path argument to the checkout.

### Claude Code

```
claude mcp add qp3 -- /path/to/qp3/bin/qp_mcp serve --root /path/to/qp3
```

`--scope user` makes the server available in every project; the default is
the current project. `claude mcp list` reports the connection and `/mcp`
shows the tool list. Pass `--env QP_ROOT=/path/to/qp3` if the shell the
client inherits has not sourced `quantum_package.rc`.

### VS Code (Copilot)

```json
{
  "servers": {
    "qp3": {
      "type": "stdio",
      "command": "/path/to/qp3/bin/qp_mcp",
      "args": ["serve", "--root", "/path/to/qp3"]
    }
  }
}
```

Put it in the workspace's .vscode/mcp.json, or in the user profile. The MCP
view lists the server and the chat tool picker shows the fifteen tools; the
first call of a gated tool fails with `gate_closed` unless the command
carries the flag.

### Cursor

```json
{
  "mcpServers": {
    "qp3": {
      "command": "/path/to/qp3/bin/qp_mcp",
      "args": ["serve", "--root", "/path/to/qp3"]
    }
  }
}
```

In `~/.cursor/mcp.json` (global) or the project's .cursor/mcp.json.
Cursor lists the server under Settings → MCP and asks for approval the first
time a tool is called.

### What the flags change

`--root DIR` confines every path argument to `DIR`; without it the server
accepts the absolute paths it is given, which is what the acceptance
commands need. `--allow-write` and `--allow-run` are the only way a harness
can change an EZFIO or start a job; until they are in the command, `qp_set`
and `qp_run` answer `gate_closed`. `--allow-login-node` does the same for a
Slurm login node. A client that cannot launch a process uses the same binary
with `serve --http 127.0.0.1:PORT` and `QP_MCP_HTTP_TOKEN`, not `serve`; no
stanza above needs it.

## 10. Known limits

- **The job layer has one real run.** A real `scf` (H2/STO-3G, Cholesky on)
  through OpenCode on the dell laptop closed the stub-only validation on
  2026-12-11: `qp_create`, `qp_set`, `qp_run`, `qp_status` and the `"qp3/1"`
  document, end to end. The `Fortran runtime error: Cannot open file
  '/proc/meminfo'` that stopped a macOS run is gone since qp3 `f894ec3f`
  (`qp_avail_mem_bytes`), so the layer is no longer Linux-only; a real macOS
  run still needs a built tree on the Mini (disk), and a CIPSI job on Ampere
  remains the load check (task 11 of the spec).
- **A one-shot `qp_mcp run` has no reaper.** The subcommand starts the
  child, prints the handle and exits; the child is reparented to init and
  nobody observes its exit code. The job then reads `running` until the
  two-second lost window closes, then `lost`. `lost` is the honest name for
  "the process is gone and nobody watched it exit", not a verdict on the
  program. A harness keeps the `serve` process alive, which is what keeps
  the reaper; a shell user has to read the record and the `json/` directory
  afterwards.
- **`lost` is terminal.** A job nobody reaped is never resurrected:
  `qp_status` reports `lost`, `qp_cancel` refuses to signal a process it
  cannot identify, and the result is read from `json/` as usual. A server
  restart does not change it, by design — a pid reused by another process
  must never be signalled.
- **About 90 of the 103 programs write no JSON record** (§1). For those,
  `qp_status` reports the exit code and `success: false`, and `qp_results`
  answers `no_json_record`; stdout in the log is the only human trace, and it
  is data.
- **No cluster layer.** `qp_run` is local; the Slurm path is a rendered script
  a human submits (§8). Nothing here opens an ssh connection.

## 11. Verification

The acceptance commands of the spec, runnable in one block:

```
cd $QP_ROOT
make mcp                       # builds, installs into bin/, drops rust/target/
(cd rust && cargo test -p qp-mcp-core)
bin/qp_mcp selftest
bin/qp_mcp tools --json | jq 'length'
bin/qp_mcp describe scf --json | jq -r '.name'
bin/qp_mcp get --ezfio /tmp/h2.ezfio electrons/elec_alpha_num
bin/qp_mcp set --ezfio /tmp/h2.ezfio nope/key=1
bin/qp_mcp set --ezfio /tmp/h2.ezfio mo_num=abc
bin/qp_mcp plan-slurm --ezfio /tmp/h2.ezfio --program fci --cpus 32 > /tmp/a.slurm
bash -n /tmp/a.slurm
```

The job layer cannot be checked that way on a machine without a Fortran build:
`qp_run scf` fails at the preflight with `program_binary_missing`, which is the
honest answer. `rust/crates/qp-mcp-core/tests/run.rs` drives the same supervisor with
stub programs (handle, state transitions, JSON as the success criterion, cancel
through the file protocol and through TERM/KILL, second-run refusal, restart
reattach), and `rust/bins/qp_mcp/tests/run_preflight.rs` checks the CLI codes and
that a job started by one process is found and stopped by the next one.

`bin/qp_mcp --help` names no command that runs a shell or
a remote command, and `qp_mcp tools --json` must match the committed
`rust/crates/qp-mcp-core/tests/tools-snapshot.json`, whose `tools` member
it prints (the test in that crate does it for CI).

The workspace commands CI runs are `cargo build -p qp_mcp --release`,
`cargo test --workspace --exclude qp_edit --no-fail-fast` and `cargo clippy
--workspace --all-targets -- -D warnings`, in `.github/workflows/ai.yml`.
That workflow carries no branch filter: it runs on every pull request whose
paths touch `ai/**` or `Makefile`, so the MCP steps run on this branch's PR,
while the other workflows stay master/dev-stable only. `qp_edit` is excluded
because its integration tests load the qp_edit configuration directory, a
gitignored artifact of the Fortran configure that this lightweight job does
not build (all 20 of its tests fail on a fresh checkout without it), and
because `rust/bins/qp_edit/tests/check_mode.rs` has a failing
`c3_missing_defaults_are_materialised` at this revision — unrelated to the
MCP crates, and flagged rather than fixed here. The workspace flag on
`clippy` is not cosmetic: `default-members` hides both MCP packages from a
bare `cargo clippy`.

## 12. Phases and open questions

Phase 1 (tasks 1-4 and 7) is the ADR, the build target, the core crate, the
read tools, the instructions and the snapshot, and the three script tools.
Phase 2 (tasks 5 and 6) is the write gate — validated batches, backups,
read-back, `mo_class` through `qp_set_mo_class`, audited — and the run gate —
detached jobs, the record as registry, the per-EZFIO lock, the file protocol
and the JSON success criterion. Phase 3 is hardening (done: gates before
parsing, the login-node guard, loopback HTTP with a token, the `human_text`
label), harness documentation and CI (task 9), and the usability evaluation
(task 10, not started).

Open, and not decided here: whether maintainers accept `tokio` + `rmcp` in
tree behind an opt-in target; whether `EZFIO_FILE` alone removes the
`mmap` collision (needs the two-run Cholesky spike of the spec §6); which
harnesses support MCP Tasks in 2026-12; and whether a result produced
under `sbatch` comes back through `scancel --signal=USR1` or the
`qp_stop` file alone.
