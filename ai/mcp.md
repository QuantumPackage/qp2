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

One opt-in Rust binary, `qp_mcp`, speaking MCP over stdio. It exposes the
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

The workspace lists `members = ["crates/*", "bins/*"]`, so the opt-in is
enforced by `[workspace] default-members`, which names the four existing
crates and the six tool binaries and neither MCP package.
`scripts/compilation/build_rust_tools.sh` runs `cargo build --release` and
therefore keeps building exactly what it built before, with no new
dependency for an offline machine to download; the Fortran build is
unchanged. Build the server with:

```
make mcp
# equivalent: cargo build -p qp_mcp --release (from rust/)
```

The binary lands in `rust/target/release/`, already on `PATH` through
`etc/paths.rc`, so a harness can be pointed at `qp_mcp` after `make mcp`.

Consequence to accept: `Cargo.lock` pins `rmcp`, `tokio` and their
dependencies for the whole workspace even when the MCP target is not
built. Resolution is offline from the lock file; only someone building
`-p qp_mcp` downloads anything.

## 3. Transport and safety

- **stdio by default**, one client per process. HTTP on loopback with a
  token is a later addition (task 8) and never a default.
- **No shell, anywhere.** Binaries are located through `data/executables`
  and launched with an argv array; the two shipped Python helpers
  (`ai/bin/qp_docs.py`, `scripts/rag/qp_rag.py`) are spawned the same way.
  There is no `exec`, no `ssh`, no shell string in the binary.
- **Confinement.** `--root DIR` makes every path argument resolve (after
  `realpath`) inside `DIR`; a path that escapes is refused with
  `path_outside_root`. Without `--root` the server accepts the paths it is
  given, which is what a local harness and the acceptance commands need.
  Result and log contents are data: they are returned to the caller and
  never interpreted as instructions.
- **Gates.** `--allow-write` unlocks the tools that change an EZFIO,
  `--allow-run` the job tools. A gated tool called without its flag is a
  tool error (`gate_closed`), never a silent no-op. They are enforced on the
  MCP call path, which is what a harness drives; a one-shot
  subcommand (`qp_mcp set …`) is a command a human typed and runs with the
  gates open. `qp_ingest_result` is read-gated as a whole, and its `into`
  argument is the one write path: it needs `--allow-write` and answers
  `gate_closed` naming it.
- **Audit.** `--audit FILE` appends one JSON line per mutating call
  (timestamp, tool, parameters, outcome). Nothing is written without the
  flag. A log that cannot be written is an error even when the mutation was
  applied: the trace is part of the contract, so a call must not look
  reproduced when no record of it exists.

## 4. Tool surface

Fifteen tools. The read and write gates are live; the run gate is advertised
and refuses with `not_available` until task 6 lands.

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

New error codes of this phase: `unknown_key`, `invalid_value`,
`write_failed`, `ezfio_exists`, `run_live`, `tool_missing`.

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

## 7. Jobs (task 6, designed here)

`qp_run` returns a handle, never a blocking call. The child is detached
(`setsid`, own process group) with `EZFIO_FILE` pointing at the canonical
EZFIO and a private `TMPDIR`, and is recorded as (id, EZFIO, program, argv,
pid and start time, state, log path, JSON path). One live run per EZFIO,
enforced by a lock file under `<EZFIO>/work/`. `qp_status` polls the record
and the log tail; `qp_cancel` uses the `qp_stop` file protocol and escalates
to TERM then KILL. MCP Tasks are optional sugar: polling has to work alone.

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
is set.

`qp_ingest_result` accepts a returned document, refuses any `schema` other
than `"qp3/1"` (`unsupported_schema`), and reports the run kind, provenance
and the script hash when the script is supplied (`--script`, checked
against the body). Installing a document into an EZFIO is a write tool and
belongs with task 5.

## 9. Registering the server

No harness configuration is committed. The example below is the shape
verified for a client that reads `.mcp.json`; write it in your own checkout
or home directory, never at the repository root (`AGENTS.md` §14):

```json
{
  "mcpServers": {
    "qp3": {
      "command": "rust/target/release/qp_mcp",
      "args": ["serve", "--root", "/path/to/qp3"]
    }
  }
}
```

Drop `--root` to let the server accept absolute paths outside the
checkout (the acceptance commands use an EZFIO copy in a temporary
directory). Add `--allow-write` or `--allow-run` only when the harness is
trusted with an EZFIO and with job control.

## 10. Verification

The acceptance commands of the spec, runnable in one block:

```
cd $QP_ROOT
cargo build -p qp_mcp --release
cargo test -p qp-mcp-core
rust/target/release/qp_mcp selftest
rust/target/release/qp_mcp tools --json | jq 'length'
rust/target/release/qp_mcp describe scf --json | jq -r '.name'
rust/target/release/qp_mcp get --ezfio /tmp/h2.ezfio electrons/elec_alpha_num
rust/target/release/qp_mcp plan-slurm --ezfio /tmp/h2.ezfio --program fci --cpus 32 > /tmp/a.slurm
bash -n /tmp/a.slurm
```

`rust/target/release/qp_mcp --help` names no command that runs a shell or
a remote command, and `qp_mcp tools --json` must match the committed
`rust/crates/qp-mcp-core/tests/tools-snapshot.json`, whose `tools` member
it prints (the test in that crate does it for CI).

## 11. Phases and open questions

Phase 1 (this change) is tasks 1-4 and 7: the ADR, the build target, the
core crate, the read tools, the instructions and the snapshot, and the
three script tools. Phase 2 is the write gate (task 5) and the run gate
(task 6). Phase 3 is hardening, harness docs and the usability evaluation
(tasks 8-10).

Open, and not decided here: whether maintainers accept `tokio` + `rmcp` in
tree behind an opt-in target; whether `EZFIO_FILE` alone removes the
`mmap` collision (needs the two-run Cholesky spike of the spec §6); which
harnesses support MCP Tasks in 2026-12; and whether a result produced
under `sbatch` comes back through `scancel --signal=USR1` or the
`qp_stop` file alone.
