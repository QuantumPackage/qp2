//! Everything the MCP server can fail with.
//!
//! The taxonomy mirrors `rust/CONTRACTS.md` §2: the text of every message a
//! reference tool prints is reproduced where the port has one (the missing
//! EZFIO directory, the unknown program and its `Possible choices:` list, the
//! `qp_edit -c` failure, the non-zero job exit), so a model that has read the
//! documentation of the shell tools sees the same words.
//!
//! Each variant also carries a stable machine-readable [`Error::code`]. The
//! MCP layer returns it as the `code` field of a tool error, and the CLI
//! prints `qp_mcp: <code>: <message>`; the string never changes once shipped
//! (a new failure mode gets a new code).

use std::io;
use std::path::PathBuf;

/// Result type of this crate.
pub type Result<T> = std::result::Result<T, Error>;

/// Anything a tool can fail with.
#[derive(Debug, thiserror::Error)]
pub enum Error {
    /// `$QP_ROOT` is unset and could not be derived from the executable.
    ///
    /// The text is `Qpackage.root`'s, which names the variable because
    /// setting it is the fix in both cases.
    #[error("QP_ROOT environment variable is not set.\nPlease source the quantum_package.rc file.")]
    Root,

    /// `data/executables` could not be read.
    #[error("cannot read {path}: {source}")]
    Executables {
        /// File that was read.
        path: PathBuf,
        /// Why the read failed.
        #[source]
        source: io::Error,
    },

    /// The EZFIO directory named by the caller does not exist.
    ///
    /// `qp_run`'s text (`rust/CONTRACTS.md` §2.3).
    #[error("the EZFIO directory does not exist: {}", path.display())]
    EzfioMissing {
        /// Directory the caller named.
        path: PathBuf,
    },

    /// The directory exists but is not an EZFIO database (no `.version`).
    #[error("{} is not an EZFIO directory (no .version file)", path.display())]
    NotEzfio {
        /// Directory the caller named.
        path: PathBuf,
    },

    /// The name is not in `data/executables`.
    ///
    /// `qp_run` prints the same sentence and, before failing, the list of
    /// programs it does know. `choices` holds close matches when there are
    /// any, the full visible list otherwise.
    #[error(
        "program not found in data/executables: {program}\nPossible choices: {}",
        choices.join(", ")
    )]
    ProgramUnknown {
        /// Name the caller asked for.
        program: String,
        /// Programs to suggest, sorted.
        choices: Vec<String>,
    },

    /// `qp_edit -c` rejected the input (`the input is inconsistent`).
    #[error("the input is inconsistent (qp_edit -c failed)")]
    InputInconsistent {
        /// EZFIO directory the check ran on.
        ezfio: PathBuf,
    },

    /// A program ran and exited non-zero (`qp_run`'s `Program exited with
    /// code %d.`).
    #[error("Program exited with code {code}.")]
    ProgramFailed {
        /// Program that ran.
        program: String,
        /// Exit status of the child.
        code: i32,
    },

    /// A path argument resolves outside the `--root` directory.
    #[error(
        "{} is outside the --root directory {}",
        path.display(),
        root.display()
    )]
    OutsideRoot {
        /// Path the caller named, after `realpath`.
        path: PathBuf,
        /// The `--root` directory, after `realpath`.
        root: PathBuf,
    },

    /// A file the caller named does not exist.
    #[error("{what} does not exist: {}", path.display())]
    Missing {
        /// What the caller wanted (e.g. `result document`).
        what: &'static str,
        /// Path the caller named.
        path: PathBuf,
    },

    /// The EZFIO has no valid `json/NNNNN.json` document.
    ///
    /// One of the ~90 programs that never call `json_init` writes no record;
    /// an empty success would be a lie (`ai/mcp.md` §1).
    #[error(
        "no JSON record: {} has no valid json/NNNNN.json document with schema \"qp3/1\"",
        ezfio.display()
    )]
    NoJsonRecord {
        /// EZFIO directory that was read.
        ezfio: PathBuf,
    },

    /// A write names an attribute the registry does not declare.
    ///
    /// `suggestion` is either the `Possible keys:` line built from the close
    /// matches of [`crate::env::close_matches`], or the one sentence that
    /// names the escape hatch (`--allow-plugin-keys`), so the caller always
    /// learns what to do next.
    #[error("unknown EZFIO key {key}\n{suggestion}")]
    UnknownKey {
        /// The `group/name` the caller sent.
        key: String,
        /// What to suggest instead: close matches, or the escape hatch.
        suggestion: String,
    },

    /// A posted value does not fit the declared type, length or shape.
    #[error("{key}: {detail}")]
    InvalidValue {
        /// The `group/name` being written.
        key: String,
        /// What is wrong with the posted value.
        detail: String,
    },

    /// One element of a batch failed after the write started.
    ///
    /// The batch is all-or-nothing: the backup is restored before this error
    /// is returned, and `key` names the element that failed, because a
    /// half-applied batch with no culprit is the worst answer a write tool can
    /// give.
    #[error(
        "cannot write {key}: {detail}\nthe previous state {}",
        if *restored { "was restored" } else { "could NOT be restored" }
    )]
    WriteFailed {
        /// The `group/name` whose write failed.
        key: String,
        /// What the write path reported.
        detail: String,
        /// Whether the backup was put back.
        restored: bool,
    },

    /// `qp_create` was asked to build an EZFIO directory that already exists.
    #[error("the EZFIO directory already exists: {}", path.display())]
    EzfioExists {
        /// Directory the caller named.
        path: PathBuf,
    },

    /// A write was refused because a run is live on the EZFIO.
    ///
    /// Changing inputs under a running program is how a run reads half a
    /// value; the write tools wait for the run to end.
    #[error(
        "a run is live on {}: inputs cannot be changed while a program reads them (qp_cancel first)",
        ezfio.display()
    )]
    RunLive {
        /// EZFIO directory that has a live run.
        ezfio: PathBuf,
    },

    /// Another writer or run holds the transaction lock.
    #[error("another MCP writer or run holds the transaction lock on {}", ezfio.display())]
    TransactionBusy {
        /// EZFIO directory whose transaction is busy.
        ezfio: PathBuf,
    },

    /// A second `qp_run` on the same EZFIO (`ai/mcp.md` D4).
    #[error(
        "a run is already live on this EZFIO: job {job} (pid {pid}); one run per EZFIO"
    )]
    RunAlreadyLive {
        /// Identifier of the live job.
        job: String,
        /// Process id recorded for it.
        pid: u32,
    },

    /// A program of `data/executables` has no binary in the tree.
    ///
    /// Distinct from [`Error::ProgramUnknown`]: the name is right and the
    /// build is incomplete, which is a different fix.
    #[error(
        "program {program} is listed in data/executables but its binary does not exist: {}",
        path.display()
    )]
    ProgramBinaryMissing {
        /// Program name from the table.
        program: String,
        /// Path the table declares.
        path: PathBuf,
    },

    /// A tool of the tree (`qp_edit`, `qp_set_mo_class`, `qp_create_ezfio`)
    /// is not built.
    #[error(
        "the tree tool {tool} is missing (looked in {}); build it with the Rust tool target",
        tried.iter().map(|path| path.display().to_string()).collect::<Vec<_>>().join(", ")
    )]
    ToolMissing {
        /// Base name of the tool.
        tool: &'static str,
        /// Paths that were probed.
        tried: Vec<PathBuf>,
    },

    /// `qp_status` or `qp_cancel` was called on an EZFIO with no run record.
    #[error("no run is recorded for {}: start one with qp_run", ezfio.display())]
    NoRun {
        /// EZFIO directory that was read.
        ezfio: PathBuf,
    },

    /// A JSON document declares another schema.
    #[error("unsupported schema: {found}; this server reads \"qp3/1\" only")]
    UnsupportedSchema {
        /// The `schema` field as found, quoted for empty and missing values.
        found: String,
    },

    /// A rendered script's recorded hash does not match its body.
    ///
    /// The header of `ai/mcp.md` §8 makes the script the provenance record;
    /// a body that no longer hashes to the recorded value was edited after
    /// rendering, and its results cannot be tied back to it.
    #[error("script hash mismatch: header records {recorded}, the body hashes to {computed}")]
    ScriptHash {
        /// Value of the `# script-sha256:` line.
        recorded: String,
        /// SHA-256 of the body, recomputed.
        computed: String,
    },

    /// A gated tool was called without its flag.
    #[error("tool {tool} is gated: pass {flag}")]
    GateClosed {
        /// Tool name.
        tool: String,
        /// Flag that unlocks it.
        flag: &'static str,
    },

    /// The tool exists in the surface but not in this build.
    #[error("tool {tool} is not available in this build (ai/mcp.md §4)")]
    NotAvailable {
        /// Tool name.
        tool: String,
    },

    /// A local run was refused on a Slurm login node (decision D8).
    ///
    /// `squeue` on `PATH` with `SLURM_JOB_ID` unset is what a login node looks
    /// like, and a program started there competes with every job of the
    /// cluster. Its own code, because the fix is neither a missing binary nor
    /// a bad input: it is to submit the Slurm plan, or to say that this really
    /// is where the run belongs.
    #[error(
        "refusing to run {program} here: squeue is on PATH and SLURM_JOB_ID is unset, so this looks like a Slurm login node (submit qp_plan_slurm, or pass --allow-login-node / set QP_MCP_ALLOW_LOGIN=1)"
    )]
    LoginNode {
        /// Program the caller asked to run.
        program: String,
    },

    /// The HTTP listener was asked for an address the server refuses.
    ///
    /// The streamable-HTTP transport is opt-in and local (decision D6): a
    /// non-loopback bind would expose the tool surface to the network, and a
    /// loopback bind without a token would expose it to every local process.
    #[error("refusing to serve HTTP on {address}: {reason}")]
    BindRefused {
        /// Address the caller asked for.
        address: String,
        /// Why it is refused.
        reason: &'static str,
    },

    /// A shipped helper (a Python script of the tree) failed.
    #[error("{tool} failed ({status}): {stderr}")]
    HelperFailed {
        /// Helper that was run.
        tool: &'static str,
        /// Exit status, or `no status` when it was signalled.
        status: String,
        /// Last lines of its standard error.
        stderr: String,
    },

    /// The audit log could not be appended to.
    #[error("cannot write the audit log {path}: {source}")]
    Audit {
        /// Audit file.
        path: PathBuf,
        /// Why the write failed.
        #[source]
        source: io::Error,
    },

    /// The protocol transport failed (startup, handshake or session).
    #[error("{0}")]
    Transport(String),

    /// The call's arguments are malformed.
    #[error("{0}")]
    BadRequest(String),

    /// A filesystem operation failed.
    #[error("{}: {source}", path.display())]
    Io {
        /// File or directory the operation was attempted on.
        path: PathBuf,
        /// Underlying OS error.
        #[source]
        source: io::Error,
    },

    /// The shared CLI layer failed (root, program table, git stamp).
    #[error("{0}")]
    Cli(#[from] qp_cli::Error),

    /// An EZFIO read failed.
    #[error("{0}")]
    EzFio(#[from] qp_ezfio::Error),

    /// A JSON document does not parse.
    #[error("invalid JSON: {0}")]
    Json(#[from] serde_json::Error),
}

impl Error {
    /// Stable machine-readable code, one per variant.
    #[must_use]
    pub fn code(&self) -> &'static str {
        match self {
            Self::Root => "qp_root_unset",
            Self::Executables { .. } => "executables_unreadable",
            Self::EzfioMissing { .. } => "ezfio_missing",
            Self::NotEzfio { .. } => "ezfio_invalid",
            Self::ProgramUnknown { .. } => "program_unknown",
            Self::InputInconsistent { .. } => "input_inconsistent",
            Self::ProgramFailed { .. } => "program_failed",
            Self::OutsideRoot { .. } => "path_outside_root",
            Self::Missing { .. } => "missing_path",
            Self::NoJsonRecord { .. } => "no_json_record",
            Self::UnknownKey { .. } => "unknown_key",
            Self::InvalidValue { .. } => "invalid_value",
            Self::WriteFailed { .. } => "write_failed",
            Self::EzfioExists { .. } => "ezfio_exists",
            Self::RunLive { .. } => "run_live",
            Self::TransactionBusy { .. } => "transaction_busy",
            Self::RunAlreadyLive { .. } => "run_already_live",
            Self::ProgramBinaryMissing { .. } => "program_binary_missing",
            Self::ToolMissing { .. } => "tool_missing",
            Self::NoRun { .. } => "no_run",
            Self::UnsupportedSchema { .. } => "unsupported_schema",
            Self::ScriptHash { .. } => "script_hash_mismatch",
            Self::GateClosed { .. } => "gate_closed",
            Self::NotAvailable { .. } => "not_available",
            Self::LoginNode { .. } => "login_node",
            Self::BindRefused { .. } => "bind_refused",
            Self::HelperFailed { .. } => "helper_failed",
            Self::Audit { .. } => "audit_failed",
            Self::Transport(_) => "transport_error",
            Self::BadRequest(_) => "bad_request",
            Self::Io { .. } => "io_error",
            Self::Cli(_) => "qp_cli_error",
            Self::EzFio(_) => "ezfio_error",
            Self::Json(_) => "json_error",
        }
    }

    /// The `qp_edit -c` failure of `rust/CONTRACTS.md` §2.3.
    #[must_use]
    pub fn input_inconsistent(ezfio: impl Into<PathBuf>) -> Self {
        Self::InputInconsistent {
            ezfio: ezfio.into(),
        }
    }

    /// The non-zero job exit of `qp_run` (`Program exited with code %d.`).
    #[must_use]
    pub fn program_failed(program: impl Into<String>, code: i32) -> Self {
        Self::ProgramFailed {
            program: program.into(),
            code,
        }
    }

    /// A malformed-argument error.
    #[must_use]
    pub fn bad_request(message: impl Into<String>) -> Self {
        Self::BadRequest(message.into())
    }

    /// The unknown-key refusal of the write tools.
    #[must_use]
    pub fn unknown_key(key: impl Into<String>, suggestion: impl Into<String>) -> Self {
        Self::UnknownKey {
            key: key.into(),
            suggestion: suggestion.into(),
        }
    }

    /// The invalid-value refusal of the write tools.
    #[must_use]
    pub fn invalid_value(key: impl Into<String>, detail: impl Into<String>) -> Self {
        Self::InvalidValue {
            key: key.into(),
            detail: detail.into(),
        }
    }

    /// Whether this failure refused the call before changing anything.
    ///
    /// The audit log records a refusal as `refused` and everything else as
    /// `failed`, which is the distinction a reviewer reads a trace for.
    #[must_use]
    pub fn is_refusal(&self) -> bool {
        matches!(
            self,
            Self::BadRequest(_)
                | Self::GateClosed { .. }
                | Self::NotAvailable { .. }
                | Self::LoginNode { .. }
                | Self::BindRefused { .. }
                | Self::UnknownKey { .. }
                | Self::InvalidValue { .. }
                | Self::EzfioExists { .. }
                | Self::RunLive { .. }
                | Self::TransactionBusy { .. }
                | Self::RunAlreadyLive { .. }
                | Self::NoRun { .. }
                | Self::ProgramUnknown { .. }
                | Self::ProgramBinaryMissing { .. }
                | Self::ToolMissing { .. }
                | Self::Missing { .. }
                | Self::EzfioMissing { .. }
                | Self::NotEzfio { .. }
                | Self::OutsideRoot { .. }
                | Self::UnsupportedSchema { .. }
                | Self::ScriptHash { .. }
                | Self::NoJsonRecord { .. }
                | Self::InputInconsistent { .. }
        )
    }

    /// Wrap an I/O error with the path it happened on.
    #[must_use]
    pub fn io(path: impl Into<PathBuf>, source: io::Error) -> Self {
        Self::Io {
            path: path.into(),
            source,
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// The EZFIO-missing text is `qp_run`'s, verbatim.
    #[test]
    fn ezfio_missing_text() {
        let error = Error::EzfioMissing {
            path: PathBuf::from("/tmp/nope.ezfio"),
        };
        assert_eq!(
            error.to_string(),
            "the EZFIO directory does not exist: /tmp/nope.ezfio"
        );
        assert_eq!(error.code(), "ezfio_missing");
    }

    /// An unknown program prints the failure line and the choices list, which
    /// is what `qp_run` prints before dying.
    #[test]
    fn program_unknown_text() {
        let error = Error::ProgramUnknown {
            program: "scff".to_string(),
            choices: vec!["ks_scf".to_string(), "scf".to_string()],
        };
        assert_eq!(
            error.to_string(),
            "program not found in data/executables: scff\nPossible choices: ks_scf, scf"
        );
        assert_eq!(error.code(), "program_unknown");
    }

    /// The two other reference texts of `rust/CONTRACTS.md` §2.3.
    #[test]
    fn contract_texts() {
        assert_eq!(
            Error::input_inconsistent("/tmp/h2.ezfio").to_string(),
            "the input is inconsistent (qp_edit -c failed)"
        );
        assert_eq!(
            Error::program_failed("fci", 139).to_string(),
            "Program exited with code 139."
        );
    }

    /// The write refusals name the key, what is wrong, and — for a failure
    /// after the write started — whether the state came back.
    #[test]
    fn write_refusal_texts() {
        let error = Error::unknown_key("nope/key", "Possible keys: electrons/elec_alpha_num");
        assert_eq!(
            error.to_string(),
            "unknown EZFIO key nope/key\nPossible keys: electrons/elec_alpha_num"
        );
        assert_eq!(error.code(), "unknown_key");

        let error = Error::invalid_value("mo_num", "expected an integer, found a string");
        assert_eq!(error.to_string(), "mo_num: expected an integer, found a string");

        let restored = Error::WriteFailed {
            key: "mo_basis/mo_num".to_string(),
            detail: "disk full".to_string(),
            restored: true,
        };
        assert!(restored.to_string().ends_with("was restored"));
        let lost = Error::WriteFailed {
            key: "mo_basis/mo_num".to_string(),
            detail: "disk full".to_string(),
            restored: false,
        };
        assert!(lost.to_string().ends_with("could NOT be restored"));

        assert!(Error::invalid_value("k", "d").is_refusal());
        assert!(!Error::program_failed("fci", 1).is_refusal());
    }

    /// A missing record names the schema it looked for, never an empty
    /// success.
    #[test]
    fn no_json_record_is_explicit() {
        let error = Error::NoJsonRecord {
            ezfio: PathBuf::from("/tmp/h2.ezfio"),
        };
        let text = error.to_string();
        assert!(text.contains("no JSON record"), "text = {text}");
        assert!(text.contains("qp3/1"), "text = {text}");
        assert_eq!(error.code(), "no_json_record");
    }

    /// Every variant has its own code: a duplicated code would make two
    /// failure modes indistinguishable to a client.
    #[test]
    fn codes_are_unique() {
        let samples = [
            Error::Root,
            Error::EzfioMissing {
                path: PathBuf::from("/x"),
            },
            Error::NotEzfio {
                path: PathBuf::from("/x"),
            },
            Error::ProgramUnknown {
                program: "x".to_string(),
                choices: Vec::new(),
            },
            Error::input_inconsistent("/x"),
            Error::program_failed("x", 1),
            Error::OutsideRoot {
                path: PathBuf::from("/x"),
                root: PathBuf::from("/r"),
            },
            Error::Missing {
                what: "file",
                path: PathBuf::from("/x"),
            },
            Error::NoJsonRecord {
                ezfio: PathBuf::from("/x"),
            },
            Error::UnsupportedSchema {
                found: "\"qp2/0\"".to_string(),
            },
            Error::GateClosed {
                tool: "qp_set".to_string(),
                flag: "--allow-write",
            },
            Error::NotAvailable {
                tool: "qp_set".to_string(),
            },
            Error::LoginNode {
                program: "fci".to_string(),
            },
            Error::BindRefused {
                address: "0.0.0.0:8765".to_string(),
                reason: "not a loopback address",
            },
            Error::unknown_key("nope/key", "Possible keys: electron/elec_alpha_num"),
            Error::invalid_value("mo_num", "expected an integer"),
            Error::WriteFailed {
                key: "mo_num".to_string(),
                detail: "boom".to_string(),
                restored: true,
            },
            Error::EzfioExists {
                path: PathBuf::from("/x"),
            },
            Error::RunLive {
                ezfio: PathBuf::from("/x"),
            },
            Error::RunAlreadyLive {
                job: "j".to_string(),
                pid: 7,
            },
            Error::ProgramBinaryMissing {
                program: "scf".to_string(),
                path: PathBuf::from("/x"),
            },
            Error::ToolMissing {
                tool: "qp_edit",
                tried: vec![PathBuf::from("/x")],
            },
            Error::NoRun {
                ezfio: PathBuf::from("/x"),
            },
            Error::bad_request("x"),
        ];
        let mut codes: Vec<&str> = samples.iter().map(Error::code).collect();
        codes.sort_unstable();
        let count = codes.len();
        codes.dedup();
        assert_eq!(codes.len(), count);
    }
}
