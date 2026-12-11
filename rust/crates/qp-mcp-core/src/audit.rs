//! Audit log of mutating calls (`--audit FILE`).
//!
//! One JSON object per line, appended in call order:
//!
//! ```text
//! {"ts":1765432100,"tool":"qp_set","outcome":"refused","params":{"ezfio":"/tmp/h2.ezfio"}}
//! ```
//!
//! `ts` is Unix epoch seconds. The log holds the parameters the caller sent
//! and the outcome (`ok`, `refused`, `failed`), never the content of an EZFIO
//! or a log file. It exists so that a human can answer "what did the model
//! change" after the fact (`AGENTS.md` §9: the human reads a trace, the tools
//! exchange JSON).
//!
//! Nothing is written unless `--audit` names a file: a read-only session
//! leaves no trace. The file is created with its parent directory, and every
//! append is a single `write` of one line, so a killed process leaves a
//! truncated last line at worst, never a mixed one.

use std::fs::OpenOptions;
use std::io::Write;
use std::path::{Path, PathBuf};
use std::time::{SystemTime, UNIX_EPOCH};

use crate::error::{Error, Result};

/// Append-only JSON-lines audit log.
#[derive(Debug)]
pub struct AuditLog {
    /// File the lines go to.
    path: PathBuf,
}

impl AuditLog {
    /// A log writing to `path` (created on the first record).
    #[must_use]
    pub fn new(path: PathBuf) -> Self {
        Self { path }
    }

    /// The file the log writes to.
    #[must_use]
    pub fn path(&self) -> &Path {
        &self.path
    }

    /// Append one record.
    ///
    /// `outcome` is a short verb (`ok`, `refused`, `failed`); `params` is the
    /// argument object the tool received.
    ///
    /// # Errors
    ///
    /// [`Error::Audit`] when the directory cannot be created or the line
    /// cannot be written.
    pub fn record(&self, tool: &str, outcome: &str, params: &serde_json::Value) -> Result<()> {
        if let Some(parent) = self.path.parent()
            && !parent.as_os_str().is_empty()
        {
            std::fs::create_dir_all(parent).map_err(|source| Error::Audit {
                path: self.path.clone(),
                source,
            })?;
        }
        let line = serde_json::json!({
            "ts": now(),
            "tool": tool,
            "outcome": outcome,
            "params": params,
        });
        let mut file = OpenOptions::new()
            .create(true)
            .append(true)
            .open(&self.path)
            .map_err(|source| Error::Audit {
                path: self.path.clone(),
                source,
            })?;
        let mut text = line.to_string();
        text.push('\n');
        file.write_all(text.as_bytes())
            .map_err(|source| Error::Audit {
                path: self.path.clone(),
                source,
            })
    }
}

/// Seconds since the Unix epoch, `0` for a clock before it.
fn now() -> u64 {
    SystemTime::now()
        .duration_since(UNIX_EPOCH)
        .map_or(0, |elapsed| elapsed.as_secs())
}

/// Append the outcome of one mutating call, then return its result.
///
/// `outcome` is derived from the result: `ok`, `refused` for a failure that
/// changed nothing ([`Error::is_refusal`]), `failed` otherwise. With no audit
/// log configured this is the identity, so a read-only session writes nothing.
///
/// A log that cannot be written is an error only when the call itself
/// succeeded: the mutation happened and no trace exists, which the operator
/// has to see. When the call already failed, its own error is the one worth
/// returning.
///
/// # Errors
///
/// [`Error::Audit`] from the append, or the call's own failure.
pub fn audit_result<T>(
    log: Option<&AuditLog>,
    tool: &str,
    params: &serde_json::Value,
    result: Result<T>,
) -> Result<T> {
    let Some(log) = log else {
        return result;
    };
    let outcome = match &result {
        Ok(_) => "ok",
        Err(error) if error.is_refusal() => "refused",
        Err(_) => "failed",
    };
    match (log.record(tool, outcome, params), result) {
        (Ok(()), result) => result,
        (Err(error), Ok(_)) => Err(error),
        (Err(_), Err(inner)) => Err(inner),
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// One call, one line, and the fields a reviewer needs are in it.
    #[test]
    fn appends_one_json_line_per_call() {
        let dir = tempfile::tempdir().expect("tempdir");
        let path = dir.path().join("logs").join("audit.jsonl");
        let log = AuditLog::new(path.clone());
        log.record("qp_set", "refused", &serde_json::json!({"ezfio": "/x"}))
            .expect("record");
        log.record("qp_set", "ok", &serde_json::json!({"ezfio": "/x"}))
            .expect("record");

        let text = std::fs::read_to_string(&path).expect("read");
        let lines: Vec<&str> = text.lines().collect();
        assert_eq!(lines.len(), 2, "text = {text}");
        let first: serde_json::Value = serde_json::from_str(lines[0]).expect("json");
        assert_eq!(first["tool"], "qp_set");
        assert_eq!(first["outcome"], "refused");
        assert_eq!(first["params"]["ezfio"], "/x");
        assert!(first["ts"].is_u64(), "first = {first}");
    }

    /// Two audits on the same file append, they never truncate.
    #[test]
    fn a_second_writer_appends() {
        let dir = tempfile::tempdir().expect("tempdir");
        let path = dir.path().join("audit.jsonl");
        AuditLog::new(path.clone())
            .record("qp_set", "ok", &serde_json::json!({}))
            .expect("record");
        AuditLog::new(path.clone())
            .record("qp_set", "ok", &serde_json::json!({}))
            .expect("record");
        assert_eq!(
            std::fs::read_to_string(&path)
                .expect("read")
                .lines()
                .count(),
            2
        );
    }

    /// `audit_result` derives the outcome, is the identity without a log, and
    /// keeps the call's own error when both fail.
    #[test]
    fn outcomes_are_derived_and_logged() {
        let dir = tempfile::tempdir().expect("tempdir");
        let path = dir.path().join("audit.jsonl");
        let log = AuditLog::new(path.clone());

        let ok: Result<u8> = Ok(1);
        assert_eq!(
            audit_result(Some(&log), "qp_set", &serde_json::json!({"k": 1}), ok).expect("ok"),
            1
        );
        let refused: Result<u8> = Err(Error::bad_request("x"));
        assert!(audit_result(Some(&log), "qp_set", &serde_json::json!({}), refused).is_err());
        let failed: Result<u8> = Err(Error::program_failed("scf", 1));
        assert!(audit_result(Some(&log), "qp_run", &serde_json::json!({}), failed).is_err());

        let text = std::fs::read_to_string(&path).expect("read");
        let outcomes: Vec<String> = text
            .lines()
            .map(|line| {
                serde_json::from_str::<serde_json::Value>(line).expect("json")["outcome"]
                    .as_str()
                    .expect("outcome")
                    .to_string()
            })
            .collect();
        assert_eq!(outcomes, ["ok", "refused", "failed"]);

        // No log: the result passes through untouched.
        let ok: Result<u8> = Ok(2);
        assert_eq!(audit_result(None, "qp_set", &serde_json::json!({}), ok).expect("ok"), 2);

        // A log that cannot be written is reported when the call succeeded...
        let blocked = dir.path().join("audit.jsonl").join("nested");
        let unwritable = AuditLog::new(blocked);
        let ok: Result<u8> = Ok(3);
        let error = audit_result(Some(&unwritable), "qp_set", &serde_json::json!({}), ok)
            .expect_err("audit");
        assert_eq!(error.code(), "audit_failed");
        // ... and ignored in favour of the call's error when that one failed.
        let inner: Result<u8> = Err(Error::bad_request("caller error"));
        let error = audit_result(Some(&unwritable), "qp_set", &serde_json::json!({}), inner)
            .expect_err("inner");
        assert_eq!(error.code(), "bad_request");
    }
}
