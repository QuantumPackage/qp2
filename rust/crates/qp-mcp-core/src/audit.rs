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
}
