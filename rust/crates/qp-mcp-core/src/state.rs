//! Where `qp_mcp` keeps its own files inside an EZFIO.
//!
//! Two places, both outside the attributes the QP3 programs read:
//!
//! ```text
//! <ezfio>/.qp_mcp/
//!     run.json              the last job of this EZFIO (one at a time)
//!     runs/<job>.log        the child's stdout and stderr
//!     tmp/<job>/            the private TMPDIR of that run
//!     backup/<stamp>/       the copies qp_set takes before writing
//! <ezfio>/work/qp_mcp.lock  stable flock for runs and write transactions
//! ```
//!
//! The lock sits under `work/` next to the `qpkill`/`qpstop` files of the stop
//! protocol (`ai/mcp.md` §7); everything else stays in `.qp_mcp/`, which no
//! QP3 program looks at (an EZFIO group is a subdirectory with its own
//! `.version`, and `.qp_mcp` has none).
//!
//! Nothing here creates anything: the callers create what they need, so a
//! read-only session leaves the database untouched.

use std::path::{Path, PathBuf};
use std::time::{SystemTime, UNIX_EPOCH};

use crate::error::{Error, Result};

/// Server state directory, inside the EZFIO it belongs to.
pub const STATE_DIR: &str = ".qp_mcp";

/// `<ezfio>/.qp_mcp`.
#[must_use]
pub fn state_dir(ezfio: &Path) -> PathBuf {
    ezfio.join(STATE_DIR)
}

/// `<ezfio>/.qp_mcp/run.json`, the record of the last job.
#[must_use]
pub fn run_record(ezfio: &Path) -> PathBuf {
    state_dir(ezfio).join("run.json")
}

/// `<ezfio>/.qp_mcp/runs`, the logs of the jobs.
#[must_use]
pub fn runs_dir(ezfio: &Path) -> PathBuf {
    state_dir(ezfio).join("runs")
}

/// `<ezfio>/.qp_mcp/runs/<job>.log`.
#[must_use]
pub fn log_file(ezfio: &Path, job: &str) -> PathBuf {
    runs_dir(ezfio).join(format!("{job}.log"))
}

/// `<ezfio>/.qp_mcp/tmp/<job>`, the private `TMPDIR` of one run.
#[must_use]
pub fn tmp_dir(ezfio: &Path, job: &str) -> PathBuf {
    state_dir(ezfio).join("tmp").join(job)
}

/// `<ezfio>/.qp_mcp/backup`, the parent of the write backups.
#[must_use]
pub fn backup_root(ezfio: &Path) -> PathBuf {
    state_dir(ezfio).join("backup")
}

/// A new backup directory, `<ezfio>/.qp_mcp/backup/<epoch>-<pid>[-n]`.
///
/// The suffix is bumped until the name is free, so two batches in the same
/// second (the acceptance block, a test) never share a directory and never
/// overwrite each other's copies.
///
/// # Errors
///
/// [`Error::Io`] when the directory cannot be created.
pub fn backup_dir(ezfio: &Path) -> Result<PathBuf> {
    let root = backup_root(ezfio);
    std::fs::create_dir_all(&root).map_err(|source| Error::io(&root, source))?;
    let stamp = format!("{}-{}", epoch(), std::process::id());
    for attempt in 0..1000_u32 {
        let candidate = if attempt == 0 {
            root.join(&stamp)
        } else {
            root.join(format!("{stamp}-{attempt}"))
        };
        match std::fs::create_dir(&candidate) {
            Ok(()) => return Ok(candidate),
            Err(source) if source.kind() == std::io::ErrorKind::AlreadyExists => {}
            Err(source) => return Err(Error::io(&candidate, source)),
        }
    }
    Err(Error::io(
        root,
        std::io::Error::other("no free backup directory name"),
    ))
}

/// `<ezfio>/work/qp_mcp.lock`, the one-live-run marker.
#[must_use]
pub fn lock_file(ezfio: &Path) -> PathBuf {
    ezfio.join("work").join("qp_mcp.lock")
}

/// `<ezfio>/work/qpkill` (hard) and `<ezfio>/work/qpstop` (soft).
#[must_use]
pub fn stop_files(ezfio: &Path) -> [PathBuf; 2] {
    let work = ezfio.join("work");
    [work.join("qpkill"), work.join("qpstop")]
}

/// Seconds since the Unix epoch, `0` for a clock before it.
#[must_use]
pub fn epoch() -> u64 {
    SystemTime::now()
        .duration_since(UNIX_EPOCH)
        .map_or(0, |elapsed| elapsed.as_secs())
}

#[cfg(test)]
mod tests {
    use super::*;

    /// The layout is the documented one, and two backups never collide.
    #[test]
    fn paths_and_unique_backups() {
        let ezfio = Path::new("/tmp/h2.ezfio");
        assert_eq!(run_record(ezfio), PathBuf::from("/tmp/h2.ezfio/.qp_mcp/run.json"));
        assert_eq!(log_file(ezfio, "j1"), PathBuf::from("/tmp/h2.ezfio/.qp_mcp/runs/j1.log"));
        assert_eq!(lock_file(ezfio), PathBuf::from("/tmp/h2.ezfio/work/qp_mcp.lock"));
        assert_eq!(
            stop_files(ezfio),
            [
                PathBuf::from("/tmp/h2.ezfio/work/qpkill"),
                PathBuf::from("/tmp/h2.ezfio/work/qpstop")
            ]
        );

        let dir = tempfile::tempdir().expect("tempdir");
        let first = backup_dir(dir.path()).expect("first");
        let second = backup_dir(dir.path()).expect("second");
        assert_ne!(first, second, "two backups in the same second must differ");
        assert!(first.is_dir() && second.is_dir());
    }
}
