//! The run gate: one detached job per EZFIO, its record, and its stop.
//!
//! `qp_run` never blocks (`ai/mcp.md` D4): it starts the program in its own
//! process group, records (job, EZFIO, program, argv, pid, process start
//! time, state, log, result document) in `<ezfio>/.qp_mcp/run.json`, and
//! returns a handle. `qp_status` reads that record and the JSON document the
//! program wrote; `qp_cancel` writes the `qp_stop` file protocol and only then
//! escalates to `TERM`, then `KILL`.
//!
//! # Where the truth lives
//!
//! * **The record is the registry.** There is no in-memory job table, so a
//!   restarted server reattaches to a live job by reading the file and asking
//!   the kernel whether the recorded pid is still that process — the start
//!   time defeats pid reuse. A record whose process is gone is reported as
//!   lost, and the server never kills a process it cannot identify.
//! * **The lock is `<ezfio>/work/qp_mcp.lock`,** created with `O_EXCL` around
//!   the launch and left in place while the job runs, so a second `qp_run`
//!   finds it. A lock whose recorded process is gone is stale and is removed;
//!   a crash therefore costs nothing but a stale file.
//! * **The JSON record is the success criterion** (`src/json/README.rst`): a
//!   valid `json/NNNNN.json` that was not there when the run started. The exit
//!   code is bookkeeping, and about 90 of the 103 programs write no record at
//!   all.
//!
//! # The child
//!
//! Started with an argv array (`data/executables` supplies the binary), no
//! shell, its own process group, `EZFIO_FILE` pointing at the database and a
//! private `TMPDIR`. That last pair is not cosmetic: an unset `EZFIO_FILE`
//! breaks non-interactive shells (`src/cipsi/CIPSI_OPT.md`), and
//! `src/utils/mmap.f90` falls back to `$TMPDIR/tmpfile` when it is unset,
//! which is the QP2 Cholesky collision. The run also clears the
//! `work/qpkill`/`work/qpstop` markers first: a stop request survives in the
//! database and would end the new run at its first iteration.
//!
//! # What the supervisor is not
//!
//! It is not `qp_run(1)`. The wrapper runs `qp_edit -c` and then blocks with a
//! SIGUSR1 handler; the tool runs the same `qp_edit -c` preflight, then starts
//! the program directly, which is what lets it detach. Nothing here parses
//! stdout.

use std::fs;
use std::path::Path;
use std::process::Command;
use std::time::Duration;

use serde::{Deserialize, Serialize};
use serde_json::{Value, json};

use crate::error::{Error, Result};
use crate::state;

/// The life cycle of a job.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum JobState {
    /// Launched and not seen to exit.
    Running,
    /// Exited with status 0.
    Done,
    /// Exited non-zero, or was killed.
    Failed,
    /// `qp_cancel` asked it to stop and it is gone.
    Cancelled,
    /// The process is gone and nobody observed its exit (a server restart).
    Lost,
}

impl JobState {
    /// The state as the tools report it.
    #[must_use]
    pub fn as_str(self) -> &'static str {
        match self {
            Self::Running => "running",
            Self::Done => "done",
            Self::Failed => "failed",
            Self::Cancelled => "cancelled",
            Self::Lost => "lost",
        }
    }

    /// Whether the job is over.
    #[must_use]
    pub fn is_terminal(self) -> bool {
        !matches!(self, Self::Running)
    }
}

/// The record of one job, `<ezfio>/.qp_mcp/run.json`.
///
/// Paths are stored as strings so that the file is readable with `jq` after a
/// crash, which is when it is read.
#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
pub struct Job {
    /// Identifier, `<YYYYmmdd>-<HHMMSS>-<pid>`.
    pub job: String,
    /// The database, canonical.
    pub ezfio: String,
    /// Program name from `data/executables`.
    pub program: String,
    /// The argv array the child was started with.
    pub argv: Vec<String>,
    /// Process id of the child.
    pub pid: u32,
    /// The child's start time, as `ps` reports it; empty when unreadable.
    pub start: String,
    /// Life cycle state.
    pub state: JobState,
    /// Exit status, once something observed it.
    #[serde(default)]
    pub exit: Option<i32>,
    /// Log file holding the child's stdout and stderr.
    pub log: String,
    /// The database's `json/` directory.
    pub json_dir: String,
    /// Document names present when the run started.
    pub json_before: Vec<String>,
    /// The document this run wrote, once one was seen.
    #[serde(default)]
    pub json: Option<String>,
    /// When the JSON directory was last read (epoch seconds).
    #[serde(default)]
    pub json_checked_at: u64,
    /// Launch time (epoch seconds).
    pub created: u64,
    /// Who asked for the stop, when one was asked.
    #[serde(default)]
    pub cancelled_by: Option<String>,
}

impl Job {
    /// The record as the tools report it.
    #[must_use]
    pub fn to_json(&self) -> Value {
        json!({
            "job": self.job,
            "ezfio": self.ezfio,
            "program": self.program,
            "pid": self.pid,
            "state": self.state.as_str(),
            "exit": self.exit,
            "log": self.log,
            "json": self.json,
            "created": self.created,
            "cancelled_by": self.cancelled_by,
        })
    }

    /// Whether the recorded process is still that process.
    #[must_use]
    pub fn is_alive(&self) -> bool {
        alive(self.pid, &self.start)
    }
}

/// The record of `ezfio`'s last job, if there is one.
///
/// # Errors
///
/// [`Error::Io`] when the record exists but cannot be read, [`Error::Json`]
/// when it does not parse.
pub fn read_record(ezfio: &Path) -> Result<Option<Job>> {
    let path = state::run_record(ezfio);
    match fs::read_to_string(&path) {
        Ok(text) => Ok(Some(serde_json::from_str(&text)?)),
        Err(source) if source.kind() == std::io::ErrorKind::NotFound => Ok(None),
        Err(source) => Err(Error::io(&path, source)),
    }
}

/// Write the record atomically (temporary file next to it, then `rename`).
///
/// # Errors
///
/// [`Error::Io`] when the directory or the file cannot be written,
/// [`Error::Json`] when the record cannot be serialised.
pub fn write_record(job: &Job) -> Result<()> {
    let directory = state::state_dir(Path::new(&job.ezfio));
    fs::create_dir_all(&directory).map_err(|source| Error::io(&directory, source))?;
    let path = state::run_record(Path::new(&job.ezfio));
    let temporary = path.with_extension(format!("json.tmp.{}", std::process::id()));
    let mut text = serde_json::to_string_pretty(job)?;
    text.push('\n');
    fs::write(&temporary, text).map_err(|source| Error::io(&temporary, source))?;
    fs::rename(&temporary, &path).map_err(|source| Error::io(&path, source))
}

/// The job that is live on `ezfio`, if there is one.
///
/// The write tools call this before touching an input: a program reads its
/// values over the whole run, so a write under it is a torn read.
///
/// # Errors
///
/// [`Error::Io`] or [`Error::Json`] from the record.
pub fn live_job(ezfio: &Path) -> Result<Option<Job>> {
    Ok(read_record(ezfio)?.filter(|job| {
        job.state == JobState::Running && job.is_alive()
    }))
}

/// The start time of `pid`, as `ps` reports it, `None` when it is gone.
///
/// `ps -o lstart=` is the one portable clock both platforms report for a
/// process; `LC_ALL=C` fixes the format. It is a read-only helper started with
/// an argv array, not a shell.
#[must_use]
pub fn process_start(pid: u32) -> Option<String> {
    let output = Command::new("ps")
        .args(["-o", "lstart=", "-p", &pid.to_string()])
        .env("LC_ALL", "C")
        .output()
        .ok()?;
    if !output.status.success() {
        return None;
    }
    let text = String::from_utf8_lossy(&output.stdout).trim().to_string();
    if text.is_empty() { None } else { Some(text) }
}

/// Whether `pid` is alive *and* is the process that started at `start`.
///
/// An empty `start` (the helper could not read it at launch time) degrades to
/// "a process with that pid exists", which is the most the supervisor can say.
#[must_use]
pub fn alive(pid: u32, start: &str) -> bool {
    match process_start(pid) {
        Some(current) => start.is_empty() || current == start,
        None => false,
    }
}

/// How long to keep polling for the process to appear in `ps` after a spawn.
const START_POLL: Duration = Duration::from_millis(20);

/// The start time of a freshly spawned child.
///
/// A child exists as soon as `spawn` returns, but `ps` can briefly not see it;
/// this polls for up to a second and then gives up with an empty fingerprint,
/// which [`alive`] treats as "any process with this pid".
#[must_use]
pub fn wait_for_start(pid: u32) -> String {
    for _ in 0..50 {
        if let Some(start) = process_start(pid) {
            return start;
        }
        std::thread::sleep(START_POLL);
    }
    String::new()
}

#[cfg(test)]
mod tests {
    use super::*;

    /// The current process is alive with its own start time and is not that
    /// process for any other fingerprint.
    #[test]
    fn liveness_uses_the_start_time() {
        let pid = std::process::id();
        let start = process_start(pid).expect("this process has a start time");
        assert!(alive(pid, &start));
        assert!(
            alive(pid, ""),
            "an unreadable fingerprint degrades to the pid"
        );
        assert!(
            !alive(pid, "Thu Jan  1 00:00:00 1970"),
            "a different start time is a different process"
        );
        assert!(!alive(u32::MAX, &start), "no such pid");
    }

    /// A record round-trips through the file, and a live record is what
    /// `live_job` reports.
    #[test]
    fn records_round_trip() {
        let dir = tempfile::tempdir().expect("tempdir");
        let ezfio = dir.path();
        assert!(read_record(ezfio).expect("none").is_none(), "no record yet");

        let pid = std::process::id();
        let mut job = Job {
            job: "20261211-120000-1".to_string(),
            ezfio: ezfio.display().to_string(),
            program: "scf".to_string(),
            argv: vec!["/qp3/src/hartree_fock/scf".to_string()],
            pid,
            start: process_start(pid).expect("start"),
            state: JobState::Running,
            exit: None,
            log: state::log_file(ezfio, "20261211-120000-1").display().to_string(),
            json_dir: ezfio.join("json").display().to_string(),
            json_before: Vec::new(),
            json: None,
            json_checked_at: 0,
            created: state::epoch(),
            cancelled_by: None,
        };
        write_record(&job).expect("write");
        let read = read_record(ezfio).expect("read").expect("some");
        assert_eq!(read, job);
        assert!(read.is_alive());
        assert_eq!(live_job(ezfio).expect("live").map(|j| j.job), Some(job.job.clone()));
        assert_eq!(read.to_json()["state"], "running");

        // A finished job is not live even when its pid names a live process.
        job.state = JobState::Done;
        job.exit = Some(0);
        write_record(&job).expect("write");
        assert!(live_job(ezfio).expect("done").is_none());

        // A running record whose pid is not that process is not live: the
        // server never claims a foreign process.
        job.state = JobState::Running;
        job.start = "Thu Jan  1 00:00:00 1970".to_string();
        write_record(&job).expect("write");
        assert!(live_job(ezfio).expect("stale").is_none());
    }

    /// A state serialises as the string the tools report.
    #[test]
    fn states_serialise_by_name() {
        assert_eq!(serde_json::to_string(&JobState::Lost).expect("json"), "\"lost\"");
        assert_eq!(JobState::Running.as_str(), "running");
        assert!(JobState::Done.is_terminal());
        assert!(!JobState::Running.is_terminal());
    }
}
