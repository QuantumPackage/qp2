//! The two `unsafe` libc blocks `qp_run` needs and `std` cannot provide.
//!
//! PI decision (wave 3, 2026-11-05): these calls are allowed **here and
//! nowhere else** in the workspace, each in its own `// SAFETY:`-documented
//! block:
//!
//! | function | reference site | why `std` cannot do it |
//! |---|---|---|
//! | [`local_time`] | `Unix.localtime` (`qp_run.ml:102`) | `std` has no local-time conversion (`chrono` is not a dependency) |
//! | [`install_sigusr1`] | `Sys.set_signal Sys.sigusr1` (`qp_run.ml:88`) | `std` has no signal API |
//! | [`send_signal`] | — (MCP job supervisor) | `std` can only send `SIGKILL`, through [`std::process::Child::kill`], and only with a `Child` in hand; the supervisor has a pid and needs `TERM` first |
//!
//! # Signal safety
//!
//! The SIGUSR1 handler runs on an arbitrary thread, so it only stores `true`
//! in a [`std::sync::atomic::AtomicBool`] (async-signal-safe). The reference
//! runs `Sys.command ("qp_stop "^ezfio)` *inside* its handler; here the
//! caller polls [`take_sigusr1`] and runs the command from a normal
//! thread, because `system(3)` is not async-signal-safe (see
//! [`crate::signal`]).

use std::fmt;
use std::fs::File;
use std::io;
use std::os::fd::AsRawFd;
use std::sync::atomic::{AtomicBool, Ordering};

/// A failed OS call (`Unix.Unix_error` in the reference).
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Error {
    /// Name of the C function that failed.
    call: &'static str,
    /// `errno` description, or a short explanation when `errno` is unset.
    detail: String,
}

impl Error {
    /// Build an error from a call name and a description.
    fn new(call: &'static str, detail: impl fmt::Display) -> Self {
        Self {
            call,
            detail: detail.to_string(),
        }
    }

    /// The C function that failed.
    #[must_use]
    pub fn call(&self) -> &'static str {
        self.call
    }
}

impl fmt::Display for Error {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(f, "Unix_error({}, {:?})", self.call, self.detail)
    }
}

impl std::error::Error for Error {}

/// An OS advisory lock owning a stable lock file.
///
/// The file is never unlinked by this type: closing the descriptor releases
/// the lock, while the pathname remains available to the next acquirer.
#[derive(Debug)]
pub struct FileLock {
    file: File,
}

impl FileLock {
    /// Take an exclusive lock, optionally without blocking.
    pub fn acquire(file: File, nonblocking: bool) -> io::Result<Self> {
        let operation = libc::LOCK_EX | if nonblocking { libc::LOCK_NB } else { 0 };
        // SAFETY: `file` owns a live descriptor for the whole call and the
        // lock is released by `Drop` or by closing that descriptor.
        let result = unsafe { libc::flock(file.as_raw_fd(), operation) };
        if result != 0 {
            return Err(io::Error::last_os_error());
        }
        Ok(Self { file })
    }

    /// The locked file, for writing holder metadata without replacing it.
    pub fn file_mut(&mut self) -> &mut File {
        &mut self.file
    }
}

impl Drop for FileLock {
    fn drop(&mut self) {
        // SAFETY: the descriptor is still owned by `self`; unlock errors are
        // intentionally ignored because closing it also releases the lock.
        let _ = unsafe { libc::flock(self.file.as_raw_fd(), libc::LOCK_UN) };
    }
}

/// Broken-down local time (`Unix.tm`), with the fields `qp_run` prints.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct Tm {
    /// Calendar year, e.g. `2026` (`Unix.tm_year + 1900`).
    pub year: i32,
    /// Month, `1..=12` (`Unix.tm_mon + 1`).
    pub mon: u32,
    /// Day of the month, `1..=31`.
    pub mday: u32,
    /// Hour, `0..=23`, **without** the daylight-saving adjustment.
    pub hour: u32,
    /// Minute, `0..=59`.
    pub min: u32,
    /// Second, `0..=59`.
    pub sec: u32,
    /// Whether daylight saving time is in effect.
    pub isdst: bool,
}

/// Local time for `epoch_secs` (`Unix.localtime`).
///
/// # Errors
///
/// [`Error`] when `localtime_r` returns a null pointer (an out-of-range
/// epoch).
pub fn local_time(epoch_secs: i64) -> Result<Tm, Error> {
    let time = epoch_secs as libc::time_t;
    // SAFETY: `time` and `broken` are owned locals. `localtime_r` is the
    // reentrant form: it only writes through `&mut broken` and reads `&time`,
    // both valid for the call. A null return means it did not write, and we
    // discard `broken` in that case.
    let broken = unsafe {
        let mut broken: libc::tm = std::mem::zeroed();
        if libc::localtime_r(&time, &mut broken).is_null() {
            return Err(Error::new("localtime_r", "out of range"));
        }
        broken
    };
    Ok(Tm {
        year: broken.tm_year + 1900,
        mon: (broken.tm_mon + 1).try_into().unwrap_or(0),
        mday: broken.tm_mday.try_into().unwrap_or(0),
        hour: broken.tm_hour.try_into().unwrap_or(0),
        min: broken.tm_min.try_into().unwrap_or(0),
        sec: broken.tm_sec.try_into().unwrap_or(0),
        isdst: broken.tm_isdst > 0,
    })
}

/// Set by the SIGUSR1 handler; see [`install_sigusr1`].
static SIGUSR1_RECEIVED: AtomicBool = AtomicBool::new(false);

/// The SIGUSR1 handler body: one relaxed store, nothing else.
extern "C" fn handle_sigusr1(_signal: libc::c_int) {
    SIGUSR1_RECEIVED.store(true, Ordering::Relaxed);
}

/// Install [`handle_sigusr1`] for SIGUSR1 (`Sys.set_signal Sys.sigusr1`).
///
/// Calling this twice replaces the handler; the flag is not cleared.
///
/// # Errors
///
/// [`Error`] when `sigaction` fails.
pub fn install_sigusr1() -> Result<(), Error> {
    // SAFETY: `action` is an owned local, zeroed first because `sigaction` is
    // a struct with padding and platform-specific trailing fields. The handler
    // is an `extern "C" fn(c_int)` matching `sighandler_t`, `sa_mask` is
    // initialised by `sigemptyset` on the same object, and `SA_RESTART` keeps
    // a pending blocking call (e.g. `waitpid`) from failing with EINTR. The old
    // action is not needed, hence the null third argument.
    unsafe {
        let mut action: libc::sigaction = std::mem::zeroed();
        action.sa_sigaction = handle_sigusr1 as libc::sighandler_t;
        libc::sigemptyset(&mut action.sa_mask);
        action.sa_flags = libc::SA_RESTART;
        if libc::sigaction(libc::SIGUSR1, &action, std::ptr::null_mut()) != 0 {
            return Err(Error::new("sigaction", last_os_error()));
        }
    }
    Ok(())
}

/// Consume the SIGUSR1 flag: `true` if a signal was received since the last
/// call, and the flag is reset in the same atomic step.
///
/// This is the only thing the handler touches, so it is safe to call from any
/// thread at any time. Consuming (rather than reading then clearing) means a
/// signal that arrives between the two calls is not lost.
#[must_use]
pub fn take_sigusr1() -> bool {
    SIGUSR1_RECEIVED.swap(false, Ordering::Relaxed)
}

/// A signal a supervisor can send to another process.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Signal {
    /// `SIGTERM`: the polite stop, which a program may handle.
    Term,
    /// `SIGKILL`: the stop the kernel enforces.
    Kill,
}

impl Signal {
    /// The libc number of the signal.
    fn number(self) -> libc::c_int {
        match self {
            Self::Term => libc::SIGTERM,
            Self::Kill => libc::SIGKILL,
        }
    }
}

/// Send `signal` to `pid` (`kill(2)`).
///
/// A process that is already gone (`ESRCH`) is not an error: for a supervisor
/// the goal is that the process stops, and it did. Any other failure
/// (`EPERM` for another user's process) is reported.
///
/// `pid` **must be a real process id**. `kill` gives `0`, `-1` and any
/// negative argument a totally different meaning — the caller's process
/// group, or every process of the user — so anything that does not fit a
/// positive `pid_t` is refused here rather than translated. That is not
/// defensive noise: a truncated `u32` becomes `-1`, and `kill(-1, SIGKILL)`
/// kills the session that started the supervisor.
///
/// # Errors
///
/// [`Error`] when `pid` is not a positive `pid_t`, or when `kill` fails for a
/// reason other than `ESRCH`.
pub fn send_signal(pid: u32, signal: Signal) -> Result<(), Error> {
    let target = libc::pid_t::try_from(pid)
        .ok()
        .filter(|target| *target > 0)
        .ok_or_else(|| {
            Error::new(
                "kill",
                format!("refusing to signal pid {pid}: not a positive process id"),
            )
        })?;
    // SAFETY: `kill` takes a pid and a signal number and has no other
    // precondition; it cannot touch our memory. `target` is a positive
    // `pid_t`, so it names one process and never a process group. The pid
    // comes from a `std::process::Child` this process spawned, and the caller
    // checked the process start time, so the call cannot reach a recycled pid.
    let status = unsafe { libc::kill(target, signal.number()) };
    if status == 0 {
        return Ok(());
    }
    let error = std::io::Error::last_os_error();
    if error.raw_os_error() == Some(libc::ESRCH) {
        return Ok(());
    }
    Err(Error::new("kill", error))
}

/// The current `errno` as its description.
fn last_os_error() -> std::io::Error {
    std::io::Error::last_os_error()
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Oracle: 2025-11-05T00:00:00Z is 1_762_300_800. The day/month/year are
    /// checked against the BSD/GNU `date` command, which reads the same
    /// time-zone database through a different code path.
    #[test]
    fn local_time_matches_the_system_clock() {
        let tm = local_time(1_762_300_800).expect("localtime_r");
        assert_eq!(tm.year, 2025);
        assert_eq!(tm.mon, 11);
        let formatted = format!("{:02}/{:02}/{:4}", tm.mday, tm.mon, tm.year);
        let mut date = std::process::Command::new("date");
        if cfg!(target_os = "macos") {
            date.args(["-r", "1762300800"]);
        } else {
            date.args(["-d", "@1762300800"]);
        }
        let expected = date.arg("+%d/%m/%Y").output().expect("date");
        assert_eq!(
            formatted,
            String::from_utf8_lossy(&expected.stdout).trim(),
            "date stderr = {}",
            String::from_utf8_lossy(&expected.stderr)
        );
    }

    /// Installing the handler and receiving the signal sets the flag;
    /// consuming it resets the flag. The process is not killed, which is the
    /// point of installing the handler.
    ///
    /// The signal is sent by `kill(1)` rather than by an `unsafe` `raise`, so
    /// this module stays inside the approved libc areas.
    #[test]
    fn sigusr1_sets_the_flag() {
        install_sigusr1().expect("sigaction");
        assert!(!take_sigusr1(), "the flag starts clear");
        let status = std::process::Command::new("kill")
            .args(["-USR1", &std::process::id().to_string()])
            .status()
            .expect("run kill(1)");
        assert!(status.success(), "kill -USR1 failed");
        // Delivery is asynchronous: the flag is set by whichever thread runs
        // the handler, so poll instead of reading once.
        let mut received = false;
        for _ in 0..200 {
            if take_sigusr1() {
                received = true;
                break;
            }
            std::thread::sleep(std::time::Duration::from_millis(10));
        }
        assert!(received, "the SIGUSR1 handler did not set the flag");
        assert!(!take_sigusr1(), "consuming clears the flag");
    }

    /// `TERM` stops a child this process started, and a pid that is gone is
    /// not an error.
    #[test]
    fn send_signal_reaches_the_child() {
        let mut child = std::process::Command::new("sleep")
            .arg("30")
            .spawn()
            .expect("spawn sleep");
        send_signal(child.id(), Signal::Term).expect("TERM");
        let status = child.wait().expect("wait");
        assert!(!status.success(), "the sleep was terminated");

        // `kill(2)` on a pid nobody owns is ESRCH, which the supervisor reads
        // as "already gone". The id is valid and unallocated; `i32::MAX` is
        // not, and is refused by the guard below.
        send_signal(i32::MAX as u32 - 1, Signal::Kill).expect("gone");
    }

    /// The three arguments `kill` reads as "a group, or everybody" are
    /// refused instead of translated: `u32::MAX` truncates to `-1`, and
    /// `kill(-1, SIGKILL)` would kill the whole session.
    #[test]
    fn group_signals_are_refused() {
        for pid in [0, u32::MAX, i32::MAX as u32 + 1] {
            let error = send_signal(pid, Signal::Kill).expect_err("refused");
            assert!(error.to_string().contains("refusing to signal pid"));
        }
    }
}
