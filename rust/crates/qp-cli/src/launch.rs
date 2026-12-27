//! Direct argv process launch used for jobs and helper tools.
//!
//! Path data is never interpolated into a shell command. A `-p` prefix is a
//! whitespace-separated argv prefix (`gdb` keeps its historical `gdb --args`
//! meaning); the program and EZFIO path are appended as separate arguments.
//! This is intentionally different from the old OCaml `Sys.command` interface
//! and is recorded in `rust/DEVIATIONS.md`.

use std::ffi::OsString;
use std::io;
use std::process::{Child, Command, ExitStatus};
use std::time::Duration;

use crate::Result;

/// Exit status reported for a child that was killed by a signal.
pub const SIGNALED_EXIT_CODE: i32 = 255;

/// The environment `qp_run` adds to a job, on top of the inherited one.
pub const JOB_ENV: [(&str, &str); 1] = [("GFORTRAN_UNBUFFERED_PRECONNECTED", "1")];

/// Build the argv for one job. Prefixes are data too: whitespace separates
/// prefix arguments, but no prefix text is evaluated by a shell.
#[must_use]
pub fn job_argv(prefix: Option<&str>, program: &str, ezfio: &str) -> Vec<OsString> {
    let mut argv = Vec::new();
    match prefix {
        Some("gdb") => {
            argv.push(OsString::from("gdb"));
            argv.push(OsString::from("--args"));
        }
        Some(other) => argv.extend(other.split_whitespace().map(OsString::from)),
        None => {}
    }
    argv.push(OsString::from(program));
    argv.push(OsString::from(ezfio));
    argv
}

/// Spawn an argv directly, inheriting the standard streams.
///
/// # Errors
///
/// [`crate::Error::Io`] for an empty argv or an OS spawn failure.
pub fn spawn_argv(argv: &[OsString], env: &[(&str, &str)]) -> Result<Child> {
    let Some((program, args)) = argv.split_first() else {
        return Err(io::Error::new(io::ErrorKind::InvalidInput, "empty command").into());
    };
    let child = Command::new(program)
        .args(args)
        .envs(env.iter().copied())
        .spawn()?;
    Ok(child)
}

/// Run an argv to completion and return its exit status code.
pub fn run_argv(argv: &[OsString], env: &[(&str, &str)]) -> Result<i32> {
    let mut child = spawn_argv(argv, env)?;
    Ok(exit_code(child.wait()?))
}

/// The status mapping used by the command-line tools.
#[must_use]
pub fn exit_code(status: ExitStatus) -> i32 {
    status.code().unwrap_or(SIGNALED_EXIT_CODE)
}

/// Wait for `child`, calling `on_tick` every `interval` while it runs.
pub fn wait_with_ticks(
    child: &mut Child,
    interval: Duration,
    on_tick: &mut dyn FnMut(),
) -> Result<ExitStatus> {
    loop {
        if let Some(status) = child.try_wait()? {
            return Ok(status);
        }
        on_tick();
        std::thread::sleep(interval);
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn args(values: &[&str]) -> Vec<OsString> {
        values.iter().map(OsString::from).collect()
    }

    #[test]
    fn job_argv_prefix_and_path_boundaries() {
        assert_eq!(
            job_argv(None, "/qp/scf", "/tmp/h2"),
            args(&["/qp/scf", "/tmp/h2"])
        );
        assert_eq!(
            job_argv(Some("gdb"), "/qp/scf", "/tmp/h2"),
            args(&["gdb", "--args", "/qp/scf", "/tmp/h2"])
        );
        assert_eq!(
            job_argv(
                Some("valgrind --tool=memcheck"),
                "/qp/scf",
                "/tmp/a b;touch x"
            ),
            args(&["valgrind", "--tool=memcheck", "/qp/scf", "/tmp/a b;touch x",])
        );
    }

    #[test]
    fn exit_codes_are_propagated() {
        assert_eq!(
            run_argv(&args(&["/bin/sh", "-c", "exit 0"]), &[]).expect("exit 0"),
            0
        );
        assert_eq!(
            run_argv(&args(&["/bin/sh", "-c", "exit 3"]), &[]).expect("exit 3"),
            3
        );
        assert_eq!(
            run_argv(&args(&["/bin/sh", "-c", "kill -TERM $$"]), &[]).expect("signalled"),
            SIGNALED_EXIT_CODE
        );
    }

    #[test]
    fn missing_program_is_an_os_error() {
        assert!(run_argv(&args(&["qp_no_such_program_0a1b2c"]), &[]).is_err());
    }

    #[test]
    fn environment_pairs_are_added() {
        let dir = tempfile::tempdir().expect("tempdir");
        let out = dir.path().join("env.txt");
        let command = format!("printenv QP_CLI_TEST_MARKER > {}", out.display());
        assert_eq!(
            run_argv(
                &args(&["/bin/sh", "-c", &command]),
                &[("QP_CLI_TEST_MARKER", "tcp://1.2.3.4:5")],
            )
            .expect("run"),
            0
        );
        assert_eq!(
            std::fs::read_to_string(&out).expect("read").trim(),
            "tcp://1.2.3.4:5"
        );
        assert!(std::env::var("QP_CLI_TEST_MARKER").is_err());
    }

    #[test]
    fn wait_with_ticks_polls() {
        let mut child = spawn_argv(&args(&["sleep", "0.3"]), &[]).expect("spawn");
        let mut ticks = 0_u32;
        let status = wait_with_ticks(&mut child, Duration::from_millis(50), &mut || {
            ticks += 1;
        })
        .expect("wait");
        assert_eq!(exit_code(status), 0);
        assert!(ticks >= 1, "ticks = {ticks}");

        let mut child = spawn_argv(&args(&["true"]), &[]).expect("spawn");
        while child.try_wait().expect("try_wait").is_none() {
            std::thread::sleep(Duration::from_millis(10));
        }
        let mut again = 0_u32;
        let status = wait_with_ticks(&mut child, Duration::from_millis(50), &mut || {
            again += 1;
        })
        .expect("wait");
        assert_eq!(exit_code(status), 0);
        assert_eq!(again, 0);
    }
}
