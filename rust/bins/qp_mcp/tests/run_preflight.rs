//! The run gate as a client sees it: separate processes, real exit codes.
//!
//! These tests drive the `qp_mcp` binary the way a harness or a shell does.
//! The tree is a temporary one with stub programs, because the Fortran tree is
//! not built here: the point is the CLI contract (codes on stderr, exit
//! status, no hang) and the fact that a job started by one process is found by
//! the next one.
//!
//! The tree is passed through `QP_ROOT`, which is what `qp_mcp` discovers, so
//! no flag is needed that a real user would not pass.

use std::fs;
use std::os::unix::fs::PermissionsExt;
use std::path::{Path, PathBuf};
use std::process::{Command, Output};
use std::time::{Duration, Instant};

/// A temporary tree with a program table, a stub program and a stub
/// `qp_edit`.
fn tree() -> (tempfile::TempDir, PathBuf) {
    let dir = tempfile::tempdir().expect("tempdir");
    let root = dir.path().join("qp3");
    fs::create_dir_all(root.join("data")).expect("data");
    fs::create_dir_all(root.join("src/stubs")).expect("stubs");
    fs::write(
        root.join("data/executables"),
        "stub $QP_ROOT/src/stubs/stub\ngone $QP_ROOT/src/stubs/gone\n",
    )
    .expect("table");

    // The stub records its environment and waits for a stop marker.
    let stub = root.join("src/stubs/stub");
    fs::write(
        &stub,
        "#!/bin/sh\n\
         i=0\n\
         while [ \"$i\" -lt 400 ]; do\n\
           [ -f \"$EZFIO_FILE/work/qpkill\" ] && exit 0\n\
           sleep 0.05\n\
           i=$((i+1))\n\
         done\n\
         exit 0\n",
    )
    .expect("stub");
    fs::set_permissions(&stub, fs::Permissions::from_mode(0o755)).expect("chmod");

    let editor = root.join("rust/target/release/qp_edit");
    fs::create_dir_all(editor.parent().expect("parent")).expect("mkdir");
    fs::write(&editor, "#!/bin/sh\nexit 0\n").expect("editor");
    fs::set_permissions(&editor, fs::Permissions::from_mode(0o755)).expect("chmod");

    let ezfio = root.join("db.ezfio");
    fs::create_dir_all(&ezfio).expect("ezfio");
    fs::write(ezfio.join(".version"), "2.0.8\n").expect("version");
    (dir, root)
}

/// Run `qp_mcp` against `root` and time it.
fn qp_mcp(root: &Path, args: &[&str]) -> (Output, Duration) {
    let started = Instant::now();
    let output = Command::new(env!("CARGO_BIN_EXE_qp_mcp"))
        .env("QP_ROOT", root)
        // A long interval would hide nothing here, but be explicit: the CLI
        // reads the variable from its own environment.
        .env("QP_JSON_MIN_INTERVAL", "0")
        .args(args)
        .output()
        .expect("run qp_mcp");
    (output, started.elapsed())
}

/// Parse the JSON a subcommand prints.
fn stdout_json(output: &Output) -> serde_json::Value {
    serde_json::from_slice(&output.stdout).unwrap_or_else(|error| {
        panic!(
            "stdout is not JSON ({error}): {}",
            String::from_utf8_lossy(&output.stdout)
        )
    })
}

/// A program that is in `data/executables` but was never built fails fast,
/// with its own code — the case of every program on this machine.
#[test]
fn a_missing_binary_fails_fast_with_its_own_code() {
    let (_dir, root) = tree();
    let ezfio = root.join("db.ezfio");
    let (output, elapsed) = qp_mcp(
        &root,
        &["run", "--ezfio", ezfio.to_str().expect("path"), "--program", "gone"],
    );
    assert_eq!(output.status.code(), Some(1), "a tool failure exits 1");
    let stderr = String::from_utf8_lossy(&output.stderr);
    assert!(
        stderr.contains("qp_mcp: program_binary_missing:"),
        "stderr = {stderr}"
    );
    assert!(
        stderr.contains("listed in data/executables"),
        "stderr = {stderr}"
    );
    assert!(
        elapsed < Duration::from_secs(5),
        "it must not hang: {elapsed:?}"
    );
    assert!(
        !root.join("db.ezfio/work/qp_mcp.lock").exists(),
        "a refused launch takes no lock"
    );
}

/// A name absent from the table is a different code, with its choices.
#[test]
fn an_unknown_program_is_a_different_code() {
    let (_dir, root) = tree();
    let ezfio = root.join("db.ezfio");
    let (output, _) = qp_mcp(
        &root,
        &["run", "--ezfio", ezfio.to_str().expect("path"), "--program", "nope"],
    );
    assert_eq!(output.status.code(), Some(1));
    let stderr = String::from_utf8_lossy(&output.stderr);
    assert!(stderr.contains("qp_mcp: program_unknown:"), "stderr = {stderr}");
    assert!(stderr.contains("Possible choices:"), "stderr = {stderr}");
}

/// A job started by one process is found, polled and stopped by the next one:
/// that is what a server restart is.
#[test]
fn a_job_outlives_the_server_that_started_it() {
    let (_dir, root) = tree();
    let ezfio = root.join("db.ezfio");
    let path = ezfio.to_str().expect("path");

    let (output, _) = qp_mcp(&root, &["run", "--ezfio", path, "--program", "stub"]);
    assert_eq!(
        output.status.code(),
        Some(0),
        "stderr = {}",
        String::from_utf8_lossy(&output.stderr)
    );
    let handle = stdout_json(&output);
    assert_eq!(handle["state"], "running");
    let job = handle["job"].as_str().expect("job").to_string();
    let pid = handle["pid"].as_u64().expect("pid");

    // The server that launched it is gone; the job is not.
    let (output, _) = qp_mcp(&root, &["status", "--ezfio", path]);
    assert_eq!(
        output.status.code(),
        Some(0),
        "stderr = {}",
        String::from_utf8_lossy(&output.stderr)
    );
    let report = stdout_json(&output);
    assert_eq!(report["state"], "running", "reattached by pid and start time");
    assert_eq!(report["job"], job);
    assert_eq!(report["pid"], pid);

    // And the next process can stop it through the file protocol.
    let (output, _) = qp_mcp(&root, &["cancel", "--ezfio", path, "--grace-s", "5"]);
    assert_eq!(
        output.status.code(),
        Some(0),
        "stderr = {}",
        String::from_utf8_lossy(&output.stderr)
    );
    let cancelled = stdout_json(&output);
    assert_eq!(cancelled["cancelled"], true);
    assert_eq!(cancelled["protocol"], "qpkill");

    let (output, _) = qp_mcp(&root, &["status", "--ezfio", path]);
    let report = stdout_json(&output);
    assert_eq!(report["state"], "cancelled");
    assert_eq!(report["success"], false, "no program wrote a record");
}

/// With no run recorded, `status` says so instead of inventing a state.
#[test]
fn status_without_a_run_says_so() {
    let (_dir, root) = tree();
    let ezfio = root.join("db.ezfio");
    let (output, _) = qp_mcp(&root, &["status", "--ezfio", ezfio.to_str().expect("path")]);
    assert_eq!(output.status.code(), Some(1));
    let stderr = String::from_utf8_lossy(&output.stderr);
    assert!(stderr.contains("qp_mcp: no_run:"), "stderr = {stderr}");
}
