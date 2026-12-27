//! The run gate, end to end, with stub programs in a temporary tree.
//!
//! The Fortran tree is not built on this machine, so a real `qp_run scf` cannot
//! finish here. The supervisor resolves its child from `data/executables` and
//! its preflight tool from `Env::tool`, so a temporary tree with stub programs
//! drives the **same** code path — `spawn`, detach, record, lock, reaper,
//! file protocol — with no test-only hook anywhere: what these tests call is
//! what `tools::dispatch` calls.
//!
//! The stubs are POSIX shell scripts because that is what a program is to the
//! kernel: a file with a shebang. The supervisor still never runs a shell
//! itself; it starts the file with an argv array.
//!
//! Every call passes `allow_login_node = true`: these tests exercise the
//! supervisor, and whether the machine that runs them is a Slurm login node
//! (`run::is_login_node`, decision D8) must not change their outcome. The
//! guard itself is tested by `bins/qp_mcp/tests/policy.rs` and by the unit
//! tests of `run`.

use std::fs;
use std::os::unix::fs::PermissionsExt;
use std::path::{Path, PathBuf};
use std::process::Command;
use std::time::{Duration, Instant};

use qp_mcp_core::run::{self, Job, JobState};
use qp_mcp_core::{Env, state};
use serde_json::Value;

/// A temporary tree: a program table and a permissive `qp_edit`.
fn tree() -> (tempfile::TempDir, Env) {
    let dir = tempfile::tempdir().expect("tempdir");
    let root = dir.path().join("qp3");
    fs::create_dir_all(root.join("data")).expect("data");
    fs::create_dir_all(root.join("src/stubs")).expect("stubs");
    let table: String = ["wait", "json", "late", "fail", "stubborn", "ghost"]
        .iter()
        .map(|name| format!("stub_{name} $QP_ROOT/src/stubs/stub_{name}\n"))
        .collect();
    fs::write(root.join("data/executables"), table).expect("table");
    let env = Env::new(&root).expect("env");
    tool_stub(&env, "qp_edit", "#!/bin/sh\nexit 0\n");
    (dir, env)
}

/// A tool stub at the path `Env::tool` resolves.
fn tool_stub(env: &Env, name: &str, body: &str) {
    let path = env.root().join("bin").join(name);
    fs::create_dir_all(path.parent().expect("parent")).expect("mkdir");
    fs::write(&path, body).expect("write");
    fs::set_permissions(&path, fs::Permissions::from_mode(0o755)).expect("chmod");
}

/// A program stub, executable, at the path the program table names.
fn program_stub(env: &Env, name: &str, body: &str) -> PathBuf {
    let path = env.root().join("src/stubs").join(name);
    fs::write(&path, body).expect("write");
    fs::set_permissions(&path, fs::Permissions::from_mode(0o755)).expect("chmod");
    path
}

/// Compile a real child for loader-environment observation. A shell script
/// cannot prove this on macOS because the loader strips `DYLD_*` for it.
fn compile_loader_probe(env: &Env) {
    let source = env.root().join("src/stubs/loader_probe.c");
    let binary = env.root().join("src/stubs/loader_probe");
    fs::write(
        &source,
        r#"#include <stdio.h>
#include <stdlib.h>
int main(int argc, char **argv) {
    const char *value;
    FILE *out;
    if (argc != 3) return 2;
    value = getenv(argv[1]);
    out = fopen(argv[2], "w");
    if (out == NULL) return 3;
    if (fprintf(out, "%s", value == NULL ? "unset" : value) < 0) return 4;
    return fclose(out) == 0 ? 0 : 5;
}
"#,
    )
    .expect("loader probe source");
    let status = Command::new("cc")
        .arg("-std=c99")
        .arg(&source)
        .arg("-o")
        .arg(&binary)
        .status()
        .expect("compile loader probe");
    assert!(status.success(), "loader probe compilation failed");
}

/// Compile the wait program itself, not a shell wrapper around a probe.
/// macOS strips `DYLD_*` for `/bin/sh`, so a shell cannot observe them.
fn compile_wait_stub(env: &Env) {
    let source = env.root().join("src/stubs/stub_wait.c");
    let binary = env.root().join("src/stubs/stub_wait");
    fs::write(
        &source,
        r#"#include <stdio.h>
#include <stdlib.h>
#include <time.h>
#include <unistd.h>

static void write_value(const char *path, const char *value) {
    FILE *out = fopen(path, "w");
    if (out == NULL) return;
    fprintf(out, "%s", value == NULL ? "unset" : value);
    fclose(out);
}

static int marker(const char *ezfio, const char *name) {
    char path[4096];
    snprintf(path, sizeof(path), "%s/%s", ezfio, name);
    return access(path, F_OK) == 0;
}

int main(void) {
    const char *ezfio = getenv("EZFIO_FILE");
    const char *temporary = getenv("TMPDIR");
    char path[4096];
    if (ezfio == NULL) return 2;
    snprintf(path, sizeof(path), "%s/env.txt", ezfio);
    write_value(path, ezfio);
    snprintf(path, sizeof(path), "%s/tmpdir.txt", ezfio);
    write_value(path, temporary);
    snprintf(path, sizeof(path), "%s/libpath.txt", ezfio);
    write_value(path, getenv("LD_LIBRARY_PATH"));
    snprintf(path, sizeof(path), "%s/dyldpath.txt", ezfio);
    write_value(path, getenv("DYLD_LIBRARY_PATH"));
    for (int i = 0; i < 600; ++i) {
        if (marker(ezfio, "release") || marker(ezfio, "work/qpkill")
            || marker(ezfio, "work/qpstop")) return 0;
        struct timespec delay = {0, 50000000};
        nanosleep(&delay, NULL);
    }
    return 0;
}
"#,
    )
    .expect("wait stub source");
    let status = Command::new("cc")
        .arg("-std=c99")
        .arg("-D_POSIX_C_SOURCE=200809L")
        .arg(&source)
        .arg("-o")
        .arg(&binary)
        .status()
        .expect("compile wait stub");
    assert!(status.success(), "wait stub compilation failed");
}

/// A minimal EZFIO directory: the `.version` marker is the whole format check.
fn ezfio(dir: &Path) -> PathBuf {
    let path = dir.join("h2.ezfio");
    fs::create_dir_all(&path).expect("mkdir");
    fs::write(path.join(".version"), "2.0.8\n").expect("version");
    path
}

/// A program that waits for `<ezfio>/release` or one of the stop markers.
const STUB_WAIT: &str = "#!/bin/sh\n\
     printf '%s' \"$EZFIO_FILE\" > \"$EZFIO_FILE/env.txt\"\n\
     printf '%s' \"$TMPDIR\" > \"$EZFIO_FILE/tmpdir.txt\"\n\
     \"$QP_ROOT/src/stubs/loader_probe\" LD_LIBRARY_PATH \"$EZFIO_FILE/libpath.txt\"\n\
     \"$QP_ROOT/src/stubs/loader_probe\" DYLD_LIBRARY_PATH \"$EZFIO_FILE/dyldpath.txt\"\n\
     i=0\n\
     while [ \"$i\" -lt 600 ]; do\n\
       [ -f \"$EZFIO_FILE/release\" ] && exit 0\n\
       [ -f \"$EZFIO_FILE/work/qpkill\" ] && exit 0\n\
       [ -f \"$EZFIO_FILE/work/qpstop\" ] && exit 0\n\
       sleep 0.05\n\
       i=$((i+1))\n\
     done\n\
     exit 0\n";

/// A program that writes a valid record and exits 0.
const STUB_JSON: &str = "#!/bin/sh\n\
     mkdir -p \"$EZFIO_FILE/json\"\n\
     printf '%s\\n' '{\"schema\":\"qp3/1\",\"run\":{\"kind\":\"stub_json\"}}' \
     > \"$EZFIO_FILE/json/00001.json\"\n\
     exit 0\n";

/// A program that writes a record after a delay, then keeps running.
const STUB_LATE: &str = "#!/bin/sh\n\
     sleep 0.3\n\
     mkdir -p \"$EZFIO_FILE/json\"\n\
     printf '%s\\n' '{\"schema\":\"qp3/1\",\"run\":{\"kind\":\"late\"}}' \
     > \"$EZFIO_FILE/json/00001.json\"\n\
     i=0\n\
     while [ \"$i\" -lt 600 ]; do\n\
       [ -f \"$EZFIO_FILE/release\" ] && exit 0\n\
       sleep 0.05\n\
       i=$((i+1))\n\
     done\n\
     exit 0\n";

/// A program that ignores the stop markers and `TERM`.
const STUB_STUBBORN: &str = "#!/bin/sh\n\
     trap '' TERM\n\
     i=0\n\
     while [ \"$i\" -lt 400 ]; do\n\
       [ -f \"$EZFIO_FILE/release\" ] && exit 0\n\
       sleep 0.05\n\
       i=$((i+1))\n\
     done\n\
     exit 0\n";

/// A program that fails immediately.
const STUB_FAIL: &str = "#!/bin/sh\nexit 3\n";

/// Install every stub the tests use.
fn stubs(env: &Env) {
    compile_loader_probe(env);
    program_stub(env, "stub_wait", STUB_WAIT);
    program_stub(env, "stub_json", STUB_JSON);
    program_stub(env, "stub_late", STUB_LATE);
    program_stub(env, "stub_stubborn", STUB_STUBBORN);
    program_stub(env, "stub_fail", STUB_FAIL);
    // `stub_ghost` is deliberately absent: it is the "listed but not built"
    // case.
}

/// Ask a waiting stub to exit on its own.
fn release(ezfio: &Path) {
    fs::write(ezfio.join("release"), "").expect("release");
}

/// Read a file a stub creates after `spawn` returns, waiting for it.
fn wait_for(path: &Path) -> String {
    let deadline = Instant::now() + Duration::from_secs(5);
    loop {
        if let Ok(text) = fs::read_to_string(path) {
            return text;
        }
        assert!(Instant::now() < deadline, "{} never appeared", path.display());
        std::thread::sleep(Duration::from_millis(10));
    }
}

/// Poll `status` until the job is no longer running.
fn wait_terminal(env: &Env, ezfio: &Path) -> Value {
    let deadline = Instant::now() + Duration::from_secs(8);
    loop {
        let report = run::status(env, ezfio, 5, Duration::ZERO).expect("status");
        if report["state"] != "running" {
            return report;
        }
        assert!(Instant::now() < deadline, "the job never became terminal");
        std::thread::sleep(Duration::from_millis(20));
    }
}

/// A handle: the job runs, is recorded with its process identity, and the
/// child got `EZFIO_FILE` and a private `TMPDIR` outside the database.
#[test]
fn run_returns_a_handle_and_feeds_the_child() {
    let (dir, env) = tree();
    stubs(&env);
    compile_wait_stub(&env);
    let ezfio = ezfio(dir.path());
    let canonical = fs::canonicalize(&ezfio).expect("canonical");

    let handle = run::start(&env, &ezfio, "stub_wait", true).expect("start");
    assert_eq!(handle["state"], "running");
    assert_eq!(handle["program"], "stub_wait");
    let pid = u32::try_from(handle["pid"].as_u64().expect("pid")).expect("fits");
    assert_eq!(
        run::process_start(pid),
        Some(run::wait_for_start(pid).expect("child fingerprint"))
    );

    let job = run::read_record(&canonical)
        .expect("record")
        .expect("some");
    assert_eq!(job.job, handle["job"]);
    assert_eq!(job.ezfio, canonical.display().to_string());
    assert_eq!(job.argv.len(), 2);
    assert_eq!(job.argv[1], canonical.display().to_string());
    assert_eq!(job.state, JobState::Running);
    assert!(job.is_alive());
    assert!(Path::new(&job.log).is_file());

    // The child's environment: EZFIO_FILE is the database, TMPDIR is private.
    // The stub writes them when the scheduler first runs it.
    let recorded = wait_for(&canonical.join("env.txt"));
    assert_eq!(recorded, canonical.display().to_string());
    let temporary = wait_for(&canonical.join("tmpdir.txt"));
    let expected = state::tmp_dir(&canonical, &job.job);
    assert_eq!(Path::new(&temporary), expected);
    assert!(expected.is_dir());

    // The loader path: `etc/paths.rc` exports it and a harness has not
    // sourced it, so the supervisor prepends the tree's two directories
    // (exit 127 `cannot open shared object file` otherwise).
    let (name, file) = if cfg!(target_os = "macos") {
        ("DYLD_LIBRARY_PATH", "dyldpath.txt")
    } else {
        ("LD_LIBRARY_PATH", "libpath.txt")
    };
    let recorded = wait_for(&canonical.join(file));
    let root = fs::canonicalize(env.root()).expect("canonical root");
    let prefix = format!(
        "{}:{}",
        root.join("lib").display(),
        root.join("lib64").display()
    );
    assert!(
        recorded.starts_with(&prefix),
        "{name} = {recorded:?}, expected it to start with {prefix:?}"
    );

    run::cancel(&env, &canonical, false, Duration::from_secs(5)).expect("cancel");
}

/// One live run per EZFIO: the second attempt is refused by code, and the
/// refusal does not disturb the first.
#[test]
fn a_second_run_is_refused() {
    let (dir, env) = tree();
    stubs(&env);
    let ezfio = ezfio(dir.path());

    let first = run::start(&env, &ezfio, "stub_wait", true).expect("first");
    let error = run::start(&env, &ezfio, "stub_json", true).expect_err("second");
    assert_eq!(error.code(), "run_already_live");
    assert!(
        error.to_string().contains(first["job"].as_str().expect("job")),
        "the refusal names the live job: {error}"
    );

    // The first job is untouched.
    let report = run::status(&env, &ezfio, 5, Duration::ZERO).expect("status");
    assert_eq!(report["state"], "running");
    assert_eq!(report["pid"], first["pid"]);
    run::cancel(&env, &ezfio, false, Duration::from_secs(5)).expect("cancel");
}

#[test]
fn record_publication_failure_kills_the_child_and_releases_the_lock() {
    let (dir, env) = tree();
    stubs(&env);
    let ezfio = ezfio(dir.path());
    program_stub(&env, "stub_wait", STUB_WAIT);
    tool_stub(
        &env,
        "qp_edit",
        "#!/bin/sh\nmkdir -p \"$2/.qp_mcp/run.json\"\nprintf keep > \"$2/.qp_mcp/run.json/sentinel\"\nexit 0\n",
    );

    let error = run::start(&env, &ezfio, "stub_wait", true).expect_err("record publication");
    assert!(!error.to_string().is_empty());
    assert!(ezfio.join(".qp_mcp/run.json/sentinel").is_file());

    // Removing the malformed record lets the next launch prove that the first
    // launch released its stable lock and cleaned up its child.
    fs::remove_dir_all(ezfio.join(".qp_mcp/run.json")).expect("remove malformed record");
    tool_stub(&env, "qp_edit", "#!/bin/sh\nexit 0\n");
    program_stub(&env, "stub_wait", STUB_WAIT);
    let handle = run::start(&env, &ezfio, "stub_wait", true).expect("second start");
    assert_eq!(handle["state"], "running");
    run::cancel(&env, &ezfio, false, Duration::from_secs(5)).expect("cancel");
}

/// The JSON record is the success criterion, and the exit code is bookkeeping.
#[test]
fn json_is_the_success_criterion() {
    let (dir, env) = tree();
    stubs(&env);
    let ezfio = ezfio(dir.path());

    run::start(&env, &ezfio, "stub_json", true).expect("start");
    let report = wait_terminal(&env, &ezfio);
    assert_eq!(report["state"], "done");
    assert_eq!(report["exit"], 0);
    assert_eq!(report["success"], true);
    assert_eq!(report["json"], "00001.json");
    assert_eq!(report["record"]["document"]["schema"], "qp3/1");
    assert_eq!(report["record"]["file"], "00001.json");
    assert!(!report["log"]["missing"].as_bool().expect("missing"));
}

/// A program that writes no record is a failure with an exit code, never a
/// success with no document.
#[test]
fn a_failing_program_is_reported() {
    let (dir, env) = tree();
    stubs(&env);
    let ezfio = ezfio(dir.path());

    run::start(&env, &ezfio, "stub_fail", true).expect("start");
    let report = wait_terminal(&env, &ezfio);
    assert_eq!(report["state"], "failed");
    assert_eq!(report["exit"], 3);
    assert_eq!(report["success"], false);
    assert_eq!(report["json"], Value::Null);
    assert_eq!(report["record"], Value::Null);
}

/// A restarted server reattaches to a live job, and can cancel what it never
/// started; a process it cannot identify is reported lost, never signalled.
#[test]
fn a_restarted_server_reattaches() {
    let (dir, env) = tree();
    stubs(&env);
    let ezfio = ezfio(dir.path());
    let handle = run::start(&env, &ezfio, "stub_wait", true).expect("start");

    // A different server instance: a fresh environment, no shared state.
    let restarted = Env::new(env.root()).expect("env");
    let report = run::status(&restarted, &ezfio, 5, Duration::ZERO).expect("status");
    assert_eq!(report["state"], "running");
    assert_eq!(report["pid"], handle["pid"]);
    assert_eq!(
        report["job"], handle["job"],
        "the record is the registry, not memory"
    );

    // Cancelling from the restarted server goes through the file protocol.
    let cancelled = run::cancel(&restarted, &ezfio, false, Duration::from_secs(5)).expect("cancel");
    assert_eq!(cancelled["cancelled"], true);
    assert_eq!(cancelled["protocol"], "qpkill");
    assert_eq!(cancelled["escalated"], serde_json::json!([]));
    let report = wait_terminal(&restarted, &ezfio);
    assert_eq!(report["state"], "cancelled");
    assert_eq!(report["cancelled_by"], "qp_cancel");
}

/// A record whose pid belongs to another process (pid reuse, a restart after
/// the job died) is lost — and the process it names is not signalled.
#[test]
fn a_lost_job_is_never_killed() {
    let (dir, env) = tree();
    stubs(&env);
    let ezfio = ezfio(dir.path());
    let handle = run::start(&env, &ezfio, "stub_wait", true).expect("start");
    let pid = u32::try_from(handle["pid"].as_u64().expect("pid")).expect("fits");
    let start = run::process_start(pid).expect("start time");

    // Simulate the only case a supervisor must not act on: the pid is there,
    // but it is not the process the record describes.
    let mut job = run::read_record(&ezfio)
        .expect("record")
        .expect("some");
    job.start = "Thu Jan  1 00:00:00 1970".to_string();
    job.created = 0;
    job.last_seen = 0;
    run::write_record(&job).expect("write");

    let report = run::status(&env, &ezfio, 5, Duration::ZERO).expect("status");
    assert_eq!(report["state"], "lost");
    assert_eq!(report["success"], false);
    assert_eq!(
        run::process_start(pid),
        Some(start.clone()),
        "the process the run started was not touched"
    );

    // Cancelling a lost job is a no-op, not a signal.
    let cancelled = run::cancel(&env, &ezfio, false, Duration::from_secs(1)).expect("cancel");
    assert_eq!(cancelled["cancelled"], false);
    assert_eq!(cancelled["escalated"], serde_json::json!([]));
    assert_eq!(run::process_start(pid), Some(start));

    release(&ezfio);
    wait_terminal(&env, &ezfio);
}

/// The soft protocol writes `work/qpstop`, the hard one `work/qpkill`, and a
/// stub that honours them needs no signal at all.
#[test]
fn cancel_uses_the_file_protocol() {
    let (dir, env) = tree();
    stubs(&env);
    let ezfio = ezfio(dir.path());

    run::start(&env, &ezfio, "stub_wait", true).expect("start");
    let report = run::cancel(&env, &ezfio, true, Duration::from_secs(5)).expect("soft");
    assert_eq!(report["protocol"], "qpstop");
    assert_eq!(report["cancelled"], true);
    assert_eq!(report["escalated"], serde_json::json!([]));
    assert!(ezfio.join("work/qpstop").is_file(), "the marker is the order");

    let report = wait_terminal(&env, &ezfio);
    assert_eq!(report["state"], "cancelled");

    // A new run clears the markers the previous one left.
    run::start(&env, &ezfio, "stub_wait", true).expect("second run");
    assert!(
        !ezfio.join("work/qpstop").exists(),
        "a stale marker would stop the new run at its first iteration"
    );
    run::cancel(&env, &ezfio, false, Duration::from_secs(5)).expect("cancel");
}

/// A program that ignores the protocol and `TERM` is escalated to `KILL`.
#[test]
fn cancel_escalates_to_term_then_kill() {
    let (dir, env) = tree();
    stubs(&env);
    let ezfio = ezfio(dir.path());

    let handle = run::start(&env, &ezfio, "stub_stubborn", true).expect("start");
    let pid = u32::try_from(handle["pid"].as_u64().expect("pid")).expect("fits");
    let report = run::cancel(&env, &ezfio, false, Duration::from_millis(200)).expect("cancel");
    assert_eq!(report["cancelled"], true);
    assert_eq!(report["escalated"], serde_json::json!(["term", "kill"]));
    assert_eq!(report["state"], "cancelled");
    assert_eq!(run::process_start(pid), None, "the process is gone");
}

/// The `qp_edit -c` preflight runs first: a rejected input starts nothing and
/// leaves the lock free.
#[test]
fn the_input_check_runs_first() {
    let (dir, env) = tree();
    stubs(&env);
    let ezfio = ezfio(dir.path());
    tool_stub(
        &env,
        "qp_edit",
        "#!/bin/sh\nprintf '%s' \"$QP_EDIT_CONFIG\" > \"$2/editor_config.txt\"\nexit 1\n",
    );

    let error = run::start(&env, &ezfio, "stub_wait", true).expect_err("inconsistent");
    assert_eq!(error.code(), "input_inconsistent");

    // The checker was pointed at the tree's configuration, because a server a
    // harness launched has not sourced `etc/paths.rc`. An inherited value
    // wins, so the test says what it can say in both cases.
    let recorded = wait_for(&ezfio.join("editor_config.txt"));
    match std::env::var_os("QP_EDIT_CONFIG") {
        None => assert_eq!(
            Path::new(&recorded),
            env.root().join("data/qp_edit_config"),
            "the tree's configuration"
        ),
        Some(inherited) => assert_eq!(Path::new(&recorded), Path::new(&inherited)),
    }
    assert!(
        run::read_record(&ezfio).expect("record").is_none(),
        "no job was recorded"
    );
    assert!(
        state::lock_file(&ezfio).is_file(),
        "the stable lock pathname remains; the descriptor is released"
    );

    // The same call succeeds once the tree's checker accepts the input.
    tool_stub(&env, "qp_edit", "#!/bin/sh\nexit 0\n");
    run::start(&env, &ezfio, "stub_wait", true).expect("start");
    run::cancel(&env, &ezfio, false, Duration::from_secs(5)).expect("cancel");
}

/// "Program unknown" and "program listed but not built" are two codes.
#[test]
fn the_preflight_distinguishes_unknown_from_missing() {
    let (dir, env) = tree();
    stubs(&env);
    let ezfio = ezfio(dir.path());

    let error = run::start(&env, &ezfio, "nope", true).expect_err("unknown");
    assert_eq!(error.code(), "program_unknown");
    assert!(error.to_string().contains("Possible choices"), "{error}");

    let error = run::start(&env, &ezfio, "stub_ghost", true).expect_err("missing");
    assert_eq!(error.code(), "program_binary_missing");
    assert!(error.to_string().contains("stub_ghost"), "{error}");
    assert!(
        !state::lock_file(&ezfio).exists(),
        "a refused launch takes no lock"
    );
}

/// `QP_JSON_MIN_INTERVAL` decides how often the `json/` directory is re-read
/// while a job runs.
#[test]
fn json_reads_respect_the_min_interval() {
    let (dir, env) = tree();
    stubs(&env);
    let ezfio = ezfio(dir.path());
    run::start(&env, &ezfio, "stub_late", true).expect("start");

    // Wait until the stub's document is seen (a zero interval always reads).
    let deadline = Instant::now() + Duration::from_secs(8);
    let mut primed = run::status(&env, &ezfio, 5, Duration::ZERO).expect("status");
    while primed["json"] != "00001.json" {
        assert!(Instant::now() < deadline, "the stub wrote no document");
        std::thread::sleep(Duration::from_millis(20));
        primed = run::status(&env, &ezfio, 5, Duration::ZERO).expect("status");
    }
    assert_eq!(primed["json_cached"], false);
    assert_eq!(primed["success"], Value::Null, "the job is still running");

    // A second, valid document appears; a long interval must not see it.
    fs::create_dir_all(ezfio.join("json")).expect("json");
    fs::write(
        ezfio.join("json/00002.json"),
        r#"{"schema":"qp3/1","run":{"kind":"second"}}"#,
    )
    .expect("write");
    let cached = run::status(&env, &ezfio, 5, Duration::from_secs(3600)).expect("status");
    assert_eq!(cached["json"], "00001.json");
    assert_eq!(cached["json_cached"], true);

    // A zero interval reads again and takes the highest valid document.
    let fresh = run::status(&env, &ezfio, 5, Duration::ZERO).expect("status");
    assert_eq!(fresh["json"], "00002.json");
    assert_eq!(fresh["json_cached"], false);
    assert_eq!(fresh["record"]["document"]["run"]["kind"], "second");
    assert_eq!(fresh["json_min_interval_s"], 0);

    run::cancel(&env, &ezfio, false, Duration::from_secs(5)).expect("cancel");
}

/// Status and cancel on an EZFIO nobody ran say so.
#[test]
fn no_record_is_no_run() {
    let (dir, env) = tree();
    let ezfio = ezfio(dir.path());
    assert_eq!(
        run::status(&env, &ezfio, 5, Duration::ZERO)
            .expect_err("status")
            .code(),
        "no_run"
    );
    assert_eq!(
        run::cancel(&env, &ezfio, false, Duration::from_secs(1))
            .expect_err("cancel")
            .code(),
        "no_run"
    );
}

/// `qp_run` and `qp_cancel` are audited; `qp_status` is not a mutation.
#[test]
fn run_calls_are_audited() {
    let (dir, env) = tree();
    stubs(&env);
    let ezfio = ezfio(dir.path());
    let log = dir.path().join("logs/audit.jsonl");
    let env = env.with_audit(&log);

    run::start(&env, &ezfio, "stub_wait", true).expect("start");
    run::status(&env, &ezfio, 5, Duration::ZERO).expect("status");
    run::cancel(&env, &ezfio, false, Duration::from_secs(5)).expect("cancel");

    let lines: Vec<Value> = fs::read_to_string(&log)
        .expect("log")
        .lines()
        .map(|line| serde_json::from_str(line).expect("json"))
        .collect();
    assert_eq!(lines.len(), 2, "one line per mutating call: {lines:?}");
    assert_eq!(lines[0]["tool"], "qp_run");
    assert_eq!(lines[0]["outcome"], "ok");
    assert_eq!(lines[0]["params"]["program"], "stub_wait");
    assert_eq!(lines[1]["tool"], "qp_cancel");
    assert_eq!(lines[1]["params"]["soft"], false);
}

/// A job record written by an older server (no `last_seen`) still reads.
#[test]
fn an_old_record_still_reads() {
    let (dir, env) = tree();
    let ezfio = ezfio(dir.path());
    let _ = &env;
    fs::create_dir_all(state::state_dir(&ezfio)).expect("state");
    fs::write(
        state::run_record(&ezfio),
        r#"{"job":"old","ezfio":"/x","program":"scf","argv":[],"pid":1,"start":"",
            "state":"done","log":"/x/l","json_dir":"/x/json","json_before":[],
            "created":1,"json":null}"#,
    )
    .expect("write");
    let job: Job = run::read_record(&ezfio).expect("read").expect("some");
    assert_eq!(job.last_seen, 0);
    assert_eq!(job.state, JobState::Done);
    assert_eq!(job.exit, None);
}
