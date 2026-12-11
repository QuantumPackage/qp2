//! The policy refusals as a client or a shell sees them: the login-node guard
//! of `qp_run` (decision D8) and the two refusals of the HTTP transport
//! (decision D6).
//!
//! These are separate-process tests, because the policy is read from the
//! process environment (`PATH`, `SLURM_JOB_ID`, `QP_MCP_HTTP_TOKEN`): rewriting
//! those variables inside a test binary would race with its other tests.

use std::fs;
use std::io::{Read, Write};
use std::net::{TcpListener, TcpStream};
use std::os::unix::fs::PermissionsExt;
use std::path::{Path, PathBuf};
use std::process::{Child, Command, Output, Stdio};
use std::time::{Duration, Instant};

/// A tree with an empty program table: every refusal here happens before a
/// program is looked up, so no stub is needed.
fn tree() -> (tempfile::TempDir, PathBuf) {
    let dir = tempfile::tempdir().expect("tempdir");
    let root = dir.path().join("qp3");
    fs::create_dir_all(root.join("data")).expect("data");
    fs::write(root.join("data/executables"), "").expect("table");
    (dir, root)
}

/// A directory holding an executable `squeue`, which is the signal a login
/// node gives.
fn squeue_path(dir: &Path) -> PathBuf {
    let bin = dir.join("bin");
    fs::create_dir_all(&bin).expect("bin");
    let squeue = bin.join("squeue");
    fs::write(&squeue, "#!/bin/sh\nexit 0\n").expect("squeue");
    fs::set_permissions(&squeue, fs::Permissions::from_mode(0o755)).expect("chmod");
    bin
}

/// Run `qp_mcp` with `root` as `QP_ROOT` and the given extra environment.
///
/// `PATH` is replaced, never inherited: the presence of a real `squeue` on the
/// machine running the test must not decide the result.
fn qp_mcp(root: &Path, path: &Path, args: &[&str]) -> Output {
    Command::new(env!("CARGO_BIN_EXE_qp_mcp"))
        .env("QP_ROOT", root)
        .env("PATH", path)
        .env_remove("SLURM_JOB_ID")
        .env_remove("QP_MCP_ALLOW_LOGIN")
        .env_remove("QP_MCP_HTTP_TOKEN")
        .args(args)
        .output()
        .expect("run qp_mcp")
}

/// With `squeue` on `PATH` and no `SLURM_JOB_ID`, `qp_run` is refused with its
/// own code before it looks at the EZFIO; `--allow-login-node` opens it, and
/// the next failure is the missing database, not the login node.
#[test]
fn a_login_node_refuses_qp_run_until_it_is_allowed() {
    let (dir, root) = tree();
    let bin = squeue_path(dir.path());
    let ezfio = root.join("absent.ezfio");
    let path = ezfio.to_str().expect("path");

    let (output, _) = qp_mcp_timed(&root, &bin, &["run", "--ezfio", path, "--program", "scf"]);
    assert_eq!(output.status.code(), Some(1), "a policy refusal exits 1");
    let stderr = String::from_utf8_lossy(&output.stderr);
    assert!(stderr.contains("qp_mcp: login_node:"), "stderr = {stderr}");
    assert!(
        stderr.contains("--allow-login-node"),
        "the refusal names the flag: {stderr}"
    );
    assert!(
        stderr.contains("QP_MCP_ALLOW_LOGIN=1"),
        "and the variable the script honours: {stderr}"
    );

    let (output, _) = qp_mcp_timed(
        &root,
        &bin,
        &[
            "--allow-login-node",
            "run",
            "--ezfio",
            path,
            "--program",
            "scf",
        ],
    );
    let stderr = String::from_utf8_lossy(&output.stderr);
    assert_eq!(output.status.code(), Some(1));
    assert!(
        stderr.contains("qp_mcp: ezfio_missing:"),
        "the flag opens the guard, and the next failure is the database: {stderr}"
    );

    // A Slurm compute node is not guarded, whatever squeue says.
    let output = Command::new(env!("CARGO_BIN_EXE_qp_mcp"))
        .env("QP_ROOT", &root)
        .env("PATH", &bin)
        .env("SLURM_JOB_ID", "8123")
        .args(["run", "--ezfio", path, "--program", "scf"])
        .output()
        .expect("run qp_mcp");
    let stderr = String::from_utf8_lossy(&output.stderr);
    assert!(
        stderr.contains("qp_mcp: ezfio_missing:"),
        "a job id means a compute node: {stderr}"
    );
}

/// The same call, timed: the guard must cost nothing, and never hang.
fn qp_mcp_timed(root: &Path, path: &Path, args: &[&str]) -> (Output, Duration) {
    let started = Instant::now();
    let output = qp_mcp(root, path, args);
    (output, started.elapsed())
}

/// A non-loopback bind is refused before a socket exists.
#[test]
fn http_refuses_a_non_loopback_bind() {
    let (_dir, root) = tree();
    let empty = root.join("empty-path");
    fs::create_dir_all(&empty).expect("path");
    for address in ["0.0.0.0:8765", "[::]:8765", "192.168.1.10:8765"] {
        let output = qp_mcp(
            &root,
            &empty,
            &["serve", "--http", address, "--token", "secret"],
        );
        assert_eq!(output.status.code(), Some(1), "{address}");
        let stderr = String::from_utf8_lossy(&output.stderr);
        assert!(
            stderr.contains("qp_mcp: bind_refused:"),
            "{address}: stderr = {stderr}"
        );
        assert!(
            stderr.contains("not a loopback address"),
            "{address}: stderr = {stderr}"
        );
    }
}

/// A loopback bind without a token is refused too: the token is not optional.
#[test]
fn http_refuses_a_bind_without_a_token() {
    let (_dir, root) = tree();
    let empty = root.join("empty-path");
    fs::create_dir_all(&empty).expect("path");
    let output = qp_mcp(&root, &empty, &["serve", "--http", "127.0.0.1:0"]);
    assert_eq!(output.status.code(), Some(1));
    let stderr = String::from_utf8_lossy(&output.stderr);
    assert!(
        stderr.contains("qp_mcp: bind_refused:"),
        "stderr = {stderr}"
    );
    assert!(stderr.contains("no token"), "stderr = {stderr}");
}

/// A loopback server answers 401 without the bearer token and 200 with it.
#[test]
fn http_requires_the_bearer_token() {
    let (_dir, root) = tree();
    let empty = root.join("empty-path");
    fs::create_dir_all(&empty).expect("path");
    let port = free_port();
    let address = format!("127.0.0.1:{port}");

    let mut child = Command::new(env!("CARGO_BIN_EXE_qp_mcp"))
        .env("QP_ROOT", &root)
        .env("PATH", &empty)
        .env_remove("QP_MCP_HTTP_TOKEN")
        .args(["serve", "--http", &address, "--token", "secret"])
        .stdin(Stdio::null())
        .stdout(Stdio::null())
        .stderr(Stdio::piped())
        .spawn()
        .expect("spawn the server");
    let server = ServerGuard(&mut child);

    wait_until_listening(port);
    let body = r#"{"jsonrpc":"2.0","id":1,"method":"initialize","params":{"protocolVersion":"2025-03-26","capabilities":{},"clientInfo":{"name":"qp_mcp test","version":"1"}}}"#;

    let anonymous = post(port, None, body);
    assert!(
        anonymous.starts_with("HTTP/1.1 401"),
        "a request without a token is refused: {anonymous:?}"
    );
    let authenticated = post(port, Some("secret"), body);
    assert!(
        authenticated.starts_with("HTTP/1.1 200"),
        "the token opens the protocol: {authenticated:?}"
    );

    drop(server);
}

/// A free loopback port: bind, read, release, and use it at once.
fn free_port() -> u16 {
    let listener = TcpListener::bind("127.0.0.1:0").expect("bind");
    listener.local_addr().expect("address").port()
}

/// Poll the port until the server accepts a connection.
fn wait_until_listening(port: u16) {
    let deadline = Instant::now() + Duration::from_secs(10);
    while Instant::now() < deadline {
        if TcpStream::connect(("127.0.0.1", port)).is_ok() {
            return;
        }
        std::thread::sleep(Duration::from_millis(20));
    }
    panic!("the server never listened on port {port}");
}

/// One HTTP/1.1 POST to `/mcp`; returns the status line and headers.
fn post(port: u16, token: Option<&str>, body: &str) -> String {
    let mut stream = TcpStream::connect(("127.0.0.1", port)).expect("connect");
    stream
        .set_read_timeout(Some(Duration::from_secs(10)))
        .expect("timeout");
    let mut request = format!(
        "POST /mcp HTTP/1.1\r\nHost: 127.0.0.1:{port}\r\nContent-Type: application/json\r\n\
         Accept: application/json, text/event-stream\r\nContent-Length: {}\r\n\
         Connection: close\r\n",
        body.len()
    );
    if let Some(token) = token {
        request.push_str(&format!("Authorization: Bearer {token}\r\n"));
    }
    request.push_str("\r\n");
    request.push_str(body);
    stream.write_all(request.as_bytes()).expect("write");

    // The status line and the headers are all this test reads: the body of a
    // streaming answer may stay open, and the connection is closed by dropping
    // the stream.
    let mut buffer = [0u8; 4096];
    let mut seen = String::new();
    loop {
        match stream.read(&mut buffer) {
            Ok(0) => break,
            Ok(count) => {
                seen.push_str(&String::from_utf8_lossy(&buffer[..count]));
                if seen.contains("\r\n\r\n") {
                    break;
                }
            }
            Err(error) => panic!("reading the answer ({error}): {seen:?}"),
        }
    }
    seen
}

/// Kills the server when the test ends, including on a panic.
struct ServerGuard<'a>(&'a mut Child);

impl Drop for ServerGuard<'_> {
    fn drop(&mut self) {
        let _ = self.0.kill();
        let _ = self.0.wait();
    }
}
