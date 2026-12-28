use std::fs;
use std::path::{Path, PathBuf};
use std::process::{Command, Output};

use serde_json::{Value, json};
use tempfile::TempDir;

struct Fixture {
    _temp: TempDir,
    ezfio: PathBuf,
}

impl Fixture {
    fn new() -> Self {
        let temp = tempfile::tempdir().expect("tempdir");
        let ezfio = temp.path().join("run.ezfio");
        fs::create_dir_all(ezfio.join("json")).expect("json directory");
        Self { _temp: temp, ezfio }
    }

    fn write(&self, name: &str, value: &Value) {
        fs::write(
            self.ezfio.join("json").join(name),
            serde_json::to_vec(value).expect("fixture JSON"),
        )
        .expect("write fixture");
    }
}

fn document(kind: &str, results: Value) -> Value {
    json!({
        "schema": "qp3/1",
        "run": {"kind": kind, "status": "complete", "commit_seq": 0},
        "results": results
    })
}

fn binary() -> &'static str {
    env!("CARGO_BIN_EXE_qp_summary")
}

fn invoke(ezfio: &Path, args: &[&str]) -> Output {
    Command::new(binary())
        .args(args)
        .arg(ezfio)
        .output()
        .expect("run qp_summary")
}

#[test]
fn cli_empty_scan_is_a_usage_error_not_a_panic() {
    let fixture = Fixture::new();
    fs::remove_dir(fixture.ezfio.join("json")).expect("remove empty json directory");
    for args in [vec![], vec!["--run", "all"]] {
        let output = invoke(&fixture.ezfio, &args);
        assert_eq!(output.status.code(), Some(2), "args: {args:?}");
        let stderr = String::from_utf8_lossy(&output.stderr);
        assert!(
            stderr.contains("no valid qp3/1 result documents"),
            "{stderr}"
        );
        assert!(!stderr.contains("panicked"), "{stderr}");
    }
}

#[test]
fn cli_strict_legacy_document_fails_with_a_consistency_issue() {
    let fixture = Fixture::new();
    let mut legacy = document("scf", json!({"scf": {"energy": -1.0}}));
    legacy["run"]
        .as_object_mut()
        .expect("run")
        .remove("commit_seq");
    fixture.write("00001.json", &legacy);
    let output = invoke(&fixture.ezfio, &["--strict", "--format", "json"]);
    assert_eq!(output.status.code(), Some(1));
    let report: Value = serde_json::from_slice(&output.stdout).expect("report JSON");
    assert_eq!(report["status"]["strict_failed"], true);
    assert!(report["consistency"].as_array().is_some_and(|issues| {
        issues
            .iter()
            .any(|issue| issue["code"] == "legacy_document")
    }));
}

#[test]
fn cli_jsonl_latest_keeps_the_scan_count() {
    let fixture = Fixture::new();
    fixture.write(
        "00001.json",
        &document("scf", json!({"scf": {"energy": -1.0}})),
    );
    fixture.write(
        "00002.json",
        &document("fci", json!({"cipsi": {"algorithm": "deterministic"}})),
    );
    let output = invoke(&fixture.ezfio, &["--run", "latest", "--format", "jsonl"]);
    assert!(
        output.status.success(),
        "{}",
        String::from_utf8_lossy(&output.stderr)
    );
    let line: Value = serde_json::from_str(
        String::from_utf8(output.stdout)
            .expect("UTF-8")
            .lines()
            .next()
            .expect("line"),
    )
    .expect("JSONL line");
    assert_eq!(line["status"]["run_count"], 1);
    assert_eq!(line["status"]["scan_run_count"], 2);
}
