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

    fn root(&self) -> &Path {
        self._temp.path()
    }

    fn write(&self, name: &str, value: &Value) {
        fs::write(
            self.ezfio.join("json").join(name),
            serde_json::to_vec(value).expect("fixture JSON"),
        )
        .expect("write fixture");
    }

    fn write_raw(&self, name: &str, contents: &str) {
        fs::write(self.ezfio.join("json").join(name), contents).expect("write raw fixture");
    }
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

fn document(kind: &str, results: Value) -> Value {
    json!({
        "schema": "qp3/1",
        "run": {"kind": kind, "status": "complete", "commit_seq": 0},
        "results": results
    })
}

fn stdout_json(output: &Output) -> Value {
    assert!(
        output.status.success(),
        "stderr: {}",
        String::from_utf8_lossy(&output.stderr)
    );
    serde_json::from_slice(&output.stdout).expect("stdout JSON")
}

#[test]
fn cli_usage_selection_and_filter_errors_exit_two() {
    let output = Command::new(binary()).output().expect("run qp_summary");
    assert_eq!(output.status.code(), Some(2));
    assert!(String::from_utf8_lossy(&output.stderr).contains("EZFIO_DIR"));

    let fixture = Fixture::new();
    fixture.write(
        "00001.json",
        &document("fci", json!({"cipsi": {"algorithm": "deterministic"}})),
    );
    for args in [
        vec!["--run", "not-a-run"],
        vec!["--history", "sometimes"],
        vec!["--format", "yaml"],
        vec!["--method", "fci"],
    ] {
        let output = invoke(&fixture.ezfio, &args);
        assert_eq!(output.status.code(), Some(2), "args: {args:?}");
    }
    let output = invoke(&fixture.ezfio, &["--method", "fci"]);
    let message = String::from_utf8_lossy(&output.stderr);
    assert!(message.contains("run.kind"));
    assert!(message.contains("--method cipsi"));

    fixture.write_raw("00002.json", "{not json");
    let output = invoke(&fixture.ezfio, &["--run", "00002"]);
    assert_eq!(output.status.code(), Some(2));
    let output = invoke(Path::new("/does/not/exist"), &[]);
    assert_eq!(output.status.code(), Some(2));
}

#[test]
fn cli_filters_json_jsonl_and_dash_stdout() {
    let fixture = Fixture::new();
    fixture.write(
        "00001.json",
        &document("scf", json!({"scf": {"energy": -1.0}})),
    );
    fixture.write(
        "00002.json",
        &document("fci", json!({"cipsi": {"algorithm": "deterministic"}})),
    );

    let output = invoke(
        &fixture.ezfio,
        &[
            "--run", "all", "--method", "cipsi", "--kind", "fci", "--format", "json",
        ],
    );
    let report = stdout_json(&output);
    assert_eq!(report["runs"].as_array().map(Vec::len), Some(1));
    assert_eq!(report["runs"][0]["file"], "00002.json");
    assert!(report["runs"][0]["methods"].get("cipsi").is_some());

    let output = invoke(&fixture.ezfio, &["--run", "all", "--format", "jsonl"]);
    assert!(output.status.success());
    let lines: Vec<Value> = String::from_utf8(output.stdout)
        .expect("UTF-8 JSONL")
        .lines()
        .map(|line| serde_json::from_str(line).expect("JSONL line"))
        .collect();
    assert_eq!(lines.len(), 2);
    assert_eq!(lines[0]["runs"].as_array().map(Vec::len), Some(1));
    assert_eq!(lines[0]["runs"][0]["file"], "00001.json");
    assert_eq!(lines[1]["runs"][0]["file"], "00002.json");

    let output = invoke(
        &fixture.ezfio,
        &["--run", "00001.json", "--format", "json", "-o", "-"],
    );
    let report = stdout_json(&output);
    assert_eq!(report["runs"][0]["file"], "00001.json");
}

#[test]
fn cli_strict_output_file_and_input_overwrite_protection() {
    let fixture = Fixture::new();
    fixture.write(
        "00001.json",
        &document("scf", json!({"scf": {"energy": -1.0}})),
    );
    fixture.write_raw("00002.json", "{not json");
    let output_path = fixture.root().join("summary.json");
    let output = Command::new(binary())
        .arg("--strict")
        .arg("--format")
        .arg("json")
        .arg("-o")
        .arg(&output_path)
        .arg(&fixture.ezfio)
        .output()
        .expect("run qp_summary");
    assert_eq!(output.status.code(), Some(1));
    assert!(output.stdout.is_empty());
    let report: Value =
        serde_json::from_slice(&fs::read(&output_path).expect("strict report was rendered"))
            .expect("output JSON");
    assert_eq!(report["status"]["strict_failed"], true);
    assert!(report["consistency"].as_array().is_some_and(|issues| {
        issues
            .iter()
            .any(|issue| issue["code"] == "skipped_invalid_document")
    }));

    let input = fixture.ezfio.join("json/00001.json");
    let before = fs::read(&input).expect("input bytes");
    let output = Command::new(binary())
        .arg("--format")
        .arg("json")
        .arg("-o")
        .arg(&input)
        .arg(&fixture.ezfio)
        .output()
        .expect("run qp_summary");
    assert_eq!(output.status.code(), Some(2));
    assert_eq!(fs::read(&input).expect("unchanged input"), before);
}

#[test]
fn cli_strict_jsonl_keeps_scan_diagnostics_on_each_record() {
    let fixture = Fixture::new();
    fixture.write(
        "00001.json",
        &document("scf", json!({"scf": {"energy": -1.0}})),
    );
    fixture.write_raw("00002.json", "{not json");
    fixture.write("00003.json", &json!({"schema": "other/9"}));
    fixture.write_raw("notes.json", "{}");

    let output = Command::new(binary())
        .args(["--run", "all", "--format", "jsonl", "--strict"])
        .arg(&fixture.ezfio)
        .output()
        .expect("run qp_summary");
    assert_eq!(output.status.code(), Some(1));
    let lines: Vec<Value> = String::from_utf8(output.stdout)
        .expect("UTF-8 JSONL")
        .lines()
        .map(|line| serde_json::from_str(line).expect("JSONL line"))
        .collect();
    assert_eq!(lines.len(), 1);
    let line = &lines[0];
    assert_eq!(line["runs"].as_array().map(Vec::len), Some(1));
    assert_eq!(line["status"]["strict_failed"], true);
    assert!(line["consistency"].as_array().is_some_and(|issues| {
        issues.iter().any(|issue| {
            issue["code"]
                .as_str()
                .is_some_and(|code| code.contains("skipped"))
        })
    }));
    let skipped = line["skipped"].as_array().expect("skipped files");
    assert!(skipped.iter().any(|item| item["file"] == "00002.json"));
    assert!(skipped.iter().any(|item| item["file"] == "00003.json"));
    assert!(skipped.iter().any(|item| item["file"] == "notes.json"));
}

#[test]
fn cli_output_io_errors_are_usage_class_failures() {
    let fixture = Fixture::new();
    fixture.write(
        "00001.json",
        &document("scf", json!({"scf": {"energy": -1.0}})),
    );
    let output_path = fixture.root().join("missing-parent").join("summary.json");
    let output = Command::new(binary())
        .arg("--format")
        .arg("json")
        .arg("-o")
        .arg(output_path)
        .arg(&fixture.ezfio)
        .output()
        .expect("run qp_summary");
    assert_eq!(output.status.code(), Some(2));
    assert!(output.stdout.is_empty());
    assert!(String::from_utf8_lossy(&output.stderr).contains("qp_summary:"));
}

#[test]
fn cli_output_refuses_an_existing_file_without_replacing_it() {
    let fixture = Fixture::new();
    fixture.write(
        "00001.json",
        &document("scf", json!({"scf": {"energy": -1.0}})),
    );
    let input = fixture.ezfio.join("json/00001.json");
    let input_before = fs::read(&input).expect("input bytes");
    let output_path = fixture.root().join("existing.txt");
    fs::write(&output_path, b"original").expect("existing output");

    let output = Command::new(binary())
        .arg("--format")
        .arg("json")
        .arg("-o")
        .arg(&output_path)
        .arg(&fixture.ezfio)
        .output()
        .expect("run qp_summary");
    assert_eq!(output.status.code(), Some(2));
    assert_eq!(
        fs::read(&output_path).expect("unchanged output"),
        b"original"
    );
    assert_eq!(fs::read(&input).expect("unchanged input"), input_before);
}

#[test]
fn cli_fail_sanitizes_schema_path_and_option_controls() {
    let fixture = Fixture::new();
    let malicious = "bad\nforged\r\t\u{1b}[31m";
    let mut invalid = document("scf", json!({}));
    invalid["schema"] = json!(malicious);
    fixture.write("00001.json", &invalid);

    let schema_output = invoke(&fixture.ezfio, &["--run", "00001"]);
    let malicious_path = fixture.root().join("missing\npath\r\t\u{1b}");
    let path_output = invoke(&malicious_path, &[]);
    let option_output = invoke(&fixture.ezfio, &["--run", malicious]);

    for output in [schema_output, path_output, option_output] {
        assert_eq!(output.status.code(), Some(2));
        let stderr = String::from_utf8(output.stderr).expect("UTF-8 stderr");
        assert_eq!(
            stderr.bytes().filter(|byte| *byte == b'\n').count(),
            1,
            "injected stderr line: {stderr:?}"
        );
        assert!(!stderr.contains('\r'));
        assert!(!stderr.contains('\t'));
        assert!(!stderr.contains('\u{1b}'));
        assert!(stderr.contains("\\n"), "{stderr:?}");
        assert!(stderr.contains("\\r"), "{stderr:?}");
        assert!(stderr.contains("\\t"), "{stderr:?}");
        assert!(stderr.contains("\\u{1b}"), "{stderr:?}");
    }
}
