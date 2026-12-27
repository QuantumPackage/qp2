use std::fs;
use std::path::PathBuf;

use qp_json::{
    Error, HistoryMode, Options, OutputFormat, Report, RunSelection, summarize, write_output,
};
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

    fn report(&self, options: Options) -> Report {
        summarize(&self.ezfio, options).expect("summary")
    }
}

fn document(kind: &str, results: Value) -> Value {
    json!({
        "schema": "qp3/1",
        "run": {"kind": kind, "status": "complete", "commit_seq": 0},
        "results": results
    })
}

fn options() -> Options {
    Options {
        format: OutputFormat::Json,
        ..Options::default()
    }
}

fn only_run(report: &Report) -> &Value {
    &report.value["runs"][0]
}

fn has_issue(report: &Report, code: &str) -> bool {
    report.consistency.iter().any(|issue| issue.code == code)
}

#[test]
fn missing_json_directory_returns_no_documents() {
    let fixture = Fixture::new();
    fs::remove_dir(fixture.ezfio.join("json")).expect("remove empty json directory");
    for run in [RunSelection::Latest, RunSelection::All] {
        let error =
            summarize(&fixture.ezfio, Options { run, ..options() }).expect_err("empty scan");
        assert!(matches!(&error, Error::NoDocuments { .. }), "{error}");
    }
}

#[cfg(unix)]
#[test]
fn non_utf8_json_names_are_reported_as_skipped() {
    use std::ffi::OsString;
    use std::os::unix::ffi::OsStringExt;

    let fixture = Fixture::new();
    fixture.write(
        "00001.json",
        &document("scf", json!({"scf": {"energy": -1.0}})),
    );
    let name = OsString::from_vec(b"bad-\xff.json".to_vec());
    let path = fixture.ezfio.join("json").join(PathBuf::from(name));
    if let Err(error) = fs::write(&path, b"{}") {
        #[cfg(target_os = "macos")]
        if error.raw_os_error() == Some(92) {
            eprintln!("skipping non-UTF-8 fixture on APFS: {error}");
            return;
        }
        panic!("non-UTF-8 JSON fixture: {error}");
    }
    let report = fixture.report(Options {
        run: RunSelection::All,
        ..options()
    });
    assert!(
        report
            .skipped
            .iter()
            .any(|item| { item.file.ends_with(".json") && item.file.contains('\u{fffd}') })
    );
    assert!(has_issue(&report, "skipped_invalid_document"));
    assert!(report.strict_failed());
}

#[test]
fn output_cannot_create_a_new_input_document() {
    let fixture = Fixture::new();
    fixture.write(
        "00001.json",
        &document("scf", json!({"scf": {"energy": -1.0}})),
    );
    let output = fixture.ezfio.join("json/00002.json");
    let error =
        write_output(&fixture.ezfio, &output, b"not a result").expect_err("refuse new input");
    assert!(matches!(error, Error::OutputInsideInput { .. }));
    assert!(!output.exists());
}

#[cfg(unix)]
#[test]
fn output_symlink_inside_input_is_refused() {
    use std::os::unix::fs::symlink;

    let fixture = Fixture::new();
    fixture.write(
        "00001.json",
        &document("scf", json!({"scf": {"energy": -1.0}})),
    );
    let target = fixture.ezfio.join("outside.txt");
    fs::write(&target, b"outside").expect("outside file");
    let output = fixture.ezfio.join("json/link.txt");
    symlink(&target, &output).expect("input symlink");
    let error = write_output(&fixture.ezfio, &output, b"replacement").expect_err("refuse symlink");
    assert!(matches!(error, Error::OutputInsideInput { .. }));
    assert_eq!(fs::read(&target).expect("outside bytes"), b"outside");
    assert!(
        output
            .symlink_metadata()
            .expect("symlink")
            .file_type()
            .is_symlink()
    );
}

#[test]
fn missing_results_and_non_object_known_methods_are_diagnosed() {
    let fixture = Fixture::new();
    let mut missing = document("scf", json!({}));
    missing.as_object_mut().expect("root").remove("results");
    fixture.write("00001.json", &missing);
    let report = fixture.report(options());
    assert!(has_issue(&report, "results_missing"));

    for method in ["ks", "casscf", "mo_opt", "symmetry"] {
        let fixture = Fixture::new();
        fixture.write("00001.json", &document("scf", json!({method: null})));
        let report = fixture.report(options());
        assert!(
            has_issue(&report, "method_type"),
            "{method}: {:?}",
            report.consistency
        );
        assert_eq!(only_run(&report)["methods"][method]["renderer"], "fallback");
        assert!(only_run(&report)["methods"][method]["value"].is_null());
    }
}

#[test]
fn scf_whole_nulls_do_not_broadcast_or_truncate_other_series() {
    let fixture = Fixture::new();
    fixture.write(
        "00001.json",
        &document(
            "scf",
            json!({"scf": {
                "iteration": 2,
                "energy": -2.0,
                "history": {"energy": [-1.0, -2.0], "level_shift": null}
            }}),
        ),
    );
    let report = fixture.report(Options {
        history: HistoryMode::All,
        ..options()
    });
    let history = &only_run(&report)["methods"]["scf"]["history"];
    assert_eq!(history["row_count"], 2);
    assert_eq!(history["rows"].as_array().map(Vec::len), Some(2));
    assert!(!has_issue(&report, "scf_history_length_mismatch"));
    assert!(!has_issue(&report, "scf_current_last_mismatch"));

    let fixture = Fixture::new();
    fixture.write(
        "00001.json",
        &document(
            "scf",
            json!({"scf": {"iteration": 0, "energy": null, "history": {"energy": null}}}),
        ),
    );
    let report = fixture.report(options());
    let history = &only_run(&report)["methods"]["scf"]["history"];
    assert_eq!(history["available"], false);
    assert_eq!(history["row_count"], 0);
}

#[test]
fn nested_partial_rows_keep_complete_prefixes() {
    let fixture = Fixture::new();
    fixture.write(
        "00001.json",
        &document(
            "fci",
            json!({"davidson": {"calls": {"0001": {
                "n_state": 2,
                "shape": [2, 3],
                "energy": [[-1.0, -0.9], [-1.1]]
            }}}}),
        ),
    );
    let report = fixture.report(Options {
        history: HistoryMode::All,
        ..options()
    });
    let history = &only_run(&report)["methods"]["davidson"]["calls"][0]["history"];
    assert_eq!(history["row_count"], 1);
    assert_eq!(history["rows"][0]["states"][0]["energy"], -1.0);
    assert_eq!(history["rows"][0]["states"][1]["energy"], -0.9);
    assert!(has_issue(&report, "davidson_history_layout_mismatch"));
}

#[test]
fn davidson_shape_only_and_malformed_calls_are_not_clean() {
    let fixture = Fixture::new();
    fixture.write(
        "00001.json",
        &document(
            "fci",
            json!({"davidson": {"calls": {"0001": {
                "n_state": 1,
                "shape": [1, 2]
            }}}}),
        ),
    );
    let report = fixture.report(options());
    assert!(has_issue(&report, "davidson_history_empty"));
    assert_eq!(
        only_run(&report)["methods"]["davidson"]["calls"][0]["history"]["row_count"],
        0
    );

    for calls in [json!(null), json!("bad")] {
        let fixture = Fixture::new();
        fixture.write(
            "00001.json",
            &document("fci", json!({"davidson": {"calls": calls}})),
        );
        let report = fixture.report(options());
        assert!(has_issue(&report, "calls_type"));
        assert_eq!(only_run(&report)["methods"]["davidson"]["value"], calls);
    }
}

#[test]
fn comparisons_preserve_integer_precision_and_logical_types() {
    let fixture = Fixture::new();
    fixture.write(
        "00001.json",
        &document(
            "fci",
            json!({"cipsi": {
                "n_det": 9_007_199_254_740_993_u64,
                "states": {"1": {"energy": -1.0}},
                "history": {
                    "shape": [1, 1],
                    "energy": [-1.0],
                    "n_det": [9_007_199_254_740_992_u64]
                }
            }}),
        ),
    );
    let report = fixture.report(options());
    assert!(report.consistency.iter().any(|issue| {
        issue.code == "cipsi_current_history_mismatch" && issue.path == "results.cipsi.n_det"
    }));

    let fixture = Fixture::new();
    fixture.write(
        "00001.json",
        &document(
            "scf",
            json!({"scf": {
                "iteration": 1,
                "energy": "1",
                "history": {"energy": [true]}
            }}),
        ),
    );
    let report = fixture.report(options());
    assert!(has_issue(&report, "scf_current_last_mismatch"));

    let fixture = Fixture::new();
    fixture.write(
        "00001.json",
        &document(
            "scf",
            json!({"scf": {
                "iteration": 1,
                "energy": -1.0,
                "converged": "maybe",
                "history": {"energy": [-1.0], "converged": ["maybe"]}
            }}),
        ),
    );
    let report = fixture.report(options());
    assert!(has_issue(&report, "logical_type"));
    assert_eq!(
        only_run(&report)["methods"]["scf"]["reported_converged"],
        "maybe"
    );
}

#[test]
fn invalid_logical_metadata_is_not_silent() {
    let fixture = Fixture::new();
    fixture.write(
        "00001.json",
        &document("plugin", json!({"future": {"converged": "maybe"}})),
    );
    let report = fixture.report(options());
    assert!(
        report.consistency.iter().any(|issue| {
            issue.code == "logical_type" && issue.path == "results.future.converged"
        })
    );

    let fixture = Fixture::new();
    let mut document = document("scf", json!({"scf": {"energy": -1.0}}));
    document["run"]["commit"] = json!({"complete": "maybe"});
    fixture.write("00001.json", &document);
    let report = fixture.report(options());
    assert!(
        report
            .consistency
            .iter()
            .any(|issue| { issue.code == "logical_type" && issue.path == "run.commit.complete" })
    );
}

#[test]
fn legacy_commit_aliases_and_filter_independent_metadata_are_checked() {
    let fixture = Fixture::new();
    let mut legacy = document("scf", json!({"scf": {"energy": -1.0}}));
    legacy["run"]
        .as_object_mut()
        .expect("run")
        .remove("commit_seq");
    fixture.write("00001.json", &legacy);
    let report = fixture.report(options());
    assert!(has_issue(&report, "legacy_document"));
    assert!(report.strict_failed());
    assert!(
        only_run(&report)["status"]["note"]
            .as_str()
            .is_some_and(|note| note.contains("legacy"))
    );

    let fixture = Fixture::new();
    let mut null_legacy = document("scf", json!({"scf": {"energy": -1.0}}));
    null_legacy["run"]["commit_seq"] = json!(null);
    fixture.write("00001.json", &null_legacy);
    let report = fixture.report(options());
    assert!(has_issue(&report, "legacy_document"));

    let fixture = Fixture::new();
    let mut aliased = document(
        "fci",
        json!({
            "cipsi": {"converged": true},
            "scf": {"converged": false}
        }),
    );
    aliased["run"]["commit"] = json!(null);
    aliased["run"]["commit_metadata"] = json!({"seq": 7, "complete": true, "iteration": 1});
    aliased["run"]
        .as_object_mut()
        .expect("run")
        .remove("commit_seq");
    fixture.write("00001.json", &aliased);
    let full = fixture.report(options());
    assert_eq!(only_run(&full)["status"]["commit_seq"], 7);
    assert_eq!(only_run(&full)["status"]["completion"], true);
    assert!(!has_issue(&full, "legacy_document"));
    let filtered = fixture.report(Options {
        methods: vec!["cipsi".to_string()],
        ..options()
    });
    assert_eq!(
        only_run(&filtered)["status"]["numerical_convergence"],
        only_run(&full)["status"]["numerical_convergence"]
    );
    assert_eq!(
        only_run(&filtered)["status"]["numerical_convergence"]["scf"],
        false
    );
}

#[test]
fn fallback_and_tc_metadata_cannot_be_overwritten() {
    let fixture = Fixture::new();
    fixture.write(
        "00001.json",
        &document(
            "plugin",
            json!({
                "future_method": {
                    "commit": {"seq": 7, "iteration": 2, "complete": true},
                    "commit_seq": 999,
                    "last_committed_row": 99,
                    "metadata_note": "bad",
                    "renderer": "bad",
                    "states": {"1": {"energy": -1.0}, "future": {"kept": true}},
                    "extra": {"states": {"raw": {"kept": true}}, "raw": true}
                },
                "tc_scf": {
                    "commit": {"seq": 7, "iteration": 2, "complete": true},
                    "commit_seq": 999,
                    "renderer": "bad",
                    "iteration": 1,
                    "wall_time_min": 1.0,
                    "converged": true
                }
            }),
        ),
    );
    let report = fixture.report(options());
    let methods = &only_run(&report)["methods"];
    let fallback = &methods["future_method"];
    assert_eq!(fallback["renderer"], "fallback");
    assert_eq!(fallback["commit_seq"], 7);
    assert_eq!(fallback["last_committed_row"], 2);
    assert!(fallback.get("metadata_note").is_none());
    assert_eq!(fallback["extra"]["raw"], true);
    assert_eq!(fallback["extra"]["states"]["raw"]["kept"], true);
    assert_eq!(fallback["extra"]["states"]["future"]["kept"], true);
    assert_eq!(methods["tc_scf"]["renderer"], "tc_scf");
    assert_eq!(methods["tc_scf"]["commit_seq"], 7);
    assert_eq!(methods["tc_scf"]["converged"], true);
}

#[test]
fn keyed_cipsi_histories_and_extended_tears_are_checked() {
    let fixture = Fixture::new();
    fixture.write(
        "00001.json",
        &document(
            "fci",
            json!({"cipsi": {
                "n_det": 2,
                "states": {"1": {"energy": -2.0, "s2": 0.5}},
                "history": {
                    "shape": [1, 2],
                    "energy": {"1": [-1.0], "2": [-2.0]},
                    "s2": {"1": [0.0], "2": [0.5]},
                    "n_det": {"1": 1, "2": 2}
                }
            }}),
        ),
    );
    let report = fixture.report(Options {
        history: HistoryMode::All,
        ..options()
    });
    let history = &only_run(&report)["methods"]["cipsi"]["history"];
    assert_eq!(history["row_count"], 2);
    assert_eq!(history["rows"][1]["states"][0]["energy"], -2.0);
    assert_eq!(history["rows"][1]["n_det"], 2);
    assert!(!has_issue(&report, "cipsi_history_scalar_type"));

    let fixture = Fixture::new();
    fixture.write(
        "00001.json",
        &document(
            "fci",
            json!({"cipsi": {
                "states": {"1": {"energy": -1.0, "s2": 0.5}},
                "history": {"shape": [1, 1], "energy": [-1.0], "s2": [0.0]}
            }}),
        ),
    );
    let report = fixture.report(options());
    assert!(report.consistency.iter().any(|issue| {
        issue.code == "cipsi_current_history_mismatch" && issue.path == "results.cipsi.states.1.s2"
    }));
}

#[test]
fn jsonl_scan_metadata_and_selection_diagnostics_are_accurate() {
    let fixture = Fixture::new();
    fixture.write(
        "00001.json",
        &document("scf", json!({"scf": {"energy": -1.0}})),
    );
    fixture.write(
        "00002.json",
        &document("fci", json!({"cipsi": {"algorithm": "deterministic"}})),
    );
    let report = fixture.report(Options {
        methods: vec!["cipsi".to_string()],
        format: OutputFormat::Jsonl,
        ..options()
    });
    assert_eq!(report.value["status"]["scan_run_count"], 2);
    let rendered = report.render().expect("JSONL");
    let line: Value =
        serde_json::from_str(rendered.lines().next().expect("line")).expect("JSONL line");
    assert_eq!(line["status"]["run_count"], 1);
    assert_eq!(line["status"]["scan_run_count"], 2);

    let error = summarize(
        &fixture.ezfio,
        Options {
            methods: vec!["does_not_exist".to_string()],
            ..options()
        },
    )
    .expect_err("unknown method");
    assert!(error.to_string().contains("no requested results method"));
    assert!(error.to_string().contains("results key"));
}

#[test]
fn null_and_missing_diagnostics_name_the_unavailable_side() {
    let fixture = Fixture::new();
    fixture.write(
        "00001.json",
        &document(
            "scf",
            json!({"scf": {
                "iteration": 1,
                "energy": null,
                "history": {"energy": [-1.0]}
            }}),
        ),
    );
    let report = fixture.report(options());
    let issue = report
        .consistency
        .iter()
        .find(|issue| issue.code == "scf_current_last_mismatch")
        .expect("mismatch");
    assert!(
        issue.message.contains("current energy is null"),
        "{}",
        issue.message
    );

    let fixture = Fixture::new();
    fixture.write(
        "00001.json",
        &document(
            "scf",
            json!({"scf": {"iteration": 1, "energy": -1.0, "history": {"energy": []}}}),
        ),
    );
    let report = fixture.report(options());
    assert!(has_issue(&report, "scf_history_empty"));
}

#[test]
fn output_publication_refuses_existing_non_input_and_preserves_inputs() {
    let fixture = Fixture::new();
    fixture.write(
        "00001.json",
        &document("scf", json!({"scf": {"energy": -1.0}})),
    );
    let input = fixture.ezfio.join("json/00001.json");
    let input_before = fs::read(&input).expect("input bytes");
    let root = fixture.ezfio.parent().expect("fixture root");
    let output = root.join("existing.txt");
    fs::write(&output, b"original").expect("existing output");

    let error = write_output(&fixture.ezfio, &output, b"replacement")
        .expect_err("existing non-input output is refused");
    assert!(matches!(error, Error::Output { .. }));
    assert_eq!(fs::read(&output).expect("unchanged output"), b"original");
    assert_eq!(fs::read(&input).expect("unchanged input"), input_before);
    assert!(
        fs::read_dir(root).expect("root entries").all(|entry| {
            let name = entry.expect("directory entry").file_name();
            !name.to_string_lossy().contains(".qp_summary.")
        }),
        "temporary output was not removed"
    );
}

#[cfg(unix)]
#[test]
fn output_no_replace_preserves_symlink_and_hardlink_targets() {
    use std::os::unix::fs::symlink;

    let fixture = Fixture::new();
    fixture.write(
        "00001.json",
        &document("scf", json!({"scf": {"energy": -1.0}})),
    );
    let input = fixture.ezfio.join("json/00001.json");
    let input_before = fs::read(&input).expect("input bytes");
    let root = fixture.ezfio.parent().expect("fixture root");
    let target = root.join("target.txt");
    fs::write(&target, b"original").expect("target bytes");
    let symlink_output = root.join("symlink-output.txt");
    symlink(&target, &symlink_output).expect("symlink output");
    let hardlink_output = root.join("hardlink-output.txt");
    fs::hard_link(&target, &hardlink_output).expect("hardlink output");

    for output in [&symlink_output, &hardlink_output] {
        write_output(&fixture.ezfio, output, b"replacement")
            .expect_err("existing alias is refused");
    }
    assert_eq!(fs::read(&target).expect("unchanged target"), b"original");
    assert_eq!(
        fs::read(&hardlink_output).expect("unchanged hardlink"),
        b"original"
    );
    assert!(
        symlink_output
            .symlink_metadata()
            .expect("symlink metadata")
            .file_type()
            .is_symlink()
    );
    assert_eq!(fs::read(&input).expect("unchanged input"), input_before);
}

#[test]
fn text_output_escapes_untrusted_control_characters() {
    let malicious = "bad\nforged\r\t\u{1b}[31m";
    let report = Report {
        value: json!({
            "selection": {"run": malicious, "history": "last", "merge": "never"},
            "runs": [{
                "file": malicious,
                "kind": malicious,
                "status": {"note": malicious},
                "notes": [malicious],
                "methods": {
                    "scf": {"history": {
                        "note": malicious,
                        "energy_semantics": malicious
                    }},
                    "method\nforged": {
                        "renderer": "fallback",
                        "value": malicious,
                        "key\nforged": malicious
                    }
                }
            }]
        }),
        consistency: vec![qp_json::Issue {
            severity: malicious.to_string(),
            code: "code".to_string(),
            file: malicious.to_string(),
            method: None,
            path: malicious.to_string(),
            message: malicious.to_string(),
        }],
        skipped: vec![qp_json::SkippedFile {
            file: malicious.to_string(),
            reason: malicious.to_string(),
        }],
        options: Options {
            format: OutputFormat::Text,
            ..Options::default()
        },
    };

    let text = report.render().expect("text report");
    assert!(!text.contains('\r'));
    assert!(!text.contains('\t'));
    assert!(!text.contains('\u{1b}'));
    assert!(text.contains("bad\\nforged\\r\\t\\u{1b}[31m"));
    assert!(text.contains("method\\nforged"));
    assert!(text.contains("key\\nforged"));
    assert!(text.starts_with("QP3 summary (qp_summary/1)\n"));
    assert!(text.contains("\nskipped files:\n"));
    assert!(text.contains("\nconsistency:\n"));
    assert!(
        text.bytes()
            .all(|byte| { byte == b'\n' || (b' '..=b'~').contains(&byte) })
    );
}
