use std::fs;
use std::path::{Path, PathBuf};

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

    fn root(&self) -> &Path {
        self._temp.path()
    }

    fn write(&self, name: &str, value: &Value) {
        let path = self.ezfio.join("json").join(name);
        fs::write(path, serde_json::to_vec(value).expect("fixture JSON")).expect("write fixture");
    }

    fn write_raw(&self, name: &str, contents: &str) {
        fs::write(self.ezfio.join("json").join(name), contents).expect("write raw fixture");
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

fn json_options() -> Options {
    Options {
        format: OutputFormat::Json,
        ..Options::default()
    }
}

fn only_run(report: &Report) -> &Value {
    &report.value["runs"][0]
}

fn assert_close(value: &Value, expected: f64) {
    let actual = value.as_f64().expect("numeric value");
    assert!(
        (actual - expected).abs() < 1.0e-12,
        "expected {expected}, found {actual}"
    );
}

#[test]
fn latest_all_named_and_lenient_skips_are_distinct() {
    let fixture = Fixture::new();
    fixture.write(
        "00001.json",
        &document("scf", json!({"scf": {"energy": -1.0}})),
    );
    fixture.write(
        "00002.json",
        &document("ks_scf", json!({"ks": {"one_e_energy": -2.0}})),
    );
    fixture.write_raw("00003.json", "{not json");
    fixture.write("00004.json", &json!({"schema": "other/9"}));
    fixture.write_raw("notes.json", "{}");

    let latest = fixture.report(json_options());
    assert_eq!(latest.value["runs"].as_array().map(Vec::len), Some(1));
    assert_eq!(only_run(&latest)["file"], "00002.json");
    assert!(
        latest.value["runs"][0]
            .get("methods")
            .unwrap()
            .get("scf")
            .is_none()
    );
    assert!(latest.value["skipped"].as_array().is_some_and(|items| {
        items.iter().any(|item| item["file"] == "00003.json")
            && items.iter().any(|item| item["file"] == "00004.json")
            && items.iter().any(|item| item["file"] == "notes.json")
    }));

    let all = fixture.report(Options {
        run: RunSelection::All,
        ..json_options()
    });
    let runs = all.value["runs"].as_array().expect("all runs");
    assert_eq!(runs.len(), 2);
    assert_eq!(runs[0]["file"], "00001.json");
    assert_eq!(runs[1]["file"], "00002.json");
    assert!(runs[0]["methods"].get("scf").is_some());
    assert!(runs[1]["methods"].get("ks").is_some());
    assert!(
        runs[1]["methods"].get("scf").is_none(),
        "runs are not merged"
    );

    let named = fixture.report(Options {
        run: RunSelection::Named("00001.json".to_string()),
        ..json_options()
    });
    assert_eq!(only_run(&named)["file"], "00001.json");
    let error = summarize(
        &fixture.ezfio,
        Options {
            run: RunSelection::Named("00003".to_string()),
            ..json_options()
        },
    )
    .expect_err("a named malformed document is strict");
    assert!(matches!(error, Error::Json { .. }));
}

#[test]
fn method_kind_filters_and_fci_diagnostic_are_explicit() {
    let fixture = Fixture::new();
    fixture.write(
        "00001.json",
        &document("fci", json!({"cipsi": {"algorithm": "deterministic"}})),
    );
    let error = summarize(
        &fixture.ezfio,
        Options {
            methods: vec!["fci".to_string()],
            ..json_options()
        },
    )
    .expect_err("fci is not a results method");
    let message = error.to_string();
    assert!(message.contains("fci is a run.kind"));
    assert!(message.contains("--method cipsi"));

    let selected = fixture.report(Options {
        methods: vec!["cipsi".to_string()],
        kinds: vec!["fci".to_string()],
        ..json_options()
    });
    assert!(only_run(&selected)["methods"].get("cipsi").is_some());
    let parsed = Options::from_strings(
        "00001.json",
        vec!["cipsi,scf".to_string(), "cipsi".to_string()],
        vec!["fci,pt2".to_string()],
        "all",
        "jsonl",
        false,
    )
    .expect("list parsing");
    assert_eq!(parsed.methods, vec!["cipsi", "scf"]);
    assert_eq!(parsed.kinds, vec!["fci", "pt2"]);
    assert_eq!(parsed.history, HistoryMode::All);
    assert_eq!(parsed.format, OutputFormat::Jsonl);
}

#[test]
fn scf_history_nulls_and_ascii_text_are_preserved() {
    let fixture = Fixture::new();
    fixture.write(
        "00001.json",
        &document(
            "scf",
            json!({"scf": {
                "iteration": 2,
                "energy": -2.0,
                "delta_energy": -0.1,
                "max_error_diis": 0.01,
                "level_shift": null,
                "dim_diis": 2,
                "converged": true,
                "history": {
                    "energy": [-1.0, -2.0],
                    "delta_energy": [0.2, -0.1],
                    "max_error_diis": [0.2, 0.01],
                    "level_shift": [null, null],
                    "dim_diis": [1, 2],
                    "converged": [false, true],
                    "epoch": [10, 11],
                    "wall_time": [1.0, 2.0],
                    "memory": [1.0, 1.1]
                }
            }}),
        ),
    );
    let report = fixture.report(Options {
        history: HistoryMode::All,
        ..json_options()
    });
    let history = &only_run(&report)["methods"]["scf"]["history"];
    assert_eq!(history["row_count"], 2);
    assert_eq!(history["rows"].as_array().map(Vec::len), Some(2));
    assert_eq!(history["rows"][1]["energy"], -2.0);
    assert!(history["rows"][0]["level_shift"].is_null());
    assert_eq!(only_run(&report)["methods"]["scf"]["converged"], true);

    let text_report = fixture.report(Options {
        history: HistoryMode::All,
        format: OutputFormat::Text,
        ..Options::default()
    });
    let text = text_report.render().expect("text");
    assert!(text.contains("level_shift=--"));
    assert!(
        text.bytes()
            .all(|byte| byte == b'\n' || (b' '..=b'~').contains(&byte))
    );

    let none = fixture.report(Options {
        history: HistoryMode::None,
        ..json_options()
    });
    assert!(
        only_run(&none)["methods"]["scf"]["history"]["rows"]
            .as_array()
            .is_some_and(Vec::is_empty)
    );
    assert!(only_run(&none)["methods"]["scf"]["history"]["last_row"].is_null());
}

#[test]
fn scf_history_aliases_and_one_sided_nulls_are_checked() {
    let fixture = Fixture::new();
    fixture.write(
        "00001.json",
        &document(
            "scf",
            json!({"scf": {
                "iteration": 2,
                "energy": -2.0,
                "dE": -0.1,
                "max_DIIS": 0.01,
                "dim_DIIS": 2,
                "converged": true,
                "history": {
                    "energy": [-1.0, -2.0],
                    "dE": [0.2, -0.1],
                    "max_DIIS": [0.2, 0.01],
                    "dim_DIIS": [1, 2],
                    "converged": [false, true]
                }
            }}),
        ),
    );
    let report = fixture.report(Options {
        history: HistoryMode::All,
        ..json_options()
    });
    let method = &only_run(&report)["methods"]["scf"];
    let row = &method["history"]["rows"][1];
    assert_eq!(row["dE"], -0.1);
    assert_eq!(row["max_DIIS"], 0.01);
    assert_eq!(row["dim_DIIS"], 2);
    assert!(method["history"]["extra"].get("dE").is_none());
    assert!(method["history"]["extra"].get("max_DIIS").is_none());
    assert!(method["history"]["extra"].get("dim_DIIS").is_none());
    assert!(!report.strict_failed(), "{:?}", report.consistency);

    for (current, last, expected_issues) in [
        (json!(null), json!(-2.0), 1),
        (json!(-2.0), json!(null), 1),
        (json!(null), json!(null), 0),
    ] {
        let fixture = Fixture::new();
        fixture.write(
            "00001.json",
            &document(
                "scf",
                json!({"scf": {
                    "iteration": 1,
                    "energy": current,
                    "history": {"energy": [last]}
                }}),
            ),
        );
        let report = fixture.report(json_options());
        let issues = report
            .consistency
            .iter()
            .filter(|issue| {
                issue.code == "scf_current_last_mismatch" && issue.path == "results.scf.energy"
            })
            .count();
        assert_eq!(issues, expected_issues, "{:?}", report.consistency);
    }
}

fn cipsi_document() -> Value {
    let mut document = document(
        "fci",
        json!({"cipsi": {
            "algorithm": "deterministic",
            "n_det": 120,
            "n_cfg": 60,
            "states": {
                "energy": [-10.1, -9.1],
                "s2": [0.0, 0.5],
                "pt2": [-0.2, -0.1],
                "pt2_err": [0.01, 0.02],
                "rpt2": [-0.3, -0.15],
                "variance": [0.4, 0.5],
                "extrapolated_energy": [-10.3, -9.25]
            },
            "history": {
                "shape": [2, 2],
                "energy": [-10.0, -9.0, -10.1, -9.1],
                "pt2": [-0.1, -0.1, -0.2, -0.1],
                "rpt2": [-0.2, -0.2, -0.3, -0.15],
                "variance": [0.3, 0.4, 0.4, 0.5],
                "pt2_err": [0.01, 0.01, 0.01, 0.02],
                "s2": [0.0, 0.0, 0.0, 0.5],
                "extrapolated_energy": [-10.2, -9.2, -10.3, -9.25],
                "n_det": [100, 120],
                "n_cfg": [50, 60],
                "epoch": [10, 11],
                "wall_time": [1.0, 2.0],
                "memory": [1.0, 1.1],
                "n_iter": 2,
                "n_iter_max": 8
            },
            "commit": {"seq": 7, "complete": true, "iteration": 1},
            "future_plugin": {"nested": [1, {"x": true}]}
        }}),
    );
    document["run"]["commit_seq"] = json!(7);
    document["run"]["commit"] = json!({
        "seq": 7,
        "iteration": 1,
        "complete": true
    });
    document
}

#[test]
fn cipsi_uses_state_fastest_rows_and_commit_metadata() {
    let fixture = Fixture::new();
    fixture.write("00001.json", &cipsi_document());
    let report = fixture.report(Options {
        history: HistoryMode::All,
        ..json_options()
    });
    let run = only_run(&report);
    let method = &run["methods"]["cipsi"];
    assert_eq!(method["states"][0]["energy"], -10.1);
    assert_eq!(method["states"][1]["energy"], -9.1);
    assert_eq!(method["states"][1]["excitation"], 1.0);
    assert_eq!(method["history"]["row_count"], 2);
    assert_eq!(method["history"]["rows"][0]["states"][0]["energy"], -10.0);
    assert_eq!(method["history"]["rows"][0]["states"][1]["energy"], -9.0);
    assert_eq!(method["history"]["rows"][1]["states"][0]["energy"], -10.1);
    assert_eq!(method["history"]["rows"][1]["n_det"], 120);
    assert_eq!(method["history"]["n_iter"], 2);
    assert_eq!(method["extra"]["future_plugin"]["nested"][1]["x"], true);
    assert_eq!(run["status"]["commit_seq"], 7);
    assert_eq!(run["status"]["last_committed_row"], 1);
    assert_eq!(run["status"]["completion"], true);
    assert!(report.consistency.is_empty(), "{:?}", report.consistency);

    let last = fixture.report(json_options());
    assert_eq!(
        only_run(&last)["methods"]["cipsi"]["history"]["rows"]
            .as_array()
            .map(Vec::len),
        Some(1)
    );
}

#[test]
fn nested_unknown_state_keys_are_retained() {
    for method in ["cipsi", "casscf"] {
        let fixture = Fixture::new();
        let raw = json!({
            "states": {
                "1": {"energy": -1.0, "future_state": {"kept": [1, 2]}},
                "2": {"energy": -0.5},
                "future_container": {"kept": true}
            }
        });
        let results = if method == "cipsi" {
            json!({"cipsi": raw})
        } else {
            json!({"casscf": raw})
        };
        let kind = if method == "cipsi" { "fci" } else { "casscf" };
        fixture.write("00001.json", &document(kind, results));
        let report = fixture.report(json_options());
        let method_value = &only_run(&report)["methods"][method];
        assert_eq!(
            method_value["states"][0]["future_state"]["kept"],
            json!([1, 2])
        );
        assert_eq!(
            method_value["extra"]["states"]["future_container"]["kept"],
            true
        );
    }

    let fixture = Fixture::new();
    fixture.write(
        "00001.json",
        &document(
            "casscf",
            json!({"symmetry": {"states": {
                "1": {"irrep": "Ag", "future_state": {"kept": true}},
                "future_container": {"irrep": "B1u"}
            }}}),
        ),
    );
    let report = fixture.report(json_options());
    let method = &only_run(&report)["methods"]["symmetry"];
    assert_eq!(method["states"][0]["future_state"]["kept"], true);
    assert_eq!(
        method["extra"]["states"]["future_container"]["irrep"],
        "B1u"
    );
}

#[test]
fn torn_and_partial_cipsi_documents_are_honest() {
    let fixture = Fixture::new();
    let mut torn = cipsi_document();
    torn["results"]["cipsi"]["states"]["energy"][1] = json!(-9.2);
    fixture.write("00001.json", &torn);
    let report = fixture.report(json_options());
    assert!(report.consistency.iter().any(|issue| {
        issue.severity == "error" && issue.code == "cipsi_current_history_mismatch"
    }));
    assert!(report.strict_failed());

    let partial = Fixture::new();
    partial.write(
        "00001.json",
        &document("pt2", json!({"cipsi": {"algorithm": "deterministic"}})),
    );
    let report = partial.report(json_options());
    assert_eq!(
        only_run(&report)["methods"]["cipsi"]["history"]["available"],
        false
    );
    assert!(!report.strict_failed());
}

#[test]
fn cipsi_tc_derives_plus_minus_values_and_preserves_energy_arrays() {
    let fixture = Fixture::new();
    fixture.write(
        "00001.json",
        &document(
            "fci_tc_bi_ortho",
            json!({"cipsi_tc": {
                "n_det": 120,
                "states": {"1": {
                    "energy": -5.0,
                    "pt2_plus": 0.1,
                    "pt2_minus": -0.3,
                    "pt2_plus_err": 0.03,
                    "pt2_minus_err": 0.02,
                    "extrapolated_energy": [-5.2, -5.1]
                }},
                "history": {
                    "shape": [1, 2],
                    "energy": [-4.9, -5.0],
                    "pt2_plus": [0.05, 0.1],
                    "pt2_minus": [-0.2, -0.3],
                    "pt2_plus_err": [0.02, 0.03],
                    "pt2_minus_err": [0.01, 0.02],
                    "n_det": [100, 120]
                }
            }}),
        ),
    );
    let report = fixture.report(Options {
        history: HistoryMode::All,
        ..json_options()
    });
    let method = &only_run(&report)["methods"]["cipsi_tc"];
    let state = &method["states"][0];
    assert_close(&state["pt2"], -0.2);
    assert_close(&state["pt2_abs"], 0.4);
    assert_close(
        &state["pt2_err"],
        (0.03_f64.powi(2) + 0.02_f64.powi(2)).sqrt(),
    );
    assert_eq!(state["extrapolated_energy"], json!([-5.2, -5.1]));
    assert_eq!(method["history"]["row_count"], 2);
    assert_close(&method["history"]["rows"][1]["states"][0]["pt2"], -0.2);
    assert_close(&method["history"]["rows"][1]["states"][0]["pt2_abs"], 0.4);
    assert!(!report.strict_failed(), "{:?}", report.consistency);
}

#[test]
fn short_cipsi_and_tc_series_suppress_unsupported_rows() {
    for method in ["cipsi", "cipsi_tc"] {
        let fixture = Fixture::new();
        let results = if method == "cipsi" {
            json!({"cipsi": {
                "states": {"energy": [-1.0, -0.5], "pt2": [-0.1, -0.1]},
                "history": {
                    "shape": [2, 3],
                    "energy": [-1.0, -0.5, -1.1, -0.6, -1.2, -0.7],
                    "pt2": [-0.1, -0.1]
                }
            }})
        } else {
            json!({"cipsi_tc": {
                "states": {"1": {
                    "energy": -1.0,
                    "pt2_plus": 0.1,
                    "pt2_minus": -0.2
                }},
                "history": {
                    "shape": [1, 3],
                    "energy": [-1.0, -1.1, -1.2],
                    "pt2_plus": [0.1],
                    "pt2_minus": [-0.2]
                }
            }})
        };
        let kind = if method == "cipsi" {
            "fci"
        } else {
            "fci_tc_bi_ortho"
        };
        fixture.write("00001.json", &document(kind, results));
        let report = fixture.report(Options {
            history: HistoryMode::All,
            ..json_options()
        });
        let history = &only_run(&report)["methods"][method]["history"];
        assert_eq!(history["row_count"], 1, "{method}");
        assert_eq!(
            history["rows"].as_array().map(Vec::len),
            Some(1),
            "{method}"
        );
        assert_eq!(history["last_row"]["row"], 0, "{method}");
        assert!(
            history["note"]
                .as_str()
                .is_some_and(|note| note.contains("suppressed"))
        );
        assert!(history["last_row"]["states"][0]["pt2"].is_number());
        let expected_issues = if method == "cipsi" { 1 } else { 2 };
        assert_eq!(
            report.consistency.len(),
            expected_issues,
            "{method}: {:?}",
            report.consistency
        );
        assert!(
            report
                .consistency
                .iter()
                .all(|issue| { issue.code == "cipsi_history_length_mismatch" })
        );
        assert!(!report.consistency.iter().any(|issue| {
            issue.code == "cipsi_current_history_mismatch"
                || issue.code == "cipsi_tc_current_history_mismatch"
        }));
    }
}

#[test]
fn casscf_mo_opt_symmetry_and_envelope_only_kinds_are_covered() {
    let fixture = Fixture::new();
    fixture.write(
        "00001.json",
        &document(
            "casscf",
            json!({
                "casscf": {
                    "iteration": 3,
                    "energy": -4.0,
                    "norm_grad": 0.2,
                    "converged": false,
                    "states": {
                        "energy": [-4.1, -3.9],
                        "energy_pt2": [-4.2, -4.0],
                        "pt2": [-0.1, -0.1]
                    }
                },
                "mo_opt": {
                    "iteration": 0,
                    "n_det": 100,
                    "energy_cipsi": -4.1,
                    "energy_opt": -4.2,
                    "delta_energy": -0.1
                },
                "symmetry": {
                    "group": "D2h",
                    "n_irrep": 8,
                    "states": {
                        "1": {"irrep": "Ag", "purity": 1.0},
                        "2": {"irrep": "B1u", "purity": 0.75}
                    }
                }
            }),
        ),
    );
    let report = fixture.report(json_options());
    let methods = &only_run(&report)["methods"];
    assert_eq!(
        methods["casscf"]["iteration_basis"],
        "1-based outer iteration"
    );
    assert_eq!(methods["casscf"]["states"][1]["energy_plus_pt2"], -4.0);
    assert_eq!(
        methods["mo_opt"]["iteration_basis"],
        "0-based orbital cycle"
    );
    assert_eq!(methods["mo_opt"]["cycle"], 0);
    assert_eq!(methods["symmetry"]["state_numbers"], json!([1, 2]));
    assert_eq!(methods["symmetry"]["states"][1]["irrep"], "B1u");

    for kind in [
        "scf",
        "ks_scf",
        "rs_ks_scf",
        "cis",
        "cisd",
        "fci",
        "pt2",
        "mrci",
        "casscf",
        "cipsi_orb_opt",
        "tc_scf",
        "fci_tc_bi_ortho",
    ] {
        let envelope = Fixture::new();
        envelope.write("00001.json", &document(kind, json!({})));
        let report = envelope.report(json_options());
        assert_eq!(only_run(&report)["kind"], kind);
        if kind == "cis" || kind == "cisd" {
            assert!(only_run(&report)["notes"].as_array().is_some_and(|notes| {
                notes.iter().any(|note| {
                    note.as_str()
                        .is_some_and(|text| text.contains("envelope only"))
                })
            }));
        }
    }
}

#[test]
fn davidson_tc_and_cipsi_tc_plugin_fields_survive() {
    let fixture = Fixture::new();
    fixture.write(
        "00001.json",
        &document(
            "fci_tc_bi_ortho",
            json!({
                "davidson": {
                    "calls": {
                        "0002": {
                            "algorithm": "retry", "n_state": 1, "epoch": 2,
                            "itertot": 4, "converged": false, "wall_time": 1.0,
                            "qp_stop": true
                        },
                        "0001": {
                            "algorithm": "hjj", "n_state": 2, "epoch": 1,
                            "shape": [2, 2], "iteration": [1, 1, 2, 2],
                            "energy": [-1.0, -0.9, -1.1, -1.0],
                            "residual": [0.2, 0.2, 0.1, 0.1],
                            "s2": [0.0, 0.5, 0.0, 0.5],
                            "itertot": 2, "converged": true, "wall_time": 2.0,
                            "future_call_field": {"kept": true}
                        },
                        "future_call": {"opaque": [1, 2]}
                    },
                    "qp_stop": false
                },
                "tc_scf": {
                    "iteration": 1, "scf_tc_energy": -6.0, "energy_1e": -5.0,
                    "energy_2e": -0.9, "energy_3e": -0.1, "ao_residual": 0.01,
                    "delta_energy": -0.01, "diis_error": 0.02, "level_shift": 0.0,
                    "diis_size": 2, "wall_time_min": 1.5, "saved": true,
                    "converged": true, "nested": {"array": [1, 2]}
                },
                "cipsi_tc": {
                    "n_det": 50, "n_cfg": 20, "n_csf": 10,
                    "states": {"1": {
                        "energy": -5.0, "s2": 0.0, "pt2": -0.2, "pt2_err": 0.01,
                        "pt2_minus": -0.3, "pt2_minus_err": 0.02,
                        "pt2_plus": 0.1, "pt2_plus_err": 0.03,
                        "pt2_abs": 0.4, "pt2_abs_err": 0.03,
                        "rpt2": -0.25, "rpt2_err": 0.01,
                        "extrapolated_energy": [-5.2, -5.1],
                        "future_state_field": [1, {"kept": true}]
                    }}
                },
                "future_method": {"nested": {"value": [1, 2, 3]}}
            }),
        ),
    );
    let report = fixture.report(Options {
        history: HistoryMode::All,
        ..json_options()
    });
    let methods = &only_run(&report)["methods"];
    let calls = methods["davidson"]["calls"].as_array().expect("calls");
    assert_eq!(calls.len(), 2);
    assert_eq!(calls[0]["call"], 1);
    assert_eq!(calls[1]["call"], 2);
    assert_eq!(calls[0]["history"]["rows"][0]["states"][1]["energy"], -0.9);
    assert_eq!(calls[0]["history"]["rows"][1]["states"][0]["energy"], -1.1);
    assert_eq!(calls[0]["extra"]["future_call_field"]["kept"], true);
    assert_eq!(calls[1]["qp_stop"], true);
    assert!(
        methods["davidson"]["unclassified_calls"]
            .get("future_call")
            .is_some()
    );
    assert_eq!(methods["tc_scf"]["wall_time_unit"], "minutes");
    assert_eq!(methods["tc_scf"]["fields"]["wall_time_min"], 1.5);
    assert_eq!(methods["tc_scf"]["extra"]["nested"]["array"], json!([1, 2]));
    let tc_state = &methods["cipsi_tc"]["states"][0];
    assert_eq!(tc_state["pt2_minus"], -0.3);
    assert_eq!(tc_state["pt2_plus"], 0.1);
    assert_eq!(tc_state["extrapolated_energy"], json!([-5.2, -5.1]));
    assert_eq!(tc_state["future_state_field"][1]["kept"], true);
    assert_eq!(methods["cipsi_tc"]["plugin"], "cipsi_tc_bi_ortho");
    assert_eq!(methods["future_method"]["renderer"], "fallback");
    assert_eq!(
        methods["future_method"]["nested"]["value"],
        json!([1, 2, 3])
    );
}

#[test]
fn output_is_atomic_and_never_overwrites_an_input() {
    let fixture = Fixture::new();
    fixture.write(
        "00001.json",
        &document("scf", json!({"scf": {"energy": -1.0}})),
    );
    let report = fixture.report(json_options());
    let bytes = report.render().expect("render").into_bytes();
    let output = fixture.root().join("summary.json");
    write_output(&fixture.ezfio, &output, &bytes).expect("atomic output");
    assert_eq!(fs::read(&output).expect("output bytes"), bytes);

    let input = fixture.ezfio.join("json/00001.json");
    let before = fs::read(&input).expect("input bytes");
    let error = write_output(&fixture.ezfio, &input, b"replacement").expect_err("refuse input");
    assert!(matches!(error, Error::OutputOverwritesInput { .. }));
    assert_eq!(fs::read(&input).expect("unchanged input"), before);

    fixture.write_raw("notes.json", "{}");
    let foreign = fixture.ezfio.join("json/notes.json");
    let error = write_output(&fixture.ezfio, &foreign, b"replacement")
        .expect_err("refuse foreign JSON input");
    assert!(matches!(error, Error::OutputOverwritesInput { .. }));
    assert_eq!(fs::read(&foreign).expect("unchanged foreign input"), b"{}");
}

#[test]
fn recorded_status_wins_over_conflicting_commit_completion() {
    let fixture = Fixture::new();
    let mut document = cipsi_document();
    document["run"]["status"] = json!("running");
    fixture.write("00001.json", &document);
    let report = fixture.report(json_options());
    let status = &only_run(&report)["status"];
    assert_eq!(status["recorded"], "running");
    assert_eq!(status["completion"], false);
    assert_eq!(status["commit"]["complete"], true);
}

#[test]
fn run_status_ignores_competing_method_commit_metadata() {
    let fixture = Fixture::new();
    let mut document = document(
        "fci",
        json!({
            "cipsi": {"commit": {"seq": 7, "iteration": 1, "complete": true}},
            "scf": {"commit": {"seq": 9, "iteration": 2, "complete": false}}
        }),
    );
    document["run"]["status"] = json!("running");
    document["run"]["commit_seq"] = json!(99);
    fixture.write("00001.json", &document);

    let report = fixture.report(json_options());
    let run = only_run(&report);
    assert_eq!(run["status"]["recorded"], "running");
    assert_eq!(run["status"]["commit_seq"], 99);
    assert_eq!(run["status"]["completion"], false);
    assert!(run["status"]["commit"].is_null());
    assert_eq!(run["methods"]["cipsi"]["commit_seq"], 7);
    assert_eq!(run["methods"]["scf"]["commit_seq"], 9);

    let filtered = fixture.report(Options {
        methods: vec!["cipsi".to_string()],
        ..json_options()
    });
    let status = &only_run(&filtered)["status"];
    assert_eq!(status["recorded"], "running");
    assert_eq!(status["commit_seq"], 99);
    assert_eq!(status["completion"], false);
    assert!(only_run(&filtered)["methods"].get("scf").is_none());
}

#[cfg(unix)]
#[test]
fn read_only_input_documents_are_not_modified() {
    use std::os::unix::fs::PermissionsExt;

    let fixture = Fixture::new();
    fixture.write(
        "00001.json",
        &document("scf", json!({"scf": {"energy": -1.0}})),
    );
    let input = fixture.ezfio.join("json/00001.json");
    let directory = fixture.ezfio.join("json");
    let before = fs::read(&input).expect("input bytes");
    let mut file_permissions = fs::metadata(&input).expect("input metadata").permissions();
    file_permissions.set_mode(0o444);
    fs::set_permissions(&input, file_permissions).expect("read-only file");
    let mut directory_permissions = fs::metadata(&directory)
        .expect("directory metadata")
        .permissions();
    directory_permissions.set_mode(0o555);
    fs::set_permissions(&directory, directory_permissions).expect("read-only directory");

    let output = fixture.root().join("readonly-summary.json");
    let report = fixture.report(json_options());
    write_output(
        &fixture.ezfio,
        &output,
        report.render().expect("render").as_bytes(),
    )
    .expect("output does not need input write permission");
    assert_eq!(fs::read(&input).expect("input bytes"), before);

    let mut directory_permissions = fs::metadata(&directory)
        .expect("directory metadata")
        .permissions();
    directory_permissions.set_mode(0o755);
    fs::set_permissions(&directory, directory_permissions).expect("restore directory");
    let mut file_permissions = fs::metadata(&input).expect("input metadata").permissions();
    file_permissions.set_mode(0o644);
    fs::set_permissions(&input, file_permissions).expect("restore file");
}

#[test]
fn scf_singleton_history_and_empty_series_are_explicit() {
    let singleton = Fixture::new();
    singleton.write(
        "00001.json",
        &document(
            "scf",
            json!({"scf": {
                "iteration": 1,
                "energy": -1.0,
                "history": {"energy": -1.0}
            }}),
        ),
    );
    let report = singleton.report(Options {
        history: HistoryMode::All,
        ..json_options()
    });
    let history = &only_run(&report)["methods"]["scf"]["history"];
    assert_eq!(history["row_count"], 1);
    assert_eq!(history["rows"].as_array().map(Vec::len), Some(1));
    assert_eq!(history["rows"][0]["energy"], -1.0);
    assert!(!report.strict_failed(), "{:?}", report.consistency);

    let empty = Fixture::new();
    empty.write(
        "00001.json",
        &document(
            "scf",
            json!({"scf": {
                "iteration": 0,
                "energy": null,
                "history": {"energy": []}
            }}),
        ),
    );
    let report = empty.report(Options {
        history: HistoryMode::All,
        ..json_options()
    });
    assert_eq!(
        only_run(&report)["methods"]["scf"]["history"]["row_count"],
        0
    );
    assert!(
        report
            .consistency
            .iter()
            .any(|issue| { issue.code == "scf_history_empty" })
    );
}

#[test]
fn cipsi_null_and_missing_current_history_transitions_are_checked() {
    for (current, last, expected) in [
        (json!({}), json!(1.0), 1),
        (json!(null), json!(1.0), 1),
        (json!(1.0), json!(null), 1),
        (json!(null), json!(null), 0),
        (json!({}), json!(null), 0),
    ] {
        let fixture = Fixture::new();
        let state = if current.is_object() {
            current
        } else {
            json!({"energy": current})
        };
        fixture.write(
            "00001.json",
            &document(
                "fci",
                json!({"cipsi": {
                    "states": {"1": state},
                    "history": {"shape": [1, 1], "energy": [last]}
                }}),
            ),
        );
        let report = fixture.report(json_options());
        let count = report
            .consistency
            .iter()
            .filter(|issue| issue.code == "cipsi_current_history_mismatch")
            .count();
        assert_eq!(count, expected, "{:?}", report.consistency);
    }

    // A row supported by another series still makes an absent energy value
    // visible to the current/history comparison.
    let fixture = Fixture::new();
    fixture.write(
        "00001.json",
        &document(
            "fci",
            json!({"cipsi": {
                "states": {"1": {"energy": -1.0}},
                "history": {"shape": [1, 1], "pt2": [0.1]}
            }}),
        ),
    );
    let report = fixture.report(json_options());
    assert!(report.consistency.iter().any(|issue| {
        issue.code == "cipsi_current_history_mismatch"
            && issue.path == "results.cipsi.states.1.energy"
    }));
}

#[test]
fn casscf_torn_state_arrays_have_exact_issue_counts() {
    let fixture = Fixture::new();
    fixture.write(
        "00001.json",
        &document(
            "casscf",
            json!({"casscf": {"states": {
                "1": {"energy": -1.0},
                "energy": [-1.0, -0.5],
                "pt2": [-0.1]
            }}}),
        ),
    );
    let report = fixture.report(json_options());
    assert_eq!(report.consistency.len(), 2, "{:?}", report.consistency);
    assert!(
        report
            .consistency
            .iter()
            .any(|issue| { issue.code == "mixed_state_snapshot" && issue.severity == "warning" })
    );
    assert!(
        report.consistency.iter().any(|issue| {
            issue.code == "state_array_length_mismatch" && issue.severity == "error"
        })
    );
    assert!(
        report
            .consistency
            .iter()
            .all(|issue| { issue.file == "00001.json" && issue.path == "results.casscf.states" })
    );
}

#[test]
fn ks_and_range_separated_ks_documents_render_their_decomposition() {
    for kind in ["ks_scf", "rs_ks_scf"] {
        let fixture = Fixture::new();
        fixture.write(
            "00001.json",
            &document(
                kind,
                json!({"ks": {
                    "one_e_energy": -1.0,
                    "two_e_energy": -0.5,
                    "exchange_dft": -0.2,
                    "correlation_dft": -0.1
                }}),
            ),
        );
        let report = fixture.report(json_options());
        let run = only_run(&report);
        assert_eq!(run["kind"], kind);
        assert_eq!(run["methods"]["ks"]["one_e_energy"], -1.0);
        assert_eq!(run["methods"]["ks"]["correlation_dft"], -0.1);
        assert!(!report.strict_failed(), "{:?}", report.consistency);
    }
}

#[test]
fn davidson_singleton_short_nested_and_empty_histories_are_bounded() {
    let singleton = Fixture::new();
    singleton.write(
        "00001.json",
        &document(
            "fci",
            json!({"davidson": {"calls": {"0001": {
                "n_state": 1,
                "shape": [1, 1],
                "iteration": 7,
                "energy": -1.0,
                "residual": 0.1,
                "s2": 0.0
            }}}}),
        ),
    );
    let report = singleton.report(Options {
        history: HistoryMode::All,
        ..json_options()
    });
    let call = &only_run(&report)["methods"]["davidson"]["calls"][0];
    assert_eq!(call["history"]["row_count"], 1);
    assert_eq!(call["history"]["rows"][0]["iteration"], 7);
    assert_eq!(
        call["history"]["rows"][0]["states"]
            .as_array()
            .map(Vec::len),
        Some(1)
    );
    assert!(!report.strict_failed(), "{:?}", report.consistency);

    let short = Fixture::new();
    short.write(
        "00001.json",
        &document(
            "fci",
            json!({"davidson": {"calls": {"0001": {
                "n_state": 2,
                "shape": [2, 3],
                "iteration": [1, 1],
                "energy": [-1.0, -0.9]
            }}}}),
        ),
    );
    let report = short.report(Options {
        history: HistoryMode::All,
        ..json_options()
    });
    let call = &only_run(&report)["methods"]["davidson"]["calls"][0];
    assert_eq!(call["history"]["row_count"], 1);
    assert_eq!(call["history"]["rows"].as_array().map(Vec::len), Some(1));
    assert!(
        call["history"]["note"]
            .as_str()
            .is_some_and(|note| note.contains("suppressed"))
    );
    assert!(
        report
            .consistency
            .iter()
            .any(|issue| { issue.code == "davidson_history_length_mismatch" })
    );

    let nested = Fixture::new();
    nested.write(
        "00001.json",
        &document(
            "fci",
            json!({"davidson": {"calls": {"0001": {
                "n_state": 2,
                "shape": [2, 3],
                "energy": [[-1.0, -0.9]]
            }}}}),
        ),
    );
    let report = nested.report(Options {
        history: HistoryMode::All,
        ..json_options()
    });
    let call = &only_run(&report)["methods"]["davidson"]["calls"][0];
    assert_eq!(call["history"]["row_count"], 1);
    assert!(
        report
            .consistency
            .iter()
            .any(|issue| { issue.code == "davidson_history_layout_mismatch" })
    );

    let malformed = Fixture::new();
    malformed.write(
        "00001.json",
        &document(
            "fci",
            json!({"davidson": {"calls": {"0001": {
                "n_state": 2,
                "shape": [2, 2],
                "energy": [[1.0, 2.0, 3.0]]
            }}}}),
        ),
    );
    let report = malformed.report(Options {
        history: HistoryMode::All,
        ..json_options()
    });
    assert_eq!(
        only_run(&report)["methods"]["davidson"]["calls"][0]["history"]["row_count"],
        0
    );
    assert!(
        report
            .consistency
            .iter()
            .any(|issue| { issue.code == "davidson_history_layout_mismatch" })
    );

    let empty = Fixture::new();
    empty.write(
        "00001.json",
        &document(
            "fci",
            json!({"davidson": {"calls": {"0001": {
                "n_state": 1,
                "energy": []
            }}}}),
        ),
    );
    let report = empty.report(Options {
        history: HistoryMode::All,
        ..json_options()
    });
    let history = &only_run(&report)["methods"]["davidson"]["calls"][0]["history"];
    assert_eq!(history["available"], true);
    assert_eq!(history["row_count"], 0);
    assert!(
        report
            .consistency
            .iter()
            .any(|issue| { issue.code == "davidson_history_empty" })
    );
}

#[test]
fn davidson_zero_and_huge_shapes_do_not_allocate_or_invent_rows() {
    for shape in [json!([0, 2]), json!([u64::MAX, 2])] {
        let fixture = Fixture::new();
        fixture.write(
            "00001.json",
            &document(
                "fci",
                json!({"davidson": {"calls": {"0001": {
                    "n_state": 2,
                    "shape": shape,
                    "energy": []
                }}}}),
            ),
        );
        let report = fixture.report(Options {
            history: HistoryMode::All,
            ..json_options()
        });
        let history = &only_run(&report)["methods"]["davidson"]["calls"][0]["history"];
        assert_eq!(history["row_count"], 0);
        assert_eq!(history["rows"].as_array().map(Vec::len), Some(0));
    }
}

#[test]
fn explicit_null_pt2_tot_derives_and_empty_cipsi_series_stay_bounded() {
    let fixture = Fixture::new();
    fixture.write(
        "00001.json",
        &document(
            "fci_tc_bi_ortho",
            json!({"cipsi_tc": {"states": {"1": {
                "energy": -5.0,
                "pt2_plus": 0.1,
                "pt2_minus": -0.3,
                "pt2_tot": null
            }}}}),
        ),
    );
    let report = fixture.report(json_options());
    let state = &only_run(&report)["methods"]["cipsi_tc"]["states"][0];
    assert_close(&state["pt2_tot"], -0.2);
    assert_close(&state["pt2"], -0.2);

    for method in ["cipsi", "cipsi_tc"] {
        let fixture = Fixture::new();
        let results = if method == "cipsi" {
            json!({"cipsi": {
                "states": {"1": {"energy": -1.0}},
                "history": {"energy": []}
            }})
        } else {
            json!({"cipsi_tc": {
                "states": {"1": {"energy": -1.0}},
                "history": {"energy": []}
            }})
        };
        let kind = if method == "cipsi" {
            "fci"
        } else {
            "fci_tc_bi_ortho"
        };
        fixture.write("00001.json", &document(kind, results));
        let report = fixture.report(Options {
            history: HistoryMode::All,
            ..json_options()
        });
        let history = &only_run(&report)["methods"][method]["history"];
        assert_eq!(history["available"], true, "{method}");
        assert_eq!(history["row_count"], 0, "{method}");
        assert!(
            report
                .consistency
                .iter()
                .any(|issue| { issue.code == "cipsi_history_empty" }),
            "{method}: {:?}",
            report.consistency
        );
    }
}

#[cfg(unix)]
#[test]
fn output_alias_protection_covers_symlinks_hardlinks_and_directory_symlinks() {
    use std::os::unix::fs::symlink;

    let fixture = Fixture::new();
    fixture.write(
        "00001.json",
        &document("scf", json!({"scf": {"energy": -1.0}})),
    );
    let input = fixture.ezfio.join("json/00001.json");
    let before = fs::read(&input).expect("input bytes");

    let symlink_output = fixture.root().join("symlink-output.json");
    symlink(&input, &symlink_output).expect("symlink output");
    let error = write_output(&fixture.ezfio, &symlink_output, b"replacement")
        .expect_err("symlink alias is refused");
    assert!(matches!(error, Error::OutputOverwritesInput { .. }));
    assert_eq!(fs::read(&input).expect("unchanged input"), before);

    let hardlink_output = fixture.root().join("hardlink-output.json");
    fs::hard_link(&input, &hardlink_output).expect("hardlink output");
    let error = write_output(&fixture.ezfio, &hardlink_output, b"replacement")
        .expect_err("hardlink alias is refused");
    assert!(matches!(error, Error::OutputOverwritesInput { .. }));
    assert_eq!(fs::read(&input).expect("unchanged input"), before);

    let directory_alias = fixture.root().join("json-alias");
    symlink(fixture.ezfio.join("json"), &directory_alias).expect("directory symlink");
    let directory_output = directory_alias.join("00001.json");
    let error = write_output(&fixture.ezfio, &directory_output, b"replacement")
        .expect_err("directory symlink alias is refused");
    assert!(matches!(error, Error::OutputOverwritesInput { .. }));
    assert_eq!(fs::read(&input).expect("unchanged input"), before);
}

#[test]
fn method_commit_metadata_and_last_row_fallbacks_are_explicit() {
    let fixture = Fixture::new();
    let mut document = document(
        "fci",
        json!({
            "cipsi": {"commit_seq": 41},
            "scf": {"commit": {"iteration": null, "history_length": 3}},
            "future": {"commit_seq": 43, "commit": {"history_length": 0}}
        }),
    );
    document["run"]["commit_seq"] = json!(99);
    document["run"]["commit"] = json!({
        "seq": 99,
        "iteration": null,
        "history_length": 3
    });
    fixture.write("00001.json", &document);

    let report = fixture.report(json_options());
    let run = only_run(&report);
    assert_eq!(run["methods"]["cipsi"]["commit_seq"], 41);
    assert_eq!(run["methods"]["scf"]["commit_seq"], 99);
    assert_eq!(run["methods"]["scf"]["last_committed_row"], 2);
    assert!(run["methods"]["future"]["last_committed_row"].is_null());
    assert_eq!(run["methods"]["future"]["commit_seq"], 43);
    assert_eq!(run["status"]["last_committed_row"], 2);

    document["run"]["commit"]["history_length"] = json!(0);
    fixture.write("00001.json", &document);
    let report = fixture.report(json_options());
    assert!(only_run(&report)["status"]["last_committed_row"].is_null());
}

#[test]
fn null_aliases_fall_through_without_hiding_tears_or_object_scalars() {
    let fixture = Fixture::new();
    fixture.write(
        "00001.json",
        &document(
            "fci",
            json!({
                "cipsi_tc": {"states": {"1": {
                    "energy": null, "Ev": -5.0,
                    "pt2_plus": 0.1, "pt2_minus": -0.3, "pt2_tot": null,
                    "pt2_abs": null, "pt2_abs_err": null,
                    "pt2_plus_err": 0.03, "pt2_minus_err": 0.02
                }}},
                "scf": {
                    "energy": null, "dE": -0.1,
                    "max_error_diis": null, "max_DIIS": 0.01
                }
            }),
        ),
    );
    let report = fixture.report(json_options());
    let methods = &only_run(&report)["methods"];
    let state = &methods["cipsi_tc"]["states"][0];
    assert_eq!(state["energy"], -5.0);
    assert_close(&state["pt2"], -0.2);
    assert_close(&state["pt2_tot"], -0.2);
    assert_close(&state["pt2_abs"], 0.4);
    assert_close(
        &state["pt2_abs_err"],
        (0.03_f64.powi(2) + 0.02_f64.powi(2)).sqrt(),
    );
    assert_close(&state["energy_plus_pt2"], -5.2);
    assert_eq!(methods["scf"]["dE"], -0.1);
    assert_eq!(methods["scf"]["max_error_diis"], 0.01);

    let fixture = Fixture::new();
    fixture.write(
        "00001.json",
        &document(
            "fci",
            json!({"cipsi": {
                "states": {"1": {"energy": null, "Ev": -1.0}},
                "history": {"shape": [1, 2], "energy": null, "Ev": [-1.0, -1.0]}
            }}),
        ),
    );
    let report = fixture.report(json_options());
    assert!(!report.consistency.iter().any(|issue| {
        issue.code == "cipsi_current_history_mismatch"
            && issue.path == "results.cipsi.states.1.energy"
    }));

    let fixture = Fixture::new();
    fixture.write(
        "00001.json",
        &document(
            "fci",
            json!({"cipsi": {
                "states": {"energy": null, "Ev": [-1.0, -2.0]},
                "history": {"shape": [2, 1], "energy": [-1.0, -2.0]}
            }}),
        ),
    );
    let report = fixture.report(Options {
        history: HistoryMode::All,
        ..json_options()
    });
    assert!(
        !report
            .consistency
            .iter()
            .any(|issue| issue.code == "cipsi_current_history_mismatch")
    );

    let fixture = Fixture::new();
    fixture.write(
        "00001.json",
        &document(
            "scf",
            json!({"scf": {
                "energy": {"bad": 1},
                "history": {"energy": {"bad": 2}}
            }}),
        ),
    );
    let report = fixture.report(json_options());
    let method = &only_run(&report)["methods"]["scf"];
    assert!(method["energy"].is_null());
    assert_eq!(method["history"]["row_count"], 0);
    assert!(
        report
            .consistency
            .iter()
            .any(|issue| { issue.code == "scf_scalar_type" && issue.path == "results.scf.energy" })
    );
    assert!(report.consistency.iter().any(|issue| {
        issue.code == "scf_history_scalar_type" && issue.path == "results.scf.history.energy"
    }));
}

#[test]
fn run_convergence_falls_back_and_reports_disagreement() {
    let fixture = Fixture::new();
    fixture.write(
        "00001.json",
        &document(
            "scf",
            json!({
                "scf": {"converged": null, "reported_converged": true},
                "cipsi": {"converged": false, "reported_converged": true},
                "ks": {"converged": true, "reported_converged": true}
            }),
        ),
    );
    let report = fixture.report(json_options());
    let status = &only_run(&report)["status"];
    assert_eq!(status["numerical_convergence"]["scf"], true);
    assert_eq!(status["numerical_convergence"]["cipsi"], false);
    assert_eq!(status["numerical_convergence"]["ks"], true);
    assert!(report.consistency.iter().any(|issue| {
        issue.code == "convergence_disagreement"
            && issue.file == "00001.json"
            && issue.method.as_deref() == Some("cipsi")
            && issue.path == "results.cipsi.converged"
    }));
}

#[test]
fn davidson_invalid_null_and_retained_calls_are_diagnosed() {
    let fixture = Fixture::new();
    fixture.write(
        "00001.json",
        &document(
            "fci",
            json!({"davidson": {"calls": {
                "0001": {
                    "n_state": "bad", "shape": [1, 1], "energy": [-1.0]
                },
                "0002": {
                    "n_state": 1, "shape": [1, 2],
                    "energy": null, "residual": null
                },
                "0003": {"n_state": 1, "energy": null}
            }}}),
        ),
    );
    let report = fixture.report(Options {
        history: HistoryMode::All,
        ..json_options()
    });
    let calls = &only_run(&report)["methods"]["davidson"]["calls"];
    assert_eq!(calls[0]["history"]["row_count"], 1);
    assert_eq!(calls[1]["history"]["row_count"], 0);
    assert_eq!(calls[2]["history"]["row_count"], 0);
    assert_eq!(calls[1]["history"]["available"], false);
    assert!(report.consistency.iter().any(|issue| {
        issue.code == "davidson_state_count_invalid"
            && issue.path == "results.davidson.calls.0001.n_state"
    }));
    assert!(
        !report
            .consistency
            .iter()
            .any(|issue| issue.code == "davidson_history_scalar_type")
    );

    for calls in [json!(null), json!("bad"), json!({"future": {"opaque": 1}})] {
        let fixture = Fixture::new();
        fixture.write(
            "00001.json",
            &document("fci", json!({"davidson": {"calls": calls}})),
        );
        let report = fixture.report(json_options());
        let method = &only_run(&report)["methods"]["davidson"];
        assert!(method.get("note").is_none(), "{method}");
    }
}

#[test]
fn ambiguous_and_huge_histories_are_bounded_and_diagnosed() {
    let fixture = Fixture::new();
    fixture.write(
        "00001.json",
        &document(
            "fci",
            json!({"davidson": {"calls": {"0001": {
                "n_state": 2, "shape": [2, 2],
                "energy": [[1.0, 2.0], [3.0, 4.0]]
            }}}}),
        ),
    );
    let report = fixture.report(Options {
        history: HistoryMode::All,
        ..json_options()
    });
    assert!(
        report
            .consistency
            .iter()
            .any(|issue| issue.code == "davidson_history_layout_ambiguous")
    );

    let fixture = Fixture::new();
    fixture.write(
        "00001.json",
        &document(
            "fci",
            json!({"davidson": {"calls": {"0001": {
                "n_state": u64::MAX, "shape": [u64::MAX, 1], "energy": []
            }}}}),
        ),
    );
    let report = fixture.report(Options {
        history: HistoryMode::All,
        ..json_options()
    });
    let history = &only_run(&report)["methods"]["davidson"]["calls"][0]["history"];
    assert_eq!(history["row_count"], 0);
    assert_eq!(history["rows"].as_array().map(Vec::len), Some(0));
}

#[test]
fn object_histories_and_sparse_state_numbers_are_not_invented() {
    let fixture = Fixture::new();
    fixture.write(
        "00001.json",
        &document(
            "fci",
            json!({"cipsi": {
                "history": {"shape": [1, 2], "energy": {
                    "1": [-1.0], "2": [-2.0]
                }}
            }}),
        ),
    );
    let report = fixture.report(Options {
        history: HistoryMode::All,
        ..json_options()
    });
    let history = &only_run(&report)["methods"]["cipsi"]["history"];
    assert_eq!(history["row_count"], 2);
    assert_eq!(history["rows"][1]["states"][0]["energy"], -2.0);

    let fixture = Fixture::new();
    fixture.write(
        "00001.json",
        &document(
            "fci",
            json!({"cipsi": {
                "history": {"energy": {"1": [-1.0], "2": [-2.0]}}
            }}),
        ),
    );
    let report = fixture.report(Options {
        history: HistoryMode::All,
        ..json_options()
    });
    let history = &only_run(&report)["methods"]["cipsi"]["history"];
    assert_eq!(history["row_count"], 2);
    assert_eq!(history["rows"][1]["states"][0]["energy"], -2.0);

    let fixture = Fixture::new();
    fixture.write(
        "00001.json",
        &document(
            "fci",
            json!({"cipsi": {
                "states": {
                    "2": {"energy": -2.0},
                    "4": {"energy": -4.0}
                },
                "history": {"shape": [3, 1], "energy": [-1.0, -2.0, -4.0]}
            }}),
        ),
    );
    let report = fixture.report(Options {
        history: HistoryMode::All,
        ..json_options()
    });
    let states = &only_run(&report)["methods"]["cipsi"]["history"]["rows"][0]["states"];
    let numbers: Vec<_> = states
        .as_array()
        .expect("history states")
        .iter()
        .map(|state| state["state"].as_u64().expect("state number"))
        .collect();
    assert_eq!(numbers, vec![1, 2, 4]);
}

#[test]
fn square_cipsi_history_layout_is_explicitly_ambiguous() {
    let fixture = Fixture::new();
    fixture.write(
        "00001.json",
        &document(
            "fci",
            json!({"cipsi": {
                "states": {"1": {"energy": -1.0}, "2": {"energy": -2.0}},
                "history": {"shape": [2, 2], "energy": [[1.0, 2.0], [3.0, 4.0]]}
            }}),
        ),
    );
    let report = fixture.report(Options {
        history: HistoryMode::All,
        ..json_options()
    });
    assert!(
        report
            .consistency
            .iter()
            .any(|issue| issue.code == "cipsi_history_layout_ambiguous")
    );
}

#[test]
fn cipsi_huge_declared_shape_uses_bounded_current_lookup() {
    let fixture = Fixture::new();
    fixture.write(
        "00001.json",
        &document(
            "fci",
            json!({"cipsi": {
                "states": {"1": {"energy": -1.0}},
                "history": {"shape": [100_000_000, 1], "energy": [-1.0]}
            }}),
        ),
    );
    let report = fixture.report(Options {
        history: HistoryMode::All,
        ..json_options()
    });
    let history = &only_run(&report)["methods"]["cipsi"]["history"];
    assert_eq!(history["row_count"], 1);
    assert_eq!(history["rows"].as_array().map(Vec::len), Some(1));
    assert_eq!(
        history["rows"][0]["states"].as_array().map(Vec::len),
        Some(1)
    );
    assert!(
        report
            .consistency
            .iter()
            .any(|issue| { issue.code == "cipsi_state_count_mismatch" })
    );
    assert!(
        report
            .consistency
            .iter()
            .any(|issue| { issue.code == "cipsi_history_length_mismatch" })
    );
}

#[test]
fn incomplete_shapeless_cipsi_histories_are_diagnosed() {
    for history in [
        json!({"energy": [-1.0]}),
        json!({"energy": {"1": [-1.0], "2": [-2.0]}}),
    ] {
        let fixture = Fixture::new();
        fixture.write(
            "00001.json",
            &document(
                "fci",
                json!({"cipsi": {
                    "states": {
                        "1": {"energy": -1.0},
                        "2": {"energy": -2.0}
                    },
                    "history": history
                }}),
            ),
        );
        let report = fixture.report(Options {
            history: HistoryMode::All,
            ..json_options()
        });
        let rendered = &only_run(&report)["methods"]["cipsi"]["history"];
        assert_eq!(rendered["available"], true);
        assert_eq!(rendered["row_count"], 0);
        assert!(
            report.consistency.iter().any(|issue| {
                issue.code == "cipsi_history_length_mismatch"
                    && issue.path == "results.cipsi.history.energy"
            }),
            "{:?}",
            report.consistency
        );
    }

    let fixture = Fixture::new();
    fixture.write(
        "00001.json",
        &document(
            "fci",
            json!({"cipsi": {
                "states": {
                    "1": {"energy": -1.0},
                    "2": {"energy": -2.0}
                },
                "history": {"energy": {"1": [-1.0, -2.0], "2": [-3.0]}}
            }}),
        ),
    );
    let report = fixture.report(Options {
        history: HistoryMode::All,
        ..json_options()
    });
    assert_eq!(
        only_run(&report)["methods"]["cipsi"]["history"]["row_count"],
        1
    );
    assert!(report.consistency.iter().any(|issue| {
        issue.code == "cipsi_history_length_mismatch"
            && issue.path == "results.cipsi.history.energy"
    }));

    let fixture = Fixture::new();
    fixture.write(
        "00001.json",
        &document(
            "fci",
            json!({"cipsi": {
                "states": {
                    "1": {"energy": -1.0},
                    "2": {"energy": -2.0}
                },
                "history": {"energy": {"1": [-1.0, -2.0], "3": [-3.0, -4.0]}}
            }}),
        ),
    );
    let report = fixture.report(Options {
        history: HistoryMode::All,
        ..json_options()
    });
    assert_eq!(
        only_run(&report)["methods"]["cipsi"]["history"]["row_count"],
        1
    );
    assert!(report.consistency.iter().any(|issue| {
        issue.code == "cipsi_history_length_mismatch"
            && issue.path == "results.cipsi.history.energy"
    }));
}

#[test]
fn cipsi_tc_null_tears_use_recorded_values_consistently() {
    let fixture = Fixture::new();
    fixture.write(
        "00001.json",
        &document(
            "fci_tc_bi_ortho",
            json!({"cipsi_tc": {
                "states": {"1": {
                    "energy": -5.0,
                    "pt2_plus": 0.1, "pt2_minus": -0.3, "pt2_tot": null,
                    "pt2_abs": null,
                    "pt2_plus_err": 0.03, "pt2_minus_err": 0.02,
                    "pt2_abs_err": null
                }},
                "history": {
                    "shape": [1, 1],
                    "energy": [-5.0],
                    "pt2_plus": [0.1], "pt2_minus": [-0.3], "pt2_tot": [-0.2],
                    "pt2_abs": [0.4],
                    "pt2_plus_err": [0.03], "pt2_minus_err": [0.02],
                    "pt2_abs_err": [(0.03_f64.powi(2) + 0.02_f64.powi(2)).sqrt()]
                }
            }}),
        ),
    );
    let report = fixture.report(Options {
        history: HistoryMode::All,
        ..json_options()
    });
    let method = &only_run(&report)["methods"]["cipsi_tc"];
    let state = &method["states"][0];
    assert_close(&state["pt2_tot"], -0.2);
    assert_close(&state["pt2_abs"], 0.4);
    assert_close(
        &state["pt2_abs_err"],
        (0.03_f64.powi(2) + 0.02_f64.powi(2)).sqrt(),
    );
    for key in ["pt2_tot", "pt2_abs", "pt2_abs_err"] {
        assert!(
            report.consistency.iter().any(|issue| {
                issue.code == "cipsi_tc_current_history_mismatch"
                    && issue.path == format!("results.cipsi_tc.states.1.{key}")
            }),
            "missing {key} tear: {:?}",
            report.consistency
        );
    }
}

#[test]
fn cipsi_tc_null_and_absent_fields_have_consistent_tears() {
    let fixture = Fixture::new();
    fixture.write(
        "00001.json",
        &document(
            "fci_tc_bi_ortho",
            json!({"cipsi_tc": {
                "states": {"1": {
                    "energy": -5.0,
                    "pt2_plus": 0.1, "pt2_minus": -0.3, "pt2_tot": null,
                    "pt2_abs": null,
                    "pt2_plus_err": 0.03, "pt2_minus_err": 0.02,
                    "pt2_abs_err": null
                }},
                "history": {
                    "shape": [1, 1],
                    "energy": [-5.0],
                    "pt2_plus": [0.1], "pt2_minus": [-0.3],
                    "pt2_plus_err": [0.03], "pt2_minus_err": [0.02]
                }
            }}),
        ),
    );
    let report = fixture.report(Options {
        history: HistoryMode::All,
        ..json_options()
    });
    assert!(
        !report
            .consistency
            .iter()
            .any(|issue| issue.code == "cipsi_tc_current_history_mismatch"),
        "{:?}",
        report.consistency
    );
}
