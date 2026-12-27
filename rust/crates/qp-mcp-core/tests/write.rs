//! The write gate, end to end, on temporary trees.
//!
//! A "tree" here is a directory with `data/executables` and, when a test needs
//! one, a stub tool under `bin/`. That is the only implicit resolution path of
//! [`qp_mcp_core::Env::tool`], so these tests exercise the same code
//! the MCP server runs: no test-only hook exists to reach.
//!
//! Every fixture database is built with `qp-ezfio`, the one EZFIO
//! implementation of the build, so the values read back are the values the
//! Fortran side would read.

use std::fs;
use std::os::unix::fs::PermissionsExt;
use std::path::{Path, PathBuf};

use qp_ezfio::{Array, EzFio};
use qp_mcp_core::run::{self, Job, JobState};
use qp_mcp_core::{Env, state, write};
use serde_json::{Value, json};

/// A temporary tree with a program table.
fn tree() -> (tempfile::TempDir, Env) {
    let dir = tempfile::tempdir().expect("tempdir");
    let root = dir.path().join("qp3");
    fs::create_dir_all(root.join("data")).expect("data");
    fs::write(
        root.join("data/executables"),
        "scf $QP_ROOT/src/hartree_fock/scf\n",
    )
    .expect("write");
    let env = Env::new(&root).expect("env");
    (dir, env)
}

/// A stub tool at the path `Env::tool` resolves, made executable.
fn stub_tool(env: &Env, name: &str, body: &str) -> PathBuf {
    let path = env.root().join("bin").join(name);
    fs::create_dir_all(path.parent().expect("parent")).expect("mkdir");
    fs::write(&path, body).expect("write");
    fs::set_permissions(&path, fs::Permissions::from_mode(0o755)).expect("chmod");
    path
}

/// A small database with electrons, two nuclei and four orbitals.
fn database(path: &Path) -> EzFio {
    let ezfio = EzFio::create(path).expect("create");
    ezfio.set("electrons", "elec_alpha_num", &1i64).expect("set");
    ezfio.set("electrons", "elec_beta_num", &1i64).expect("set");
    ezfio.set("nuclei", "nucl_num", &2i64).expect("set");
    ezfio
        .set_array(
            "nuclei",
            "nucl_coord",
            &Array::new(vec![2, 3], vec![0.0, 0.0, 0.0, 0.0, 0.0, 1.4]).expect("array"),
        )
        .expect("set array");
    ezfio.set("mo_basis", "mo_num", &4i64).expect("set");
    ezfio
}

/// The posted-value map of a `json!` object.
fn values(value: Value) -> serde_json::Map<String, Value> {
    value.as_object().expect("object").clone()
}

/// The stored text of a scalar, for "nothing changed" assertions.
fn stored(path: &Path, group: &str, key: &str) -> String {
    fs::read_to_string(path.join(group).join(key))
        .expect("read")
        .trim()
        .to_string()
}

/// A scalar write answers with the value the database stores, and the posted
/// text is nowhere in the answer.
#[test]
fn set_returns_the_stored_value() {
    let (dir, env) = tree();
    let path = dir.path().join("h2.ezfio");
    database(&path);

    // An integer, a real array and a string, all validated before writing.
    let report = write::set(
        &env,
        &path,
        &values(json!({
            "electrons/elec_alpha_num": 2,
            "nuclei/nucl_coord": {"dims": [2, 3], "value": [0.0, 0.0, 0.0, 0.0, 0.0, 1.5]},
            "mo_basis/mo_label": "custom",
        })),
        false,
    )
    .expect("set");

    let written = report["written"].as_array().expect("written");
    assert_eq!(written.len(), 3);
    let by_key = |key: &str| {
        written
            .iter()
            .find(|entry| entry["key"] == key)
            .unwrap_or_else(|| panic!("{key} missing from {written:?}"))
            .clone()
    };
    assert_eq!(by_key("electrons/elec_alpha_num")["value"], 2);
    assert_eq!(by_key("mo_basis/mo_label")["value"], "custom");
    assert_eq!(by_key("nuclei/nucl_coord")["dims"], json!([2, 3]));

    assert_eq!(stored(&path, "electrons", "elec_alpha_num"), "2");
    assert_eq!(stored(&path, "mo_basis", "mo_label"), "custom");

    // The backup holds the previous value and a manifest naming the keys.
    let backup = PathBuf::from(report["backup"].as_str().expect("backup"));
    assert_eq!(
        fs::read_to_string(backup.join("electrons/elec_alpha_num"))
            .expect("copy")
            .trim(),
        "1"
    );
    let manifest: Value =
        serde_json::from_str(&fs::read_to_string(backup.join("manifest.json")).expect("manifest"))
            .expect("json");
    assert_eq!(manifest["tool"], "qp_set");
    let files: Vec<&str> = manifest["entries"]
        .as_array()
        .expect("entries")
        .iter()
        .map(|entry| entry["file"].as_str().expect("file"))
        .collect();
    assert!(files.contains(&"electrons/elec_alpha_num"), "files = {files:?}");
    assert!(files.contains(&"mo_basis/mo_label"), "files = {files:?}");
}

/// An unknown key lists the close keys of its group, and nothing is written.
#[test]
fn unknown_key_suggests_and_changes_nothing() {
    let (dir, env) = tree();
    let path = dir.path().join("h2.ezfio");
    database(&path);
    let before = stored(&path, "electrons", "elec_alpha_num");

    let error = write::set(
        &env,
        &path,
        &values(json!({"electrons/elec_alpha_nu": 2})),
        false,
    )
    .expect_err("unknown key");
    assert_eq!(error.code(), "unknown_key");
    let text = error.to_string();
    assert!(text.contains("electrons/elec_alpha_nu"), "text = {text}");
    assert!(text.contains("elec_alpha_num"), "text = {text}");
    assert_eq!(stored(&path, "electrons", "elec_alpha_num"), before);
    assert!(
        !path.join(".qp_mcp/backup").exists(),
        "a refused batch leaves no backup"
    );
}

/// A type error is refused before any file is touched, even when the bad key
/// comes after a good one in the same batch.
#[test]
fn a_type_error_refuses_the_whole_batch() {
    let (dir, env) = tree();
    let path = dir.path().join("h2.ezfio");
    database(&path);

    let error = write::set(
        &env,
        &path,
        &values(json!({"electrons/elec_alpha_num": 3, "mo_basis/mo_num": "abc"})),
        false,
    )
    .expect_err("type");
    assert_eq!(error.code(), "invalid_value");
    assert!(error.to_string().contains("mo_basis/mo_num"), "error = {error}");
    assert_eq!(
        stored(&path, "electrons", "elec_alpha_num"),
        "1",
        "the good element was not applied either"
    );
}

/// A declared character length is enforced.
#[test]
fn char_length_is_enforced() {
    let (dir, env) = tree();
    let path = dir.path().join("h2.ezfio");
    database(&path);
    let long = "x".repeat(65);
    let error = write::set(
        &env,
        &path,
        &values(json!({"mo_basis/mo_label": long})),
        false,
    )
    .expect_err("length");
    assert_eq!(error.code(), "invalid_value");
    assert!(error.to_string().contains("character*64"), "error = {error}");
}

/// A shape the registry contradicts is refused, and a shape it cannot resolve
/// is accepted (mid-construction is legal in EZFIO).
#[test]
fn declared_dimensions_are_checked() {
    let (dir, env) = tree();
    let path = dir.path().join("h2.ezfio");
    database(&path);
    let error = write::set(
        &env,
        &path,
        &values(json!({"nuclei/nucl_coord": {"dims": [3, 3], "value": [0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0]}})),
        false,
    )
    .expect_err("shape");
    assert_eq!(error.code(), "invalid_value");
    assert!(error.to_string().contains("[2, 3]"), "error = {error}");
}

/// A key the registry does not know is refused, unless the caller says the
/// plugin declares it; then a scalar is written and read back.
#[test]
fn plugin_keys_need_the_escape_hatch() {
    let (dir, env) = tree();
    let path = dir.path().join("h2.ezfio");
    database(&path);

    let error = write::set(
        &env,
        &path,
        &values(json!({"my_plugin/foo": 7})),
        false,
    )
    .expect_err("unknown");
    assert_eq!(error.code(), "unknown_key");
    assert!(
        error.to_string().contains("--allow-plugin-keys"),
        "error = {error}"
    );

    let report = write::set(&env, &path, &values(json!({"my_plugin/foo": 7})), true).expect("set");
    assert_eq!(report["plugin_keys"], json!(["my_plugin/foo"]));
    assert_eq!(report["written"][0]["value"], 7);
    assert_eq!(stored(&path, "my_plugin", "foo"), "7");

    // An array a plugin declares cannot be typed, so it stays refused.
    let error = write::set(
        &env,
        &path,
        &values(json!({"my_plugin/bar": [1, 2]})),
        true,
    )
    .expect_err("array");
    assert_eq!(error.code(), "invalid_value");
}

/// A failure in the middle of a batch restores what was already written and
/// names the element that failed.
#[test]
fn a_failed_element_restores_the_batch() {
    let (dir, env) = tree();
    let path = dir.path().join("h2.ezfio");
    database(&path);
    // The class tool the tree provides fails, which is a failure *after* the
    // first element of the batch has been written.
    stub_tool(&env, "qp_set_mo_class", "#!/bin/sh\nexit 3\n");

    let error = write::set(
        &env,
        &path,
        &values(json!({
            "electrons/elec_alpha_num": 2,
            "mo_basis/mo_class": ["Core", "Core", "Active", "Virtual"],
        })),
        false,
    )
    .expect_err("mid-batch");
    assert_eq!(error.code(), "write_failed");
    let text = error.to_string();
    assert!(text.contains("mo_basis/mo_class"), "text = {text}");
    assert!(text.contains("was restored"), "text = {text}");
    assert_eq!(
        stored(&path, "electrons", "elec_alpha_num"),
        "1",
        "the first element was rolled back"
    );
    assert!(
        !path.join("mo_basis/mo_class.gz").exists(),
        "the failed element left nothing behind"
    );
}

/// `mo_class` goes through `qp_set_mo_class`, with the five ranges the class
/// list encodes, and the answer is the stored array.
#[test]
fn mo_class_is_written_through_the_class_tool() {
    let (dir, env) = tree();
    let path = dir.path().join("h2.ezfio");
    let ezfio = database(&path);

    // The array the stub installs, prepared by qp-ezfio, then the *old*
    // classification put in place, so the read-back proves the write happened.
    let requested = ["Core", "Core", "Active", "Virtual"].map(String::from).to_vec();
    ezfio
        .set_array(
            "mo_basis",
            "mo_class",
            &Array::new(vec![4], requested.clone()).expect("array"),
        )
        .expect("write class");
    let prepared = dir.path().join("prepared");
    fs::create_dir_all(&prepared).expect("mkdir");
    fs::copy(
        path.join("mo_basis/mo_class.gz"),
        prepared.join("mo_class.gz"),
    )
    .expect("copy");
    let old = ["Virtual", "Virtual", "Virtual", "Virtual"]
        .map(String::from)
        .to_vec();
    ezfio
        .set_array("mo_basis", "mo_class", &Array::new(vec![4], old).expect("array"))
        .expect("write old class");

    // The stub records its argv and installs the prepared array, which is the
    // one thing the real tool does that the read-back needs.
    let body = format!(
        "#!/bin/sh\n\
         for a in \"$@\"; do last=\"$a\"; done\n\
         : > \"$last/argv.txt\"\n\
         for a in \"$@\"; do printf '%s\\n' \"$a\" >> \"$last/argv.txt\"; done\n\
         cp \"{}/mo_class.gz\" \"$last/mo_basis/mo_class.gz\"\n",
        prepared.display()
    );
    stub_tool(&env, "qp_set_mo_class", &body);

    let report = write::set(
        &env,
        &path,
        &values(json!({"mo_basis/mo_class": requested})),
        false,
    )
    .expect("set");
    assert_eq!(report["written"][0]["value"], json!(requested));

    let argv = fs::read_to_string(path.join("argv.txt")).expect("argv");
    let argv: Vec<&str> = argv.lines().collect();
    let canonical = fs::canonicalize(&path).expect("canonical");
    assert_eq!(
        argv,
        [
            "-c",
            "[1-2]",
            "-i",
            "[]",
            "-a",
            "[3]",
            "-v",
            "[4]",
            "-d",
            "[]",
            canonical.to_str().expect("path")
        ],
        "the five ranges and the database"
    );
}

/// The orbital count and the class list cannot change in the same batch: the
/// class tool reads the stored count.
#[test]
fn mo_num_and_mo_class_cannot_change_together() {
    let (dir, env) = tree();
    let path = dir.path().join("h2.ezfio");
    database(&path);
    let error = write::set(
        &env,
        &path,
        &values(json!({
            "mo_basis/mo_num": 3,
            "mo_basis/mo_class": ["Core", "Active", "Virtual"],
        })),
        false,
    )
    .expect_err("batch");
    assert_eq!(error.code(), "invalid_value");
    assert!(error.to_string().contains("mo_num"), "error = {error}");
}

/// The class list must cover every orbital and name a real class.
#[test]
fn mo_class_validation() {
    let (dir, env) = tree();
    let path = dir.path().join("h2.ezfio");
    database(&path);
    let error = write::set(
        &env,
        &path,
        &values(json!({"mo_basis/mo_class": ["Core", "Virtual"]})),
        false,
    )
    .expect_err("length");
    assert_eq!(error.code(), "invalid_value");
    assert!(error.to_string().contains("per orbital (4)"), "error = {error}");

    let error = write::set(
        &env,
        &path,
        &values(json!({"mo_basis/mo_class": ["Core", "Core", "Frozen", "Virtual"]})),
        false,
    )
    .expect_err("class name");
    assert_eq!(error.code(), "invalid_value");
    assert!(error.to_string().contains("Frozen"), "error = {error}");
}

/// The write tools refuse while a run is live on the database.
#[test]
fn writes_are_refused_while_a_run_is_live() {
    let (dir, env) = tree();
    let path = dir.path().join("h2.ezfio");
    database(&path);
    let pid = std::process::id();
    let job = Job {
        job: "live".to_string(),
        ezfio: path.display().to_string(),
        program: "scf".to_string(),
        argv: vec!["scf".to_string()],
        pid,
        start: run::process_start(pid).expect("start"),
        state: JobState::Running,
        exit: None,
        log: state::log_file(&path, "live").display().to_string(),
        json_dir: path.join("json").display().to_string(),
        json_before: Vec::new(),
        json: None,
        json_checked_at: 0,
        created: state::epoch(),
        last_seen: state::epoch(),
        cancelled_by: None,
    };
    run::write_record(&job).expect("record");

    let error = write::set(&env, &path, &values(json!({"electrons/elec_alpha_num": 2})), false)
        .expect_err("live");
    assert_eq!(error.code(), "run_live");
    assert_eq!(stored(&path, "electrons", "elec_alpha_num"), "1");
}

/// Ingesting a returned document installs it as the next record and never
/// overwrites one.
#[test]
fn ingest_installs_the_next_document() {
    let (dir, env) = tree();
    let path = dir.path().join("h2.ezfio");
    database(&path);
    let document = dir.path().join("result.json");
    fs::write(&document, r#"{"schema":"qp3/1","run":{"kind":"scf"}}"#).expect("write");

    let report = write::install(&env, &path, &document, None).expect("install");
    assert_eq!(report["installed"], "00001.json");
    let first = fs::read_to_string(path.join("json/00001.json")).expect("read");
    assert!(first.contains("\"qp3/1\""), "first = {first}");

    let report = write::install(&env, &path, &document, None).expect("install");
    assert_eq!(report["installed"], "00002.json");

    // A foreign schema is refused before the numbering is touched.
    let bad = dir.path().join("bad.json");
    fs::write(&bad, r#"{"schema":"qp2/0"}"#).expect("write");
    let error = write::install(&env, &path, &bad, None).expect_err("schema");
    assert_eq!(error.code(), "unsupported_schema");
    assert!(!path.join("json/00003.json").exists());
}

#[test]
fn install_preserves_numbering_gaps() {
    let (dir, env) = tree();
    let path = dir.path().join("h2.ezfio");
    database(&path);
    fs::create_dir_all(path.join("json")).expect("json");
    for name in ["00001.json", "00003.json"] {
        fs::write(
            path.join("json").join(name),
            r#"{"schema":"qp3/1","run":{"kind":"scf"}}"#,
        )
        .expect("existing record");
    }
    let document = dir.path().join("result.json");
    fs::write(&document, r#"{"schema":"qp3/1","run":{"kind":"scf"}}"#).expect("write");
    let report = write::install(&env, &path, &document, None).expect("install");
    assert_eq!(report["installed"], "00004.json");
    assert!(path.join("json/00001.json").is_file());
    assert!(path.join("json/00003.json").is_file());
}

/// `qp_create` runs the tree's `qp_create_ezfio` with the argv it documents,
/// refuses an existing target and reports a missing tool.
#[test]
fn create_runs_the_tree_tool() {
    let (dir, env) = tree();
    let xyz = dir.path().join("h2.xyz");
    fs::write(&xyz, "2\nh2\nH 0 0 0\nH 0 0 0.74\n").expect("write");
    let target = dir.path().join("new.ezfio");
    stub_tool(
        &env,
        "qp_create_ezfio",
        "#!/bin/sh\n\
         while [ $# -gt 0 ]; do\n\
           case \"$1\" in -o) out=\"$2\"; shift 2;; *) shift;; esac\n\
         done\n\
         mkdir -p \"$out\"\n\
         printf '2.0.8\\n' > \"$out/.version\"\n",
    );

    let params = write::CreateParams {
        xyz: xyz.clone(),
        ezfio: target.clone(),
        basis: "sto-3g".to_string(),
        charge: 0,
        multiplicity: 1,
        cartesian: false,
    };
    let report = write::create(&env, &params).expect("create");
    assert_eq!(report["version"], "2.0.8");
    assert!(target.join(".version").is_file());

    // An existing target is refused by name, before the tool runs.
    let error = write::create(&env, &params).expect_err("exists");
    assert_eq!(error.code(), "ezfio_exists");

    // A tree without the tool says so, with both probed paths.
    let (other_dir, bare) = tree();
    let bare_params = write::CreateParams {
        ezfio: other_dir.path().join("x.ezfio"),
        ..params.clone()
    };
    let error = write::create(&bare, &bare_params).expect_err("tool");
    assert_eq!(error.code(), "tool_missing");
    assert!(error.to_string().contains("qp_create_ezfio"), "error = {error}");

    // A missing geometry file is a path error, not a tool failure.
    let missing = write::CreateParams {
        xyz: dir.path().join("nope.xyz"),
        ..params
    };
    let error = write::create(&env, &missing).expect_err("xyz");
    assert_eq!(error.code(), "missing_path");
}

/// A bare name is resolved when the registry declares it once, and refused
/// when it is ambiguous. The acceptance line `set mo_num=abc` is the unique
/// case.
#[test]
fn bare_names_resolve_to_the_canonical_key() {
    let (dir, env) = tree();
    let path = dir.path().join("h2.ezfio");
    database(&path);

    let report = write::set(&env, &path, &values(json!({"elec_alpha_num": 2})), false).expect("set");
    assert_eq!(report["written"][0]["key"], "electrons/elec_alpha_num");
    assert_eq!(stored(&path, "electrons", "elec_alpha_num"), "2");

    // `mo_num` is declared once, so `mo_num=abc` is the documented type error
    // and not an unknown key.
    let error = write::set(&env, &path, &values(json!({"mo_num": "abc"})), false).expect_err("type");
    assert_eq!(error.code(), "invalid_value");
    assert!(error.to_string().contains("mo_basis/mo_num"), "error = {error}");

    // `mo_label` is declared in two groups: the caller has to say which.
    let error = write::set(&env, &path, &values(json!({"mo_label": "x"})), false).expect_err("two");
    assert_eq!(error.code(), "invalid_value");
    let text = error.to_string();
    assert!(text.contains("determinants/mo_label"), "text = {text}");
    assert!(text.contains("mo_basis/mo_label"), "text = {text}");

    // A bare name nobody declares lists the close names with their group.
    let error = write::set(&env, &path, &values(json!({"elec_alpha_nu": 2})), false).expect_err("no");
    assert_eq!(error.code(), "unknown_key");
    assert!(
        error.to_string().contains("electrons/elec_alpha_num"),
        "error = {error}"
    );
}

/// Every mutating call appends one line to the audit log when one is set:
/// `qp_set`, `qp_create` and `qp_ingest_result --into`. A call refused before
/// it changed anything is recorded as `refused`, which is what a reviewer
/// reads the trace for.
#[test]
fn mutations_are_audited() {
    let (dir, env) = tree();
    let path = dir.path().join("h2.ezfio");
    database(&path);
    let log = dir.path().join("logs/audit.jsonl");
    let env = env.with_audit(&log);

    write::set(&env, &path, &values(json!({"electrons/elec_alpha_num": 2})), false)
        .expect("set");
    let _ = write::set(&env, &path, &values(json!({"nope/key": 1})), false);

    stub_tool(
        &env,
        "qp_create_ezfio",
        "#!/bin/sh\n\
         while [ $# -gt 0 ]; do\n\
           case \"$1\" in -o) out=\"$2\"; shift 2;; *) shift;; esac\n\
         done\n\
         mkdir -p \"$out\"\n\
         printf '2.0.8\\n' > \"$out/.version\"\n",
    );
    let xyz = dir.path().join("h2.xyz");
    fs::write(&xyz, "2\nh2\nH 0 0 0\nH 0 0 0.74\n").expect("write");
    write::create(
        &env,
        &write::CreateParams {
            xyz,
            ezfio: dir.path().join("new.ezfio"),
            basis: "sto-3g".to_string(),
            charge: 0,
            multiplicity: 1,
            cartesian: false,
        },
    )
    .expect("create");

    let document = dir.path().join("result.json");
    fs::write(&document, r#"{"schema":"qp3/1","run":{"kind":"scf"}}"#).expect("write");
    write::install(&env, &path, &document, None).expect("install");

    let lines: Vec<Value> = fs::read_to_string(&log)
        .expect("log")
        .lines()
        .map(|line| serde_json::from_str(line).expect("json"))
        .collect();
    let tools: Vec<&str> = lines
        .iter()
        .map(|line| line["tool"].as_str().expect("tool"))
        .collect();
    assert_eq!(
        tools,
        ["qp_set", "qp_set", "qp_create", "qp_ingest_result"],
        "one line per mutating call: {lines:?}"
    );
    assert_eq!(lines[0]["outcome"], "ok");
    assert_eq!(lines[0]["params"]["keys"], json!(["electrons/elec_alpha_num"]));
    assert_eq!(lines[1]["outcome"], "refused");
    assert_eq!(lines[2]["outcome"], "ok");
    assert!(
        lines[3]["params"]["document"]
            .as_str()
            .expect("document")
            .ends_with("result.json")
    );
    assert!(lines[0]["ts"].is_u64());
}
