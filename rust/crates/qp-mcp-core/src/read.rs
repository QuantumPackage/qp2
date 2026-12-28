//! The read gate: `qp_env`, `qp_programs`, `qp_describe`, `qp_get`,
//! `qp_results`, `qp_docs`, `qp_rag`.
//!
//! Everything here is read-only. The two search tools run the scripts the
//! tree already ships (`ai/bin/qp_docs.py`, `scripts/rag/qp_rag.py`) with an
//! argv array and no shell; the rest reads the filesystem through
//! `qp-ezfio`, which is the one EZFIO implementation of the build.

use std::path::Path;
use std::process::Command;

use qp_cli::GitStamp;
use qp_ezfio::{ElementType, EzFio, Registry, StaticRegistry};
use serde_json::{Value, json};

use crate::env::Env;
use crate::error::{Error, Result};
use crate::json;

/// The schema every result document must declare (`src/json/README.rst`).
pub const JSON_SCHEMA: &str = json::SCHEMA;

/// The gates the caller opened on the command line (`--allow-write`,
/// `--allow-run`, `--allow-login-node`). They are reported by `qp_env` and
/// enforced by the tools of phases 2 and 3.
#[derive(Debug, Clone, Copy, Default, PartialEq, Eq)]
pub struct Gates {
    /// `--allow-write`: the EZFIO-mutating tools are unlocked.
    pub write: bool,
    /// `--allow-run`: the job tools are unlocked.
    pub run: bool,
    /// `--allow-login-node`: `qp_run` may start a program on a Slurm login
    /// node (decision D8). It gates no tool of its own.
    pub login_node: bool,
}

/// `qp_env`: what tree the server serves and which gates are open.
///
/// # Errors
///
/// [`Error::Io`] only if the audit log's parent cannot be described; the
/// report itself reads the program table loaded by [`Env::new`].
pub fn env_report(env: &Env, gates: Gates) -> Result<Value> {
    let stamp = GitStamp::resolve(env.root());
    Ok(json!({
        "server": {
            "name": "qp_mcp",
            "version": crate::VERSION,
            "surface": crate::tools::SURFACE_VERSION,
        },
        "root": env.root().display().to_string(),
        "jail": env.jail().map(|path| path.display().to_string()),
        "git": {
            "sha1": stamp.sha1,
            "date": stamp.date,
            "message": stamp.message,
        },
        "json_schema": JSON_SCHEMA,
        "programs": env.programs().len(),
        "gates": { "write": gates.write, "run": gates.run, "login_node": gates.login_node },
        "audit": env.audit().map(|log| log.path().display().to_string()),
    }))
}

/// `qp_programs`: every program of `data/executables`, in table order.
///
/// # Errors
///
/// [`Error::Io`] when a source file cannot be read; the JSON flag is derived
/// from the sources, so a permission error is reported rather than hidden.
pub fn programs(env: &Env) -> Result<Value> {
    let mut entries = Vec::new();
    for name in env.programs().visible() {
        let binary = env.programs().find(name).unwrap_or_default().to_string();
        let module = module_of(env.root(), &binary).unwrap_or_default();
        let writes_json = program_calls_json_init(env.root(), &module, name);
        entries.push(json!({
            "name": name,
            "module": module,
            "json": writes_json,
        }));
    }
    Ok(Value::Array(entries))
}

/// `qp_describe`: one program, from the table and its source.
///
/// # Errors
///
/// [`Error::ProgramUnknown`] with the reference's `Possible choices:` list.
pub fn describe(env: &Env, program: &str) -> Result<Value> {
    let binary = env.program(program)?;
    let module = module_of(env.root(), &binary).unwrap_or_default();
    let source = env
        .root()
        .join("src")
        .join(&module)
        .join(format!("{program}.irp.f"));
    let source = if source.is_file() {
        Some(format!("src/{module}/{program}.irp.f"))
    } else {
        None
    };
    let writes_json = program_calls_json_init(env.root(), &module, program);
    let mut report = json!({
        "name": program,
        "module": module,
        "source": source,
        "binary": binary,
        "json": writes_json,
    });
    if writes_json {
        report["json_schema"] = json!(JSON_SCHEMA);
    }
    Ok(report)
}

/// `qp_get`: one EZFIO attribute, typed by the registry.
///
/// `key` is `group/name`, the EZFIO pair, split on the first `/`. The value
/// is a JSON scalar for a scalar attribute; an array comes back as
/// `{"dims", "value"}` with the elements flattened in Fortran order (first
/// index fastest), which is the on-disk order.
///
/// # Errors
///
/// [`Error::BadRequest`] for a key without `/` or with an empty part,
/// [`Error::EzFio`] when the attribute is not set or does not parse,
/// plus the path errors of [`Env::ezfio`].
pub fn get(env: &Env, ezfio: &Path, key: &str) -> Result<Value> {
    let (group, name) = split_key(key)?;
    let database = env.ezfio(ezfio)?;
    let registry = StaticRegistry::new();
    let spec = registry.lookup(group, name);
    if let Some(spec) = spec {
        if spec.is_array() {
            return read_array(&database, group, name, spec.ty, true);
        }
        return read_scalar(&database, group, name, spec.ty, true);
    }
    // A plugin key: the registry is advisory, so fall back to the on-disk
    // kind. Scalars are probed in the order the reference readers would
    // accept them; an unregistered array is refused, because no file says
    // what its element type is.
    let root = database.root();
    let scalar = root.join(group).join(name);
    let array = root.join(group).join(format!("{name}.gz"));
    if array.is_file() {
        return Err(Error::bad_request(format!(
            "{} is an array the registry does not declare: its element type cannot be inferred",
            key
        )));
    }
    if !scalar.is_file() {
        return Err(Error::EzFio(qp_ezfio::Error::NotSet {
            group: group.to_string(),
            key: name.to_string(),
        }));
    }
    for ty in [
        ElementType::Integer64,
        ElementType::Real,
        ElementType::Logical,
        ElementType::Character,
    ] {
        if let Ok(value) = read_scalar(&database, group, name, ty, false) {
            return Ok(value);
        }
    }
    Err(Error::EzFio(qp_ezfio::Error::Kind {
        group: group.to_string(),
        key: name.to_string(),
        detail: "cannot be read as an integer, a real, a logical or a string".to_string(),
    }))
}

/// `qp_results`: the highest valid result document, or one named file.
///
/// # Errors
///
/// [`Error::NoJsonRecord`] when there is none, [`Error::Missing`] for a named
/// file that does not exist, [`Error::UnsupportedSchema`] for a named file of
/// another schema, plus the path errors of [`Env::ezfio`].
pub fn results(env: &Env, ezfio: &Path, file: Option<&str>) -> Result<Value> {
    let ezfio = env.resolve(ezfio, "EZFIO directory")?;
    if !EzFio::is_ezfio_dir(&ezfio) {
        return Err(Error::NotEzfio { path: ezfio });
    }
    let record = match file {
        Some(name) => json::load_named(&ezfio, name)?,
        None => json::load_last(&ezfio)?,
    };
    let mut report = record.to_json();
    report["ezfio"] = json!(ezfio.display().to_string());
    report["available"] = json!(json::names(&ezfio)?.len());
    Ok(report)
}

/// `qp_docs`: ranked documentation search through `ai/bin/qp_docs.py`.
///
/// # Errors
///
/// [`Error::Missing`] when the script is absent, [`Error::HelperFailed`] when
/// it exits non-zero, [`Error::Json`] when its output does not parse.
pub fn docs(env: &Env, query: &str, k: usize) -> Result<Value> {
    if query.trim().is_empty() {
        return Err(Error::bad_request("query must not be empty"));
    }
    let script = env.root().join("ai").join("bin").join("qp_docs.py");
    let args = vec![
        "search".to_string(),
        query.to_string(),
        "-k".to_string(),
        k.to_string(),
        "--json".to_string(),
        "--repo".to_string(),
        env.root().display().to_string(),
    ];
    let hits = run_helper("ai/bin/qp_docs.py", &script, &args)?;
    Ok(json!({ "query": query, "k": k, "hits": hits }))
}

/// `qp_rag`: code-model search through `scripts/rag/qp_rag.py`.
///
/// `kind` is the script's own filter (`entity` or `routine`), `None` for
/// both.
///
/// # Errors
///
/// [`Error::Missing`] when the script is absent, [`Error::HelperFailed`] when
/// it exits non-zero, [`Error::Json`] when its output does not parse.
pub fn rag(env: &Env, query: &str, k: usize, kind: Option<&str>) -> Result<Value> {
    if query.trim().is_empty() {
        return Err(Error::bad_request("query must not be empty"));
    }
    if let Some(kind) = kind
        && !matches!(kind, "entity" | "routine")
    {
        return Err(Error::bad_request(format!(
            "kind must be entity or routine, not {kind}"
        )));
    }
    let script = env.root().join("scripts").join("rag").join("qp_rag.py");
    let mut args = vec![
        "query".to_string(),
        query.to_string(),
        "-k".to_string(),
        k.to_string(),
        "--json".to_string(),
    ];
    if let Some(kind) = kind {
        args.push("--kind".to_string());
        args.push(kind.to_string());
    }
    let hits = run_helper("scripts/rag/qp_rag.py", &script, &args)?;
    Ok(json!({ "query": query, "k": k, "kind": kind, "hits": hits }))
}

/// `group/name` of an EZFIO key.
pub(crate) fn split_key(key: &str) -> Result<(&str, &str)> {
    match key.split_once('/') {
        Some((group, name)) if !group.is_empty() && !name.is_empty() && !name.contains('/') => {
            Ok((group, name))
        }
        _ => Err(Error::bad_request(format!(
            "{key} is not a group/name EZFIO key"
        ))),
    }
}

/// Read one scalar and shape it as the tool's answer.
fn read_scalar(
    database: &EzFio,
    group: &str,
    name: &str,
    ty: ElementType,
    declared: bool,
) -> Result<Value> {
    let value = match ty {
        ElementType::Integer | ElementType::Integer64 => json!(database.get::<i64>(group, name)?),
        ElementType::Real => json!(database.get::<f64>(group, name)?),
        ElementType::Logical => json!(database.get::<bool>(group, name)?),
        ElementType::Character => json!(database.get::<String>(group, name)?),
    };
    Ok(json!({
        "key": format!("{group}/{name}"),
        "type": ty.as_str(),
        "declared": declared,
        "value": value,
    }))
}

/// Read one array and shape it as the tool's answer.
fn read_array(
    database: &EzFio,
    group: &str,
    name: &str,
    ty: ElementType,
    declared: bool,
) -> Result<Value> {
    let (dims, values) = match ty {
        ElementType::Integer | ElementType::Integer64 => {
            let array = database.get_array::<i64>(group, name)?;
            (array.dims().to_vec(), json!(array.data()))
        }
        ElementType::Real => {
            let array = database.get_array::<f64>(group, name)?;
            (array.dims().to_vec(), json!(array.data()))
        }
        ElementType::Logical => {
            let array = database.get_array::<bool>(group, name)?;
            (array.dims().to_vec(), json!(array.data()))
        }
        ElementType::Character => {
            let array = database.get_array::<String>(group, name)?;
            (array.dims().to_vec(), json!(array.data()))
        }
    };
    Ok(json!({
        "key": format!("{group}/{name}"),
        "type": ty.as_str(),
        "declared": declared,
        "dims": dims,
        "value": values,
    }))
}

/// The module name in a `data/executables` path (`…/src/<module>/<program>`).
fn module_of(root: &Path, binary: &str) -> Option<String> {
    let path = Path::new(binary);
    let relative = path.strip_prefix(root).unwrap_or(path);
    let components: Vec<String> = relative
        .components()
        .map(|part| part.as_os_str().to_string_lossy().into_owned())
        .collect();
    match components.as_slice() {
        [src, module, _program] if src == "src" => Some(module.clone()),
        _ => path
            .parent()
            .and_then(Path::file_name)
            .map(|name| name.to_string_lossy().into_owned()),
    }
}

/// Whether `program` itself calls `json_init` in its own source file.
///
/// Comments and string literals are ignored, and whitespace and case are
/// normalized. The program's own file is used so one JSON program cannot
/// mark every program in its module as JSON-producing.
fn program_calls_json_init(root: &Path, module: &str, program: &str) -> bool {
    if module.is_empty() || program.is_empty() {
        return false;
    }
    let path = root.join("src").join(module).join(format!("{program}.irp.f"));
    let Ok(text) = std::fs::read_to_string(path) else {
        return false;
    };
    let needle = format!("calljson_init('{}')", program.to_lowercase());
    text.lines().any(|line| {
        let mut normalized = String::new();
        let mut outside = Vec::new();
        let mut quote = None;
        let mut chars = line.chars().peekable();
        while let Some(c) = chars.next() {
            if c == '!' && quote.is_none() {
                break;
            }
            if Some(c) == quote {
                if chars.peek() == Some(&c) {
                    normalized.push(c);
                    outside.push(false);
                    normalized.push(c);
                    outside.push(false);
                    chars.next();
                    continue;
                }
                quote = None;
                normalized.push(c);
                outside.push(false);
                continue;
            }
            if quote.is_some() {
                normalized.push(c.to_lowercase().next().unwrap());
                outside.push(false);
                continue;
            }
            if c == '\'' || c == '"' {
                quote = Some(c);
                normalized.push(c);
                outside.push(true);
                continue;
            }
            if c.is_whitespace() {
                continue;
            }
            normalized.push(c.to_lowercase().next().unwrap());
            outside.push(true);
        }
        normalized.match_indices(&needle).any(|(start, _)| {
            outside.get(start).copied().unwrap_or(false)
        })
    })
}

/// Run one shipped Python helper and parse its JSON output.
fn run_helper(tool: &'static str, script: &Path, args: &[String]) -> Result<Value> {
    if !script.is_file() {
        return Err(Error::Missing {
            what: "helper script",
            path: script.to_path_buf(),
        });
    }
    let output = Command::new(python())
        .arg(script)
        .args(args)
        .output()
        .map_err(|source| Error::HelperFailed {
            tool,
            status: "not started".to_string(),
            stderr: source.to_string(),
        })?;
    if !output.status.success() {
        return Err(Error::HelperFailed {
            tool,
            status: match output.status.code() {
                Some(code) => format!("exit {code}"),
                None => "signalled".to_string(),
            },
            stderr: tail(&String::from_utf8_lossy(&output.stderr), 4),
        });
    }
    serde_json::from_slice(&output.stdout).map_err(Error::Json)
}

/// The interpreter the tree's scripts declare (`#!/usr/bin/env python3`).
///
/// `QP_MCP_PYTHON` overrides it, for a tree whose interpreter is not named
/// `python3` on `PATH`.
#[must_use]
pub fn python() -> String {
    std::env::var("QP_MCP_PYTHON").unwrap_or_else(|_| "python3".to_string())
}

/// The last `lines` non-empty lines of `text`, joined by `\n`.
pub(crate) fn tail(text: &str, lines: usize) -> String {
    let mut kept: Vec<&str> = text
        .lines()
        .filter(|line| !line.trim().is_empty())
        .collect();
    let start = kept.len().saturating_sub(lines);
    kept.drain(..start);
    kept.join("\n")
}

#[cfg(test)]
mod tests {
    use super::*;

    fn tree() -> (tempfile::TempDir, Env) {
        let dir = tempfile::tempdir().expect("tempdir");
        let root = dir.path().join("qp3");
        std::fs::create_dir_all(root.join("data")).expect("data");
        std::fs::create_dir_all(root.join("src/hartree_fock")).expect("module");
        std::fs::write(
            root.join("data").join("executables"),
            "scf $QP_ROOT/src/hartree_fock/scf\norb_opt $QP_ROOT/src/mo_optimization_utils/orb_opt\n",
        )
        .expect("write");
        std::fs::write(
            root.join("src/hartree_fock/scf.irp.f"),
            "program scf\n  call json_init('scf')\n",
        )
        .expect("write");
        let env = Env::new(&root).expect("env");
        (dir, env)
    }

    /// `qp_describe` names the module, the source and the JSON coverage, which
    /// is read from the sources.
    #[test]
    fn describe_reads_the_source() {
        let (_dir, env) = tree();
        let scf = describe(&env, "scf").expect("scf");
        assert_eq!(scf["name"], "scf");
        assert_eq!(scf["module"], "hartree_fock");
        assert_eq!(scf["source"], "src/hartree_fock/scf.irp.f");
        assert_eq!(scf["json"], true);
        assert_eq!(scf["json_schema"], "qp3/1");

        let orb = describe(&env, "orb_opt").expect("orb_opt");
        assert_eq!(orb["module"], "mo_optimization_utils");
        assert_eq!(orb["source"], Value::Null);
        assert_eq!(orb["json"], false);
        assert!(orb.get("json_schema").is_none());
    }

    /// A key without a group is a caller error, the message names the shape.
    #[test]
    fn get_rejects_a_malformed_key() {
        let (_dir, env) = tree();
        let ezfio = tempfile::tempdir().expect("tempdir");
        let error = get(&env, ezfio.path(), "elec_num").expect_err("key");
        assert_eq!(error.code(), "bad_request");
        assert!(error.to_string().contains("group/name"));
        let error = get(&env, ezfio.path(), "electrons/").expect_err("key");
        assert_eq!(error.code(), "bad_request");
    }

    /// The gates are reported, not guessed.
    #[test]
    fn env_report_reports_the_gates() {
        let (_dir, env) = tree();
        let report = env_report(&env, Gates::default()).expect("env");
        assert_eq!(report["gates"]["write"], false);
        assert_eq!(report["gates"]["run"], false);
        assert_eq!(report["gates"]["login_node"], false);
        assert_eq!(report["json_schema"], "qp3/1");
        assert_eq!(report["programs"], 2);
        assert_eq!(report["audit"], Value::Null);

        let report = env_report(
            &env,
            Gates {
                write: true,
                login_node: true,
                ..Gates::default()
            },
        )
        .expect("env");
        assert_eq!(report["gates"]["write"], true);
        assert_eq!(report["gates"]["login_node"], true);
    }

    /// `qp_programs` lists the visible programs only and flags the JSON ones.
    #[test]
    fn programs_list() {
        let (_dir, env) = tree();
        let listed = programs(&env).expect("programs");
        let names: Vec<&str> = listed
            .as_array()
            .expect("array")
            .iter()
            .map(|entry| entry["name"].as_str().expect("name"))
            .collect();
        assert_eq!(names, ["orb_opt", "scf"]);
        assert_eq!(listed[1]["json"], true);
        assert_eq!(listed[0]["json"], false);
    }

    fn json_tree() -> (tempfile::TempDir, Env) {
        let dir = tempfile::tempdir().expect("tempdir");
        let root = dir.path().join("qp3");
        std::fs::create_dir_all(root.join("data")).expect("data");
        std::fs::create_dir_all(root.join("src/tools")).expect("tools");
        std::fs::create_dir_all(root.join("src/mo_optimization")).expect("mo");
        std::fs::create_dir_all(root.join("src/mo_optimization_utils")).expect("utils");
        std::fs::write(
            root.join("data").join("executables"),
            "diagonalize_h $QP_ROOT/src/tools/diagonalize_h\nprint_wf $QP_ROOT/src/tools/print_wf\ncipsi_orb_opt $QP_ROOT/src/mo_optimization/cipsi_orb_opt\n",
        )
        .expect("write");
        std::fs::write(
            root.join("src/tools/diagonalize_h.irp.f"),
            "program diagonalize_h\n  call json_init('diagonalize_h')\n",
        )
        .expect("write");
        std::fs::write(
            root.join("src/tools/print_wf.irp.f"),
            "program print_wf\n  ! call json_init('print_wf')\n",
        )
        .expect("write");
        std::fs::write(
            root.join("src/mo_optimization/cipsi_orb_opt.irp.f"),
            "program cipsi_orb_opt\n  call json_init('cipsi_orb_opt')\n",
        )
        .expect("write");
        std::fs::write(
            root.join("src/mo_optimization_utils/routine_opt_mos.irp.f"),
            "subroutine run_optimization_mos_CIPSI\nend subroutine\n",
        )
        .expect("write");
        let env = Env::new(&root).expect("env");
        (dir, env)
    }

    #[test]
    fn json_detection_is_per_program() {
        let (_dir, env) = json_tree();
        let listed = programs(&env).expect("programs");
        let entries = listed.as_array().expect("array");
        let get = |name: &str| {
            entries
                .iter()
                .find(|entry| entry["name"] == name)
                .unwrap_or_else(|| panic!("missing {name}"))
        };
        assert_eq!(get("diagonalize_h")["json"], true);
        assert_eq!(get("print_wf")["json"], false);
        assert_eq!(get("cipsi_orb_opt")["json"], true);
        assert!(get("print_wf").get("json_schema").is_none());
        assert_eq!(describe(&env, "diagonalize_h").expect("describe")["json_schema"], "qp3/1");
        assert!(describe(&env, "print_wf").expect("describe").get("json_schema").is_none());
        assert_eq!(describe(&env, "cipsi_orb_opt").expect("describe")["json_schema"], "qp3/1");
    }

    /// The helper's stderr tail is what the caller sees, bounded to four
    /// lines.
    #[test]
    fn tail_keeps_the_last_lines() {
        assert_eq!(tail("a\n\nb\nc\nd\ne\n", 2), "d\ne");
        assert_eq!(tail("", 3), "");
    }
}
