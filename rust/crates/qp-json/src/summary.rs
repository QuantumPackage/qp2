use std::collections::BTreeSet;

use serde_json::{Map, Value, json};

use crate::{HistoryMode, Issue, LoadedDocument, fallback};

const LEGACY_NOTE: &str = "legacy; iteration consistency not guaranteed";
const RUNNING_NOTE: &str =
    "running means no final status was recorded; it does not prove a live process or a kill";

// All spellings recognized by the state and plugin renderers are classified
// as history fields.  Unknown plugin fields remain in history.extra.
const CIPSI_HISTORY_KNOWN_KEYS: &[&str] = &[
    "shape",
    "n_iter",
    "n_iter_max",
    "energy",
    "Ev",
    "E",
    "s2",
    "S2",
    "pt2",
    "PT2",
    "pt2_err",
    "pt2_error",
    "PT2_err",
    "rpt2",
    "rPT2",
    "rpt2_err",
    "rpt2_error",
    "rPT2_err",
    "variance",
    "variance_pt2",
    "variance_err",
    "variance_error",
    "energy_plus_pt2",
    "E_PT2",
    "energy_pt2",
    "Ept2",
    "extrapolated_energy",
    "extrapolated",
    "pt2_plus",
    "pt2_minus",
    "pt2_abs",
    "pt2_plus_err",
    "pt2_minus_err",
    "pt2_abs_err",
    "pt2_tot",
    "error_pt2_minus",
    "error_pt2_plus",
    "error_pt2_tot",
    "error_pt2_abs",
    "n_det",
    "n_cfg",
    "pt2_windows",
    "pt2_tasks",
    "samples",
    "pt2_time",
    "pt2_epoch_start",
    "pt2_epoch_end",
    "epoch",
    "wall_time",
    "memory",
];

const CIPSI_HISTORY_STATE_KEYS: &[&str] = &[
    "energy",
    "Ev",
    "E",
    "s2",
    "S2",
    "pt2",
    "PT2",
    "pt2_err",
    "pt2_error",
    "PT2_err",
    "rpt2",
    "rPT2",
    "rpt2_err",
    "rpt2_error",
    "rPT2_err",
    "variance",
    "variance_pt2",
    "variance_err",
    "variance_error",
    "energy_plus_pt2",
    "E_PT2",
    "energy_pt2",
    "Ept2",
    "extrapolated_energy",
    "extrapolated",
    "pt2_plus",
    "pt2_minus",
    "pt2_abs",
    "pt2_plus_err",
    "pt2_minus_err",
    "pt2_abs_err",
    "pt2_tot",
    "error_pt2_minus",
    "error_pt2_plus",
    "error_pt2_tot",
    "error_pt2_abs",
];

const CIPSI_HISTORY_SCALAR_KEYS: &[&str] = &[
    "n_det",
    "n_cfg",
    "pt2_windows",
    "pt2_tasks",
    "samples",
    "pt2_time",
    "pt2_epoch_start",
    "pt2_epoch_end",
    "epoch",
    "wall_time",
    "memory",
];

const SCF_NUMERIC_KEYS: &[&str] = &[
    "iteration",
    "energy",
    "delta_energy",
    "max_error_diis",
    "level_shift",
    "dim_diis",
    "epoch",
    "wall_time",
    "memory",
];

pub(crate) fn summarize_run(
    document: &LoadedDocument,
    method_filter: &[String],
    history_mode: HistoryMode,
) -> (Value, Vec<Issue>) {
    let file = document.name.as_str();
    let mut issues = document_checks(document);
    let run_object = document
        .value
        .get("run")
        .and_then(Value::as_object)
        .cloned()
        .unwrap_or_default();
    let kind = run_object
        .get("kind")
        .and_then(Value::as_str)
        .unwrap_or("unknown");
    let results = document
        .value
        .get("results")
        .and_then(Value::as_object)
        .cloned()
        .unwrap_or_default();
    // Validate logical fields before filtering so unknown methods and
    // filtered-out methods cannot silently coerce invalid values to null.
    for (name, method) in &results {
        for key in ["converged", "reported_converged"] {
            check_logical(
                method.get(key),
                Some(name.as_str()),
                &format!("results.{name}.{key}"),
                &mut issues,
            );
        }
    }
    let run_commit_seq = run_object
        .get("commit_seq")
        .filter(|value| !value.is_null())
        .cloned()
        .or_else(|| {
            run_commit(&run_object)
                .and_then(|commit| commit.get("seq"))
                .filter(|value| !value.is_null())
                .cloned()
        })
        .unwrap_or(Value::Null);
    let mut methods = Map::new();
    for name in method_filter {
        let raw = results.get(name).cloned().unwrap_or(Value::Null);
        let (mut method, mut checks) = match name.as_str() {
            "scf" => scf_method(&raw, history_mode),
            "ks" => ks_method(&raw),
            "cipsi" => cipsi_method(&raw, history_mode, file),
            "casscf" => casscf_method(&raw, file),
            "mo_opt" => mo_opt_method(&raw),
            "davidson" => davidson_method(&raw, history_mode),
            "symmetry" => symmetry_method(&raw),
            "tc_scf" => tc_scf_method(&raw),
            "cipsi_tc" => cipsi_tc_method(&raw, history_mode, file),
            _ => fallback_method(&raw),
        };
        for issue in &mut checks {
            issue.file = file.to_string();
            issue.method = Some(name.clone());
        }
        issues.append(&mut checks);
        if method.get("commit_seq").is_none_or(Value::is_null) && !run_commit_seq.is_null() {
            if let Some(object) = method.as_object_mut() {
                object.insert("commit_seq".to_string(), run_commit_seq.clone());
            }
        }
        if let Some(object) = method.as_object_mut() {
            object.insert("name".to_string(), json!(name));
        }
        methods.insert(name.clone(), method);
    }

    let status = run_status(&run_object, &results, file, &mut issues);
    let mut notes = Vec::new();
    if kind == "cis" || kind == "cisd" {
        if results.is_empty() {
            notes.push(format!(
                "{} envelope only: no results method data was recorded",
                kind.to_uppercase()
            ));
        } else if !results.contains_key("cis") && !results.contains_key("cisd") {
            notes.push(format!(
                "{} document contains nested method data only; no {} energy was recorded",
                kind.to_uppercase(),
                kind.to_uppercase()
            ));
        }
    }
    if kind == "ks_scf" && !results.contains_key("ks") {
        notes.push("plain ks_scf has no results.ks decomposition".to_string());
    }
    let run_value = json!({
        "file": file,
        "number": document.number,
        "kind": kind,
        "run": Value::Object(run_object),
        "status": status,
        "methods": Value::Object(methods),
        "notes": notes,
        "consistency": issues.iter().map(|issue| json!(issue)).collect::<Vec<_>>()
    });
    (run_value, issues)
}

fn is_legacy_run(run: &Map<String, Value>) -> bool {
    run_commit(run).is_none() && run.get("commit_seq").is_none_or(Value::is_null)
}

fn run_commit(run: &Map<String, Value>) -> Option<&Map<String, Value>> {
    run.get("commit")
        .and_then(Value::as_object)
        .or_else(|| run.get("commit_metadata").and_then(Value::as_object))
}

fn document_checks(document: &LoadedDocument) -> Vec<Issue> {
    let file = document.name.as_str();
    let mut issues = Vec::new();
    match document.value.get("run") {
        Some(Value::Object(run)) => {
            if is_legacy_run(run) {
                issues.push(Issue::new(
                    "warning",
                    "legacy_document",
                    file,
                    None,
                    "run",
                    "legacy document; run commit metadata is absent and iteration consistency is not guaranteed",
                ));
            }
            if let (Some(commit), Some(metadata)) = (
                run.get("commit").and_then(Value::as_object),
                run.get("commit_metadata").and_then(Value::as_object),
            ) {
                if commit != metadata {
                    issues.push(Issue::new(
                        "warning",
                        "commit_alias_conflict",
                        file,
                        None,
                        "run.commit",
                        "run.commit and run.commit_metadata disagree; run.commit is used",
                    ));
                }
            }
            for key in ["commit", "commit_metadata"] {
                if let Some(commit) = run.get(key).and_then(Value::as_object) {
                    check_logical(
                        commit.get("complete"),
                        None,
                        &format!("run.{key}.complete"),
                        &mut issues,
                    );
                }
            }
            if run.get("kind").and_then(Value::as_str).is_none() {
                issues.push(Issue::new(
                    "warning",
                    "run_kind_missing",
                    file,
                    None,
                    "run.kind",
                    "run.kind is absent or is not a string",
                ));
            }
        }
        Some(_) => issues.push(Issue::new(
            "warning",
            "run_type",
            file,
            None,
            "run",
            "run is not an object; status is reported as unknown",
        )),
        None => issues.push(Issue::new(
            "warning",
            "run_missing",
            file,
            None,
            "run",
            "run object is absent; this is a valid but partial document",
        )),
    }
    match document.value.get("results") {
        None => issues.push(Issue::new(
            "warning",
            "results_missing",
            file,
            None,
            "results",
            "results object is absent; no method names can be inferred",
        )),
        Some(results) if !results.is_object() => issues.push(Issue::new(
            "warning",
            "results_type",
            file,
            None,
            "results",
            "results is not an object; no method names can be inferred",
        )),
        _ => {}
    }
    issues
}

fn run_status(
    run: &Map<String, Value>,
    results: &Map<String, Value>,
    file: &str,
    issues: &mut Vec<Issue>,
) -> Value {
    let recorded = run.get("status").and_then(Value::as_str);
    let stop_reason = run.get("stop_reason").cloned().unwrap_or(Value::Null);
    // Only run-root metadata is authoritative for the run.  Results methods
    // can have their own commit transactions; their order and selection must
    // not change the run's sequence or completion state.
    let commit = run_commit(run).cloned();
    let commit_seq = run
        .get("commit_seq")
        .filter(|value| !value.is_null())
        .cloned()
        .or_else(|| {
            commit
                .as_ref()
                .and_then(|commit| commit.get("seq"))
                .cloned()
        })
        .unwrap_or(Value::Null);
    let last_committed_row = commit
        .as_ref()
        .map(last_committed_row)
        .unwrap_or(Value::Null);
    let completion = recorded.and_then(completion_from_status).or_else(|| {
        commit
            .as_ref()
            .and_then(|commit| commit.get("complete"))
            .and_then(boolish)
    });
    let mut numerical = Map::new();
    // Convergence metadata describes the document, not the current method
    // filter.  Filtered output must not erase unrelated run-level facts.
    for (name, method) in results {
        let converged = method.get("converged").and_then(boolish);
        let reported = method.get("reported_converged").and_then(boolish);
        if let (Some(converged), Some(reported)) = (converged, reported) {
            if converged != reported {
                issues.push(Issue::new(
                    "error",
                    "convergence_disagreement",
                    file,
                    Some(name),
                    &format!("results.{name}.converged"),
                    format!("converged={converged} disagrees with reported_converged={reported}"),
                ));
            }
        }
        // Null and malformed primary metadata are unavailable, not a reason
        // to hide a valid reported value.  A genuine disagreement is reported
        // above while the primary value remains the normalized choice.
        numerical.insert(
            name.clone(),
            converged
                .or(reported)
                .map(Value::from)
                .unwrap_or(Value::Null),
        );
    }
    let recorded = recorded
        .map(str::to_string)
        .or_else(|| {
            commit.as_ref().and_then(|commit| {
                commit
                    .get("complete")
                    .and_then(boolish)
                    .map(|complete| if complete { "complete" } else { "partial" }.to_string())
            })
        })
        .unwrap_or_else(|| "not_recorded".to_string());
    let note = if recorded == "running" {
        Some(RUNNING_NOTE)
    } else if is_legacy_run(run) {
        Some(LEGACY_NOTE)
    } else {
        None
    };
    json!({
        "recorded": recorded,
        "stop_reason": stop_reason,
        "commit_seq": commit_seq,
        "commit": commit.map(Value::Object).unwrap_or(Value::Null),
        "last_committed_row": last_committed_row,
        "completion": completion.map(Value::from).unwrap_or(Value::Null),
        "numerical_convergence": Value::Object(numerical),
        "note": note.map(Value::from).unwrap_or(Value::Null)
    })
}

fn completion_from_status(status: &str) -> Option<bool> {
    match status {
        "complete" | "completed" | "finished" | "done" | "success" => Some(true),
        "running" | "partial" | "failed" | "error" | "stopped" => Some(false),
        _ => None,
    }
}

fn commit_metadata(value: &Value) -> Option<&Map<String, Value>> {
    value
        .get("commit")
        .and_then(Value::as_object)
        .or_else(|| value.get("commit_metadata").and_then(Value::as_object))
}

fn last_committed_row(commit: &Map<String, Value>) -> Value {
    if let Some(iteration) = commit.get("iteration").filter(|value| !value.is_null()) {
        return iteration.clone();
    }
    if let Some(length) = commit.get("history_length").and_then(as_u64) {
        if length > 0 {
            return json!(length - 1);
        }
    }
    // A zero or absent history length does not identify a committed row.
    Value::Null
}

fn method_base(name: &str, renderer: &str, raw: &Value) -> Map<String, Value> {
    let mut object = Map::new();
    object.insert("name".to_string(), json!(name));
    object.insert("renderer".to_string(), json!(renderer));
    let commit = commit_metadata(raw);
    let commit_seq = commit
        .and_then(|commit| commit.get("seq"))
        .filter(|value| !value.is_null())
        .cloned()
        .or_else(|| {
            raw.get("commit_seq")
                .filter(|value| !value.is_null())
                .cloned()
        })
        .unwrap_or(Value::Null);
    if let Some(commit) = commit {
        object.insert("commit".to_string(), Value::Object(commit.clone()));
        object.insert("last_committed_row".to_string(), last_committed_row(commit));
    } else {
        object.insert("metadata_note".to_string(), json!(LEGACY_NOTE));
    }
    object.insert("commit_seq".to_string(), commit_seq);
    if let Some(states) = raw.get("states") {
        let extra = state_container_extra(Some(states));
        if extra.as_object().is_some_and(|extra| !extra.is_empty()) {
            object.insert("extra".to_string(), json!({"states": extra}));
        }
    }
    object
}

fn merge_extra_value(base: &mut Value, raw: &Value) {
    if let (Value::Object(base), Value::Object(raw)) = (base, raw) {
        for (key, value) in raw {
            if let Some(existing) = base.get_mut(key) {
                merge_extra_value(existing, value);
            } else {
                base.insert(key.clone(), fallback(value));
            }
        }
    }
}

fn finish_method(mut object: Map<String, Value>, raw: &Value, known: &[&str]) -> Value {
    let Value::Object(extra) = extra_fields(raw, known) else {
        return Value::Object(object);
    };
    if extra.is_empty() {
        return Value::Object(object);
    }
    let existing = object
        .entry("extra".to_string())
        .or_insert_with(|| Value::Object(Map::new()));
    if !existing.is_object() {
        *existing = Value::Object(Map::new());
    }
    merge_extra_value(existing, &Value::Object(extra));
    Value::Object(object)
}

fn extra_fields(raw: &Value, known: &[&str]) -> Value {
    let Some(object) = raw.as_object() else {
        return Value::Null;
    };
    let mut extra = Map::new();
    for (key, value) in object {
        if !known.contains(&key.as_str()) {
            extra.insert(key.clone(), fallback(value));
        }
    }
    Value::Object(extra)
}

fn state_container_extra(states: Option<&Value>) -> Value {
    let Some(states) = states else {
        return Value::Null;
    };
    let Some(object) = states.as_object() else {
        return if states.is_array() || states.is_null() {
            Value::Null
        } else {
            json!({"value": fallback(states)})
        };
    };
    let mut extra = Map::new();
    for (key, value) in object {
        if key.parse::<usize>().is_ok()
            || key == "energy_cipsi"
            || CIPSI_HISTORY_STATE_KEYS.contains(&key.as_str())
        {
            continue;
        }
        extra.insert(key.clone(), fallback(value));
    }
    Value::Object(extra)
}

fn merge_raw_state(state: &mut Value, raw_state: Option<&Value>) {
    if let (Some(state_object), Some(raw_object)) =
        (state.as_object_mut(), raw_state.and_then(Value::as_object))
    {
        let mut merged = raw_object.clone();
        for (key, value) in state_object.iter() {
            merged.insert(key.clone(), value.clone());
        }
        *state_object = merged;
    } else if let Some(raw_state) = raw_state {
        if let Some(state_object) = state.as_object_mut() {
            state_object.insert("value".to_string(), fallback(raw_state));
        }
    }
}

fn method_type_fallback(name: &str, raw: &Value) -> (Value, Vec<Issue>) {
    let mut object = method_base(name, "fallback", raw);
    object.insert("value".to_string(), fallback(raw));
    let issue = Issue::new(
        "warning",
        "method_type",
        "",
        Some(name),
        &format!("results.{name}"),
        format!("{name} result is not an object; recursive fallback is used"),
    );
    (Value::Object(object), vec![issue])
}

fn fallback_method(raw: &Value) -> (Value, Vec<Issue>) {
    let mut object = method_base("unknown", "fallback", raw);
    if let Some(values) = raw.as_object() {
        for (key, value) in values {
            if matches!(
                key.as_str(),
                "name"
                    | "renderer"
                    | "commit"
                    | "commit_metadata"
                    | "commit_seq"
                    | "last_committed_row"
                    | "metadata_note"
                    | "extra"
            ) {
                continue;
            }
            object.insert(key.clone(), fallback(value));
        }
        if let Some(raw_extra) = values.get("extra") {
            if !object.contains_key("extra") {
                object.insert("extra".to_string(), fallback(raw_extra));
            } else if raw_extra.is_object() {
                merge_extra_value(object.get_mut("extra").expect("extra exists"), raw_extra);
            } else if let Some(extra) = object.get_mut("extra").and_then(Value::as_object_mut) {
                extra.insert("value".to_string(), fallback(raw_extra));
            }
        }
    } else {
        object.insert("value".to_string(), fallback(raw));
    }
    // Protect the identifying and normalized metadata fields if a future
    // schema uses the same keys.
    object.insert("name".to_string(), json!("unknown"));
    object.insert("renderer".to_string(), json!("fallback"));
    (Value::Object(object), Vec::new())
}

fn first_recorded<'a>(value: &'a Value, names: &[&str]) -> Option<&'a Value> {
    names.iter().find_map(|name| value.get(*name))
}

fn first_valid<'a>(value: &'a Value, names: &[&str]) -> Option<&'a Value> {
    names
        .iter()
        .find_map(|name| value.get(*name).filter(|value| !value.is_null()))
}

fn scf_field_present<'a>(object: &'a Map<String, Value>, key: &str) -> Option<&'a Value> {
    match key {
        "delta_energy" => object.get(key).or_else(|| object.get("dE")),
        "max_error_diis" => object.get(key).or_else(|| object.get("max_DIIS")),
        "dim_diis" => object.get(key).or_else(|| object.get("dim_DIIS")),
        _ => object.get(key),
    }
}

fn scf_field<'a>(object: &'a Map<String, Value>, key: &str) -> Option<&'a Value> {
    match key {
        "delta_energy" => object
            .get(key)
            .filter(|value| !value.is_null())
            .or_else(|| object.get("dE").filter(|value| !value.is_null())),
        "max_error_diis" => object
            .get(key)
            .filter(|value| !value.is_null())
            .or_else(|| object.get("max_DIIS").filter(|value| !value.is_null())),
        "dim_diis" => object
            .get(key)
            .filter(|value| !value.is_null())
            .or_else(|| object.get("dim_DIIS").filter(|value| !value.is_null())),
        _ => object.get(key).filter(|value| !value.is_null()),
    }
}

fn scf_numeric_field<'a>(object: &'a Map<String, Value>, key: &str) -> Option<&'a Value> {
    scf_field(object, key).filter(|value| !value.is_object())
}

fn clone_or_null(value: Option<&Value>) -> Value {
    value.cloned().unwrap_or(Value::Null)
}

fn as_f64(value: &Value) -> Option<f64> {
    value.as_f64()
}

fn as_u64(value: &Value) -> Option<u64> {
    value
        .as_u64()
        .or_else(|| value.as_i64().and_then(|v| u64::try_from(v).ok()))
}

fn boolish(value: &Value) -> Option<bool> {
    match value {
        Value::Bool(value) => Some(*value),
        Value::Number(number) => {
            if number.as_i64() == Some(0) || number.as_f64() == Some(0.0) {
                Some(false)
            } else if number.as_i64() == Some(1) || number.as_f64() == Some(1.0) {
                Some(true)
            } else {
                None
            }
        }
        Value::String(string) => match string.as_str() {
            "true" | "True" | "1" => Some(true),
            "false" | "False" | "0" => Some(false),
            _ => None,
        },
        _ => None,
    }
}

fn bool_or_null(value: Option<&Value>) -> Value {
    value
        .and_then(boolish)
        .map(Value::from)
        .unwrap_or(Value::Null)
}

fn number(value: f64) -> Value {
    serde_json::Number::from_f64(value)
        .map(Value::Number)
        .unwrap_or(Value::Null)
}

fn add_values(left: &Value, right: &Value) -> Value {
    match (as_f64(left), as_f64(right)) {
        (Some(left), Some(right)) => number(left + right),
        _ => Value::Null,
    }
}

fn integer_value(value: &Value) -> Option<i128> {
    let number = value.as_number()?;
    if let Some(value) = number.as_i64() {
        Some(i128::from(value))
    } else {
        number.as_u64().map(i128::from)
    }
}

fn same_number(left: &Value, right: &Value) -> bool {
    let (Some(left_number), Some(right_number)) = (left.as_number(), right.as_number()) else {
        return false;
    };
    if left_number == right_number {
        return true;
    }
    let left_integer = integer_value(left);
    let right_integer = integer_value(right);
    if let (Some(left), Some(right)) = (left_integer, right_integer) {
        return left == right;
    }
    // Do not round a large integer through f64: distinct size_t values must
    // not become equal merely because they have the same floating representation.
    let exceeds_exact_f64_integer =
        |value: Option<i128>| value.is_some_and(|value| value.abs() > 9_007_199_254_740_991);
    if exceeds_exact_f64_integer(left_integer) || exceeds_exact_f64_integer(right_integer) {
        return false;
    }
    match (left_number.as_f64(), right_number.as_f64()) {
        (Some(left), Some(right)) => left == right,
        _ => false,
    }
}

fn same_value(left: &Value, right: &Value) -> bool {
    if left.is_null() || right.is_null() {
        return left.is_null() && right.is_null();
    }
    match (left, right) {
        (Value::Number(_), Value::Number(_)) => same_number(left, right),
        _ => left == right,
    }
}

fn same_value_with_logical(left: &Value, right: &Value, logical: bool) -> bool {
    if logical {
        if let (Some(left), Some(right)) = (boolish(left), boolish(right)) {
            return left == right;
        }
    }
    same_value(left, right)
}

fn check_logical(value: Option<&Value>, method: Option<&str>, path: &str, issues: &mut Vec<Issue>) {
    if let Some(value) = value {
        if !value.is_null() && boolish(value).is_none() {
            issues.push(Issue::new(
                "warning",
                "logical_type",
                "",
                method,
                path,
                "logical value must be a boolean, 0/1, or a true/false string",
            ));
        }
    }
}

fn sequential_state_numbers(count: usize) -> Vec<usize> {
    let mut numbers = Vec::new();
    if count > 0 && numbers.try_reserve(count).is_err() {
        return Vec::new();
    }
    numbers.extend(1..=count);
    numbers
}

fn state_numbers(states: Option<&Value>, fallback_count: usize) -> Vec<usize> {
    if let Some(object) = states.and_then(Value::as_object) {
        let mut numeric = Vec::new();
        for key in object.keys() {
            if let Ok(number) = key.parse::<usize>() {
                numeric.push((number, key.clone()));
            }
        }
        if !numeric.is_empty() {
            numeric.sort_by(|left, right| left.0.cmp(&right.0).then(left.1.cmp(&right.1)));
            let mut seen = BTreeSet::new();
            return numeric
                .into_iter()
                .filter_map(|(number, _)| seen.insert(number).then_some(number))
                .collect();
        }
        let mut count = 0;
        for value in object.values() {
            if let Some(array) = value.as_array() {
                count = count.max(array.len());
            } else if !value.is_object() && !value.is_null() {
                count = count.max(1);
            }
        }
        if count == 0 {
            count = fallback_count;
        }
        return sequential_state_numbers(count);
    }
    if let Some(array) = states.and_then(Value::as_array) {
        return sequential_state_numbers(array.len());
    }
    sequential_state_numbers(fallback_count)
}

fn history_state_numbers(states: Option<&Value>, n: usize) -> Vec<usize> {
    let mut numbers = state_numbers(states, 0);
    if numbers.len() >= n {
        numbers.truncate(n);
        return numbers;
    }
    if numbers.try_reserve(n - numbers.len()).is_err() {
        return Vec::new();
    }
    let mut seen: BTreeSet<usize> = numbers.iter().copied().collect();
    let mut candidate = 1_usize;
    while numbers.len() < n {
        if seen.insert(candidate) {
            numbers.push(candidate);
        }
        if numbers.len() == n {
            break;
        }
        let Some(next) = candidate.checked_add(1) else {
            return Vec::new();
        };
        candidate = next;
    }
    numbers.sort_unstable();
    numbers
}

fn state_get<'a>(
    states: Option<&'a Value>,
    numbers: &[usize],
    index: usize,
    names: &[&str],
) -> Option<&'a Value> {
    state_get_impl(states, numbers, index, names, true)
}

fn state_get_present<'a>(
    states: Option<&'a Value>,
    numbers: &[usize],
    index: usize,
    names: &[&str],
) -> Option<&'a Value> {
    state_get_impl(states, numbers, index, names, false)
}

fn state_get_impl<'a>(
    states: Option<&'a Value>,
    numbers: &[usize],
    index: usize,
    names: &[&str],
    valid_only: bool,
) -> Option<&'a Value> {
    let states = states?;
    if let Some(object) = states.as_object() {
        if let Some(number) = numbers.get(index) {
            if let Some((_, state)) = object
                .iter()
                .find(|(key, _)| key.parse::<usize>().ok() == Some(*number))
            {
                let value = if valid_only {
                    first_valid(state, names)
                } else {
                    first_recorded(state, names)
                };
                if let Some(value) = value {
                    return Some(value);
                }
                if names.contains(&"value") {
                    if valid_only && state.is_null() {
                        return None;
                    }
                    return Some(state);
                }
                return None;
            }
        }
        for name in names {
            let Some(value) = object.get(*name) else {
                continue;
            };
            if valid_only && value.is_null() {
                continue;
            }
            match value {
                Value::Array(array) => {
                    let value = array.get(index).or_else(|| {
                        if array.len() == 1 && numbers.len() == 1 {
                            array.first()
                        } else {
                            None
                        }
                    });
                    if valid_only && value.is_some_and(Value::is_null) {
                        continue;
                    }
                    if value.is_some() {
                        return value;
                    }
                }
                Value::Object(_) => continue,
                _ if numbers.len() == 1 => return Some(value),
                _ => continue,
            }
        }
    }
    if let Some(array) = states.as_array() {
        if let Some(state) = array.get(index) {
            let value = if valid_only {
                first_valid(state, names)
            } else {
                first_recorded(state, names)
            };
            if let Some(value) = value {
                return Some(value);
            }
            if names.contains(&"value") {
                if valid_only && state.is_null() {
                    return None;
                }
                return Some(state);
            }
        }
    }
    None
}

#[derive(Default)]
struct StateValues {
    // `present` contains usable, non-null values for normalization.  `recorded`
    // also contains explicit nulls so current/history tear checks can diagnose
    // them without letting them suppress a valid alias.
    present: BTreeSet<&'static str>,
    recorded: BTreeSet<&'static str>,
    energy: Value,
    s2: Value,
    pt2: Value,
    pt2_err: Value,
    rpt2: Value,
    rpt2_err: Value,
    variance: Value,
    variance_err: Value,
    energy_plus_pt2: Value,
    extrapolated_energy: Value,
    pt2_plus: Value,
    pt2_minus: Value,
    pt2_abs: Value,
    pt2_tot: Value,
    pt2_plus_err: Value,
    pt2_minus_err: Value,
    pt2_abs_err: Value,
    error_pt2_minus: Value,
    error_pt2_plus: Value,
    error_pt2_tot: Value,
    error_pt2_abs: Value,
}

impl StateValues {
    fn current(states: Option<&Value>, numbers: &[usize], index: usize) -> Self {
        let mut result = Self::default();
        macro_rules! get {
            ($field:ident, $key:literal, $names:expr) => {{
                let recorded = state_get_present(states, numbers, index, $names);
                let value = state_get(states, numbers, index, $names);
                result.$field = clone_or_null(value);
                if value.is_some_and(|value| !value.is_null()) {
                    result.present.insert($key);
                }
                if recorded.is_some() {
                    result.recorded.insert($key);
                }
            }};
        }
        get!(energy, "energy", &["energy", "Ev", "E", "energy_cipsi"]);
        get!(s2, "s2", &["s2", "S2"]);
        get!(pt2, "pt2", &["pt2", "PT2"]);
        get!(pt2_err, "pt2_err", &["pt2_err", "pt2_error", "PT2_err"]);
        get!(rpt2, "rpt2", &["rpt2", "rPT2"]);
        get!(
            rpt2_err,
            "rpt2_err",
            &["rpt2_err", "rpt2_error", "rPT2_err"]
        );
        get!(variance, "variance", &["variance", "variance_pt2"]);
        get!(
            variance_err,
            "variance_err",
            &["variance_err", "variance_error"]
        );
        get!(
            energy_plus_pt2,
            "energy_plus_pt2",
            &["energy_plus_pt2", "E_PT2", "energy_pt2", "Ept2"]
        );
        get!(
            extrapolated_energy,
            "extrapolated_energy",
            &["extrapolated_energy", "extrapolated"]
        );
        get!(pt2_plus, "pt2_plus", &["pt2_plus"]);
        get!(pt2_minus, "pt2_minus", &["pt2_minus"]);
        get!(pt2_abs, "pt2_abs", &["pt2_abs"]);
        get!(pt2_tot, "pt2_tot", &["pt2_tot"]);
        get!(pt2_plus_err, "pt2_plus_err", &["pt2_plus_err"]);
        get!(pt2_minus_err, "pt2_minus_err", &["pt2_minus_err"]);
        get!(pt2_abs_err, "pt2_abs_err", &["pt2_abs_err"]);
        get!(error_pt2_minus, "error_pt2_minus", &["error_pt2_minus"]);
        get!(error_pt2_plus, "error_pt2_plus", &["error_pt2_plus"]);
        get!(error_pt2_tot, "error_pt2_tot", &["error_pt2_tot"]);
        get!(error_pt2_abs, "error_pt2_abs", &["error_pt2_abs"]);
        result
    }

    fn history(history: &Value, row: usize, state: usize, n: usize, nh: usize) -> Self {
        let mut result = Self::default();
        macro_rules! get {
            ($field:ident, $key:literal, $names:expr) => {{
                let recorded = history_value_present(history, $names, row, state, n, nh);
                let value = history_value_option(history, $names, row, state, n, nh);
                result.$field = value.clone().unwrap_or(Value::Null);
                if value.as_ref().is_some_and(|value| !value.is_null()) {
                    result.present.insert($key);
                }
                if recorded.is_some() {
                    result.recorded.insert($key);
                }
            }};
        }
        get!(energy, "energy", &["energy", "Ev", "E"]);
        get!(s2, "s2", &["s2", "S2"]);
        get!(pt2, "pt2", &["pt2", "PT2"]);
        get!(pt2_err, "pt2_err", &["pt2_err", "pt2_error", "PT2_err"]);
        get!(rpt2, "rpt2", &["rpt2", "rPT2"]);
        get!(
            rpt2_err,
            "rpt2_err",
            &["rpt2_err", "rpt2_error", "rPT2_err"]
        );
        get!(variance, "variance", &["variance", "variance_pt2"]);
        get!(
            variance_err,
            "variance_err",
            &["variance_err", "variance_error"]
        );
        get!(
            energy_plus_pt2,
            "energy_plus_pt2",
            &["energy_plus_pt2", "E_PT2", "energy_pt2", "Ept2"]
        );
        get!(
            extrapolated_energy,
            "extrapolated_energy",
            &["extrapolated_energy", "extrapolated"]
        );
        get!(pt2_plus, "pt2_plus", &["pt2_plus"]);
        get!(pt2_minus, "pt2_minus", &["pt2_minus"]);
        get!(pt2_abs, "pt2_abs", &["pt2_abs"]);
        get!(pt2_tot, "pt2_tot", &["pt2_tot"]);
        get!(pt2_plus_err, "pt2_plus_err", &["pt2_plus_err"]);
        get!(pt2_minus_err, "pt2_minus_err", &["pt2_minus_err"]);
        get!(pt2_abs_err, "pt2_abs_err", &["pt2_abs_err"]);
        get!(error_pt2_minus, "error_pt2_minus", &["error_pt2_minus"]);
        get!(error_pt2_plus, "error_pt2_plus", &["error_pt2_plus"]);
        get!(error_pt2_tot, "error_pt2_tot", &["error_pt2_tot"]);
        get!(error_pt2_abs, "error_pt2_abs", &["error_pt2_abs"]);
        result
    }

    fn is_present(&self, key: &str) -> bool {
        self.present.contains(key)
    }

    fn is_recorded(&self, key: &str) -> bool {
        self.recorded.contains(key)
    }

    fn has_tc_fields(&self) -> bool {
        [
            "pt2_plus",
            "pt2_minus",
            "pt2_abs",
            "pt2_tot",
            "pt2_plus_err",
            "pt2_minus_err",
            "pt2_abs_err",
            "error_pt2_minus",
            "error_pt2_plus",
            "error_pt2_tot",
            "error_pt2_abs",
        ]
        .into_iter()
        .any(|key| self.is_recorded(key))
    }

    fn has_pt2_value(&self) -> bool {
        ["pt2", "pt2_tot", "pt2_plus", "pt2_minus"]
            .into_iter()
            .any(|key| self.is_recorded(key))
    }

    fn has_pt2_err_value(&self) -> bool {
        [
            "pt2_err",
            "error_pt2_tot",
            "pt2_plus_err",
            "pt2_minus_err",
            "error_pt2_plus",
            "error_pt2_minus",
        ]
        .into_iter()
        .any(|key| self.is_recorded(key))
    }

    fn energy_plus_pt2_value(&self) -> Option<Value> {
        if self.is_present("energy_plus_pt2") {
            Some(self.energy_plus_pt2.clone())
        } else if self.is_present("energy") && self.has_pt2_value() {
            Some(add_values(&self.energy, &self.normalized_pt2()))
        } else if self.is_recorded("energy_plus_pt2") {
            Some(self.energy_plus_pt2.clone())
        } else {
            None
        }
    }

    fn energy_plus_rpt2_value(&self) -> Option<Value> {
        if self.is_recorded("energy") && self.is_recorded("rpt2") {
            Some(add_values(&self.energy, &self.rpt2))
        } else {
            None
        }
    }

    fn normalized_pt2(&self) -> Value {
        if self.is_present("pt2") {
            self.pt2.clone()
        } else if self.is_present("pt2_tot") {
            self.pt2_tot.clone()
        } else if self.is_present("pt2_plus") && self.is_present("pt2_minus") {
            add_values(&self.pt2_plus, &self.pt2_minus)
        } else {
            Value::Null
        }
    }

    fn normalized_pt2_abs(&self) -> Value {
        if self.is_present("pt2_abs") {
            self.pt2_abs.clone()
        } else if self.is_present("pt2_plus") && self.is_present("pt2_minus") {
            if let (Some(plus), Some(minus)) = (as_f64(&self.pt2_plus), as_f64(&self.pt2_minus)) {
                number(plus - minus)
            } else {
                Value::Null
            }
        } else {
            Value::Null
        }
    }

    fn plus_error(&self) -> &Value {
        if self.is_present("pt2_plus_err") {
            &self.pt2_plus_err
        } else {
            &self.error_pt2_plus
        }
    }

    fn minus_error(&self) -> &Value {
        if self.is_present("pt2_minus_err") {
            &self.pt2_minus_err
        } else {
            &self.error_pt2_minus
        }
    }

    fn normalized_pt2_err(&self) -> Value {
        if self.is_present("pt2_err") {
            self.pt2_err.clone()
        } else if self.is_present("error_pt2_tot") {
            self.error_pt2_tot.clone()
        } else if (self.is_present("pt2_plus_err") || self.is_present("error_pt2_plus"))
            && (self.is_present("pt2_minus_err") || self.is_present("error_pt2_minus"))
        {
            if let (Some(plus), Some(minus)) =
                (as_f64(self.plus_error()), as_f64(self.minus_error()))
            {
                number((plus * plus + minus * minus).sqrt())
            } else {
                Value::Null
            }
        } else {
            Value::Null
        }
    }

    fn normalized_pt2_abs_err(&self) -> Value {
        if self.is_present("pt2_abs_err") {
            self.pt2_abs_err.clone()
        } else if self.is_present("error_pt2_abs") {
            self.error_pt2_abs.clone()
        } else {
            // The CIPSI-TC plugin records the same independent-error
            // variance for the absolute and total PT2 corrections.
            self.normalized_pt2_err()
        }
    }
}

fn make_state(number: usize, values: StateValues) -> Value {
    let pt2 = values.normalized_pt2();
    let pt2_err = values.normalized_pt2_err();
    let pt2_abs = values.normalized_pt2_abs();
    let pt2_abs_err = values.normalized_pt2_abs_err();
    let has_tc_fields = values.has_tc_fields();
    let energy_plus_pt2 = if values.is_present("energy_plus_pt2") {
        values.energy_plus_pt2.clone()
    } else {
        add_values(&values.energy, &pt2)
    };
    let energy_plus_rpt2 = add_values(&values.energy, &values.rpt2);
    let mut state = Map::new();
    state.insert("state".to_string(), json!(number));
    state.insert("energy".to_string(), values.energy.clone());
    state.insert("s2".to_string(), values.s2.clone());
    state.insert("pt2".to_string(), pt2.clone());
    state.insert("pt2_err".to_string(), pt2_err.clone());
    state.insert("rpt2".to_string(), values.rpt2.clone());
    state.insert("rpt2_err".to_string(), values.rpt2_err.clone());
    state.insert("variance".to_string(), values.variance.clone());
    state.insert("variance_err".to_string(), values.variance_err.clone());
    state.insert("energy_plus_pt2".to_string(), energy_plus_pt2.clone());
    state.insert("energy_plus_rpt2".to_string(), energy_plus_rpt2);
    state.insert(
        "extrapolated_energy".to_string(),
        values.extrapolated_energy.clone(),
    );
    state.insert(
        "stored_extrapolated_energy".to_string(),
        values.extrapolated_energy.clone(),
    );
    if has_tc_fields {
        for (key, value, present) in [
            (
                "pt2_plus",
                values.pt2_plus.clone(),
                values.is_recorded("pt2_plus"),
            ),
            (
                "pt2_minus",
                values.pt2_minus.clone(),
                values.is_recorded("pt2_minus"),
            ),
            (
                "pt2_abs",
                if values.is_present("pt2_abs") {
                    values.pt2_abs.clone()
                } else {
                    pt2_abs.clone()
                },
                values.is_recorded("pt2_abs") || !pt2_abs.is_null(),
            ),
            (
                "pt2_tot",
                if values.is_present("pt2_tot") {
                    values.pt2_tot.clone()
                } else {
                    pt2.clone()
                },
                values.is_recorded("pt2_tot") || values.is_recorded("pt2") || !pt2.is_null(),
            ),
            (
                "pt2_plus_err",
                values.pt2_plus_err.clone(),
                values.is_recorded("pt2_plus_err"),
            ),
            (
                "pt2_minus_err",
                values.pt2_minus_err.clone(),
                values.is_recorded("pt2_minus_err"),
            ),
            (
                "pt2_abs_err",
                if values.is_present("pt2_abs_err") {
                    values.pt2_abs_err.clone()
                } else {
                    pt2_abs_err.clone()
                },
                values.is_recorded("pt2_abs_err") || !pt2_abs_err.is_null(),
            ),
            (
                "error_pt2_minus",
                values.error_pt2_minus.clone(),
                values.is_recorded("error_pt2_minus"),
            ),
            (
                "error_pt2_plus",
                values.error_pt2_plus.clone(),
                values.is_recorded("error_pt2_plus"),
            ),
            (
                "error_pt2_tot",
                values.error_pt2_tot.clone(),
                values.is_recorded("error_pt2_tot"),
            ),
            (
                "error_pt2_abs",
                values.error_pt2_abs.clone(),
                values.is_recorded("error_pt2_abs"),
            ),
        ] {
            if present || !value.is_null() {
                state.insert(key.to_string(), value);
            }
        }
    }
    // These aliases are intentional: text output uses the QP table names,
    // while JSON consumers can use the source-schema names above.
    state.insert("E".to_string(), values.energy);
    state.insert("S2".to_string(), values.s2);
    state.insert("PT2".to_string(), pt2);
    state.insert("rPT2".to_string(), values.rpt2);
    state.insert("E+PT2".to_string(), energy_plus_pt2);
    Value::Object(state)
}

fn finalize_states(mut states: Vec<Value>) -> (Vec<Value>, Value) {
    let ground_energy = states
        .first()
        .and_then(|state| state.get("energy"))
        .and_then(as_f64);
    let ground_plus_pt2 = states
        .first()
        .and_then(|state| state.get("energy_plus_pt2"))
        .and_then(as_f64);
    let ground_plus_rpt2 = states
        .first()
        .and_then(|state| state.get("energy_plus_rpt2"))
        .and_then(as_f64);
    let mut excitations = Vec::new();
    let mut excitations_pt2 = Vec::new();
    let mut excitations_rpt2 = Vec::new();
    for state in &mut states {
        let energy = state.get("energy").and_then(as_f64);
        let plus_pt2 = state.get("energy_plus_pt2").and_then(as_f64);
        let plus_rpt2 = state.get("energy_plus_rpt2").and_then(as_f64);
        let excitation = match (energy, ground_energy) {
            (Some(energy), Some(ground)) => number(energy - ground),
            _ => Value::Null,
        };
        let excitation_pt2 = match (plus_pt2, ground_plus_pt2) {
            (Some(energy), Some(ground)) => number(energy - ground),
            _ => Value::Null,
        };
        let excitation_rpt2 = match (plus_rpt2, ground_plus_rpt2) {
            (Some(energy), Some(ground)) => number(energy - ground),
            _ => Value::Null,
        };
        if let Some(object) = state.as_object_mut() {
            object.insert("excitation".to_string(), excitation.clone());
            object.insert("excitation_pt2".to_string(), excitation_pt2.clone());
            object.insert("excitation_rpt2".to_string(), excitation_rpt2.clone());
        }
        excitations.push(excitation);
        excitations_pt2.push(excitation_pt2);
        excitations_rpt2.push(excitation_rpt2);
    }
    let excitations_value = json!({
        "energy": excitations,
        "energy_plus_pt2": excitations_pt2,
        "energy_plus_rpt2": excitations_rpt2
    });
    (states, excitations_value)
}

fn history_value(
    history: &Value,
    names: &[&str],
    row: usize,
    state: usize,
    n: usize,
    nh: usize,
) -> Value {
    history_value_option(history, names, row, state, n, nh).unwrap_or(Value::Null)
}

fn history_value_option(
    history: &Value,
    names: &[&str],
    row: usize,
    state: usize,
    n: usize,
    nh: usize,
) -> Option<Value> {
    history_value_option_impl(history, names, row, state, n, nh, true)
}

fn history_value_present(
    history: &Value,
    names: &[&str],
    row: usize,
    state: usize,
    n: usize,
    nh: usize,
) -> Option<Value> {
    history_value_option_impl(history, names, row, state, n, nh, false)
}

fn history_value_option_impl(
    history: &Value,
    names: &[&str],
    row: usize,
    state: usize,
    n: usize,
    nh: usize,
    valid_only: bool,
) -> Option<Value> {
    if n == 0 || nh == 0 {
        return None;
    }
    if valid_only {
        for name in names {
            let Some(value) = history.get(*name) else {
                continue;
            };
            if value.is_null() {
                continue;
            }
            if let Some(value) = history_value_from_field(value, row, state, n, nh) {
                if !value.is_null() {
                    return Some(value);
                }
            }
        }
        return None;
    }
    for name in names {
        let Some(value) = history.get(*name) else {
            continue;
        };
        if let Some(value) = history_value_from_field(value, row, state, n, nh) {
            return Some(value);
        }
    }
    None
}

fn history_value_from_field(
    value: &Value,
    row: usize,
    state: usize,
    n: usize,
    nh: usize,
) -> Option<Value> {
    match value {
        Value::Array(array) => {
            if array.iter().any(Value::is_array) {
                // Row-major storage has one inner array per row and n states
                // in each inner array. Render only the complete prefix; a
                // trailing partial row is diagnosed by the layout checks.
                let row_major_rows = array
                    .iter()
                    .take_while(|row_value| {
                        row_value.as_array().is_some_and(|states| states.len() == n)
                    })
                    .count();
                if row_major_rows > 0 {
                    if row >= row_major_rows || row >= nh {
                        return None;
                    }
                    return array.get(row)?.as_array()?.get(state).cloned();
                }
                // State-major storage is the transpose: n inner arrays, all
                // with the same number of rows.
                if array.len() == n {
                    let rows = array.first().and_then(Value::as_array).map(Vec::len)?;
                    if array.iter().all(|state_value| {
                        state_value
                            .as_array()
                            .is_some_and(|state_rows| state_rows.len() == rows)
                    }) && row < rows
                        && row < nh
                    {
                        return array.get(state)?.as_array()?.get(row).cloned();
                    }
                }
                return None;
            }
            // A flat state-fastest array can be shorter than its declared
            // shape.  Only complete recorded rows are addressable; a trailing
            // partial row is reported by the shape checks and not rendered.
            let available_rows = array.len() / n;
            if row >= available_rows || row >= nh {
                return None;
            }
            let index = row.checked_mul(n)?.checked_add(state)?;
            array.get(index).cloned()
        }
        Value::Object(object) => {
            let key = history_row_key(object, row)?;
            let value = object.get(&key)?;
            if let Value::Array(states) = value {
                if states.len() == n {
                    return states.get(state).cloned();
                }
                return None;
            }
            if value.is_object() || n != 1 {
                return None;
            }
            Some(value.clone())
        }
        _ if nh == 1 && row == 0 && n == 1 => Some(value.clone()),
        _ => None,
    }
}

fn history_array_rows(array: &[Value], n: usize) -> usize {
    if n == 0 {
        return 0;
    }
    if array.iter().any(Value::is_array) {
        let row_major_rows = array
            .iter()
            .take_while(|row_value| row_value.as_array().is_some_and(|states| states.len() == n))
            .count();
        if row_major_rows > 0 {
            return row_major_rows;
        }
        if array.len() == n {
            if let Some(rows) = array.first().and_then(Value::as_array).map(Vec::len) {
                if array.iter().all(|state_value| {
                    state_value
                        .as_array()
                        .is_some_and(|state_rows| state_rows.len() == rows)
                }) {
                    return rows;
                }
            }
        }
        return 0;
    }
    array.len() / n
}

fn history_object_rows(object: &Map<String, Value>, n: usize, nh: usize) -> usize {
    let mut rows = 0;
    for row in 0..nh.min(object.len()) {
        let Some(key) = history_row_key(object, row) else {
            break;
        };
        let Some(value) = object.get(&key) else {
            break;
        };
        let supported = match value {
            Value::Array(states) => states.len() == n,
            Value::Object(_) => false,
            _ => n == 1,
        };
        if !supported {
            break;
        }
        rows += 1;
    }
    rows
}

fn history_object_recorded_rows(object: &Map<String, Value>) -> usize {
    object
        .keys()
        .filter(|key| key.parse::<usize>().is_ok())
        .count()
}

fn history_object_state_count(object: &Map<String, Value>) -> Option<usize> {
    let mut count: Option<usize> = None;
    for row in 0..object.len() {
        let key = history_row_key(object, row)?;
        let value = object.get(&key)?;
        let row_count = match value {
            Value::Array(states) => states.len(),
            Value::Object(_) | Value::Null => return None,
            _ => 1,
        };
        if row_count == 0 || count.is_some_and(|count| count != row_count) {
            return None;
        }
        count = Some(row_count);
    }
    count
}

fn history_series_rows(value: &Value, n: usize, nh: usize) -> usize {
    match value {
        Value::Array(array) => history_array_rows(array, n).min(nh),
        Value::Object(object) => history_object_rows(object, n, nh),
        _ if nh == 1 && n == 1 && !value.is_null() => 1,
        _ => 0,
    }
}

fn history_scalar_object_rows(object: &Map<String, Value>, nh: usize) -> usize {
    let mut rows = 0;
    for row in 0..nh.min(object.len()) {
        let Some(key) = history_row_key(object, row) else {
            break;
        };
        let Some(value) = object.get(&key) else {
            break;
        };
        if value.is_array() || value.is_object() {
            break;
        }
        rows += 1;
    }
    rows
}

fn history_scalar_series_rows(value: &Value, nh: usize) -> usize {
    match value {
        Value::Array(array) => array.len().min(nh),
        Value::Object(object) => history_scalar_object_rows(object, nh),
        _ if nh == 1 && !value.is_null() => 1,
        _ => 0,
    }
}

fn history_row_key(object: &Map<String, Value>, row: usize) -> Option<String> {
    // A keyed history has one indexing convention for the whole object.  In
    // particular, a one-based object contains key "1" for its first row; it
    // must not be interpreted as the second row merely because that key exists.
    if object.contains_key("0") {
        Some(row.to_string())
    } else {
        Some((row + 1).to_string())
    }
}

fn history_shape(history: &Value) -> Option<(usize, usize)> {
    let shape = history.get("shape")?.as_array()?;
    if shape.len() != 2 {
        return None;
    }
    let n = usize::try_from(as_u64(&shape[0])?).ok()?;
    let nh = usize::try_from(as_u64(&shape[1])?).ok()?;
    Some((n, nh))
}

fn history_shape_issue(history: &Value, method: &str, path: &str) -> Option<Issue> {
    let shape = history.get("shape")?;
    let invalid = |message: String| {
        Issue::new(
            "error",
            "invalid_history_shape",
            "",
            Some(method),
            path,
            message,
        )
    };
    let Some(dimensions) = shape.as_array() else {
        return Some(invalid(
            "history shape must be an array [n, nh]".to_string(),
        ));
    };
    if dimensions.len() != 2 {
        return Some(invalid(format!(
            "history shape must have two dimensions, found {}",
            dimensions.len()
        )));
    }
    let mut parsed = [0_usize; 2];
    for (index, dimension) in dimensions.iter().enumerate() {
        let Some(value) = as_u64(dimension).and_then(|value| usize::try_from(value).ok()) else {
            return Some(invalid(format!(
                "history dimension {index} is not a non-negative integer"
            )));
        };
        parsed[index] = value;
    }
    if parsed[0] == 0 || parsed[1] == 0 {
        return Some(Issue::new(
            "warning",
            "history_zero_dimension",
            "",
            Some(method),
            path,
            format!(
                "history shape [{}, {}] has a zero dimension; no rows can be rendered",
                parsed[0], parsed[1]
            ),
        ));
    }
    if parsed[0].checked_mul(parsed[1]).is_none() {
        return Some(invalid(
            "history dimensions overflow the row size".to_string(),
        ));
    }
    None
}

fn infer_history_rows(
    history: &Value,
    n: usize,
    state_keys: &[&str],
    scalar_keys: &[&str],
) -> usize {
    let mut inferred = 0_usize;
    for key in state_keys {
        let Some(value) = history.get(*key) else {
            continue;
        };
        let rows = match value {
            Value::Array(array) => history_array_rows(array, n),
            Value::Object(object) => history_object_rows(object, n, usize::MAX),
            _ if n == 1 && !value.is_null() => 1,
            _ => 0,
        };
        inferred = inferred.max(rows);
    }
    for key in scalar_keys {
        let Some(value) = history.get(*key) else {
            continue;
        };
        let rows = match value {
            Value::Array(array) => array.len(),
            Value::Object(object) => history_scalar_object_rows(object, usize::MAX),
            _ if !value.is_null() => 1,
            _ => 0,
        };
        inferred = inferred.max(rows);
    }
    inferred
}

fn nested_history_layouts(array: &[Value], n: usize, nh: usize) -> (bool, bool) {
    if n == 0 || nh == 0 || !array.iter().any(Value::is_array) {
        return (false, false);
    }
    let row_major = array.len() == nh
        && array
            .iter()
            .all(|row| row.as_array().is_some_and(|states| states.len() == n));
    let state_major = array.len() == n
        && array
            .iter()
            .all(|state| state.as_array().is_some_and(|rows| rows.len() == nh));
    (row_major, state_major)
}

fn nested_history_layout(array: &[Value], n: usize, nh: usize) -> bool {
    let (row_major, state_major) = nested_history_layouts(array, n, nh);
    // The renderer uses the documented state-fastest/row-major interpretation
    // when both are possible; callers diagnose that square ambiguity.
    row_major || state_major
}

fn nested_history_layout_ambiguous(array: &[Value], n: usize, nh: usize) -> bool {
    let (row_major, state_major) = nested_history_layouts(array, n, nh);
    row_major && state_major
}

fn history_state_count(
    history: &Map<String, Value>,
    shape: Option<(usize, usize)>,
    current_count: usize,
) -> usize {
    if let Some((n, nh)) = shape {
        if n == 0 || nh == 0 {
            return 0;
        }
        for key in CIPSI_HISTORY_STATE_KEYS {
            let Some(value) = history.get(*key) else {
                continue;
            };
            if value.is_null() {
                continue;
            }
            // Only trust a declared state count when recorded data can support
            // at least one complete row.  Object-backed and scalar singleton
            // histories are valid too.  This also keeps malformed huge shapes
            // from becoming allocation counts.
            let supported = match value {
                Value::Array(array) => {
                    nested_history_layout(array, n, nh) || history_array_rows(array, n) > 0
                }
                Value::Object(object) => history_object_rows(object, n, nh) > 0,
                _ => n == 1 && nh == 1,
            };
            if supported {
                return n;
            }
        }
    }
    if shape.is_none() && history.get("shape").is_none() && current_count == 0 {
        for key in CIPSI_HISTORY_STATE_KEYS {
            if let Some(object) = history.get(*key).and_then(Value::as_object) {
                if let Some(n) = history_object_state_count(object) {
                    return n;
                }
            }
        }
    }
    current_count
}

fn check_state_arrays(raw: &Value, file: &str, method: &str) -> Vec<Issue> {
    let mut issues = Vec::new();
    let Some(states) = raw.get("states") else {
        return issues;
    };
    let path = format!("results.{method}.states");
    if let Some(object) = states.as_object() {
        let numeric_keys: Vec<_> = object
            .keys()
            .filter(|key| key.parse::<usize>().is_ok())
            .collect();
        if !numeric_keys.is_empty() && object.len() != numeric_keys.len() {
            issues.push(Issue::new(
                "warning",
                "mixed_state_snapshot",
                file,
                Some(method),
                &path,
                "numeric state objects and quantity arrays are mixed; the snapshot may be torn",
            ));
        }
        let mut lengths = BTreeSet::new();
        for (key, value) in object {
            if key.parse::<usize>().is_ok() {
                continue;
            }
            if let Some(array) = value.as_array() {
                lengths.insert(array.len());
            }
        }
        if lengths.len() > 1 {
            issues.push(Issue::new(
                "error",
                "state_array_length_mismatch",
                file,
                Some(method),
                &path,
                format!("current state arrays have different lengths: {lengths:?}"),
            ));
        }
    }
    issues
}

fn scf_method(raw: &Value, mode: HistoryMode) -> (Value, Vec<Issue>) {
    let mut issues = Vec::new();
    if !raw.is_object() {
        issues.push(Issue::new(
            "warning",
            "method_type",
            "",
            Some("scf"),
            "results.scf",
            "SCF result is not an object; recursive fallback is used",
        ));
        let mut object = method_base("scf", "fallback", raw);
        object.insert("value".to_string(), fallback(raw));
        return (Value::Object(object), issues);
    }
    let object = raw.as_object().expect("checked object");
    for key in SCF_NUMERIC_KEYS {
        if scf_field(object, key).is_some_and(Value::is_object) {
            issues.push(Issue::new(
                "error",
                "scf_scalar_type",
                "",
                Some("scf"),
                &format!("results.scf.{key}"),
                "SCF numeric field must be a scalar, not an object",
            ));
        }
    }
    let mut out = method_base("scf", "scf", raw);
    for key in [
        "iteration",
        "energy",
        "delta_energy",
        "max_error_diis",
        "level_shift",
        "dim_diis",
    ] {
        out.insert(
            key.to_string(),
            clone_or_null(scf_numeric_field(object, key)),
        );
    }
    let max_diis = scf_numeric_field(object, "max_error_diis")
        .cloned()
        .unwrap_or(Value::Null);
    let dim_diis = scf_numeric_field(object, "dim_diis")
        .cloned()
        .unwrap_or(Value::Null);
    out.insert(
        "dE".to_string(),
        clone_or_null(scf_numeric_field(object, "delta_energy")),
    );
    out.insert("max_DIIS".to_string(), max_diis.clone());
    out.insert("max_error_diis".to_string(), max_diis);
    out.insert("dim_DIIS".to_string(), dim_diis.clone());
    out.insert("dim_diis".to_string(), dim_diis);
    out.insert(
        "reported_converged".to_string(),
        clone_or_null(object.get("converged")),
    );
    out.insert(
        "converged".to_string(),
        bool_or_null(object.get("converged")),
    );
    let (history, mut history_issues) = scf_history(raw, mode);
    issues.append(&mut history_issues);
    let rendered_nh = history
        .get("row_count")
        .and_then(as_u64)
        .and_then(|value| usize::try_from(value).ok())
        .unwrap_or(0);
    out.insert("history".to_string(), history);
    issues.extend(check_scf_current(raw, rendered_nh));
    (
        finish_method(
            out,
            raw,
            &[
                "iteration",
                "energy",
                "delta_energy",
                "dE",
                "max_error_diis",
                "max_DIIS",
                "level_shift",
                "dim_diis",
                "dim_DIIS",
                "converged",
                "history",
                "commit",
                "commit_metadata",
            ],
        ),
        issues,
    )
}

fn scf_history(raw: &Value, mode: HistoryMode) -> (Value, Vec<Issue>) {
    let mut issues = Vec::new();
    let Some(history) = raw.get("history") else {
        return (
            json!({
                "available": false,
                "row_count": Value::Null,
                "last_row": Value::Null,
                "rows": [],
                "note": "history unavailable; current scalars only"
            }),
            issues,
        );
    };
    let Some(object) = history.as_object() else {
        issues.push(Issue::new(
            "warning",
            "history_type",
            "",
            Some("scf"),
            "results.scf.history",
            "SCF history is not an object",
        ));
        return (
            json!({"available": false, "row_count": Value::Null, "last_row": Value::Null, "rows": [], "value": fallback(history)}),
            issues,
        );
    };
    let keys = [
        "energy",
        "delta_energy",
        "max_error_diis",
        "level_shift",
        "dim_diis",
        "converged",
        "epoch",
        "wall_time",
        "memory",
    ];
    let mut lengths = BTreeSet::new();
    for key in keys.iter().copied() {
        match scf_field(object, key) {
            Some(Value::Array(array)) => {
                lengths.insert(array.len());
            }
            Some(Value::Object(_)) if SCF_NUMERIC_KEYS.contains(&key) => {
                issues.push(Issue::new(
                    "error",
                    "scf_history_scalar_type",
                    "",
                    Some("scf"),
                    &format!("results.scf.history.{key}"),
                    "SCF numeric history field must be an array or scalar, not an object",
                ));
            }
            Some(Value::Object(_)) => {}
            // A whole-field null is unavailable metadata, not a singleton
            // series. Null elements inside an array still count as rows.
            Some(Value::Null) | None => {}
            // A scalar is a valid one-row history. If it is mixed with a
            // longer series, the length check below reports the inconsistency
            // and rendering is bounded by the common row count.
            Some(_) => {
                lengths.insert(1);
            }
        }
    }
    let has_data = keys.iter().any(|key| {
        scf_field(object, key).is_some_and(|value| !value.is_null() && !value.is_object())
    });
    if let Some(value) = scf_field(object, "converged") {
        if let Value::Array(values) = value {
            for (index, value) in values.iter().enumerate() {
                check_logical(
                    Some(value),
                    Some("scf"),
                    &format!("results.scf.history.converged[{index}]"),
                    &mut issues,
                );
            }
        } else {
            check_logical(
                Some(value),
                Some("scf"),
                "results.scf.history.converged",
                &mut issues,
            );
        }
    }
    if lengths.len() > 1 {
        issues.push(Issue::new(
            "error",
            "scf_history_length_mismatch",
            "",
            Some("scf"),
            "results.scf.history",
            format!("SCF history arrays have different lengths: {lengths:?}"),
        ));
    }
    if lengths.len() == 1 && lengths.contains(&0) {
        issues.push(Issue::new(
            "error",
            "scf_history_empty",
            "",
            Some("scf"),
            "results.scf.history",
            "SCF history contains an empty series and no complete rows",
        ));
    }
    let row_count = lengths.iter().next().copied().unwrap_or(0);
    let row = |index: usize| scf_row(object, index, row_count);
    let last_index = row_count.checked_sub(1);
    let last_row = last_index.map(&row).unwrap_or(Value::Null);
    let rows = match mode {
        HistoryMode::None => Vec::new(),
        HistoryMode::Last => last_index.map(|index| vec![row(index)]).unwrap_or_default(),
        HistoryMode::All => (0..row_count).map(row).collect(),
    };
    let last_row = if mode == HistoryMode::None {
        Value::Null
    } else {
        last_row
    };
    let extra = extra_fields(
        history,
        &[
            "energy",
            "delta_energy",
            "dE",
            "max_error_diis",
            "max_DIIS",
            "level_shift",
            "dim_diis",
            "dim_DIIS",
            "converged",
            "epoch",
            "wall_time",
            "memory",
        ],
    );
    let mut result = json!({
        "available": has_data,
        "row_count": row_count,
        "last_row": last_row,
        "rows": rows,
        "note": "per-run history; rows are never merged across files"
    });
    if extra.as_object().is_some_and(|extra| !extra.is_empty()) {
        result["extra"] = extra;
    }
    (result, issues)
}

fn scf_row(history: &Map<String, Value>, row: usize, row_count: usize) -> Value {
    let get = |key: &str| -> Value {
        scf_field(history, key)
            .and_then(|value| match value {
                Value::Array(array) => array.get(row).cloned(),
                Value::Object(_) => None,
                _ if row_count == 1 => Some(value.clone()),
                _ => None,
            })
            .unwrap_or(Value::Null)
    };
    let converged = get("converged");
    json!({
        "iteration": row + 1,
        "energy": get("energy"),
        "delta_energy": get("delta_energy"),
        "dE": get("delta_energy"),
        "max_error_diis": get("max_error_diis"),
        "max_DIIS": get("max_error_diis"),
        "level_shift": get("level_shift"),
        "dim_diis": get("dim_diis"),
        "dim_DIIS": get("dim_diis"),
        "reported_converged": converged,
        "converged": bool_or_null(Some(&converged)),
        "epoch": get("epoch"),
        "wall_time": get("wall_time"),
        "memory": get("memory")
    })
}

fn check_scf_current(raw: &Value, rendered_nh: usize) -> Vec<Issue> {
    let mut issues = Vec::new();
    let Some(raw_object) = raw.as_object() else {
        return issues;
    };
    let Some(history) = raw.get("history").and_then(Value::as_object) else {
        return issues;
    };
    if rendered_nh == 0 {
        return issues;
    }
    let row = rendered_nh - 1;
    let keys = [
        "energy",
        "delta_energy",
        "max_error_diis",
        "level_shift",
        "dim_diis",
        "converged",
    ];
    for key in keys {
        let current = scf_field(raw_object, key)
            .or_else(|| scf_field_present(raw_object, key).filter(|value| value.is_null()));
        let history_value = scf_field(history, key)
            .or_else(|| scf_field_present(history, key).filter(|value| value.is_null()));
        if current.is_none() && history_value.is_none() {
            continue;
        }
        let last = history_value.and_then(|value| match value {
            Value::Array(array) => array.get(row).cloned(),
            _ if rendered_nh == 1 => Some(value.clone()),
            _ => None,
        });
        check_current_history_value(
            &mut issues,
            "scf",
            format!("results.scf.{key}"),
            current,
            last,
            key,
            key == "converged",
        );
    }
    if let Some(iteration) = raw.get("iteration").and_then(as_u64) {
        let expected = rendered_nh as u64;
        if iteration != expected {
            issues.push(Issue::new(
                "warning",
                "scf_iteration_history_mismatch",
                "",
                Some("scf"),
                "results.scf.iteration",
                format!("current iteration {iteration} differs from history row count {expected}"),
            ));
        }
    }
    issues
}

fn ks_method(raw: &Value) -> (Value, Vec<Issue>) {
    if !raw.is_object() {
        return method_type_fallback("ks", raw);
    }
    let mut object = method_base("ks", "ks", raw);
    if let Some(values) = raw.as_object() {
        for key in [
            "one_e_energy",
            "two_e_energy",
            "exchange_dft",
            "correlation_dft",
        ] {
            object.insert(key.to_string(), clone_or_null(values.get(key)));
        }
    } else {
        object.insert("value".to_string(), fallback(raw));
    }
    (
        finish_method(
            object,
            raw,
            &[
                "one_e_energy",
                "two_e_energy",
                "exchange_dft",
                "correlation_dft",
                "commit",
                "commit_metadata",
            ],
        ),
        Vec::new(),
    )
}

fn casscf_method(raw: &Value, file: &str) -> (Value, Vec<Issue>) {
    if !raw.is_object() {
        return method_type_fallback("casscf", raw);
    }
    let issues = check_state_arrays(raw, file, "casscf");
    let mut object = method_base("casscf", "casscf", raw);
    for key in ["iteration", "energy", "norm_grad"] {
        object.insert(key.to_string(), clone_or_null(raw.get(key)));
    }
    object.insert(
        "iteration_basis".to_string(),
        json!("1-based outer iteration"),
    );
    object.insert(
        "reported_converged".to_string(),
        clone_or_null(raw.get("converged")),
    );
    object.insert("converged".to_string(), bool_or_null(raw.get("converged")));
    let states = raw.get("states");
    let numbers = state_numbers(states, 0);
    let mut values = Vec::new();
    for (index, number) in numbers.iter().copied().enumerate() {
        let raw_value = raw_state(states, &numbers, index);
        let mut state = make_state(number, StateValues::current(states, &numbers, index));
        merge_raw_state(&mut state, raw_value);
        values.push(state);
    }
    let (values, excitations) = finalize_states(values);
    object.insert("state_numbers".to_string(), json!(numbers));
    object.insert("states".to_string(), Value::Array(values));
    object.insert("excitations".to_string(), excitations);
    (
        finish_method(
            object,
            raw,
            &[
                "iteration",
                "energy",
                "norm_grad",
                "converged",
                "states",
                "commit",
                "commit_metadata",
            ],
        ),
        issues,
    )
}

fn mo_opt_method(raw: &Value) -> (Value, Vec<Issue>) {
    if !raw.is_object() {
        return method_type_fallback("mo_opt", raw);
    }
    let mut object = method_base("mo_opt", "mo_opt", raw);
    if let Some(values) = raw.as_object() {
        for key in [
            "iteration",
            "n_det",
            "energy_cipsi",
            "energy_opt",
            "delta_energy",
        ] {
            object.insert(key.to_string(), clone_or_null(values.get(key)));
        }
        object.insert("cycle".to_string(), clone_or_null(values.get("iteration")));
    } else {
        object.insert("value".to_string(), fallback(raw));
    }
    object.insert(
        "iteration_basis".to_string(),
        json!("0-based orbital cycle"),
    );
    object.insert(
        "convergence_note".to_string(),
        json!("no convergence is recorded or inferred"),
    );
    (
        finish_method(
            object,
            raw,
            &[
                "iteration",
                "n_det",
                "energy_cipsi",
                "energy_opt",
                "delta_energy",
                "commit",
                "commit_metadata",
            ],
        ),
        Vec::new(),
    )
}

fn symmetry_method(raw: &Value) -> (Value, Vec<Issue>) {
    if !raw.is_object() {
        return method_type_fallback("symmetry", raw);
    }
    let mut issues = Vec::new();
    let mut object = method_base("symmetry", "symmetry", raw);
    object.insert("group".to_string(), clone_or_null(raw.get("group")));
    object.insert("n_irrep".to_string(), clone_or_null(raw.get("n_irrep")));
    let states = raw.get("states");
    let mut entries: Vec<(usize, &Value)> = Vec::new();
    if let Some(state_object) = states.and_then(Value::as_object) {
        for (key, value) in state_object {
            match key.parse::<usize>() {
                Ok(number) => entries.push((number, value)),
                Err(_) => issues.push(Issue::new(
                    "warning",
                    "nonnumeric_state_key",
                    "",
                    Some("symmetry"),
                    &format!("results.symmetry.states.{key}"),
                    "symmetry state keys must be numeric; key retained in extra",
                )),
            }
        }
        entries.sort_by_key(|(number, _)| *number);
    } else if let Some(array) = states.and_then(Value::as_array) {
        entries.extend(
            array
                .iter()
                .enumerate()
                .map(|(index, value)| (index + 1, value)),
        );
    }
    let mut state_values = Vec::new();
    for (number, state) in entries {
        let mut value = fallback(state);
        if let Some(state_object) = value.as_object_mut() {
            state_object.insert("state".to_string(), json!(number));
            state_object.insert(
                "irrep".to_string(),
                clone_or_null(state_object.get("irrep")),
            );
            state_object.insert(
                "purity".to_string(),
                clone_or_null(state_object.get("purity")),
            );
        } else {
            value = json!({"state": number, "value": value});
        }
        state_values.push(value);
    }
    object.insert(
        "state_numbers".to_string(),
        json!(
            state_values
                .iter()
                .map(|state| state["state"].clone())
                .collect::<Vec<_>>()
        ),
    );
    object.insert("states".to_string(), Value::Array(state_values));
    object.insert(
        "state_count".to_string(),
        json!(object["states"].as_array().map_or(0, Vec::len)),
    );
    if object["states"].as_array().is_some_and(Vec::is_empty) {
        object.insert(
            "note".to_string(),
            json!("MO-only symmetry report; no state irreps were recorded"),
        );
    }
    (
        finish_method(
            object,
            raw,
            &["group", "n_irrep", "states", "commit", "commit_metadata"],
        ),
        issues,
    )
}

fn tc_scf_method(raw: &Value) -> (Value, Vec<Issue>) {
    let mut object = method_base("tc_scf", "tc_scf", raw);
    let mut issues = Vec::new();
    if let Some(values) = raw.as_object() {
        let mut fields = Map::new();
        let mut nested = Map::new();
        for (key, value) in values {
            if is_scalar(value) {
                fields.insert(key.clone(), value.clone());
                if !matches!(
                    key.as_str(),
                    "name"
                        | "renderer"
                        | "commit"
                        | "commit_metadata"
                        | "commit_seq"
                        | "last_committed_row"
                        | "metadata_note"
                        | "extra"
                        | "fields"
                        | "nested"
                        | "scalars"
                        | "wall_time_unit"
                        | "reported_converged"
                        | "converged"
                ) {
                    object.insert(key.clone(), value.clone());
                }
            } else {
                nested.insert(key.clone(), fallback(value));
            }
        }
        object.insert("fields".to_string(), Value::Object(fields));
        if !nested.is_empty() {
            object.insert("nested".to_string(), Value::Object(nested));
        }
        object.insert("scalars".to_string(), collect_scalars(raw, ""));
        if values.contains_key("wall_time_min") {
            object.insert("wall_time_unit".to_string(), json!("minutes"));
        }
        object.insert(
            "reported_converged".to_string(),
            clone_or_null(values.get("converged")),
        );
        object.insert(
            "converged".to_string(),
            bool_or_null(values.get("converged")),
        );
        for key in [
            "iteration",
            "scf_tc_energy",
            "energy_1e",
            "energy_2e",
            "energy_3e",
            "ao_residual",
            "delta_energy",
            "diis_error",
            "level_shift",
            "diis_size",
            "wall_time_min",
            "saved",
        ] {
            if !values.contains_key(key) {
                issues.push(Issue::new(
                    "warning",
                    "tc_scalar_missing",
                    "",
                    Some("tc_scf"),
                    &format!("results.tc_scf.{key}"),
                    "TC-SCF scalar field is absent; this may be an interrupted snapshot",
                ));
            }
        }
    } else {
        object.insert("value".to_string(), fallback(raw));
        issues.push(Issue::new(
            "warning",
            "method_type",
            "",
            Some("tc_scf"),
            "results.tc_scf",
            "TC-SCF result is not an object",
        ));
    }
    (
        finish_method(
            object,
            raw,
            &[
                "iteration",
                "scf_tc_energy",
                "energy_1e",
                "energy_2e",
                "energy_3e",
                "ao_residual",
                "delta_energy",
                "diis_error",
                "level_shift",
                "diis_size",
                "wall_time_min",
                "saved",
                "converged",
                "commit",
                "commit_metadata",
            ],
        ),
        issues,
    )
}

fn is_scalar(value: &Value) -> bool {
    !value.is_object() && !value.is_array()
}

fn collect_scalars(value: &Value, prefix: &str) -> Value {
    let mut result = Vec::new();
    collect_scalars_into(value, prefix, &mut result);
    Value::Array(result)
}

fn collect_scalars_into(value: &Value, prefix: &str, result: &mut Vec<Value>) {
    match value {
        Value::Object(object) => {
            for (key, value) in object {
                let path = if prefix.is_empty() {
                    key.clone()
                } else {
                    format!("{prefix}.{key}")
                };
                collect_scalars_into(value, &path, result);
            }
        }
        Value::Array(array) => {
            for (index, value) in array.iter().enumerate() {
                collect_scalars_into(value, &format!("{prefix}[{index}]"), result);
            }
        }
        _ => result.push(json!({"path": prefix, "label": prefix, "value": value})),
    }
}

fn check_cipsi_zero_states(raw: &Value, method: &str, file: &str) -> Vec<Issue> {
    let Some(states) = raw.get("states") else {
        // A header-only/partial document is valid; an explicitly empty state
        // container is different and is reported as torn input.
        return Vec::new();
    };
    if state_numbers(Some(states), 0).is_empty() {
        vec![Issue::new(
            "error",
            "cipsi_zero_states",
            file,
            Some(method),
            &format!("results.{method}.states"),
            "the state container is present but contains no states",
        )]
    } else {
        Vec::new()
    }
}

fn cipsi_method(raw: &Value, mode: HistoryMode, file: &str) -> (Value, Vec<Issue>) {
    let mut issues = check_state_arrays(raw, file, "cipsi");
    if !raw.is_object() {
        issues.push(Issue::new(
            "warning",
            "method_type",
            "",
            Some("cipsi"),
            "results.cipsi",
            "CIPSI result is not an object; recursive fallback is used",
        ));
        let mut object = method_base("cipsi", "fallback", raw);
        object.insert("value".to_string(), fallback(raw));
        return (Value::Object(object), issues);
    }
    issues.extend(check_cipsi_zero_states(raw, "cipsi", file));

    let mut object = method_base("cipsi", "cipsi", raw);
    for key in ["algorithm", "n_det", "n_cfg"] {
        object.insert(key.to_string(), clone_or_null(raw.get(key)));
    }
    object.insert(
        "reported_converged".to_string(),
        clone_or_null(raw.get("converged")),
    );
    object.insert("converged".to_string(), bool_or_null(raw.get("converged")));

    let states = raw.get("states");
    let numbers = state_numbers(states, 0);
    let mut values = Vec::new();
    for (index, number) in numbers.iter().copied().enumerate() {
        let raw_value = raw_state(states, &numbers, index);
        let mut state = make_state(number, StateValues::current(states, &numbers, index));
        merge_raw_state(&mut state, raw_value);
        values.push(state);
    }
    let (values, excitations) = finalize_states(values);
    object.insert("state_numbers".to_string(), json!(numbers));
    object.insert("states".to_string(), Value::Array(values));
    object.insert("excitations".to_string(), excitations);

    let (history, mut history_issues) = cipsi_history(raw, mode, numbers.len(), "cipsi");
    issues.append(&mut history_issues);
    let rendered_nh = history
        .get("row_count")
        .and_then(as_u64)
        .and_then(|value| usize::try_from(value).ok())
        .unwrap_or(0);
    object.insert("history".to_string(), history);
    issues.extend(check_cipsi_current(raw, &numbers, "cipsi", rendered_nh));

    (
        finish_method(
            object,
            raw,
            &[
                "algorithm",
                "n_det",
                "n_cfg",
                "states",
                "history",
                "converged",
                "commit",
                "commit_metadata",
            ],
        ),
        issues,
    )
}

fn history_scalar_value(history: &Value, key: &str, row: usize, nh: usize) -> Value {
    history_scalar_value_option(history, key, row, nh).unwrap_or(Value::Null)
}

fn history_scalar_value_option(history: &Value, key: &str, row: usize, nh: usize) -> Option<Value> {
    let value = history.get(key)?;
    if nh == 0 {
        return None;
    }
    match value {
        Value::Array(array) => {
            if row < array.len() && row < nh {
                array.get(row).cloned()
            } else {
                None
            }
        }
        Value::Object(object) => {
            let key = history_row_key(object, row)?;
            let value = object.get(&key)?;
            if value.is_array() || value.is_object() {
                None
            } else {
                Some(value.clone())
            }
        }
        _ if nh == 1 && row == 0 => Some(value.clone()),
        _ => None,
    }
}

fn cipsi_row(history: &Value, row: usize, n: usize, nh: usize, numbers: &[usize]) -> Value {
    let mut states = Vec::new();
    for state in 0..n {
        let number = numbers.get(state).copied().unwrap_or(state + 1);
        states.push(make_state(
            number,
            StateValues::history(history, row, state, n, nh),
        ));
    }
    let (states, excitations) = finalize_states(states);
    let mut object = Map::new();
    object.insert("row".to_string(), json!(row));
    // This is an ordinal within the stored window, not a lifetime CIPSI
    // iteration number.  The rolling n_iter value remains at history level.
    object.insert("iteration".to_string(), json!(row + 1));
    object.insert("states".to_string(), Value::Array(states));
    object.insert("excitations".to_string(), excitations);
    for key in [
        "n_det",
        "n_cfg",
        "pt2_windows",
        "pt2_tasks",
        "samples",
        "pt2_time",
        "pt2_epoch_start",
        "pt2_epoch_end",
        "epoch",
        "wall_time",
        "memory",
    ] {
        object.insert(key.to_string(), history_scalar_value(history, key, row, nh));
    }
    Value::Object(object)
}

fn cipsi_history(
    raw: &Value,
    mode: HistoryMode,
    current_count: usize,
    method: &str,
) -> (Value, Vec<Issue>) {
    let mut issues = Vec::new();
    let Some(history) = raw.get("history") else {
        return (
            json!({
                "available": false,
                "row_count": Value::Null,
                "last_row": Value::Null,
                "rows": [],
                "note": "history unavailable; current states only"
            }),
            issues,
        );
    };
    let history_path = format!("results.{method}.history");
    if !history.is_object() {
        issues.push(Issue::new(
            "warning",
            "history_type",
            "",
            Some(method),
            &history_path,
            "CIPSI history is not an object; its value is retained recursively",
        ));
        return (
            json!({
                "available": false,
                "row_count": Value::Null,
                "last_row": Value::Null,
                "rows": [],
                "value": fallback(history)
            }),
            issues,
        );
    }

    if let Some(issue) = history_shape_issue(history, method, &format!("{history_path}.shape")) {
        issues.push(issue);
    }
    let shape = history_shape(history);
    let n = history_state_count(
        history.as_object().expect("history object checked"),
        shape,
        current_count,
    );
    let inferred_nh = if n == 0 {
        0
    } else {
        infer_history_rows(
            history,
            n,
            CIPSI_HISTORY_STATE_KEYS,
            CIPSI_HISTORY_SCALAR_KEYS,
        )
    };
    let declared_nh = shape.map(|shape| shape.1);
    // Looking up a row uses the declared row width when it is present.  The
    // actual arrays, rather than that declaration, bound materialization.
    let lookup_nh = declared_nh.unwrap_or(inferred_nh);
    let mut supported_nh = usize::MAX;
    let mut saw_series = false;
    for key in CIPSI_HISTORY_STATE_KEYS {
        if let Some(value) = history.get(*key) {
            // A whole-field null is unavailable metadata, not a zero-row
            // series.  Null elements inside an array still count as recorded
            // values and are handled by StateValues' recorded set.
            if value.is_null() {
                continue;
            }
            saw_series = true;
            supported_nh = supported_nh.min(history_series_rows(value, n, lookup_nh));
        }
    }
    for key in CIPSI_HISTORY_SCALAR_KEYS {
        if let Some(value) = history.get(*key) {
            if value.is_null() {
                continue;
            }
            saw_series = true;
            supported_nh = supported_nh.min(history_scalar_series_rows(value, lookup_nh));
        }
    }
    let mut nh = if n == 0 || !saw_series {
        0
    } else {
        supported_nh
    };
    let has_data = CIPSI_HISTORY_STATE_KEYS
        .iter()
        .chain(CIPSI_HISTORY_SCALAR_KEYS.iter())
        .any(|key| history.get(*key).is_some_and(|value| !value.is_null()));
    if declared_nh.is_some_and(|declared| declared != inferred_nh) && n > 0 {
        issues.push(Issue::new(
            "error",
            "history_row_count_mismatch",
            "",
            Some(method),
            &format!("{history_path}.shape"),
            format!(
                "declared {} rows but the recorded arrays support {inferred_nh}",
                declared_nh.unwrap_or(0)
            ),
        ));
    }
    let numbers: Vec<usize> = if n == 0 || nh == 0 {
        Vec::new()
    } else {
        history_state_numbers(raw.get("states"), n)
    };
    if n > 0 && nh > 0 && numbers.len() != n {
        issues.push(Issue::new(
            "error",
            "history_state_count_invalid",
            "",
            Some(method),
            &format!("{history_path}.shape"),
            "history state count cannot be safely materialized from the recorded data",
        ));
        nh = 0;
    }
    let make_row = |row| cipsi_row(history, row, n, lookup_nh, &numbers);
    let last_index = nh.checked_sub(1);
    let last_row = if mode == HistoryMode::None {
        Value::Null
    } else {
        last_index.map(&make_row).unwrap_or(Value::Null)
    };
    let rows: Vec<Value> = match mode {
        HistoryMode::None => Vec::new(),
        HistoryMode::Last => last_index
            .map(|row| vec![make_row(row)])
            .unwrap_or_default(),
        HistoryMode::All => (0..nh).map(make_row).collect(),
    };
    let mut note =
        "n_iter is a rolling window (at most 8), not the lifetime row count; rows are never merged across files".to_string();
    if nh < inferred_nh || declared_nh.is_some_and(|declared| nh < declared) {
        note.push_str("; rows unsupported by a short series were suppressed");
    }
    let mut result = json!({
        "available": has_data,
        "row_count": nh,
        "declared_row_count": declared_nh.map(|value| json!(value)).unwrap_or(Value::Null),
        "n_iter": clone_or_null(history.get("n_iter")),
        "n_iter_max": clone_or_null(history.get("n_iter_max")),
        "shape": shape.map(|shape| json!([shape.0, shape.1])).unwrap_or_else(|| clone_or_null(history.get("shape"))),
        "storage": "state-fastest; shape [n, nh] in Fortran order",
        "last_row": last_row,
        "rows": rows,
        "note": note
    });
    let extra = extra_fields(history, CIPSI_HISTORY_KNOWN_KEYS);
    if extra.as_object().is_some_and(|extra| !extra.is_empty()) {
        result["extra"] = extra;
    }
    issues.extend(check_cipsi_history(
        raw,
        method,
        shape,
        inferred_nh,
        current_count,
    ));
    (result, issues)
}

fn check_cipsi_history(
    raw: &Value,
    method: &str,
    shape: Option<(usize, usize)>,
    inferred_nh: usize,
    current_count: usize,
) -> Vec<Issue> {
    let mut issues = Vec::new();
    let Some(history) = raw.get("history").and_then(Value::as_object) else {
        return issues;
    };
    let history_path = format!("results.{method}.history");
    let n = shape
        .map(|shape| shape.0)
        .unwrap_or_else(|| history_state_count(history, None, current_count));
    let nh = shape.map(|shape| shape.1).unwrap_or(inferred_nh);
    let empty_series = CIPSI_HISTORY_STATE_KEYS
        .iter()
        .chain(CIPSI_HISTORY_SCALAR_KEYS.iter())
        .any(|key| {
            history.get(*key).is_some_and(|value| match value {
                Value::Array(array) => array.is_empty(),
                Value::Object(object) => object.is_empty(),
                _ => false,
            })
        });
    if shape.is_none() && n > 0 && nh == 0 && empty_series {
        issues.push(Issue::new(
            "error",
            "cipsi_history_empty",
            "",
            Some(method),
            &history_path,
            "CIPSI history contains an empty series and no complete rows",
        ));
    }
    if n > 0 && current_count > 0 && n != current_count {
        issues.push(Issue::new(
            "error",
            "cipsi_state_count_mismatch",
            "",
            Some(method),
            &format!("{history_path}.shape"),
            format!("history has {n} states but the current snapshot has {current_count}"),
        ));
    }
    if n == 0 {
        return issues;
    }
    let expected = n.checked_mul(nh);
    for key in CIPSI_HISTORY_STATE_KEYS {
        let Some(value) = history.get(*key) else {
            continue;
        };
        let path = format!("{history_path}.{key}");
        match value {
            Value::Array(array) => {
                if array.iter().any(Value::is_array) {
                    if nested_history_layout_ambiguous(array, n, nh) {
                        issues.push(Issue::new(
                            "error",
                            "cipsi_history_layout_ambiguous",
                            "",
                            Some(method),
                            &path,
                            "square nested history is ambiguous between row-major and state-major storage",
                        ));
                    }
                    if !nested_history_layout(array, n, nh) {
                        issues.push(Issue::new(
                            "error",
                            "cipsi_history_layout_mismatch",
                            "",
                            Some(method),
                            &path,
                            format!("nested array does not match shape [{n}, {nh}]"),
                        ));
                    }
                    continue;
                }
                if expected.is_some_and(|expected| array.len() != expected) {
                    issues.push(Issue::new(
                        "error",
                        "cipsi_history_length_mismatch",
                        "",
                        Some(method),
                        &path,
                        format!(
                            "expected {} state-fastest values for shape [{n}, {nh}], found {}",
                            expected.unwrap_or(0),
                            array.len()
                        ),
                    ));
                }
            }
            Value::Object(object) => {
                let rows = history_object_rows(object, n, usize::MAX);
                let expected = shape.map(|shape| shape.1).unwrap_or(inferred_nh);
                if rows != expected {
                    issues.push(Issue::new(
                        "error",
                        "cipsi_history_length_mismatch",
                        "",
                        Some(method),
                        &path,
                        format!("expected {expected} keyed rows, found {rows}"),
                    ));
                } else if shape.is_none() {
                    let recorded_rows = history_object_recorded_rows(object);
                    if recorded_rows != rows {
                        issues.push(Issue::new(
                            "error",
                            "cipsi_history_length_mismatch",
                            "",
                            Some(method),
                            &path,
                            format!(
                                "recorded keyed rows do not match the current state count {n}: {recorded_rows} recorded rows, {rows} complete"
                            ),
                        ));
                    }
                }
            }
            _ if !value.is_null() && !(n == 1 && nh == 1) => {
                issues.push(Issue::new(
                    "error",
                    "cipsi_history_scalar_type",
                    "",
                    Some(method),
                    &path,
                    "state history entries must be arrays unless the history is a single state and row",
                ));
            }
            _ => {}
        }
    }
    for key in CIPSI_HISTORY_SCALAR_KEYS {
        let Some(value) = history.get(*key) else {
            continue;
        };
        let path = format!("{history_path}.{key}");
        match value {
            Value::Array(array) => {
                if array.len() != nh {
                    issues.push(Issue::new(
                        "error",
                        "cipsi_history_scalar_length_mismatch",
                        "",
                        Some(method),
                        &path,
                        format!("expected {nh} rows, found {}", array.len()),
                    ));
                }
            }
            Value::Object(object) => {
                let rows = history_scalar_object_rows(object, usize::MAX);
                if rows != nh {
                    issues.push(Issue::new(
                        "error",
                        "cipsi_history_scalar_length_mismatch",
                        "",
                        Some(method),
                        &path,
                        format!("expected {nh} keyed rows, found {rows}"),
                    ));
                }
            }
            _ if !value.is_null() && nh != 1 => {
                issues.push(Issue::new(
                    "error",
                    "cipsi_history_scalar_type",
                    "",
                    Some(method),
                    &path,
                    "scalar history entries must contain one value per row",
                ));
            }
            _ => {}
        }
    }
    issues
}

fn check_current_history_value(
    issues: &mut Vec<Issue>,
    method: &str,
    path: String,
    current: Option<&Value>,
    last: Option<Value>,
    description: &str,
    logical: bool,
) {
    // Absent and JSON null both mean unavailable, but either one is a
    // finding when the other side contains a recorded value.  Two unavailable
    // values are not a mismatch.
    let current_available = current.is_some_and(|value| !value.is_null());
    let last_available = last.as_ref().is_some_and(|value| !value.is_null());
    if !current_available && !last_available {
        return;
    }
    let mismatch = match (current, last.as_ref()) {
        (Some(current), Some(last)) => !same_value_with_logical(current, last, logical),
        (Some(current), None) => !current.is_null(),
        (None, Some(last)) => !last.is_null(),
        (None, None) => false,
    };
    if mismatch {
        let message = match (current, last.as_ref()) {
            (Some(current), Some(last)) if current.is_null() && !last.is_null() => {
                format!("current {description} is null but the last history row has a value")
            }
            (Some(current), Some(last)) if !current.is_null() && last.is_null() => {
                format!("last history row {description} is null but the current value is recorded")
            }
            (None, Some(last)) if !last.is_null() => {
                format!("current {description} is absent from the last history row")
            }
            (Some(current), None) if !current.is_null() => {
                format!("last history row {description} is absent")
            }
            _ => format!("current {description} differs from the last history row"),
        };
        let code = if method == "scf" {
            "scf_current_last_mismatch".to_string()
        } else {
            format!("{method}_current_history_mismatch")
        };
        issues.push(Issue::new("error", &code, "", Some(method), &path, message));
    }
}

fn check_cipsi_current(
    raw: &Value,
    numbers: &[usize],
    method: &str,
    rendered_nh: usize,
) -> Vec<Issue> {
    let mut issues = Vec::new();
    let Some(history) = raw.get("history") else {
        return issues;
    };
    let Some(history_object) = history.as_object() else {
        return issues;
    };
    let shape = history_shape(history);
    // Use the same bounded state count as cipsi_history.  In particular, a
    // malformed declared shape must not become an allocation count here.
    let n = if shape.is_some() || history.get("shape").is_none() {
        history_state_count(history_object, shape, numbers.len())
    } else {
        return issues;
    };
    let lookup_nh = if let Some(shape) = shape {
        shape.1
    } else if rendered_nh > 0 {
        // SCF-style and legacy CIPSI histories may omit shape.  The rendered
        // row count and observed states provide the same bounded lookup.
        rendered_nh
    } else {
        return issues;
    };
    if lookup_nh == 0 || n == 0 || rendered_nh == 0 || rendered_nh > lookup_nh {
        return issues;
    }
    let row = rendered_nh - 1;
    check_current_history_value(
        &mut issues,
        method,
        format!("results.{method}.n_det"),
        raw.get("n_det"),
        history_scalar_value_option(history, "n_det", row, lookup_nh),
        "n_det",
        false,
    );
    let history_numbers = history_state_numbers(raw.get("states"), n);
    for (index, number) in history_numbers.iter().copied().enumerate() {
        let current_values = numbers
            .iter()
            .position(|candidate| *candidate == number)
            .map(|current_index| StateValues::current(raw.get("states"), numbers, current_index))
            .unwrap_or_default();
        let last_values = StateValues::history(history, row, index, n, lookup_nh);
        let value_for = |values: &StateValues, key: &str| -> Option<Value> {
            match key {
                "energy" if values.is_recorded("energy") => Some(values.energy.clone()),
                "s2" if values.is_recorded("s2") => Some(values.s2.clone()),
                "pt2" if values.has_pt2_value() => Some(values.normalized_pt2()),
                "pt2_err" if values.has_pt2_err_value() => Some(values.normalized_pt2_err()),
                "rpt2" if values.is_recorded("rpt2") => Some(values.rpt2.clone()),
                "rpt2_err" if values.is_recorded("rpt2_err") => Some(values.rpt2_err.clone()),
                "variance" if values.is_recorded("variance") => Some(values.variance.clone()),
                "variance_err" if values.is_recorded("variance_err") => {
                    Some(values.variance_err.clone())
                }
                "energy_plus_pt2" => values.energy_plus_pt2_value(),
                "energy_plus_rpt2" => values.energy_plus_rpt2_value(),
                "extrapolated_energy" if values.is_recorded("extrapolated_energy") => {
                    Some(values.extrapolated_energy.clone())
                }
                "pt2_plus" if values.is_recorded("pt2_plus") => Some(values.pt2_plus.clone()),
                "pt2_minus" if values.is_recorded("pt2_minus") => Some(values.pt2_minus.clone()),
                "pt2_abs" if values.is_recorded("pt2_abs") => Some(values.pt2_abs.clone()),
                "pt2_tot" if values.is_recorded("pt2_tot") => Some(values.pt2_tot.clone()),
                "pt2_plus_err" if values.is_recorded("pt2_plus_err") => {
                    Some(values.pt2_plus_err.clone())
                }
                "pt2_minus_err" if values.is_recorded("pt2_minus_err") => {
                    Some(values.pt2_minus_err.clone())
                }
                "pt2_abs_err" if values.is_recorded("pt2_abs_err") => {
                    Some(values.pt2_abs_err.clone())
                }
                "error_pt2_minus" if values.is_recorded("error_pt2_minus") => {
                    Some(values.error_pt2_minus.clone())
                }
                "error_pt2_plus" if values.is_recorded("error_pt2_plus") => {
                    Some(values.error_pt2_plus.clone())
                }
                "error_pt2_tot" if values.is_recorded("error_pt2_tot") => {
                    Some(values.error_pt2_tot.clone())
                }
                "error_pt2_abs" if values.is_recorded("error_pt2_abs") => {
                    Some(values.error_pt2_abs.clone())
                }
                _ => None,
            }
        };
        for key in [
            "energy",
            "s2",
            "pt2",
            "pt2_err",
            "rpt2",
            "rpt2_err",
            "variance",
            "variance_err",
            "energy_plus_pt2",
            "energy_plus_rpt2",
            "extrapolated_energy",
            "pt2_plus",
            "pt2_minus",
            "pt2_abs",
            "pt2_tot",
            "pt2_plus_err",
            "pt2_minus_err",
            "pt2_abs_err",
            "error_pt2_minus",
            "error_pt2_plus",
            "error_pt2_tot",
            "error_pt2_abs",
        ] {
            let current = value_for(&current_values, key);
            let last = value_for(&last_values, key);
            // CIPSI-TC stores extrapolated energies as plugin arrays, not as
            // scalar per-row state values. Do not compare that representation
            // with the scalar history accessor.
            if key == "extrapolated_energy"
                && (current
                    .as_ref()
                    .is_some_and(|value| value.is_array() || value.is_object())
                    || last
                        .as_ref()
                        .is_some_and(|value| value.is_array() || value.is_object()))
            {
                continue;
            }
            check_current_history_value(
                &mut issues,
                method,
                format!("results.{method}.states.{number}.{key}"),
                current.as_ref(),
                last,
                &format!("state {number} {key}"),
                false,
            );
        }
    }
    issues
}

fn davidson_method(raw: &Value, mode: HistoryMode) -> (Value, Vec<Issue>) {
    let mut issues = Vec::new();
    if !raw.is_object() {
        issues.push(Issue::new(
            "warning",
            "method_type",
            "",
            Some("davidson"),
            "results.davidson",
            "Davidson result is not an object; recursive fallback is used",
        ));
        let mut object = method_base("davidson", "fallback", raw);
        object.insert("value".to_string(), fallback(raw));
        return (Value::Object(object), issues);
    }

    let mut object = method_base("davidson", "davidson", raw);
    if let Some(calls) = raw.get("calls") {
        if !calls.is_object() && !calls.is_array() {
            issues.push(Issue::new(
                "warning",
                "calls_type",
                "",
                Some("davidson"),
                "results.davidson.calls",
                "Davidson calls container is not an object or array; its value is retained",
            ));
            object.insert("value".to_string(), fallback(calls));
        }
    }
    let mut entries: Vec<(String, usize, &Value)> = Vec::new();
    let mut unclassified = Map::new();
    if let Some(calls) = raw.get("calls").and_then(Value::as_object) {
        for (key, value) in calls {
            match key.parse::<usize>() {
                Ok(number) => entries.push((key.clone(), number, value)),
                Err(_) => {
                    unclassified.insert(key.clone(), fallback(value));
                    issues.push(Issue::new(
                        "warning",
                        "nonnumeric_call_key",
                        "",
                        Some("davidson"),
                        &format!("results.davidson.calls.{key}"),
                        "Davidson call keys must be numeric; the value is retained",
                    ));
                }
            }
        }
        entries.sort_by(|left, right| left.1.cmp(&right.1).then(left.0.cmp(&right.0)));
    } else if let Some(calls) = raw.get("calls").and_then(Value::as_array) {
        entries.extend(
            calls
                .iter()
                .enumerate()
                .map(|(index, value)| ((index + 1).to_string(), index + 1, value)),
        );
    }

    let mut normalized = Vec::new();
    for (key, number, call) in entries {
        let (value, mut checks) = davidson_call(call, mode, number, &key);
        issues.append(&mut checks);
        normalized.push(value);
    }
    object.insert("calls".to_string(), Value::Array(normalized));
    object.insert(
        "call_count".to_string(),
        json!(object["calls"].as_array().map_or(0, Vec::len)),
    );
    if !unclassified.is_empty() {
        object.insert(
            "unclassified_calls".to_string(),
            Value::Object(unclassified),
        );
    }
    object.insert("qp_stop".to_string(), clone_or_null(raw.get("qp_stop")));
    object.insert(
        "stop_reason".to_string(),
        clone_or_null(raw.get("stop_reason")),
    );
    if object["calls"].as_array().is_some_and(Vec::is_empty)
        && !object.contains_key("unclassified_calls")
        && !object.contains_key("value")
    {
        object.insert(
            "note".to_string(),
            json!("no Davidson calls were recorded; header-only and partial documents are valid"),
        );
    }
    (
        finish_method(
            object,
            raw,
            &[
                "calls",
                "qp_stop",
                "stop_reason",
                "commit",
                "commit_metadata",
            ],
        ),
        issues,
    )
}

fn davidson_shape(raw: &Value, key: &str, issues: &mut Vec<Issue>) -> Option<(usize, usize)> {
    let shape = raw.get("shape")?;
    let path = format!("results.davidson.calls.{key}.shape");
    let invalid = |message: String| {
        Issue::new(
            "error",
            "davidson_history_shape",
            "",
            Some("davidson"),
            &path,
            message,
        )
    };
    let Some(dimensions) = shape.as_array() else {
        issues.push(invalid(
            "Davidson shape must be an array [n_state, n_steps]".to_string(),
        ));
        return None;
    };
    if dimensions.len() != 2 {
        issues.push(invalid(format!(
            "Davidson shape must have two dimensions, found {}",
            dimensions.len()
        )));
        return None;
    }
    let mut parsed = [0_usize; 2];
    for (index, dimension) in dimensions.iter().enumerate() {
        let Some(value) = as_u64(dimension).and_then(|value| usize::try_from(value).ok()) else {
            issues.push(invalid(format!(
                "Davidson shape dimension {index} is not a non-negative integer"
            )));
            return None;
        };
        parsed[index] = value;
    }
    if parsed[0] == 0 || parsed[1] == 0 {
        issues.push(Issue::new(
            "warning",
            "davidson_history_zero_dimension",
            "",
            Some("davidson"),
            &path,
            format!(
                "Davidson shape [{}, {}] has a zero dimension; no rows can be rendered",
                parsed[0], parsed[1]
            ),
        ));
    }
    if parsed[0].checked_mul(parsed[1]).is_none() {
        issues.push(invalid(
            "Davidson dimensions overflow the row size".to_string(),
        ));
        return None;
    }
    Some((parsed[0], parsed[1]))
}

fn davidson_state_storage_supports(raw: &Value, n: usize, nh: usize) -> bool {
    if n == 0 || nh == 0 {
        return true;
    }
    ["iteration", "energy", "residual", "s2", "S2"]
        .into_iter()
        .any(|key| {
            let Some(value) = raw.get(key) else {
                return false;
            };
            match value {
                Value::Array(array) => history_array_rows(array, n) > 0,
                Value::Object(object) => history_object_rows(object, n, nh) > 0,
                _ => n == 1 && nh == 1 && !value.is_null(),
            }
        })
}

fn davidson_call(raw: &Value, mode: HistoryMode, call_id: usize, key: &str) -> (Value, Vec<Issue>) {
    let mut issues = Vec::new();
    if !raw.is_object() {
        issues.push(Issue::new(
            "warning",
            "call_type",
            "",
            Some("davidson"),
            &format!("results.davidson.calls.{key}"),
            "Davidson call is not an object; its value is retained",
        ));
        return (
            json!({"call": call_id, "call_key": key, "value": fallback(raw)}),
            issues,
        );
    }

    check_logical(
        raw.get("converged"),
        Some("davidson"),
        &format!("results.davidson.calls.{key}.converged"),
        &mut issues,
    );
    let shape_dimensions = davidson_shape(raw, key, &mut issues);
    let zero_shape = shape_dimensions.is_some_and(|(n, nh)| n == 0 || nh == 0);
    let shaped_n = raw
        .get("shape")
        .and_then(Value::as_array)
        .and_then(|shape| shape.first())
        .and_then(as_u64)
        .and_then(|value| usize::try_from(value).ok());
    let recorded_n = raw
        .get("n_state")
        .and_then(as_u64)
        .and_then(|value| usize::try_from(value).ok());
    let n = if zero_shape {
        0
    } else {
        recorded_n.or(shaped_n).unwrap_or(0)
    };
    let declared_nh = shape_dimensions.map(|shape| shape.1);
    let history_keys = ["iteration", "energy", "residual", "s2", "S2"];
    let inferred_nh = history_keys
        .iter()
        .filter_map(|key| raw.get(*key))
        .filter(|value| !value.is_null())
        .map(|value| match value {
            Value::Array(array) => history_array_rows(array, n),
            Value::Object(object) => history_object_rows(object, n, usize::MAX),
            _ if n == 1 => 1,
            _ => 0,
        })
        .max()
        .unwrap_or(0);
    let lookup_nh = declared_nh.unwrap_or(inferred_nh);
    let mut supported_nh = usize::MAX;
    let mut saw_series = false;
    for key in history_keys {
        if let Some(value) = raw.get(key) {
            if value.is_null() {
                continue;
            }
            saw_series = true;
            supported_nh = supported_nh.min(history_series_rows(value, n, lookup_nh));
        }
    }
    let mut nh = if n == 0 || !saw_series {
        0
    } else {
        supported_nh
    };
    if !davidson_state_storage_supports(raw, n, lookup_nh) {
        nh = 0;
    }
    let has_data = history_keys
        .iter()
        .any(|key| raw.get(*key).is_some_and(|value| !value.is_null()));
    let make_row = |row| davidson_row(raw, row, n, lookup_nh);
    let last_index = nh.checked_sub(1);
    let last_row = if mode == HistoryMode::None {
        Value::Null
    } else {
        last_index.map(&make_row).unwrap_or(Value::Null)
    };
    let rows: Vec<Value> = match mode {
        HistoryMode::None => Vec::new(),
        HistoryMode::Last => last_index
            .map(|row| vec![make_row(row)])
            .unwrap_or_default(),
        HistoryMode::All => (0..nh).map(make_row).collect(),
    };
    let note = if zero_shape {
        "zero-dimension shape; no rows were rendered"
    } else if !has_data {
        "header only; no step arrays were recorded"
    } else if nh == 0 {
        "recorded step arrays are malformed or incomplete; no complete rows were rendered"
    } else if nh < inferred_nh || declared_nh.is_some_and(|declared| nh < declared) {
        "one row per complete recorded step; unsupported trailing rows were suppressed"
    } else {
        "one row per recorded step; no steps are inferred for an interrupted call"
    };
    let history = json!({
        "available": has_data,
        "row_count": nh,
        "shape": clone_or_null(raw.get("shape")),
        "storage": "state-fastest; shape [n_state, n_steps] in Fortran order",
        "energy_semantics": "values are recorded by the selected Davidson algorithm; nuclear-repulsion inclusion is algorithm-specific",
        "last_row": last_row,
        "rows": rows,
        "note": note
    });
    let mut object = Map::new();
    object.insert("call".to_string(), json!(call_id));
    object.insert("call_key".to_string(), json!(key));
    for field in ["algorithm", "n_state", "epoch", "itertot", "wall_time"] {
        object.insert(field.to_string(), clone_or_null(raw.get(field)));
    }
    object.insert(
        "reported_converged".to_string(),
        clone_or_null(raw.get("converged")),
    );
    object.insert("converged".to_string(), bool_or_null(raw.get("converged")));
    object.insert("qp_stop".to_string(), clone_or_null(raw.get("qp_stop")));
    object.insert("history".to_string(), history);
    issues.extend(check_davidson_call(
        raw,
        key,
        n,
        lookup_nh,
        nh,
        shape_dimensions,
        shaped_n,
    ));
    (
        finish_method(
            object,
            raw,
            &[
                "algorithm",
                "n_state",
                "epoch",
                "shape",
                "iteration",
                "energy",
                "residual",
                "s2",
                "S2",
                "itertot",
                "converged",
                "wall_time",
                "qp_stop",
                "commit",
                "commit_metadata",
            ],
        ),
        issues,
    )
}

fn davidson_row(raw: &Value, row: usize, n: usize, nh: usize) -> Value {
    let mut states = Vec::new();
    for state in 0..n {
        let iteration = history_value(raw, &["iteration"], row, state, n, nh);
        states.push(json!({
            "state": state + 1,
            "iteration": iteration,
            "energy": history_value(raw, &["energy"], row, state, n, nh),
            "residual": history_value(raw, &["residual"], row, state, n, nh),
            "s2": history_value(raw, &["s2", "S2"], row, state, n, nh)
        }));
    }
    let iteration = states
        .first()
        .and_then(|state| state.get("iteration"))
        .cloned()
        .unwrap_or(Value::Null);
    json!({"row": row, "iteration": iteration, "states": states})
}

fn check_davidson_call(
    raw: &Value,
    key: &str,
    n: usize,
    lookup_nh: usize,
    rendered_nh: usize,
    shape_dimensions: Option<(usize, usize)>,
    shaped_n: Option<usize>,
) -> Vec<Issue> {
    let mut issues = Vec::new();
    let recorded_n = raw
        .get("n_state")
        .and_then(as_u64)
        .and_then(|value| usize::try_from(value).ok());
    if raw.get("n_state").is_some() && recorded_n.is_none() {
        issues.push(Issue::new(
            "error",
            "davidson_state_count_invalid",
            "",
            Some("davidson"),
            &format!("results.davidson.calls.{key}.n_state"),
            "Davidson n_state must be a non-negative integer",
        ));
    }
    if let (Some(shaped), Some(recorded)) = (shaped_n, recorded_n) {
        if shaped != recorded {
            issues.push(Issue::new(
                "error",
                "davidson_state_count_mismatch",
                "",
                Some("davidson"),
                &format!("results.davidson.calls.{key}.shape"),
                format!("shape declares {shaped} states but n_state is {recorded}"),
            ));
        }
    }
    let history_keys = ["iteration", "energy", "residual", "s2", "S2"];
    let has_data = history_keys
        .iter()
        .any(|key| raw.get(*key).is_some_and(|value| !value.is_null()));
    if n == 0 {
        if has_data && shape_dimensions.is_none() {
            issues.push(Issue::new(
                "error",
                "davidson_state_count_missing",
                "",
                Some("davidson"),
                &format!("results.davidson.calls.{key}"),
                "step arrays were recorded without a usable n_state or shape state count",
            ));
        }
        return issues;
    }
    let empty_series = history_keys.iter().any(|history_key| {
        raw.get(*history_key).is_some_and(|value| match value {
            Value::Array(array) => array.is_empty(),
            Value::Object(object) => object.is_empty(),
            _ => false,
        })
    });
    let shape_only =
        !has_data && shape_dimensions.is_some_and(|(states, steps)| states > 0 && steps > 0);
    if rendered_nh == 0 && (empty_series || shape_only) {
        let message = match shape_dimensions {
            Some((states, steps)) if shape_only => format!(
                "Davidson shape [{states}, {steps}] declares steps but no step data was recorded"
            ),
            _ => "Davidson history contains an empty series and no complete rows".to_string(),
        };
        issues.push(Issue::new(
            "error",
            "davidson_history_empty",
            "",
            Some("davidson"),
            &format!("results.davidson.calls.{key}"),
            message,
        ));
    }
    for history_key in history_keys {
        let Some(value) = raw.get(history_key) else {
            continue;
        };
        let path = format!("results.davidson.calls.{key}.{history_key}");
        match value {
            Value::Array(array) => {
                if array.iter().any(Value::is_array) {
                    let ambiguity_nh = shape_dimensions
                        .map(|shape| shape.1)
                        .unwrap_or_else(|| history_array_rows(array, n));
                    if nested_history_layout_ambiguous(array, n, ambiguity_nh) {
                        issues.push(Issue::new(
                            "error",
                            "davidson_history_layout_ambiguous",
                            "",
                            Some("davidson"),
                            &path,
                            "square nested history is ambiguous between row-major and state-major storage",
                        ));
                    }
                    let valid = match shape_dimensions {
                        Some((_, declared_nh)) => nested_history_layout(array, n, declared_nh),
                        None => {
                            let rows = history_array_rows(array, n);
                            rows > 0 && nested_history_layout(array, n, rows)
                        }
                    };
                    if !valid {
                        issues.push(Issue::new(
                            "error",
                            "davidson_history_layout_mismatch",
                            "",
                            Some("davidson"),
                            &path,
                            format!(
                                "nested array does not match the declared or recorded layout [n_state={n}, n_steps={lookup_nh}]"
                            ),
                        ));
                    } else if shape_dimensions.is_none()
                        && history_array_rows(array, n) != lookup_nh
                    {
                        issues.push(Issue::new(
                            "error",
                            "davidson_history_length_mismatch",
                            "",
                            Some("davidson"),
                            &path,
                            format!(
                                "expected {lookup_nh} nested rows, found {}",
                                history_array_rows(array, n)
                            ),
                        ));
                    }
                    continue;
                }
                let expected = shape_dimensions
                    .and_then(|(_, declared_nh)| n.checked_mul(declared_nh))
                    .or_else(|| n.checked_mul(lookup_nh));
                if expected.is_some_and(|expected| array.len() != expected)
                    || (expected.is_none() && !array.is_empty())
                {
                    let expected = expected
                        .map(|expected| expected.to_string())
                        .unwrap_or_else(|| "unknown".to_string());
                    issues.push(Issue::new(
                        "error",
                        "davidson_history_length_mismatch",
                        "",
                        Some("davidson"),
                        &path,
                        format!(
                            "expected {expected} state-fastest values, found {}",
                            array.len()
                        ),
                    ));
                }
            }
            Value::Object(object) => {
                let rows = history_object_rows(object, n, usize::MAX);
                let expected = shape_dimensions.map(|shape| shape.1).unwrap_or(lookup_nh);
                if rows != expected {
                    issues.push(Issue::new(
                        "error",
                        "davidson_history_length_mismatch",
                        "",
                        Some("davidson"),
                        &path,
                        format!("expected {expected} keyed rows, found {rows}"),
                    ));
                }
            }
            Value::Null => {}
            _ if n != 1 || lookup_nh != 1 => {
                issues.push(Issue::new(
                    "error",
                    "davidson_history_scalar_type",
                    "",
                    Some("davidson"),
                    &path,
                    "step entries must be arrays unless this is one state and one row",
                ));
            }
            _ => {}
        }
    }
    issues
}

fn raw_state<'a>(states: Option<&'a Value>, numbers: &[usize], index: usize) -> Option<&'a Value> {
    let states = states?;
    if let Some(object) = states.as_object() {
        let number = numbers.get(index)?;
        return object
            .iter()
            .find(|(key, _)| key.parse::<usize>().ok() == Some(*number))
            .map(|(_, value)| value);
    }
    states.as_array()?.get(index)
}

fn cipsi_tc_method(raw: &Value, mode: HistoryMode, file: &str) -> (Value, Vec<Issue>) {
    let mut issues = check_state_arrays(raw, file, "cipsi_tc");
    if !raw.is_object() {
        issues.push(Issue::new(
            "warning",
            "method_type",
            "",
            Some("cipsi_tc"),
            "results.cipsi_tc",
            "CIPSI-TC result is not an object; recursive fallback is used",
        ));
        let mut object = method_base("cipsi_tc", "fallback", raw);
        object.insert("value".to_string(), fallback(raw));
        return (Value::Object(object), issues);
    }
    issues.extend(check_cipsi_zero_states(raw, "cipsi_tc", file));

    let mut object = method_base("cipsi_tc", "cipsi_tc_bi_ortho", raw);
    object.insert("plugin".to_string(), json!("cipsi_tc_bi_ortho"));
    for key in ["n_det", "n_cfg", "n_csf"] {
        object.insert(key.to_string(), clone_or_null(raw.get(key)));
    }
    object.insert(
        "definitions".to_string(),
        json!({
            "pt2": "pt2_plus + pt2_minus",
            "pt2_abs": "pt2_plus - pt2_minus",
            "pt2_err": "sqrt(pt2_plus_err^2 + pt2_minus_err^2)",
            "energy_plus_pt2": "energy + pt2 when the stored value is absent",
            "extrapolated_energy": "stored array-valued plugin data; not collapsed to a scalar"
        }),
    );

    let states = raw.get("states");
    let numbers = state_numbers(states, 0);
    let mut normalized = Vec::new();
    for (index, number) in numbers.iter().copied().enumerate() {
        let raw_value = raw_state(states, &numbers, index);
        let mut state = make_state(number, StateValues::current(states, &numbers, index));
        // Start with the plugin object so unknown and plugin-specific keys
        // survive recursively, then overlay the normalized aliases.
        merge_raw_state(&mut state, raw_value);
        normalized.push(state);
    }
    let (normalized, excitations) = finalize_states(normalized);
    object.insert("state_numbers".to_string(), json!(numbers));
    object.insert("states".to_string(), Value::Array(normalized));
    object.insert("excitations".to_string(), excitations);
    let (history, mut history_issues) = cipsi_history(raw, mode, numbers.len(), "cipsi_tc");
    issues.append(&mut history_issues);
    let rendered_nh = history
        .get("row_count")
        .and_then(as_u64)
        .and_then(|value| usize::try_from(value).ok())
        .unwrap_or(0);
    object.insert("history".to_string(), history);
    issues.extend(check_cipsi_current(raw, &numbers, "cipsi_tc", rendered_nh));
    object.insert(
        "reported_converged".to_string(),
        clone_or_null(raw.get("converged")),
    );
    object.insert("converged".to_string(), bool_or_null(raw.get("converged")));
    (
        finish_method(
            object,
            raw,
            &[
                "n_det",
                "n_cfg",
                "n_csf",
                "states",
                "history",
                "converged",
                "commit",
                "commit_metadata",
            ],
        ),
        issues,
    )
}
