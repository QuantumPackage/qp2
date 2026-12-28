use serde_json::Value;

use crate::Report;

/// Render the deliberately small, human-readable representation.
///
/// The final sanitization is intentional: plugin and provenance strings are
/// untrusted input and must not make the text stream non-ASCII or inject
/// control characters.
pub(crate) fn render(report: &Report) -> String {
    let value = &report.value;
    let mut out = String::from("QP3 summary (qp_summary/1)\n");
    if let Some(selection) = value.get("selection") {
        out.push_str(&format!(
            "selection: run={} history={} merge={}\n",
            display(selection.get("run")),
            display(selection.get("history")),
            display(selection.get("merge"))
        ));
    }
    if let Some(runs) = value.get("runs").and_then(Value::as_array) {
        for run in runs {
            render_run(run, &mut out);
        }
    }
    if !report.skipped.is_empty() {
        out.push_str("skipped files:\n");
        for skipped in &report.skipped {
            out.push_str(&format!(
                "  {}: {}\n",
                escape_controls(&skipped.file),
                escape_controls(&skipped.reason)
            ));
        }
    }
    if !report.consistency.is_empty() {
        out.push_str("consistency:\n");
        for issue in &report.consistency {
            out.push_str(&format!(
                "  {} {}: {}: {}\n",
                escape_controls(&issue.severity),
                escape_controls(&issue.file),
                escape_controls(&issue.path),
                escape_controls(&issue.message)
            ));
        }
    }
    ascii_only(out)
}

fn render_run(run: &Value, out: &mut String) {
    out.push_str(&format!(
        "\nrun {}: kind={} recorded={} completion={}\n",
        display(run.get("file")),
        display(run.get("kind")),
        run.pointer("/status/recorded")
            .map(|value| display(Some(value)))
            .unwrap_or_else(|| "--".to_string()),
        run.pointer("/status/completion")
            .map(|value| display(Some(value)))
            .unwrap_or_else(|| "--".to_string())
    ));
    if let Some(status) = run.get("status") {
        if !status.get("stop_reason").is_none_or(Value::is_null) {
            out.push_str(&format!(
                "  stop_reason={}\n",
                display(status.get("stop_reason"))
            ));
        }
        if !status.get("commit_seq").is_none_or(Value::is_null) {
            out.push_str(&format!(
                "  commit_seq={}\n",
                display(status.get("commit_seq"))
            ));
        }
        if let Some(note) = status.get("note").and_then(Value::as_str) {
            out.push_str(&format!("  note: {}\n", escape_controls(note)));
        }
    }
    if let Some(notes) = run.get("notes").and_then(Value::as_array) {
        for note in notes {
            out.push_str(&format!("  note: {}\n", display(Some(note))));
        }
    }
    if let Some(methods) = run.get("methods").and_then(Value::as_object) {
        if methods.is_empty() {
            out.push_str("  methods: none recorded\n");
        }
        for (name, method) in methods {
            render_method(name, method, out);
        }
    }
}

fn render_method(name: &str, method: &Value, out: &mut String) {
    out.push_str(&format!(
        "  method {}: renderer={}\n",
        escape_controls(name),
        display(method.get("renderer"))
    ));
    match name {
        "scf" => {
            for key in [
                "iteration",
                "energy",
                "delta_energy",
                "max_error_diis",
                "level_shift",
                "dim_diis",
                "converged",
            ] {
                field(out, "    ", key, method.get(key));
            }
            render_history(method.get("history"), out);
            render_extra(method, out);
        }
        "ks" => {
            for key in [
                "one_e_energy",
                "two_e_energy",
                "exchange_dft",
                "correlation_dft",
            ] {
                field(out, "    ", key, method.get(key));
            }
            render_extra(method, out);
        }
        "cipsi" => {
            for key in ["algorithm", "n_det", "n_cfg"] {
                field(out, "    ", key, method.get(key));
            }
            render_states(method.get("states"), out);
            render_history(method.get("history"), out);
            render_extra(method, out);
        }
        "casscf" => {
            for key in ["iteration", "energy", "norm_grad", "converged"] {
                field(out, "    ", key, method.get(key));
            }
            field(
                out,
                "    ",
                "iteration_basis",
                method.get("iteration_basis"),
            );
            render_states(method.get("states"), out);
            render_extra(method, out);
        }
        "mo_opt" => {
            for key in [
                "iteration",
                "n_det",
                "energy_cipsi",
                "energy_opt",
                "delta_energy",
            ] {
                field(out, "    ", key, method.get(key));
            }
            field(
                out,
                "    ",
                "iteration_basis",
                method.get("iteration_basis"),
            );
            field(
                out,
                "    ",
                "convergence_note",
                method.get("convergence_note"),
            );
            render_extra(method, out);
        }
        "davidson" => {
            field(out, "    ", "qp_stop", method.get("qp_stop"));
            field(out, "    ", "stop_reason", method.get("stop_reason"));
            if let Some(calls) = method.get("calls").and_then(Value::as_array) {
                if calls.is_empty() {
                    out.push_str("    calls: none recorded\n");
                }
                for call in calls {
                    out.push_str(&format!(
                        "    call {}: algorithm={} n_state={} converged={} qp_stop={}\n",
                        display(call.get("call")),
                        display(call.get("algorithm")),
                        display(call.get("n_state")),
                        display(call.get("converged")),
                        display(call.get("qp_stop"))
                    ));
                    render_history(call.get("history"), out);
                    render_extra(call, out);
                }
            }
            render_extra(method, out);
        }
        "symmetry" => {
            field(out, "    ", "group", method.get("group"));
            field(out, "    ", "n_irrep", method.get("n_irrep"));
            if let Some(states) = method.get("states").and_then(Value::as_array) {
                for state in states {
                    out.push_str(&format!(
                        "    state {}: irrep={} purity={}\n",
                        display(state.get("state")),
                        display(state.get("irrep")),
                        display(state.get("purity"))
                    ));
                }
            } else {
                out.push_str("    states: --\n");
            }
            render_extra(method, out);
        }
        "tc_scf" => {
            if let Some(fields) = method.get("fields").and_then(Value::as_object) {
                for (key, value) in fields {
                    field(out, "    ", key, Some(value));
                }
            }
            field(out, "    ", "wall_time_unit", method.get("wall_time_unit"));
            field(out, "    ", "converged", method.get("converged"));
            if let Some(nested) = method.get("nested") {
                out.push_str(&format!("    nested={}\n", compact(nested)));
            }
            render_extra(method, out);
        }
        "cipsi_tc" => {
            field(out, "    ", "plugin", method.get("plugin"));
            for key in ["n_det", "n_cfg", "n_csf"] {
                field(out, "    ", key, method.get(key));
            }
            render_states(method.get("states"), out);
            if let Some(history) = method.get("history") {
                out.push_str(&format!("    history={}\n", compact(history)));
            }
            render_extra(method, out);
        }
        _ => {
            if let Some(value) = method.get("value") {
                out.push_str(&format!("    value={}\n", compact(value)));
            }
            for (key, value) in method.as_object().into_iter().flatten() {
                if key == "value"
                    || key == "extra"
                    || [
                        "name",
                        "renderer",
                        "metadata_note",
                        "commit",
                        "commit_seq",
                        "last_committed_row",
                    ]
                    .contains(&key.as_str())
                {
                    continue;
                }
                out.push_str(&format!(
                    "    {}={}\n",
                    escape_controls(key),
                    compact(value)
                ));
            }
            render_extra(method, out);
        }
    }
}

fn render_states(states: Option<&Value>, out: &mut String) {
    let Some(states) = states.and_then(Value::as_array) else {
        out.push_str("    states: --\n");
        return;
    };
    if states.is_empty() {
        out.push_str("    states: none recorded\n");
        return;
    }
    for state in states {
        out.push_str(&format!(
            "    state {}: E={} S2={} PT2={} rPT2={} E+PT2={} Extrapolated={}\n",
            display(state.get("state")),
            display(state.get("energy")),
            display(state.get("s2")),
            display(state.get("pt2")),
            display(state.get("rpt2")),
            display(state.get("energy_plus_pt2")),
            display(state.get("extrapolated_energy"))
        ));
        for key in [
            "pt2_minus",
            "pt2_plus",
            "pt2_abs",
            "pt2_err",
            "variance",
            "excitation",
        ] {
            if state.get(key).is_some_and(|value| !value.is_null()) {
                field(out, "      ", key, state.get(key));
            }
        }
    }
}

fn render_history(history: Option<&Value>, out: &mut String) {
    let Some(history) = history.and_then(Value::as_object) else {
        return;
    };
    out.push_str(&format!(
        "    history: available={} row_count={} shape={}\n",
        display(history.get("available")),
        display(history.get("row_count")),
        display(history.get("shape"))
    ));
    if let Some(note) = history.get("note").and_then(Value::as_str) {
        out.push_str(&format!("      note: {}\n", escape_controls(note)));
    }
    if let Some(semantics) = history.get("energy_semantics").and_then(Value::as_str) {
        out.push_str(&format!(
            "      energy_semantics: {}\n",
            escape_controls(semantics)
        ));
    }
    if let Some(rows) = history.get("rows").and_then(Value::as_array) {
        if rows.is_empty() {
            out.push_str("      rows: hidden or unavailable\n");
        }
        for row in rows {
            render_history_row(row, out);
        }
    }
    if let Some(extra) = history.get("extra") {
        out.push_str(&format!("      extra={}\n", compact(extra)));
    }
}

fn render_history_row(row: &Value, out: &mut String) {
    if let Some(states) = row.get("states").and_then(Value::as_array) {
        out.push_str(&format!(
            "      row {}: iteration={} n_det={}\n",
            display(row.get("row")),
            display(row.get("iteration")),
            display(row.get("n_det"))
        ));
        for state in states {
            out.push_str(&format!(
                "        state {}: E={} PT2={} rPT2={} residual={} S2={}\n",
                display(state.get("state")),
                display(state.get("energy")),
                display(state.get("pt2")),
                display(state.get("rpt2")),
                display(state.get("residual")),
                display(state.get("s2"))
            ));
        }
    } else {
        out.push_str(&format!(
            "      row {}: iteration={} energy={} dE={} converged={}\n",
            display(row.get("row")),
            display(row.get("iteration")),
            display(row.get("energy")),
            display(row.get("delta_energy")),
            display(row.get("converged"))
        ));
    }
}

fn render_extra(method: &Value, out: &mut String) {
    if let Some(extra) = method.get("extra") {
        out.push_str(&format!("    extra={}\n", compact(extra)));
    }
}

fn field(out: &mut String, indent: &str, label: &str, value: Option<&Value>) {
    out.push_str(&format!(
        "{indent}{}={}\n",
        escape_controls(label),
        display(value)
    ));
}

fn display(value: Option<&Value>) -> String {
    match value {
        None | Some(Value::Null) => "--".to_string(),
        Some(Value::Bool(value)) => value.to_string(),
        Some(Value::Number(value)) => value.to_string(),
        Some(Value::String(value)) => escape_controls(value),
        Some(value @ (Value::Array(_) | Value::Object(_))) => compact(value),
    }
}

fn compact(value: &Value) -> String {
    serde_json::to_string(value).unwrap_or_else(|_| "--".to_string())
}

fn escape_controls(input: &str) -> String {
    let mut escaped = String::with_capacity(input.len());
    for character in input.chars() {
        if character.is_control() {
            escaped.extend(character.escape_default());
        } else {
            escaped.push(character);
        }
    }
    escaped
}

fn ascii_only(input: String) -> String {
    let mut output = String::with_capacity(input.len());
    for character in input.chars() {
        match character {
            '\n' => output.push('\n'),
            ' '..='~' => output.push(character),
            character if character.is_control() => output.extend(character.escape_default()),
            _ => output.push('?'),
        }
    }
    output
}
