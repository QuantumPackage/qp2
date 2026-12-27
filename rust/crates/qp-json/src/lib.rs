//! Read QP3 result documents without depending on the MCP or EZFIO crates.
//!
//! A document is a complete run.  In particular, this crate never combines
//! fields from two `NNNNN.json` files.  The summary is deliberately based on
//! `serde_json::Value`: a plugin can add a result object and it will still be
//! visible through the recursive fallback renderer.

mod summary;
mod text;

use std::collections::BTreeSet;
use std::fs;
use std::io::{self, Write};
use std::path::{Component, Path, PathBuf};

use serde::Serialize;
use serde_json::{Value, json};

/// Schema of a QP result document accepted by this crate.
pub const QP_SCHEMA: &str = "qp3/1";
/// Schema of the machine-readable summary.
pub const SUMMARY_SCHEMA: &str = "qp_summary/1";

/// Which documents to select.
#[derive(Debug, Clone, PartialEq, Eq)]
pub enum RunSelection {
    Latest,
    All,
    Named(String),
}

impl RunSelection {
    /// The command-line spelling of this selection.
    pub fn as_str(&self) -> String {
        match self {
            Self::Latest => "latest".to_string(),
            Self::All => "all".to_string(),
            Self::Named(name) => name.clone(),
        }
    }

    fn parse(value: &str) -> Result<Self, Error> {
        match value {
            "latest" => Ok(Self::Latest),
            "all" => Ok(Self::All),
            _ => {
                let name = normalize_document_name(value).ok_or_else(|| {
                    Error::selection(format!(
                        "invalid --run '{value}'; use latest, all, NNNNN, or NNNNN.json"
                    ))
                })?;
                Ok(Self::Named(name))
            }
        }
    }
}

/// How much per-iteration data to render.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum HistoryMode {
    Last,
    All,
    None,
}

impl HistoryMode {
    pub fn as_str(self) -> &'static str {
        match self {
            Self::Last => "last",
            Self::All => "all",
            Self::None => "none",
        }
    }

    fn parse(value: &str) -> Result<Self, Error> {
        match value {
            "last" => Ok(Self::Last),
            "all" => Ok(Self::All),
            "none" => Ok(Self::None),
            _ => Err(Error::selection(format!(
                "invalid --history '{value}'; use last, all, or none"
            ))),
        }
    }
}

/// Output representation.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum OutputFormat {
    Text,
    Json,
    Jsonl,
}

impl OutputFormat {
    pub fn as_str(self) -> &'static str {
        match self {
            Self::Text => "text",
            Self::Json => "json",
            Self::Jsonl => "jsonl",
        }
    }

    fn parse(value: &str) -> Result<Self, Error> {
        match value {
            "text" => Ok(Self::Text),
            "json" => Ok(Self::Json),
            "jsonl" => Ok(Self::Jsonl),
            _ => Err(Error::selection(format!(
                "invalid --format '{value}'; use text, json, or jsonl"
            ))),
        }
    }
}

/// Options shared by the library and the `qp_summary` binary.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Options {
    pub run: RunSelection,
    pub methods: Vec<String>,
    pub kinds: Vec<String>,
    pub history: HistoryMode,
    pub format: OutputFormat,
    pub strict: bool,
}

impl Default for Options {
    fn default() -> Self {
        Self {
            run: RunSelection::Latest,
            methods: Vec::new(),
            kinds: Vec::new(),
            history: HistoryMode::Last,
            format: OutputFormat::Text,
            strict: false,
        }
    }
}

impl Options {
    /// Build options from the string values produced by clap.
    pub fn from_strings(
        run: &str,
        methods: Vec<String>,
        kinds: Vec<String>,
        history: &str,
        format: &str,
        strict: bool,
    ) -> Result<Self, Error> {
        let options = Self {
            run: RunSelection::parse(run)?,
            methods: split_list(methods),
            kinds: split_list(kinds),
            history: HistoryMode::parse(history)?,
            format: OutputFormat::parse(format)?,
            strict,
        };
        options.validate()?;
        Ok(options)
    }

    /// Reject a run-kind name used as a method name before doing any I/O.
    pub fn validate(&self) -> Result<(), Error> {
        if self.methods.iter().any(|name| name == "fci") {
            return Err(Error::MethodIsRunKind {
                message: "fci is a run.kind, not a results method; use \
                          --method cipsi for CIPSI results, or --kind fci to \
                          select the fci program"
                    .to_string(),
            });
        }
        Ok(())
    }

    fn selection_json(&self) -> Value {
        json!({
            "run": self.run.as_str(),
            "methods": self.methods,
            "kinds": self.kinds,
            "history": self.history.as_str(),
            "format": self.format.as_str(),
            "strict": self.strict,
            "merge": "never"
        })
    }
}

fn split_list(values: Vec<String>) -> Vec<String> {
    let mut result = Vec::new();
    let mut seen = BTreeSet::new();
    for value in values {
        for item in value.split(',') {
            let item = item.trim();
            if !item.is_empty() && seen.insert(item.to_string()) {
                result.push(item.to_string());
            }
        }
    }
    result
}

/// One structural consistency finding.
#[derive(Debug, Clone, Serialize)]
pub struct Issue {
    pub severity: String,
    pub code: String,
    pub file: String,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub method: Option<String>,
    pub path: String,
    pub message: String,
}

impl Issue {
    pub(crate) fn new(
        severity: &str,
        code: &str,
        file: &str,
        method: Option<&str>,
        path: &str,
        message: impl Into<String>,
    ) -> Self {
        Self {
            severity: severity.to_string(),
            code: code.to_string(),
            file: file.to_string(),
            method: method.map(str::to_string),
            path: path.to_string(),
            message: message.into(),
        }
    }
}

/// A document skipped while doing a lenient directory scan.
#[derive(Debug, Clone, Serialize)]
pub struct SkippedFile {
    pub file: String,
    pub reason: String,
}

/// Errors are usage, I/O, selection, or output errors.  Structural problems
/// in an otherwise valid document are instead reported as [`Issue`] values.
#[derive(Debug, thiserror::Error)]
pub enum Error {
    #[error("I/O error at {path}: {source}")]
    Io {
        path: PathBuf,
        #[source]
        source: io::Error,
    },
    #[error("invalid JSON in {path}: {source}")]
    Json {
        path: PathBuf,
        #[source]
        source: serde_json::Error,
    },
    #[error("invalid QP JSON document {path}: {reason}")]
    InvalidDocument { path: PathBuf, reason: String },
    #[error("no valid qp3/1 result documents in {ezfio}")]
    NoDocuments { ezfio: PathBuf },
    #[error("selection error: {message}")]
    Selection { message: String },
    #[error("{message}")]
    MethodIsRunKind { message: String },
    #[error("output path {output} would overwrite input JSON document {input}")]
    OutputOverwritesInput { output: PathBuf, input: PathBuf },
    #[error("output path {output} is inside input JSON directory {input_directory}")]
    OutputInsideInput {
        output: PathBuf,
        input_directory: PathBuf,
    },
    #[error("cannot write output {path}: {source}")]
    Output {
        path: PathBuf,
        #[source]
        source: io::Error,
    },
    #[error("cannot serialize summary: {message}")]
    Serialize { message: String },
}

impl Error {
    fn selection(message: impl Into<String>) -> Self {
        Self::Selection {
            message: message.into(),
        }
    }

    fn io(path: &Path, source: io::Error) -> Self {
        Self::Io {
            path: path.to_path_buf(),
            source,
        }
    }
}

/// A complete, renderable summary.
#[derive(Debug, Clone)]
pub struct Report {
    pub value: Value,
    pub consistency: Vec<Issue>,
    pub skipped: Vec<SkippedFile>,
    pub options: Options,
}

impl Report {
    /// Whether `--strict` should turn this report into exit status 1.
    pub fn strict_failed(&self) -> bool {
        self.consistency
            .iter()
            .any(|issue| issue.severity == "warning" || issue.severity == "error")
    }

    /// Render in the selected representation.
    pub fn render(&self) -> Result<String, Error> {
        match self.options.format {
            OutputFormat::Text => Ok(text::render(self)),
            OutputFormat::Json => {
                serde_json::to_string_pretty(&self.value).map_err(|error| Error::Serialize {
                    message: error.to_string(),
                })
            }
            OutputFormat::Jsonl => self.render_jsonl(),
        }
    }

    /// One self-contained JSON object per selected run.  Each line retains a
    /// one-element `runs` array, so the same parser works for json and jsonl.
    fn render_jsonl(&self) -> Result<String, Error> {
        let runs = self.value.get("runs").and_then(Value::as_array);
        let Some(runs) = runs else {
            return Err(Error::Serialize {
                message: "internal report has no runs array".to_string(),
            });
        };
        let has_error = self
            .consistency
            .iter()
            .any(|issue| issue.severity == "error");
        let has_warning = self
            .consistency
            .iter()
            .any(|issue| issue.severity == "warning");
        let consistency_state = if has_error {
            "error"
        } else if has_warning {
            "warning"
        } else {
            "ok"
        };
        let scan_run_count = self
            .value
            .get("status")
            .and_then(|status| status.get("scan_run_count"))
            .and_then(Value::as_u64)
            .unwrap_or(runs.len() as u64);
        let mut lines = Vec::new();
        for run in runs {
            let mut line = self.value.clone();
            line["runs"] = json!([run.clone()]);
            line["run"] = run.clone();
            line["status"] = json!({
                "run_count": 1,
                "scan_run_count": scan_run_count,
                "consistency": consistency_state,
                "strict": self.options.strict,
                "strict_failed": self.options.strict && (has_error || has_warning),
                "note": "completion, numerical convergence, and structural consistency are separate; diagnostics cover the whole scan"
            });
            let mut methods: Vec<String> = run["methods"]
                .as_object()
                .map(|methods| methods.keys().cloned().collect())
                .unwrap_or_default();
            methods.sort();
            line["methods"] = json!(methods);
            // JSONL records describe selected runs, but skipped and invalid
            // siblings are scan-level facts.  Keep them on every line so a
            // clean-looking record cannot hide a strict scan failure.
            line["skipped"] = self
                .value
                .get("skipped")
                .cloned()
                .unwrap_or_else(|| json!([]));
            line["consistency"] = self
                .value
                .get("consistency")
                .cloned()
                .unwrap_or_else(|| json!([]));
            lines.push(
                serde_json::to_string(&line).map_err(|error| Error::Serialize {
                    message: error.to_string(),
                })?,
            );
        }
        Ok(lines.join("\n") + if lines.is_empty() { "" } else { "\n" })
    }
}

#[derive(Debug)]
pub(crate) struct LoadedDocument {
    pub name: String,
    pub number: u32,
    pub value: Value,
    pub changed_during_read: bool,
}

pub(crate) struct SelectedDocument {
    pub document: LoadedDocument,
    pub methods: Vec<String>,
}

struct Batch {
    documents: Vec<LoadedDocument>,
    skipped: Vec<SkippedFile>,
}

/// Summarize the selected documents of an EZFIO directory.
pub fn summarize(ezfio: &Path, options: Options) -> Result<Report, Error> {
    options.validate()?;
    ensure_ezfio(ezfio)?;
    let mut batch = match &options.run {
        RunSelection::Named(name) => Batch {
            documents: vec![read_named(ezfio, name)?],
            skipped: Vec::new(),
        },
        RunSelection::Latest | RunSelection::All => scan(ezfio)?,
    };
    // JSONL metadata describes the scan before run/method/kind filtering.
    // In particular, `latest` still scanned every valid restart document.
    let scan_run_count = match &options.run {
        RunSelection::Named(_) => 1,
        RunSelection::Latest | RunSelection::All => batch.documents.len(),
    };
    // `latest` is a selection of one complete document, not a request to
    // summarize every restart.  Filtering happens after this choice: an
    // older document must not silently replace a newer non-matching run.
    let candidates = if options.run == RunSelection::Latest {
        match batch.documents.pop() {
            Some(document) => vec![document],
            None => {
                return Err(Error::NoDocuments {
                    ezfio: ezfio.to_path_buf(),
                });
            }
        }
    } else {
        std::mem::take(&mut batch.documents)
    };
    if candidates.is_empty() {
        return Err(Error::NoDocuments {
            ezfio: ezfio.to_path_buf(),
        });
    }
    let selected = select_documents(candidates, &options)?;
    let mut consistency = Vec::new();
    for skipped in &batch.skipped {
        consistency.push(Issue::new(
            "warning",
            "skipped_invalid_document",
            &skipped.file,
            None,
            &format!("json/{}", skipped.file),
            &skipped.reason,
        ));
    }

    let mut runs = Vec::new();
    let mut method_names = BTreeSet::new();
    for selected in selected {
        let document = selected.document;
        if document.changed_during_read {
            consistency.push(Issue::new(
                "warning",
                "changed_during_read",
                &document.name,
                None,
                &format!("json/{}", document.name),
                "the file length or modification time changed while it was read",
            ));
        }
        let (run, mut run_issues) =
            summary::summarize_run(&document, &selected.methods, options.history);
        for name in selected.methods {
            method_names.insert(name);
        }
        consistency.append(&mut run_issues);
        runs.push(run);
    }
    if runs.is_empty() {
        return Err(Error::NoDocuments {
            ezfio: ezfio.to_path_buf(),
        });
    }

    let consistency_value: Vec<Value> = consistency.iter().map(|issue| json!(issue)).collect();
    let skipped_value: Vec<Value> = batch.skipped.iter().map(|item| json!(item)).collect();
    let has_error = consistency.iter().any(|issue| issue.severity == "error");
    let has_warning = consistency.iter().any(|issue| issue.severity == "warning");
    let consistency_state = if has_error {
        "error"
    } else if has_warning {
        "warning"
    } else {
        "ok"
    };
    let strict_failed = has_error || has_warning;
    let selection = options.selection_json();
    let value = json!({
        "summary_schema": SUMMARY_SCHEMA,
        "selection": selection,
        "status": {
            "run_count": runs.len(),
            "scan_run_count": scan_run_count,
            "consistency": consistency_state,
            "strict": options.strict,
            "strict_failed": options.strict && strict_failed,
            "note": "completion, numerical convergence, and structural consistency are separate"
        },
        "methods": method_names.into_iter().collect::<Vec<_>>(),
        "runs": runs,
        "consistency": consistency_value,
        "skipped": skipped_value
    });
    Ok(Report {
        value,
        consistency,
        skipped: batch.skipped,
        options,
    })
}

fn ensure_ezfio(ezfio: &Path) -> Result<(), Error> {
    if !ezfio.is_dir() {
        return Err(Error::selection(format!(
            "EZFIO path '{}' is not a directory",
            ezfio.display()
        )));
    }
    Ok(())
}

fn normalize_document_name(value: &str) -> Option<String> {
    let name = if value.len() == 5 && value.bytes().all(|b| b.is_ascii_digit()) {
        format!("{value}.json")
    } else {
        value.to_string()
    };
    let stem = name.strip_suffix(".json")?;
    if stem.len() == 5 && stem.bytes().all(|b| b.is_ascii_digit()) {
        Some(name)
    } else {
        None
    }
}

fn is_document_name(name: &str) -> bool {
    normalize_document_name(name).as_deref() == Some(name)
}

fn document_number(name: &str) -> u32 {
    name[..5].parse().unwrap_or(0)
}

fn read_named(ezfio: &Path, name: &str) -> Result<LoadedDocument, Error> {
    let name = normalize_document_name(name)
        .ok_or_else(|| Error::selection(format!("invalid result document name '{name}'")))?;
    let path = ezfio.join("json").join(&name);
    if !path.is_file() {
        return Err(Error::InvalidDocument {
            path,
            reason: "named result document does not exist or is not a file".to_string(),
        });
    }
    read_document(path, name)
}

fn scan(ezfio: &Path) -> Result<Batch, Error> {
    let directory = ezfio.join("json");
    let entries = match fs::read_dir(&directory) {
        Ok(entries) => entries,
        Err(error) if error.kind() == io::ErrorKind::NotFound => {
            return Ok(Batch {
                documents: Vec::new(),
                skipped: Vec::new(),
            });
        }
        Err(error) => return Err(Error::io(&directory, error)),
    };
    let mut documents = Vec::new();
    let mut skipped = Vec::new();
    for entry in entries {
        let entry = entry.map_err(|error| Error::io(&directory, error))?;
        let path = entry.path();
        if !path.is_file() {
            continue;
        }
        // Lossy conversion preserves foreign JSON diagnostics on Unix even
        // when the directory entry is not valid UTF-8. It cannot become a
        // valid NNNNN.json name because replacement characters are not digits.
        let name = entry.file_name().to_string_lossy().into_owned();
        // Atomic-write leftovers and unrelated non-JSON files are not
        // candidates.  A JSON file with another name is foreign input and is
        // reported rather than silently mistaken for a result document.
        if !is_document_name(&name) {
            if name.ends_with(".json") {
                skipped.push(SkippedFile {
                    file: name,
                    reason: "foreign JSON file; expected NNNNN.json".to_string(),
                });
            }
            continue;
        }
        match read_document(path, name.clone()) {
            Ok(document) => documents.push(document),
            Err(error) => skipped.push(SkippedFile {
                file: name,
                reason: error.to_string(),
            }),
        }
    }
    documents.sort_by_key(|document| document.number);
    if documents.is_empty() {
        return Err(Error::NoDocuments {
            ezfio: ezfio.to_path_buf(),
        });
    }
    Ok(Batch { documents, skipped })
}

fn read_document(path: PathBuf, name: String) -> Result<LoadedDocument, Error> {
    let before = fs::metadata(&path).map_err(|error| Error::io(&path, error))?;
    let bytes = fs::read(&path).map_err(|error| Error::io(&path, error))?;
    let after = fs::metadata(&path).ok();
    let changed_during_read = after.is_none_or(|after| {
        before.len() != after.len() || before.modified().ok() != after.modified().ok()
    });
    let value: Value = serde_json::from_slice(&bytes).map_err(|source| Error::Json {
        path: path.clone(),
        source,
    })?;
    if !value.is_object() {
        return Err(Error::InvalidDocument {
            path,
            reason: "the root value is not an object".to_string(),
        });
    }
    match value.get("schema").and_then(Value::as_str) {
        Some(QP_SCHEMA) => {}
        Some(other) => {
            return Err(Error::InvalidDocument {
                path,
                reason: format!("unsupported schema '{other}'"),
            });
        }
        None => {
            return Err(Error::InvalidDocument {
                path,
                reason: "schema is absent or is not a string".to_string(),
            });
        }
    }
    let number = document_number(&name);
    Ok(LoadedDocument {
        name,
        number,
        value,
        changed_during_read,
    })
}

fn select_documents(
    documents: Vec<LoadedDocument>,
    options: &Options,
) -> Result<Vec<SelectedDocument>, Error> {
    let wanted_kinds: BTreeSet<&str> = options.kinds.iter().map(String::as_str).collect();
    let wanted_methods: BTreeSet<&str> = options.methods.iter().map(String::as_str).collect();
    let mut selected = Vec::new();
    let mut matched_methods = BTreeSet::new();
    for document in documents {
        let available = method_names(&document.value);
        if !wanted_methods.is_empty() {
            matched_methods.extend(
                available
                    .iter()
                    .filter(|name| wanted_methods.contains(name.as_str()))
                    .cloned(),
            );
        }
        let kind = document
            .value
            .get("run")
            .and_then(|run| run.get("kind"))
            .and_then(Value::as_str)
            .unwrap_or("");
        if !wanted_kinds.is_empty() && !wanted_kinds.contains(kind) {
            continue;
        }
        let methods: Vec<String> = if wanted_methods.is_empty() {
            available
        } else {
            available
                .into_iter()
                .filter(|name| wanted_methods.contains(name.as_str()))
                .collect()
        };
        if !wanted_methods.is_empty() && methods.is_empty() {
            continue;
        }
        selected.push(SelectedDocument { document, methods });
    }
    if selected.is_empty() {
        if !wanted_methods.is_empty() && matched_methods.is_empty() {
            return Err(Error::selection(
                "no requested results method was found; use a results key such as cipsi or scf, not a run.kind",
            ));
        }
        return Err(Error::selection(
            "no result document matches the requested run/method/kind filters",
        ));
    }
    Ok(selected)
}

fn method_names(document: &Value) -> Vec<String> {
    document
        .get("results")
        .and_then(Value::as_object)
        .map(|results| results.keys().cloned().collect())
        .unwrap_or_default()
}

/// Write bytes beside `output` and publish them without replacing an existing path.
///
/// The complete temporary file is synced before a hard link publishes it.
/// Hard linking fails if `output` already exists, including a symlink or another
/// hard link, so an existing output is never overwritten.
///
/// No input JSON document is ever a valid output destination.
pub fn write_output(ezfio: &Path, output: &Path, bytes: &[u8]) -> Result<(), Error> {
    refuse_input_overwrite(ezfio, output)?;
    let parent = output
        .parent()
        .filter(|parent| !parent.as_os_str().is_empty())
        .unwrap_or_else(|| Path::new("."));
    if !parent.is_dir() {
        return Err(Error::Output {
            path: output.to_path_buf(),
            source: io::Error::new(io::ErrorKind::NotFound, "output directory does not exist"),
        });
    }
    let file_name = output.file_name().ok_or_else(|| Error::Output {
        path: output.to_path_buf(),
        source: io::Error::new(io::ErrorKind::InvalidInput, "output has no file name"),
    })?;
    let stem = file_name.to_string_lossy();
    let mut last_error = None;
    for attempt in 0..100_u32 {
        let temporary = parent.join(format!(
            ".{stem}.qp_summary.{}.{}.tmp",
            std::process::id(),
            attempt
        ));
        match fs::OpenOptions::new()
            .write(true)
            .create_new(true)
            .open(&temporary)
        {
            Ok(mut file) => {
                let result = (|| -> io::Result<()> {
                    file.write_all(bytes)?;
                    file.sync_all()
                })();
                drop(file);
                if let Err(error) = result {
                    let _ = fs::remove_file(&temporary);
                    return Err(Error::Output {
                        path: output.to_path_buf(),
                        source: error,
                    });
                }
                // The destination can change while the temporary file is
                // being written.  Check it again immediately before publication.
                if let Err(error) = refuse_input_overwrite(ezfio, output) {
                    let _ = fs::remove_file(&temporary);
                    return Err(error);
                }
                // Unlike rename, hard_link never replaces an existing
                // destination.  Remove our temporary name after publication.
                if let Err(error) = fs::hard_link(&temporary, output) {
                    let _ = fs::remove_file(&temporary);
                    return Err(Error::Output {
                        path: output.to_path_buf(),
                        source: error,
                    });
                }
                if let Err(error) = fs::remove_file(&temporary) {
                    return Err(Error::Output {
                        path: temporary,
                        source: error,
                    });
                }
                return Ok(());
            }
            Err(error) if error.kind() == io::ErrorKind::AlreadyExists => {
                last_error = Some(error);
            }
            Err(error) => {
                return Err(Error::Output {
                    path: temporary,
                    source: error,
                });
            }
        }
    }
    Err(Error::Output {
        path: output.to_path_buf(),
        source: last_error.unwrap_or_else(|| {
            io::Error::new(
                io::ErrorKind::AlreadyExists,
                "cannot allocate a temporary name",
            )
        }),
    })
}

fn refuse_input_overwrite(ezfio: &Path, output: &Path) -> Result<(), Error> {
    let directory = ezfio.join("json");
    let entries = fs::read_dir(&directory).map_err(|error| Error::io(&directory, error))?;
    for entry in entries {
        let entry = entry.map_err(|error| Error::io(&directory, error))?;
        let path = entry.path();
        // Lossy conversion is intentional: an invalid UTF-8 prefix must not
        // hide a JSON suffix from the overwrite check.
        if entry.file_name().to_string_lossy().ends_with(".json") && paths_alias(&path, output) {
            return Err(Error::OutputOverwritesInput {
                output: output.to_path_buf(),
                input: path,
            });
        }
    }
    // The postprocessor is read-only with respect to the result directory.
    // Refuse new files there too, not just aliases of existing JSON documents.
    if path_within(&directory, output) {
        return Err(Error::OutputInsideInput {
            output: output.to_path_buf(),
            input_directory: directory,
        });
    }
    Ok(())
}

fn paths_alias(left: &Path, right: &Path) -> bool {
    if path_key(left) == path_key(right) {
        return true;
    }
    #[cfg(unix)]
    {
        use std::os::unix::fs::MetadataExt;

        if let (Ok(left), Ok(right)) = (fs::metadata(left), fs::metadata(right)) {
            return left.dev() == right.dev() && left.ino() == right.ino();
        }
    }
    false
}

fn absolute_lexical(path: &Path) -> PathBuf {
    let absolute = if path.is_absolute() {
        path.to_path_buf()
    } else {
        std::env::current_dir()
            .unwrap_or_else(|_| PathBuf::from("."))
            .join(path)
    };
    let mut normalized = PathBuf::new();
    for component in absolute.components() {
        match component {
            Component::CurDir => {}
            Component::ParentDir => {
                normalized.pop();
            }
            _ => normalized.push(component.as_os_str()),
        }
    }
    normalized
}

fn path_within(parent: &Path, child: &Path) -> bool {
    path_key(child).starts_with(path_key(parent))
        || absolute_lexical(child).starts_with(absolute_lexical(parent))
}

fn path_key(path: &Path) -> PathBuf {
    if let Ok(canonical) = path.canonicalize() {
        return canonical;
    }
    let absolute = if path.is_absolute() {
        path.to_path_buf()
    } else {
        std::env::current_dir()
            .unwrap_or_else(|_| PathBuf::from("."))
            .join(path)
    };
    if let Some(parent) = absolute.parent()
        && let Ok(parent) = parent.canonicalize()
        && let Some(name) = absolute.file_name()
    {
        return parent.join(name);
    }
    absolute
}

/// Recursive fallback used for plugin and future result objects.
pub(crate) fn fallback(value: &Value) -> Value {
    value.clone()
}

#[cfg(all(test, unix))]
mod tests {
    use super::*;
    use std::ffi::OsString;
    use std::os::unix::ffi::OsStringExt;

    #[test]
    fn byte_path_helpers_do_not_require_utf8_or_fixture_creation() {
        let bad = PathBuf::from(OsString::from_vec(b"bad-\xff.json".to_vec()));
        let other = PathBuf::from(OsString::from_vec(b"other-\xfe.json".to_vec()));
        assert!(paths_alias(&bad, &bad));
        assert!(!paths_alias(&bad, &other));

        assert_eq!(
            absolute_lexical(Path::new("/tmp/a/../b")),
            PathBuf::from("/tmp/b")
        );
        let child = Path::new("/tmp").join(OsString::from_vec(b"bad-\xff".to_vec()));
        assert!(path_within(Path::new("/tmp"), &child));
        assert!(!path_within(Path::new("/tmp/other"), &child));
    }
}
