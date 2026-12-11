//! The JSON result documents (`src/json/README.rst`).
//!
//! Every run writes one document to `<EZFIO>/json/NNNNN.json`, `NNNNN` being
//! the first unused number, so a restart never touches an earlier file. The
//! state of a calculation is the highest-numbered document whose schema is
//! `"qp3/1"`; files are never merged, because each one is complete.
//!
//! This module implements exactly that rule, the same one
//! `scripts/utility/qp_json.py` (`files`, `load`, `load_all`, `load_last`)
//! gives the Python scripts. Two consequences a caller must not paper over:
//!
//! * A malformed or foreign file is **skipped**, never repaired.
//! * An EZFIO with no valid document is an error ([`Error::NoJsonRecord`]),
//!   not an empty success: about 90 of the 103 programs never call
//!   `json_init`, so "no record" is the normal answer there and has to be
//!   visible.
//!
//! Only `[0-9][0-9][0-9][0-9][0-9].json` is a document. The `.tmp.<pid>`
//! files an atomic write can leave behind are garbage (the reader rule of
//! `src/json/README.rst`).

use std::io;
use std::path::{Path, PathBuf};

use serde_json::Value;

use crate::error::{Error, Result};

/// The only schema this server reads (`src/json/README.rst`, root keys).
pub const SCHEMA: &str = "qp3/1";

/// One result document and the file it came from.
#[derive(Debug, Clone)]
pub struct Record {
    /// File name inside `<EZFIO>/json`, e.g. `00007.json`.
    pub name: String,
    /// The parsed document.
    pub document: Value,
}

impl Record {
    /// The caller wants the record as the tool returns it: the file name plus
    /// the document, so a reader can cite the file and still see the whole
    /// state.
    #[must_use]
    pub fn to_json(&self) -> Value {
        serde_json::json!({ "file": self.name, "document": self.document })
    }
}

/// Document names of an EZFIO, oldest first.
///
/// A missing `json/` directory is an empty list: an EZFIO that never ran a
/// program has no result, which is not a filesystem error.
///
/// # Errors
///
/// [`Error::Io`] when `json/` exists but cannot be listed.
pub fn names(ezfio: &Path) -> Result<Vec<String>> {
    let directory = ezfio.join("json");
    let entries = match std::fs::read_dir(&directory) {
        Ok(entries) => entries,
        Err(source) if source.kind() == io::ErrorKind::NotFound => return Ok(Vec::new()),
        Err(source) => return Err(Error::io(&directory, source)),
    };
    let mut names = Vec::new();
    for entry in entries {
        let entry = entry.map_err(|source| Error::io(&directory, source))?;
        if !entry.path().is_file() {
            continue;
        }
        let Ok(name) = entry.file_name().into_string() else {
            continue;
        };
        if is_document_name(&name) {
            names.push(name);
        }
    }
    names.sort();
    Ok(names)
}

/// Every valid document of an EZFIO, oldest first.
///
/// # Errors
///
/// [`Error::Io`] when `json/` cannot be listed.
pub fn load_all(ezfio: &Path) -> Result<Vec<Record>> {
    let mut records = Vec::new();
    for name in names(ezfio)? {
        if let Some(record) = load_if_valid(ezfio, &name) {
            records.push(record);
        }
    }
    Ok(records)
}

/// The state of the calculation: the highest-numbered valid document.
///
/// # Errors
///
/// [`Error::NoJsonRecord`] when no file holds a `"qp3/1"` document,
/// [`Error::Io`] when `json/` cannot be listed.
pub fn load_last(ezfio: &Path) -> Result<Record> {
    for name in names(ezfio)?.iter().rev() {
        if let Some(record) = load_if_valid(ezfio, name) {
            return Ok(record);
        }
    }
    Err(Error::NoJsonRecord {
        ezfio: ezfio.to_path_buf(),
    })
}

/// One named document, which must be valid.
///
/// # Errors
///
/// [`Error::BadRequest`] when `name` is not `NNNNN.json`,
/// [`Error::Missing`] when it does not exist, [`Error::Json`] when it does not
/// parse, [`Error::UnsupportedSchema`] when its schema is not `"qp3/1"`.
pub fn load_named(ezfio: &Path, name: &str) -> Result<Record> {
    if !is_document_name(name) {
        return Err(Error::bad_request(format!(
            "{name} is not a result document name (NNNNN.json)"
        )));
    }
    let path = ezfio.join("json").join(name);
    if !path.is_file() {
        return Err(Error::Missing {
            what: "result document",
            path,
        });
    }
    let document = parse(&path)?;
    validate(&document)?;
    Ok(Record {
        name: name.to_string(),
        document,
    })
}

/// Validate a document read from anywhere (a returned file, a record).
///
/// # Errors
///
/// [`Error::UnsupportedSchema`] when `schema` is absent or is not `"qp3/1"`.
pub fn validate(document: &Value) -> Result<()> {
    match document.get("schema").and_then(Value::as_str) {
        Some(SCHEMA) => Ok(()),
        Some(other) => Err(Error::UnsupportedSchema {
            found: format!("\"{other}\""),
        }),
        None => Err(Error::UnsupportedSchema {
            found: "absent".to_string(),
        }),
    }
}

/// Read and validate the document at `path` (what `qp_ingest_result` accepts).
///
/// # Errors
///
/// [`Error::Io`] when the file cannot be read, [`Error::Json`] when it does not
/// parse, [`Error::UnsupportedSchema`] when it is not a `"qp3/1"` document.
pub fn ingest(path: &Path) -> Result<(PathBuf, Value)> {
    if !path.is_file() {
        return Err(Error::Missing {
            what: "result document",
            path: path.to_path_buf(),
        });
    }
    let document = parse(path)?;
    validate(&document)?;
    Ok((path.to_path_buf(), document))
}

/// `[0-9][0-9][0-9][0-9][0-9].json`, the only name the format defines.
fn is_document_name(name: &str) -> bool {
    let Some(stem) = name.strip_suffix(".json") else {
        return false;
    };
    stem.len() == 5 && stem.bytes().all(|byte| byte.is_ascii_digit())
}

/// Parse the document at `path`, or `None` when it is unreadable or not JSON.
///
/// Only [`load_all`] and [`load_last`] use the lenient form: they walk a
/// directory and must skip garbage, exactly like `qp_json.py`.
fn load_if_valid(ezfio: &Path, name: &str) -> Option<Record> {
    let document = parse(&ezfio.join("json").join(name)).ok()?;
    validate(&document).ok()?;
    Some(Record {
        name: name.to_string(),
        document,
    })
}

/// Parse one file.
fn parse(path: &Path) -> Result<Value> {
    let text = std::fs::read_to_string(path).map_err(|source| Error::io(path, source))?;
    serde_json::from_str(&text).map_err(Error::Json)
}

#[cfg(test)]
mod tests {
    use super::*;

    /// An EZFIO with the given `json/NNNNN.json` files.
    fn ezfio_with(documents: &[(&str, &str)]) -> tempfile::TempDir {
        let dir = tempfile::tempdir().expect("tempdir");
        let json = dir.path().join("json");
        std::fs::create_dir(&json).expect("mkdir");
        for (name, body) in documents {
            std::fs::write(json.join(name), body).expect("write");
        }
        dir
    }

    /// A minimal valid document.
    fn document(kind: &str) -> String {
        format!(r#"{{"schema":"qp3/1","run":{{"kind":"{kind}"}}}}"#)
    }

    /// The highest valid document is the state; older ones are history.
    #[test]
    fn highest_valid_document_wins() {
        let dir = ezfio_with(&[
            ("00001.json", &document("scf")),
            ("00002.json", &document("fci")),
        ]);
        let record = load_last(dir.path()).expect("record");
        assert_eq!(record.name, "00002.json");
        assert_eq!(record.document["run"]["kind"], "fci");
    }

    /// A foreign schema, a truncated file and a `.tmp.<pid>` leftover are
    /// skipped, and the number decides the order.
    #[test]
    fn invalid_documents_are_skipped() {
        let dir = ezfio_with(&[
            ("00001.json", &document("scf")),
            ("00002.json", r#"{"schema":"qp2/0"}"#),
            ("00003.json", r#"{"schema":"qp3/1""#),
            ("00004.json", &document("mrci")),
        ]);
        std::fs::write(dir.path().join("json").join("00005.json.tmp.7"), "{").expect("tmp");
        assert_eq!(load_last(dir.path()).expect("record").name, "00004.json");
        assert_eq!(load_all(dir.path()).expect("all").len(), 2);
    }

    /// No `json/` directory and an empty one both mean "no record", with the
    /// explicit error of D3.
    #[test]
    fn no_record_is_an_error() {
        let dir = tempfile::tempdir().expect("tempdir");
        assert!(names(dir.path()).expect("names").is_empty());
        let error = load_last(dir.path()).expect_err("no record");
        assert_eq!(error.code(), "no_json_record");
        std::fs::create_dir(dir.path().join("json")).expect("mkdir");
        assert_eq!(
            load_last(dir.path()).expect_err("empty").code(),
            "no_json_record"
        );
    }

    /// Names are checked before the filesystem is touched.
    #[test]
    fn a_foreign_schema_is_refused_by_name() {
        let dir = ezfio_with(&[("00001.json", r#"{"schema":"qp2/0"}"#)]);
        let error = load_named(dir.path(), "00001.json").expect_err("schema");
        assert_eq!(error.code(), "unsupported_schema");
        assert!(error.to_string().contains("qp2/0"), "error = {error}");
        let error = load_named(dir.path(), "../etc/passwd").expect_err("name");
        assert_eq!(error.code(), "bad_request");
    }

    /// Ingest refuses a foreign schema and names it; a valid file comes back
    /// with its path.
    #[test]
    fn ingest_validates_the_schema() {
        let dir = ezfio_with(&[("00001.json", r#"{"schema":"qp2/0"}"#)]);
        let path = dir.path().join("json").join("00001.json");
        let error = ingest(&path).expect_err("schema");
        assert_eq!(error.code(), "unsupported_schema");
        assert!(error.to_string().contains("unsupported schema"));

        let good = dir.path().join("good.json");
        std::fs::write(&good, document("scf")).expect("write");
        let (path, value) = ingest(&good).expect("ingest");
        assert_eq!(path, good);
        assert_eq!(value["run"]["kind"], "scf");

        let missing = ingest(&dir.path().join("nope.json")).expect_err("missing");
        assert_eq!(missing.code(), "missing_path");
    }

    /// The tool-facing shape is `{"file", "document"}`.
    #[test]
    fn record_json_shape() {
        let dir = ezfio_with(&[("00001.json", &document("scf"))]);
        let record = load_last(dir.path()).expect("record");
        let value = record.to_json();
        assert_eq!(value["file"], "00001.json");
        assert_eq!(value["document"]["schema"], "qp3/1");
    }
}
