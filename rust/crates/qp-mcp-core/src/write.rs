//! The write gate: `qp_create`, `qp_set` and `qp_ingest_result --into`.
//!
//! Three rules shape this module (`ai/mcp.md` D5, and D6 for the tools):
//!
//! 1. **The whole batch is validated before anything is written.** Every key
//!    is resolved in the registry, its declared type and character length are
//!    checked against the posted JSON value, and its declared dimensions are
//!    evaluated against the *current* values of the database
//!    (`qp_ezfio::resolve_dims`). An unknown key is an error that lists the
//!    close matches, exactly like an unknown program
//!    ([`crate::env::close_matches`]); `--allow-plugin-keys` is the escape
//!    hatch for the keys a plugin declares, and it accepts scalars only,
//!    because nothing says what the element type of an unknown array is.
//! 2. **A mutation is backed up, then read back.** The files the batch will
//!    touch are copied to `<ezfio>/.qp_mcp/backup/<stamp>/` with a manifest;
//!    the answer returns the values the database *stores*, read through the
//!    same path as [`crate::read::get`], never the text the caller posted. If
//!    one element fails, the backup is restored and the error names that
//!    element.
//! 3. **No shell.** `qp_create` and the `mo_class` write spawn the tree's own
//!    binaries (`qp_create_ezfio`, `qp_set_mo_class`) with an argv array,
//!    resolved by [`Env::tool`]. `mo_class` never goes through a raw array
//!    write: its five orbital classes are the only representation the
//!    `mo_basis` readers accept, and `qp_set_mo_class` is the code that owns
//!    them.
//!
//! Every mutating call appends one line to the audit log when one is
//! configured ([`crate::audit::audit_result`]).

use std::collections::BTreeSet;
use std::fs;
use std::io::Write as _;
use std::path::{Path, PathBuf};
use std::process::Command;

use qp_ezfio::{Array, DimResolver, ElementType, EzFio, KeySpec, Registry, StaticRegistry, resolve_dims};
use serde_json::{Map, Value, json};

use crate::audit::audit_result;
use crate::env::{Env, close_matches};
use crate::error::{Error, Result};
use crate::json as documents;
use crate::read::{self, split_key};
use crate::run;
use crate::scripts;
use crate::state;

/// The five orbital class names, in `qp_set_mo_class`'s order.
const MO_CLASSES: [&str; 5] = ["Core", "Inactive", "Active", "Virtual", "Deleted"];

/// `qp_create`: build an EZFIO database from a geometry file.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct CreateParams {
    /// Geometry file (Angstrom unless `cartesian`).
    pub xyz: PathBuf,
    /// Directory to create; it must not exist.
    pub ezfio: PathBuf,
    /// Basis name, or `Elem:basis`.
    pub basis: String,
    /// Total charge.
    pub charge: i64,
    /// Spin multiplicity `2S+1`.
    pub multiplicity: i64,
    /// The geometry is in bohr and the basis is Cartesian (6d).
    pub cartesian: bool,
}

/// `qp_create`: run `qp_create_ezfio` and report the tree it built.
///
/// # Errors
///
/// [`Error::Missing`] for the geometry file, [`Error::EzfioExists`] when the
/// target exists, [`Error::ToolMissing`] when `qp_create_ezfio` is not built,
/// [`Error::HelperFailed`] when it fails, plus the audit error.
pub fn create(env: &Env, params: &CreateParams) -> Result<Value> {
    let audit = json!({
        "ezfio": params.ezfio.display().to_string(),
        "xyz": params.xyz.display().to_string(),
        "basis": params.basis,
    });
    let result = create_inner(env, params);
    audit_result(env.audit(), "qp_create", &audit, result)
}

/// The body of [`create`], without the audit line.
fn create_inner(env: &Env, params: &CreateParams) -> Result<Value> {
    if params.basis.trim().is_empty() {
        return Err(Error::bad_request("basis must not be empty"));
    }
    if params.multiplicity < 1 {
        return Err(Error::bad_request(format!(
            "multiplicity must be at least 1, not {}",
            params.multiplicity
        )));
    }
    let xyz = env.resolve(&params.xyz, "geometry file")?;
    // `qp_create_ezfio` makes the directory with a single-level `mkdir`, so
    // the parent has to exist; resolving it also applies `--root`.
    let parent = match params.ezfio.parent() {
        Some(parent) if !parent.as_os_str().is_empty() => parent.to_path_buf(),
        _ => PathBuf::from("."),
    };
    let parent = env.resolve(&parent, "EZFIO parent directory")?;
    let name = params
        .ezfio
        .file_name()
        .ok_or_else(|| Error::bad_request("ezfio must name a directory"))?;
    let target = parent.join(name);
    if target.exists() {
        return Err(Error::EzfioExists { path: target });
    }

    let tool = env.tool("qp_create_ezfio")?;
    let mut command = Command::new(&tool);
    command
        .arg("-o")
        .arg(&target)
        .arg("-b")
        .arg(&params.basis)
        .arg("-c")
        .arg(params.charge.to_string())
        .arg("-m")
        .arg(params.multiplicity.to_string())
        .env("QP_ROOT", env.root());
    if params.cartesian {
        command.arg("-x");
    }
    command.arg(&xyz);
    let output = command.output().map_err(|source| Error::HelperFailed {
        tool: "qp_create_ezfio",
        status: "not started".to_string(),
        stderr: source.to_string(),
    })?;
    if !output.status.success() {
        return Err(Error::HelperFailed {
            tool: "qp_create_ezfio",
            status: status_text(output.status.code()),
            stderr: read::tail(&String::from_utf8_lossy(&output.stderr), 4),
        });
    }
    if !EzFio::is_ezfio_dir(&target) {
        return Err(Error::HelperFailed {
            tool: "qp_create_ezfio",
            status: "exit 0".to_string(),
            stderr: format!("no EZFIO tree was created at {}", target.display()),
        });
    }
    let database = EzFio::open(&target)?;
    Ok(json!({
        "ezfio": target.display().to_string(),
        "version": database.version().unwrap_or_default(),
        "basis": params.basis,
        "charge": params.charge,
        "multiplicity": params.multiplicity,
        "cartesian": params.cartesian,
    }))
}

/// `qp_set`: validate, back up, write and read back a batch of attributes.
///
/// `values` maps `group/name` to the posted JSON value; see [`posted`] for
/// the accepted shapes.
///
/// # Errors
///
/// [`Error::RunLive`] when a run is live on the database,
/// [`Error::UnknownKey`], [`Error::InvalidValue`], [`Error::WriteFailed`],
/// [`Error::ToolMissing`] for the `mo_class` path, plus the audit error.
pub fn set(
    env: &Env,
    ezfio: &Path,
    values: &Map<String, Value>,
    allow_plugin_keys: bool,
) -> Result<Value> {
    let audit = json!({
        "ezfio": ezfio.display().to_string(),
        "keys": values.keys().cloned().collect::<Vec<_>>(),
    });
    let result = set_inner(env, ezfio, values, allow_plugin_keys);
    audit_result(env.audit(), "qp_set", &audit, result)
}

/// The body of [`set`], without the audit line.
fn set_inner(
    env: &Env,
    ezfio: &Path,
    values: &Map<String, Value>,
    allow_plugin_keys: bool,
) -> Result<Value> {
    if values.is_empty() {
        return Err(Error::bad_request("values is empty: nothing to write"));
    }
    let database = env.ezfio(ezfio)?;
    let ezfio = database.root().to_path_buf();
    let _transaction = run::transaction_lock(&ezfio)?;

    let registry = StaticRegistry::new();
    // Resolve every key first: a bare name is the only shorthand, and the
    // batch-level checks below read the canonical form.
    let mut entries: Vec<(String, &Value)> = Vec::with_capacity(values.len());
    for (key, value) in values {
        entries.push((resolve_key(&registry, key)?, value));
    }
    if entries.iter().any(|(key, _)| key == "mo_basis/mo_num")
        && entries.iter().any(|(key, _)| key == "mo_basis/mo_class")
    {
        return Err(Error::invalid_value(
            "mo_basis/mo_class",
            "mo_basis/mo_num changes in the same batch; write the orbital count first, \
             then the classes: qp_set_mo_class reads the stored mo_num",
        ));
    }
    let mut plan = Vec::with_capacity(entries.len());
    let mut plugin_keys = Vec::new();
    for (key, value) in entries {
        if registry_is_known(&registry, &key) {
            plan.push(plan_value(&database, &registry, &key, value)?);
        } else {
            plan.push(plan_plugin(&key, value, allow_plugin_keys)?);
            plugin_keys.push(key);
        }
    }

    let backup = Backup::take(&ezfio, &plan)?;
    for action in &plan {
        if let Err(error) = apply(env, &database, &ezfio, action) {
            let restored = backup.restore().is_ok();
            return Err(Error::WriteFailed {
                key: action.key().to_string(),
                detail: error.to_string(),
                restored,
            });
        }
    }

    let mut stored = Vec::with_capacity(plan.len());
    for action in &plan {
        match read::get(env, &ezfio, action.key()) {
            Ok(value) => stored.push(value),
            Err(error) => {
                let restored = backup.restore().is_ok();
                return Err(Error::WriteFailed {
                    key: action.key().to_string(),
                    detail: format!("the value was written but does not read back: {error}"),
                    restored,
                });
            }
        }
    }

    Ok(json!({
        "ezfio": ezfio.display().to_string(),
        "backup": backup.path().display().to_string(),
        "written": stored,
        "plugin_keys": plugin_keys,
    }))
}

/// `qp_ingest_result --into`: validate a returned document and install it.
///
/// The document is validated exactly as [`scripts::ingest`] does (schema
/// `qp3/1`, and the script hash when a script is given), then copied
/// byte-for-byte to the next free `<ezfio>/json/NNNNN.json`. An existing
/// record is never overwritten: the numbering is `json_init`'s own rule.
///
/// # Errors
///
/// [`Error::RunLive`] when a run is live, [`Error::UnsupportedSchema`],
/// [`Error::ScriptHash`], [`Error::Io`], plus the audit error.
pub fn install(
    env: &Env,
    ezfio: &Path,
    document: &Path,
    script: Option<&Path>,
) -> Result<Value> {
    let audit = json!({
        "ezfio": ezfio.display().to_string(),
        "document": document.display().to_string(),
    });
    let result = install_inner(env, ezfio, document, script);
    audit_result(env.audit(), "qp_ingest_result", &audit, result)
}

static INSTALL_SEQUENCE: std::sync::atomic::AtomicU64 =
    std::sync::atomic::AtomicU64::new(0);

struct InstallTemp {
    path: PathBuf,
}

impl Drop for InstallTemp {
    fn drop(&mut self) {
        let _ = fs::remove_file(&self.path);
    }
}

/// The body of [`install`], without the audit line.
fn install_inner(env: &Env, ezfio: &Path, document: &Path, script: Option<&Path>) -> Result<Value> {
    let database = env.ezfio(ezfio)?;
    let ezfio = database.root().to_path_buf();
    let _transaction = run::transaction_lock(&ezfio)?;
    let receipt = scripts::ingest(env, document, script)?;
    let directory = ezfio.join("json");
    fs::create_dir_all(&directory).map_err(|source| Error::io(&directory, source))?;
    let mut name = next_document_name(&ezfio)?;
    loop {
        let target = directory.join(&name);
        let sequence = INSTALL_SEQUENCE.fetch_add(1, std::sync::atomic::Ordering::Relaxed);
        let temporary = directory.join(format!(
            ".{name}.tmp.{}.{sequence}",
            std::process::id()
        ));
        let mut output = match fs::OpenOptions::new()
            .write(true)
            .create_new(true)
            .open(&temporary)
        {
            Ok(file) => file,
            Err(source) if source.kind() == std::io::ErrorKind::AlreadyExists => {
                let is_symlink = fs::symlink_metadata(&temporary)
                    .map(|metadata| metadata.file_type().is_symlink())
                    .unwrap_or(false);
                if is_symlink {
                    return Err(Error::io(
                        &temporary,
                        std::io::Error::new(
                            std::io::ErrorKind::AlreadyExists,
                            "refusing a temporary symlink",
                        ),
                    ));
                }
                continue;
            }
            Err(source) => return Err(Error::io(&temporary, source)),
        };
        let _temp = InstallTemp {
            path: temporary.clone(),
        };
        let mut input = fs::File::open(document)
            .map_err(|source| Error::io(document, source))?;
        std::io::copy(&mut input, &mut output)
            .map_err(|source| Error::io(&temporary, source))?;
        output
            .flush()
            .map_err(|source| Error::io(&temporary, source))?;
        drop(output);
        match fs::hard_link(&temporary, &target) {
            Ok(()) => break,
            Err(source) if source.kind() == std::io::ErrorKind::AlreadyExists => {
                drop(_temp);
                name = next_document_name(&ezfio)?;
            }
            Err(source) => return Err(Error::io(&target, source)),
        }
    }
    // Reading it back is the same check the result tool makes, so an installed
    // document that the reader would skip is reported here and not later.
    let record = documents::load_named(&ezfio, &name)?;
    let mut report = receipt;
    report["installed"] = json!(name);
    report["ezfio"] = json!(ezfio.display().to_string());
    report["document"] = record.document;
    Ok(report)
}

/// The first free `NNNNN.json` name of an EZFIO.
fn next_document_name(ezfio: &Path) -> Result<String> {
    let highest = documents::names(ezfio)?
        .iter()
        .filter_map(|name| name.strip_suffix(".json"))
        .filter_map(|stem| stem.parse::<u32>().ok())
        .max()
        .unwrap_or(0);
    Ok(format!("{:05}.json", highest + 1))
}

/// Whether the registry declares `key`.
fn registry_is_known(registry: &StaticRegistry, key: &str) -> bool {
    split_key(key)
        .ok()
        .and_then(|(group, name)| registry.lookup(group, name))
        .is_some()
}

/// The `group/name` a posted key names.
///
/// A key with a `/` is the EZFIO address and is kept as it is. A bare name is
/// accepted when the registry declares it in exactly one group (`mo_num` →
/// `mo_basis/mo_num`), refused as ambiguous when it declares several, and
/// refused with the close names otherwise. There is one canonical address;
/// this only saves the caller a lookup it would have to do by hand.
fn resolve_key(registry: &StaticRegistry, key: &str) -> Result<String> {
    if key.contains('/') {
        return Ok(key.to_string());
    }
    let mut matches: Vec<String> = registry
        .specs()
        .iter()
        .filter(|spec| spec.key == key)
        .map(|spec| format!("{}/{}", spec.group, spec.key))
        .collect();
    matches.sort();
    match matches.len() {
        1 => Ok(matches.remove(0)),
        0 => Err(Error::unknown_key(key, possible_names(registry, key))),
        _ => Err(Error::invalid_value(
            key,
            format!(
                "the name is declared in several groups: {}; use group/name",
                matches.join(", ")
            ),
        )),
    }
}

/// The suggestion of a bare name the registry does not declare.
fn possible_names(registry: &StaticRegistry, name: &str) -> String {
    let bare: Vec<String> = registry
        .specs()
        .iter()
        .map(|spec| spec.key.to_string())
        .collect();
    let close = close_matches(name, &bare);
    if close.is_empty() {
        return "an EZFIO key is group/name; pass --allow-plugin-keys to write a plugin key"
            .to_string();
    }
    let mut listed: Vec<String> = Vec::new();
    for candidate in close {
        for spec in registry.specs() {
            if spec.key == candidate {
                listed.push(format!("{}/{}", spec.group, spec.key));
            }
        }
    }
    format!(
        "Possible keys: {}\npass --allow-plugin-keys to write it anyway",
        bounded(&listed)
    )
}

/// One validated mutation, built before anything is written.
#[derive(Debug, Clone, PartialEq)]
enum Action {
    /// A scalar attribute.
    Scalar {
        /// `group/name`, the key the caller used.
        key: String,
        /// EZFIO group.
        group: String,
        /// Attribute name.
        name: String,
        /// Declared element type.
        ty: ElementType,
        /// The value, already converted to the declared type.
        value: Typed,
    },
    /// A gzip array attribute.
    Array {
        /// `group/name`, the key the caller used.
        key: String,
        /// EZFIO group.
        group: String,
        /// Attribute name.
        name: String,
        /// Declared element type.
        ty: ElementType,
        /// Dimensions, Fortran order.
        dims: Vec<usize>,
        /// Elements, already converted to the declared type.
        data: Vec<Typed>,
    },
    /// `mo_basis/mo_class`, written by `qp_set_mo_class`.
    MoClass {
        /// One canonical class name per orbital.
        classes: Vec<String>,
    },
}

impl Action {
    /// The `group/name` this action writes.
    fn key(&self) -> &str {
        match self {
            Self::Scalar { key, .. } | Self::Array { key, .. } => key,
            Self::MoClass { .. } => "mo_basis/mo_class",
        }
    }

    /// The files this action replaces, as path components under the EZFIO.
    fn files(&self) -> Vec<String> {
        match self {
            Self::Scalar { group, name, .. } => vec![format!("{group}/{name}")],
            Self::Array { group, name, .. } => vec![format!("{group}/{name}.gz")],
            Self::MoClass { .. } => vec!["mo_basis/mo_class.gz".to_string()],
        }
    }
}

/// A value converted to the EZFIO storage class.
#[derive(Debug, Clone, PartialEq)]
enum Typed {
    /// `integer` and `integer*8`.
    Int(i64),
    /// `double precision`.
    Real(f64),
    /// `logical`.
    Logical(bool),
    /// `character*(n)`.
    Text(String),
}

impl Typed {
    /// The JSON form of the written value, used in error messages only: the
    /// answer of a tool is the read-back, never this.
    fn to_json(&self) -> Value {
        match self {
            Self::Int(value) => json!(value),
            Self::Real(value) => json!(value),
            Self::Logical(value) => json!(value),
            Self::Text(value) => json!(value),
        }
    }
}

/// Plan one value the registry declares.
fn plan_value(
    database: &EzFio,
    registry: &StaticRegistry,
    key: &str,
    value: &Value,
) -> Result<Action> {
    let (group, name) = split_key(key)?;
    let spec = registry
        .lookup(group, name)
        .ok_or_else(|| Error::unknown_key(key, possible_keys(registry, key)))?;
    if is_mo_class(group, name) {
        return plan_mo_class(database, key, value);
    }
    if spec.is_array() {
        let (dims, items) = posted(key, value)?;
        check_declared_dims(database, key, spec, &dims)?;
        let product = dims.iter().try_fold(1usize, |acc, &extent| acc.checked_mul(extent));
        let product = product.ok_or_else(|| {
            Error::invalid_value(key, format!("the dimensions {dims:?} overflow"))
        })?;
        if product != items.len() {
            return Err(Error::invalid_value(
                key,
                format!(
                    "the dimensions {dims:?} hold {product} elements, the value has {}",
                    items.len()
                ),
            ));
        }
        let data = items
            .iter()
            .enumerate()
            .map(|(index, item)| convert(spec.ty, spec.char_len, key, item, Some(index + 1)))
            .collect::<Result<Vec<_>>>()?;
        return Ok(Action::Array {
            key: key.to_string(),
            group: group.to_string(),
            name: name.to_string(),
            ty: spec.ty,
            dims,
            data,
        });
    }
    let typed = convert(spec.ty, spec.char_len, key, value, None)?;
    Ok(Action::Scalar {
        key: key.to_string(),
        group: group.to_string(),
        name: name.to_string(),
        ty: spec.ty,
        value: typed,
    })
}

/// Plan a key the registry does not declare (`--allow-plugin-keys`).
fn plan_plugin(key: &str, value: &Value, allow_plugin_keys: bool) -> Result<Action> {
    if !allow_plugin_keys {
        let registry = StaticRegistry::new();
        return Err(Error::unknown_key(
            key,
            possible_keys(&registry, key),
        ));
    }
    let (group, name) = split_key(key)?;
    if value.is_array() || value.is_object() {
        return Err(Error::invalid_value(
            key,
            "a key the registry does not declare can only be written as a scalar: \
             nothing says what the element type of its array would be"
                .to_string(),
        ));
    }
    let (ty, typed) = match value {
        Value::Bool(flag) => (ElementType::Logical, Typed::Logical(*flag)),
        Value::Number(number) if number.is_i64() || number.is_u64() => (
            ElementType::Integer64,
            Typed::Int(number.as_i64().ok_or_else(|| {
                Error::invalid_value(
                    key,
                    format!("integer {number} is outside the signed 64-bit range"),
                )
            })?),
        ),
        Value::Number(number) => (
            ElementType::Real,
            Typed::Real(number.as_f64().unwrap_or_default()),
        ),
        Value::String(text) => (ElementType::Character, Typed::Text(text.clone())),
        other => {
            return Err(Error::invalid_value(
                key,
                format!("cannot store {} as a scalar", describe(other)),
            ));
        }
    };
    Ok(Action::Scalar {
        key: key.to_string(),
        group: group.to_string(),
        name: name.to_string(),
        ty,
        value: typed,
    })
}

/// Plan `mo_basis/mo_class`: a class name per orbital, checked now.
fn plan_mo_class(database: &EzFio, key: &str, value: &Value) -> Result<Action> {
    let (dims, items) = posted(key, value)?;
    let mo_num = match database.get::<i64>("mo_basis", "mo_num") {
        Ok(number) => number,
        Err(_) => {
            return Err(Error::invalid_value(
                key,
                "mo_basis/mo_num is not set, so the class list has no length".to_string(),
            ));
        }
    };
    let mo_num = usize::try_from(mo_num)
        .map_err(|_| Error::invalid_value(key, format!("mo_num is negative: {mo_num}")))?;
    if dims != vec![mo_num] {
        return Err(Error::invalid_value(
            key,
            format!("the class list must have one entry per orbital ({mo_num}), not dims {dims:?}"),
        ));
    }
    let mut classes = Vec::with_capacity(mo_num);
    for (index, item) in items.iter().enumerate() {
        let text = item.as_str().ok_or_else(|| {
            Error::invalid_value(
                key,
                format!(
                    "orbital {}: a class name is a string, found {}",
                    index + 1,
                    describe(item)
                ),
            )
        })?;
        let canonical = MO_CLASSES
            .iter()
            .find(|name| name.eq_ignore_ascii_case(text.trim()))
            .ok_or_else(|| {
                Error::invalid_value(
                    key,
                    format!(
                        "orbital {}: {:?} is not one of {}",
                        index + 1,
                        text,
                        MO_CLASSES.join(", ")
                    ),
                )
            })?;
        classes.push((*canonical).to_string());
    }
    Ok(Action::MoClass { classes })
}

/// Whether `group/name` is the orbital class array.
fn is_mo_class(group: &str, name: &str) -> bool {
    group == "mo_basis" && name == "mo_class"
}

/// Convert one posted value to the declared storage class.
fn convert(
    ty: ElementType,
    char_len: usize,
    key: &str,
    value: &Value,
    element: Option<usize>,
) -> Result<Typed> {
    let place = match element {
        Some(index) => format!("element {index}: "),
        None => String::new(),
    };
    let mismatch = |expected: &str| {
        Error::invalid_value(
            key,
            format!("{place}expected {expected}, found {}", describe(value)),
        )
    };
    match ty {
        ElementType::Integer | ElementType::Integer64 => value
            .as_i64()
            .map(Typed::Int)
            .ok_or_else(|| mismatch(ty.as_str())),
        ElementType::Real => value
            .as_f64()
            .map(Typed::Real)
            .ok_or_else(|| mismatch(ty.as_str())),
        ElementType::Logical => value
            .as_bool()
            .map(Typed::Logical)
            .ok_or_else(|| mismatch(ty.as_str())),
        ElementType::Character => {
            let text = value.as_str().ok_or_else(|| mismatch(ty.as_str()))?;
            let width = text.len();
            if char_len > 0 && width > char_len {
                return Err(Error::invalid_value(
                    key,
                    format!(
                        "{place}{width} bytes, the attribute is declared character*{char_len}"
                    ),
                ));
            }
            Ok(Typed::Text(text.to_string()))
        }
    }
}

/// The posted shape of an array: a bare JSON array (rank 1) or
/// `{"dims": [...], "value": [...]}` (any rank, Fortran order).
fn posted(key: &str, value: &Value) -> Result<(Vec<usize>, Vec<Value>)> {
    match value {
        Value::Array(items) => Ok((vec![items.len()], items.clone())),
        Value::Object(map) => {
            let dims = map
                .get("dims")
                .and_then(Value::as_array)
                .ok_or_else(|| {
                    Error::invalid_value(
                        key,
                        "an array value is a list of elements or {\"dims\": [...], \"value\": [...]}"
                            .to_string(),
                    )
                })?;
            let mut extents = Vec::with_capacity(dims.len());
            for extent in dims {
                let number = extent.as_u64().ok_or_else(|| {
                    Error::invalid_value(key, format!("{extent} is not a dimension"))
                })?;
                extents.push(usize::try_from(number).unwrap_or(usize::MAX));
            }
            let items = map
                .get("value")
                .and_then(Value::as_array)
                .ok_or_else(|| {
                    Error::invalid_value(key, "\"value\" must be a list of elements".to_string())
                })?;
            Ok((extents, items.clone()))
        }
        _ => Err(Error::invalid_value(
            key,
            format!(
                "the registry declares an array; post a list of elements, found {}",
                describe(value)
            ),
        )),
    }
}

/// Refuse a shape the declared dimensions contradict.
///
/// The expressions are evaluated against the database as it is now, because
/// that is what the writers read. A key whose reference is not set yet is not
/// checked: mid-construction is legal in EZFIO (`pseudo/pseudo_dz_k` is
/// written before `pseudo_klocmax` exists).
fn check_declared_dims(database: &EzFio, key: &str, spec: KeySpec, dims: &[usize]) -> Result<()> {
    let Some(declared) = spec.dims else {
        return Ok(());
    };
    let resolver: &dyn DimResolver = database;
    let expected = resolve_dims(declared, resolver).map_err(|error| {
        Error::invalid_value(key, format!("the declared dimensions do not evaluate: {error}"))
    })?;
    match expected {
        Some(expected) if expected != dims => Err(Error::invalid_value(
            key,
            format!("the registry declares dims {expected:?}, the value has {dims:?}"),
        )),
        _ => Ok(()),
    }
}

/// The `Possible keys:` suggestion of an unknown key.
///
/// The policy is the program lookup's ([`crate::env::close_matches`]): close
/// matches when there are any, the whole list of the group otherwise, and the
/// escape hatch as the last line in both cases.
fn possible_keys(registry: &StaticRegistry, key: &str) -> String {
    const HINT: &str = "pass --allow-plugin-keys to write it anyway";
    let (group, name) = split_key(key).unwrap_or((key, ""));
    let mut same_group: Vec<String> = registry
        .specs()
        .iter()
        .filter(|spec| spec.group == group)
        .map(|spec| spec.key.to_string())
        .collect();
    same_group.sort();
    same_group.dedup();
    if same_group.is_empty() {
        let mut groups: Vec<String> = registry
            .specs()
            .iter()
            .map(|spec| spec.group.to_string())
            .collect();
        groups.sort();
        groups.dedup();
        let close = close_matches(group, &groups);
        let listed = if close.is_empty() { groups } else { close };
        return format!("Possible groups: {}\n{HINT}", listed.join(", "));
    }
    let close = close_matches(name, &same_group);
    let listed = if close.is_empty() { same_group } else { close };
    format!("Possible keys: {}\n{HINT}", bounded(&listed))
}

/// At most forty names, with a count of the rest.
fn bounded(names: &[String]) -> String {
    const LIMIT: usize = 40;
    if names.len() <= LIMIT {
        return names.join(", ");
    }
    let rest = names.len() - LIMIT;
    format!("{}, and {rest} more", names[..LIMIT].join(", "))
}

/// A JSON value as a human reads it, for an error message.
fn describe(value: &Value) -> &'static str {
    match value {
        Value::Null => "null",
        Value::Bool(_) => "a boolean",
        Value::Number(number) if number.is_i64() || number.is_u64() => "an integer",
        Value::Number(_) => "a real",
        Value::String(_) => "a string",
        Value::Array(_) => "a list",
        Value::Object(_) => "an object",
    }
}

/// Write one planned action through `qp-ezfio` (or `qp_set_mo_class`).
fn apply(env: &Env, database: &EzFio, ezfio: &Path, action: &Action) -> Result<()> {
    match action {
        Action::Scalar {
            group,
            name,
            value,
            ..
        } => match value {
            Typed::Int(number) => database.set(group, name, number),
            Typed::Real(number) => database.set(group, name, number),
            Typed::Logical(flag) => database.set(group, name, flag),
            Typed::Text(text) => database.set(group, name, text),
        }
        .map_err(Error::EzFio),
        Action::Array {
            group,
            name,
            ty,
            dims,
            data,
            ..
        } => {
            let array = typed_array(*ty, dims, data)?;
            match array {
                TypedArray::Int(values) => database.set_array(group, name, &values),
                TypedArray::Real(values) => database.set_array(group, name, &values),
                TypedArray::Logical(values) => database.set_array(group, name, &values),
                TypedArray::Text(values) => database.set_array(group, name, &values),
            }
            .map_err(Error::EzFio)
        }
        Action::MoClass { classes } => write_mo_class(env, ezfio, classes),
    }
}

/// A converted array, kept typed so that `set_array` sees the declared type.
enum TypedArray {
    /// `integer` / `integer*8`.
    Int(Array<i64>),
    /// `double precision`.
    Real(Array<f64>),
    /// `logical`.
    Logical(Array<bool>),
    /// `character*(n)`.
    Text(Array<String>),
}

/// Build the typed array of a planned action.
fn typed_array(ty: ElementType, dims: &[usize], data: &[Typed]) -> Result<TypedArray> {
    match ty {
        ElementType::Integer | ElementType::Integer64 => {
            let values: Vec<i64> = data
                .iter()
                .map(|item| match item {
                    Typed::Int(number) => *number,
                    _ => 0,
                })
                .collect();
            Ok(TypedArray::Int(Array::new(dims.to_vec(), values)?))
        }
        ElementType::Real => {
            let values: Vec<f64> = data
                .iter()
                .map(|item| match item {
                    Typed::Real(number) => *number,
                    _ => 0.0,
                })
                .collect();
            Ok(TypedArray::Real(Array::new(dims.to_vec(), values)?))
        }
        ElementType::Logical => {
            let values: Vec<bool> = data
                .iter()
                .map(|item| matches!(item, Typed::Logical(true)))
                .collect();
            Ok(TypedArray::Logical(Array::new(dims.to_vec(), values)?))
        }
        ElementType::Character => {
            let values: Vec<String> = data
                .iter()
                .map(|item| match item {
                    Typed::Text(text) => text.clone(),
                    other => other.to_json().to_string(),
                })
                .collect();
            Ok(TypedArray::Text(Array::new(dims.to_vec(), values)?))
        }
    }
}

/// Write `mo_basis/mo_class` through `qp_set_mo_class`.
///
/// The class list becomes the five ranges the tool takes (`[1-3,7]`).
fn write_mo_class(env: &Env, ezfio: &Path, classes: &[String]) -> Result<()> {
    let ranges = class_ranges(classes);
    let tool = env.tool("qp_set_mo_class")?;
    let mut command = Command::new(&tool);
    let flags = ["-c", "-i", "-a", "-v", "-d"];
    for (flag, range) in flags.iter().zip(ranges.iter()) {
        command.arg(flag).arg(range);
    }
    command.arg(ezfio).env("QP_ROOT", env.root());
    let output = command.output().map_err(|source| Error::HelperFailed {
        tool: "qp_set_mo_class",
        status: "not started".to_string(),
        stderr: source.to_string(),
    })?;
    if !output.status.success() {
        return Err(Error::HelperFailed {
            tool: "qp_set_mo_class",
            status: status_text(output.status.code()),
            stderr: read::tail(&String::from_utf8_lossy(&output.stderr), 4),
        });
    }
    Ok(())
}

/// The five `qp_set_mo_class` ranges of a class list.
fn class_ranges(classes: &[String]) -> [String; 5] {
    let mut per_class: [Vec<usize>; 5] = Default::default();
    for (index, name) in classes.iter().enumerate() {
        if let Some(kind) = MO_CLASSES.iter().position(|candidate| candidate == name) {
            per_class[kind].push(index + 1);
        }
    }
    per_class.map(|indices| range_text(&indices))
}

/// `[1-3,7]` for a list of 1-based orbital numbers, `[]` for none.
fn range_text(indices: &[usize]) -> String {
    let mut pieces: Vec<String> = Vec::new();
    let mut start: Option<usize> = None;
    let mut previous = 0usize;
    for &index in indices {
        match start {
            None => {
                start = Some(index);
            }
            Some(_) if index == previous + 1 => {}
            Some(first) => {
                pieces.push(run_text(first, previous));
                start = Some(index);
            }
        }
        previous = index;
    }
    if let Some(first) = start {
        pieces.push(run_text(first, previous));
    }
    format!("[{}]", pieces.join(","))
}

/// One run of consecutive orbitals: `7` or `1-3`.
fn run_text(first: usize, last: usize) -> String {
    if first == last {
        first.to_string()
    } else {
        format!("{first}-{last}")
    }
}

/// A saved copy of every file a batch will replace.
#[derive(Debug)]
struct Backup {
    /// The EZFIO the copies belong to.
    ezfio: PathBuf,
    /// `<ezfio>/.qp_mcp/backup/<stamp>`.
    directory: PathBuf,
    /// One entry per file, deduplicated by relative path.
    entries: Vec<BackupEntry>,
}

/// One file of a backup.
#[derive(Debug)]
struct BackupEntry {
    /// The `group/name` that owns the file (the first action that named it).
    key: String,
    /// `group/<file>` under the EZFIO.
    relative: String,
    /// Whether the file existed before the batch.
    existed: bool,
    /// Whether the group directory had to be created by the write.
    group_created: bool,
}

impl Backup {
    /// Copy every file `plan` will touch, and write the manifest.
    fn take(ezfio: &Path, plan: &[Action]) -> Result<Self> {
        let directory = state::backup_dir(ezfio)?;
        let mut entries = Vec::new();
        let mut seen: BTreeSet<String> = BTreeSet::new();
        for action in plan {
            for relative in action.files() {
                if !seen.insert(relative.clone()) {
                    continue;
                }
                let source = ezfio.join(&relative);
                let existed = source.is_file();
                let group_created = source.parent().is_none_or(|parent| !parent.is_dir());
                if existed {
                    let target = directory.join(&relative);
                    if let Some(parent) = target.parent() {
                        fs::create_dir_all(parent)
                            .map_err(|source| Error::io(parent, source))?;
                    }
                    fs::copy(&source, &target).map_err(|source| Error::io(&target, source))?;
                }
                entries.push(BackupEntry {
                    key: action.key().to_string(),
                    relative,
                    existed,
                    group_created,
                });
            }
        }
        let manifest = json!({
            "ts": state::epoch(),
            "tool": "qp_set",
            "ezfio": ezfio.display().to_string(),
            "entries": entries
                .iter()
                .map(|entry| json!({
                    "key": entry.key,
                    "file": entry.relative,
                    "existed": entry.existed,
                }))
                .collect::<Vec<_>>(),
        });
        let path = directory.join("manifest.json");
        let mut text = serde_json::to_string_pretty(&manifest)?;
        text.push('\n');
        fs::write(&path, text).map_err(|source| Error::io(&path, source))?;
        Ok(Self {
            ezfio: ezfio.to_path_buf(),
            directory,
            entries,
        })
    }

    /// The backup directory.
    fn path(&self) -> &Path {
        &self.directory
    }

    /// Put every file back: restore the copies, remove what did not exist.
    ///
    /// # Errors
    ///
    /// [`Error::Io`] on the first failure; the remaining entries are still
    /// attempted, and a group directory the write created is removed when it
    /// is empty again.
    fn restore(&self) -> Result<()> {
        let mut first_error: Option<Error> = None;
        for entry in &self.entries {
            let target = self.ezfio.join(&entry.relative);
            let result = if entry.existed {
                let source = self.directory.join(&entry.relative);
                fs::copy(&source, &target).map(|_| ())
            } else {
                match fs::remove_file(&target) {
                    Ok(()) => Ok(()),
                    Err(source) if source.kind() == std::io::ErrorKind::NotFound => Ok(()),
                    Err(source) => Err(source),
                }
            };
            if let Err(source) = result
                && first_error.is_none()
            {
                first_error = Some(Error::io(&target, source));
            }
            if entry.group_created
                && let Some(group) = target.parent()
            {
                let _ = fs::remove_dir(group);
            }
        }
        match first_error {
            Some(error) => Err(error),
            None => Ok(()),
        }
    }
}

/// The exit status of a helper, as the error text reports it.
fn status_text(code: Option<i32>) -> String {
    match code {
        Some(code) => format!("exit {code}"),
        None => "signalled".to_string(),
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// The five ranges of a class list, run-length encoded.
    #[test]
    fn class_ranges_encode_runs() {
        let classes: Vec<String> = ["Core", "Core", "Active", "Active", "Active", "Virtual"]
            .iter()
            .map(|name| (*name).to_string())
            .collect();
        assert_eq!(
            class_ranges(&classes),
            [
                "[1-2]".to_string(),
                "[]".to_string(),
                "[3-5]".to_string(),
                "[6]".to_string(),
                "[]".to_string()
            ]
        );
        assert_eq!(
            class_ranges(&[]),
            ["[]", "[]", "[]", "[]", "[]"].map(str::to_string)
        );
        let scattered: Vec<String> = ["Virtual", "Core", "Virtual", "Core"]
            .iter()
            .map(|name| (*name).to_string())
            .collect();
        assert_eq!(class_ranges(&scattered)[0], "[2,4]");
        assert_eq!(class_ranges(&scattered)[3], "[1,3]");
    }

    /// Character declarations count UTF-8 bytes, including array elements.
    #[test]
    fn character_length_is_checked() {
        assert!(convert(ElementType::Character, 3, "k", &json!("abc"), None).is_ok());
        assert!(convert(ElementType::Character, 3, "k", &json!("éx"), None).is_ok());
        let long = json!("ééé");
        let error = convert(ElementType::Character, 3, "k", &long, None).expect_err("length");
        assert_eq!(error.code(), "invalid_value");
        assert!(error.to_string().contains("6 bytes"), "error = {error}");
        let error = convert(ElementType::Character, 3, "k", &long, Some(2))
            .expect_err("array length");
        assert!(error.to_string().contains("element 2"), "error = {error}");
    }

    #[test]
    fn plugin_integers_must_fit_signed_64_bits() {
        for value in [json!(u64::MAX), json!(i64::MAX as u64 + 1)] {
            let error = plan_plugin("plugin/value", &value, true).expect_err("overflow");
            assert_eq!(error.code(), "invalid_value");
        }
        assert!(plan_plugin("plugin/value", &json!(i64::MAX), true).is_ok());
    }

    /// A type mismatch names the declaration and what arrived.
    #[test]
    fn type_mismatch_is_explicit() {
        let error =
            convert(ElementType::Integer, 0, "mo_basis/mo_num", &json!("abc"), None).expect_err("ty");
        assert_eq!(error.code(), "invalid_value");
        let text = error.to_string();
        assert!(text.contains("mo_basis/mo_num"), "text = {text}");
        assert!(text.contains("integer"), "text = {text}");
        assert!(text.contains("a string"), "text = {text}");
        // An array element reports its position.
        let error = convert(
            ElementType::Real,
            0,
            "nuclei/nucl_coord",
            &json!("x"),
            Some(3),
        )
        .expect_err("ty");
        assert!(
            error.to_string().contains("element 3:"),
            "error = {error}"
        );
    }

    /// The posted array shapes: a bare list is rank 1, and the object form
    /// carries any rank.
    #[test]
    fn posted_array_shapes() {
        let (dims, items) = posted("k", &json!([1, 2, 3])).expect("list");
        assert_eq!(dims, vec![3]);
        assert_eq!(items.len(), 3);

        let (dims, items) = posted("k", &json!({"dims": [2, 3], "value": [1, 2, 3, 4, 5, 6]}))
            .expect("object");
        assert_eq!(dims, vec![2, 3]);
        assert_eq!(items.len(), 6);

        let error = posted("k", &json!(1)).expect_err("scalar");
        assert_eq!(error.code(), "invalid_value");
        let error = posted("k", &json!({"value": [1]})).expect_err("no dims");
        assert_eq!(error.code(), "invalid_value");
    }

    /// An unknown key suggests the close keys of its group, the whole group
    /// when nothing is close, and the escape hatch in both cases.
    #[test]
    fn unknown_keys_suggest() {
        let registry = StaticRegistry::new();
        let text = possible_keys(&registry, "electrons/elec_alpha_nu");
        assert!(text.starts_with("Possible keys: "), "text = {text}");
        assert!(text.contains("elec_alpha_num"), "text = {text}");
        assert!(text.ends_with("--allow-plugin-keys to write it anyway"), "text = {text}");

        let text = possible_keys(&registry, "electrons/zzzz");
        assert!(text.contains("Possible keys: "), "text = {text}");
        assert!(text.contains("elec_alpha_num"), "the group is listed: {text}");

        let text = possible_keys(&registry, "electron/elec_alpha_num");
        assert!(text.contains("Possible groups: "), "text = {text}");
        assert!(text.contains("electrons"), "text = {text}");
    }
}
