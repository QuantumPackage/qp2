//! The script tools: `qp_plan_slurm`, `qp_plan_local`, `qp_ingest_result`.
//!
//! They render text or read a returned file. Nothing is submitted, nothing is
//! run, and no credential is ever written: a script is an artifact a human (or
//! a remote machine) executes, and the MCP server stays out of the path
//! (`ai/mcp.md` §8).
//!
//! # Determinism
//!
//! The same inputs produce a byte-identical script: no timestamp, no host
//! name, no pid, no absolute path that the caller did not supply. The header
//! carries the three fingerprints that tie a result back to its origin:
//!
//! * `qp3-commit`, the `HEAD` of the tree (`GitStamp`, `qp-cli`);
//! * `ezfio-sha256`, the input state of the database (every file, sorted,
//!   `work/` and `json/` excluded);
//! * `script-sha256`, the SHA-256 of the body, from the `# body` marker down.
//!
//! [`Script::parse`] reads that header back, so [`ingest`] can check that the
//! document it is given came from the script it is given.

use std::path::{Path, PathBuf};

use qp_cli::GitStamp;
use serde_json::{Value, json};
use sha2::{Digest, Sha256};

use crate::env::Env;
use crate::error::{Error, Result};
use crate::json;

/// The line that starts the hashed part of a script.
pub const BODY_MARKER: &str = "# body";

/// `qp_plan_slurm` inputs.
#[derive(Debug, Clone)]
pub struct PlanParams {
    /// Source EZFIO, canonical.
    pub ezfio: PathBuf,
    /// Program name, checked against `data/executables`.
    pub program: String,
    /// `--cpus-per-task` and the three thread variables.
    pub cpus: u32,
    /// `--mem` in GiB, `None` to let Slurm use the queue default.
    pub mem_gb: Option<u32>,
    /// `--job-name`, default `qp_<program>`.
    pub job_name: String,
    /// `$QP_ROOT`, canonical.
    pub qp_root: PathBuf,
    /// `HEAD` of the tree, `unknown` outside a checkout.
    pub commit: String,
    /// SHA-256 of the input state of `ezfio`.
    pub ezfio_hash: String,
}

impl PlanParams {
    /// Describe one planned run.
    ///
    /// # Errors
    ///
    /// [`Error::BadRequest`] when `cpus` is zero or `program` is not a plain
    /// name, [`Error::ProgramUnknown`] when the table does not know it, plus
    /// the path errors of [`Env::ezfio`].
    pub fn new(env: &Env, ezfio: &Path, program: &str, cpus: u32) -> Result<Self> {
        if cpus == 0 {
            return Err(Error::bad_request("cpus must be at least 1"));
        }
        let database = env.ezfio(ezfio)?;
        let ezfio = database.root().to_path_buf();
        env.program(program)?;
        let commit = GitStamp::resolve(env.root()).sha1;
        let ezfio_hash = fingerprint(&ezfio)?;
        Ok(Self {
            job_name: format!("qp_{program}"),
            ezfio,
            program: program.to_string(),
            cpus,
            mem_gb: None,
            qp_root: env.root().to_path_buf(),
            commit,
            ezfio_hash,
        })
    }

    /// Set `--mem` (GiB) and the matching `QP_MAXMEM` (GiB, ten below).
    #[must_use]
    pub fn with_memory(mut self, gigabytes: u32) -> Self {
        self.mem_gb = Some(gigabytes.max(1));
        self
    }

    /// Set the Slurm job name.
    ///
    /// # Errors
    ///
    /// [`Error::BadRequest`] when the name has a character Slurm or the shell
    /// would not take (`A-Z a-z 0-9 _ - .`).
    pub fn with_job_name(mut self, name: &str) -> Result<Self> {
        let valid = !name.is_empty()
            && name
                .chars()
                .all(|c| c.is_ascii_alphanumeric() || matches!(c, '_' | '-' | '.'));
        if !valid {
            return Err(Error::bad_request(format!(
                "job name {name:?} must be letters, digits, '_', '-' or '.'"
            )));
        }
        self.job_name = name.to_string();
        Ok(self)
    }

    /// `QP_MAXMEM` for this plan: ten GiB below the memory request Slurm
    /// grants, so the Fortran limit fires before the scheduler kills the job.
    fn qp_maxmem(&self) -> Option<u32> {
        self.mem_gb
            .map(|gigabytes| gigabytes.saturating_sub(10).max(1))
    }
}

/// `qp_plan_slurm`: the single-node `sbatch` script.
#[must_use]
pub fn render_slurm(params: &PlanParams) -> String {
    let mut directive = String::new();
    directive.push_str("#!/bin/bash\n");
    directive.push_str("#SBATCH --nodes=1\n");
    directive.push_str("#SBATCH --ntasks=1\n");
    directive.push_str(&format!("#SBATCH --cpus-per-task={}\n", params.cpus));
    directive.push_str(&format!("#SBATCH --job-name={}\n", params.job_name));
    if let Some(gigabytes) = params.mem_gb {
        directive.push_str(&format!("#SBATCH --mem={gigabytes}G\n"));
    }
    // The one mention of the signal: the documented two-minute warning.
    directive.push_str("#SBATCH --signal=B:USR1@120\n");
    render(params, "slurm", &directive, "")
}

/// `qp_plan_local`: the same body without `sbatch`.
#[must_use]
pub fn render_local(params: &PlanParams) -> String {
    render(params, "local", "", LOGIN_NODE_GUARD)
}

/// Assemble header, body and the body's own hash.
fn render(params: &PlanParams, kind: &str, directive: &str, guard: &str) -> String {
    let body = body(params, guard);
    let digest = digest_of_body(&body);
    let mut text = String::new();
    text.push_str(directive);
    text.push_str(&format!(
        "# qp_mcp plan ({kind}) — generated file; re-render it instead of editing.\n"
    ));
    text.push_str(&format!("# qp3-commit: {}\n", params.commit));
    text.push_str(&format!("# ezfio-file: {}\n", params.ezfio.display()));
    text.push_str(&format!("# ezfio-sha256: {}\n", params.ezfio_hash));
    text.push_str(&format!("# program: {}\n", params.program));
    text.push_str(&format!("# cpus: {}\n", params.cpus));
    text.push_str(&format!("# script-sha256: {digest}\n"));
    text.push('\n');
    text.push_str(&body);
    text
}

/// The part of the script the `script-sha256` header covers.
fn body(params: &PlanParams, guard: &str) -> String {
    let mut text = String::new();
    text.push_str(BODY_MARKER);
    text.push('\n');
    text.push_str("# Generated by qp_mcp for ");
    text.push_str(&params.program);
    text.push_str(" on ");
    text.push_str(&params.ezfio.display().to_string());
    text.push_str(".\n");
    text.push_str("# Nothing here needs an MCP client: the header above ties the result\n");
    text.push_str("# back to the tree and the input state that produced it.\n");
    text.push('\n');
    text.push_str("set -euo pipefail\n");
    text.push('\n');
    text.push_str(&format!(
        "QP_ROOT=${{QP_ROOT:-{}}}\n",
        quote(&params.qp_root.display().to_string())
    ));
    text.push_str("export QP_ROOT\n");
    text.push_str("# quantum_package.rc reads optional variables: keep `set -u` away\n");
    text.push_str("# from it (the sourcing trap of the QP shell setup).\n");
    text.push_str("set +u\n");
    text.push_str("source \"${QP_ROOT}/quantum_package.rc\"\n");
    text.push_str("set -u\n");
    text.push('\n');
    if !guard.is_empty() {
        text.push_str(guard);
        text.push('\n');
    }
    text.push_str(&format!(
        "SRC_EZFIO={}\n",
        quote(&params.ezfio.display().to_string())
    ));
    text.push_str("# work/ holds the memory-mapped integrals: keep it on local disk, and\n");
    text.push_str("# give the run a private TMPDIR so two runs never share tmpfile.\n");
    text.push_str("SCRATCH_PARENT=${QP_MCP_SCRATCH:-${SLURM_TMPDIR:-${TMPDIR:-/tmp}}}\n");
    text.push_str("if [ -n \"${QP_MCP_SCRATCH:-}\" ]; then\n");
    text.push_str("  SCRATCH=${QP_MCP_SCRATCH}\n");
    text.push_str("  if [ -e \"${SCRATCH}\" ]; then\n");
    text.push_str("    echo \"qp_mcp: scratch path already exists: ${SCRATCH}\" >&2\n");
    text.push_str("    exit 1\n");
    text.push_str("  fi\n");
    text.push_str("  mkdir -m 700 \"${SCRATCH}\"\n");
    text.push_str("else\n");
    text.push_str("  SCRATCH=$(mktemp -d \"${SCRATCH_PARENT}/qp_mcp.XXXXXX\")\n");
    text.push_str("fi\n");
    text.push_str("TEMP=\n");
    text.push_str("cleanup() {\n");
    text.push_str("  if [ -n \"${TEMP:-}\" ]; then rm -f -- \"${TEMP}\"; fi\n");
    text.push_str("  rm -rf -- \"${SCRATCH}\"\n");
    text.push_str("}\n");
    text.push_str("trap cleanup EXIT HUP INT TERM\n");
    text.push_str("mkdir -m 700 \"${SCRATCH}/tmp\"\n");
    text.push_str("cp -a \"${SRC_EZFIO}\" \"${SCRATCH}/\"\n");
    text.push_str("export EZFIO_FILE=\"${SCRATCH}/$(basename \"${SRC_EZFIO}\")\"\n");
    text.push_str("export TMPDIR=\"${SCRATCH}/tmp\"\n");
    text.push_str("# work/ holds the memory-mapped integrals of the machine that wrote the\n");
    text.push_str("# database, and the io_* flags would make the run read them back: drop the\n");
    text.push_str("# cache instead of trusting a file from another machine.\n");
    text.push_str(
        "if [ -d \"${EZFIO_FILE}/work\" ]; then find \"${EZFIO_FILE}/work\" -mindepth 1 -delete; fi\n",
    );
    text.push('\n');
    text.push_str("# A stop marker survives in the database and would end this run at its\n");
    text.push_str("# first iteration; cancel it before starting.\n");
    text.push_str("qp_stop --cancel \"${EZFIO_FILE}\"\n");
    text.push('\n');
    for variable in [
        "OMP_NUM_THREADS",
        "MKL_NUM_THREADS",
        "QP_NTHREADS_PT2",
        "QP_NTHREADS_DAVIDSON",
    ] {
        text.push_str(&format!("export {variable}={}\n", params.cpus));
    }
    if let Some(maxmem) = params.qp_maxmem() {
        text.push_str(&format!("export QP_MAXMEM={maxmem}\n"));
    }
    text.push('\n');
    text.push_str("# Snapshot old result names before starting the program.\n");
    text.push_str("JSON_DIR=\"${EZFIO_FILE}/json\"\n");
    text.push_str("mkdir -p \"${JSON_DIR}\"\n");
    text.push_str("JSON_BEFORE=\"${SCRATCH}/json-before\"\n");
    text.push_str(": > \"${JSON_BEFORE}\"\n");
    text.push_str("for OLD in \"${JSON_DIR}\"/[0-9][0-9][0-9][0-9][0-9].json; do\n");
    text.push_str("  if [ -e \"${OLD}\" ]; then basename \"${OLD}\" >> \"${JSON_BEFORE}\"; fi\n");
    text.push_str("done\n");
    text.push('\n');
    text.push_str("# qp_run, never the bare binary: it runs qp_edit -c first and installs\n");
    text.push_str("# the stop handler the scheduler signals.\n");
    text.push_str(&format!("qp_run {} \"${{EZFIO_FILE}}\"\n", params.program));
    text.push('\n');
    text.push_str("# Select only a newly appearing name, then validate the complete file.\n");
    text.push_str("RESULT=\n");
    text.push_str("for CANDIDATE in \"${JSON_DIR}\"/[0-9][0-9][0-9][0-9][0-9].json; do\n");
    text.push_str("  if [ -e \"${CANDIDATE}\" ]; then\n");
    text.push_str("    NAME=$(basename \"${CANDIDATE}\")\n");
    text.push_str("    if ! grep -Fxq \"${NAME}\" \"${JSON_BEFORE}\"; then RESULT=${CANDIDATE}; fi\n");
    text.push_str("  fi\n");
    text.push_str("done\n");
    text.push_str("if [ -z \"${RESULT}\" ]; then\n");
    text.push_str("  echo \"qp_mcp: the run wrote no new result document\" >&2\n");
    text.push_str("  exit 1\n");
    text.push_str("fi\n");
    text.push_str("python3 \"${QP_ROOT}/scripts/utility/qp_json.py\" --check \"${RESULT}\"\n");
    text.push_str("echo \"qp_mcp: result ${RESULT}\"\n");
    text.push('\n');
    text.push_str("# Publish without replacing an existing record; ln is the atomic claim.\n");
    text.push_str("DEST_DIR=\"${SRC_EZFIO}/json\"\n");
    text.push_str("mkdir -p \"${DEST_DIR}\"\n");
    text.push_str("N=1\n");
    text.push_str("while true; do\n");
    text.push_str("  DEST=$(printf '%s/%05d.json' \"${DEST_DIR}\" \"${N}\")\n");
    text.push_str("  if [ -e \"${DEST}\" ]; then N=$((N + 1)); continue; fi\n");
    text.push_str("  TEMP=$(mktemp \"${DEST_DIR}/.qp_mcp_result.XXXXXX\")\n");
    text.push_str("  cp \"${RESULT}\" \"${TEMP}\"\n");
    text.push_str("  if ln \"${TEMP}\" \"${DEST}\" 2>/dev/null; then\n");
    text.push_str("    rm -f -- \"${TEMP}\"\n");
    text.push_str("    TEMP=\n");
    text.push_str("    echo \"qp_mcp: copied the record to ${DEST}\"\n");
    text.push_str("    break\n");
    text.push_str("  fi\n");
    text.push_str("  rm -f -- \"${TEMP}\"\n");
    text.push_str("  TEMP=\n");
    text.push_str("  if [ ! -e \"${DEST}\" ]; then\n");
    text.push_str("    echo \"qp_mcp: cannot publish ${DEST}\" >&2\n");
    text.push_str("    exit 1\n");
    text.push_str("  fi\n");
    text.push_str("  N=$((N + 1))\n");
    text.push_str("done\n");
    text
}

/// The login-node guard of the local script (`ai/mcp.md` §8, decision D8).
const LOGIN_NODE_GUARD: &str = "\
# A local run on a Slurm login node competes with every job of the cluster.
if [ -z \"${SLURM_JOB_ID:-}\" ] && command -v squeue >/dev/null 2>&1 \\
   && [ \"${QP_MCP_ALLOW_LOGIN:-0}\" != 1 ]; then
  echo \"qp_mcp: squeue is present and SLURM_JOB_ID is unset: this looks like a\" >&2
  echo \"qp_mcp: login node. Submit the Slurm plan, or set QP_MCP_ALLOW_LOGIN=1.\" >&2
  exit 1
fi
";

/// The hashed part of a script: the body, `# body` marker included.
fn digest_of_body(body: &str) -> String {
    hex(Sha256::digest(body.as_bytes()).as_slice())
}

/// SHA-256 of a rendered script's body.
///
/// `text` is the whole script; the body starts at [`BODY_MARKER`].
#[must_use]
pub fn body_digest(text: &str) -> Option<String> {
    let start = text.find(&format!("{BODY_MARKER}\n"))?;
    Some(digest_of_body(&text[start..]))
}

/// Header fields of a rendered script.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Script {
    /// `qp3-commit` line.
    pub commit: String,
    /// `ezfio-file` line.
    pub ezfio_file: String,
    /// `ezfio-sha256` line.
    pub ezfio_hash: String,
    /// `program` line.
    pub program: String,
    /// `script-sha256` line.
    pub recorded_hash: String,
    /// SHA-256 of the body, recomputed from the file.
    pub computed_hash: String,
}

impl Script {
    /// Read the header of a rendered script.
    ///
    /// # Errors
    ///
    /// [`Error::BadRequest`] when a header line is missing or the body marker
    /// is absent: the file was not produced by this server.
    pub fn parse(text: &str) -> Result<Self> {
        let field = |name: &str| -> Result<String> {
            let prefix = format!("# {name}: ");
            text.lines()
                .find_map(|line| line.strip_prefix(&prefix))
                .map(|value| value.trim().to_string())
                .ok_or_else(|| {
                    Error::bad_request(format!("not a qp_mcp script: no `{prefix}…` line"))
                })
        };
        let computed_hash = body_digest(text).ok_or_else(|| {
            Error::bad_request(format!("not a qp_mcp script: no `{BODY_MARKER}` line"))
        })?;
        Ok(Self {
            commit: field("qp3-commit")?,
            ezfio_file: field("ezfio-file")?,
            ezfio_hash: field("ezfio-sha256")?,
            program: field("program")?,
            recorded_hash: field("script-sha256")?,
            computed_hash,
        })
    }
}

/// `qp_ingest_result`: validate a returned document, tie it to its script.
///
/// The document must declare `"qp3/1"`; any other schema is refused
/// (`ai/mcp.md` §8). With `script`, the script's header is read, its body
/// hash is recomputed and a mismatch is an error.
///
/// # Errors
///
/// [`Error::UnsupportedSchema`], [`Error::ScriptHash`], plus the path and JSON
/// errors of [`crate::json::ingest`].
pub fn ingest(env: &Env, document: &Path, script: Option<&Path>) -> Result<Value> {
    let document = env.resolve(document, "result document")?;
    let (_, value) = json::ingest(&document)?;
    let mut receipt = json!({
        "accepted": true,
        "document": document.display().to_string(),
        "schema": json::SCHEMA,
        "program": value.get("run").and_then(|run| run.get("kind")).cloned(),
        "ezfio_file": value
            .get("provenance")
            .and_then(|provenance| provenance.get("ezfio_file"))
            .cloned(),
        "started": value
            .get("provenance")
            .and_then(|provenance| provenance.get("started"))
            .cloned(),
        "units": value.get("units").cloned(),
        "script": Value::Null,
    });
    if let Some(script) = script {
        let path = env.resolve(script, "script")?;
        let text = std::fs::read_to_string(&path).map_err(|source| Error::io(&path, source))?;
        let header = Script::parse(&text)?;
        if header.recorded_hash != header.computed_hash {
            return Err(Error::ScriptHash {
                recorded: header.recorded_hash,
                computed: header.computed_hash,
            });
        }
        receipt["script"] = json!({
            "path": path.display().to_string(),
            "qp3_commit": header.commit,
            "ezfio_file": header.ezfio_file,
            "ezfio_sha256": header.ezfio_hash,
            "program": header.program,
            "sha256": header.computed_hash,
            "matched": true,
        });
    }
    Ok(receipt)
}

/// SHA-256 of the input state of an EZFIO database.
///
/// Every regular file under `ezfio`, sorted by relative path, hashed as
/// `path\0bytes\0`. `work/` (scratch: stop markers, memory-mapped integrals)
/// and `json/` (results, not inputs) are excluded, so the digest answers
/// "which inputs will this script read" and not "what did the last run
/// leave".
///
/// # Errors
///
/// [`Error::Io`] when the tree cannot be walked or a file cannot be read.
pub fn fingerprint(ezfio: &Path) -> Result<String> {
    let mut files = Vec::new();
    collect(ezfio, ezfio, &mut files)?;
    files.sort();
    let mut hasher = Sha256::new();
    for relative in files {
        let path = ezfio.join(&relative);
        let bytes = std::fs::read(&path).map_err(|source| Error::io(&path, source))?;
        hasher.update(relative.as_bytes());
        hasher.update([0u8]);
        hasher.update(&bytes);
        hasher.update([0u8]);
    }
    Ok(hex(hasher.finalize().as_slice()))
}

/// Recursively collect the relative paths of the files of `directory`.
fn collect(base: &Path, directory: &Path, files: &mut Vec<String>) -> Result<()> {
    let metadata = std::fs::symlink_metadata(directory)
        .map_err(|source| Error::io(directory, source))?;
    if metadata.file_type().is_symlink() {
        return Err(Error::bad_request(format!(
            "refusing to fingerprint symbolic link {}",
            directory.display()
        )));
    }
    let entries = std::fs::read_dir(directory).map_err(|source| Error::io(directory, source))?;
    for entry in entries {
        let entry = entry.map_err(|source| Error::io(directory, source))?;
        let path = entry.path();
        let file_type = entry
            .file_type()
            .map_err(|source| Error::io(&path, source))?;
        if file_type.is_symlink() {
            return Err(Error::bad_request(format!(
                "refusing to fingerprint symbolic link {}",
                path.display()
            )));
        }
        let Ok(name) = entry.file_name().into_string() else {
            continue;
        };
        if file_type.is_dir() {
            let at_top = directory == base;
            if at_top && (name == "work" || name == "json") {
                continue;
            }
            collect(base, &path, files)?;
            continue;
        }
        if !file_type.is_file() {
            continue;
        }
        let relative = path
            .strip_prefix(base)
            .map_err(|_| Error::io(&path, std::io::Error::other("outside the database")))?;
        files.push(relative.to_string_lossy().replace('\\', "/"));
    }
    Ok(())
}

/// Single-quote a string for `bash`, escaping embedded quotes.
fn quote(text: &str) -> String {
    let mut quoted = String::with_capacity(text.len() + 2);
    quoted.push('\'');
    for character in text.chars() {
        if character == '\'' {
            quoted.push_str("'\\''");
        } else {
            quoted.push(character);
        }
    }
    quoted.push('\'');
    quoted
}

/// Lowercase hex of a digest.
fn hex(bytes: &[u8]) -> String {
    let mut text = String::with_capacity(bytes.len() * 2);
    for byte in bytes {
        text.push_str(&format!("{byte:02x}"));
    }
    text
}

/// Run `command` — used by the tests to check that a rendered script is valid
/// `bash`, and by nothing else.
#[cfg(test)]
fn bash_syntax_ok(text: &str) -> bool {
    use std::io::Write as _;
    use std::process::Command;

    let mut file = tempfile::Builder::new()
        .suffix(".sh")
        .tempfile()
        .expect("tempfile");
    file.write_all(text.as_bytes()).expect("write");
    let status = Command::new("bash")
        .arg("-n")
        .arg(file.path())
        .status()
        .expect("bash");
    status.success()
}

#[cfg(test)]
mod tests {
    use super::*;

    /// An EZFIO directory with a `.version` and two groups.
    fn database() -> tempfile::TempDir {
        let dir = tempfile::tempdir().expect("tempdir");
        let ezfio = dir.path().join("h2.ezfio");
        for group in ["nuclei", "electrons"] {
            std::fs::create_dir_all(ezfio.join(group)).expect("mkdir");
            std::fs::write(ezfio.join(group).join(".version"), "2.0.8\n").expect("version");
        }
        std::fs::write(ezfio.join(".version"), "2.0.8\n").expect("version");
        std::fs::write(ezfio.join("nuclei/nucl_num"), "            2\n").expect("key");
        std::fs::write(ezfio.join("electrons/elec_alpha_num"), "            1\n").expect("key");
        dir
    }

    /// A tree whose `data/executables` declares `fci`.
    fn tree(ezfio: &Path) -> (tempfile::TempDir, Env) {
        let dir = tempfile::tempdir().expect("tempdir");
        let root = dir.path().join("qp3");
        std::fs::create_dir_all(root.join("data")).expect("data");
        std::fs::write(
            root.join("data").join("executables"),
            "fci $QP_ROOT/src/fci/fci\n",
        )
        .expect("write");
        let _ = ezfio;
        let env = Env::new(&root).expect("env");
        (dir, env)
    }

    fn params(env: &Env, ezfio: &Path) -> PlanParams {
        PlanParams::new(env, ezfio, "fci", 32)
            .expect("params")
            .with_memory(120)
            .with_job_name("qp_fci")
            .expect("name")
    }

    /// The Slurm script is the documented template plus the four traps, and
    /// it is valid bash.
    #[test]
    fn slurm_script_contains_the_documented_template() {
        let dir = database();
        let ezfio = dir.path().join("h2.ezfio");
        let (_root, env) = tree(&ezfio);
        let text = render_slurm(&params(&env, &ezfio));
        for needle in [
            "#SBATCH --nodes=1\n",
            "#SBATCH --ntasks=1\n",
            "#SBATCH --cpus-per-task=32\n",
            "#SBATCH --mem=120G\n",
            "#SBATCH --signal=B:USR1@120\n",
            "qp_stop --cancel \"${EZFIO_FILE}\"\n",
            "qp_run fci \"${EZFIO_FILE}\"\n",
            "export EZFIO_FILE=",
            "export TMPDIR=",
            "export OMP_NUM_THREADS=32\n",
            "export QP_NTHREADS_PT2=32\n",
            "export QP_NTHREADS_DAVIDSON=32\n",
            "export QP_MAXMEM=110\n",
            "source \"${QP_ROOT}/quantum_package.rc\"\n",
            "exit 1\n",
        ] {
            assert!(text.contains(needle), "missing {needle:?} in\n{text}");
        }
        assert_eq!(text.matches("USR1@120").count(), 1);
        assert!(bash_syntax_ok(&text), "not valid bash:\n{text}");
    }

    #[test]
    fn generated_script_snapshots_and_publishes_atomically() {
        let dir = database();
        let ezfio = dir.path().join("h2.ezfio");
        let (_root, env) = tree(&ezfio);
        let text = render_local(&params(&env, &ezfio));
        let snapshot = text.find("JSON_BEFORE").expect("snapshot");
        let run = text.find("qp_run fci").expect("run");
        assert!(snapshot < run, "old names must be captured before qp_run");
        for needle in [
            "mktemp -d",
            "trap cleanup",
            "qp_json.py\" --check",
            "ln \"${TEMP}\" \"${DEST}\"",
        ] {
            assert!(text.contains(needle), "missing {needle:?} in\n{text}");
        }
        assert!(bash_syntax_ok(&text), "not valid bash:\n{text}");
    }

    /// Same inputs, same bytes; a changed input changes them.
    #[test]
    fn rendering_is_deterministic() {
        let dir = database();
        let ezfio = dir.path().join("h2.ezfio");
        let (_root, env) = tree(&ezfio);
        let first = render_slurm(&params(&env, &ezfio));
        let second = render_slurm(&params(&env, &ezfio));
        assert_eq!(first, second);
        assert_eq!(
            render_local(&params(&env, &ezfio)),
            render_local(&params(&env, &ezfio))
        );

        let local = render_local(&params(&env, &ezfio));
        assert!(!local.contains("#SBATCH"), "no sbatch in a local plan");
        assert!(local.contains("squeue"), "the login-node guard is there");
        assert!(bash_syntax_ok(&local), "not valid bash:\n{local}");
        assert_ne!(first, local);
    }

    /// The header hash covers the body: it verifies, and an edited body does
    /// not.
    #[test]
    fn the_header_hash_covers_the_body() {
        let dir = database();
        let ezfio = dir.path().join("h2.ezfio");
        let (_root, env) = tree(&ezfio);
        let text = render_slurm(&params(&env, &ezfio));
        let header = Script::parse(&text).expect("header");
        assert_eq!(header.recorded_hash, header.computed_hash);
        assert_eq!(header.program, "fci");
        assert_eq!(header.commit, GitStamp::resolve(env.root()).sha1);

        let edited = text.replace("qp_run fci", "qp_run cisd");
        let header = Script::parse(&edited).expect("header");
        assert_ne!(header.recorded_hash, header.computed_hash);
    }

    /// The fingerprint covers the inputs and ignores `work/` and `json/`.
    #[test]
    fn fingerprint_ignores_scratch_and_results() {
        let dir = database();
        let ezfio = dir.path().join("h2.ezfio");
        let before = fingerprint(&ezfio).expect("hash");
        std::fs::create_dir_all(ezfio.join("work")).expect("mkdir");
        std::fs::write(ezfio.join("work/qpkill"), "").expect("marker");
        std::fs::create_dir_all(ezfio.join("json")).expect("mkdir");
        std::fs::write(ezfio.join("json/00001.json"), "{}").expect("document");
        assert_eq!(before, fingerprint(&ezfio).expect("hash"));

        std::fs::write(ezfio.join("nuclei/nucl_num"), "            3\n").expect("key");
        assert_ne!(before, fingerprint(&ezfio).expect("hash"));
    }

    #[cfg(unix)]
    #[test]
    fn fingerprint_rejects_symbolic_links() {
        use std::os::unix::fs::symlink;

        let dir = database();
        let ezfio = dir.path().join("h2.ezfio");
        let outside = tempfile::tempdir().expect("outside");
        std::fs::write(outside.path().join("input"), "outside").expect("outside file");
        let link = ezfio.join("external-link");
        symlink(outside.path(), &link).expect("directory link");
        assert!(fingerprint(&ezfio).is_err());
        std::fs::remove_file(&link).expect("remove link");
        assert!(fingerprint(&ezfio).is_ok());

        let root_link = dir.path().join("root-link");
        symlink(&ezfio, &root_link).expect("root link");
        assert!(fingerprint(&root_link).is_err());
    }

    /// A document of another schema is refused, and a valid one with its
    /// script reports the tie-back.
    #[test]
    fn ingest_checks_schema_and_script() {
        let dir = database();
        let ezfio = dir.path().join("h2.ezfio");
        let (_root, env) = tree(&ezfio);

        let bad = dir.path().join("bad.json");
        std::fs::write(&bad, r#"{"schema":"qp2/0"}"#).expect("write");
        let error = ingest(&env, &bad, None).expect_err("schema");
        assert_eq!(error.code(), "unsupported_schema");

        let good = dir.path().join("00007.json");
        std::fs::write(
            &good,
            r#"{"schema":"qp3/1","run":{"kind":"fci"},"provenance":{"ezfio_file":"/x","started":"2026-12-11T10:00:00Z"},"units":{"energy":"hartree"}}"#,
        )
        .expect("write");

        let script = dir.path().join("a.slurm");
        std::fs::write(&script, render_slurm(&params(&env, &ezfio))).expect("write");

        let receipt = ingest(&env, &good, Some(&script)).expect("ingest");
        assert_eq!(receipt["accepted"], true);
        assert_eq!(receipt["program"], "fci");
        assert_eq!(receipt["units"]["energy"], "hartree");
        assert_eq!(receipt["script"]["matched"], true);
        assert_eq!(
            receipt["script"]["ezfio_sha256"],
            fingerprint(&ezfio).expect("hash")
        );

        let receipt = ingest(&env, &good, None).expect("ingest");
        assert_eq!(receipt["script"], Value::Null);

        let tampered = dir.path().join("b.slurm");
        let text = std::fs::read_to_string(&script)
            .expect("read")
            .replace("qp_run fci", "qp_run cisd");
        std::fs::write(&tampered, text).expect("write");
        let error = ingest(&env, &good, Some(&tampered)).expect_err("hash");
        assert_eq!(error.code(), "script_hash_mismatch");
    }

    /// A path with a quote survives the round trip through the shell.
    #[test]
    fn quoting() {
        assert_eq!(quote("a b"), "'a b'");
        assert_eq!(quote("it's"), "'it'\\''s'");
        let dir = database();
        let ezfio = dir.path().join("h2.ezfio");
        let (_root, env) = tree(&ezfio);
        let mut params = params(&env, &ezfio);
        params.ezfio = PathBuf::from("/tmp/a b/it's.ezfio");
        assert!(bash_syntax_ok(&render_local(&params)));
    }

    /// A zero thread count and a job name with a space are caller errors.
    #[test]
    fn parameter_checks() {
        let dir = database();
        let ezfio = dir.path().join("h2.ezfio");
        let (_root, env) = tree(&ezfio);
        assert_eq!(
            PlanParams::new(&env, &ezfio, "fci", 0)
                .expect_err("cpus")
                .code(),
            "bad_request"
        );
        assert_eq!(
            PlanParams::new(&env, &ezfio, "fci", 1)
                .expect("params")
                .with_job_name("a b")
                .expect_err("name")
                .code(),
            "bad_request"
        );
        assert_eq!(
            PlanParams::new(&env, &ezfio, "nope", 1)
                .expect_err("program")
                .code(),
            "program_unknown"
        );
    }
}
