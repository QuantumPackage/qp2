//! The tree the server serves: `$QP_ROOT`, the program table, the optional
//! confinement directory, and the optional audit log.
//!
//! Root resolution and program lookup are `qp-cli`'s, not this crate's
//! (`rust/CONTRACTS.md` §2.1): [`qp_cli::root`] reads `$QP_ROOT` and falls
//! back to the executable's ancestors, [`qp_cli::Programs`] parses
//! `data/executables`. This module adds the two policies the server needs:
//!
//! * **Confinement.** `--root DIR` makes [`Env::resolve`] refuse a path that
//!   `realpath` puts outside `DIR`. Without the flag the server accepts the
//!   paths it is given — a local harness and the acceptance commands point at
//!   an EZFIO copy in a temporary directory, and a sandbox that breaks the
//!   documented workflow protects nobody.
//! * **Naming.** A path that does not exist is reported as the thing the
//!   caller asked for (`the EZFIO directory does not exist: …`), not as a raw
//!   `ENOENT`.

use std::fs;
use std::io;
use std::path::{Path, PathBuf};

use qp_cli::Programs;
use qp_ezfio::EzFio;

use crate::audit::AuditLog;
use crate::error::{Error, Result};

/// The QP3 tree and the policies the caller granted.
#[derive(Debug)]
pub struct Env {
    /// `$QP_ROOT`, after `realpath`.
    root: PathBuf,
    /// `--root`: every path argument must resolve inside this directory.
    jail: Option<PathBuf>,
    /// `data/executables`, `$QP_ROOT` substituted.
    programs: Programs,
    /// `--audit`: one JSON line per mutating call.
    audit: Option<AuditLog>,
}

impl Env {
    /// Serve the tree at `root`.
    ///
    /// # Errors
    ///
    /// [`Error::Io`] when `root` cannot be resolved or `data/executables`
    /// cannot be read.
    pub fn new(root: impl Into<PathBuf>) -> Result<Self> {
        let root = root.into();
        let root = fs::canonicalize(&root).map_err(|source| Error::io(&root, source))?;
        let programs = Programs::load(&root).map_err(|error| match error {
            qp_cli::Error::Executables { path, source } => Error::Executables { path, source },
            other => Error::Cli(other),
        })?;
        Ok(Self {
            root,
            jail: None,
            programs,
            audit: None,
        })
    }

    /// Serve the tree `$QP_ROOT` names, or the one the running executable
    /// belongs to.
    ///
    /// # Errors
    ///
    /// [`Error::Root`] when neither source resolves, plus everything
    /// [`Env::new`] returns.
    pub fn discover() -> Result<Self> {
        Self::new(qp_cli::root()?)
    }

    /// Confine every path argument to `dir` (`--root`).
    ///
    /// # Errors
    ///
    /// [`Error::Io`] when `dir` does not exist or cannot be resolved.
    pub fn with_jail(mut self, dir: impl Into<PathBuf>) -> Result<Self> {
        let dir = dir.into();
        let dir = fs::canonicalize(&dir).map_err(|source| Error::io(&dir, source))?;
        self.jail = Some(dir);
        Ok(self)
    }

    /// Append mutating calls to `path` (`--audit`).
    #[must_use]
    pub fn with_audit(mut self, path: impl Into<PathBuf>) -> Self {
        self.audit = Some(AuditLog::new(path.into()));
        self
    }

    /// `$QP_ROOT`, after `realpath`.
    #[must_use]
    pub fn root(&self) -> &Path {
        &self.root
    }

    /// The program table of the tree.
    #[must_use]
    pub fn programs(&self) -> &Programs {
        &self.programs
    }

    /// The `--root` directory, when the caller confined the server.
    #[must_use]
    pub fn jail(&self) -> Option<&Path> {
        self.jail.as_deref()
    }

    /// The audit log, when the caller asked for one.
    #[must_use]
    pub fn audit(&self) -> Option<&AuditLog> {
        self.audit.as_ref()
    }

    /// Resolve an existing path and enforce the confinement policy.
    ///
    /// The path is canonicalized, so the answer is the target of any symlink
    /// and a path that only reaches outside `--root` through a link is
    /// refused.
    ///
    /// # Errors
    ///
    /// [`Error::Missing`] when it does not exist, [`Error::OutsideRoot`] when
    /// it resolves outside `--root`, [`Error::Io`] for any other failure.
    pub fn resolve(&self, path: impl AsRef<Path>, what: &'static str) -> Result<PathBuf> {
        let path = path.as_ref();
        let canonical = match fs::canonicalize(path) {
            Ok(canonical) => canonical,
            Err(source) if source.kind() == io::ErrorKind::NotFound => {
                return Err(Error::Missing {
                    what,
                    path: path.to_path_buf(),
                });
            }
            Err(source) => return Err(Error::io(path, source)),
        };
        self.confine(&canonical)?;
        Ok(canonical)
    }

    /// Resolve and open the EZFIO database at `path`.
    ///
    /// # Errors
    ///
    /// [`Error::EzfioMissing`] when the directory does not exist (the text is
    /// `qp_run`'s), [`Error::NotEzfio`] when it has no `.version`,
    /// [`Error::OutsideRoot`], [`Error::Io`].
    pub fn ezfio(&self, path: impl AsRef<Path>) -> Result<EzFio> {
        let path = path.as_ref();
        let canonical = match fs::canonicalize(path) {
            Ok(canonical) => canonical,
            Err(source) if source.kind() == io::ErrorKind::NotFound => {
                return Err(Error::EzfioMissing {
                    path: path.to_path_buf(),
                });
            }
            Err(source) => return Err(Error::io(path, source)),
        };
        self.confine(&canonical)?;
        match EzFio::open(&canonical) {
            Ok(ezfio) => Ok(ezfio),
            Err(qp_ezfio::Error::NotEzFio { .. }) => Err(Error::NotEzfio { path: canonical }),
            Err(error) => Err(Error::EzFio(error)),
        }
    }

    /// The binary of `program`, from `data/executables`.
    ///
    /// # Errors
    ///
    /// [`Error::ProgramUnknown`] with the reference's `Possible choices:`
    /// list: close matches of the name when there are any, every visible
    /// program otherwise.
    pub fn program(&self, program: &str) -> Result<String> {
        self.programs
            .find(program)
            .map(str::to_string)
            .ok_or_else(|| Error::ProgramUnknown {
                program: program.to_string(),
                choices: self.choices(program),
            })
    }

    /// The path of one of the tree's own tools (`qp_edit`,
    /// `qp_set_mo_class`, `qp_create_ezfio`).
    ///
    /// They are build products of the Rust tool layer, not entries of
    /// `data/executables` (that table is the Fortran programs), so they are
    /// resolved by path and never through `PATH`: a `PATH` search would let
    /// the environment choose the binary the server runs, which is the hole
    /// `ai/mcp.md` D6 closes. The installed `bin/` directory is the only
    /// implicit location: a writable Cargo build tree is never preferred.
    ///
    /// # Errors
    ///
    /// [`Error::ToolMissing`] listing the probed path.
    pub fn tool(&self, tool: &'static str) -> Result<PathBuf> {
        let path = self.root.join("bin").join(tool);
        if path.is_file() {
            return Ok(path);
        }
        Err(Error::ToolMissing {
            tool,
            tried: vec![path],
        })
    }

    /// The suggestions printed after `program not found`.
    fn choices(&self, program: &str) -> Vec<String> {
        let visible: Vec<String> = self.programs.visible().map(str::to_string).collect();
        let close = close_matches(program, &visible);
        if close.is_empty() { visible } else { close }
    }

    /// Enforce `--root` on a canonical path.
    fn confine(&self, canonical: &Path) -> Result<()> {
        match &self.jail {
            Some(jail) if !canonical.starts_with(jail) => Err(Error::OutsideRoot {
                path: canonical.to_path_buf(),
                root: jail.clone(),
            }),
            _ => Ok(()),
        }
    }
}

/// Names of `candidates` close to `target`, sorted by distance then name.
///
/// "Close" is a case-insensitive equality, a common prefix of at least two
/// characters, or an edit distance of at most two. The list is what
/// `qp_run`'s `Possible choices:` becomes when the caller got a name almost
/// right; it is derived from the table, never hard-coded.
#[must_use]
pub fn close_matches(target: &str, candidates: &[String]) -> Vec<String> {
    let target = target.trim();
    if target.is_empty() {
        return Vec::new();
    }
    let lower = target.to_lowercase();
    let mut scored: Vec<(usize, String)> = candidates
        .iter()
        .filter_map(|candidate| {
            let name = candidate.to_lowercase();
            let distance = edit_distance(&lower, &name);
            let prefix = name.len() >= 2
                && lower.len() >= 2
                && (name.starts_with(&lower) || lower.starts_with(&name));
            if distance <= 2 || prefix {
                Some((distance, candidate.clone()))
            } else {
                None
            }
        })
        .collect();
    scored.sort_by(|a, b| a.0.cmp(&b.0).then_with(|| a.1.cmp(&b.1)));
    scored.into_iter().map(|(_, name)| name).collect()
}

/// Levenshtein distance over `char`s, two-row dynamic programming.
fn edit_distance(a: &str, b: &str) -> usize {
    let a: Vec<char> = a.chars().collect();
    let b: Vec<char> = b.chars().collect();
    if a.is_empty() {
        return b.len();
    }
    let mut previous: Vec<usize> = (0..=b.len()).collect();
    let mut current = vec![0usize; b.len() + 1];
    for (i, left) in a.iter().enumerate() {
        current[0] = i + 1;
        for (j, right) in b.iter().enumerate() {
            let substitution = previous[j] + usize::from(left != right);
            current[j + 1] = substitution.min(previous[j + 1] + 1).min(current[j] + 1);
        }
        std::mem::swap(&mut previous, &mut current);
    }
    previous[b.len()]
}

#[cfg(test)]
mod tests {
    use super::*;

    /// A tree with `data/executables` and nothing else.
    fn fake_tree() -> (tempfile::TempDir, PathBuf) {
        let dir = tempfile::tempdir().expect("tempdir");
        let root = dir.path().join("qp3");
        fs::create_dir_all(root.join("data")).expect("data");
        fs::write(
            root.join("data").join("executables"),
            "scf $QP_ROOT/src/hartree_fock/scf\nks_scf $QP_ROOT/src/kohn_sham/ks_scf\n\
             fci $QP_ROOT/src/fci/fci\ndebug_x $QP_ROOT/src/x/debug_x\n",
        )
        .expect("write");
        (dir, root)
    }

    /// The program table is loaded and an unknown name lists close matches.
    #[test]
    fn unknown_program_lists_close_matches() {
        let (_dir, root) = fake_tree();
        let env = Env::new(&root).expect("env");
        let root = fs::canonicalize(&root).expect("canonical root");
        assert_eq!(
            env.program("scf").expect("known"),
            root.join("src/hartree_fock/scf").display().to_string()
        );
        let error = env.program("scff").expect_err("typo");
        assert_eq!(error.code(), "program_unknown");
        let text = error.to_string();
        assert!(text.contains("Possible choices: "), "text = {text}");
        assert!(text.contains("scf"), "text = {text}");
        assert!(!text.contains("fci,"), "the list is filtered: {text}");
    }

    /// A name with no close match falls back to the visible list, without the
    /// `debug_` and `test_` names (`qp_run.ml:10-14`).
    #[test]
    fn far_away_name_lists_every_visible_program() {
        let (_dir, root) = fake_tree();
        let env = Env::new(&root).expect("env");
        let error = env.program("zzzzzzzz").expect_err("unknown");
        let text = error.to_string();
        for name in ["fci", "ks_scf", "scf"] {
            assert!(text.contains(name), "text = {text}");
        }
        assert!(
            !text.contains("debug_x"),
            "hidden names stay hidden: {text}"
        );
    }

    /// `--root` confines path arguments, after `realpath`.
    #[test]
    fn jail_refuses_an_escaping_path() {
        let (_dir, root) = fake_tree();
        let env = Env::new(&root)
            .expect("env")
            .with_jail(root.join("data"))
            .expect("jail");
        let inside = env.resolve(root.join("data"), "file").expect("inside");
        assert_eq!(inside, fs::canonicalize(root.join("data")).expect("canon"));
        let error = env.resolve(&root, "file").expect_err("outside");
        assert_eq!(error.code(), "path_outside_root");
    }

    /// Without `--root` an absolute path outside the tree is accepted, and a
    /// missing one is named as what the caller asked for.
    #[test]
    fn unconfined_accepts_outside_paths() {
        let (dir, root) = fake_tree();
        let env = Env::new(&root).expect("env");
        let outside = dir.path().join("elsewhere");
        fs::create_dir(&outside).expect("mkdir");
        assert_eq!(
            env.resolve(&outside, "directory").expect("ok"),
            fs::canonicalize(&outside).expect("canonical")
        );
        let error = env
            .resolve(dir.path().join("nope"), "directory")
            .expect_err("missing");
        assert_eq!(error.code(), "missing_path");

        let error = env
            .ezfio(dir.path().join("nope.ezfio"))
            .expect_err("missing");
        assert_eq!(error.code(), "ezfio_missing");
        let error = env.ezfio(&outside).expect_err("not ezfio");
        assert_eq!(error.code(), "ezfio_invalid");
    }

    #[test]
    fn tools_come_only_from_the_installed_bin_directory() {
        let (_dir, root) = fake_tree();
        let env = Env::new(&root).expect("env");
        let installed = env.root().join("bin/qp_edit");
        let cargo = env
            .root()
            .join("rust/target/release/qp_edit");
        fs::create_dir_all(installed.parent().expect("parent")).expect("bin");
        fs::create_dir_all(cargo.parent().expect("parent")).expect("cargo");
        fs::write(&installed, "installed").expect("installed stub");
        fs::write(&cargo, "cargo").expect("cargo stub");
        assert_eq!(env.tool("qp_edit").expect("installed"), installed);
        fs::remove_file(&installed).expect("remove installed stub");
        let error = env.tool("qp_edit").expect_err("target is not a tool");
        assert_eq!(error.code(), "tool_missing");
    }

    /// Suggestion ranking: equal-cost candidates come out sorted by name.
    #[test]
    fn close_matches_are_ranked() {
        let names: Vec<String> = ["scf", "ks_scf", "rs_ks_scf", "fci"]
            .iter()
            .map(|s| (*s).to_string())
            .collect();
        assert_eq!(close_matches("scff", &names), vec!["scf".to_string()]);
        assert_eq!(
            close_matches("ks_sc", &names),
            vec!["ks_scf".to_string()],
            "a three-edit name is not a suggestion"
        );
        let family: Vec<String> = ["scfa", "scfc", "scf", "fci"]
            .iter()
            .map(|s| (*s).to_string())
            .collect();
        assert_eq!(
            close_matches("scfb", &family),
            vec!["scf".to_string(), "scfa".to_string(), "scfc".to_string()],
            "equal distances fall back to the name order"
        );
        assert_eq!(close_matches("", &names), Vec::<String>::new());
    }

    /// Edit distance, on the cases a typo actually produces.
    #[test]
    fn distances() {
        assert_eq!(edit_distance("scf", "scf"), 0);
        assert_eq!(edit_distance("scf", "scff"), 1);
        assert_eq!(edit_distance("fci", "scf"), 2);
        assert_eq!(edit_distance("", "abc"), 3);
    }
}
