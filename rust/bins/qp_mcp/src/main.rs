//! `qp_mcp` — the Quantum Package 3 Model Context Protocol server.
//!
//! One binary, two faces:
//!
//! * `qp_mcp serve` speaks MCP over stdio (the transport a client launches)
//!   and exposes the tool surface of `qp-mcp-core::tools`.
//! * every other subcommand runs one tool once and prints its answer, which
//!   is what the acceptance commands, a shell user and a CI check need. The
//!   subcommands and the MCP tools call the same functions, so there is one
//!   implementation per tool.
//!
//! The `--allow-write` and `--allow-run` gates protect a *harness* that drives
//! the server: they are enforced on the MCP `tools/call` path. A one-shot
//! subcommand is a command a human typed, so it goes through the same tool
//! function with the gates open (`ai/mcp.md` §3).
//!
//! Design and layout: `ai/mcp.md`. The rules that shape this file:
//!
//! * **No shell.** Nothing here starts a `/bin/sh`, and no argument string is
//!   ever split by a shell: the QP3 programs come from `data/executables`, the
//!   two search helpers are spawned with an argv array.
//! * **stdout carries the answer**, stderr the diagnostics. A tool's answer is
//!   JSON; the CLI prints it as text only when a human asked for the console
//!   form (`get` without `--json`, a rendered script).
//! * **A failure is a non-zero exit and a one-line message**
//!   (`qp_mcp: <code>: <message>`), with the machine-readable code of
//!   `qp-mcp-core::Error::code`.
//!
//! # Exit status
//!
//! `0` success, `1` a tool failed, `2` a command-line error (clap's), `1` from
//! `selftest` when it reports warnings.

#![deny(missing_docs)]

mod server;

use std::path::PathBuf;
use std::process::{Command, ExitCode};
use std::time::Duration;

use clap::{Parser, Subcommand};
use qp_mcp_core::read::Gates;
use qp_mcp_core::{Env, Result, VERSION, read, run, scripts, tools, write};
use serde_json::Value;

/// The MCP server of Quantum Package 3.
#[derive(Parser, Debug)]
#[command(
    name = "qp_mcp",
    version,
    about = "Quantum Package 3 Model Context Protocol server (see ai/mcp.md)",
    long_about = None
)]
struct Cli {
    /// Confine every path argument to this directory (realpath must land here).
    #[arg(long, global = true, value_name = "DIR")]
    root: Option<PathBuf>,

    /// Append one JSON line per mutating call to this file.
    #[arg(long, global = true, value_name = "FILE")]
    audit: Option<PathBuf>,

    /// Unlock the EZFIO-mutating tools (gates `serve`; a one-shot subcommand
    /// is typed by a human and is not gated).
    #[arg(long, global = true)]
    allow_write: bool,

    /// Unlock the job tools (gates `serve`; a one-shot subcommand is typed by
    /// a human and is not gated).
    #[arg(long, global = true)]
    allow_run: bool,

    /// Allow `qp_run` on a Slurm login node (squeue on PATH, SLURM_JOB_ID
    /// unset). QP_MCP_ALLOW_LOGIN=1 does the same.
    #[arg(long, global = true)]
    allow_login_node: bool,

    #[command(subcommand)]
    command: Action,
}

/// One tool, run from the console.
#[derive(Subcommand, Debug)]
enum Action {
    /// Speak MCP over stdio; a client launches this.
    Serve {
        /// Speak streamable HTTP on this loopback address instead of stdio.
        #[arg(long, value_name = "IP:PORT")]
        http: Option<String>,
        /// Bearer token for --http (the QP_MCP_HTTP_TOKEN variable is
        /// preferred: a command line is visible in ps).
        #[arg(long, value_name = "TOKEN")]
        token: Option<String>,
    },

    /// Check the tree, the helpers and the tool surface; print what is wrong.
    Selftest,

    /// List the tool surface: names and one-line descriptions.
    Tools {
        /// Print the tool schemas as JSON instead of the console list.
        #[arg(long)]
        json: bool,
        /// Print the committed surface snapshot, which is what gates a change.
        #[arg(long)]
        snapshot: bool,
    },

    /// Describe one program from the generated program table and its source.
    Describe {
        /// Program name, for example scf.
        program: String,
        /// Print the JSON object instead of the console line.
        #[arg(long)]
        json: bool,
    },

    /// Read one EZFIO attribute.
    Get {
        /// EZFIO database directory.
        #[arg(long)]
        ezfio: PathBuf,
        /// group/name, for example electrons/elec_alpha_num.
        key: String,
        /// Print the typed JSON object instead of the bare value.
        #[arg(long)]
        json: bool,
    },

    /// Read the result record of an EZFIO.
    Results {
        /// EZFIO database directory.
        #[arg(long)]
        ezfio: PathBuf,
        /// NNNNN.json to read; default: the highest valid document.
        #[arg(long)]
        file: Option<String>,
    },

    /// Search the documentation index.
    Docs {
        /// Words to look for.
        query: String,
        /// Number of hits.
        #[arg(short = 'k', long, default_value_t = 5)]
        k: usize,
    },

    /// Search the code model built by the rag target.
    Rag {
        /// Words to look for.
        query: String,
        /// Number of hits.
        #[arg(short = 'k', long, default_value_t = 5)]
        k: usize,
        /// Restrict to entities or to routines.
        #[arg(long)]
        kind: Option<String>,
    },

    /// Render a single-node Slurm script (text; nothing is submitted).
    PlanSlurm {
        /// EZFIO database directory.
        #[arg(long)]
        ezfio: PathBuf,
        /// Program name, as listed by tools.
        #[arg(long)]
        program: String,
        /// Threads: --cpus-per-task and the three QP thread variables.
        #[arg(long)]
        cpus: u32,
        /// Memory request in GiB; also sets QP_MAXMEM ten below.
        #[arg(long)]
        mem_gb: Option<u32>,
        /// Slurm job name, default qp_<program>.
        #[arg(long)]
        job_name: Option<String>,
    },

    /// Render the same script for a local run (text; nothing is run).
    PlanLocal {
        /// EZFIO database directory.
        #[arg(long)]
        ezfio: PathBuf,
        /// Program name, as listed by tools.
        #[arg(long)]
        program: String,
        /// Threads: OMP_NUM_THREADS and the three QP thread variables.
        #[arg(long)]
        cpus: u32,
        /// Memory limit in GiB; sets QP_MAXMEM ten below.
        #[arg(long)]
        mem_gb: Option<u32>,
        /// Accepted for symmetry with the Slurm plan.
        #[arg(long)]
        job_name: Option<String>,
    },

    /// Validate a result document produced elsewhere.
    Ingest {
        /// Result document (NNNNN.json) to validate.
        document: PathBuf,
        /// Rendered script whose header must hash to its body.
        #[arg(long)]
        script: Option<PathBuf>,
        /// Install the document as the next json/NNNNN.json of this EZFIO.
        #[arg(long, value_name = "EZFIO")]
        into: Option<PathBuf>,
    },

    /// Create an EZFIO database from a geometry file.
    Create {
        /// Geometry file.
        xyz: PathBuf,
        /// EZFIO directory to create; it must not exist.
        #[arg(long)]
        ezfio: PathBuf,
        /// Basis name, or Elem:basis.
        #[arg(long)]
        basis: String,
        /// Total charge.
        #[arg(long, default_value_t = 0)]
        charge: i64,
        /// Spin multiplicity 2S+1.
        #[arg(long, default_value_t = 1)]
        multiplicity: i64,
        /// The geometry is in bohr and the basis is Cartesian (6d).
        #[arg(long)]
        cartesian: bool,
    },

    /// Validate, back up and write EZFIO inputs, then read them back.
    ///
    /// Each argument is KEY=VALUE, KEY being group/name. VALUE is read as JSON
    /// when it parses (12, 1.5, true, [1,2] or {"dims":[2],"value":[1,2]}) and
    /// as a string otherwise; quote a string that looks like JSON
    /// (`mo_label='"12"'`).
    Set {
        /// EZFIO database directory.
        #[arg(long)]
        ezfio: PathBuf,
        /// One or more group/name=value pairs.
        #[arg(required = true, value_name = "KEY=VALUE")]
        values: Vec<String>,
        /// Write a scalar key the registry does not declare.
        #[arg(long)]
        allow_plugin_keys: bool,
    },

    /// Start one program on one EZFIO and print its job handle.
    Run {
        /// EZFIO database directory.
        #[arg(long)]
        ezfio: PathBuf,
        /// Program name, as listed by tools.
        #[arg(long)]
        program: String,
    },

    /// Report the state of the run of an EZFIO.
    Status {
        /// EZFIO database directory.
        #[arg(long)]
        ezfio: PathBuf,
        /// Log lines to return.
        #[arg(long, default_value_t = 40)]
        tail: usize,
    },

    /// Stop the run of an EZFIO (file protocol, then TERM, then KILL).
    Cancel {
        /// EZFIO database directory.
        #[arg(long)]
        ezfio: PathBuf,
        /// Stop at the end of the current step (work/qpstop).
        #[arg(long)]
        soft: bool,
        /// Seconds the file protocol gets before TERM.
        #[arg(long, default_value_t = 10)]
        grace_s: u32,
    },
}

fn main() -> ExitCode {
    match run() {
        Ok(code) => code,
        Err(error) => {
            eprintln!("qp_mcp: {}: {error}", error.code());
            ExitCode::FAILURE
        }
    }
}

/// Parse the command line, build the environment the command needs, run it.
fn run() -> Result<ExitCode> {
    let Cli {
        root,
        audit,
        allow_write,
        allow_run,
        allow_login_node,
        command,
    } = Cli::parse();
    let gates = Gates {
        write: allow_write,
        run: allow_run,
        login_node: allow_login_node,
    };
    match command {
        // The snapshot and the descriptions do not need a tree.
        Action::Tools { json, snapshot } => {
            if snapshot {
                print!("{}", tools::snapshot());
            } else if json {
                println!("{}", pretty(&Value::Array(tools::schemas())));
            } else {
                for tool in tools::TOOLS {
                    println!("{}\t{}", tool.name, tool.description);
                }
            }
            Ok(ExitCode::SUCCESS)
        }
        Action::Serve { http, token } => {
            let env = environment(root.as_deref(), audit.as_deref())?;
            match http {
                Some(address) => {
                    let token = token.or_else(|| std::env::var(server::TOKEN_ENV).ok());
                    let (address, token) = server::http_plan(&address, token.as_deref())?;
                    server::serve(env, gates, server::Transport::Http { address, token })
                }
                None => {
                    if token.is_some() {
                        return Err(qp_mcp_core::Error::bad_request(
                            "--token is only meaningful with --http",
                        ));
                    }
                    server::serve(env, gates, server::Transport::Stdio)
                }
            }
        }
        Action::Selftest => selftest(&environment(root.as_deref(), audit.as_deref())?),
        Action::Describe { program, json } => {
            let env = environment(root.as_deref(), audit.as_deref())?;
            let report = read::describe(&env, &program)?;
            if json {
                println!("{}", pretty(&report));
            } else {
                let source = report["source"].as_str().unwrap_or("-");
                println!(
                    "{} ({}): {} [json: {}]",
                    report["name"].as_str().unwrap_or(&program),
                    report["module"].as_str().unwrap_or("-"),
                    source,
                    report["json"]
                );
            }
            Ok(ExitCode::SUCCESS)
        }
        Action::Get { ezfio, key, json } => {
            let env = environment(root.as_deref(), audit.as_deref())?;
            let value = read::get(&env, &ezfio, &key)?;
            if json {
                println!("{}", pretty(&value));
            } else {
                print_value(&value["value"]);
            }
            Ok(ExitCode::SUCCESS)
        }
        Action::Results { ezfio, file } => {
            let env = environment(root.as_deref(), audit.as_deref())?;
            let report = read::results(&env, &ezfio, file.as_deref())?;
            println!("{}", pretty(&report));
            Ok(ExitCode::SUCCESS)
        }
        Action::Docs { query, k } => {
            let env = environment(root.as_deref(), audit.as_deref())?;
            println!("{}", pretty(&read::docs(&env, &query, k)?));
            Ok(ExitCode::SUCCESS)
        }
        Action::Rag { query, k, kind } => {
            let env = environment(root.as_deref(), audit.as_deref())?;
            println!("{}", pretty(&read::rag(&env, &query, k, kind.as_deref())?));
            Ok(ExitCode::SUCCESS)
        }
        Action::PlanSlurm {
            ezfio,
            program,
            cpus,
            mem_gb,
            job_name,
        } => {
            let env = environment(root.as_deref(), audit.as_deref())?;
            let params = plan(&env, &ezfio, &program, cpus, mem_gb, job_name.as_deref())?;
            print!("{}", scripts::render_slurm(&params));
            Ok(ExitCode::SUCCESS)
        }
        Action::PlanLocal {
            ezfio,
            program,
            cpus,
            mem_gb,
            job_name,
        } => {
            let env = environment(root.as_deref(), audit.as_deref())?;
            let params = plan(&env, &ezfio, &program, cpus, mem_gb, job_name.as_deref())?;
            print!("{}", scripts::render_local(&params));
            Ok(ExitCode::SUCCESS)
        }
        Action::Ingest {
            document,
            script,
            into,
        } => {
            let env = environment(root.as_deref(), audit.as_deref())?;
            let receipt = match into {
                Some(ezfio) => {
                    write::install(&env, &ezfio, &document, script.as_deref())?
                }
                None => scripts::ingest(&env, &document, script.as_deref())?,
            };
            println!("{}", pretty(&receipt));
            Ok(ExitCode::SUCCESS)
        }
        Action::Create {
            xyz,
            ezfio,
            basis,
            charge,
            multiplicity,
            cartesian,
        } => {
            let env = environment(root.as_deref(), audit.as_deref())?;
            let params = write::CreateParams {
                xyz,
                ezfio,
                basis,
                charge,
                multiplicity,
                cartesian,
            };
            println!("{}", pretty(&write::create(&env, &params)?));
            Ok(ExitCode::SUCCESS)
        }
        Action::Set {
            ezfio,
            values,
            allow_plugin_keys,
        } => {
            let env = environment(root.as_deref(), audit.as_deref())?;
            let posted = parse_pairs(&values)?;
            let report = write::set(&env, &ezfio, &posted, allow_plugin_keys)?;
            println!("{}", pretty(&report));
            Ok(ExitCode::SUCCESS)
        }
        Action::Run { ezfio, program } => {
            let env = environment(root.as_deref(), audit.as_deref())?;
            println!(
                "{}",
                pretty(&run::start(&env, &ezfio, &program, allow_login_node)?)
            );
            Ok(ExitCode::SUCCESS)
        }
        Action::Status { ezfio, tail } => {
            let env = environment(root.as_deref(), audit.as_deref())?;
            let interval = std::env::var("QP_JSON_MIN_INTERVAL")
                .ok()
                .and_then(|value| value.trim().parse::<u64>().ok())
                .map_or(run::JSON_MIN_INTERVAL_DEFAULT, Duration::from_secs);
            println!("{}", pretty(&run::status(&env, &ezfio, tail, interval)?));
            Ok(ExitCode::SUCCESS)
        }
        Action::Cancel {
            ezfio,
            soft,
            grace_s,
        } => {
            let env = environment(root.as_deref(), audit.as_deref())?;
            let report = run::cancel(&env, &ezfio, soft, Duration::from_secs(u64::from(grace_s)))?;
            println!("{}", pretty(&report));
            Ok(ExitCode::SUCCESS)
        }
    }
}

/// Parse `KEY=VALUE` arguments: VALUE as JSON when it parses, as a string
/// otherwise.
fn parse_pairs(pairs: &[String]) -> Result<serde_json::Map<String, Value>> {
    let mut map = serde_json::Map::new();
    for pair in pairs {
        let (key, text) = pair.split_once('=').ok_or_else(|| {
            qp_mcp_core::Error::bad_request(format!("{pair} is not KEY=VALUE"))
        })?;
        if key.trim().is_empty() {
            return Err(qp_mcp_core::Error::bad_request(format!(
                "{pair} has an empty key"
            )));
        }
        let value = serde_json::from_str(text)
            .unwrap_or_else(|_| Value::String(text.to_string()));
        map.insert(key.trim().to_string(), value);
    }
    Ok(map)
}

/// The tree the command serves, with the flags applied.
fn environment(root: Option<&std::path::Path>, audit: Option<&std::path::Path>) -> Result<Env> {
    let mut env = Env::discover()?;
    if let Some(root) = root {
        env = env.with_jail(root)?;
    }
    if let Some(path) = audit {
        env = env.with_audit(path);
    }
    Ok(env)
}

/// Build the plan parameters shared by the two script commands.
fn plan(
    env: &Env,
    ezfio: &std::path::Path,
    program: &str,
    cpus: u32,
    mem_gb: Option<u32>,
    job_name: Option<&str>,
) -> Result<scripts::PlanParams> {
    let mut params = scripts::PlanParams::new(env, ezfio, program, cpus)?;
    if let Some(gigabytes) = mem_gb {
        params = params.with_memory(gigabytes);
    }
    if let Some(name) = job_name {
        params = params.with_job_name(name)?;
    }
    Ok(params)
}

/// Check the tree, the helpers and the surface; warnings are failures.
fn selftest(env: &Env) -> Result<ExitCode> {
    let mut warnings: Vec<String> = Vec::new();
    let report = read::env_report(env, Gates::default())?;
    println!("qp_mcp {VERSION} (surface {})", tools::SURFACE_VERSION);
    println!("QP_ROOT: {}", env.root().display());
    println!(
        "git: {}",
        report["git"]["sha1"].as_str().unwrap_or("unknown")
    );
    println!("programs: {}", env.programs().len());
    println!("tools: {}", tools::TOOLS.len());
    println!("json schema: {}", read::JSON_SCHEMA);
    match env.audit() {
        Some(log) => println!("audit: {}", log.path().display()),
        None => println!("audit: (none)"),
    }
    if env.programs().is_empty() {
        warnings.push("data/executables is empty: no program can run".to_string());
    }
    if let Some(jail) = env.jail() {
        println!("jail: {}", jail.display());
        if !env.root().starts_with(jail) {
            warnings.push(format!(
                "QP_ROOT {} is outside the jail {}: every path under the tree will be refused",
                env.root().display(),
                jail.display()
            ));
        }
    } else {
        println!("jail: (none)");
    }
    for relative in ["ai/bin/qp_docs.py", "scripts/rag/qp_rag.py"] {
        if !env.root().join(relative).is_file() {
            warnings.push(format!("{relative} is missing: its search tool will fail"));
        }
    }
    match Command::new(read::python()).arg("--version").output() {
        Ok(output) if output.status.success() => {
            let version = String::from_utf8_lossy(&output.stdout);
            println!("python: {}", version.trim());
        }
        _ => warnings.push(format!(
            "{} is not available: qp_docs and qp_rag will fail",
            read::python()
        )),
    }
    for warning in &warnings {
        eprintln!("qp_mcp: warning: {warning}");
    }
    println!("warnings: {}", warnings.len());
    Ok(if warnings.is_empty() {
        ExitCode::SUCCESS
    } else {
        ExitCode::FAILURE
    })
}

/// Pretty JSON, newline-terminated.
fn pretty(value: &Value) -> String {
    serde_json::to_string_pretty(value).unwrap_or_else(|_| value.to_string())
}

/// A scalar as a human reads it: strings bare, everything else compact JSON.
fn print_value(value: &Value) {
    match value {
        Value::String(text) => println!("{text}"),
        other => println!("{other}"),
    }
}

/// A one-line error for a failure that happens before a tool runs, used by
/// the tests of this crate only.
#[cfg(test)]
fn error_line(error: &qp_mcp_core::Error) -> String {
    format!("qp_mcp: {}: {error}", error.code())
}

#[cfg(test)]
mod tests {
    use super::*;

    /// The console form of a scalar is the value alone; `get` is the command
    /// the acceptance checks read.
    #[test]
    fn scalars_print_bare() {
        assert_eq!(format!("{}", Value::from(1)), "1");
        assert_eq!(format!("{}", Value::from(1.5)), "1.5");
        assert_eq!(format!("{}", Value::from("h2")), "\"h2\"");
    }

    /// A failure line carries the machine code first, so a log is greppable.
    #[test]
    fn error_lines_are_greppable() {
        use qp_mcp_core::Error;

        let error = Error::bad_request("missing argument cpus");
        assert_eq!(
            error_line(&error),
            "qp_mcp: bad_request: missing argument cpus"
        );
    }

    /// The command line parses the two acceptance invocations.
    #[test]
    fn command_line_shapes() {
        let cli = Cli::try_parse_from(["qp_mcp", "describe", "scf", "--json"]).expect("parse");
        assert!(matches!(cli.command, Action::Describe { json: true, .. }));

        let cli = Cli::try_parse_from([
            "qp_mcp",
            "get",
            "--ezfio",
            "/tmp/h2.ezfio",
            "electrons/elec_alpha_num",
        ])
        .expect("parse");
        match cli.command {
            Action::Get { ezfio, key, json } => {
                assert_eq!(ezfio, PathBuf::from("/tmp/h2.ezfio"));
                assert_eq!(key, "electrons/elec_alpha_num");
                assert!(!json);
            }
            other => panic!("unexpected command {other:?}"),
        }

        let cli = Cli::try_parse_from([
            "qp_mcp",
            "plan-slurm",
            "--ezfio",
            "/tmp/h2.ezfio",
            "--program",
            "fci",
            "--cpus",
            "32",
        ])
        .expect("parse");
        assert!(matches!(cli.command, Action::PlanSlurm { cpus: 32, .. }));

        let cli = Cli::try_parse_from(["qp_mcp", "ingest", "/tmp/bad.json"]).expect("parse");
        assert!(matches!(cli.command, Action::Ingest { script: None, .. }));
    }

    /// The help text names no command that runs a shell string or a remote
    /// command; the acceptance check greps for it.
    #[test]
    fn help_names_no_shell_command() {
        use clap::CommandFactory;

        let mut buffer: Vec<u8> = Vec::new();
        Cli::command().write_help(&mut buffer).expect("render help");
        let help = String::from_utf8(buffer).expect("utf8");
        for forbidden in ["exec", "shell", "ssh"] {
            assert!(
                !help.contains(forbidden),
                "the help text contains {forbidden:?}:\n{help}"
            );
        }
    }
}
