//! Compact, on-demand summaries of stored QP3 JSON result documents.
//!
//! The command reads complete `NNNNN.json` snapshots only.  It never merges
//! restart documents and keeps unknown plugin result objects available through
//! the `qp-json` recursive fallback renderer.

use std::io::{self, Write};
use std::path::PathBuf;
use std::process::ExitCode;

use clap::{ArgAction, Parser};
use qp_json::{Options, summarize, write_output};

/// Command-line arguments for `qp_summary`.
#[derive(Debug, Parser)]
#[command(
    name = "qp_summary",
    version,
    about = "Summarize QP3 JSON result documents"
)]
struct Args {
    /// Select the highest valid snapshot, all snapshots, or one NNNNN[.json].
    #[arg(long, default_value = "latest", value_name = "RUN")]
    run: String,

    /// Select results method names; repeat or separate with commas.
    #[arg(
        long = "method",
        value_name = "METHOD",
        action = ArgAction::Append,
        value_delimiter = ','
    )]
    methods: Vec<String>,

    /// Select run.kind values; repeat or separate with commas.
    #[arg(
        long = "kind",
        value_name = "KIND",
        action = ArgAction::Append,
        value_delimiter = ','
    )]
    kinds: Vec<String>,

    /// Amount of per-iteration history to render: last, all, or none.
    #[arg(long, default_value = "last", value_name = "MODE")]
    history: String,

    /// Output representation: text, json, or jsonl.
    #[arg(long, default_value = "text", value_name = "FORMAT")]
    format: String,

    /// Write to a new FILE instead of stdout; existing files are refused.
    /// `-` explicitly means stdout.
    /// Existing files are refused rather than replaced.
    #[arg(short = 'o', long = "output", value_name = "FILE")]
    output: Option<PathBuf>,

    /// Return status 1 when the report has consistency warnings or errors.
    #[arg(long)]
    strict: bool,

    /// EZFIO directory containing json/NNNNN.json documents.
    #[arg(value_name = "EZFIO_DIR")]
    ezfio: PathBuf,
}

fn main() -> ExitCode {
    let args = match Args::try_parse() {
        Ok(args) => args,
        Err(error) => {
            let status = if error.use_stderr() { 2 } else { 0 };
            let _ = error.print();
            return ExitCode::from(status);
        }
    };

    let options = match Options::from_strings(
        &args.run,
        args.methods,
        args.kinds,
        &args.history,
        &args.format,
        args.strict,
    ) {
        Ok(options) => options,
        Err(error) => return fail(error.to_string()),
    };
    let strict = options.strict;
    let report = match summarize(&args.ezfio, options) {
        Ok(report) => report,
        Err(error) => return fail(error.to_string()),
    };
    let rendered = match report.render() {
        Ok(rendered) => rendered,
        Err(error) => return fail(error.to_string()),
    };

    let output = args.output.as_deref();
    let write_result = match output {
        None => write_stdout(rendered.as_bytes()),
        Some(path) if path == std::path::Path::new("-") => write_stdout(rendered.as_bytes()),
        Some(path) => write_output(&args.ezfio, path, rendered.as_bytes()),
    };
    if let Err(error) = write_result {
        return fail(error.to_string());
    }

    if strict && report.strict_failed() {
        ExitCode::from(1)
    } else {
        ExitCode::SUCCESS
    }
}

fn write_stdout(bytes: &[u8]) -> Result<(), qp_json::Error> {
    let mut stdout = io::stdout().lock();
    stdout
        .write_all(bytes)
        .and_then(|()| stdout.flush())
        .map_err(|source| qp_json::Error::Output {
            path: PathBuf::from("-"),
            source,
        })
}

fn fail(message: String) -> ExitCode {
    let mut sanitized = String::with_capacity(message.len());
    for character in message.chars() {
        if character.is_control() {
            sanitized.extend(character.escape_default());
        } else {
            sanitized.push(character);
        }
    }
    eprintln!("qp_summary: {sanitized}");
    ExitCode::from(2)
}
