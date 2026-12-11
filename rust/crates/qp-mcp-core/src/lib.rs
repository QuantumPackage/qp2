//! Core of `qp_mcp`, the MCP server of Quantum Package 3.
//!
//! This crate holds everything the server does, and nothing about the
//! protocol: it is synchronous, it has no `tokio`, and its tests run without a
//! QP3 build. `rust/bins/qp_mcp` maps [`tools::dispatch`] onto `tools/list` and
//! `tools/call` (see `ai/mcp.md`).
//!
//! # What it exposes
//!
//! * [`Env`] — the tree being served: `$QP_ROOT` (through [`qp_cli::root`]),
//!   the `data/executables` table (through [`qp_cli::Programs`]), the optional
//!   `--root` confinement and the optional `--audit` log.
//! * [`read`] — the seven read tools: a typed EZFIO attribute, the result
//!   document, the program descriptions, and the two shipped search indexes.
//! * [`write`] — the write gate: `qp_create`, `qp_set` and
//!   `qp_ingest_result --into`, validated before anything is written and read
//!   back afterwards.
//! * [`run`] — the run gate: one detached job per EZFIO, a persisted record,
//!   a lock, the `qp_stop` file protocol and the JSON success criterion.
//! * [`scripts`] — the three pure tools: the Slurm and local scripts and the
//!   validation of a returned result.
//! * [`tools`] — the frozen tool table, the instructions string and the
//!   dispatcher.
//!
//! # The two rules every path in this crate follows
//!
//! 1. **The JSON record is the result.** stdout is a human summary
//!    (`AGENTS.md` §9); nothing here reads it. A program that wrote no record
//!    produces [`Error::NoJsonRecord`], never an empty success.
//! 2. **No shell.** Programs come from `data/executables`, are started with an
//!    argv array, and the two Python helpers are started the same way. There
//!    is no shell string anywhere in the crate.

#![deny(missing_docs)]
#![forbid(unsafe_code)]

pub mod audit;
pub mod env;
pub mod error;
pub mod json;
pub mod read;
pub mod run;
pub mod scripts;
pub mod state;
pub mod tools;
pub mod write;

pub use env::Env;
pub use error::{Error, Result};

/// Version of this build, from the workspace package.
pub const VERSION: &str = env!("CARGO_PKG_VERSION");
