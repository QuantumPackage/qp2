//! The `qp_stop` command that SIGUSR1 runs (`ocaml/qp_run.ml:89`).
//!
//! The reference bash script touches `<ezfio>/work/qpkill` (or `qpstop` for a
//! soft stop). The script is not ported, so this module invokes the installed
//! `qp_stop` directly with the EZFIO path as one argv element.

use std::ffi::OsString;

use crate::Result;
use crate::launch;

/// Ask the running job to stop. The script's exit status is deliberately
/// ignored, as in the reference; failure to start the helper is reported.
pub fn qp_stop(ezfio: &str) -> Result<()> {
    launch::run_argv(&qp_stop_argv(ezfio), &[]).map(|_status| ())
}

/// Build the direct `qp_stop <ezfio>` argv without shell interpolation.
#[must_use]
pub fn qp_stop_argv(ezfio: &str) -> Vec<OsString> {
    vec![OsString::from("qp_stop"), OsString::from(ezfio)]
}
