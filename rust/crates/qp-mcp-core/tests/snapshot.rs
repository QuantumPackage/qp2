//! The committed tool surface.
//!
//! `tests/tools-snapshot.json` is the frozen copy of
//! [`qp_mcp_core::tools::snapshot`], which `qp_mcp tools --snapshot`
//! reproduces and whose `tools` member is what `qp_mcp tools --json` and the
//! protocol's `tools/list` return. It is the gate of `ai/mcp.md` §4: a renamed argument, a reworded
//! description or a new tool fails this test, and the fix is to update the
//! file **and** bump `SURFACE_VERSION` in the same commit, so a harness that
//! cached the old surface can tell the two apart.

use std::path::Path;

use qp_mcp_core::tools;

/// The code and the committed file agree, byte for byte.
#[test]
fn tools_snapshot_matches_the_code() {
    let path = Path::new(env!("CARGO_MANIFEST_DIR"))
        .join("tests")
        .join("tools-snapshot.json");
    let committed = std::fs::read_to_string(&path).unwrap_or_else(|error| {
        panic!(
            "cannot read {}: {error}\nRegenerate it with\n  \
             cargo run -p qp_mcp -- tools --snapshot > {}",
            path.display(),
            path.display()
        )
    });
    let current = tools::snapshot();
    assert_eq!(
        committed,
        current,
        "the tool surface changed without a snapshot update: write the new \
         surface to {} and bump SURFACE_VERSION (ai/mcp.md §4)",
        path.display()
    );
}

/// The snapshot is the surface the crate reports, and it is valid JSON.
#[test]
fn the_snapshot_is_self_consistent() {
    let text = tools::snapshot();
    let document: serde_json::Value = serde_json::from_str(&text).expect("valid JSON");
    assert_eq!(document["surface"], tools::SURFACE_VERSION);
    assert_eq!(document["instructions"], tools::INSTRUCTIONS);
    let listed = document["tools"].as_array().expect("tools array");
    assert_eq!(listed.len(), tools::TOOLS.len());
    for (entry, tool) in listed.iter().zip(tools::TOOLS) {
        assert_eq!(entry["name"], tool.name);
    }
    assert_eq!(
        listed.as_slice(),
        tools::schemas().as_slice(),
        "the snapshot's tools member is what a client lists"
    );
}
