#!/bin/bash
#
# Build the Rust tool layer and the artifacts the Fortran build needs.
# Called by the ninja rules `executables` (root build.ninja) and `make_rust`
# (module-local `rust_target`); QP_ROOT must be set (source
# quantum_package.rc first).
#
# Artifacts:
#   bin/*                                the six tool binaries (and qp_mcp
#                                        with QP_RUST_WITH_MCP=1), installed
#                                        from rust/target/release/; bin/ is
#                                        the first directory on PATH,
#                                        etc/paths.rc
#   data/qp_edit_config/registry.toml    the ordered module list read by
#                                        qp_edit
#   data/executables                     the Fortran binary table read by
#                                        qp_run
#   data/list_element.txt                the element table (element_create_db)
#
# The cargo build tree rust/target/ is dropped once the binaries are
# installed (scripts/compilation/rust_install_bin.sh): it holds several GB
# of intermediate artifacts the tree does not need. A rebuild therefore
# recompiles the whole workspace; QP_KEEP_RUST_TARGET=1 keeps the cache.
#
# QP_RUST_WITH_MCP=1 adds the MCP server (bins/qp_mcp) to the same cargo
# pass (`--workspace` instead of `default-members`) instead of leaving room
# for a second, separate build. `make all` sets it; the ninja and
# module-level builds do not, so they still need no rmcp/tokio.

set -e

if [[ -z ${QP_ROOT} ]] ; then
  echo "The QP_ROOT environment variable is not set."
  echo "Please reload the quantum_package.rc file."
  exit 1
fi

# The build runs from `rust/` so that rustup picks up `rust/rust-toolchain.toml`
# (toolchain discovery starts at the current directory, not at the manifest).
# The pinned `--target-dir` keeps the published path stable whatever
# CARGO_TARGET_DIR the caller exports.
cd ${QP_ROOT}/rust
tools="element_create_db qp_create_ezfio qp_edit qp_print_basis qp_run qp_set_mo_class qp_summary"
if [[ ${QP_RUST_WITH_MCP} == 1 ]] ; then
  # One pass over everything, MCP server included: the clean below runs
  # once, so a second cargo invocation would compile the world again.
  cargo build --release --workspace --target-dir ${QP_ROOT}/rust/target
  tools="${tools} qp_mcp"
else
  cargo build --release --target-dir ${QP_ROOT}/rust/target
fi
cd ${QP_ROOT}
# Install first: the binaries live in bin/ from now on, and rust/target/ is
# gone by the time the tools below need element_create_db.
scripts/compilation/rust_install_bin.sh ${tools}
scripts/ezfio_interface/ei_handler.py generate_registry
scripts/module/create_executables_list.sh
${QP_ROOT}/bin/element_create_db
