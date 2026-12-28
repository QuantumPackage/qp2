#!/bin/bash
#
# Install cargo binaries into $QP_ROOT/bin and drop the cargo build tree.
#
# Usage: rust_install_bin.sh <name> [<name> ...]
#
# Each <name> is read from rust/target/release/<name> and installed into
# $QP_ROOT/bin/<name>, the first directory on PATH (etc/paths.rc) and the
# one the exported static package uses (bin/qp_export_as_tgz). QP_ROOT must
# be set.
#
# Once the binaries are copied, rust/target/ is removed: it holds several GB
# of intermediate artifacts (dependencies, debug builds of `cargo test`) that
# the tree does not need to run. The cost is that the next build recompiles
# the whole workspace. QP_KEEP_RUST_TARGET=1 keeps the tree, for a developer
# iterating on the Rust code.

set -e

if [[ -z ${QP_ROOT} ]] ; then
  echo "The QP_ROOT environment variable is not set." >&2
  echo "Please reload the quantum_package.rc file." >&2
  exit 1
fi

if [[ $# -eq 0 ]] ; then
  echo "Usage: rust_install_bin.sh <name> [<name> ...]" >&2
  exit 1
fi

release=${QP_ROOT}/rust/target/release
mkdir -p "${QP_ROOT}/bin"

for name in "$@" ; do
  if [[ ! -x ${release}/${name} ]] ; then
    echo "Rust binary ${name} not found in ${release}." >&2
    exit 1
  fi
  cp -f "${release}/${name}" "${QP_ROOT}/bin/${name}"
done

if [[ ${QP_KEEP_RUST_TARGET} == 1 ]] ; then
  echo "Keeping the cargo build tree (QP_KEEP_RUST_TARGET=1)."
else
  cd "${QP_ROOT}/rust"
  cargo clean --target-dir "${QP_ROOT}/rust/target"
fi
