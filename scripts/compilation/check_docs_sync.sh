#!/usr/bin/env bash
# check_docs_sync.sh -- the CI "Documentation no-diff" gate, runnable locally.
#
# docs/source/modules, docs/source/programs and the provider index are
# generated from the built tree (`docs/source/auto_generate.py` reads every
# module's IRPF90_man pages). A Fortran change that adds/removes a provider,
# changes its type, or moves the module graph must carry its regenerated
# pages, otherwise the CI job fails minutes later.
#
# This script is the same gate the CI runs: it regenerates the pages in the
# working tree and reports whether they differ from the committed ones. If
# they do, the regenerated files are left in place for review and commit.
# A dirty docs/source is refused before generation so local edits and
# intentional deletions are never overwritten or resurrected.
#
# Exit codes:
#   0  docs/source is in sync
#   1  docs/source was dirty or stale; generated changes are left for review
#   2  could not run (no git, no python3-docopt, generator failed, tree not
#      fully built)
#
# Usage: scripts/compilation/check_docs_sync.sh [-q]
#   -q  quiet: print nothing when in sync
set -u

quiet=0
[ "${1:-}" = "-q" ] && quiet=1

QP_ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd -P)"
cd "$QP_ROOT" || exit 2

if ! command -v git >/dev/null 2>&1; then
    echo "check_docs_sync: git not found." >&2
    exit 2
fi

# Generation writes and prunes pages in place.  Refuse to touch a tree with
# local documentation work, including staged changes and untracked files.
docs_status="$(git status --porcelain --untracked-files=all -- docs/source/)" || exit 2
if [ -n "$docs_status" ]; then
    echo "check_docs_sync: docs/source has local changes; refusing to regenerate." >&2
    printf '%s\n' "$docs_status" >&2
    exit 1
fi

# The generator protects plugin-owned pages itself.  Keep this explicit
# module-page allowlist as a fallback for an omitted plugin page; it never
# restores an arbitrary core deletion or masks program-page pruning.
plugin_pages=()
if [ -d plugins ]; then
    while IFS= read -r need; do
        module_dir=${need%/NEED}
        module=${module_dir##*/}
        module=$(printf '%s' "$module" | tr '[:upper:]' '[:lower:]')
        page="docs/source/modules/${module}.rst"
        if git ls-files --error-unmatch -- "$page" >/dev/null 2>&1; then
            plugin_pages+=("$page")
        fi
    done < <(find plugins -name NEED -type f -print | sort)
fi

if ! python3 -c "import docopt" >/dev/null 2>&1; then
    echo "check_docs_sync: python3-docopt is required (module_handler.py imports it)." >&2
    exit 2
fi

# quantum_package.rc is bash-only and breaks under `set -u`; run it bare.
set +u
# shellcheck disable=SC1091
source "$QP_ROOT/quantum_package.rc" >/dev/null 2>&1
rc=$?
set -u
if [ $rc -ne 0 ] || [ -z "${QP_ROOT:-}" ]; then
    echo "check_docs_sync: could not source $QP_ROOT/quantum_package.rc." >&2
    exit 2
fi

gen_out="$(
    cd docs/source || exit 2
    PYTHONPATH="$QP_ROOT/scripts/module:$QP_ROOT/scripts/utility" \
        python3 auto_generate.py 2>&1
)"
gen_rc=$?
if [ $gen_rc -ne 0 ]; then
    if printf '%s' "$gen_out" | grep -q 'did not run ninja\|you did not run'; then
        echo "check_docs_sync: the tree is not fully built; run 'ninja' (or" >&2
        echo "  'make') at the root first: auto_generate.py reads IRPF90_man." >&2
    else
        printf '%s\n' "$gen_out" >&2
        echo "check_docs_sync: auto_generate.py failed." >&2
    fi
    exit 2
fi

# Restore only the explicit plugin pages above, and only when the generator
# removed them.  The dirty-tree guard makes this safe: no local docs work can
# be overwritten.  Every other deletion remains visible to the gate.
for page in "${plugin_pages[@]}"; do
    if [ ! -e "$page" ]; then
        git show "HEAD:${page}" > "$page" || exit 2
    fi
done

stale="$(git status --porcelain --untracked-files=all -- docs/source/)" || exit 2
if [ -n "$stale" ]; then
    echo "docs/source is out of sync with the Fortran sources:" >&2
    printf '%s\n' "$stale" >&2
    echo "" >&2
    # Show what changed, not just which files: a bare file list forces a
    # rebuild to see the delta. Capped so a large rewrite cannot flood a log.
    echo "diffstat:" >&2
    git diff --stat -- docs/source/ | tail -5 >&2
    echo "" >&2
    echo "diff (first 400 lines):" >&2
    git diff -- docs/source/ | head -400 >&2
    echo "" >&2
    echo "The generated changes are in the working tree; review and commit them:" >&2
    echo "  git add docs/source && git commit" >&2
    exit 1
fi

[ $quiet -eq 1 ] || echo "docs/source is in sync."
exit 0
