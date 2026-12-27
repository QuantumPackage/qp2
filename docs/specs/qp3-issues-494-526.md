# QP3 issues #494 and #526

Base: `origin/qp3` at `dd3b3341`; branch: `fix/issues-494-526`.

## Decisions

- **#494:** `clean` and `tidy` remove a module `Makefile` only when its first
  line is the generated-wrapper marker. The marker is shared with
  `qp_create_ninja`; hand-written files remain byte-for-byte unchanged.
- **#526:** GNU Make is the primary Rust tool build command. Ninja is shown
  only as an opt-in build with its explicit configuration command.
- No Fortran source or generated documentation changes are needed. The CI
  documentation no-diff gate remains required; a fresh unbuilt worktree cannot
  satisfy it locally. If that probe exits 2 after partially rewriting generated
  pages, restore those unrelated pages before staging.

## Tasks

1. Move `WRAPPER_HEADER` into `module_handler.py` and import it in
   `qp_create_ninja` so generation and cleanup use one definition.
2. Guard `Makefile` deletion in the `clean`/`tidy` path with that marker.
3. Add regression tests for custom and generated Makefiles under both targets,
   and run them from the default Make compilation job.
4. Update `docs/source/programmers_guide/rust_tooling.rst` for Make-first and
   opt-in Ninja instructions.
5. Run the focused checks below; do not run `./configure` or edit generated
   build files.

## Rejected alternatives

- Removing `Makefile` from cleanup entirely: generated wrappers would survive.
- Duplicating the wrapper marker string: the ownership check could drift.
- Regenerating unrelated documentation pages: this patch changes no Fortran
  source and would create no-diff drift.

## Acceptance checks

From the worktree root:

```bash
bash -c "source quantum_package.rc && python3 -m unittest discover -s scripts/module/tests -v"
python3 -c 'import ast; [ast.parse(open(p).read()) for p in ["scripts/module/module_handler.py", "scripts/compilation/qp_create_ninja"]]'
python3 ai/bin/check_ai.py lint --strict
git diff --check
```

Expected: the two regression tests pass, syntax and AI lint pass, and
`git diff --check` produces no output. On a fully built tree,
`scripts/compilation/check_docs_sync.sh -q` must also exit 0; exit 2 here means
the local gate was unavailable and CI must cover it.
