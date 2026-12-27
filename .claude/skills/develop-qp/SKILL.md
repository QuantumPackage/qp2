---
name: develop-qp
description: >-
  Modify Quantum Package 3 — add modules, programs, EZFIO keywords, plugins or
  DFT functionals; build with make; test; update docs and CI. Use when asked
  to change QP's Fortran/IRPF90 code, its module graph, its CLI or its
  build.
---
<!-- verified: 2026-12-27 @ fb820b3b460c56ef9ef6356f8619db62672a1f69 by scemama -->

## Version check
This skill targets the QP3 development tree (branch `qp3`).
Run `cat "$QP_ROOT/VERSION"` and `git -C "$QP_ROOT" branch --show-current`.
If the branch is not `qp3` (or a later QP 3 release branch), or the
VERSION major is not 3 once a 3.x release exists, say so and verify
every command against that tree's `AGENTS.md` before acting.

## Never

These come from AGENTS.md §1 and are not negotiable:

- never run `./configure` unless the user asks (not even `-h`: it runs
  `git submodule init/update` and `git pull`);
- never edit `external/{ezfio,irpf90,qp2-dependencies}` — they are
  submodules;
- never edit generated files: per-module `Makefile`/`build.ninja`, the build
  manifest (`config/Makefile` in make mode, `config/build.ninja` in ninja
  mode), `irpf90.make`, `config/qp_create_ninja.pickle`, `data/executables`,
  `data/qp_edit_config/`, `data/list_element.txt`, `ezfio_interface.irp.f`,
  `rust/target/`, `lib/`, `share/`;
- ask before any git commit.

Edit the sources, then build. Nothing in the build graph is ever patched by
hand: every build first re-runs the build-graph generator, so new files, new
modules and edited `NEED` files are picked up.

## Question routing

- **Code question** ("who provides this entity", "what breaks if I touch
  it") → the code-model RAG first, not a grep of the sources (AGENTS.md
  §13):

```bash
qp rag query "PT2 selection" -k 5
qp rag graph n_det --depth 3
```

  The corpus lives in `share/rag/` and comes with the build (`make`, which
  runs `make rag`; that target stops when the index is fresh, `--force`
  rebuilds it). The `file`
  field of a record is the ground truth for where an entity lives.
- **Documentation question** → `ai/docs/INDEX.md`, then
  `python3 ai/bin/qp_docs.py search "<terms>"`.
- **Exact string** → `git grep -n '<string>'`. Never a plain
  `grep -r src/`: a module directory contains symlinks to the modules it
  NEEDs, so a plain grep reports code that is not in that module.

If the session has a `qp_mcp` server configured (`ai/mcp.md`), ask it rather
than the shell: `qp_rag` for the code model, `qp_docs` for the pages,
`qp_describe` for a program's module and source, `qp_get` for one EZFIO key,
`qp_set` for a validated write. Its answers are JSON and its tools never run
a shell; never parse a program's stdout, which is a human summary
(AGENTS.md §9).

## Module anatomy

A module is a directory in `src/` (AGENTS.md §4). The files you may create
or edit:

- `NEED` — one module name per line; at build time each needed module is
  symlinked in and all its `*.irp.f` are compiled in.
- `README.rst` — included in the Sphinx docs.
- `EZFIO.cfg` — the control parameters (see the recipes below).
- `*.irp.f` — IRPF90 sources, including `program` blocks.
- `*.template.f`, `*.include.f` — codelet templates.
- `*.ezfio_config` — a hand-written EZFIO group description (arrays with a
  computed shape).
- `FC`, `FCFLAGS`, `CFLAGS`, `LIB` — extra compiler/linker flags for this
  module.

Everything else in the directory is generated: the symlinks to the needed
modules, `.gitignore`, `ezfio_interface.irp.f`, `IRPF90_temp/`, and the
per-module `Makefile` or `build.ninja`.

Root modules (nothing NEEDs them): `dummy`, `casscf_cipsi`, `mrci`, `mp2`,
`mo_optimization`, `trexio`, `generators_full_tc`, `ao_extra_basis`,
`utils_periodic`. Program modules such as `fci` and `ccsd` are NEEDed by
`dummy` and `tools`.

## Recipes

Each recipe is AGENTS.md §10 as a step list.

**Add an EZFIO keyword** (a control parameter):

1. add a block to the module's `EZFIO.cfg`; `type`, `doc`, `interface`,
   `default`, and `size:` for arrays (`size: (module.value)`, dot included);
2. use it in Fortran as a provider (with `interface: provider`) or through
   `ezfio_get_<module>_<param>` (`interface: ezfio`);
3. build. `ezfio_interface.irp.f` and the `data/qp_edit_config/` tables are
   regenerated — never commit them.

**Add a program**:

1. create `src/<module>/<program>.irp.f` containing `program <program>`;
2. build; the executable is named after the **file**, and it appears in
   `data/executables`.

**Add a module**:

1. `mkdir src/<module>`;
2. add `NEED`, `README.rst` and at least one `*.irp.f`;
3. build — the next build finds the module;
4. `python3 scripts/module/module_handler.py print_descendant <module>`
   shows what it pulls in.

**Add a plugin**:

1. create it: `qp_plugins create -n my_plugin determinants`, which creates
   `plugins/<repo>/my_plugin/` (`-r` picks the repository);
2. install it: `qp_plugins install my_plugin` symlinks it into `src/`;
3. never edit files through the symlink in `src/` — edit the real path under
   `plugins/`.

**Add a DFT functional**:

1. write `src/functionals/<basename>.irp.f` providing `energy_x_<basename>`
   and the potential providers of the same family;
2. follow the two in-tree references: the wiring is described in
   `docs/source/programmers_guide/new_ks.rst`, the dispatch strings
   `exchange_functional`/`correlation_functional` in `src/README.rst` and
   AGENTS.md §8.

## Build loop

```bash
source "$QP_ROOT/quantum_package.rc"
make
```

- `make` at the root builds every module, then the Rust tool layer.
- `make` inside a module directory builds that module (and refreshes the
  tools). From anywhere:
  `make -f "$QP_ROOT"/config/Makefile module_dummy` (the target is
  `module_` + the module name).
- `make` prints one short `[k/N]` line per step; `V=1 make` shows the full
  command lines.
- Ninja is opt-in only: it exists after `./configure -c config/<cfg> -b
  ninja`, and then `ninja` / `ninja -f "$QP_ROOT"/config/build.ninja
  module_dummy` replace the make commands. Do not mix the two on one tree.
- Never edit the manifest (`config/Makefile`, `config/build.ninja`) or a
  per-module build file: the build regenerates them.

## Verified traps

- **A new module's `NEED`, `FC`, `FCFLAGS`, `LIB` are silently
  gitignored.** `src/.gitignore` has `*/*` and the `!NEED` negation above it
  loses (last match wins). Verify on any tree with
  `git check-ignore -v src/newmod/NEED`, then stage with `git add -f`.
  Existing modules are exempt only because they are already in the index —
  the trap hits the first commit of a new module.
- **The executable name is the file basename, not the `program` name.** A
  file named `foo.irp.f` produces `foo` whatever `program` it contains.
- **`bin/` is gitignored.** A new `bin/qp_*` command needs `git add -f`.
- **`VERSION` reads `3.0.0` on branch `qp3`** (release-prepared). It is not
  yours to bump in a feature change.
- `references/traps.md` carries the draft (QP2-era, not re-proven here)
  traps: the `program`-name/module-name collision.

## Tests and CI

```bash
cd "$QP_ROOT"/tests && qp_test -a
```

- `qp_test` runs the bats suite; `-a` runs every installed module, `-v`
  shows the output of the runs, and a test name or number restricts the
  run. Helpers: `tests/bats/common.bats.sh` (`eq` for float comparisons,
  `test_exe`). Modules may carry their own `NN.<module>.bats`.
- The Rust tool layer tests without a Fortran build:
  `cd "$QP_ROOT"/rust && cargo test --workspace --exclude qp_edit -j4`.
  Exclude `qp_edit` on a bare clone: its integration tests require the
  generated `data/qp_edit_config/` directory.
- CI: `.github/workflows/compilation.yml` (a make job and a ninja job, both
  run `qp_test -a`) and `.github/workflows/configuration.yml` (exercises the
  dependency installer). The existing workflows trigger on `master` and
  `dev-stable`, not on `qp3`.
- Branch etiquette: `qp3` is the working branch; the release flow is
  git-flow, described in `GITHUB.md`.
- A user-visible change gets one line under the current `* Version` heading
  of `RELEASE_NOTES.org` (org-mode).

## Docs

- A module is documented by its `README.rst`; that is the only module doc
  file you write.
- The provider index is generated: never hand-edit
  `docs/source/programmers_guide/index_providers.rst`. Regenerate it with

```bash
cd "$QP_ROOT"/docs/source && python3 auto_generate.py
```

  This reads every module's `IRPF90_man/`, so the tree must be **fully
  built** first: on a partial build it aborts with "you did not run ninja at
  the root".
- **Before committing a change under `src/`, run the docs gate** — CI
  regenerates these pages after the build and fails when they differ:

```bash
"$QP_ROOT"/scripts/compilation/check_docs_sync.sh
```

  Exit 0 in sync, 1 stale (it prints the diff and leaves the regenerated
  pages in the working tree: `git add docs/source`), 2 could not run (tree
  not built, `python3-docopt` missing). A change that adds or retypes a
  provider, edits a module `README.rst` or moves the module graph always
  needs it. Install it as a `pre-commit` hook once per clone:

```bash
cd "$QP_ROOT" && git config core.hooksPath scripts/git-hooks
```

  One commit can bypass it with `QP_SKIP_DOCS_HOOK=1 git commit ...`, but
  the CI check still runs.

## References (for the linter)

- `AGENTS.md`
- `src/.gitignore`
- `docs/source/programmers_guide/programming.rst`
- `docs/source/programmers_guide/conventions.rst`
- `docs/source/programmers_guide/ezfio.rst`
- `docs/source/programmers_guide/new_ks.rst`
- `docs/source/programmers_guide/plugins.rst`
- `docs/source/programmers_guide/qp_test.rst`
- `docs/source/programmers_guide/rust_tooling.rst`
- `docs/source/users_guide/qp_plugins.rst`
- `src/README.rst`
- `GITHUB.md`
- `RELEASE_NOTES.org`
- `tests/bats/common.bats.sh`
- `scripts/module/module_handler.py`
- `scripts/rag/qp_rag.py`
