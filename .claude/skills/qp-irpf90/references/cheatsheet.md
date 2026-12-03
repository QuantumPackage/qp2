# IRPF90 cheat sheet (QP3)

One line per directive. The source column is where the semantics is
written down; `irpf90(1)` is `external/irpf90/man/man1/irpf90.1.gz`.

| directive | meaning | source |
|---|---|---|
| `BEGIN_PROVIDER [ type, name ]` | scalar provider | AGENTS.md §5 |
| `BEGIN_PROVIDER [ type, name, (dims) ]` | array provider, Fortran dimensions | AGENTS.md §5 |
| `END_PROVIDER` | closes a provider; the body is the computation | AGENTS.md §5 |
| `BEGIN_DOC` / `END_DOC` | documentation block; LaTeX between `$…$`; required on every provider, subroutine and function | `conventions.rst` |
| `PROVIDE name` | force the entity to be computed now; mandatory at the top of a routine before an array provider | AGENTS.md §5 |
| `TOUCH name` | the entity was written by side effect: mark dependents stale and re-provide them in the current scope | AGENTS.md §5 |
| `SOFT_TOUCH name` | like `TOUCH`, but defer the recomputation (nothing later in the routine reads them) | AGENTS.md §5 |
| `FREE name` | release the memory of a provider | AGENTS.md §5 |
| `ASSERT(cond)` | compiled only when `irpf90 -a` is passed, i.e. when the config has `--assert`; otherwise silently removed | AGENTS.md §5; `irpf90(1)` `-a` |
| `IRP_IF NAME` / `IRP_ELSE` / `IRP_ENDIF` | conditional source selection; `-D NAME` defines one | AGENTS.md §5; `irpf90(1)` `-D` |
| `BEGIN_SHELL` / `END_SHELL` | the shell command's output becomes source; expanded per module view | `src/perturbation/perturbation.irp.f` |
| `BEGIN_TEMPLATE` … `SUBST [ A, B ]` … `END_TEMPLATE` | unroll the block once per substitution; data lines end with `;;` | AGENTS.md §5 |
| `*.template.f` with `$subroutine` | codelet template instantiated by the `.irp.f` that includes it | AGENTS.md §5 |

## Command-line options worth knowing

`irpf90` is invoked by the build with the flags of the compilation
config; these are the options a developer uses by hand for debugging.

| option | effect |
|---|---|
| `-a`, `--assert` | keep `ASSERT` statements (absent: remove them) |
| `-I`, `--include` | include directory (the build passes one per needed module) |
| `-t`, `--touch` | print which entities are touched when the given variable is touched |
| `-p`, `--preprocess` | print the preprocessed file — the way to debug a `BEGIN_SHELL` block |
| `-d`, `--debug` | print entry/exit of every routine with its CPU time |
| `-m`, `--memory` | print memory allocations and deallocations |
| `-z`, `--openmp` | activate OpenMP handling |
| `-l`, `--align` | align arrays (`--align=32` in the QP configs) |
| `-j`, `--ninja` | generate a ninja build instead of make |
| `-D`, `--define` | define a name for `IRP_IF` |
| `-v`, `--version` | print the irpf90 version |
