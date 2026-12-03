# QP3 development traps

`status` says how the row is known:

- **verified** — reproduced on this tree, with the command in the row;
- **draft** — QP2-era, not yet reproduced on QP3.

| trap | check | fix | status |
|---|---|---|---|
| a new module's `NEED`, `FC`, `FCFLAGS`, `LIB` are silently gitignored | `git check-ignore -v src/newmod/NEED` → `src/.gitignore:5:*/*` | `git add -f` those files; the trap hits the first commit of a module because `*/*` overrides the `!NEED` negation above it | verified |
| the executable is named after the file, not the `program` | `fci` lives in `fci.irp.f` and the binary is `fci` | name the file after the program | verified |
| `bin/` is gitignored | `git check-ignore -v bin/qp_example` | `git add -f bin/qp_example` | verified |
| `VERSION` looks like a mistake | `cat VERSION` → `3.0.0` | nothing: the release commit owns it; never bump it in a feature change | verified |
| generated files get committed | `git status --short` after a build | never `git add` `config/Makefile`, `config/build.ninja`, `irpf90.make`, `data/executables`, `data/qp_edit_config/`, `ezfio_interface.irp.f`, a per-module `Makefile`/`build.ninja` | verified |
| `grep -r src/<module>` reports code the module does not own | the module directory holds symlinks to every NEEDed module | `git grep` instead | verified |
| a build fails on an unresolved NEED for `gpu_arch` | `ls -l src/gpu_arch` | the symlink is created by `./configure -g none`; recreate it as AGENTS.md §12 describes | verified |
| the build aborts on a duplicate target | a `program` file is named after a module the module NEEDs | rename the program file | draft |
