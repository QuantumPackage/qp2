# Troubleshooting a QP3 run

Symptom → cause → fix. Every row is grounded in a file named in the last
column; when a row and the tree disagree, the tree wins.

| symptom | cause | fix | source |
|---|---|---|---|
| `qp: <dir> not found` | `qp set_file` was given a path that is not a directory | check the path; `qp set_file` only accepts an existing EZFIO directory | `etc/qp.rc` |
| `qp: create_ezfio failed (exit N)` | bad basis name, unreadable xyz, or a missing data file | read the message above it, then `qp create_ezfio -h` for the flags | `etc/qp.rc` |
| `qp set ...` hangs | the value was omitted and `qp set` is reading the value from stdin | give the value on the command line | `etc/qp.rc` usage |
| `qp get`/`qp set` print nothing or act on the wrong directory | `$EZFIO_FILE` is unset or stale in this shell | `qp set_file <ezfio>` first | `docs/source/programmers_guide/ezfio.rst` |
| numbers do not move when a keyword changes | the program never reads that keyword | look at the `input` block of the run's JSON: it lists the scalar EZFIO inputs the run actually read | `AGENTS.md` §9 |
| the JSON `input` object holds only `ezfio_files.ezfio_convention` | the per-module interfaces predate the generator | `rm src/*/ezfio_interface.irp.f` and rebuild (a build action; see the develop skill) | `AGENTS.md` §9, §12 |
| `qp_run <program>` cannot find the program | the binary is not built in this configuration (`data/executables` has no entry) | build the module that owns the program, then retry | `AGENTS.md` §3, §4 |
| results differ from a previous run with the same input | the EZFIO state was mutated in between (a run *is* a function of the state) | diff the EZFIO directory; rebuild a fresh EZFIO for reproducibility | `AGENTS.md` §12 |
| stdout has no line a script can parse | by design: stdout is the human summary | read `<EZFIO>/json/NNNNN.json` | `AGENTS.md` §9 |
| a run was interrupted and the JSON looks complete | each write replaces the document atomically (`.tmp` + rename) | that is the contract: the highest-numbered file is the complete state | `AGENTS.md` §9 |
| `qp edit` does not show the whole wave function | the editor displays the first 10 000 determinants only | inspect the EZFIO arrays directly if you need more | `docs/source/users_guide/qp_edit.rst` |
| `qp_test` fails before running anything | the tests call the CLI tools end to end, so the tools must be built first | build the tree (or at least the Rust tool layer), then rerun | `docs/source/programmers_guide/qp_test.rst` |
| a bats test fails on a float | comparison helper mismatch | use `eq` from `tests/bats/common.bats.sh`; run one test with `qp_test <name>` | `docs/source/programmers_guide/qp_test.rst`, `tests/bats/common.bats.sh` |
| `module_handler` aborts on an unresolved NEED | `src/gpu_arch` is missing (a configure-created symlink) | let the maintainer recreate it (`./configure -g none`) or link it by hand as AGENTS.md §12 describes | `AGENTS.md` §12 |
| CIPSI stops earlier than expected | a stopping criterion other than `n_det_max` fired (`pt2_max`, `variance_max`, `correlation_energy_ratio_max`) | read the final iteration of the JSON `history` to see which criterion bound | `AGENTS.md` §8, §9 |
| a restarted CIPSI run starts from scratch | `determinants read_wf` is false | `qp set determinants read_wf true`, then rerun | `docs/source/users_guide/quickstart.rst` |
