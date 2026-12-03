# IRPF90 errors and classic traps

`status` says how the row is known:

- **verified** — the message or the behaviour is stated in a file of this
  tree, named in the last column;
- **<!-- draft --> draft** — carried over from the QP2 era, **not yet
  reproduced on QP3**. Do not assert it to a user as fact; reproduce it
  first, then drop the flag and bump the skill stamp.

| symptom | cause | fix | status | source |
|---|---|---|---|---|
| a value is wrong or stale, and the routine that reads it looks correct | an array provider is read without `PROVIDE` at the top of the routine | add `PROVIDE name`; there is no compile error for the omission | verified | AGENTS.md §5, §12 |
| an `ASSERT` never fires in a normal build | `ASSERT` is compiled only with `irpf90 -a` (`--assert`), which only the debug and travis configs carry | use the debug config, or do not rely on the assertion for control flow | verified | AGENTS.md §5 |
| `auto_generate.py` aborts while building the docs | it reads every module's `IRPF90_man/`, so a partial build is not enough | build the whole tree first | verified | AGENTS.md §10 |
| a guard at the top of a procedure does not prevent a provider from running | the provider is hoisted to the procedure entry, implicit or explicit | split a dispatcher whose body names no provider from the callee that does | <!-- draft --> draft | (QP2 era) |
| the parser rejects a provider that contains an `interface` block with a `function` | the generated declarations and the interface block collide | move the `function` out of the provider, or declare it in a separate module | <!-- draft --> draft | (QP2 era) |
| the build aborts on a duplicate target after adding a program | the program file is named after a module the module NEEDs | rename the program file so it does not collide with a needed module | <!-- draft --> draft | (QP2 era) |
| the next iteration of a loop reads a deallocated or stale array after `FREE` | `FREE` inside the loop body skips the re-provide check | free at the top level, outside the loop | <!-- draft --> draft | (QP2 era) |
