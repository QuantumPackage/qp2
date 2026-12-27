---
name: qp-irpf90
description: >-
  Write and debug IRPF90 Fortran for QP3 — providers, PROVIDE,
  TOUCH/SOFT_TOUCH, FREE, ASSERT, templates, IRP_IF, generated-code
  debugging and the classic traps. Use when writing or reviewing `.irp.f`
  code or when an IRPF90 build error must be understood.
---
<!-- verified: 2026-12-27 @ fb820b3b460c56ef9ef6356f8619db62672a1f69 by scemama -->

## Version check
This skill targets the QP3 development tree (branch `qp3`).
Run `cat "$QP_ROOT/VERSION"` and `git -C "$QP_ROOT" branch --show-current`.
If the branch is not `qp3` (or a later QP 3 release branch), or the
VERSION major is not 3 once a 3.x release exists, say so and verify
every command against that tree's `AGENTS.md` before acting.

## What it is

IRPF90 is the Fortran code generator QP3 is written in; the pinned copy is
the submodule `external/irpf90`. You do not call it: the per-module build
rule runs `irpf90 -I <needed modules> $IRPF90_FLAGS`, with the flags of the
compilation config in use (`config/*.cfg`, e.g. `--align=32`; the debug and
travis configs add `--assert`). Never hardcode the flags.

Authority for syntax, in this order:

1. the submodule's own documentation when it is initialized — note that
   `external/irpf90/man/irpf90.rst` documents the **command-line options**
   only, not the directives;
2. AGENTS.md §5 (the QP3 semantics) and
   `docs/source/programmers_guide/conventions.rst` (the enforced style);
3. `docs/source/programmers_guide/programming.rst` (architecture).

Never run `./configure` to fetch the submodule (AGENTS.md §1).

## Canonical pattern

A provider is a lazily computed entity. Declare it with `BEGIN_PROVIDER`,
document it with `BEGIN_DOC`, compute it, close with `END_PROVIDER`. This
one is complete and self-contained — no entity outside the file:

```fortran
BEGIN_PROVIDER [ double precision, square_table, (3) ]
  implicit none
  BEGIN_DOC
  ! Squares of the integers 1 to 3: $t_i = i^2$.
  END_DOC
  integer :: i
  do i = 1, 3
    square_table(i) = dble(i*i)
  end do
END_PROVIDER
```

A program may read it, in **another** file of the same module (a provider
and a main program never share a file — `conventions.rst`):

```fortran
program print_square_table
  implicit none
  BEGIN_DOC
  ! Print the squares computed by the provider square_table.
  END_DOC
  integer :: i
  PROVIDE square_table
  do i = 1, 3
    print *, i, square_table(i)
  end do
end
```

Subroutines and functions are plain Fortran with a `BEGIN_DOC`/`END_DOC`
block; there is no `BEGIN_SUBROUTINE` in this tree. Scalars are declared in
the bracket list without dimensions: `BEGIN_PROVIDER [ integer, my_int ]`.

## Semantics that bite

- **Laziness.** An entity is computed exactly when it is first used. An
  entity nobody references is never computed — a `print` of a value that
  looks stale usually means the provider never ran.
- **`PROVIDE name`** at the top of a routine is mandatory before using an
  array provider; forgetting it gives wrong or stale values, not a compile
  error (AGENTS.md §5, §12).
- **`TOUCH x`** after assigning `x` by hand (outside its provider) marks
  everything that depends on `x` as stale and re-provides the entities in
  the current scope.
- **`SOFT_TOUCH x`** does the same but defers the recomputation; use it when
  nothing later in the routine uses those entities. The usual pattern:

```fortran
read_wf = .True.
SOFT_TOUCH read_wf
```

- **`FREE x`** releases the memory of a provider (big buffers). It is only
  the release: the entity is re-provided when it is read again. A warning
  about freeing inside an iteration is a known QP-era trap, still a draft
  here — see `references/errors.md`.
- **`ASSERT(cond)`** is compiled in only when `irpf90 -a` is passed, i.e.
  when the compilation config carries `--assert` (`*debug*.cfg`,
  `travis.cfg`). In a normal build the assertions are silently removed: do
  not rely on them for control flow.
- **`IRP_IF`, `IRP_ELSE`, `IRP_ENDIF`** are preprocessor conditionals
  (`-D NAME` defines one). `IRP_IF MACOS` is the block in use; in-tree
  examples are `src/utils/memory.irp.f` and `src/ezfio_files/ezfio.irp.f`.
- **`BEGIN_SHELL` … `END_SHELL`** embeds a shell command whose output
  becomes source; it is expanded per module, so the same file can differ
  between module views (`src/perturbation/perturbation.irp.f`).

Style rules that the build does not forgive silently: no tabs, ≤80 columns,
single-quoted strings, `BEGIN_DOC` on every provider/subroutine/function,
LaTeX between `$…$` inside doc blocks, and the program name equal to the
file basename (`conventions.rst`).

Long generated lines are normal: IRPF90 emits `! file: line` comments and
very long statements, which is why `-ffree-line-length-none` is mandatory
and why a `!` must never appear inside a string literal (AGENTS.md §12).

## Templates

Two different mechanisms, both in use:

1. **`*.template.f` codelet templates** — `$subroutine`, `$dtype`-style
   placeholders, instantiated by the `.irp.f` that includes the template.
   In-tree examples: `src/determinants/h_apply.template.f`,
   `src/perturbation/perturbation.template.f`.
2. **`BEGIN_TEMPLATE … SUBST [ A, B ]` … `END_TEMPLATE`** inside a
   `.irp.f` — unrolls a block once per substitution list, with `$A`/`$B`
   replaced. The data lines end with `;;`. In-tree example:
   `src/cipsi/selection.irp.f`.

Use the first for a family of routines differing in name and type, the
second for a family of array operations differing in indices.

## Debugging

1. Read the `.irp.f` line first — the error is almost always in the source,
   not in the generated code.
2. Read the generated Fortran in `IRPF90_temp/` **read-only**: it is build
   output and disappears on the next build. It is the ground truth for what
   the compiler saw.
3. Tools, from inside a module directory (the first two are build
   outputs of the module, so they exist after a build):

```bash
irpf90_entities
irpman mo_num
irpf90 -t mo_num
irpf90 -p electrons.irp.f
```

`irpf90_entities` prints the table `file : type :: name (dims)` of every
provider compiled in the module; `irpman <entity>` opens the documentation
block; `irpf90 -t <entity>` prints what breaks when the entity is touched;
`irpf90 -p` prints the preprocessed file, which is what you want when a
`BEGIN_SHELL` block misbehaves. `tags` is generated for editor navigation.

## Anti-patterns

Three traps that bit the QP2 era and are **not yet re-proven on QP3**; they
are kept as drafts in `references/errors.md`:

- a guard at the top of a procedure body does not prevent a provider from
  being hoisted to the procedure entry — split a dispatcher (whose body
  names no provider) from the callee that does;
- an `interface` block declaring a `function` inside a provider trips the
  parser;
- a program file named after a module the module NEEDs aborts the build on
  a duplicate target.

Treat them as hypotheses until reproduced on this tree.

## Reference files

- `references/cheatsheet.md` — one line per directive, each pointing at
  AGENTS.md §5 or `conventions.rst`.
- `references/errors.md` — error or symptom → cause → fix, drafts flagged.

## References (for the linter)

- `AGENTS.md`
- `docs/source/programmers_guide/conventions.rst`
- `docs/source/programmers_guide/programming.rst`
- `docs/source/programmers_guide/ezfio.rst`
- `external/irpf90/man/irpf90.rst`
- `external/irpf90/README.md`
- `src/cipsi/selection.irp.f`
- `src/determinants/h_apply.template.f`
- `src/perturbation/perturbation.irp.f`
- `src/utils/memory.irp.f`
- `src/ezfio_files/ezfio.irp.f`
- `src/utils/constants.include.F`
