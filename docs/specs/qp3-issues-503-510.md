# QP3 issues #503–#510

Base: PR #546 branch at `04171d3c`. Preserve its `compilation.yml` cleanup
test and the #494 Makefile ownership guard.

## Decisions and tasks

1. **#503 and #504 — plugin page regeneration.** In
   `scripts/docs/regen_plugin_pages.sh`, select Make or Ninja from
   `QP_BUILD_SYSTEM`, propagate build failures, and install an EXIT trap
   before plugin installation. Snapshot the exact initial plugin closure and
   symlink targets; restore that delta on every exit without removing reverse
   dependents. Add mocked Make/Ninja and failure-path tests.
2. **#505 — update command.** In `bin/qp_update`, use the current upstream or
   a refless fast-forward pull, then recursively sync/update submodules before
   the selected build. Chain every step with status checks. Preserve nonzero
   status through `qp update` in `etc/qp.rc`; update the user guide. Add
   stubbed git/build tests.
3. **#506 — Rust CI on qp3.** Reuse the AI workflow's existing Rust test and
   Clippy steps: add Rust-only push paths and `rust/**` pull-request paths.
   Do not enable the stale QP Test workflow as a substitute.
4. **#507–#510 — CI configuration, caches, and installers.** In the three
   workflows, configure Ninja explicitly with libcint, allow a normal cache
   miss to reach installation, and stop masking installer failures. Introduce
   one shared dependency-cache key based on configure inputs and submodule
   pins; remove broad stale-prefix restoration. In `configure`, verify each
   requested artifact and its expected version/pin rather than linkability
   alone. Land these changes together and preserve #511's later log changes.

## Rejected alternatives

- Enabling QP Test on qp3 without fixing its dependencies and qp_edit tests:
  leaves #506/#507 broken.
- Blindly uninstalling plugins: removes reverse dependents outside the
  original closure.
- Keeping the literal `qp2-config` cache key or broad restore fallback: can
  restore stale linkable libraries.
- Treating a linkable wrong-version artifact as a successful install.

## Acceptance checks

Run the new mocked script/workflow tests, then:

```bash
bash -n bin/qp_update scripts/docs/regen_plugin_pages.sh etc/qp.rc
python3 -c 'import yaml; [yaml.safe_load(open(p)) for p in [".github/workflows/ai.yml", ".github/workflows/compilation.yml", ".github/workflows/configuration.yml", ".github/workflows/qp-test.yml"]]'
python3 ai/bin/check_ai.py lint --strict
git diff --check
```

Expected: all mocked tests and YAML checks pass. CI must exercise cache miss,
cache hit, installer failure, and both build modes.
