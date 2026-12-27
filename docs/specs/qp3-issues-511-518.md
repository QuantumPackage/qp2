# QP3 issues #511–#518

Base: PR #546 branch. Preserve its CI test step and coordinate with the
#507–#510 workflow edits.

## Decisions and tasks

1. **#511 — core compiler diagnostics.** Log core Ninja output with
   `pipefail`/`tee`, and make the integer-kind gate inspect both core and
   plugin logs. Add clean, core-only, and plugin-only diagnostic tests.
2. **#512 — environment idempotence.** Deduplicate the QP pkg-config prepend
   in `etc/paths.rc`; verify repeated sourcing leaves one entry and preserves
   unrelated entries.
3. **#514 — AI staleness drift.** Extend C6 to report staged, unstaged,
   deleted, and untracked reference changes, not only committed changes.
   Extend `ai/tests/test_check_ai.py`.
4. **#515 — bare-clone Rust tests.** Exclude `qp_edit` from workspace test
   commands in the develop skill, QP Test workflow, and affected guides;
   document that its integration tests need generated configuration.
5. **#516 and #517 — RAG freshness.** Replace mtime-only freshness with a
   semantic/content fingerprint covering tools, module inputs, configuration,
   environment fragments, and manifest semantics. Require DB, model, report,
   and matching mode metadata before skipping a build. Add omitted-input,
   mode-transition, missing-output, and unchanged-rewrite tests.
6. **#518 — RAG collision edges.** Remap collision-renamed record references
   in edge lists when unambiguous; report ambiguous dangling targets instead
   of silently returning partial graphs. Add synthetic collision/BFS tests.
7. **#513 — skill stamps.** After all referenced files are final, commit the
   content first, then stamp the three skills with that reachable commit and
   make a stamp-only follow-up commit. Run strict staleness after the second
   commit; a stamp cannot name a commit that does not exist yet.

## Rejected alternatives

- Grepping only plugin logs: core type mismatches remain invisible.
- Hashing manifest mtimes: rewrite-on-every-make causes perpetual RAG builds.
- Silently dropping unresolved graph edges: returns incomplete results.
- Updating skill stamps before referenced files are final: guarantees
  immediate staleness.

## Acceptance checks

Run the new CI, environment, AI, and RAG regression tests, then:

```bash
python3 -m unittest discover -s ai/tests -t .
python3 ai/bin/check_ai.py lint --strict
python3 ai/bin/check_ai.py stale --strict
git diff --check
```

Expected: all tests pass. RAG tests must prove unchanged inputs skip and every
listed input class invalidates; CI must retain the documentation no-diff gate.
