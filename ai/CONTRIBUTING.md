# Contributing to the AI layer

## Where changes land

The QP3 working branch (currently `qp3`). Releases follow the git-flow
described in `GITHUB.md`; the AI layer does not get its own release
process.

## Branches and labels

- One skill (or one tool, or one check) per pull request. A PR that adds a
  skill and rewrites a second one is two PRs.
- Branch name: `ai/<skill-or-tool>-<topic>`.
- Labels: `ai`, plus `skill:<id>` for a skill change.

## Local checks (the same commands CI runs)

```bash
python3 ai/bin/check_ai.py lint
python3 ai/bin/check_ai.py stale --strict
python3 -m unittest discover -s ai/tests -t .
```

`lint` is the default mode. `stale` alone only warns; `--strict` makes a
stale stamp a failure, which is what the weekly CI job runs.

## Review

- **One AI maintainer** reviews any `ai/**` change (`.github/CODEOWNERS`).
- **A domain owner** reviews a new skill, or a technical rewrite of an
  existing one: the skill must match the code it describes, not the
  reviewer's memory of it.
- **A core maintainer** reviews an edit to `AGENTS.md` §1 or §14.
- Reviewers **run or spot-check the commands**, they do not only read the
  prose. A skill whose commands were not executed on the branch is not
  reviewed.

## PR checklist

Copy this list into the PR body:

- [ ] the stamp is bumped to the PR head commit (`<!-- verified: <date> @
      <sha> by <login> -->`);
- [ ] the References list names every file the skill rests on;
- [ ] pointers, not copies: no table copied out of `AGENTS.md` or a doc
      page;
- [ ] `ai/docs/INDEX.md` updated if a documentation page moved or was added
      (check C2 fails otherwise);
- [ ] one trigger test for a changed `description` (the sentence a harness
      matches on);
- [ ] no secret, no machine path, no dangerous command (check C8);
- [ ] no new scanned root and no harness config file (check C4).

## Release gate

```bash
python3 ai/bin/check_ai.py release --strict
```

`release` is `lint` + `stale --strict` + the inventory check + no `draft`
stamp. It must exit 0 before a release.

- Bump the stamp of the skills that were actually re-verified — not all of
  them.
- Add a line to `RELEASE_NOTES.org` only when a skill change is
  user-visible (a new skill, a changed command, a corrected fact a user
  would act on).
