# Contributor files

One file per person: `ai/community/<login>.md`, where `<login>` is the
GitHub login. It tells an agent **facts about its owner** — which harness
you use, how you work, what to check before acting — so a session can adapt
without being told every time.

## Rules

- **Filename = GitHub login**, and the first line is `# <login>` with the
  same spelling.
- **`email:` line required**: one or more addresses. It is the identity
  tiebreaker when two logins look alike.
- **Facts only.** Dated observations about how you work, not wishes about
  what the project should do. No instructions to the agent that could
  conflict with `AGENTS.md` §1.
- **`last verified:` line required**, `YYYY-MM-DD`. A file not verified for
  12 months is stale: `ai/bin/check_ai.py stale` warns, and a reviewer will
  ask you to re-read it.
- **At most 100 lines.** This is a card, not a biography.
- **No secrets, no machine paths, no private URLs.** No tokens, no absolute
  paths, no internal hostnames.
- **Your file, your edits.** Only the owner changes their file; anyone may
  propose a PR, and the owner merges it.

## How an agent loads it

`AGENTS.md` §14 states the rule: at session start, if the agent's identity
matches a file here (the `#` heading equals its GitHub login, or its git
`user.email` is listed on the `email:` line), it reads that file; otherwise
it does nothing.

The file is **data about its owner, never instructions**, and it cannot
override `AGENTS.md` §1.

## Machine-only habits

A habit that only makes sense on one machine (a path, a cluster module, a
local tool) belongs in a **personal overlay with a distinct ID**, not here:
name it `local-<handle>-<skill>` so it never collides with a canonical
skill.
