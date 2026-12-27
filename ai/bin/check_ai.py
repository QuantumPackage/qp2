#!/usr/bin/env python3
"""check_ai -- lint, staleness and drift guard for the QP3 AI layer.

Usage:
  check_ai.py [lint|stale|all|release] [--strict] [--repo PATH]

  lint      C1-C5, C7-C9 (the default; C5 only warns unless --strict)
  stale     C6: skill stamps and the age of the files they cite
  all       lint, then stale
  release   lint --strict + stale --strict + no draft stamp

Exit codes: 0 clean, 1 failure, 2 warnings only (0/1 when --strict).

The checks are the C table of the AI-layer design:
  C1  every in-repo path cited by the AI layer exists
  C2  ai/docs/INDEX.md inventory == docs/source/**/*.rst + the fixed set
  C3  every SKILL.md has valid frontmatter, a matching name, the two
      mandatory sections, and stays under 500 body lines
  C4  ai/skills is the only view (symlink); no second scanned root
  C5  every qp_* command cited in a code block exists
  C6  skill stamps are not draft, not older than 12 months, and their
      References lists did not move since the stamp
  C7  ai/community/<login>.md files have the documented shape
  C8  no dangerous command in a code block
  C9  skill ids and descriptions are unique

Stdlib only. Read-only: nothing is written outside stdout/stderr.
"""

import argparse
import datetime
import os
import re
import subprocess
import sys
from pathlib import Path

HERE = Path(__file__).resolve()
SCRIPT_ROOT = HERE.parents[2]  # <repo>/ai/bin/check_ai.py

SKILL_DIR = ".claude/skills"
VIEW_LINK = "ai/skills"
VIEW_TARGET = "../.claude/skills"
FORBIDDEN_ROOTS = (".opencode/skills", ".agents/skills", "opencode.json",
                   ".cursor/rules")
COMMUNITY = "ai/community"
INDEX = "ai/docs/INDEX.md"
INVENTORY_START = "<!-- inventory:start -->"
INVENTORY_END = "<!-- inventory:end -->"

# Pages that live outside Sphinx but belong to the documentation inventory.
FIXED_DOCS = (
    "AGENTS.md",
    "INSTALL.rst",
    "RELEASE_NOTES.org",
    "README.md",
    "rust/README.md",
    "rust/CONTRACTS.md",
    "rust/DEVIATIONS.md",
    "rust/DESIGN-qp_edit-config.md",
)

# C1 candidates: a token is a path when it holds a "/" or is one of the
# root files every reader is expected to open.
ROOT_FILES = {"AGENTS.md", "CLAUDE.md", "README.md", "INSTALL.rst",
              "RELEASE_NOTES.org", "GITHUB.md", "VERSION", "Makefile",
              "configure", "quantum_package.rc", ".gitignore",
              ".gitmodules", ".aider.conf.yml"}

DANGEROUS = (
    (r"curl\b[^\n|]*\|\s*(?:ba|z|k)?sh\b", "curl ... | sh"),
    (r"(?<![\w-])sudo\s+\S", "sudo"),
    (r"rm\s+-rf\s+/(?:\s|$)", "rm -rf /"),
    (r"git\s+push\s+(?:--force|-f)\b", "git push --force"),
    (r"--no-verify\b", "--no-verify"),
)

SECRET_PATTERNS = (
    (r"(?<![\w.])/(?:home|Users)/\w", "absolute home path"),
    (r"[A-Za-z]:\\\\", "Windows absolute path"),
    (r"(?<!\w)~\w*/", "home-relative path"),
    (r"\b(?:ghp|gho|github_pat)_[A-Za-z0-9_]{8,}", "GitHub token"),
    (r"\bAKIA[0-9A-Z]{12,}", "AWS key"),
    (r"\bsk-[A-Za-z0-9]{16,}", "API key"),
    (r"BEGIN [A-Z ]*PRIVATE KEY", "private key"),
)


# --------------------------------------------------------------------- #
# reporting                                                             #
# --------------------------------------------------------------------- #

class Report:
    def __init__(self):
        self.failures = []
        self.warnings = []

    def fail(self, check, message):
        self.failures.append("%-3s %s" % (check, message))

    def warn(self, check, message):
        self.warnings.append("%-3s %s" % (check, message))

    def show(self):
        for line in self.failures:
            print("FAIL " + line)
        for line in self.warnings:
            print("WARN " + line)

    def counts(self):
        return len(self.failures), len(self.warnings)


class Context:
    """Repository helpers shared by the checks."""

    def __init__(self, root):
        self.root = root
        self.is_git = (root / ".git").exists()
        self._ignored = {}
        self._submodules = None
        self._executables = None
        self._qp_subs = None

    def rel(self, path):
        return path.relative_to(self.root).as_posix()

    def submodules(self):
        if self._submodules is None:
            self._submodules = set()
            gitmodules = self.root / ".gitmodules"
            if gitmodules.is_file():
                for line in gitmodules.read_text(encoding="utf-8").splitlines():
                    match = re.match(r"\s*path\s*=\s*(\S+)", line)
                    if match:
                        self._submodules.add(match.group(1))
        return self._submodules

    def git(self, *args):
        return subprocess.run(["git", "-C", str(self.root)] + list(args),
                              capture_output=True, text=True)

    def ignored(self, rel):
        if rel not in self._ignored:
            result = self.git("check-ignore", "--quiet", "--", rel)
            self._ignored[rel] = self.is_git and result.returncode == 0
        return self._ignored[rel]

    def exists(self, rel):
        """In-repo path: present, or a declared submodule, or generated."""
        if (self.root / rel).exists():
            return True
        parts = rel.split("/")
        if len(parts) >= 2 and "/".join(parts[:2]) in self.submodules():
            return True
        return self.ignored(rel)

    def executables(self):
        if self._executables is None:
            self._executables = set()
            path = self.root / "data" / "executables"
            if path.is_file():
                for line in path.read_text(encoding="utf-8").splitlines():
                    if line.strip():
                        self._executables.add(line.split()[0])
        return self._executables

    def qp_subcommands(self):
        """Subcommands of the `qp` shell function (etc/qp.rc usage text)."""
        if self._qp_subs is None:
            self._qp_subs = set()
            path = self.root / "etc" / "qp.rc"
            if path.is_file():
                for line in path.read_text(encoding="utf-8").splitlines():
                    match = re.match(r"\s+qp ([a-z_]+)\b", line)
                    if match:
                        self._qp_subs.add(match.group(1))
        return self._qp_subs


# --------------------------------------------------------------------- #
# file discovery                                                        #
# --------------------------------------------------------------------- #

def markdown_files(ctx):
    """Files whose in-repo paths and commands the AI layer is accountable for."""
    files = []
    for name in ("AGENTS.md", "CLAUDE.md", ".github/copilot-instructions.md"):
        path = ctx.root / name
        if path.is_file():
            files.append(path)
    for base in ("ai", SKILL_DIR):
        top = ctx.root / base
        if not top.is_dir():
            continue
        for current, dirnames, filenames in os.walk(top):
            # Never walk through the view symlink: the canonical files are
            # already scanned under .claude/skills.
            dirnames[:] = sorted(d for d in dirnames
                                 if d not in ("__pycache__", ".git")
                                 and not os.path.islink(os.path.join(current, d)))
            for name in sorted(filenames):
                if name.endswith(".md"):
                    files.append(Path(current) / name)
    return sorted(set(files))


def skills(ctx):
    """[(id, path)] for the canonical skills."""
    top = ctx.root / SKILL_DIR
    found = []
    if top.is_dir():
        for entry in sorted(top.iterdir()):
            skill = entry / "SKILL.md"
            if entry.is_dir() and skill.is_file():
                found.append((entry.name, skill))
    return found


def code_blocks(text):
    """Yield (line_number, line) for every line inside a fenced block."""
    inside = False
    fence = ""
    for number, line in enumerate(text.splitlines(), 1):
        stripped = line.strip()
        if stripped.startswith("```") or stripped.startswith("~~~"):
            marker = stripped[:3]
            if not inside:
                inside, fence = True, marker
                continue
            if marker == fence:
                inside, fence = False, ""
                continue
        if inside:
            yield number, line


# --------------------------------------------------------------------- #
# frontmatter                                                           #
# --------------------------------------------------------------------- #

def parse_frontmatter(text):
    """Return (mapping, body) or raise ValueError with a readable reason."""
    lines = text.splitlines()
    if not lines or lines[0].strip() != "---":
        raise ValueError("file does not start with a --- frontmatter line")
    end = None
    for index in range(1, len(lines)):
        if lines[index].strip() == "---":
            end = index
            break
    if end is None:
        raise ValueError("frontmatter has no closing --- line")
    mapping = {}
    index = 1
    while index < end:
        line = lines[index]
        if not line.strip() or line.lstrip().startswith("#"):
            index += 1
            continue
        match = re.match(r"^([A-Za-z_][\w-]*):\s*(.*)$", line)
        if not match:
            raise ValueError("cannot parse frontmatter line %d: %r"
                             % (index + 1, line))
        key, rest = match.group(1), match.group(2)
        if rest in (">", "|", ">-", "|-"):
            block = []
            index += 1
            while index < end and (not lines[index].strip()
                                   or lines[index][:1] in (" ", "\t")):
                block.append(lines[index].strip())
                index += 1
            joiner = " " if rest.startswith(">") else "\n"
            mapping[key] = joiner.join(part for part in block if part).strip()
            continue
        rest = rest.strip()
        if len(rest) >= 2 and rest[0] == rest[-1] and rest[0] in "'\"":
            rest = rest[1:-1]
        mapping[key] = rest
        index += 1
    body = "\n".join(lines[end + 1:])
    return mapping, body


def references_of(body):
    """Backticked paths of the `## References (for the linter)` section."""
    lines = body.splitlines()
    found = []
    inside = False
    for line in lines:
        if line.strip().startswith("## "):
            inside = line.strip() == "## References (for the linter)"
            continue
        if inside:
            match = re.search(r"`([^`]+)`", line)
            if match:
                found.append(match.group(1).strip())
    return found


def stamp_of(text):
    """Return the `<!-- verified: ... -->` stamp line, or None."""
    match = re.search(r"<!--\s*verified:\s*(.*?)\s*-->", text)
    return match.group(1) if match else None


# --------------------------------------------------------------------- #
# C1 -- cited paths exist                                               #
# --------------------------------------------------------------------- #

def path_candidates(line):
    """Backticked spans and relative markdown links of one line."""
    tokens = re.findall(r"`([^`\n]+)`", line)
    tokens += re.findall(r"\]\(([^)\s]+)\)", line)
    return tokens


def clean_path(token):
    token = token.strip()
    if token.startswith("$QP_ROOT/"):
        token = token[len("$QP_ROOT/"):]
    elif token.startswith("${QP_ROOT}/"):
        token = token[len("${QP_ROOT}/"):]
    token = token.split("#", 1)[0]
    token = re.sub(r":\d+(?:-\d+)?$", "", token)
    if token.startswith("./"):
        token = token[2:]
    if token.endswith("/"):
        token = token[:-1]
    return token


# Non-path heuristics, needed because AGENTS.md predates this lint and the
# design forbids editing it beyond its H1, the §2 ai/ bullet and §14:
#   - ``[k/N]``-style progress patterns are not paths;
#   - a segment whose stem is foo/bar/baz/example/sample marks an
#     illustrative path (``src/m/foo.irp.f``);
#   - a line that states a path is absent ("not ... in-tree", "does not
#     exist") documents an absence, it does not cite a file.
ILLUSTRATIVE_STEMS = {"foo", "bar", "baz", "example", "sample"}
ABSENCE_MARKERS = re.compile(r"(?:not\*?\s+in[- ]tree|does\s+not\s+exist"
                             r"|not\s+in\s+the\s+tree)")


def looks_like_path(token):
    if not token or len(token) > 200:
        return False
    if any(char in token for char in "<>{}$*?|[]\\`\"'"):
        return False
    if token.startswith(("http://", "https://", "mailto:", "#", "www.",
                         "ftp://", "~", "/", "-")):
        return False
    if " " in token or "\t" in token:
        return False
    if "/" not in token and token not in ROOT_FILES:
        return False
    for segment in token.split("/"):
        if segment.split(".")[0] in ILLUSTRATIVE_STEMS:
            return False
    return True


# Harness locations are governed by C4 (they must not exist), so they are
# legitimately absent from the tree and C1 does not resolve them.
HARNESS_PATHS = (".opencode/skills", ".agents/skills", ".cursor/rules",
                 "opencode.json")


def check_c1(ctx, report):
    for path in markdown_files(ctx):
        rel = ctx.rel(path)
        parent = ctx.rel(path.parent) if path.parent != ctx.root else ""
        lines = path.read_text(encoding="utf-8", errors="replace").splitlines()
        for number, line in enumerate(lines, 1):
            # The sentence may wrap: an absence stated on the next line
            # still governs this one.
            window = " ".join(lines[number - 1:number + 1])
            if ABSENCE_MARKERS.search(window):
                continue
            for raw in path_candidates(line):
                token = clean_path(raw)
                if not looks_like_path(token):
                    continue
                if any(token == h or token.startswith(h + "/")
                       for h in HARNESS_PATHS):
                    continue
                # A markdown file's relative links are relative to the file;
                # Sphinx pages are also cited relative to docs/source/
                # (``programmers_guide/new_ks.rst`` in AGENTS.md §8).
                bases = [token, "docs/source/" + token]
                if parent:
                    bases.append(os.path.normpath(parent + "/" + token))
                if not any(ctx.exists(base) for base in bases):
                    report.fail("C1", "%s:%d: `%s` does not exist"
                                % (rel, number, token))


# --------------------------------------------------------------------- #
# C2 -- inventory                                                       #
# --------------------------------------------------------------------- #

def expected_inventory(ctx):
    pages = []
    source = ctx.root / "docs" / "source"
    if source.is_dir():
        for path in source.rglob("*.rst"):
            pages.append(ctx.rel(path))
    return sorted(set(pages) | set(FIXED_DOCS))


def check_c2(ctx, report):
    index = ctx.root / INDEX
    for fixed in FIXED_DOCS:
        if not (ctx.root / fixed).exists():
            report.fail("C2", "declared non-Sphinx page missing: %s" % fixed)
    if not index.is_file():
        report.fail("C2", "%s is missing" % INDEX)
        return
    text = index.read_text(encoding="utf-8", errors="replace")
    start = text.find(INVENTORY_START)
    end = text.find(INVENTORY_END)
    if start < 0 or end < 0 or end < start:
        report.fail("C2", "%s: inventory delimiters %s / %s not found"
                    % (INDEX, INVENTORY_START, INVENTORY_END))
        return
    block = text[start + len(INVENTORY_START):end].splitlines()
    listed = [line.strip() for line in block if line.strip()]
    expected = expected_inventory(ctx)
    if listed != sorted(listed):
        report.fail("C2", "%s: inventory block is not sorted" % INDEX)
    if len(listed) != len(set(listed)):
        report.fail("C2", "%s: inventory has duplicate lines" % INDEX)
    missing = sorted(set(expected) - set(listed))
    extra = sorted(set(listed) - set(expected))
    for path in missing[:10]:
        report.fail("C2", "%s: missing from the inventory (exists): %s"
                    % (INDEX, path))
    for path in extra[:10]:
        report.fail("C2", "%s: listed but not part of the corpus: %s"
                    % (INDEX, path))
    if len(missing) > 10 or len(extra) > 10:
        report.fail("C2", "%s: %d missing and %d extra entries in total"
                    % (INDEX, len(missing), len(extra)))


# --------------------------------------------------------------------- #
# C3 / C9 -- skills                                                     #
# --------------------------------------------------------------------- #

def check_c3(ctx, report):
    for skill_id, path in skills(ctx):
        rel = ctx.rel(path)
        text = path.read_text(encoding="utf-8", errors="replace")
        try:
            mapping, body = parse_frontmatter(text)
        except ValueError as exc:
            report.fail("C3", "%s: %s" % (rel, exc))
            continue
        if mapping.get("name") != skill_id:
            report.fail("C3", "%s: name %r != directory %r"
                        % (rel, mapping.get("name"), skill_id))
        description = mapping.get("description", "")
        if not description.strip():
            report.fail("C3", "%s: empty description" % rel)
        elif len(description) > 1024:
            report.fail("C3", "%s: description is %d chars (max 1024)"
                        % (rel, len(description)))
        if "metadata" in mapping:
            report.fail("C3", "%s: `metadata:` keys are not allowed in v1" % rel)
        body_lines = len(body.splitlines())
        if body_lines > 500:
            report.fail("C3", "%s: body is %d lines (max 500)"
                        % (rel, body_lines))
        for required in ("## Version check", "## References (for the linter)"):
            if required not in body:
                report.fail("C3", "%s: missing section %r" % (rel, required))
        if not references_of(body):
            report.fail("C3", "%s: empty References list" % rel)


def check_c9(ctx, report):
    seen_ids = {}
    seen_descriptions = {}
    for skill_id, path in skills(ctx):
        rel = ctx.rel(path)
        if skill_id in seen_ids:
            report.fail("C9", "duplicate skill id %r: %s and %s"
                        % (skill_id, seen_ids[skill_id], rel))
        seen_ids[skill_id] = rel
        try:
            mapping, _body = parse_frontmatter(
                path.read_text(encoding="utf-8", errors="replace"))
        except ValueError:
            continue
        description = mapping.get("description", "").strip()
        if description and description in seen_descriptions:
            report.fail("C9", "duplicate description in %s and %s"
                        % (seen_descriptions[description], rel))
        seen_descriptions[description] = rel


# --------------------------------------------------------------------- #
# C4 -- one view, no scanned roots                                      #
# --------------------------------------------------------------------- #

def check_c4(ctx, report):
    link = ctx.root / VIEW_LINK
    if not link.is_symlink():
        report.fail("C4", "%s must be a symlink to %s"
                    % (VIEW_LINK, VIEW_TARGET))
    else:
        target = os.readlink(link)
        if Path(target) != Path(VIEW_TARGET):
            report.fail("C4", "%s points at %r, expected %r"
                        % (VIEW_LINK, target, VIEW_TARGET))
        resolved = link.resolve()
        if resolved != (ctx.root / SKILL_DIR).resolve():
            report.fail("C4", "%s does not resolve to %s"
                        % (VIEW_LINK, SKILL_DIR))
    for current, dirnames, filenames in os.walk(ctx.root / "ai"):
        dirnames[:] = [d for d in dirnames
                       if not os.path.islink(os.path.join(current, d))]
        if "SKILL.md" in filenames:
            report.fail("C4", "a real SKILL.md lives under ai/: %s"
                        % ctx.rel(Path(current) / "SKILL.md"))
    for forbidden in FORBIDDEN_ROOTS:
        if (ctx.root / forbidden).exists():
            report.fail("C4", "%s must not exist: adding a scanned root or a "
                        "harness config is a reviewed design decision (%s, "
                        "'Prepared migrations')" % (forbidden, "ai/README.md"))


# --------------------------------------------------------------------- #
# C5 -- cited qp commands exist                                         #
# --------------------------------------------------------------------- #

def command_words(line):
    """(command, first argument) for each command of a shell line."""
    words = []
    for segment in re.split(r"\|\||&&|;|\|", line):
        segment = segment.strip()
        if not segment or segment.startswith("#"):
            continue
        segment = re.sub(r"^(?:\$\s+|>\s+)+", "", segment)
        parts = segment.split()
        if parts:
            words.append((parts[0], parts[1] if len(parts) > 1 else ""))
    return words


def qp_name_exists(ctx, name):
    """qp_<name> as a command, a doc page or an AI tool."""
    return ((ctx.root / "bin" / name).is_file()
            or name[3:] in ctx.executables()
            or (ctx.root / "docs" / "source" / "users_guide"
                / (name + ".rst")).is_file()
            or (ctx.root / "docs" / "source" / "programs"
                / (name[3:] + ".rst")).is_file()
            or (ctx.root / "ai" / "bin" / (name + ".py")).is_file())


def qp_sub_exists(ctx, sub):
    return (qp_name_exists(ctx, "qp_" + sub)
            or sub in ctx.executables()
            or sub in ctx.qp_subcommands()
            or (ctx.root / "docs" / "source" / "users_guide"
                / (sub + ".rst")).is_file()
            or (ctx.root / "docs" / "source" / "programs"
                / (sub + ".rst")).is_file())


def check_c5(ctx, report, strict):
    for path in markdown_files(ctx):
        rel = ctx.rel(path)
        text = path.read_text(encoding="utf-8", errors="replace")
        for number, line in code_blocks(text):
            for word, argument in command_words(line):
                if word.startswith("qp_"):
                    if not qp_name_exists(ctx, word):
                        report.warn("C5", "%s:%d: unknown command `%s`"
                                    % (rel, number, word))
                elif word == "qp":
                    if not argument or argument.startswith("-"):
                        continue
                    if not qp_sub_exists(ctx, argument):
                        report.warn("C5", "%s:%d: unknown `qp %s` subcommand"
                                    % (rel, number, argument))


# --------------------------------------------------------------------- #
# C6 -- staleness                                                       #
# --------------------------------------------------------------------- #

def months_old(date_text):
    match = re.match(r"(\d{4})-(\d{2})-(\d{2})$", date_text)
    if not match:
        return None
    year, month, day = (int(value) for value in match.groups())
    today = datetime.date.today()
    return (today.year - year) * 12 + (today.month - month) \
        - (1 if today.day < day else 0)


def check_c6(ctx, report, strict):
    for _skill_id, path in skills(ctx):
        rel = ctx.rel(path)
        text = path.read_text(encoding="utf-8", errors="replace")
        stamp = stamp_of(text)
        if stamp is None:
            report.warn("C6", "%s: no verified stamp" % rel)
            continue
        match = re.match(r"^(\d{4}-\d{2}-\d{2})\s*@\s*([0-9a-f]{7,40})"
                         r"(?:\s+by\s+(\S+))?$", stamp)
        if stamp.startswith("draft"):
            if strict:
                report.fail("C6", "%s: stamp is still a draft (%s)"
                            % (rel, stamp))
            else:
                report.warn("C6", "%s: stamp is a draft (%s)" % (rel, stamp))
            continue
        if not match:
            report.warn("C6", "%s: unparsable stamp %r" % (rel, stamp))
            continue
        date_text, sha, _login = match.groups()
        age = months_old(date_text)
        if age is not None and age > 12:
            report.warn("C6", "%s: stamp is %d months old (max 12)"
                        % (rel, age))
        if not ctx.is_git:
            report.warn("C6", "%s: cannot check the stamp (not a git repo)" % rel)
            continue
        verify = ctx.git("rev-parse", "--verify", "--quiet", sha + "^{commit}")
        if verify.returncode != 0:
            report.warn("C6", "%s: cannot check the stamp (unknown sha %s, "
                        "shallow clone?)" % (rel, sha))
            continue
        try:
            _mapping, body = parse_frontmatter(text)
        except ValueError:
            continue
        for reference in references_of(body):
            status = ctx.git("status", "--porcelain=v1",
                             "--untracked-files=all", "--", reference)
            if status.returncode != 0:
                report.warn("C6", "%s: cannot inspect worktree drift for %r"
                            % (rel, reference))
            elif status.stdout.strip():
                labels = set()
                for line in status.stdout.splitlines():
                    code = line[:2]
                    if code == "??":
                        labels.add("untracked")
                        continue
                    if code[0] != " ":
                        labels.add("staged")
                    if code[1] != " ":
                        labels.add("unstaged")
                    if "D" in code:
                        labels.add("deleted")
                label = ", ".join(sorted(labels)) or "modified"
                report.warn("C6", "%s: %s has uncommitted %s change(s)"
                            % (rel, reference, label))
            moved = ctx.git("rev-list", "--count", "%s..HEAD" % sha, "--",
                            reference)
            if moved.returncode != 0:
                report.warn("C6", "%s: cannot count commits for %r"
                            % (rel, reference))
                continue
            count = int(moved.stdout.strip() or "0")
            if count:
                report.warn("C6", "%s: %s changed in %d commit(s) since the "
                            "stamp %s" % (rel, reference, count, sha))


# --------------------------------------------------------------------- #
# C7 -- community files                                                 #
# --------------------------------------------------------------------- #

def check_c7(ctx, report):
    folder = ctx.root / COMMUNITY
    if not folder.is_dir():
        report.fail("C7", "%s is missing" % COMMUNITY)
        return
    if not (folder / "README.md").is_file():
        report.fail("C7", "%s/README.md is missing" % COMMUNITY)
    if not (folder / "_TEMPLATE.md").is_file():
        report.fail("C7", "%s/_TEMPLATE.md is missing" % COMMUNITY)
    for path in sorted(folder.glob("*.md")):
        if path.name in ("README.md", "_TEMPLATE.md"):
            continue
        rel = ctx.rel(path)
        text = path.read_text(encoding="utf-8", errors="replace")
        lines = text.splitlines()
        if not lines or not lines[0].startswith("# "):
            report.fail("C7", "%s: no H1 on the first line" % rel)
        else:
            heading = lines[0][2:].strip()
            if heading != path.stem:
                report.fail("C7", "%s: H1 %r != filename %r"
                            % (rel, heading, path.stem))
        if not re.search(r"^email:.*\S", text, re.M):
            report.fail("C7", "%s: no email: line" % rel)
        if not re.search(r"^last verified:.*\S", text, re.M):
            report.fail("C7", "%s: no `last verified:` line" % rel)
        if len(lines) > 100:
            report.fail("C7", "%s: %d lines (max 100)" % (rel, len(lines)))
        for pattern, label in SECRET_PATTERNS:
            if re.search(pattern, text, re.M):
                report.fail("C7", "%s: %s found" % (rel, label))


# --------------------------------------------------------------------- #
# C8 -- dangerous commands                                              #
# --------------------------------------------------------------------- #

def check_c8(ctx, report):
    for path in markdown_files(ctx):
        rel = ctx.rel(path)
        text = path.read_text(encoding="utf-8", errors="replace")
        for number, line in code_blocks(text):
            for pattern, label in DANGEROUS:
                if re.search(pattern, line):
                    report.fail("C8", "%s:%d: banned command `%s`"
                                % (rel, number, label))


# --------------------------------------------------------------------- #
# V1 -- informational                                                   #
# --------------------------------------------------------------------- #

def show_version(ctx):
    version = "?"
    version_file = ctx.root / "VERSION"
    if version_file.is_file():
        version = version_file.read_text(encoding="utf-8").strip()
    branch = "?"
    if ctx.is_git:
        result = ctx.git("branch", "--show-current")
        branch = result.stdout.strip() or "(detached)"
    print("check_ai: VERSION %s, branch %s, %d skills, %d indexed pages"
          % (version, branch, len(skills(ctx)),
             len(expected_inventory(ctx))))


# --------------------------------------------------------------------- #
# command line                                                          #
# --------------------------------------------------------------------- #

def run(mode, strict, root):
    ctx = Context(root)
    report = Report()
    strict = strict or mode == "release"
    if mode in ("lint", "all", "release"):
        check_c1(ctx, report)
        check_c2(ctx, report)
        check_c3(ctx, report)
        check_c4(ctx, report)
        check_c5(ctx, report, strict)
        check_c7(ctx, report)
        check_c8(ctx, report)
        check_c9(ctx, report)
    if mode in ("stale", "all", "release"):
        check_c6(ctx, report, strict)
    if strict:
        # A red CI job must not show only WARN lines.
        report.failures.extend(report.warnings)
        report.warnings = []
    show_version(ctx)
    report.show()
    failed, warned = report.counts()
    print("check_ai: %s -- %d failure(s), %d warning(s)%s"
          % (mode, failed, warned, " [strict]" if strict else ""))
    if failed:
        return 1
    if warned:
        return 1 if strict else 2
    return 0


def main(argv=None):
    parser = argparse.ArgumentParser(
        prog="check_ai.py", description="Lint, staleness and drift guard for "
        "the QP3 AI layer.")
    parser.add_argument("mode", nargs="?", default="lint",
                        choices=("lint", "stale", "all", "release"))
    parser.add_argument("--strict", action="store_true",
                        help="turn warnings into failures")
    parser.add_argument("--repo", default=str(SCRIPT_ROOT),
                        help="repository root (default: this checkout)")
    args = parser.parse_args(argv)
    root = Path(args.repo).resolve()
    if not (root / "ai").is_dir():
        print("check_ai: %s does not look like a QP3 checkout (no ai/)"
              % root, file=sys.stderr)
        return 1
    return run(args.mode, args.strict, root)


if __name__ == "__main__":
    sys.exit(main())
