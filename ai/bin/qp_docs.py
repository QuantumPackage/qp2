#!/usr/bin/env python3
"""qp_docs -- full-text search over the QP3 documentation.

Usage:
  qp_docs.py search QUERY [-k N] [--json] [--kind docs|module-readme|all]
  qp_docs.py show PATH[:LINE] [-w W]
  qp_docs.py map
  qp_docs.py stats
  qp_docs.py [--rebuild] [--repo PATH] <subcommand> ...

`--rebuild` and `--repo PATH` are accepted anywhere on the command line.
Without `--repo`, the root is $QP_ROOT, then the repository holding this
script. The index lives in <root>/share/ai/qp_docs.db (`share/` is
gitignored, so the index is never committed).

Corpus: docs/source/**/*.rst, src/**/README.rst, INSTALL.rst, AGENTS.md,
RELEASE_NOTES.org, README.md, rust/*.md, src/json/*.md when present.
docs/build/ and .git/ are excluded.

Chunks are RST sections (underlined headings) and, for Markdown files,
ATX headings: the title path of a section is stored with every chunk, and
the chunk body is one paragraph group. The first line number of the chunk
is stored so hits can be shown in context.

The index is SQLite FTS5 over an external-content table (the shape of
scripts/rag/qp_rag.py; it is not imported, that tool depends on the build
manifest). The fingerprint covers each corpus file's kind, mtime and size,
plus the index schema and this tool's content: when any of them changes, the
index is rebuilt from scratch. A full rebuild of the QP3 documentation takes
about a second.

Stdlib only, Python 3.12+. No build, no ./configure, no network.
"""

import argparse
import hashlib
import json
import os
import re
import sqlite3
import sys
from pathlib import Path

HERE = Path(__file__).resolve()
SCRIPT_ROOT = HERE.parents[2]  # <repo>/ai/bin/qp_docs.py

DB_REL = Path("share") / "ai" / "qp_docs.db"

RST_ADORNMENTS = set("=-~^\"'`#*+:")
FIXED_DOCS = ("INSTALL.rst", "AGENTS.md", "RELEASE_NOTES.org", "README.md")
STOPWORDS = set(
    "the and for with from that this are was were can may have has had not "
    "its into over under per via within between more less also than then "
    "using used use uses new some such other".split()
)
SNIPPET_LEN = 200
DEFAULT_K = 5
INDEX_SCHEMA_VERSION = 1


class Failure(Exception):
    """A user-facing error: printed as `qp_docs: ...`, exit code 1."""


def fail(message):
    raise Failure(message)


# --------------------------------------------------------------------- #
# root, corpus, chunking                                                #
# --------------------------------------------------------------------- #

def resolve_root(option):
    """Return (root, db_path). --repo, then $QP_ROOT, then this repo."""
    if option:
        root = Path(option).resolve()
    elif os.environ.get("QP_ROOT"):
        root = Path(os.environ["QP_ROOT"]).resolve()
    else:
        root = SCRIPT_ROOT
    if not (root / "docs" / "source").is_dir():
        fail("bad root %s: no docs/source directory (use --repo)" % root)
    return root, root / DB_REL


def corpus_files(root):
    """Return [(absolute path, kind)] for the whole corpus, sorted."""
    found = []
    docs = root / "docs" / "source"
    if docs.is_dir():
        for path in sorted(docs.rglob("*.rst")):
            if "build" in path.relative_to(docs).parts:
                continue
            found.append((path, "docs"))
    src = root / "src"
    if src.is_dir():
        for path in sorted(src.rglob("README.rst")):
            if "IRPF90_temp" in path.parts:
                continue
            found.append((path, "module-readme"))
        for path in sorted((src / "json").glob("*.md")) if (src / "json").is_dir() else []:
            found.append((path, "docs"))
    for name in FIXED_DOCS:
        path = root / name
        if path.is_file():
            found.append((path, "docs"))
    rust = root / "rust"
    if rust.is_dir():
        for path in sorted(rust.glob("*.md")):
            found.append((path, "docs"))
    return found


def is_adornment(line):
    """True for an RST underline/overline line."""
    stripped = line.strip()
    return (len(stripped) >= 3
            and stripped[0] in RST_ADORNMENTS
            and stripped == stripped[0] * len(stripped))


def split_sections_rst(text):
    """Return [(title_path, start_line, body_lines)] for an RST document."""
    lines = text.splitlines()
    sections = []
    stack = []          # [(level, title)]
    levels = {}         # (adornment char, overlined) -> level
    body = []
    body_start = 1
    i = 0
    while i < len(lines):
        line = lines[i]
        nxt = lines[i + 1] if i + 1 < len(lines) else ""
        previous_adornment = i > 0 and is_adornment(lines[i - 1])
        title = None
        title_lines = 0
        overlined = False

        # An overline/title/underline unit is one title, not three body
        # lines.  The two adornments must use the same character.
        if (i + 2 < len(lines) and is_adornment(line)
                and lines[i + 1].strip() and is_adornment(lines[i + 2])
                and line.strip()[0] == lines[i + 2].strip()[0]):
            title = lines[i + 1].strip()
            char = line.strip()[0]
            title_lines = 3
            overlined = True
        elif line.strip() and is_adornment(nxt) and not previous_adornment:
            # Do not reinterpret a mismatched overline as an underline-only
            # title on the following line.
            title = line.strip()
            char = nxt.strip()[0]
            title_lines = 2

        if title is not None:
            if body:
                sections.append((title_path(stack), body_start, body))
                body = []
            # Overlined and underline-only styles are distinct RST section
            # levels even when they use the same punctuation character.
            style = (char, overlined)
            if style not in levels:
                levels[style] = len(levels) + 1
            level = levels[style]
            stack = [entry for entry in stack if entry[0] < level]
            stack.append((level, title))
            i += title_lines
            body_start = i + 1
            continue
        if not body:
            body_start = i + 1
        body.append(line)
        i += 1
    if body:
        sections.append((title_path(stack), body_start, body))
    return sections


def split_sections_md(text):
    """Return [(title_path, start_line, body_lines)] for a Markdown file."""
    lines = text.splitlines()
    sections = []
    stack = []          # [(level, title)]
    body = []
    body_start = 1
    for i, line in enumerate(lines, 1):
        match = re.match(r"^(#{1,6})\s+(.*\S)\s*$", line)
        if match:
            if body:
                sections.append((title_path(stack), body_start, body))
                body = []
            level = len(match.group(1))
            stack = [entry for entry in stack if entry[0] < level]
            stack.append((level, match.group(2)))
            body_start = i + 1
            continue
        if not body:
            body_start = i
        body.append(line)
    if body:
        sections.append((title_path(stack), body_start, body))
    return sections


def title_path(stack):
    return " > ".join(title for _, title in stack) or "(introduction)"


def paragraph_chunks(title, start, body_lines):
    """Split a section body into paragraph groups, keeping line numbers."""
    # Recognizing an overlined document title can leave a title-only section
    # before the next heading.  Keep that section searchable and visible in
    # ``map`` instead of silently dropping it.
    if title != "(introduction)" and not any(line.strip() for line in body_lines):
        return [(title, start, title)]
    chunks = []
    current = []
    current_start = None
    for offset, line in enumerate(body_lines):
        if line.strip():
            if not current:
                current_start = start + offset
            current.append(line)
        elif current:
            chunks.append((title, current_start, " ".join(
                part.strip() for part in current).strip()))
            current = []
    if current:
        chunks.append((title, current_start, " ".join(
            part.strip() for part in current).strip()))
    # A one-word chunk (``.. math::``, a bare file name) is noise in the
    # index: keep paragraph groups that carry at least four tokens.
    return [(t, line, text) for t, line, text in chunks
            if re.search(r"[^\W\d_]", text) and len(text.split()) >= 4]


def chunks_of(path, kind, root):
    """Yield (relpath, line, title, kind, body) for one corpus file."""
    try:
        text = path.read_text(encoding="utf-8", errors="replace")
    except OSError:
        return
    rel = path.relative_to(root).as_posix()
    if path.suffix == ".rst":
        sections = split_sections_rst(text)
    else:
        sections = split_sections_md(text)
    for title, start, body_lines in sections:
        for chunk_title, line, body in paragraph_chunks(title, start, body_lines):
            yield rel, line, chunk_title, kind, body


# --------------------------------------------------------------------- #
# index                                                                 #
# --------------------------------------------------------------------- #

def fingerprint(files):
    """Fingerprint the corpus, its kinds, and the indexing implementation."""
    tool_hash = hashlib.sha256(HERE.read_bytes()).hexdigest()
    parts = ["schema:%s" % INDEX_SCHEMA_VERSION, "tool:%s" % tool_hash]
    for path, kind in files:
        try:
            stat = path.stat()
        except OSError:
            continue
        parts.append("%s:%s:%d:%d" % (
            path, kind, stat.st_mtime_ns, stat.st_size))
    return "\n".join(parts)


def connect(db_path):
    con = sqlite3.connect(str(db_path))
    con.execute("CREATE TABLE IF NOT EXISTS chunks("
                " id INTEGER PRIMARY KEY, path TEXT NOT NULL, line INTEGER,"
                " title TEXT, kind TEXT, body TEXT NOT NULL)")
    con.execute("CREATE VIRTUAL TABLE IF NOT EXISTS chunks_fts USING fts5("
                " body, title, content='chunks', content_rowid='id')")
    con.execute("CREATE TABLE IF NOT EXISTS meta("
                " key TEXT PRIMARY KEY, value TEXT)")
    return con


def rebuild(root, db_path, files):
    db_path.parent.mkdir(parents=True, exist_ok=True)
    if db_path.exists():
        db_path.unlink()
    con = connect(db_path)
    n_chunks = 0
    for path, kind in files:
        for rel, line, title, doc_kind, body in chunks_of(path, kind, root):
            con.execute("INSERT INTO chunks(path, line, title, kind, body)"
                        " VALUES (?,?,?,?,?)", (rel, line, title, doc_kind, body))
            n_chunks += 1
    con.execute("INSERT INTO chunks_fts(rowid, body, title)"
                " SELECT id, body, title FROM chunks")
    con.execute("INSERT INTO meta(key, value) VALUES ('fingerprint', ?)",
                (fingerprint(files),))
    con.execute("INSERT INTO meta(key, value) VALUES ('schema', ?)",
                (str(INDEX_SCHEMA_VERSION),))
    con.execute("INSERT INTO meta(key, value) VALUES ('n_files', ?)",
                (str(len(files)),))
    con.commit()
    con.close()
    return n_chunks


def open_index(root, db_path, force_rebuild):
    """Rebuild when missing, forced, stale, or schema-incompatible."""
    files = corpus_files(root)
    if not files:
        fail("empty corpus under %s (no documentation found)" % root)
    rebuild_needed = force_rebuild or not db_path.exists()
    if not rebuild_needed:
        con = connect(db_path)
        metadata = dict(con.execute(
            "SELECT key, value FROM meta "
            "WHERE key IN ('fingerprint', 'schema')").fetchall())
        con.close()
        rebuild_needed = (
            metadata.get('fingerprint') != fingerprint(files)
            or metadata.get('schema') != str(INDEX_SCHEMA_VERSION))
    if rebuild_needed:
        rebuild(root, db_path, files)
    return sqlite3.connect(str(db_path)), files


# --------------------------------------------------------------------- #
# query                                                                 #
# --------------------------------------------------------------------- #

def fts_tokens(text):
    return [tok for tok in re.findall(r"[\w'-]+", text.lower())
            if len(tok) > 1 and tok not in STOPWORDS]


def fts_match(text):
    tokens = fts_tokens(text)
    if not tokens:
        fail("no searchable term in %r (need a word of 2+ characters)" % text)
    return " OR ".join('"%s"*' % tok.replace('"', '""')
                       for tok in dict.fromkeys(tokens))


def snippet_of(body, tokens=()):
    """Best sentence of a chunk: the one carrying most query tokens."""
    sentences = [re.sub(r"\s+", " ", part).strip()
                 for part in re.split(r"(?<=[.!?])\s+|\n", body) if part.strip()]
    sentences = [s for s in sentences
                 if re.search(r"[^\W\d_]{2,}", s)
                 and not re.match(r"^(\.\.\s|[:][a-z]+:)", s)] or [body]
    tokens = [tok.lower() for tok in tokens]

    def rank(sentence):
        low = sentence.lower()
        words = len(sentence.split())
        return (words >= 3, sum(1 for tok in tokens if tok in low), words)

    best = max(sentences, key=rank)
    if len(best) > SNIPPET_LEN:
        best = best[:SNIPPET_LEN - 1] + "\u2026"
    return best


def cmd_search(root, db_path, force, query, k, as_json, kind):
    con, _files = open_index(root, db_path, force)
    sql = ("SELECT c.path, c.line, c.title, c.body,"
           " bm25(chunks_fts) AS score"
           " FROM chunks_fts JOIN chunks c ON c.id = chunks_fts.rowid"
           " WHERE chunks_fts MATCH ?")
    args = [fts_match(query)]
    if kind != "all":
        sql += " AND c.kind = ?"
        args.append(kind)
    sql += " ORDER BY score LIMIT ?"
    args.append(k)
    try:
        rows = con.execute(sql, args).fetchall()
    except sqlite3.OperationalError as exc:
        fail("FTS5 error: %s" % exc)
    con.close()
    if as_json:
        json.dump([{"path": r[0], "line": r[1], "title": r[2],
                    "snippet": snippet_of(r[3], fts_tokens(query)),
                    "score": r[4]} for r in rows],
                  sys.stdout, indent=1, ensure_ascii=False)
        sys.stdout.write("\n")
        return 0
    if not rows:
        print("no match")
        return 0
    for path, line, title, body, _score in rows:
        print("%s:%d  %s \u2014 %s"
              % (path, line, title, snippet_of(body, fts_tokens(query))))
    return 0


def cmd_show(root, spec, width):
    if ":" in spec and not spec[1:3] == ":\\":
        path_part, _, line_part = spec.rpartition(":")
        if not line_part.isdigit():
            path_part, line_part = spec, ""
    else:
        path_part, line_part = spec, ""
    path = (root / path_part).resolve()
    try:
        path.relative_to(root)
    except ValueError:
        fail("path escapes the repository: %s" % path_part)
    if not path.is_file():
        fail("no such file: %s" % path_part)
    lines = path.read_text(encoding="utf-8", errors="replace").splitlines()
    total = len(lines)
    if line_part:
        start = max(1, int(line_part))
    else:
        start = 1
    half = max(1, width // 2)
    first = max(1, start - half)
    last = min(total, first + width - 1)
    print("%s (%d lines)" % (path.relative_to(root).as_posix(), total))
    for number in range(first, last + 1):
        print("%5d| %s" % (number, lines[number - 1]))
    return 0


def cmd_map(root, db_path, force):
    _con, files = open_index(root, db_path, force)
    con = sqlite3.connect(str(db_path))
    rows = con.execute("SELECT path, COUNT(DISTINCT title) AS sections,"
                       " COUNT(*) AS chunks FROM chunks GROUP BY path"
                       " ORDER BY path").fetchall()
    con.close()
    for path, sections, chunks in rows:
        print("%-60s %3d sections  %3d chunks" % (path, sections, chunks))
    print("%d files" % len(files))
    return 0


def cmd_stats(root, db_path, force):
    con, files = open_index(root, db_path, force)
    rows, chars = con.execute(
        "SELECT COUNT(*), COALESCE(SUM(LENGTH(body)), 0) FROM chunks").fetchone()
    con.close()
    size = sum(path.stat().st_size for path, _kind in files
               if path.exists())
    print("root:     %s" % root)
    print("db:       %s" % db_path)
    print("files:    %d" % len(files))
    print("chunks:   %d" % rows)
    print("corpus:   %d bytes on disk, %d characters indexed" % (size, chars))
    return 0


# --------------------------------------------------------------------- #
# command line                                                          #
# --------------------------------------------------------------------- #

def split_globals(argv):
    """Pull --repo and --rebuild out of argv; they are position-free."""
    repo = None
    rebuild = False
    rest = []
    i = 0
    while i < len(argv):
        arg = argv[i]
        if arg == "--rebuild":
            rebuild = True
        elif arg == "--repo":
            if i + 1 >= len(argv):
                fail("--repo needs a path")
            repo = argv[i + 1]
            i += 1
        elif arg.startswith("--repo="):
            repo = arg.split("=", 1)[1]
        else:
            rest.append(arg)
        i += 1
    return repo, rebuild, rest


def build_parser():
    parser = argparse.ArgumentParser(
        prog="qp_docs.py", description="Full-text search over the QP3 "
        "documentation (SQLite FTS5, stdlib only).")
    parser.add_argument("--repo", help="repository root (default: $QP_ROOT)")
    parser.add_argument("--rebuild", action="store_true",
                        help="force a full index rebuild")
    sub = parser.add_subparsers(dest="command")

    search = sub.add_parser("search", help="ranked full-text search")
    search.add_argument("query")
    search.add_argument("-k", type=int, default=DEFAULT_K,
                        help="number of hits (default %d)" % DEFAULT_K)
    search.add_argument("--json", action="store_true", help="JSON output")
    search.add_argument("--kind", choices=("docs", "module-readme", "all"),
                        default="all")

    show = sub.add_parser("show", help="show a file around a line")
    show.add_argument("path")
    show.add_argument("-w", type=int, default=20, help="window size (lines)")

    sub.add_parser("map", help="files with section counts")
    sub.add_parser("stats", help="corpus size, chunks, db path")
    return parser


def main(argv=None):
    argv = list(sys.argv[1:] if argv is None else argv)
    try:
        repo, rebuild, rest = split_globals(argv)
        args = build_parser().parse_args(rest)
        root, db_path = resolve_root(repo)
        if args.command is None:
            if rebuild:
                files = corpus_files(root)
                chunks = rebuild(root, db_path, files)
                print("%s: %d files, %d chunks" % (db_path, len(files), chunks))
                return 0
            build_parser().print_usage(sys.stderr)
            return 1
        if args.command == "search":
            return cmd_search(root, db_path, rebuild, args.query, args.k,
                              args.json, args.kind)
        if args.command == "show":
            return cmd_show(root, args.path, args.w)
        if args.command == "map":
            return cmd_map(root, db_path, rebuild)
        return cmd_stats(root, db_path, rebuild)
    except Failure as exc:
        print("qp_docs: %s" % exc, file=sys.stderr)
        return 1


if __name__ == "__main__":
    try:
        sys.exit(main())
    except BrokenPipeError:
        # `qp_docs.py map | head` closes the pipe: that is not an error.
        sys.stdout = None
        sys.exit(0)
