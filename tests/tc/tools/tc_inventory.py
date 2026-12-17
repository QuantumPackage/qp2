#!/usr/bin/env python3
"""Regenerate docs/specs/tc-core-inventory.tsv (spec T2).

Usage:
    cd <worktree root>
    LC_ALL=C python3 tests/tc/tools/tc_inventory.py            # write the TSV
    LC_ALL=C python3 tests/tc/tools/tc_inventory.py --calib    # calibration table
    LC_ALL=C python3 tests/tc/tools/tc_inventory.py --top N    # debug: top matches

Stdlib only, deterministic (sorted rows, LC_ALL=C), no git writes, no build.
The TSV is the deliverable; this script is its only source.  Never hand-edit
the TSV -- change this script and re-run it.

METHOD (also restated in the TSV header block):

  rows      = every git-tracked `*.irp.f` under `plugins/local/` (240 files).
              Build artefacts are excluded on purpose: `find plugins/local
              -name '*.irp.f'` returns 2356 in a tree where `qp plugins
              install` has run, because it descends into IRPF90_temp/ copies
              and counts the generated per-module ezfio_interface.irp.f.

  classify  = difflib.SequenceMatcher.ratio() at LINE granularity, i.e. the
              compared sequences are the file's lines (trailing newline
              stripped, stripped of leading/trailing blanks); ratio =
              SequenceMatcher(None, A, B, autojunk=False).ratio().  Computed
              twice per candidate: on the raw lines and on the code-only lines
              (BEGIN_DOC..END_DOC blocks dropped, `!`-comment lines dropped,
              blank lines dropped, lines lower-cased).
              score = max(raw, code-only); best candidate wins.
              Bands: score >= 0.99 -> literal-copy, 0.75 <= score < 0.99 ->
              near-copy, else unique; `legacy` overrides the band for the D5
              families.  Character-level ratio was rejected as the primary
              metric: it is O(len(a)*len(b)) and took 380 s on the single
              cipsi_tc_bi_ortho/selection.irp.f pair.  Line granularity is
              conservative -- a line differing by one character counts as a
              whole-line mismatch -- so scores are lower bounds on textual
              overlap: it can under-report a copy, never over-report one.
              Line-level scores are reported next to character-level scores in
              docs/specs/tc-core-inventory.md (calibration table).

  analogue  = candidates are (a) every core `src/**/*.irp.f` with the same
              basename, (b) the 3 core files with the highest line-set Jaccard
              index against the plugin file when (a) is empty, and (c) the
              FORCED table below.  The best-scoring candidate is recorded;
              when nothing reaches ANALOGUE_MIN and there is no forced
              analogue, the two analogue columns are left empty (no structural
              relation exists -- recording a 0.03 "match" would be a lie).
"""

import os
import re
import subprocess
import sys
from collections import defaultdict

ROOT = os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", ".."))
TSV = os.path.join(ROOT, "docs", "specs", "tc-core-inventory.tsv")

# ci/plugins.txt: 5 leaves, NEED closure resolved to these 17 plugin modules.
CLOSURE = {
    "ao_many_one_e_ints", "ao_tc_eff_map", "bi_ort_ints", "bi_ortho_mos",
    "cipsi_tc_bi_ortho", "fci_tc_bi", "jastrow", "normal_order_old",
    "non_h_ints_mu", "non_hermit_dav", "ortho_three_e_ints", "qmckl",
    "slater_tc", "spher_harm", "tc_bi_ortho", "tc_keywords", "tc_scf",
}

# Spec D5 legacy families.
LEGACY_MODULES = {"normal_order_old", "old_delta_tc_qmc", "slater_tc_no_opt"}
LEGACY_TOKENS = ("_old", "_naive", "_v0", "pouet")

# Semantic counterparts the textual method cannot find (no same-basename core
# file, and the best textual score is ~0.03: `get_d*` computes bi-orthogonal
# density matrices, core does that in one file).  Forced analogues are applied
# as column 10 and listed in the companion .md; without them the T5b
# serial/parallel column for the RDM kernels would point at an unrelated file.
FORCED = {
    "plugins/local/cipsi_tc_bi_ortho/get_d.irp.f": "src/determinants/density_matrix.irp.f",
    "plugins/local/cipsi_tc_bi_ortho/get_d0_good.irp.f": "src/determinants/density_matrix.irp.f",
    "plugins/local/cipsi_tc_bi_ortho/get_d0_transp.irp.f": "src/determinants/density_matrix.irp.f",
    "plugins/local/cipsi_tc_bi_ortho/get_d1_good.irp.f": "src/determinants/density_matrix.irp.f",
    "plugins/local/cipsi_tc_bi_ortho/get_d1_transp.irp.f": "src/determinants/density_matrix.irp.f",
    "plugins/local/cipsi_tc_bi_ortho/get_d2_good.irp.f": "src/determinants/density_matrix.irp.f",
    "plugins/local/cipsi_tc_bi_ortho/get_d2_transp.irp.f": "src/determinants/density_matrix.irp.f",
}

BANDS = ((0.99, "literal-copy"), (0.75, "near-copy"))
ANALOGUE_MIN = 0.05      # below this, no lexical relation -> blank columns
JACCARD_K = 5            # core candidates short-listed by token-set Jaccard
JACCARD_MIN = 0.10

# ---------------------------------------------------------------- enumeration

def git_files(patterns):
    out = subprocess.run(["git", "-C", ROOT, "ls-files", "-z", "--"] + list(patterns),
                         capture_output=True, check=True).stdout.decode("utf-8")
    return sorted(p for p in out.split("\0") if p)


def read(path):
    with open(os.path.join(ROOT, path), "r", encoding="utf-8", errors="replace") as fh:
        return fh.read()


def flatten(path):
    """Build artefacts live in plugin dirs once `qp plugins install` ran."""
    parts = path.split("/")
    if any(p in ("IRPF90_temp", "IRPF90_man", "build") for p in parts):
        return False
    if parts[-1] == "ezfio_interface.irp.f":     # generated by ezfio, gitignored
        return False
    return True


# -------------------------------------------------------------------- metrics

def line_seq(text, code_only=False):
    out = []
    in_doc = False
    for ln in text.splitlines():
        s = ln.strip()
        if code_only:
            if s.startswith("BEGIN_DOC"):
                in_doc = True
                continue
            if s.startswith("END_DOC"):
                in_doc = False
                continue
            if in_doc or not s or s.startswith("!"):
                continue
            s = s.lower()
        out.append(s)
    return out


def ratio(seq_a, seq_b):
    import difflib
    if not seq_a or not seq_b:
        return 0.0
    return difflib.SequenceMatcher(None, seq_a, seq_b, autojunk=False).ratio()


def jaccard(set_a, set_b):
    if not set_a or not set_b:
        return 0.0
    return len(set_a & set_b) / float(len(set_a | set_b))


TOKEN_RE = re.compile(r"[A-Za-z0-9_]+")


def token_set(p, code):
    """Distinct words of the code-only text (doc blocks and comments dropped)."""
    return set(TOKEN_RE.findall("\n".join(code[p]).lower()))


OMP_OPENER = re.compile(r"^\s*!\$OMP\s+(PARALLEL(\s+DO)?|DO|TASK(LOOP)?|PARALLEL\s+DO|SECTIONS)\b",
                        re.IGNORECASE)


def omp_openers(text):
    """Count OpenMP region OPENERS only.

    Rule: a line is an opener iff it matches
        ^\\s*!\\$OMP\\s+(PARALLEL(\\s+DO)?|DO|TASK(LOOP)?|SECTIONS)\\b   (case-insensitive)
    evaluated as: no leading '&' after '!$OMP' (so `!$OMP&` continuations and
    `!$OMP` followed by continuation attributes never match), and the first
    directive word right after `!$OMP` is PARALLEL / DO / TASK / SECTIONS.
    Excluded as a consequence: `END ...`, `DEFAULT(...)`, `PRIVATE(...)`,
    `SHARED(...)`, `REDUCTION(...)`, `SCHEDULE(...)`, `COLLAPSE(...)`,
    `CRITICAL`, `ATOMIC`, `BARRIER`, `MASTER`, `SINGLE`.  `!$OMP PARALLEL
    DEFAULT(NONE) &` counts once; its `!$OMP& PRIVATE(...)` continuation lines
    count zero.
    """
    n = 0
    for ln in text.splitlines():
        if OMP_OPENER.match(ln):
            n += 1
    return n


def zmq_refs(text):
    return len(re.findall(r"zmq", text, re.IGNORECASE))


def mpi_refs(text):
    return len(re.findall(r"mpi_master", text)) + len(re.findall(r"MPI_", text))


PROGRAM_RE = re.compile(r"^\s*program\s+([A-Za-z0-9_]+)", re.IGNORECASE)
PROVIDER_RE = re.compile(r"^\s*&?\s*BEGIN_PROVIDER\s*\[\s*[^\]]*?,\s*([A-Za-z0-9_]+)\s*\]",
                         re.IGNORECASE)
SUB_RE = re.compile(r"^\s*(?:recursive\s+|pure\s+|elemental\s+)*"
                    r"(?:subroutine|function)\s+([A-Za-z0-9_]+)", re.IGNORECASE)
LITERAL_RE = re.compile(r"'([^'\n]{12,})'|\"([^\"\n]{12,})\"")


def names_and_literals(text):
    names = set()
    for rx in (PROGRAM_RE, PROVIDER_RE, SUB_RE):
        for m in rx.finditer(text):
            names.add(m.group(1).lower())
    lits = set()
    for m in LITERAL_RE.finditer(text):
        lits.add((m.group(1) or m.group(2)).strip())
    return names, lits


# ------------------------------------------------------------------ inventory

def main():
    plugin = [p for p in git_files(["plugins/local"]) if p.endswith(".irp.f")]
    core = [p for p in git_files(["src"]) if p.endswith(".irp.f")]
    plugin = [p for p in plugin if flatten(p)]
    core = [p for p in core if flatten(p)]

    if len(plugin) != 240:
        sys.stderr.write("WARNING: %d plugin .irp.f (expected 240)\n" % len(plugin))

    text = {}
    for p in plugin + core:
        text[p] = read(p)
    raw = {p: line_seq(text[p]) for p in text}
    code = {p: line_seq(text[p], code_only=True) for p in text}
    omp = {p: omp_openers(text[p]) for p in text}

    by_base = defaultdict(list)
    for c in core:
        by_base[os.path.basename(c)].append(c)
    core_tok = {c: token_set(c, code) for c in core}

    # bats: one concatenated lower-cased text + the token streams that matter.
    bats = [p for p in git_files(["*.bats"])]
    bats_text = "\n".join(read(p).lower() for p in bats)
    run_tok, get_tok, setfile_tok = set(), set(), set()
    for p in bats:
        for ln in read(p).splitlines():
            t = ln.lower().replace('"', " ").replace("'", " ").split()
            for i, w in enumerate(t):
                if w == "qp" and i + 1 < len(t) and t[i + 1] in ("run", "get", "set_file", "set"):
                    if i + 2 < len(t):
                        tok = t[i + 2].split("/")[-1].strip(";:,")
                        {"run": run_tok, "get": get_tok,
                         "set_file": setfile_tok, "set": set()}.get(
                             t[i + 1], set()).add(tok)

    rows = []
    calib = {}
    for p in plugin:
        mod = p.split("/")[2]
        stem = os.path.basename(p)[:-len(".irp.f")]
        base = os.path.basename(p)

        # --- candidates
        cands = list(by_base.get(base, []))
        if not cands:
            ptok = token_set(p, code)
            scored = sorted(((jaccard(core_tok[c], ptok), c) for c in core),
                            key=lambda t: (-t[0], t[1]))[:JACCARD_K]
            cands = [c for s, c in scored if s >= JACCARD_MIN]
        cands = sorted(set(cands))

        best = None
        for c in cands:
            r_raw = ratio(raw[p], raw[c])
            r_code = ratio(code[p], code[c])
            score = max(r_raw, r_code)
            key = (-score, -r_code, len(c), c)
            if best is None or key < best[0]:
                best = (key, c, r_raw, r_code, score)

        forced = FORCED.get(p)
        if forced:
            r_raw = ratio(raw[p], raw[forced])
            r_code = ratio(code[p], code[forced])
            analogue, a_omp = forced, omp[forced]
            score, r_raw_f, r_code_f = max(r_raw, r_code), r_raw, r_code
        elif best and best[4] >= ANALOGUE_MIN:
            analogue, a_omp = best[1], omp[best[1]]
            score, r_raw_f, r_code_f = best[4], best[2], best[3]
        else:
            analogue, a_omp = "", ""
            score, r_raw_f, r_code_f = (best[4], best[2], best[3]) if best else (0.0, 0.0, 0.0)

        # --- classification
        legacy = mod in LEGACY_MODULES or any(t in stem for t in LEGACY_TOKENS)
        if legacy:
            cls = "legacy"
        else:
            cls = "unique"
            for thr, name in BANDS:
                if score >= thr:
                    cls = name
                    break

        # --- built in CI
        built = "yes" if mod in CLOSURE else "no"

        # --- bats coverage
        names, lits = names_and_literals(text[p])
        covered = False
        if names & run_tok or mod in run_tok or stem in run_tok or mod in get_tok:
            covered = True
        else:
            for n in names:
                if len(n) >= 10 and re.search(r"\b%s\b" % re.escape(n), bats_text):
                    covered = True
                    break
            if not covered:
                for s in lits:
                    if s.lower() in bats_text:
                        covered = True
                        break
        cov = "yes" if covered else "no"

        # --- keep / archive (D5)
        keep = "archive" if legacy else "keep"

        rows.append([p, str(text[p].count("\n")), cls, built, cov, keep,
                     str(zmq_refs(text[p])), str(mpi_refs(text[p])),
                     str(omp[p]), analogue, str(a_omp)])
        calib[p] = (text[p].count("\n"), r_raw_f, r_code_f, score, analogue)

    rows.sort(key=lambda r: r[0])

    if "--dump" in sys.argv:
        # Debug view: score landscape, one line per file, score descending.
        for p, (nl, rw, cd, sc, an) in sorted(
                calib.items(), key=lambda kv: (-kv[1][3], kv[0])):
            print("%-6.3f %-6.3f %-6.3f %5d %-60s %s" % (rw, cd, sc, nl, p, an))
        return

    if "--calib" in sys.argv:
        # Cross-check against the spec's six anchors + two negative controls.
        # `char` = the same SequenceMatcher, but over the characters of the
        # code-only text (autojunk=False).  Not the classification metric: it
        # is O(len(a)*len(b)) -- 380 s for the single selection.irp.f pair --
        # so it is computed here only below --char-max (default 3e8).
        char_max = 3e8
        for i, a in enumerate(sys.argv):
            if a == "--char-max" and i + 1 < len(sys.argv):
                char_max = float(sys.argv[i + 1])

        def char_ratio(pa, pb):
            ca = "\n".join(code[pa])
            cb = "\n".join(code[pb])
            if len(ca) * len(cb) > char_max:
                return None
            import difflib
            return difflib.SequenceMatcher(None, ca, cb, autojunk=False).ratio()

        anchors = [
            ("plugins/local/fci_tc_bi/class.irp.f", "src/fci/class.irp.f"),
            ("plugins/local/fci_tc_bi/save_energy.irp.f", "src/fci/save_energy.irp.f"),
            ("plugins/local/cipsi_tc_bi_ortho/fock_diag.irp.f", "src/determinants/fock_diag.irp.f"),
            ("plugins/local/casscf_tc_bi/det_manip.irp.f", "src/casscf_cipsi/det_manip.irp.f"),
            ("plugins/local/cipsi_tc_bi_ortho/cipsi.irp.f", "src/cipsi/cipsi.irp.f"),
            ("plugins/local/cipsi_tc_bi_ortho/selection.irp.f", "src/cipsi/selection.irp.f"),
            ("plugins/local/non_h_ints_mu/jast_deriv_utils.irp.f", ""),
            ("plugins/local/tc_progs/print_tc_wf.irp.f", ""),
        ]
        for p, c in anchors:
            if p not in text:
                print("MISSING %s" % p)
                continue
            if c:
                cr = char_ratio(p, c)
                print("%-52s %-40s line_raw=%.4f line_code=%.4f char=%s" %
                      (p, c, ratio(raw[p], raw[c]), ratio(code[p], code[c]),
                       "%.4f" % cr if cr is not None else "skipped(cost)"))
            else:
                print("%-52s %-40s inverse: best=%s score=%.4f" %
                      (p, "(negative control)", calib[p][4], calib[p][3]))
        return

    header = HEADER.format(
        script="tests/tc/tools/tc_inventory.py",
        n=len(rows), ncore=len(core), nbats=len(bats))
    os.makedirs(os.path.dirname(TSV), exist_ok=True)
    with open(TSV, "w", encoding="utf-8", newline="") as fh:
        fh.write(header)
        for r in rows:
            fh.write("\t".join(r) + "\n")
    sys.stderr.write("wrote %s : %d data rows, %d core candidates, %d bats files\n"
                     % (TSV, len(rows), len(core), len(bats)))


HEADER = """\
# docs/specs/tc-core-inventory.tsv -- spec `tc-core-integration.md` T2 inventory.
# GENERATED by {script} -- do not hand-edit; regenerate with:
#     cd <worktree root> && LC_ALL=C python3 {script}
# One data row per git-tracked `*.irp.f` under plugins/local/ ({n} rows).
# (Generated ezfio_interface.irp.f and IRPF90_temp/ build copies are excluded;
#  `find plugins/local -name '*.irp.f'` counts ~2356 in a configured tree.)
# Compared against {ncore} git-tracked core `src/**/*.irp.f`; {nbats} tracked *.bats.
#
# METHOD -- classification
#   ratio = difflib.SequenceMatcher(None, A, B, autojunk=False).ratio() where A
#   and B are LISTS OF LINES (not characters), each line stripped of
#   leading/trailing blanks.  Computed twice: on raw lines, and on code-only
#   lines (BEGIN_DOC..END_DOC blocks dropped, `!`-comment lines dropped, blank
#   lines dropped, lines lower-cased).  score = max(raw, code-only), over the
#   candidate set, best candidate wins.
#   BANDS: score >= 0.99 literal-copy | 0.75 <= score < 0.99 near-copy | else
#   unique.  `legacy` (D5 families: modules normal_order_old, old_delta_tc_qmc,
#   slater_tc_no_opt; any filename containing _old / _naive / _v0 / pouet)
#   overrides the band.
#   Candidate set per file: (a) core src/**/*.irp.f with the same basename;
#   (b) if (a) is empty, the 5 core files with the highest Jaccard index over
#   the set of words of the code-only text (Jaccard >= 0.10) -- a topical
#   shortlist, so that `two_e_1bgauss_j1.irp.f` is compared with
#   src/ao_two_e_ints/ rather than with an arbitrary file; (c) the FORCED
#   semantic table in the script.  Basenames mislead and are not trusted alone:
#   fci_tc_bi/class.irp.f and .../save_energy.irp.f match src/fci (not
#   src/casscf_cipsi), cipsi_tc_bi_ortho/get_d* has no same-basename core file.
#
# COLUMNS (tab separated)
#  1 path             -- relative to the worktree root
#  2 lines            -- wc -l
#  3 classification   -- literal-copy | near-copy | unique | legacy  (method above)
#  4 built_in_ci      -- yes iff the file's module is one of the 17 modules of
#                        the ci/plugins.txt NEED closure (leaves tc_scf
#                        non_h_ints_mu non_hermit_dav fci_tc_bi cipsi_tc_bi_ortho)
#  5 bats_coverage    -- yes iff a tracked *.bats contains (a) `qp run P` where P
#                        is a `program` defined in this file, or (b) `qp run`
#                        and/or `qp get` of this file's module name or basename
#                        (module-level coverage: the module is exercised, not
#                        this file's lines), or (c) an identifier >= 10 chars
#                        (provider/subroutine/program) or a quoted string
#                        >= 12 chars defined in this file appearing verbatim in
#                        a *.bats.  `qp set <module>` lines are NOT counted
#                        (they set EZFIO keywords only).  Scan: all tracked
#                        *.bats -- plugins/local/tc_scf/11.tc_scf.bats,
#                        plugins/local/tc_bi_ortho/31.tc_bi_ortho.bats,
#                        plugins/local/fci_tc_bi/13.fci_tc_bi_ortho.bats,
#                        plugins/local/basis_correction/51.basis_c.bats,
#                        plugins/local/mo_localization/84.mo_localization.bats,
#                        plus 11 core src/*.bats that name no plugin.
#  6 keep_archive     -- keep | archive, spec D5
#  7 zmq_refs         -- case-insensitive count of `zmq`
#  8 mpi_refs         -- count of `mpi_master` + count of `MPI_`
#  9 omp_regions      -- OpenMP region OPENERS only, regex
#                        ^\\s*!\\$OMP\\s+(PARALLEL(\\s+DO)?|DO|TASK(LOOP)?|SECTIONS)\\b
#                        (case-insensitive); `!$OMP&` continuations, END forms,
#                        DEFAULT/PRIVATE/SHARED/REDUCTION-only clause lines are
#                        NOT counted.  ZERO DOES NOT MEAN SERIAL: a provider or
#                        driver file has no region of its own, and the parallel
#                        region may be one level up in the caller (core
#                        src/cipsi/selection.irp.f is 0 while the selection runs
#                        under !$OMP TASK).  Triage signal, never a verdict.
# 10 core_analogue    -- the core file the score above was measured against
#                        (candidate set (a)/(b)/(c)); empty when the best
#                        candidate scored below 0.05 and no forced analogue
#                        exists.  A FILLED analogue is a candidate pointer, not
#                        a claim of relatedness: the classification column is
#                        the verdict (a topical neighbour can score 0.10).
# 11 core_analogue_omp-- that file's omp_regions; empty if column 10 is empty
#path\tlines\tclassification\tbuilt_in_ci\tbats_coverage\tkeep_archive\tzmq_refs\tmpi_refs\tomp_regions\tcore_analogue\tcore_analogue_omp
"""

if __name__ == "__main__":
    main()
