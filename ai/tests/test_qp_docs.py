"""Tests for ai/bin/qp_docs.py (stdlib unittest, temp corpus built from
ai/tests/testdata/*.rst)."""

import importlib.util
import json
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

HERE = Path(__file__).resolve()
QP_DOCS = HERE.parents[1] / "bin" / "qp_docs.py"
REPO = HERE.parents[2]
TESTDATA = HERE.parent / "testdata"

ALPHA = (TESTDATA / "alpha.rst").read_text(encoding="utf-8")
BETA = (TESTDATA / "beta.rst").read_text(encoding="utf-8")
GAMMA = (TESTDATA / "gamma.rst").read_text(encoding="utf-8")


def load_qp_docs(name, path=QP_DOCS):
    spec = importlib.util.spec_from_file_location(name, path)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


class QpDocsTest(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.tmp = tempfile.TemporaryDirectory()
        cls.root = Path(cls.tmp.name)
        source = cls.root / "docs" / "source"
        (source / "sub").mkdir(parents=True)
        (source / "alpha.rst").write_text(ALPHA, encoding="utf-8")
        (source / "beta.rst").write_text(BETA, encoding="utf-8")
        (source / "sub" / "gamma.rst").write_text(GAMMA, encoding="utf-8")

    @classmethod
    def tearDownClass(cls):
        cls.tmp.cleanup()

    def run_cli(self, *args, env=None):
        cmd = [sys.executable, str(QP_DOCS), "--repo", str(self.root)]
        return subprocess.run(cmd + list(args), capture_output=True,
                              text=True, env=env, cwd=str(REPO))

    def search_json(self, query, *args):
        proc = self.run_cli("search", query, "--json", *args)
        self.assertEqual(proc.returncode, 0, proc.stderr)
        return json.loads(proc.stdout)

    # -- ranking ------------------------------------------------------ #
    def test_ranking_puts_the_richest_file_first(self):
        hits = self.search_json("zebra")
        self.assertTrue(hits, "no hit for a term present in the corpus")
        self.assertEqual(hits[0]["path"], "docs/source/alpha.rst")

    def test_search_prints_path_and_line(self):
        proc = self.run_cli("search", "quokka")
        self.assertEqual(proc.returncode, 0, proc.stderr)
        self.assertIn("docs/source/sub/gamma.rst:", proc.stdout)
        self.assertRegex(proc.stdout, r"docs/source/sub/gamma\.rst:\d+")

    # -- show --------------------------------------------------------- #
    def test_show_window_contains_the_requested_line(self):
        lines = ALPHA.splitlines()
        target = next(i for i, line in enumerate(lines, 1)
                      if "zebra crossing" in line)
        proc = self.run_cli("show", "docs/source/alpha.rst:%d" % target, "-w", "5")
        self.assertEqual(proc.returncode, 0, proc.stderr)
        self.assertIn("zebra crossing", proc.stdout)
        self.assertIn("%5d|" % target, proc.stdout)

    def test_show_rejects_a_missing_file(self):
        proc = self.run_cli("show", "docs/source/nope.rst")
        self.assertEqual(proc.returncode, 1)
        self.assertIn("no such file", proc.stderr)

    # -- map ---------------------------------------------------------- #
    def test_map_counts_sections_per_file(self):
        proc = self.run_cli("map")
        self.assertEqual(proc.returncode, 0, proc.stderr)
        alpha = [line for line in proc.stdout.splitlines()
                 if line.startswith("docs/source/alpha.rst")]
        self.assertEqual(len(alpha), 1, proc.stdout)
        self.assertIn("3 sections", alpha[0])
        self.assertIn("3 files", proc.stdout)

    # -- rebuild ------------------------------------------------------ #
    def test_rebuild_is_idempotent(self):
        first = self.run_cli("--rebuild", "stats")
        second = self.run_cli("--rebuild", "stats")
        self.assertEqual(first.returncode, 0, first.stderr)
        self.assertEqual(second.returncode, 0, second.stderr)
        self.assertEqual(first.stdout, second.stdout)
        self.assertIn("files:    3", first.stdout)

    def test_index_follows_a_corpus_change(self):
        self.assertEqual(self.search_json("wombat"), [])
        extra = self.root / "docs" / "source" / "delta.rst"
        try:
            extra.write_text("Delta\n=====\n\nA wombat appears here only.\n",
                             encoding="utf-8")
            hits = self.search_json("wombat")
            self.assertTrue(hits, "the index must follow the corpus "
                            "fingerprint change without --rebuild")
            self.assertEqual(hits[0]["path"], "docs/source/delta.rst")
        finally:
            extra.unlink()
            self.run_cli("--rebuild", "stats")

    # -- json --------------------------------------------------------- #
    def test_json_shape(self):
        hit = self.search_json("natural orbitals")[0]
        self.assertEqual(set(hit), {"path", "line", "title", "snippet", "score"})
        self.assertIsInstance(hit["path"], str)
        self.assertIsInstance(hit["line"], int)
        self.assertIsInstance(hit["score"], float)
        self.assertTrue(hit["title"])

    # -- contract ----------------------------------------------------- #
    def test_no_match_exits_zero(self):
        proc = self.run_cli("search", "zzzznotpresent")
        self.assertEqual(proc.returncode, 0)
        self.assertIn("no match", proc.stdout)

    def test_bad_root_exits_one(self):
        with tempfile.TemporaryDirectory() as empty:
            proc = subprocess.run(
                [sys.executable, str(QP_DOCS), "--repo", empty, "stats"],
                capture_output=True, text=True)
        self.assertEqual(proc.returncode, 1)
        self.assertIn("bad root", proc.stderr)

    def test_kind_filter(self):
        readme = self.root / "src" / "mod" / "README.rst"
        readme.parent.mkdir(parents=True, exist_ok=True)
        readme.write_text("Module\n======\n\nThe quokka lives in a module.\n",
                          encoding="utf-8")
        try:
            docs = self.search_json("quokka", "--kind", "docs")
            self.assertTrue(all("README" not in hit["path"] for hit in docs))
            mods = self.search_json("quokka", "--kind", "module-readme")
            self.assertEqual([hit["path"] for hit in mods],
                             ["src/mod/README.rst"])
        finally:
            readme.unlink()
            readme.parent.rmdir()
            self.run_cli("--rebuild", "stats")

    def test_index_lives_under_the_repo_share(self):
        proc = self.run_cli("--rebuild", "stats")
        db = self.root / "share" / "ai" / "qp_docs.db"
        self.assertTrue(db.is_file())
        self.assertIn(str(db), proc.stdout)


class QpDocsInternalsTest(unittest.TestCase):
    def test_tool_and_schema_changes_invalidate_the_index(self):
        original = load_qp_docs("qp_docs_original_test")
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            doc = root / "docs" / "source" / "alpha.rst"
            doc.parent.mkdir(parents=True)
            doc.write_text(
                "Alpha\n=====\n\nA zebra crossing appears here.\n",
                encoding="utf-8")
            db = root / "share" / "ai" / "qp_docs.db"
            files = original.corpus_files(root)
            original.rebuild(root, db, files)

            # An unchanged tool and corpus reuse the existing database.
            con = original.connect(db)
            con.execute("INSERT INTO meta(key, value) VALUES ('sentinel', 'keep')")
            con.commit()
            con.close()
            con, _ = original.open_index(root, db, False)
            self.assertIsNotNone(con.execute(
                "SELECT value FROM meta WHERE key='sentinel'").fetchone())
            con.close()

            tool = root / "tool" / "qp_docs.py"
            tool.parent.mkdir()
            source = QP_DOCS.read_text(encoding="utf-8")
            changed = source.replace(
                "len(text.split()) >= 4", "len(text.split()) >= 100")
            self.assertNotEqual(changed, source)
            tool.write_text(changed, encoding="utf-8")
            updated = load_qp_docs("qp_docs_updated_test", tool)
            con, _ = updated.open_index(root, db, False)
            self.assertEqual(con.execute(
                "SELECT COUNT(*) FROM chunks").fetchone()[0], 0)
            con.close()

            # A schema-only mismatch also forces reconstruction.
            con = updated.connect(db)
            con.execute("UPDATE meta SET value='old' WHERE key='schema'")
            con.commit()
            con.close()
            con, _ = updated.open_index(root, db, False)
            self.assertEqual(con.execute(
                "SELECT value FROM meta WHERE key='schema'").fetchone()[0],
                str(updated.INDEX_SCHEMA_VERSION))
            con.close()

            self.assertNotEqual(
                original.fingerprint(files),
                original.fingerprint([(doc, "module-readme")]))

    def test_overlined_titles_and_adornment_controls(self):
        qp_docs = load_qp_docs("qp_docs_rst_test")
        text = """=====
Title
=====

Intro words are here.

Section
-------

Section words are here.
"""
        sections = qp_docs.split_sections_rst(text)
        self.assertEqual([section[0] for section in sections],
                         ["Title", "Title > Section"])

        mismatched = """=====
Title
-----

Body words are here.
"""
        self.assertEqual(
            {section[0] for section in qp_docs.split_sections_rst(mismatched)},
            {"(introduction)"})
        underline_only = "Title\n=====\n\nBody words are here.\n"
        self.assertEqual(
            [section[0] for section in
             qp_docs.split_sections_rst(underline_only)], ["Title"])

        for relative, document_title in (
                ("programmers_guide/ezfio.rst", "EZFIO"),
                ("programmers_guide/rust_tooling.rst", "The Rust tool layer")):
            text = (REPO / "docs" / "source" / relative).read_text(
                encoding="utf-8")
            titles = {section[0] for section in qp_docs.split_sections_rst(text)}
            self.assertIn(document_title, titles)
            self.assertTrue(any(title.startswith(document_title + " >")
                                for title in titles), relative)


if __name__ == "__main__":
    unittest.main()
