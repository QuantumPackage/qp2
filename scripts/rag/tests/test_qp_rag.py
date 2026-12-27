import contextlib
import importlib.util
import io
import json
import os
from pathlib import Path
import tempfile
import unittest
from unittest import mock


MODULE_PATH = Path(__file__).resolve().parents[1] / "qp_rag.py"
SPEC = importlib.util.spec_from_file_location("qp_rag_under_test", MODULE_PATH)
qp_rag = importlib.util.module_from_spec(SPEC)
SPEC.loader.exec_module(qp_rag)


def entity(name, file_, needs=None, needed_by=None):
    return {
        "name": name, "file": file_, "line": 1, "same_as": None,
        "type": "integer", "dims": [], "is_main": True, "doc": [],
        "source": "", "touched": False, "freed": False, "read": False,
        "written": False, "needs": needs or [], "needed_by": needed_by or [],
        "calls": [],
    }


class RagTest(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.root = Path(self.tmp.name)
        self.old_globals = {
            name: getattr(qp_rag, name)
            for name in ("QP_ROOT", "RAGDIR", "PER_MODULE", "MODEL", "DB",
                         "REPORT", "METADATA")
        }
        qp_rag.QP_ROOT = self.root
        qp_rag.RAGDIR = self.root / "share" / "rag"
        qp_rag.PER_MODULE = qp_rag.RAGDIR / "per-module"
        qp_rag.MODEL = qp_rag.RAGDIR / "qp2.json"
        qp_rag.DB = qp_rag.RAGDIR / "qp2_rag.db"
        qp_rag.REPORT = qp_rag.RAGDIR / "merge-report.json"
        qp_rag.METADATA = qp_rag.RAGDIR / "build-metadata.json"
        self.old_irpf90 = os.environ.get("RAG_IRPF90")
        os.environ.pop("RAG_IRPF90", None)
        for rel, text in {
            "quantum_package.rc": "environment-v1\n",
            "scripts/rag/qp_rag.py": "tool-v1\n",
            "scripts/compilation/qp_create_ninja": "generator-v1\n",
            "etc/paths.rc": "paths-v1\n",
            "config/gfortran.cfg": "flags-v1\n",
            "config/Makefile": "manifest-v1\n",
            "src/core/NEED": "dependency-v1\n",
            "src/core/EZFIO.cfg": "ezfio-v1\n",
            "src/core/settings.ezfio_config": "settings-v1\n",
            "src/core/core.irp.f": "source-v1\n",
            "plugins/local/p/NEED": "plugin-v1\n",
        }.items():
            self.write(rel, text)

    def tearDown(self):
        for name, value in self.old_globals.items():
            setattr(qp_rag, name, value)
        if self.old_irpf90 is None:
            os.environ.pop("RAG_IRPF90", None)
        else:
            os.environ["RAG_IRPF90"] = self.old_irpf90
        self.tmp.cleanup()

    def write(self, rel, text):
        path = self.root / rel
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_text(text, encoding="utf-8")
        return path

    def make_fresh(self, no_plugins=False):
        qp_rag.RAGDIR.mkdir(parents=True, exist_ok=True)
        fingerprint = qp_rag.input_fingerprint(no_plugins)
        for path in (qp_rag.DB, qp_rag.MODEL, qp_rag.REPORT):
            path.write_text("{}\n", encoding="utf-8")
        mode = "core" if no_plugins else "all"
        metadata = {"format": 1, "mode": mode, "no_plugins": no_plugins,
                    "fingerprint": fingerprint}
        qp_rag.METADATA.write_text(json.dumps(metadata), encoding="utf-8")
        self.assertTrue(qp_rag.up_to_date(no_plugins, fingerprint))
        return fingerprint

    def test_every_semantic_input_class_invalidates(self):
        self.make_fresh()
        cases = (
            ("scripts/rag/qp_rag.py", "tool-v2\n"),
            ("scripts/compilation/qp_create_ninja", "generator-v2\n"),
            ("quantum_package.rc", "environment-v2\n"),
            ("etc/paths.rc", "paths-v2\n"),
            ("config/gfortran.cfg", "flags-v2\n"),
            ("config/Makefile", "manifest-v2\n"),
            ("src/core/NEED", "dependency-v2\n"),
            ("src/core/EZFIO.cfg", "ezfio-v2\n"),
            ("src/core/settings.ezfio_config", "settings-v2\n"),
            ("src/core/core.irp.f", "source-v2\n"),
            ("plugins/local/p/NEED", "plugin-v2\n"),
        )
        for rel, changed in cases:
            with self.subTest(input=rel):
                path = self.root / rel
                original = path.read_bytes()
                path.write_text(changed, encoding="utf-8")
                self.assertFalse(qp_rag.up_to_date())
                path.write_bytes(original)
                self.assertTrue(qp_rag.up_to_date())

    def test_unchanged_manifest_rewrite_and_generated_files_skip(self):
        self.make_fresh()
        manifest = self.root / "config" / "Makefile"
        manifest.write_text("manifest-v1\n", encoding="utf-8")
        os.utime(manifest, (1, 1))
        self.assertTrue(qp_rag.up_to_date())
        generated = self.write("src/core/IRPF90_temp/generated.irp.f", "one\n")
        generated.write_text("two\n", encoding="utf-8")
        self.assertTrue(qp_rag.up_to_date())
        interface = self.write("src/core/ezfio_interface.irp.f", "one\n")
        interface.write_text("two\n", encoding="utf-8")
        self.assertTrue(qp_rag.up_to_date())

    def test_each_required_output_is_required(self):
        self.make_fresh()
        for path in (qp_rag.DB, qp_rag.MODEL, qp_rag.REPORT, qp_rag.METADATA):
            with self.subTest(output=path.name):
                original = path.read_bytes()
                path.unlink()
                self.assertFalse(qp_rag.up_to_date())
                path.write_bytes(original)
                self.assertTrue(qp_rag.up_to_date())

    def test_mode_transition_requires_matching_metadata(self):
        fingerprint = self.make_fresh()
        self.assertFalse(qp_rag.up_to_date(no_plugins=True))
        metadata = {"format": 1, "mode": "core", "no_plugins": True,
                    "fingerprint": fingerprint}
        qp_rag.METADATA.write_text(json.dumps(metadata), encoding="utf-8")
        self.assertTrue(qp_rag.up_to_date(no_plugins=True))
        self.assertFalse(qp_rag.up_to_date())

    def test_build_mode_and_missing_output_transitions(self):
        edges = [
            {"key": "src/core", "name": "core", "dirs": [], "dump": "core"},
            {"key": "plugins/local/p", "name": "p", "dirs": [], "dump": "p"},
        ]
        calls = []

        def fake_run(_irpf90, edge, _flags, _env):
            calls.append(edge["key"])
            dump = {
                "irpf90_version": "test",
                "files": [edge["name"] + ".f90"],
                "entities": [entity(edge["name"], edge["name"] + ".f90")],
                "routines": [],
            }
            path = qp_rag.PER_MODULE / (edge["dump"] + ".json")
            path.write_text(json.dumps(dump), encoding="utf-8")

        with mock.patch.object(qp_rag, "find_irpf90",
                               return_value="fake-irpf90"), \
                mock.patch.object(qp_rag, "parse_manifest",
                                  return_value=(edges, {}, [])), \
                mock.patch.object(qp_rag, "run_module", side_effect=fake_run):
            with contextlib.redirect_stdout(io.StringIO()):
                qp_rag.cmd_build(no_plugins=True)
            self.assertEqual(calls, ["src/core"])
            self.assertEqual(json.loads(qp_rag.REPORT.read_text())["modules"], 1)

            calls.clear()
            with contextlib.redirect_stdout(io.StringIO()):
                qp_rag.cmd_build()
            self.assertEqual(calls, ["src/core", "plugins/local/p"])
            self.assertEqual(json.loads(qp_rag.REPORT.read_text())["modules"], 2)

            calls.clear()
            with contextlib.redirect_stdout(io.StringIO()):
                qp_rag.cmd_build()
            self.assertEqual(calls, [])

            qp_rag.MODEL.unlink()
            with contextlib.redirect_stdout(io.StringIO()):
                qp_rag.cmd_build()
            self.assertEqual(calls, ["src/core", "plugins/local/p"])
            self.assertTrue(qp_rag.MODEL.is_file())

            calls.clear()
            with contextlib.redirect_stdout(io.StringIO()):
                qp_rag.cmd_build(no_plugins=True)
            self.assertEqual(calls, ["src/core"])
            self.assertEqual(json.loads(qp_rag.REPORT.read_text())["modules"], 1)

    def collision_docs(self, ambiguous=False):
        shared_a = entity("shared", "shared.f90", needed_by=["consumer"])
        shared_b = entity("shared", "shared.f90", needed_by=["consumer"])
        consumer = entity("consumer", "consumer.f90", needs=["shared"])
        consumer_shared = [entity("shared", "a/shared.f90",
                                  needed_by=["consumer"])]
        if ambiguous:
            consumer_shared.append(entity("shared", "b/shared.f90",
                                          needed_by=["consumer"]))
        docs = {
            "src/a": {"files": ["shared.f90"], "entities": [shared_a],
                      "routines": []},
            "src/b": {"files": ["shared.f90"], "entities": [shared_b],
                      "routines": []},
            "src/consumer": {"files": ["consumer.f90", "a/shared.f90"],
                             "entities": [consumer] + consumer_shared,
                             "routines": []},
        }
        return ["src/a", "src/b", "src/consumer"], docs, {
            "a": "src/a", "b": "src/b"}

    def test_collision_edges_use_view_provenance_in_both_directions(self):
        modules, docs, dirmap = self.collision_docs()
        doc, report = qp_rag.merge_models(modules, docs, "test", dirmap)
        entities = {item["name"]: item for item in doc["entities"]}
        self.assertEqual(entities["consumer"]["needs"], ["shared__a"])
        self.assertEqual(qp_rag.bfs(entities, "consumer", "needs", 1),
                         {1: ["shared__a"]})
        self.assertEqual(qp_rag.bfs(entities, "shared__a", "needed_by", 1),
                         {1: ["consumer"]})
        self.assertEqual(report["unresolved_edges"], [])

    def test_ambiguous_collision_edge_fails_instead_of_dropping_it(self):
        modules, docs, dirmap = self.collision_docs(ambiguous=True)
        doc, report = qp_rag.merge_models(modules, docs, "test", dirmap)
        entities = {item["name"]: item for item in doc["entities"]}
        self.assertEqual(entities["consumer"]["needs"], ["shared"])
        self.assertEqual(report["unresolved_edges"][0]["target"], "shared")
        with self.assertRaisesRegex(ValueError, "shared"):
            qp_rag.bfs(entities, "consumer", "needs", 1)


if __name__ == "__main__":
    unittest.main()
