import importlib.util
import os
from pathlib import Path
import sys
import tempfile
import types
import unittest
from unittest import mock


REPO_ROOT = Path(__file__).resolve().parents[3]
GENERATOR = REPO_ROOT / "docs" / "source" / "auto_generate.py"
HANDLER = REPO_ROOT / "scripts" / "module" / "module_handler.py"


def load_handler():
    spec = importlib.util.spec_from_file_location("test_auto_handler", HANDLER)
    module = importlib.util.module_from_spec(spec)
    docopt = types.ModuleType("docopt")
    docopt.docopt = lambda _text: {}
    qp_path = types.ModuleType("qp_path")
    qp_path.QP_SRC = qp_path.QP_ROOT = ""
    qp_path.QP_PLUGINS = qp_path.QP_EZFIO = ""
    with mock.patch.dict(sys.modules, {"docopt": docopt, "qp_path": qp_path}):
        spec.loader.exec_module(module)
    return module


def load_generator(handler):
    module_handler = types.ModuleType("module_handler")
    module_handler.get_binaries = handler.get_binaries
    spec = importlib.util.spec_from_file_location("test_auto_generator", GENERATOR)
    module = importlib.util.module_from_spec(spec)
    with mock.patch.dict(sys.modules, {"module_handler": module_handler}):
        spec.loader.exec_module(module)
    return module


class AutoGenerateTest(unittest.TestCase):
    def setUp(self):
        self.tempdir = tempfile.TemporaryDirectory()
        self.root = Path(self.tempdir.name)
        self.source = self.root / "docs" / "source"
        for directory in ("modules", "programs", "programmers_guide"):
            (self.source / directory).mkdir(parents=True)
        core = self.root / "src" / "core"
        core.mkdir(parents=True)
        (core / "README.rst").write_text("core\n", encoding="utf-8")
        (core / "core.irp.f").write_text(
            "program core\nend program core\n", encoding="utf-8")
        plugin = self.root / "plugins" / "local" / "plugin"
        plugin.mkdir(parents=True)
        (plugin / "NEED").write_text("", encoding="utf-8")
        (plugin / "README.rst").write_text("plugin\n", encoding="utf-8")
        (plugin / "plugin_prog.irp.f").write_text(
            "program plugin_prog\nend program plugin_prog\n", encoding="utf-8")
        for page in ("ghost", "plugin_prog", "core"):
            (self.source / "programs" / (page + ".rst")).write_text(
                page + "\n", encoding="utf-8")
        for page in ("obsolete", "plugin", "core"):
            (self.source / "modules" / (page + ".rst")).write_text(
                page + "\n", encoding="utf-8")

        self.auto = load_generator(load_handler())

        def generate_modules(abs_module, _entities, _local_entities=None):
            module = os.path.basename(abs_module).lower()
            (self.source / "modules" / (module + ".rst")).write_text(
                module + "\n", encoding="utf-8")
            generated = set()
            for binary, _program in self.auto.get_binaries(abs_module):
                name = os.path.basename(binary)
                (self.source / "programs" / (name + ".rst")).write_text(
                    name + "\n", encoding="utf-8")
                generated.add(name)
            return generated

        self.auto.generate_modules = generate_modules
        self.previous_cwd = os.getcwd()
        self.previous_root = os.environ.get("QP_ROOT")
        os.chdir(self.source)
        os.environ["QP_ROOT"] = str(self.root)

    def tearDown(self):
        os.chdir(self.previous_cwd)
        if self.previous_root is None:
            os.environ.pop("QP_ROOT", None)
        else:
            os.environ["QP_ROOT"] = self.previous_root
        self.tempdir.cleanup()

    def test_prunes_unbacked_core_pages_and_preserves_plugin_pages(self):
        self.auto.main()
        self.assertFalse((self.source / "programs" / "ghost.rst").exists())
        self.assertFalse((self.source / "modules" / "obsolete.rst").exists())
        self.assertTrue((self.source / "programs" / "core.rst").exists())
        self.assertTrue((self.source / "programs" / "plugin_prog.rst").exists())
        self.assertTrue((self.source / "modules" / "plugin.rst").exists())
        self.assertEqual(
            {path.stem for path in (self.source / "programs").glob("*.rst")},
            {"core", "plugin_prog"})


class ProgramInventoryTest(unittest.TestCase):
    def test_tracked_program_pages_have_current_source_programs(self):
        handler = load_handler()
        backed = set()
        for base in (REPO_ROOT / "src", REPO_ROOT / "plugins"):
            directories = {
                path.parent for path in base.rglob("*.irp.f")
                if not {"IRPF90_temp", "IRPF90_man"}.intersection(path.parts)
            }
            for directory in directories:
                backed.update(os.path.basename(binary) for binary, _program
                              in handler.get_binaries(str(directory)))
        pages = {path.stem for path in
                 (REPO_ROOT / "docs" / "source" / "programs").glob("*.rst")}
        self.assertEqual(pages - backed, set())


if __name__ == "__main__":
    unittest.main()
