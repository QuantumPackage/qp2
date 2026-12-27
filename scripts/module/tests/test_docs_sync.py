import os
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile
import unittest


REPO_ROOT = Path(__file__).resolve().parents[3]


class DocsFixture:
    def __init__(self, plugin=False):
        self.tempdir = tempfile.TemporaryDirectory()
        self.root = Path(self.tempdir.name)
        (self.root / "scripts" / "compilation").mkdir(parents=True)
        (self.root / "scripts" / "git-hooks").mkdir(parents=True)
        (self.root / "docs" / "source" / "modules").mkdir(parents=True)
        (self.root / "src" / "m").mkdir(parents=True)
        shutil.copy2(
            REPO_ROOT / "scripts" / "compilation" / "check_docs_sync.sh",
            self.root / "scripts" / "compilation" / "check_docs_sync.sh")
        shutil.copy2(REPO_ROOT / "scripts" / "git-hooks" / "pre-commit",
                     self.root / "scripts" / "git-hooks" / "pre-commit")
        (self.root / "quantum_package.rc").write_text(
            'export QP_ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd -P)"\n')
        (self.root / "docs" / "source" / "auto_generate.py").write_text(
            """import os
from pathlib import Path
Path(os.environ['GENERATOR_LOG']).write_text('called\\n')
mode = os.environ.get('DOCS_GENERATOR_MODE', '')
if mode in ('delete', 'prune'):
    Path('modules/obsolete.rst').unlink()
    if mode == 'prune':
        Path('modules/known.rst').unlink()
elif mode == 'modify':
    Path('modules/keep.rst').write_text('generated\\n')
elif mode == 'fail':
    raise SystemExit(1)
""")
        (self.root / "docs" / "source" / "modules" / "obsolete.rst").write_text(
            "obsolete\n")
        (self.root / "docs" / "source" / "modules" / "keep.rst").write_text(
            "original\n")
        (self.root / "src" / "m" / "old.irp.f").write_text("old\n")
        if plugin:
            plugin_module = self.root / "plugins" / "local" / "known"
            plugin_module.mkdir(parents=True)
            (plugin_module / "NEED").write_text("")
            (self.root / "docs" / "source" / "modules" /
             "known.rst").write_text("plugin page\n")
        self.mock_bin = self.root / "mock-bin"
        self.mock_bin.mkdir()
        python = self.mock_bin / "python3"
        python.write_text("#!/bin/bash\n"
                          "if [[ ${1:-} == -c ]]; then exit 0; fi\n"
                          "exec " + str(Path(sys.executable)) + " \"$@\"\n")
        python.chmod(0o755)
        self.generator_log = self.root / "generator.log"
        self.env = os.environ.copy()
        self.env.update({
            "PATH": str(self.mock_bin) + os.pathsep + self.env.get("PATH", ""),
            "GENERATOR_LOG": str(self.generator_log),
            "DOCS_GENERATOR_MODE": "delete",
        })
        self.env.pop("QP_SKIP_DOCS_HOOK", None)
        self.git("init", "-q")
        self.git("config", "user.email", "fixture@example.invalid")
        self.git("config", "user.name", "Fixture")
        self.git("add", ".")
        self.git("commit", "-qm", "fixture")

    def cleanup(self):
        self.tempdir.cleanup()

    def git(self, *args):
        return subprocess.run(["git", *args], cwd=self.root, env=self.env,
                              check=True, capture_output=True, text=True)

    def run_gate(self):
        return subprocess.run(
            ["bash", str(self.root / "scripts" / "compilation" /
                          "check_docs_sync.sh")],
            cwd=self.root, env=self.env, capture_output=True, text=True)

    def run_hook(self):
        return subprocess.run(
            ["bash", str(self.root / "scripts" / "git-hooks" / "pre-commit")],
            cwd=self.root, env=self.env, capture_output=True, text=True)


class DocsSyncTest(unittest.TestCase):
    def fixture(self, plugin=False):
        fixture = DocsFixture(plugin=plugin)
        self.addCleanup(fixture.cleanup)
        return fixture

    def test_dirty_modified_and_deleted_docs_are_preserved(self):
        for kind in ("modified", "deleted", "untracked"):
            with self.subTest(kind=kind):
                fixture = self.fixture()
                keep = fixture.root / "docs" / "source" / "modules" / "keep.rst"
                obsolete = (fixture.root / "docs" / "source" / "modules" /
                            "obsolete.rst")
                if kind == "modified":
                    keep.write_text("local edit\n")
                    before = keep.read_bytes()
                elif kind == "deleted":
                    obsolete.unlink()
                    before = None
                else:
                    local = fixture.root / "docs" / "source" / "local.rst"
                    local.write_text("local untracked\n")
                    before = local.read_bytes()
                result = fixture.run_gate()
                self.assertEqual(result.returncode, 1,
                                 result.stdout + result.stderr)
                self.assertFalse(fixture.generator_log.exists())
                if kind == "modified":
                    self.assertEqual(keep.read_bytes(), before)
                elif kind == "deleted":
                    self.assertFalse(obsolete.exists())
                else:
                    self.assertEqual(local.read_bytes(), before)

    def test_stale_deletion_is_not_restored(self):
        fixture = self.fixture()
        obsolete = fixture.root / "docs" / "source" / "modules" / "obsolete.rst"
        result = fixture.run_gate()
        self.assertEqual(result.returncode, 1, result.stdout + result.stderr)
        self.assertFalse(obsolete.exists())
        status = fixture.git("status", "--porcelain", "--",
                             "docs/source/").stdout
        self.assertIn(" D docs/source/modules/obsolete.rst", status)

    def test_known_plugin_page_survives_but_other_deletion_fails(self):
        fixture = self.fixture(plugin=True)
        fixture.env["DOCS_GENERATOR_MODE"] = "prune"
        known = fixture.root / "docs" / "source" / "modules" / "known.rst"
        obsolete = (fixture.root / "docs" / "source" / "modules" /
                    "obsolete.rst")
        result = fixture.run_gate()
        self.assertEqual(result.returncode, 1,
                         result.stdout + result.stderr)
        self.assertEqual(known.read_text(), "plugin page\n")
        self.assertFalse(obsolete.exists())

    def test_pre_commit_runs_for_staged_source_deletion(self):
        fixture = self.fixture()
        gate = fixture.root / "scripts" / "compilation" / "check_docs_sync.sh"
        gate.write_text("#!/bin/bash\nprintf 'called\\n' >> \"$HOOK_LOG\"\n")
        gate.chmod(0o755)
        fixture.git("rm", "-q", "src/m/old.irp.f")
        hook_log = fixture.root / "hook.log"
        fixture.env["HOOK_LOG"] = str(hook_log)
        result = fixture.run_hook()
        self.assertEqual(result.returncode, 0, result.stdout + result.stderr)
        self.assertEqual(hook_log.read_text(), "called\n")

    def test_staged_docs_are_not_regenerated_over(self):
        fixture = self.fixture()
        gate = fixture.root / "scripts" / "compilation" / "check_docs_sync.sh"
        gate.write_text("#!/bin/bash\nprintf 'called\\n' >> \"$HOOK_LOG\"\n")
        gate.chmod(0o755)
        fixture.git("rm", "-q", "src/m/old.irp.f")
        docs = fixture.root / "docs" / "source" / "modules" / "keep.rst"
        docs.write_text("intentional staged docs\n")
        fixture.git("add", "docs/source/modules/keep.rst")
        hook_log = fixture.root / "hook.log"
        fixture.env["HOOK_LOG"] = str(hook_log)
        result = fixture.run_hook()
        self.assertEqual(result.returncode, 0, result.stdout + result.stderr)
        self.assertFalse(hook_log.exists())
        self.assertEqual(docs.read_text(), "intentional staged docs\n")


if __name__ == "__main__":
    unittest.main()
