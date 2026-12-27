import os
from pathlib import Path
import shutil
import subprocess
import tempfile
import unittest


REPO_ROOT = Path(__file__).resolve().parents[3]
KEY_SCRIPT = REPO_ROOT / "scripts" / "utility" / "dependency_cache_key.py"
WORKFLOWS = REPO_ROOT / ".github" / "workflows"


class CacheKeyFixture:
    def __init__(self):
        self.tempdir = tempfile.TemporaryDirectory()
        self.root = Path(self.tempdir.name)
        (self.root / "scripts" / "utility").mkdir(parents=True)
        (self.root / "config").mkdir()
        shutil.copy2(KEY_SCRIPT,
                     self.root / "scripts" / "utility" / KEY_SCRIPT.name)
        for name in ("configure", ".gitmodules", "VERSION"):
            (self.root / name).write_text(name + "\n")
        (self.root / "config" / "gfortran_debug.cfg").write_text("config\n")
        self.stub_bin = self.root / "stub-bin"
        self.stub_bin.mkdir()
        git = self.stub_bin / "git"
        git.write_text(r'''#!/bin/bash
if [[ "$*" == *"ls-tree"* ]]; then
    printf '160000 commit %s\texternal/ezfio\n' "$PIN"
fi
exit 0
''')
        git.chmod(0o755)
        self.env = os.environ.copy()
        self.env["PATH"] = str(self.stub_bin) + os.pathsep + self.env.get(
            "PATH", "")

    def key(self, pin="pin-a"):
        env = self.env.copy()
        env["PIN"] = pin
        result = subprocess.run(
            ["python3", str(self.root / "scripts" / "utility" /
                            KEY_SCRIPT.name)],
            cwd=self.root, env=env, capture_output=True, text=True,
        )
        if result.returncode != 0:
            raise AssertionError(result.stdout + result.stderr)
        return result.stdout.strip()

    def cleanup(self):
        self.tempdir.cleanup()


class DependencyCacheKeyTest(unittest.TestCase):
    def test_key_is_stable_and_tracks_gitlink_and_configure_inputs(self):
        fixture = CacheKeyFixture()
        self.addCleanup(fixture.cleanup)
        first = fixture.key()
        self.assertEqual(first, fixture.key())
        self.assertNotEqual(first, fixture.key("pin-b"))
        (fixture.root / "configure").write_text("changed configure\n")
        self.assertNotEqual(first, fixture.key())


class WorkflowPolicyTest(unittest.TestCase):
    def test_rust_push_and_pull_request_paths_reuse_ai_job(self):
        text = (WORKFLOWS / "ai.yml").read_text()
        self.assertIn("push:\n    paths:\n      - 'rust/**'", text)
        self.assertIn("pull_request:\n    paths:\n      - 'ai/**'\n"
                      "      - 'rust/**'", text)
        self.assertIn("cargo test --workspace --exclude qp_edit", text)
        self.assertIn("cargo clippy --workspace --all-targets", text)

    def test_consumers_use_exact_keys_and_allow_cache_misses(self):
        for name in ("compilation.yml", "qp-test.yml"):
            with self.subTest(workflow=name):
                text = (WORKFLOWS / name).read_text()
                self.assertIn("key: ${{ steps.cache-key.outputs.key }}", text)
                self.assertIn("fail-on-cache-miss: false", text)
                self.assertNotIn("restore-keys", text)
                self.assertNotIn("qp2-config", text)
                self.assertNotIn("continue-on-error: false", text)
                self.assertIn("set -e", text)

    def test_producer_and_all_installers_have_no_masked_failures(self):
        for name in ("compilation.yml", "configuration.yml", "qp-test.yml"):
            with self.subTest(workflow=name):
                text = (WORKFLOWS / name).read_text()
                self.assertIn("scripts/utility/dependency_cache_key.py", text)
                self.assertIn("key=$(python3 scripts/utility/dependency_cache_key.py)",
                              text)
                self.assertIn("key: ${{ steps.cache-key.outputs.key }}", text)
                self.assertIn("fail-on-cache-miss: false", text)
                self.assertNotIn("|| :", text)
                self.assertNotIn("|| echo OK", text)
                self.assertIn("./configure -i libcint", text)
        configuration = (WORKFLOWS / "configuration.yml").read_text()
        qp_test = (WORKFLOWS / "qp-test.yml").read_text()
        self.assertIn("./configure -c config/gfortran_debug.cfg -b ninja",
                      configuration)
        self.assertIn("./configure -c ./config/gfortran_debug.cfg -b ninja",
                      qp_test)

    def test_integer_kind_gate_checks_both_logs_and_pipefail(self):
        text = (WORKFLOWS / "compilation.yml").read_text()
        self.assertIn("set -o pipefail", text)
        self.assertIn("tee core-build.log", text)
        gate = 'grep -n -i "type mismatch" core-build.log plugin-build.log'
        self.assertIn(gate, text)
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)

            def run_gate(core, plugin):
                (root / "core-build.log").write_text(core)
                (root / "plugin-build.log").write_text(plugin)
                command = "if %s; then exit 1; fi" % gate
                return subprocess.run(["bash", "-c", command], cwd=root)

            self.assertEqual(run_gate("", "").returncode, 0)
            self.assertEqual(run_gate(
                "core.f90:10: Error: type mismatch in argument\n", ""
            ).returncode, 1)
            self.assertEqual(run_gate(
                "", "plugin.f90:20: Error: type mismatch in argument\n"
            ).returncode, 1)
            failed = subprocess.run(
                ["bash", "-c", "set -o pipefail; (exit 7) | tee core.log"],
                cwd=root, capture_output=True)
            self.assertNotEqual(failed.returncode, 0)

    def test_bare_clone_rust_tests_exclude_qp_edit(self):
        paths = (
            ".github/workflows/qp-test.yml",
            ".claude/skills/develop-qp/SKILL.md",
            "docs/source/programmers_guide/rust_tooling.rst",
            "docs/source/programmers_guide/qp_test.rst",
            "rust/crates/qp-ezfio/implementation.md",
        )
        for rel in paths:
            with self.subTest(path=rel):
                text = (REPO_ROOT / rel).read_text()
                self.assertIn("cargo test --workspace --exclude qp_edit", text)
                self.assertIn("data/qp_edit_config", text)


if __name__ == "__main__":
    unittest.main()
