import os
from pathlib import Path
import re
import shutil
import subprocess
import tempfile
import unittest


REPO_ROOT = Path(__file__).resolve().parents[3]
INSTALLER = REPO_ROOT / "scripts" / "compilation" / "rust_install_bin.sh"


class RustFixture:
    def __init__(self):
        self.tempdir = tempfile.TemporaryDirectory()
        self.root = Path(self.tempdir.name)
        (self.root / "scripts" / "compilation").mkdir(parents=True)
        (self.root / "rust" / "target" / "release").mkdir(parents=True)
        (self.root / "bin").mkdir()
        shutil.copy2(INSTALLER,
                     self.root / "scripts" / "compilation" / "rust_install_bin.sh")
        self.mock_bin = self.root / "mock-bin"
        self.mock_bin.mkdir()
        self.cargo_log = self.root / "cargo.log"
        self._write_cargo()
        self.env = os.environ.copy()
        self.env.pop("QP_ROOT", None)
        self.env.pop("QP_KEEP_RUST_TARGET", None)
        self.env.update({
            "PATH": str(self.mock_bin) + os.pathsep + self.env.get("PATH", ""),
            "CARGO_LOG": str(self.cargo_log),
        })

    def cleanup(self):
        self.tempdir.cleanup()

    def _write_cargo(self):
        cargo = self.mock_bin / "cargo"
        cargo.write_text(r'''#!/bin/bash
printf 'QP_ROOT=%s args=%s\n' "${QP_ROOT:-UNSET}" "$*" >> "$CARGO_LOG"
if [[ ${1:-} == build ]]; then
    mkdir -p "$QP_ROOT/rust/target/release"
    for name in qp_mcp qp_summary; do
        printf '#!/bin/sh\nexit 0\n' > "$QP_ROOT/rust/target/release/$name"
        chmod +x "$QP_ROOT/rust/target/release/$name"
    done
fi
exit 0
''')
        cargo.chmod(0o755)

    def install(self, *names):
        env = self.env.copy()
        env["QP_ROOT"] = str(self.root)
        subprocess.run(["cargo", "build"], cwd=self.root, env=env,
                       check=True, capture_output=True, text=True)
        return subprocess.run(
            [str(self.root / "scripts" / "compilation" /
                  "rust_install_bin.sh"), *names],
            cwd=self.root, env=env, capture_output=True, text=True)

    def make_mcp(self):
        shutil.copy2(REPO_ROOT / "Makefile", self.root / "Makefile")
        env = self.env.copy()
        env.pop("QP_ROOT", None)
        return subprocess.run(
            [shutil.which("make"), "-C", str(self.root), "mcp"],
            cwd=self.root, env=env, capture_output=True, text=True)


class RustInstallTest(unittest.TestCase):
    def fixture(self):
        fixture = RustFixture()
        self.addCleanup(fixture.cleanup)
        return fixture

    def test_qp_summary_is_in_install_and_archive_lists(self):
        build = (REPO_ROOT / "scripts" / "compilation" /
                 "build_rust_tools.sh").read_text()
        tools = re.search(r'^tools="([^"]+)"', build, re.M).group(1).split()
        self.assertIn("qp_summary", tools)
        archive = (REPO_ROOT / "bin" / "qp_export_as_tgz").read_text()
        rust_exec = re.search(
            r"for i in element_create_db(.*?) ; do", archive, re.S).group(1)
        self.assertIn("qp_summary", rust_exec.split())

    def test_installer_copies_qp_summary(self):
        fixture = self.fixture()
        result = fixture.install("qp_summary")
        self.assertEqual(result.returncode, 0, result.stdout + result.stderr)
        installed = fixture.root / "bin" / "qp_summary"
        self.assertTrue(installed.is_file())
        self.assertTrue(os.access(installed, os.X_OK))

    def test_standalone_mcp_exports_computed_qp_root(self):
        fixture = self.fixture()
        result = fixture.make_mcp()
        self.assertEqual(result.returncode, 0, result.stdout + result.stderr)
        self.assertTrue((fixture.root / "bin" / "qp_mcp").is_file())
        log = fixture.cargo_log.read_text()
        self.assertIn("QP_ROOT=" + str(fixture.root.resolve()), log)
        self.assertNotIn("QP_ROOT=UNSET", log)


if __name__ == "__main__":
    unittest.main()
