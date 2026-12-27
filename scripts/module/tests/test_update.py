import os
from pathlib import Path
import subprocess
import tempfile
import unittest


REPO_ROOT = Path(__file__).resolve().parents[3]
QP_UPDATE = REPO_ROOT / "bin" / "qp_update"
QP_RC = REPO_ROOT / "etc" / "qp.rc"


class UpdateFixture:
    def __init__(self):
        self.tempdir = tempfile.TemporaryDirectory()
        self.root = Path(self.tempdir.name)
        (self.root / "etc").mkdir()
        (self.root / "etc" / "ezfio.rc").write_text("")
        self.stub_bin = self.root / "stub-bin"
        self.stub_bin.mkdir()
        self.log = self.root / "commands.log"
        self._stub("git")
        self._stub("make")
        self._stub("ninja")
        self.env = os.environ.copy()
        self.env.update({
            "QP_ROOT": str(self.root),
            "PATH": str(self.stub_bin) + os.pathsep + self.env.get("PATH", ""),
            "COMMAND_LOG": str(self.log),
        })
        for name in ("QP_BUILD_SYSTEM", "FAIL_STEP"):
            self.env.pop(name, None)

    def _stub(self, name):
        path = self.stub_bin / name
        path.write_text(r'''#!/bin/bash
tool=$(basename "$0")
if [[ $# -eq 0 ]]; then
    printf '%s\n' "$tool" >> "$COMMAND_LOG"
else
    printf '%s %s\n' "$tool" "$*" >> "$COMMAND_LOG"
fi
if [[ -n ${FAIL_STEP:-} && ( "$*" == "$FAIL_STEP" ||
     ( $# -eq 0 && "$tool" == "$FAIL_STEP" ) ||
     "$tool $*" == "$FAIL_STEP" ) ]]; then
    exit 42
fi
exit 0
''')
        path.chmod(0o755)

    def run(self, build_system="make", fail_step=None):
        env = self.env.copy()
        env["QP_BUILD_SYSTEM"] = build_system
        if fail_step:
            env["FAIL_STEP"] = fail_step
        return subprocess.run(
            ["bash", str(QP_UPDATE)], input="y\n", text=True,
            cwd=self.root, env=env, capture_output=True,
        )

    def commands(self):
        if not self.log.exists():
            return []
        return self.log.read_text().splitlines()

    def cleanup(self):
        self.tempdir.cleanup()


class QpUpdateTest(unittest.TestCase):
    def fixture(self):
        fixture = UpdateFixture()
        self.addCleanup(fixture.cleanup)
        return fixture

    def test_success_uses_current_upstream_and_recursive_submodules(self):
        for build_system in ("make", "ninja"):
            with self.subTest(build_system=build_system):
                fixture = self.fixture()
                result = fixture.run(build_system)
                self.assertEqual(result.returncode, 0,
                                 result.stdout + result.stderr)
                self.assertEqual(fixture.commands(), [
                    "git pull --ff-only",
                    "git submodule sync --recursive",
                    "git submodule update --init --recursive",
                    build_system + " clean",
                    build_system,
                ])
                self.assertNotIn("origin master", "\n".join(fixture.commands()))

    def test_every_failed_step_stops_before_the_build(self):
        cases = [
            ("pull --ff-only", "git pull --ff-only"),
            ("submodule sync --recursive", "git submodule sync --recursive"),
            ("submodule update --init --recursive",
             "git submodule update --init --recursive"),
            ("clean", "make clean"),
            ("make", "make"),
        ]
        for fail_step, last_command in cases:
            with self.subTest(fail_step=fail_step):
                fixture = self.fixture()
                result = fixture.run(fail_step=fail_step)
                self.assertEqual(result.returncode, 42,
                                 result.stdout + result.stderr)
                self.assertEqual(fixture.commands()[-1], last_command)
                self.assertNotIn("ninja", "\n".join(fixture.commands()))

    def test_qp_update_preserves_nonzero_status(self):
        fixture = self.fixture()
        script = (
            "source \"$QP_RC\"; "
            "qp_update() { return 37; }; "
            "qp update"
        )
        env = fixture.env.copy()
        env["QP_RC"] = str(QP_RC)
        result = subprocess.run(
            ["bash", "-c", script], cwd=fixture.root, env=env,
            capture_output=True, text=True,
        )
        self.assertEqual(result.returncode, 37,
                         result.stdout + result.stderr)


if __name__ == "__main__":
    unittest.main()
