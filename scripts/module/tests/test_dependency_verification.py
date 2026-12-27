import os
from pathlib import Path
import shutil
import subprocess
import tempfile
import unittest


REPO_ROOT = Path(__file__).resolve().parents[3]
CONFIGURE = REPO_ROOT / "configure"


class DependencyFixture:
    def __init__(self):
        self.tempdir = tempfile.TemporaryDirectory()
        self.root = Path(self.tempdir.name)
        for directory in (
                "bin", "config", "etc", "lib", "lib64", "src",
                "external/qp2-dependencies", "external/irpf90",
                "external/ezfio", "external/Python",
                "plugins/local/gpu_x86"):
            (self.root / directory).mkdir(parents=True, exist_ok=True)
        shutil.copy2(CONFIGURE, self.root / "configure")
        (self.root / "config" / "gfortran_debug.cfg").write_text("")
        (self.root / "quantum_package.rc").write_text(
            'export QP_ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd -P)"\n'
            'export PATH="${QP_ROOT}/bin:$PATH"\n'
            'export PYTHONPATH="${QP_ROOT}/external/Python:${PYTHONPATH:-}"\n'
            'export PKG_CONFIG_PATH="${QP_ROOT}/lib/pkgconfig:${PKG_CONFIG_PATH:-}"\n'
        )
        self.stub_bin = self.root / "stub-bin"
        self.stub_bin.mkdir()
        self._write_stubs()
        self.env = os.environ.copy()
        self.env.update({
            "PATH": str(self.stub_bin) + os.pathsep + self.env.get("PATH", ""),
        })
        for name in ("QP_ROOT", "QP_BUILD_SYSTEM", "CONFIG", "BUILD_SYSTEM",
                     "FAIL_INSTALL", "OMIT_ARTIFACT", "MOCK_VERSION", "PIN",
                     "ACTUAL_PIN", "INSTALL_NOOP"):
            self.env.pop(name, None)

    def executable(self, name, body):
        path = self.stub_bin / name
        path.write_text("#!/bin/bash\n" + body)
        path.chmod(0o755)

    def _write_stubs(self):
        self.executable("git", r'''
if [[ "$*" == *"ls-tree"* ]]; then
    printf '160000 commit %s\texternal/ezfio\n' "${PIN:-pin-a}"
elif [[ "$*" == *"rev-parse HEAD"* ]]; then
    printf '%s\n' "${ACTUAL_PIN:-${PIN:-pin-a}}"
fi
exit 0
''')
        self.executable("gcc", r'''
out=
while [[ $# -gt 0 ]]; do
    if [[ $1 == -o ]]; then
        out=$2
        shift 2
    else
        shift
    fi
done
printf '#!/bin/sh\nexit 0\n' > "$out"
chmod +x "$out"
''')
        for name in ("irpf90", "cargo"):
            self.executable(name, "exit 0\n")
        self.executable("cmake", r'''
if [[ ${INSTALL_NOOP:-0} == 1 ]]; then
    exit 0
fi
if [[ "$*" == *"--target install"* ]]; then
    mkdir -p "$QP_ROOT/lib"
    printf 'not a real library\n' > "$QP_ROOT/lib/libcint.a"
fi
exit 0
''')
        self.executable("sleep", "exit 0\n")
        self.executable("pkg-config", r'''
if [[ "$*" == *"--modversion zlib"* ]]; then
    printf '%s\n' "${MOCK_VERSION:-1.2.11}"
fi
exit 0
''')
        self.executable("tar", r'''
mkdir -p zlib-1.2.11
cat > zlib-1.2.11/configure <<'EOF'
#!/bin/bash
exit 0
EOF
chmod +x zlib-1.2.11/configure
''')
        self.executable("make", r'''
if [[ ${INSTALL_NOOP:-0} == 1 ]]; then
    exit 0
fi
if [[ ${FAIL_INSTALL:-0} == 1 ]]; then
    exit 42
fi
if [[ ${OMIT_ARTIFACT:-0} != 1 ]]; then
    mkdir -p "$QP_ROOT/lib/pkgconfig"
    printf 'not a real library\n' > "$QP_ROOT/lib/libz.so"
    cat > "$QP_ROOT/lib/pkgconfig/zlib.pc" <<EOF
Name: zlib
Description: mock zlib
Version: ${MOCK_VERSION:-1.2.11}
EOF
fi
exit 0
''')

    def run(self, package="zlib", **env):
        run_env = self.env.copy()
        run_env.update({key: str(value) for key, value in env.items()})
        return subprocess.run(
            ["bash", str(self.root / "configure"), "-i", package],
            cwd=self.root, env=run_env, capture_output=True, text=True,
        )

    def run_final(self, **env):
        run_env = self.env.copy()
        run_env.update({key: str(value) for key, value in env.items()})
        return subprocess.run(
            ["bash", str(self.root / "configure"), "-c",
             "config/gfortran_debug.cfg"],
            cwd=self.root, env=run_env, capture_output=True, text=True,
        )

    def receipt(self):
        return self.root / "external" / ".qp-dependency-receipts" / "zlib"

    def cleanup(self):
        self.tempdir.cleanup()


class DependencyVerificationTest(unittest.TestCase):
    def fixture(self):
        fixture = DependencyFixture()
        self.addCleanup(fixture.cleanup)
        return fixture

    def test_correct_artifact_and_version_pass(self):
        fixture = self.fixture()
        result = fixture.run()
        self.assertEqual(result.returncode, 0,
                         result.stdout + result.stderr)
        self.assertIn("version=1.2.11", fixture.receipt().read_text())

    def test_missing_artifact_fails(self):
        fixture = self.fixture()
        result = fixture.run(OMIT_ARTIFACT=1)
        self.assertNotEqual(result.returncode, 0,
                            result.stdout + result.stderr)
        self.assertIn("requested artifact is missing",
                      result.stdout + result.stderr)
        self.assertFalse(fixture.receipt().exists())

    def test_wrong_version_fails_even_with_linkable_artifact(self):
        fixture = self.fixture()
        result = fixture.run(MOCK_VERSION="9.9.9")
        self.assertNotEqual(result.returncode, 0,
                            result.stdout + result.stderr)
        self.assertIn("found version 9.9.9", result.stdout + result.stderr)
        self.assertFalse(fixture.receipt().exists())

    def libcint_fixture(self):
        fixture = self.fixture()
        submodule = fixture.root / "external" / "libcint"
        submodule.mkdir()
        (submodule / ".git").write_text("gitdir: mock\n")
        return fixture

    def test_libcint_pin_is_checked(self):
        for actual_pin, expected_status in (("pin-a", 0), ("pin-b", 1)):
            with self.subTest(actual_pin=actual_pin):
                fixture = self.libcint_fixture()
                result = fixture.run("libcint", PIN="pin-a",
                                     ACTUAL_PIN=actual_pin)
                if expected_status == 0:
                    self.assertEqual(result.returncode, 0,
                                     result.stdout + result.stderr)
                else:
                    self.assertNotEqual(result.returncode, 0,
                                        result.stdout + result.stderr)
                    self.assertIn("found pin pin-b",
                                  result.stdout + result.stderr)

    def test_stale_pin_artifact_is_invalidated_before_noop_install(self):
        fixture = self.libcint_fixture()
        first = fixture.run("libcint", PIN="pin-a", ACTUAL_PIN="pin-a")
        self.assertEqual(first.returncode, 0, first.stdout + first.stderr)
        artifact = fixture.root / "lib" / "libcint.a"
        self.assertTrue(artifact.exists())
        second = fixture.run("libcint", PIN="pin-b", ACTUAL_PIN="pin-b",
                             INSTALL_NOOP=1)
        self.assertNotEqual(second.returncode, 0,
                            second.stdout + second.stderr)
        self.assertIn("requested artifact is missing",
                      second.stdout + second.stderr)
        self.assertFalse(artifact.exists())

    def test_final_configure_rejects_stale_cached_receipt(self):
        fixture = self.libcint_fixture()
        first = fixture.run("libcint", PIN="pin-a", ACTUAL_PIN="pin-a")
        self.assertEqual(first.returncode, 0, first.stdout + first.stderr)
        result = fixture.run_final(PIN="pin-b", ACTUAL_PIN="pin-b")
        self.assertNotEqual(result.returncode, 0,
                            result.stdout + result.stderr)
        self.assertIn("cached libcint receipt does not match",
                      result.stdout + result.stderr)

    def test_final_configure_rejects_wrong_artifact_with_matching_receipt(self):
        fixture = self.fixture()
        first = fixture.run()
        self.assertEqual(first.returncode, 0,
                         first.stdout + first.stderr)
        result = fixture.run_final(MOCK_VERSION="9.9.9")
        self.assertNotEqual(result.returncode, 0,
                            result.stdout + result.stderr)
        self.assertIn("found version 9.9.9", result.stdout + result.stderr)

    def test_installer_failure_is_not_hidden(self):
        fixture = self.fixture()
        result = fixture.run(FAIL_INSTALL=1)
        self.assertNotEqual(result.returncode, 0,
                            result.stdout + result.stderr)
        self.assertFalse(fixture.receipt().exists())


if __name__ == "__main__":
    unittest.main()
