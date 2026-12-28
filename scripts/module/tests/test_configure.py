import os
from pathlib import Path
import shutil
import subprocess
import tempfile
import unittest


REPO_ROOT = Path(__file__).resolve().parents[3]
CONFIGURE = REPO_ROOT / "configure"
CONFIG = "config/gfortran_debug.cfg"


class ConfigureFixture:
    """A disposable configure copy whose external commands are stubs."""

    def __init__(self):
        self.tempdir = tempfile.TemporaryDirectory()
        self.root = Path(self.tempdir.name)
        for directory in (
                "bin", "config", "etc", "external/qp2-dependencies",
                "external/irpf90", "external/ezfio", "plugins/local/gpu_x86",
                "plugins/local/gpu_intel", "plugins/local/gpu_nvidia",
                "scripts/compilation", "src"):
            (self.root / directory).mkdir(parents=True, exist_ok=True)
        shutil.copy2(CONFIGURE, self.root / "configure")
        (self.root / CONFIG).write_text("")
        (self.root / "quantum_package.rc").write_text(
            'export QP_ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd -P)"\n'
            'export QP_EZFIO="${QP_ROOT}/external/ezfio"\n')
        self.log = self.root / "commands.log"
        self.stub_bin = self.root / "stub-bin"
        self.stub_bin.mkdir()
        self._write_stubs()
        self.env = os.environ.copy()
        for name in ("QP_ROOT", "QP_EZFIO", "CONFIG", "BUILD_SYSTEM", "GPU",
                     "TRAVIS", "GENERATOR_MODE", "GIT_FAIL", "MAKE_CLEAN_RC",
                     "NINJA_CLEAN_RC"):
            self.env.pop(name, None)
        self.env.update({
            "PATH": str(self.stub_bin) + os.pathsep + self.env.get("PATH", ""),
            "COMMAND_LOG": str(self.log),
            "GENERATOR_MODE": "create",
        })

    def cleanup(self):
        self.tempdir.cleanup()

    def executable(self, name, body):
        path = self.stub_bin / name
        path.write_text("#!/bin/bash\n" + body)
        path.chmod(0o755)

    def _write_stubs(self):
        self.executable("git", r'''
printf 'git %s\n' "$*" >> "$COMMAND_LOG"
if [[ -n ${GIT_FAIL:-} && "$*" == *"${GIT_FAIL}"* ]]; then
    exit 42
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
exit 0
''')
        self.executable("python3", "exit 0\n")
        for name in ("irpf90", "cmake", "cargo"):
            self.executable(name, "exit 0\n")
        for name in ("make", "ninja"):
            self.executable(name, r'''
printf '%s %s\n' "$(basename "$0")" "$*" >> "$COMMAND_LOG"
if [[ " $* " == *" clean "* ]]; then
    if [[ $(basename "$0") == make ]]; then
        exit "${MAKE_CLEAN_RC:-0}"
    else
        exit "${NINJA_CLEAN_RC:-0}"
    fi
fi
exit 0
''')
        generator = self.root / "scripts" / "compilation" / "qp_create_ninja"
        generator.write_text(r'''#!/bin/bash
printf 'qp_create_ninja %s\n' "$*" >> "$COMMAND_LOG"
case ${GENERATOR_MODE:-create} in
    fail) exit 1 ;;
    noop) exit 0 ;;
esac
if [[ " $* " == *" --make "* ]]; then
    mkdir -p "$QP_ROOT/config"
    printf 'make manifest\n' > "$QP_ROOT/config/Makefile"
    rm -f "$QP_ROOT/build.ninja" "$QP_ROOT/config/build.ninja"
else
    mkdir -p "$QP_ROOT/config"
    printf 'ninja manifest\n' > "$QP_ROOT/build.ninja"
    printf 'ninja config\n' > "$QP_ROOT/config/build.ninja"
    rm -f "$QP_ROOT/config/Makefile"
fi
''')
        generator.chmod(0o755)

    def run(self, *args, env=None):
        run_env = self.env.copy()
        if env:
            run_env.update(env)
        return subprocess.run(
            ["bash", str(self.root / "configure"), *args], cwd=self.root,
            env=run_env, capture_output=True, text=True)

    def commands(self):
        if not self.log.exists():
            return []
        return self.log.read_text().splitlines()


class ConfigureTest(unittest.TestCase):
    def fixture(self):
        fixture = ConfigureFixture()
        self.addCleanup(fixture.cleanup)
        return fixture

    def test_gpu_option_order_is_independent(self):
        orders = [
            (["-g", "none", "-b", "ninja", "-c", CONFIG], "ninja"),
            (["-b", "ninja", "-g", "none", "-c", CONFIG], "ninja"),
            (["-c", CONFIG, "-b", "ninja", "-g", "none"], "ninja"),
            (["-g", "none", "-c", CONFIG, "-b", "make"], "make"),
            (["-b", "make", "-g", "none", "-c", CONFIG], "make"),
            (["-c", CONFIG, "-g", "none", "-b", "make"], "make"),
        ]
        for args, build_system in orders:
            with self.subTest(args=args):
                fixture = self.fixture()
                result = fixture.run(*args)
                self.assertEqual(result.returncode, 0,
                                 result.stdout + result.stderr)
                rc = (fixture.root / "etc" / "00.qp_root.rc").read_text()
                self.assertIn("export QP_BUILD_SYSTEM=" + build_system, rc)
                generator = [line for line in fixture.commands()
                             if line.startswith("qp_create_ninja ")]
                self.assertEqual(len(generator), 1)
                self.assertEqual("--make" in generator[0],
                                 build_system == "make")
                self.assertTrue((fixture.root / "src" / "gpu_arch").is_symlink())

    def test_generator_failure_and_stale_manifest_are_errors(self):
        for build_system in ("make", "ninja"):
            for mode in ("fail", "noop"):
                with self.subTest(build_system=build_system, mode=mode):
                    fixture = self.fixture()
                    manifest = (fixture.root / "config" / "Makefile"
                                if build_system == "make"
                                else fixture.root / "build.ninja")
                    manifest.parent.mkdir(parents=True, exist_ok=True)
                    manifest.write_text("stale manifest\n")
                    result = fixture.run(
                        "-c", CONFIG, "-b", build_system,
                        env={"GENERATOR_MODE": mode})
                    self.assertNotEqual(result.returncode, 0,
                                        result.stdout + result.stderr)
                    self.assertIn("does not exist", result.stdout + result.stderr)
                    self.assertFalse(manifest.exists())

    def test_bare_dependency_check_keeps_missing_manifest_success(self):
        fixture = self.fixture()
        result = fixture.run()
        self.assertEqual(result.returncode, 0, result.stdout + result.stderr)
        self.assertIn("does not exist", result.stdout)
        self.assertFalse(any(line.startswith("qp_create_ninja ")
                             for line in fixture.commands()))

    def test_early_git_failure_propagates(self):
        fixture = self.fixture()
        result = fixture.run(env={"GIT_FAIL": "submodule update"})
        self.assertEqual(result.returncode, 42,
                         result.stdout + result.stderr)
        self.assertFalse(any(line.startswith("qp_create_ninja ")
                             for line in fixture.commands()))

    def test_switch_cleans_old_system_before_generation(self):
        for target, old_tool in (("make", "ninja"), ("ninja", "make")):
            with self.subTest(target=target):
                fixture = self.fixture()
                if target == "make":
                    (fixture.root / "build.ninja").write_text("old ninja\n")
                    (fixture.root / "config" / "build.ninja").write_text(
                        "old ninja config\n")
                else:
                    (fixture.root / "config" / "Makefile").write_text(
                        "old make\n")
                result = fixture.run("-c", CONFIG, "-b", target)
                self.assertEqual(result.returncode, 0,
                                 result.stdout + result.stderr)
                commands = fixture.commands()
                clean = next(i for i, line in enumerate(commands)
                             if line.startswith(old_tool + " ")
                             and line.endswith(" clean"))
                generate = next(i for i, line in enumerate(commands)
                                if line.startswith("qp_create_ninja "))
                self.assertLess(clean, generate)
                self.assertNotIn("run `", result.stdout)
                self.assertFalse((fixture.root / "config" /
                                  ("build.ninja" if target == "make"
                                   else "Makefile")).exists())

    def test_cleanup_failure_stops_before_generation(self):
        for target, old_tool, variable in (
                ("make", "ninja", "NINJA_CLEAN_RC"),
                ("ninja", "make", "MAKE_CLEAN_RC")):
            with self.subTest(target=target):
                fixture = self.fixture()
                if target == "make":
                    old_manifest = fixture.root / "build.ninja"
                else:
                    old_manifest = fixture.root / "config" / "Makefile"
                old_manifest.write_text("old manifest\n")
                result = fixture.run("-c", CONFIG, "-b", target,
                                     env={variable: "1"})
                self.assertNotEqual(result.returncode, 0,
                                    result.stdout + result.stderr)
                self.assertTrue(old_manifest.exists())
                self.assertFalse(any(line.startswith("qp_create_ninja ")
                                     for line in fixture.commands()))


if __name__ == "__main__":
    unittest.main()
