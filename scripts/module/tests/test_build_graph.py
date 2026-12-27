import os
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile
import unittest


REPO_ROOT = Path(__file__).resolve().parents[3]
GENERATOR = REPO_ROOT / "scripts" / "compilation" / "qp_create_ninja"


class BuildGraphFixture:
    def __init__(self):
        self.tempdir = tempfile.TemporaryDirectory()
        self.root = Path(self.tempdir.name)
        for directory in ("config", "lib", "src/m", "scripts/compilation",
                          "external/ezfio/runtime/fortran"):
            (self.root / directory).mkdir(parents=True, exist_ok=True)
        (self.root / "src" / "m" / "NEED").write_text("")
        self.ezfio = self.root / "external" / "ezfio"
        (self.ezfio / "Makefile").write_text("all:\n")
        self.source = self.ezfio / "runtime" / "fortran" / "x.f90"
        self.source.write_text("source one\n")
        # A fake gitdir selects the git-based input path in the generator.
        (self.ezfio / ".git").write_text("gitdir: fixture\n")
        self.pin = self.root / "pin"
        self.pin.write_text("pin-one\n")
        self.config = self.root / "config" / "test.cfg"
        self.config.write_text("""[OPTION]
OPENMP = false
MODE = development
[COMMON]
FC = gfortran
CC = gcc
CFLAGS =
FCFLAGS =
IRPF90 = irpf90
IRPF90_FLAGS = --ninja
LAPACK_LIB =
LIB =
[development]
""")
        (self.root / "scripts" / "compilation" / "qp_make_step.py").write_text(
            "import sys\nsys.exit(0)\n")
        self.make_log = self.root / "ezfio-make.log"
        self.mock_bin = self.root / "mock-bin"
        self.mock_bin.mkdir()
        self.real_make = shutil.which("make")
        self.real_ninja = shutil.which("ninja")
        self._write_stubs()
        self.env = os.environ.copy()
        for name in ("EZFIO_HDF5", "EZFIO_MAKE_RC", "EZFIO_VERYCLEAN_RC",
                     "RM_RC"):
            self.env.pop(name, None)
        self.env.update({
            "QP_ROOT": str(self.root),
            "QP_EZFIO": str(self.ezfio),
            "PIN_FILE": str(self.pin),
            "EZFIO_MAKE_LOG": str(self.make_log),
            "PATH": str(self.mock_bin) + os.pathsep + self.env.get("PATH", ""),
            "PYTHONPATH": os.pathsep.join([
                str(REPO_ROOT / "scripts" / "compilation"),
                str(REPO_ROOT / "scripts" / "module"),
                str(REPO_ROOT / "scripts" / "utility"),
            ] + ([self.env["PYTHONPATH"]] if self.env.get("PYTHONPATH") else [])),
            "PYTHONDONTWRITEBYTECODE": "1",
        })

    def cleanup(self):
        self.tempdir.cleanup()

    def executable(self, name, body):
        path = self.mock_bin / name
        path.write_text("#!/bin/bash\n" + body)
        path.chmod(0o755)

    def _write_stubs(self):
        self.executable("git", r'''
if [[ " $* " == *" rev-parse HEAD "* ]]; then
    cat "$PIN_FILE"
    exit 0
fi
if [[ " $* " == *" ls-files -s "* ]]; then
    printf '160000 %s 0\texternal/ezfio\n' "$(cat "$PIN_FILE")"
    exit 0
fi
if [[ " $* " == *" ls-files -z "* ]]; then
    printf 'Makefile\0runtime/fortran/x.f90\0'
    exit 0
fi
exit 1
''')
        self.executable("make", r'''
printf 'make %s\n' "$*" >> "$EZFIO_MAKE_LOG"
if [[ ${1:-} == veryclean ]]; then
    exit "${EZFIO_VERYCLEAN_RC:-0}"
fi
if [[ ${EZFIO_MAKE_RC:-0} -ne 0 ]]; then
    exit "$EZFIO_MAKE_RC"
fi
mkdir -p lib
printf 'archive\n' > lib/libezfio_irp.a
''')
        self.executable("rm", r'''
if [[ ${RM_RC:-0} -ne 0 ]]; then
    exit "$RM_RC"
fi
exec /bin/rm "$@"
''')

    def generate(self, mode):
        code = r'''
import os
from pathlib import Path
import runpy
q = runpy.run_path(os.environ["GENERATOR"])
root = Path(os.environ["QP_ROOT"])
config = str(root / "config" / "test.cfg")
if os.environ["GRAPH_MODE"] == "make":
    module = q["Path"](str(root / "src" / "m"), "m")
    q["create_make_global"](
        [module], {module: []},
        {module: {"l_src": [], "l_obj": [], "l_depend": [],
                  "l_template": []}}, {}, [], config, 1, 1, 1)
else:
    lines = q["ninja_create_env_variable"](config, 1, 1, 1)
    lines += q["ninja_ezfio_rule"]()
    lines += q["ninja_ezfio_build"]([], {})
    content = q["header"] + "\n".join(lines)
    manifest = root / "config" / "build.ninja"
    if not manifest.exists() or manifest.read_text() != content:
        manifest.write_text(content)
'''
        env = self.env.copy()
        env.update({"GENERATOR": str(GENERATOR), "GRAPH_MODE": mode})
        result = subprocess.run([sys.executable, "-c", code], env=env,
                                capture_output=True, text=True)
        if result.returncode:
            raise AssertionError(result.stdout + result.stderr)

    def create(self, make_mode):
        command = [sys.executable, str(GENERATOR), "create", "--development",
                   str(self.config)]
        if make_mode:
            command.append("--make")
        result = subprocess.run(command, cwd=self.root, env=self.env,
                                capture_output=True, text=True)
        if result.returncode:
            raise AssertionError(result.stdout + result.stderr)

    def update(self):
        result = subprocess.run([sys.executable, str(GENERATOR), "update"],
                                cwd=self.root, env=self.env,
                                capture_output=True, text=True)
        if result.returncode:
            raise AssertionError(result.stdout + result.stderr)

    def build(self, mode, env=None):
        run_env = self.env.copy()
        if env:
            run_env.update(env)
        output = self.root / "lib" / "libezfio_irp.a"
        if mode == "make":
            command = [self.real_make, "-f",
                       str(self.root / "config" / "Makefile"), str(output)]
        else:
            command = [self.real_ninja, "-f",
                       str(self.root / "config" / "build.ninja"), str(output)]
        return subprocess.run(command, cwd=self.root, env=run_env,
                              capture_output=True, text=True)

    def manifest(self, mode):
        return (self.root / "config" /
                ("Makefile" if mode == "make" else "build.ninja"))

    def output_exists(self):
        return os.path.lexists(self.root / "lib" / "libezfio_irp.a")

    def make_calls(self):
        if not self.make_log.exists():
            return []
        return self.make_log.read_text().splitlines()


class BuildGraphTest(unittest.TestCase):
    def fixture(self):
        fixture = BuildGraphFixture()
        self.addCleanup(fixture.cleanup)
        return fixture

    def test_failed_ezfio_commands_do_not_publish_archive(self):
        for mode in ("make", "ninja"):
            with self.subTest(mode=mode, failure="make"):
                fixture = self.fixture()
                fixture.generate(mode)
                result = fixture.build(mode, {"EZFIO_MAKE_RC": "1"})
                self.assertNotEqual(result.returncode, 0,
                                    result.stdout + result.stderr)
                self.assertFalse(fixture.output_exists())
            with self.subTest(mode=mode, failure="rm"):
                fixture = self.fixture()
                fixture.generate(mode)
                result = fixture.build(mode, {"RM_RC": "1"})
                self.assertNotEqual(result.returncode, 0,
                                    result.stdout + result.stderr)
                self.assertFalse(fixture.output_exists())

    def test_failed_ninja_cd_does_not_publish_archive(self):
        fixture = self.fixture()
        fixture.generate("ninja")
        manifest = fixture.manifest("ninja")
        manifest.write_text(manifest.read_text().replace(
            "cd $QP_ROOT/external/ezfio", "cd $QP_ROOT/no-such-directory"))
        result = fixture.build("ninja")
        self.assertNotEqual(result.returncode, 0,
                            result.stdout + result.stderr)
        self.assertFalse(fixture.output_exists())

    def test_source_pin_and_no_change_in_both_graphs(self):
        for mode in ("make", "ninja"):
            with self.subTest(mode=mode):
                fixture = self.fixture()
                (fixture.root / "src" / "m" / "m.irp.f").write_text(
                    "program m\nend program m\n")
                fixture.create(mode == "make")
                manifest = fixture.manifest(mode)
                first = fixture.build(mode)
                self.assertEqual(first.returncode, 0,
                                 first.stdout + first.stderr)
                calls = len(fixture.make_calls())
                self.assertGreater(calls, 0)

                old_mtime = manifest.stat().st_mtime_ns
                fixture.update()
                self.assertEqual(manifest.stat().st_mtime_ns, old_mtime)
                unchanged = fixture.build(mode)
                self.assertEqual(unchanged.returncode, 0,
                                 unchanged.stdout + unchanged.stderr)
                self.assertEqual(len(fixture.make_calls()), calls)

                fixture.source.write_text("source two\n")
                stat = fixture.source.stat()
                os.utime(fixture.source, (stat.st_atime, stat.st_mtime + 5))
                changed = fixture.build(mode)
                self.assertEqual(changed.returncode, 0,
                                 changed.stdout + changed.stderr)
                self.assertGreater(len(fixture.make_calls()), calls)
                calls = len(fixture.make_calls())

                fixture.pin.write_text("pin-two\n")
                fixture.update()
                self.assertIn("pin-two", manifest.read_text())
                pinned = fixture.build(mode)
                self.assertEqual(pinned.returncode, 0,
                                 pinned.stdout + pinned.stderr)
                self.assertGreater(len(fixture.make_calls()), calls)

    def test_switch_generation_preserves_handwritten_makefile(self):
        for first_mode, second_mode in ((True, False), (False, True)):
            with self.subTest(first_make=first_mode):
                fixture = self.fixture()
                (fixture.root / "src" / "m" / "m.irp.f").write_text(
                    "program m\nend program m\n")
                fixture.create(first_mode)
                makefile = fixture.root / "src" / "m" / "Makefile"
                makefile.write_text("hand-written sentinel\n")
                fixture.create(second_mode)
                self.assertEqual(makefile.read_text(),
                                 "hand-written sentinel\n")

    def test_ninja_rag_alias_always_runs_the_freshness_guard(self):
        fixture = self.fixture()
        (fixture.root / "src" / "m" / "m.irp.f").write_text(
            "program m\nend program m\n")
        fixture.create(False)
        manifest = (fixture.root / "build.ninja").read_text()
        self.assertIn("build rag: rag\n", manifest)
        self.assertNotIn("build rag: phony", manifest)

    def test_generated_ezfio_outputs_are_not_inputs(self):
        fixture = self.fixture()
        (fixture.ezfio / "lib").mkdir()
        (fixture.ezfio / "lib" / "libezfio_irp.a").write_text("output")
        (fixture.ezfio / "target").mkdir()
        (fixture.ezfio / "target" / "output.o").write_text("output")
        (fixture.ezfio / "Python").mkdir()
        (fixture.ezfio / "Python" / "ezfio.py").write_text("generated")
        (fixture.ezfio / "config").mkdir()
        (fixture.ezfio / "config" / "copied.ezfio_config").write_text("copy")
        fixture.generate("ninja")
        manifest = fixture.manifest("ninja").read_text()
        edge = next(line for line in manifest.splitlines()
                    if line.startswith("build $QP_ROOT/lib/libezfio_irp.a:"))
        self.assertIn("runtime/fortran/x.f90", edge)
        self.assertIn("external/ezfio/Makefile", edge)
        self.assertNotIn("$QP_ROOT/external/ezfio/lib/", edge)
        self.assertNotIn("target/output.o", edge)
        self.assertNotIn("Python/ezfio.py", edge)
        self.assertNotIn("copied.ezfio_config", edge)


if __name__ == "__main__":
    unittest.main()
