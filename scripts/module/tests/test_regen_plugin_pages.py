import os
from pathlib import Path
import shutil
import subprocess
import tempfile
import unittest


REPO_ROOT = Path(__file__).resolve().parents[3]
SCRIPT = REPO_ROOT / "scripts" / "docs" / "regen_plugin_pages.sh"
PAGES = [
    "basis_correction", "bi_ort_ints", "bi_ortho_mos",
    "cipsi_tc_bi_ortho", "fci_tc_bi", "non_h_ints_mu", "tc_bi_ortho",
    "tc_keywords", "tc_scf",
]


class PluginFixture:
    def __init__(self, initial=True):
        self.tempdir = tempfile.TemporaryDirectory()
        self.root = Path(self.tempdir.name)
        for directory in (
                "scripts/docs", "docs/source/modules",
                "docs/source/programs", "docs/source/programmers_guide",
                "src", "plugins/local"):
            (self.root / directory).mkdir(parents=True, exist_ok=True)
        shutil.copy2(SCRIPT, self.root / "scripts" / "docs" / SCRIPT.name)
        self._write_generator()
        self._write_environment()
        self._write_build_stubs()
        python_dir = self.root / "python"
        python_dir.mkdir()
        (python_dir / "docopt.py").write_text("")
        for name in PAGES + [
                "extra_dep", "original_tc_scf", "alternate_tc_scf",
                "reverse_dependent", "unrelated"]:
            module = self.root / "plugins" / "local" / name
            module.mkdir()
            (module / "dummy.irp.f").write_text("! provider only\n")
            (module / "README.rst").write_text(name + "\n")
        if initial:
            self.link("tc_scf", "../plugins/local/original_tc_scf")
            self.link("reverse_dependent",
                      "../plugins/local/reverse_dependent")
            self.link("unrelated", "../plugins/local/unrelated")
        self.log = self.root / "build.log"
        self.env = os.environ.copy()
        self.env.update({
            "PATH": str(self.root / "stub-bin") + os.pathsep +
                    self.env.get("PATH", ""),
            "COMMAND_LOG": str(self.log),
            "BUILD_COUNT": str(self.root / "build.count"),
            "PYTHONPATH": str(python_dir) + os.pathsep +
                          self.env.get("PYTHONPATH", ""),
        })
        for name in ("QP_BUILD_SYSTEM", "INSTALL_FAIL", "GEN_FAIL",
                     "FAIL_BUILD_AT", "COPY_FAIL"):
            self.env.pop(name, None)

    def link(self, name, target):
        (self.root / "src" / name).symlink_to(target)

    def _write_generator(self):
        pages = repr(PAGES)
        (self.root / "docs" / "source" / "auto_generate.py").write_text(
            "from pathlib import Path\n"
            "import os\n"
            "import sys\n"
            "if os.environ.get('GEN_FAIL') == '1':\n"
            "    sys.exit(23)\n"
            f"for page in {pages}:\n"
            "    Path('modules', page + '.rst').write_text(page + '\\n')\n"
            "Path('programs', 'plugin.rst').write_text('plugin\\n')\n"
        )

    def _write_environment(self):
        pages = " ".join(PAGES)
        (self.root / "quantum_package.rc").write_text(f'''export QP_ROOT="$(cd "$(dirname "${{BASH_SOURCE[0]}}")" && pwd -P)"
export QP_BUILD_SYSTEM="${{QP_BUILD_SYSTEM:-make}}"
qp() {{
    if [[ $1 == plugins && $2 == install ]]; then
        for m in {pages} extra_dep; do
            rm -f "src/$m"
            ln -s "../plugins/local/$m" "src/$m"
        done
        rm -f src/tc_scf
        ln -s ../plugins/local/alternate_tc_scf src/tc_scf
        [[ ${{INSTALL_FAIL:-0}} == 1 ]] && return 1
        return 0
    elif [[ $1 == plugins && $2 == uninstall ]]; then
        rm -f "src/$3" src/reverse_dependent
        return 0
    fi
    return 0
}}
''')

    def _write_build_stubs(self):
        stub = self.root / "stub-bin"
        stub.mkdir()
        body = r'''#!/bin/bash
tool=$(basename "$0")
count=0
[[ -f $BUILD_COUNT ]] && count=$(cat "$BUILD_COUNT")
count=$((count + 1))
printf '%s\n' "$count" > "$BUILD_COUNT"
printf '%s %s\n' "$tool" "$*" >> "$COMMAND_LOG"
[[ ${FAIL_BUILD_AT:-0} == "$count" ]] && exit 42
exit 0
'''
        for name in ("make", "ninja"):
            path = stub / name
            path.write_text(body)
            path.chmod(0o755)
        git = stub / "git"
        git.write_text("#!/bin/bash\nexit 0\n")
        git.chmod(0o755)
        cp = stub / "cp"
        cp.write_text(r'''#!/bin/bash
dest=${@: -1}
if [[ ${COPY_FAIL:-0} == 1 && $dest == docs/source/modules/* ]]; then
    exit 43
fi
exec /bin/cp "$@"
''')
        cp.chmod(0o755)

    def run(self, build_system="make", **env):
        run_env = self.env.copy()
        run_env["QP_BUILD_SYSTEM"] = build_system
        run_env.update({key: str(value) for key, value in env.items()})
        return subprocess.run(
            ["bash", str(self.root / "scripts" / "docs" / SCRIPT.name)],
            cwd=self.root, env=run_env, capture_output=True, text=True,
        )

    def symlinks(self):
        return {
            path.name: os.readlink(path)
            for path in (self.root / "src").iterdir() if path.is_symlink()
        }

    def builds(self):
        if not self.log.exists():
            return []
        return self.log.read_text().splitlines()

    def cleanup(self):
        self.tempdir.cleanup()


class RegenPluginPagesTest(unittest.TestCase):
    def fixture(self, initial=True):
        fixture = PluginFixture(initial=initial)
        self.addCleanup(fixture.cleanup)
        return fixture

    def assert_restored(self, fixture, result):
        self.assertEqual(fixture.symlinks(), fixture.initial_symlinks)
        self.assertNotIn("uninstall", result.stdout + result.stderr)

    def run_and_check(self, build_system, initial=True, **env):
        fixture = self.fixture(initial=initial)
        fixture.initial_symlinks = fixture.symlinks()
        result = fixture.run(build_system, **env)
        self.assert_restored(fixture, result)
        return fixture, result

    def test_success_uses_selected_build_and_restores_exact_delta(self):
        for build_system in ("make", "ninja"):
            for initial in (False, True):
                with self.subTest(build_system=build_system, initial=initial):
                    fixture, result = self.run_and_check(
                        build_system, initial=initial)
                    self.assertEqual(result.returncode, 0,
                                     result.stdout + result.stderr)
                    self.assertEqual(fixture.builds(), [
                        build_system + " -j 8", build_system + " -j 8"])

    def test_failures_restore_state_and_keep_status(self):
        cases = [
            ({"INSTALL_FAIL": 1}, 1),
            ({"FAIL_BUILD_AT": 1}, 42),
            ({"GEN_FAIL": 1}, 23),
            ({"COPY_FAIL": 1}, 43),
            ({"FAIL_BUILD_AT": 2}, 42),
        ]
        for build_system in ("make", "ninja"):
            for env, expected_status in cases:
                with self.subTest(build_system=build_system, env=env):
                    fixture, result = self.run_and_check(
                        build_system, **env)
                    self.assertNotEqual(result.returncode, 0,
                                        result.stdout + result.stderr)
                    if env.get("INSTALL_FAIL") != 1:
                        self.assertEqual(result.returncode, expected_status,
                                         result.stdout + result.stderr)


if __name__ == "__main__":
    unittest.main()
