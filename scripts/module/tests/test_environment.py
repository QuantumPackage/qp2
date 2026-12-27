import os
from pathlib import Path
import shutil
import subprocess
import tempfile
import unittest


REPO_ROOT = Path(__file__).resolve().parents[3]


class EnvironmentTest(unittest.TestCase):
    def test_pkg_config_prepend_is_idempotent_and_preserves_other_entries(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            (root / "etc").mkdir()
            shutil.copy2(REPO_ROOT / "quantum_package.rc",
                         root / "quantum_package.rc")
            shutil.copy2(REPO_ROOT / "etc" / "paths.rc",
                         root / "etc" / "paths.rc")
            (root / "etc" / "ezfio.rc").write_text(
                "export QP_EZFIO=${QP_ROOT}/external/ezfio\n")
            (root / "etc" / "irpf90.rc").write_text(
                "export IRPF90_PATH=${QP_ROOT}/external/irpf90\n")
            script = r'''
cd "$1"
source quantum_package.rc >/dev/null 2>&1
first=$(tr ":" "\n" <<< "$PKG_CONFIG_PATH" | grep -Fxc "$QP_ROOT/lib/pkgconfig")
source quantum_package.rc >/dev/null 2>&1
second=$(tr ":" "\n" <<< "$PKG_CONFIG_PATH" | grep -Fxc "$QP_ROOT/lib/pkgconfig")
printf 'first=%s\nsecond=%s\npath=%s\n' \
  "$first" "$second" "$PKG_CONFIG_PATH"
'''
            env = {
                "PATH": os.environ["PATH"],
                "HOME": os.environ.get("HOME", ""),
                "PKG_CONFIG_PATH": "/unrelated/pkgconfig",
            }
            proc = subprocess.run(
                ["bash", "--noprofile", "--norc", "-c", script, "_", str(root)],
                env=env, capture_output=True, text=True)
            self.assertEqual(proc.returncode, 0, proc.stdout + proc.stderr)
            values = dict(line.split("=", 1)
                          for line in proc.stdout.splitlines())
            self.assertEqual(values["first"], "1")
            self.assertEqual(values["second"], "1")
            self.assertEqual(values["path"].split(":"), [
                str(root.resolve() / "lib" / "pkgconfig"),
                "/unrelated/pkgconfig"])


if __name__ == "__main__":
    unittest.main()
