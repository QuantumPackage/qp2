import importlib.util
import json
import pathlib
import tempfile
import unittest

_ROOT = pathlib.Path(__file__).resolve().parents[2]
_SPEC = importlib.util.spec_from_file_location(
    "qp_json", _ROOT / "scripts" / "utility" / "qp_json.py"
)
qp_json = importlib.util.module_from_spec(_SPEC)
_SPEC.loader.exec_module(qp_json)


class QpJsonTest(unittest.TestCase):
    def setUp(self):
        self.temp = tempfile.TemporaryDirectory()
        self.root = pathlib.Path(self.temp.name)
        (self.root / "json").mkdir()

    def tearDown(self):
        self.temp.cleanup()

    def write(self, name, value):
        path = self.root / "json" / name
        if isinstance(value, str):
            path.write_text(value)
        else:
            path.write_text(json.dumps(value))

    def test_load_all_skips_foreign_malformed_and_non_object_roots(self):
        self.write("00001.json", {"schema": "qp3/1", "run": {"kind": "old"}})
        self.write("00002.json", {"schema": "other"})
        self.write("00003.json", "{truncated")
        self.write("00004.json", [])
        self.write("00005.json", 4)
        self.write("00006.json", {"schema": "qp3/1", "run": {"kind": "new"}})
        self.assertEqual(
            list(qp_json.load_all(str(self.root))),
            ["00001.json", "00006.json"],
        )
        self.assertEqual(
            qp_json.load_last(str(self.root))["run"]["kind"], "new"
        )

    def test_load_last_skips_newer_invalid_documents(self):
        self.write("00001.json", {"schema": "qp3/1", "run": {"kind": "valid"}})
        self.write("00002.json", "{truncated")
        self.write("00003.json", {"schema": "foreign"})
        self.assertEqual(
            qp_json.load_last(str(self.root))["run"]["kind"], "valid"
        )

    def test_check_requires_a_complete_qp3_document(self):
        self.write("good.json", {"schema": "qp3/1"})
        self.write("bad.json", "{truncated")
        self.write("array.json", [])
        self.assertTrue(qp_json.check(str(self.root / "json" / "good.json")))
        self.assertFalse(qp_json.check(str(self.root / "json" / "bad.json")))
        self.assertFalse(qp_json.check(str(self.root / "json" / "array.json")))

    def test_no_valid_document_has_a_clear_error(self):
        self.write("00001.json", [])
        self.write("00002.json", "{truncated")
        self.assertEqual(qp_json.load_all(str(self.root)), {})
        with self.assertRaises(FileNotFoundError):
            qp_json.load_last(str(self.root))


if __name__ == "__main__":
    unittest.main()
