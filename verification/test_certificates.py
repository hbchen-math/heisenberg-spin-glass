"""Negative controls for selected checkers. Only temporary copies are altered."""
from pathlib import Path
import json
import shutil
import subprocess
import sys
import tempfile
import unittest

from verify_all import ROOT, compare


class CertificateTests(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.home = Path(tmp.name)
        for key in ("A150.json", "P118.tsv", "verify_A150.py", "verify_P118.py"):
            shutil.copyfile(ROOT / "checks" / "independent" / key, self.home / key)

    def run_copy(self, name, message=None):
        run = subprocess.run([sys.executable, "-IB", "verify_"+name+".py"],
                             cwd=self.home, capture_output=True, text=True)
        if message is None:
            self.assertEqual(run.returncode, 0, run.stderr)
        else:
            self.assertNotEqual(run.returncode, 0)
            self.assertIn(message, run.stderr)

    def test_supplied(self):
        for name in ("A150", "P118"):
            self.run_copy(name)

    def test_coefficient(self):
        p = self.home / "A150.json"
        data = json.loads(p.read_text())
        data["terms"][0][-1] += 1
        p.write_text(json.dumps(data))
        self.run_copy("A150", "grid identity failed")

    def test_missing_box(self):
        p = self.home / "A150.json"
        data = json.loads(p.read_text())
        # Keep count and maximum depth unchanged but cover one leaf only halfway.
        words = data["leaves"][0]
        i = min(range(len(words)), key=lambda j: len(words[j]))
        words[i] += "0"
        p.write_text(json.dumps(data))
        self.run_copy("A150", "gap at")

    def test_margin(self):
        p = self.home / "P118.tsv"
        p.write_text(p.read_text().replace(".999892", ".999891"))
        self.run_copy("P118", "AssertionError")

    def test_integer_bounds(self):
        for name, out in [("verify_rk.py", b"9" * 40), ("verify_rk2.cpp", b"999999999999 999999999")]:
            with self.assertRaises(ArithmeticError):
                compare({"id": name}, out)


if __name__ == "__main__":
    unittest.main()
