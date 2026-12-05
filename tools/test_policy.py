import tempfile
import unittest
from pathlib import Path

from check_policy import check_grid, check_subject


class PolicyTests(unittest.TestCase):
    def test_scoped_and_unscoped_subjects(self):
        for example in ("feat: read FASTA", "fix(fastq): detect truncated input"):
            self.assertTrue(check_subject(example))
        for example in ("fix(fastq): ", "updated reader", "custom: change"):
            self.assertFalse(check_subject(example))

    def test_report_identifies_missing_measurements(self):
        with tempfile.TemporaryDirectory() as tmp:
            report = Path(tmp) / "data.csv"
            report.write_text("size_bytes,ns\n0,4\n40,8\n")
            with self.assertRaisesRegex(ValueError, "missing sizes \\[20\\]"):
                check_grid(report, 0, 40, 20)
            check_grid(report, 0, 40, 40)
