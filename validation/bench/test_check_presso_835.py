"""Run with python3 validation/bench/test_check_presso_835.py after cargo build --release.
Set MR_FAST_BIN to test another binary. The pinned six-instrument case includes
all four groups of results, so the checks need neither R nor the large campaign.
"""
import math
import os
from pathlib import Path
import subprocess
import tempfile
import unittest

import check_presso_835 as check

ROOT = Path(__file__).resolve().parents[2]
GOLDEN = ROOT / "tests/golden"
BINARY = os.environ.get("MR_FAST_BIN", ROOT / "target/release/mr_fast")


class CheckPresso(unittest.TestCase):
    def setUp(self):
        scratch = tempfile.TemporaryDirectory()
        self.addCleanup(scratch.cleanup)
        self.work = Path(scratch.name)
        self.reference = self.work / check.REFERENCE
        self.reference.parent.mkdir()
        case = GOLDEN / "presso_n006_out1"
        self.reference.write_bytes((case / "expected/full.txt").read_bytes())
        prefix = self.work / check.PREFIX.rstrip(".")
        prefix.parent.mkdir(parents=True)
        subprocess.run([BINARY, "presso", "--exact", "--seed", "11", "--OUTLIERtest",
                        "--DISTORTIONtest", "--dat", case / "dat.tsv", "--out", prefix], check=True)

    def test_all_groups(self):
        self.assertTrue(all(check.compare(self.work, 6).values()))
        with self.assertRaisesRegex(ValueError, "835 values"):
            check.compare(self.work)

    def test_truncated_vector_cannot_mask_last_error(self):
        original = self.reference.read_text().splitlines()
        table = self.work / (check.PREFIX + "presso_outliers.tsv")
        table.write_text(table.read_text().rsplit("\t", 1)[0] + "\t9\n")
        self.assertFalse(all(check.compare(self.work, 6).values()))
        for field in (".rownames", "Pvalue"):
            with self.subTest(field=field):
                self.reference.write_text("".join(
                    (line.rsplit(" ", 1)[0] if "$Outlier Test$" + field + " " in line else line) + "\n"
                    for line in original))
                with self.assertRaisesRegex(ValueError, "got 5 in R"):
                    check.compare(self.work, 6)

    def test_extra_tool_rows(self):
        for name in ("presso.tsv", "presso_global.tsv", "presso_outliers.tsv"):
            with self.subTest(name=name):
                table = self.work / (check.PREFIX + name)
                original = table.read_text()
                table.write_text(original + original.splitlines()[-1] + "\n")
                with self.assertRaisesRegex(ValueError, "in mr_fast"):
                    check.compare(self.work, 6)
                table.write_text(original)

    def test_extra_or_duplicate_reference_values(self):
        original = self.reference.read_text()
        for invalid in (original.replace("Pvalue <0.001", "Pvalue <0.001 1"),
                        original + original.splitlines()[-1] + "\n"):
            self.reference.write_text(invalid)
            with self.assertRaises(ValueError):
                check.compare(self.work, 6)

    def test_global_pvalue(self):
        key = "MR-PRESSO results$Global Test$Pvalue"
        bound, = check.reference(self.reference)[key]
        self.assertTrue(check.same("<0.001", bound))
        self.assertFalse(check.same("0.001", bound))
        numeric, = check.reference(GOLDEN / "presso_n004_out0/expected/full.txt")[key]
        self.assertTrue(check.same("0.582", numeric))
        self.assertFalse(check.same(str(math.nextafter(0.582, 1)), numeric))
        self.assertFalse(check.same("-0", "0x0p+0"))


if __name__ == "__main__":
    unittest.main()
