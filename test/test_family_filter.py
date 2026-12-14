#!/usr/bin/env python3
"""Regression test for the default ERV family filter.

The 550-subfamily dictionary includes five names whose RepeatMasker repFamily
is uncertain: LTR103_Mam/LTR103b_Mam (`ERV1?`) and LTR55/LTR87/LTR89
(`ERVL?`). Filtering only the four certain families yields 545 subfamilies /
689,691 loci on hg38; the default must also pass both `?` families, which
restores 550 / 693,078. This test reads the actual default from main.oxoflow
and uses a synthetic rmsk fixture, so it fails if the default loses a family.

Usage: python3 test/test_family_filter.py
"""
import csv
import re
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
SCRIPT = ROOT / "scripts" / "build_locus_from_rmsk.py"
MAIN = ROOT / "main.oxoflow"
FIXTURE = ROOT / "test" / "fixtures" / "reference" / "rmsk_families.txt"
CHROMS = r"^chr([0-9]+|X|Y)$"
FOUR_CERTAIN = "ERV1,ERVK,ERVL,ERVL-MaLR"


def default_families():
    text = MAIN.read_text()
    match = re.search(r'^erv_families\s*=\s*"([^"]+)"', text, re.MULTILINE)
    if not match:
        raise AssertionError("erv_families not found in main.oxoflow")
    return match.group(1)


def build_map(families, tmpdir):
    map_path = Path(tmpdir) / "te_locus_map.tsv"
    subprocess.run(
        [sys.executable, "-I", str(SCRIPT), str(FIXTURE), families,
         "-", str(map_path), "-", CHROMS],
        check=True, capture_output=True, text=True,
    )
    with map_path.open() as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


class FamilyFilterTest(unittest.TestCase):
    def test_default_filter_includes_uncertain_family_subfamilies(self):
        # Arrange
        families = default_families()
        self.assertIn("ERV1?", families)
        self.assertIn("ERVL?", families)

        # Act
        with tempfile.TemporaryDirectory() as tmp:
            rows = build_map(families, tmp)

        # Assert
        self.assertEqual({r["subfamily"] for r in rows},
                         {"LTR103_Mam", "LTR55"})
        self.assertEqual(len(rows), 2)

    def test_four_certain_families_miss_the_uncertain_rows(self):
        # Arrange / Act
        with tempfile.TemporaryDirectory() as tmp:
            rows = build_map(FOUR_CERTAIN, tmp)

        # Assert
        self.assertEqual(rows, [],
                         "the strict four-family filter must miss ERV1?/ERVL?")

    def test_non_erv_and_non_dictionary_families_stay_excluded(self):
        # Arrange / Act
        with tempfile.TemporaryDirectory() as tmp:
            rows = build_map(default_families(), tmp)

        # Assert
        subfamilies = {r["subfamily"] for r in rows}
        self.assertNotIn("AluSx", subfamilies)
        self.assertNotIn("FAMILY24A", subfamilies)


if __name__ == "__main__":
    unittest.main(verbosity=2)
