#!/usr/bin/env python3
"""Regression test for the default ERV family filter.

The 550-subfamily dictionary includes five names whose RepeatMasker repFamily
is uncertain: LTR103_Mam/LTR103b_Mam (`ERV1?`) and LTR55/LTR87/LTR89
(`ERVL?`). Filtering only the four certain families yields 545 subfamilies /
689,691 loci on hg38; the default must also pass both `?` families, which
restores 550 / 693,078. This test reads the actual default `erv_families` and
`chroms` from main.oxoflow and uses a synthetic rmsk fixture, so it fails if
the default loses a family or the primary-only chromosome guard regresses.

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
FOUR_CERTAIN = "ERV1,ERVK,ERVL,ERVL-MaLR"


def config_value(key):
    """Read a quoted string default from main.oxoflow."""
    text = MAIN.read_text()
    match = re.search(rf'^{key}\s*=\s*"([^"]+)"', text, re.MULTILINE)
    if not match:
        raise AssertionError(f"{key} not found in main.oxoflow")
    return match.group(1)


def build_map(families, chroms, tmpdir):
    map_path = Path(tmpdir) / "te_locus_map.tsv"
    subprocess.run(
        [sys.executable, "-I", str(SCRIPT), str(FIXTURE), families,
         "-", str(map_path), "-", chroms],
        check=True, capture_output=True, text=True,
    )
    with map_path.open() as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


class FamilyFilterTest(unittest.TestCase):
    def test_default_filter_includes_uncertain_and_certain_families(self):
        # Arrange
        families = config_value("erv_families")
        self.assertIn("ERV1?", families)
        self.assertIn("ERVL?", families)

        # Act
        with tempfile.TemporaryDirectory() as tmp:
            rows = build_map(families, config_value("chroms"), tmp)

        # Assert
        self.assertEqual({r["subfamily"] for r in rows},
                         {"LTR103_Mam", "LTR55", "MER41A"})
        self.assertEqual(len(rows), 3)

    def test_four_certain_families_miss_the_uncertain_rows(self):
        # Arrange / Act
        with tempfile.TemporaryDirectory() as tmp:
            rows = build_map(FOUR_CERTAIN, config_value("chroms"), tmp)

        # Assert
        self.assertEqual({r["subfamily"] for r in rows}, {"MER41A"},
                         "the strict four-family filter must miss ERV1?/ERVL?")

    def test_non_erv_and_non_dictionary_families_stay_excluded(self):
        # Arrange / Act
        with tempfile.TemporaryDirectory() as tmp:
            rows = build_map(config_value("erv_families"),
                             config_value("chroms"), tmp)

        # Assert
        subfamilies = {r["subfamily"] for r in rows}
        self.assertNotIn("AluSx", subfamilies)
        self.assertNotIn("FAMILY24A", subfamilies)

    def test_default_chroms_excludes_non_primary_contigs(self):
        # Arrange
        families = config_value("erv_families")

        # Act
        with tempfile.TemporaryDirectory() as tmp:
            primary = build_map(families, config_value("chroms"), tmp)
            all_contigs = build_map(families, "^chr", tmp)

        # Assert
        self.assertNotIn("MER41B", {r["subfamily"] for r in primary})
        self.assertIn("MER41B", {r["subfamily"] for r in all_contigs})


if __name__ == "__main__":
    unittest.main(verbosity=2)
