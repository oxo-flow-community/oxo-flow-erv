#!/usr/bin/env python3
"""Focused test for the aggregation scripts' output schema.

The upstream refresh renamed the aggregation column from `group` to `cohort`
(matching SunPast/ERV-pipeline).  The engine wildcard stays `{group}`, so this
test pins the boundary: directories use the sample-group name, tables use
`cohort`, and a stale `group` table is rejected rather than silently merged.

Usage: python3 test/test_aggregate.py
"""
import csv
import gzip
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
AGGREGATE = ROOT / "scripts" / "aggregate_expression.py"
MERGE = ROOT / "scripts" / "merge_expression.py"

COHORT = "cohort_a"
SAMPLE = "sample_01"
L1 = "L1__chr1_100_200_+"
L2 = "L2-int__chr1_300_400_-"


def write_tree(root, cohort=COHORT, sample=SAMPLE):
    """Create the minimal four-tool tree aggregate_expression.py reads."""
    root = Path(root)
    (root / "annotation").mkdir(parents=True, exist_ok=True)
    (root / "annotation" / "te_locus_map.tsv").write_text(
        "locus_id\tsubfamily\tfamily\trep_class\tregion_type\tchr\tstart\tend\tstrand\tmilli_div\n"
        f"{L1}\tL1\tERV1\tLTR\tltr\tchr1\t100\t200\t+\t50\n"
        f"{L2}\tL2-int\tERVK\tLTR\tinternal\tchr1\t300\t400\t-\t80\n"
    )
    (root / "annotation" / "ervmap_annotation.tsv").write_text(
        "ervmap_id\tsubfamily\nprov1\tL1\n"
    )

    tel = root / "telescope" / cohort / sample
    tel.mkdir(parents=True)
    (tel / f"{sample}.report.tsv").write_text(
        "## RunInfo\n"
        "transcript\tlocus\tcount\n"
        f"{L1}\t{L1}\t10\n"
    )

    tt = root / "tetranscripts" / cohort / sample
    tt.mkdir(parents=True)
    (tt / f"{sample}.cntTable").write_text(
        "Geneid\tSample\n"
        f'"{L2}:ERVK:LTR"\t4\n'
    )

    sq = root / "squire" / cohort / sample
    sq.mkdir(parents=True)
    fields = [""] * 16
    fields[3] = f"chr1|100|200|L1:ERV1:LTR|50|+"
    fields[15] = "6"
    (sq / f"{sample}_TEcounts.txt").write_text(
        "TE_ID\t" + "\t".join(str(i) for i in range(15)) + "\n"
        + "\t".join(fields) + "\n"
    )
    (sq / f"{sample}_subFcounts.txt").write_text(
        "chrom\tstart\tTE\tstrand\tlength\tcpms\ttot_counts\n"
        "chr1\t100\tL1:ERV1:LTR\t+\t100\t1.0\t6\n"
    )

    ev = root / "ervmap" / cohort / sample
    ev.mkdir(parents=True)
    (ev / f"{sample}.locus.tsv").write_text(
        "locus_id\tchr\tstart\tend\tstrand\tsubfamily\tfamily\tcount\n"
        "ERVmap_prov1\tchr1\t100\t200\t+\tL1\tERV1\t5\n"
    )


def read_tsv(path):
    with gzip.open(path, "rt") if str(path).endswith(".gz") else open(path) as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def merge_cmd(outdir, entries, active_samples=None, expected_tools="",
              inputs=None):
    per = Path(outdir) / "aggregate" / "per_sample"
    cmd = [sys.executable, str(MERGE), str(per), str(outdir), "2"]
    if expected_tools:
        cmd.append(expected_tools)
    cmd += ["--manifest", ",".join(f"{g}/{s}" for g, s in entries)]
    if active_samples is not None:
        cmd += ["--active-samples", ",".join(active_samples)]
    selected = ([str(per / g / f"{s}.long.tsv.gz") for g, s in entries]
                if inputs is None else inputs)
    if selected:
        cmd += ["--input"] + selected
    return cmd


def write_stale_long(path, group, sample, feature="STALE_SF"):
    path.parent.mkdir(parents=True, exist_ok=True)
    with gzip.open(path, "wt") as fh:
        fh.write("tool\tcohort\tsample\tlevel\tfeature\tregion_type\tcount\tmilli_div\n")
        fh.write(f"telescope\t{group}\t{sample}\tsubfamily\t{feature}\tltr\t999\t\n")


class AggregateSchemaTest(unittest.TestCase):
    def test_tables_use_the_upstream_cohort_column(self):
        # Arrange
        with tempfile.TemporaryDirectory() as tmp:
            outdir = Path(tmp) / "results"
            write_tree(outdir)
            subprocess.run(
                [sys.executable, str(AGGREGATE), str(outdir), COHORT, SAMPLE,
                 str(outdir / "annotation" / "te_locus_map.tsv"),
                 str(outdir / "annotation" / "ervmap_annotation.tsv")],
                check=True, capture_output=True,
            )

            # Act
            long_path = outdir / "aggregate" / "per_sample" / COHORT / f"{SAMPLE}.long.tsv.gz"
            with gzip.open(long_path, "rt") as fh:
                header = fh.readline().rstrip("\n")
            subprocess.run(
                merge_cmd(outdir, [(COHORT, SAMPLE)], active_samples=[SAMPLE]),
                check=True, capture_output=True,
            )

            # Assert
            self.assertEqual(header, "tool\tcohort\tsample\tlevel\tfeature\tregion_type\tcount\tmilli_div")
            rows = read_tsv(outdir / "aggregate" / "erv_expression_long.tsv.gz")
            self.assertTrue(rows)
            self.assertEqual({r["cohort"] for r in rows}, {COHORT})

            qc = read_tsv(outdir / "aggregate" / "qc_per_sample.tsv")
            self.assertEqual(set(qc[0]), {"tool", "cohort", "sample",
                                          "total_counts", "n_positive_loci", "flag"})
            self.assertEqual(len(qc), 4)

            evid = read_tsv(outdir / "aggregate" / "erv_subfamily_evidence.tsv.gz")
            by_sf = {r["subfamily"]: r for r in evid}
            self.assertEqual(by_sf["L1"]["n_tools_support"], "2")
            self.assertEqual(by_sf["L1"]["ervmap_support"], "1")
            self.assertEqual(by_sf["L2-int"]["n_tools_support"], "1")
            self.assertEqual(by_sf["L2-int"]["ervmap_support"], "0")

    def test_same_sample_name_in_two_cohorts_stays_separate(self):
        # Arrange
        with tempfile.TemporaryDirectory() as tmp:
            outdir = Path(tmp) / "results"
            write_tree(outdir, "cohort_a", SAMPLE)
            write_tree(outdir, "cohort_b", SAMPLE)
            for cohort in ("cohort_a", "cohort_b"):
                subprocess.run(
                    [sys.executable, str(AGGREGATE), str(outdir), cohort, SAMPLE,
                     str(outdir / "annotation" / "te_locus_map.tsv"),
                     str(outdir / "annotation" / "ervmap_annotation.tsv")],
                    check=True, capture_output=True,
                )

            # Act
            subprocess.run(
                merge_cmd(outdir, [("cohort_a", SAMPLE), ("cohort_b", SAMPLE)],
                          active_samples=[SAMPLE]),
                check=True, capture_output=True,
            )

            # Assert
            qc = read_tsv(outdir / "aggregate" / "qc_per_sample.tsv")
            self.assertEqual(len(qc), 8)
            self.assertEqual({(r["cohort"], r["sample"]) for r in qc},
                             {("cohort_a", SAMPLE), ("cohort_b", SAMPLE)})
            rows = read_tsv(outdir / "aggregate" / "erv_expression_long.tsv.gz")
            self.assertEqual({r["cohort"] for r in rows},
                             {"cohort_a", "cohort_b"})

    def test_merge_rejects_a_stale_group_header(self):
        # Arrange
        with tempfile.TemporaryDirectory() as tmp:
            per_dir = Path(tmp) / "per_sample" / COHORT
            per_dir.mkdir(parents=True)
            with gzip.open(per_dir / f"{SAMPLE}.long.tsv.gz", "wt") as fh:
                fh.write("tool\tgroup\tsample\tlevel\tfeature\tregion_type\tcount\tmilli_div\n")

            # Act / Assert
            with self.assertRaises(subprocess.CalledProcessError):
                subprocess.run(
                    [sys.executable, str(MERGE), str(Path(tmp) / "per_sample"),
                     str(Path(tmp) / "results"), "2",
                     "--manifest", f"{COHORT}/{SAMPLE}",
                     "--active-samples", SAMPLE,
                     "--input", str(per_dir / f"{SAMPLE}.long.tsv.gz")],
                    check=True, capture_output=True,
                )


    def test_removed_sample_and_group_rerun_excludes_and_cleans_stale(self):
        with tempfile.TemporaryDirectory() as tmp:
            outdir = Path(tmp) / "results"
            entries = [("cohort_a", "sample_01"), ("cohort_b", "sample_02")]
            for group, sample in entries:
                write_tree(outdir, group, sample)
                subprocess.run(
                    [sys.executable, str(AGGREGATE), str(outdir), group, sample,
                     str(outdir / "annotation" / "te_locus_map.tsv"),
                     str(outdir / "annotation" / "ervmap_annotation.tsv")],
                    check=True, capture_output=True,
                )
            per = outdir / "aggregate" / "per_sample"
            stale_sample = per / "cohort_b" / "sample_old.long.tsv.gz"
            stale_group = per / "cohort_removed" / "sample_01.long.tsv.gz"
            write_stale_long(stale_sample, "cohort_b", "sample_old")
            write_stale_long(stale_group, "cohort_removed", "sample_01")

            proc = subprocess.run(
                merge_cmd(outdir, entries, active_samples=["sample_01"],
                          expected_tools="telescope,tetranscripts,squire,ervmap",
                          inputs=[]),
                capture_output=True, text=True,
            )
            self.assertEqual(proc.returncode, 0, proc.stderr)

            rows = read_tsv(outdir / "aggregate" / "erv_expression_long.tsv.gz")
            self.assertEqual({(r["cohort"], r["sample"]) for r in rows},
                             {("cohort_a", "sample_01")})
            self.assertNotIn("STALE_SF", {r["feature"] for r in rows})
            qc = read_tsv(outdir / "aggregate" / "qc_per_sample.tsv")
            self.assertEqual({(r["cohort"], r["sample"]) for r in qc},
                             {("cohort_a", "sample_01")})
            self.assertEqual(len(qc), 4)
            evid = read_tsv(outdir / "aggregate" / "erv_subfamily_evidence.tsv.gz")
            self.assertNotIn("STALE_SF", {r["subfamily"] for r in evid})
            self.assertEqual({r["cohort"] for r in evid}, {"cohort_a"})
            self.assertTrue((per / "cohort_a" / "sample_01.long.tsv.gz").is_file())
            self.assertFalse(stale_sample.exists(), "stale sample table was not removed")
            self.assertFalse(stale_group.exists(), "stale cohort table was not removed")
            self.assertFalse((per / "cohort_removed").exists())
            self.assertFalse((per / "cohort_b").exists(), "empty stale cohort dir survived")

            # A manifest that disagrees with the active engine sample list must
            # fail closed, and must not delete anything before validating.
            write_stale_long(stale_group, "cohort_removed", "sample_01")
            proc = subprocess.run(
                merge_cmd(outdir, [("cohort_a", "sample_01")],
                          active_samples=["sample_01", "sample_02"]),
                capture_output=True, text=True,
            )
            self.assertNotEqual(proc.returncode, 0)
            self.assertIn("do not match active samples", proc.stderr)
            self.assertTrue(stale_group.exists())

            # A removed sample still listed in the manifest fails closed.
            proc = subprocess.run(
                merge_cmd(outdir, [("cohort_a", "sample_01"), ("cohort_b", "sample_02")],
                          active_samples=["sample_01", "sample_02"]),
                capture_output=True, text=True,
            )
            self.assertNotEqual(proc.returncode, 0)
            self.assertIn("missing per-sample long table", proc.stderr)

            # The engine-expanded --input list must equal the manifest exactly.
            bad = merge_cmd(outdir, [("cohort_a", "sample_01")],
                            active_samples=["sample_01"])
            bad[bad.index("--input") + 1] = str(stale_group)
            proc = subprocess.run(bad, capture_output=True, text=True)
            self.assertNotEqual(proc.returncode, 0)
            self.assertIn("do not match the manifest", proc.stderr)


if __name__ == "__main__":
    unittest.main(verbosity=2)
