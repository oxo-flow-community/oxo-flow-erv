#!/usr/bin/env python3
"""Executed branch tests for the Python boundary scripts.

Covers the broader RepeatMasker region-type fixture, SQuIRE clean-folder build
validation, ERVmap annotation/normalisation edge cases, aggregation tool and
missing-file branches, and merge_expression guards/QC flags/min_count.

Usage: python3 test/test_scripts_behavior.py
"""
import csv
import gzip
import io
import os
import shutil
import subprocess
import sys
import tarfile
import tempfile
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
SCRIPTS = ROOT / "scripts"
REF = ROOT / "test" / "fixtures" / "reference"

sys.path.insert(0, str(SCRIPTS))
from region_type import classify_region  # noqa: E402


def run_script(name, *args, isolated=True):
    cmd = [sys.executable]
    if isolated:
        cmd.append("-I")
    cmd += [str(SCRIPTS / name), *map(str, args)]
    return subprocess.run(cmd, capture_output=True, text=True)


def read_tsv(path):
    opener = gzip.open if str(path).endswith(".gz") else open
    with opener(path, "rt") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


class RegionAndCleanTest(unittest.TestCase):
    def test_region_classifier_broad_repeatmasker_conventions(self):
        internal = [
            "MER41-int", "HERV-Fc1-int", "ERV24_Prim-int", "ERV3-16A3_I-int",
            "LTR57-int", "MLT1A-int", "HERVK9-int", "RLTR45-int", "IAP-d-int",
            "hakoERV-int", "ERVB4_2-I_MM", "IAPEY4_I", "PREM2_ZM_I",
            "MER41_int", "MER41-INT", "MMETn-int",
        ]
        ltr = [
            "MLT1A", "LTR12C", "HERV1_LTRa", "MER41A", "ERV3-16A3_LTR",
            "LTR103_Mam", "LTR55", "RLTR10", "", None,
        ]
        for name in internal:
            self.assertEqual(classify_region(name), "internal", name)
        for name in ltr:
            self.assertEqual(classify_region(name), "ltr", name)

    def test_build_locus_broad_fixture_region_labels_and_filters(self):
        with tempfile.TemporaryDirectory() as tmp:
            out = Path(tmp)
            proc = run_script(
                "build_locus_from_rmsk.py", REF / "rmsk_regions.txt",
                "ERV1,ERVK,ERVL,ERVL-MaLR,ERV1?,ERVL?",
                out / "locus.gtf", out / "map.tsv", out / "exon.gtf",
                "^chr([0-9]+|X|Y)$")
            self.assertEqual(proc.returncode, 0, proc.stderr)
            rows = read_tsv(out / "map.tsv")
            self.assertEqual(len(rows), 22)
            internal = {r["subfamily"] for r in rows if r["region_type"] == "internal"}
            self.assertEqual(internal, {
                "MER41-int", "HERV-Fc1-int", "ERV24_Prim-int", "ERV3-16A3_I-int",
                "LTR57-int", "MLT1A-int", "HERVK9-int", "RLTR45-int",
                "IAP-d-int", "hakoERV-int", "ERVB4_2-I_MM", "IAPEY4_I",
                "PREM2_ZM_I", "MER41_int", "MER41-INT",
            })
            self.assertEqual(len(internal), 15)
            self.assertEqual(sum(r["region_type"] == "ltr" for r in rows), 7)
            names = {r["subfamily"] for r in rows}
            self.assertNotIn("AluSx", names)
            self.assertNotIn("MER41B", names)      # non-primary contig
            self.assertEqual(sum(r["subfamily"] == "MER41-int" for r in rows), 1)
            gtf_lines = (out / "locus.gtf").read_text().splitlines()
            exon_lines = (out / "exon.gtf").read_text().splitlines()
            self.assertEqual(len(gtf_lines), 22)
            self.assertEqual(len(exon_lines), 22)
            self.assertIn('region_type "internal"', "\n".join(gtf_lines))
            self.assertTrue(all("\texon\t" in line for line in exon_lines))

            # unfiltered family list keeps AluSx, still drops non-primary contig
            full = run_script("build_locus_from_rmsk.py", REF / "rmsk_regions.txt",
                              "-", "-", out / "full.tsv", "-",
                              "^chr([0-9]+|X|Y)$")
            self.assertEqual(full.returncode, 0, full.stderr)
            self.assertEqual(len(read_tsv(out / "full.tsv")), 23)
            # wider chromosome regex admits the random contig as well
            wide = run_script("build_locus_from_rmsk.py", REF / "rmsk_regions.txt",
                              "-", "-", out / "wide.tsv", "-", "^chr")
            self.assertEqual(wide.returncode, 0, wide.stderr)
            self.assertEqual(len(read_tsv(out / "wide.tsv")), 24)

    def test_build_locus_uses_fasta_contig_order_not_lexicographic(self):
        with tempfile.TemporaryDirectory() as tmp:
            out = Path(tmp)
            rows = []
            for chrom, start, rep in (("chr10", 500, "LTR12C"),
                                      ("chr1", 900, "MER41A"),
                                      ("chr2", 100, "MLT1A0")):
                rows.append("\t".join(map(str, [
                    0, 2000, 10, 0, 0, chrom, start, start + 100, 0, "+",
                    rep, "LTR", "ERV1", 0, 100, 0, 1])))
            rmsk = out / "rmsk.txt"
            rmsk.write_text("\n".join(rows) + "\n")
            fai = out / "genome.fa.fai"
            fai.write_text("chr2\t1000\t0\t1000\t1001\n"
                           "chr10\t1000\t0\t1000\t1001\n"
                           "chr1\t1000\t0\t1000\t1001\n")
            proc = run_script(
                "build_locus_from_rmsk.py", rmsk, "-", out / "locus.gtf",
                out / "map.tsv", out / "exon.gtf", "^chr", fai)
            self.assertEqual(proc.returncode, 0, proc.stderr)
            map_rows = read_tsv(out / "map.tsv")
            self.assertEqual([r["chr"] for r in map_rows],
                             ["chr2", "chr10", "chr1"])
            self.assertEqual([line.split("\t")[0] for line in
                              (out / "locus.gtf").read_text().splitlines()],
                             ["chr2", "chr10", "chr1"])
            self.assertEqual([line.split("\t")[0] for line in
                              (out / "exon.gtf").read_text().splitlines()],
                             ["chr2", "chr10", "chr1"])

            # A contig absent from the FASTA index fails closed.
            bad_rmsk = out / "bad_rmsk.txt"
            bad_rmsk.write_text("\n".join(rows + ["\t".join(map(str, [
                0, 2000, 10, 0, 0, "chr9", 10, 20, 0, "+", "LTR12C",
                "LTR", "ERV1", 0, 10, 0, 2]))]) + "\n")
            proc = run_script(
                "build_locus_from_rmsk.py", bad_rmsk, "-", "-",
                out / "bad-map.tsv", "-", "^chr", fai)
            self.assertNotEqual(proc.returncode, 0)
            self.assertIn("absent from FASTA index", proc.stderr)
            self.assertIn("chr9", proc.stderr)

    def test_make_squire_clean_build_supported_and_rejected(self):
        with tempfile.TemporaryDirectory() as tmp:
            out = Path(tmp)
            tsv = out / "map.tsv"
            tsv.write_text(
                "locus_id\tsubfamily\tfamily\trep_class\tregion_type\tchr\tstart\tend\tstrand\tmilli_div\n"
                "MER41A__chr1_10_310_+\tMER41A\tERV1\tLTR\tltr\tchr1\t10\t310\t+\t35\n"
                "MER41A__chr1_410_710_+\tMER41A\tERV1\tLTR\tltr\tchr1\t410\t710\t+\t40\n"
                "MER41-int__chr1_310_410_+\tMER41-int\tERV1\tLTR\tinternal\tchr1\t310\t410\t+\t52\n"
                "LTR12C__chr2_10_110_+\tLTR12C\tERVK\tLTR\tltr\tchr2\t10\t110\t+\t\n"
            )
            for build in ("hg38", None):
                dest = out / f"clean_{build or 'default'}"
                args = [tsv, dest] + ([build] if build else [])
                proc = run_script("make_squire_clean.py", *args)
                self.assertEqual(proc.returncode, 0, proc.stderr)
                self.assertTrue((dest / "hg38_all.bed").is_file())
                self.assertTrue((dest / "hg38_all_copies.txt").is_file())
                bed_lines = (dest / "hg38_all.bed").read_text().splitlines()
                self.assertEqual(len(bed_lines), 4)
                # empty milli_div falls back to 0 in bed and copies
                ltr_line = next(l for l in bed_lines if l.startswith("chr2\t"))
                self.assertEqual(ltr_line.split("\t")[4], "0")
                copies = {r[0]: r[1:] for r in (
                    line.split("\t") for line in
                    (dest / "hg38_all_copies.txt").read_text().splitlines()[1:])}
                self.assertEqual(copies["MER41A:ERV1:LTR"], ["2", "600", "300.00"])
                self.assertEqual(copies["MER41-int:ERV1:LTR"], ["1", "100", "100.00"])
                self.assertEqual(copies["LTR12C:ERVK:LTR"], ["1", "100", "100.00"])
            for bad in ("hg19", "mm10", "../hg38"):
                dest = out / "bad"
                proc = run_script("make_squire_clean.py", tsv, dest, bad)
                self.assertNotEqual(proc.returncode, 0, bad)
                self.assertIn("unsupported SQuIRE build", proc.stderr)
                self.assertFalse(dest.exists())


class ErvmapScriptTest(unittest.TestCase):
    def test_check_bed_contigs_ignores_headers_and_reports_missing(self):
        with tempfile.TemporaryDirectory() as tmp:
            out = Path(tmp)
            fai = out / "genome.fai"
            fai.write_text("chr1\t12000\t0\t12000\t12001\n"
                           "chr2\t8000\t0\t8000\t8001\n")
            bed = out / "ok.bed"
            bed.write_text("# comment\n"
                           "track name=ERVmap\n"
                           "browser position chr1:1-10\n"
                           "\n"
                           "chr1\t10\t20\tp1\t500\t+\n"
                           "chr2\t30\t40\tp2\t500\t-\n")
            proc = run_script("check_bed_contigs.py", bed, fai)
            self.assertEqual(proc.returncode, 0, proc.stderr)
            self.assertIn("bed_rows=2 contigs=2 all_in_index=yes", proc.stderr)
            bad = out / "bad.bed"
            bad.write_text("chr9\t1\t10\tp9\t500\t+\n")
            proc = run_script("check_bed_contigs.py", bad, fai)
            self.assertNotEqual(proc.returncode, 0)
            self.assertIn("BED contigs not in", proc.stderr)
            self.assertIn("chr9", proc.stderr)

    def test_annotate_and_normalize_ervmap_edge_cases(self):
        with tempfile.TemporaryDirectory() as tmp:
            out = Path(tmp)
            (out / "map.tsv").write_text(
                "locus_id\tsubfamily\tfamily\trep_class\tregion_type\tchr\tstart\tend\tstrand\tmilli_div\n"
                "MER41A__chr1_1500_1800_+\tMER41A\tERV1\tLTR\tltr\tchr1\t1500\t1800\t+\t35\n"
                "MER41-int__chr1_1800_4200_+\tMER41-int\tERV1\tLTR\tinternal\tchr1\t1800\t4200\t+\t52\n"
                "MLT1A0__chr2_4000_4300_+\tMLT1A0\tERVL-MaLR\tLTR\tltr\tchr2\t4000\t4300\t+\t44\n"
                "MLT1A1__chr2_4300_4600_-\tMLT1A1\tERVL-MaLR\tLTR\tltr\tchr2\t4300\t4600\t-\t39\n"
            )
            (out / "bed.bed").write_text(
                "chr1\t100\t200\tp0\t500\t+\n"
                "chr1\t1450\t4550\tp1\t500\t+\n"
                "chr2\t4000\t4600\tp2\t500\t+\n"
                "chr9\t1\t100\tp3\t500\t+\n"
                "malformed\tline\n"
            )
            proc = run_script("annotate_ervmap.py", out / "bed.bed",
                              out / "map.tsv", out / "annot.tsv")
            self.assertEqual(proc.returncode, 0, proc.stderr)
            annot = read_tsv(out / "annot.tsv")
            self.assertEqual(len(annot), 4)
            by_id = {r["ervmap_id"]: r for r in annot}
            self.assertEqual(by_id["p0"]["subfamily"], ".")
            self.assertEqual(by_id["p0"]["overlap_bp"], "0")
            self.assertEqual(by_id["p0"]["n_candidates"], "0")
            self.assertEqual(by_id["p1"]["subfamily"], "MER41-int")
            self.assertEqual(by_id["p1"]["region_type"], "internal")
            self.assertEqual(by_id["p1"]["overlap_bp"], "2400")
            self.assertEqual(by_id["p1"]["n_candidates"], "2")
            # equal 300 bp overlap tie broken deterministically by subfamily
            self.assertEqual(by_id["p2"]["subfamily"], "MLT1A1")
            self.assertEqual(by_id["p2"]["overlap_bp"], "300")
            self.assertEqual(by_id["p2"]["n_candidates"], "2")
            self.assertEqual(by_id["p3"]["subfamily"], ".")

            (out / "raw.txt").write_text(
                "chr1\t1450\t4550\tp0\t500\t+\t0\n"
                "chr1\t100\t200\tp1\t500\t-\t5\n"
                "chr9\t1\t100\tp9\t500\t+\t9\n"
                "broken\trow\n"
            )
            proc = run_script("normalize_ervmap.py", out / "raw.txt",
                              out / "annot.tsv", out / "locus.tsv")
            self.assertEqual(proc.returncode, 0, proc.stderr)
            locus = read_tsv(out / "locus.tsv")
            self.assertEqual(len(locus), 3)
            by_l = {r["locus_id"]: r for r in locus}
            self.assertEqual(by_l["ERVmap_p0"]["subfamily"], ".")
            self.assertEqual(by_l["ERVmap_p0"]["family"], ".")
            self.assertEqual(by_l["ERVmap_p0"]["strand"], "+")
            self.assertEqual(by_l["ERVmap_p0"]["count"], "0")
            self.assertEqual(by_l["ERVmap_p1"]["subfamily"], "MER41-int")
            self.assertEqual(by_l["ERVmap_p1"]["family"], "ERV1")
            self.assertEqual(by_l["ERVmap_p1"]["count"], "5")
            # annotation strand overrides the raw BED strand
            self.assertEqual(by_l["ERVmap_p1"]["strand"], "+")
            self.assertEqual(by_l["ERVmap_p9"]["subfamily"], ".")
            self.assertEqual(by_l["ERVmap_p9"]["family"], ".")
            self.assertEqual(by_l["ERVmap_p9"]["strand"], "+")
            self.assertEqual(by_l["ERVmap_p9"]["count"], "9")


class AggregateAndMergeTest(unittest.TestCase):
    def _annotation(self, root):
        (root / "annotation").mkdir(parents=True, exist_ok=True)
        (root / "annotation" / "te_locus_map.tsv").write_text(
            "locus_id\tsubfamily\tfamily\trep_class\tregion_type\tchr\tstart\tend\tstrand\tmilli_div\n"
            "IAPEY4_I__chr1_1_2_+\tIAPEY4_I\tERVK\tLTR\tinternal\tchr1\t1\t2\t+\t50\n"
            "MLT1A__chr2_1_2_+\tMLT1A\tERVL-MaLR\tLTR\tltr\tchr2\t1\t2\t+\t30\n"
            "MER41-int__chr3_1_2_+\tMER41-int\tERV1\tLTR\tinternal\tchr3\t1\t2\t+\t20\n"
        )
        (root / "annotation" / "ervmap_annotation.tsv").write_text(
            "ervmap_id\tchr\tstart\tend\tstrand\tsubfamily\tfamily\tregion_type\toverlap_bp\tn_candidates\n"
            "provA\tchr1\t1\t2\t+\tIAPEY4_I\tERVK\tinternal\t1\t1\n"
        )

    def test_aggregate_branches_and_numeric_counts(self):
        with tempfile.TemporaryDirectory() as tmp:
            out = Path(tmp) / "results"
            self._annotation(out)
            tel = out / "telescope" / "cohort_a" / "sample_01"
            tel.mkdir(parents=True)
            (tel / "sample_01.report.tsv").write_text(
                "## RunInfo\ntranscript\tlocus\tcount\n"
                "IAPEY4_I__chr1_1_2_+\tIAPEY4_I__chr1_1_2_+\t10\n"
                "UNKNOWN__chr1_0_0_+\tUNKNOWN__chr1_0_0_+\t99\n"
                "short\tline\n"
            )
            tt = out / "tetranscripts" / "cohort_a" / "sample_01"
            tt.mkdir(parents=True)
            (tt / "sample_01.cntTable").write_text(
                "Geneid\tSample\n"
                '"g1"\t100\n'
                '"IAPEY4_I__chr1_1_2_+:ERVK:LTR"\t4\n'
                '"MLT1A__chr2_1_2_+:ERVL-MaLR:LTR"\t0\n'
                '"UNKNOWN__chr1_0_0_+:ERV1:LTR"\t7\n'
                "short\n"
            )
            sq = out / "squire" / "cohort_a" / "sample_01"
            sq.mkdir(parents=True)
            def te_row(te_id, cnt):
                f = [""] * 18
                f[3], f[15] = te_id, str(cnt)
                return "\t".join(f) + "\n"
            (sq / "sample_01_TEcounts.txt").write_text(
                "\t".join(str(i) for i in range(18)) + "\n"
                + te_row("chr2|1|2|MLT1A:ERVL-MaLR:LTR|30|+", 6)
                + te_row("chr1|bad", 1)
                + te_row("chr9|1|2|NOPE:ERV1:LTR|1|+", 99)
                + "\t".join(["x"] * 15) + "\n")
            (sq / "sample_01_subFcounts.txt").write_text(
                "chrom\tstart\tTE\tstrand\tlength\tcpms\ttot_counts\n"
                "chr1\t1\tIAPEY4_I:ERVK:LTR\t+\t100\t1.0\t8\n"
                "chr2\t1\tAluSx:SINE:Alu\t+\t100\t1.0\t999\n"
                "chr3\t1\tMER41-int:ERV1:LTR\t+\t100\t1.0\t3\n"
                "too\tfew\tcolumns\there\tnow\tsix\n"
            )
            ev = out / "ervmap" / "cohort_a" / "sample_01"
            ev.mkdir(parents=True)
            (ev / "sample_01.locus.tsv").write_text(
                "locus_id\tchr\tstart\tend\tstrand\tsubfamily\tfamily\tcount\n"
                "ERVmap_provA\tchr1\t1\t2\t+\tNOPE\tNOPE\t5\n"
                "ERVmap_provZ\tchr1\t1\t2\t+\t.\t.\t1\n"
            )
            proc = run_script("aggregate_expression.py", out, "cohort_a",
                              "sample_01", out / "annotation" / "te_locus_map.tsv",
                              out / "annotation" / "ervmap_annotation.tsv")
            self.assertEqual(proc.returncode, 0, proc.stderr)
            rows = read_tsv(out / "aggregate" / "per_sample" / "cohort_a" /
                            "sample_01.long.tsv.gz")
            self.assertEqual({r["tool"] for r in rows},
                             {"telescope", "tetranscripts", "squire", "ervmap"})
            keyed = {(r["tool"], r["level"], r["feature"]): r for r in rows}
            self.assertEqual(keyed[("telescope", "locus", "IAPEY4_I__chr1_1_2_+")]["count"], "10.0")
            self.assertEqual(keyed[("telescope", "locus", "IAPEY4_I__chr1_1_2_+")]["region_type"], "internal")
            self.assertEqual(keyed[("telescope", "subfamily", "IAPEY4_I")]["count"], "10.0")
            self.assertEqual(keyed[("tetranscripts", "locus", "IAPEY4_I__chr1_1_2_+")]["count"], "4.0")
            self.assertNotIn(("tetranscripts", "locus", "MLT1A__chr2_1_2_+"), keyed)
            self.assertEqual(keyed[("squire", "locus", "MLT1A__chr2_1_2_+")]["count"], "6.0")
            self.assertEqual(keyed[("squire", "subfamily", "IAPEY4_I")]["region_type"], "internal")
            self.assertEqual(keyed[("squire", "subfamily", "IAPEY4_I")]["count"], "8.0")
            self.assertEqual(keyed[("squire", "subfamily", "MER41-int")]["count"], "3.0")
            self.assertNotIn(("squire", "subfamily", "AluSx"), keyed)
            erv_row = keyed[("ervmap", "locus", "ERVmap_provA")]
            self.assertEqual(erv_row["count"], "5.0")
            # ERVmap locus rows carry the explicit third label; fragment-level
            # ltr/internal filters still exclude proviruses (as upstream's
            # empty value did), so downstream filters select `provirus`.
            self.assertEqual(erv_row["region_type"], "provirus")
            self.assertEqual(erv_row["milli_div"], "")
            ltr_internal_loci = [r for r in rows
                                 if r["level"] == "locus"
                                 and r["region_type"] in {"ltr", "internal"}]
            self.assertNotIn("ervmap",
                             {r["tool"] for r in ltr_internal_loci})
            provirus_loci = [r for r in rows if r["region_type"] == "provirus"]
            self.assertEqual(
                [(r["tool"], r["feature"], r["count"]) for r in provirus_loci],
                [("ervmap", "ERVmap_provA", "5.0"),
                 ("ervmap", "ERVmap_provZ", "1.0")])
            # rmsk-derived locus rows keep their own region_type and divergence
            tel_row = keyed[("telescope", "locus", "IAPEY4_I__chr1_1_2_+")]
            self.assertEqual(tel_row["region_type"], "internal")
            self.assertEqual(tel_row["milli_div"], "50")
            self.assertEqual(keyed[("ervmap", "locus", "ERVmap_provZ")]["count"], "1.0")
            self.assertNotIn(("ervmap", "subfamily", "."), keyed)
            self.assertEqual(keyed[("ervmap", "subfamily", "IAPEY4_I")]["count"], "5.0")
            self.assertEqual(keyed[("ervmap", "subfamily", "IAPEY4_I")]["region_type"], "internal")

            # missing-tool-file branches: only telescope, then only TEcount
            out2 = Path(tmp) / "results2"
            self._annotation(out2)
            tel2 = out2 / "telescope" / "cohort_a" / "sample_01"
            tel2.mkdir(parents=True)
            (tel2 / "sample_01.report.tsv").write_text(
                "transcript\tlocus\tcount\n"
                "MLT1A__chr2_1_2_+\tMLT1A__chr2_1_2_+\t3\n")
            proc = run_script("aggregate_expression.py", out2, "cohort_a",
                              "sample_01", out2 / "annotation" / "te_locus_map.tsv",
                              out2 / "annotation" / "ervmap_annotation.tsv")
            self.assertEqual(proc.returncode, 0, proc.stderr)
            rows2 = read_tsv(out2 / "aggregate" / "per_sample" / "cohort_a" /
                             "sample_01.long.tsv.gz")
            self.assertEqual({r["tool"] for r in rows2}, {"telescope"})
            out3 = Path(tmp) / "results3"
            self._annotation(out3)
            tt3 = out3 / "tetranscripts" / "cohort_a" / "sample_01"
            tt3.mkdir(parents=True)
            (tt3 / "sample_01.cntTable").write_text(
                "Geneid\tSample\n"
                '"MLT1A__chr2_1_2_+:ERVL-MaLR:LTR"\t2\n')
            proc = run_script("aggregate_expression.py", out3, "cohort_a",
                              "sample_01", out3 / "annotation" / "te_locus_map.tsv",
                              out3 / "annotation" / "ervmap_annotation.tsv")
            self.assertEqual(proc.returncode, 0, proc.stderr)
            rows3 = read_tsv(out3 / "aggregate" / "per_sample" / "cohort_a" /
                             "sample_01.long.tsv.gz")
            self.assertEqual({r["tool"] for r in rows3}, {"tetranscripts"})

    def _write_long(self, path, rows):
        path.parent.mkdir(parents=True, exist_ok=True)
        header = "tool\tcohort\tsample\tlevel\tfeature\tregion_type\tcount\tmilli_div\n"
        with gzip.open(path, "wt") as fh:
            fh.write(header)
            for row in rows:
                fh.write("\t".join(map(str, row)) + "\n")

    def _run_merge(self, out, entries, expected_tools="", active_samples=None,
                   inputs=None):
        per = Path(out) / "aggregate" / "per_sample"
        args = [str(per), str(out), "2"]
        if expected_tools:
            args.append(expected_tools)
        args += ["--manifest", ",".join(f"{g}/{s}" for g, s in entries)]
        if active_samples is not None:
            args += ["--active-samples", ",".join(active_samples)]
        selected = inputs if inputs is not None else [
            str(per / g / f"{s}.long.tsv.gz") for g, s in entries]
        args += ["--input"] + selected
        return run_script("merge_expression.py", *args)

    def _merge_tree(self, root, with_second_missing_squire=False):
        out = Path(root) / "results"
        per = out / "aggregate" / "per_sample" / "cohort_a"
        sample = "sample_01"
        rows = [
            ("telescope", "cohort_a", sample, "locus", "MLT1A", "ltr", 2000, ""),
            ("telescope", "cohort_a", sample, "subfamily", "MLT1A", "ltr", 2000, ""),
            ("tetranscripts", "cohort_a", sample, "locus", "MLT1A", "ltr", 500, ""),
            ("tetranscripts", "cohort_a", sample, "subfamily", "L1", "ltr", 1, ""),
            ("tetranscripts", "cohort_a", sample, "subfamily", "L2-int", "internal", 5, ""),
            ("tetranscripts", "cohort_a", sample, "subfamily", "MLT1A", "ltr", 500, ""),
            ("squire", "cohort_a", sample, "locus", "IAPEY4_I", "internal", 0, ""),
            ("squire", "cohort_a", sample, "subfamily", "L1", "ltr", 2, ""),
            ("squire", "cohort_a", sample, "subfamily", "IAPEY4_I", "internal", 3, ""),
            ("squire", "cohort_a", sample, "subfamily", "MER41-int", "internal", 4, ""),
            ("ervmap", "cohort_a", sample, "locus", "ERVmap_prov", "", 2, ""),
            ("ervmap", "cohort_a", sample, "subfamily", "L1", "ltr", 2, ""),
            ("ervmap", "cohort_a", sample, "subfamily", "L2-int", "internal", 2, ""),
            ("ervmap", "cohort_a", sample, "subfamily", "IAPEY4_I", "internal", 2, ""),
        ]
        self._write_long(per / f"{sample}.long.tsv.gz", rows)
        tool_paths = {
            "telescope": out / "telescope" / "cohort_a" / sample / f"{sample}.report.tsv",
            "tetranscripts": out / "tetranscripts" / "cohort_a" / sample / f"{sample}.cntTable",
            "squire": out / "squire" / "cohort_a" / sample / f"{sample}_TEcounts.txt",
            "ervmap": out / "ervmap" / "cohort_a" / sample / f"{sample}.locus.tsv",
        }
        for path in tool_paths.values():
            path.parent.mkdir(parents=True, exist_ok=True)
            path.write_text("stub\n")
        if with_second_missing_squire:
            sample2 = "sample_02"
            self._write_long(per / f"{sample2}.long.tsv.gz",
                             [("telescope", "cohort_a", sample2, "locus",
                               "MLT1A", "ltr", 1, "")])
            for tool in ("telescope", "tetranscripts", "ervmap"):
                path = tool_paths[tool].parent.parent / sample2 / tool_paths[tool].name.replace(sample, sample2)
                path.parent.mkdir(parents=True, exist_ok=True)
                path.write_text("stub\n")
        return out

    def test_merge_expected_tools_qc_flags_and_min_count(self):
        with tempfile.TemporaryDirectory() as tmp:
            out = self._merge_tree(tmp)
            proc = self._run_merge(
                out, [("cohort_a", "sample_01")],
                expected_tools="telescope,tetranscripts,squire,ervmap",
                active_samples=["sample_01"])
            self.assertEqual(proc.returncode, 0, proc.stderr)
            qc = {r["tool"]: r for r in read_tsv(out / "aggregate" / "qc_per_sample.tsv")}
            self.assertEqual(qc["telescope"]["flag"], "OK")
            self.assertEqual(qc["telescope"]["total_counts"], "2000.0")
            self.assertEqual(qc["telescope"]["n_positive_loci"], "1")
            self.assertEqual(qc["tetranscripts"]["flag"], "LOW_COUNTS")
            self.assertEqual(qc["tetranscripts"]["total_counts"], "500.0")
            self.assertEqual(qc["squire"]["flag"], "ZERO_COUNTS")
            self.assertEqual(qc["squire"]["total_counts"], "0.0")
            self.assertEqual(qc["ervmap"]["flag"], "LOW_COUNTS")
            self.assertEqual(qc["ervmap"]["total_counts"], "2.0")

            evid = {r["subfamily"]: r for r in read_tsv(
                out / "aggregate" / "erv_subfamily_evidence.tsv.gz")}
            self.assertEqual(evid["MLT1A"]["n_tools_support"], "2")
            self.assertEqual(evid["MLT1A"]["ervmap_support"], "0")
            self.assertEqual(evid["MLT1A"]["region_type"], "ltr")
            self.assertEqual(evid["L2-int"]["n_tools_support"], "1")
            self.assertEqual(evid["L2-int"]["ervmap_support"], "1")
            self.assertEqual(evid["L2-int"]["region_type"], "internal")
            self.assertEqual(evid["L1"]["n_tools_support"], "1")  # tetra 1 below min_count
            self.assertEqual(evid["L1"]["ervmap_support"], "1")
            self.assertEqual(evid["IAPEY4_I"]["region_type"], "internal")
            self.assertEqual(evid["IAPEY4_I"]["n_tools_support"], "1")
            self.assertEqual(evid["MER41-int"]["region_type"], "internal")
            self.assertEqual(evid["MER41-int"]["n_tools_support"], "1")
            long_rows = read_tsv(out / "aggregate" / "erv_expression_long.tsv.gz")
            self.assertEqual(len(long_rows), 14)

            # per-sample missing expected tool output (sample_02 lacks squire)
            out2 = self._merge_tree(Path(tmp) / "second", with_second_missing_squire=True)
            proc = self._run_merge(
                out2, [("cohort_a", "sample_01"), ("cohort_a", "sample_02")],
                expected_tools="telescope,tetranscripts,squire,ervmap",
                active_samples=["sample_01", "sample_02"])
            self.assertNotEqual(proc.returncode, 0)
            self.assertIn("per-sample tool output(s) are missing", proc.stderr)
            self.assertIn("squire", proc.stderr)

            # tool absent from every sample
            out3 = Path(tmp) / "third"
            per3 = out3 / "aggregate" / "per_sample" / "cohort_a"
            self._write_long(per3 / "sample_01.long.tsv.gz",
                             [("telescope", "cohort_a", "sample_01", "locus",
                               "MLT1A", "ltr", 1, "")])
            (out3 / "telescope" / "cohort_a" / "sample_01").mkdir(parents=True)
            (out3 / "telescope" / "cohort_a" / "sample_01" /
             "sample_01.report.tsv").write_text("stub\n")
            proc = self._run_merge(out3, [("cohort_a", "sample_01")],
                                   expected_tools="telescope,squire",
                                   active_samples=["sample_01"])
            self.assertNotEqual(proc.returncode, 0)
            self.assertIn("tool(s) absent from every sample", proc.stderr)
            # unknown expected-tool name hits the unknown-tool guard, not a KeyError
            proc = self._run_merge(out3, [("cohort_a", "sample_01")],
                                   expected_tools="telescope,nosuchtool",
                                   active_samples=["sample_01"])
            self.assertNotEqual(proc.returncode, 0)
            self.assertIn("nosuchtool", proc.stderr)

            # empty manifest fails closed
            empty = Path(tmp) / "empty"
            (empty / "aggregate" / "per_sample").mkdir(parents=True)
            proc = self._run_merge(empty, [], active_samples=[])
            self.assertNotEqual(proc.returncode, 0)
            self.assertIn("manifest is empty", proc.stderr)


class InstallSquireScriptTest(unittest.TestCase):
    def _fake_tarball(self, path):
        files = {
            "site-packages/squire/__init__.py": "__version__ = '0.9.9.92'\n",
            "site-packages/squire/Count.py": "# fake Count\n",
            "site-packages/squire/cli.py":
                "def main():\n    print('SQuIRE 0.9.9.92')\n    return 0\n",
            "site-packages/SQuIRE-0.9.9.92.dist-info/METADATA":
                "Name: SQuIRE\nVersion: 0.9.9.92\n",
        }
        with tarfile.open(path, "w:bz2") as tf:
            for name, content in files.items():
                data = content.encode()
                info = tarfile.TarInfo(name)
                info.size = len(data)
                info.mode = 0o644
                tf.addfile(info, io.BytesIO(data))

    def _fake_prefix(self, root):
        prefix = root / "env"
        (prefix / "bin").mkdir(parents=True)
        sp = prefix / "lib" / f"python{sys.version_info[0]}.{sys.version_info[1]}" / "site-packages"
        sp.mkdir(parents=True)
        py = prefix / "bin" / "python"
        py.write_text(
            f"#!{sys.executable}\n"
            "import os, sys\n"
            "prefix = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))\n"
            'sp = os.path.join(prefix, "lib", "python%d.%d" % sys.version_info[:2], "site-packages")\n'
            "sys.path.insert(0, sp)\n"
            'if len(sys.argv) > 2 and sys.argv[1] == "-c":\n'
            '    exec(compile(sys.argv[2], "<py-c>", "exec"))\n'
            "else:\n"
            "    os.execv(sys.executable, [sys.executable] + sys.argv[1:])\n")
        py.chmod(0o755)
        pip = prefix / "bin" / "pip"
        pip.write_text(
            f"#!{sys.executable}\n"
            "import os, sys\n"
            "prefix = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))\n"
            'sp = os.path.join(prefix, "lib", "python%d.%d" % sys.version_info[:2], "site-packages")\n'
            "os.makedirs(sp, exist_ok=True)\n"
            'for mod in ["pyfaidx", "six", "urllib3", "certifi", "cffi", "cryptography", "OpenSSL", "enum", "idna", "ipaddress", "socks"]:\n'
            '    open(os.path.join(sp, mod + ".py"), "w").write("")\n'
            'print("stub-pip", sys.argv[1:])\n')
        pip.chmod(0o755)
        return prefix, sp

    def test_usage_prefix_checks_and_install_and_pip_branches(self):
        script = SCRIPTS / "install_squire.sh"
        with tempfile.TemporaryDirectory() as tmp:
            out = Path(tmp)
            env = dict(os.environ)
            env.pop("ENV_PREFIX", None)
            env.pop("TARBALL", None)
            env.pop("SQUIRE_URL", None)
            proc = subprocess.run(["bash", str(script)], capture_output=True,
                                  text=True, env=env)
            self.assertNotEqual(proc.returncode, 0)
            self.assertIn("usage:", proc.stderr)

            proc = subprocess.run(["bash", str(script), str(out / "notenv")],
                                  capture_output=True, text=True, env=env)
            self.assertNotEqual(proc.returncode, 0)
            self.assertIn("not a conda environment", proc.stderr)

            prefix, sp = self._fake_prefix(out)
            tarball = out / "squire-0.9.9.92.tar.bz2"
            self._fake_tarball(tarball)
            run_env = dict(env, TARBALL=str(tarball), SQUIRE_URL="unused")
            # first run: pyfaidx/six absent -> pip fallback installs exact pins
            proc = subprocess.run(["bash", str(script), str(prefix)],
                                  capture_output=True, text=True, env=run_env)
            self.assertEqual(proc.returncode, 0, proc.stdout + proc.stderr)
            self.assertIn("stub-pip", proc.stdout)
            self.assertIn("pyfaidx==0.5.9.5", proc.stdout)
            self.assertIn("six==1.16.0", proc.stdout)
            self.assertIn("urllib3==1.25.8", proc.stdout)
            self.assertIn("cryptography==2.8", proc.stdout)
            self.assertIn("PySocks==1.7.1", proc.stdout)
            self.assertIn("installed: SQuIRE 0.9.9.92", proc.stdout)
            self.assertTrue((sp / "squire" / "Count.py").is_file())
            self.assertTrue((prefix / "bin" / "squire").is_file())
            # second run: helpers present -> pip fallback branch is skipped
            proc = subprocess.run(["bash", str(script), str(prefix)],
                                  capture_output=True, text=True, env=run_env)
            self.assertEqual(proc.returncode, 0, proc.stdout + proc.stderr)
            self.assertNotIn("stub-pip", proc.stdout)
            self.assertIn("installed: SQuIRE 0.9.9.92", proc.stdout)

            # missing site-packages branch
            bad_prefix = out / "badsp"
            (bad_prefix / "bin").mkdir(parents=True)
            fake_py = bad_prefix / "bin" / "python"
            fake_py.write_text("#!/bin/sh\necho python3.12\n")
            fake_py.chmod(0o755)
            proc = subprocess.run(["bash", str(script), str(bad_prefix)],
                                  capture_output=True, text=True, env=run_env)
            self.assertNotEqual(proc.returncode, 0)
            self.assertIn("no site-packages", proc.stderr)

            # tarball download branch (local file:// URL, no network needed)
            if shutil.which("curl"):
                prefix2, sp2 = self._fake_prefix(out / "download")
                dl_tarball = out / "downloaded.tar.bz2"
                dl_env = dict(env, TARBALL=str(dl_tarball),
                              SQUIRE_URL=tarball.resolve().as_uri())
                proc = subprocess.run(["bash", str(script), str(prefix2)],
                                      capture_output=True, text=True, env=dl_env)
                self.assertEqual(proc.returncode, 0, proc.stdout + proc.stderr)
                self.assertTrue(dl_tarball.is_file())
                self.assertTrue((sp2 / "squire" / "Count.py").is_file())


if __name__ == "__main__":
    unittest.main(verbosity=2)
