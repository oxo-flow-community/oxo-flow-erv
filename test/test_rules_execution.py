#!/usr/bin/env python3
"""Executed boundary-stub tests for the rule shells.

Every test renders the exact shell text of a rule with deterministic fixture
inputs and runs it with stub binaries (no engine run, no conda env, no
network).  The tests exercise:

  * gated paired/single-end branches (fastp, STAR, ERVmap STAR, featureCounts);
  * input provenance: ERVmap and the shared alignment consume fastp-trimmed
    reads, and Telescope/TEcount/SQuIRE/featureCounts consume the shared BAM;
  * RAM-argument branches (0 vs >0) for both STAR rules;
  * success, --rerun stale-output replacement, failure injection and EXIT-trap
    scratch cleanup for Telescope, TEcount, SQuIRE and samtools sort;
  * squire_patch on/off branches and the hg38 build label;
  * fail-closed guards in ervmap_count and ervmap_bed_sorted;
  * annotation/ERVmap-annotation rule shells on the shipped fixture.

Usage: python3 test/test_rules_execution.py
"""
import csv
import gzip
import subprocess
import sys
import unittest
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import rule_harness as H  # noqa: E402

ROOT = H.ROOT
FIXTURES = ROOT / "test" / "fixtures"
RAW = FIXTURES / "raw"
REF = FIXTURES / "reference"


def flag_values(argv, flag):
    i = argv.index(flag)
    out = []
    for arg in argv[i + 1:]:
        if arg.startswith("-"):
            break
        out.append(arg)
    return out


def flag_value(argv, flag):
    return argv[argv.index(flag) + 1]


class RulesExecutionTest(unittest.TestCase):
    def test_fastp_and_shared_alignment_branches_and_provenance(self):
        with H.StubWorld() as w:
            cfg = w.config()
            # fastp paired-end: adapter detection on, both trimmed mates written
            proc, ins, outs, _ = w.run_rule("fastp_pe", cfg)
            self.assertEqual(proc.returncode, 0, proc.stderr + proc.stdout)
            for path in outs:
                self.assertGreater(Path(path).stat().st_size, 0, path)
            argv = w.log_records("fastp")[-1]["argv"]
            self.assertIn("--detect_adapter_for_pe", argv)
            self.assertEqual(flag_value(argv, "-I"), str(RAW / "sample_01_2.fastq.gz"))
            self.assertEqual(flag_value(argv, "-o"), outs[0])
            self.assertEqual(flag_value(argv, "-O"), outs[1])

            # fastp single-end: no -I, no paired adapter detection
            cfg_se = dict(cfg, out_dir=str(w.root / "results_se"))
            proc, ins_se, outs_se, _ = w.run_rule("fastp_se", cfg_se)
            self.assertEqual(proc.returncode, 0, proc.stderr + proc.stdout)
            argv = w.log_records("fastp")[-1]["argv"]
            self.assertNotIn("-I", argv)
            self.assertNotIn("--detect_adapter_for_pe", argv)
            self.assertEqual(flag_value(argv, "-o"), outs_se[0])
            for path in outs_se:
                self.assertGreater(Path(path).stat().st_size, 0, path)

            # STAR paired-end consumes the fastp-trimmed reads; RAM arg off by 0
            proc, ins_star, outs_star, _ = w.run_rule("star_align_pe", cfg)
            self.assertEqual(proc.returncode, 0, proc.stderr + proc.stdout)
            self.assertEqual(Path(outs_star[0]).read_bytes(), b"stub-unsorted-bam")
            self.assertGreater(Path(outs_star[1]).stat().st_size, 0)
            argv = w.log_records("STAR")[-1]["argv"]
            self.assertEqual(flag_values(argv, "--readFilesIn"), outs[:2])
            self.assertFalse(any(str(RAW) in a for a in argv))
            self.assertNotIn("--limitBAMsortRAM", argv)
            self.assertEqual(flag_value(argv, "--outFilterMismatchNmax"), "15")

            # STAR paired-end with a positive RAM cap (the other branch)
            cfg_ram = dict(cfg, star_limit_bam_sort_ram="123")
            proc, _, _, _ = w.run_rule("star_align_pe", cfg_ram)
            self.assertEqual(proc.returncode, 0, proc.stderr + proc.stdout)
            argv = w.log_records("STAR")[-1]["argv"]
            self.assertEqual(flag_value(argv, "--limitBAMsortRAM"), "123")

            # STAR single-end consumes trim.R1 only
            proc, _, outs_se_star, _ = w.run_rule("star_align_se", cfg_se)
            self.assertEqual(proc.returncode, 0, proc.stderr + proc.stdout)
            argv = w.log_records("STAR")[-1]["argv"]
            self.assertEqual(flag_values(argv, "--readFilesIn"), [outs_se[0]])
            self.assertFalse(any(str(RAW) in a for a in argv))
            self.assertGreater(Path(outs_se_star[0]).stat().st_size, 0)

            # samtools sort -> coordinate-sorted BAM + index
            proc, ins_sort, outs_sort, log = w.run_rule("samtools_sort", cfg)
            self.assertEqual(proc.returncode, 0, proc.stderr + proc.stdout)
            self.assertEqual(Path(outs_sort[0]).read_bytes(), b"stub-sorted-bam")
            self.assertGreater(Path(outs_sort[1]).stat().st_size, 0)
            sort_argv = w.log_records("samtools")[-2]["argv"]
            self.assertEqual(sort_argv[0], "sort")
            self.assertEqual(flag_value(sort_argv, "-m"), "512M")
            self.assertFalse(list((Path(cfg["out_dir"]) / "_tmp").glob(
                "cohort_a.sample_01.sort.*")))

    def test_featurecounts_layout_branches(self):
        with H.StubWorld() as w:
            cfg = w.config()
            _, ins_pe, outs_pe, _ = H.render_rule("featurecounts_pe", cfg)
            w.write(Path(ins_pe[0]), "stub-bam")
            proc, _, _, _ = w.run_rule("featurecounts_pe", cfg)
            self.assertEqual(proc.returncode, 0, proc.stderr + proc.stdout)
            argv = w.log_records("featureCounts")[-1]["argv"]
            self.assertIn("-p", argv)
            self.assertIn("-O", argv)
            self.assertEqual(flag_value(argv, "-s"), "0")
            self.assertGreater(Path(outs_pe[0]).stat().st_size, 0)

            cfg_se = dict(cfg, out_dir=str(w.root / "results_se"))
            _, ins_se, outs_se, _ = H.render_rule("featurecounts_se", cfg_se)
            w.write(Path(ins_se[0]), "stub-bam")
            proc, _, _, _ = w.run_rule("featurecounts_se", cfg_se)
            self.assertEqual(proc.returncode, 0, proc.stderr + proc.stdout)
            argv = w.log_records("featureCounts")[-1]["argv"]
            self.assertNotIn("-p", argv)
            self.assertIn("-O", argv)
            self.assertEqual(flag_value(argv, "-s"), "0")
            self.assertGreater(Path(outs_se[0]).stat().st_size, 0)

            # failure injection: stale output is cleared and the rule fails
            w.write(Path(outs_pe[0]), "STALE\n")
            proc, _, _, _ = w.run_rule("featurecounts_pe", cfg,
                                       extra_env={"STUB_FEATURECOUNTS_FAIL": 1})
            self.assertNotEqual(proc.returncode, 0)
            self.assertNotEqual(Path(outs_pe[0]).read_text(), "STALE\n")

    def test_ervmap_star_branches_consume_trimmed_reads(self):
        with H.StubWorld() as w:
            cfg = w.config()
            # build trimmed reads through the actual fastp rule shells
            proc, _, fastp_pe_outs, _ = w.run_rule("fastp_pe", cfg)
            self.assertEqual(proc.returncode, 0, proc.stderr + proc.stdout)
            cfg_se = dict(cfg, out_dir=str(w.root / "results_se"))
            proc, _, fastp_se_outs, _ = w.run_rule("fastp_se", cfg_se)
            self.assertEqual(proc.returncode, 0, proc.stderr + proc.stdout)

            proc, ins, outs, log = w.run_rule("ervmap_star_pe", cfg)
            self.assertEqual(proc.returncode, 0, proc.stderr + proc.stdout)
            self.assertGreater(Path(outs[0]).stat().st_size, 0)
            self.assertGreater(Path(outs[1]).stat().st_size, 0)
            star_tmp = Path(outs[0]).parent / "sample_01._STARtmp"
            self.assertFalse(star_tmp.exists())
            argv = w.log_records("STAR")[-1]["argv"]
            self.assertEqual(flag_values(argv, "--readFilesIn"), fastp_pe_outs[:2])
            self.assertFalse(any(str(RAW) in a for a in argv))
            self.assertEqual(flag_value(argv, "--outFilterMultimapNmax"), "1")
            self.assertEqual(flag_value(argv, "--outFilterMismatchNoverLmax"), "0.02")
            self.assertEqual(flag_value(argv, "--alignIntronMin"), "20")
            self.assertNotIn("--limitBAMsortRAM", argv)

            # positive RAM cap branch
            proc, _, _, _ = w.run_rule("ervmap_star_pe",
                                       dict(cfg, ervmap_limit_bam_sort_ram="700"))
            self.assertEqual(proc.returncode, 0, proc.stderr + proc.stdout)
            argv = w.log_records("STAR")[-1]["argv"]
            self.assertEqual(flag_value(argv, "--limitBAMsortRAM"), "700")

            # single-end ERVmap STAR consumes trim.R1 only
            proc, _, outs_se, _ = w.run_rule("ervmap_star_se", cfg_se)
            self.assertEqual(proc.returncode, 0, proc.stderr + proc.stdout)
            argv = w.log_records("STAR")[-1]["argv"]
            self.assertEqual(flag_values(argv, "--readFilesIn"), [fastp_se_outs[0]])
            self.assertFalse(any(str(RAW) in a for a in argv))

            # failure injection: stale declared outputs are cleared
            w.write(Path(outs[0]), "STALE\n")
            w.write(Path(outs[1]), "STALE\n")
            proc, _, _, _ = w.run_rule("ervmap_star_pe", cfg,
                                       extra_env={"STUB_STAR_FAIL": 1})
            self.assertNotEqual(proc.returncode, 0)
            self.assertFalse(Path(outs[0]).exists())
            self.assertFalse(Path(outs[1]).exists())
            self.assertFalse(star_tmp.exists())

    def test_telescope_success_rerun_and_failure_cleanup(self):
        with H.StubWorld() as w:
            cfg = w.config()
            shell, ins, outs, log = H.render_rule("telescope_assign", cfg)
            w.write(Path(ins[0]), "stub-bam")
            w.write(Path(ins[1]), "stub-gtf")
            scratch = Path(cfg["out_dir"]) / "_tmp" / "cohort_a.sample_01.telescope"
            # stale declared output and stale scratch from a previous run
            w.write(Path(outs[0]), "STALE\n")
            w.write(scratch / "old.tmp", "old\n")
            proc, _, _, _ = w.run_rule("telescope_assign", cfg)
            self.assertEqual(proc.returncode, 0, proc.stderr + proc.stdout)
            report = Path(outs[0]).read_text()
            self.assertNotIn("STALE", report)
            self.assertIn("MER41A__chr1_1500_1800_+", report)
            self.assertFalse(scratch.exists())
            samtools_argv = w.log_records("samtools")[-1]["argv"]
            self.assertEqual(samtools_argv[0], "collate")
            self.assertEqual(flag_value(samtools_argv, "-n"), "8")
            self.assertEqual(flag_value(samtools_argv, "-l"), "6")
            tel_argv = w.log_records("telescope")[-1]["argv"]
            self.assertEqual(flag_value(tel_argv, "--exp_tag"), "sample_01")
            self.assertEqual(flag_value(tel_argv, "--max_iter"), "200")
            self.assertEqual(flag_value(tel_argv, "--theta_prior"), "200000")
            self.assertEqual(flag_value(tel_argv, "--ncpu"), "1")
            self.assertIn("_tmp/cohort_a.sample_01.telescope/out",
                          flag_value(tel_argv, "--outdir"))
            self.assertTrue(tel_argv[-2].endswith(
                "_tmp/cohort_a.sample_01.telescope/collated.bam"))
            self.assertEqual(tel_argv[-1], str(ins[1]))

            # failure injection: stale output cleared, scratch and staging removed
            w.write(Path(outs[0]), "STALE\n")
            w.write(scratch / "old.tmp", "old\n")
            proc, _, _, _ = w.run_rule("telescope_assign", cfg,
                                       extra_env={"STUB_TELESCOPE_FAIL": 1})
            self.assertNotEqual(proc.returncode, 0)
            self.assertFalse(Path(outs[0]).exists())
            self.assertFalse(scratch.exists())

    def test_tetranscripts_success_rerun_and_failure_cleanup(self):
        with H.StubWorld() as w:
            cfg = w.config()
            shell, ins, outs, log = H.render_rule("tetranscripts_count", cfg)
            w.write(Path(ins[0]), "stub-bam")
            w.write(Path(ins[2]), "stub-exon-gtf")
            scratch = (Path(cfg["out_dir"]) / "_tmp" /
                       "cohort_a.sample_01.tecount")
            w.write(Path(outs[0]), "STALE\n")
            w.write(scratch / "old.tmp", "old\n")
            proc, _, _, _ = w.run_rule("tetranscripts_count", cfg)
            self.assertEqual(proc.returncode, 0, proc.stderr + proc.stdout)
            table = Path(outs[0]).read_text()
            self.assertNotIn("STALE", table)
            self.assertIn('"g1"\t3', table)
            self.assertIn('"MER41A__chr1_1500_1800_+:ERV1:LTR"\t7', table)
            self.assertFalse(scratch.exists())
            rec = w.log_records("TEcount")[-1]
            argv = rec["argv"]
            self.assertEqual(flag_value(argv, "--project"), "sample_01")
            self.assertEqual(flag_value(argv, "--mode"), "multi")
            self.assertIn("--sortByPos", argv)
            self.assertIn("--format", argv)
            self.assertEqual(flag_value(argv, "--format"), "BAM")
            self.assertEqual(flag_value(argv, "-b"), str(Path(ins[0]).resolve()))
            self.assertEqual(flag_value(argv, "--GTF"), str(Path(ins[1]).resolve()))
            self.assertEqual(flag_value(argv, "--TE"), str(Path(ins[2]).resolve()))
            self.assertIn("_tmp/cohort_a.sample_01.tecount", rec["cwd"])
            self.assertEqual(rec["TMPDIR"], str(scratch.resolve()))
            self.assertIn("_tmp/cohort_a.sample_01.tecount/out",
                          flag_value(argv, "--outdir"))
            self.assertFalse(Path(rec["cwd"]).exists())

            # failure: partial staging output never reaches the declared path
            w.write(Path(outs[0]), "STALE\n")
            w.write(scratch / "old.tmp", "old\n")
            proc, _, _, _ = w.run_rule("tetranscripts_count", cfg,
                                       extra_env={"STUB_TECOUNT_FAIL": 1})
            self.assertNotEqual(proc.returncode, 0)
            self.assertFalse(Path(outs[0]).exists())
            self.assertFalse(scratch.exists())

    def test_squire_patch_branches_build_and_failure_cleanup(self):
        with H.StubWorld() as w:
            cfg = w.config()
            shell, ins, outs, log = H.render_rule("squire_count", cfg)
            for path in ins:
                if Path(path) == Path(cfg["gene_gtf"]):
                    continue
                w.write(Path(path), "stub\n")
            scratch = Path(cfg["out_dir"]) / "_tmp" / "cohort_a.sample_01.squire"
            patch = Path(cfg["out_dir"]) / "_squire_patched"
            w.write(Path(outs[0]), "STALE\n")
            w.write(Path(outs[1]), "STALE\n")
            w.write(scratch / "old.tmp", "old\n")
            proc, _, _, _ = w.run_rule("squire_count", cfg)
            self.assertEqual(proc.returncode, 0, proc.stderr + proc.stdout)
            out_dir = Path(cfg["out_dir"]) / "squire" / "cohort_a" / "sample_01"
            te = (out_dir / "sample_01_TEcounts.txt").read_text()
            self.assertNotIn("STALE", te)
            self.assertIn("chr1|1500|1800|MER41A:ERV1:LTR|35|+", te)
            subf = (out_dir / "sample_01_subFcounts.txt").read_text()
            self.assertIn("MER41-int:ERV1:LTR", subf)
            self.assertTrue((out_dir / "sample_01_refGenecounts.txt").exists())
            self.assertFalse(scratch.exists())
            self.assertIn("FILENAME==ARGV[1]", (patch / "squire" / "Count.py").read_text())
            self.assertIn("FNR==NR", (w.fake_site / "squire" / "Count.py").read_text())
            self.assertEqual((out_dir / "fetch" / "hg38.gtf").resolve(),
                             Path(cfg["gene_gtf"]).resolve())
            map_files = sorted(p.name for p in (out_dir / "map").iterdir())
            self.assertEqual(map_files, ["sample_01.bam"])
            self.assertEqual((out_dir / "map" / "sample_01.bam").resolve(),
                             Path(ins[0]).resolve())
            rec = w.log_records("squire")[-1]
            argv = rec["argv"]
            self.assertEqual(flag_value(argv, "--build"), "hg38")
            self.assertEqual(flag_value(argv, "--read_length"), "100")
            self.assertEqual(flag_value(argv, "--pthreads"), "2")
            self.assertEqual(flag_value(argv, "--name"), "sample_01")
            self.assertIn("_tmp/cohort_a.sample_01.squire/count",
                          flag_value(argv, "--count_folder"))
            self.assertEqual(rec["PYTHONPATH"], str(patch))

            # rerun: stale outputs are replaced and the patch is reused
            w.write(Path(outs[0]), "STALE\n")
            w.write(Path(outs[1]), "STALE\n")
            proc, _, _, _ = w.run_rule("squire_count", cfg)
            self.assertEqual(proc.returncode, 0, proc.stderr + proc.stdout)
            self.assertNotEqual(Path(outs[0]).read_text(), "STALE\n")
            self.assertIn("FILENAME==ARGV[1]", (patch / "squire" / "Count.py").read_text())

            # squire_patch = "off" branch: no private patch, PYTHONPATH untouched
            cfg_off = dict(cfg, out_dir=str(w.root / "results_off"),
                           squire_patch="off")
            _, ins_off, outs_off, _ = H.render_rule("squire_count", cfg_off)
            for path in ins_off:
                if Path(path) == Path(cfg_off["gene_gtf"]):
                    continue
                w.write(Path(path), "stub\n")
            proc, _, _, _ = w.run_rule("squire_count", cfg_off)
            self.assertEqual(proc.returncode, 0, proc.stderr + proc.stdout)
            self.assertTrue(Path(outs_off[0]).exists())
            self.assertFalse((Path(cfg_off["out_dir"]) / "_squire_patched").exists())
            self.assertEqual(w.log_records("squire")[-1]["PYTHONPATH"], "")

            # failure injection: stale outputs cleared, partial staging removed
            w.write(Path(outs[0]), "STALE\n")
            w.write(Path(outs[1]), "STALE\n")
            w.write(scratch / "old.tmp", "old\n")
            proc, _, _, _ = w.run_rule("squire_count", cfg,
                                       extra_env={"STUB_SQUIRE_FAIL": 1})
            self.assertNotEqual(proc.returncode, 0)
            self.assertFalse(Path(outs[0]).exists())
            self.assertFalse(Path(outs[1]).exists())
            self.assertFalse(scratch.exists())

    def test_squire_missing_binary_fails_fast(self):
        with H.StubWorld() as w:
            cfg = w.config()
            shell, _, outs, _ = H.render_rule("squire_count", cfg)
            env = {"PATH": "/usr/bin:/bin", "HOME": str(w.root)}
            proc = subprocess.run(["/bin/bash", "-c", shell], cwd=str(ROOT),
                                  env=env, capture_output=True, text=True,
                                  timeout=60)
            self.assertNotEqual(proc.returncode, 0)
            self.assertIn("squire is not installed", proc.stderr)
            self.assertFalse(Path(outs[0]).exists())

    def test_samtools_sort_and_ervmap_count_fail_closed(self):
        with H.StubWorld() as w:
            cfg = w.config()
            _, ins, outs, _ = H.render_rule("samtools_sort", cfg)
            w.write(Path(ins[0]), "stub-star-bam")
            sort_tmp = Path(cfg["out_dir"]) / "_tmp" / "cohort_a.sample_01.sort.old"
            w.write(sort_tmp, "old\n")
            w.write(Path(outs[0]), "STALE\n")
            proc, _, _, _ = w.run_rule("samtools_sort", cfg)
            self.assertEqual(proc.returncode, 0, proc.stderr + proc.stdout)
            self.assertEqual(Path(outs[0]).read_bytes(), b"stub-sorted-bam")
            self.assertGreater(Path(outs[1]).stat().st_size, 0)
            self.assertFalse(sort_tmp.exists())
            self.assertFalse(list(sort_tmp.parent.glob(
                "cohort_a.sample_01.sort.*")))

            # failure injection: temp shard and stale output are removed
            w.write(Path(outs[0]), "STALE\n")
            w.write(sort_tmp, "old\n")
            proc, _, _, _ = w.run_rule("samtools_sort", cfg,
                                       extra_env={"STUB_SAMTOOLS_FAIL": 1})
            self.assertNotEqual(proc.returncode, 0)
            self.assertFalse(Path(outs[0]).exists())
            self.assertFalse(Path(outs[1]).exists())
            self.assertFalse(list(sort_tmp.parent.glob(
                "cohort_a.sample_01.sort.*")))

            # ervmap_count: success then empty/truncated fail-closed guards
            _, ein, eout, _ = H.render_rule("ervmap_count", cfg)
            w.write(Path(ein[0]), "stub-ervmap-bam")
            bed_text = (REF / "ERVmap.bed").read_text()
            w.write(Path(ein[1]), bed_text)
            w.write(Path(eout[0]), "STALE\n")
            proc, _, _, _ = w.run_rule("ervmap_count", cfg)
            self.assertEqual(proc.returncode, 0, proc.stderr + proc.stdout)
            counts = [line.rstrip("\n").split("\t")[-1]
                      for line in Path(eout[0]).read_text().splitlines()]
            self.assertEqual(counts, ["2", "4", "6", "8"])
            bedtools_argv = w.log_records("bedtools")[-1]["argv"]
            self.assertEqual(flag_value(bedtools_argv, "-a"), str(ein[1]))
            self.assertEqual(flag_value(bedtools_argv, "-b"), str(ein[0]))
            self.assertIn("-nonamecheck", bedtools_argv)
            self.assertIn("-counts", bedtools_argv)
            self.assertIn("-sorted", bedtools_argv)

            w.write(Path(eout[0]), "STALE\n")
            proc, _, _, _ = w.run_rule("ervmap_count", cfg,
                                       extra_env={"STUB_BEDTOOLS_MODE": "empty"})
            self.assertNotEqual(proc.returncode, 0)
            self.assertIn("empty ERVmap output", proc.stderr)
            self.assertNotEqual(Path(eout[0]).read_text(), "STALE\n")

            proc, _, _, _ = w.run_rule("ervmap_count", cfg,
                                       extra_env={"STUB_BEDTOOLS_MODE": "truncated"})
            self.assertNotEqual(proc.returncode, 0)
            self.assertIn("row count != BED row count", proc.stderr)

    def test_annotation_rules_and_ervmap_annotation_on_fixture(self):
        with H.StubWorld() as w:
            cfg = w.config()
            proc, _, fai_outs, _ = w.run_rule("genome_fai", cfg)
            self.assertEqual(proc.returncode, 0, proc.stderr + proc.stdout)
            self.assertGreater(Path(fai_outs[0]).stat().st_size, 0)
            proc, _, outs, _ = w.run_rule("build_locus_gtf", cfg)
            self.assertEqual(proc.returncode, 0, proc.stderr + proc.stdout)
            gtf, map_path, exon = (Path(outs[0]), Path(outs[2]), Path(outs[1]))
            self.assertEqual(len(gtf.read_text().splitlines()), 10)
            self.assertEqual(len(exon.read_text().splitlines()), 10)
            rows = [l.split("\t") for l in map_path.read_text().splitlines()[1:]]
            self.assertEqual(len(rows), 10)
            regions = {r[0]: r[4] for r in rows}
            self.assertEqual(regions["MER41-int__chr1_1800_4200_+"], "internal")
            self.assertEqual(regions["HERVK-int__chr1_6300_9200_-"], "internal")
            self.assertEqual(regions["LTR57-int__chr2_1000_2500_+"], "internal")
            self.assertEqual(regions["MER41A__chr1_1500_1800_+"], "ltr")
            self.assertEqual(regions["MLT1A0__chr2_4000_4300_+"], "ltr")
            self.assertEqual(sum(1 for r in rows if r[4] == "internal"), 3)

            proc, _, outs_full, _ = w.run_rule("build_full_locus_map", cfg)
            self.assertEqual(proc.returncode, 0, proc.stderr + proc.stdout)
            full_rows = Path(outs_full[0]).read_text().splitlines()[1:]
            self.assertEqual(len(full_rows), 13)
            self.assertTrue(any("\tAluSx\t" in line for line in full_rows))

            proc, _, outs_clean, _ = w.run_rule("squire_clean_folder", cfg)
            self.assertEqual(proc.returncode, 0, proc.stderr + proc.stdout)
            self.assertTrue(outs_clean[0].endswith("hg38_all.bed"))
            self.assertTrue(outs_clean[1].endswith("hg38_all_copies.txt"))
            self.assertEqual(len(Path(outs_clean[0]).read_text().splitlines()), 13)
            copies = {}
            for line in Path(outs_clean[1]).read_text().splitlines()[1:]:
                f = line.split("\t")
                copies[f[0]] = f[1:]
            self.assertEqual(copies["MER41A:ERV1:LTR"], ["2", "600", "300.00"])
            self.assertEqual(copies["MER41-int:ERV1:LTR"], ["1", "2400", "2400.00"])

            # erfmap bed sorting + provirus annotation with numeric assertions
            _, bed_ins, outs_sorted, log = H.render_rule("ervmap_bed_sorted", cfg)
            w.write(Path(bed_ins[1]),
                    "chr1\t12000\t0\t12000\t12001\n"
                    "chr2\t8000\t0\t8000\t8001\n")
            proc, _, _, _ = w.run_rule("ervmap_bed_sorted", cfg)
            self.assertEqual(proc.returncode, 0, proc.stderr + proc.stdout)
            self.assertEqual(len(Path(outs_sorted[0]).read_text().splitlines()), 4)
            proc, _, outs_annot, _ = w.run_rule("ervmap_annotate", cfg)
            self.assertEqual(proc.returncode, 0, proc.stderr + proc.stdout)
            annot_lines = Path(outs_annot[0]).read_text().splitlines()
            self.assertEqual(len(annot_lines), 5)
            by_id = {l.split("\t")[0]: l.split("\t") for l in annot_lines[1:]}
            self.assertEqual(by_id["5803"][5:10],
                             ["MER41-int", "ERV1", "internal", "2400", "3"])
            self.assertEqual(by_id["5804"][5:10],
                             ["HERVK-int", "ERVK", "internal", "2900", "3"])
            self.assertEqual(by_id["5807"][5:10],
                             ["LTR57-int", "ERVL", "internal", "1500", "2"])
            # equal overlap tie between MLT1A0 and MLT1A1 resolved by subfamily
            self.assertEqual(by_id["5808"][5:10],
                             ["MLT1A1", "ERVL-MaLR", "ltr", "300", "2"])

            # ervmap_normalize rule shell: raw bedtools coverage -> locus table
            _, norm_ins, norm_outs, _ = H.render_rule("ervmap_normalize", cfg)
            w.write(Path(norm_ins[0]),
                    "chr1\t1450\t4550\t5803\t500\t+\t7\n"
                    "chr1\t5950\t9550\t5804\t500\t-\t3\n"
                    "chr2\t650\t2600\t5807\t500\t+\t0\n"
                    "chr2\t3950\t4650\t5808\t500\t+\t2\n")
            proc, _, _, _ = w.run_rule("ervmap_normalize", cfg)
            self.assertEqual(proc.returncode, 0, proc.stderr + proc.stdout)
            norm = [l.split("\t") for l in
                    Path(norm_outs[0]).read_text().splitlines()[1:]]
            self.assertEqual(len(norm), 4)
            self.assertEqual(norm[0][0], "ERVmap_5803")
            self.assertEqual(norm[0][5:8], ["MER41-int", "ERV1", "7"])
            self.assertEqual(norm[3][0], "ERVmap_5808")
            self.assertEqual(norm[3][5:8], ["MLT1A1", "ERVL-MaLR", "2"])

            # contig-name mismatch guard: stale output removed, check fails
            bed_text = (REF / "ERVmap.bed").read_text()
            bad_bed = w.root / "ervmap_noprefix.bed"
            bad_bed.write_text("\n".join(
                "\t".join(line.split("\t")[1:])
                for line in bed_text.splitlines()) + "\n")
            cfg_bad = dict(cfg, ervmap_bed=str(bad_bed))
            w.write(Path(outs_sorted[0]), "STALE\n")
            proc, _, _, log = w.run_rule("ervmap_bed_sorted", cfg_bad)
            self.assertNotEqual(proc.returncode, 0)
            self.assertFalse(Path(outs_sorted[0]).exists())
            self.assertIn("contig names do not match",
                          Path(log).read_text())

    def test_aggregate_rule_shells_execute_and_write_products(self):
        with H.StubWorld() as w:
            cfg = w.config()
            _, ins, outs, _ = H.render_rule("aggregate_sample", cfg)
            w.write(Path(ins[5]),
                    "locus_id\tsubfamily\tfamily\trep_class\tregion_type\tchr\tstart\tend\tstrand\tmilli_div\n"
                    "MER41-int__chr1_1_2_+\tMER41-int\tERV1\tLTR\tinternal\tchr1\t1\t2\t+\t52\n")
            w.write(Path(ins[6]),
                    "ervmap_id\tchr\tstart\tend\tstrand\tsubfamily\tfamily\tregion_type\toverlap_bp\tn_candidates\n"
                    "prov1\tchr1\t1\t2\t+\tMER41-int\tERV1\tinternal\t1\t1\n")
            w.write(Path(ins[0]),
                    "transcript\tlocus\tcount\n"
                    "MER41-int__chr1_1_2_+\tMER41-int__chr1_1_2_+\t10\n")
            w.write(Path(ins[1]),
                    'Geneid\tSample\n'
                    '"MER41-int__chr1_1_2_+:ERV1:LTR"\t4\n')
            header = "\t".join(str(i) for i in range(18))
            fields = [""] * 18
            fields[3] = "chr1|1|2|MER41-int:ERV1:LTR|52|+"
            fields[15] = "6"
            w.write(Path(ins[2]), header + "\n" + "\t".join(fields) + "\n")
            w.write(Path(ins[3]),
                    "chrom\tstart\tTE\tstrand\tlength\tcpms\ttot_counts\n"
                    "chr1\t1\tMER41-int:ERV1:LTR\t+\t2\t1.0\t6\n")
            w.write(Path(ins[4]),
                    "locus_id\tchr\tstart\tend\tstrand\tsubfamily\tfamily\tcount\n"
                    "ERVmap_prov1\tchr1\t1\t2\t+\tMER41-int\tERV1\t2\n")
            w.write(Path(outs[0]), "STALE\n")
            proc, _, _, _ = w.run_rule("aggregate_sample", cfg)
            self.assertEqual(proc.returncode, 0, proc.stderr + proc.stdout)
            long_rows = list(csv.DictReader(
                gzip.open(outs[0], "rt"), delimiter="\t"))
            self.assertEqual(len(long_rows), 8)
            self.assertEqual({r["tool"] for r in long_rows},
                             {"telescope", "tetranscripts", "squire", "ervmap"})
            ev_locus = [r for r in long_rows
                        if r["tool"] == "ervmap" and r["level"] == "locus"]
            self.assertEqual(len(ev_locus), 1)
            self.assertEqual(ev_locus[0]["feature"], "ERVmap_prov1")
            self.assertEqual(ev_locus[0]["count"], "2.0")
            self.assertEqual(ev_locus[0]["region_type"], "provirus")
            self.assertEqual(ev_locus[0]["milli_div"], "")
            # Fragment-level ltr/internal filters exclude proviruses by design;
            # retaining them requires selecting `provirus` explicitly.
            ltr_internal_loci = [r for r in long_rows
                                 if r["level"] == "locus"
                                 and r["region_type"] in {"ltr", "internal"}]
            self.assertEqual({r["tool"] for r in ltr_internal_loci},
                             {"telescope", "tetranscripts", "squire"})
            provirus_loci = [r for r in long_rows
                             if r["region_type"] == "provirus"]
            self.assertEqual(
                [(r["tool"], r["feature"], r["count"])
                 for r in provirus_loci],
                [("ervmap", "ERVmap_prov1", "2.0")])
            rmsk_locus = next(r for r in long_rows
                              if r["tool"] == "telescope"
                              and r["level"] == "locus")
            self.assertEqual(rmsk_locus["feature"], "MER41-int__chr1_1_2_+")
            self.assertEqual(rmsk_locus["count"], "10.0")
            self.assertEqual(rmsk_locus["region_type"], "internal")
            self.assertEqual(rmsk_locus["milli_div"], "52")
            ev_sub = [r for r in long_rows
                      if r["tool"] == "ervmap" and r["level"] == "subfamily"]
            self.assertEqual(
                [(r["feature"], r["count"], r["region_type"]) for r in ev_sub],
                [("MER41-int", "2.0", "internal")])

            # Removed cohort/sample entries left in per_sample must not enter
            # the merged products and are cleaned up by merge_expression.py.
            per = Path(cfg["out_dir"]) / "aggregate" / "per_sample"
            stale_files = [
                per / "cohort_b" / "sample_02.long.tsv.gz",
                per / "cohort_removed" / "sample_01.long.tsv.gz",
            ]
            for stale in stale_files:
                w.write(stale, "STALE\n")
            cfg_merge = dict(cfg, aggregate_samples="cohort_a/sample_01",
                             samples_list="sample_01")
            _, mins, mouts, mlog = H.render_rule("merge_aggregate", cfg_merge)
            self.assertEqual(mins, [])
            for path in mouts:
                w.write(Path(path), "STALE\n")
            shell, _, _, _ = H.render_rule("merge_aggregate", cfg_merge)
            self.assertIn('--manifest "cohort_a/sample_01"', shell)
            self.assertIn('--active-samples "sample_01"', shell)
            proc, _, _, _ = w.run_rule("merge_aggregate", cfg_merge)
            self.assertEqual(proc.returncode, 0, proc.stderr + proc.stdout)
            for path in mouts:
                self.assertGreater(Path(path).stat().st_size, 0, path)
            for stale in stale_files:
                self.assertFalse(stale.exists(), stale)
            self.assertFalse((per / "cohort_b").exists())
            self.assertFalse((per / "cohort_removed").exists())
            with open(mouts[1]) as fh:
                qc = list(csv.DictReader(fh, delimiter="\t"))
            self.assertEqual(len(qc), 4)
            self.assertEqual({(r["cohort"], r["sample"]) for r in qc},
                             {("cohort_a", "sample_01")})
            self.assertTrue(all(r["flag"] == "LOW_COUNTS" for r in qc))
            evidence = list(csv.DictReader(
                gzip.open(mouts[2], "rt"), delimiter="\t"))
            self.assertEqual(len(evidence), 1)
            self.assertEqual(evidence[0]["subfamily"], "MER41-int")
            self.assertEqual(evidence[0]["region_type"], "internal")
            self.assertEqual(evidence[0]["n_tools_support"], "3")
            self.assertEqual(evidence[0]["ervmap_support"], "1")


if __name__ == "__main__":
    unittest.main(verbosity=2)
