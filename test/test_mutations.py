#!/usr/bin/env python3
"""Revert-sensitivity (mutation) checks for the audit tests.

Each case copies the repository to a temporary directory, reverts one specific
fix, and runs the focused test that is supposed to catch that regression.  The
test must fail semantically (unittest FAILED, not a SyntaxError/ImportError).
This proves the tests are sensitive to the fixed behaviour rather than merely
passing on the current tree.

Usage: python3 test/test_mutations.py
"""
import shutil
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]

MUTATIONS = [
    {
        "name": "env_pin_squire_stringtie_unpinned",
        "path": "envs/squire.yaml",
        "old": "  - stringtie=1.3.3b",
        "new": "  - stringtie",
        "module": "test_env_pins.py",
        "selector": "EnvPinStaticTest.test_squire_env_pins_stringtie_six_python_closure",
    },
    {
        "name": "region_classifier_suffix_only",
        "path": "scripts/region_type.py",
        "old": '_INTERNAL_RE = re.compile(\n'
               '    r"[_\\-](?:[iI][nN][tT]|[iI])(?:[_\\-][A-Za-z0-9]{1,4})?$"\n'
               ')',
        "new": '_INTERNAL_RE = re.compile(r"-int$")',
        "module": "test_scripts_behavior.py",
        "selector": "RegionAndCleanTest.test_build_locus_broad_fixture_region_labels_and_filters",
    },
    {
        "name": "ervmap_reads_raw_fastq",
        "path": "modules/ervmap.oxoflow",
        "old": '"{config.out_dir}/fastp/{group}/{sample}/{sample}.trim.R1.fastq.gz",',
        "new": '"{config.reads_dir}/{sample}_1.fastq.gz",',
        "replace_all": True,
        "module": "test_workflow_hygiene.py",
        "selector": "WorkflowHygieneTest.test_ervmap_and_other_tools_receive_fastp_trimmed_reads",
    },
    {
        "name": "telescope_exit_trap_removed",
        "path": "modules/telescope.oxoflow",
        "old": "trap cleanup EXIT",
        "new": "# trap cleanup EXIT (mutation)",
        "module": "test_rules_execution.py",
        "selector": "RulesExecutionTest.test_telescope_success_rerun_and_failure_cleanup",
    },
    {
        "name": "squire_build_accepts_hg19",
        "path": "scripts/make_squire_clean.py",
        "old": 'SUPPORTED_BUILDS = ("hg38",)',
        "new": 'SUPPORTED_BUILDS = ("hg38", "hg19")',
        "module": "test_scripts_behavior.py",
        "selector": "RegionAndCleanTest.test_make_squire_clean_build_supported_and_rejected",
    },
    {
        "name": "merge_counts_ervmap_in_n_tools",
        "path": "scripts/merge_expression.py",
        "old": 'rmsk_tools = {"telescope", "tetranscripts", "squire"}',
        "new": 'rmsk_tools = {"telescope", "tetranscripts", "squire", "ervmap"}',
        "module": "test_scripts_behavior.py",
        "selector": "AggregateAndMergeTest.test_merge_expected_tools_qc_flags_and_min_count",
    },
    {
        "name": "aggregate_squire_non_erv_not_filtered",
        "path": "scripts/aggregate_expression.py",
        "old": "            if sf not in erv_subfamilies:",
        "new": "            if False:  # mutation: keep non-ERV rows",
        "module": "test_scripts_behavior.py",
        "selector": "AggregateAndMergeTest.test_aggregate_branches_and_numeric_counts",
    },
    {
        "name": "squire_pip_closure_pin_removed",
        "path": "envs/squire.yaml",
        "old": "  - cryptography==2.8\n",
        "new": "",
        "module": "test_env_pins.py",
        "selector": "EnvPinStaticTest.test_squire_env_pins_stringtie_six_python_closure",
    },
    {
        "name": "squire_pip_requirement_pin_removed",
        "path": "envs/squire.yaml",
        "old": "      - cryptography==2.8\n",
        "new": "",
        "module": "test_env_pins.py",
        "selector": "EnvPinStaticTest.test_squire_env_pins_stringtie_six_python_closure",
    },
    {
        "name": "squire_pip_commit_mutable",
        "path": "envs/squire.yaml",
        "old": "@885bf4d39cdb98c13036a9019bad12c52f4fd790",
        "new": "@main",
        "module": "test_env_pins.py",
        "selector": "EnvPinStaticTest.test_all_env_specs_have_exact_pins",
    },
    {
        "name": "aggregate_manifest_and_stale_cleanup_removed",
        "path": "scripts/merge_expression.py",
        "old": (
            "allowed = expected_set\n"
            "removed = []\n"
            "for stale in sorted(glob.glob(os.path.join(per_dir_abs, \"*\", \"*.long.tsv.gz\"))):\n"
            "    if os.path.normpath(stale) not in allowed:\n"
            "        os.unlink(stale)\n"
            "        removed.append(stale)\n"
            "if os.path.isdir(per_dir_abs):\n"
            "    for group_dir in sorted(glob.glob(os.path.join(per_dir_abs, \"*\"))):\n"
            "        if os.path.isdir(group_dir) and not os.listdir(group_dir):\n"
            "            os.rmdir(group_dir)\n"
            "\n"
            "files = [expected_paths[entry] for entry in entries]\n"
        ),
        "new": (
            "allowed = set()\n"
            "removed = []\n"
            "files = sorted(glob.glob(os.path.join(per_dir_abs, \"*\", \"*.long.tsv.gz\")))\n"
        ),
        "module": "test_aggregate.py",
        "selector": "AggregateSchemaTest.test_removed_sample_and_group_rerun_excludes_and_cleans_stale",
    },
    {
        "name": "build_locus_ignores_fasta_contig_order",
        "path": "scripts/build_locus_from_rmsk.py",
        "old": "    if contig_rank is None:\n        return (chrom, start, end, rep, strand)",
        "new": "    if contig_rank is None or True:\n        return (chrom, start, end, rep, strand)",
        "module": "test_scripts_behavior.py",
        "selector": "RegionAndCleanTest.test_build_locus_uses_fasta_contig_order_not_lexicographic",
    },
    {
        "name": "samtools_sort_memory_product",
        "path": "modules/alignment.oxoflow",
        "old": "-@ {threads} -m 512M",
        "new": "-@ {threads} -m 2G",
        "module": "test_workflow_hygiene.py",
        "selector": "WorkflowHygieneTest.test_rule_memory_products_fit_allocations",
    },
    {
        "name": "ervmap_region_type_blank",
        "path": "scripts/aggregate_expression.py",
        "old": 'add("ervmap", "locus", r["locus_id"], "provirus", cnt)',
        "new": 'add("ervmap", "locus", r["locus_id"], "", cnt)',
        "module": "test_scripts_behavior.py",
        "selector": "AggregateAndMergeTest.test_aggregate_branches_and_numeric_counts",
    },
    {
        "name": "featurecounts_drop_multi_overlap_flag",
        "path": "modules/alignment.oxoflow",
        "old": "-O -s 0",
        "new": "-s 0",
        "replace_all": True,
        "module": "test_workflow_hygiene.py",
        "selector": "WorkflowHygieneTest.test_accepted_featurecounts_overlap_warning_is_documented",
    },
    {
        "name": "ervmap_region_type_doc_baseline",
        "path": "README.md",
        "old": "`region_type` is `provirus`",
        "new": "`region_type` is empty",
        "module": "test_workflow_hygiene.py",
        "selector": "WorkflowHygieneTest.test_ervmap_region_type_and_milli_div_documented",
    },
    {
        "name": "ervmap_ltr_filter_false_claim",
        "path": "README.md",
        "old": "therefore still exclude ERVmap locus rows, just as they excluded the upstream",
        "new": "so the label keeps proviruses from being silently dropped by `ltr`/`internal` filters (unlike the upstream",
        "module": "test_workflow_hygiene.py",
        "selector": "WorkflowHygieneTest.test_ervmap_region_type_and_milli_div_documented",
    },
    {
        "name": "ervmap_milli_div_doc_removed",
        "path": "README.md",
        "old": "`milli_div` is also\nempty for those rows:",
        "new": "`milli_div` is filled\nfor those rows:",
        "module": "test_workflow_hygiene.py",
        "selector": "WorkflowHygieneTest.test_ervmap_region_type_and_milli_div_documented",
    },
    {
        "name": "featurecounts_ambiguity_doc_wrong_mechanism",
        "path": "README.md",
        "old": "without `-O`, featureCounts reports reads overlapping more than one\n  gene as `Unassigned_Ambiguity` and counts them for neither gene.",
        "new": "without it, the same-strand lncRNA AP002990.1 consumes the reads of the fully overlapping EEF1G gene.",
        "module": "test_workflow_hygiene.py",
        "selector": "WorkflowHygieneTest.test_accepted_featurecounts_overlap_warning_is_documented",
    },
    {
        "name": "readme_chroms_pipe_unescaped",
        "path": "README.md",
        "old": "| `chroms` | `\"^chr([0-9]+\\|X\\|Y)$\"` |",
        "new": "| `chroms` | `\"^chr([0-9]+|X|Y)$\"` |",
        "module": "test_workflow_hygiene.py",
        "selector": "WorkflowHygieneTest.test_readme_markdown_tables_are_well_formed",
    },
    {
        "name": "reference_builder_output_fixture_hardcoded",
        "path": "main.oxoflow",
        "old": 'output = "{config.star_index_dir}/genomeParameters.txt"',
        "new": 'output = "test/fixtures/reference/STAR_index/genomeParameters.txt"',
        "module": "test_workflow_hygiene.py",
        "selector": "WorkflowHygieneTest.test_reference_builder_follows_config_and_sentinel_is_documented",
    },
    {
        "name": "readme_prebuild_sentinel_claim_reverted",
        "path": "README.md",
        "old": "builder is skipped automatically",
        "new": "builder still runs unless the [[references]] output is edited",
        "module": "test_workflow_hygiene.py",
        "selector": "WorkflowHygieneTest.test_reference_builder_follows_config_and_sentinel_is_documented",
    },
    {
        "name": "readme_reference_example_missing_config_key",
        "path": "README.md",
        "old": "   star_genome_sa_index_nbases = 14\n",
        "new": "",
        "module": "test_workflow_hygiene.py",
        "selector": "WorkflowHygieneTest.test_readme_reference_example_is_complete_and_consistent",
    },
    {
        "name": "readme_reference_example_overhang_mismatch",
        "path": "README.md",
        "old": "   star_sjdb_overhang = 149        # 150 bp reads: read length - 1",
        "new": "   star_sjdb_overhang = 148        # 150 bp reads: read length - 1",
        "module": "test_workflow_hygiene.py",
        "selector": "WorkflowHygieneTest.test_readme_reference_example_is_complete_and_consistent",
    },
    {
        "name": "aggregate_manifest_config_drift",
        "path": "main.oxoflow",
        "old": 'aggregate_samples = "cohort_a/sample_01,cohort_b/sample_02"',
        "new": 'aggregate_samples = "cohort_a/sample_01"',
        "module": "test_workflow_hygiene.py",
        "selector": "WorkflowHygieneTest.test_aggregate_manifest_matches_sample_groups",
    },
    {
        "name": "builder_runthreadn_hardcoded",
        "path": "main.oxoflow",
        "old": "--runThreadN {config.star_build_threads}",
        "new": "--runThreadN 8",
        "module": "test_workflow_hygiene.py",
        "selector": "WorkflowHygieneTest.test_reference_builder_follows_config_and_sentinel_is_documented",
    },
    {
        "name": "readme_builder_threads_sched_only_doc_reverted",
        "path": "README.md",
        "old": (
            "STAR's real `--runThreadN` comes from\n"
            "   `star_build_threads` (default 8). The `[[references]]` `threads` / `memory`\n"
            "   (default 8 / 16G) are the scheduler resource request only — they do not\n"
            "   change the STAR command"),
        "new": (
            "edit its `threads` / `memory` (default 8 / 16G)\n"
            "   only if you want different builder resources"),
        "module": "test_workflow_hygiene.py",
        "selector": "WorkflowHygieneTest.test_reference_builder_follows_config_and_sentinel_is_documented",
    },
    {
        "name": "metadata_engine_declares_runtime_not_upstream",
        "path": "metadata.json",
        "old": '"engine": "snakemake",',
        "new": '"engine": "oxo-flow",',
        "module": "test_workflow_hygiene.py",
        "selector": "WorkflowHygieneTest.test_metadata_engine_contract",
    },
]


class MutationSensitivityTest(unittest.TestCase):
    def test_focused_tests_fail_when_each_fix_is_reverted(self):
        ignore = shutil.ignore_patterns(
            ".git", "results", "__pycache__", "*.pyc", ".oxo-flow",
            "STAR_index", "*.fai")
        for case in MUTATIONS:
            with self.subTest(case["name"]):
                with tempfile.TemporaryDirectory() as tmp:
                    copy = Path(tmp) / "repo"
                    shutil.copytree(ROOT, copy, ignore=ignore)
                    target = copy / case["path"]
                    text = target.read_text()
                    self.assertIn(case["old"], text,
                                  f"mutation anchor missing in {case['path']}")
                    if case.get("replace_all"):
                        mutated = text.replace(case["old"], case["new"])
                    else:
                        mutated = text.replace(case["old"], case["new"], 1)
                    self.assertNotEqual(mutated, text)
                    target.write_text(mutated)
                    proc = subprocess.run(
                        [sys.executable, str(copy / "test" / case["module"]),
                         case["selector"]],
                        cwd=str(copy), capture_output=True, text=True, timeout=120)
                    output = proc.stdout + proc.stderr
                    self.assertNotEqual(
                        proc.returncode, 0,
                        f"{case['name']} was not caught by {case['selector']}:\n{output}")
                    self.assertIn("FAILED", output, output[-800:])
                    self.assertNotIn("SyntaxError", output)
                    self.assertNotIn("ImportError", output)


if __name__ == "__main__":
    unittest.main(verbosity=2)
