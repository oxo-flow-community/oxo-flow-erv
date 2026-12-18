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
