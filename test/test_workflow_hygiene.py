#!/usr/bin/env python3
"""Offline hygiene checks for the default workflow path.

Pins the invariants that are easy to regress without a full run:

  * per-sample scratch directories under `_tmp/` carry both {group} and
    {sample}, so repeating a sample name across cohorts cannot collide on
    `rm -rf`/reuse;
  * per-sample outputs and logs carry {group} too;
  * SQuIRE's fetch folder is per sample (no shared symlink overwrite race);
  * `squire_read_length` matches the actual base length of the fixture FASTQs;
  * multi-command rule shells use `set -eo pipefail`, so a failed guard or
    upstream command cannot be masked by a later successful one;
  * metadata/README agree on the live-verified state and chosen fixture read
    length.

Usage: python3 test/test_workflow_hygiene.py
"""
import gzip
import json
import re
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
MAIN = ROOT / "main.oxoflow"
README = ROOT / "README.md"
METADATA = ROOT / "metadata.json"
MODULES = ROOT / "modules"

STRICT_RULES = {
    "star_align_pe",
    "star_align_se",
    "ervmap_star_pe",
    "ervmap_star_se",
    "ervmap_bed_sorted",
    "ervmap_count",
    "samtools_sort",
    "tetranscripts_count",
    "telescope_assign",
    "squire_count",
}


def oxoflow_files():
    return [MAIN] + sorted(
        p for p in MODULES.glob("*.oxoflow") if not p.name.startswith("._")
    )


def rule_blocks(path):
    text = path.read_text()
    for block in re.split(r"(?=^\[\[rules\]\])", text, flags=re.MULTILINE):
        match = re.search(r'^name\s*=\s*"([^"]+)"', block, re.MULTILINE)
        if match:
            yield match.group(1), block


def config_int(key):
    match = re.search(rf'^{key}\s*=\s*(\d+)', MAIN.read_text(), re.MULTILINE)
    if not match:
        raise AssertionError(f"{key} not found in main.oxoflow")
    return int(match.group(1))


class WorkflowHygieneTest(unittest.TestCase):
    def test_tmp_scratch_paths_are_group_scoped(self):
        offenders = []
        for path in oxoflow_files():
            for lineno, line in enumerate(path.read_text().splitlines(), 1):
                stripped = line.strip()
                if stripped.startswith("#"):
                    continue
                for match in re.finditer(r"_tmp/([A-Za-z0-9_{}.*\-]+)", line):
                    child = match.group(1)
                    if "{group}" not in child or "{sample}" not in child:
                        offenders.append(f"{path.relative_to(ROOT)}:{lineno}: {child}")
                if re.search(r"(?<![A-Za-z0-9_])TMP=", line):
                    if "{group}" not in line or "{sample}" not in line:
                        offenders.append(f"{path.relative_to(ROOT)}:{lineno}: {line.strip()}")
        self.assertEqual(offenders, [], "ungrouped per-sample scratch path(s)")

    def test_per_sample_outputs_and_logs_are_group_scoped(self):
        offenders = []
        for path in oxoflow_files():
            text = path.read_text()
            for kind, body in re.findall(
                    r"^(output)\s*=\s*\[(.*?)\]", text, re.MULTILINE | re.DOTALL):
                for literal in re.findall(r'"([^"]+)"', body):
                    if "{sample}" in literal and "{group}" not in literal:
                        offenders.append(f"{path.relative_to(ROOT)} output: {literal}")
            for kind, literal in re.findall(
                    r'^(log)\s*=\s*"([^"]+)"', text, re.MULTILINE):
                if "{sample}" in literal and "{group}" not in literal:
                    offenders.append(f"{path.relative_to(ROOT)} log: {literal}")
        self.assertEqual(offenders, [], "per-sample output/log without {group}")

    def test_squire_fetch_folder_is_per_sample(self):
        text = (MODULES / "squire.oxoflow").read_text()
        self.assertIn('--fetch_folder "$FETCH"', text)
        fetch_line = next((line for line in text.splitlines()
                           if line.strip().startswith("FETCH=")), "")
        self.assertIn("{group}", fetch_line)
        self.assertIn("{sample}", fetch_line)
        self.assertIn("{config.squire_build}.gtf", text)
        self.assertNotIn("{config.out_dir}/reference", text,
                         "SQuIRE must not stage into the shared reference dir")

    def test_read_length_matches_fixture_reads(self):
        read_length = config_int("squire_read_length")
        fastqs = sorted((ROOT / "test" / "fixtures" / "raw").glob("*.fastq.gz"))
        self.assertTrue(fastqs, "fixture FASTQs missing")
        lengths = set()
        for path in fastqs:
            with gzip.open(path, "rt") as fh:
                while True:
                    header = fh.readline()
                    if not header:
                        break
                    seq = fh.readline().strip()
                    fh.readline()
                    fh.readline()
                    lengths.add(len(seq))
        self.assertEqual(lengths, {read_length},
                         "squire_read_length must match the fixture read length")
        readme = README.read_text()
        self.assertIn(f"squire_read_length = {read_length}", readme)
        self.assertIn("100 bp", readme)

    def test_multi_command_rules_use_strict_shell_mode(self):
        found = {}
        for path in oxoflow_files():
            for name, block in rule_blocks(path):
                found.setdefault(name, block)
        missing = []
        for name in sorted(STRICT_RULES):
            block = found.get(name)
            if block is None:
                missing.append(f"{name}: rule missing")
            elif "set -eo pipefail" not in block:
                missing.append(f"{name}: no set -eo pipefail")
        self.assertEqual(missing, [])

    def test_metadata_and_readme_agree_on_live_verification(self):
        metadata = json.loads(METADATA.read_text())
        self.assertIn(metadata.get("rating"),
                      {"live-verified", "verified", "dry-run-verified", "community"})
        self.assertEqual(metadata.get("rating"), "live-verified")
        readme = README.read_text()
        self.assertNotIn("The full DAG has not been run end-to-end", readme)
        self.assertIn("Live verification", readme)
        self.assertIn("evidence/oxo-flow-erv/evidence/live/", readme)


if __name__ == "__main__":
    unittest.main(verbosity=2)
