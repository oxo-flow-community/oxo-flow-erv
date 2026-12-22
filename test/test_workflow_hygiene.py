#!/usr/bin/env python3
"""Offline hygiene checks for the workflow.

Pins the invariants that are easy to regress without a full run:

  * per-sample scratch directories under `_tmp/` carry both {group} and
    {sample}, so repeating a sample name across cohorts cannot collide on
    `rm -rf`/reuse;
  * per-sample outputs and logs carry {group} too;
  * SQuIRE's fetch folder is per sample and the build label is fixed to hg38
    everywhere (no squire_build knob, no hg38/hg19 filename mismatch);
  * `squire_read_length` matches the actual base length of the fixture FASTQs;
  * every rule shell uses strict `set -euo pipefail`, and scratch-using rules
    clean up through an EXIT trap without deleting declared outputs;
  * the four quantification tools all receive the same fastp-trimmed read set
    (ERVmap via its own STAR alignment, the other three via the shared BAM);
  * every rule resolves to a conda environment spec and no rule shell still
    calls a container runtime (full conda conversion);
  * `config.aggregate_samples` matches `[[sample_groups]]`, and
    `merge_aggregate` passes the manifest plus active samples instead of
    globbing per-sample tables;
  * both locus-builder rules consume the FASTA index for contig ordering;
  * metadata/README agree on the live-verified state and chosen fixture read
    length.

Usage: python3 test/test_workflow_hygiene.py
"""
import gzip
import json
import re
import shlex
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
MAIN = ROOT / "main.oxoflow"
README = ROOT / "README.md"
METADATA = ROOT / "metadata.json"
MODULES = ROOT / "modules"
SCRATCH_RULES = {"telescope_assign", "tetranscripts_count", "squire_count",
                 "samtools_sort", "ervmap_star_pe", "ervmap_star_se"}


def oxoflow_files():
    return [MAIN] + sorted(
        p for p in MODULES.glob("*.oxoflow") if not p.name.startswith("._")
    )


def rule_blocks(path):
    text = path.read_text()
    parts = re.split(r"^\[\[rules\]\]", text, flags=re.MULTILINE)
    for part in parts[1:]:
        block = "[[rules]]" + part
        match = re.search(r'^name\s*=\s*"([^"]+)"', block, re.MULTILINE)
        if match:
            yield match.group(1), block


def all_rules():
    found = {}
    for path in oxoflow_files():
        for name, block in rule_blocks(path):
            found[name] = (path, block)
    return found


def rule_shell(block):
    match = re.search(r'^shell\s*=\s*"""(.*?)"""', block, re.MULTILINE | re.DOTALL)
    return match.group(1) if match else ""


def rule_list(block, key):
    match = re.search(rf"^{key}\s*=\s*\[(.*?)\]", block, re.MULTILINE | re.DOTALL)
    if not match:
        return []
    return re.findall(r'"([^"]+)"', match.group(1))


def strip_shell_comments(shell):
    """Drop shell comments outside quotes, preserving executable text."""
    lines = []
    quote = None
    escaped = False
    for line in shell.splitlines():
        out = []
        for i, ch in enumerate(line):
            if escaped:
                out.append(ch)
                escaped = False
            elif quote == "'":
                out.append(ch)
                if ch == "'":
                    quote = None
            elif ch == "\\" and quote != "'":
                out.append(ch)
                escaped = True
            elif quote:
                out.append(ch)
                if ch == quote:
                    quote = None
            elif ch in ("'", '"'):
                quote = ch
                out.append(ch)
            elif ch == "#" and (i == 0 or line[i - 1].isspace()):
                break
            else:
                out.append(ch)
        lines.append("".join(out))
    return "\n".join(lines)


def shell_commands(shell):
    """Return tokenized executable commands, ignoring shell comments."""
    text = strip_shell_comments(shell).replace("\\\n", " ")
    commands = []
    for line in text.splitlines():
        line = line.strip()
        if not line:
            continue
        try:
            tokens = shlex.split(line)
        except ValueError:
            continue
        if tokens:
            commands.append(tokens)
    return commands


def config_int(key):
    match = re.search(rf'^{key}\s*=\s*(\d+)', MAIN.read_text(), re.MULTILINE)
    if not match:
        raise AssertionError(f"{key} not found in main.oxoflow")
    return int(match.group(1))


def parse_sample_groups():
    """Return [[sample_groups]] as [(group, [samples])] in declaration order."""
    groups = []
    current = None
    for line in MAIN.read_text().splitlines():
        s = line.strip()
        if s == "[[sample_groups]]":
            if current is not None:
                groups.append(tuple(current))
            current = [None, None]
            continue
        if s.startswith("[") and s.endswith("]"):
            if current is not None:
                groups.append(tuple(current))
                current = None
            continue
        if current is None:
            continue
        m = re.match(r'^name\s*=\s*"([^"]+)"', s)
        if m:
            current[0] = m.group(1)
            continue
        m = re.match(r'^samples\s*=\s*\[(.*)\]', s)
        if m:
            current[1] = re.findall(r'"([^"]+)"', m.group(1))
    if current is not None:
        groups.append(tuple(current))
    return groups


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

    def test_squire_build_is_fixed_and_named_consistently(self):
        main_text = MAIN.read_text()
        self.assertNotRegex(main_text, r"(?m)^\s*squire_build\s*=",
                            "squire_build must not be a config knob")
        self.assertIn('genome_build = "hg38"', main_text,
                      "the workflow build must stay hg38 with SQuIRE fixed to hg38")
        for path in oxoflow_files():
            self.assertNotIn("{config.squire_build}", path.read_text(),
                             f"{path.name} still references a squire_build config key")

        rules = all_rules()
        ann_block = rules["squire_clean_folder"][1]
        self.assertEqual(
            rule_list(ann_block, "output"),
            ["{config.out_dir}/annotation/squire_clean/hg38_all.bed",
             "{config.out_dir}/annotation/squire_clean/hg38_all_copies.txt"],
        )
        self.assertIn("make_squire_clean.py", rule_shell(ann_block))
        self.assertIn(" hg38 2>", rule_shell(ann_block))

        sq_block = rules["squire_count"][1]
        self.assertIn("{config.out_dir}/annotation/squire_clean/hg38_all.bed",
                      rule_list(sq_block, "input"))
        self.assertIn("{config.out_dir}/annotation/squire_clean/hg38_all_copies.txt",
                      rule_list(sq_block, "input"))
        shell = rule_shell(sq_block)
        self.assertIn('"$FETCH/hg38.gtf"', shell)
        self.assertIn("--build hg38", shell)
        self.assertNotIn("--build {", shell)

    def test_squire_fetch_folder_is_per_sample(self):
        text = (MODULES / "squire.oxoflow").read_text()
        self.assertIn('--fetch_folder "$FETCH"', text)
        out_line = next((line for line in text.splitlines()
                         if line.strip().startswith("OUT=")), "")
        self.assertIn("{group}", out_line)
        self.assertIn("{sample}", out_line)
        self.assertIn('FETCH="$OUT/fetch"', text)
        self.assertIn("hg38.gtf", text)
        self.assertNotIn("{config.out_dir}/reference", text,
                         "SQuIRE must not stage into the shared reference dir")

    def test_aggregate_manifest_matches_sample_groups(self):
        match = re.search(r'^aggregate_samples\s*=\s*"([^"]+)"', MAIN.read_text(),
                          re.MULTILINE)
        self.assertIsNotNone(match, "config.aggregate_samples missing")
        manifest = [entry.strip() for entry in match.group(1).split(",")]
        expected = [f"{group}/{sample}"
                    for group, samples in parse_sample_groups()
                    for sample in samples]
        self.assertEqual(manifest, expected,
                         "config.aggregate_samples drifted from [[sample_groups]]")
        rules = all_rules()
        block = rules["merge_aggregate"][1]
        self.assertEqual(rule_list(block, "input"), [],
                         "merge_aggregate must not glob/declare per-sample inputs")
        shell = rule_shell(block)
        for needle in ('--manifest "{config.aggregate_samples}"',
                       '--active-samples "{config.samples_list}"'):
            self.assertIn(needle, shell)
        self.assertNotIn("per_sample/*", shell)

    def test_annotation_locus_rules_sort_by_fasta_contig_index(self):
        rules = all_rules()
        fai = "{config.out_dir}/reference/genome.fa.fai"
        for name in ("build_locus_gtf", "build_full_locus_map"):
            block = rules[name][1]
            self.assertIn(fai, rule_list(block, "input"),
                          f"{name} must depend on the genome FASTA index")
            self.assertIn("{input[1]}", rule_shell(block),
                          f"{name} must pass the FASTA index to the builder")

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

    def test_all_rules_use_strict_shell_mode(self):
        missing = []
        rules = all_rules()
        for name, (_path, block) in sorted(rules.items()):
            if "set -euo pipefail" not in rule_shell(block):
                missing.append(name)
        self.assertEqual(missing, [], "rules without set -euo pipefail")

    def test_scratch_rules_clean_up_with_exit_trap_without_deleting_outputs(self):
        rules = all_rules()
        for name in sorted(SCRATCH_RULES):
            shell = rule_shell(rules[name][1])
            self.assertIn("trap cleanup EXIT", shell, f"{name}: no EXIT trap")
            match = re.search(r"cleanup\(\)\s*\{(.*?)\}", shell, re.DOTALL)
            self.assertIsNotNone(match, f"{name}: no cleanup function")
            body = match.group(1)
            self.assertIn("TMP", body, f"{name}: cleanup does not remove scratch")
            self.assertNotRegex(body, r"\{output\[\d+\]\}",
                                f"{name}: cleanup must not delete declared outputs")

    def test_rule_memory_products_fit_allocations(self):
        """samtools sort must not request more RAM than the rule allocates.

        Regression guard for SCI-SORT-THREADS-MEM-PRODUCT: upstream ran
        -@ 8 -m 2G (16 GB) inside an 8 GB rule, which OOMs under a cgroup.
        """
        block = all_rules()["samtools_sort"][1]
        shell = rule_shell(block)
        # Inspect the executable command, not the explanatory comment above it.
        cmd = next(line for line in shell.splitlines()
                   if line.strip().startswith("samtools sort "))
        m = re.search(r"\bsamtools sort\b.*?-m\s+(\d+)([MG])", cmd)
        self.assertIsNotNone(m, "samtools sort must declare -m")
        per_thread_mb = int(m.group(1)) * (1024 if m.group(2) == "G" else 1)
        self.assertRegex(cmd, r"-@\s+\{threads\}",
                         "samtools sort must use the rule's {threads}")
        resources = re.search(r"\[rules\.resources\](.*?)(?=\n\[|\Z)",
                              block, re.DOTALL)
        self.assertIsNotNone(resources)
        threads = int(re.search(r"threads\s*=\s*(\d+)",
                                resources.group(1)).group(1))
        mem = re.search(r'memory\s*=\s*"(\d+)([GM])"', resources.group(1))
        allocated_mb = int(mem.group(1)) * (1024 if mem.group(2) == "G" else 1)
        self.assertLessEqual(
            per_thread_mb * threads, allocated_mb,
            f"samtools sort -m {per_thread_mb}MB x {threads} threads exceeds "
            f"the rules.resources memory allocation ({allocated_mb}MB)")
        # README must describe the actual sort memory setting.
        readme = README.read_text()
        self.assertIn(f"-m {m.group(1)}{m.group(2)}", readme)
        self.assertIn("SCI-SORT-THREADS-MEM-PRODUCT", readme)

    def test_accepted_featurecounts_overlap_warning_is_documented(self):
        rules = all_rules()
        argvs = {}
        for name in ("featurecounts_pe", "featurecounts_se"):
            shell = rule_shell(rules[name][1])
            cmds = [tokens for tokens in shell_commands(shell)
                    if tokens and tokens[0] == "featureCounts"]
            self.assertEqual(
                len(cmds), 1,
                f"{name}: expected one featureCounts command line")
            argv = cmds[0]
            argvs[name] = argv
            self.assertIn("-O", argv,
                          f"{name}: upstream -O must be kept for TCASIA parity")
            self.assertIn("-s", argv, f"{name}: explicit -s 0 expected")
            self.assertEqual(argv[argv.index("-s") + 1], "0")
        self.assertIn("-p", argvs["featurecounts_pe"])
        self.assertNotIn("-p", argvs["featurecounts_se"])
        readme = re.sub(r"\s+", " ", README.read_text())
        self.assertIn("SCI-FEATURECOUNTS-MULTI-OVERLAP", readme)
        self.assertIn("opposite-strand", readme)
        self.assertIn("EEF1G", readme)
        self.assertIn(
            "without `-O`, featureCounts reports reads overlapping more than "
            "one gene as `Unassigned_Ambiguity` and counts them for neither "
            "gene", readme)
        self.assertIn(
            "EEF1G is fully overlapped by the same-strand lncRNA AP002990.1",
            readme)
        self.assertIn("a read overlapping both genes is counted for both",
                      readme)
        self.assertNotIn("consumes the reads", readme)
        self.assertNotIn("AP002990.1 consumes", readme)

    def test_ervmap_region_type_and_milli_div_documented(self):
        readme = re.sub(r"\s+", " ", README.read_text())
        self.assertIn("`docs/output_format.md`", readme)
        self.assertIn(
            "leaves `region_type` empty for ERVmap locus rows", readme)
        self.assertIn("`region_type` is `provirus` for ERVmap locus rows",
                      readme)
        self.assertIn("`milli_div` is also empty for those rows", readme)
        self.assertIn(
            "neither an LTR fragment nor an internal-region fragment", readme)
        self.assertIn("still exclude ERVmap locus rows", readme)
        self.assertIn(
            "a downstream filter must include `provirus` explicitly", readme)
        self.assertIn('`region_type == "provirus"`', readme)
        self.assertNotIn("keeps proviruses from being silently dropped",
                         readme)
        self.assertNotIn("`ltr`/`internal` filters keep them", readme)
        region_type = re.sub(
            r"\s+", " ", (ROOT / "scripts" / "region_type.py").read_text())
        self.assertIn(
            "This fragment classifier has only those two region types",
            region_type)
        self.assertIn("ERVmap provirus rows `provirus`", region_type)
        self.assertNotIn("schema has only two region types", region_type)

    def test_verification_caveat_lists_later_surface_changes(self):
        verification = re.sub(
            r"\s+", " ",
            (ROOT / "docs" / "verification.md").read_text())
        start = verification.index("The 2026-12-15 evidence run")
        end = verification.index("## Test layers", start)
        caveat = verification[start:end]
        self.assertIn("2026-12-21 fixes", caveat)
        self.assertIn("`samtools sort -m 512M`", caveat)
        self.assertIn('`region_type = "provirus"`', caveat)
        self.assertIn("fresh end-to-end verification", caveat)

    def test_ervmap_and_other_tools_receive_fastp_trimmed_reads(self):
        rules = all_rules()

        def inputs(name):
            return set(rule_list(rules[name][1], "input"))

        def outputs(name):
            return set(rule_list(rules[name][1], "output"))

        trim_pe_r1 = "{config.out_dir}/fastp/{group}/{sample}/{sample}.trim.R1.fastq.gz"
        trim_pe_r2 = "{config.out_dir}/fastp/{group}/{sample}/{sample}.trim.R2.fastq.gz"
        trim_se_r1 = trim_pe_r1

        # fastp writes the trimmed files from the raw reads.
        self.assertIn(trim_pe_r1, outputs("fastp_pe"))
        self.assertIn(trim_pe_r2, outputs("fastp_pe"))
        self.assertIn(trim_se_r1, outputs("fastp_se"))
        self.assertIn("{config.reads_dir}/{sample}_1.fastq.gz",
                      inputs("fastp_pe"))

        # ERVmap aligns the trimmed reads, never the raw FASTQ.
        pe_in = inputs("ervmap_star_pe")
        se_in = inputs("ervmap_star_se")
        self.assertIn(trim_pe_r1, pe_in)
        self.assertIn(trim_pe_r2, pe_in)
        self.assertIn(trim_se_r1, se_in)
        self.assertFalse(any("reads_dir" in p for p in pe_in | se_in),
                         "ERVmap must not read raw FASTQ")

        # The shared alignment consumes the same trimmed reads.
        self.assertIn(trim_pe_r1, inputs("star_align_pe"))
        self.assertIn(trim_pe_r2, inputs("star_align_pe"))
        self.assertIn(trim_se_r1, inputs("star_align_se"))
        self.assertFalse(any("reads_dir" in p for p in
                             inputs("star_align_pe") | inputs("star_align_se")))

        # Telescope, TEcount, SQuIRE and featureCounts all use the shared BAM
        # built from those trimmed reads.
        star_bam = "{config.out_dir}/star/{group}/{sample}/Aligned.out.bam"
        self.assertIn(star_bam, outputs("star_align_pe"))
        self.assertIn(star_bam, outputs("star_align_se"))
        self.assertIn(star_bam, inputs("samtools_sort"))
        sorted_bam = "{config.out_dir}/bam/{group}/{sample}/{sample}.sorted.bam"
        self.assertIn(sorted_bam, outputs("samtools_sort"))
        for tool in ("telescope_assign", "tetranscripts_count", "squire_count"):
            self.assertIn(sorted_bam, inputs(tool), f"{tool} must read the shared BAM")
        self.assertIn(sorted_bam, inputs("featurecounts_pe"))
        self.assertIn(sorted_bam, inputs("featurecounts_se"))

    def test_every_rule_has_conda_env_and_no_container_runtime(self):
        rules = all_rules()
        offenders = []
        for name, (path, block) in sorted(rules.items()):
            env = re.search(
                r'\[rules\.environment\]\s*\nconda\s*=\s*"([^"]+)"', block)
            if not env:
                offenders.append(f"{name}: no [rules.environment] conda spec")
            elif not (ROOT / env.group(1)).is_file():
                offenders.append(f"{name}: missing env spec {env.group(1)}")
            shell = rule_shell(block)
            if re.search(r"\b(docker|singularity|apptainer)\b", shell, re.I):
                offenders.append(f"{name}: container runtime in rule shell")
            for forbidden in ("docker", "singularity", "container", "image"):
                if re.search(rf'(?m)^\s*{forbidden}\s*=', block):
                    offenders.append(f"{name}: {forbidden} key in rule block")
        self.assertEqual(offenders, [])

    def test_metadata_and_readme_agree_on_live_verification(self):
        metadata = json.loads(METADATA.read_text())
        self.assertIn(metadata.get("rating"),
                      {"live-verified", "verified", "dry-run-verified", "community"})
        self.assertEqual(metadata.get("rating"), "live-verified")
        readme = README.read_text()
        self.assertNotIn("The full DAG has not been run end-to-end", readme)
        self.assertIn("Verification", readme)
        self.assertIn("docs/verification.md", readme)
        verification = (ROOT / "docs" / "verification.md").read_text()
        self.assertIn("Live verification", verification)
        self.assertIn("evidence/oxo-flow-erv/evidence/live/", verification)
        self.assertEqual(metadata.get("rule_count"), len(all_rules()))

    def test_ci_pins_engine_0361_with_sha256(self):
        ci = (ROOT / ".github" / "workflows" / "ci.yml").read_text()
        self.assertIn(
            "releases/download/v0.36.1/oxo-flow-v0.36.1-x86_64-unknown-linux-gnu.tar.gz",
            ci)
        self.assertIn(
            "bd5bd067a211aea105c5c8ddb33ab4e17fa243f7a1b9669b13aed504775b158f", ci)
        self.assertNotIn("releases/latest/download", ci)
        compat = (ROOT / ".github" / "workflows" / "compat.yml").read_text()
        self.assertIn("releases/latest/download", compat)


if __name__ == "__main__":
    unittest.main(verbosity=2)
