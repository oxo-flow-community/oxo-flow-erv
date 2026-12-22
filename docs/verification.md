# Verification notes

Historical end-to-end verification records and test-layer details for
oxo-flow-erv. See the README for user instructions.

CI pins **oxo-flow v0.36.1** (versioned release tarball verified against the
release `SHA256SUMS`); the daily `compat.yml` workflow separately tests the
latest release. On v0.36.1, `oxo-flow validate` reports 0 errors (plus the
missing-input notice for an unbuilt fixture STAR index), `oxo-flow lint`
reports 0 errors / 17 warnings / 25 info on a fresh clone (7 shell-idiom
notices, 2 missing fixture-index notices, 4 when-gated consumer warnings, 4
pe/se output-collision warnings; a built fixture index removes the 2
missing-index notices), and paired- and single-end dry-runs both pass.

The default family string was re-verified against the 5,683,690-row UCSC hg38
rmsk dump:

```bash
python3 -I scripts/build_locus_from_rmsk.py hg38_rmsk.txt \
  "ERV1,ERVK,ERVL,ERVL-MaLR,ERV1?,ERVL?" - map.tsv - '^chr([0-9]+|X|Y)$'
```

This yields 693,078 loci / 550 subfamilies (ltr 594,425 + internal 98,653); the
four certain families alone yield 689,691 / 545. The five added subfamilies are
LTR103_Mam and LTR103b_Mam (`ERV1?`) plus LTR55, LTR87 and LTR89 (`ERVL?`),
which account for the 3,387-locus difference.

## Live verification (2026-12-15)

A full default-config (paired-end) run was executed end-to-end on a Linux host at commit
`5f13a5bbfa5cc4cb5630a83d7abf1d70c60d6f77` with engine 0.35.1 under a Slurm profile: the resolved DAG has 37 rules, 29 Slurm jobs were
submitted, and all succeeded with exit code 0. Both fixture cohorts
(`cohort_a/sample_01`, `cohort_b/sample_02`) went through alignment, all four
quantification tools (ERVmap, Telescope, TEtranscripts and SQuIRE with
`squire_patch = "on"`), featureCounts gene counts and the aggregation layer.
Every tool produced positive counts for both cohorts (the fixture is tiny, so
the QC flags are `LOW_COUNTS`, not `ZERO_COUNTS`). The verification evidence record is
`evidence/oxo-flow-erv/evidence/live/1-70c3c78ffc67a00a1f8bb1282fbd60c6ede0f7a86b70e317c81a2291ef878a7d.json`;
`metadata.json` records `rating: live-verified`.

Scope and caveats: the live run covers the default paired-end path on the
synthetic fixture kit. The single-end branch (`layout = "se"`) is
validate/lint/dry-run and boundary-stub verified but has not been run end-to-end, and
the synthetic fixture does not exercise hg38-scale resources. The earlier
recorded failure at `squire::squire_count_*` and the manual three-tool aggregate
tables predate this run and are superseded by the four-tool live evidence.

The 2026-12-15 evidence run at `5f13a5bb` (engine 0.35.1) predates the
later revisions, which changed the workflow surface in five ways:
ERVmap now aligns the same `fastp`-trimmed reads as the shared alignment
(instead of raw FASTQ); every direct conda dependency is exact-pinned
(including SQuIRE's stringtie 1.3.3b, six 1.16.0 and python 2.7.15, and
python 3.10.8 for the other envs); SQuIRE's build label is fixed to `hg38`
with other builds rejected; internal ERV regions are classified using the
RepeatMasker `-int` and RepBase/Dfam `-I`/`_I` conventions; and every rule
shell is strict with EXIT-trap scratch cleanup, stale-output clearing and
staged fail-closed outputs. It also keeps the prior TEcount group-scoped
scratch (`_tmp/{group}.{sample}.tecount`) and the 100 bp fixture matched
`squire_read_length`. Because these changes alter the verified surface, a fresh end-to-end verification is required to bind new evidence; locally, `validate`, `lint`, paired/single-end dry-runs, the full test
suite and the boundary-stub rule tests pass on engine 0.36.1, and the full
`bash test/run.sh` suite passes identically on engines 0.13.1, 0.17.0,
0.35.0, 0.35.1 and 0.38.0 (official release assets, SHA-256-verified against
each release's `SHA256SUMS.txt`; the reference-sentinel dry-run assertions
branch on engine version and the pre-built-index skip is executed at runtime
with a stub STAR on each). The
`merge_expression.py` expected-tool guard remains in place (it exits non-zero
when a tool is absent for a sample or for the whole run, instead of writing an
`erv_subfamily_evidence.tsv` whose `n_tools_support` silently drops a tool from
the denominator), and the `squire_patch` mechanism is the same fix as the
source's `patch_squire.py` (`FNR==NR` → `FILENAME==ARGV[1]`), exercised in the
end-to-end run on the fixture BAMs (not on an hg38 BAM slice). The 2026-12-20
scientific fixes — the full SQuIRE Python 2.7 pip closure, the manifest-driven
aggregate stale-output cleanup, and FASTA-index contig ordering for the locus
GTF/exon/map — are covered by the local/CI tests above and likewise require a
fresh end-to-end verification. The 2026-12-21 fixes add two
further surface changes — `samtools sort -m 512M` (within the 8 GB allocation
instead of upstream's `-m 2G`) and the explicit `region_type = "provirus"`
label for ERVmap locus rows (previously empty) — and likewise require a fresh
end-to-end verification. The 2026-12-23 usability fixes also make the
`[[references]]` STAR index builder follow `[config]` (`genome_fa`, `gene_gtf`,
`star_index_dir`, `star_sjdb_overhang`, `star_genome_sa_index_nbases`,
`star_build_threads`) instead of hard-coded fixture paths and a hard-coded
`--runThreadN 8`, so a pre-built index sentinel is respected and
real-reference runs no longer schedule the fixture builder; this changes the
resolved reference plan and likewise requires a fresh end-to-end verification.

## Test layers (detail)

- `test/test_family_filter.py` — ERV family default and chromosome filter
  (numeric loci/subfamily expectations on the fixture and hg38 counts).
- `test/test_aggregate.py` — cohort-column schema, per-cohort separation,
  stale `group` header rejection, and removed-sample/removed-cohort rerun
  coverage: the manifest is filtered by the active samples, stale long tables
  are excluded from the merged long/QC/evidence products and deleted, active
  samples missing from the manifest and `--input` mismatches fail closed, and
  failed validation leaves stale files untouched.
- `test/test_workflow_hygiene.py` — group-scoped scratch/outputs, SQuIRE
  fixed-hg38 naming, read-length/fixture consistency, `set -euo pipefail` and
  EXIT traps on every rule, ERVmap/alignment trimmed-read provenance, conda
  environment resolution, no container runtime in rule shells,
  `config.aggregate_samples` vs `[[sample_groups]]` sync, FASTA-index inputs
  on both locus-builder rules, the `samtools sort` memory product against its
  rule allocation, comment-stripped `featureCounts -O` command-line tokens for
  both layouts, README documentation of the accepted `-O` ambiguity-drop
  mechanism and ERVmap `provirus`/empty-`milli_div`/filter-exclusion semantics,
  live-verification caveats for the 2026-12-21 surface changes, Markdown-table
  column validation across README tables, completeness/consistency of the
  README real-reference `[config]` example, config-driven STAR reference
  builder/sentinel checks — version-aware dry-run assertions (only engines
  >= 0.36.0 reflect the sentinel skip in dry-run output; on 0.13.1–0.35.x the
  dry-run still lists the build cosmetically) plus an executed runtime
  stub-STAR probe that runs the real skip path (pre-built sentinel: no
  `genomeGenerate` on a fresh run or under `--rerun`) and the empty-directory
  build attempt on every engine >= min_version when an engine is available —
  and metadata/README consistency.
- `test/test_env_pins.py` — static exact-pin audit of every `envs/*.yaml`
  (including SQuIRE's full Python 2.7 conda closure: stringtie 1.3.3b, six
  1.16.0, python 2.7.15, urllib3 1.25.8, certifi 2019.9.11, cryptography 2.8,
  cffi 1.14.0, pycparser 2.19, enum34 1.1.10, idna 2.9, ipaddress 1.0.18,
  pyOpenSSL 19.1.0 and PySocks 1.7.1, mirrored as exact pip pins, plus the
  immutable SQuIRE commit), a
  linux-64 `conda create --dry-run` solve of each spec with
  `CONDA_SUBDIR=linux-64 CONDA_OVERRIDE_GLIBC=2.17`, and an opt-in full
  `conda env create` test (`ERV_RUN_FULL_ENV_INSTALL=1`) that runs the pip
  step and imports the installed SQuIRE and closure; the dynamic solve skips
  with an explicit message only when conda or the network is unavailable.
- `test/test_scripts_behavior.py` — executed branch tests for the broad
  RepeatMasker naming fixture (`rmsk_regions.txt`), FASTA-index contig ordering
  and unknown-contig fail-closed handling in `build_locus_from_rmsk.py`,
  `make_squire_clean.py` supported/rejected builds, ERVmap
  annotation/normalisation edge cases, all aggregation tool/missing-file
  branches, and `merge_expression.py` expected tools, QC flags, manifest
  validation and `min_count` boundaries with numeric assertions.
- `test/test_rules_execution.py` — boundary-stub execution of the real shell
  text of all 22 rules: pe/se branches for fastp, STAR, ERVmap STAR and
  featureCounts; STAR RAM 0/>0 branches; input provenance; success, rerun
  stale-output replacement and failure injection for Telescope, TEcount,
  SQuIRE and samtools sort (verifying EXIT-trap scratch cleanup and no partial
  declared output); `squire_patch` on/off; missing-squire fail-fast;
  `ervmap_count` empty/truncated guards; contig-mismatch guard; annotation,
  normalisation and manifest-driven aggregation rule shells with numeric
  assertions and stale-removal checks.
- `test/test_mutations.py` — twenty-seven revert-sensitivity mutations, each
  reverting one fix and requiring the focused test to fail: unpinned StringTie;
  unpinned conda cryptography; unpinned pip cryptography requirement; mutable
  SQuIRE commit; `-int`-only classifier; raw ERVmap input; removed Telescope
  EXIT trap; hg19 accepted by the clean-folder script; ERVmap counted in
  `n_tools_support`; un-filtered non-ERV SQuIRE rows; manifest/cleanup replaced
  by a broad `per_sample/*/*.long.tsv.gz` glob; lexicographic locus ordering
  ignoring the FASTA index; `aggregate_samples` drifting from
  `[[sample_groups]]`; `samtools sort -m 2G` exceeding the 8 GB rule
  allocation; blank ERVmap locus `region_type`; featureCounts `-O` removed
  from the executable command while comments retain it; README ERVmap
  `region_type` reverted to the baseline empty-value wording; README false
  claim that proviruses are retained by `ltr`/`internal` filters; README
  empty-`milli_div` statement removed; README featureCounts `-O` mechanism
  reverted to the old claim that the overlapping lncRNA takes EEF1G's reads;
  unescaped `\|` pipes in the README `chroms` table cell; `[[references]]`
  `output` reverted to the hard-coded fixture path; the README pre-built-index
  skip claim reverted to "the builder still runs"; the README real-reference
  example dropping a required `[config]` key; the README example
  `star_sjdb_overhang` diverging from read length − 1; the builder
  `--runThreadN` reverted to a hard-coded `8` that ignores
  `star_build_threads`; and the README builder-resources guidance reverted to
  the claim that raising `[[references]]` `threads` changes STAR's thread
  count.
