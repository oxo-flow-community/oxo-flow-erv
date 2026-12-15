# oxo-flow-erv — ERV / transposable-element quantification with four tools

<!-- oxo-flow-badges:start -->
[![oxo-flow](https://img.shields.io/endpoint?url=https://raw.githubusercontent.com/oxo-flow-community/oxo-flow-community.github.io/status/badges/oxo-flow-erv-rating.json&cacheSeconds=300)](https://oxo-flow-community.github.io/status/)
[![live](https://img.shields.io/endpoint?url=https://raw.githubusercontent.com/oxo-flow-community/oxo-flow-community.github.io/status/badges/oxo-flow-erv-live.json&cacheSeconds=300)](https://oxo-flow-community.github.io/status/)
[![upstream](https://img.shields.io/endpoint?url=https://raw.githubusercontent.com/oxo-flow-community/oxo-flow-community.github.io/status/badges/oxo-flow-erv-upstream.json&cacheSeconds=300)](https://oxo-flow-community.github.io/status/)
<!-- oxo-flow-badges:end -->

[![CI](https://github.com/oxo-flow-community/oxo-flow-erv/actions/workflows/ci.yml/badge.svg)](https://github.com/oxo-flow-community/oxo-flow-erv/actions/workflows/ci.yml)

RNA-seq from FASTQ to a comparable ERV expression table. Reads are trimmed with
fastp and aligned with STAR; four published tools then quantify endogenous
retroviruses on **one** RepeatMasker-derived annotation, and their output is
aggregated into a single long table with per-sample QC and per-subfamily
evidence. Gene-level counts come from the same BAMs with `featureCounts`, so
ERV and gene counts always describe the same library.

| Tool | Level | Annotation it reads |
|---|---|---|
| [ERVmap](https://github.com/mtokuyama/ERVmap) | provirus | the official 3,220-provirus BED |
| [Telescope](https://github.com/mlbendall/telescope) | locus + subfamily | ERV fragment GTF |
| [TEtranscripts](https://github.com/mhammell-laboratory/TEtranscripts) | locus + subfamily | ERV fragment exon GTF |
| [SQuIRE](https://github.com/wyang1989/SQuIRE) | locus + subfamily | full RepeatMasker clean_folder |

Ported from [SunPast/ERV-pipeline](https://github.com/SunPast/ERV-pipeline)
(Snakemake, MIT): same tools, same parameters, same four-tool comparison. The
main change is that **ERVmap is computed here** (STAR + bedtools coverage)
instead of imported. All porting differences are listed under
[Deviations](#deviations-from-erv-pipeline).

All stages form one DAG. Run one stage only with
`oxo-flow run main.oxoflow -t ervmap` (rules are namespaced
`alignment::* / annotation::* / ervmap::* / telescope::* / tetranscripts::* /
squire::* / aggregate::*`).

**Cohorts are a directory level, not a naming convention.** Each
`[[sample_groups]]` entry becomes `{group}`, and every per-sample output keeps
the layout `{out_dir}/{tool}/{group}/{sample}/...`. Sample names may repeat
across groups. The aggregation tables carry the upstream `cohort` column and
are computed per cohort; only the engine wildcard and directory level keep the
`{group}` spelling.

## Installation

### 1. Install oxo-flow

Requires **oxo-flow ≥ 0.13.1**. Release binary (recommended):

```bash
curl -fL -o oxo-flow.tar.gz \
  https://github.com/Traitome/oxo-flow/releases/latest/download/oxo-flow-latest-x86_64-unknown-linux-gnu.tar.gz
tar xzf oxo-flow.tar.gz
sudo mv oxo-flow /usr/local/bin/
```

### 2. Get this workflow

```bash
git clone https://github.com/oxo-flow-community/oxo-flow-erv.git
cd oxo-flow-erv
```

### 3. Reference data (GRCh38) and runtime

- `genome_fa` — primary assembly FASTA (+ `.fai`)
- `gene_gtf` — GENCODE GTF (featureCounts + TEcount)
- `rmsk_table` — UCSC `hg38_rmsk.txt` (RepeatMasker table, 17 columns)
- `ervmap_bed` — the ERVmap 3,220-provirus BED **with the `chr` prefix**
  (the official file has none; see [ERVmap](#ervmap-how-its-run-and-pitfalls-handled))
- `star_index_dir` — a STAR 2.7.7a index; leave it unset/unbuilt and the
  workflow builds it from `genome_fa` + `gene_gtf` (use `--genomeSAindexNbases 14`
  for hg38)
- **Reads**: `reads_dir/{sample}_1.fastq.gz` (+ `_2.fastq.gz` when
  `layout = "pe"`), one entry per sample in `[[sample_groups]]`
- **Compute**: up to 10 threads / 32 GB per STAR rule; conda/mamba at runtime
  for the pinned `envs/*.yaml`

**SQuIRE is pip-installed from source.** Its bioconda recipe requires
`r-base 3.4.1`, which needs `icu 54` — no longer published — so
`conda install squire` cannot solve on any machine. `envs/squire.yaml` pins
the runtime dependencies (python 2.7, bedtools 2.25.0, samtools, stringtie,
pyfaidx, six) and installs SQuIRE through pip from the upstream commit the
bioconda 0.9.9.92 package was built from (`885bf4d`), so `conda env create`
alone produces a complete environment. For an environment created without the
pip section, `scripts/install_squire.sh` installs the same noarch package:

```bash
bash scripts/install_squire.sh /path/to/env
```

(If oxo-flow created the environment, point the script at that prefix —
`oxo-flow env list` prints it.) Stock `Count.py` crashes with
`ZeroDivisionError` on samples whose reads are all uniquely mapped; that bug
is patched at run time by `squire_patch = "on"`.

A tiny synthetic kit ships in `test/fixtures` (20 kb genome, 3 genes, 10 ERV
fragments, 4 proviruses, 2 samples in 2 groups) so a fresh clone validates and
dry-runs without downloading hg38.

## Usage

```bash
# 1. put reads at <reads_dir>/<sample>_1.fastq.gz (and _2 for paired-end),
#    and list samples in [[sample_groups]] of main.oxoflow
# 2. point the [config] keys at real references
# 3. preview
oxo-flow dry-run main.oxoflow
# 4. run
oxo-flow run main.oxoflow -j 16
# single-end data: layout = "se"
oxo-flow run main.oxoflow -j 16 layout=se
```

Primary outputs:

```text
{out_dir}/bam/{group}/{sample}/{sample}.sorted.bam(.bai)
{out_dir}/gene_counts/{group}/{sample}/{sample}_featureCounts.txt
{out_dir}/ervmap/{group}/{sample}/{sample}ERVresults.txt   raw, 3,220 rows
{out_dir}/ervmap/{group}/{sample}/{sample}.locus.tsv       normalized
{out_dir}/telescope/{group}/{sample}/{sample}.report.tsv
{out_dir}/tetranscripts/{group}/{sample}/{sample}.cntTable
{out_dir}/squire/{group}/{sample}/{sample}_TEcounts.txt
{out_dir}/squire/{group}/{sample}/{sample}_subFcounts.txt
{out_dir}/aggregate/per_sample/{group}/{sample}.long.tsv.gz
{out_dir}/aggregate/erv_expression_long.tsv.gz             tool,cohort,sample,...
{out_dir}/aggregate/qc_per_sample.tsv                      tool,cohort,sample,...
{out_dir}/aggregate/erv_subfamily_evidence.tsv.gz          cohort,subfamily,...
```

The long table keeps upstream's output semantics: `region_type` is empty for
ERVmap locus rows (a provirus id carries no LTR/internal suffix), and
zero-count rows from Telescope, SQuIRE and ERVmap are kept. TEcount's zero rows
are omitted, as in upstream's `aggregate_expression.py`; `min_count` filters
only the evidence table, never the long table.

## Fidelity

Ported at upstream `main@9075e96` (15 commits after the original `main@02ae748`
pin). The three commits after the previous pin — `8c313db` (config/preflight),
`9dee9fb` (excluded external-counts import) and `9075e96` (docs) — changed no
ported rule. `-O` (upstream `44a6673`), the SQuIRE runtime patch and the
four-tool long/QC/subfamily products were already present. The one
output-schema gap — the aggregation column was named `group` — is fixed here to
match upstream's `cohort`.

The 2026-12 review also corrected the ERV family default: five names in the
source dictionary have an uncertain RepeatMasker family (`ERV1?` or `ERVL?`),
so filtering only the four certain families produced 545 subfamilies / 689,691
loci instead of the canonical 550 / 693,078. The default now passes all six
families (see Tools table).

| Upstream rule (Snakemake) | oxo-flow rule | Tool (version) | Notes |
|---|---|---|---|
| `fastp` | `alignment::fastp_pe` / `fastp_se` | fastp 0.23.4 | same flags; the port splits paired/single-end and gates on `layout` (upstream branches on `fq2`) |
| `star_align` | `alignment::star_align_pe` / `star_align_se` | STAR 2.7.7a | same flags; upstream pins `--limitBAMsortRAM` (~39 GB), the port passes it only when `star_limit_bam_sort_ram > 0` |
| `samtools_sort` | `alignment::samtools_sort` | samtools 1.15 | same `sort -m 2G` + index in one rule |
| `gene_counts` | `alignment::featurecounts_pe` / `featurecounts_se` | subread 2.0.1 | same flags incl. `-O` (upstream `44a6673`; a read counts for every gene it overlaps); `-p` only for paired-end, `-s 0` explicit |
| `build_locus_gtf` | `annotation::build_locus_gtf` | python 3.10 | six-family filter instead of the 550-name dictionary (see Deviations); one rmsk fragment = one locus |
| `build_full_locus_map` | `annotation::build_full_locus_map` | python 3.10 | identical |
| `squire_clean_folder` | `annotation::squire_clean_folder` | python 3.10 | identical clean_folder written from the unfiltered repeat map, not SQuIRE's native `Build` output |
| `annotation_check` | — | — | diagnostic overlap report over the private provirus GTF; not ported (the port does not depend on that GTF) |
| `ervmap_import` | `ervmap::ervmap_normalize` | python 3.10 | port computes ERVmap instead of importing; same normalized provirus table with subfamily |
| `ervmap_provirus_map` | `annotation::ervmap_annotate` | python 3.10 | max-overlap assignment to rmsk fragments instead of the private `int_model` catalog |
| — (new) | `annotation::ervmap_bed_sorted` | bedtools 2.31.1 | contig-name guard + BED sort into BAM order |
| `telescope_assign` | `telescope::telescope_assign` | telescope 1.0.3 + samtools 1.18 | identical command; `--attribute` is not passed (its default `locus` equals `gene_id`) |
| `tetranscripts_locus` | `tetranscripts::tetranscripts_count` | TEtranscripts 2.2.3 | identical command |
| `squire_count` | `squire::squire_count` | SQuIRE 0.9.9.92 | same `Count` call on `annotation/squire_clean`; conda instead of the container; `squire_patch` mirrors the shipped upstream patch (`6adb30e`) |
| `aggregate_shard` + `aggregate_expression` | `aggregate::aggregate_sample` + `merge_aggregate` | python 3.10 | port shards per sample (finer than the upstream per-cohort shard), then merges; both write the upstream `cohort` column |
| `export_standard` | — | — | excluded; upstream writes seven standard CSVs (including `telescope_subf_standard.csv`, `73fbced`), while the unified long table is the deliverable here; its telescope subfamily rows already carry the same sums |
| `merge_gene_counts` / `compute_gene_factors` | — | — | excluded; gene counts stay per sample. Upstream's per-cohort median-ratio factors (`3a153c2`) belong to this excluded layer |
| `import_external_gene_counts` | — | — | excluded (precomputed cohort matrices are out of scope). Upstream `9dee9fb` makes the importer fail on an unparseable cell; that hardening is not ported because this workflow ships no importer and never reads an external matrix |
| `squire_map` | — | — | excluded (would rebuild a STAR index per sample) |
| `rule all` | — (DAG targets) | — | every output above is a default target of the chained DAG |

## Tools, versions and key parameters

Versions are pinned in `envs/*.yaml` (conda-forge + bioconda).

| Stage | Tool (version) | Key parameters |
|---|---|---|
| trim | fastp 0.23.4 | `--length_required 36 --qualified_quality_phred 20 --unqualified_percent_limit 40 --n_base_limit 5`; PE adds `--detect_adapter_for_pe` |
| align | STAR 2.7.7a | `--outSAMunmapped Within --outFilterMismatchNmax 15 --outSAMattributes All --outFilterIntronMotifs RemoveNoncanonical --outSAMstrandField intronMotif --twopassMode Basic --quantMode GeneCounts --outSAMtype BAM Unsorted`; `--limitBAMsortRAM` only when `star_limit_bam_sort_ram > 0` |
| sort/index | samtools 1.15 | `sort -m 2G` then `index` |
| gene counts | subread 2.0.1 (featureCounts) | `-p` (PE only) `-O -s 0 -t exon -g gene_id` (unstranded, to match the TCASIA matrices; `-O` counts a read for every gene it overlaps) |
| ERV definition | python 3.10 | `repFamily ∈ {ERV1, ERVK, ERVL, ERVL-MaLR, ERV1?, ERVL?}` — the two `?` families add the five uncertain-family dictionary names (LTR103_Mam, LTR103b_Mam, LTR55, LTR87, LTR89) and reproduce the upstream canonical primary-assembly set (693,078 loci / 550 subfamilies on chr1-22,X,Y; ltr 594,425 + internal 98,653); override `erv_families` to change |
| ERVmap | STAR 2.7.7a + bedtools 2.31.1 | see below |
| assign | telescope 1.0.3 (+ samtools 1.18) | `--max_iter 200 --theta_prior 200000 --ncpu 1` on a name-collated BAM |
| TEcount | TEtranscripts 2.2.3 | `--sortByPos --format BAM --mode multi --GTF <gene_gtf> --TE <te_exon_gtf>` |
| SQuIRE | SQuIRE 0.9.9.92 | `Count --read_length {config.squire_read_length}` (100 in the shipped fixture config; upstream source default 36) on the pipeline BAM over `annotation/squire_clean`, built by `annotation::squire_clean_folder` from the full repeat map rather than native `Build` (Map is not in the DAG); the rule stages `config.gene_gtf` as `<out_dir>/squire/{group}/{sample}/fetch/<build>.gtf` for Count's Stringtie gene quantification; `squire_patch = "on"` fixes a stock awk bug that crashes all-unique samples |
| aggregate | python 3.10 | per-sample long tables merged per cohort; output column `cohort`, matching upstream |

## ERVmap: how it's run and pitfalls handled

The source imported ERVmap results, arguing the 3,220-provirus set *is* the
method. This port computes them with the official wrapper's command chain
(STAR strict-unique align → `bedtools coverage`):

```text
STAR --outSAMtype BAM SortedByCoordinate --outFilterMultimapNmax 1 \
     --outFilterMismatchNmax 999 --outFilterMismatchNoverLmax 0.02 \
     --alignIntronMin 20 --alignIntronMax 1000000 --alignMatesGapMax 1000000
samtools index
bedtools coverage -nonamecheck -a ERVmap.bed -b <bam> -counts -sorted
```

Output is the same 3,220-row `<sample>ERVresults.txt`. Each pitfall below
produced a *successful-looking but wrong* result before, so each has a guard:

| Pitfall | Guard |
|---|---|
| Chromosome names: the official BED has no `chr`, the genome index does → `-nonamecheck` writes 3,220 zero rows with exit 0 | take the chr-prefixed BED **and** `check_bed_contigs.py` fails before counting when BED contigs are absent from the FASTA index |
| Contig order: BED is lexicographic, the BAM is not → `-sorted` truncates silently | BED re-sorted with `bedtools sort -faidx`; raw row count must equal the BED row count |
| Reads aligned to the genome, not a 3,220-sequence provirus multi-fasta | documented; `--genomeDir` points at the workflow's genome index |

`--limitBAMsortRAM` is passed only when `ervmap_limit_bam_sort_ram > 0` (the
project scripts pinned a host-specific value; set it to reproduce that exact
invocation).

## Deviations from ERV-pipeline

Intentional porting decisions:

- **ERVmap computed, not imported** (above).
- **Cohorts are `[[sample_groups]]`; tables say `cohort`**: the upstream
  `config/samples.tsv` (cohort + sample + fq1/fq2/bam) becomes
  `[[sample_groups]]` + a `reads_dir` layout. The engine names the wildcard
  `{group}`, so directories keep `{group}`, but every aggregation table uses the
  upstream `cohort` column. One capability is not reproduced: upstream could
  point a sample at an existing BAM instead of FASTQ; here every sample is
  aligned from FASTQ (no BAM integrity check).
- **ERV definition by family** instead of a shipped 550-subfamily dictionary.
  The four certain families plus `ERV1?`/`ERVL?` reproduce that dictionary's
  set on the standard hg38 rmsk (693,078 loci / 550 subfamilies on
  chr1-22,X,Y; see Tools table). The extra `?`-family names outside the
  dictionary have no primary copies, so the default `chroms` filter keeps it
  exact; upstream's historical 720,871 all-contig figure comes from its
  earlier GTF-based build, not this rmsk filter. Override `erv_families` to
  change.
- **Provirus→subfamily by max-overlap** (`annotation::ervmap_annotate`) instead
  of the source's private `int_model` catalog. Sufficient for subfamily-level
  evidence; not a substitute for curated provirus models.
- **Single-end support is new** (`layout = "se"`); the official ERVmap wrapper
  is paired-end only.
- **SQuIRE Map is not in the DAG** (would rebuild a STAR index per sample).
- **Not ported**: `merge_gene_counts` / `compute_gene_factors` / external gene
  counts import (gene counts stay per sample), and `export_standard` (the
  unified long table is the deliverable; upstream writes seven standard CSVs,
  including `telescope_subf_standard.csv`). These are listed in
  `metadata.json` `excluded`. Upstream's 2026-12 refresh moved
  `compute_gene_factors` to a per-cohort median-ratio estimator and re-pointed
  its paths at a canonical ERV-data release; both are inside this excluded
  layer / its host deployment and do not affect the port. `9dee9fb` makes
  `import_external_gene_counts.py` fail on an unparseable cell instead of
  dropping it; that hardening is not ported because precomputed external
  matrices are out of scope and the importer is not shipped.
- **Upstream preflight is deployment-specific**: `preflight.py` + `run.sh`
  inspect sample-sheet BAMs (BGZF EOF, STAR shards), temp roots, stale locks
  and free space before launching, and `8c313db` adds a warning when raw
  ERVmap results have no normalised table or a shard predates its inputs. The
  port is FASTQ + conda: `oxo-flow validate` / `dry-run` and `test/run.sh`
  check config, plan and fixture consistency up front, and reads are plain
  files under `reads_dir`, so the BAM-integrity checks have no equivalent. The
  ERVmap failure mode is prevented structurally instead: `aggregate_sample`
  declares `{sample}.locus.tsv` as an input, aggregation is per sample (no
  stale cohort shards), and `merge_expression.py` exits non-zero when an
  expected tool output is missing. The ERVmap BED contig guard remains the
  dataset-level check this port needs.
- **Upstream's `paths:` fail-fast has no port target**: `8c313db` makes the
  config's `paths:` block optional, derives references from `refdir`, falls
  back to PATH for binaries and raises one error listing absent entries. The
  port has an explicit config schema, no `refdir` or binary-directory keys and
  conda environments, so there is nothing to derive; `oxo-flow validate` is
  the equivalent early check and names a missing input file before execution.
- **Container binds and tmpfs sharding have no port equivalent**: upstream
  derives Apptainer read-only binds from the BAM trees, binds symlinked release
  directories read-write, reserves tmpfs as a tunable multiple of BAM size, and
  can place per-cohort aggregation shards on a second disk. The port has no
  container or per-job tmpfs layer; aggregation is already one job per sample
  plus one merge, so a kill costs one sample rather than a cohort and no shard
  directory knob is needed. Upstream's shipped `samples_32.tsv` /
  `samples_poplaroak.tsv` are host-specific manifests and are not shipped.
- **conda instead of Apptainer** for SQuIRE and TEtranscripts.

Two defaults worth knowing:

- `min_count = 2` — a subfamily counts as "supported by a tool" when any sample
  reaches ≥2 counts. This is the source default and this platform's noise
  floor; it affects only `erv_subfamily_evidence.tsv`, never the per-sample
  counts. The upstream analysis compared raw counts with no threshold, so set
  `min_count = 1` to reproduce it literally.
- `squire_read_length = 100` — matches the 100 bp reads in the shipped
  `test/fixtures/raw` kit, so the default config, `test/run.sh` and the bench
  run are exact for the fixtures. The upstream source default (and the
  `--read_length 36` hard-coded in its rerun scripts) is 36; set this to your
  actual read length for a production run. The bench profile
  (`profiles/bench-slurm.toml`) only configures the Slurm backend and does not
  override this key, so it inherits the 100 bp fixture value. SQuIRE uses this
  only to scale its own gene counts (`coverage*length/read_length`), not the TE
  counts.
- **Strandedness is not a config key.** `TEcount` runs without `--stranded`
  (tool default `no`) and `featureCounts` with a hard-coded `-s 0`, which
  matches the unstranded libraries this pipeline was compared on. A dUTP library
  needs the flags edited in `modules/tetranscripts.oxoflow` and
  `modules/alignment.oxoflow`, followed by requantification.
- **STAR's multi-mapping caps are the defaults (10 / 50) in the main alignment
  rule**, so the BAMs stay comparable with the source pipeline. ERVmap's own
  alignment passes `--outFilterMultimapNmax 1` but leaves
  `--outAnchorMultimapNmax` at 10: the strict-unique result comes from the
  final filter, not from the anchor preset.
- **The aggregation outputs are TSV** (`erv_expression_long.tsv.gz`,
  `qc_per_sample.tsv`, `erv_subfamily_evidence.tsv.gz`), unlike the CSV tables
  in `standard/` on the Snakemake side. Nothing consumes them as CSV yet; a
  loader that expects CSV needs a conversion step.

`n_tools_support` in `erv_subfamily_evidence.tsv.gz` is a cohort-level union: it
counts the rmsk-based tools that reach `min_count` in *any* sample of the group,
which is the source definition. The per-sample ">= 2 of 3 tools" rule and the
"k >= 2 samples" cohort filter are not applied here; they are computed
downstream from the per-sample rows of the long table.

## Verification

`oxo-flow validate` / `lint` / `dry-run` (paired- and single-end) pass. Warning
counts depend on the engine: 0 errors / 8 warnings on 0.13.1 (shell-idiom
notices only) and 0 errors / 13 warnings on 0.35.1 with the fixture STAR index
present (5 shell-idiom, 4 when-gated consumer, 4 pe/se output-collision; 25
info); a fresh clone without the built STAR index adds the 2 sentinel notices
for 15 warnings (same total as 0.35.0). `test/run.sh` additionally executes the
annotation, SQuIRE-clean and ERVmap-annotation scripts against the fixtures and
runs the focused aggregation-schema and ERV-family-filter tests
(`test/test_aggregate.py`, `test/test_family_filter.py`) plus offline workflow
hygiene checks (`test/test_workflow_hygiene.py`: group-scoped scratch paths,
SQuIRE read-length/fixture consistency, per-sample fetch folder, strict shell
modes, and metadata/README consistency).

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

**Live verification (community bench, 2026-12-15).** A full default-config
(paired-end) run was executed end-to-end on the bench host at commit
`5f13a5bbfa5cc4cb5630a83d7abf1d70c60d6f77` with engine 0.35.1 and the
`bench-slurm` profile: the resolved DAG has 37 rules, 29 Slurm jobs were
submitted, and all succeeded with exit code 0. Both fixture cohorts
(`cohort_a/sample_01`, `cohort_b/sample_02`) went through alignment, all four
quantification tools (ERVmap, Telescope, TEtranscripts and SQuIRE with
`squire_patch = "on"`), featureCounts gene counts and the aggregation layer.
Every tool produced positive counts for both cohorts (the fixture is tiny, so
the QC flags are `LOW_COUNTS`, not `ZERO_COUNTS`). The surface-bound evidence
pair is
`evidence/oxo-flow-erv/evidence/live/1-70c3c78ffc67a00a1f8bb1282fbd60c6ede0f7a86b70e317c81a2291ef878a7d.json`
on the site's `evidence` branch; `metadata.json` records `rating:
live-verified`.

Scope and caveats: the live run covers the default paired-end path on the
synthetic fixture kit. The single-end branch (`layout = "se"`) is
validate/lint/dry-run verified but has not been live-run, and the synthetic
fixture does not exercise hg38-scale resources. The earlier recorded failure at
`squire::squire_count_*` and the manual three-tool aggregate tables predate this
run and are superseded by the four-tool live evidence. This revision adds two
follow-up fixes: TEcount's scratch directory is group-scoped
(`_tmp/{group}.{sample}.tecount`) so duplicate sample names across cohorts
cannot collide, and `squire_read_length` is 100 bp to match the fixture reads
(the 2026-12-15 evidence run predates this read-length change, so the bench will
re-test the new surface automatically when this commit is merged). The
`merge_expression.py` expected-tool guard remains in place (it exits non-zero
when a tool is absent for a sample or for the whole run, instead of writing an
`erv_subfamily_evidence.tsv` whose `n_tools_support` silently drops a tool from
the denominator), and the `squire_patch` mechanism is the same fix as the
source's `patch_squire.py` (`FNR==NR` → `FILENAME==ARGV[1]`), exercised in the
live bench run on the fixture BAMs (not on an hg38 BAM slice).

## Source

Ported from [SunPast/ERV-pipeline](https://github.com/SunPast/ERV-pipeline)
(Snakemake, MIT), pinned at commit
`9075e96d3dbc285b778315ff23ad0db82893b55e` (`main@9075e96`; last audited
2026-12-14). The upstream project aligned its FASTQ stage with
`OncoHarmony-Network/TCASIA_pipeline` and took its ERV annotation from the UCSC
RepeatMasker table. Attribution in `NOTICE.md`; the upstream license is in
`LICENSE.upstream`. Method citations are in `NOTICE.md`.

## License

Apache-2.0. Copyright (c) 2026 oxo-flow-community.

## Community

https://oxo-flow-community.github.io/
