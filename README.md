# oxo-flow-erv — ERV / transposable-element quantification with four tools

<!-- oxo-flow-badges:start -->
[![oxo-flow](https://img.shields.io/endpoint?url=https://raw.githubusercontent.com/oxo-flow-community/oxo-flow-community.github.io/status/badges/oxo-flow-erv-rating.json&cacheSeconds=300)](https://oxo-flow-community.github.io/status/)
[![live](https://img.shields.io/endpoint?url=https://raw.githubusercontent.com/oxo-flow-community/oxo-flow-community.github.io/status/badges/oxo-flow-erv-live.json&cacheSeconds=300)](https://oxo-flow-community.github.io/status/)
[![upstream](https://img.shields.io/endpoint?url=https://raw.githubusercontent.com/oxo-flow-community/oxo-flow-community.github.io/status/badges/oxo-flow-erv-upstream.json&cacheSeconds=300)](https://oxo-flow-community.github.io/status/)
<!-- oxo-flow-badges:end -->

[![CI](https://github.com/oxo-flow-community/oxo-flow-erv/actions/workflows/ci.yml/badge.svg)](https://github.com/oxo-flow-community/oxo-flow-erv/actions/workflows/ci.yml)

RNA-seq from FASTQ to a comparable ERV expression table. Reads are trimmed with
fastp. The trimmed reads are aligned with STAR for the shared BAM, and ERVmap
aligns the **same trimmed reads** with its own strict-unique STAR parameters;
four published tools then quantify endogenous retroviruses on **one**
RepeatMasker-derived annotation, and their output is aggregated into a single
long table with per-sample QC and per-subfamily evidence. Gene-level counts
come from the same BAM with `featureCounts`, so ERV and gene counts always
describe the same library.

| Tool | Level | Annotation it reads | Input |
|---|---|---|---|
| [ERVmap](https://github.com/mtokuyama/ERVmap) | provirus | the official 3,220-provirus BED | fastp-trimmed reads (own STAR alignment) |
| [Telescope](https://github.com/mlbendall/telescope) | locus + subfamily | ERV fragment GTF | shared STAR BAM |
| [TEtranscripts](https://github.com/mhammell-laboratory/TEtranscripts) | locus + subfamily | ERV fragment exon GTF | shared STAR BAM |
| [SQuIRE](https://github.com/wyang1989/SQuIRE) | locus + subfamily | full RepeatMasker clean_folder | shared STAR BAM |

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

**Aggregation uses an explicit current manifest.** `config.aggregate_samples`
lists the current `GROUP/SAMPLE` entries (kept in sync with
`[[sample_groups]]`; `test/test_workflow_hygiene.py` enforces the fixture
default). `merge_aggregate` passes the manifest and the engine's active
`config.samples_list` to `scripts/merge_expression.py`; the script filters the
manifest to active samples (so `--samples` selection works and removed
samples/cohorts are dropped), fails closed if an active sample is missing from
the manifest, deletes stale `per_sample/*/*.long.tsv.gz` tables outside the
active manifest before merging (after validation), and rebuilds the long
table, QC rows and subfamily evidence only from the active manifest. A removed
sample/group therefore cannot leak old rows, QC entries or evidence into the
merged products. An optional `--input` verification list, used by tests and
available for callers that already expanded paths, must equal the active
manifest's files.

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
- `gene_gtf` — GENCODE GTF (featureCounts + TEcount + SQuIRE fetch)
- `rmsk_table` — UCSC `hg38_rmsk.txt` (RepeatMasker table, 17 columns)
- `ervmap_bed` — the ERVmap 3,220-provirus BED **with the `chr` prefix**
  (the official file has none; see [ERVmap](#ervmap-how-its-run-and-pitfalls-handled))
- `star_index_dir` — a STAR 2.7.7a index; leave it unset/unbuilt and the
  workflow builds it from `genome_fa` + `gene_gtf` (use `--genomeSAindexNbases 14`
  for hg38)
- **Reads**: `reads_dir/{sample}_1.fastq.gz` (+ `_2.fastq.gz` when
  `layout = "pe"`), one entry per sample in `[[sample_groups]]`
- **Compute**: up to 10 threads / 32 GB per STAR rule; conda/mamba at runtime
  for the exact-pinned `envs/*.yaml`

The shipped workflow is **GRCh38/hg38-only**: the reference kit, the official
ERVmap BED and SQuIRE's fixed `hg38` clean_folder/fetch labels all agree.
Setting `squire_build` is not supported (there is no such config key); the
`annotation::squire_clean_folder` script rejects any build other than `hg38`
instead of silently writing mislabelled files.

**SQuIRE is pip-installed from source.** Its bioconda recipe requires
`r-base 3.4.1`, which needs `icu 54` — no longer published — so
`conda install squire` cannot solve on any machine. `envs/squire.yaml` pins
every runtime dependency to an exact version (python 2.7.15, bedtools 2.25.0,
samtools 1.15.1, stringtie 1.3.3b, pyfaidx 0.5.9.5, six 1.16.0, pip 20.0.2) plus
SQuIRE 0.9.9.92's complete `setup.py` pip closure — `install_requires =
pyfaidx, urllib3[secure], six`; Python 2.7 pins urllib3 1.25.8, certifi
2019.9.11, cryptography 2.8, cffi 1.14.0, pycparser 2.19, enum34 1.1.10, idna
2.9, ipaddress 1.0.18, pyOpenSSL 19.1.0 and PySocks 1.7.1 — and repeats the
same exact dependency pins in the pip requirements subsection before installing
SQuIRE through pip from the immutable upstream commit the bioconda 0.9.9.92
package was built from (`885bf4d39cdb98c13036a9019bad12c52f4fd790`), so
`conda env create` (which runs `pip install -U`) cannot upgrade a pinned
dependency, produces a complete environment, and resolves no unpinned
transitive distribution. Every direct dependency in every `envs/*.yaml` is
exact-pinned; `test/test_env_pins.py` audits the pins and the full SQuIRE pip
closure statically, dry-run solves each spec for linux-64 when conda and the
network are available, and has an opt-in environment-level install test
(`ERV_RUN_FULL_ENV_INSTALL=1`) that builds `envs/squire.yaml` through its pip
step and imports the installed SQuIRE and closure. For an environment created
without the pip section, `scripts/install_squire.sh` installs the same noarch
package:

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

The long table keeps upstream's output semantics with one clarified label.
Upstream (`docs/output_format.md`) leaves `region_type` empty for ERVmap locus
rows (ERVmap keeps its own 3,220 provirus ids and joins the RepeatMasker-based
tools at subfamily level); this port writes the explicit third value:
`region_type` is `provirus` for ERVmap locus rows. An ERVmap row is a
3,220-provirus interval, not a RepeatMasker fragment: a provirus spans both
LTR and internal sequence, so it is neither an LTR fragment nor an
internal-region fragment and carries no LTR/internal suffix. This is
intentional: `ltr` and `internal` classify RepeatMasker fragments for the
other three tools, and assigning a whole provirus to either class would
conflate annotation levels. Downstream filters that select only `ltr` and/or
`internal` (fragment-level filters for the three RepeatMasker-based tools)
therefore still exclude ERVmap locus rows, just as they excluded the upstream
empty value; the explicit label makes proviruses distinguishable and
selectable, and a downstream filter must include `provirus` explicitly (for
example `region_type == "provirus"`) to retain them. Subfamily-level ERVmap
rows are classified `ltr`/`internal` from their subfamily like the other
three tools, which is where cross-tool comparison joins. `milli_div` is also
empty for those rows: a provirus spans several RepeatMasker fragments
and has no single divergence value, while RepeatMasker-derived locus rows
carry their fragment's div. Zero-count rows from Telescope, SQuIRE and ERVmap
are kept. TEcount's zero rows are omitted, as in upstream's
`aggregate_expression.py`; `min_count` filters only the evidence table, never
the long table.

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
| `samtools_sort` | `alignment::samtools_sort` | samtools 1.15.1 | `sort -@ {threads} -m 512M` + index in one rule; upstream's `-@ 8 -m 2G` requests 16 GB against an 8 GB allocation (see Deviations) |
| `gene_counts` | `alignment::featurecounts_pe` / `featurecounts_se` | subread 2.0.1 | same flags incl. `-O` (upstream `44a6673`; a read counts for every gene it overlaps; without `-O` shared reads are `Unassigned_Ambiguity`); `-p` only for paired-end, `-s 0` explicit |
| `build_locus_gtf` | `annotation::build_locus_gtf` | python 3.10.8 | six-family filter instead of the 550-name dictionary (see Deviations); one rmsk fragment = one locus; GTF/exon/map rows sorted by the FASTA index contig order (`reference/genome.fa.fai`), not lexicographic chromosome names; a contig absent from the FASTA index fails closed |
| `build_full_locus_map` | `annotation::build_full_locus_map` | python 3.10.8 | identical; uses the same FASTA-index contig ordering via `reference/genome.fa.fai` |
| `squire_clean_folder` | `annotation::squire_clean_folder` | python 3.10.8 | identical clean_folder written from the unfiltered repeat map, not SQuIRE's native `Build` output; build label fixed to `hg38` |
| `annotation_check` | — | — | diagnostic overlap report over the private provirus GTF; not ported (the port does not depend on that GTF) |
| `ervmap_import` | `ervmap::ervmap_normalize` | python 3.10.8 | port computes ERVmap instead of importing; same normalized provirus table with subfamily |
| `ervmap_provirus_map` | `annotation::ervmap_annotate` | python 3.10.8 | max-overlap assignment to rmsk fragments instead of the private `int_model` catalog |
| — (new) | `annotation::ervmap_bed_sorted` | bedtools 2.31.1 | contig-name guard + BED sort into BAM order |
| `telescope_assign` | `telescope::telescope_assign` | telescope 1.0.3 + samtools 1.18 | identical command; `--attribute` is not passed (its default `locus` equals `gene_id`) |
| `tetranscripts_locus` | `tetranscripts::tetranscripts_count` | TEtranscripts 2.2.3 | identical command |
| `squire_count` | `squire::squire_count` | SQuIRE 0.9.9.92 | same `Count` call on `annotation/squire_clean`; conda instead of the container; `squire_patch` mirrors the shipped upstream patch (`6adb30e`); `--build hg38` fixed |
| `aggregate_shard` + `aggregate_expression` | `aggregate::aggregate_sample` + `merge_aggregate` | python 3.10.8 | port shards per sample (finer than the upstream per-cohort shard), then merges; both write the upstream `cohort` column; `merge_aggregate` consumes the exact `config.aggregate_samples` manifest inputs and deletes stale per-sample files from removed samples/cohorts before rebuilding long/QC/evidence products |
| `export_standard` | — | — | excluded; upstream writes seven standard CSVs (including `telescope_subf_standard.csv`, `73fbced`), while the unified long table is the deliverable here; its telescope subfamily rows already carry the same sums |
| `merge_gene_counts` / `compute_gene_factors` | — | — | excluded; gene counts stay per sample. Upstream's per-cohort median-ratio factors (`3a153c2`) belong to this excluded layer |
| `import_external_gene_counts` | — | — | excluded (precomputed cohort matrices are out of scope). Upstream `9dee9fb` makes the importer fail on an unparseable cell; that hardening is not ported because this workflow ships no importer and never reads an external matrix |
| `squire_map` | — | — | excluded (would rebuild a STAR index per sample) |
| `rule all` | — (DAG targets) | — | every output above is a default target of the chained DAG |

## Tools, versions and key parameters

Versions are exact-pinned in `envs/*.yaml` (conda-forge + bioconda); every direct
dependency carries a full version (or `==`) and `test/test_env_pins.py` audits
them statically and by linux-64 dry-run solve when conda and the network are
available.

| Stage | Tool (version) | Key parameters |
|---|---|---|
| trim | fastp 0.23.4 | `--length_required 36 --qualified_quality_phred 20 --unqualified_percent_limit 40 --n_base_limit 5`; PE adds `--detect_adapter_for_pe` |
| align | STAR 2.7.7a | `--outSAMunmapped Within --outFilterMismatchNmax 15 --outSAMattributes All --outFilterIntronMotifs RemoveNoncanonical --outSAMstrandField intronMotif --twopassMode Basic --quantMode GeneCounts --outSAMtype BAM Unsorted`; `--limitBAMsortRAM` only when `star_limit_bam_sort_ram > 0` |
| sort/index | samtools 1.15.1 | `sort -@ {threads} -m 512M` then `index` (upstream `-m 2G`; 8 x 2 GB exceeded the rule's 8 GB allocation) |
| gene counts | subread 2.0.1 (featureCounts) | `-p` (PE only) `-O -s 0 -t exon -g gene_id` (unstranded, to match the TCASIA matrices; `-O` counts a read for every gene it overlaps, without it reads overlapping multiple genes are `Unassigned_Ambiguity`) |
| ERV definition | python 3.10.8 | `repFamily ∈ {ERV1, ERVK, ERVL, ERVL-MaLR, ERV1?, ERVL?}` — the two `?` families add the five uncertain-family dictionary names (LTR103_Mam, LTR103b_Mam, LTR55, LTR87, LTR89) and reproduce the upstream canonical primary-assembly set (693,078 loci / 550 subfamilies on chr1-22,X,Y; ltr 594,425 + internal 98,653); override `erv_families` to change |
| ERVmap | STAR 2.7.7a + bedtools 2.31.1 | see below (fastp-trimmed reads) |
| assign | telescope 1.0.3 (+ samtools 1.18) | `--max_iter 200 --theta_prior 200000 --ncpu 1` on a name-collated BAM |
| TEcount | TEtranscripts 2.2.3 | `--sortByPos --format BAM --mode multi --GTF <gene_gtf> --TE <te_exon_gtf>` |
| SQuIRE | SQuIRE 0.9.9.92 | `Count --read_length {config.squire_read_length}` (100 in the shipped fixture config; upstream source default 36) on the pipeline BAM over `annotation/squire_clean`, built by `annotation::squire_clean_folder` from the full repeat map rather than native `Build` (Map is not in the DAG); the rule stages `config.gene_gtf` as `<out_dir>/squire/{group}/{sample}/fetch/hg38.gtf` for Count's Stringtie gene quantification and passes `--build hg38`; `squire_patch = "on"` fixes a stock awk bug that crashes all-unique samples |
| aggregate | python 3.10.8 | per-sample long tables merged per cohort; output column `cohort`, matching upstream; ERVmap locus rows labelled `provirus` |

Region labels follow RepeatMasker/RepBase naming: a fragment is `internal` when
its `repName` ends in RepeatMasker's `-int` suffix (`MER41-int`,
`ERV24_Prim-int`, `ERV3-16A3_I-int`, `RLTR45-int`, `IAP-d-int`) or in the
RepBase/Dfam `-I`/`_I` suffix, optionally with an organism code
(`ERVB4_2-I_MM`, `IAPEY4_I`, `PREM2_ZM_I`); every other ERV fragment is `ltr`
(the 5'/3' LTR or a solo LTR). `scripts/region_type.py` implements this
RepeatMasker-fragment classifier for `build_locus_from_rmsk.py`,
`aggregate_expression.py` and `merge_expression.py`; it only produces `ltr` and
`internal`, while ERVmap locus rows receive the explicit third value
`provirus` from `aggregate_expression.py` (see the long-table semantics
above). `test/fixtures/reference/rmsk_regions.txt` is the broad naming
fixture.

## ERVmap: how it's run and pitfalls handled

The source imported ERVmap results, arguing the 3,220-provirus set *is* the
method. This port computes them with the official wrapper's command chain
(STAR strict-unique align → `bedtools coverage`) on the workflow's
**fastp-trimmed reads**, not the raw FASTQ:

```text
STAR --outSAMtype BAM SortedByCoordinate --outFilterMultimapNmax 1 \
     --outFilterMismatchNmax 999 --outFilterMismatchNoverLmax 0.02 \
     --alignIntronMin 20 --alignIntronMax 1000000 --alignMatesGapMax 1000000
samtools index
bedtools coverage -nonamecheck -a ERVmap.bed -b <bam> -counts -sorted
```

The official ERVmap wrapper trims adapters and low-quality bases with btrim
before alignment, so trimming first matches the tool's intent. Feeding ERVmap
the same fastp output the shared alignment consumes also makes the four tools
count the same trimmed read set; using raw FASTQ here would leave ERVmap
untrimmed relative to Telescope, TEtranscripts and SQuIRE. ERVmap still runs
its own STAR alignment because the strict-unique / ≤2% mismatch parameters are
the method.

Output is the same 3,220-row `<sample>ERVresults.txt`. Each pitfall below
produced a *successful-looking but wrong* result before, so each has a guard:

| Pitfall | Guard |
|---|---|
| Chromosome names: the official BED has no `chr`, the genome index does → `-nonamecheck` writes 3,220 zero rows with exit 0 | take the chr-prefixed BED **and** `check_bed_contigs.py` fails before counting when BED contigs are absent from the FASTA index |
| Contig order: BED is lexicographic, the BAM is not → `-sorted` truncates silently | BED re-sorted with `bedtools sort -faidx`; raw row count must equal the BED row count |
| Reads aligned to the genome, not a 3,220-sequence provirus multi-fasta | documented; `--genomeDir` points at the workflow's genome index |
| Inputs untrimmed relative to the other tools | ERVmap's STAR consumes the `fastp` `trim.R1/R2` outputs (asserted by the workflow-hygiene and boundary-stub provenance tests) |

`--limitBAMsortRAM` is passed only when `ervmap_limit_bam_sort_ram > 0` (the
project scripts pinned a host-specific value; set it to reproduce that exact
invocation).

## Deviations from ERV-pipeline

Intentional porting decisions:

- **ERVmap computed, not imported** (above).
- **ERVmap consumes fastp-trimmed reads**: instead of running its own trimming
  stage (the official wrapper's btrim), ERVmap aligns the same
  `fastp/{group}/{sample}` trimmed FASTQ that the shared STAR alignment uses,
  so all four tools quantify one trimmed read set; the strict-unique STAR
  parameters are unchanged. A boundary-stub provenance test asserts the
  trimmed paths, not raw FASTQ.
- **`samtools sort` memory product fits the rule allocation**: upstream runs
  `samtools sort -@ 8 -m 2G` (8 x 2 GB = 16 GB) while allocating 8 GB to the
  rule, which the engine preflight flags as
  `SCI-SORT-THREADS-MEM-PRODUCT` (kernel OOM risk in an 8 GB Slurm cgroup).
  The port keeps 8 threads and the 8 GB allocation but sorts with `-m 512M`
  (8 x 512 MB = 4 GB, leaving room for merge buffers and overhead). This is a
  memory-safety deviation from upstream; output is identical.
  `test_workflow_hygiene.py` asserts `(-m MB) x threads <= memory` and
  `test/run.sh` fails if the engine reports the warning.
- **featureCounts `-O` antisense double-counting is accepted and documented**:
  the engine emits `SCI-FEATURECOUNTS-MULTI-OVERLAP` because `-O` assigns a
  read to every overlapping gene, including opposite-strand overlaps. `-O` is
  upstream's flag (`44a6673`) and is required to keep TCASIA-comparable gene
  matrices: without `-O`, featureCounts reports reads overlapping more than one
  gene as `Unassigned_Ambiguity` and counts them for neither gene. EEF1G is
  fully overlapped by the same-strand lncRNA AP002990.1, so without `-O` their
  shared reads were dropped as `Unassigned_Ambiguity` and EEF1G lost almost all
  of its reads; with `-O`, a read overlapping both genes is counted for both.
  The trade-off is a possible extra count for antisense-overlapping gene pairs
  when a read overlaps both. Gene counts are per-sample and terminal (no merge
  or ERV aggregation consumes them), so ERV products are unaffected. The
  warning is expected, not silenced.
- **SQuIRE's build label is fixed to hg38**: the workflow's references and the
  official ERVmap BED are GRCh38, so there is no `squire_build` knob. The
  clean_folder files are `hg38_all.bed` / `hg38_all_copies.txt`, the fetch GTF
  is `hg38.gtf`, and `squire Count` gets `--build hg38`;
  `scripts/make_squire_clean.py` exits non-zero for any other build label
  instead of writing mislabelled files.
- **Fail-closed shells and scratch**: every rule shell uses
  `set -euo pipefail`; Telescope, TEcount, SQuIRE, samtools sort and ERVmap's
  sorted-STAR rule clean their per-rule `_tmp/{group}.{sample}.*` /
  `_STARtmp` scratch through an `EXIT` trap even on failure. Declared outputs
  are cleared before a rerun; Telescope, TEcount and SQuIRE stage their
  results inside the scratch tree and publish only after a successful
  non-empty check, so a failed run leaves neither a stale nor a partial
  declared output. Non-empty `test -s` guards fail closed on the other rules.
- **Manifest-scoped aggregation**: `merge_aggregate` takes the explicit
  `config.aggregate_samples` manifest (synced with `[[sample_groups]]`) and
  the engine's active `config.samples_list`; `merge_expression.py` filters the
  manifest to active sample ids (failing closed when an active sample is
  missing from the manifest), deletes stale `per_sample/*/*.long.tsv.gz` files
  outside the active manifest, and rebuilds long/QC/evidence only from the
  active manifest. Removing a sample/cohort on a rerun can no longer leave its
  rows, QC entries or subfamily evidence in the merged products.
- **FASTA-order locus outputs**: `build_locus_gtf` and `build_full_locus_map`
  depend on `reference/genome.fa.fai` and pass it to
  `build_locus_from_rmsk.py`, which sorts GTF/exon/map rows by contig order in
  the FASTA index instead of lexicographic `chrom` order; kept contigs absent
  from the index fail closed. This keeps GTF/BED consumers aligned with the
  reference/BAM contig order (the ERVmap BED itself keeps its separate
  `bedtools sort -faidx` step).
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
  change. Internal vs LTR classification follows RepeatMasker `-int` and
  RepBase/Dfam `-I`/`_I` suffixes rather than a bare `-int` suffix test (see
  Tools table).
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

CI pins **oxo-flow v0.36.1** (versioned release tarball verified against the
release `SHA256SUMS`); the daily `compat.yml` workflow separately tests the
latest release. On v0.36.1, `oxo-flow validate` reports 0 errors (plus the
missing-input notice for an unbuilt fixture STAR index), `oxo-flow lint`
reports 0 errors / 17 warnings / 25 info on a fresh clone (7 shell-idiom
notices, 2 missing fixture-index notices, 4 when-gated consumer warnings, 4
pe/se output-collision warnings; a built fixture index removes the 2
missing-index notices), and paired- and single-end dry-runs both pass.

`test/run.sh` executes the full local suite:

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
  live-verification caveats for the 2026-12-21 audit surface changes, and
  metadata/README consistency.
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
- `test/test_mutations.py` — twenty revert-sensitivity mutations, each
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
  reverted to the old claim that the overlapping lncRNA takes EEF1G's reads.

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
validate/lint/dry-run and boundary-stub verified but has not been live-run, and
the synthetic fixture does not exercise hg38-scale resources. The earlier
recorded failure at `squire::squire_count_*` and the manual three-tool aggregate
tables predate this run and are superseded by the four-tool live evidence.

The 2026-12-15 evidence run at `5f13a5bb` (engine 0.35.1) predates the
follow-up audit revision, which changed the workflow surface in five ways:
ERVmap now aligns the same `fastp`-trimmed reads as the shared alignment
(instead of raw FASTQ); every direct conda dependency is exact-pinned
(including SQuIRE's stringtie 1.3.3b, six 1.16.0 and python 2.7.15, and
python 3.10.8 for the other envs); SQuIRE's build label is fixed to `hg38`
with other builds rejected; internal ERV regions are classified using the
RepeatMasker `-int` and RepBase/Dfam `-I`/`_I` conventions; and every rule
shell is strict with EXIT-trap scratch cleanup, stale-output clearing and
staged fail-closed outputs. It also keeps the prior TEcount group-scoped
scratch (`_tmp/{group}.{sample}.tecount`) and the 100 bp fixture matched
`squire_read_length`. Because these changes alter the surface bound to the
evidence pair, the bench will re-test the new surface automatically after
merge; locally, `validate`, `lint`, paired/single-end dry-runs, the full test
suite and the boundary-stub rule tests pass on engine 0.36.1. The
`merge_expression.py` expected-tool guard remains in place (it exits non-zero
when a tool is absent for a sample or for the whole run, instead of writing an
`erv_subfamily_evidence.tsv` whose `n_tools_support` silently drops a tool from
the denominator), and the `squire_patch` mechanism is the same fix as the
source's `patch_squire.py` (`FNR==NR` → `FILENAME==ARGV[1]`), exercised in the
live bench run on the fixture BAMs (not on an hg38 BAM slice). The 2026-12-20
G2 audit fixes — the full SQuIRE Python 2.7 pip closure, the manifest-driven
aggregate stale-output cleanup, and FASTA-index contig ordering for the locus
GTF/exon/map — are covered by the local/CI tests above and likewise require a
fresh bench run to bind new live evidence. The 2026-12-21 audit fixes add two
further surface changes — `samtools sort -m 512M` (within the 8 GB allocation
instead of upstream's `-m 2G`) and the explicit `region_type = "provirus"`
label for ERVmap locus rows (previously empty) — and likewise require a fresh
bench run to bind new live evidence.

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
