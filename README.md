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
(Snakemake, MIT): same tools and pinned parameters, with the documented
deviations below. The main change is that **ERVmap is computed here**
(STAR + bedtools coverage) instead of imported.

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

Tested with **oxo-flow v0.36.1** (pinned with SHA-256 in CI; the daily
`compat.yml` workflow tests the latest release). The minimum declared by
`main.oxoflow` is `min_version = 0.13.1`; older engines below that are not
supported. Release binary (recommended, checksum-verified):

```bash
curl -fL -o oxo-flow.tar.gz \
  https://github.com/Traitome/oxo-flow/releases/download/v0.36.1/oxo-flow-v0.36.1-x86_64-unknown-linux-gnu.tar.gz
echo "bd5bd067a211aea105c5c8ddb33ab4e17fa243f7a1b9669b13aed504775b158f  oxo-flow.tar.gz" | sha256sum -c -
tar xzf oxo-flow.tar.gz
sudo mv oxo-flow /usr/local/bin/
oxo-flow --version   # expect 0.36.1
```

### 2. Get this workflow

```bash
git clone https://github.com/oxo-flow-community/oxo-flow-erv.git
cd oxo-flow-erv
```

Run commands from the repository root: `reads_dir`, `out_dir` and fixture
paths are relative to the working directory by default.

### 3. Reference data (GRCh38) and runtime

- `genome_fa` — primary assembly FASTA (the workflow writes its own
  `{out_dir}/reference/genome.fa.fai`; a `.fai` beside the FASTA is not
  required)
- `gene_gtf` — GENCODE GTF (featureCounts + TEcount + SQuIRE fetch)
- `rmsk_table` — UCSC `hg38_rmsk.txt` (RepeatMasker table, 17 columns)
- `ervmap_bed` — the ERVmap 3,220-provirus BED **with the `chr` prefix**
  (the official file has none; see [ERVmap](#ervmap-how-its-run-and-pitfalls-handled))
- `star_index_dir` — STAR 2.7.7a index directory. A pre-built index is
  reused when `{star_index_dir}/genomeParameters.txt` exists (the reference
  sentinel). **The shipped `[[references]] star_index_dir` builder is
  hard-coded to the tiny fixture** (`test/fixtures/reference/...`,
  `--sjdbOverhang 99`, `--genomeSAindexNbases 6`) and does **not** follow the
  `[config]` paths: for real hg38 either pre-build the STAR 2.7.7a index at
  `star_index_dir` (including `genomeParameters.txt`) or edit the
  `[[references]]` block (`source`, `output`, `build`: real paths,
  `--sjdbOverhang` = read length − 1, `--genomeSAindexNbases 14` for hg38) —
  simply changing `genome_fa`/`gene_gtf`/`star_index_dir` leaves the builder
  pointing at the fixture. See the example under
  [Running on your own data](#running-on-your-own-data).
- **Reads**: `reads_dir/<sample>_1.fastq.gz` (+ `_2.fastq.gz` when
  `layout = "pe"`), for every sample declared in `[[sample_groups]]`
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

### Shipped fixture run

```bash
# defaults use the tiny fixture kit under test/fixtures/
oxo-flow validate main.oxoflow
oxo-flow dry-run main.oxoflow
oxo-flow run main.oxoflow -j 16
# single-end data: layout = "se"
oxo-flow run main.oxoflow -j 16 layout=se
```

### Running on your own data

1. Put reads under `reads_dir` as `<sample>_1.fastq.gz` (+ `_2.fastq.gz` for
   `layout = "pe"`).
2. Edit `[[sample_groups]]` in `main.oxoflow` — each group is a **cohort**
   (`{group}` directory level) and lists its sample IDs:

   ```toml
   [[sample_groups]]
   name = "my_cohort"
   samples = ["sampleA", "sampleB"]
   ```

3. Keep `config.aggregate_samples` in sync as a comma-separated `GROUP/SAMPLE`
   list (missing active samples fail closed in `merge_aggregate`):

   ```toml
   aggregate_samples = "my_cohort/sampleA,my_cohort/sampleB"
   ```

4. Point `[config]` at real hg38 references (`genome_fa`, `gene_gtf`,
   `rmsk_table`, `ervmap_bed` with `chr` prefix, `star_index_dir`), set
   `squire_read_length` to your read length, and set `layout = "se"` for
   single-end data. For the STAR index either pre-build it at
   `star_index_dir` (must contain `genomeParameters.txt`) or edit the
   `[[references]]` builder as described above. Complete real-reference
   example:

   ```toml
   [config]
   layout = "pe"
   reads_dir = "/path/to/fastq"
   out_dir = "results"
   genome_fa = "/path/to/GRCh38.primary_assembly.genome.fa"
   gene_gtf = "/path/to/gencode.v34.annotation.gtf"
   rmsk_table = "/path/to/hg38_rmsk.txt"
   ervmap_bed = "/path/to/ERVmap.chr.bed"
   star_index_dir = "/path/to/star_index"
   squire_read_length = 100   # set to your actual read length
   aggregate_samples = "my_cohort/sampleA,my_cohort/sampleB"

   [[references]]
   name = "star_index_dir"
   source = "/path/to/GRCh38.primary_assembly.genome.fa"
   output = "/path/to/star_index/genomeParameters.txt"
   build = "mkdir -p /path/to/star_index && STAR --runMode genomeGenerate --genomeDir /path/to/star_index --genomeFastaFiles /path/to/GRCh38.primary_assembly.genome.fa --sjdbGTFfile /path/to/gencode.v34.annotation.gtf --sjdbOverhang 149 --genomeSAindexNbases 14 --runThreadN 8"
   threads = 8
   memory = "16G"
   ```

   (Adjust `--sjdbOverhang` to your read length − 1; if you pre-build the
   index, keep the sentinel `genomeParameters.txt` in `star_index_dir` so the
   builder is skipped.)
5. Validate, preview, then run:

   ```bash
   oxo-flow validate main.oxoflow
   oxo-flow dry-run main.oxoflow
   oxo-flow run main.oxoflow -j 16
   ```

### Configuration defaults and units

| Key | Default | Unit / meaning |
|---|---|---|
| `layout` | `"pe"` | `"pe"` (paired-end, requires `_1`/`_2` FASTQs) or `"se"` (single-end, `_1` only). |
| `reads_dir` | `test/fixtures/raw` | Directory holding `<sample>_1.fastq.gz` (and `_2` for PE). |
| `out_dir` | `results` | Output root; all per-tool outputs live under `{out_dir}/{tool}/{group}/{sample}/`. |
| `genome_fa`, `gene_gtf` | `test/fixtures/reference/genome.fa`, `.../genes.gtf` | Genome FASTA and GENCODE GTF (featureCounts, TEcount, SQuIRE fetch). |
| `rmsk_table`, `ervmap_bed` | `test/fixtures/reference/rmsk.txt`, `.../ERVmap.bed` | UCSC RepeatMasker table and chr-prefixed ERVmap 3,220-provirus BED. |
| `star_index_dir` | `test/fixtures/reference/STAR_index` | STAR 2.7.7a index directory; see the fixture builder note above. |
| `erv_families` | `"ERV1,ERVK,ERVL,ERVL-MaLR,ERV1?,ERVL?"` | Comma-separated RepeatMasker `repFamily` allowlist; define the ERV annotation. |
| `chroms` | `"^chr([0-9]+|X|Y)$"` | Regex keeping primary-assembly contigs (drops alt/fix/random/chrUn). |
| fastp parameters | `fastp_min_length=36`, `fastp_qualified_quality_phred=20`, `fastp_unqualified_percent_limit=40`, `fastp_n_base_limit=5` | Min read length (bp), qualified quality (Phred), unqualified-limit (%), max N bases; PE adds `--detect_adapter_for_pe`. |
| `star_out_filter_mismatch_nmax` | `15` | STAR `--outFilterMismatchNmax` (mismatches per read). |
| `star_limit_bam_sort_ram` | `0` | Bytes for STAR `--limitBAMsortRAM`; `0` omits the flag. |
| `ervmap_multimap_nmax`, `ervmap_mismatch_nover_lmax` | `1`, `0.02` | ERVmap STAR unique-mapping cap and mismatch fraction. |
| `ervmap_align_intron_min`, `ervmap_align_intron_max`, `ervmap_align_mates_gap_max` | `20`, `1000000`, `1000000` | ERVmap STAR intron/mate-gap bounds in bp. |
| `ervmap_limit_bam_sort_ram` | `0` | Bytes for ERVmap STAR `--limitBAMsortRAM`; `0` omits the flag. |
| `telescope_max_iter`, `telescope_theta_prior`, `telescope_ncpu` | `200`, `200000`, `1` | Telescope EM iterations/prior/threads (`ncpu=1` on the name-collated BAM). |
| `squire_read_length` | `100` | Read length in bp used by SQuIRE gene scaling (`Count --read_length`). **Default 100 matches the shipped 100 bp fixtures; set to your actual read length for real data** (upstream source default 36). |
| `squire_patch` | `"on"` | `"on"` patches SQuIRE's `Count.py` to avoid `ZeroDivisionError` on all-uniquely-mapped samples; `"off"` runs stock SQuIRE. |
| `min_count` | `2` | Count threshold (per sample, any sample in cohort) for `erv_subfamily_evidence.tsv`; does not filter per-sample or long tables. Set `1` for raw-count comparison. |
| `aggregate_samples` | `"cohort_a/sample_01,cohort_b/sample_02"` | Explicit `GROUP/SAMPLE` manifest kept in sync with `[[sample_groups]]`; drives `merge_aggregate`. |
| `[workflow] genome_build` | `"hg38"` | Fixed build label (no `squire_build` key; other builds are rejected). |

## Outputs

All outputs are written below `{config.out_dir}` (default `results/`):

```text
{out_dir}/reference/genome.fa.fai                          genome FASTA index (auto)
{out_dir}/reference/ERVmap.sorted.bed                      ERVmap BED sorted to BAM contig order
{out_dir}/fastp/{group}/{sample}/{sample}.trim.R1.fastq.gz (+ .R2, _fastp.html/.json)
{out_dir}/star/{group}/{sample}/Aligned.out.bam (+ {sample}_Log.final.out)
{out_dir}/bam/{group}/{sample}/{sample}.sorted.bam(.bai)   shared coordinate-sorted BAM
{out_dir}/gene_counts/{group}/{sample}/{sample}_featureCounts.txt   gene-level counts
{out_dir}/annotation/te_locus.gtf, te_locus.exon.gtf, te_locus_map.tsv, te_locus_map_full.tsv
{out_dir}/annotation/squire_clean/hg38_all.bed, hg38_all_copies.txt
{out_dir}/annotation/ervmap_annotation.tsv                 provirus -> subfamily mapping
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
{out_dir}/logs/...                                         per-rule logs
```

**How to inspect results.** The main deliverable is
`aggregate/erv_expression_long.tsv.gz` (one long table across tools, cohorts
and samples; columns include `tool`, `cohort`, `sample`, `subfamily`,
`locus_id`, `region_type`, `milli_div`, `count`), with per-sample QC in
`aggregate/qc_per_sample.tsv` (flags such as `LOW_COUNTS` on tiny fixtures)
and cross-tool support in `aggregate/erv_subfamily_evidence.tsv.gz`. Per-tool
calls are under `ervmap/`, `telescope/`, `tetranscripts/` and `squire/`;
gene-level counts are in `gene_counts/`. Which layout rules run is controlled
by `layout` (`pe` or `se`); all listed products are default targets of the
chained DAG.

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
  `test/fixtures/raw` kit, so the default config, `test/run.sh` and CI
  runs are exact for the fixtures. The upstream source default (and the
  `--read_length 36` hard-coded in its rerun scripts) is 36; set this to your
  actual read length for a production run. SQuIRE uses this only to scale its
  own gene counts (`coverage*length/read_length`), not the TE counts.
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

CI pins **oxo-flow v0.36.1** (versioned release tarball verified with
SHA-256); `compat.yml` separately tests the latest release. On v0.36.1,
`oxo-flow validate` reports 0 errors (plus the missing-input notice for an
unbuilt fixture STAR index), `lint` reports 0 errors (warnings are
non-blocking), and paired- and single-end dry-runs pass.

**Tested scope and limitations:** the default paired-end path has been
verified end-to-end with real tools on the synthetic fixture kit; the
single-end branch (`layout = "se"`) is validate/lint/dry-run and
boundary-stub verified but has not been exercised end-to-end; the fixtures do
not exercise hg38-scale resources. The 100 bp fixture-matched
`squire_read_length` must be changed for real reads.

`bash test/run.sh` executes the offline suite: family/chromosome filtering,
aggregate schema and manifest rerun behavior, workflow hygiene, exact env pins
(with linux-64 dry-run solve when conda/network are available), executed
script branches, boundary-stub rule shells for all 22 rules, and 20
revert-sensitivity mutation checks. The detailed test layers, honest coverage
limits and the historical end-to-end verification record are in
[docs/verification.md](docs/verification.md).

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
