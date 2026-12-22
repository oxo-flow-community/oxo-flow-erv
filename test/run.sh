#!/usr/bin/env bash
# Acceptance test for the oxo-flow-erv port.
# Usage: bash test/run.sh            (uses ./main.oxoflow)
set -euo pipefail
cd "$(dirname "$0")/.."
OXO=${OXO:-oxo-flow}
REQ=0.13.1

echo "==> engine version (>= $REQ required)"
HAVE=$("$OXO" --version 2>/dev/null | head -1 | awk '{print $NF}')
if [ -z "$HAVE" ]; then
    echo "cannot read the oxo-flow version from: $OXO --version"
    exit 1
fi
if [ "$(printf '%s\n%s\n' "$REQ" "$HAVE" | sort -V | head -1)" != "$REQ" ]; then
    echo "oxo-flow $HAVE is too old; this workflow needs >= $REQ"
    echo "(mirrors min_version = 0.13.1 in main.oxoflow; engines do not"
    echo " enforce it themselves — v0.12.0 validates but leaves rule {log}"
    echo " placeholders unexpanded, so real runs fail)"
    exit 1
fi
echo "oxo-flow $HAVE"

echo "==> validate"
"$OXO" validate main.oxoflow

echo "==> lint (warnings are acceptable, errors are not)"
"$OXO" lint main.oxoflow

echo "==> dry-run, paired-end (default)"
"$OXO" dry-run main.oxoflow --samples first:1 > /tmp/oxo-erv-dryrun-pe-$$.txt 2>&1
grep -qE "would (execute|run)" /tmp/oxo-erv-dryrun-pe-$$.txt
# SCI-SORT-THREADS-MEM-PRODUCT means sort's -m x threads exceeds the rule
# allocation; the workflow must never trigger it on either layout.
if grep -q "SCI-SORT-THREADS-MEM-PRODUCT" /tmp/oxo-erv-dryrun-pe-$$.txt; then
    echo "samtools sort memory product exceeds its rule allocation (PE dry-run)"
    exit 1
fi

echo "==> dry-run, single-end"
"$OXO" dry-run main.oxoflow --samples first:1 layout=se > /tmp/oxo-erv-dryrun-se-$$.txt 2>&1
grep -qE "would (execute|run)" /tmp/oxo-erv-dryrun-se-$$.txt
if grep -q "SCI-SORT-THREADS-MEM-PRODUCT" /tmp/oxo-erv-dryrun-se-$$.txt; then
    echo "samtools sort memory product exceeds its rule allocation (SE dry-run)"
    exit 1
fi

echo "==> the two layouts select different alignment rules"
# every rule appears in the plan, but the inactive variant must be skipped.
# Assert on the run/skip marker, not on the reason text or the up-to-date
# state, so the check also passes when a results/ tree already exists.
grep -qE "fastp_pe.*\[(run|skip):" /tmp/oxo-erv-dryrun-pe-$$.txt
grep -q "fastp_se.*\[skip" /tmp/oxo-erv-dryrun-pe-$$.txt
! grep -q "fastp_se.*\[run:" /tmp/oxo-erv-dryrun-pe-$$.txt
grep -qE "fastp_se.*\[(run|skip):" /tmp/oxo-erv-dryrun-se-$$.txt
grep -q "fastp_pe.*\[skip" /tmp/oxo-erv-dryrun-se-$$.txt
! grep -q "fastp_pe.*\[run:" /tmp/oxo-erv-dryrun-se-$$.txt

echo "==> debug: expanded commands contain no literal placeholders"
OUT=$("$OXO" debug main.oxoflow 2>&1)
grep -q '{sample}' <<<"$OUT" && { echo "unexpanded {sample} in debug output"; exit 1; } || true
grep -q '{group}' <<<"$OUT" && { echo "unexpanded {group} in debug output"; exit 1; } || true
grep -q '{config\.' <<<"$OUT" && { echo "unexpanded {config.*} in debug output"; exit 1; } || true

echo "==> the sample group is materialised as a directory level"
OUT=$("$OXO" debug main.oxoflow 2>&1)
grep -q "results/fastp/cohort_a/sample_01/" <<<"$OUT"
grep -q "results/fastp/cohort_b/sample_02/" <<<"$OUT"

echo "==> debug: aggregate manifest/active samples and FASTA-index locus wiring"
grep -q -- '--manifest "cohort_a/sample_01,cohort_b/sample_02"' <<<"$OUT" \
    || { echo "merge_aggregate manifest missing in debug output"; exit 1; }
grep -q -- '--active-samples "sample_01,sample_02"' <<<"$OUT" \
    || { echo "merge_aggregate active samples missing in debug output"; exit 1; }
grep -q 'results/reference/genome.fa.fai' <<<"$OUT" \
    || { echo "locus annotation rules missing FASTA index in debug output"; exit 1; }

echo "==> ERVmap BED contig guard"
printf 'chr1\t12000\nchr2\t8000\n' > /tmp/erv-fai-$$.fai
python3 scripts/check_bed_contigs.py test/fixtures/reference/ERVmap.bed /tmp/erv-fai-$$.fai 2>/dev/null
sed 's/^chr//' test/fixtures/reference/ERVmap.bed > /tmp/erv-noprefix-$$.bed
! python3 scripts/check_bed_contigs.py /tmp/erv-noprefix-$$.bed /tmp/erv-fai-$$.fai 2>/dev/null
rm -f /tmp/erv-fai-$$.fai /tmp/erv-noprefix-$$.bed

echo "==> fixture scripts run"
python3 scripts/build_locus_from_rmsk.py test/fixtures/reference/rmsk.txt \
    "ERV1,ERVK,ERVL,ERVL-MaLR" /tmp/erv-locus-$$.gtf /tmp/erv-map-$$.tsv \
    /tmp/erv-exon-$$.gtf "^chr([0-9]+|X|Y)$" 2>/dev/null
test "$(($(wc -l < /tmp/erv-map-$$.tsv) - 1))" -eq 10
python3 scripts/make_squire_clean.py /tmp/erv-map-$$.tsv /tmp/erv-squire-$$ 2>/dev/null
python3 scripts/annotate_ervmap.py <(sort -k1,1V -k2,2n test/fixtures/reference/ERVmap.bed) \
    /tmp/erv-map-$$.tsv /tmp/erv-annot-$$.tsv 2>/dev/null
test "$(($(wc -l < /tmp/erv-annot-$$.tsv) - 1))" -eq 4
rm -rf /tmp/erv-locus-$$.gtf /tmp/erv-map-$$.tsv /tmp/erv-exon-$$.gtf \
    /tmp/erv-squire-$$ /tmp/erv-annot-$$.tsv /tmp/oxo-erv-dryrun-*-$$.txt

echo "==> default ERV family filter (uncertain ERV1?/ERVL? families)"
python3 test/test_family_filter.py

echo "==> aggregation schema (cohort column, per-cohort products)"
python3 test/test_aggregate.py

echo "==> workflow hygiene (group-scoped scratch, read length, strict shells, provenance, metadata)"
python3 test/test_workflow_hygiene.py

echo "==> environment pin audit (static exact pins; conda linux-64 dry-run solve when available)"
python3 test/test_env_pins.py

echo "==> script branch behavior (region conventions, squire build, ERVmap/Aggregate/Merge branches)"
python3 test/test_scripts_behavior.py

echo "==> rule shell boundary-stub execution (gated branches, provenance, failure/rerun cleanup)"
python3 test/test_rules_execution.py

echo "==> mutation/revert sensitivity"
python3 test/test_mutations.py

echo "PASS"
