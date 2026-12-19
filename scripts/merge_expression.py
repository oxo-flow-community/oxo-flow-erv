#!/usr/bin/env python3
"""Merge the per-sample long tables into the workflow products.

Usage: merge_expression.py PER_SAMPLE_DIR OUTDIR MIN_COUNT [EXPECTED_TOOLS]

PER_SAMPLE_DIR holds one directory per cohort and one <sample>.long.tsv.gz
inside each, i.e. the source project's {tool}/{cohort}/{sample} layout.  The
engine's wildcard is `{group}`, so that is the directory spelling; the table
column is `cohort`, matching upstream.

EXPECTED_TOOLS is a comma-separated list; every sample must contribute a row
for each of them.  Without it a tool that produced nothing (SQuIRE failed, an
ERVmap table went missing) is indistinguishable from a tool with no signal, and
`n_tools_support` silently becomes 2 out of 2 instead of 2 out of 3.

Outputs (all under OUTDIR/aggregate/):
  erv_expression_long.tsv.gz     every per-sample row, concatenated
  qc_per_sample.tsv              per tool x cohort x sample totals, positive
                                 loci and a flag
  erv_subfamily_evidence.tsv.gz  per cohort x subfamily: how many of the three
                                 RepeatMasker-based tools reach MIN_COUNT in any
                                 sample, and whether ERVmap does

The QC table exists so a tool that silently produced nothing is visible instead
of looking like a clean zero.  ZERO_COUNTS is the signature of the chromosome
naming mismatch that once turned a whole cohort's ERVmap output into 3,220 zero
rows.
"""
import collections
import glob
import gzip
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from region_type import classify_region

per_dir, outdir, min_count = sys.argv[1:4]
min_count = float(min_count)
expected = [t for t in (sys.argv[4].split(",") if len(sys.argv) > 4 else []) if t]

os.makedirs(f"{outdir}/aggregate", exist_ok=True)
files = sorted(glob.glob(f"{per_dir}/*/*.long.tsv.gz"))
if not files:
    sys.exit(f"no per-sample tables under {per_dir}")

LONG_HEADER = "tool\tcohort\tsample\tlevel\tfeature\tregion_type\tcount\tmilli_div"
long_out = f"{outdir}/aggregate/erv_expression_long.tsv.gz"
qc = collections.defaultdict(lambda: [0.0, 0])
sup = collections.defaultdict(set)          # (cohort, subfamily) -> tools

# A tool can legitimately contribute zero locus rows to a sample, so presence is
# decided by its own file on disk, not by whether any row survived aggregation.
_TOOL_FILES = {
    "telescope":     "{o}/telescope/{g}/{s}/{s}.report.tsv",
    "tetranscripts": "{o}/tetranscripts/{g}/{s}/{s}.cntTable",
    "squire":        "{o}/squire/{g}/{s}/{s}_TEcounts.txt",
    "ervmap":        "{o}/ervmap/{g}/{s}/{s}.locus.tsv",
}
_groups = {}
for path in files:
    sample = os.path.basename(path)[: -len(".long.tsv.gz")]
    group = os.path.basename(os.path.dirname(path))
    _groups[(group, sample)] = path

if expected:
    missing = []
    for (group, sample) in sorted(_groups):
        for tool in expected:
            f = _TOOL_FILES.get(tool, "").format(o=outdir, g=group, s=sample)
            if not f or not os.path.exists(f):
                missing.append(f"{group}/{sample}:{tool}")
    absent = [t for t in expected
              if all(not os.path.exists(_TOOL_FILES.get(t, "{o}/{g}/{s}").format(
                  o=outdir, g=g, s=s))
                  for g, s in _groups)]
    if absent:
        sys.exit(
            "tool(s) absent from every sample: " + ", ".join(absent) +
            " — the run did not produce them, so n_tools_support would be "
            "computed over a smaller denominator than the workflow declares"
        )
    if missing:
        shown = ", ".join(missing[:5])
        sys.exit(
            f"{len(missing)} per-sample tool output(s) are missing ({shown}"
            + (", ..." if len(missing) > 5 else "") +
            "). Refusing to write an evidence table whose denominator is unknown"
        )

with gzip.open(long_out, "wt") as fo:
    fo.write(LONG_HEADER + "\n")
    for path in files:
        with gzip.open(path, "rt") as fh:
            header = next(fh).rstrip("\n")
            if header != LONG_HEADER:
                sys.exit(f"{path}: unexpected header {header!r}; re-run "
                         "aggregate_sample (the column is `cohort`)")
            for line in fh:
                fo.write(line)
                tool, cohort, sample, level, feature, _reg, cnt, _md = \
                    line.rstrip("\n").split("\t")
                cnt = float(cnt)
                if level == "locus":
                    k = (tool, cohort, sample)
                    qc[k][0] += cnt
                    qc[k][1] += cnt > 0
                elif cnt >= min_count:
                    sup[(cohort, feature)].add(tool)

with open(f"{outdir}/aggregate/qc_per_sample.tsv", "w") as fq:
    fq.write("tool\tcohort\tsample\ttotal_counts\tn_positive_loci\tflag\n")
    for (tool, cohort, sample), (tot, npos) in sorted(qc.items()):
        flag = "ZERO_COUNTS" if tot <= 0 else ("LOW_COUNTS" if tot < 1000 else "OK")
        fq.write(f"{tool}\t{cohort}\t{sample}\t{tot:.1f}\t{npos}\t{flag}\n")

rmsk_tools = {"telescope", "tetranscripts", "squire"}
with gzip.open(f"{outdir}/aggregate/erv_subfamily_evidence.tsv.gz", "wt") as fo:
    fo.write("cohort\tsubfamily\tregion_type\tn_tools_support\tervmap_support\n")
    for (cohort, sf) in sorted(sup):
        tools = sup[(cohort, sf)]
        reg = classify_region(sf)
        n = len(tools & rmsk_tools)
        e = int("ervmap" in tools)
        fo.write(f"{cohort}\t{sf}\t{reg}\t{n}\t{e}\n")

print(f"files={len(files)} cohort_subfamilies={len(sup)}", file=sys.stderr)
