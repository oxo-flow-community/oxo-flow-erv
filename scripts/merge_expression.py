#!/usr/bin/env python3
"""Merge the per-sample long tables into the workflow products.

Usage:
  merge_expression.py PER_SAMPLE_DIR OUTDIR MIN_COUNT [EXPECTED_TOOLS]
      --manifest GROUP/SAMPLE[,GROUP/SAMPLE...] [--active-samples ID[,ID...]]
      [--input FILE ...]

PER_SAMPLE_DIR holds one directory per cohort and one <sample>.long.tsv.gz
inside each, i.e. the source project's {tool}/{cohort}/{sample} layout.  The
engine's wildcard is `{group}`, so that is the directory spelling; the table
column is `cohort`, matching upstream.

MANIFEST is the current cohort/sample manifest (the rule passes
config.aggregate_samples, kept in sync with [[sample_groups]]).  Only the
active manifest's exact long tables are merged; stale per_sample/*/*.long.tsv.gz
files left by a removed sample or cohort are deleted before the merged
products are written, so they cannot leak into the long table, QC rows or
subfamily evidence.  --active-samples (the engine-injected config.samples_list)
filters the manifest to the active sample ids and fails closed if an active
sample is missing from the manifest (for example a newly added sample whose
manifest entry was forgotten).  --input is an optional verification list: when
supplied it must equal the active manifest's files exactly.

EXPECTED_TOOLS is a comma-separated list; every sample must contribute a row
for each of them.  Without it a tool that produced nothing (SQuIRE failed, an
ERVmap table went missing) is indistinguishable from a tool with no signal, and
`n_tools_support` silently becomes 2 out of 2 instead of 2 out of 3.

Outputs (all under OUTDIR/aggregate/):
  erv_expression_long.tsv.gz     every manifest per-sample row, concatenated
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
import argparse
import collections
import glob
import gzip
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from region_type import classify_region


def fail(message):
    sys.exit(message)


parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
parser.add_argument("per_dir")
parser.add_argument("outdir")
parser.add_argument("min_count", type=float)
parser.add_argument("expected_tools", nargs="?", default="")
parser.add_argument("--manifest", required=True,
                    help="comma-separated current GROUP/SAMPLE entries")
parser.add_argument("--active-samples", default=None,
                    help="comma-separated active sample ids (config.samples_list)")
parser.add_argument("--input", dest="inputs", nargs="*", default=[],
                    help="optional per-sample long tables to verify against the manifest")
args = parser.parse_args()

per_dir = args.per_dir
outdir = args.outdir
min_count = args.min_count
expected = [t for t in args.expected_tools.split(",") if t]


def parse_manifest(spec):
    if not spec.strip():
        fail("manifest is empty; pass the current group/sample list")
    entries = []
    for raw in spec.split(","):
        item = raw.strip()
        parts = item.split("/")
        if (len(parts) != 2 or not all(parts)
                or any(part in (".", "..") or "\\" in part for part in parts)):
            fail(f"invalid manifest entry {raw!r}; expected GROUP/SAMPLE")
        entries.append((parts[0], parts[1]))
    if len(entries) != len(set(entries)):
        fail(f"duplicate manifest entry in {spec!r}")
    return sorted(entries)


entries = parse_manifest(args.manifest)

if args.active_samples is not None:
    active = {s for s in args.active_samples.split(",") if s}
    manifest_samples = {sample for _group, sample in entries}
    missing_active = sorted(active - manifest_samples)
    if not active or missing_active:
        fail(
            "manifest samples do not match active samples: missing_from_manifest={} "
            "manifest={} active={}".format(
                ",".join(missing_active),
                ",".join(sorted(manifest_samples)), ",".join(sorted(active))
            )
        )
    # Samples present in the static manifest but not active are stale (removed
    # sample or cohort) or filtered by --samples; only active pairs are merged.
    entries = [entry for entry in entries if entry[1] in active]
    if not entries:
        fail("no manifest entries for active samples: " + ",".join(sorted(active)))

per_dir_abs = os.path.abspath(per_dir)
expected_paths = {
    (group, sample): os.path.normpath(
        os.path.join(per_dir_abs, group, sample + ".long.tsv.gz"))
    for group, sample in entries
}
expected_set = set(expected_paths.values())
if args.inputs:
    input_abs = [os.path.abspath(path) for path in args.inputs]
    if len(input_abs) != len(set(input_abs)):
        fail("duplicate --input path")
    if set(input_abs) != expected_set:
        missing = sorted(expected_set - set(input_abs))
        unexpected = sorted(set(input_abs) - expected_set)
        fail(
            "--input paths do not match the manifest: missing={} unexpected={}".format(
                missing, unexpected
            )
        )
for group, sample in entries:
    path = expected_paths[(group, sample)]
    if not os.path.isfile(path):
        fail(f"missing per-sample long table for {group}/{sample}: {path}")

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
_groups = {(group, sample): expected_paths[(group, sample)]
           for group, sample in entries}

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

# Delete stale per-sample products left by a removed sample or cohort.  This
# runs only after the manifest, active-sample check, current inputs and
# expected-tool denominator have all been validated.
allowed = expected_set
removed = []
for stale in sorted(glob.glob(os.path.join(per_dir_abs, "*", "*.long.tsv.gz"))):
    if os.path.normpath(stale) not in allowed:
        os.unlink(stale)
        removed.append(stale)
if os.path.isdir(per_dir_abs):
    for group_dir in sorted(glob.glob(os.path.join(per_dir_abs, "*"))):
        if os.path.isdir(group_dir) and not os.listdir(group_dir):
            os.rmdir(group_dir)

files = [expected_paths[entry] for entry in entries]
if not files:
    fail(f"no per-sample tables for manifest {args.manifest!r}")

os.makedirs(f"{outdir}/aggregate", exist_ok=True)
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

print(f"files={len(files)} removed_stale={len(removed)} "
      f"cohort_subfamilies={len(sup)}", file=sys.stderr)
