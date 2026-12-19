#!/usr/bin/env python3
"""Generate SQuIRE's clean_folder from the locus map (no Build/Clean run).

SQuIRE's `Count` only needs two files inside --clean_folder:
  <build>_all.bed          9 columns: chrom start end TE_ID milliDiv strand start end rgb
                           TE_ID = chrom|start|end|Subfamily:Family:Class|milliDiv|strand
  <build>_all_copies.txt   4 columns: Subfamily:Family:Class Copies Tot.Length Avg.Length

Why not `squire Build`: Build downloads the current UCSC rmsk over the network
and merges adjacent fragments with bedtools.  This workflow wants the opposite —
the same unmerged fragment coordinates the other tools see — so the folder is
written here instead.

The build label names both files and must match the references the map was
built from.  This workflow is GRCh38/hg38-only (the official ERVmap BED and the
documented reference kit are hg38), so only hg38 is accepted; any other label
fails before SQuIRE can silently read a mislabelled clean_folder.

Count uses the FULL repeat set, not just ERVs: with an ERV-only reference the
multi-mapper bookkeeping loses its anchor and counts of high-copy subfamilies
collapse.  Call this script with the full-TE map for the real run.

Usage: make_squire_clean.py LOCUS_MAP OUTDIR [BUILD]
"""
import csv
import os
import sys
from collections import defaultdict

SUPPORTED_BUILDS = ("hg38",)

map_in, outdir = sys.argv[1:3]
build = sys.argv[3] if len(sys.argv) > 3 else "hg38"
if build not in SUPPORTED_BUILDS:
    sys.exit(
        f"unsupported SQuIRE build {build!r}; supported builds: "
        f"{', '.join(SUPPORTED_BUILDS)} (the workflow's references are hg38/GRCh38)"
    )
os.makedirs(outdir, exist_ok=True)

copies = defaultdict(int)
lengths = defaultdict(int)

bed_path = os.path.join(outdir, f"{build}_all.bed")
copies_path = os.path.join(outdir, f"{build}_all_copies.txt")

with open(bed_path, "w") as fb:
    for r in csv.DictReader(open(map_in), delimiter="\t"):
        start, end = int(r["start"]), int(r["end"])
        sub = f'{r["subfamily"]}:{r["family"]}:{r["rep_class"]}'
        md = r.get("milli_div") or "0"
        te_id = f'{r["chr"]}|{start}|{end}|{sub}|{md}|{r["strand"]}'
        fb.write("\t".join([r["chr"], str(start), str(end), te_id, md,
                            r["strand"], str(start), str(end), "94,137,255"]) + "\n")
        copies[sub] += 1
        lengths[sub] += end - start

with open(copies_path, "w") as fc:
    fc.write("Subfamily:Family:Class\tCopies\tTot.Length\tAvg.Length\n")
    for sub in sorted(copies):
        fc.write(f"{sub}\t{copies[sub]}\t{lengths[sub]}\t"
                 f"{lengths[sub] / copies[sub]:.2f}\n")

print(f"bed_rows={sum(copies.values())} subfamilies={len(copies)}", file=sys.stderr)
