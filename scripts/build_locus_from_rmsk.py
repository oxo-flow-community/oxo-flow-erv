#!/usr/bin/env python3
"""Build the locus-level ERV annotation directly from a UCSC RepeatMasker table.

One file is the source of every annotation attribute (coordinates, subfamily,
family, class, strand and milliDiv), so nothing is mixed across releases.  One
RepeatMasker fragment becomes one locus: fragments are *not* merged, because
merging rules are hand-made and cannot be reproduced, and fragments can always
be aggregated upward while merged loci cannot be split back.

Usage:
  build_locus_from_rmsk.py RMSK FAMILIES GTF MAP EXON [CHROMS] [FAI]

  RMSK      UCSC rmsk table (hg38_rmsk.txt, 17 columns, 0-based coords)
  FAMILIES  comma-separated repFamily values to keep ("-" keeps every family)
  GTF/MAP/EXON  output paths, "-" to skip one of them
  CHROMS    regex of accepted chromosomes, default ^chr([0-9]+|X|Y)$
  FAI       FASTA index whose contig order defines the output order (GFF/GTF
            and BED consumers such as TEcount/featureCounts expect reference
            contig order); "-" or omitted falls back to lexicographic order
            for standalone use. Every accepted contig must be in the index
            when FAI is supplied.

RMSK columns used (0-based): 2 milliDiv, 5 genoName, 6 genoStart, 7 genoEnd,
9 strand, 10 repName, 11 repClass, 12 repFamily.

The ERV-SQL platform's 550-subfamily dictionary also contains five names whose
RepeatMasker repFamily is uncertain: LTR103_Mam/LTR103b_Mam (ERV1?) and
LTR55/LTR87/LTR89 (ERVL?).  Passing those two `?` families together with the
four certain ones reproduces the dictionary's 550-subfamily / 693,078-locus
set on chr1-22,X,Y; the non-dictionary ERV1?/ERVL? names have no primary copies.

Map columns:
  locus_id, subfamily, family, rep_class, region_type, chr, start, end,
  strand, milli_div
"""
import os
import re
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from region_type import classify_region

rmsk_in, families_in, gtf_out, map_out, exon_out = sys.argv[1:6]
chrom_re = re.compile(sys.argv[6] if len(sys.argv) > 6 else r"^chr([0-9]+|X|Y)$")
fai_in = sys.argv[7] if len(sys.argv) > 7 else "-"

families = None if families_in == "-" else set(families_in.split(","))

recs = {}
with open(rmsk_in) as fh:
    for line in fh:
        p = line.split()
        if len(p) < 13:
            continue
        chrom, start, end, strand = p[5], int(p[6]), int(p[7]), p[9]
        rep, cls, fam, md = p[10], p[11], p[12], p[2]
        if not chrom_re.match(chrom):
            continue
        if families is not None and fam not in families:
            continue
        # duplicate rows appear in some rmsk dumps; keep the first one
        recs.setdefault((rep, chrom, start, end, strand), (fam, cls, md))

contig_rank = None
if fai_in != "-":
    contig_rank = {}
    with open(fai_in) as fh:
        for line in fh:
            fields = line.split()
            if not fields:
                continue
            if fields[0] in contig_rank:
                sys.exit(f"ERROR: duplicate contig {fields[0]!r} in FASTA index {fai_in}")
            contig_rank[fields[0]] = len(contig_rank)
    if not contig_rank:
        sys.exit(f"ERROR: empty FASTA index {fai_in}")
    missing = sorted({key[1] for key in recs} - set(contig_rank))
    if missing:
        sys.exit(
            "ERROR: RepeatMasker contig(s) absent from FASTA index {}: {}".format(
                fai_in, ", ".join(missing[:10]) + (" ..." if len(missing) > 10 else "")
            )
        )


def locus_sort_key(item):
    rep, chrom, start, end, strand = item[0]
    if contig_rank is None:
        return (chrom, start, end, rep, strand)
    return (contig_rank[chrom], start, end, rep, strand)


fo = open(gtf_out, "w") if gtf_out != "-" else None
fe = open(exon_out, "w") if exon_out != "-" else None
n_int = 0
with open(map_out, "w") as fm:
    fm.write("locus_id\tsubfamily\tfamily\trep_class\tregion_type\t"
             "chr\tstart\tend\tstrand\tmilli_div\n")
    for (rep, chrom, start, end, strand), (fam, cls, md) in sorted(
        recs.items(), key=locus_sort_key
    ):
        locus = f"{rep}__{chrom}_{start}_{end}_{strand}"
        # RepeatMasker/RepBase internal models use -int or -I/_I suffixes;
        # everything else is an LTR fragment (see scripts/region_type.py).
        reg = classify_region(rep)
        n_int += reg == "internal"
        attr = (
            f'gene_id "{locus}"; transcript_id "{locus}"; locus "{locus}"; '
            f'repName "{rep}"; repFamily "{fam}"; repClass "{cls}"; '
            f'family_id "{fam}"; class_id "{cls}"; '
            f'subfamily "{rep}"; region_type "{reg}"; milliDiv "{md}";'
        )
        line = "\t".join([chrom, "rmsk", "gene", str(start + 1), str(end),
                          ".", strand, ".", attr]) + "\n"
        if fo:
            fo.write(line)
        if fe:
            # TEcount wants one exon per locus; same coordinates, type exon
            fe.write(line.replace("\trmsk\tgene\t", "\trmsk\texon\t"))
        fm.write(f"{locus}\t{rep}\t{fam}\t{cls}\t{reg}\t{chrom}\t{start}\t{end}"
                 f"\t{strand}\t{md}\n")

if fo:
    fo.close()
if fe:
    fe.close()

print(f"loci={len(recs)} internal={n_int} ltr={len(recs) - n_int}", file=sys.stderr)
