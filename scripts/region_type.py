#!/usr/bin/env python3
"""Classify a RepeatMasker ERV fragment name as an internal region or an LTR.

RepeatMasker/RepBase split many LTR retrotransposon families into separate LTR
and internal-region consensuses but never enforced one naming convention:

  * RepeatMasker/UCSC libraries (e.g. hg38_rmsk) name the internal region
    `<name>-int`: MER41-int, HERVK9-int, ERV24_Prim-int, ERV3-16A3_I-int,
    LTR57-int, MLT1A-int, RLTR45-int, IAP-d-int, hakoERV-int.
  * RepBase/Dfam libraries also use an `-I` or `_I` suffix for the internal
    region, sometimes followed by an organism code: ERVB4_2-I_MM, IAPEY4_I,
    PREM2_ZM_I (RepeatMasker issue #288: the maintainer notes `-int` and `-I`
    were both used "so much for consistency"). Some libraries write `_int`.

Every other RepeatMasker ERV fragment is an LTR (5'/3' LTR of a provirus or a
solo LTR), so `classify_region` returns "ltr" by default. This fragment
classifier has only those two region types (`ltr` and `internal`); the
aggregated long table additionally labels ERVmap provirus rows `provirus` in
`aggregate_expression.py`, because a provirus is not a RepeatMasker fragment.
"""
import re

# -int / -INT / _int, or RepBase-style -I / _I, optionally with a short
# organism suffix (e.g. `_MM` or `-Hs`). The suffix must be at the end.
_INTERNAL_RE = re.compile(
    r"[_\-](?:[iI][nN][tT]|[iI])(?:[_\-][A-Za-z0-9]{1,4})?$"
)


def classify_region(rep_name):
    """Return 'internal' for a RepeatMasker internal-region model, else 'ltr'."""
    if rep_name and _INTERNAL_RE.search(rep_name):
        return "internal"
    return "ltr"
