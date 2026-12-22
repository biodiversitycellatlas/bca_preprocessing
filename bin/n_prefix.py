#!/usr/bin/env python3
"""
Matching Drop-seq tools' repaired barcodes (standard library only).

A bead that missed one of its barcode synthesis cycles carries an 11-base barcode. Drop-seq
tools (DetectBeadSynthesisErrors) names the repaired cell by those 11 bases followed by 'N'.
The pipeline's own repair (bin/dropseq_barcodes.py) writes it as the same 11 bases followed
by a stand-in base, as STAR holds no N in a barcode. n_prefix_matches() lines the two names
up. It is used by bin/barcode_match.py, which bin/published_barcodes.py (published cell
lists) and bin/vendor_compare.py (a vendor pipeline against STARsolo) share.
"""

from typing import Dict, Iterable, Optional, Sequence


def n_prefix_matches(listed: Sequence[str], axis: Iterable[str], taken: Dict[str, str]) -> Dict[str, str]:
    """
    Listed barcodes ending in 'N' that have no exact match (not in ``taken``), lined up with
    the one ``axis`` barcode of the same length that shares all their other bases. A prefix
    shared by several axis barcodes, or whose barcode is already the match of another listed
    barcode, stays unmatched.
    """
    wanted = {b[:-1]: b for b in listed if b.endswith("N") and len(b) > 1 and b not in taken}
    if not wanted:
        return {}
    used = set(taken.values())
    by_prefix: Dict[str, Optional[str]] = {}
    for b in axis:
        prefix = b[:-1]
        if prefix in wanted and len(b) == len(wanted[prefix]):
            by_prefix[prefix] = None if prefix in by_prefix else b   # ambiguous: not used
    return {wanted[p]: b for p, b in by_prefix.items() if b is not None and b not in used}
