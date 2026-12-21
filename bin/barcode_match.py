#!/usr/bin/env python3
"""
Lining up barcodes written by another tool with a matrix's barcode axis (standard library only).

Shared by bin/published_barcodes.py (a publication's cell list against the pipeline's matrix)
and bin/vendor_compare.py (a vendor pipeline's cells against STARsolo's).

    normalise()   a barcode as the pipeline's matrices spell it: no quotes, no trailing
                  '-<digits>' (Cell Ranger and Seurat write 'AAACCCAAGTAAACAC-1')
    match()       exact first; a barcode ending in 'N' on its other bases (Drop-seq tools'
                  repaired beads, bin/n_prefix.py); and, when fewer than half match and
                  either side holds '_', with '_' disregarded (STARsolo joins the segments
                  of a split barcode with '_', alevin-fry concatenates them)
    diagnose()    the likely reason a poor match is poor, with examples of both sides
"""

import re
from collections import Counter
from dataclasses import dataclass
from typing import Dict, Optional, Sequence

from n_prefix import n_prefix_matches

_NUMERIC_SUFFIX = re.compile(r"-\d+$")

# Below this share of listed barcodes found, the separator-insensitive match is tried
_RETRY_BELOW = 0.5


@dataclass
class Match:
    """How a list lines up with a barcode axis."""
    to_axis: Dict[str, str]        # listed barcode -> its spelling on the axis
    matched_on: str                # 'exact', 'exact+N-prefix' or 'separator-insensitive'
    n_listed: int

    @property
    def n_found(self) -> int:
        return len(self.to_axis)

    @property
    def fraction(self) -> float:
        return self.n_found / self.n_listed if self.n_listed else 0.0


def _unquote(value: str) -> str:
    value = value.strip()
    if len(value) >= 2 and value[0] == value[-1] and value[0] in "\"'":
        value = value[1:-1].strip()
    return value


def normalise(barcode: str) -> str:
    """A barcode as the pipeline's matrices spell it: no quotes, no trailing '-<digits>'."""
    return _NUMERIC_SUFFIX.sub("", _unquote(barcode))


def match(listed: Sequence[str], axis: Sequence[str]) -> Match:
    """
    Line ``listed`` up with the barcode ``axis``: exactly (listed Drop-seq barcodes ending in
    'N' on their other bases, see bin/n_prefix.py), or with '_' disregarded.
    """
    axis_set = set(axis)
    exact = {b: b for b in listed if b in axis_set}
    n_prefix = n_prefix_matches(listed, axis, exact)
    if n_prefix:
        exact.update(n_prefix)
    result = Match(exact, "exact+N-prefix" if n_prefix else "exact", len(listed))
    if result.fraction >= _RETRY_BELOW:
        return result
    if not any("_" in b for b in listed[:1000]) and not any("_" in b for b in list(axis)[:1000]):
        return result

    stripped: Dict[str, Optional[str]] = {}
    for b in axis:
        key = b.replace("_", "")
        stripped[key] = None if key in stripped else b      # ambiguous once stripped: not used
    loose = {}
    for b in listed:
        hit = stripped.get(b.replace("_", ""))
        if hit is not None:
            loose[b] = hit
    if len(loose) > len(exact):
        return Match(loose, "separator-insensitive", len(listed))
    return result


def diagnose(listed: Sequence[str], axis: Sequence[str]) -> str:
    """The likely reason a list does not match its matrix, with examples of both."""
    hints = []
    axis = list(axis)
    axis_set = set(axis)
    lengths = Counter(len(b) for b in axis)
    axis_len = lengths.most_common(1)[0][0] if lengths else 0
    # Spread over the whole list: merged tables are usually sorted by library
    listed = list(listed)
    sample = listed[::max(1, len(listed) // 2000)][:2000]

    # A prefix left on the barcodes (a library name, as in GEO's merged tables)
    longer = [b for b in sample if len(b) > axis_len > 0]
    if longer:
        tails = [b for b in longer if b[-axis_len:] in axis_set]
        if len(tails) >= 0.5 * len(longer):
            prefixes = Counter(b[:-axis_len] for b in tails)
            shown = ", ".join(f"'{p}' ({n})" for p, n in prefixes.most_common(3))
            hints.append(
                f"the listed barcodes end in barcodes of this matrix but carry a prefix: {shown}"
                + (". The list mixes several prefixes, i.e. probably several libraries: keep only this "
                   "sample's cells" if len(prefixes) > 1 else "")
                + ". Remove the prefix so only the barcode remains."
            )
    odd = [b for b in sample if re.search(r"[^ACGTNacgtn_]", b)]
    if odd and not hints:
        hints.append(
            f"{len(odd)} of the first {len(sample)} listed barcodes hold characters other than "
            f"A/C/G/T/N and '_' (e.g. '{odd[0]}'): a sample or library name left on them?"
        )
    list_lengths = Counter(len(b) for b in sample)
    list_len = list_lengths.most_common(1)[0][0] if list_lengths else 0
    if list_len and axis_len and list_len != axis_len and not hints:
        hints.append(f"the listed barcodes are mostly {list_len} characters long, this matrix's {axis_len}")
    if not hints:
        hints.append("the barcodes have the same form but few are the same: is this the right sample's list, "
                     "and the same barcode whitelist?")
    examples = (f"Listed: {', '.join(repr(b) for b in sample[:3])}; "
                f"matrix: {', '.join(repr(b) for b in axis[:3])}.")
    return "; ".join(hints) + " " + examples
