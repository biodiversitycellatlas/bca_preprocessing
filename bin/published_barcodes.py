#!/usr/bin/env python3
"""
A publication's list of cells, for a sample: read it, match it to a matrix, and
either annotate an object with it or name the cells to keep.

The list comes from the samplesheet's ``published_barcodes`` column, one file per
sample. It is used two ways:

    annotate   (any cellfilter_method)   mtx_to_h5ad.py marks which of the called
                                         cells the publication kept, and carries its
                                         annotations (cell type etc.) along
    filter     (cellfilter_method =      the listed cells are the cell call: the
                'published_barcodes')    ``cells`` subcommand names them in the raw
                                         matrix's spelling, and the filter scripts
                                         keep exactly those; ``stats`` then adds the
                                         list's own counts to their statistics

The file
--------
Plain or gzipped; tab- or comma-separated; blank lines and CRLF line ends are fine.

    plain list           one barcode per line; a first line reading 'barcode',
                         'cell', 'cell_id' etc. is taken as a header
    table with header    the first column holds the barcodes, the others are
                         annotations (cell_type, cluster, ...)
    R's write.table      the header is one field shorter than the rows, as R writes
                         row names: the first field of each row is the barcode and
                         every header field names an annotation (the form GEO
                         supplementary cell tables usually take)

A trailing '-<digits>' is stripped from every barcode: Cell Ranger and Seurat write
'AAACCCAAGTAAACAC-1' for what the pipeline's matrices call 'AAACCCAAGTAAACAC'. Any
other prefix (a library name, for instance) has to be removed beforehand, as only
the author of the list knows which library is which sample; a list still carrying
one fails to match, and the error says so.

A column named 'color' or 'colour' (or '<column>_color') gives the colour of each
category of the annotation it sits next to -- the first annotation column, or
<column>. Hex codes, CSS names and R's colour names ('darkorange3') are read
(r_colours.py). It is kept as a palette, not as an annotation.

What the object gets (``annotate``)
-----------------------------------
    obs['in_published_list']           True for a listed cell
    obs['published_<column>']          the list's annotation, NA for unlisted cells;
                                       categorical, in the list's order of appearance
    uns['published_<column>_colors']   the palette, one hex code per category
                                       (scanpy's convention, so sc.pl.* uses it)
    uns['published_barcodes']          n_listed, n_in_object, n_listed_not_in_object,
                                       matched_on, source, and not_in_object: the
                                       listed cells the object lacks ({'barcode': [...],
                                       '<column>': [...]}, '' for no annotation), which
                                       the filtering report looks up among the raw
                                       barcodes to show the cells the pipeline did not call

Matching
--------
Exact first. A listed barcode ending in 'N' that is not on the axis is matched on its
other bases when exactly one axis barcode shares them: Drop-seq tools names a bead with
a repaired synthesis error by its first 11 bases + 'N', DROPSEQ_BARCODES by those bases
+ a stand-in base, as STAR holds no N. When fewer than half of the listed barcodes match
and either side holds '_', the two are compared with it removed: for split-pool protocols STARsolo joins
the barcode segments with '_' and alevin-fry concatenates them, and a published list
may follow either. When the match stays poor, ``diagnose`` says why it probably is:
a prefix left on the list, a different barcode length, non-sequence characters.
"""

import argparse
import gzip
import json
import logging
import os
import re
import sys
from collections import Counter
from dataclasses import dataclass, field
from typing import Dict, List, Optional, Sequence

import numpy as np
import pandas as pd

import r_colours

logger = logging.getLogger("PublishedBarcodes")

IN_LIST_COL = "in_published_list"
COLUMN_PREFIX = "published_"
UNS_KEY = "published_barcodes"
# uns[UNS_KEY][NOT_IN_OBJECT_KEY]: the listed cells the object lacks, with their annotations
NOT_IN_OBJECT_KEY = "not_in_object"
NOT_IN_OBJECT_BARCODE = "barcode"

# A plain list's first line naming its column rather than a cell
_HEADER_NAMES = {
    "barcode", "barcodes", "cell", "cells", "cell_id", "cellid", "cell_barcode",
    "cellbarcode", "cell_barcodes", "cb", "bc", "obs_names", "index", "name", "x", "",
}
_COLOUR_NAMES = {"color", "colour", "colors", "colours"}
_COLOUR_SUFFIX = re.compile(r"^(?P<col>.+?)[._](colou?rs?)$", re.IGNORECASE)
_NUMERIC_SUFFIX = re.compile(r"-\d+$")
_MISSING = {"", "na", "nan", "none", "null"}

# Below this share of listed barcodes found, the separator-insensitive match is tried
_RETRY_BELOW = 0.5


class ListError(Exception):
    """The list cannot be used as it is; the message says why and what to do."""


@dataclass
class PublishedList:
    """A sample's published cells: barcodes (normalised), annotations and palettes."""
    barcodes: List[str]
    annotations: pd.DataFrame                      # index: barcodes; one column per annotation
    colours: Dict[str, Dict[str, str]] = field(default_factory=dict)   # column -> category -> hex
    source: str = ""
    n_suffix_stripped: int = 0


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


# --------------------------------------------------------------------------
# Reading
# --------------------------------------------------------------------------

def _open(path):
    """Text handle on ``path``, through gzip when the file is gzipped (by content, not name)."""
    with open(path, "rb") as fh:
        magic = fh.read(2)
    if magic == b"\x1f\x8b":
        return gzip.open(path, "rt", newline="")
    return open(path, "rt", newline="")


def _unquote(value: str) -> str:
    value = value.strip()
    if len(value) >= 2 and value[0] == value[-1] and value[0] in "\"'":
        value = value[1:-1].strip()
    return value


def normalise(barcode: str) -> str:
    """A barcode as the pipeline's matrices spell it: no quotes, no trailing '-<digits>'."""
    return _NUMERIC_SUFFIX.sub("", _unquote(barcode))


def _split_rows(path: str) -> List[List[str]]:
    with _open(path) as fh:
        lines = [line.rstrip("\r\n") for line in fh]
    lines = [line for line in lines if line.strip()]
    if not lines:
        raise ListError(f"{path} is empty: no barcodes to read.")
    # From the first row as well as the header: R writes a one-column table's header as a
    # single field, with no separator in it
    head = "".join(lines[:2])
    sep = "\t" if "\t" in head else ("," if "," in head else None)
    if sep is None:
        return [[line.strip()] for line in lines]
    return [[_unquote(v) for v in line.split(sep)] for line in lines]


def read_list(path: str) -> PublishedList:
    """Read a published cell list (see the module docstring for the forms it takes)."""
    rows = _split_rows(path)
    widths = {len(r) for r in rows[1:]} or {len(rows[0])}

    if len(rows[0]) == 1 and widths == {1}:
        # Plain list, perhaps with a header line
        first = rows[0][0]
        body = rows[1:] if first.strip().lower() in _HEADER_NAMES else rows
        raw = [r[0] for r in body]
        annot_names: List[str] = []
        values: List[List[str]] = [[] for _ in raw]
    else:
        if len(widths) != 1:
            ragged = next(i for i, r in enumerate(rows[1:], start=2) if len(r) != len(rows[1]))
            raise ListError(
                f"{path}: line {ragged} has {len(rows[ragged - 1])} fields where line 2 has "
                f"{len(rows[1])}; every row needs the same columns."
            )
        width = widths.pop()
        header = rows[0]
        if len(header) == width - 1:
            annot_names = header            # R's write.table: row names have no header field
        elif len(header) == width:
            annot_names = header[1:]
        else:
            raise ListError(
                f"{path}: the header has {len(header)} fields but the rows have {width}; "
                f"expected the same number, or one fewer (R's row names)."
            )
        raw = [r[0] for r in rows[1:]]
        values = [r[1:] for r in rows[1:]]

    if not raw:
        raise ListError(f"{path} has a header but no barcodes.")

    barcodes = [normalise(b) for b in raw]
    if any(not b for b in barcodes):
        raise ListError(f"{path} has an empty barcode on line {barcodes.index('') + 2}.")
    n_stripped = sum(1 for r, b in zip(raw, barcodes) if _unquote(r) != b)

    counts = Counter(barcodes)
    duplicates = [b for b, n in counts.items() if n > 1]
    if duplicates:
        shown = ", ".join(f"'{b}' ({counts[b]}x)" for b in duplicates[:5])
        raise ListError(
            f"{path} names {len(duplicates)} barcode(s) more than once once '-1' style suffixes are "
            f"removed: {shown}{' ...' if len(duplicates) > 5 else ''}. The list probably spans several "
            f"libraries; give each sample a list of its own cells only."
        )

    names = [re.sub(r"\s+", "_", n.strip()) or f"column{i + 1}" for i, n in enumerate(annot_names)]
    frame = pd.DataFrame(values, index=pd.Index(barcodes, name="barcode"), columns=names, dtype=object)
    for col in frame.columns:
        frame[col] = frame[col].map(lambda v: None if str(v).strip().lower() in _MISSING else str(v).strip())

    colours = _take_colours(frame, path)
    annotations = frame[[c for c in frame.columns if c not in colours.get("_dropped", [])]]
    colours.pop("_dropped", None)

    logger.info(
        f"Read {len(barcodes)} cells from {path}"
        + (f" ({n_stripped} with a '-<n>' suffix removed)" if n_stripped else "")
        + (f"; annotations: {', '.join(annotations.columns)}" if len(annotations.columns) else "")
    )
    return PublishedList(barcodes, annotations, colours, os.path.basename(path), n_stripped)


def _take_colours(frame: pd.DataFrame, path: str) -> Dict:
    """
    Pull the colour columns out of ``frame``, as ``{annotation: {category: hex}}``.

    The removed column names are returned under '_dropped'. A colour column is paired
    with '<col>' for '<col>_color', otherwise with the first non-colour column. It is
    used only when each category has one colour and every colour can be read; otherwise
    it is dropped with a warning and the report's own palette applies.
    """
    out: Dict = {"_dropped": []}
    plain = [c for c in frame.columns if c.lower() not in _COLOUR_NAMES and not _COLOUR_SUFFIX.match(c)]
    for col in frame.columns:
        suffix = _COLOUR_SUFFIX.match(col)
        if col.lower() in _COLOUR_NAMES:
            target = plain[0] if plain else None
        elif suffix and suffix.group("col") in frame.columns:
            target = suffix.group("col")
        else:
            continue
        out["_dropped"].append(col)
        if target is None:
            logger.warning(f"{path}: colour column '{col}' has no annotation column to colour; ignored")
            continue
        pairs = frame[[target, col]].dropna()
        per_category = pairs.groupby(target, sort=False)[col].agg(lambda s: sorted(set(s)))
        ambiguous = [c for c, cols in per_category.items() if len(cols) > 1]
        if ambiguous:
            logger.warning(
                f"{path}: '{col}' gives more than one colour for {len(ambiguous)} '{target}' categor(y/ies) "
                f"(e.g. '{ambiguous[0]}'); not used as its palette"
            )
            continue
        palette, unknown = {}, []
        for category, cols in per_category.items():
            hexed = r_colours.to_hex(cols[0])
            if hexed is None:
                unknown.append(cols[0])
            palette[category] = hexed
        if unknown:
            logger.warning(
                f"{path}: '{col}' holds {len(unknown)} value(s) that are not colours "
                f"(e.g. '{unknown[0]}'); not used as the palette of '{target}'"
            )
            continue
        out[target] = palette
    return out


# --------------------------------------------------------------------------
# Matching
# --------------------------------------------------------------------------

def _n_prefix_matches(listed: Sequence[str], axis: Sequence[str], taken: Dict[str, str]) -> Dict[str, str]:
    """
    Listed barcodes ending in 'N' (Drop-seq tools' name for a repaired bead synthesis error)
    that have no exact match, lined up with the one axis barcode sharing all their other
    bases. DROPSEQ_BARCODES writes such a bead as that prefix with a stand-in base, as STAR
    holds no N. A prefix shared by several axis barcodes, or whose barcode is already the
    exact match of another listed barcode, stays unmatched.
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


def match(listed: Sequence[str], axis: Sequence[str]) -> Match:
    """
    Line ``listed`` up with the barcode ``axis``: exactly (listed Drop-seq barcodes ending in
    'N' on their other bases, see _n_prefix_matches), or with '_' disregarded.
    """
    axis_set = set(axis)
    exact = {b: b for b in listed if b in axis_set}
    n_prefix = _n_prefix_matches(listed, axis, exact)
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


# --------------------------------------------------------------------------
# Annotating an object
# --------------------------------------------------------------------------

def not_in_object(plist: PublishedList, m: Match) -> Dict[str, np.ndarray]:
    """
    The listed cells the object lacks, for uns: ``{'barcode': [...], '<column>': [...]}``,
    barcodes as the list spells them and each annotation as text ('' for none). The
    report looks them up among the raw barcodes, so cells the pipeline did not call can
    be compared with those it did.
    """
    missed = [b for b in plist.barcodes if b not in m.to_axis]
    out = {NOT_IN_OBJECT_BARCODE: np.asarray(missed, dtype=str)}
    for col in plist.annotations.columns:
        if col == NOT_IN_OBJECT_BARCODE:
            continue
        values = plist.annotations[col]
        out[col] = np.asarray(["" if values.get(b) is None else str(values.get(b)) for b in missed], dtype=str)
    return out


def annotate(adata, plist: PublishedList, min_match: float = 0.0):
    """
    Mark the listed cells of ``adata`` and carry the list's annotations (see the docstring).

    ``adata`` is the cell-called object, so listed cells the pipeline did not call are
    simply absent; how many is recorded in ``uns``. A list none of whose barcodes are in
    the object is an error, since it can only be the wrong list or the wrong form.
    """
    obs_names = list(map(str, adata.obs_names))
    m = match(plist.barcodes, obs_names)
    if m.n_found == 0:
        raise ListError(
            f"None of the {m.n_listed} barcodes of {plist.source} are among the {adata.n_obs} cells of "
            f"this sample: {diagnose(plist.barcodes, obs_names)}"
        )
    if m.fraction < min_match:
        logger.warning(
            f"Only {m.n_found} of {m.n_listed} listed cells ({m.fraction:.0%}) were called in this sample: "
            f"{diagnose(plist.barcodes, obs_names)}"
        )

    axis_to_listed = {axis_bc: listed for listed, axis_bc in m.to_axis.items()}
    listed_of = pd.Series([axis_to_listed.get(b) for b in obs_names], index=adata.obs_names, dtype=object)

    adata.obs[IN_LIST_COL] = listed_of.notna().to_numpy()
    for col in plist.annotations.columns:
        values = plist.annotations[col]
        categories = list(dict.fromkeys(v for v in values if v is not None))
        mapped = listed_of.map(lambda b: values.get(b) if b is not None else None)
        name = COLUMN_PREFIX + col
        adata.obs[name] = pd.Categorical(mapped.to_numpy(), categories=categories)
        palette = plist.colours.get(col)
        if palette:
            adata.uns[f"{name}_colors"] = np.array([palette[c] for c in categories], dtype=object)

    adata.uns[UNS_KEY] = {
        "source": plist.source,
        "n_listed": int(m.n_listed),
        "n_in_object": int(m.n_found),
        "n_listed_not_in_object": int(m.n_listed - m.n_found),
        "matched_on": m.matched_on,
        NOT_IN_OBJECT_KEY: not_in_object(plist, m),
    }
    logger.info(
        f"{m.n_found} of {m.n_listed} listed cells are in this object of {adata.n_obs} "
        f"({m.matched_on} match); {adata.n_obs - m.n_found} called cells are not in the list"
    )
    return adata


# --------------------------------------------------------------------------
# CLI: name the cells to keep (cellfilter_method = 'published_barcodes')
# --------------------------------------------------------------------------

def _read_axis(path: str) -> List[str]:
    with _open(path) as fh:
        return [line.rstrip("\r\n").split("\t")[0] for line in fh if line.strip()]


def cmd_cells(args) -> int:
    try:
        plist = read_list(args.list)
    except ListError as err:
        logger.error(str(err))
        return 2
    axis = _read_axis(args.barcodes)
    m = match(plist.barcodes, axis)

    report = {
        "sample": args.sample or "",
        "source": plist.source,
        "n_listed": m.n_listed,
        "n_found": m.n_found,
        "fraction_found": round(m.fraction, 4),
        "matched_on": m.matched_on,
        "min_match": args.min_match,
        "n_suffix_stripped": plist.n_suffix_stripped,
        "not_found_examples": [b for b in plist.barcodes if b not in m.to_axis][:20],
    }

    if m.n_found == 0 or m.fraction < args.min_match:
        logger.error(
            f"Only {m.n_found} of the {m.n_listed} barcodes in {plist.source} ({m.fraction:.1%}) are in this "
            f"sample's matrix ({args.barcodes}), below published_barcodes_min_match = {args.min_match}: "
            f"{diagnose(plist.barcodes, axis)}"
        )
        return 2

    if m.n_found < m.n_listed:
        logger.warning(
            f"{m.n_listed - m.n_found} of the {m.n_listed} listed barcodes are not in the matrix and are "
            f"left out (e.g. {', '.join(report['not_found_examples'][:3])})"
        )
    # In the matrix's order and spelling, which the filter scripts look up as they are
    keep = set(m.to_axis.values())
    with open(args.output, "w") as fh:
        for b in axis:
            if b in keep:
                fh.write(f"{b}\n")
                keep.discard(b)
    if args.report:
        with open(args.report, "w") as fh:
            json.dump(report, fh, indent=4)
    logger.info(f"{m.n_found} of {m.n_listed} listed cells found in the matrix ({m.matched_on} match) -> {args.output}")
    return 0


def cmd_stats(args) -> int:
    """
    Add the list's own counts to a filter script's statistics. The filter scripts see only
    the cells ``cells`` found, so they know neither the list's length nor the barcodes the
    sample does not have: those come from the match report.
    """
    with open(args.report) as fh:
        report = json.load(fh)
    with open(args.stats) as fh:
        stats = json.load(fh)
    stats["n_listed"] = int(report["n_listed"])
    stats["n_listed_not_on_axis"] = int(report["n_listed"]) - int(report["n_found"])
    stats["matched_on"] = report.get("matched_on")
    with open(args.stats, "w") as fh:
        json.dump(stats, fh, indent=4)
    return 0


def main(argv=None) -> int:
    logging.basicConfig(level=logging.INFO, format="%(asctime)s [%(levelname)s] %(message)s",
                        handlers=[logging.StreamHandler(sys.stdout)])
    parser = argparse.ArgumentParser(description="Published cell lists: match a sample's list to its matrix.")
    sub = parser.add_subparsers(dest="command", required=True)
    cells = sub.add_parser("cells", help="Write the listed cells as the raw matrix spells them, one per line.")
    cells.add_argument("--list", required=True, help="The sample's published cell list")
    cells.add_argument("--barcodes", required=True,
                       help="The raw matrix's barcode axis (STARsolo barcodes.tsv[.gz], alevin-fry quants_mat_rows.txt)")
    cells.add_argument("--output", required=True, help="The cells to keep, one barcode per line")
    cells.add_argument("--report", default=None, help="JSON with how the list matched")
    cells.add_argument("--min_match", type=float, default=0.5,
                       help="Least share of listed barcodes that must be in the matrix (default 0.5)")
    cells.add_argument("--sample", default=None, help="Sample name, recorded in --report")
    stats = sub.add_parser("stats", help="Add the list's counts from a cells --report to the filter's statistics JSON.")
    stats.add_argument("--report", required=True, help="The JSON written by cells --report")
    stats.add_argument("--stats", required=True, help="The filter script's statistics JSON, updated in place")
    args = parser.parse_args(argv)
    return cmd_cells(args) if args.command == "cells" else cmd_stats(args)


if __name__ == "__main__":
    sys.exit(main())
