#!/usr/bin/env python3
"""
Split a publication's cell table that spans several libraries into one
``published_barcodes`` list per sample of a samplesheet.

Supplementary cell tables (GEO's ``*.cell_annotations.tsv.gz``, a Seurat object's
metadata) usually hold every library of a species in one file, each cell named
``<library>_<barcode>``; GSE234601's, for instance:

    cell_type   broad_cell_type   color                          (R's write.table: the
    H13_4_ACME_10x_10kc_AAACCCAAGAGAAGGT-1   epithelia_ventral  epithelia  orchid1   header has no field
    Plac01_H1_H13_10XscRNAseq_10kc_AAACCCACACTTGGCG-1  ...                            for the row names)

Some tables put the library after the barcode instead, as anndata's concat (index_unique)
writes them: ``AAACCCAAGAGCTTTC-bob_1``.

The pipeline wants one list per sample, holding only the barcode, so each row is split
into its library and its barcode (``--barcode_regex``, by default a run of A/C/G/T/N with
its '-1'), and the library is matched to a sample. The barcode ends the name
('<library>_<barcode>') or starts it ('<barcode>-<library>'); when both fit, the longer
barcode wins, so 'AAACCCAAGAGCTTTC-rep_A' is library 'rep_A', not barcode 'A':

    keys        every sample is known by its name, the folder of each of its FASTQs or
                CRAMs (H13_4_ACME_10x/H13_4_ACME_10x_S1_L001_R2_001.fastq.gz gives
                'H13_4_ACME_10x'), and that file's name without the Illumina suffix
                (_S1_L001_R2_001) and extension. A key two samples share, such as a
                folder holding every library, is dropped.
    matching    the longest key the prefix starts with wins, provided the prefix goes
                on with '_', '-' or '.' or ends there, so 'H2_1' does not take 'H2_10'.
                'H13_4_ACME_10x_10kc' is H13_4_ACME_10x's; the '_10kc' is ignored.
                When no key fits as written, case is ignored: 'Ocupat01_OPB' is 'ocupat01'.
    --map       LIBRARY=SAMPLE pairs, tried first, for libraries named otherwise. A
                library given several times goes to each sample named: two samples
                that are the same cells (the library analysed twice) get the same list.
    --sample    a table of one library, its cells named by barcode alone (or all with
                the same prefix): every cell goes to this sample, nothing is matched.
                Given several times, each sample named gets every cell: samples that
                are the same cells, such as the sequencing runs of one library kept as
                separate samples, get the same list.
    --dge       the table is a digital expression matrix (genes x cells), as Drop-seq
                tools writes them and GEO holds them for Drop-seq studies: the cells are
                its header ('Cells_Head1_TCTATTCCTTAN'), and the lists hold barcodes only.

Each sample with cells gets ``<outdir>/<sample>.published.tsv.gz``: a header
(``barcode`` and the table's own columns, colours included) and one row per cell, the
barcode with its '-1' as the table gives it (published_barcodes.py strips it). A table
library that matches no sample, and a sample that gets no cell, are named in a
warning: in a mixed-species library each species' table only holds the cells assigned
to it, so a sample may well have none. ``--samplesheet_out`` writes the samplesheet
again with the ``published_barcodes`` column filled in (absolute paths), leaving the
rows of samples without cells as they were.
"""

import argparse
import csv
import gzip
import logging
import os
import re
import sys
from collections import Counter, OrderedDict

logging.basicConfig(level=logging.INFO, format="%(asctime)s [%(levelname)s] %(message)s",
                    handlers=[logging.StreamHandler(sys.stdout)])
logger = logging.getLogger("PublishedListsFromTable")

DEFAULT_BARCODE_REGEX = r"[ACGTN]+(?:-\d+)?$"
# The samplesheet columns naming a sample's read files
READ_COLUMNS = ("fastq_cDNA", "fastq_BC_UMI", "fastq_indices", "cram")
READ_EXTENSIONS = re.compile(r"\.(fastq|fq|cram|bam)(\.gz)?$", re.IGNORECASE)
ILLUMINA_SUFFIX = re.compile(r"_S\d+(_L\d+)?(_[RI]\d)(_\d+)?$")
# What may follow a library name inside the prefix
KEY_BOUNDARY = "_-."

# As published_barcodes.py reads a list (kept standard-library only here, so the split runs
# on any Python): a plain list's header names, and the '-<digits>' suffix it strips
HEADER_NAMES = {
    "barcode", "barcodes", "cell", "cells", "cell_id", "cellid", "cell_barcode",
    "cellbarcode", "cell_barcodes", "cb", "bc", "obs_names", "index", "name", "x", "",
}
NUMERIC_SUFFIX = re.compile(r"-\d+$")


class TableError(Exception):
    """The table or the samplesheet cannot be split as they are; the message says why."""


# --------------------------------------------------------------------------
# The samplesheet
# --------------------------------------------------------------------------

def read_samplesheet(path):
    """``(fieldnames, rows)`` of the samplesheet, as csv.DictReader reads it."""
    with open(path, newline="") as fh:
        reader = csv.DictReader(fh)
        rows = list(reader)
        fields = list(reader.fieldnames or [])
    if "sample" not in fields:
        raise TableError(f"{path} has no 'sample' column")
    return fields, rows


def file_keys(value):
    """The library names a samplesheet path gives: its folder and its own name, trimmed."""
    keys = []
    for part in str(value or "").split():
        path = part.rstrip("/")
        if not path:
            continue
        folder = os.path.basename(os.path.dirname(path))
        stem = READ_EXTENSIONS.sub("", os.path.basename(path))
        trimmed = ILLUMINA_SUFFIX.sub("", stem)
        for key in (folder, trimmed, stem):
            if key and key not in (".", "..") and not any(ch in key for ch in "*?[]{}"):
                keys.append(key)
    return keys


def sample_keys(rows, mapping):
    """
    ``{key: (sample, ...)}``: each sample's name and the names its read files give, without
    the keys two samples share; ``mapping`` (--map) is added on top and wins, and may give
    a library several samples.
    """
    owners = {}
    for row in rows:
        sample = (row.get("sample") or "").strip()
        if not sample:
            continue
        keys = [sample]
        for col in READ_COLUMNS:
            keys += file_keys(row.get(col))
        for key in keys:
            owners.setdefault(key, set()).add(sample)
    shared = {k: sorted(s) for k, s in owners.items() if len(s) > 1}
    for key, samples in sorted(shared.items()):
        logger.info(f"'{key}' names several samples ({', '.join(samples)}); not used to match libraries")
    keys = {k: (next(iter(s)),) for k, s in owners.items() if len(s) == 1}

    known = {(row.get("sample") or "").strip() for row in rows}
    for library, samples in mapping.items():
        for sample in samples:
            if sample not in known:
                raise TableError(f"--map {library}={sample}: '{sample}' is not a sample of the samplesheet")
        keys[library] = tuple(samples)
    return keys


def parse_map(pairs):
    out = OrderedDict()
    for pair in pairs or []:
        library, sep, sample = pair.partition("=")
        if not sep or not library or not sample:
            raise TableError(f"--map takes LIBRARY=SAMPLE, got {pair!r}")
        samples = out.setdefault(library, [])
        if sample not in samples:
            samples.append(sample)
    return out


def match_library(prefix, keys, mapping):
    """
    The samples (a tuple, of one but for a --map library given several) whose key is the
    longest start of ``prefix`` (--map keys first), or None. Case counts unless no key fits
    with it ('Ocupat01_OPB' is then sample 'ocupat01').
    """
    def fits(key, fold):
        p, k = (prefix.lower(), key.lower()) if fold else (prefix, key)
        return p == k or (p.startswith(k) and p[len(k)] in KEY_BOUNDARY)

    for candidates in (list(mapping), list(keys)):
        for fold in (False, True):
            hits = [k for k in candidates if fits(k, fold)]
            if not hits:
                continue
            longest = max(len(k) for k in hits)
            found = sorted({keys[k] for k in hits if len(k) == longest})
            if len(found) > 1:
                names = sorted({s for samples in found for s in samples})
                logger.warning(f"Library '{prefix}' fits several samples when case is ignored "
                               f"({', '.join(names)}); --map {prefix}=<sample> picks one")
                return None
            return found[0]
    return None


# --------------------------------------------------------------------------
# The table
# --------------------------------------------------------------------------

def _open(path):
    """Text handle on ``path``, through gzip when it is gzipped (by content, not name)."""
    with open(path, "rb") as fh:
        magic = fh.read(2)
    if magic == b"\x1f\x8b":
        return gzip.open(path, "rt", newline="")
    return open(path, "rt", newline="")


def _unquote(value):
    value = value.strip()
    if len(value) >= 2 and value[0] == value[-1] and value[0] in "\"'":
        value = value[1:-1].strip()
    return value


def _split_rows(path):
    """The table's non-blank lines split on tabs, else commas (published_barcodes._split_rows)."""
    with _open(path) as fh:
        lines = [line.rstrip("\r\n") for line in fh]
    lines = [line for line in lines if line.strip()]
    if not lines:
        raise TableError(f"{path} is empty: no cells to read.")
    head = "".join(lines[:2])
    sep = "\t" if "\t" in head else ("," if "," in head else None)
    if sep is None:
        return [[_unquote(line)] for line in lines]
    return [[_unquote(v) for v in line.split(sep)] for line in lines]


def read_table(path):
    """``(annotation names, [(name, [values])])`` of a cell table, in any form read_list reads."""
    rows = _split_rows(path)
    if len(rows[0]) == 1 and {len(r) for r in rows[1:]} <= {1}:
        first = rows[0][0]
        body = rows[1:] if first.strip().lower() in HEADER_NAMES else rows
        return [], [(r[0], []) for r in body]

    widths = {len(r) for r in rows[1:]}
    if len(widths) != 1:
        ragged = next(i for i, r in enumerate(rows[1:], start=2) if len(r) != len(rows[1]))
        raise TableError(f"{path}: line {ragged} has {len(rows[ragged - 1])} fields where line 2 has "
                         f"{len(rows[1])}; every row needs the same columns.")
    width = widths.pop()
    header = rows[0]
    if len(header) == width - 1:
        names = header                          # R's write.table
    elif len(header) == width:
        names = header[1:]
    else:
        raise TableError(f"{path}: the header has {len(header)} fields but the rows have {width}; "
                         "expected the same number, or one fewer (R's row names).")
    return names, [(r[0], r[1:]) for r in rows[1:]]


def read_dge(path):
    """
    ``([], [(cell, [])])``: the cells of a digital expression matrix, genes x cells, as
    Drop-seq tools' DigitalExpression writes it (and GEO holds it): the cell names are its
    header. Only the header and the first gene's line are read. The header names the gene
    column ('GENE') when it is as long as the rows, and holds only cells when it is one
    field shorter (R's write.table).
    """
    with _open(path) as fh:
        header = fh.readline().rstrip("\r\n")
        first = fh.readline().rstrip("\r\n")
    if not header.strip():
        raise TableError(f"{path} is empty: no cells to read.")
    sep = "\t" if "\t" in header else ","
    cells = [_unquote(v) for v in header.split(sep)]
    width = len(first.split(sep)) if first.strip() else len(cells) + 1
    if width == len(cells):
        cells = cells[1:]                       # the gene column's name
    elif width != len(cells) + 1:
        raise TableError(f"{path}: the header has {len(cells)} fields but the first gene's line {width}; "
                         "with --dge, expected the same number (a gene column name first) or one more.")
    return [], [(cell, []) for cell in cells if cell]


def leading_regex(barcode_regex):
    """``barcode_regex`` anchored at the start of a name instead of its end."""
    pattern = barcode_regex[:-1] if barcode_regex.endswith("$") else barcode_regex
    return re.compile(f"^(?:{pattern.lstrip('^')})")


def split_name(name, barcode_re, leading_re=None):
    """
    ``(library, barcode)`` of one cell name ('' for a name that is all barcode), or None when
    no barcode ends or starts it. The barcode ends the name ('<library>_<barcode>', Seurat's
    add.cell.ids) or starts it, a boundary character following it ('<barcode>-<library>',
    anndata's concat); when both fit, the longer one is the barcode.
    """
    end = barcode_re.search(name)
    if end and not end.group(0):
        end = None
    start = leading_re.match(name) if leading_re else None
    if start and (not start.group(0) or start.end() == len(name) or name[start.end()] not in KEY_BOUNDARY):
        start = None
    if start and (end is None or len(start.group(0)) > len(end.group(0))):
        return name[start.end():].lstrip(KEY_BOUNDARY), start.group(0)
    if end is None:
        return None
    return name[:end.start()].rstrip(KEY_BOUNDARY), end.group(0)


def split_table(names_rows, keys, mapping, barcode_re, only_samples=(), leading_re=None):
    """
    ``(per_sample, unmatched, no_barcode, libraries)``: ``{sample: [(barcode, values)]}``
    in table order, ``Counter`` of the prefixes no sample takes, the names with no barcode,
    and ``{sample: [prefix, ...]}``. With ``only_samples`` every cell goes to each of them.
    """
    per_sample = OrderedDict()
    unmatched = Counter()
    no_barcode = []
    library_of = {}
    for name, values in names_rows:
        parts = split_name(name, barcode_re, leading_re)
        if parts is None:
            no_barcode.append(name)
            continue
        prefix, barcode = parts
        if prefix not in library_of:
            if only_samples:
                library_of[prefix] = tuple(only_samples)
            else:
                library_of[prefix] = match_library(prefix, keys, mapping) if prefix else None
        samples = library_of[prefix]
        if samples is None:
            unmatched[prefix] += 1
            continue
        for sample in samples:
            per_sample.setdefault(sample, []).append((barcode, values))

    libraries = {}
    for prefix, samples in library_of.items():
        for sample in samples or ():
            libraries.setdefault(sample, []).append(prefix)
    return per_sample, unmatched, no_barcode, libraries


def check_duplicates(sample, cells):
    counts = Counter(NUMERIC_SUFFIX.sub("", b) for b, _ in cells)
    dup = [b for b, n in counts.items() if n > 1]
    if dup:
        raise TableError(
            f"{sample} gets {len(dup)} barcode(s) more than once (e.g. '{dup[0]}'): several libraries "
            "of the table match this sample. Tell them apart with --map LIBRARY=SAMPLE."
        )


def write_list(path, names, cells):
    with gzip.open(path, "wt", newline="") as fh:
        fh.write("\t".join(["barcode"] + names) + "\n")
        for barcode, values in cells:
            fh.write("\t".join([barcode] + list(values)) + "\n")


def write_samplesheet(path, fields, rows, lists):
    fields = fields + ([] if "published_barcodes" in fields else ["published_barcodes"])
    with open(path, "w", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=fields, lineterminator="\n")
        writer.writeheader()
        for row in rows:
            row = dict(row)
            sample = (row.get("sample") or "").strip()
            if sample in lists:
                row["published_barcodes"] = os.path.abspath(lists[sample])
            else:
                row.setdefault("published_barcodes", "")
                row["published_barcodes"] = row["published_barcodes"] or ""
            writer.writerow(row)


# --------------------------------------------------------------------------
# CLI
# --------------------------------------------------------------------------

def main(argv=None):
    parser = argparse.ArgumentParser(
        description="Split a cell table spanning several libraries (e.g. GEO's *.cell_annotations.tsv.gz) "
                    "into one published_barcodes list per sample of a samplesheet.")
    parser.add_argument("--table", required=True, help="The publication's cell table, plain or gzipped")
    parser.add_argument("--samplesheet", required=True, help="The run's samplesheet")
    parser.add_argument("--outdir", required=True, help="Folder for the lists, <sample>.published.tsv.gz")
    parser.add_argument("--samplesheet_out", default=None,
                        help="Write the samplesheet again with its published_barcodes column filled in")
    parser.add_argument("--map", action="append", default=[], metavar="LIBRARY=SAMPLE",
                        help="A table library and the sample it is, when no read file names it (repeatable; "
                             "a library given several times goes to each sample named)")
    parser.add_argument("--sample", action="append", default=[],
                        help="A table of one library: give every cell to this sample of the samplesheet, "
                             "without matching names (not with --map). Repeatable: each sample named gets "
                             "every cell, e.g. the sequencing runs of one library kept as separate samples")
    parser.add_argument("--dge", action="store_true",
                        help="The table is a digital expression matrix, genes x cells (Drop-seq tools' "
                             "DigitalExpression, e.g. GEO's *.dge.txt.gz): its header names the cells, "
                             "and the lists carry no annotation")
    parser.add_argument("--barcode_regex", default=DEFAULT_BARCODE_REGEX,
                        help="The barcode at the end of a cell name, or at its start when the library follows "
                             f"it (default: {DEFAULT_BARCODE_REGEX!r})")
    parser.add_argument("--detected_samples", action="store_true",
                        help="Print only the samples the table has cells for: the summary leaves out the "
                             "others, and the warning naming them becomes a count")
    args = parser.parse_args(argv)

    try:
        barcode_re = re.compile(args.barcode_regex if args.barcode_regex.endswith("$") else args.barcode_regex + "$")
        leading_re = leading_regex(args.barcode_regex)
        fields, rows = read_samplesheet(args.samplesheet)
        mapping = parse_map(args.map)
        only_samples = list(dict.fromkeys(args.sample))
        if only_samples:
            if mapping:
                raise TableError("--sample gives the whole table to the samples named: leave out --map")
            known = {(row.get("sample") or "").strip() for row in rows}
            for sample in only_samples:
                if sample not in known:
                    raise TableError(f"--sample {sample}: not a sample of {args.samplesheet}")
        keys = sample_keys(rows, mapping)
        names, names_rows = read_dge(args.table) if args.dge else read_table(args.table)
        per_sample, unmatched, no_barcode, libraries = split_table(names_rows, keys, mapping, barcode_re,
                                                                   only_samples=only_samples,
                                                                   leading_re=leading_re)
        prefixes = [p for p in libraries.get(only_samples[0], []) if p] if only_samples else []
        if len(prefixes) > 1:
            logger.warning(f"--sample {', '.join(only_samples)}: the cell names carry several library names "
                           f"({', '.join(prefixes)}); all are given to "
                           f"{'it' if len(only_samples) == 1 else 'each'}")
        for sample, cells in per_sample.items():
            check_duplicates(sample, cells)
    except TableError as err:
        logger.error(str(err))
        return 2

    if no_barcode:
        logger.warning(f"{len(no_barcode)} cell names neither end nor start with a barcode (e.g. '{no_barcode[0]}'); "
                       "left out. Is --barcode_regex right for this table?")
    for prefix, n in unmatched.most_common():
        if not prefix:
            logger.warning(f"{n} cells carry no library name, so no sample can be told from their names; "
                           "left out. A table of one library goes to its sample with --sample <sample>, or "
                           "is a list already: give it to its sample as it is.")
            continue
        logger.warning(f"Library '{prefix}' ({n} cells) matches no sample of {args.samplesheet}; left out "
                       f"(--map {prefix}=<sample> assigns it)")
    if not per_sample:
        logger.error("No cell of the table matches a sample: no list written.")
        return 2

    os.makedirs(args.outdir, exist_ok=True)
    written = OrderedDict()
    for sample, cells in per_sample.items():
        path = os.path.join(args.outdir, f"{sample}.published.tsv.gz")
        write_list(path, names, cells)
        written[sample] = path

    samples = list(dict.fromkeys((row.get("sample") or "").strip() for row in rows if (row.get("sample") or "").strip()))
    without = [s for s in samples if s not in written]
    if without and args.detected_samples:
        logger.info(f"{len(without)} of {len(samples)} samples have no cell in the table; not listed. "
                    "Their published_barcodes stays as it was.")
    elif without:
        logger.warning(f"No cell of the table for: {', '.join(without)}. Their published_barcodes stays as it was.")

    shown = [s for s in samples if s in written] if args.detected_samples else samples
    width = max(len(s) for s in shown + ["(no sample)"])
    print(f"\n{'sample'.ljust(width)}  {'cells':>7}  libraries")
    for s in shown:
        n = len(per_sample.get(s, []))
        print(f"{s.ljust(width)}  {n:>7}  {', '.join(libraries.get(s, [])) or '-'}")
    if unmatched:
        print(f"{'(no sample)'.ljust(width)}  {sum(unmatched.values()):>7}  {', '.join(unmatched)}")
    print(f"\nAnnotation columns: {', '.join(names) if names else 'none (a plain list)'}")

    if args.samplesheet_out:
        write_samplesheet(args.samplesheet_out, fields, rows, written)
        logger.info(f"Wrote {args.samplesheet_out}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
