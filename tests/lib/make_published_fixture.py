#!/usr/bin/env python3
"""
Fixture for tests/checks/published_barcodes.sh: a sample's raw matrices under both
mappers' layouts, its cell-called matrix, and published cell lists in every form the
pipeline reads, all naming the same cells.

The counts identify their own cell and gene (value(i, j) below), so a subset that kept
the wrong cells, or kept the right number in the wrong order, reads wrong values rather
than merely the wrong shape. The lists are written from LISTED, so the expected cell
sets are named by the rule that made them, never restated by hand in the check.

    raw/                     STARsolo GeneFull_Ex50pAS/raw: genes x cells, gzipped, with
                             matrix.mtx.gz and a fractional UniqueAndMult-EM.mtx.gz
    alevin/                  alevin-fry's quantified matrix: cells x USA columns, plain
    called/                  the cell-called matrix MTX_TO_H5AD reads (STARsolo layout)
    CellReads.stats          STARsolo's per-barcode read statistics
    list_*.{txt,tsv,csv,gz}  the published list, written every way (see LIST_FORMS)

Usage: make_published_fixture.py OUTDIR
"""

import gzip
import os
import sys

import numpy as np
import scipy.io as sio
import scipy.sparse as sp

N_BARCODES = 60
GENES = [f"GENE{j:03d}" for j in range(1, 9)]
N_GENES = len(GENES)

# The publication's cells: a mix of cells our call also made and cells it did not, plus
# barcodes without a single UMI in our matrix (a cell the publication kept that this
# mapping counts nothing for), and barcodes the matrix does not have at all
LISTED = [2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43, 47, 53]
ZERO_COUNT = [11, 13]                  # listed, on the axis, but no UMI
CALLED = list(range(0, 40))            # the pipeline's own cell call, a superset of some listed cells
NOT_ON_AXIS = ["TTTTTTTTTTTTTTTT", "GGGGGGGGGGGGGGGA"]   # listed, absent from every matrix

CELL_TYPES = ["gland_1", "epithelia_ventral", "peptidergic_iota"]
# R's own colour names (grDevices::colors()) and the hex R gives them
R_COLOURS = {"gland_1": ("darkorange3", "#CD6600"),
             "epithelia_ventral": ("orchid1", "#FF83FA"),
             "peptidergic_iota": ("deepskyblue1", "#00BFFF")}
BROAD = {"gland_1": "gland", "epithelia_ventral": "epithelia", "peptidergic_iota": "peptidergic"}

PREFIXES = ["H23_1_ACME_10x_10kc_", "H1H23_5_ACME_10x_10kc_"]


def barcode(i):
    """A 16-nt barcode unique to cell i."""
    bases = "ACGT"
    return "".join(bases[(i >> (2 * k)) & 3] for k in range(8)) + "AACCGGTT"


def barcodes():
    return [barcode(i) for i in range(N_BARCODES)]


def value(i, j):
    """The count of gene j in cell i: zero for the zero-count cells, otherwise its own."""
    return 0 if i in ZERO_COUNT else 100 * (i + 1) + j + 1


def raw_matrix():
    """cells x genes."""
    return np.array([[value(i, j) for j in range(N_GENES)] for i in range(N_BARCODES)], dtype=float)


def em_matrix():
    """The multi-gene matrix: a quarter more, fractional."""
    return raw_matrix() * 1.25


def cell_type(i):
    return CELL_TYPES[i % len(CELL_TYPES)]


def listed_barcodes():
    """The list as the pipeline should read it: '-1' suffixes gone, in list order."""
    return [barcode(i) for i in LISTED] + NOT_ON_AXIS


def kept_barcodes():
    """What filter mode keeps: listed, on the axis, with UMIs, in matrix order."""
    return [barcode(i) for i in sorted(LISTED) if i not in ZERO_COUNT]


def called_barcodes():
    return [barcode(i) for i in CALLED]


def called_and_listed():
    return [barcode(i) for i in CALLED if i in LISTED]


def list_categories():
    """The cell types in the list's order of first appearance, as annotate keeps them."""
    seen = []
    for i in LISTED:
        if cell_type(i) not in seen:
            seen.append(cell_type(i))
    return seen


def _rows():
    """(barcode, cell_type, broad, R colour) of every listed cell, the absent ones included."""
    out = [(barcode(i), cell_type(i)) for i in LISTED]
    out += [(b, CELL_TYPES[k % len(CELL_TYPES)]) for k, b in enumerate(NOT_ON_AXIS)]
    return [(b, t, BROAD[t], R_COLOURS[t][0]) for b, t in out]


def _write(path, text, compress=False):
    if compress:
        with gzip.open(path, "wt", newline="") as fh:
            fh.write(text)
    else:
        with open(path, "w", newline="") as fh:
            fh.write(text)


# The forms of one list; every one reads back as listed_barcodes()
LIST_FORMS = {
    "list_plain.txt":        "one barcode per line, with a 'barcode' header",
    "list_plain.txt.gz":     "gzipped, no header",
    "list_suffix.tsv":       "a TSV with a header, '-1' suffixes and CRLF line ends",
    "list_geo.tsv.gz":       "R's write.table: a header one field short, quoted, R colour names",
    "list_quoted.csv":       "comma-separated with quotes",
}


def write_lists(outdir):
    rows = _rows()
    _write(os.path.join(outdir, "list_plain.txt"), "barcode\n" + "".join(f"{b}\n" for b, *_ in rows))
    _write(os.path.join(outdir, "list_plain.txt.gz"), "".join(f"{b}\n" for b, *_ in rows), compress=True)
    _write(os.path.join(outdir, "list_suffix.tsv"),
           "barcode\tcell_type\r\n" + "".join(f"{b}-1\t{t}\r\n" for b, t, _, _ in rows))
    _write(os.path.join(outdir, "list_geo.tsv.gz"),
           '"cell_type"\t"broad_cell_type"\t"color"\n'
           + "".join(f'"{b}-1"\t"{t}"\t"{br}"\t"{c}"\n' for b, t, br, c in rows), compress=True)
    _write(os.path.join(outdir, "list_quoted.csv"),
           '"cell","cell_type"\n' + "".join(f'"{b}","{t}"\n' for b, t, _, _ in rows))

    # Lists that cannot be used as they are
    first = rows[0][0]
    _write(os.path.join(outdir, "bad_duplicate.txt"), "".join(f"{b}\n" for b, *_ in rows) + f"{first}-2\n")
    # A GEO table of two libraries, prefixes left on: what the merged supplementary files hold
    _write(os.path.join(outdir, "bad_prefixed.tsv"),
           "cell_type\n" + "".join(f"{PREFIXES[k % 2]}{b}-1\t{t}\n" for k, (b, t, _, _) in enumerate(rows)))
    _write(os.path.join(outdir, "bad_colour.tsv"),
           "barcode\tcell_type\tcolor\n" + "".join(f"{b}\t{t}\t{'notacolour' if t == 'gland_1' else c}\n"
                                                   for b, t, _, c in rows))
    _write(os.path.join(outdir, "bad_ambiguous_colour.tsv"),
           "barcode\tcell_type\tcolor\n" + "".join(f"{b}\t{t}\t{['red', 'blue'][k % 2]}\n"
                                                   for k, (b, t, _, _) in enumerate(rows)))
    _write(os.path.join(outdir, "bad_ragged.tsv"), f"barcode\tcell_type\n{first}\tgland_1\n{rows[1][0]}\n")
    _write(os.path.join(outdir, "empty.txt"), "\n\n")


# The metacell fixture's cells (tests/lib/make_metacell_fixture.py), for the report: every
# third cell is left out of the list, the others typed by their planted metacell
def mc_listed(mc_barcodes):
    return [b for k, b in enumerate(mc_barcodes) if k % 3]


def mc_cell_type(group):
    return "type_" + group.strip("_").replace(".", "_")


# Listed cells the metacell fixture's cell call did not make: two of its empty droplets
# (in its CellReads.stats and barcode reads) and a barcode with no read at all
MC_NOT_CALLED = ["EMPTY000", "EMPTY001", "NOREADSAAAAAAAAA"]


def mc_not_called(mc_barcodes, mc_groups):
    """``[(barcode, cell type or None)]`` of MC_NOT_CALLED: the first and last listed cells'
    types, so no category is the uncalled cells' own, and none for the last."""
    keep = set(mc_listed(mc_barcodes))
    types = [mc_cell_type(g) for b, g in zip(mc_barcodes, mc_groups) if b in keep]
    return list(zip(MC_NOT_CALLED, [types[0], types[-1], None]))


def write_mc_list(path, mc_barcodes, mc_groups):
    keep = set(mc_listed(mc_barcodes))
    rows = [(b, mc_cell_type(g)) for b, g in zip(mc_barcodes, mc_groups) if b in keep]
    rows += mc_not_called(mc_barcodes, mc_groups)
    _write(path, "cell_type\n" + "".join(f"{b}-1\t{t or ''}\n" for b, t in rows))


def _write_starsolo(d, matrix_cells_by_genes, bcs, em=None):
    os.makedirs(d, exist_ok=True)
    with gzip.open(os.path.join(d, "matrix.mtx.gz"), "wb") as fh:
        sio.mmwrite(fh, sp.coo_matrix(matrix_cells_by_genes.T))
    if em is not None:
        with gzip.open(os.path.join(d, "UniqueAndMult-EM.mtx.gz"), "wb") as fh:
            sio.mmwrite(fh, sp.coo_matrix(em.T))
    _write(os.path.join(d, "barcodes.tsv.gz"), "".join(f"{b}\n" for b in bcs), compress=True)
    _write(os.path.join(d, "features.tsv.gz"), "".join(f"{g}\t{g.lower()}\tGene Expression\n" for g in GENES),
           compress=True)


def write_alevin(d):
    """cells x USA columns: the spliced block holds value(i, j), U and A zero."""
    os.makedirs(d, exist_ok=True)
    X = raw_matrix()
    usa = np.hstack([X, np.zeros_like(X), np.zeros_like(X)])
    sio.mmwrite(os.path.join(d, "quants_mat.mtx"), sp.coo_matrix(usa))
    _write(os.path.join(d, "quants_mat_rows.txt"), "".join(f"{b}\n" for b in barcodes()))
    _write(os.path.join(d, "quants_mat_cols.txt"),
           "".join(f"{g}\n" for g in GENES) + "".join(f"{g}-U\n" for g in GENES) + "".join(f"{g}-A\n" for g in GENES))


def write_cellreads(path):
    lines = ["CB\tcbMatch\tcountedU\tnUMIunique"]
    for i, b in enumerate(barcodes()):
        lines.append(f"{b}\t{1000 + i}\t{500 + i}\t{250 + i}")
    _write(path, "\n".join(lines) + "\n")


def main(outdir):
    os.makedirs(outdir, exist_ok=True)
    X = raw_matrix()
    _write_starsolo(os.path.join(outdir, "raw"), X, barcodes(), em=em_matrix())
    _write_starsolo(os.path.join(outdir, "called"), X[CALLED], called_barcodes())
    write_alevin(os.path.join(outdir, "alevin"))
    write_cellreads(os.path.join(outdir, "CellReads.stats"))
    write_lists(outdir)
    print(f"Fixture written to {outdir}: {N_BARCODES} barcodes, {len(LISTED)} listed, {len(CALLED)} called")


if __name__ == "__main__":
    if len(sys.argv) != 2:
        sys.exit(__doc__)
    main(sys.argv[1])
