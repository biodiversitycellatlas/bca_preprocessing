#!/usr/bin/env python3
"""
Subset one or more matrices in a directory to a given list of cell barcodes.

Written for STARsolo's ``Velocyto/raw`` directory, which holds ``spliced.mtx.gz``,
``unspliced.mtx.gz`` and ``ambiguous.mtx.gz`` over a single shared ``barcodes.tsv.gz`` /
``features.tsv.gz`` pair. The cell set is taken from a barcode list rather than
recomputed from a UMI cutoff, so that the velocity matrices describe exactly the
cells that were called on the main ``GeneFull_Ex50pAS`` matrix -- see
``secondderiv_filter_matrices.py``, which produces that call and that barcode
list. Recomputing a cutoff here instead would give a different cell set for
every feature, and the published matrices would no longer be comparable.

Barcodes are emitted in the order they appear in the barcode list, so every
output matrix shares one column order.

The input files are read gzipped or plain, whichever the directory holds (results
published before the pipeline gzipped its matrices are plain). The output is always
gzipped: ``<name>.mtx.gz`` for each matrix, ``barcodes.tsv.gz`` and ``features.tsv.gz``.
"""

import argparse
import glob
import os
import sys
from typing import List

import pandas as pd
import scipy.io as sio

import mtx_io


def parse_args() -> argparse.Namespace:
    """Parse command-line arguments."""
    parser = argparse.ArgumentParser(
        description="Subset the matrices in a directory to a list of cell barcodes."
    )
    parser.add_argument("-d", "--dir", required=True, help="Directory holding the matrices, barcodes.tsv.gz and features.tsv.gz (or plain)")
    parser.add_argument("-b", "--barcodes", required=True, help="One barcode per line, gzipped or plain; the cells to keep")
    parser.add_argument("-o", "--outdir", required=True, help="Output directory for the subset matrices")
    parser.add_argument(
        "-m", "--matrices", nargs="+", default=None,
        help="Matrix file names to subset, gzipped or plain (default: every *.mtx.gz and *.mtx in --dir)",
    )
    return parser.parse_args()


def resolve_features(dirpath: str) -> str:
    """Return the features file, tolerating STARsolo's older ``genes.tsv`` name."""
    try:
        return mtx_io.resolve(dirpath, mtx_io.FEATURES_FILE)
    except FileNotFoundError:
        return mtx_io.resolve(dirpath, "genes.tsv")


def plain_name(name: str) -> str:
    """A matrix file name without .gz: spliced.mtx for spliced.mtx.gz."""
    return name[:-3] if name.endswith(".gz") else name


def resolve_matrices(dirpath: str, requested: List[str]) -> List[str]:
    """Return the paths of the matrices to subset, erroring when none can be found."""
    if requested:
        found, missing = [], []
        for name in requested:
            try:
                found.append(mtx_io.resolve(dirpath, name))
            except FileNotFoundError:
                missing.append(name)
        if missing:
            raise SystemExit(f"Error: {', '.join(missing)} not found in {dirpath}")
        return found

    # One per matrix, gzipped preferred where a directory somehow holds both forms
    names = sorted({plain_name(os.path.basename(p))
                    for pattern in ("*.mtx", "*.mtx.gz") for p in glob.glob(os.path.join(dirpath, pattern))})
    if not names:
        raise SystemExit(f"Error: no .mtx or .mtx.gz files found in {dirpath}")
    return [mtx_io.resolve(dirpath, name) for name in names]


def main() -> None:
    args = parse_args()

    try:
        barcodes_path = mtx_io.resolve(args.dir, mtx_io.BARCODES_FILE)
        features_path = resolve_features(args.dir)
    except FileNotFoundError as exc:
        raise SystemExit(f"Error: {exc}; is {args.dir} a matrix directory?")

    # ------ Resolve the cells to keep ------

    source_barcodes = pd.read_csv(barcodes_path, header=None, sep="\t")
    keep_barcodes = pd.read_csv(args.barcodes, header=None, sep="\t")

    # Position of each barcode in the source matrix, so the requested order is the output order
    position = {bc: i for i, bc in enumerate(source_barcodes.iloc[:, 0].astype(str))}

    wanted = keep_barcodes.iloc[:, 0].astype(str).tolist()
    keep_idx = [position[bc] for bc in wanted if bc in position]

    # A cell called on another feature's matrix need not appear here: the barcode axis is the
    # whitelist in both cases, but a barcode with no counts at all can be absent. Report it
    # rather than fail, so one odd barcode does not sink the run.
    absent = len(wanted) - len(keep_idx)
    if absent:
        print(
            f"Warning: {absent} of {len(wanted)} requested barcodes are not present in "
            f"{barcodes_path}; they are dropped from the subset.",
            file=sys.stderr,
        )

    if not keep_idx:
        raise SystemExit(
            f"Error: none of the {len(wanted)} barcodes in {args.barcodes} are present in {barcodes_path}."
        )

    kept_barcodes = source_barcodes.iloc[keep_idx]
    features = pd.read_csv(features_path, header=None, sep="\t")

    # ------ Subset and write ------

    os.makedirs(args.outdir, exist_ok=True)

    for path in resolve_matrices(args.dir, args.matrices):
        name = os.path.basename(path)
        # CSC (Compressed Sparse Column) for efficient column/cell slicing
        mat = sio.mmread(path).tocsc()

        if mat.shape[1] != len(source_barcodes):
            raise SystemExit(
                f"Error: {name} has {mat.shape[1]} columns but {barcodes_path} has "
                f"{len(source_barcodes)} barcodes."
            )

        out_name = plain_name(name) + ".gz"
        mtx_io.write_mtx(os.path.join(args.outdir, out_name), mat[:, keep_idx])
        print(f"{name}: {mat.shape[0]} x {mat.shape[1]} -> {out_name} {mat.shape[0]} x {len(keep_idx)}")

    mtx_io.write_table(os.path.join(args.outdir, mtx_io.BARCODES_FILE), kept_barcodes)
    mtx_io.write_table(os.path.join(args.outdir, mtx_io.FEATURES_FILE), features)

    print(f"Subset {len(keep_idx)} cells to: {args.outdir}")


if __name__ == "__main__":
    main()
