#!/usr/bin/env python3
"""
How many cells Drop-seq tools' DigitalExpression reports (NUM_CORE_BARCODES), from the knee
of the cumulative reads curve (standard library only).

The Drop-seq Alignment Cookbook counts the reads of each cell barcode (BamTagHistogram
TAG=XC), sorts the barcodes by reads, plots the cumulative fraction of reads against the
number of barcodes, and reads the number of cells off the knee of that curve by eye: where it
bends from steep (cells, many reads each) to flat (empty beads, few reads each). That bend
is where the reads per barcode fall fastest, and this script finds it there, on log-log
axes (log10(reads) against log10(rank)), in two steps:
  1. where the cliff is: the rank whose slope, taken between half and twice that rank, is
     steepest (a span wide enough that the cell cliff, which falls over a long stretch, wins
     over the short steps among barcodes with a few reads);
  2. where in that stretch it falls: within half to twice the rank from step 1, the rank
     whose slope between rank / 1.1 and 1.1 x rank is steepest. Without this step a sudden
     cliff would be placed at half its rank, where the wide span first takes it in whole.
Ranks whose barcode at the upper end of a span has fewer than --min-reads reads are left
out. Unlike a chord drawn across the curve, the result does not depend on how many barcodes
are plotted.
--num-cells replaces the knee with a fixed number.

Written from the cookbook's description; no code of Drop-seq tools is used.

Input: BamTagHistogram's output (reads<TAB>barcode per line, '#' lines ignored).
Outputs: <prefix>_num_cells.txt (the number), <prefix>_knee.json (the choice and the curve).
Warnings are printed as 'WARNING<TAB>...' lines and written to the JSON.
"""

import argparse
import gzip
import json
import math
import sys
from typing import List, Optional, Tuple


def read_histogram(path: str) -> List[int]:
    """Reads per barcode, largest first."""
    counts: List[int] = []
    opener = gzip.open if path.endswith(".gz") else open
    with opener(path, "rt") as f:
        for line in f:
            if not line.strip() or line.startswith("#"):
                continue
            fields = line.split("\t")
            try:
                counts.append(int(float(fields[0])))
            except (ValueError, IndexError):
                continue    # a header line
    counts.sort(reverse=True)
    return counts


SPAN = 4.0          # the slope at rank r is taken between r / 2 and 2 r
MIN_RANK = 10       # the brightest barcodes are too few for a slope
STEP = 1.02         # each rank looked at is 2% above the last
FINE = 1.1          # step 2: the slope at rank r is taken between r / 1.1 and 1.1 r


def _slope(counts: List[int], lo: int, hi: int) -> float:
    return (math.log10(counts[hi - 1]) - math.log10(counts[lo - 1])) / (math.log10(hi) - math.log10(lo))


def knee(counts: List[int], min_reads: int = 10) -> Tuple[int, Optional[float]]:
    """
    The number of barcodes at the knee, and the slope of the cliff there (taken between half
    and twice the rank of step 1, see the module's description). 0 and None when too few
    barcodes have min_reads reads.
    """
    half = math.sqrt(SPAN)
    # 1. the cliff: the steepest slope over a span of SPAN
    cliff, best_slope = 0, None
    r = float(MIN_RANK)
    while r * half <= len(counts):
        lo, hi = int(round(r / half)), int(round(r * half))
        if counts[hi - 1] < min_reads or counts[lo - 1] <= 0:
            break
        slope = _slope(counts, lo, hi)
        if best_slope is None or slope < best_slope:
            cliff, best_slope = r, slope
        r *= STEP
    if best_slope is None:
        return 0, None
    # 2. the rank within the cliff's span where it falls fastest
    best_rank, fine_slope = int(round(cliff)), None
    r = max(float(MIN_RANK), cliff / half)
    while r <= cliff * half and r * FINE <= len(counts):
        lo, hi = max(1, int(round(r / FINE))), int(round(r * FINE))
        if counts[hi - 1] < min_reads:
            break
        if hi > lo and counts[lo - 1] > 0:
            slope = _slope(counts, lo, hi)
            if fine_slope is None or slope < fine_slope:
                best_rank, fine_slope = int(round(r)), slope
        r *= STEP
    return best_rank, best_slope


def curve_points(counts: List[int], n_points: int = 200) -> List[List[float]]:
    """The cumulative fraction of all reads at about n_points log-spaced ranks."""
    total = float(sum(counts)) or 1.0
    if not counts:
        return []
    ranks = sorted({max(1, min(len(counts), int(round(10 ** (math.log10(len(counts)) * k / (n_points - 1))))))
                    for k in range(n_points)})
    points, cumulative, j = [], 0, 0
    for i, c in enumerate(counts, start=1):
        cumulative += c
        if j < len(ranks) and i == ranks[j]:
            points.append([i, round(cumulative / total, 6)])
            j += 1
    return points


def main(argv: Optional[List[str]] = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--histogram", required=True, help="BamTagHistogram output (reads, barcode).")
    parser.add_argument("--sample_id", required=True)
    parser.add_argument("--expected_cells", type=int, default=0, help="The sample's expected cells (0: unknown).")
    parser.add_argument("--num-cells", type=int, default=None, help="A fixed number of cells instead of the knee.")
    parser.add_argument("--min-reads", type=int, default=10,
                        help="Ranks whose barcode at twice the rank has fewer reads are left out (default 10).")
    parser.add_argument("--prefix", default=None, help="Output prefix (default: --sample_id).")
    args = parser.parse_args(argv)

    prefix = args.prefix or args.sample_id
    counts = read_histogram(args.histogram)
    if not counts:
        print(f"ERROR: no barcode counts in {args.histogram}", file=sys.stderr)
        return 1

    expected = max(0, args.expected_cells or 0)
    knee_rank, knee_slope = knee(counts, args.min_reads)
    if args.num_cells is not None and args.num_cells > 0:
        num_cells, method = min(args.num_cells, len(counts)), "fixed"
    else:
        num_cells, method = knee_rank, "knee"

    warnings = []
    if method == "knee" and knee_rank and expected and (num_cells < expected / 3 or num_cells > 3 * expected):
        warnings.append(
            f"the knee of the cumulative reads curve is at {num_cells} cells, far from the {expected} expected; "
            "check the knee plot data in the JSON and set 'dropseq_tools_num_cells' if it is wrong")
    if method == "knee" and not knee_rank:
        num_cells = min(expected, len(counts)) if expected else min(len(counts), 1)
        warnings.append(f"too few barcodes with {args.min_reads} reads or more to find a knee, so {num_cells} cells "
                        "(the expected number) are reported; set 'dropseq_tools_num_cells'")
    if method == "fixed" and args.num_cells > len(counts):
        warnings.append(f"{args.num_cells} cells were asked for, but only {len(counts)} barcodes have reads")

    total = sum(counts)
    result = {
        "sample_id": args.sample_id,
        "method": method,
        "num_cells": num_cells,
        "knee": knee_rank,
        "expected_cells": expected or None,
        "knee_slope": round(knee_slope, 4) if knee_slope is not None else None,
        "min_reads": args.min_reads,
        "barcodes": len(counts),
        "reads": total,
        "reads_in_cells_fraction": round(sum(counts[:num_cells]) / total, 6) if total else None,
        "curve": curve_points(counts),
        "warnings": warnings,
    }
    with open(f"{prefix}_knee.json", "w") as f:
        json.dump(result, f, indent=1)
    with open(f"{prefix}_num_cells.txt", "w") as f:
        f.write(f"{num_cells}\n")

    print(f"{args.sample_id}: {num_cells} cells ({method}; knee at {knee_rank} of {len(counts)} barcodes)")
    for w in warnings:
        print(f"WARNING\t{w}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
