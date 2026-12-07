#!/usr/bin/env python3
"""
Rebuild MARS-seq read pairs into the cDNA / BC+UMI split the pipeline expects.

Both reads are described by a design string, e.g. "5I4BM" or "5I4B45M5I", where each
segment is a length followed by a one-letter code:

    B = batch barcode
    W = cell barcode
    R = UMI
    I = ignore
    M = mapping region

The last segment of a design may leave out its length ("5I4BM"): it then takes the rest of
the read, however long, so reads of any length work with one design. For an open-ended
mapping region the pair is kept when that region has at least --min-cdna-length bases.
Bases after the last segment of a design (e.g. the poly-T after the UMI in "7W8R") are
ignored. A pair is dropped when a read is too short for its design.

Two FASTQs are written per sample:

    <sample>_marsseq_cDNA.fastq.gz     the M segments of read 1
    <sample>_marsseq_BC_UMI.fastq.gz   the B segments of read 1, followed by every
                                       non-ignore segment of read 2 (W then R)

and a list of every cell barcode written (batch + cell barcode, B then W; none with an N):

    <sample>_marsseq_barcodes.txt      STARsolo's whitelist: it accepts the same barcodes as
                                       none, but STAR needs one to count Velocyto

The batch barcode therefore ends up directly in front of the cell barcode, so batch,
cell barcode and UMI form one contiguous block that STARsolo can address with
CB_UMI_Simple and alevin with a single bc/umi geometry.

Input reading auto-detects gzip vs. plain text, and also
prefers an external decompressor (pigz/gzip) over the stdlib gzip module.
"""

import argparse
import collections
import gzip
import io
import os
import re
import shutil
import subprocess
import sys
from typing import List, Optional, Tuple

# Segment codes that carry information (everything except "ignore")
SEGMENT_CODES = "BIMRW"

# How many FASTQ records to buffer in memory before flushing to the compressor.
# Tune via --batch-size if needed; higher = fewer write() syscalls, more RAM.
DEFAULT_BATCH_SIZE = 50_000

# Default output compression level. gzip/pigz default is 6; for intermediate
# files that are read once immediately afterwards, a lower level trades a
# larger file for much faster writing.
DEFAULT_COMPRESS_LEVEL = 4

# An open-ended mapping region needs at least this many bases (STAR's --outFilterMatchNmin is 25)
DEFAULT_MIN_CDNA_LENGTH = 25

# Sanity checks on the result, reported as warnings in the log (they never stop the run)
WARN_DROPPED_FRACTION = 0.05   # more pairs than this too short for the designs
CHECK_MIN_PAIRS = 10_000       # the barcode checks need this many written pairs
WARN_BATCH_TOP32 = 0.6         # share of reads carried by the 32 commonest batch barcodes
WARN_CELL_TOP384 = 0.6         # share of reads carried by the 384 commonest cell barcodes


# --------------------------- Utilities ---------------------------


def parse_design(design: str) -> List[Tuple[Optional[int], str]]:
    """
    Parse a design string such as '5I4B45M5I' into [(5,'I'), (4,'B'), (45,'M'), (5,'I')].
    A last segment without a length ('5I4BM') is open-ended: [(5,'I'), (4,'B'), (None,'M')].
    """
    design = design.strip().upper().replace(" ", "")
    if not design:
        raise ValueError("Empty read design string.")

    segments = [(int(length) if length else None, code) for length, code in re.findall(r"(\d*)([A-Z])", design)]

    # Re-assembling the segments must reproduce the input, otherwise something was dropped
    if "".join(f"{'' if length is None else length}{code}" for length, code in segments) != design:
        raise ValueError(f"Cannot parse read design '{design}'. Expected e.g. '5I4BM' or '5I4B45M5I'.")

    for index, (length, code) in enumerate(segments):
        if code not in SEGMENT_CODES:
            raise ValueError(f"Unknown segment code '{code}' in design '{design}'. Use one of: {SEGMENT_CODES}.")
        if length is None and index != len(segments) - 1:
            raise ValueError(f"Segment '{code}' in design '{design}' has no length; only the last segment may leave it out.")
        if length is not None and length < 1:
            raise ValueError(f"Segment '{length}{code}' in design '{design}' has no length.")

    return segments


def slice_ranges(segments: List[Tuple[Optional[int], str]], codes: str) -> List[Tuple[int, Optional[int]]]:
    """Return the [start, end) offsets of every segment whose code is in 'codes', in read order (end None: to the end of the read)."""
    ranges = []
    offset = 0
    for length, code in segments:
        end = None if length is None else offset + length
        if code in codes:
            ranges.append((offset, end))
        if length is not None:
            offset += length
    return ranges


def design_length(segments: List[Tuple[Optional[int], str]]) -> int:
    """Number of bases the design describes, without an open-ended last segment."""
    return sum(length for length, _ in segments if length is not None)


def is_open_ended(segments: List[Tuple[Optional[int], str]]) -> bool:
    """Whether the last segment takes the rest of the read."""
    return bool(segments) and segments[-1][0] is None


def format_design(segments: List[Tuple[Optional[int], str]]) -> str:
    return "".join(f"{'' if length is None else length}{code}" for length, code in segments)


def take(sequence: str, ranges: List[Tuple[int, Optional[int]]]) -> str:
    """Concatenate the given ranges of a sequence or quality string."""
    return "".join(sequence[start:end] for start, end in ranges)


def open_fastq(path: str):
    """Open a FASTQ for reading as text, gzipped or not (detected from the magic bytes)."""
    with open(path, "rb") as probe:
        is_gzipped = probe.read(2) == b"\x1f\x8b"
    if is_gzipped:
        # Use an external decompressor when available
        decompressor = shutil.which("pigz") or shutil.which("gzip")
        if decompressor:
            proc = subprocess.Popen(
                [decompressor, "-dc", path],
                stdout=subprocess.PIPE,
                bufsize=1024 * 1024,
            )
            return io.TextIOWrapper(proc.stdout, encoding="utf-8")
        return gzip.open(path, "rt")
    return open(path, "rt", buffering=1024 * 1024)


class _SubprocessWriter:
    """
    Minimal writable text-mode wrapper around a subprocess's stdin pipe, so
    calling code can just do `.write(str)` and `.close()` regardless of
    whether compression is done externally or via the stdlib fallback.
    """

    def __init__(self, proc: subprocess.Popen, out_fh):
        self._proc = proc
        self._out_fh = out_fh
        self._stdin = io.TextIOWrapper(proc.stdin, encoding="utf-8")

    def write(self, data: str) -> None:
        self._stdin.write(data)

    def close(self) -> None:
        self._stdin.close()
        self._proc.wait()
        self._out_fh.close()
        if self._proc.returncode not in (0, None):
            raise RuntimeError(f"Compressor subprocess exited with code {self._proc.returncode}.")

    def __enter__(self):
        return self

    def __exit__(self, exc_type, exc, tb):
        self.close()


def open_gzip_writer(path: str, compress_level: int, threads: int = 1):
    """
    Open a gzip-compressed output stream backed by an external `pigz`/`gzip`
    process instead of Python's zlib wrapper. Falls back to the stdlib gzip
    module if neither binary is on PATH.

    Returns a writable text-mode file-like object. Caller must close() it,
    which also waits for the subprocess to finish and flush its output file.
    """
    pigz_path = shutil.which("pigz")
    gzip_path = shutil.which("gzip")

    out_fh = open(path, "wb")

    if pigz_path:
        cmd = [pigz_path, "-p", str(max(1, threads)), f"-{compress_level}", "-c"]
        proc = subprocess.Popen(cmd, stdin=subprocess.PIPE, stdout=out_fh, bufsize=1024 * 1024)
        return _SubprocessWriter(proc, out_fh)
    if gzip_path:
        cmd = [gzip_path, f"-{compress_level}", "-c"]
        proc = subprocess.Popen(cmd, stdin=subprocess.PIPE, stdout=out_fh, bufsize=1024 * 1024)
        return _SubprocessWriter(proc, out_fh)

    # No external compressor available: fall back to the stdlib, still buffered.
    out_fh.close()
    return gzip.open(path, "wt", compresslevel=compress_level)


def read_fastq(handle):
    """Yield (header, sequence, plus, quality) tuples from an open FASTQ handle."""
    while True:
        header = handle.readline()
        if not header:
            return
        sequence = handle.readline().rstrip("\n")
        plus = handle.readline().rstrip("\n")
        quality = handle.readline().rstrip("\n")
        if not quality:
            raise ValueError("Truncated FASTQ record: the file does not end on a complete record.")
        yield header.rstrip("\n"), sequence, plus, quality


def read_id(header: str) -> str:
    """Read name without the '@' and without the trailing comment."""
    return header[1:].split(" ", 1)[0].split("\t", 1)[0]


# --------------------------- Main ---------------------------


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--sample_id", required=True, help="Sample ID, used to name the output files.")
    parser.add_argument("--fq1", required=True, help="Read 1 FASTQ (batch barcode + mapping region).")
    parser.add_argument("--fq2", required=True, help="Read 2 FASTQ (cell barcode + UMI).")
    parser.add_argument("--read1-design", required=True, help="Read 1 layout, e.g. '5I4BM' or '5I4B45M5I'.")
    parser.add_argument("--read2-design", required=True, help="Read 2 layout, e.g. '7W8R' or '6W4R5I'.")
    parser.add_argument("--min-cdna-length", type=int, default=DEFAULT_MIN_CDNA_LENGTH,
        help=f"Shortest mapping region kept when the read 1 design ends open-ended (default: {DEFAULT_MIN_CDNA_LENGTH}).")
    parser.add_argument("--output", default=".", help="Output directory (default: current directory).")
    parser.add_argument("--batch-size", type=int, default=DEFAULT_BATCH_SIZE,
        help=f"Number of FASTQ records to buffer per write batch (default: {DEFAULT_BATCH_SIZE}).")
    parser.add_argument("--compress-level", type=int, default=DEFAULT_COMPRESS_LEVEL, choices=range(1, 10), metavar="[1-9]",
        help=f"gzip/pigz compression level for output files (default: {DEFAULT_COMPRESS_LEVEL}; lower is faster, higher is smaller).")
    parser.add_argument("--threads", type=int, default=int(os.environ.get("SLURM_CPUS_PER_TASK", os.environ.get("NXF_TASK_CPUS", 1)) or 1),
        help="Threads to hand to pigz for output compression (default: from Slurm/Nextflow env or 1).")
    args = parser.parse_args()

    read1_segments = parse_design(args.read1_design)
    read2_segments = parse_design(args.read2_design)

    # The barcode read must have one fixed length for STARsolo (CB_UMI_Simple) and alevin,
    # so only a mapping region or ignored bases may be open-ended
    for design, segments in ((args.read1_design, read1_segments), (args.read2_design, read2_segments)):
        if is_open_ended(segments) and segments[-1][1] not in "MI":
            raise ValueError(f"Design '{design}' ends in an open-ended '{segments[-1][1]}': only a mapping region (M) "
                             f"or ignored bases (I) may leave out their length.")

    # cDNA read: the mapping region of read 1
    cdna_ranges = slice_ranges(read1_segments, "M")

    # BC/UMI read: batch barcode from read 1, then everything informative from read 2
    batch_ranges = slice_ranges(read1_segments, "B")
    bc_umi_ranges = slice_ranges(read2_segments, "WR")
    cell_ranges = slice_ranges(read2_segments, "W")

    if not cdna_ranges:
        raise ValueError(f"Read 1 design '{args.read1_design}' has no mapping region (M).")
    if not bc_umi_ranges:
        raise ValueError(f"Read 2 design '{args.read2_design}' has no cell barcode (W) or UMI (R).")
    open_cdna = is_open_ended(read1_segments) and read1_segments[-1][1] == "M"
    min_cdna = max(1, args.min_cdna_length) if open_cdna else 0
    read1_length = design_length(read1_segments)
    read2_length = design_length(read2_segments)
    bc_umi_length = sum(end - start for start, end in batch_ranges + bc_umi_ranges)

    os.makedirs(args.output, exist_ok=True)
    cdna_path = os.path.join(args.output, f"{args.sample_id}_marsseq_cDNA.fastq.gz")
    bc_umi_path = os.path.join(args.output, f"{args.sample_id}_marsseq_BC_UMI.fastq.gz")
    log_path = os.path.join(args.output, f"{args.sample_id}_marsseq_reformat.log")
    barcodes_path = os.path.join(args.output, f"{args.sample_id}_marsseq_barcodes.txt")

    total = kept = too_short = 0
    read1_lengths: collections.Counter = collections.Counter()
    read2_lengths: collections.Counter = collections.Counter()
    cdna_lengths: collections.Counter = collections.Counter()
    batch_counts: collections.Counter = collections.Counter()
    cell_counts: collections.Counter = collections.Counter()
    barcodes_seen = set()

    in1 = open_fastq(args.fq1)
    in2 = open_fastq(args.fq2)
    out_cdna = open_gzip_writer(cdna_path, args.compress_level, args.threads)
    out_bc_umi = open_gzip_writer(bc_umi_path, args.compress_level, args.threads)

    try:
        reads1 = read_fastq(in1)
        reads2 = read_fastq(in2)

        cdna_buffer: List[str] = []
        bc_umi_buffer: List[str] = []
        batch_size = max(1, args.batch_size)

        for record1 in reads1:
            record2 = next(reads2, None)
            if record2 is None:
                raise ValueError(f"{args.fq2} ended before {args.fq1}: the FASTQs are not paired.")

            header1, sequence1, _, quality1 = record1
            header2, sequence2, _, quality2 = record2
            total += 1
            read1_lengths[len(sequence1)] += 1
            read2_lengths[len(sequence2)] += 1

            if read_id(header1) != read_id(header2):
                raise ValueError(
                    f"Read pair {total} is out of sync: '{read_id(header1)}' vs '{read_id(header2)}'."
                )

            # Reads shorter than their design cannot be sliced reliably, so drop the pair;
            # an open-ended mapping region also needs min_cdna bases
            cdna = take(sequence1, cdna_ranges)
            if len(sequence1) < read1_length or len(sequence2) < read2_length or len(cdna) < min_cdna:
                too_short += 1
                continue

            batch = take(sequence1, batch_ranges)
            cdna_buffer.append(f"{header1}\n{cdna}\n+\n{take(quality1, cdna_ranges)}\n")
            bc_umi_buffer.append(
                "{}\n{}{}\n+\n{}{}\n".format(
                    header2,
                    batch, take(sequence2, bc_umi_ranges),
                    take(quality1, batch_ranges), take(quality2, bc_umi_ranges),
                )
            )
            kept += 1
            cdna_lengths[len(cdna)] += 1
            # the barcode checks count only barcodes without an N (tile edges give many)
            if batch_ranges and "N" not in batch:
                batch_counts[batch] += 1
            if cell_ranges:
                cell = take(sequence2, cell_ranges)
                if "N" not in cell:
                    cell_counts[cell] += 1
                    if "N" not in batch:
                        barcodes_seen.add(batch + cell)

            if len(cdna_buffer) >= batch_size:
                out_cdna.write("".join(cdna_buffer))
                out_bc_umi.write("".join(bc_umi_buffer))
                cdna_buffer.clear()
                bc_umi_buffer.clear()

        if cdna_buffer:
            out_cdna.write("".join(cdna_buffer))
            out_bc_umi.write("".join(bc_umi_buffer))

        if next(reads2, None) is not None:
            raise ValueError(f"{args.fq1} ended before {args.fq2}: the FASTQs are not paired.")
    finally:
        out_cdna.close()
        out_bc_umi.close()
        in1.close()
        in2.close()

    # ---- Checks: they explain a wrong or ill-fitting design, but never stop the run ----
    def length_range(counts: collections.Counter) -> str:
        return f"{min(counts)}-{max(counts)}" if counts else "-"

    def top_share(counts: collections.Counter, n: int) -> float:
        reads = sum(counts.values())
        return sum(v for _, v in counts.most_common(n)) / reads if reads else 0.0

    warnings = []
    dropped_fraction = too_short / total if total else 0.0
    if dropped_fraction > WARN_DROPPED_FRACTION:
        needed1 = f"{read1_length}{'+' + str(min_cdna) if min_cdna else ''}"
        warnings.append(
            f"{100 * dropped_fraction:.1f}% of read pairs were too short for the designs and were dropped "
            f"(read 1 is {length_range(read1_lengths)} nt, its design needs {needed1}; "
            f"read 2 is {length_range(read2_lengths)} nt, its design needs {read2_length}). "
            f"Set 'marsseq_read1_design' / 'marsseq_read2_design' to fit the reads, e.g. an open-ended "
            f"mapping region '5I4BM', or lower 'marsseq_min_cdna_length'."
        )
    batch_top32 = top_share(batch_counts, 32)
    cell_top384 = top_share(cell_counts, 384)
    if sum(batch_counts.values()) >= CHECK_MIN_PAIRS and batch_ranges and batch_top32 < WARN_BATCH_TOP32:
        warnings.append(
            f"The batch barcode (read 1, design '{args.read1_design}') looks random: the 32 commonest carry only "
            f"{100 * batch_top32:.0f}% of reads. Check that the design puts it where the reads have it "
            f"(positions 6-9 of read 1 in MARS-seq)."
        )
    if sum(cell_counts.values()) >= CHECK_MIN_PAIRS and cell_ranges and cell_top384 < WARN_CELL_TOP384:
        warnings.append(
            f"The cell barcode (read 2, design '{args.read2_design}') looks random: the 384 commonest carry only "
            f"{100 * cell_top384:.0f}% of reads. Check the design and the protocol (marsseq_v1: 6 nt barcode + 4 nt UMI; "
            f"marsseq_v2: 7 nt + 8 nt)."
        )

    summary = [
        f"sample_id\t{args.sample_id}",
        f"read1_design\t{args.read1_design}\t({read1_length}{'+' + str(min_cdna) if min_cdna else ''} nt needed)",
        f"read2_design\t{args.read2_design}\t({read2_length} nt needed)",
        f"read1_length_seen\t{length_range(read1_lengths)}",
        f"read2_length_seen\t{length_range(read2_lengths)}",
        f"cDNA_read_length\t{length_range(cdna_lengths)}",
        f"BC_UMI_read_length\t{bc_umi_length}",
        f"read_pairs_total\t{total}",
        f"read_pairs_written\t{kept}",
        f"read_pairs_skipped_too_short\t{too_short}",
        f"read_pairs_skipped_too_short_pct\t{100 * dropped_fraction:.2f}",
        f"batch_barcodes_top\t{','.join(f'{bc}:{n}' for bc, n in batch_counts.most_common(32))}",
        f"batch_barcodes_top32_share\t{batch_top32:.3f}",
        f"cell_barcodes_top384_share\t{cell_top384:.3f}",
        f"cell_barcodes_listed\t{len(barcodes_seen)}",
        f"compress_level\t{args.compress_level}",
        f"batch_size\t{args.batch_size}",
        f"threads\t{args.threads}",
    ] + [f"WARNING\t{message}" for message in warnings]
    with open(barcodes_path, "w") as out:
        out.writelines(f"{barcode}\n" for barcode in sorted(barcodes_seen))
    with open(log_path, "w") as log:
        log.write("\n".join(summary) + "\n")
    print("\n".join(summary))
    for message in warnings:
        print(f"WARNING: {message}", file=sys.stderr)

    if kept == 0:
        print(f"ERROR: no read pairs survived reformatting for '{args.sample_id}'.", file=sys.stderr)
        return 1

    return 0


if __name__ == "__main__":
    sys.exit(main())
