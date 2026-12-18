#!/usr/bin/env python3
"""
Prepare the barcode read of a Drop-seq sample for STARsolo and alevin-fry.

Drop-seq read 1 holds a 12 nt cell barcode and an 8 nt UMI, followed by the bead's poly-T
(often read as T's, or as N's when the run masks them). Read 2 is the cDNA and is not read
here: only read 1 is rewritten, one record for every record it has, so the pairs stay in
step. Read 1 is read three times (it is short, so this is cheap):

    1. count the reads of every cell barcode;
    2. for the commonest barcodes (--num-barcodes), tally the bases of their distinct UMIs
       position by position, and judge each barcode with at least --min-umis UMIs;
    3. write read 1 again, 20 nt long, repaired or masked as below.

Bead synthesis errors
---------------------
Drop-seq beads are made in split-and-pool cycles. A bead that missed one cycle carries an
11 nt barcode, so read 1 shows the first UMI base at position 12 (a different base on every
molecule) and the first poly-T base at the end of the UMI. Such a bead turns up as up to four
barcodes that share their first 11 bases, each with UMIs that nearly all end in T.

This script follows the rule published for this artefact in the Drop-seq Alignment Cookbook
(McCarroll lab; v1.2 2016, described again in v2.0 2018) and used by Macosko et al. 2015 and
Fincher et al. 2018. It is our own implementation of that description; no code is taken from
Drop-seq tools. A UMI position is "fixed" when one base makes up at least --umi-bias of the
barcode's distinct UMIs:

    no fixed position                 ok             written as read
    only the last UMI position fixed, missing_base   repaired: the barcode becomes its first
      and fixed as T                                 11 bases + a stand-in base, and the UMI
                                                     its 12th base + its first 7 bases, so the
                                                     bead's barcodes merge into one cell
    any other fixed position          other_fixed    masked (the cookbook discards these reads)

Drop-seq tools writes a repaired barcode with an 'N' as 12th base. STAR does not accept an N
in a barcode, so the 12th base here is a stand-in: of A, C, G and T, the one whose barcode
(prefix + base) has the fewest reads among the barcodes not repaired. Reads that already
carried that barcode join the repaired cell; the log counts them. The table
<sample>_dropseq_synthesis.tsv gives every judged barcode, what it was written as, and its
Drop-seq name (prefix + 'N'), as published matrices of Drop-seq tools name such cells.

Masking
-------
A read whose barcode or UMI holds an N or a base below --min-quality (Drop-seq tools'
FilterBam drops these), a read 1 shorter than 20 nt, and a read of an other_fixed barcode
are written with an N in the barcode, which STARsolo does not count. Masking instead of
dropping keeps read 2 untouched.

Outputs, in --output:

    <sample>_dropseq_BC_UMI.fastq.gz   read 1, 20 nt: barcode (12) + UMI (8)
    <sample>_dropseq_barcodes.txt      every barcode written, sorted, once each, none with an
                                       N: STARsolo's whitelist. With exact matching it accepts
                                       the same barcodes as none, but STAR needs one to count
                                       Velocyto (as for MARS-seq)
    <sample>_dropseq_synthesis.tsv     the judged barcodes and their class
    <sample>_dropseq_barcodes.log      counts, and WARNING lines for reads that do not look
                                       like Drop-seq read 1

With --no-repair the barcodes are judged and reported, but none is repaired or masked for
its class; quality masking and trimming still apply.
"""

import argparse
import collections
import gzip
import io
import os
import shutil
import subprocess
import sys
from typing import Dict, List

CB_LENGTH = 12
UMI_LENGTH = 8
BC_UMI_LENGTH = CB_LENGTH + UMI_LENGTH
BASES = "ACGT"
BASE_INDEX = {base: i for i, base in enumerate(BASES)}
ENCODE = str.maketrans("ACGT", "0123")

DEFAULT_MIN_UMIS = 20
DEFAULT_UMI_BIAS = 0.8
DEFAULT_MIN_QUALITY = 10
DEFAULT_BATCH_SIZE = 50_000
DEFAULT_COMPRESS_LEVEL = 4

# Sanity checks, reported as warnings (they never stop the run)
WARN_SHORT_FRACTION = 0.05      # read 1 shorter than 20 nt
WARN_LONG_READ1 = 40            # a median read 1 this long is probably the cDNA read
WARN_LOW_QUALITY_FRACTION = 0.3 # reads masked for a low-quality or N base
WARN_MISSING_BASE_FRACTION = 0.3
WARN_OTHER_FIXED_FRACTION = 0.1
CHECK_MIN_READS = 10_000
WARN_TOP_SHARE = 0.1            # share of reads in the --num-barcodes commonest barcodes


# --------------------------- I/O ---------------------------


def open_fastq(path: str):
    """Open a FASTQ for reading as text, gzipped or not (detected from the magic bytes)."""
    with open(path, "rb") as probe:
        is_gzipped = probe.read(2) == b"\x1f\x8b"
    if is_gzipped:
        decompressor = shutil.which("pigz") or shutil.which("gzip")
        if decompressor:
            proc = subprocess.Popen([decompressor, "-dc", path], stdout=subprocess.PIPE, bufsize=1024 * 1024)
            return io.TextIOWrapper(proc.stdout, encoding="utf-8")
        return gzip.open(path, "rt")
    return open(path, "rt", buffering=1024 * 1024)


class _SubprocessWriter:
    """Text-mode writer feeding an external compressor."""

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
            raise RuntimeError(f"Compressor exited with code {self._proc.returncode}.")


def open_gzip_writer(path: str, compress_level: int, threads: int = 1):
    """A gzip output stream through pigz or gzip, or the stdlib when neither is installed."""
    out_fh = open(path, "wb")
    pigz, gzip_bin = shutil.which("pigz"), shutil.which("gzip")
    if pigz or gzip_bin:
        cmd = [pigz, "-p", str(max(1, threads))] if pigz else [gzip_bin]
        proc = subprocess.Popen(cmd + [f"-{compress_level}", "-c"], stdin=subprocess.PIPE, stdout=out_fh,
                                bufsize=1024 * 1024)
        return _SubprocessWriter(proc, out_fh)
    out_fh.close()
    return gzip.open(path, "wt", compresslevel=compress_level)


def read_fastq(path: str):
    """Yield (header, sequence, quality) of every record of a FASTQ."""
    handle = open_fastq(path)
    try:
        while True:
            header = handle.readline()
            if not header:
                return
            sequence = handle.readline().rstrip("\n")
            handle.readline()
            quality = handle.readline().rstrip("\n")
            if not header.startswith("@") or len(quality) != len(sequence):
                raise ValueError(f"{path}: malformed or truncated FASTQ record ({header.strip()[:60]}).")
            yield header.rstrip("\n"), sequence, quality
    finally:
        handle.close()


# --------------------------- Barcodes ---------------------------


def usable(sequence: str, quality: str, min_quality_char: str) -> bool:
    """A read 1 whose barcode and UMI are complete, without N and at the minimum quality."""
    if len(sequence) < BC_UMI_LENGTH:
        return False
    head = sequence[:BC_UMI_LENGTH]
    return "N" not in head and min(quality[:BC_UMI_LENGTH]) >= min_quality_char


def judge(composition: List[int], n_umis: int, umi_bias: float):
    """
    The class of a barcode from the base counts of its distinct UMIs (composition[4 * position + base]):
    'ok', 'missing_base' or 'other_fixed', and its fixed positions as (1-based position, base).
    """
    fixed = []
    for position in range(UMI_LENGTH):
        counts = composition[4 * position: 4 * position + 4]
        top = max(counts)
        if top >= umi_bias * n_umis:
            fixed.append((position + 1, BASES[counts.index(top)]))
    if not fixed:
        return "ok", fixed
    if fixed == [(UMI_LENGTH, "T")]:
        return "missing_base", fixed
    return "other_fixed", fixed


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--sample_id", required=True, help="Sample ID, used to name the output files.")
    parser.add_argument("--fq_bc", required=True, help="Read 1 FASTQ (cell barcode + UMI).")
    parser.add_argument("--expected_cells", type=int, default=0,
        help="The sample's expected cells: --num-barcodes defaults to twice this.")
    parser.add_argument("--num-barcodes", type=int, default=0,
        help="How many of the commonest barcodes are judged for synthesis errors (default: 2 x --expected_cells).")
    parser.add_argument("--min-umis", type=int, default=DEFAULT_MIN_UMIS,
        help=f"Barcodes with fewer distinct UMIs are not judged (default: {DEFAULT_MIN_UMIS}).")
    parser.add_argument("--umi-bias", type=float, default=DEFAULT_UMI_BIAS,
        help=f"Share of a barcode's UMIs one base needs at a position to fix it (default: {DEFAULT_UMI_BIAS}).")
    parser.add_argument("--min-quality", type=int, default=DEFAULT_MIN_QUALITY,
        help=f"Lowest Phred quality of a barcode or UMI base; lower bases mask the read (default: {DEFAULT_MIN_QUALITY}; 0 = off).")
    parser.add_argument("--no-repair", action="store_true",
        help="Judge and report the barcodes, but repair and mask none for its class.")
    parser.add_argument("--output", default=".", help="Output directory (default: current directory).")
    parser.add_argument("--batch-size", type=int, default=DEFAULT_BATCH_SIZE, help=argparse.SUPPRESS)
    parser.add_argument("--compress-level", type=int, default=DEFAULT_COMPRESS_LEVEL, choices=range(1, 10), metavar="[1-9]",
        help=f"Compression level of the written read 1 (default: {DEFAULT_COMPRESS_LEVEL}).")
    parser.add_argument("--threads", type=int,
        default=int(os.environ.get("SLURM_CPUS_PER_TASK", os.environ.get("NXF_TASK_CPUS", 1)) or 1),
        help="Threads for pigz (default: from Slurm/Nextflow or 1).")
    args = parser.parse_args()

    num_barcodes = args.num_barcodes or 2 * max(0, args.expected_cells)
    if num_barcodes <= 0:
        parser.error("give --num-barcodes, or --expected_cells to judge twice that many barcodes")
    if not 0.0 < args.umi_bias <= 1.0:
        parser.error("--umi-bias must be in (0, 1]")
    min_quality_char = chr(33 + max(0, args.min_quality))
    repair = not args.no_repair

    os.makedirs(args.output, exist_ok=True)
    out_fastq = os.path.join(args.output, f"{args.sample_id}_dropseq_BC_UMI.fastq.gz")
    out_list = os.path.join(args.output, f"{args.sample_id}_dropseq_barcodes.txt")
    out_table = os.path.join(args.output, f"{args.sample_id}_dropseq_synthesis.tsv")
    out_log = os.path.join(args.output, f"{args.sample_id}_dropseq_barcodes.log")

    # ---- Pass 1: reads per barcode ----
    reads_per_barcode: Dict[str, int] = collections.defaultdict(int)
    lengths: collections.Counter = collections.Counter()
    total = short = low_quality = 0
    for _, sequence, quality in read_fastq(args.fq_bc):
        total += 1
        lengths[len(sequence)] += 1
        if len(sequence) < BC_UMI_LENGTH:
            short += 1
        elif usable(sequence, quality, min_quality_char):
            reads_per_barcode[sequence[:CB_LENGTH]] += 1
        else:
            low_quality += 1
    usable_reads = total - short - low_quality

    # ---- Pass 2: the distinct UMIs of the commonest barcodes, base by base ----
    candidates = sorted(reads_per_barcode, key=lambda b: (-reads_per_barcode[b], b))[:num_barcodes]
    seen_umis = {barcode: bytearray(4 ** UMI_LENGTH // 8) for barcode in candidates}
    composition = {barcode: [0] * (4 * UMI_LENGTH) for barcode in candidates}
    n_umis = dict.fromkeys(candidates, 0)
    if candidates:
        for _, sequence, quality in read_fastq(args.fq_bc):
            barcode = sequence[:CB_LENGTH]
            bitmap = seen_umis.get(barcode)
            if bitmap is None or not usable(sequence, quality, min_quality_char):
                continue
            umi = sequence[CB_LENGTH:BC_UMI_LENGTH]
            code = int(umi.translate(ENCODE), 4)
            mask = 1 << (code & 7)
            if bitmap[code >> 3] & mask:
                continue
            bitmap[code >> 3] |= mask
            n_umis[barcode] += 1
            counts = composition[barcode]
            for position, base in enumerate(umi):
                counts[4 * position + BASE_INDEX[base]] += 1
    del seen_umis

    judged = {}
    for barcode in candidates:
        if n_umis[barcode] >= args.min_umis:
            judged[barcode] = judge(composition[barcode], n_umis[barcode], args.umi_bias)
    by_class = collections.Counter(cls for cls, _ in judged.values())

    # Repaired barcodes: prefix + the stand-in base with the fewest reads among the barcodes not repaired
    missing = {b for b, (cls, _) in judged.items() if cls == "missing_base"}
    stand_in: Dict[str, str] = {}
    for barcode in sorted(missing):
        prefix = barcode[:CB_LENGTH - 1]
        if prefix not in stand_in:
            options = [(reads_per_barcode.get(prefix + base, 0) if prefix + base not in missing else 0, base)
                       for base in BASES]
            stand_in[prefix] = min(options)[1]
    written_as = {b: b[:CB_LENGTH - 1] + stand_in[b[:CB_LENGTH - 1]] for b in missing} if repair else {}
    joined_reads = sum(reads_per_barcode.get(new, 0) for new in set(written_as.values()) if new not in missing)
    masked_class = {b for b, (cls, _) in judged.items() if cls == "other_fixed"} if repair else set()

    # ---- Pass 3: write read 1 ----
    barcodes_written = set()
    repaired_reads = masked_class_reads = 0
    mask_cb = "N" * BC_UMI_LENGTH
    mask_quality = "!" * BC_UMI_LENGTH
    writer = open_gzip_writer(out_fastq, args.compress_level, args.threads)
    try:
        buffer: List[str] = []
        for header, sequence, quality in read_fastq(args.fq_bc):
            if len(sequence) < BC_UMI_LENGTH:
                buffer.append(f"{header}\n{mask_cb}\n+\n{mask_quality}\n")
            else:
                barcode = sequence[:CB_LENGTH]
                umi = sequence[CB_LENGTH:BC_UMI_LENGTH]
                quality = quality[:BC_UMI_LENGTH]
                if not usable(sequence, quality, min_quality_char) or barcode in masked_class:
                    if barcode in masked_class:
                        masked_class_reads += 1
                    # an N in the barcode: STARsolo does not count the read
                    barcode = barcode[:CB_LENGTH - 1] + "N"
                elif barcode in written_as:
                    # the 12th base was the UMI's first; the UMI's last is the poly-T
                    umi = barcode[CB_LENGTH - 1] + umi[:UMI_LENGTH - 1]
                    quality = quality[:CB_LENGTH - 1] + "I" + quality[CB_LENGTH - 1:BC_UMI_LENGTH - 1]
                    barcode = written_as[barcode]
                    repaired_reads += 1
                    barcodes_written.add(barcode)
                else:
                    barcodes_written.add(barcode)
                buffer.append(f"{header}\n{barcode}{umi}\n+\n{quality}\n")
            if len(buffer) >= args.batch_size:
                writer.write("".join(buffer))
                buffer.clear()
        if buffer:
            writer.write("".join(buffer))
    finally:
        writer.close()

    with open(out_list, "w") as out:
        out.writelines(f"{barcode}\n" for barcode in sorted(barcodes_written))

    with open(out_table, "w") as out:
        out.write("barcode\treads\tumis\tfixed_positions\tclass\twritten_as\tdropseq_name\n")
        for barcode in candidates:
            if barcode not in judged:
                continue
            cls, fixed = judged[barcode]
            fixed_text = ",".join(f"{pos}{base}" for pos, base in fixed) or "-"
            if cls == "missing_base":
                new = written_as.get(barcode, barcode)
                name = barcode[:CB_LENGTH - 1] + "N"
            elif cls == "other_fixed":
                new = "masked" if repair else barcode
                name = "-"
            else:
                new = name = barcode
            out.write(f"{barcode}\t{reads_per_barcode[barcode]}\t{n_umis[barcode]}\t{fixed_text}\t{cls}\t{new}\t{name}\n")

    # ---- Log ----
    def pct(part: int, whole: int) -> float:
        return 100.0 * part / whole if whole else 0.0

    n_judged = len(judged)
    top_reads = sum(reads_per_barcode[b] for b in candidates)
    median_length = sorted(lengths.elements())[total // 2] if total else 0
    warnings = []
    if median_length > WARN_LONG_READ1:
        warnings.append(
            f"Read 1 is {median_length} nt long (median), as a cDNA read is. Check that 'fastq_BC_UMI' is the "
            f"barcode read (12 nt barcode + 8 nt UMI), and that the run's FASTQs are split into the right reads."
        )
    if pct(short, total) > 100 * WARN_SHORT_FRACTION:
        warnings.append(f"{pct(short, total):.1f}% of reads 1 are shorter than {BC_UMI_LENGTH} nt and were masked.")
    if pct(low_quality, total) > 100 * WARN_LOW_QUALITY_FRACTION:
        warnings.append(
            f"{pct(low_quality, total):.1f}% of reads 1 have an N or a base below quality {args.min_quality} in their "
            f"barcode or UMI and were masked. Lower 'dropseq_min_barcode_quality' if the run's qualities are binned low."
        )
    if usable_reads >= CHECK_MIN_READS and top_reads / usable_reads < WARN_TOP_SHARE:
        warnings.append(
            f"The cell barcodes look random: the {len(candidates)} commonest carry only {pct(top_reads, usable_reads):.1f}% "
            f"of reads. Check the reads' order in the samplesheet and the protocol."
        )
    if n_judged and by_class["missing_base"] / n_judged > WARN_MISSING_BASE_FRACTION:
        warnings.append(
            f"{pct(by_class['missing_base'], n_judged):.0f}% of the judged barcodes miss a synthesis base, more than "
            f"Drop-seq beads usually show (10-20%)."
        )
    if n_judged and by_class["other_fixed"] / n_judged > WARN_OTHER_FIXED_FRACTION:
        warnings.append(
            f"{pct(by_class['other_fixed'], n_judged):.0f}% of the judged barcodes have a fixed UMI base other than a "
            f"final T{' and were masked' if repair else ''}: check that the UMI is at bases 13-20 of read 1."
        )

    length_text = ",".join(f"{length}:{count}" for length, count in sorted(lengths.items()))
    summary = [
        f"sample_id\t{args.sample_id}",
        f"read1_lengths\t{length_text}",
        f"reads_total\t{total}",
        f"reads_masked_short\t{short}",
        f"reads_masked_quality\t{low_quality}",
        f"reads_masked_quality_pct\t{pct(low_quality, total):.2f}",
        f"min_quality\t{args.min_quality}",
        f"barcodes_distinct\t{len(reads_per_barcode)}",
        f"barcodes_candidates\t{len(candidates)}",
        f"barcodes_candidates_reads_pct\t{pct(top_reads, usable_reads):.2f}",
        f"barcodes_judged\t{n_judged}\t(>= {args.min_umis} UMIs, umi_bias {args.umi_bias})",
        f"barcodes_ok\t{by_class['ok']}",
        f"barcodes_missing_base\t{by_class['missing_base']}\t({pct(by_class['missing_base'], n_judged):.1f}% of judged)",
        f"barcodes_other_fixed\t{by_class['other_fixed']}\t({pct(by_class['other_fixed'], n_judged):.1f}% of judged)",
        f"repair\t{'on' if repair else 'off'}",
        f"repaired_prefixes\t{len(set(written_as.values()))}",
        f"reads_repaired\t{repaired_reads}",
        f"reads_joined_into_repaired\t{joined_reads}",
        f"reads_masked_other_fixed\t{masked_class_reads}",
        f"barcodes_listed\t{len(barcodes_written)}",
    ] + [f"WARNING\t{message}" for message in warnings]
    with open(out_log, "w") as log:
        log.write("\n".join(summary) + "\n")
    print("\n".join(summary))
    for message in warnings:
        print(f"WARNING: {message}", file=sys.stderr)

    if not barcodes_written:
        print(f"ERROR: no read of '{args.sample_id}' kept a usable barcode.", file=sys.stderr)
        return 1
    return 0


if __name__ == "__main__":
    sys.exit(main())
