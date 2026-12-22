#!/usr/bin/env python3
"""
The steps of the GENE_EXT task around GeneExt itself (standard library only).

add-transcripts GTF_IN GTF_OUT
    GeneExt needs 'transcript' (or 'mRNA') records: it builds missing 'gene' records from
    them, but cannot build transcripts. A GTF of exons only, such as the S. mediterranea
    dd_Smed_v6.gtf, stops GeneExt in its preflight. This writes GTF_OUT with one
    'transcript' record per transcript_id, spanning that transcript's records, placed
    before its first one (what gffread adds). Every input line is written unchanged.
    When the GTF has transcript or mRNA records already, nothing is written and the GTF is
    used as it is. A GTF in which no record carries a transcript_id cannot be fixed: the
    script then stops with exit status 1.

outcome --rc RC --stdout FILE --stderr FILE --gtf FILE [--memory TEXT]
    Turns GeneExt's exit into the task's. GeneExt exits 1 when MACS2 or samtools fails,
    also when the out-of-memory killer took one: that becomes 137, so the task is retried
    with more memory. GeneExt also stops on its own complaints (a bad annotation, a missing
    input, no peaks) with exit status 0 and without writing its output: that becomes 1,
    with GeneExt's complaint quoted, instead of Nextflow's "Missing output file(s)".
"""

import argparse
import gzip
import re
import sys
from collections import OrderedDict
from typing import Dict, List, Optional, Tuple

ATTR_RE = re.compile(r'\s*([^\s;]+)\s+(?:"([^"]*)"|([^;\s]+))\s*;?')

# Attributes carried from a transcript's records to the transcript record built for it,
# when its first record has them.
CARRIED = ("gene_id", "transcript_id", "gene_name", "gene_biotype", "gene_type",
           "transcript_name", "transcript_biotype", "transcript_type")

TRANSCRIPT_TYPES = {"transcript", "mRNA"}

# The out-of-memory killer, as GeneExt's subprocess calls report it.
SIGKILL_RE = re.compile(r"Signals[.]SIGKILL|unknown signal 9|non-zero exit status 137")

# What GeneExt's rich console prints around its messages: panel borders and the logo.
BOX_CHARS = set("╭╮╰╯│─━┃┏┓┗┛═║")


def open_text(path: str, mode: str = "rt"):
    return gzip.open(path, mode) if path.endswith(".gz") else open(path, mode)


def parse_attributes(field: str) -> Dict[str, str]:
    """The first value of each GTF attribute."""
    attrs: Dict[str, str] = {}
    for m in ATTR_RE.finditer(field):
        key = m.group(1)
        if key not in attrs:
            attrs[key] = m.group(2) if m.group(2) is not None else m.group(3)
    return attrs


def records(path: str):
    """(line number, line, columns) for every line; columns is None for a comment or a
    line without 9 tab-separated fields."""
    with open_text(path) as f:
        for i, line in enumerate(f):
            cols = None
            if not line.startswith("#"):
                cols = line.rstrip("\n").split("\t")
                if len(cols) != 9:
                    cols = None
            yield i, line, cols


def has_transcripts(path: str) -> bool:
    """Whether any record is a transcript or mRNA; stops at the first one."""
    return any(cols is not None and cols[2] in TRANSCRIPT_TYPES for _, _, cols in records(path))


def add_transcripts(gtf_in: str, gtf_out: str) -> int:
    if has_transcripts(gtf_in):
        print(f"{gtf_in} has transcript or mRNA records: GeneExt reads it as it is.")
        return 0

    # Pass 1: the span of every transcript. A transcript whose records lie on several
    # contigs or strands gets one record for each, so that no record is left outside one.
    spans: "OrderedDict[Tuple[str, str, str], List]" = OrderedDict()
    first_line: Dict[int, List[Tuple[str, str, str]]] = {}
    n_records = n_without = 0
    for i, _, cols in records(gtf_in):
        if cols is None or cols[2] == "gene":
            continue
        n_records += 1
        attrs = parse_attributes(cols[8])
        tid = attrs.get("transcript_id")
        if not tid:
            n_without += 1
            continue
        key = (tid, cols[0], cols[6])
        start, end = int(cols[3]), int(cols[4])
        span = spans.get(key)
        if span is None:
            spans[key] = [start, end, cols[1], {k: attrs[k] for k in CARRIED if k in attrs}]
            first_line.setdefault(i, []).append(key)
        else:
            span[0] = min(span[0], start)
            span[1] = max(span[1], end)

    if not spans:
        sys.stderr.write(
            f"[ERROR] {gtf_in} has no 'transcript' or 'mRNA' records, and none of its "
            f"{n_records} records carries a transcript_id to build them from. GeneExt needs "
            "transcripts: give ref_gtf a GTF with transcript records (gffread -T can write one "
            "from a GFF3), or set perform_geneext = false.\n")
        return 1

    # Pass 2: every line as it is, each transcript's record before its first one.
    with open_text(gtf_out, "wt") as out:
        for i, line, _ in records(gtf_in):
            for key in first_line.get(i, ()):
                tid, seqname, strand = key
                start, end, source, attrs = spans[key]
                field = " ".join(f'{k} "{v}";' for k, v in attrs.items())
                out.write("\t".join([seqname, source, "transcript", str(start), str(end),
                                     ".", strand, ".", field]) + "\n")
            out.write(line)

    n_transcripts = len({key[0] for key in spans})
    split = len(spans) - n_transcripts
    print(f"{gtf_in} has no transcript or mRNA records: added {len(spans)} transcript records "
          f"for {n_transcripts} transcript_ids, spanning their records, to {gtf_out}.")
    if n_without:
        print(f"WARNING: {n_without} of {n_records} records have no transcript_id and belong "
              "to no transcript; GeneExt may skip them.")
    if split:
        print(f"WARNING: {split} transcript_ids have records on several contigs or strands; "
              "each part got its own transcript record.")
    return 0


def last_messages(stdout_text: str, n: int = 3) -> List[str]:
    """
    GeneExt's last messages, from what it printed: the lines after its last panel border,
    with rich's line wrapping undone (rich leaves a space at the end of a wrapped line).
    """
    lines = stdout_text.splitlines()
    for j in range(len(lines) - 1, -1, -1):
        stripped = lines[j].strip()
        if stripped and set(stripped) <= BOX_CHARS | {" "} or stripped.startswith(("╰", "└")):
            lines = lines[j + 1:]
            break
    messages: List[str] = []
    joining = False
    for line in lines:
        if not line.strip():
            joining = False
            continue
        if joining:
            messages[-1] += line.strip()
        else:
            messages.append(line.strip())
        joining = line.endswith(" ")
        if joining:
            messages[-1] += " "
    return [m.strip() for m in messages[-n:]]


def read(path: Optional[str]) -> str:
    try:
        with open(path, errors="replace") as f:
            return f.read()
    except (OSError, TypeError):
        return ""


def outcome(rc: int, stdout_path: str, stderr_path: str, gtf: str, memory: str) -> int:
    if rc != 0:
        if SIGKILL_RE.search(read(stderr_path)):
            where = f" at {memory}" if memory else ""
            sys.stderr.write(f"[ERROR] a GeneExt step was killed (SIGKILL), most likely out of "
                             f"memory{where}: exiting 137, so the task is retried with more memory.\n")
            return 137
        sys.stderr.write(f"[ERROR] GeneExt failed with exit status {rc}: see its messages above.\n")
        return rc

    try:
        with open(gtf) as f:
            written = bool(f.read(1))
    except OSError:
        written = False
    if written:
        return 0

    said = last_messages(read(stdout_path)) or last_messages(read(stderr_path))
    quoted = "\n".join(f"    {m}" for m in said) if said else "    (GeneExt printed nothing)"
    sys.stderr.write(f"[ERROR] GeneExt stopped without writing {gtf}, although it exited 0. "
                     f"Its last words:\n{quoted}\n")
    return 1


def main(argv=None) -> int:
    parser = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    sub = parser.add_subparsers(dest="command", required=True)

    p = sub.add_parser("add-transcripts", help="add transcript records to a GTF without them")
    p.add_argument("gtf_in")
    p.add_argument("gtf_out", help="written only when records were added")

    p = sub.add_parser("outcome", help="the task's exit status from GeneExt's")
    p.add_argument("--rc", type=int, required=True, help="GeneExt's exit status")
    p.add_argument("--stdout", required=True, help="what GeneExt printed to stdout")
    p.add_argument("--stderr", required=True, help="what GeneExt printed to stderr")
    p.add_argument("--gtf", required=True, help="the GTF GeneExt was asked to write")
    p.add_argument("--memory", default="", help="the task's memory, for the message")

    args = parser.parse_args(argv)
    if args.command == "add-transcripts":
        return add_transcripts(args.gtf_in, args.gtf_out)
    return outcome(args.rc, args.stdout, args.stderr, args.gtf, args.memory)


if __name__ == "__main__":
    sys.exit(main())
