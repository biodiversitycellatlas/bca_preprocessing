#!/usr/bin/env python3
"""
Prepare a GTF for Drop-seq tools (standard library only).

Drop-seq tools reads a GTF gene by gene_name, and skips or rejects records that STARsolo
takes as they are:
  - a record without gene_name, or a transcript-level record without transcript_name, is
    skipped (a transcriptome or non-model GTF often has only the IDs);
  - a comma in a gene name is refused (DigitalExpression joins gene names with commas);
  - one gene_name shared by several gene_ids makes one gene of them, which Drop-seq tools
    rejects ("Multiple gene IDs", or "Chromosome disagreement" across contigs);
  - one gene_id whose records lie on several contigs is skipped ("Chromosome disagreement"),
    and never counted. A transcriptome used as a genome, with each isoform its own contig,
    has many such genes. This script cannot repair them; it counts them, with a warning.

This script changes only that: a missing gene_name becomes the gene_id, a missing
transcript_name the transcript_id, commas in names become '_', and a gene_name shared by
several gene_ids becomes '<gene_name>__<gene_id>'. Everything else is written unchanged.
gene_names() applies the same rule to (gene_id, gene_name) pairs, so that the genes of
Drop-seq tools' count matrix can be matched to STARsolo's features
(bin/vendor_compare.py).

Outputs: the prepared GTF; <prefix>.gene_names.tsv (gene_id, the name Drop-seq tools
reports, the name as given); and a log of what was changed.
"""

import argparse
import gzip
import re
import sys
from collections import defaultdict
from typing import Dict, Iterable, List, Optional, Tuple

ATTR_RE = re.compile(r'\s*([^\s;]+)\s+(?:"([^"]*)"|([^;\s]+))\s*;?')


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


def gene_names(pairs: Iterable[Tuple[str, Optional[str]]]) -> Dict[str, str]:
    """
    The gene name Drop-seq tools reports for each gene_id, from (gene_id, gene_name) pairs
    (a gene_name of None or '' is missing): the given name, or the gene_id without one; commas
    become '_'; a name that several gene_ids share gets '__<gene_id>' appended.
    """
    given: Dict[str, str] = {}
    for gene_id, name in pairs:
        if gene_id in given:
            continue
        given[gene_id] = (name or gene_id).replace(",", "_")
    ids_by_name: Dict[str, set] = defaultdict(set)
    for gene_id, name in given.items():
        ids_by_name[name].add(gene_id)
    return {gene_id: (f"{name}__{gene_id}" if len(ids_by_name[name]) > 1 else name)
            for gene_id, name in given.items()}


def quote(value: str) -> str:
    return '"' + value.replace('"', "'") + '"'


def set_attribute(field: str, key: str, value: str) -> str:
    """Replace attribute ``key`` in a GTF attribute field, or append it."""
    pattern = re.compile(r'(^|;)(\s*)' + re.escape(key) + r'\s+(?:"[^"]*"|[^;\s]+)')
    if pattern.search(field):
        return pattern.sub(lambda m: f"{m.group(1)}{m.group(2)}{key} {quote(value)}", field, count=1)
    field = field.rstrip()
    if field and not field.endswith(";"):
        field += ";"
    return f"{field} {key} {quote(value)};".lstrip()


def prepare(gtf_in: str, gtf_out: str, names_out: str, log_out: str) -> Dict[str, int]:
    # Pass 1: every gene's given name
    pairs: List[Tuple[str, Optional[str]]] = []
    contigs: Dict[str, set] = defaultdict(set)
    with open_text(gtf_in) as f:
        for line in f:
            if line.startswith("#"):
                continue
            cols = line.rstrip("\n").split("\t")
            if len(cols) != 9:
                continue
            attrs = parse_attributes(cols[8])
            if "gene_id" in attrs:
                pairs.append((attrs["gene_id"], attrs.get("gene_name")))
                contigs[attrs["gene_id"]].add(cols[0])
    # The first name a gene is given wins, as in gene_names()
    first_name: Dict[str, Optional[str]] = {}
    for gene_id, name in pairs:
        if gene_id not in first_name or (not first_name[gene_id] and name):
            first_name[gene_id] = name
    names = gene_names(first_name.items())

    counts = defaultdict(int)
    with open_text(gtf_in) as f, open_text(gtf_out, "wt") as out:
        for line in f:
            if line.startswith("#"):
                out.write(line)
                continue
            cols = line.rstrip("\n").split("\t")
            if len(cols) != 9:
                counts["lines_not_9_fields"] += 1
                out.write(line)
                continue
            counts["records"] += 1
            attrs = parse_attributes(cols[8])
            gene_id = attrs.get("gene_id")
            if gene_id is None:
                counts["records_without_gene_id"] += 1
                out.write(line)
                continue
            field = cols[8]
            name = names[gene_id]
            if attrs.get("gene_name") != name:
                counts["gene_name_missing" if not attrs.get("gene_name") else "gene_name_changed"] += 1
                field = set_attribute(field, "gene_name", name)
            if cols[2] != "gene" and attrs.get("transcript_id") and not attrs.get("transcript_name"):
                counts["transcript_name_missing"] += 1
                field = set_attribute(field, "transcript_name", attrs["transcript_id"])
            elif attrs.get("transcript_name") and "," in attrs["transcript_name"]:
                counts["transcript_name_changed"] += 1
                field = set_attribute(field, "transcript_name", attrs["transcript_name"].replace(",", "_"))
            cols[8] = field
            out.write("\t".join(cols) + "\n")

    with open(names_out, "w") as f:
        f.write("gene_id\tgene_name_dropseq_tools\tgene_name_given\n")
        for gene_id, name in names.items():
            f.write(f"{gene_id}\t{name}\t{first_name.get(gene_id) or ''}\n")

    counts["genes"] = len(names)
    several = sorted(gene_id for gene_id, seqs in contigs.items() if len(seqs) > 1)
    counts["genes_on_several_contigs"] = len(several)
    counts["genes_renamed_shared_name"] = sum(
        1 for gene_id, name in names.items() if name != (first_name.get(gene_id) or gene_id).replace(",", "_"))
    with open(log_out, "w") as f:
        for key in ("records", "genes", "gene_name_missing", "gene_name_changed", "genes_renamed_shared_name",
                    "transcript_name_missing", "transcript_name_changed", "records_without_gene_id", "lines_not_9_fields",
                    "genes_on_several_contigs"):
            f.write(f"{key}\t{counts.get(key, 0)}\n")
        if counts.get("records_without_gene_id"):
            f.write(f"WARNING\t{counts['records_without_gene_id']} records have no gene_id; Drop-seq tools skips them\n")
        if several:
            examples = ", ".join(several[:3])
            f.write(f"WARNING\t{len(several)} of {len(names)} genes ({100 * len(several) / len(names):.1f}%) have records on "
                    f"several contigs (e.g. {examples}); Drop-seq tools skips them ('Chromosome disagreement'), so they "
                    "are not in its count matrix. A transcriptome used as a genome, each isoform its own contig, does this\n")
    return dict(counts)


def main(argv=None) -> int:
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--gtf", required=True, help="Input GTF (plain or .gz).")
    parser.add_argument("--out", required=True, help="Prepared GTF.")
    parser.add_argument("--names", required=True, help="Output gene_id -> name table (TSV).")
    parser.add_argument("--log", required=True, help="Output log (key<TAB>value lines).")
    args = parser.parse_args(argv)
    counts = prepare(args.gtf, args.out, args.names, args.log)
    if not counts.get("genes"):
        print("ERROR: no record with a gene_id in the GTF", file=sys.stderr)
        return 1
    return 0


if __name__ == "__main__":
    sys.exit(main())
