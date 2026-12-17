#!/usr/bin/env python3
"""
Add the samplesheet's published cell lists to a finished run's results, in place,
without running any of the pipeline again.

A list given to a run (the samplesheet's ``published_barcodes``, under any
cellfilter_method but "published_barcodes") only annotates the cells the run called:
MTX_TO_H5AD marks them, MERGE_GROUP_H5AD pools the marks of a filtering_report group,
and METACELL2's summary carries them into filtering_report.html. With the run's work
directory still there, ``-resume`` with the column re-runs just those steps. Without
it, this script makes the same additions to the published files:

    anndata/<id>/<id>.h5ad                    obs['in_published_list'], obs['published_<column>'],
                                              uns['published_<column>_colors'], uns['published_barcodes'],
                                              exactly as published_barcodes.annotate() gives them
                                              (<id>_velocity.h5ad is left alone, as in a run)
    metacells/<id>/<id>_mc2_cells.h5ad        the same, or for a pooled group each member's list,
                                              pooled as merge_group_h5ad.py pools them
    metacells/<id>/<id>_group_cells.h5ad      copied from the cells object above (the same cells)
    metacell_filtering/<id>/<id>_final/       copied from it too (a subset of its cells)
        <id>_final.h5ad
    metacells/<id>/<id>_mc_summary.json       rebuilt from the annotated cells object
                                              (metacell_qc_summary.build_summary), with the
                                              run's own parameters; its fingerprint must not
                                              change, so a selection exported before still applies
    filtering_report.html                     rebuilt from the summaries and the run's read
                                              metrics with the current template; the previous one
                                              is kept as filtering_report.before_published.html.
                                              The listed cells the run did not call (kept in uns,
                                              see published_barcodes.annotate) are looked up among
                                              the raw barcodes of mapping_STARsolo/*/CellReads.stats
                                              and rRNA_mtDNA/*_barcode_reads.tsv.gz, and drawn beside
                                              the called cells
    <samplesheet>.matches.tsv                 beside the samplesheet (or --summary): per object, its
                                              called cells, those in the cell whitelist, not in it,
                                              and of a sample without one, and the whitelist's
                                              barcodes that are not among the called cells

Only ``obs`` and the list's ``uns`` entries of an h5ad are rewritten (through h5py, on a
copy that then replaces the file), so its counts and layers are untouched. Every list
is matched before anything is written: a list that matches no cell of its sample stops
the script with the likely reason, and nothing is changed. A sample without a list
loses any annotation an earlier pass gave it, so the results always follow the
samplesheet, and running the script again changes nothing.

Metacell2, CellSweep, doublet detection and the cell call are not run: the metacells,
the cells and every other number stay as the run made them.

Run it with the environment of the METACELL2 module (anndata, h5py, numpy, pandas,
scipy), e.g. its container or modules/local/tools/metacells/run/environment.yml.
"""

import argparse
import csv
import glob
import json
import logging
import os
import re
import shutil
import subprocess
import sys

import pandas as pd

import merge_group_h5ad as mg
import metacell_qc_summary as qcs
import published_barcodes as pb

logging.basicConfig(level=logging.INFO, format="%(asctime)s [%(levelname)s] %(message)s",
                    handlers=[logging.StreamHandler(sys.stdout)], force=True)
logger = logging.getLogger("AnnotatePublishedResults")

HERE = os.path.dirname(os.path.abspath(__file__))
PROJECT_DIR = os.path.dirname(HERE)

BACKUP_REPORT = "filtering_report.before_published.html"
REPORT_DATA_RE = re.compile(r'<script id="report-data" type="application/json">(.*?)</script>', re.S)

# The report's initial thresholds, by the run's parameter names (workflows/metacell_workflow.nf)
THRESHOLD_PARAMS = {
    "max_mito_pct":    "mcfilter_max_mito_pct",
    "max_doublet_pct": "mcfilter_max_doublet_pct",
    "max_alpha_hat":   "mcfilter_max_alpha_hat",
    "min_gene_umis":   "mcfilter_min_gene_umis",
}


class AnnotateError(Exception):
    """The results cannot be annotated as asked; the message says why."""


# --------------------------------------------------------------------------
# The samplesheet
# --------------------------------------------------------------------------

def resolve_path(value, sheet_dir):
    """One samplesheet path as the pipeline reads it: '~' expanded, relative to the sheet, globs allowed."""
    path = os.path.expanduser(value)
    if not os.path.isabs(path):
        path = os.path.join(sheet_dir, path)
    hits = sorted(glob.glob(path)) if any(ch in path for ch in "*?[") else ([path] if os.path.exists(path) else [])
    if len(hits) != 1:
        raise AnnotateError(f"'published_barcodes' = '{value}' " +
                            (f"names {len(hits)} files, not one" if hits else f"not found (looked for {path})"))
    return hits[0]


def read_samplesheet(path):
    """
    ``(expected_cells, lists)``: ``{sample: int or None}`` for every sample, and
    ``{sample: list path}`` for those with a list. A sample's rows must agree on it.
    """
    sheet_dir = os.path.dirname(os.path.abspath(path))
    with open(path, newline="") as fh:
        reader = csv.DictReader(fh)
        rows = list(reader)
        fields = reader.fieldnames or []
    if "sample" not in fields:
        raise AnnotateError(f"{path} has no 'sample' column")
    if "published_barcodes" not in fields:
        raise AnnotateError(f"{path} has no 'published_barcodes' column: there is nothing to add "
                            "(bin/published_lists_from_table.py --samplesheet_out writes one)")

    expected, lists, problems = {}, {}, []
    for line, row in enumerate(rows, start=2):
        sample = (row.get("sample") or "").strip()
        if not sample:
            continue
        cells = (row.get("expected_cells") or "").strip()
        expected.setdefault(sample, int(float(cells)) if cells else None)
        value = (row.get("published_barcodes") or "").strip()
        if not value:
            continue
        try:
            resolved = resolve_path(value, sheet_dir)
        except AnnotateError as err:
            problems.append(f"line {line} ({sample}): {err}")
            continue
        if sample in lists and os.path.realpath(lists[sample]) != os.path.realpath(resolved):
            problems.append(f"line {line} ({sample}): another 'published_barcodes' than on an earlier row of this sample")
            continue
        lists[sample] = resolved
    if problems:
        raise AnnotateError("The samplesheet's published cell lists cannot be used:\n  " + "\n  ".join(problems))
    if not lists:
        raise AnnotateError(f"{path} gives no sample a published_barcodes list: there is nothing to add")
    return expected, lists


def sample_of(run_id, samples):
    """The samplesheet sample an analytical run belongs to: the longest name it extends."""
    hits = [s for s in samples if run_id == s or run_id.startswith(s + "_")]
    return max(hits, key=len) if hits else None


# --------------------------------------------------------------------------
# h5ad: read and rewrite obs and uns only
# --------------------------------------------------------------------------

def _elem_io():
    try:
        from anndata.io import read_elem, write_elem
    except ImportError:          # anndata < 0.11
        from anndata.experimental import read_elem, write_elem
    return read_elem, write_elem


def read_light(path):
    """An AnnData holding only the object's obs and uns, for annotating."""
    import anndata as ad
    import h5py

    read_elem, _ = _elem_io()
    with h5py.File(path, "r") as f:
        obs = read_elem(f["obs"])
        uns = read_elem(f["uns"]) if "uns" in f else {}
    return mg.plain_strings(ad.AnnData(obs=obs, uns=dict(uns)))


def is_published_obs(col):
    return col == pb.IN_LIST_COL or col.startswith(pb.COLUMN_PREFIX)


def is_published_uns(key):
    return (key == pb.UNS_KEY or key.startswith(pb.UNS_KEY + mg.SEPARATOR)
            or (key.startswith(pb.COLUMN_PREFIX) and key.endswith("_colors")))


def strip_published(light):
    """Drop what an earlier list left on the object; ``(obs columns, uns keys)`` removed."""
    columns = [c for c in light.obs.columns if is_published_obs(c)]
    for col in columns:
        del light.obs[col]
    keys = [k for k in list(light.uns.keys()) if is_published_uns(k)]
    for key in keys:
        del light.uns[key]
    return columns, keys


def published_uns(light):
    return {k: v for k, v in light.uns.items() if is_published_uns(k)}


def write_light(path, light, removed_uns):
    """Replace the file's obs and its list's uns entries with ``light``'s, through a copy."""
    import h5py

    _, write_elem = _elem_io()
    tmp = f"{path}.annotating"
    shutil.copyfile(path, tmp)
    try:
        with h5py.File(tmp, "r+") as f:
            del f["obs"]
            write_elem(f, "obs", light.obs)
            if "uns" not in f:
                write_elem(f, "uns", {})
            uns = f["uns"]
            for key in set(removed_uns) | set(published_uns(light)):
                if key in uns:
                    del uns[key]
            for key, value in published_uns(light).items():
                write_elem(uns, key, value)
        os.replace(tmp, path)
    except BaseException:
        if os.path.exists(tmp):
            os.remove(tmp)
        raise


# --------------------------------------------------------------------------
# Annotating
# --------------------------------------------------------------------------

def annotate_single(light, plist, min_match):
    """One sample's object: published_barcodes.annotate, as MTX_TO_H5AD calls it."""
    pb.annotate(light, plist, min_match=min_match)
    return light


def annotate_pooled(light, lists, min_match):
    """
    A pooled filtering_report group: each member's cells ('<sample>:<barcode>') annotated
    with its own list, then pooled as merge_group_h5ad.merge() pools the members' objects.
    """
    import anndata as ad

    members = light.uns[qcs.MEMBERS_UNS]
    samples = [str(s) for s in members["sample"]]
    member_of = light.obs[mg.MEMBER_COL].astype(str).to_numpy()

    parts = []
    for sample in samples:
        names = light.obs_names[member_of == sample]
        barcodes = pd.Index([str(n).rpartition(mg.SEPARATOR)[2] for n in names], dtype=object)
        part = ad.AnnData(obs=pd.DataFrame(index=barcodes))
        if sample in lists and len(barcodes):
            pb.annotate(part, lists[sample], min_match=min_match)
        parts.append(part)

    categories, info = mg.pool_published(parts, samples)
    frames = []
    for part, sample in zip(parts, samples):
        obs = part.obs.copy()
        obs.index = pd.Index([f"{sample}{mg.SEPARATOR}{b}" for b in obs.index], dtype=object)
        frames.append(obs)
    pooled = pd.concat(frames, axis=0, join="outer")
    if pooled.shape[1]:
        pooled = mg.clean_obs(pooled.reindex(light.obs_names))
        for col in pooled.columns:
            light.obs[col] = pooled[col]
    mg.apply_published(light, categories, info)
    return light


def transfer(source, target):
    """Give ``target`` (the same cells, or some of them) the list's columns and uns of ``source``."""
    missing = target.obs_names.difference(source.obs_names)
    if len(missing):
        raise AnnotateError(f"{len(missing)} of its cells are not in the cells object (e.g. '{missing[0]}')")
    for col in [c for c in source.obs.columns if is_published_obs(c)]:
        target.obs[col] = source.obs[col].reindex(target.obs_names)
    for key, value in published_uns(source).items():
        target.uns[key] = value
    return target


SUMMARY_COLUMNS = ("called cells", "in cell whitelist", "not in cell whitelist",
                   "sample not in cell whitelist", "not in called cells")


def counts(light):
    """
    ``(called cells, in cell whitelist, not in cell whitelist, sample not in cell whitelist,
    not in called cells)`` of an annotated object, summed over members: the object's cells;
    those of them in their sample's list, those not, and those of a sample without a list
    (the first three add up to the called cells); and the listed barcodes that are no cell
    of it.
    """
    infos = [v for k, v in published_uns(light).items()
             if (k == pb.UNS_KEY or k.startswith(pb.UNS_KEY + mg.SEPARATOR)) and isinstance(v, dict)]
    listed = sum(int(i.get("n_listed", 0)) for i in infos)
    found = sum(int(i.get("n_in_object", 0)) for i in infos)
    if pb.IN_LIST_COL in light.obs.columns:
        flags = light.obs[pb.IN_LIST_COL].astype(object)
        no_list = sum(1 for v in flags if pd.isna(v))           # a member without a list is NA
        in_list = sum(1 for v in flags if not pd.isna(v) and bool(v))
        unlisted = len(flags) - no_list - in_list
    else:
        no_list, in_list, unlisted = light.n_obs, 0, 0
    return light.n_obs, in_list, unlisted, no_list, listed - found


def summary_path(samplesheet):
    """Where the match summary goes: beside the samplesheet, named after it."""
    stem = os.path.splitext(os.path.basename(samplesheet))[0]
    return os.path.join(os.path.dirname(os.path.abspath(samplesheet)), f"{stem}.matches.tsv")


def write_summary(path, results, targets):
    """The match counts of every object, as tab-separated text."""
    with open(path, "w", newline="") as fh:
        writer = csv.writer(fh, delimiter="\t", lineterminator="\n")
        writer.writerow(("object",) + SUMMARY_COLUMNS)
        for t in targets:
            writer.writerow([os.path.relpath(t.path, results)] + list(counts(t.light)))


# --------------------------------------------------------------------------
# The plan: every object, annotated in memory first
# --------------------------------------------------------------------------

class Target:
    """One h5ad to rewrite: its annotated obs and uns, and what an earlier list left on it."""

    def __init__(self, path, kind, light, removed, samples):
        self.path = path
        self.kind = kind                # 'anndata', 'mc2_cells' or 'derived'
        self.light = light
        self.removed_obs, self.removed_uns = removed
        self.samples = samples

    @property
    def changed(self):
        return bool(self.removed_obs or self.removed_uns) \
            or any(is_published_obs(c) for c in self.light.obs.columns) or bool(published_uns(self.light))


def plan(results, lists, all_samples, min_match):
    """Annotate every object in memory; ``(targets, problems)``. Nothing is written."""
    loaded = {s: pb.read_list(p) for s, p in lists.items()}
    targets, problems = [], []

    def annotate(path, kind, how):
        try:
            light = read_light(path)
            removed = strip_published(light)
            samples = how(light)
            targets.append(Target(path, kind, light, removed, samples))
            return targets[-1]
        except (pb.ListError, AnnotateError) as err:
            problems.append(f"{os.path.relpath(path, results)}: {err}")
        return None

    for path in sorted(glob.glob(os.path.join(results, "anndata", "*", "*.h5ad"))):
        run_id = os.path.basename(os.path.dirname(path))
        if os.path.basename(path) != f"{run_id}.h5ad":
            continue                    # <id>_velocity.h5ad: not annotated in a run either
        sample = sample_of(run_id, all_samples)
        if sample is None:
            logger.warning(f"{os.path.relpath(path, results)}: no samplesheet sample is named like '{run_id}'; left as it is")
            continue

        def single(light, sample=sample):
            if sample in loaded:
                annotate_single(light, loaded[sample], min_match)
            return [sample]
        annotate(path, "anndata", single)

    for path in sorted(glob.glob(os.path.join(results, "metacells", "*", "*_mc2_cells.h5ad"))):
        mid = os.path.basename(os.path.dirname(path))
        if os.path.basename(path) != f"{mid}_mc2_cells.h5ad":
            continue

        def cells(light, mid=mid):
            if qcs.MEMBERS_UNS in light.uns and mg.MEMBER_COL in light.obs.columns:
                annotate_pooled(light, loaded, min_match)
                return [str(s) for s in light.uns[qcs.MEMBERS_UNS]["sample"]]
            sample = sample_of(mid, all_samples)
            if sample is None:
                raise AnnotateError(f"no samplesheet sample is named like '{mid}', and it pools no group")
            if sample in loaded:
                annotate_single(light, loaded[sample], min_match)
            return [sample]
        source = annotate(path, "mc2_cells", cells)
        if source is None:
            continue

        derived = [os.path.join(results, "metacells", mid, f"{mid}_group_cells.h5ad"),
                   os.path.join(results, "metacell_filtering", mid, f"{mid}_final", f"{mid}_final.h5ad")]
        for dpath in derived:
            if os.path.exists(dpath):
                def copy_from(light, source=source):
                    transfer(source.light, light)
                    return source.samples
                annotate(dpath, "derived", copy_from)

    return targets, problems


# --------------------------------------------------------------------------
# Summaries and the report
# --------------------------------------------------------------------------

def rebuild_summary(cells_path, summary_path, gene_table):
    """The cells object's summary again (as metacell_qc_summary.main), its fingerprint unchanged."""
    import anndata as ad

    with open(summary_path) as fh:
        old = json.load(fh)
    sample = old.get("sample") or {}
    if sample.get("status") != "ok":
        logger.info(f"{os.path.basename(summary_path)}: status '{sample.get('status')}', left as it is")
        return None

    adata = mg.plain_strings(ad.read_h5ad(cells_path))
    adata.var_names_make_unique()
    adata.X = qcs.as_csr(adata.X)
    umap = pd.DataFrame(adata.uns["mc_umap"]).set_index("id") if "mc_umap" in adata.uns else None
    info, how = qcs.gene_info(adata.var_names, qcs.load_gene_table(gene_table))
    new = qcs.build_summary(adata, info, how, sample["id"], sample.get("mapping_method", ""),
                            removed=sample.get("doublet_mode") == "removed", umap=umap,
                            params=sample.get("params") or {})
    if sample.get("fingerprint") and new["sample"]["fingerprint"] != sample["fingerprint"]:
        raise AnnotateError(
            f"{summary_path}: the rebuilt summary describes other cells or metacells than the run's "
            f"(fingerprint {new['sample']['fingerprint']} vs {sample['fingerprint']}); not written. "
            "Were the cells object and the summary made by the same run?")
    qcs.write_json(summary_path, new)
    return new


def old_payload(report):
    """The data the previous filtering_report.html was built from, or None."""
    if not os.path.exists(report):
        return None
    with open(report, encoding="utf-8") as fh:
        m = REPORT_DATA_RE.search(fh.read())
    if not m:
        return None
    try:
        return json.loads(m.group(1))
    except ValueError:
        return None


def run_config(results):
    """The run's parameters, from the newest pipeline_info/run_config_*.txt ({} without one)."""
    files = sorted(glob.glob(os.path.join(results, "pipeline_info", "run_config_*.txt")), key=os.path.getmtime)
    if not files:
        return {}
    out = {}
    with open(files[-1]) as fh:
        for line in fh:
            key, sep, value = line.rstrip("\n").partition(" = ")
            if sep:
                out[key.strip()] = value.strip()
    return out


def report_settings(payload, config):
    """``(defaults, version)`` of the previous report, or else of the run's parameters."""
    if payload and payload.get("defaults"):
        d = payload["defaults"]
        defaults = {k: d.get(k) for k in THRESHOLD_PARAMS}
        defaults["pfam_presets"] = ";".join(d.get("pfam_presets") or [])
    else:
        defaults = {}
        for key, param in THRESHOLD_PARAMS.items():
            value = config.get(param)
            defaults[key] = None if value in (None, "", "null") else float(value)
        defaults["pfam_presets"] = "" if config.get("mcfilter_pfam_presets") in (None, "null") \
            else config["mcfilter_pfam_presets"]
        if not config:
            logger.warning("Neither the previous report nor pipeline_info/run_config_*.txt gives the report's "
                           "thresholds; its sliders start switched off")
    version = ((payload or {}).get("run") or {}).get("pipeline_version") or config.get("pipeline_version", "")
    return defaults, version


def rebuild_report(results, expected, all_samples, template, logo):
    report = os.path.join(results, "filtering_report.html")
    payload = old_payload(report)
    defaults, version = report_settings(payload, run_config(results))

    summaries = sorted(glob.glob(os.path.join(results, "metacells", "*", "*_mc_summary.json")))
    if not summaries:
        logger.warning("No metacell summaries under metacells/: filtering_report.html is left as it is")
        return None

    attempted, expected_args = [], []
    for path in summaries:
        with open(path) as fh:
            s = json.load(fh)["sample"]
        members = s.get("members") or []
        attempted.append(f"{s['id']}={s.get('mapping_method', '')}:{','.join(m['id'] for m in members)}")
        if members:
            values = [expected.get(m["sample"]) for m in members]
            n = sum(values) if values and all(v is not None for v in values) else None
        else:
            sample = sample_of(s["id"], all_samples)
            n = expected.get(sample) if sample else None
        if n is not None:
            expected_args.append(f"{s['id']}={n}")
    # A sample whose METACELL2 failed has no summary; the previous report listed it
    have = {a.partition("=")[0] for a in attempted}
    for s in (payload or {}).get("samples", []):
        if s.get("status") == "failed" and s["id"] not in have:
            members = [m["id"] for m in s.get("members") or []]
            attempted.append(f"{s['id']}={s.get('mapping_method', '')}:{','.join(members)}")

    metrics = os.path.join(results, "rRNA_mtDNA")
    barcode_reads = [f"{os.path.basename(p)[:-len('_barcode_reads.tsv.gz')]}={p}"
                     for p in sorted(glob.glob(os.path.join(metrics, "*_barcode_reads.tsv.gz")))]
    cellreads = []
    for d in sorted(glob.glob(os.path.join(results, "mapping_STARsolo", "*"))):
        run_id = os.path.basename(d)
        stats = os.path.join(d, f"{run_id}_Solo.out", "GeneFull_Ex50pAS", "CellReads.stats")
        if os.path.exists(stats):
            cellreads.append(f"{run_id}={stats}")
    gene_table_stats = os.path.join(results, "metacells", "gene_table", "gene_table_stats.json")

    cmd = [sys.executable, os.path.join(HERE, "generate_filtering_report.py"),
           "--template", template,
           "--summaries", *summaries,
           "--mt_rrna_metrics", *sorted(glob.glob(os.path.join(metrics, "*_mt_rrna_metrics.txt"))),
           "--antisense_metrics", *sorted(glob.glob(os.path.join(metrics, "*_antisense_metrics.txt"))),
           "--cellreads_stats", *cellreads,
           "--barcode_reads", *barcode_reads,
           "--expected_cells", *expected_args,
           "--attempted", *attempted,
           "--pfam_presets", defaults.get("pfam_presets") or "",
           "--version", str(version or ""),
           "--output", f"{report}.annotating"]
    for key in THRESHOLD_PARAMS:
        if defaults.get(key) is not None:
            cmd += [f"--{key}", str(defaults[key])]
    if os.path.exists(gene_table_stats):
        cmd += ["--gene_table_stats", gene_table_stats]
    if logo and os.path.exists(logo):
        cmd += ["--logo", logo]

    done = subprocess.run(cmd)
    if done.returncode != 0:
        if os.path.exists(f"{report}.annotating"):
            os.remove(f"{report}.annotating")
        raise AnnotateError(f"generate_filtering_report.py failed (exit {done.returncode}); "
                            "filtering_report.html is left as it was")
    backup = os.path.join(results, BACKUP_REPORT)
    if os.path.exists(report) and not os.path.exists(backup):
        shutil.copy2(report, backup)
        logger.info(f"Kept the previous report as {BACKUP_REPORT}")
    os.replace(f"{report}.annotating", report)
    return report


# --------------------------------------------------------------------------
# CLI
# --------------------------------------------------------------------------

def main(argv=None):
    parser = argparse.ArgumentParser(
        description="Add the samplesheet's published cell lists to a finished run's h5ad objects, "
                    "metacell summaries and filtering report, in place, without re-running the pipeline.")
    parser.add_argument("--results", required=True, help="The run's results directory (its outdir)")
    parser.add_argument("--samplesheet", required=True,
                        help="The run's samplesheet with a published_barcodes column (sample names as in the run)")
    parser.add_argument("--min_match", type=float, default=0.5,
                        help="Warn when less than this share of a list is among the sample's cells "
                             "(published_barcodes_min_match; default 0.5)")
    parser.add_argument("--dry_run", action="store_true", help="Match every list and report; write nothing")
    parser.add_argument("--summary", default=None,
                        help="Where to write the match counts per object, tab-separated (default: beside the "
                             "samplesheet, <samplesheet name>.matches.tsv)")
    parser.add_argument("--skip_report", action="store_true",
                        help="Annotate the objects and summaries but leave filtering_report.html as it is")
    parser.add_argument("--template", default=os.path.join(HERE, "filtering_report.html"),
                        help="The report template (default: this pipeline's bin/filtering_report.html)")
    parser.add_argument("--logo", default=os.path.join(PROJECT_DIR, "assets", "bca_logo.svg"))
    args = parser.parse_args(argv)

    results = os.path.abspath(args.results)
    try:
        if not os.path.isdir(results):
            raise AnnotateError(f"{results} is not a directory")
        expected, lists = read_samplesheet(args.samplesheet)
        all_samples = list(expected)
        logger.info(f"{len(lists)} of {len(all_samples)} samples have a list: {', '.join(lists)}")

        targets, problems = plan(results, lists, all_samples, args.min_match)
        if problems:
            raise AnnotateError("Nothing was written; these lists do not fit their objects:\n  " + "\n  ".join(problems))
        if not targets:
            raise AnnotateError(f"No anndata/<id>/<id>.h5ad or metacells/<id>/<id>_mc2_cells.h5ad under {results}")
    except (AnnotateError, pb.ListError) as err:
        logger.error(str(err))
        return 2

    widths = [len(c) for c in SUMMARY_COLUMNS]
    print(f"\n{'object':<70} " + " ".join(f"{c:>{w}}" for c, w in zip(SUMMARY_COLUMNS, widths)))
    for t in targets:
        c = counts(t.light)
        rel = os.path.relpath(t.path, results)
        print(f"{rel:<70} " + " ".join(f"{n:>{w}}" for n, w in zip(c, widths)))
    print()

    if args.dry_run:
        logger.info("Dry run: nothing written")
        return 0

    try:
        summary = args.summary or summary_path(args.samplesheet)
        write_summary(summary, results, targets)
        logger.info(f"Wrote the match summary to {summary}")
    except OSError as err:
        logger.error(f"Cannot write the match summary: {err}")
        return 2

    try:
        written = 0
        for t in targets:
            if t.changed:
                write_light(t.path, t.light, t.removed_uns)
                written += 1
        logger.info(f"Annotated {written} objects")

        gene_table = os.path.join(results, "metacells", "gene_table", "gene_table.tsv")
        for t in targets:
            if t.kind != "mc2_cells":
                continue
            summary = t.path[: -len("_mc2_cells.h5ad")] + "_mc_summary.json"
            if not os.path.exists(summary):
                logger.warning(f"{os.path.relpath(summary, results)} does not exist; not rebuilt")
                continue
            if not os.path.exists(gene_table):
                raise AnnotateError(f"{gene_table} does not exist; the summaries cannot be rebuilt")
            if rebuild_summary(t.path, summary, gene_table) is not None:
                logger.info(f"Rebuilt {os.path.relpath(summary, results)}")

        if not args.skip_report:
            report = rebuild_report(results, expected, all_samples, args.template, args.logo)
            if report:
                logger.info(f"Rebuilt {os.path.relpath(report, results)}")
    except AnnotateError as err:
        logger.error(str(err))
        return 2
    return 0


if __name__ == "__main__":
    sys.exit(main())
