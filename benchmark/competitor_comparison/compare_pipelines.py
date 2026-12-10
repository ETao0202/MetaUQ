#!/usr/bin/env python3
"""Compare explicitly inventoried final MAGs from matched biological samples."""
import argparse
import csv
import hashlib
import json
import math
import subprocess
import sys
import tempfile
from collections import defaultdict
from pathlib import Path

from canonical_bins import build_truth, score_truth, write_collection

RUN_COLUMNS = "pipeline version sample_id input_id budget_id task cache_mode state bins receipt".split()
METRICS = "total_mags hq_mags mq_mags quality_status truth_genomes recovered_genomes wall_seconds cpu_seconds peak_task_rss_bytes resource_source".split()
STATES = {"complete", "failed", "unavailable", "not_applicable"}


def read_table(path, columns):
    with path.open(newline="", encoding="utf-8-sig") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        if not reader.fieldnames or set(columns) - set(reader.fieldnames) or len(reader.fieldnames) != len(set(reader.fieldnames)):
            raise ValueError(f"{path}: expected columns {', '.join(columns)}")
        rows = list(reader)
    if any(None in row or any(row[k] is None for k in columns) for row in rows):
        raise ValueError(f"{path}: malformed row")
    return rows


def inputs_from_runs(specs):
    rows = []
    for spec in specs:
        label, separator, folder = spec.partition("=")
        if not label.strip() or not separator or not folder.strip():
            raise ValueError(f"expected PIPELINE=OUTDIR, got {spec}")
        manifest = Path(folder) / "benchmark_manifest.tsv"
        subset = load_runs(manifest)
        if any(r["pipeline"] != label for r in subset):
            raise ValueError(f"{manifest}: pipeline differs from --run label")
        rows.extend(subset)
    return rows


def load_runs(manifest):
    rows = read_table(manifest, RUN_COLUMNS)
    for row in rows:
        row["base"] = manifest.parent
    if not rows:
        raise ValueError(f"{manifest}: no attempts declared")
    return rows


def validate_matrix(runs):
    keys = set()
    groups = defaultdict(dict)
    pipelines = defaultdict(set)
    contexts = {}
    versions = {}
    for row in runs:
        if any(not row[k] or row[k] == "." for k in RUN_COLUMNS[:-2]):
            raise ValueError(f"missing run identity or state: {row}")
        sample, tool, task, cache = (row[k] for k in ("sample_id", "pipeline", "task", "cache_mode"))
        group = (task, cache)
        key = (sample, tool, *group)
        if key in keys or row["state"] not in STATES or cache not in {"cold", "resume"}:
            raise ValueError(f"{key}: duplicate run or invalid state/cache mode")
        keys.add(key)
        if versions.setdefault(tool, row["version"]) != row["version"]:
            raise ValueError(f"{tool}: inconsistent version")
        match = (row["input_id"], row["budget_id"])
        if contexts.setdefault((task, sample), match) != match:
            raise ValueError(f"{sample}: mismatched input or resource budget")
        groups[group].setdefault(sample, set()).add(tool)
        pipelines[group].add(tool)
    for group, samples in groups.items():
        if any(tools != pipelines[group] for tools in samples.values()):
            raise ValueError(f"{group}: incomplete comparison matrix; declare every attempted sample and pipeline")


def nonnegative(value):
    number = float(value)
    if not math.isfinite(number) or number < 0:
        raise ValueError(f"expected a finite nonnegative measurement, got {value}")
    return number


def receipt_metrics(path, state):
    doc = json.loads(path.read_text())
    rc = doc.get("exit_code")
    if type(rc) is not int or (state == "complete") != (rc == 0):
        raise ValueError(f"{path}: receipt exit_code disagrees with state")
    out = {}
    for key in ("wall_seconds", "cpu_seconds", "peak_task_rss_bytes"):
        if doc.get(key) is not None:
            out[key] = nonnegative(doc[key])
    if out and not doc.get("resource_source"):
        raise ValueError(f"{path}: resource_source required for measured resources")
    out["resource_source"] = doc.get("resource_source")
    return out


def inventory(path):
    bins = {}
    for row in read_table(path, ["bin_id", "fasta"]):
        name = row["bin_id"]
        if not name or name in bins or not row["fasta"]:
            raise ValueError(f"{path}: missing/duplicate final bin identity {name!r}")
        bins[name] = path.parent / row["fasta"]
    return bins


def confirmed_empty(path, sample):
    report = json.loads(path.read_text())
    if report.get("sample_id") != sample or report.get("outcome") != "no_bins" or not report.get("reason"):
        raise ValueError(f"{path}: expected a sample-specific explicit no_bins outcome")
    source = path.parent / str(report.get("source", ""))
    if not source.is_file() or not source.stat().st_size:
        raise ValueError(f"{path}: missing native evidence for empty catalogue")
    if hashlib.sha256(source.read_bytes()).hexdigest() != report.get("source_sha256"):
        raise ValueError(f"{path}: native empty-outcome evidence digest mismatch")


def quality_counts(path, bins):
    seen = set()
    hq = mq = 0
    assessor = None
    cols = ["bin_id", "fasta_sha256", "assessor", "completeness", "contamination"]
    for row in read_table(path, cols):
        name = row["bin_id"]
        if name not in bins or name in seen:
            raise ValueError(f"{path}: unexpected or repeated bin {name}")
        seen.add(name)
        if not row["assessor"] or (assessor is not None and row["assessor"] != assessor):
            raise ValueError(f"{path}: inconsistent assessor identity")
        assessor = row["assessor"]
        sha = hashlib.sha256()
        with bins[name].open("rb") as f:
            for chunk in iter(lambda: f.read(1024 * 1024), b""):
                sha.update(chunk)
        if sha.hexdigest() != row["fasta_sha256"]:
            raise ValueError(f"{path}: wrong FASTA digest for {name}")
        comp = nonnegative(row["completeness"])
        cont = nonnegative(row["contamination"])
        if comp > 100:
            raise ValueError(f"{path}: completeness exceeds 100")
        if comp >= 90 and cont <= 5:
            hq += 1
        elif comp >= 50 and cont <= 10:
            mq += 1
    if seen != bins.keys():
        raise ValueError(f"{path}: missing final bins in quality assessment")
    return hq, mq, assessor


def references(path):
    groups = defaultdict(dict)
    if path:
        for row in read_table(path, ["sample_id", "genome_id", "domain", "fasta"]):
            sample, genome, domain, fasta = (row[k] for k in ("sample_id", "genome_id", "domain", "fasta"))
            if not all([sample, genome, domain, fasta]) or genome in groups[sample]:
                raise ValueError(f"{path}: missing field or duplicate truth genome {sample}/{genome}")
            groups[sample][genome] = (domain, path.parent / fasta)
        if not groups:
            raise ValueError(f"{path}: no ground-truth members")
    return groups


def evaluate(runs, truth, args, scratch):
    validate_matrix(runs)
    if truth.keys() - {r["sample_id"] for r in runs}:
        raise ValueError("truth contains a sample outside the declared comparison")
    rows, by_bin, by_genome = [], [], []
    databases, assessors = {}, {}
    blast_version = None
    has_invalid = False
    for idx, run in enumerate(runs):
        meta = {k: run[k] for k in RUN_COLUMNS[:-3]}
        state = run["state"]
        result = {**meta, "state": state, "detail": run.get("note", ""),
                  **dict.fromkeys(METRICS), "quality_assessor": None, "truth_blast_version": None}
        rows.append(result)
        sample = meta["sample_id"]
        if state in {"unavailable", "not_applicable"}:
            continue
        try:
            result.update(receipt_metrics(run["base"] / run["receipt"], state))
            if state == "failed":
                continue
            bins = inventory(run["base"] / run["bins"])
            if not bins:
                empty_report = run.get("empty_report")
                if not empty_report or empty_report == ".":
                    raise ValueError("empty inventory without native no_bins evidence")
                confirmed_empty(run["base"] / empty_report, sample)
            folder = scratch / f"run{idx}"
            folder.mkdir()
            query = folder / "queries.fa"
            owners, bp = write_collection(bins.items(), query, "q", reject_duplicate_bins=True)
            scores = {"total_mags": len(bins), "quality_status": "unassessed"}
            quality = run.get("quality", "")
            assessor = None
            if quality and quality != ".":
                hq, mq, assessor = quality_counts(run["base"] / quality, bins)
                scores.update(hq_mags=hq, mq_mags=mq, quality_status="complete", quality_assessor=assessor)
            elif not bins:
                scores.update(hq_mags=0, mq_mags=0, quality_status="empty_final_catalogue")
            if sample in truth:
                if blast_version is None:
                    blast_version = subprocess.check_output([args.blastn, "-version"], text=True).splitlines()[0]
                if sample not in databases:
                    refdir = scratch / f"db{idx}"
                    refdir.mkdir()
                    databases[sample] = build_truth([(g, p) for g, (_, p) in truth[sample].items()],
                                                    refdir, args.makeblastdb)
                details, detected = score_truth(query, owners, bp, databases[sample], args.blastn,
                                                args.threads, folder / "alignments.tsv")
                scores.update(truth_genomes=len(truth[sample]), recovered_genomes=len(detected),
                              truth_blast_version=blast_version)
                by_bin.extend({**meta, **x} for x in details)
                best = {}
                for item in details:
                    g = item["matched_genome_id"]
                    fraction, purity = item["aligned_genome_fraction"], item["exact_base_purity"]
                    if g is None:
                        continue
                    rank = (fraction >= 0.90 and purity >= 0.95, 2 * fraction * purity / (fraction + purity))
                    if g not in best or rank > best[g][0]:
                        best[g] = (rank, item)
                for g, (domain, _) in truth[sample].items():
                    item = best[g][1] if g in best else {}
                    by_genome.append({**meta, "genome_id": g, "domain": domain, "recovered": g in detected,
                                      "best_bin_id": item.get("bin_id"),
                                      "best_genome_fraction": item.get("aligned_genome_fraction", 0.0),
                                      "best_bin_purity": item.get("exact_base_purity")})
            if assessor:
                assessors.setdefault(meta["task"], set()).add(assessor)
            result.update(scores)
        except (ValueError, OSError, subprocess.CalledProcessError) as ex:
            result["state"] = "invalid_evidence"
            result["detail"] = str(ex)
            has_invalid = True
    for task, names in assessors.items():
        if len(names) != 1:
            raise ValueError(f"{task}: independent quality assessor/version differs across runs: {sorted(names)}")
    return rows, by_bin, by_genome, has_invalid


def write_table(path, rows, fields):
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="") as f:
        w = csv.DictWriter(f, fields, delimiter="\t")
        w.writeheader()
        for row in rows:
            w.writerow({k: "NA" if row[k] is None else row[k] for k in fields})


def main():
    p = argparse.ArgumentParser(description=__doc__)
    inputs = p.add_mutually_exclusive_group(required=True)
    inputs.add_argument("--manifest", type=Path)
    inputs.add_argument("--run", action="append", help="PIPELINE=OUTDIR containing benchmark_manifest.tsv")
    p.add_argument("--truth", type=Path, help="sample-specific truth reference inventory")
    p.add_argument("--blastn", default="blastn")
    p.add_argument("--makeblastdb", default="makeblastdb")
    p.add_argument("--threads", type=int, default=1)
    p.add_argument("--out-tsv", required=True, type=Path)
    p.add_argument("--out-json", type=Path)
    p.add_argument("--bin-tsv", type=Path)
    p.add_argument("--genome-tsv", type=Path)
    args = p.parse_args()
    try:
        if args.threads < 1:
            raise ValueError("--threads must be positive")
        rows = load_runs(args.manifest) if args.manifest else inputs_from_runs(args.run)
        with tempfile.TemporaryDirectory(prefix="metauq-compare-") as tmp:
            rows, bins, genomes, invalid = evaluate(rows, references(args.truth), args, Path(tmp))
        write_table(args.out_tsv, rows, list(rows[0]))
        meta = RUN_COLUMNS[:-3]
        if args.bin_tsv:
            write_table(args.bin_tsv, bins, meta + ["bin_id", "bp", "matched_genome_id", "aligned_genome_fraction", "exact_base_purity"])
        if args.genome_tsv:
            write_table(args.genome_tsv, genomes, meta + ["genome_id", "domain", "recovered", "best_bin_id", "best_genome_fraction", "best_bin_purity"])
        if args.out_json:
            args.out_json.parent.mkdir(parents=True, exist_ok=True)
            args.out_json.write_text(json.dumps(rows, indent=2, allow_nan=False) + "\n")
    except (ValueError, OSError) as ex:
        p.exit(2, f"comparison input error: {ex}\n")
    return int(invalid)


if __name__ == "__main__":
    sys.exit(main())
