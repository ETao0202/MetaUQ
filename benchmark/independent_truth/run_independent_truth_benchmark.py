#!/usr/bin/env python3
"""Reproducible 3-arm independent ground-truth attribution benchmark for MetaUQ.

Compares three frozen reference-mapping arms on identical paired-end reads with
identical CoverM parameters:
  1. full         : unpruned candidate reference catalogue
  2. simple_prune : simple Sylph presence/abundance filter (no ANI/containment decoy logic)
  3. metauq_prune : MetaUQ decoy pruning (frozen default thresholds)

Ground-truth labels enter strictly at post-hoc scoring. Supports both end-to-end
execution (`execute`) and evaluation of pre-generated CoverM/Sylph tables (`evaluate`).
"""

from __future__ import annotations

import argparse
import csv
import json
import math
import random
import resource
import shutil
import statistics
import subprocess
import sys
import tempfile
import time
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parents[2]
if str(REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(REPO_ROOT))

from src.metareconcile.reference_comparison import load_truth, read_counts
from src.metareconcile.sylph_decoy_pruner import (
    PruningConfig,
    parse_sylph_profile,
    prune_reference_candidates,
)

ARMS = ("full", "simple_prune", "metauq_prune")
DEFAULT_MAX_RECALL_LOSS_PP = 2.0
FROZEN_PRUNING = PruningConfig(
    min_eff_cov=0.05,
    min_containment_frac=0.15,
    min_adjusted_ani=95.0,
    max_reassigned_frac=0.50,
)


def load_candidate_list(path: Path) -> list[str]:
    out = []
    seen = set()
    with path.open() as fh:
        for line in fh:
            tok = line.strip()
            if not tok or tok.startswith("#"):
                continue
            acc = tok.split()[0]
            if acc not in seen:
                seen.add(acc)
                out.append(acc)
    if not out:
        raise ValueError(f"{path}: candidate reference list is empty")
    return out


def simple_prune_catalogue(
    candidates: list[str],
    sylph_profile: Path,
    min_tax_abund: float = 0.0,
) -> dict[str, str]:
    """Retain Sylph candidates with positive taxonomic abundance or effective coverage of at least 0.01."""
    states = dict.fromkeys(candidates, "pruned")
    with sylph_profile.open() as stream:
        for row in csv.DictReader(stream, delimiter="\t"):
            acc = Path(row["Genome_file"]).stem
            if acc in states and (float(row["Taxonomic_abundance"]) > min_tax_abund or float(row["Eff_cov"]) >= 0.01):
                states[acc] = "retained"
    return states


def metauq_prune_catalogue(
    candidates: list[str],
    sylph_profile: Path,
    config: PruningConfig | None = None,
) -> tuple[dict[str, str], set[str]]:
    """Run frozen MetaUQ decoy pruning and return (states, sylph_detected_accessions)."""
    cfg = config or FROZEN_PRUNING
    detected = parse_sylph_profile(sylph_profile)
    retained, _ = prune_reference_candidates(candidates, detected, cfg)
    retained_set = set(retained)
    states = {acc: "retained" if acc in retained_set else "pruned" for acc in candidates}
    return states, set(detected.keys())


def _resolve_ref_fasta(ref_dir: Path, acc: str) -> Path:
    matches: list[Path] = []
    for ext in ("fna", "fa", "fasta"):
        p = ref_dir / f"{acc}.{ext}"
        if p.is_file() and p.stat().st_size > 0:
            matches.append(p)
        for p2 in sorted(ref_dir.glob(f"{acc}_*.{ext}")):
            if p2.is_file() and p2.stat().st_size > 0 and p2 not in matches:
                matches.append(p2)
    if len(matches) != 1:
        raise FileNotFoundError(f"Expected exactly 1 FASTA for {acc} under {ref_dir}, found {len(matches)}")
    return matches[0]


def _run_coverm_arm(
    r1: Path,
    r2: Path,
    retained: list[str],
    ref_dir: Path,
    out_tsv: Path,
    threads: int,
) -> None:
    """Run CoverM with frozen parameters; an empty catalogue has a header-only result."""
    if not retained:
        out_tsv.write_text("Genome\tMean\tRead Count\tCovered Fraction\tLength\n")
        return

    with tempfile.TemporaryDirectory(prefix="metauq_coverm_") as tmp:
        cat_dir = Path(tmp) / "catalogue"
        cat_dir.mkdir()
        for acc in retained:
            src = _resolve_ref_fasta(ref_dir, acc)
            (cat_dir / f"{acc}.fna").symlink_to(src.resolve())

        cmd = [
            "coverm", "genome",
            "-t", str(threads),
            "-1", str(r1),
            "-2", str(r2),
            "--genome-fasta-directory", str(cat_dir),
            "-x", "fna",
            "-m", "mean", "count", "covered_fraction", "length",
            "--min-covered-fraction", "0",
            "-o", str(out_tsv),
        ]
        proc = subprocess.run(cmd, capture_output=True, text=True)
        if proc.returncode != 0:
            raise RuntimeError(f"CoverM failed (rc={proc.returncode}): {proc.stderr[-500:]}")


def _used_cpu_seconds() -> float:
    child_usage = resource.getrusage(resource.RUSAGE_CHILDREN)
    return time.process_time() + child_usage.ru_utime + child_usage.ru_stime


def score_arm_counts(
    sample_id: str,
    arm: str,
    candidates: list[str],
    retained: set[str],
    counts: dict[str, float],
    sylph_detected: set[str],
    truth: dict[str, str],
    wall_seconds: float | None = None,
    cpu_seconds: float | None = None,
) -> dict[str, object]:
    """Score one (sample, arm) strictly post-hoc against truth (if complete)."""
    cand_set = set(candidates)
    if not retained <= cand_set or (arm == "full" and retained != cand_set):
        raise ValueError(f"{sample_id}/{arm}: invalid retained reference catalogue")
    if set(counts) != retained:
        raise ValueError(f"{sample_id}/{arm}: CoverM rows differ from the retained reference catalogue")
    complete_truth = bool(truth) and set(truth.keys()) == cand_set

    total_reads = sum(counts.values())
    unsupported_reads = sum(v for acc, v in counts.items() if acc not in sylph_detected)
    unsupported_share = (unsupported_reads / total_reads) if total_reads > 0 else None

    row: dict[str, object] = {
        "sample_id": sample_id,
        "arm": arm,
        "candidate_references": len(candidates),
        "retained_references": len(retained),
        "total_assigned_reads": total_reads,
        "unsupported_assigned_reads": unsupported_reads,
        "unsupported_read_share": round(unsupported_share, 6) if unsupported_share is not None else None,
        "truth_state": "complete" if complete_truth else ("partial" if truth else "unavailable"),
        "true_present_count": None,
        "detected_present_count": None,
        "present_recall": None,
        "absent_assigned_reads": None,
        "absent_read_share": None,
        "wall_seconds": wall_seconds,
        "cpu_seconds": cpu_seconds,
    }

    if complete_truth:
        present = {acc for acc, st in truth.items() if st == "present"}
        absent = cand_set - present
        det_present = sum(1 for acc in present if counts.get(acc, 0.0) > 0.0)
        absent_reads = sum(counts.get(acc, 0.0) for acc in absent)
        row.update({
            "true_present_count": len(present),
            "detected_present_count": det_present,
            "present_recall": round(det_present / len(present), 6) if present else None,
            "absent_assigned_reads": absent_reads,
            "absent_read_share": round(absent_reads / total_reads, 6) if total_reads > 0 else None,
        })
    return row


def paired_bootstrap_ci(
    deltas: list[float],
    n_resamples: int = 10000,
    seed: int = 42,
) -> dict[str, object]:
    """Compute paired summary + 95% percentile bootstrap CI across samples."""
    n = len(deltas)
    if n == 0:
        return {"n_samples": 0, "mean": None, "median": None, "ci95_low": None, "ci95_high": None}
    rng = random.Random(seed)
    means = []
    for _ in range(n_resamples):
        draw = [deltas[rng.randrange(n)] for _ in range(n)]
        means.append(sum(draw) / n)
    means.sort()
    lo_idx = int(0.025 * (n_resamples - 1))
    hi_idx = int(0.975 * (n_resamples - 1))
    return {
        "n_samples": n,
        "mean": round(statistics.fmean(deltas), 6),
        "median": round(statistics.median(deltas), 6),
        "ci95_low": round(means[lo_idx], 6),
        "ci95_high": round(means[hi_idx], 6),
        "n_negative": sum(1 for d in deltas if d < 0),
        "n_zero": sum(1 for d in deltas if d == 0),
        "n_positive": sum(1 for d in deltas if d > 0),
    }


def summarize_benchmark(
    per_sample_rows: list[dict[str, object]],
    max_recall_loss_pp: float = DEFAULT_MAX_RECALL_LOSS_PP,
) -> tuple[list[dict[str, object]], dict[str, object], list[dict[str, object]]]:
    """Compute per-arm summary, paired uncertainty (MetaUQ vs full & simple_prune), and failure cases."""
    by_arm: dict[str, list[dict[str, object]]] = {a: [] for a in ARMS}
    by_sample: dict[str, dict[str, dict[str, object]]] = {}
    for r in per_sample_rows:
        arm = str(r["arm"])
        sid = str(r["sample_id"])
        sample_arms = by_sample.setdefault(sid, {})
        if not sid or arm not in by_arm or arm in sample_arms:
            raise ValueError(f"Invalid or repeated benchmark arm for {sid!r}: {arm!r}")
        by_arm[arm].append(r)
        sample_arms[arm] = r
    if not by_sample:
        raise ValueError("Expected at least one benchmark sample")
    for sid, arms in by_sample.items():
        if set(arms) != set(ARMS):
            raise ValueError(f"{sid}: expected all three benchmark arms")

    arm_summary: list[dict[str, object]] = []
    for arm in ARMS:
        rows = by_arm[arm]
        if not rows:
            continue
        recalls = [float(r["present_recall"]) for r in rows if r["present_recall"] is not None]
        absents = [float(r["absent_read_share"]) for r in rows if r["absent_read_share"] is not None]
        unsup = [float(r["unsupported_read_share"]) for r in rows if r["unsupported_read_share"] is not None]
        cpus = [float(r["cpu_seconds"]) for r in rows if r["cpu_seconds"] is not None]
        arm_summary.append({
            "arm": arm,
            "n_samples": len(rows),
            "mean_retained_references": round(statistics.fmean(float(r["retained_references"]) for r in rows), 2),
            "mean_total_assigned_reads": round(statistics.fmean(float(r["total_assigned_reads"]) for r in rows), 1),
            "mean_present_recall": round(statistics.fmean(recalls), 6) if recalls else None,
            "mean_absent_read_share": round(statistics.fmean(absents), 6) if absents else None,
            "mean_unsupported_read_share": round(statistics.fmean(unsup), 6) if unsup else None,
            "total_cpu_seconds": round(sum(cpus), 3) if cpus else None,
        })

    paired: dict[str, object] = {}
    for baseline in ("full", "simple_prune"):
        d_absent: list[float] = []
        d_recall: list[float] = []
        d_unsup: list[float] = []
        for sid in sorted(by_sample):
            m = by_sample[sid].get("metauq_prune")
            b = by_sample[sid].get(baseline)
            if not m or not b:
                continue
            if m["absent_read_share"] is not None and b["absent_read_share"] is not None:
                d_absent.append(float(m["absent_read_share"]) - float(b["absent_read_share"]))
            if m["present_recall"] is not None and b["present_recall"] is not None:
                d_recall.append(float(m["present_recall"]) - float(b["present_recall"]))
            if m["unsupported_read_share"] is not None and b["unsupported_read_share"] is not None:
                d_unsup.append(float(m["unsupported_read_share"]) - float(b["unsupported_read_share"]))
        paired[f"metauq_vs_{baseline}"] = {
            "absent_read_share_delta": paired_bootstrap_ci(d_absent),
            "present_recall_delta": paired_bootstrap_ci(d_recall),
            "unsupported_read_share_delta": paired_bootstrap_ci(d_unsup),
        }

    failures: list[dict[str, object]] = []
    max_loss = max_recall_loss_pp / 100.0
    for sid in sorted(by_sample):
        m = by_sample[sid].get("metauq_prune")
        f = by_sample[sid].get("full")
        s = by_sample[sid].get("simple_prune")
        if not m or not f:
            continue
        reasons = []
        if m["present_recall"] is not None and f["present_recall"] is not None:
            loss = float(f["present_recall"]) - float(m["present_recall"])
            if loss > max_loss + 1e-9:
                reasons.append(f"recall_loss_exceeded_ceiling({loss*100:.2f}pp>{max_recall_loss_pp:.2f}pp)")
        if m["absent_read_share"] is not None and f["absent_read_share"] is not None:
            if float(m["absent_read_share"]) > float(f["absent_read_share"]) + 1e-9:
                reasons.append("absent_share_higher_than_full")
        if s and m["absent_read_share"] is not None and s["absent_read_share"] is not None:
            if float(m["absent_read_share"]) > float(s["absent_read_share"]) + 1e-9:
                reasons.append("absent_share_higher_than_simple_prune")
        if reasons:
            failures.append({
                "sample_id": sid,
                "failure_reasons": ";".join(reasons),
                "full_present_recall": f["present_recall"],
                "metauq_present_recall": m["present_recall"],
                "full_absent_share": f["absent_read_share"],
                "simple_absent_share": s["absent_read_share"] if s else None,
                "metauq_absent_share": m["absent_read_share"],
            })

    return arm_summary, paired, failures


def _write_tsv(path: Path, rows: list[dict[str, object]], fieldnames: list[str] | None = None) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    cols = fieldnames or (list(rows[0].keys()) if rows else [])
    with path.open("w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=cols, delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(rows)


def cmd_execute(args: argparse.Namespace) -> None:
    for binary in ("sylph", "coverm"):
        if shutil.which(binary) is None:
            raise SystemExit(f"Required binary '{binary}' not found on PATH.")

    outdir = Path(args.outdir)
    outdir.mkdir(parents=True, exist_ok=True)
    candidates = load_candidate_list(Path(args.candidates))
    cand_dict = {c: "retained" for c in candidates}
    ref_dir = Path(args.ref_genome_dir)
    truth_path = Path(args.truth) if args.truth else None

    per_sample_rows: list[dict[str, object]] = []
    with Path(args.samplesheet).open() as fh:
        samples = list(csv.DictReader(fh))

    for row in samples:
        sid = row["sample_id"].strip()
        r1 = Path(row["fastq_1"].strip())
        r2 = Path(row["fastq_2"].strip())
        sdir = outdir / "samples" / sid
        sdir.mkdir(parents=True, exist_ok=True)

        sylph_tsv = sdir / f"{sid}_sylph.tsv"
        proc = subprocess.run(
            ["sylph", "profile", "-t", str(args.threads), str(args.sylph_db), "-1", str(r1), "-2", str(r2), "-o", str(sylph_tsv)],
            capture_output=True, text=True,
        )
        if proc.returncode != 0:
            raise RuntimeError(f"Sylph failed for {sid}: {proc.stderr[-500:]}")

        sylph_detected = set(parse_sylph_profile(sylph_tsv))
        truth = load_truth(truth_path, sid, cand_dict) if truth_path else {}

        for arm in ARMS:
            arm_started = time.perf_counter()
            arm_cpu_started = _used_cpu_seconds()
            retained = candidates
            if arm == "simple_prune":
                states = simple_prune_catalogue(candidates, sylph_tsv, min_tax_abund=args.simple_min_abund)
                retained = [c for c in candidates if states[c] == "retained"]
            elif arm == "metauq_prune":
                states, _ = metauq_prune_catalogue(candidates, sylph_tsv)
                retained = [c for c in candidates if states[c] == "retained"]
            cov_tsv = sdir / f"{sid}_{arm}_coverm.tsv"
            _run_coverm_arm(r1, r2, retained, ref_dir, cov_tsv, args.threads)
            counts = read_counts(cov_tsv)
            result = score_arm_counts(sid, arm, candidates, set(retained), counts, sylph_detected, truth)
            result["wall_seconds"] = round(time.perf_counter() - arm_started, 4)
            result["cpu_seconds"] = round(_used_cpu_seconds() - arm_cpu_started, 4)
            per_sample_rows.append(result)

    _emit_outputs(outdir, per_sample_rows, args.max_recall_loss_pp, args.db_version)


def cmd_evaluate(args: argparse.Namespace) -> None:
    outdir = Path(args.outdir)
    outdir.mkdir(parents=True, exist_ok=True)
    truth_path = Path(args.truth) if args.truth else None

    per_sample_rows: list[dict[str, object]] = []
    manifest_path = Path(args.manifest)
    with manifest_path.open() as fh:
        for row in csv.DictReader(fh, delimiter="\t"):
            sid = row["sample_id"].strip()
            arm = row["arm"].strip()
            cands = load_candidate_list(manifest_path.parent / row["candidates"].strip())
            sylph_tsv = manifest_path.parent / row["sylph_profile"].strip()
            cov_tsv = manifest_path.parent / row["coverm_profile"].strip()
            sylph_detected = set(parse_sylph_profile(sylph_tsv).keys())
            counts = read_counts(cov_tsv)
            truth = load_truth(truth_path, sid, {c: "retained" for c in cands}) if truth_path else {}
            wall_s = float(row["wall_seconds"]) if row.get("wall_seconds") else None
            cpu_s = float(row["cpu_seconds"]) if row.get("cpu_seconds") else None
            per_sample_rows.append(
                score_arm_counts(sid, arm, cands, set(counts.keys()), counts, sylph_detected, truth, wall_s, cpu_s)
            )

    _emit_outputs(outdir, per_sample_rows, args.max_recall_loss_pp, args.db_version)


def _emit_outputs(
    outdir: Path,
    per_sample_rows: list[dict[str, object]],
    max_recall_loss_pp: float,
    db_version: str,
) -> None:
    arm_summary, paired, failures = summarize_benchmark(per_sample_rows, max_recall_loss_pp)
    _write_tsv(outdir / "per_sample_arms.tsv", per_sample_rows)
    _write_tsv(outdir / "arm_summary.tsv", arm_summary)
    _write_tsv(
        outdir / "failure_cases.tsv",
        failures,
        fieldnames=[
            "sample_id", "failure_reasons", "full_present_recall", "metauq_present_recall",
            "full_absent_share", "simple_absent_share", "metauq_absent_share",
        ],
    )
    payload = {
        "db_version": db_version,
        "max_recall_loss_pp": max_recall_loss_pp,
        "n_records": len(per_sample_rows),
        "n_failure_cases": len(failures),
        "arm_summary": arm_summary,
        "paired_uncertainty": paired,
    }
    (outdir / "paired_uncertainty.json").write_text(json.dumps(payload, indent=2) + "\n")
    print(f"Benchmark scored ({len(per_sample_rows)} arm-sample records, {len(failures)} failure case(s)) -> {outdir}")


def build_parser() -> argparse.ArgumentParser:
    p = argparse.ArgumentParser(description="Frozen 3-arm independent ground-truth attribution benchmark")
    sub = p.add_subparsers(dest="cmd", required=True)

    p_ex = sub.add_parser("execute", help="Run Sylph + 3 frozen CoverM arms end-to-end on independent truth data")
    p_ex.add_argument("--samplesheet", required=True)
    p_ex.add_argument("--sylph-db", required=True)
    p_ex.add_argument("--candidates", required=True)
    p_ex.add_argument("--ref-genome-dir", required=True)
    p_ex.add_argument("--truth", default=None)
    p_ex.add_argument("--db-version", default="cami2_frozen")
    p_ex.add_argument("--simple-min-abund", type=float, default=0.0)
    p_ex.add_argument("--max-recall-loss-pp", type=float, default=DEFAULT_MAX_RECALL_LOSS_PP)
    p_ex.add_argument("--threads", type=int, default=4)
    p_ex.add_argument("--outdir", required=True)
    p_ex.set_defaults(func=cmd_execute)

    p_ev = sub.add_parser("evaluate", help="Score pre-generated per-arm CoverM + Sylph tables")
    p_ev.add_argument("--manifest", required=True)
    p_ev.add_argument("--truth", default=None)
    p_ev.add_argument("--db-version", default="external_eval")
    p_ev.add_argument("--max-recall-loss-pp", type=float, default=DEFAULT_MAX_RECALL_LOSS_PP)
    p_ev.add_argument("--outdir", required=True)
    p_ev.set_defaults(func=cmd_evaluate)
    return p


def main(argv: list[str] | None = None) -> None:
    args = build_parser().parse_args(argv)
    args.func(args)


if __name__ == "__main__":
    main()
