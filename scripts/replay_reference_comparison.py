#!/usr/bin/env python3
"""Re-score the four archived Phase 0 CoverM pairs using the new comparison contract."""

import argparse
import csv
from pathlib import Path
import sys
from tempfile import TemporaryDirectory

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from src.metareconcile.reference_comparison import compare_references, write_comparison
from src.metareconcile.reference_review import reference_review_plan
from src.metareconcile.sylph_decoy_pruner import parse_sylph_profile, score_attribution_uncertainty


def read_tsv(path):
    with path.open() as source:
        return list(csv.DictReader(source, delimiter="\t"))


def normalize_legacy_profile(source, target, catalogue):
    # Archived files use RefSeq filenames; the live mapper stages files by accession.
    rows = read_tsv(source)
    for row in rows:
        name = row["Genome"]
        matches = [acc for acc in catalogue if name == acc or name.startswith(f"{acc}_")]
        if len(matches) != 1:
            raise ValueError(f"Unexpected archived reference label {name!r} in {source}")
        row["Genome"] = matches[0]
    write_comparison(target, rows)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("project", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("--review-output", type=Path, help="Replay a budgeted review policy against all paired results")
    parser.add_argument("--review-limit", type=int, default=2)
    parser.add_argument("--review-threshold", type=float, default=0.10)
    args = parser.parse_args()
    baseline = args.project / "results/gate0b/strain_decoy"
    corrected = args.project / "results/gate0b/strain_decoy_pruned"
    summaries = []
    with TemporaryDirectory() as temp:
        tmp = Path(temp)
        pruning_tables = []
        for path in sorted(baseline.glob("*_catalog.tsv")):
            sample = path.name.removesuffix("_catalog.tsv")
            labels = read_tsv(path)
            catalogue = {row["assembly_accession"] for row in labels}
            write_comparison(tmp / "truth.tsv", [
                {"sample_id": sample, "accession": row["assembly_accession"],
                 "status": {"present": "present", "decoy": "absent"}[row["role"]]}
                for row in labels
            ])
            decisions = read_tsv(corrected / f"{sample}_pruning_log.tsv")
            pruning = tmp / f"{sample}_pruned_references.tsv"
            sylph = parse_sylph_profile(baseline.parent / f"{sample}_sylph_complete.tsv") if args.review_output else {}
            write_comparison(pruning, [
                {"accession": row["assembly_accession"], "status": row["status"], "reason": row["reason"],
                 "attribution_uncertainty": score_attribution_uncertainty(row["assembly_accession"], sylph)[1]}
                for row in decisions
            ])
            pruning_tables.append(pruning)
            normalize_legacy_profile(baseline / f"{sample}_present_plus_decoys.tsv", tmp / "full.tsv", catalogue)
            normalize_legacy_profile(corrected / f"{sample}_sylph_pruned.tsv", tmp / "pruned.tsv", catalogue)
            summary, _ = compare_references(sample, pruning, tmp / "full.tsv", tmp / "pruned.tsv",
                                            "phase0_versioned_refseq", tmp / "truth.tsv")
            summaries.append(summary)
        if args.review_output and summaries:
            paired = {row["sample_id"]: row for row in summaries}
            review_rows = reference_review_plan(pruning_tables, args.review_limit, args.review_threshold)
            for row in review_rows:
                comparison = paired[row["sample_id"]]
                row["exhaustive_mapping_changed"] = comparison["first_observed_difference"] == "competitive_mapping"
                row["exhaustive_absent_assignments_delta"] = comparison["absent_assignments_delta"]
                row["exhaustive_true_reference_delta"] = (
                    comparison["pruned_detected_true_references"] - comparison["full_detected_true_references"]
                )
            args.review_output.parent.mkdir(parents=True, exist_ok=True)
            write_comparison(args.review_output, review_rows)
    if not summaries:
        raise SystemExit("No archived Phase 0 reference catalogues found")
    args.output.parent.mkdir(parents=True, exist_ok=True)
    write_comparison(args.output, summaries)


if __name__ == "__main__":
    main()
