"""Select bounded reference comparisons from pre-mapping evidence."""

from __future__ import annotations

import csv
import math
from pathlib import Path

from .reference_comparison import load_candidate_status


def reference_review_plan(paths: list[Path], limit: int, threshold: float) -> list[dict]:
    if limit < 1 or not math.isfinite(threshold) or not 0 <= threshold <= 1:
        raise ValueError("Review requires a positive sample limit and a threshold in [0, 1]")

    rows = {}
    for path in paths:
        suffix = "_pruned_references.tsv"
        sample = path.name.removesuffix(suffix)
        if sample == path.name or not sample or sample in rows:
            raise ValueError(f"Expected a unique sample in <sample>{suffix}: {path}")
        states = load_candidate_status(path)
        observed = []
        with path.open() as source:
            for row in csv.DictReader(source, delimiter="\t"):
                if row["reason"] == "not_detected_by_sylph":
                    continue
                score = float(row["attribution_uncertainty"])
                if not math.isfinite(score) or not 0 <= score <= 1:
                    raise ValueError(f"Invalid attribution uncertainty in {path}")
                observed.append((row["status"], score))

        retained = sum(status == "retained" for status in states.values())
        observed_pruned = sum(status == "pruned" for status, _ in observed)
        max_score = max((score for _, score in observed), default=None)
        if retained == len(states):
            trigger, priority = "same_catalogue", 0
        elif not retained:
            trigger, priority = "no_retained_reference", 3
        elif observed_pruned:
            trigger, priority = "observed_reference_pruned", 2
        elif max_score is not None and max_score >= threshold:
            trigger, priority = "attribution_ambiguity", 1
        else:
            trigger, priority = "below_review_threshold", 0
        rows[sample] = {
            "sample_id": sample, "trigger": trigger, "priority": priority,
            "candidate_references": len(states), "retained_references": retained,
            "observed_pruned_references": observed_pruned, "max_observed_ambiguity": max_score,
        }

    ranked = sorted(rows.values(), key=lambda row: (
        -row["priority"], -(row["max_observed_ambiguity"] or 0), row["sample_id"],
    ))
    selected = {row["sample_id"] for row in ranked[:limit] if row["priority"]}
    for row in rows.values():
        row["decision"] = ("run_full" if row["sample_id"] in selected else
                           "review_budget_exhausted" if row["priority"] else "not_triggered")
    return [rows[sample] for sample in sorted(rows)]
