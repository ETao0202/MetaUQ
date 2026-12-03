"""Compare CoverM counts before and after reference pruning for one read sample."""

import csv
import math
from pathlib import Path


def read_counts(path):
    with path.open() as source:
        rows = csv.DictReader(source, delimiter="\t")
        columns = [c for c in rows.fieldnames or [] if c == "Read Count" or c.endswith(" Read Count")]
        if "Genome" not in (rows.fieldnames or []) or len(columns) != 1:
            raise ValueError(f"{path}: expected Genome and exactly one CoverM Read Count column")
        counts = {}
        for row in rows:
            accession = row["Genome"]
            value = float(row[columns[0]])
            if not accession or accession in counts or not math.isfinite(value) or value < 0:
                raise ValueError(f"{path}: invalid or repeated count for {accession!r}")
            counts[accession] = value
    return counts


def load_candidate_status(path):
    with path.open() as source:
        rows = csv.DictReader(source, delimiter="\t")
        states = {}
        for row in rows:
            accession, status = row["accession"], row["status"]
            if not accession or accession in states or status not in {"retained", "pruned"}:
                raise ValueError(f"{path}: invalid or repeated candidate {accession!r}")
            states[accession] = status
    if not states:
        raise ValueError(f"{path}: the original reference catalogue is empty")
    return states


def load_truth(path, sample_id, candidates):
    if path is None:
        return {}
    truth = {}
    with path.open() as source:
        for row in csv.DictReader(source, delimiter="\t"):
            if row["sample_id"] != sample_id:
                continue
            accession, status = row["accession"], row["status"]
            if accession not in candidates or accession in truth or status not in {"present", "absent"}:
                raise ValueError(f"{path}: invalid or repeated truth for {sample_id}/{accession}")
            truth[accession] = status
    return truth


def compare_references(sample_id, candidates, full_profile, pruned_profile, db_version, truth_path=None):
    states = load_candidate_status(candidates)
    retained = {acc for acc, status in states.items() if status == "retained"}
    full, pruned = read_counts(full_profile), read_counts(pruned_profile)
    for counts, membership, arm in [(full, set(states), "full"), (pruned, retained, "pruned")]:
        if set(counts) != membership:
            raise ValueError(f"{sample_id}: {arm} CoverM rows differ from mapped catalogue "
                             f"(missing={sorted(membership - set(counts))}, extra={sorted(set(counts) - membership)})")
    full_total, pruned_total = sum(full.values()), sum(pruned.values())
    truth = load_truth(truth_path, sample_id, states)
    complete_truth = set(truth) == set(states)
    evidence = "COMPARED"
    if not retained:
        evidence = "NO_RETAINED_REFERENCE"
    elif not full_total or not pruned_total:
        evidence = "NO_ASSIGNED_READS"
    diff = any(full[acc] != pruned.get(acc, 0) for acc in states)
    summary = {
        "sample_id": sample_id, "reference_version": db_version,
        "count_unit": "coverm_genome_read_count",
        "first_observed_difference": ("competitive_mapping" if diff else "none_at_mapping"),
        "evidence_state": evidence, "truth_state": "complete" if complete_truth else "partial" if truth else "unavailable",
        "candidate_references": len(states), "retained_references": len(retained),
        "truth_labeled_references": len(truth), "full_assigned_reads": full_total,
        "pruned_assigned_reads": pruned_total, "assigned_reads_delta": pruned_total - full_total,
        "full_absent_assignments": None, "pruned_absent_assignments": None,
        "absent_assignments_delta": None, "full_absent_share": None, "pruned_absent_share": None,
        "true_reference_count": None, "full_detected_true_references": None,
        "pruned_detected_true_references": None,
    }
    if complete_truth:
        present = {acc for acc in truth if truth[acc] == "present"}
        absent = set(states) - present
        full_absent = sum(full[acc] for acc in absent)
        pruned_absent = sum(pruned.get(acc, 0) for acc in absent)
        summary.update(full_absent_assignments=full_absent, pruned_absent_assignments=pruned_absent,
                       absent_assignments_delta=pruned_absent - full_absent,
                       full_absent_share=full_absent / full_total if full_total else None,
                       pruned_absent_share=pruned_absent / pruned_total if pruned_total else None,
                       true_reference_count=len(present),
                       full_detected_true_references=sum(full[acc] > 0 for acc in present),
                       pruned_detected_true_references=sum(pruned.get(acc, 0) > 0 for acc in present))
    details = [
        {"sample_id": sample_id, "accession": acc, "pruning_status": states[acc],
         "truth_status": truth.get(acc, "unknown"), "full_read_count": full[acc],
         "pruned_read_count": pruned.get(acc, 0), "read_count_delta": pruned.get(acc, 0) - full[acc]}
        for acc in sorted(states)
    ]
    return summary, details


def write_comparison(path: Path, rows):
    with path.open("w", newline="") as target:
        out = csv.DictWriter(target, fieldnames=list(rows[0]), delimiter="\t", lineterminator="\n")
        out.writeheader()
        out.writerows(rows)
