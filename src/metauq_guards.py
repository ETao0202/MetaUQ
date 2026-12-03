"""Stage 3 Scientific Integrity Guardrails for MetaUQ Cohort Audits.

Prevents silent methodological errors from entering cohort-level downstream analyses:
  1. 4-State Evidence Status: distinguishes `not_detected`, `reference_absent`,
     `insufficient_evidence`, and `compute_failed` (never collapses missingness to 0).
  2. Subject/Patient Split Leakage Check: blocks any subject_id appearing in both
     discovery/training and validation splits.
  3. Abundance Denominator Consistency Check: blocks mixing relative abundance scales
     (e.g. taxonomic vs sequence abundance or 0-1 vs 0-100) in the same cohort.
  4. Reference Catalog Version Consistency Check: blocks mixing mismatched DB versions.
"""
from __future__ import annotations

from dataclasses import dataclass


@dataclass(frozen=True)
class GuardViolation:
    check: str
    severity: str  # "ERROR" | "WARNING"
    message: str


def classify_evidence_state(
    compute_ok: bool,
    in_reference: bool,
    effective_depth: float,
    detected: bool,
    min_depth_evidence: float = 0.25,
) -> str:
    """Explicit 4-state evidence taxonomy (plus `detected`)."""
    if not compute_ok:
        return "compute_failed"
    if not in_reference:
        return "reference_absent"
    if detected:
        return "detected"
    if effective_depth < min_depth_evidence:
        return "insufficient_evidence"
    return "not_detected"


def validate_cohort_metadata(rows: list[dict[str, str]]) -> list[GuardViolation]:
    """Audit cohort manifest rows for leakage, denominator mixing, and DB version drift.

    Expected optional columns in `rows`:
      - sample_id
      - subject_id
      - split (e.g. 'train' / 'val' / 'discovery' / 'validation')
      - abundance_denominator (e.g. 'taxonomic_pct', 'sequence_pct', 'rel_frac')
      - reference_version (e.g. 'gtdb_r220')
    """
    violations: list[GuardViolation] = []

    seen_samples: set[str] = set()
    subject_splits: dict[str, set[str]] = {}
    denominators: set[str] = set()
    ref_versions: set[str] = set()

    for r in rows:
        sid = (r.get("sample_id") or "").strip()
        if sid in seen_samples:
            violations.append(
                GuardViolation("duplicate_sample_id", "ERROR", f"Duplicate sample_id detected: {sid}")
            )
        if sid:
            seen_samples.add(sid)

        subj = (r.get("subject_id") or "").strip()
        split = (r.get("split") or "").strip().lower()
        if subj and split:
            subject_splits.setdefault(subj, set()).add(split)

        denom = (r.get("abundance_denominator") or "").strip()
        if denom:
            denominators.add(denom)

        refv = (r.get("reference_version") or "").strip()
        if refv:
            ref_versions.add(refv)

    leaked = sorted(s for s, sp in subject_splits.items() if len(sp) > 1)
    if leaked:
        violations.append(
            GuardViolation(
                "subject_split_leakage",
                "ERROR",
                f"Subjects appear across multiple train/validation splits: {', '.join(leaked)}",
            )
        )

    if len(denominators) > 1:
        violations.append(
            GuardViolation(
                "mixed_abundance_denominator",
                "ERROR",
                f"Cohort mixes incompatible abundance denominators: {', '.join(sorted(denominators))}",
            )
        )

    if len(ref_versions) > 1:
        violations.append(
            GuardViolation(
                "mixed_reference_version",
                "ERROR",
                f"Cohort mixes multiple reference database versions: {', '.join(sorted(ref_versions))}",
            )
        )

    return violations
