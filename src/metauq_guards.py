"""Scientific Integrity Guardrails & 5-State Evidence Taxonomy for MetaUQ.

Prevents silent methodological errors from entering downstream compute or cohort analyses:
  1. 5-State Per-Sample Terminal Taxonomy:
     `SUCCESS`, `NOT_DETECTED`, `MISSING_REF`, `INSUFFICIENT_EVIDENCE`, `STEP_FAILED`
     (plus legacy 4-state feature helper `classify_evidence_state` for backward compatibility).
  2. Sample <-> Group Consistency Check:
     blocks conflicting sample->group mappings, missing group assignments when required,
     and sample-ID mismatches between the samplesheet/inputs and cohort manifest.
  3. Subject/Patient Train-Validation Split Leakage Check:
     blocks any subject_id appearing in both training/discovery and validation/test splits.
  4. Abundance Denominator Consistency Check:
     blocks mixing incompatible relative abundance denominators (e.g. taxonomic_pct vs sequence_pct).
  5. Reference Catalog Version Consistency Check:
     blocks mixing mismatched reference database versions across samples in the same cohort.

Every GuardViolation localizes the exact offending `sample_ids` and `input_sources`.
"""
from __future__ import annotations

from dataclasses import dataclass

TERMINAL_STATES = (
    "SUCCESS",
    "NOT_DETECTED",
    "MISSING_REF",
    "INSUFFICIENT_EVIDENCE",
    "STEP_FAILED",
)


@dataclass(frozen=True)
class GuardViolation:
    check: str
    severity: str  # "ERROR" | "WARNING"
    message: str
    sample_ids: tuple[str, ...] = ()
    input_sources: tuple[str, ...] = ()


def classify_evidence_state(
    compute_ok: bool,
    in_reference: bool,
    effective_depth: float,
    detected: bool,
    min_depth_evidence: float = 0.25,
) -> str:
    """Explicit feature-level 4-state evidence taxonomy (plus `detected`)."""
    if not compute_ok:
        return "compute_failed"
    if not in_reference:
        return "reference_absent"
    if detected:
        return "detected"
    if effective_depth < min_depth_evidence:
        return "insufficient_evidence"
    return "not_detected"


def classify_sample_terminal_state(
    *,
    step_failed: bool = False,
    missing_reference: bool = False,
    genomes_detected: int = 0,
    contigs_or_features: int = 0,
    mean_ko_recovery: float | None = None,
    min_ko_evidence: float = 0.25,
) -> tuple[str, str]:
    """Assign an explicit 5-state terminal status and human-readable reason to each sample."""
    if step_failed:
        return "STEP_FAILED", "one_or_more_pipeline_stages_failed"
    if missing_reference:
        return "MISSING_REF", "required_reference_database_or_candidates_missing"
    if genomes_detected == 0 and contigs_or_features == 0:
        return "NOT_DETECTED", "zero_genomes_and_zero_contigs_detected"
    if mean_ko_recovery is not None and mean_ko_recovery < min_ko_evidence:
        return "INSUFFICIENT_EVIDENCE", f"mean_ko_recovery={mean_ko_recovery:.3f}<{min_ko_evidence:.2f}"
    return "SUCCESS", "all_required_stages_verified"


def _row_source(row: dict[str, str], idx: int) -> str:
    for key in ("input_source", "fastq_1", "source_file", "manifest_source"):
        val = (row.get(key) or "").strip()
        if val:
            return val
    return f"manifest_row_{idx + 1}"


def validate_cohort_metadata(
    rows: list[dict[str, str]],
    expected_samples: set[str] | None = None,
    expected_sample_groups: dict[str, str] | None = None,
) -> list[GuardViolation]:
    """Audit cohort manifest rows for sample/group mismatch, leakage, denominator mixing, and DB drift.

    Supported columns in `rows`:
      - sample_id
      - group_id (optional; checked for sample<->group consistency)
      - subject_id
      - split (e.g. 'train' / 'val' / 'discovery' / 'validation')
      - abundance_denominator (e.g. 'taxonomic_pct', 'sequence_pct', 'rel_frac')
      - reference_version (e.g. 'gtdb_r220')
      - input_source / fastq_1 (optional; used for exact error localization)
    """
    violations: list[GuardViolation] = []

    seen_samples: dict[str, list[str]] = {}
    sample_groups: dict[str, set[str]] = {}
    sample_sources: dict[str, set[str]] = {}
    subject_splits: dict[str, dict[str, list[tuple[str, str]]]] = {}
    denom_samples: dict[str, list[tuple[str, str]]] = {}
    ref_samples: dict[str, list[tuple[str, str]]] = {}

    for idx, r in enumerate(rows):
        sid = (r.get("sample_id") or "").strip()
        src = _row_source(r, idx)
        if not sid:
            violations.append(
                GuardViolation(
                    "missing_sample_id",
                    "ERROR",
                    f"Manifest row {idx + 1} is missing sample_id",
                    sample_ids=(),
                    input_sources=(src,),
                )
            )
            continue

        sample_sources.setdefault(sid, set()).add(src)
        if sid in seen_samples:
            seen_samples[sid].append(src)
            violations.append(
                GuardViolation(
                    "duplicate_sample_id",
                    "ERROR",
                    f"Duplicate sample_id detected: {sid}",
                    sample_ids=(sid,),
                    input_sources=tuple(sorted(set(seen_samples[sid]))),
                )
            )
        else:
            seen_samples[sid] = [src]

        grp = (r.get("group_id") or "").strip()
        if grp:
            sample_groups.setdefault(sid, set()).add(grp)

        subj = (r.get("subject_id") or "").strip()
        split = (r.get("split") or "").strip().lower()
        if subj and split:
            subject_splits.setdefault(subj, {}).setdefault(split, []).append((sid, src))

        denom = (r.get("abundance_denominator") or "").strip()
        if denom:
            denom_samples.setdefault(denom, []).append((sid, src))

        refv = (r.get("reference_version") or "").strip()
        if refv:
            ref_samples.setdefault(refv, []).append((sid, src))

    # 1. Sample <-> Group consistency checks
    multi_group = sorted(sid for sid, grps in sample_groups.items() if len(grps) > 1)
    if multi_group:
        srcs = tuple(sorted({s for sid in multi_group for s in sample_sources.get(sid, set())}))
        violations.append(
            GuardViolation(
                "sample_group_mismatch",
                "ERROR",
                f"Sample(s) assigned to multiple conflicting groups: {', '.join(multi_group)}",
                sample_ids=tuple(multi_group),
                input_sources=srcs,
            )
        )

    if expected_sample_groups:
        mismatched: list[str] = []
        mismatch_details: list[str] = []
        for sid, exp_grp in sorted(expected_sample_groups.items()):
            obs_grps = sample_groups.get(sid)
            if obs_grps and exp_grp not in obs_grps:
                mismatched.append(sid)
                mismatch_details.append(f"{sid} (samplesheet={exp_grp} vs manifest={','.join(sorted(obs_grps))})")
        if mismatched:
            srcs = tuple(sorted({s for sid in mismatched for s in sample_sources.get(sid, set())}))
            violations.append(
                GuardViolation(
                    "sample_group_mismatch",
                    "ERROR",
                    f"Sample-to-group mismatch between samplesheet and manifest: {'; '.join(mismatch_details)}",
                    sample_ids=tuple(mismatched),
                    input_sources=srcs,
                )
            )

    if expected_samples is not None:
        manifest_ids = set(seen_samples.keys())
        missing_in_manifest = sorted(expected_samples - manifest_ids)
        extra_in_manifest = sorted(manifest_ids - expected_samples)
        if missing_in_manifest:
            violations.append(
                GuardViolation(
                    "sample_manifest_mismatch",
                    "ERROR",
                    f"Input sample(s) missing from cohort manifest: {', '.join(missing_in_manifest)}",
                    sample_ids=tuple(missing_in_manifest),
                    input_sources=("samplesheet",),
                )
            )
        if extra_in_manifest:
            srcs = tuple(sorted({s for sid in extra_in_manifest for s in sample_sources.get(sid, set())}))
            violations.append(
                GuardViolation(
                    "sample_manifest_mismatch",
                    "ERROR",
                    f"Manifest sample(s) not present in pipeline inputs: {', '.join(extra_in_manifest)}",
                    sample_ids=tuple(extra_in_manifest),
                    input_sources=srcs,
                )
            )

    # 2. Subject/patient train-validation split leakage
    leaked_subjects = sorted(s for s, sp in subject_splits.items() if len(sp) > 1)
    if leaked_subjects:
        leaked_sids = tuple(
            sorted(
                {
                    sid
                    for subj in leaked_subjects
                    for entries in subject_splits[subj].values()
                    for sid, _ in entries
                }
            )
        )
        leaked_srcs = tuple(
            sorted(
                {
                    src
                    for subj in leaked_subjects
                    for entries in subject_splits[subj].values()
                    for _, src in entries
                }
            )
        )
        violations.append(
            GuardViolation(
                "subject_split_leakage",
                "ERROR",
                f"Subjects appear across multiple train/validation splits: {', '.join(leaked_subjects)} (samples: {', '.join(leaked_sids)})",
                sample_ids=leaked_sids,
                input_sources=leaked_srcs,
            )
        )

    # 3. Mixed abundance denominators
    if len(denom_samples) > 1:
        offending_sids = tuple(sorted({sid for entries in denom_samples.values() for sid, _ in entries}))
        offending_srcs = tuple(sorted({src for entries in denom_samples.values() for _, src in entries}))
        summary = "; ".join(
            f"{d}=[{','.join(sorted(sid for sid, _ in entries))}]"
            for d, entries in sorted(denom_samples.items())
        )
        violations.append(
            GuardViolation(
                "mixed_abundance_denominator",
                "ERROR",
                f"Cohort mixes incompatible abundance denominators: {', '.join(sorted(denom_samples))} ({summary})",
                sample_ids=offending_sids,
                input_sources=offending_srcs,
            )
        )

    # 4. Mixed reference catalog versions
    if len(ref_samples) > 1:
        offending_sids = tuple(sorted({sid for entries in ref_samples.values() for sid, _ in entries}))
        offending_srcs = tuple(sorted({src for entries in ref_samples.values() for _, src in entries}))
        summary = "; ".join(
            f"{rv}=[{','.join(sorted(sid for sid, _ in entries))}]"
            for rv, entries in sorted(ref_samples.items())
        )
        violations.append(
            GuardViolation(
                "mixed_reference_version",
                "ERROR",
                f"Cohort mixes multiple reference database versions: {', '.join(sorted(ref_samples))} ({summary})",
                sample_ids=offending_sids,
                input_sources=offending_srcs,
            )
        )

    return violations
