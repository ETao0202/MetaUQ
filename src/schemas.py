"""Unified TSV/JSON schema contracts shared across all 5 MetaUQ CLI modules."""
from __future__ import annotations

METAUQ_VERSION = "0.1.0"

PRUNE_DECOYS_COLS = [
    "accession",
    "status",
    "reason",
]

FORECAST_RECOVERY_COLS = [
    "assembly_accession",
    "eff_cov",
    "containment_frac",
    "p_binned",
    "cond_ko_recall",
    "expected_ko_recall",
    "risk_tier",
    "assembly_grade",
]

REPLICON_CONTIG_COLS = [
    "contig_id",
    "length_bp",
    "bin_id",
    "replicon_class",
    "plasmid_score",
    "is_binned",
    "metauq_action",
    "rescued_features",
]

REPLICON_SUMMARY_COLS = [
    "replicon_class",
    "total_contigs",
    "binned_contigs",
    "contig_retention",
    "total_bp",
    "binned_bp",
    "bp_retention",
    "unbinned_rescue_contigs",
    "rescued_feature_count",
]

PATHWAY_CALIBRATION_EXTRA_COLS = [
    "metauq_calibrated",
    "imputation_gate",
    "focus_flag",
]
