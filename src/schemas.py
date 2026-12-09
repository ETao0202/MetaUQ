"""Unified TSV/JSON schema contracts shared across all MetaUQ v1.1.1 Distortion Cascade modules.

4-Layer Metagenomic Distortion Cascade (True End-to-End Uncertainty Quantification):
  - Layer 1 (Observability): forecast-recovery  -> expected_ko_recall + heuristic sensitivity band + observability_uncertainty
  - Layer 2 (Attribution):   prune-decoys       -> status + read_theft_risk + attribution_uncertainty
  - Layer 3 (Retention):     calibrate-replicon -> bp_retention + Wilson 95% loss bounds + rescue_confidence
  - Layer 4 (Inference):     calibrate-pathways -> metauq_calibrated + fp_risk_bound + imputation_gate
"""
from __future__ import annotations

METAUQ_VERSION = "1.1.1"

PRUNE_DECOYS_COLS = [
    "accession",
    "status",
    "reason",
    "read_theft_risk",
    "attribution_uncertainty",
]

FORECAST_RECOVERY_COLS = [
    "assembly_accession",
    "eff_cov",
    "containment_frac",
    "p_binned",
    "cond_ko_recall",
    "expected_ko_recall",
    "ko_recall_ci_low",
    "ko_recall_ci_high",
    "observability_uncertainty",
    "risk_tier",
    "assembly_grade",
    "forecast_band_kind",
]

REPLICON_CONTIG_COLS = [
    "contig_id",
    "length_bp",
    "bin_id",
    "replicon_class",
    "plasmid_score",
    "is_binned",
    "metauq_action",
    "rescue_confidence",
    "rescued_features",
]

REPLICON_SUMMARY_COLS = [
    "replicon_class",
    "total_contigs",
    "binned_contigs",
    "contig_retention",
    "retention_ci_low",
    "retention_ci_high",
    "loss_bound_low",
    "loss_bound_high",
    "total_bp",
    "binned_bp",
    "bp_retention",
    "unbinned_rescue_contigs",
    "rescued_feature_count",
]

PATHWAY_CALIBRATION_EXTRA_COLS = [
    "metauq_calibrated",
    "fp_risk_bound",
    "imputation_gate",
    "focus_flag",
]
