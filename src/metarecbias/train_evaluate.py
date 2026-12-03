#!/usr/bin/env python3
"""MetaRecBias Gate 0A Prototype: Feature-Tier Isolation, Anti-Leakage Splits & Metrics.

Enforces V3 mathematical rules:
  1. Strict separation of Oracle, Reference-Assisted, and Reference-Free feature tiers.
     Unobserved features of a missing gene (true gene GC, coordinates, exact length,
     true intragenome repeat fraction) are strictly prohibited in deployable models.
  2. No forced CheckM2 -> 100% => P(recovery) -> 1 asymptote.
  3. Separate evaluation by replicon type (chromosome vs plasmid vs prophage vs GI).
  4. Zero-leakage Leave-One-Genome-Out, Leave-One-Species-Out, Leave-One-Clade-Out,
     and Leave-One-Community-Out splits.
  5. Paired stratified bootstrap for AUPRC (never DeLong for PR AUC).
"""

import math
import random
from itertools import groupby

# Strictly partitioned feature registries
ORACLE_ONLY_FEATURES = frozenset({
    "true_gene_gc_content",
    "true_gene_length_bp",
    "true_gene_start_bp",
    "true_gene_end_bp",
    "true_intragenome_repeat_fraction",
    "true_strain_sharing_score",
    "true_replicon_type",
    "true_realized_gene_coverage",
})

REFERENCE_FREE_FEATURES = frozenset({
    "mag_recovered",
    "mag_completeness_checkm2",
    "mag_contamination_checkm2",
    "mag_gunc_css",
    "mag_n50_log10",
    "mag_contig_count_log10",
    "mag_mapped_depth_log10",
    "mag_gc_percent",
    "sample_unbinned_read_fraction",
    "sample_effective_depth_log10",
    "taxon_phylum_code",
})

REFERENCE_ASSISTED_PRIOR_FEATURES = frozenset({
    "prior_gene_family_replicon_class",
    "prior_gene_family_median_length_bp",
    "prior_gene_family_copy_propensity",
    "prior_gene_family_pangenome_prevalence",
    "prior_lineage_gc_percent",
})


def validate_feature_tier(feature_names, tier):
    """Permit only registered prediction-time features in deployable tiers."""
    fset = set(feature_names)
    if tier == "oracle":
        return True
    allowed_features = {
        "reference_free": REFERENCE_FREE_FEATURES,
        "reference_assisted": REFERENCE_FREE_FEATURES | REFERENCE_ASSISTED_PRIOR_FEATURES,
    }
    if tier not in allowed_features:
        raise ValueError(f"Unknown model tier: {tier}")
    unsupported = fset - allowed_features[tier]
    if unsupported:
        raise ValueError(f"Unsupported features for {tier}: {sorted(unsupported)}")
    return True


def make_group_cv_splits(records, group_key):
    """Generate strict zero-leakage Leave-One-Group-Out splits.

    group_key must be one of:
      'reference_genome_id' (Leave-One-Genome-Out)
      'species'             (Leave-One-Species-Out)
      'clade'               (Leave-One-Clade-Out)
      'community_id'        (Leave-One-Community-Out)
      'gene_family'         (Leave-One-Gene-Family-Out)
    """
    valid_keys = {
        "reference_genome_id",
        "species",
        "clade",
        "community_id",
        "gene_family",
    }
    if group_key not in valid_keys:
        raise ValueError(f"Invalid group_key '{group_key}'; expected one of {sorted(valid_keys)}")
    groups = sorted({r[group_key] for r in records})
    splits = []
    for g in groups:
        train_idx = [i for i, r in enumerate(records) if r[group_key] != g]
        test_idx = [i for i, r in enumerate(records) if r[group_key] == g]
        if train_idx and test_idx:
            splits.append((g, train_idx, test_idx))
    return splits


def brier_score(y_true, y_prob):
    n = len(y_true)
    if n == 0:
        return float("nan")
    return sum((float(y) - float(p)) ** 2 for y, p in zip(y_true, y_prob)) / n


def log_loss(y_true, y_prob, eps=1e-12):
    n = len(y_true)
    if n == 0:
        return float("nan")
    total = 0.0
    for y, p in zip(y_true, y_prob):
        pc = min(max(float(p), eps), 1.0 - eps)
        total += -(float(y) * math.log(pc) + (1.0 - float(y)) * math.log(1.0 - pc))
    return total / n


def auprc_score(y_true, y_prob):
    """Exact step-function Average Precision (AUPRC)."""
    if len(y_true) != len(y_prob):
        raise ValueError("Labels and probabilities must have identical lengths.")
    pairs = sorted(zip(y_prob, y_true), key=lambda x: x[0], reverse=True)
    n_pos = sum(1 for _, y in pairs if y == 1)
    if n_pos == 0:
        return float("nan")
    tp = 0
    seen = 0
    ap = 0.0
    for _, tied in groupby(pairs, key=lambda pair: pair[0]):
        labels = [label for _, label in tied]
        newly_recalled = sum(label == 1 for label in labels)
        tp += newly_recalled
        seen += len(labels)
        ap += (newly_recalled / n_pos) * (tp / seen)
    return ap


def paired_bootstrap_auprc_diff(y_true, prob_a, prob_b, n_boot=1000, seed=42):
    """Stratified paired bootstrap test for delta AUPRC (A - B). Never use DeLong for PR AUC."""
    rng = random.Random(seed)
    pos_idx = [i for i, y in enumerate(y_true) if y == 1]
    neg_idx = [i for i, y in enumerate(y_true) if y == 0]
    if not pos_idx or not neg_idx:
        return {"delta": float("nan"), "ci_low": float("nan"), "ci_high": float("nan"), "p_two_sided": float("nan")}
    obs_delta = auprc_score(y_true, prob_a) - auprc_score(y_true, prob_b)
    deltas = []
    for _ in range(n_boot):
        b_idx = [rng.choice(pos_idx) for _ in range(len(pos_idx))] + [rng.choice(neg_idx) for _ in range(len(neg_idx))]
        yt = [y_true[i] for i in b_idx]
        pa = [prob_a[i] for i in b_idx]
        pb = [prob_b[i] for i in b_idx]
        deltas.append(auprc_score(yt, pa) - auprc_score(yt, pb))
    deltas.sort()
    ci_low = deltas[int(0.025 * n_boot)]
    ci_high = deltas[int(0.975 * n_boot)]
    p_le = sum(1 for d in deltas if d <= 0.0) / n_boot
    p_ge = sum(1 for d in deltas if d >= 0.0) / n_boot
    p_two = min(1.0, 2.0 * min(p_le, p_ge))
    return {"delta": obs_delta, "ci_low": ci_low, "ci_high": ci_high, "p_two_sided": p_two}


def metapoap_pathway_fn_prob(completeness_frac, n_genes_in_pathway):
    """MetaPOAP baseline false-negative probability under uniform independent gene loss."""
    c = min(max(float(completeness_frac), 0.0), 1.0)
    return 1.0 - (c ** int(n_genes_in_pathway))
