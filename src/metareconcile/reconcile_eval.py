#!/usr/bin/env python3
"""MetaReconcile Gate 0B: Scale-Explicit Read-MAG Reconciliation & Multi-Cause Attribution.

Enforces V3 mathematical rules:
  1. Strict column normalization for observation matrix Q (sum_e Q_{e,j} == 1).
  2. Discrete count validation: rejects non-integer effective sample sizes in
     Dirichlet-Multinomial / Multinomial count likelihoods.
  3. Explicit abundance scales ('seq_rel_abund', 'ge_rel_abund', 'coverage_depth').
  4. Multi-cause conflict attribution allowing simultaneous causes + 'Unresolved'.
"""

import math

VALID_ABUNDANCE_SCALES = frozenset({"seq_rel_abund", "ge_rel_abund", "coverage_depth"})

CONFLICT_CAUSES = (
    "Concordant",
    "Novel_Species_MAG_Only",
    "Ref_Gap_or_Divergent_Strain",
    "Assembly_Fragmentation",
    "Binning_Failure",
    "Incomplete_or_Chimeric_MAG",
    "Strain_Sharing",
    "Unresolved",
)


def validate_observation_matrix(Q, tol=1e-9):
    """Verify Q is strictly non-negative and column-stochastic (sum_e Q_{e,j} == 1)."""
    if not Q or not Q[0]:
        raise ValueError("Observation matrix Q must be non-empty.")
    n_rows = len(Q)
    n_cols = len(Q[0])
    if any(len(row) != n_cols for row in Q):
        raise ValueError("Observation matrix Q must be rectangular.")
    for j in range(n_cols):
        col_sum = 0.0
        for i in range(n_rows):
            val = float(Q[i][j])
            if not math.isfinite(val) or val < -tol or val > 1.0 + tol:
                raise ValueError(f"Invalid probability Q[{i}][{j}] = {val}")
            col_sum += val
        if abs(col_sum - 1.0) > tol:
            raise ValueError(f"Column {j} of Q is not normalized: sum = {col_sum}")
    return True


def validate_simplex_theta(theta, tol=1e-9):
    """Verify latent composition theta lies in the valid probability simplex."""
    if not theta:
        raise ValueError("theta must be non-empty.")
    probabilities = [float(x) for x in theta]
    if any(not math.isfinite(p) or p < -tol or p > 1.0 + tol for p in probabilities):
        raise ValueError("theta must contain finite probabilities in [0, 1].")
    s = sum(probabilities)
    if abs(s - 1.0) > tol:
        raise ValueError(f"theta does not sum to 1 (sum={s}).")
    return True


def dirichlet_multinomial_loglik(counts, probs, concentration):
    """Exact normalized Dirichlet-Multinomial log-likelihood on INTEGER counts only.

    Explicitly rejects non-integer effective sample sizes.
    """
    if not math.isfinite(concentration) or concentration <= 0.0:
        raise ValueError("concentration alpha must be finite and strictly positive.")
    if len(counts) != len(probs):
        raise ValueError("counts and probs must have identical length.")
    validate_simplex_theta(probs)
    int_counts = []
    for c in counts:
        if not isinstance(c, int) or isinstance(c, bool) or c < 0:
            raise TypeError(
                f"Dirichlet-Multinomial requires non-negative integer counts; got {c!r} ({type(c).__name__})."
            )
        int_counts.append(c)

    n = sum(int_counts)
    alpha_vec = [concentration * float(p) for p in probs]
    alpha_0 = sum(alpha_vec)
    ll = (
        math.lgamma(n + 1)
        + math.lgamma(alpha_0)
        - math.lgamma(n + alpha_0)
    )
    for c, a in zip(int_counts, alpha_vec):
        if a <= 0.0 and c > 0:
            return float("-inf")
        if a > 0.0:
            ll += math.lgamma(c + a) - math.lgamma(c + 1) - math.lgamma(a)
    return ll


def attribute_read_mag_conflict(
    read_abund,
    mag_abund,
    in_reference,
    mag_recovered,
    mag_completeness=0.0,
    gunc_css=0.0,
    unbinned_contig_frac=0.0,
    assembly_n50=0,
    close_strain_present=False,
    abundance_scale="ge_rel_abund",
    rel_diff_thresh=0.25,
):
    """Multi-label conflict attribution allowing simultaneous causes and explicit Unresolved."""
    if abundance_scale not in VALID_ABUNDANCE_SCALES:
        raise ValueError(f"Unsupported abundance_scale '{abundance_scale}'")

    causes = []
    denom = max(read_abund, mag_abund, 1e-9)
    rel_diff = abs(read_abund - mag_abund) / denom

    if read_abund > 0 and mag_abund > 0 and rel_diff <= rel_diff_thresh and gunc_css < 0.45:
        return ["Concordant"]

    if not in_reference and mag_recovered:
        causes.append("Novel_Species_MAG_Only")
    if in_reference and mag_abund > read_abund * (1.0 + rel_diff_thresh):
        causes.append("Ref_Gap_or_Divergent_Strain")
    if read_abund > 0 and not mag_recovered:
        if assembly_n50 < 2000:
            causes.append("Assembly_Fragmentation")
        if unbinned_contig_frac >= 0.25:
            causes.append("Binning_Failure")
    if mag_recovered and (mag_completeness < 90.0 or gunc_css >= 0.45):
        causes.append("Incomplete_or_Chimeric_MAG")
    if close_strain_present:
        causes.append("Strain_Sharing")

    if not causes:
        causes.append("Unresolved")
    return causes


def l1_distance(p_true, p_est):
    """L1 distance on aligned abundance dictionaries."""
    keys = set(p_true.keys()) | set(p_est.keys())
    return sum(abs(float(p_true.get(k, 0.0)) - float(p_est.get(k, 0.0))) for k in keys)
