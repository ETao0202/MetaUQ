"""Pre-assembly 6-feature Sylph KO recoverability forecaster (pure Python stdlib).

Implements a 2-stage hurdle logistic model using observable
pre-assembly Sylph physics signals:
  - log_read_depth      = log(1 + Eff_cov)
  - inv_depth           = 1 / (1 + Eff_cov)
  - adjusted_ani        = Adjusted_ANI / 100
  - containment_frac    = containment_num / containment_den
  - log_reas_frac       = log(1 + 100 * kmers_reassigned / (containment_num + kmers_reassigned))
  - log_n_detected      = log(1 + n_genomes_detected_in_sample)
"""
from __future__ import annotations

import csv
import json
import math
from pathlib import Path

from src.metareconcile.sylph_decoy_pruner import genome_accession

FEATURE_COLS = [
    "log_read_depth",
    "inv_depth",
    "adjusted_ani",
    "containment_frac",
    "log_reas_frac",
    "log_n_detected",
]


def _sigmoid(z: float) -> float:
    if z >= 0.0:
        return 1.0 / (1.0 + math.exp(-z))
    ez = math.exp(z)
    return ez / (1.0 + ez)


def _solve_linear(A: list[list[float]], b: list[float]) -> list[float]:
    n = len(b)
    M = [row[:] + [b[i]] for i, row in enumerate(A)]
    for i in range(n):
        piv = max(range(i, n), key=lambda r: abs(M[r][i]))
        M[i], M[piv] = M[piv], M[i]
        d = M[i][i] if abs(M[i][i]) > 1e-12 else 1e-12
        for j in range(i, n + 1):
            M[i][j] /= d
        for r in range(n):
            if r != i:
                f = M[r][i]
                for j in range(i, n + 1):
                    M[r][j] -= f * M[i][j]
    return [M[i][n] for i in range(n)]


def extract_sylph_6features(path: Path) -> list[dict[str, object]]:
    rows: list[dict[str, object]] = []
    with path.open() as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            acc = genome_accession(r["Genome_file"])
            cov = float(r["Eff_cov"])
            ani = float(r["Adjusted_ANI"]) / 100.0
            c_num_s, c_den_s = r["Containment_ind"].split("/")
            c_num = float(c_num_s)
            c_den = max(float(c_den_s), 1.0)
            c_raw = c_num / c_den
            # Physics-grounded ANI^31 containment normalization for wild strains vs species reps
            c_frac = min(1.0, c_raw / max(ani ** 31, 0.10))
            km_reas = float(r["kmers_reassigned"])
            reas_frac = km_reas / max(c_num + km_reas, 1.0)
            rows.append(
                {
                    "assembly_accession": acc,
                    "eff_cov": cov,
                    "log_read_depth": math.log1p(cov),
                    "inv_depth": 1.0 / (1.0 + cov),
                    "adjusted_ani": ani,
                    "containment_frac": c_frac,
                    "log_reas_frac": math.log1p(100.0 * reas_frac),
                }
            )
    log_n_det = math.log1p(len(rows))
    for r in rows:
        r["log_n_detected"] = log_n_det
    return rows


def fit_logit_weights(
    train: list[dict[str, object]],
    cols: list[str],
    y_key: str,
    lam: float = 1.0,
) -> dict[str, object]:
    n, d = len(train), len(cols)
    means = [sum(float(r[c]) for r in train) / n for c in cols]
    stds = [
        math.sqrt(sum((float(r[c]) - means[j]) ** 2 for r in train) / max(n, 1)) or 1.0
        for j, c in enumerate(cols)
    ]
    X = [[1.0] + [(float(r[c]) - means[j]) / stds[j] for j, c in enumerate(cols)] for r in train]
    y = [float(r[y_key]) for r in train]
    w = [0.0] * (d + 1)
    for _ in range(30):
        grad = [0.0] * (d + 1)
        H = [[0.0] * (d + 1) for _ in range(d + 1)]
        for xi, yi in zip(X, y):
            p = _sigmoid(sum(wj * xij for wj, xij in zip(w, xi)))
            err = p - yi
            wt = max(p * (1.0 - p), 1e-6)
            for j in range(d + 1):
                grad[j] += err * xi[j]
                for k in range(d + 1):
                    H[j][k] += wt * xi[j] * xi[k]
        for j in range(1, d + 1):
            grad[j] += lam * w[j]
            H[j][j] += lam
        H[0][0] += 1e-6
        step = _solve_linear(H, grad)
        w = [wj - sj for wj, sj in zip(w, step)]
        if max(abs(s) for s in step) < 1e-7:
            break
    return {"cols": cols, "means": means, "stds": stds, "weights": w}


def _predict_single(model: dict[str, object], row: dict[str, object]) -> float:
    cols = model["cols"]
    means = model["means"]
    stds = model["stds"]
    w = model["weights"]
    zsum = float(w[0])
    for j, c in enumerate(cols):
        z = (float(row[c]) - float(means[j])) / float(stds[j])
        # OOD safety clamping prevents wild-strain / high-richness extrapolation collapse
        z = max(-2.5, min(2.5, z))
        # Monotonic depth guard: never penalize deep sequencing via collinear log_read_depth
        if c == "log_read_depth" and float(w[j + 1]) < 0.0 and z > 0.0:
            z = 0.0
        zsum += float(w[j + 1]) * z
    return _sigmoid(zsum)


def predict_hurdle_recovery(
    features: list[dict[str, object]],
    model_bundle: dict[str, object],
) -> list[dict[str, object]]:
    out: list[dict[str, object]] = []
    for r in features:
        p_pos = _predict_single(model_bundle["stage1_binned"], r)
        p_cond = _predict_single(model_bundle["stage2_cond_ko"], r)
        exp_ko = p_pos * p_cond
        # Legacy sensitivity band. Its width depends only on expected recovery.
        # Coverage has not been calibrated against held-out observed KO recovery.
        var_hurdle = exp_ko * (1.0 - exp_ko) / 12.0
        se = math.sqrt(max(var_hurdle, 1e-4))
        ci_low = max(0.0, exp_ko - 1.96 * se)
        ci_high = min(1.0, exp_ko + 1.96 * se)
        obs_unc = ci_high - ci_low
        if exp_ko >= 0.70:
            tier = "high_confidence"
            grade = "A"
        elif exp_ko >= 0.50:
            tier = "moderate_risk"
            grade = "B"
        elif exp_ko >= 0.30:
            tier = "moderate_risk"
            grade = "C"
        else:
            tier = "assembly_blindspot"
            grade = "Skip-MAG"
        out.append(
            {
                "assembly_accession": r["assembly_accession"],
                "eff_cov": f"{float(r['eff_cov']):.4f}",
                "containment_frac": f"{float(r['containment_frac']):.4f}",
                "p_binned": f"{p_pos:.6f}",
                "cond_ko_recall": f"{p_cond:.6f}",
                "expected_ko_recall": f"{exp_ko:.6f}",
                "ko_recall_ci_low": f"{ci_low:.6f}",
                "ko_recall_ci_high": f"{ci_high:.6f}",
                "observability_uncertainty": f"{obs_unc:.6f}",
                "risk_tier": tier,
                "assembly_grade": grade,
                "forecast_band_kind": "uncalibrated_sensitivity_band",
            }
        )
    return out


def default_model_path() -> Path:
    return Path(__file__).resolve().parent / "models" / "phase0_sylph_6feat_hurdle.json"


def load_model_bundle(path: Path | None = None) -> dict[str, object]:
    p = path if path is not None else default_model_path()
    return json.loads(p.read_text())
