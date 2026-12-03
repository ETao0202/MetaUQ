#!/usr/bin/env python3
"""Zero-leakage ablation of observable pre-assembly Sylph features for MetaRecBias.

Evaluates:
  1. Phase 0 Leave-One-Community-and-Species-Out CV (n=296 detected pairs).
  2. External Mori et al. 2023 real shotgun reads (DRR466876, DRR466894),
     strictly withholding overlapping species and assembly accessions.

Pure Python standard library implementation (deterministic L2-regularized IRLS).
"""
from __future__ import annotations

import csv
import math
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
OUT_TSV = ROOT / "results" / "phase0_read_ko_forecast" / "feature_ablation.tsv"


def load_sylph_features(path: Path) -> dict[str, dict[str, float]]:
    rows = []
    with path.open() as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            acc = Path(r["Genome_file"]).stem
            cov = float(r["Eff_cov"])
            seq_ab = float(r["Sequence_abundance"])
            ani = float(r["Adjusted_ANI"]) / 100.0
            c_num_s, c_den_s = r["Containment_ind"].split("/")
            c_num = float(c_num_s)
            c_den = max(float(c_den_s), 1.0)
            c_frac = c_num / c_den
            km_reas = float(r["kmers_reassigned"])
            reas_frac = km_reas / max(c_num + km_reas, 1.0)
            rows.append(
                {
                    "assembly_accession": acc,
                    "read_depth": cov,
                    "log_cov": math.log(max(cov, 1e-3)),
                    "log_read_depth": math.log1p(cov),
                    "inv_depth": 1.0 / (1.0 + cov),
                    "log_sequence_abundance": math.log1p(seq_ab),
                    "adjusted_ani": ani,
                    "containment_frac": c_frac,
                    "log_reas_frac": math.log1p(100.0 * reas_frac),
                }
            )
    n_det = len(rows)
    log_covs = [r["log_cov"] for r in rows]
    mean_lc = sum(log_covs) / max(n_det, 1)
    std_lc = math.sqrt(sum((x - mean_lc) ** 2 for x in log_covs) / max(n_det, 1))
    for i, r in enumerate(rows):
        lc = r["log_cov"]
        n_near_25 = sum(
            1 for j, o in enumerate(rows) if j != i and abs(o["log_cov"] - lc) <= 0.25
        )
        kde_cov = sum(
            math.exp(-0.5 * ((o["log_cov"] - lc) / 0.25) ** 2)
            for j, o in enumerate(rows)
            if j != i
        )
        r["log_n_near_25"] = math.log1p(n_near_25)
        r["log_kde_cov"] = math.log1p(kde_cov)
        r["sample_log_cov_std"] = std_lc
        r["log_n_detected"] = math.log1p(n_det)
    return {r["assembly_accession"]: r for r in rows}


def sigmoid(z: float) -> float:
    if z >= 0.0:
        return 1.0 / (1.0 + math.exp(-z))
    ez = math.exp(z)
    return ez / (1.0 + ez)


def solve_linear(A: list[list[float]], b: list[float]) -> list[float]:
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


def fit_predict_logit(
    train: list[dict], test: list[dict], cols: list[str], y_key: str, lam: float = 1.0
) -> list[float]:
    n, d = len(train), len(cols)
    means = [sum(r[c] for r in train) / n for c in cols]
    stds = [
        math.sqrt(sum((r[c] - means[j]) ** 2 for r in train) / max(n, 1)) or 1.0
        for j, c in enumerate(cols)
    ]
    X = [[1.0] + [(r[c] - means[j]) / stds[j] for j, c in enumerate(cols)] for r in train]
    y = [r[y_key] for r in train]
    w = [0.0] * (d + 1)
    for _ in range(30):
        grad = [0.0] * (d + 1)
        H = [[0.0] * (d + 1) for _ in range(d + 1)]
        for xi, yi in zip(X, y):
            p = sigmoid(sum(wj * xij for wj, xij in zip(w, xi)))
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
        step = solve_linear(H, grad)
        w = [wj - sj for wj, sj in zip(w, step)]
        if max(abs(s) for s in step) < 1e-7:
            break
    preds = []
    for r in test:
        x = [1.0] + [(r[c] - means[j]) / stds[j] for j, c in enumerate(cols)]
        preds.append(sigmoid(sum(wj * xj for wj, xj in zip(w, x))))
    return preds


def main() -> None:
    refs = {
        r["assembly_accession"]: r["species"]
        for r in csv.DictReader(
            (ROOT / "benchmark" / "reference_genome_manifest.tsv").open(), delimiter="\t"
        )
    }
    truth_rows = list(
        csv.DictReader(
            (ROOT / "results" / "phase0_ko_repertoire" / "ko_repertoire_by_genome.tsv").open(),
            delimiter="\t",
        )
    )
    sylph_cache = {}
    for p in (ROOT / "results" / "gate0b").glob("*_sylph_complete.tsv"):
        cid = p.name.replace("_sylph_complete.tsv", "")
        sylph_cache[cid] = load_sylph_features(p)

    p0_data = []
    for r in truth_rows:
        cid, acc = r["community_id"], r["assembly_accession"]
        prof = sylph_cache.get(cid, {}).get(acc)
        if prof is None:
            continue
        rec = dict(prof)
        rec["community_id"] = cid
        rec["species"] = refs[acc]
        rec["ko_recall"] = float(r["ko_recall"])
        rec["is_pos"] = 1.0 if rec["ko_recall"] > 0.0 else 0.0
        p0_data.append(rec)

    mori_cat = {
        r["assembly_accession"]: r
        for r in csv.DictReader(
            (ROOT / "benchmark" / "external_mori_references.tsv").open(), delimiter="\t"
        )
    }
    mori_data = []
    for run in ("DRR466876", "DRR466894"):
        prof_map = load_sylph_features(
            ROOT / "results" / "external_mori_ko" / run / "sylph_profile.tsv"
        )
        for r in csv.DictReader(
            (ROOT / "results" / "external_mori_ko" / run / "forecasts_scored.tsv").open(),
            delimiter="\t",
        ):
            acc = r["assembly_accession"]
            rec = dict(prof_map[acc])
            rec["community_id"] = run
            rec["species"] = r["species"]
            rec["assembly_status"] = r["assembly_status"]
            rec["ko_recall"] = float(r["ko_recall"])
            mori_data.append(rec)

    mori_ids = {acc.split(".")[0] for acc in mori_cat}
    mori_sp = {r["species"].strip().lower() for r in mori_cat.values()} | {
        r["pilot_species_alias"].strip().lower()
        for r in mori_cat.values()
        if r.get("pilot_species_alias")
    }
    tr_ext = [
        r
        for r in p0_data
        if r["species"].strip().lower() not in mori_sp
        and r["assembly_accession"].split(".")[0] not in mori_ids
    ]
    tr_ext_pos = [r for r in tr_ext if r["ko_recall"] > 0.0]

    feature_sets = [
        ("baseline_3feat", ["log_read_depth", "log_sequence_abundance", "adjusted_ani"]),
        (
            "plus_inv_depth",
            ["log_read_depth", "inv_depth", "log_sequence_abundance", "adjusted_ani"],
        ),
        (
            "plus_inv_depth_and_kde_cov",
            [
                "log_read_depth",
                "inv_depth",
                "log_sequence_abundance",
                "adjusted_ani",
                "log_kde_cov",
            ],
        ),
        (
            "plus_containment_reas_ndet",
            [
                "log_read_depth",
                "inv_depth",
                "adjusted_ani",
                "containment_frac",
                "log_reas_frac",
                "log_n_detected",
            ],
        ),
    ]

    groups = sorted({(r["community_id"], r["species"]) for r in p0_data})
    out_rows = []
    for name, cols in feature_sets:
        p0_errs, p0_sq = [], []
        for cid, sp in groups:
            tr = [r for r in p0_data if r["community_id"] != cid and r["species"] != sp]
            te = [r for r in p0_data if r["community_id"] == cid and r["species"] == sp]
            p_pos = fit_predict_logit(tr, te, cols, "is_pos")
            tr_pos = [r for r in tr if r["ko_recall"] > 0.0]
            p_cond = fit_predict_logit(tr_pos, te, cols, "ko_recall")
            for row, pp, pc in zip(te, p_pos, p_cond):
                diff = pp * pc - row["ko_recall"]
                p0_errs.append(abs(diff))
                p0_sq.append(diff * diff)

        p_pos_m = fit_predict_logit(tr_ext, mori_data, cols, "is_pos")
        p_cond_m = fit_predict_logit(tr_ext_pos, mori_data, cols, "ko_recall")
        comp_errs, comp_sq, comp_signed = [], [], []
        all_errs, all_sq = [], []
        for row, pp, pc in zip(mori_data, p_pos_m, p_cond_m):
            diff = pp * pc - row["ko_recall"]
            all_errs.append(abs(diff))
            all_sq.append(diff * diff)
            if row["assembly_status"] == "complete":
                comp_errs.append(abs(diff))
                comp_sq.append(diff * diff)
                comp_signed.append(diff)

        out_rows.append(
            {
                "feature_set": name,
                "features": ",".join(cols),
                "p0_cv_mae": f"{sum(p0_errs)/len(p0_errs):.6f}",
                "p0_cv_rmse": f"{math.sqrt(sum(p0_sq)/len(p0_sq)):.6f}",
                "mori_complete_mae": f"{sum(comp_errs)/len(comp_errs):.6f}",
                "mori_complete_rmse": f"{math.sqrt(sum(comp_sq)/len(comp_sq)):.6f}",
                "mori_complete_signed_error": f"{sum(comp_signed)/len(comp_signed):.6f}",
                "mori_all_mae": f"{sum(all_errs)/len(all_errs):.6f}",
                "mori_all_rmse": f"{math.sqrt(sum(all_sq)/len(all_sq)):.6f}",
            }
        )

    OUT_TSV.parent.mkdir(parents=True, exist_ok=True)
    with OUT_TSV.open("w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(out_rows[0].keys()), delimiter="\t")
        w.writeheader()
        w.writerows(out_rows)
    print(f"Wrote {len(out_rows)} rows to {OUT_TSV}")


if __name__ == "__main__":
    main()
