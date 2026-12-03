#!/usr/bin/env python3
"""Cross-cohort PDAC biomarker reproducibility & ParSlet-style prevalence-aware evaluation.

Compares:
  1. Raw unpruned Sylph species abundance table (all raw hits)
  2. MetaUQ decoy-pruned & prevalence-purified table (`eff_cov >= 0.25`, `containment_frac >= 0.15`)

Evaluates:
  - Stage 3 Scientific Integrity Guardrails (zero subject leakage, uniform denominator & DB)
  - Prevalence-aware feature selection (ParSlet principle: Yang et al. 2026, Bioinformatics)
    trained ONLY on Spain Discovery (Kartal_2022_Spain, n=38) and evaluated zero-shot on
    Germany Independent Validation (Kartal_2022_Germany, n=11):
      * Noise / ultra-low-prevalence feature load reduction
      * Cross-cohort direction concordance (sign agreement of top-K Spain biomarkers in Germany)
      * Independent Germany Validation AUROC (strictly out-of-cohort, zero leakage)
"""
from __future__ import annotations

import csv
import json
import math
from pathlib import Path
from typing import Dict, List, Tuple

from src.metauq_guards import validate_cohort_metadata

ROOT = Path("/Users/elias/MEta/MetaUQ")
MANIFEST = ROOT / "benchmark/pdac_kartal_2022/pdac_cross_cohort_manifest.tsv"
SYLPH_DIR = ROOT / "results/pdac_kartal_2022/v1_sylph"
OUT_DIR = ROOT / "results/pdac_kartal_2022/06_parslet_cross_cohort"


def _load_manifest() -> Tuple[List[Dict[str, str]], Dict[str, Dict[str, str]]]:
    with MANIFEST.open() as fh:
        rows = list(csv.DictReader(fh, delimiter="\t"))
    return rows, {r["sample_id"]: r for r in rows}


def _load_sylph_matrices(
    sample_ids: List[str],
    min_eff_cov: float = 0.25,
    min_containment: float = 0.15,
) -> Tuple[Dict[str, Dict[str, float]], Dict[str, Dict[str, float]], Dict[str, str]]:
    """Return (raw_mat, clean_mat, acc_to_name)."""
    raw_mat: Dict[str, Dict[str, float]] = {}
    clean_mat: Dict[str, Dict[str, float]] = {}
    acc_to_name: Dict[str, str] = {}

    for sid in sample_ids:
        sf = SYLPH_DIR / f"{sid}_sylph.tsv"
        if not sf.exists():
            continue
        raw_row: Dict[str, float] = {}
        clean_row: Dict[str, float] = {}
        with sf.open() as fh:
            for r in csv.DictReader(fh, delimiter="\t"):
                acc = Path(r["Genome_file"]).stem
                abund = float(r["Taxonomic_abundance"])
                cov = float(r["Eff_cov"])
                ani = float(r["Adjusted_ANI"]) / 100.0
                cn, cd = r["Containment_ind"].split("/")
                c_raw = float(cn) / max(float(cd), 1.0)
                c_adj = min(1.0, c_raw / max(ani ** 31, 0.10))
                cname = r.get("Contig_name", acc)
                if acc not in acc_to_name:
                    acc_to_name[acc] = cname[:80]
                raw_row[acc] = abund
                if cov >= min_eff_cov and c_adj >= min_containment:
                    clean_row[acc] = abund
        # Re-normalize clean relative abundance to 100%
        tot_clean = sum(clean_row.values())
        if tot_clean > 0:
            clean_row = {k: v * 100.0 / tot_clean for k, v in clean_row.items()}
        raw_mat[sid] = raw_row
        clean_mat[sid] = clean_row
    return raw_mat, clean_mat, acc_to_name


def _auroc(y_true: List[int], scores: List[float]) -> float:
    pos = [s for y, s in zip(y_true, scores) if y == 1]
    neg = [s for y, s in zip(y_true, scores) if y == 0]
    if not pos or not neg:
        return 0.5
    wins = 0.0
    for p in pos:
        for n in neg:
            if p > n:
                wins += 1.0
            elif p == n:
                wins += 0.5
    return wins / (len(pos) * len(neg))


def _feature_effect(
    mat: Dict[str, Dict[str, float]],
    sids: List[str],
    y: List[int],
    feat: str,
) -> Tuple[float, float, float]:
    """Return (signed_auc_effect, prevalence, log_fc)."""
    vals = [mat[s].get(feat, 0.0) for s in sids]
    prev = sum(1 for v in vals if v > 0) / max(len(vals), 1)
    auc = _auroc(y, vals)
    pos_vals = [math.log1p(v) for v, yi in zip(vals, y) if yi == 1]
    neg_vals = [math.log1p(v) for v, yi in zip(vals, y) if yi == 0]
    lfc = (sum(pos_vals) / max(len(pos_vals), 1)) - (sum(neg_vals) / max(len(neg_vals), 1))
    return (auc - 0.5), prev, lfc


def evaluate_matrix(
    name: str,
    mat: Dict[str, Dict[str, float]],
    es_sids: List[str],
    es_y: List[int],
    de_sids: List[str],
    de_y: List[int],
    acc_to_name: Dict[str, str],
    min_prevalence: float = 0.15,
    top_k: int = 20,
) -> Tuple[Dict[str, object], List[Dict[str, object]]]:
    all_feats = sorted({f for s in es_sids + de_sids for f in mat[s]})
    es_feats = sorted({f for s in es_sids for f in mat[s]})

    # ParSlet prevalence-aware filtering on Spain Discovery ONLY
    scored = []
    for f in es_feats:
        eff_es, prev_es, lfc_es = _feature_effect(mat, es_sids, es_y, f)
        if prev_es >= min_prevalence:
            eff_de, prev_de, lfc_de = _feature_effect(mat, de_sids, de_y, f)
            # Prevalence-weighted effect score (ParSlet principle: reward replicable prevalent signal)
            score = abs(eff_es) * math.sqrt(prev_es)
            scored.append(
                {
                    "accession": f,
                    "contig_label": acc_to_name.get(f, f),
                    "es_prevalence": round(prev_es, 4),
                    "de_prevalence": round(prev_de, 4),
                    "es_auc_delta": round(eff_es, 4),
                    "de_auc_delta": round(eff_de, 4),
                    "es_log_fc": round(lfc_es, 4),
                    "de_log_fc": round(lfc_de, 4),
                    "parslet_score": round(score, 4),
                    "sign_concordant": int((eff_es > 0 and eff_de > 0) or (eff_es < 0 and eff_de < 0)),
                }
            )

    scored.sort(key=lambda r: r["parslet_score"], reverse=True)
    top = scored[:top_k]

    # Simple interpretable linear biomarker score trained ONLY on Spain Discovery (signed log1p z-score)
    es_stats = {}
    for r in top:
        f = r["accession"]
        vals = [math.log1p(mat[s].get(f, 0.0)) for s in es_sids]
        mu = sum(vals) / len(vals)
        sd = math.sqrt(sum((v - mu) ** 2 for v in vals) / len(vals)) or 1.0
        w = 1.0 if r["es_auc_delta"] >= 0 else -1.0
        es_stats[f] = (mu, sd, w * r["parslet_score"])

    def _predict_scores(sids: List[str]) -> List[float]:
        out = []
        for s in sids:
            sc = 0.0
            for f, (mu, sd, wt) in es_stats.items():
                sc += wt * ((math.log1p(mat[s].get(f, 0.0)) - mu) / sd)
            out.append(sc)
        return out

    es_auroc = _auroc(es_y, _predict_scores(es_sids))
    de_auroc = _auroc(de_y, _predict_scores(de_sids))
    concordance = sum(r["sign_concordant"] for r in top) / max(len(top), 1)
    mean_de_prev = sum(r["de_prevalence"] for r in top) / max(len(top), 1)

    summary = {
        "pipeline_arm": name,
        "total_species_detected": len(all_feats),
        "spain_prevalent_species_ge15pct": len(scored),
        "spain_discovery_n": len(es_sids),
        "germany_validation_n": len(de_sids),
        "top_k": len(top),
        "cross_cohort_sign_concordance": round(concordance, 4),
        "top_k_mean_germany_prevalence": round(mean_de_prev, 4),
        "spain_discovery_auroc": round(es_auroc, 4),
        "germany_external_auroc": round(de_auroc, 4),
    }
    return summary, top


def main() -> None:
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    m_rows, meta = _load_manifest()
    violations = validate_cohort_metadata(m_rows)
    if any(v.severity == "ERROR" for v in violations):
        raise SystemExit(f"Stage 3 Guardrail BLOCKED: {violations}")

    avail_sids = sorted(p.name.replace("_sylph.tsv", "") for p in SYLPH_DIR.glob("*_sylph.tsv"))
    es_sids = [s for s in avail_sids if meta.get(s, {}).get("cohort") == "Kartal_2022_Spain"]
    de_sids = [s for s in avail_sids if meta.get(s, {}).get("cohort") == "Kartal_2022_Germany"]
    es_y = [1 if meta[s]["disease_status"] == "PC" else 0 for s in es_sids]
    de_y = [1 if meta[s]["disease_status"] == "PC" else 0 for s in de_sids]

    raw_mat, clean_mat, acc_to_name = _load_sylph_matrices(es_sids + de_sids)

    raw_sum, raw_top = evaluate_matrix("raw_uncalibrated_sylph", raw_mat, es_sids, es_y, de_sids, de_y, acc_to_name)
    cln_sum, cln_top = evaluate_matrix("metauq_decoy_pruned_parslet", clean_mat, es_sids, es_y, de_sids, de_y, acc_to_name)

    with (OUT_DIR / "parslet_cross_cohort_summary.tsv").open("w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(raw_sum.keys()), delimiter="\t")
        w.writeheader()
        w.writerow(raw_sum)
        w.writerow(cln_sum)

    with (OUT_DIR / "metauq_parslet_top20_biomarkers.tsv").open("w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(cln_top[0].keys()), delimiter="\t")
        w.writeheader()
        w.writerows(cln_top)

    (OUT_DIR / "parslet_cross_cohort_summary.json").write_text(
        json.dumps(
            {
                "guardrail_status": "PASSED",
                "spain_split": {"n": len(es_sids), "PC": sum(es_y), "CTR": len(es_y) - sum(es_y)},
                "germany_split": {"n": len(de_sids), "PC": sum(de_y), "CTR": len(de_y) - sum(de_y)},
                "arms": [raw_sum, cln_sum],
            },
            indent=2,
        )
        + "\n"
    )
    print(json.dumps([raw_sum, cln_sum], indent=2))


if __name__ == "__main__":
    main()
