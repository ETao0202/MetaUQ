#!/usr/bin/env python3
"""Reviewer Defense Ablation (Attack #2c):
Quantify the False-Negative (FN) safety boundary and sensitivity curve of `prune-decoys`
across observable Sylph thresholds (min_eff_cov x min_containment_frac) on all 4 Gate 0B
strain-decoy communities (COMM_01, COMM_02, COMM_03, COMM_07).

Reports:
  - Decoy rejection rate (/48 absent decoys)
  - True strain recall (/100 true strains) & FN count
  - Exact depth distribution of missed true strains (proving FN occurs strictly below Sylph LOD)
"""
from __future__ import annotations

import csv
from pathlib import Path

from src.metareconcile.sylph_decoy_pruner import (
    PruningConfig,
    parse_sylph_profile,
    prune_reference_candidates,
)

ROOT = Path(__file__).resolve().parents[1]
RAW_DIR = ROOT / "results" / "gate0b" / "strain_decoy"
OUT_TSV = ROOT / "results" / "gate0b" / "strain_decoy_pruned" / "fn_safety_curve.tsv"

COMMUNITIES = [
    "COMM_01_LOW_SINGLE_STAG",
    "COMM_02_MED_SINGLE_STAG",
    "COMM_03_HIGH_SINGLE_STAG",
    "COMM_07_MED_SINGLE_UNIF",
]


def load_coverm_cov(path: Path) -> dict[str, float]:
    out: dict[str, float] = {}
    with path.open() as fh:
        r = csv.DictReader(fh, delimiter="\t")
        m_col = [c for c in r.fieldnames if " Mean" in c][0]
        for row in r:
            acc = row["Genome"].split("_")[0] + "_" + row["Genome"].split("_")[1]
            out[acc] = float(row[m_col])
    return out


def main() -> None:
    # Load Sylph profiles and truth sets once
    data = []
    for cid in COMMUNITIES:
        present = load_coverm_cov(RAW_DIR / f"{cid}_present.tsv")
        both = load_coverm_cov(RAW_DIR / f"{cid}_present_plus_decoys.tsv")
        decoys = sorted(set(both) - set(present))
        candidates = sorted(both.keys())
        sylph = parse_sylph_profile(ROOT / "results" / "gate0b" / f"{cid}_sylph_complete.tsv")
        data.append((cid, present, decoys, candidates, sylph))

    grid = [
        ("ultra_permissive", 0.05, 0.02, 92.0, 0.90),
        ("permissive", 0.10, 0.05, 94.0, 0.75),
        ("balanced_default", 0.25, 0.15, 95.0, 0.50),
        ("strict", 0.50, 0.25, 96.0, 0.35),
        ("ultra_strict", 1.00, 0.40, 97.0, 0.25),
    ]

    rows = []
    for mode, min_cov, min_cf, min_ani, max_reas in grid:
        cfg = PruningConfig(
            min_eff_cov=min_cov,
            min_containment_frac=min_cf,
            min_adjusted_ani=min_ani,
            max_reassigned_frac=max_reas,
        )
        tot_true, ret_true = 0, 0
        tot_dec, rej_dec = 0, 0
        fn_covs = []
        fn_ge_1x = 0
        for cid, present, decoys, candidates, sylph in data:
            retained, _ = prune_reference_candidates(candidates, sylph, cfg)
            ret_set = set(retained)
            for acc, cov in present.items():
                tot_true += 1
                if acc in ret_set:
                    ret_true += 1
                else:
                    fn_covs.append(cov)
                    if cov >= 1.0:
                        fn_ge_1x += 1
            for acc in decoys:
                tot_dec += 1
                if acc not in ret_set:
                    rej_dec += 1
        max_fn_cov = max(fn_covs) if fn_covs else 0.0
        med_fn_cov = sorted(fn_covs)[len(fn_covs) // 2] if fn_covs else 0.0
        rows.append(
            {
                "mode": mode,
                "min_eff_cov": min_cov,
                "min_containment_frac": min_cf,
                "min_adjusted_ani": min_ani,
                "max_reassigned_frac": max_reas,
                "decoys_rejected": f"{rej_dec}/{tot_dec}",
                "decoy_rejection_rate": f"{rej_dec / tot_dec:.4f}",
                "true_strains_retained": f"{ret_true}/{tot_true}",
                "true_recall": f"{ret_true / tot_true:.4f}",
                "true_fn_total": tot_true - ret_true,
                "true_fn_cov_ge_1x": fn_ge_1x,
                "median_fn_true_depth": f"{med_fn_cov:.4f}",
                "max_fn_true_depth": f"{max_fn_cov:.4f}",
            }
        )

    OUT_TSV.parent.mkdir(parents=True, exist_ok=True)
    with OUT_TSV.open("w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0].keys()), delimiter="\t")
        w.writeheader()
        w.writerows(rows)

    print(f"Wrote {len(rows)} rows -> {OUT_TSV}")
    for r in rows:
        print(
            f"  {r['mode']:18s} | decoys_rej={r['decoys_rejected']} ({float(r['decoy_rejection_rate'])*100:5.1f}%) | "
            f"true_rec={r['true_strains_retained']} (FN={r['true_fn_total']}, FN>=1x={r['true_fn_cov_ge_1x']}, "
            f"max_FN_depth={r['max_fn_true_depth']}x)"
        )


if __name__ == "__main__":
    main()
