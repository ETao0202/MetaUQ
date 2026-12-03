#!/usr/bin/env python3
"""Score Job 13 (Sylph-gated strain-decoy pruning) against unpruned CoverM competitive mapping.

Compares:
  - present (oracle no-decoy reference)
  - present_plus_decoys (unpruned expanded reference: 7.24%-18.70% decoy read theft)
  - sylph_pruned (MetaUQ Sylph-gated reference pruning before CoverM)

Outputs:
  - results/gate0b/strain_decoy_pruned/pruning_impact_summary.tsv
"""
from __future__ import annotations

import csv
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
DECOY_DIR = ROOT / "results" / "gate0b" / "strain_decoy"
PRUNED_DIR = ROOT / "results" / "gate0b" / "strain_decoy_pruned"
COMMUNITIES = (
    "COMM_01_LOW_SINGLE_STAG",
    "COMM_02_MED_SINGLE_STAG",
    "COMM_03_HIGH_SINGLE_STAG",
    "COMM_07_MED_SINGLE_UNIF",
)


def parse_coverm_counts(path: Path) -> tuple[dict[str, float], dict[str, float]]:
    counts: dict[str, float] = {}
    means: dict[str, float] = {}
    with path.open() as fh:
        reader = csv.DictReader(fh, delimiter="\t")
        fnames = reader.fieldnames or []
        cnt_col = next(c for c in fnames if "Read Count" in c)
        mean_col = next(c for c in fnames if "Mean" in c)
        for row in reader:
            g = row["Genome"]
            if g == "unmapped":
                continue
            acc = "_".join(g.split("_")[:2])
            counts[acc] = float(row[cnt_col])
            means[acc] = float(row[mean_col])
    return counts, means


def l1_rel_error(est: dict[str, float], truth: dict[str, float]) -> float:
    te = sum(est.values()) or 1.0
    tt = sum(truth.values()) or 1.0
    keys = set(est) | set(truth)
    return sum(abs(est.get(k, 0.0) / te - truth.get(k, 0.0) / tt) for k in keys)


def main() -> None:
    out_rows = []
    for cid in COMMUNITIES:
        pruned_tsv = PRUNED_DIR / f"{cid}_sylph_pruned.tsv"
        if not pruned_tsv.exists():
            print(f"[PENDING] {pruned_tsv} not found yet (wait for OSC Job 13).")
            continue
        cat = {
            r["assembly_accession"]: r["role"]
            for r in csv.DictReader((DECOY_DIR / f"{cid}_catalog.tsv").open(), delimiter="\t")
        }
        pres_cnt, pres_mean = parse_coverm_counts(DECOY_DIR / f"{cid}_present.tsv")
        unp_cnt, unp_mean = parse_coverm_counts(DECOY_DIR / f"{cid}_present_plus_decoys.tsv")
        prn_cnt, prn_mean = parse_coverm_counts(pruned_tsv)

        unp_tot = sum(unp_cnt.values()) or 1.0
        prn_tot = sum(prn_cnt.values()) or 1.0
        unp_dec_share = sum(v for k, v in unp_cnt.items() if cat.get(k) == "decoy") / unp_tot
        prn_dec_share = sum(v for k, v in prn_cnt.items() if cat.get(k) == "decoy") / prn_tot

        out_rows.append(
            {
                "community_id": cid,
                "unpruned_decoy_read_share": f"{unp_dec_share:.6f}",
                "sylph_pruned_decoy_read_share": f"{prn_dec_share:.6f}",
                "relative_decoy_reduction": f"{1.0 - (prn_dec_share / max(unp_dec_share, 1e-12)):.6f}",
                "l1_vs_present_unpruned": f"{l1_rel_error(unp_mean, pres_mean):.6f}",
                "l1_vs_present_sylph_pruned": f"{l1_rel_error(prn_mean, pres_mean):.6f}",
            }
        )

    if out_rows:
        out_path = PRUNED_DIR / "pruning_impact_summary.tsv"
        with out_path.open("w", newline="") as fh:
            w = csv.DictWriter(fh, fieldnames=list(out_rows[0].keys()), delimiter="\t")
            w.writeheader()
            w.writerows(out_rows)
        print(f"Wrote {len(out_rows)} communities to {out_path}")
        for r in out_rows:
            print(r)


if __name__ == "__main__":
    main()
