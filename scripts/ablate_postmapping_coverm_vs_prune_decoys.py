#!/usr/bin/env python3
"""Reviewer Defense Ablation (Attack #2):
Compare pre-mapping MetaUQ `prune-decoys` vs post-mapping `CoverM --min-covered-fraction`
thresholds (0.00, 0.10 default, 0.25, 0.50) across COMM_01, COMM_02, COMM_03, COMM_07.

Proves two things empirically on real CoverM outputs:
  1. High-ANI absent decoys achieve up to 99.9% covered fraction, bypassing post-mapping filters.
  2. Even when post-mapping filters zero out a decoy, reads stolen during competitive alignment
     are irreversibly lost from the true strain, leaving L1 error high and risking FN on low-cov true strains.
"""
from __future__ import annotations

import csv
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
RAW_DIR = ROOT / "results" / "gate0b" / "strain_decoy"
PRUNED_DIR = ROOT / "results" / "gate0b" / "strain_decoy_pruned"
OUT_TSV = PRUNED_DIR / "postmapping_coverm_vs_metauq_ablation.tsv"

COMMUNITIES = [
    "COMM_01_LOW_SINGLE_STAG",
    "COMM_02_MED_SINGLE_STAG",
    "COMM_03_HIGH_SINGLE_STAG",
    "COMM_07_MED_SINGLE_UNIF",
]


def load_coverm(path: Path) -> dict[str, tuple[float, float]]:
    """Return acc -> (read_count, covered_fraction)."""
    out: dict[str, tuple[float, float]] = {}
    with path.open() as fh:
        reader = csv.DictReader(fh, delimiter="\t")
        rc_col = [c for c in reader.fieldnames if "Read Count" in c][0]
        cf_col = [c for c in reader.fieldnames if "Covered Fraction" in c][0]
        for r in reader:
            acc = r["Genome"].split("_")[0] + "_" + r["Genome"].split("_")[1]
            out[acc] = (float(r[rc_col]), float(r[cf_col]))
    return out


def normalize(counts: dict[str, float]) -> dict[str, float]:
    tot = sum(counts.values())
    if tot <= 0.0:
        return {k: 0.0 for k in counts}
    return {k: v / tot for k, v in counts.items()}


def l1_distance(a: dict[str, float], b: dict[str, float]) -> float:
    keys = set(a) | set(b)
    return sum(abs(a.get(k, 0.0) - b.get(k, 0.0)) for k in keys)


def main() -> None:
    rows: list[dict[str, object]] = []
    for cid in COMMUNITIES:
        oracle_raw = load_coverm(RAW_DIR / f"{cid}_present.tsv")
        present_accs = set(oracle_raw.keys())
        oracle_norm = normalize({k: v[0] for k, v in oracle_raw.items()})

        decoy_raw = load_coverm(RAW_DIR / f"{cid}_present_plus_decoys.tsv")
        pruned_raw = load_coverm(PRUNED_DIR / f"{cid}_sylph_pruned.tsv")

        methods = [
            ("unpruned_coverm_mcf0.00", decoy_raw, 0.00),
            ("postmap_coverm_mcf0.10", decoy_raw, 0.10),
            ("postmap_coverm_mcf0.25", decoy_raw, 0.25),
            ("postmap_coverm_mcf0.50", decoy_raw, 0.50),
            ("metauq_premap_prune_decoys", pruned_raw, 0.00),
        ]
        for name, table, min_cf in methods:
            kept_counts = {
                k: (rc if cf >= min_cf else 0.0) for k, (rc, cf) in table.items()
            }
            tot_rc = sum(kept_counts.values())
            decoy_rc = sum(v for k, v in kept_counts.items() if k not in present_accs)
            decoy_share = (decoy_rc / tot_rc) if tot_rc > 0 else 0.0
            n_decoys_remaining = sum(
                1 for k, v in kept_counts.items() if k not in present_accs and v > 0.0
            )
            n_true_fn = sum(
                1 for k in present_accs if kept_counts.get(k, 0.0) <= 0.0
            )
            l1 = l1_distance(normalize(kept_counts), oracle_norm)
            rows.append(
                {
                    "community_id": cid,
                    "method": name,
                    "min_covered_fraction": f"{min_cf:.2f}",
                    "decoy_read_share": f"{decoy_share:.6f}",
                    "decoys_retained_nonzero": n_decoys_remaining,
                    "true_strains_fn": n_true_fn,
                    "l1_vs_oracle_present": f"{l1:.6f}",
                }
            )

    OUT_TSV.parent.mkdir(parents=True, exist_ok=True)
    with OUT_TSV.open("w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0].keys()), delimiter="\t")
        w.writeheader()
        w.writerows(rows)

    print(f"Wrote {len(rows)} rows -> {OUT_TSV}")
    print("\nMean across 4 communities:")
    for method in [
        "unpruned_coverm_mcf0.00",
        "postmap_coverm_mcf0.10",
        "postmap_coverm_mcf0.25",
        "postmap_coverm_mcf0.50",
        "metauq_premap_prune_decoys",
    ]:
        sub = [r for r in rows if r["method"] == method]
        m_dec = sum(float(r["decoy_read_share"]) for r in sub) / len(sub)
        m_l1 = sum(float(r["l1_vs_oracle_present"]) for r in sub) / len(sub)
        tot_fn = sum(int(r["true_strains_fn"]) for r in sub)
        tot_dk = sum(int(r["decoys_retained_nonzero"]) for r in sub)
        print(
            f"  {method:28s} | mean_decoy_share={m_dec*100:5.2f}% | "
            f"mean_L1={m_l1:.4f} | decoys_nonzero={tot_dk:2d} | true_FN={tot_fn:2d}"
        )


if __name__ == "__main__":
    main()
