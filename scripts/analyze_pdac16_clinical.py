#!/usr/bin/env python3
"""Analyze 16-sample cross-cohort PDAC MetaUQ outputs (8 PC vs 8 CTR, Spain + Germany)."""

from __future__ import annotations

import argparse
import csv
import glob
import math
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import mannwhitneyu

REPO_ROOT = Path(__file__).resolve().parents[1]
DEFAULT_EVIDENCE_OUT = REPO_ROOT / "benchmark" / "paper_evidence"

# Cohort origin verified by ENA accession prefixes in pdac_16_cohort.csv
# ERR9295* = Kartal et al. Spanish cohort (PRJEB38625); ERR9190* = German validation cohort (PRJEB42013)
SAMPLE_METADATA = [
    ("ERR9295269", "CTR", "Spain"),
    ("ERR9295261", "CTR", "Spain"),
    ("ERR9295262", "CTR", "Spain"),
    ("ERR9295254", "CTR", "Spain"),
    ("ERR9295268", "CTR", "Spain"),
    ("ERR9295257", "CTR", "Spain"),
    ("ERR9295252", "PC", "Spain"),
    ("ERR9295230", "PC", "Spain"),
    ("ERR9295235", "PC", "Spain"),
    ("ERR9295239", "PC", "Spain"),
    ("ERR9295240", "PC", "Spain"),
    ("ERR9295237", "PC", "Spain"),
    ("ERR9190650", "CTR", "Germany"),
    ("ERR9190647", "CTR", "Germany"),
    ("ERR9190638", "PC", "Germany"),
    ("ERR9190640", "PC", "Germany"),
]


def bh_fdr(pvals: list[float]) -> list[float]:
    n = len(pvals)
    if n == 0:
        return []
    order = np.argsort(pvals)
    ranked = np.asarray(pvals, dtype=float)[order]
    adj = np.empty(n, dtype=float)
    prev = 1.0
    for i in range(n - 1, -1, -1):
        rank = i + 1
        val = min(prev, ranked[i] * n / rank)
        adj[i] = min(1.0, val)
        prev = adj[i]
    out = np.empty(n, dtype=float)
    out[order] = adj
    return out.tolist()


def parse_gtdb_taxonomy(pdac_dir: Path) -> dict[str, dict[str, str]]:
    tax_map: dict[str, dict[str, str]] = {}
    for p in sorted(pdac_dir.glob("auto/taxonomy/**/gtdbtk.*.summary.tsv")):
        df = pd.read_csv(p, sep="\t")
        for _, r in df.iterrows():
            gid = str(r.get("user_genome", "")).strip()
            cls_str = str(r.get("classification", "")).strip()
            parts = cls_str.split(";") if cls_str else []
            parsed = {
                "classification": cls_str,
                "species": next((x.split("__", 1)[1] for x in parts if x.startswith("s__") and len(x) > 3), ""),
                "genus": next((x.split("__", 1)[1] for x in parts if x.startswith("g__") and len(x) > 3), ""),
                "family": next((x.split("__", 1)[1] for x in parts if x.startswith("f__") and len(x) > 3), ""),
            }
            if gid:
                tax_map[gid] = parsed
    return tax_map


def representative_rows(clusters: pd.DataFrame) -> pd.DataFrame:
    """Select the quality of the representative itself, regardless of member order."""
    keys = ["cluster_id", "representative_mag"]
    if clusters[keys + ["member_mag"]].isna().any().any():
        raise ValueError("Missing cluster, representative or member ID")
    if clusters["member_mag"].duplicated().any():
        raise ValueError("Duplicate member in the nrMAG cluster table")
    reps = clusters[clusters["member_mag"] == clusters["representative_mag"]].copy()
    if (reps["cluster_id"].duplicated().any() or reps["representative_mag"].duplicated().any()
            or len(reps) != len(clusters[keys].drop_duplicates())):
        raise ValueError("Expected exactly one representative member per cluster")
    return reps.sort_values("cluster_id").reset_index(drop=True)


def parse_nrmag_quality(pdac_dir: Path) -> pd.DataFrame:
    rows = []
    clust_p = pdac_dir / "v1_nrmag_catalog" / "nrmag_clusters.tsv"
    if not clust_p.exists():
        return pd.DataFrame()
    cdf = pd.read_csv(clust_p, sep="\t")
    reps = representative_rows(cdf)

    gunc_p = pdac_dir / "auto" / "chimera" / "gunc_max_css.tsv"
    gunc_map = {}
    if gunc_p.exists():
        gdf = pd.read_csv(gunc_p, sep="\t")
        if gdf["genome"].duplicated().any() or not gdf["pass.GUNC"].isin([True, False]).all():
            raise ValueError("Duplicate genome or invalid GUNC pass flag")
        for _, r in gdf.iterrows():
            gunc_map[str(r["genome"])] = (
                float(r.get("clade_separation_score", np.nan)),
                str(r.get("pass.GUNC", "")).strip().lower() == "true",
            )
    tax_map = parse_gtdb_taxonomy(pdac_dir)

    for _, r in reps.iterrows():
        gid = str(r["representative_mag"])
        css, gpass = gunc_map.get(gid, (np.nan, np.nan))
        tx = tax_map.get(gid, {})
        rows.append({
            "genome_id": gid,
            "cluster_id": r.get("cluster_id", ""),
            "completeness": float(r.get("completeness", np.nan)),
            "contamination": float(r.get("contamination", np.nan)),
            "quality_score": float(r.get("quality_score", np.nan)),
            "cluster_size": int(r.get("cluster_size", 1)),
            "gunc_css": css,
            "gunc_pass": gpass,
            "species": tx.get("species", ""),
            "genus": tx.get("genus", ""),
            "family": tx.get("family", ""),
            "gtdb_classification": tx.get("classification", ""),
        })
    return pd.DataFrame(rows)


def compute_group_tests(
    mat_df: pd.DataFrame,
    feature_col: str,
    meta_df: pd.DataFrame,
    pseudocount: float = 1e-4,
) -> pd.DataFrame:
    pc_ids = meta_df[meta_df["group"] == "PC"]["sample_id"].tolist()
    ctr_ids = meta_df[meta_df["group"] == "CTR"]["sample_id"].tolist()
    es_pc = meta_df[(meta_df["group"] == "PC") & (meta_df["cohort"] == "Spain")]["sample_id"].tolist()
    es_ctr = meta_df[(meta_df["group"] == "CTR") & (meta_df["cohort"] == "Spain")]["sample_id"].tolist()
    de_pc = meta_df[(meta_df["group"] == "PC") & (meta_df["cohort"] == "Germany")]["sample_id"].tolist()
    de_ctr = meta_df[(meta_df["group"] == "CTR") & (meta_df["cohort"] == "Germany")]["sample_id"].tolist()

    avail = set(mat_df.columns)
    pc_ids = [s for s in pc_ids if s in avail]
    ctr_ids = [s for s in ctr_ids if s in avail]

    out = []
    pvals = []
    for _, r in mat_df.iterrows():
        feat = str(r[feature_col])
        x_pc = np.array([float(r[s]) for s in pc_ids], dtype=float)
        x_ctr = np.array([float(r[s]) for s in ctr_ids], dtype=float)
        prev_pc = float(np.mean(x_pc > 0)) if len(x_pc) else 0.0
        prev_ctr = float(np.mean(x_ctr > 0)) if len(x_ctr) else 0.0
        mean_pc = float(np.mean(x_pc)) if len(x_pc) else 0.0
        mean_ctr = float(np.mean(x_ctr)) if len(x_ctr) else 0.0
        med_pc = float(np.median(x_pc)) if len(x_pc) else 0.0
        med_ctr = float(np.median(x_ctr)) if len(x_ctr) else 0.0

        log2fc = math.log2((abs(mean_pc) + pseudocount) / (abs(mean_ctr) + pseudocount)) if (mean_pc >= 0 and mean_ctr >= 0) else 0.0
        delta = mean_pc - mean_ctr
        if len(x_pc) > 0 and len(x_ctr) > 0 and (np.ptp(x_pc) > 0 or np.ptp(x_ctr) > 0):
            stat, pval = mannwhitneyu(x_pc, x_ctr, alternative="two-sided")
            rbc = 1.0 - (2.0 * stat) / (len(x_pc) * len(x_ctr))
        else:
            pval = 1.0
            rbc = 0.0

        es_delta = float(np.mean([float(r[s]) for s in es_pc if s in avail]) - np.mean([float(r[s]) for s in es_ctr if s in avail]))
        de_delta = float(np.mean([float(r[s]) for s in de_pc if s in avail]) - np.mean([float(r[s]) for s in de_ctr if s in avail]))
        concordant = int((es_delta > 0 and de_delta > 0) or (es_delta < 0 and de_delta < 0))

        pvals.append(float(pval))
        out.append({
            feature_col: feat,
            "n_pc": len(x_pc),
            "n_ctr": len(x_ctr),
            "prev_pc": round(prev_pc, 4),
            "prev_ctr": round(prev_ctr, 4),
            "mean_pc": round(mean_pc, 6),
            "mean_ctr": round(mean_ctr, 6),
            "median_pc": round(med_pc, 6),
            "median_ctr": round(med_ctr, 6),
            "delta_pc_minus_ctr": round(delta, 6),
            "log2fc_pc_vs_ctr": round(log2fc, 4),
            "es_delta": round(es_delta, 6),
            "de_delta": round(de_delta, 6),
            "sign_concordant_es_de": concordant,
            "rank_biserial": round(rbc, 4),
            "mwu_p": float(pval),
        })

    df_out = pd.DataFrame(out)
    if not df_out.empty:
        df_out["fdr_bh"] = [round(x, 6) for x in bh_fdr(pvals)]
        df_out = df_out.sort_values(["mwu_p", "sign_concordant_es_de"], ascending=[True, False]).reset_index(drop=True)
    return df_out


def count_nonempty_data_rows(path: Path) -> int:
    if not path.is_file() or path.stat().st_size == 0:
        return 0
    lines = path.read_text(errors="replace").splitlines()
    return max(0, len([ln for ln in lines if ln.strip()]) - 1)


def main() -> None:
    ap = argparse.ArgumentParser(description="Analyze 16-sample PDAC clinical MetaUQ run.")
    ap.add_argument("--pdac-dir", required=True, type=Path, help="Harvested 10_pdac_16_cohort directory.")
    ap.add_argument("--out-dir", type=Path, default=DEFAULT_EVIDENCE_OUT, help="Destination directory for TSVs.")
    args = ap.parse_args()

    pdac_dir = args.pdac_dir
    out_dir = args.out_dir
    out_dir.mkdir(parents=True, exist_ok=True)

    meta_df = pd.DataFrame(SAMPLE_METADATA, columns=["sample_id", "group", "cohort"])

    # 1. nrMAG catalog + GTDB-Tk + GUNC summary
    nrmag_df = parse_nrmag_quality(pdac_dir)
    if not nrmag_df.empty:
        # Preserve the member-level evidence needed to audit representative selection.
        members = pdac_dir / "v1_nrmag_catalog" / "nrmag_clusters.tsv"
        (out_dir / "pdac16_nrmag_clusters.tsv").write_text(members.read_text())
        nrmag_df.to_csv(out_dir / "pdac16_nrmag_catalog.tsv", sep="\t", index=False)

    # 2. Differential nrMAG abundance (CoverM)
    abun_p = pdac_dir / "06_downstream_export" / "export_bundle" / "merged_nrmag_abundance.tsv"
    abun_df = pd.read_csv(abun_p, sep="\t") if abun_p.exists() else pd.DataFrame()
    if not abun_df.empty:
        # Normalize column names if suffixed with __pe or similar
        rename_map = {}
        for col in abun_df.columns[1:]:
            base = col.split("__")[0]
            rename_map[col] = base
        abun_df = abun_df.rename(columns=rename_map)
        diff_nrmag = compute_group_tests(abun_df, abun_df.columns[0], meta_df, pseudocount=0.01)
        if not nrmag_df.empty:
            diff_nrmag = diff_nrmag.merge(nrmag_df, on="genome_id", how="left")
        diff_nrmag.to_csv(out_dir / "pdac16_nrmag_diff_abundance.tsv", sep="\t", index=False)

    # 3. MICOM community growth rates & exchange fluxes
    micom_gr_p = pdac_dir / "v1_micom_fba" / "micom_growth_rates.tsv"
    micom_fl_p = pdac_dir / "v1_micom_fba" / "micom_exchange_fluxes.tsv"
    micom_st_p = pdac_dir / "v1_micom_fba" / "micom_status.tsv"

    gr_df = pd.read_csv(micom_gr_p, sep="\t") if micom_gr_p.exists() else pd.DataFrame()
    fl_df = pd.read_csv(micom_fl_p, sep="\t") if micom_fl_p.exists() else pd.DataFrame()
    st_df = pd.read_csv(micom_st_p, sep="\t") if micom_st_p.exists() else pd.DataFrame()

    if not fl_df.empty:
        fl_df["sample_base"] = fl_df["sample_id"].astype(str).str.split("__").str[0]
        # Sum community net exchange flux per reaction x sample
        comm_flux = (
            fl_df.groupby(["reaction", "sample_base"], as_index=False)["flux"]
            .sum()
            .pivot(index="reaction", columns="sample_base", values="flux")
            .fillna(0.0)
            .reset_index()
        )
        diff_flux = compute_group_tests(comm_flux, "reaction", meta_df, pseudocount=1e-4)
        diff_flux.to_csv(out_dir / "pdac16_micom_flux_diff.tsv", sep="\t", index=False)

    # 4. Calibrated pathway summary per sample (abundance-weighted completeness across sample nrMAGs)
    pw_p = pdac_dir / "04_calibrate_pathways" / "cohort_pathways_calibrated_pathways.tsv"
    pw_df = pd.read_csv(pw_p, sep="\t") if pw_p.exists() else pd.DataFrame()
    if not pw_df.empty:
        pw_df.to_csv(out_dir / "pdac16_calibrated_pathways_raw.tsv", sep="\t", index=False)

    # 5. Per-sample integrated clinical summary (QC, MAGs, MICOM community growth, Virome)
    sample_rows = []
    for sid, grp, coh in SAMPLE_METADATA:
        # Check sample CheckM2
        cm2_matches = sorted(pdac_dir.glob(f"auto/quality/{sid}*.batch_checkm2.tsv"))
        n_sample_bins = hq_sample_bins = 0
        for cp in cm2_matches:
            cdf = pd.read_csv(cp, sep="\t")
            n_sample_bins += len(cdf)
            hq_sample_bins += int(((cdf["Completeness"] >= 90) & (cdf["Contamination"] <= 5)).sum())

        # Virome counts (geNomad + CheckV quality tiers + vRhyme/PHAMB status & FASTAs)
        genomad_viruses = sum(count_nonempty_data_rows(p) for p in pdac_dir.glob(f"v1_genomad/{sid}*_virus_summary.tsv"))
        genomad_plasmids = sum(count_nonempty_data_rows(p) for p in pdac_dir.glob(f"v1_genomad/{sid}*_plasmid_summary.tsv"))
        checkv_rows = 0
        checkv_hq_complete = 0
        for cp in pdac_dir.glob(f"v1_viral_qc_host/{sid}*_checkv_quality.tsv"):
            cv_df = pd.read_csv(cp, sep="\t")
            checkv_rows += len(cv_df)
            if "checkv_quality" in cv_df.columns:
                checkv_hq_complete += int(cv_df["checkv_quality"].astype(str).isin(["Complete", "High-quality", "Medium-quality"]).sum())

        vrhyme_bins = 0
        for sp in pdac_dir.glob(f"v1_vrhyme/{sid}*/*_vrhyme_status.tsv"):
            sdf = pd.read_csv(sp, sep="\t")
            if "viral_bins" in sdf.columns and not sdf.empty:
                vrhyme_bins += int(sdf["viral_bins"].fillna(0).sum())
        if vrhyme_bins == 0:
            vrhyme_bins = len([
                p for p in list(pdac_dir.glob(f"v1_vrhyme/{sid}*/vrhyme_bins/*.fa*"))
                if p.stat().st_size > 0
            ])

        phamb_bins = 0
        for sp in pdac_dir.glob(f"v1_phamb/{sid}*/*_phamb_status.tsv"):
            sdf = pd.read_csv(sp, sep="\t")
            if "phamb_viral_bins" in sdf.columns and not sdf.empty:
                phamb_bins += int(sdf["phamb_viral_bins"].fillna(0).sum())
        if phamb_bins == 0:
            phamb_bins = len([
                p for p in list(pdac_dir.glob(f"v1_phamb/{sid}*/phamb_viral_bins/*.fa*"))
                if p.stat().st_size > 0
            ])

        # MICOM sample community growth (abundance-weighted mean growth_rate)
        comm_growth = np.nan
        modeled_pct = np.nan
        n_models_active = 0
        if not gr_df.empty:
            s_gr = gr_df[gr_df["sample_id"].astype(str).str.split("__").str[0] == sid]
            if not s_gr.empty:
                w = s_gr["abundance"].astype(float).values
                g = s_gr["growth_rate"].astype(float).values
                comm_growth = float(np.sum(w * g) / np.sum(w)) if np.sum(w) > 0 else float(np.mean(g))
                n_models_active = len(s_gr)
        if not st_df.empty:
            s_st = st_df[st_df["sample_id"].astype(str).str.split("__").str[0] == sid]
            if not s_st.empty:
                modeled_pct = float(s_st.iloc[0]["modeled_abundance_pct"])

        sample_rows.append({
            "sample_id": sid,
            "group": grp,
            "cohort": coh,
            "sample_bins": n_sample_bins,
            "sample_hq_bins": hq_sample_bins,
            "genomad_viruses": genomad_viruses,
            "genomad_plasmids": genomad_plasmids,
            "checkv_viruses": checkv_rows,
            "checkv_mq_plus": checkv_hq_complete,
            "vrhyme_vbins": vrhyme_bins,
            "phamb_vbins": phamb_bins,
            "micom_models_active": n_models_active,
            "micom_modeled_abundance_pct": round(modeled_pct, 3) if not np.isnan(modeled_pct) else np.nan,
            "micom_community_growth": round(comm_growth, 4) if not np.isnan(comm_growth) else np.nan,
        })

    samp_summary = pd.DataFrame(sample_rows)
    samp_summary.to_csv(out_dir / "pdac16_sample_summary.tsv", sep="\t", index=False)

    # 6. Cohort group-level comparison summary
    stats_rows = []
    for metric in ["sample_bins", "sample_hq_bins", "genomad_viruses", "genomad_plasmids", "checkv_mq_plus", "vrhyme_vbins", "phamb_vbins", "micom_community_growth", "micom_modeled_abundance_pct"]:
        pc_vals = samp_summary[samp_summary["group"] == "PC"][metric].dropna().values
        ctr_vals = samp_summary[samp_summary["group"] == "CTR"][metric].dropna().values
        if len(pc_vals) > 0 and len(ctr_vals) > 0:
            _, pval = mannwhitneyu(pc_vals, ctr_vals, alternative="two-sided") if (np.ptp(pc_vals) > 0 or np.ptp(ctr_vals) > 0) else (0.0, 1.0)
            stats_rows.append({
                "metric": metric,
                "pc_mean": round(float(np.mean(pc_vals)), 4),
                "pc_median": round(float(np.median(pc_vals)), 4),
                "ctr_mean": round(float(np.mean(ctr_vals)), 4),
                "ctr_median": round(float(np.median(ctr_vals)), 4),
                "mwu_p": float(pval),
            })
    pd.DataFrame(stats_rows).to_csv(out_dir / "pdac16_group_comparisons.tsv", sep="\t", index=False)
    print(f"Wrote PDAC-16 analysis outputs to {out_dir}")


if __name__ == "__main__":
    main()
