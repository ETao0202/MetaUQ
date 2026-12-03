#!/usr/bin/env python3
"""Summarize completed Gate 0A runs and produce simulation-only diagnostics.

CheckM2 features in these truth tables are attached using known reference hosts.
The CV results therefore describe oracle-matched inputs. The deployable model
tiers and Gate 0B evaluation require their own prediction-time feature tables.
"""

import os
import sys
from collections import defaultdict
from pathlib import Path

MODEL_THREADS = int(os.environ.get("SLURM_CPUS_PER_TASK", "1"))
os.environ.setdefault("OPENBLAS_NUM_THREADS", str(MODEL_THREADS))
os.environ.setdefault("OMP_NUM_THREADS", str(MODEL_THREADS))

import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import roc_auc_score, average_precision_score, brier_score_loss, log_loss

try:
    import lightgbm as lgb
    HAS_LGB = True
except Exception:
    HAS_LGB = False

ESS_ROOT = sys.argv[1] if len(sys.argv) > 1 else "/fs/ess/PCON0721/Ke_lab/Elias/MetaUQ"
SCRATCH_ROOT = sys.argv[2] if len(sys.argv) > 2 else "/fs/scratch/PCON0721/MetaUQ"

FIG_DIR = os.path.join(ESS_ROOT, "figures")
RES_OUT = os.path.join(ESS_ROOT, "results/phase0_summary")

plt.rcParams.update({
    "font.size": 9,
    "axes.spines.top": False,
    "axes.spines.right": False,
    "pdf.fonttype": 42,
})

# 1. Require evidence for every planned community before publishing a summary.
design_df = pd.read_csv(os.path.join(ESS_ROOT, "benchmark/pilot_community_design.tsv"), sep="\t")
abund_df = pd.read_csv(os.path.join(ESS_ROOT, "benchmark/pilot_community_abundances.tsv"), sep="\t")
pilot_cids = [c for c in design_df["community_id"].tolist() if c != "COMM_00_SMOKE"]
gate0a_dir = Path(ESS_ROOT) / "results/gate0a"
gene_feat_path = Path(ESS_ROOT) / "results/ref_structural_features/ref_gene_features.tsv"
required = [gene_feat_path]
for cid in pilot_cids:
    community_dir = gate0a_dir / cid
    required.extend(community_dir / name for name in (
        "stage_telemetry.tsv", "contigs_vs_ref.blast6.tsv", "bin_count.txt",
    ))
missing = [str(path.relative_to(ESS_ROOT)) for path in required if not path.is_file()]
if not pilot_cids or missing:
    raise SystemExit("Missing Gate 0A inputs: " + (", ".join(missing) or "no pilot communities"))
gene_feat_df = pd.read_csv(gene_feat_path, sep="\t")
expected_genomes = set(abund_df.loc[abund_df["community_id"].isin(pilot_cids), "assembly_accession"])
missing_genes = expected_genomes.difference(gene_feat_df["assembly_accession"])
if missing_genes:
    raise SystemExit(f"Missing reference feature rows for {', '.join(sorted(missing_genes))}")

# 2. Aggregate per-community genome & stage telemetry + BLAST/Bin truth
telem_frames = []
genome_truth_rows = []
gene_truth_frames = []

for cid in pilot_cids:
    community_dir = gate0a_dir / cid
    telemetry = pd.read_csv(community_dir / "stage_telemetry.tsv", sep="\t")
    required_stages = {"simulation", "assembly_megahit", "mapping_contigs", "mapping_ref_truth", "binning_metabat2", "ground_truth_blast"}
    passed_stages = set(telemetry.loc[telemetry["exit_code"] == 0, "stage"])
    if not required_stages.issubset(passed_stages):
        raise SystemExit(f"{cid}: required stages missing or failed: {sorted(required_stages - passed_stages)}")
    telem_frames.append(telemetry)
    blast_path = community_dir / "contigs_vs_ref.blast6.tsv"

    # Load bin assignments (prefer Binette, fallback MetaBAT2)
    work_dir = Path(SCRATCH_ROOT) / "work" / cid
    bins = sorted((work_dir / "refinement/binette/final_bins").glob("*.fa"))
    if not bins:
        bins = sorted((work_dir / "metabat2").glob("*.fa"))
    bin_count = int((community_dir / "bin_count.txt").read_text())
    if len(bins) != bin_count:
        raise SystemExit(f"{cid}: expected {bin_count} bin FASTAs, found {len(bins)}")
    contig_to_bin = {}
    for fasta in bins:
        with fasta.open() as source:
            for line in source:
                if line.startswith(">"):
                    contig_to_bin[line[1:].strip().split()[0]] = fasta.stem

    # Load CheckM2 quality report
    cm2_map = {}
    if bins:
        cm2_path = community_dir / "qc/checkm2/quality_report.tsv"
        if "qc_checkm2" not in passed_stages or not cm2_path.is_file():
            raise SystemExit(f"{cid}: CheckM2 output is required for {bin_count} bins")
        cm2_df = pd.read_csv(cm2_path, sep="\t")
        for _, r in cm2_df.iterrows():
            cm2_map[str(r["Name"])] = (float(r["Completeness"]), float(r["Contamination"]))
        if cm2_map.keys() != {path.stem for path in bins} or not np.isfinite(list(cm2_map.values())).all():
            raise SystemExit(f"{cid}: CheckM2 report has missing bin IDs or invalid scores")

    # Parse BLAST contig-to-reference ground truth (MAG-E >=99% identity, >=95% query cov)
    contig_best_hits = {}
    rep_intervals = {}
    with open(blast_path) as bf:
        for line in bf:
            p = line.rstrip("\n").split("\t")
            if len(p) < 12:
                continue
            qid, sid, pident, aln_len, qlen = p[0], p[1], float(p[2]), int(p[3]), int(p[4])
            sstart, send, bitscore = int(p[8]), int(p[9]), float(p[11])
            if pident < 99.0 or (aln_len / max(qlen, 1)) < 0.95:
                continue
            acc, rep = sid.split("__", 1) if "__" in sid else (sid, sid)
            lo, hi = (sstart, send) if sstart <= send else (send, sstart)
            rep_intervals.setdefault((acc, rep), []).append((lo, hi, qid, qlen))
            prev = contig_best_hits.get(qid)
            if prev is None or bitscore > prev[0]:
                contig_best_hits[qid] = (bitscore, qlen, {acc})
            elif bitscore == prev[0]:
                prev[2].add(acc)

    # Map each bin to its majority true host genome (weighted by contig length)
    bin_host_bp = defaultdict(lambda: defaultdict(int))
    for qid, bname in contig_to_bin.items():
        hit = contig_best_hits.get(qid)
        if hit is not None and len(hit[2]) == 1:
            _, qlen, hosts = hit
            bin_host_bp[bname][next(iter(hosts))] += qlen
    bin_majority_host = {}
    for name, counts in bin_host_bp.items():
        host, aligned_bp = max(counts.items(), key=lambda item: item[1])
        if aligned_bp * 2 > sum(counts.values()):
            bin_majority_host[name] = host
    host_to_best_bin = {}
    for b, acc in bin_majority_host.items():
        comp, cont = cm2_map.get(b, (0.0, 0.0))
        prev = host_to_best_bin.get(acc)
        passes_qc = comp >= 50.0 and cont < 10.0
        if prev is None or (passes_qc, comp, -cont) > (prev[1] >= 50.0 and prev[2] < 10.0, prev[1], -prev[2]):
            host_to_best_bin[acc] = (b, comp, cont)

    sub_ab = abund_df[abund_df["community_id"] == cid]
    for _, gr in sub_ab.iterrows():
        acc = gr["assembly_accession"]
        binfo = host_to_best_bin.get(acc)
        mag_rec = int(binfo is not None and binfo[1] >= 50.0 and binfo[2] < 10.0)
        genome_truth_rows.append({
            "community_id": cid,
            "assembly_accession": acc,
            "species": gr["species"],
            "genome_length_bp": gr["genome_length_bp"],
            "true_seq_rel_abund": gr["true_seq_rel_abund"],
            "true_ge_rel_abund": gr["true_ge_rel_abund"],
            "expected_mean_depth_x": gr["expected_mean_depth_x"],
            "mag_recovered": mag_rec,
            "best_bin_id": binfo[0] if binfo else "NONE",
            "checkm2_completeness": binfo[1] if binfo else 0.0,
            "checkm2_contamination": binfo[2] if binfo else 0.0,
        })

    # Gene-level stage recovery (including UNRECOVERED genomes!)
    if not gene_feat_df.empty:
        comm_accs = set(sub_ab["assembly_accession"])
        ab_lookup = sub_ab.set_index("assembly_accession").to_dict("index")
        sub_genes = gene_feat_df[gene_feat_df["assembly_accession"].isin(comm_accs)].copy()
        asm_hits, bin_hits, host_hits = [], [], []
        for _, g in sub_genes.iterrows():
            acc, rep = g["assembly_accession"], g["replicon_accession"]
            g_lo, g_hi = int(g["start_bp"]), int(g["end_bp"])
            g_len = max(g_hi - g_lo + 1, 1)
            best_cid, best_ov = None, 0
            for c_lo, c_hi, qid, _ in rep_intervals.get((acc, rep), []):
                ov = max(0, min(g_hi, c_hi) - max(g_lo, c_lo) + 1)
                if ov > best_ov:
                    best_ov, best_cid = ov, qid
            is_asm = 1 if (best_ov / g_len) >= 0.80 else 0
            bname = contig_to_bin.get(best_cid) if (is_asm and best_cid) else None
            is_bin = 1 if bname is not None else 0
            is_host = 1 if (is_bin and bin_majority_host.get(bname) == acc) else 0
            asm_hits.append(is_asm)
            bin_hits.append(is_bin)
            host_hits.append(is_host)
        sub_genes["community_id"] = cid
        sub_genes["expected_mean_depth_x"] = [ab_lookup[a]["expected_mean_depth_x"] for a in sub_genes["assembly_accession"]]
        sub_genes["mag_recovered"] = [int(a in host_to_best_bin and host_to_best_bin[a][1] >= 50.0 and host_to_best_bin[a][2] < 10.0) for a in sub_genes["assembly_accession"]]
        sub_genes["mag_completeness_checkm2"] = [host_to_best_bin[a][1] if a in host_to_best_bin else 0.0 for a in sub_genes["assembly_accession"]]
        sub_genes["mag_contamination_checkm2"] = [host_to_best_bin[a][2] if a in host_to_best_bin else 0.0 for a in sub_genes["assembly_accession"]]
        sub_genes["assembly_recovered"] = asm_hits
        sub_genes["binning_recovered"] = bin_hits
        sub_genes["correct_host_assignment"] = host_hits
        gene_truth_frames.append(sub_genes)

os.makedirs(FIG_DIR, exist_ok=True)
os.makedirs(RES_OUT, exist_ok=True)
genome_truth_df = pd.DataFrame(genome_truth_rows)
genome_truth_df.to_csv(os.path.join(RES_OUT, "genome_recovery_truth.tsv"), sep="\t", index=False)

if gene_truth_frames:
    gene_truth_df = pd.concat(gene_truth_frames, ignore_index=True)
    gene_truth_df.to_parquet(os.path.join(RES_OUT, "gene_recovery_truth.parquet"), index=False)
    stage_sum = gene_truth_df.groupby("replicon_type").agg(
        n_genes=("gene_id", "count"),
        assembly_rate=("assembly_recovered", "mean"),
        binning_rate=("binning_recovered", "mean"),
        correct_host_rate=("correct_host_assignment", "mean"),
    ).reset_index()
    stage_sum.to_csv(os.path.join(RES_OUT, "stage_specific_recovery.tsv"), sep="\t", index=False)

    # 3. Diagnostic CV for simulation inputs only. Each split tests its own holdout axis.
    df_m = gene_truth_df.copy()
    df_m["log_depth"] = np.log10(df_m["expected_mean_depth_x"].clip(lower=1e-3))
    df_m["is_plasmid"] = (df_m["replicon_type"] == "plasmid").astype(float)
    df_m["cm2_frac"] = df_m["mag_completeness_checkm2"] / 100.0
    y_all = df_m["correct_host_assignment"].values

    tiers = {
        "TruthMatched_CheckM2": None,
        "Oracle_Logistic": ["mag_recovered", "mag_completeness_checkm2", "mag_contamination_checkm2", "log_depth", "is_plasmid", "gc_content", "length_bp", "repeat_fraction"],
    }
    if HAS_LGB:
        tiers["Oracle_LightGBM"] = tiers["Oracle_Logistic"]

    eval_rows = []
    for split_col in ["community_id", "assembly_accession", "species"]:
        groups = df_m[split_col].unique()
        if len(groups) < 2:
            continue
        for mname, feats in tiers.items():
            oof_pred = np.zeros(len(df_m), dtype=float)
            if feats is None:
                oof_pred = np.clip(df_m["cm2_frac"].values, 1e-4, 1 - 1e-4)
            else:
                X_all = df_m[feats].fillna(0.0).values
                for g in groups:
                    te = (df_m[split_col].values == g)
                    tr = ~te
                    if len(np.unique(y_all[tr])) < 2:
                        oof_pred[te] = y_all[tr].mean()
                        continue
                    if "LightGBM" in mname and HAS_LGB:
                        clf = lgb.LGBMClassifier(n_estimators=100, learning_rate=0.05, num_leaves=15, random_state=42, n_jobs=MODEL_THREADS, verbose=-1)
                    else:
                        clf = LogisticRegression(max_iter=500)
                    clf.fit(X_all[tr], y_all[tr])
                    oof_pred[te] = clf.predict_proba(X_all[te])[:, 1]
            eval_rows.append({
                "split_type": f"Leave-One-{split_col}-Out",
                "evaluation_scope": "simulation_only",
                "model": mname,
                "brier_score": brier_score_loss(y_all, oof_pred),
                "log_loss": log_loss(y_all, np.clip(oof_pred, 1e-6, 1 - 1e-6), labels=[0, 1]),
                "auroc": roc_auc_score(y_all, oof_pred) if len(np.unique(y_all)) > 1 else np.nan,
                "auprc": average_precision_score(y_all, oof_pred) if len(np.unique(y_all)) > 1 else np.nan,
            })
    eval_df = pd.DataFrame(eval_rows)
    eval_df.to_csv(os.path.join(RES_OUT, "metarecbias_cv_metrics.tsv"), sep="\t", index=False)

    # --- Figure P1: Genome recovery vs expected depth ---
    if not genome_truth_df.empty:
        fig, ax = plt.subplots(figsize=(6.5, 4.2))
        ax.scatter(genome_truth_df["expected_mean_depth_x"], genome_truth_df["checkm2_completeness"], alpha=0.65, c=genome_truth_df["mag_recovered"], cmap="coolwarm", edgecolors="none")
        ax.set_xscale("log")
        ax.set_xlabel("Expected Genome Coverage Depth (x, log scale)")
        ax.set_ylabel("Best Recovered MAG CheckM2 Completeness (%)")
        ax.set_title("Figure P1: Gate 0A Genome Recovery vs Sequencing Depth")
        fig.tight_layout()
        fig.savefig(os.path.join(FIG_DIR, "Figure_P1_genome_recovery.pdf"))
        fig.savefig(os.path.join(FIG_DIR, "Figure_P1_genome_recovery.png"), dpi=300)
        plt.close(fig)

    # --- Figure P2: Stage-specific recovery by replicon type ---
    fig, ax = plt.subplots(figsize=(6.5, 4.2))
    x = np.arange(len(stage_sum))
    w = 0.25
    ax.bar(x - w, stage_sum["assembly_rate"], w, label="Assembly")
    ax.bar(x, stage_sum["binning_rate"], w, label="Binning")
    ax.bar(x + w, stage_sum["correct_host_rate"], w, label="Correct Host MAG")
    ax.set_xticks(x)
    ax.set_xticklabels(stage_sum["replicon_type"])
    ax.set_ylim(0, 1.05)
    ax.set_ylabel("True Gene Recovery Rate")
    ax.set_title("Figure P2: Stage-Specific Gene Recovery by Replicon Type")
    ax.legend(frameon=False)
    fig.tight_layout()
    fig.savefig(os.path.join(FIG_DIR, "Figure_P2_stage_recovery.pdf"))
    fig.savefig(os.path.join(FIG_DIR, "Figure_P2_stage_recovery.png"), dpi=300)
    plt.close(fig)

    # --- Figure P3: CheckM2 completeness vs actual gene recovery by replicon ---
    fig, ax = plt.subplots(figsize=(6.5, 4.2))
    for rtype, sub in gene_truth_df.groupby("replicon_type"):
        g_agg = sub.groupby(["community_id", "assembly_accession"]).agg(
            cm2=("mag_completeness_checkm2", "first"),
            rec=("correct_host_assignment", "mean")
        ).reset_index()
        ax.scatter(g_agg["cm2"], g_agg["rec"] * 100.0, alpha=0.6, label=rtype)
    ax.plot([0, 100], [0, 100], "k--", lw=1, label="y = x (Uniform expectation)")
    ax.set_xlabel("CheckM2 Global Completeness (%)")
    ax.set_ylabel("Actual Gene Recovery in Correct Host MAG (%)")
    ax.set_title("Figure P3: CheckM2 Completeness vs Gene Locus Recovery")
    ax.legend(frameon=False)
    fig.tight_layout()
    fig.savefig(os.path.join(FIG_DIR, "Figure_P3_checkm2_vs_func.pdf"))
    fig.savefig(os.path.join(FIG_DIR, "Figure_P3_checkm2_vs_func.png"), dpi=300)
    plt.close(fig)

    # --- Figure P4: MetaRecBias vs Baselines (Brier & AUPRC) ---
    if not eval_df.empty:
        sub_e = eval_df[eval_df["split_type"] == "Leave-One-assembly_accession-Out"]
        if sub_e.empty:
            sub_e = eval_df
        fig, axes = plt.subplots(1, 2, figsize=(9.5, 4.0))
        axes[0].barh(sub_e["model"], sub_e["brier_score"], color="#4C72B0")
        axes[0].set_xlabel("Brier Score (lower is better)")
        axes[0].set_title("Probability Error (Brier)")
        axes[1].barh(sub_e["model"], sub_e["auprc"], color="#55A868")
        axes[1].set_xlabel("AUPRC (higher is better)")
        axes[1].set_title("Discrimination (AUPRC)")
        fig.suptitle("Figure P4: Oracle and truth-matched CheckM2 (Leave-One-Genome-Out)")
        fig.tight_layout()
        fig.savefig(os.path.join(FIG_DIR, "Figure_P4_metarecbias_eval.pdf"))
        fig.savefig(os.path.join(FIG_DIR, "Figure_P4_metarecbias_eval.png"), dpi=300)
        plt.close(fig)

# --- Figure P6: Runtime & Peak Memory across stages ---
if telem_frames:
    telem_df = pd.concat(telem_frames, ignore_index=True)
    telem_df.to_csv(os.path.join(RES_OUT, "all_stage_telemetry.tsv"), sep="\t", index=False)
    t_agg = telem_df.groupby("stage").agg(mean_sec=("runtime_sec", "mean"), max_rss_gb=("peak_rss_kb", lambda s: pd.to_numeric(s, errors="coerce").max() / 1e6)).reset_index()
    fig, axes = plt.subplots(1, 2, figsize=(9.5, 4.0))
    axes[0].barh(t_agg["stage"], t_agg["mean_sec"] / 60.0, color="#8172B2")
    axes[0].set_xlabel("Mean Wall-Clock Time (minutes)")
    axes[1].barh(t_agg["stage"], t_agg["max_rss_gb"].fillna(0), color="#C44E52")
    axes[1].set_xlabel("Peak Resident Memory (GB)")
    fig.suptitle("Figure P6: Real OSC Runtime & Peak Memory by Pipeline Stage")
    fig.tight_layout()
    fig.savefig(os.path.join(FIG_DIR, "Figure_P6_resource_overhead.pdf"))
    fig.savefig(os.path.join(FIG_DIR, "Figure_P6_resource_overhead.png"), dpi=300)
    plt.close(fig)

print("Gate 0A simulation diagnostics completed.")
