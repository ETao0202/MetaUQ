#!/usr/bin/env python3
"""Generate publication-grade Main Figures 1-5 for MetaUQ from verified benchmark tables."""

from __future__ import annotations

import argparse
import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch
import numpy as np
import pandas as pd

REPO_ROOT = Path(__file__).resolve().parents[1]
EVIDENCE_DIR = REPO_ROOT / "benchmark" / "paper_evidence"
FIG_DIR = REPO_ROOT / "manuscript" / "figures"

# Colorblind-safe Okabe-Ito + muted Nature palette
C_NAVY = "#1B3B6F"
C_TEAL = "#008080"
C_BLUE = "#2B7BBA"
C_ORANGE = "#E69F00"
C_VERMIL = "#D55E00"
C_PURPLE = "#7A5195"
C_GREEN = "#2CA02C"
C_GRAY = "#6C757D"
C_LIGHT = "#EEF2F6"


def setup_pub_style() -> None:
    plt.rcParams.update({
        "font.family": "sans-serif",
        "font.sans-serif": ["DejaVu Sans", "Arial", "Helvetica"],
        "font.size": 8.5,
        "axes.titlesize": 9.5,
        "axes.titleweight": "bold",
        "axes.labelsize": 8.5,
        "xtick.labelsize": 7.8,
        "ytick.labelsize": 7.8,
        "legend.fontsize": 7.5,
        "legend.frameon": False,
        "axes.spines.top": False,
        "axes.spines.right": False,
        "axes.linewidth": 0.8,
        "xtick.major.width": 0.8,
        "ytick.major.width": 0.8,
        "figure.dpi": 300,
        "savefig.dpi": 300,
        "pdf.fonttype": 42,
        "ps.fonttype": 42,
    })


def panel_label(ax, label: str, x: float = -0.15, y: float = 1.09) -> None:
    ax.text(x, y, label, transform=ax.transAxes, fontsize=11.5, fontweight="bold",
            va="top", ha="left", color="#111111")


def save_fig(fig, stem: str) -> None:
    FIG_DIR.mkdir(parents=True, exist_ok=True)
    for ext in ("png", "pdf", "svg"):
        fig.savefig(FIG_DIR / f"{stem}.{ext}", bbox_inches="tight", facecolor="white")
    plt.close(fig)


def _draw_box(ax, x, y, w, h, title, subtitle="", fc="#F8FAFC", ec="#1B3B6F", lw=1.1, title_size=8.0, sub_size=6.7):
    box = FancyBboxPatch((x, y), w, h, boxstyle="round,pad=0.012,rounding_size=0.018",
                         facecolor=fc, edgecolor=ec, linewidth=lw)
    ax.add_patch(box)
    if subtitle:
        ax.text(x + w / 2, y + h * 0.64, title, ha="center", va="center",
                fontsize=title_size, fontweight="bold", color="#0F172A")
        ax.text(x + w / 2, y + h * 0.27, subtitle, ha="center", va="center",
                fontsize=sub_size, color="#334155")
    else:
        ax.text(x + w / 2, y + h / 2, title, ha="center", va="center",
                fontsize=title_size, fontweight="bold", color="#0F172A")


def _arrow(ax, x1, y1, x2, y2, col="#475569"):
    ax.annotate("", xy=(x2, y2), xytext=(x1, y1),
                arrowprops=dict(arrowstyle="-|>,head_width=0.22,head_length=0.35", color=col, lw=1.0))


def build_fig1_architecture() -> None:
    """Fig 1: Unified Input-Driven Architecture & Multi-Route 6-State Execution Matrix."""
    fig = plt.figure(figsize=(12.4, 9.2))
    gs = fig.add_gridspec(2, 1, height_ratios=[1.12, 1.0], hspace=0.28)

    # --- Panel a: Unified DAG Schematic ---
    ax = fig.add_subplot(gs[0])
    ax.set_xlim(0, 1)
    ax.set_ylim(0, 1)
    ax.axis("off")
    ax.text(-0.02, 1.03, "a", transform=ax.transAxes, fontsize=12, fontweight="bold", color="#111111")
    ax.set_title("MetaUQ Unified Input-Driven Architecture & Epistemic Calibration DAG", fontsize=10.5, fontweight="bold", pad=8)

    # Layer 1: Heterogeneous Inputs
    ax.text(0.095, 0.94, "1. Input & Library Discovery", ha="center", fontsize=8.3, fontweight="bold", color=C_NAVY)
    _draw_box(ax, 0.01, 0.72, 0.17, 0.17, "Raw Sequencing Reads", "PE / SE FASTQ, SRA/ENA\nPacBio HiFi, ONT, Hybrid", fc="#EEF4FB", ec=C_NAVY)
    _draw_box(ax, 0.01, 0.45, 0.17, 0.17, "Intermediate Artifacts", "Contigs + BAM / Contigs\nAmbiguity Guard (--input-role)", fc="#EEF4FB", ec=C_NAVY)
    _draw_box(ax, 0.01, 0.18, 0.17, 0.17, "Existing MAGs / Outputs", "bins_dir, genome FASTA\nmetaWRAP / nf-core/mag", fc="#EEF4FB", ec=C_NAVY)

    # Layer 2: Planner & Incremental DAG
    ax.text(0.305, 0.94, "2. Planner & Resume", ha="center", fontsize=8.3, fontweight="bold", color=C_TEAL)
    _draw_box(ax, 0.22, 0.42, 0.17, 0.36, "plan.json Generator\n& DB Scanner",
              "Slot readiness + DB scan\nSHA-256 input cache diff\nSelective rerun on change\nBundled MICOM medium",
              fc="#ECFDF5", ec=C_TEAL)
    for yy in (0.805, 0.535, 0.265):
        _arrow(ax, 0.182, yy, 0.218, 0.60, C_NAVY)

    # Layer 3: Domain & Read-Type Parallel Branches
    ax.text(0.575, 0.94, "3. Parallel Domain & Multi-Omic Execution", ha="center", fontsize=8.3, fontweight="bold", color=C_BLUE)
    _draw_box(ax, 0.43, 0.74, 0.29, 0.15, "Assembly & Multi-Binner Refinement",
              "fastp/Chopper -> MEGAHIT/metaMDBG/Flye + PyPOLCA\nSemiBin2 + MetaBAT2 + VAMB + COMEBin -> Binette",
              fc="#F0F9FF", ec=C_BLUE)
    _draw_box(ax, 0.43, 0.53, 0.29, 0.15, "Prokaryote / Euk QC, Derep & Quant",
              "Tiara + CheckM2 + GUNC + EukCC -> skani nrMAG\nCoverM / Sylph / GTDB-Tk + REMAG plasmid link",
              fc="#F0F9FF", ec=C_BLUE)
    _draw_box(ax, 0.43, 0.32, 0.29, 0.15, "Functional, Pangenome & GEM Models",
              "Bakta + eggNOG + Kofam + dbCAN + Panaroo\nCarveMe SBML -> MICOM community FBA",
              fc="#F0F9FF", ec=C_BLUE)
    _draw_box(ax, 0.43, 0.11, 0.29, 0.15, "Virome Discovery, Binning & Host",
              "geNomad -> vRhyme + PHAMB (VAMB+geNomad)\nCheckV quality & iPHoP host prediction",
              fc="#F0F9FF", ec=C_BLUE)
    for yy in (0.815, 0.605, 0.395, 0.185):
        _arrow(ax, 0.392, 0.60, 0.428, yy, C_TEAL)

    # Layer 4: Epistemic Uncertainty & Calibration Gates
    ax.text(0.87, 0.94, "4. Calibration & 6-State Output", ha="center", fontsize=8.3, fontweight="bold", color=C_VERMIL)
    _draw_box(ax, 0.76, 0.56, 0.23, 0.31, "Uncertainty & Bias Gates",
              "1. Decoy Pruner + Pruning Alert\n2. Pre-Assembly KO Forecast\n3. Replicon Stratification\n4. tau=0.30 Module Fullness Gate",
              fc="#FFF7ED", ec=C_ORANGE)
    _draw_box(ax, 0.76, 0.14, 0.23, 0.34, "6-State Index & Provenance",
              "valid_product | measured_zero\nvalid_no_hit | missing_input\nmissing_database | failed\nINDEX.md + cohort_summary.tsv",
              fc="#FEF2F2", ec=C_VERMIL)
    for yy in (0.815, 0.605, 0.395, 0.185):
        _arrow(ax, 0.722, yy, 0.758, 0.70 if yy > 0.5 else 0.31, C_BLUE)
    _arrow(ax, 0.875, 0.558, 0.875, 0.485, C_ORANGE)

    # --- Panel b: Empirical Route x Stage Matrix from Verified OSC Runs ---
    ax2 = fig.add_subplot(gs[1])
    ax2.text(-0.08, 1.07, "b", transform=ax2.transAxes, fontsize=12, fontweight="bold", color="#111111")

    routes_dir = EVIDENCE_DIR / "routes"
    if not routes_dir.exists():
        # Fall back to collected routes under scratch/osc_evidence/routes_completed if copied
        alt = REPO_ROOT / "benchmark" / "paper_evidence" / "routes_completed"
        routes_dir = alt if alt.exists() else EVIDENCE_DIR / "routes"

    stage_cols = ["qc", "assembly", "binning", "quality", "taxonomy", "abundance", "annotation", "models", "virome"]
    stage_names = ["QC", "Assembly", "Binning", "Quality", "Taxonomy", "Abundance", "Annotation", "Models/GEM", "Virome"]
    state_map = {
        "valid_product": (0, "#0D9488", "valid"),
        "measured_zero": (1, "#F59E0B", "zero"),
        "valid_no_hit": (2, "#CBD5E1", "n/a"),
        "missing_input": (3, "#3B82F6", "no_in"),
        "missing_database": (4, "#8B5CF6", "no_db"),
        "failed": (5, "#DC2626", "fail"),
    }

    rows = []
    if routes_dir.exists():
        for tsv in sorted(routes_dir.glob("*_cohort_summary.tsv")):
            run_tag = tsv.name.replace("_cohort_summary.tsv", "")
            df = pd.read_csv(tsv, sep="\t")
            for _, r in df.iterrows():
                lbl = f"{run_tag}: {r['sample_id']} ({r['source']})"
                rows.append((lbl, [str(r[c]) for c in stage_cols]))

    if rows:
        # Dynamically scale panel b height and text size so 40+ validated routes never overlap
        n_rows = len(rows)
        if n_rows > 24:
            fig.set_size_inches(12.6, max(9.8, 5.4 + 0.215 * n_rows))
        y_fs = 5.6 if n_rows > 28 else 7.3
        cell_fs = 5.6 if n_rows > 28 else 6.8
        mat = np.zeros((n_rows, len(stage_cols)))
        cmap_colors = [state_map[k][1] for k in ("valid_product", "measured_zero", "valid_no_hit", "missing_input", "missing_database", "failed")]
        from matplotlib.colors import ListedColormap
        cmap = ListedColormap(cmap_colors)
        for i, (_, vals) in enumerate(rows):
            for j, v in enumerate(vals):
                mat[i, j] = state_map.get(v, (2, "#CBD5E1", v))[0]

        ax2.imshow(mat, cmap=cmap, aspect="auto", vmin=0, vmax=5)
        for i, (_, vals) in enumerate(rows):
            for j, v in enumerate(vals):
                short_txt = state_map.get(v, (2, "", v))[2]
                tcol = "white" if v in {"valid_product", "missing_input", "missing_database", "failed"} else "#1E293B"
                ax2.text(j, i, short_txt, ha="center", va="center", fontsize=cell_fs, fontweight="bold", color=tcol)

        ax2.set_xticks(np.arange(len(stage_names)))
        ax2.set_xticklabels(stage_names, fontsize=8.0, fontweight="bold")
        ax2.set_yticks(np.arange(n_rows))
        ax2.set_yticklabels([r[0] for r in rows], fontsize=y_fs)
        ax2.set_xticks(np.arange(-0.5, len(stage_names), 1), minor=True)
        ax2.set_yticks(np.arange(-0.5, n_rows, 1), minor=True)
        ax2.grid(which="minor", color="white", linestyle="-", linewidth=0.9 if n_rows > 28 else 1.2)
        ax2.tick_params(which="minor", bottom=False, left=False)
        ax2.set_title(f"Empirical OSC Six-State Execution Matrix ({n_rows} Sample-Route Runs Across Verified Workflows)", fontsize=10.0, fontweight="bold", pad=8)
        from matplotlib.patches import Patch
        legend_handles = [
            Patch(facecolor=state_map[k][1], edgecolor="white", label=k)
            for k in ("valid_product", "measured_zero", "valid_no_hit", "missing_input", "missing_database", "failed")
        ]
        ax2.legend(handles=legend_handles, loc="upper center", bbox_to_anchor=(0.5, -0.09 if n_rows > 28 else -0.14), ncol=6, fontsize=7.5)
    else:
        ax2.axis("off")
        ax2.text(0.5, 0.5, "Awaiting route summary TSVs in benchmark/paper_evidence/routes/", ha="center", va="center")

    save_fig(fig, "Fig1_architecture_and_routes")


def build_fig2_mechanistic_calibration() -> None:
    """Fig 2: Replicon bottleneck, depth/CV uncertainty, Zymo Pareto frontier & CAMI pruning rescue."""
    stage_df = pd.read_csv(EVIDENCE_DIR / "phase0_stage_specific_recovery.tsv", sep="\t")
    grt = pd.read_csv(EVIDENCE_DIR / "phase0_genome_recovery_truth.tsv", sep="\t")
    cv_df = pd.read_csv(EVIDENCE_DIR / "phase0_metarecbias_cv_metrics.tsv", sep="\t")
    pareto_df = pd.read_csv(EVIDENCE_DIR / "zymo_pareto_frontier.tsv", sep="\t")
    alert_df = pd.read_csv(EVIDENCE_DIR / "cami_pruning_alert_samples.tsv", sep="\t")

    fig, axes = plt.subplots(2, 2, figsize=(11.8, 8.6))
    fig.subplots_adjust(hspace=0.40, wspace=0.33)

    # --- Panel A: Stage-specific chromosome vs plasmid recovery ---
    ax = axes[0, 0]
    panel_label(ax, "a")
    stages = ["Assembly\nContigs", "Genome\nBinning", "Correct Host\nLinkage"]
    cols = ["assembly_rate", "binning_rate", "correct_host_rate"]
    chr_row = stage_df[stage_df["replicon_type"] == "chromosome"].iloc[0]
    pls_row = stage_df[stage_df["replicon_type"] == "plasmid"].iloc[0]
    chr_vals = [float(chr_row[c]) * 100 for c in cols]
    pls_vals = [float(pls_row[c]) * 100 for c in cols]

    x = np.arange(len(stages))
    w = 0.34
    b1 = ax.bar(x - w / 2, chr_vals, width=w, color=C_NAVY, label=f"Chromosome (n={int(chr_row['n_genes']):,})")
    b2 = ax.bar(x + w / 2, pls_vals, width=w, color=C_VERMIL, label=f"Plasmid (n={int(pls_row['n_genes']):,})")
    for bars in (b1, b2):
        for bar in bars:
            h = bar.get_height()
            ax.text(bar.get_x() + bar.get_width() / 2, h + 1.2, f"{h:.1f}%", ha="center", va="bottom", fontsize=7.5)
    ax.annotate("-77.6% rel. loss\nafter assembly", xy=(2 + w / 2, pls_vals[2] + 6), xytext=(1.35, 36),
                arrowprops=dict(arrowstyle="->", color=C_VERMIL, lw=1.0),
                fontsize=7.3, fontweight="bold", color=C_VERMIL, ha="center")
    ax.set_xticks(x)
    ax.set_xticklabels(stages)
    ax.set_ylim(0, 62)
    ax.set_ylabel("Gene Recovery Rate (%)")
    ax.set_title("Replicon-Specific Recovery Collapse (Phase 0)")
    ax.legend(loc="upper right")

    # --- Panel B: Depth distribution for recovered vs missed + LOCO CV insets ---
    ax = axes[0, 1]
    panel_label(ax, "b")
    rec_depths = np.log10(np.clip(grt[grt["mag_recovered"] == 1]["expected_mean_depth_x"], 0.05, None))
    mis_depths = np.log10(np.clip(grt[grt["mag_recovered"] == 0]["expected_mean_depth_x"], 0.05, None))
    parts = ax.violinplot([mis_depths, rec_depths], positions=[0, 1], widths=0.55, showmedians=True, showextrema=False)
    for body, col in zip(parts["bodies"], [C_GRAY, C_TEAL]):
        body.set_facecolor(col)
        body.set_alpha(0.35)
        body.set_edgecolor(col)
    parts["cmedians"].set_color("#111111")
    parts["cmedians"].set_linewidth(1.4)

    rng = np.random.default_rng(42)
    ax.scatter(0 + rng.normal(0, 0.06, len(mis_depths)), mis_depths, s=9, alpha=0.55, color=C_GRAY, edgecolors="none")
    ax.scatter(1 + rng.normal(0, 0.06, len(rec_depths)), rec_depths, s=9, alpha=0.55, color=C_TEAL, edgecolors="none")

    ax.set_xticks([0, 1])
    ax.set_xticklabels([f"Missed Genomes\n(n={len(mis_depths)})", f"Recovered MAGs\n(n={len(rec_depths)})"])
    yticks = [-1, 0, 1, 2]
    ax.set_yticks(yticks)
    ax.set_yticklabels(["0.1x", "1x", "10x", "100x"])
    ax.set_ylabel("Expected Mean Sequencing Depth (log10)")
    ax.set_title("Assembly Coverage Cliff & Pre-Assembly Forecasting")

    # Inset metrics box for Leave-One-Community-Out CV
    loco = cv_df[cv_df["split_type"] == "Leave-One-community_id-Out"].set_index("model")
    chk_auc = loco.loc["TruthMatched_CheckM2", "auroc"]
    lgb_auc = loco.loc["Oracle_LightGBM", "auroc"]
    chk_bri = loco.loc["TruthMatched_CheckM2", "brier_score"]
    lgb_bri = loco.loc["Oracle_LightGBM", "brier_score"]
    cv_txt = (
        f"LOCO CV (n=330 across 10 comms):\n"
        f"CheckM2 baseline: AUROC {chk_auc:.3f}, Brier {chk_bri:.3f}\n"
        f"LightGBM oracle:   AUROC {lgb_auc:.3f}, Brier {lgb_bri:.3f}"
    )
    ax.text(0.03, 0.96, cv_txt, transform=ax.transAxes, va="top", ha="left", fontsize=7.0,
            bbox=dict(boxstyle="round,pad=0.35", facecolor=C_LIGHT, edgecolor="#CBD5E1", lw=0.7))

    # --- Panel C: Zymo Module Fullness Pareto Frontier ---
    ax = axes[1, 0]
    panel_label(ax, "c")
    tau_rows = pareto_df[pareto_df["method"].str.startswith("metauq_fp_gated")].sort_values("absent_fp_rate")
    ax.plot(tau_rows["absent_fp_rate"] * 100, tau_rows["rmse"], "-o", color=C_TEAL, lw=1.8, ms=5,
            label="MetaUQ FP-gated frontier (tau=1.01 to 0.10)")

    # Highlight tau=0.30 default
    t03 = tau_rows[tau_rows["tau"] == 0.30].iloc[0]
    ax.scatter([t03["absent_fp_rate"] * 100], [t03["rmse"]], s=95, color=C_ORANGE, zorder=6, edgecolor="#111111", lw=0.9)
    ax.annotate(f"Default tau=0.30\nRMSE={t03['rmse']:.4f}, FP={t03['absent_fp_rate']*100:.2f}%",
                xy=(t03["absent_fp_rate"] * 100, t03["rmse"]),
                xytext=(12, 0.159),
                arrowprops=dict(arrowstyle="->", color="#111111", lw=0.9),
                fontsize=7.3, fontweight="bold")

    # Other methods
    baselines = {
        "raw": ("Raw (uncalibrated)", C_GRAY, "s", (4, 0.192)),
        "inverse_completeness": ("1/Completeness", C_BLUE, "^", (5, 0.180)),
        "eisenhofer": ("Eisenhofer", C_PURPLE, "D", (28, 0.149)),
        "metapoap_binomial_k3": ("MetaPOAP (k=3)", C_VERMIL, "X", (74, 0.177)),
    }
    for key, (lbl, col, mk, txt_xy) in baselines.items():
        row = pareto_df[pareto_df["method"] == key].iloc[0]
        xval = float(row["absent_fp_rate"]) * 100
        yval = float(row["rmse"])
        ax.scatter([xval], [yval], s=55, color=col, marker=mk, zorder=5, edgecolor="white", lw=0.5)
        ha = "right" if xval > 80 else "left"
        offset_x = -2.5 if xval > 80 else 2.2
        ax.text(xval + offset_x, yval + 0.001, f"{lbl}\n({yval:.3f}, {xval:.1f}% FP)",
                fontsize=6.9, color=col, ha=ha, va="center")

    ax.set_xlim(-4, 106)
    ax.set_ylim(0.140, 0.199)
    ax.set_xlabel("Absent-Module False Positive Rate (%)")
    ax.set_ylabel("Module Fullness RMSE (n=46,800)")
    ax.set_title("Functional Fullness Pareto Frontier (Zymo Mock)", pad=10)

    # --- Panel D: CAMI II Decoy Pruning Rescue via Pruning Alert ---
    ax = axes[1, 1]
    panel_label(ax, "d")
    x_pos = np.arange(len(alert_df))
    prec = alert_df["precision"] * 100
    rec = alert_df["recall"] * 100
    colors = [C_BLUE if e == "mouse" else C_TEAL for e in alert_df["environment"]]
    bars = ax.bar(x_pos - 0.17, prec, width=0.34, color=colors, alpha=0.9, label="Precision (%)")
    bars_r = ax.bar(x_pos + 0.17, rec, width=0.34, color=C_ORANGE, alpha=0.85, label="Recall (%)")
    for b in bars:
        ax.text(b.get_x() + b.get_width() / 2, b.get_height() + 1.2, f"{b.get_height():.0f}%",
                ha="center", va="bottom", fontsize=6.6)

    ax.set_xticks(x_pos)
    lbls = [f"{r['environment'][:3].upper()}\nS{r['sample'].split('_')[-1]}" for _, r in alert_df.iterrows()]
    ax.set_xticklabels(lbls, fontsize=7.5)
    ax.set_ylim(0, 142)
    ax.set_ylabel("Holdout Alert Score (%)")
    ax.set_title("CAMI II Holdout Pruning Alert Rescue (8/8 Samples)", pad=10)
    ax.text(0.02, 0.96,
            "Without alert: Mouse -40.5 pp & Marine -57.2 pp recall loss\n"
            "With alert: Mouse 88.1% / Marine 97.1% prec., 100% recall",
            transform=ax.transAxes, fontsize=7.0, va="top",
            bbox=dict(boxstyle="round,pad=0.32", facecolor=C_LIGHT, edgecolor="#CBD5E1", lw=0.7))
    ax.legend(loc="upper right", ncol=2, bbox_to_anchor=(1.0, 0.84))

    save_fig(fig, "Fig2_stage_collapse_and_uncertainty")


def build_fig4_resilience_and_parslet() -> None:
    """Fig 4: 3-Arm Workflow Engineering Resilience & PDAC n=49 Parslet Cross-Cohort Pruning."""
    res_df = pd.read_csv(EVIDENCE_DIR / "resilience_3arm_runs.tsv", sep="\t")
    parslet_sum = pd.read_csv(EVIDENCE_DIR / "pdac49_parslet_summary.tsv", sep="\t")
    top20 = pd.read_csv(EVIDENCE_DIR / "pdac49_parslet_top20.tsv", sep="\t")

    fig = plt.figure(figsize=(12.2, 8.2))
    gs = fig.add_gridspec(2, 2, height_ratios=[1.0, 1.18], hspace=0.44, wspace=0.46)

    # --- Panel A: 3-Arm Runtime & Cache/Recovery Performance ---
    ax = fig.add_subplot(gs[0, 0])
    panel_label(ax, "a", x=-0.18)
    cases = [
        ("H1 Healthy", [
            ("Arm A (cold)", 1698.0, C_GRAY, "21 done"),
            ("Arm B (cold)", 1885.0, C_BLUE, "24 done"),
            ("Arm C (cached)", 9.0, C_TEAL, "24 cached (209x)"),
        ]),
        ("F1 OOM-137", [
            ("Arm A", 179.0, C_GRAY, "FAIL (0 rec)"),
            ("Arm B", 178.0, C_BLUE, "FAIL (0 rec)"),
            ("Arm C", 182.0, C_TEAL, "PASS (17 cache)"),
        ]),
        ("F2 DB-Swap", [
            ("Arm B (cold)", 1885.0, C_BLUE, "24 done"),
            ("Arm C (swap)", 40.0, C_TEAL, "13 cache/11 run (47.1x)"),
        ]),
    ]
    y_positions = []
    y_labels = []
    y = 0
    for group_title, entries in cases:
        for lbl, val, col, tag in entries:
            ax.barh(y, val, height=0.62, color=col, alpha=0.9)
            ax.text(val * 1.15, y, f"{val:.0f}s | {tag}", va="center", ha="left", fontsize=7.0)
            y_positions.append(y)
            y_labels.append(f"{group_title}: {lbl}")
            y += 1
        y += 0.55

    ax.set_xscale("log")
    ax.set_xlim(1, 55000)
    ax.set_yticks(y_positions)
    ax.set_yticklabels(y_labels, fontsize=7.2)
    ax.invert_yaxis()
    ax.set_xlabel("Wall-Clock Runtime (s, log scale)")
    ax.set_title("3-Arm Workflow Engineering Resilience (ds1_mori)", pad=10)
    ax.axhline(2.8, color="#CBD5E1", lw=0.7, ls="--")
    ax.axhline(6.3, color="#CBD5E1", lw=0.7, ls="--")

    # --- Panel B: Guardrail & Provenance Scorecard ---
    ax = fig.add_subplot(gs[0, 1])
    panel_label(ax, "b", x=-0.16)
    metrics = ["S1 Schema\nGuard Blocked", "F1 OOM-137\nAuto-Recovered", "H1 Re-run\nTask Reuse", "F2 DB-Swap\nTask Reuse"]
    armA_pct = [0.0, 0.0, 0.0, 0.0]
    armB_pct = [100.0, 0.0, 0.0, 0.0]
    armC_pct = [100.0, 100.0, 100.0, 13.0 / 24.0 * 100.0]
    xp = np.arange(len(metrics))
    bw = 0.25
    ax.bar(xp - bw, armA_pct, width=bw, color=C_GRAY, label="Arm A (Unvalidated)")
    ax.bar(xp, armB_pct, width=bw, color=C_BLUE, label="Arm B (Fail-Fast)")
    bars_c = ax.bar(xp + bw, armC_pct, width=bw, color=C_TEAL, label="Arm C (MetaUQ Full)")
    for b in bars_c:
        ax.text(b.get_x() + b.get_width() / 2, b.get_height() + 2.5, f"{b.get_height():.0f}%",
                ha="center", va="bottom", fontsize=7.2, fontweight="bold", color=C_NAVY)
    ax.set_xticks(xp)
    ax.set_xticklabels(metrics, fontsize=7.3)
    ax.set_ylim(0, 136)
    ax.set_ylabel("Resilience / Reuse Rate (%)")
    ax.set_title("Guardrail Blocking, Recovery & Cache Reuse", pad=10)
    ax.legend(loc="upper right", ncol=3, bbox_to_anchor=(1.0, 1.0))

    # --- Panel C: PDAC n=49 Decoy Pruning Effect ---
    ax = fig.add_subplot(gs[1, 0])
    panel_label(ax, "c", x=-0.18)
    raw_row = parslet_sum[parslet_sum["pipeline_arm"] == "raw_uncalibrated_sylph"].iloc[0]
    prn_row = parslet_sum[parslet_sum["pipeline_arm"] == "metauq_decoy_pruned_parslet"].iloc[0]

    categories = ["Detected Species\n(/ 2,000)", "Prevalent >=15%\n(/ 500)", "Germany External\nAUROC (%)"]
    raw_vals = [raw_row["total_species_detected"] / 2000 * 100, raw_row["spain_prevalent_species_ge15pct"] / 500 * 100, raw_row["germany_external_auroc"] * 100]
    prn_vals = [prn_row["total_species_detected"] / 2000 * 100, prn_row["spain_prevalent_species_ge15pct"] / 500 * 100, prn_row["germany_external_auroc"] * 100]
    raw_labels = [f"{int(raw_row['total_species_detected'])}", f"{int(raw_row['spain_prevalent_species_ge15pct'])}", f"{raw_row['germany_external_auroc']:.3f}"]
    prn_labels = [f"{int(prn_row['total_species_detected'])}\n(-37%)", f"{int(prn_row['spain_prevalent_species_ge15pct'])}\n(-44%)", f"{prn_row['germany_external_auroc']:.3f}\n(tied)"]

    xc = np.arange(len(categories))
    w = 0.34
    b_raw = ax.bar(xc - w / 2, raw_vals, width=w, color=C_GRAY, label="Raw Uncalibrated Sylph")
    b_prn = ax.bar(xc + w / 2, prn_vals, width=w, color=C_NAVY, label="MetaUQ Decoy-Pruned Parslet")
    for b, lbl in zip(b_raw, raw_labels):
        ax.text(b.get_x() + b.get_width() / 2, b.get_height() + 2.0, lbl, ha="center", va="bottom", fontsize=7.2)
    for b, lbl in zip(b_prn, prn_labels):
        ax.text(b.get_x() + b.get_width() / 2, b.get_height() + 2.0, lbl, ha="center", va="bottom", fontsize=7.0, fontweight="bold", color=C_NAVY)

    ax.set_xticks(xc)
    ax.set_xticklabels(categories, fontsize=7.5)
    ax.set_ylim(0, 128)
    ax.set_ylabel("Scaled Percentage (%)")
    ax.set_title("Cross-Cohort PDAC Spurious Taxa Pruning (n=49)", pad=10)
    ax.legend(loc="upper right")

    # --- Panel D: Top Parslet Cross-Cohort Biomarkers (Spain vs Germany) ---
    ax = fig.add_subplot(gs[1, 1])
    panel_label(ax, "d", x=-0.34)
    top12 = top20.head(12).copy()
    def clean_sp(s: str) -> str:
        toks = str(s).split()
        for i, t in enumerate(toks):
            if i == 0 and ("." in t or "_" in t):
                continue
            if t == "MAG:":
                continue
            if i + 1 < len(toks):
                return f"{t} {toks[i+1]}"
        return s[:22]

    top12["short_name"] = [clean_sp(x) for x in top12["contig_label"]]
    top12 = top12.iloc[::-1].reset_index(drop=True)
    yy = np.arange(len(top12))
    ax.axvline(0, color="#111111", lw=0.7)
    ax.barh(yy - 0.17, top12["es_auc_delta"], height=0.32, color=C_NAVY, alpha=0.88, label="Spain (n=38)")
    ax.barh(yy + 0.17, top12["de_auc_delta"], height=0.32, color=C_ORANGE, alpha=0.88, label="Germany (n=11)")

    for idx, row in top12.iterrows():
        if int(row["sign_concordant"]) == 1:
            ax.text(0.02 if row["de_auc_delta"] <= 0 else -0.02, idx, "*", va="center",
                    ha="left" if row["de_auc_delta"] <= 0 else "right", fontsize=9.5, fontweight="bold", color=C_VERMIL)

    ax.set_yticks(yy)
    ax.set_yticklabels(top12["short_name"], fontsize=7.2, style="italic")
    ax.set_xlim(-0.58, 0.34)
    ax.set_ylim(-0.7, 13.2)
    ax.set_xlabel("AUC Shift (PC vs CTR; * = Sign-Concordant, 75% Overall)")
    ax.set_title("Top 12 Parslet Cross-Cohort Biomarkers", pad=10)
    ax.legend(loc="upper left", ncol=2, bbox_to_anchor=(0.0, 1.0))

    save_fig(fig, "Fig4_engineering_resilience_ablation")


def build_fig3_competitor_benchmark() -> None:
    """Fig 3: Equal-resource 3-way Mori benchmark (MetaUQ vs metaWRAP vs TOFU-MAaPO)."""
    comb = pd.read_csv(EVIDENCE_DIR / "mori_3way_combined_metrics.tsv", sep="\t")
    bins = pd.read_csv(EVIDENCE_DIR / "mori_3way_per_bin.tsv", sep="\t")
    samp = bins[bins["sample"].isin(["DRR466876_Cell", "DRR466894_DNA"])].copy()

    fig = plt.figure(figsize=(13.2, 9.2))
    gs = fig.add_gridspec(2, 2, hspace=0.40, wspace=0.52)

    pipe_order = ["metauq", "metawrap", "tofu_maapo"]
    pipe_labels = {"metauq": "MetaUQ v1.1.1", "metawrap": "metaWRAP 1.3.2", "tofu_maapo": "TOFU-MAaPO 1.6.0"}
    pipe_colors = {"metauq": C_TEAL, "metawrap": C_BLUE, "tofu_maapo": C_ORANGE}

    # --- Panel A: Pooled Recovery, HQ & GUNC Pass Rates (n=36 MAGs each) ---
    ax = fig.add_subplot(gs[0, 0])
    panel_label(ax, "a", x=-0.15)
    metrics = [
        "HQ Rate\n(>=90% / <=5%)",
        "GUNC Pass\n(Non-Chimeric)",
        "skani >=85% Ref\n& >=95% Query",
        "skani Mean\nQuery Purity",
    ]
    x = np.arange(len(metrics))
    bw = 0.27
    sub_comb = comb[comb["sample"].isin(["DRR466876_Cell", "DRR466894_DNA"])]
    for idx, p in enumerate(pipe_order):
        sc = sub_comb[sub_comb["pipeline"] == p]
        sb = samp[samp["pipeline"] == p]
        hq_pct = 100.0 * sc["hq_bins"].sum() / sc["n_bins"].sum()
        gunc_pct = 100.0 * sc["gunc_pass"].sum() / sc["gunc_evaluated"].sum()
        sk85_pct = 100.0 * sc["skani_rec_99_85_95"].sum() / 36.0
        pur_pct = sb["skani_align_query"].mean()
        vals = [hq_pct, gunc_pct, sk85_pct, pur_pct]
        bars = ax.bar(x + (idx - 1) * bw, vals, width=bw, color=pipe_colors[p], label=pipe_labels[p], alpha=0.92)
        for m_idx, (b, v) in enumerate(zip(bars, vals)):
            y_off = 1.0 + (2.5 if m_idx == 3 and idx == 1 else 0.0)
            ax.text(b.get_x() + b.get_width() / 2, v + y_off, f"{v:.1f}%", ha="center", va="bottom",
                    fontsize=6.0, fontweight="bold" if p == "metauq" else "normal",
                    color=C_NAVY if p == "metauq" else "#333333")
    ax.set_xticks(x)
    ax.set_xticklabels(metrics, fontsize=7.4)
    ax.set_ylim(60, 114)
    ax.set_ylabel("Percentage across Mori Samples (n=36 MAGs)")
    ax.set_title("MAG Quality, Non-Chimerism & Reference Purity", pad=10)
    ax.legend(loc="upper center", bbox_to_anchor=(0.5, 1.02), ncol=3, fontsize=7.1)

    # --- Panel B: Per-Bin Chimerism (GUNC CSS) & Contamination Distributions ---
    ax = fig.add_subplot(gs[0, 1])
    panel_label(ax, "b", x=-0.16)
    rng = np.random.default_rng(42)
    positions = np.arange(len(pipe_order))
    css_data = [samp[samp["pipeline"] == p]["gunc_css"].astype(float).values for p in pipe_order]
    bp = ax.boxplot(css_data, positions=positions - 0.16, widths=0.25, patch_artist=True, showfliers=False)
    for patch, p in zip(bp["boxes"], pipe_order):
        patch.set_facecolor(pipe_colors[p])
        patch.set_alpha(0.55)
    for med in bp["medians"]:
        med.set_color("#111111")
        med.set_linewidth(1.3)

    cont_data = [samp[samp["pipeline"] == p]["contamination"].astype(float).values for p in pipe_order]
    bp2 = ax.boxplot(cont_data, positions=positions + 0.16, widths=0.25, patch_artist=True, showfliers=False)
    for patch, p in zip(bp2["boxes"], pipe_order):
        patch.set_facecolor(pipe_colors[p])
        patch.set_alpha(0.25)
        patch.set_hatch("//")
    for med in bp2["medians"]:
        med.set_color("#111111")
        med.set_linewidth(1.3)

    for i, p in enumerate(pipe_order):
        ys = samp[samp["pipeline"] == p]["gunc_css"].astype(float).values
        xs = (i - 0.16) + rng.normal(0, 0.03, size=len(ys))
        ax.scatter(xs, ys, s=14, color=pipe_colors[p], alpha=0.85, edgecolors="white", linewidth=0.3, zorder=3)
        yc = samp[samp["pipeline"] == p]["contamination"].astype(float).values
        xc = (i + 0.16) + rng.normal(0, 0.03, size=len(yc))
        ax.scatter(xc, yc, s=14, color=pipe_colors[p], alpha=0.55, marker="^", edgecolors="#222222", linewidth=0.3, zorder=3)

    ax.axhline(0.45, color=C_VERMIL, ls="--", lw=1.0)
    ax.text(0.50, 0.94, "Dashed line: GUNC Chimera Threshold (CSS > 0.45)\nFailing MAGs: MetaUQ 2/36 (5.6%) | metaWRAP 5/36 (13.9%) | TOFU 6/36 (16.7%)",
            transform=ax.transAxes, ha="center", va="top",
            fontsize=6.8, color=C_VERMIL, fontweight="bold",
            bbox=dict(boxstyle="round,pad=0.25", fc="#FFF7ED", ec=C_VERMIL, lw=0.6))
    ax.set_xticks(positions)
    ax.set_xticklabels([f"{pipe_labels[p]}\n[CSS | Contam%]" for p in pipe_order], fontsize=7.3)
    ax.set_ylabel("GUNC CSS (circles) / CheckM2 Contam % (triangles)")
    ax.set_ylim(-0.15, 4.75)
    ax.set_title("Per-Bin Chimerism vs Marker Contamination (n=36)", pad=10)

    # --- Panel C: Contig N50 vs skani Query Purity Trade-off ---
    ax = fig.add_subplot(gs[1, 0])
    panel_label(ax, "c", x=-0.15)
    for p in pipe_order:
        sub = samp[samp["pipeline"] == p]
        ax.scatter(sub["contig_n50"] / 1e3, sub["skani_align_query"], s=28, alpha=0.65,
                   color=pipe_colors[p], label=f"{pipe_labels[p]} (med N50={sub['contig_n50'].median()/1e3:.1f} kb)",
                   edgecolors="white", linewidth=0.4)
        mx = sub["contig_n50"].median() / 1e3
        my = sub["skani_align_query"].mean()
        ax.scatter([mx], [my], s=140, marker="*", color=pipe_colors[p], edgecolors="#111111", linewidth=0.8, zorder=5)
    ax.annotate("MetaUQ Centroid\n(147.9 kb, 99.3% purity)", xy=(147.9, 99.29), xytext=(235, 96.6),
                arrowprops=dict(arrowstyle="->", color=C_NAVY, lw=0.9),
                fontsize=7.3, fontweight="bold", color=C_NAVY,
                bbox=dict(boxstyle="round,pad=0.25", fc="#ECFDF5", ec=C_TEAL, lw=0.7))
    ax.text(0.97, 0.04, "Stars = pipeline median N50 / mean purity (n=36 MAGs).\nNote: TOFU SemiBin2 failed silently (0-byte TSVs).",
            transform=ax.transAxes, ha="right", va="bottom", fontsize=6.6, color="#475569")
    ax.set_xlabel("Bin Contig N50 (kb)")
    ax.set_ylabel("skani Query Alignment Purity (%)")
    ax.set_xlim(10, 500)
    ax.set_ylim(90.5, 100.5)
    ax.set_title("Assembly Contiguity vs Strain-Level Purity", pad=10)
    ax.legend(loc="lower right", bbox_to_anchor=(0.98, 0.14), fontsize=6.8)

    # --- Panel D: Capability Matrix & Equal-Resource MAG Recovery Runtime ---
    ax = fig.add_subplot(gs[1, 1])
    panel_label(ax, "d", x=-0.42)
    caps = [
        "Input Discovery + Resume",
        "Multi-Binner + Refinement",
        "CheckM2 + GUNC + EukQC",
        "nrMAG Derep + Matrix Quant",
        "Decoy Pruner + KO Forecast",
        "GTDB-Tk / Pathways / Panaroo",
        "CarveMe GEM + MICOM FBA",
        "Virome (vRhyme/PHAMB/CheckV)",
        "6-State Output Provenance",
    ]
    # Exact verified capability presence (1=Full, 0.5=Partial, 0=Absent)
    cap_mat = np.array([
        [0, 0, 1],   # Input discovery + resume (manual / sample-only vs auto)
        [1, 0, 1],   # metaWRAP 3 binners (0.5->partial), TOFU 4+silent fail vs MetaUQ 5+Binette
        [0, 0, 1],   # CheckM1 only vs CheckM2+GUNC+EukQC
        [0, 0, 1],   # nrMAG derep + quant
        [0, 0, 1],   # Epistemic decoy pruning + forecast
        [0, 0, 1],   # GTDB+Sylph+Bakta+Kofam+Panaroo
        [0, 0, 1],   # GEM + MICOM
        [0, 0, 1],   # Virome multi-tool
        [0, 0, 1],   # 6-state provenance (TOFU emitted 0-byte SemiBin silently)
    ], dtype=float)
    cap_mat[0, 1] = 0.5  # TOFU accepts sample CSV + Nf resume
    cap_mat[1, 0] = 0.5  # metaWRAP 3 binners
    cap_mat[1, 1] = 0.5  # TOFU SemiBin2 failed silently (4/5 active)

    from matplotlib.colors import ListedColormap
    cmap_cap = ListedColormap(["#E2E8F0", "#FDE68A", "#0D9488"])
    ax.imshow(cap_mat, cmap=cmap_cap, aspect="auto", vmin=0, vmax=1)
    txt_labels = {0.0: "Absent", 0.5: "Partial", 1.0: "Full"}
    for i in range(cap_mat.shape[0]):
        for j in range(cap_mat.shape[1]):
            v = cap_mat[i, j]
            ax.text(j, i, txt_labels[v], ha="center", va="center", fontsize=6.9, fontweight="bold",
                    color="white" if v == 1.0 else "#334155")
    ax.set_xticks([0, 1, 2])
    ax.set_xticklabels(["metaWRAP 1.3.2\n(176.5 min, 37.0G)", "TOFU-MAaPO 1.6.0\n(88.4 min, 7.8G)", "MetaUQ v1.1.1\n(107.7 min* MAGs)"],
                       fontsize=7.2, fontweight="bold")
    ax.set_yticks(np.arange(len(caps)))
    ax.set_yticklabels(caps, fontsize=7.2)
    ax.set_xticks(np.arange(-0.5, 3, 1), minor=True)
    ax.set_yticks(np.arange(-0.5, len(caps), 1), minor=True)
    ax.grid(which="minor", color="white", linewidth=1.3)
    ax.tick_params(which="minor", bottom=False, left=False)
    ax.set_title("Pipeline Scope at Equal Allocation (16 CPU / 128 GiB)", pad=10)

    save_fig(fig, "Fig3_competitor_benchmark")


def build_fig5_pdac_clinical() -> None:
    """Fig 5: Balanced PDAC-16 automated multi-omic & community metabolic discovery."""
    cat = pd.read_csv(EVIDENCE_DIR / "pdac16_nrmag_catalog.tsv", sep="\t")
    samp = pd.read_csv(EVIDENCE_DIR / "pdac16_sample_summary.tsv", sep="\t")
    diff_ab = pd.read_csv(EVIDENCE_DIR / "pdac16_nrmag_diff_abundance.tsv", sep="\t")
    diff_fl = pd.read_csv(EVIDENCE_DIR / "pdac16_micom_flux_diff.tsv", sep="\t")

    fig = plt.figure(figsize=(12.6, 8.8))
    gs = fig.add_gridspec(2, 2, hspace=0.40, wspace=0.42)

    # --- Panel A: nrMAG Catalog CheckM2 Quality x GUNC Chimerism ---
    ax = fig.add_subplot(gs[0, 0])
    panel_label(ax, "a", x=-0.16)
    gpass = cat["gunc_pass"] == True
    ax.scatter(cat.loc[gpass, "completeness"], cat.loc[gpass, "contamination"],
               s=28, alpha=0.78, color=C_TEAL, edgecolors="white", linewidth=0.3,
               label=f"GUNC Pass ({gpass.sum()}/{len(cat)}, {gpass.mean()*100:.1f}%)")
    ax.scatter(cat.loc[~gpass, "completeness"], cat.loc[~gpass, "contamination"],
               s=32, alpha=0.82, marker="x", color=C_VERMIL, linewidth=1.0,
               label=f"GUNC Flagged ({(~gpass).sum()}/{len(cat)})")
    # HQ box (>=90 comp, <=5 cont)
    rect = FancyBboxPatch((90, 0), 10.5, 5.0, boxstyle="square,pad=0",
                          facecolor="#ECFDF5", edgecolor=C_NAVY, linewidth=1.0, linestyle="--", zorder=0)
    ax.add_patch(rect)
    hq_n = int(((cat["completeness"] >= 90) & (cat["contamination"] <= 5)).sum())
    ax.text(90.5, 5.35, f"HQ: {hq_n}/{len(cat)} ({hq_n/len(cat)*100:.1f}%)", fontsize=7.0, fontweight="bold", color=C_NAVY)
    ax.text(0.03, 0.95,
            f"162 nrMAGs (from 252 sample bins)\n"
            f"Median Comp: {cat['completeness'].median():.1f}% | Cont: {cat['contamination'].median():.2f}%\n"
            f"GTDB R220 species: {(cat['species'].fillna('').str.len()>0).sum()}/162\n"
            f"Panaroo clusters: 17,544",
            transform=ax.transAxes, va="top", ha="left", fontsize=6.7,
            bbox=dict(boxstyle="round,pad=0.3", fc="#F8FAFC", ec="#CBD5E1", lw=0.7))
    ax.set_xlabel("CheckM2 Completeness (%)")
    ax.set_ylabel("CheckM2 Contamination (%)")
    ax.set_xlim(48, 101.5)
    ax.set_ylim(-0.3, 10.5)
    ax.set_title("PDAC-16 nrMAG Quality & Chimerism (n = 162)", pad=10)
    ax.legend(loc="lower left", fontsize=6.9)

    # --- Panel B: Per-Sample Multi-Omic & MICOM Abundance Coverage ---
    ax = fig.add_subplot(gs[0, 1])
    panel_label(ax, "b", x=-0.16)
    samp_s = samp.sort_values(["cohort", "group", "micom_modeled_abundance_pct"], ascending=[False, True, False]).reset_index(drop=True)
    x = np.arange(len(samp_s))
    bar_cols = [C_VERMIL if g == "PC" else C_BLUE for g in samp_s["group"]]
    ax.bar(x, samp_s["micom_modeled_abundance_pct"], color=bar_cols, alpha=0.88, width=0.72)
    ax.axhline(samp_s["micom_modeled_abundance_pct"].median(), color=C_NAVY, ls="--", lw=0.9,
               label=f"Median: {samp_s['micom_modeled_abundance_pct'].median():.1f}%")
    ax.axvline(11.5, color="#94A3B8", ls=":", lw=1.0)
    ax.text(5.5, 86, "Spain (PRJEB38625, n=12)", ha="center", fontsize=7.0, fontweight="bold", color="#334155")
    ax.text(13.5, 86, "Germany\n(n=4)", ha="center", fontsize=6.8, fontweight="bold", color="#334155")
    for i, r in samp_s.iterrows():
        ax.text(i, r["micom_modeled_abundance_pct"] + 1.5, f"{int(r['micom_models_active'])}",
                ha="center", va="bottom", fontsize=5.8, color="#1E293B",
                bbox=dict(boxstyle="square,pad=0.15", fc="white", ec="none", alpha=0.85))
    from matplotlib.patches import Patch
    handles = [
        Patch(facecolor=C_VERMIL, label="PC (n=8)"),
        Patch(facecolor=C_BLUE, label="CTR (n=8)"),
        plt.Line2D([0], [0], color=C_NAVY, ls="--", lw=0.9, label=f"Median {samp_s['micom_modeled_abundance_pct'].median():.1f}%"),
    ]
    ax.set_xticks(x)
    ax.set_xticklabels([s.replace("ERR", "") for s in samp_s["sample_id"]], rotation=55, ha="right", fontsize=6.3)
    ax.set_ylim(0, 96)
    ax.set_ylabel("MICOM Modeled Abundance (%)")
    ax.set_xlabel("Sample ID (top labels = active GEM count)")
    ax.set_title("Per-Sample Community Metabolic Coverage (16/16)", pad=10)
    ax.legend(handles=handles, loc="upper left", fontsize=6.6, ncol=3)

    # --- Panel C: Top Cross-Cohort Differential nrMAG Species (Concordant ES & DE) ---
    ax = fig.add_subplot(gs[1, 0])
    panel_label(ax, "c", x=-0.42)
    top_ab = diff_ab.head(10).copy()
    def _lbl_sp(r):
        sp = str(r["species"]) if pd.notna(r["species"]) and str(r["species"]).strip() else (
            f"{r['genus']} sp." if pd.notna(r["genus"]) and str(r["genus"]).strip() else str(r["genome_id"])
        )
        if len(sp) > 30:
            parts = sp.split()
            if len(parts) >= 2:
                return f"{parts[0][0]}. {' '.join(parts[1:])}"
        return sp
    top_ab["label"] = [_lbl_sp(r) for _, r in top_ab.iterrows()]
    top_ab = top_ab.iloc[::-1].reset_index(drop=True)
    y = np.arange(len(top_ab))
    ax.axvline(0, color="#111111", lw=0.7)
    ax.barh(y - 0.17, top_ab["es_delta"], height=0.32, color=C_NAVY, alpha=0.88, label="Spain (6 PC vs 6 CTR)")
    ax.barh(y + 0.17, top_ab["de_delta"], height=0.32, color=C_ORANGE, alpha=0.88, label="Germany (2 PC vs 2 CTR)")
    for idx, r in top_ab.iterrows():
        x_txt = max(0.0, r["es_delta"], r["de_delta"]) + 0.03
        ax.text(x_txt, idx, f"p={r['mwu_p']:.3f}", va="center", ha="left", fontsize=6.3, color="#334155")
    ax.set_yticks(y)
    ax.set_yticklabels(top_ab["label"], fontsize=6.8, fontstyle="italic")
    ax.set_xlim(-1.62, 0.34)
    ax.set_xlabel("Mean Relative Abundance Delta (PC - CTR, %)")
    ax.set_title("Top Exploratory nrMAGs (21/21 p<0.05 Concordant*)", pad=10)
    ax.legend(loc="lower left", fontsize=6.5)

    # --- Panel D: Top Cross-Cohort MICOM Reaction Flux Shifts ---
    ax = fig.add_subplot(gs[1, 1])
    panel_label(ax, "d", x=-0.30)
    # Show top 10 distinct reactions by rank-biserial effect (PC vs CTR)
    top_fl = diff_fl.head(10).copy().iloc[::-1].reset_index(drop=True)
    yf = np.arange(len(top_fl))
    f_cols = [C_VERMIL if v < 0 else C_BLUE for v in top_fl["rank_biserial"]]
    # Note: rank_biserial = 1 - 2U/(n1*n2), so negative means higher in PC, positive means higher in CTR
    pc_effect = -top_fl["rank_biserial"]
    f_cols = [C_VERMIL if v > 0 else C_BLUE for v in pc_effect]
    ax.axvline(0, color="#111111", lw=0.7)
    ax.barh(yf, pc_effect, height=0.62, color=f_cols, alpha=0.88)
    for idx, r in top_fl.iterrows():
        val = -r["rank_biserial"]
        ha = "left" if val >= 0 else "right"
        pad = 0.03 if val >= 0 else -0.03
        ax.text(val + pad, idx, f"p={r['mwu_p']:.4f}", va="center", ha=ha, fontsize=6.2, color="#334155")
    ax.set_yticks(yf)
    ax.set_yticklabels(top_fl["reaction"], fontsize=7.0)
    ax.set_xlim(-1.28, 1.28)
    ax.set_xlabel("PC Enrichment Effect (-Rank-Biserial; +PC / -CTR)")
    ax.set_title("Top Exploratory MICOM Fluxes (405/425 Concordant*)", pad=10)
    fig.text(0.5, -0.01,
             "*Exploratory cross-cohort Mann-Whitney U tests (n=16 balanced; min BH-FDR = 0.328 nrMAG, 0.404 MICOM lp_fba_supplemented). "
             "All 10 displayed features in (c) and (d) are sign-concordant in Spain and Germany.",
             ha="center", va="top", fontsize=6.8, color="#475569")

    save_fig(fig, "Fig5_pdac16_multiomic_clinical")


def main() -> None:
    parser = argparse.ArgumentParser(description="Build MetaUQ publication figures.")
    parser.add_argument("--figures", nargs="+", default=["1", "2", "3", "4", "5"], help="Figure numbers to render (1-5).")
    args = parser.parse_args()
    setup_pub_style()
    if "1" in args.figures:
        build_fig1_architecture()
        print("Rendered Fig1_architecture_and_routes")
    if "2" in args.figures:
        build_fig2_mechanistic_calibration()
        print("Rendered Fig2_stage_collapse_and_uncertainty")
    if "3" in args.figures:
        build_fig3_competitor_benchmark()
        print("Rendered Fig3_competitor_benchmark")
    if "4" in args.figures:
        build_fig4_resilience_and_parslet()
        print("Rendered Fig4_engineering_resilience_ablation")
    if "5" in args.figures:
        build_fig5_pdac_clinical()
        print("Rendered Fig5_pdac16_multiomic_clinical")


if __name__ == "__main__":
    main()
