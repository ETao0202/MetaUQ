#!/usr/bin/env python3
"""Generate CNS-grade publication figures (Fig 1–6) for MetaVerity from verified benchmark TSVs.

Design palettes and multi-panel blueprints derived from real CNS references indexed in
daydayup-xq/cns-paper-figure-gallery (see manuscript/figures/REFERENCE_PROMPTS.md):
  - Fig 1: Cell Genomics 2026 (MOSHPIT Fig. 1) + Cell 2026 (Metax Fig. 1)
  - Fig 2: Nature 2026 (GPN-Star Fig. 2) + Nature 2026 (gut microbiome sweeps Fig. 3)
  - Fig 3: Nature 2026 (GPN-Star Fig. 2 incl. polar radar profile)
  - Fig 4: Nature 2026 (ocean fucoidan synergy Fig. 4) + GPN-Star
  - Fig 5: Nature 2026 (gut sweeps Fig. 2–3) + ocean fucoidan synergy Fig. 4
  - Fig 6: Fresh zero-cache verification matrix (routes_fresh/ T01–T19 + T13/T20b badges)
"""

from __future__ import annotations

import argparse
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import ListedColormap
from matplotlib.patches import Circle, Ellipse, FancyBboxPatch, Patch, Rectangle
import numpy as np
import pandas as pd

REPO_ROOT = Path(__file__).resolve().parents[1]
EVIDENCE_DIR = REPO_ROOT / "benchmark" / "paper_evidence"
FIG_DIR = REPO_ROOT / "manuscript" / "figures"

# Unified colorblind-safe Nature / Cell Genomics palette
C_NAVY = "#294D76"      # Nature 2025 PMC12727508 primary
C_BLUE = "#3E70A6"      # Nature 2026 GPN-Star steel blue
C_SKY = "#7BAFCD"       # Nature 2025 PMC11711098 sky blue
C_SKY_SOFT = "#E4EFF7"
C_TEAL = "#2B8A78"      # Cell Genomics 2026 MOSHPIT teal/forest
C_TEAL_SOFT = "#E3F2EE"
C_AMBER = "#D99A2B"     # MOSHPIT functional bus / GPN-Star warm amber
C_AMBER_SOFT = "#FCF3E1"
C_CORAL = "#C95B48"     # Nature 2026 GPN-Star / gut sweeps brick coral
C_CORAL_SOFT = "#F9E7E3"
C_PLUM = "#8B6BA8"      # Nature 2026 GPN-Star muted plum
C_CRIMSON = "#9E2A2B"   # Core orchestrator hub / critical threshold
C_SLATE = "#334155"
C_GRAY = "#8C929A"
C_LGRAY = "#D8DCE0"
C_BG = "#F6F8FA"
C_INK = "#14181F"

STATE_STYLE = {
    "valid_product":    (0, C_TEAL,    "OK",    "white"),
    "measured_zero":    (1, "#F0C36D", "0",     C_INK),
    "valid_no_hit":     (2, "#DFE4EA", "n/a",   "#475569"),
    "missing_input":    (3, C_SKY,     "no_in", C_INK),
    "missing_database": (4, C_PLUM,    "no_db", "white"),
    "failed":           (5, C_CORAL,   "fail",  "white"),
}
STATE_ORDER = ("valid_product", "measured_zero", "valid_no_hit", "missing_input", "missing_database", "failed")


def setup_pub_style() -> None:
    plt.rcParams.update({
        "font.family": "sans-serif",
        "font.sans-serif": ["Arial", "Helvetica", "DejaVu Sans"],
        "font.size": 8.0,
        "axes.titlesize": 9.2,
        "axes.titleweight": "bold",
        "axes.titlepad": 8,
        "axes.labelsize": 8.2,
        "axes.labelcolor": C_INK,
        "xtick.labelsize": 7.5,
        "ytick.labelsize": 7.5,
        "xtick.color": "#2C3540",
        "ytick.color": "#2C3540",
        "legend.fontsize": 7.2,
        "legend.frameon": False,
        "axes.spines.top": False,
        "axes.spines.right": False,
        "axes.linewidth": 0.72,
        "axes.edgecolor": "#3C4652",
        "xtick.major.width": 0.72,
        "ytick.major.width": 0.72,
        "xtick.major.size": 3.2,
        "ytick.major.size": 3.2,
        "grid.color": "#E2E7EC",
        "grid.linewidth": 0.55,
        "grid.linestyle": "--",
        "figure.dpi": 300,
        "savefig.dpi": 300,
        "pdf.fonttype": 42,
        "ps.fonttype": 42,
        "svg.fonttype": "none",
    })


def panel_label(ax, label: str, x: float = -0.14, y: float = 1.09) -> None:
    ax.text(x, y, label, transform=ax.transAxes, fontsize=12.0, fontweight="bold",
            va="top", ha="left", color=C_INK)


def save_fig(fig, stem: str) -> None:
    FIG_DIR.mkdir(parents=True, exist_ok=True)
    for ext in ("png", "pdf", "svg"):
        fig.savefig(FIG_DIR / f"{stem}.{ext}", bbox_inches="tight", pad_inches=0.14, facecolor="white")
    plt.close(fig)


# ---------------------------------------------------------------------------
# Minimalist MOSHPIT-style vector glyph helpers for Fig 1
# ---------------------------------------------------------------------------
def _rbox(ax, x, y, w, h, fc="white", ec=C_NAVY, lw=0.9, r=0.014, ls="-", z=2):
    patch = FancyBboxPatch(
        (x, y), w, h,
        boxstyle=f"round,pad=0.003,rounding_size={r}",
        facecolor=fc, edgecolor=ec, linewidth=lw, linestyle=ls, zorder=z,
    )
    ax.add_patch(patch)
    return patch


def _db_cyl(ax, cx, cy, w=0.046, h=0.055, fc=C_SKY_SOFT, ec=C_BLUE, label=""):
    """Draw a flat vector cylindrical database icon."""
    ry = h * 0.19
    ax.add_patch(Rectangle((cx - w / 2, cy - h / 2 + ry / 2), w, h - ry, facecolor=fc, edgecolor="none", zorder=3))
    ax.plot([cx - w / 2, cx - w / 2], [cy - h / 2 + ry / 2, cy + h / 2 - ry / 2], color=ec, lw=0.85, zorder=4)
    ax.plot([cx + w / 2, cx + w / 2], [cy - h / 2 + ry / 2, cy + h / 2 - ry / 2], color=ec, lw=0.85, zorder=4)
    ax.add_patch(Ellipse((cx, cy - h / 2 + ry / 2), w, ry, facecolor=fc, edgecolor=ec, lw=0.85, zorder=3))
    ax.add_patch(Ellipse((cx, cy + h / 2 - ry / 2), w, ry, facecolor="white", edgecolor=ec, lw=0.85, zorder=5))
    if label:
        ax.text(cx, cy - h * 0.06, label, ha="center", va="center", fontsize=5.1, fontweight="bold", color=C_INK, zorder=6)


def _glyph_reads(ax, cx, cy, color=C_BLUE):
    for i, (dx, ln) in enumerate([(-0.016, 0.022), (-0.002, 0.026), (-0.012, 0.020), (0.001, 0.018)]):
        yy = cy + 0.016 - i * 0.010
        ax.plot([cx + dx, cx + dx + ln], [yy, yy], color=color, lw=1.7, solid_capstyle="round", zorder=5)


def _glyph_contigs(ax, cx, cy, color=C_NAVY):
    for i, (x0, x1) in enumerate([(-0.020, 0.020), (-0.020, 0.008), (-0.014, 0.018)]):
        yy = cy + 0.012 - i * 0.012
        ax.plot([cx + x0, cx + x1], [yy, yy], color=color, lw=2.6, solid_capstyle="round", zorder=5)


def _glyph_mags(ax, cx, cy, cols=(C_TEAL, C_BLUE, C_AMBER)):
    coords = [(-0.013, 0.009), (0.013, 0.009), (0.0, -0.011)]
    for (dx, dy), col in zip(coords, cols):
        ax.add_patch(Circle((cx + dx, cy + dy), 0.0095, facecolor="white", edgecolor=col, lw=1.8, zorder=5))
        ax.add_patch(Circle((cx + dx, cy + dy), 0.0040, facecolor=col, edgecolor="none", zorder=5))


def _glyph_matrix(ax, cx, cy, color=C_TEAL):
    w, h = 0.036, 0.030
    x0, y0 = cx - w / 2, cy - h / 2
    shades = [[0.9, 0.35, 0.6], [0.25, 0.85, 0.45], [0.55, 0.30, 0.95]]
    for r in range(3):
        for c in range(3):
            ax.add_patch(Rectangle((x0 + c * w / 3, y0 + (2 - r) * h / 3), w / 3, h / 3,
                                   facecolor=color, alpha=shades[r][c] * 0.78, edgecolor="white", lw=0.5, zorder=5))
    ax.add_patch(Rectangle((x0, y0), w, h, facecolor="none", edgecolor=color, lw=0.75, zorder=6))


def _arr(ax, x1, y1, x2, y2, col="#4A5568", lw=1.0, style="-|>,head_width=0.18,head_length=0.28"):
    ax.annotate("", xy=(x2, y2), xytext=(x1, y1),
                arrowprops=dict(arrowstyle=style, color=col, lw=lw, shrinkA=0, shrinkB=0), zorder=4)


# ---------------------------------------------------------------------------
# Fig 1: MOSHPIT-style Architecture & Empirical 6-State Route Matrix
# ---------------------------------------------------------------------------
def build_fig1_architecture() -> None:
    routes_dir = EVIDENCE_DIR / "routes"
    stage_cols = ["qc", "assembly", "binning", "quality", "taxonomy", "abundance", "annotation", "models", "virome"]
    stage_names = ["QC", "Assembly", "Binning", "Quality", "Taxonomy", "Abundance", "Annotation", "Models/GEM", "Virome"]

    rows = []
    if routes_dir.exists():
        for tsv in sorted(routes_dir.glob("*_cohort_summary.tsv")):
            run_tag = tsv.name.replace("_cohort_summary.tsv", "")
            df = pd.read_csv(tsv, sep="\t")
            for _, r in df.iterrows():
                rows.append((f"{run_tag}: {r['sample_id']} ({r['source']})", [str(r[c]) for c in stage_cols]))

    n_rows = len(rows)
    fig_h = max(10.0, 6.2 + 0.195 * n_rows)
    fig = plt.figure(figsize=(13.2, fig_h))
    gs = fig.add_gridspec(2, 1, height_ratios=[1.18, max(1.0, 0.044 * n_rows)], hspace=0.18)

    # --- Panel a: MOSHPIT (Cell Genomics 2026) + Metax (Cell 2026) inspired vector schematic ---
    ax = fig.add_subplot(gs[0])
    ax.set_xlim(0, 1)
    ax.set_ylim(0, 1)
    ax.axis("off")
    ax.text(-0.015, 1.02, "a", transform=ax.transAxes, fontsize=12.5, fontweight="bold", color=C_INK)
    ax.text(0.01, 1.02, "MetaVerity Input-Driven Architecture & Epistemic Calibration Buses",
            transform=ax.transAxes, fontsize=10.2, fontweight="bold", color=C_INK, va="top")

    # Outer white rounded container frame (signature MOSHPIT visual cue)
    _rbox(ax, 0.004, 0.02, 0.992, 0.94, fc="white", ec="#C8D0D8", lw=0.95, r=0.016, z=0)

    # Subtle shaded horizontal bus bands
    _rbox(ax, 0.215, 0.715, 0.560, 0.218, fc=C_SKY_SOFT, ec=C_BLUE, lw=0.9, r=0.014, z=1)
    ax.text(0.228, 0.916, "Taxonomic & Read-Profiling Bus  (parallel on clean reads & nrMAGs)",
            fontsize=6.6, fontweight="bold", color=C_NAVY, va="center", zorder=3)

    _rbox(ax, 0.215, 0.055, 0.560, 0.225, fc=C_AMBER_SOFT, ec=C_AMBER, lw=0.9, r=0.014, z=1)
    ax.text(0.228, 0.256, "Function, Pangenome, Virome & GEM Bus",
            fontsize=6.4, fontweight="bold", color="#8A5A00", va="center", zorder=3)

    # Left: Heterogeneous Inputs Column
    _rbox(ax, 0.018, 0.305, 0.125, 0.56, fc=C_BG, ec="#94A3B8", lw=0.85, r=0.012, z=1)
    ax.text(0.0805, 0.84, "Entry Inputs", ha="center", va="center", fontsize=7.2, fontweight="bold", color=C_NAVY)
    in_items = [
        (0.70, "PE / SE / SRA\nHiFi / ONT / Hyb", C_BLUE),
        (0.55, "Contigs + BAM\n(Ambiguity Guard)", C_TEAL),
        (0.40, "Pre-built MAGs\n(--from-step 2)", C_AMBER),
        (0.32, "nf-core / metaWRAP", C_SLATE),
    ]
    for yy, txt, col in in_items[:3]:
        _rbox(ax, 0.028, yy - 0.045, 0.105, 0.11, fc="white", ec=col, lw=0.85, r=0.009, z=2)
        ax.text(0.0805, yy + 0.010, txt, ha="center", va="center", fontsize=5.8, fontweight="bold", color=C_INK, zorder=4)
    ax.text(0.0805, 0.325, "nf-core / metaWRAP /\nTOFU-MAaPO import", ha="center", va="center", fontsize=5.2, color=C_SLATE, zorder=4)

    # Crimson circular core orchestrator hub (MOSHPIT Fig 1B inspiration)
    hub_cx, hub_cy = 0.180, 0.505
    ax.add_patch(Circle((hub_cx, hub_cy), 0.036, facecolor="#FDF2F2", edgecolor=C_CRIMSON, lw=1.6, zorder=6))
    ax.text(hub_cx, hub_cy + 0.011, "plan.json", ha="center", va="center", fontsize=5.6, fontweight="bold", color=C_CRIMSON, zorder=7)
    ax.text(hub_cx, hub_cy - 0.011, "SHA-256\nauto-resume", ha="center", va="center", fontsize=3.9, color=C_SLATE, zorder=7, linespacing=1.15)
    _arr(ax, 0.143, 0.505, hub_cx - 0.037, hub_cy, C_CRIMSON, lw=1.1)

    # Central horizontal data-artifact progression spine (reads -> filtered -> contigs -> MAGs -> nrMAGs -> Matrix)
    spine_y = 0.505
    nodes = [
        (0.268, "Raw Reads",   "PE/SE/LR",       "reads",   C_BLUE),
        (0.365, "Clean Reads", "fastp/Chopper",  "reads",   C_SKY),
        (0.462, "Contigs",     "MEGAHIT/Flye",   "contigs", C_NAVY),
        (0.559, "MAG Bins",    "4+ Binette",     "mags",    C_TEAL),
        (0.656, "nrMAGs",      "CheckM2/GUNC",   "mags",    C_TEAL),
        (0.753, "Abundance",   "CoverM/Sylph",   "matrix",  C_BLUE),
    ]
    for i, (cx, title, sub, glyph, col) in enumerate(nodes):
        _rbox(ax, cx - 0.037, spine_y - 0.095, 0.074, 0.19, fc="white", ec=col, lw=1.0, r=0.010, z=3)
        if glyph == "reads":
            _glyph_reads(ax, cx, spine_y + 0.038, color=col)
        elif glyph == "contigs":
            _glyph_contigs(ax, cx, spine_y + 0.038, color=col)
        elif glyph == "mags":
            _glyph_mags(ax, cx, spine_y + 0.038)
        else:
            _glyph_matrix(ax, cx, spine_y + 0.038, color=col)
        ax.text(cx, spine_y - 0.025, title, ha="center", va="center", fontsize=6.1, fontweight="bold", color=C_INK, zorder=5)
        ax.text(cx, spine_y - 0.062, sub, ha="center", va="center", fontsize=4.9, color=C_SLATE, zorder=5)
        if i == 0:
            _arr(ax, hub_cx + 0.037, spine_y, cx - 0.038, spine_y, C_CRIMSON, lw=1.05)
        else:
            prev_cx = nodes[i - 1][0]
            _arr(ax, prev_cx + 0.038, spine_y, cx - 0.038, spine_y, C_NAVY, lw=1.05)

    # Top bus tools + cylindrical DBs
    top_tools = [
        (0.320, "Sylph + KO\nForecaster", "sylph_db", C_BLUE),
        (0.455, "Kraken2 /\nSingleM*", "k2 / sm", C_SKY),
        (0.590, "GTDB-Tk\nR220", "gtdb_db", C_NAVY),
        (0.710, "Tiara / EukCC\nDomain Gate", "eukcc", C_TEAL),
    ]
    for cx, label, db_lbl, col in top_tools:
        _rbox(ax, cx - 0.052, 0.735, 0.104, 0.102, fc="white", ec=col, lw=0.85, r=0.008, z=3)
        ax.text(cx, 0.786, label, ha="center", va="center", fontsize=5.7, fontweight="bold", color=C_INK, zorder=5)
        _db_cyl(ax, cx, 0.868, w=0.044, h=0.038, fc=C_SKY_SOFT, ec=col, label=db_lbl)
        _arr(ax, cx, 0.848, cx, 0.839, col, lw=0.75)

    # Arrows linking spine -> top bus
    _arr(ax, 0.365, spine_y + 0.098, 0.320, 0.740, C_BLUE, lw=0.85)
    _arr(ax, 0.365, spine_y + 0.098, 0.455, 0.740, C_SKY, lw=0.85)
    _arr(ax, 0.656, spine_y + 0.098, 0.590, 0.740, C_NAVY, lw=0.85)
    _arr(ax, 0.656, spine_y + 0.098, 0.710, 0.740, C_TEAL, lw=0.85)

    # Bottom bus tools + cylindrical DBs
    bot_tools = [
        (0.285, "HUMAnN 3.9\n(SGB guard)", "chocophlan", C_AMBER),
        (0.415, "geNomad + vRhyme\nPHAMB + CheckV", "genomad/cv", C_CORAL),
        (0.555, "Bakta + eggNOG\nKofam + dbCAN", "func_dbs", C_AMBER),
        (0.695, "Panaroo + CarveMe\nMICOM LP-FBA", "medium.tsv", C_TEAL),
    ]
    for cx, label, db_lbl, col in bot_tools:
        _rbox(ax, cx - 0.058, 0.130, 0.116, 0.100, fc="white", ec=col, lw=0.85, r=0.008, z=3)
        ax.text(cx, 0.180, label, ha="center", va="center", fontsize=5.5, fontweight="bold", color=C_INK, zorder=5)
        _db_cyl(ax, cx, 0.088, w=0.048, h=0.038, fc=C_AMBER_SOFT, ec=col, label=db_lbl)
        _arr(ax, cx, 0.108, cx, 0.128, col, lw=0.75)

    # Arrows linking spine -> bottom bus
    _arr(ax, 0.365, spine_y - 0.098, 0.285, 0.233, C_AMBER, lw=0.85)
    _arr(ax, 0.462, spine_y - 0.098, 0.415, 0.233, C_CORAL, lw=0.85)
    _arr(ax, 0.656, spine_y - 0.098, 0.555, 0.233, C_AMBER, lw=0.85)
    _arr(ax, 0.656, spine_y - 0.098, 0.695, 0.233, C_TEAL, lw=0.85)
    _arr(ax, 0.753, spine_y - 0.098, 0.720, 0.233, C_TEAL, lw=0.85)

    # Right column: Epistemic Calibration Gates + 6-State Provenance Output
    _rbox(ax, 0.808, 0.535, 0.174, 0.335, fc="#FFF8EE", ec=C_AMBER, lw=1.0, r=0.012, z=2)
    ax.text(0.895, 0.838, "Epistemic Calibration", ha="center", va="center", fontsize=7.0, fontweight="bold", color="#8A5A00")
    gates = [
        ("1", "Decoy Pruner + Alert"),
        ("2", "KO Recovery Forecast"),
        ("3", "Replicon Stratification"),
        ("4", "τ = 0.30 Fullness Gate"),
    ]
    for i, (num, txt) in enumerate(gates):
        gy = 0.770 - i * 0.062
        ax.add_patch(Circle((0.830, gy), 0.014, facecolor=C_AMBER, edgecolor="white", lw=0.7, zorder=4))
        ax.text(0.830, gy, num, ha="center", va="center", fontsize=5.6, fontweight="bold", color="white", zorder=5)
        ax.text(0.852, gy, txt, ha="left", va="center", fontsize=5.7, color=C_INK, zorder=5)

    _rbox(ax, 0.808, 0.130, 0.174, 0.355, fc=C_TEAL_SOFT, ec=C_TEAL, lw=1.0, r=0.012, z=2)
    ax.text(0.895, 0.453, "6-State Provenance", ha="center", va="center", fontsize=7.0, fontweight="bold", color=C_TEAL)
    chips = [
        ("valid_product", C_TEAL, "white"),
        ("measured_zero", "#F0C36D", C_INK),
        ("valid_no_hit", "#DFE4EA", "#334155"),
        ("missing_input", C_SKY, C_INK),
        ("missing_database", C_PLUM, "white"),
        ("failed", C_CORAL, "white"),
    ]
    for i, (name, fc, tc) in enumerate(chips):
        cy = 0.398 - i * 0.036
        _rbox(ax, 0.822, cy - 0.012, 0.146, 0.025, fc=fc, ec="white", lw=0.6, r=0.006, z=4)
        ax.text(0.895, cy, name, ha="center", va="center", fontsize=5.1, fontweight="bold", color=tc, zorder=5)
    ax.text(0.895, 0.160, "cohort_summary.tsv · plan.json\nNo HTML dashboards", ha="center", va="center", fontsize=5.0, color=C_SLATE, zorder=5)

    _arr(ax, 0.777, 0.795, 0.806, 0.735, C_BLUE, lw=0.95)
    _arr(ax, 0.792, spine_y, 0.806, 0.650, C_NAVY, lw=0.95)
    _arr(ax, 0.777, 0.190, 0.806, 0.255, C_AMBER, lw=0.95)
    _arr(ax, 0.895, 0.532, 0.895, 0.488, C_CRIMSON, lw=1.05)

    # --- Panel b: Historical + PDAC-16 Six-State Matrix ---
    ax2 = fig.add_subplot(gs[1])
    panel_label(ax2, "b", x=-0.10, y=1.04)
    if rows:
        cmap = ListedColormap([STATE_STYLE[k][1] for k in STATE_ORDER])
        mat = np.array([[STATE_STYLE.get(v, (2,))[0] for v in vals] for _, vals in rows], dtype=float)
        ax2.imshow(mat, cmap=cmap, aspect="auto", vmin=0, vmax=5, interpolation="nearest")
        y_fs = 5.4 if n_rows > 28 else 7.0
        cell_fs = 5.2 if n_rows > 28 else 6.4
        for i, (_, vals) in enumerate(rows):
            for j, v in enumerate(vals):
                _, _, short_txt, tcol = STATE_STYLE.get(v, (2, "", v, C_INK))
                ax2.text(j, i, short_txt, ha="center", va="center", fontsize=cell_fs, fontweight="bold", color=tcol)
        ax2.set_xticks(np.arange(len(stage_names)))
        ax2.set_xticklabels(stage_names, fontsize=7.9, fontweight="bold")
        ax2.set_yticks(np.arange(n_rows))
        ax2.set_yticklabels([r[0] for r in rows], fontsize=y_fs)
        ax2.set_xticks(np.arange(-0.5, len(stage_names), 1), minor=True)
        ax2.set_yticks(np.arange(-0.5, n_rows, 1), minor=True)
        ax2.grid(which="minor", color="white", linestyle="-", linewidth=0.9)
        ax2.tick_params(which="minor", bottom=False, left=False, length=0)
        for sp in ax2.spines.values():
            sp.set_visible(False)
        ax2.set_title(f"Verified OSC Six-State Execution Matrix ({n_rows} Sample-Route Runs, incl. PDAC-16 16/16 All-OK)",
                      fontsize=9.6, fontweight="bold", pad=8)
        legend_handles = [Patch(facecolor=STATE_STYLE[k][1], edgecolor="#CBD5E1", lw=0.4, label=k) for k in STATE_ORDER]
        ax2.legend(handles=legend_handles, loc="upper center", bbox_to_anchor=(0.5, -0.055 if n_rows > 28 else -0.11),
                   ncol=6, fontsize=7.2, handlelength=1.2)
    else:
        ax2.axis("off")
        ax2.text(0.5, 0.5, "No route TSVs found in benchmark/paper_evidence/routes/", ha="center", va="center")

    save_fig(fig, "Fig1_architecture_and_routes")


# ---------------------------------------------------------------------------
# Fig 2: GPN-Star + Gut Sweeps inspired Calibration & Holdout Rescue
# ---------------------------------------------------------------------------
def build_fig2_mechanistic_calibration() -> None:
    stage_df = pd.read_csv(EVIDENCE_DIR / "phase0_stage_specific_recovery.tsv", sep="\t")
    grt = pd.read_csv(EVIDENCE_DIR / "phase0_genome_recovery_truth.tsv", sep="\t")
    cv_df = pd.read_csv(EVIDENCE_DIR / "phase0_metarecbias_cv_metrics.tsv", sep="\t")
    pareto_df = pd.read_csv(EVIDENCE_DIR / "zymo_pareto_frontier.tsv", sep="\t")
    alert_df = pd.read_csv(EVIDENCE_DIR / "cami_pruning_alert_samples.tsv", sep="\t")

    fig, axes = plt.subplots(2, 2, figsize=(11.6, 8.2))
    fig.subplots_adjust(hspace=0.40, wspace=0.31)

    # a: Stage-specific recovery collapse
    ax = axes[0, 0]
    panel_label(ax, "a")
    stages = ["Assembly\ncontigs", "Genome\nbinning", "Correct host\nlinkage"]
    cols = ["assembly_rate", "binning_rate", "correct_host_rate"]
    chr_row = stage_df[stage_df["replicon_type"] == "chromosome"].iloc[0]
    pls_row = stage_df[stage_df["replicon_type"] == "plasmid"].iloc[0]
    chr_vals = [float(chr_row[c]) * 100 for c in cols]
    pls_vals = [float(pls_row[c]) * 100 for c in cols]

    x = np.arange(len(stages))
    w = 0.34
    ax.grid(axis="y", zorder=0)
    b1 = ax.bar(x - w / 2, chr_vals, width=w, color=C_NAVY, edgecolor="white", lw=0.6,
                label=f"Chromosome (n={int(chr_row['n_genes']):,})", zorder=3)
    b2 = ax.bar(x + w / 2, pls_vals, width=w, color=C_CORAL, edgecolor="white", lw=0.6,
                label=f"Plasmid (n={int(pls_row['n_genes']):,})", zorder=3)
    for bars, col in ((b1, C_NAVY), (b2, C_CORAL)):
        for bar in bars:
            h = bar.get_height()
            ax.text(bar.get_x() + bar.get_width() / 2, h + 1.0, f"{h:.1f}%",
                    ha="center", va="bottom", fontsize=7.2, fontweight="bold", color=col)
    ax.annotate("−77.6% rel. loss\nafter assembly",
                xy=(2 + w / 2, pls_vals[2] + 5.2), xytext=(1.32, 39),
                arrowprops=dict(arrowstyle="-|>,head_width=0.22,head_length=0.35", color=C_CRIMSON, lw=1.0,
                                connectionstyle="arc3,rad=-0.16"),
                fontsize=7.1, fontweight="bold", color=C_CRIMSON, ha="center")
    ax.set_xticks(x)
    ax.set_xticklabels(stages)
    ax.set_ylim(0, 62)
    ax.set_ylabel("Gene recovery rate (%)")
    ax.set_title("Replicon-specific recovery collapse (Phase 0)")
    ax.legend(loc="upper right")

    # b: Split raincloud / violin depth cliff (Nature 2026 gut sweeps style)
    ax = axes[0, 1]
    panel_label(ax, "b")
    rec_d = np.log10(np.clip(grt[grt["mag_recovered"] == 1]["expected_mean_depth_x"], 0.05, None))
    mis_d = np.log10(np.clip(grt[grt["mag_recovered"] == 0]["expected_mean_depth_x"], 0.05, None))
    ax.grid(axis="y", zorder=0)
    parts = ax.violinplot([mis_d, rec_d], positions=[0, 1], widths=0.52, showmedians=False, showextrema=False)
    for body, col in zip(parts["bodies"], [C_GRAY, C_TEAL]):
        body.set_facecolor(col)
        body.set_alpha(0.30)
        body.set_edgecolor(col)
        body.set_linewidth(0.9)
    rng = np.random.default_rng(42)
    for pos, vals, col in ((0, mis_d, "#64748B"), (1, rec_d, C_TEAL)):
        ax.scatter(pos + rng.normal(0, 0.055, len(vals)), vals, s=11, alpha=0.55, color=col, edgecolors="none", zorder=3)
        med = float(np.median(vals))
        q1, q3 = float(np.percentile(vals, 25)), float(np.percentile(vals, 75))
        ax.plot([pos, pos], [q1, q3], color=C_INK, lw=2.3, zorder=4)
        ax.scatter([pos], [med], s=38, color="white", edgecolor=C_INK, lw=1.2, zorder=5)

    loco = cv_df[cv_df["split_type"] == "Leave-One-community_id-Out"].set_index("model")
    chk_auc, lgb_auc = loco.loc["TruthMatched_CheckM2", "auroc"], loco.loc["Oracle_LightGBM", "auroc"]
    chk_bri, lgb_bri = loco.loc["TruthMatched_CheckM2", "brier_score"], loco.loc["Oracle_LightGBM", "brier_score"]
    ax.text(0.03, 0.96,
            f"LOCO CV (n = 330, 10 communities)\n"
            f"CheckM2:   AUROC {chk_auc:.3f} | Brier {chk_bri:.3f}\n"
            f"LightGBM:  AUROC {lgb_auc:.3f} | Brier {lgb_bri:.3f}",
            transform=ax.transAxes, va="top", ha="left", fontsize=6.7, color=C_SLATE,
            bbox=dict(boxstyle="round,pad=0.35", facecolor=C_BG, edgecolor="#CBD5E1", lw=0.6))
    ax.set_xticks([0, 1])
    ax.set_xticklabels([f"Missed genomes\n(n={len(mis_d)})", f"Recovered MAGs\n(n={len(rec_d)})"])
    ax.set_yticks([-1, 0, 1, 2])
    ax.set_yticklabels(["0.1×", "1×", "10×", "100×"])
    ax.set_ylim(-1.4, 2.55)
    ax.set_ylabel(r"Expected mean depth ($\log_{10}$)")
    ax.set_title("Coverage cliff & pre-assembly KO forecasting")

    # c: Zymo Pareto frontier with shaded low-FP target band
    ax = axes[1, 0]
    panel_label(ax, "c")
    ax.axvspan(-4, 5, color=C_TEAL_SOFT, alpha=0.65, zorder=0, label="Target FP ≤ 5%")
    ax.grid(True, zorder=0)
    tau_rows = pareto_df[pareto_df["method"].str.startswith("metauq_fp_gated")].sort_values("absent_fp_rate")
    ax.plot(tau_rows["absent_fp_rate"] * 100, tau_rows["rmse"], "-o", color=C_TEAL, lw=2.0, ms=4.8,
            label="MetaVerity FP-gated frontier", zorder=4)
    t03 = tau_rows[tau_rows["tau"] == 0.30].iloc[0]
    ax.scatter([t03["absent_fp_rate"] * 100], [t03["rmse"]], s=105, color=C_AMBER, zorder=6,
               edgecolor=C_INK, lw=1.0)
    ax.annotate(f"Default τ = 0.30\nRMSE {t03['rmse']:.4f} | FP {t03['absent_fp_rate']*100:.2f}%",
                xy=(t03["absent_fp_rate"] * 100, t03["rmse"]),
                xytext=(16, 0.160),
                arrowprops=dict(arrowstyle="-|>,head_width=0.2,head_length=0.3", color=C_INK, lw=0.85),
                fontsize=6.9, fontweight="bold", color=C_INK,
                bbox=dict(boxstyle="round,pad=0.28", fc="white", ec=C_AMBER, lw=0.8))
    baselines = {
        "raw": ("Raw", C_GRAY, "s", (4, 0.002)),
        "inverse_completeness": ("1/Comp.", C_BLUE, "^", (4, 0.001)),
        "eisenhofer": ("Eisenhofer", C_PLUM, "D", (3, -0.003)),
        "metapoap_binomial_k3": ("MetaPOAP (k=3)", C_CORAL, "X", (-3, 0.003)),
    }
    for key, (lbl, col, mk, (dx, dy)) in baselines.items():
        row = pareto_df[pareto_df["method"] == key].iloc[0]
        xv, yv = float(row["absent_fp_rate"]) * 100, float(row["rmse"])
        ax.scatter([xv], [yv], s=58, color=col, marker=mk, zorder=5, edgecolor="white", lw=0.6)
        ha = "right" if dx < 0 else "left"
        ax.text(xv + dx, yv + dy, f"{lbl} ({yv:.3f}, {xv:.1f}%)", fontsize=6.6, color=col,
                ha=ha, va="center", fontweight="bold")
    ax.set_xlim(-4, 106)
    ax.set_ylim(0.140, 0.199)
    ax.set_xlabel("Absent-module false positive rate (%)")
    ax.set_ylabel("Module fullness RMSE (n = 46,800)")
    ax.set_title("Functional fullness Pareto frontier (Zymo mock)")
    ax.legend(loc="lower right", fontsize=6.7)

    # d: CAMI II holdout rescue with Mouse vs Marine background bands
    ax = axes[1, 1]
    panel_label(ax, "d")
    x_pos = np.arange(len(alert_df))
    prec = alert_df["precision"].values * 100
    rec = alert_df["recall"].values * 100
    mouse_mask = alert_df["environment"].values == "mouse"
    split_x = int(mouse_mask.sum()) - 0.5
    ax.axvspan(-0.55, split_x, color=C_SKY_SOFT, alpha=0.50, zorder=0)
    ax.axvspan(split_x, len(alert_df) - 0.45, color=C_TEAL_SOFT, alpha=0.50, zorder=0)
    ax.grid(axis="y", zorder=0)
    colors = [C_BLUE if m else C_TEAL for m in mouse_mask]
    bp = ax.bar(x_pos - 0.17, prec, width=0.33, color=colors, edgecolor="white", lw=0.5, label="Precision (%)", zorder=3)
    ax.bar(x_pos + 0.17, rec, width=0.33, color=C_AMBER, alpha=0.90, edgecolor="white", lw=0.5, label="Recall (%)", zorder=3)
    for b in bp:
        ax.text(b.get_x() + b.get_width() / 2, b.get_height() + 1.2, f"{b.get_height():.0f}",
                ha="center", va="bottom", fontsize=6.3, color=C_INK, fontweight="bold")
    ax.axhline(prec[mouse_mask].mean(), xmin=0.0, xmax=split_x / len(alert_df), color=C_BLUE, ls="--", lw=0.9)
    ax.axhline(prec[~mouse_mask].mean(), xmin=split_x / len(alert_df), xmax=1.0, color=C_TEAL, ls="--", lw=0.9)
    ax.text((split_x - 0.5) / 2, 118, f"Mouse\n(mean {prec[mouse_mask].mean():.1f}%)",
            ha="center", va="center", fontsize=6.8, fontweight="bold", color=C_NAVY)
    ax.text((split_x + len(alert_df) - 0.5) / 2, 118, f"Marine\n(mean {prec[~mouse_mask].mean():.1f}%)",
            ha="center", va="center", fontsize=6.8, fontweight="bold", color=C_TEAL)
    ax.set_xticks(x_pos)
    ax.set_xticklabels([f"S{r['sample'].split('_')[-1]}" for _, r in alert_df.iterrows()], fontsize=7.4)
    ax.set_ylim(0, 134)
    ax.set_ylabel("Holdout alert score (%)")
    ax.set_xlabel("CAMI II sample ID (8/8 rescued, 100% recall)")
    ax.set_title("CAMI II decoy pruning alert rescue", pad=22)
    ax.legend(loc="lower center", ncol=2, bbox_to_anchor=(0.5, 1.00), fontsize=6.9)

    save_fig(fig, "Fig2_stage_collapse_and_uncertainty")


# ---------------------------------------------------------------------------
# Fig 3: GPN-Star-inspired 3-Way Competitor Benchmark (incl. Polar Radar!)
# ---------------------------------------------------------------------------
def build_fig3_competitor_benchmark() -> None:
    comb = pd.read_csv(EVIDENCE_DIR / "mori_3way_combined_metrics.tsv", sep="\t")
    bins = pd.read_csv(EVIDENCE_DIR / "mori_3way_per_bin.tsv", sep="\t")
    samp = bins[bins["sample"].isin(["DRR466876_Cell", "DRR466894_DNA"])].copy()
    sub_comb = comb[comb["sample"].isin(["DRR466876_Cell", "DRR466894_DNA"])]

    pipe_order = ["metauq", "metawrap", "tofu_maapo"]
    pipe_labels = {"metauq": "MetaVerity", "metawrap": "metaWRAP 1.3.2", "tofu_maapo": "TOFU-MAaPO 1.6.0"}
    pipe_colors = {"metauq": C_TEAL, "metawrap": C_BLUE, "tofu_maapo": C_AMBER}

    fig = plt.figure(figsize=(12.6, 8.9))
    gs = fig.add_gridspec(2, 2, hspace=0.38, wspace=0.34)

    # a: Pooled MAG metrics
    ax = fig.add_subplot(gs[0, 0])
    panel_label(ax, "a")
    metrics = ["HQ rate\n(≥90 / ≤5%)", "GUNC pass\n(non-chimeric)", "skani ≥85%\nRef / ≥95% Q", "skani mean\nquery purity"]
    x = np.arange(len(metrics))
    bw = 0.255
    ax.grid(axis="y", zorder=0)
    stats_by_pipe = {}
    for idx, p in enumerate(pipe_order):
        sc = sub_comb[sub_comb["pipeline"] == p]
        sb = samp[samp["pipeline"] == p]
        hq_pct = 100.0 * sc["hq_bins"].sum() / sc["n_bins"].sum()
        gunc_pct = 100.0 * sc["gunc_pass"].sum() / sc["gunc_evaluated"].sum()
        sk85_pct = 100.0 * sc["skani_rec_99_85_95"].sum() / 36.0
        pur_pct = sb["skani_align_query"].mean()
        med_n50 = sb["contig_n50"].median() / 1e3
        stats_by_pipe[p] = (hq_pct, gunc_pct, sk85_pct, pur_pct, med_n50)
        vals = [hq_pct, gunc_pct, sk85_pct, pur_pct]
        bars = ax.bar(x + (idx - 1) * bw, vals, width=bw, color=pipe_colors[p],
                      edgecolor="white", lw=0.5, label=pipe_labels[p], zorder=3)
        for m_i, (b, v) in enumerate(zip(bars, vals)):
            bump = 2.0 if (m_i == 3 and idx == 1) else 0.7
            ax.text(b.get_x() + b.get_width() / 2, v + bump, f"{v:.1f}",
                    ha="center", va="bottom", fontsize=5.8,
                    fontweight="bold" if p == "metauq" else "normal",
                    color=C_TEAL if p == "metauq" else C_SLATE)
    ax.set_xticks(x)
    ax.set_xticklabels(metrics, fontsize=7.3)
    ax.set_ylim(65, 111)
    ax.set_ylabel("Percentage across Mori mock (n = 36 MAGs)")
    ax.set_title("MAG quality, non-chimerism & purity", pad=12)
    ax.legend(loc="upper center", bbox_to_anchor=(0.5, 1.00), ncol=3, fontsize=7.0)

    # b: Per-bin GUNC CSS & CheckM2 Contamination
    ax = fig.add_subplot(gs[0, 1])
    panel_label(ax, "b")
    rng = np.random.default_rng(42)
    positions = np.arange(len(pipe_order))
    ax.grid(axis="y", zorder=0)
    css_data = [samp[samp["pipeline"] == p]["gunc_css"].astype(float).values for p in pipe_order]
    cont_data = [samp[samp["pipeline"] == p]["contamination"].astype(float).values for p in pipe_order]

    bp1 = ax.boxplot(css_data, positions=positions - 0.16, widths=0.23, patch_artist=True, showfliers=False,
                     boxprops=dict(lw=0.8), whiskerprops=dict(lw=0.8), capprops=dict(lw=0.8))
    bp2 = ax.boxplot(cont_data, positions=positions + 0.16, widths=0.23, patch_artist=True, showfliers=False,
                     boxprops=dict(lw=0.8, linestyle="--"), whiskerprops=dict(lw=0.8), capprops=dict(lw=0.8))
    for patch, p in zip(bp1["boxes"], pipe_order):
        patch.set_facecolor(pipe_colors[p])
        patch.set_alpha(0.45)
        patch.set_edgecolor(pipe_colors[p])
    for patch, p in zip(bp2["boxes"], pipe_order):
        patch.set_facecolor("white")
        patch.set_edgecolor(pipe_colors[p])
        patch.set_hatch("///")
    for med in list(bp1["medians"]) + list(bp2["medians"]):
        med.set_color(C_INK)
        med.set_linewidth(1.4)
    for i, p in enumerate(pipe_order):
        ys = css_data[i]
        yc = cont_data[i]
        ax.scatter((i - 0.16) + rng.normal(0, 0.032, len(ys)), ys, s=13, color=pipe_colors[p],
                   alpha=0.85, edgecolors="white", lw=0.25, zorder=4)
        ax.scatter((i + 0.16) + rng.normal(0, 0.032, len(yc)), yc, s=12, color=pipe_colors[p],
                   alpha=0.60, marker="^", edgecolors=C_INK, lw=0.25, zorder=4)
    ax.axhline(0.45, color=C_CRIMSON, ls="--", lw=1.0, zorder=2)
    ax.text(0.50, 0.96,
            "GUNC chimera limit (CSS > 0.45)\nFailed MAGs: MetaVerity 2/36 (5.6%) · metaWRAP 5/36 (13.9%) · TOFU 6/36 (16.7%)",
            transform=ax.transAxes, ha="center", va="top", fontsize=6.4, color=C_CRIMSON, fontweight="bold",
            bbox=dict(boxstyle="round,pad=0.26", fc=C_CORAL_SOFT, ec=C_CORAL, lw=0.6))
    ax.set_xticks(positions)
    ax.set_xticklabels([f"{pipe_labels[p]}\nCSS | Contam%" for p in pipe_order], fontsize=7.2)
    ax.set_ylim(-0.15, 4.75)
    ax.set_ylabel("GUNC CSS (●) / CheckM2 contam % (▲)")
    ax.set_title("Per-bin chimerism vs marker contamination (n = 36)")

    # c: Polar / Radar Profile (SIGNATURE GPN-Star Nature 2026 Fig. 2i!)
    ax_pol = fig.add_subplot(gs[1, 0], projection="polar")
    ax_pol.text(-0.22, 1.12, "c", transform=ax_pol.transAxes, fontsize=12.0, fontweight="bold", color=C_INK)
    radar_axes = ["HQ Rate\n(100%)", "GUNC Pass\n(94.4%)", "skani ≥85%\n(91.7%)", "Query Purity\n(99.3%)", "Contig N50\n(max norm.)", "Feature Scope\n(9/9 caps)"]
    max_n50 = max(stats_by_pipe[p][4] for p in pipe_order)
    scope_norm = {"metauq": 100.0, "metawrap": 5.6, "tofu_maapo": 11.1}  # exact capability matrix avg
    angles = np.linspace(0, 2 * np.pi, len(radar_axes), endpoint=False).tolist()
    angles += angles[:1]

    ax_pol.set_theta_offset(np.pi / 2)
    ax_pol.set_theta_direction(-1)
    ax_pol.set_xticks(angles[:-1])
    ax_pol.set_xticklabels(radar_axes, fontsize=6.5, color=C_INK)
    ax_pol.tick_params(axis="x", pad=10)
    ax_pol.set_rlim(0, 108)
    ax_pol.set_yticks([25, 50, 75, 100])
    ax_pol.set_yticklabels(["25", "50", "75", "100"], fontsize=5.8, color=C_GRAY)
    ax_pol.grid(color="#DCE2E8", lw=0.6)
    ax_pol.spines["polar"].set_color("#CBD5E1")
    ax_pol.spines["polar"].set_linewidth(0.8)

    for p in pipe_order:
        hq, gp, sk, pur, n50 = stats_by_pipe[p]
        vals = [hq, gp, sk, pur, (n50 / max_n50) * 100.0, scope_norm[p]]
        vals += vals[:1]
        ax_pol.plot(angles, vals, color=pipe_colors[p], lw=2.0 if p == "metauq" else 1.4, label=pipe_labels[p])
        ax_pol.fill(angles, vals, color=pipe_colors[p], alpha=0.18 if p == "metauq" else 0.08)
    ax_pol.set_title("Normalized multi-axis pipeline profile", fontsize=9.2, fontweight="bold", pad=18)
    ax_pol.legend(loc="upper center", bbox_to_anchor=(0.5, -0.10), ncol=3, fontsize=7.0)

    # d: Equal-Resource Capability Matrix
    ax = fig.add_subplot(gs[1, 1])
    panel_label(ax, "d", x=-0.42)
    caps = [
        "Input discovery + auto-resume",
        "Multi-binner + refinement",
        "CheckM2 + GUNC + EukCC",
        "nrMAG derep + matrix quant",
        "Decoy pruner + KO forecast",
        "GTDB-Tk / pathways / Panaroo",
        "CarveMe GEM + MICOM FBA",
        "Virome (vRhyme/PHAMB/CheckV)",
        "6-state provenance (0 HTML)",
    ]
    cap_mat = np.array([
        [0.0, 0.5, 1.0],
        [0.5, 0.5, 1.0],
        [0.0, 0.0, 1.0],
        [0.0, 0.0, 1.0],
        [0.0, 0.0, 1.0],
        [0.0, 0.0, 1.0],
        [0.0, 0.0, 1.0],
        [0.0, 0.0, 1.0],
        [0.0, 0.0, 1.0],
    ])
    cmap_cap = ListedColormap(["#ECEFF3", "#F3D58D", C_TEAL])
    ax.imshow(cap_mat, cmap=cmap_cap, aspect="auto", vmin=0, vmax=1)
    txt_map = {0.0: "Absent", 0.5: "Partial", 1.0: "Full"}
    for i in range(cap_mat.shape[0]):
        for j in range(cap_mat.shape[1]):
            v = cap_mat[i, j]
            ax.text(j, i, txt_map[v], ha="center", va="center", fontsize=6.7, fontweight="bold",
                    color="white" if v == 1.0 else C_SLATE)
    ax.set_xticks([0, 1, 2])
    ax.set_xticklabels([
        "metaWRAP 1.3.2\n176.5 min · 37.0G",
        "TOFU-MAaPO 1.6.0\n88.4 min · 7.8G",
        "MetaVerity\n107.7 min* MAGs",
    ], fontsize=7.0, fontweight="bold")
    ax.set_yticks(np.arange(len(caps)))
    ax.set_yticklabels(caps, fontsize=7.1)
    ax.set_xticks(np.arange(-0.5, 3, 1), minor=True)
    ax.set_yticks(np.arange(-0.5, len(caps), 1), minor=True)
    ax.grid(which="minor", color="white", linewidth=1.5, ls="-")
    ax.tick_params(which="minor", bottom=False, left=False, length=0)
    for sp in ax.spines.values():
        sp.set_visible(False)
    ax.set_title("Scope at equal allocation (16 CPU / 128 GiB)")

    save_fig(fig, "Fig3_competitor_benchmark")


# ---------------------------------------------------------------------------
# Fig 4: Ocean Fucoidan + GPN-Star inspired Resilience & PDAC-49 Pruning
# ---------------------------------------------------------------------------
def build_fig4_resilience_and_parslet() -> None:
    parslet_sum = pd.read_csv(EVIDENCE_DIR / "pdac49_parslet_summary.tsv", sep="\t")
    top20 = pd.read_csv(EVIDENCE_DIR / "pdac49_parslet_top20.tsv", sep="\t")

    fig = plt.figure(figsize=(12.2, 8.2))
    gs = fig.add_gridspec(2, 2, height_ratios=[1.0, 1.18], hspace=0.42, wspace=0.45)

    # a: Log-scale runtime horizontal bars with shaded group bands
    ax = fig.add_subplot(gs[0, 0])
    panel_label(ax, "a", x=-0.20)
    cases = [
        ("H1 Healthy", [
            ("Arm A (cold)", 1698.0, C_GRAY, "21 done"),
            ("Arm B (cold)", 1885.0, C_BLUE, "24 done"),
            ("Arm C (cached)", 9.0, C_TEAL, "24 cached · 209×"),
        ]),
        ("F1 OOM-137", [
            ("Arm A", 179.0, C_GRAY, "FAIL (0 rec)"),
            ("Arm B", 178.0, C_BLUE, "FAIL (0 rec)"),
            ("Arm C", 182.0, C_TEAL, "PASS (17 cached)"),
        ]),
        ("F2 DB-Swap", [
            ("Arm B (cold)", 1885.0, C_BLUE, "24 done"),
            ("Arm C (swap)", 40.0, C_TEAL, "13 cached · 47.1×"),
        ]),
    ]
    y_pos, y_lbls, y = [], [], 0
    for gi, (gt, entries) in enumerate(cases):
        y0 = y - 0.42
        for lbl, val, col, tag in entries:
            ax.barh(y, val, height=0.60, color=col, edgecolor="white", lw=0.4, zorder=3)
            ax.text(val * 1.18, y, f"{val:.0f}s · {tag}", va="center", ha="left", fontsize=6.6,
                    fontweight="bold" if col == C_TEAL else "normal",
                    color=C_TEAL if col == C_TEAL else C_SLATE)
            y_pos.append(y)
            y_lbls.append(f"{gt}: {lbl}")
            y += 1
        y1 = y - 0.58
        if gi % 2 == 0:
            ax.axhspan(y0, y1, color=C_BG, alpha=0.85, zorder=0)
        y += 0.5
    ax.grid(axis="x", zorder=0)
    ax.set_xscale("log")
    ax.set_xlim(1, 65000)
    ax.set_yticks(y_pos)
    ax.set_yticklabels(y_lbls, fontsize=7.0)
    ax.invert_yaxis()
    ax.set_xlabel(r"Wall-clock runtime (s, $\log_{10}$ scale)")
    ax.set_title("3-arm workflow engineering resilience (ds1_mori)")

    # b: Resilience scorecard
    ax = fig.add_subplot(gs[0, 1])
    panel_label(ax, "b", x=-0.16)
    metrics = ["S1 schema\nguard blocked", "F1 OOM-137\nauto-recovered", "H1 re-run\ntask reuse", "F2 DB-swap\ntask reuse"]
    xp = np.arange(len(metrics))
    bw = 0.25
    ax.grid(axis="y", zorder=0)
    ax.bar(xp - bw, [0, 0, 0, 0], width=bw, color=C_GRAY, label="Arm A (Unvalidated)", zorder=3)
    ax.bar(xp, [100, 0, 0, 0], width=bw, color=C_BLUE, label="Arm B (Fail-Fast)", zorder=3)
    bars_c = ax.bar(xp + bw, [100, 100, 100, 13.0 / 24.0 * 100.0], width=bw, color=C_TEAL, label="Arm C (MetaVerity)", zorder=3)
    for b in bars_c:
        ax.text(b.get_x() + b.get_width() / 2, b.get_height() + 2.5, f"{b.get_height():.0f}%",
                ha="center", va="bottom", fontsize=7.0, fontweight="bold", color=C_TEAL)
    ax.set_xticks(xp)
    ax.set_xticklabels(metrics, fontsize=7.1)
    ax.set_ylim(0, 132)
    ax.set_ylabel("Resilience / reuse rate (%)")
    ax.set_title("Guardrail blocking, recovery & cache reuse")
    ax.legend(loc="upper right", ncol=3, fontsize=6.4, bbox_to_anchor=(1.02, 1.00))

    # c: PDAC n=49 Decoy Pruning Effect
    ax = fig.add_subplot(gs[1, 0])
    panel_label(ax, "c", x=-0.20)
    raw_row = parslet_sum[parslet_sum["pipeline_arm"] == "raw_uncalibrated_sylph"].iloc[0]
    prn_row = parslet_sum[parslet_sum["pipeline_arm"] == "metauq_decoy_pruned_parslet"].iloc[0]
    cats = ["Detected species\n(/ 2,000)", "Prevalent ≥15%\n(/ 500)", "Germany ext.\nAUROC (%)"]
    raw_vals = [raw_row["total_species_detected"] / 2000 * 100, raw_row["spain_prevalent_species_ge15pct"] / 500 * 100, raw_row["germany_external_auroc"] * 100]
    prn_vals = [prn_row["total_species_detected"] / 2000 * 100, prn_row["spain_prevalent_species_ge15pct"] / 500 * 100, prn_row["germany_external_auroc"] * 100]
    raw_lbl = [f"{int(raw_row['total_species_detected']):,}", f"{int(raw_row['spain_prevalent_species_ge15pct'])}", f"{raw_row['germany_external_auroc']:.3f}"]
    prn_lbl = [f"{int(prn_row['total_species_detected']):,}\n(−37%)", f"{int(prn_row['spain_prevalent_species_ge15pct'])}\n(−44%)", f"{prn_row['germany_external_auroc']:.3f}\n(tied)"]

    xc = np.arange(len(cats))
    w = 0.34
    ax.grid(axis="y", zorder=0)
    br = ax.bar(xc - w / 2, raw_vals, width=w, color=C_GRAY, edgecolor="white", label="Raw uncalibrated Sylph", zorder=3)
    bp = ax.bar(xc + w / 2, prn_vals, width=w, color=C_NAVY, edgecolor="white", label="MetaVerity decoy-pruned", zorder=3)
    for b, lbl in zip(br, raw_lbl):
        ax.text(b.get_x() + b.get_width() / 2, b.get_height() + 2.0, lbl, ha="center", va="bottom", fontsize=6.9, color=C_SLATE)
    for b, lbl in zip(bp, prn_lbl):
        ax.text(b.get_x() + b.get_width() / 2, b.get_height() + 2.0, lbl, ha="center", va="bottom", fontsize=6.7,
                fontweight="bold", color=C_NAVY)
    ax.set_xticks(xc)
    ax.set_xticklabels(cats, fontsize=7.3)
    ax.set_ylim(0, 126)
    ax.set_ylabel("Scaled percentage (%)")
    ax.set_title("Cross-cohort PDAC spurious taxa pruning (n = 49)")
    ax.legend(loc="upper right", fontsize=6.9)

    # d: Diverging dumbbell / lollipop chart of top 12 Parslet biomarkers (Spain vs Germany)
    ax = fig.add_subplot(gs[1, 1])
    panel_label(ax, "d", x=-0.36)
    top12 = top20.head(12).copy()

    def _clean_sp(s: str) -> str:
        toks = str(s).split()
        for i, t in enumerate(toks):
            if i == 0 and ("." in t or "_" in t):
                continue
            if t == "MAG:":
                continue
            if i + 1 < len(toks):
                return f"{t} {toks[i+1]}"
        return s[:24]

    top12["short_name"] = [_clean_sp(x) for x in top12["contig_label"]]
    top12 = top12.iloc[::-1].reset_index(drop=True)
    yy = np.arange(len(top12))
    ax.grid(axis="x", zorder=0)
    ax.axvline(0, color=C_INK, lw=0.8, zorder=2)
    for idx, row in top12.iterrows():
        ax.plot([row["es_auc_delta"], row["de_auc_delta"]], [idx, idx], color="#CBD5E1", lw=1.6, zorder=2)
        if int(row["sign_concordant"]) == 1:
            ax.text(max(row["es_auc_delta"], row["de_auc_delta"], 0.0) + 0.025, idx, "*",
                    va="center", ha="left", fontsize=9.5, fontweight="bold", color=C_CORAL)
    ax.scatter(top12["es_auc_delta"], yy, s=46, color=C_NAVY, edgecolor="white", lw=0.5, label="Spain (n=38)", zorder=4)
    ax.scatter(top12["de_auc_delta"], yy, s=46, color=C_AMBER, edgecolor="white", lw=0.5, label="Germany (n=11)", zorder=4)
    ax.set_yticks(yy)
    ax.set_yticklabels(top12["short_name"], fontsize=7.1, style="italic")
    ax.set_xlim(-0.58, 0.36)
    ax.set_ylim(-0.7, 12.1)
    ax.set_xlabel("AUC shift (PC − CTR; * = sign-concordant, 75% overall)")
    ax.set_title("Top 12 cross-cohort Parslet biomarkers", pad=22)
    ax.legend(loc="lower center", ncol=2, bbox_to_anchor=(0.48, 1.00), fontsize=6.9)

    save_fig(fig, "Fig4_engineering_resilience_ablation")


# ---------------------------------------------------------------------------
# Fig 5: Balanced PDAC-16 Multi-Omic & Community Metabolic Modeling
# ---------------------------------------------------------------------------
def build_fig5_pdac_clinical() -> None:
    cat = pd.read_csv(EVIDENCE_DIR / "pdac16_nrmag_catalog.tsv", sep="\t")
    samp = pd.read_csv(EVIDENCE_DIR / "pdac16_sample_summary.tsv", sep="\t")
    diff_ab = pd.read_csv(EVIDENCE_DIR / "pdac16_nrmag_diff_abundance.tsv", sep="\t")
    diff_fl = pd.read_csv(EVIDENCE_DIR / "pdac16_micom_flux_diff.tsv", sep="\t")

    fig = plt.figure(figsize=(12.8, 8.8))
    gs = fig.add_gridspec(2, 2, hspace=0.42, wspace=0.46)

    # a: nrMAG quality x GUNC chimerism
    ax = fig.add_subplot(gs[0, 0])
    panel_label(ax, "a", x=-0.16)
    ax.grid(True, zorder=0)
    rect = Rectangle((90, 0), 11.2, 5.0, facecolor=C_TEAL_SOFT, edgecolor=C_TEAL, lw=0.9, ls="--", zorder=1)
    ax.add_patch(rect)
    gpass = cat["gunc_pass"] == True
    ax.scatter(cat.loc[gpass, "completeness"], cat.loc[gpass, "contamination"],
               s=28, alpha=0.80, color=C_TEAL, edgecolors="white", lw=0.3, zorder=3,
               label=f"GUNC pass ({gpass.sum()}/{len(cat)}, {gpass.mean()*100:.1f}%)")
    ax.scatter(cat.loc[~gpass, "completeness"], cat.loc[~gpass, "contamination"],
               s=30, alpha=0.85, marker="x", color=C_CORAL, lw=1.1, zorder=4,
               label=f"GUNC flagged ({(~gpass).sum()}/{len(cat)})")
    hq_n = int(((cat["completeness"] >= 90) & (cat["contamination"] <= 5)).sum())
    ax.text(95.6, 5.35, f"HQ: {hq_n}/{len(cat)} ({hq_n/len(cat)*100:.1f}%)",
            ha="center", va="bottom", fontsize=6.8, fontweight="bold", color=C_TEAL)
    ax.text(0.03, 0.96,
            f"162 nrMAGs (from 252 sample bins)\n"
            f"Median comp. {cat['completeness'].median():.1f}% · cont. {cat['contamination'].median():.2f}%\n"
            f"GTDB R220 species: {(cat['species'].fillna('').str.len() > 0).sum()}/162\n"
            f"Panaroo clusters: 17,544",
            transform=ax.transAxes, va="top", ha="left", fontsize=6.6, color=C_SLATE, zorder=6,
            bbox=dict(boxstyle="round,pad=0.34", fc="white", ec="#CBD5E1", lw=0.65, alpha=0.94))
    ax.set_xlabel("CheckM2 completeness (%)")
    ax.set_ylabel("CheckM2 contamination (%)")
    ax.set_xlim(48, 101.6)
    ax.set_ylim(-0.3, 10.6)
    ax.set_title("PDAC-16 nrMAG quality & chimerism (n = 162)")
    ax.legend(loc="lower left", fontsize=6.8)

    # b: Per-sample MICOM coverage under shaded Spain / Germany bands
    ax = fig.add_subplot(gs[0, 1])
    panel_label(ax, "b", x=-0.16)
    samp_s = samp.sort_values(["cohort", "group", "micom_modeled_abundance_pct"], ascending=[False, True, False]).reset_index(drop=True)
    x = np.arange(len(samp_s))
    ax.axvspan(-0.55, 11.5, color=C_SKY_SOFT, alpha=0.45, zorder=0)
    ax.axvspan(11.5, 15.55, color=C_AMBER_SOFT, alpha=0.55, zorder=0)
    ax.grid(axis="y", zorder=0)
    bar_cols = [C_CORAL if g == "PC" else C_BLUE for g in samp_s["group"]]
    ax.bar(x, samp_s["micom_modeled_abundance_pct"], color=bar_cols, edgecolor="white", lw=0.5, width=0.72, zorder=3)
    med_cov = samp_s["micom_modeled_abundance_pct"].median()
    ax.axhline(med_cov, color=C_NAVY, ls="--", lw=1.0, zorder=4)
    ax.text(5.5, 84, "Spain (PRJEB38625, n = 12)", ha="center", va="center", fontsize=6.9, fontweight="bold", color=C_NAVY)
    ax.text(13.5, 84, "Germany\n(n = 4)", ha="center", va="center", fontsize=6.7, fontweight="bold", color="#8A5A00")
    for i, r in samp_s.iterrows():
        ax.text(i, r["micom_modeled_abundance_pct"] + 1.6, f"{int(r['micom_models_active'])}",
                ha="center", va="bottom", fontsize=5.6, color=C_INK, fontweight="bold",
                bbox=dict(boxstyle="square,pad=0.12", fc="white", ec="none", alpha=0.88), zorder=5)
    handles = [
        Patch(facecolor=C_CORAL, label="PC (n=8)"),
        Patch(facecolor=C_BLUE, label="CTR (n=8)"),
        plt.Line2D([0], [0], color=C_NAVY, ls="--", lw=1.0, label=f"Median {med_cov:.1f}%"),
    ]
    ax.set_xticks(x)
    ax.set_xticklabels([s.replace("ERR", "") for s in samp_s["sample_id"]], rotation=50, ha="right", fontsize=6.2)
    ax.set_ylim(0, 96)
    ax.set_ylabel("MICOM modeled abundance (%)")
    ax.set_xlabel("Sample ERR ID (bar label = active GEM count)")
    ax.set_title("Per-sample community metabolic coverage (16/16)", pad=22)
    ax.legend(handles=handles, loc="lower center", bbox_to_anchor=(0.5, 1.00), ncol=3, fontsize=6.8)

    # c: Diverging lollipop — top 10 concordant nrMAGs (Spain vs Germany)
    ax = fig.add_subplot(gs[1, 0])
    panel_label(ax, "c", x=-0.46)
    top_ab = diff_ab.head(10).copy()

    def _lbl_sp(r):
        sp = str(r["species"]) if pd.notna(r["species"]) and str(r["species"]).strip() else (
            f"{r['genus']} sp." if pd.notna(r["genus"]) and str(r["genus"]).strip() else str(r["genome_id"])
        )
        if len(sp) > 28:
            parts = sp.split()
            if len(parts) >= 2:
                return f"{parts[0][0]}. {' '.join(parts[1:])}"
        return sp

    top_ab["label"] = [_lbl_sp(r) for _, r in top_ab.iterrows()]
    top_ab = top_ab.iloc[::-1].reset_index(drop=True)
    y = np.arange(len(top_ab))
    ax.grid(axis="x", zorder=0)
    ax.axvline(0, color=C_INK, lw=0.8, zorder=2)
    for idx, r in top_ab.iterrows():
        ax.plot([r["es_delta"], r["de_delta"]], [idx, idx], color="#CBD5E1", lw=1.7, zorder=2)
        ax.text(max(0.0, r["es_delta"], r["de_delta"]) + 0.04, idx, f"p={r['mwu_p']:.3f}",
                va="center", ha="left", fontsize=6.2, color=C_SLATE)
    ax.scatter(top_ab["es_delta"], y, s=48, color=C_NAVY, edgecolor="white", lw=0.5, label="Spain (6 vs 6)", zorder=4)
    ax.scatter(top_ab["de_delta"], y, s=48, color=C_AMBER, edgecolor="white", lw=0.5, label="Germany (2 vs 2)", zorder=4)
    ax.set_yticks(y)
    ax.set_yticklabels(top_ab["label"], fontsize=6.9, fontstyle="italic")
    ax.set_xlim(-1.62, 0.42)
    ax.set_xlabel("Relative abundance Δ (PC − CTR, %)")
    ax.set_title("Top exploratory nrMAGs (21/21 p < 0.05 concordant*)", pad=22)
    ax.legend(loc="lower center", ncol=2, bbox_to_anchor=(0.45, 1.00), fontsize=6.7)

    # d: Diverging lollipop — top 10 concordant MICOM reaction flux shifts
    ax = fig.add_subplot(gs[1, 1])
    panel_label(ax, "d", x=-0.28)
    top_fl = diff_fl.head(10).copy().iloc[::-1].reset_index(drop=True)
    yf = np.arange(len(top_fl))
    pc_eff = -top_fl["rank_biserial"].values
    f_cols = [C_CORAL if v > 0 else C_BLUE for v in pc_eff]
    ax.grid(axis="x", zorder=0)
    ax.axvline(0, color=C_INK, lw=0.8, zorder=2)
    for idx, (val, r) in enumerate(zip(pc_eff, top_fl.itertuples())):
        ax.plot([0, val], [idx, idx], color=f_cols[idx], lw=2.2, alpha=0.85, zorder=3)
        ax.scatter([val], [idx], s=52, color=f_cols[idx], edgecolor="white", lw=0.6, zorder=4)
        ha = "left" if val >= 0 else "right"
        pad = 0.045 if val >= 0 else -0.045
        ax.text(val + pad, idx, f"p={r.mwu_p:.4f}", va="center", ha=ha, fontsize=6.2, color=C_SLATE)
    ax.set_yticks(yf)
    ax.set_yticklabels(top_fl["reaction"], fontsize=7.2, fontweight="bold")
    ax.set_xlim(-1.35, 1.35)
    ax.set_xlabel("PC enrichment effect (−rank-biserial: +PC coral / −CTR blue)")
    ax.set_title("Top exploratory MICOM fluxes (405/425 concordant*)")
    fig.text(
        0.5, -0.005,
        "*Exploratory cross-cohort Mann–Whitney U tests (n = 16 balanced; min BH-FDR = 0.328 nrMAG, 0.404 MICOM lp_fba_supplemented). "
        "All 10 features in (c) and (d) are sign-concordant in Spain and Germany.",
        ha="center", va="top", fontsize=6.8, color=C_SLATE,
    )

    save_fig(fig, "Fig5_pdac16_multiomic_clinical")


# ---------------------------------------------------------------------------
# Fig 6 (NEW): Fresh Zero-Cache Dec 2026 Full-Feature Verification Matrix
# ---------------------------------------------------------------------------
def build_fig6_fresh_verification() -> None:
    fdir = EVIDENCE_DIR / "routes_fresh"
    stage_cols = ["qc", "assembly", "binning", "quality", "taxonomy", "abundance", "annotation", "models", "virome"]
    stage_names = ["QC", "Assembly", "Binning", "Quality", "Taxonomy", "Abundance", "Annotation", "Models/GEM", "Virome"]

    nice_tag = {
        "t01_pe_e2e": "T01 PE e2e",
        "t02_ont_hybrid_defaultmed": "T02 ONT/Hyb/Med",
        "t03_multi_cohort": "T03 6-route CSV",
        "t04_step2_mags": "T04 Step-2 MAGs",
        "t05_from_taxonomy": "T05 from tax.",
        "t06_from_pathways": "T06 from path.",
        "t07_from_pangenome": "T07 from pangen.",
        "t08_from_gem": "T08 from GEM",
        "t09_from_quality": "T09 from qual.",
        "t10_nfcore_import": "T10 nf-core/mag",
        "t11_missing_db_iso": "T11 miss-DB iso",
        "t12_contigs_bam": "T12 contigs+BAM",
        "t15_comebin_gpu": "T15 A100 GPU",
        "t16_kraken2": "T16 Kraken2 75G",
        "t17b_humann4_guard": "T17b HUMAnN4 g.",
        "t18b_euk_yeast": "T18b EukCC",
        "t19_singlem_absent": "T19 SingleM abs.",
    }
    rows = []
    for tsv in sorted(fdir.glob("*_cohort_summary.tsv")):
        key = tsv.name.replace("_cohort_summary.tsv", "")
        df = pd.read_csv(tsv, sep="\t")
        for _, r in df.iterrows():
            tag = nice_tag.get(key, key)
            rows.append((f"{tag}: {r['sample_id']} ({r['source']})", [str(r[c]) for c in stage_cols]))

    fig = plt.figure(figsize=(12.6, 8.8))
    gs = fig.add_gridspec(2, 1, height_ratios=[3.6, 0.92], hspace=0.26)

    # Panel a: 6-state matrix across all 29 fresh zero-cache sample-route rows
    ax = fig.add_subplot(gs[0])
    panel_label(ax, "a", x=-0.24, y=1.04)
    cmap = ListedColormap([STATE_STYLE[k][1] for k in STATE_ORDER])
    mat = np.array([[STATE_STYLE.get(v, (2,))[0] for v in vals] for _, vals in rows], dtype=float)
    ax.imshow(mat, cmap=cmap, aspect="auto", vmin=0, vmax=5, interpolation="nearest")
    for i, (_, vals) in enumerate(rows):
        for j, v in enumerate(vals):
            _, _, short_txt, tcol = STATE_STYLE.get(v, (2, "", v, C_INK))
            ax.text(j, i, short_txt, ha="center", va="center", fontsize=6.2, fontweight="bold", color=tcol)
    ax.set_xticks(np.arange(len(stage_names)))
    ax.set_xticklabels(stage_names, fontsize=8.1, fontweight="bold")
    ax.set_yticks(np.arange(len(rows)))
    ax.set_yticklabels([r[0] for r in rows], fontsize=6.5)
    ax.set_xticks(np.arange(-0.5, len(stage_names), 1), minor=True)
    ax.set_yticks(np.arange(-0.5, len(rows), 1), minor=True)
    ax.grid(which="minor", color="white", linestyle="-", linewidth=1.05)
    ax.tick_params(which="minor", bottom=False, left=False, length=0)
    for sp in ax.spines.values():
        sp.set_visible(False)
    ax.set_title(f"Fresh Zero-Cache OSC Full-Feature Verification Matrix ({len(rows)} Sample-Route Rows, T01–T19)",
                 fontsize=10.0, fontweight="bold", pad=8)
    legend_handles = [Patch(facecolor=STATE_STYLE[k][1], edgecolor="#CBD5E1", lw=0.4, label=k) for k in STATE_ORDER]
    ax.legend(handles=legend_handles, loc="upper center", bbox_to_anchor=(0.5, -0.055), ncol=6, fontsize=7.3)

    # Panel b: Verified feature-milestone badges (all exact verified OSC logs)
    ax2 = fig.add_subplot(gs[1])
    ax2.set_xlim(0, 1)
    ax2.set_ylim(0, 1)
    ax2.axis("off")
    ax2.text(-0.015, 1.08, "b", transform=ax2.transAxes, fontsize=12.0, fontweight="bold", color=C_INK)
    ax2.text(0.01, 1.08, "Additional Verified Guardrails, GPU, Plugin & Online-Fetch Evidence (OSC Ascend, Zero Failures)",
             transform=ax2.transAxes, fontsize=9.0, fontweight="bold", color=C_INK, va="top")

    cards = [
        ("T01b Auto-Resume",  "42 CACHED / 1 DONE\nNo --resume flag",      C_TEAL,  C_TEAL_SOFT),
        ("T13 Bare FASTA",    "Rejected cleanly\nexit 1 (≥25 seqs)",        C_AMBER, C_AMBER_SOFT),
        ("T14/T15 A100 GPU",  "CUDA True · --nv\nCOMEBin 1.0.4 OK",         C_BLUE,  C_SKY_SOFT),
        ("T16 Kraken2 75 GB", "61.81% classified\n57.61% Lactobacillales",  C_NAVY,  C_SKY_SOFT),
        ("T17b HUMAnN 4",     "SGB mismatch warn\nClean skip (exit 0)",     C_PLUM,  "#F3EEF7"),
        ("T18b EukCC 2.3.1",  "YeastR64: 100.0%\ncomp. · 0.21% cont.",      C_TEAL,  C_TEAL_SOFT),
        ("T20b ENA Fetch",    "ERR2027889 live\n→ fastp→MEGAHIT→Sylph",     C_CORAL, C_CORAL_SOFT),
    ]
    cw = 0.132
    gap = (0.98 - len(cards) * cw) / (len(cards) - 1)
    for i, (title, body, ec, fc) in enumerate(cards):
        x0 = 0.01 + i * (cw + gap)
        _rbox(ax2, x0, 0.10, cw, 0.72, fc=fc, ec=ec, lw=1.05, r=0.005, z=2)
        ax2.add_patch(Rectangle((x0, 0.62), cw, 0.20, facecolor=ec, edgecolor="none", zorder=3))
        ax2.text(x0 + cw / 2, 0.72, title, ha="center", va="center", fontsize=6.4, fontweight="bold", color="white", zorder=4)
        ax2.text(x0 + cw / 2, 0.36, body, ha="center", va="center", fontsize=6.0, color=C_INK, zorder=4)

    save_fig(fig, "Fig6_fresh_feature_verification")


def main() -> None:
    parser = argparse.ArgumentParser(description="Build MetaVerity CNS-grade figures (1-6).")
    parser.add_argument("--figures", nargs="+", default=["1", "2", "3", "4", "5", "6"],
                        help="Figure numbers to render (1-6).")
    args = parser.parse_args()
    setup_pub_style()
    builders = {
        "1": ("Fig1_architecture_and_routes", build_fig1_architecture),
        "2": ("Fig2_stage_collapse_and_uncertainty", build_fig2_mechanistic_calibration),
        "3": ("Fig3_competitor_benchmark", build_fig3_competitor_benchmark),
        "4": ("Fig4_engineering_resilience_ablation", build_fig4_resilience_and_parslet),
        "5": ("Fig5_pdac16_multiomic_clinical", build_fig5_pdac_clinical),
        "6": ("Fig6_fresh_feature_verification", build_fig6_fresh_verification),
    }
    for k in args.figures:
        name, fn = builders[k]
        fn()
        print(f"Rendered {name}")


if __name__ == "__main__":
    main()
