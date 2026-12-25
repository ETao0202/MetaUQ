#!/usr/bin/env python3
"""Generate publication-grade MetaVerity figures (Fig 1–6) from verified OSC evidence tables.

Visual references (verbatim prompts in manuscript/figures/REFERENCE_PROMPTS.md):
  - Fig 1: Cell Genomics 2026 MOSHPIT Fig. 1A+B
  - Fig 2–5: Nature 2026 GPN-Star Fig. 2 & Nature Communications 2026 TOFU-MAaPO benchmarks
  - Fig 6: MOSHPIT pastel palette across fresh zero-cache verification runs (T01–T19)
"""

from __future__ import annotations

import argparse
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import ListedColormap
from matplotlib.patches import Arc, Circle, Ellipse, FancyBboxPatch, Patch, Rectangle
import numpy as np
import pandas as pd

REPO_ROOT = Path(__file__).resolve().parents[1]
EVIDENCE_DIR = REPO_ROOT / "benchmark" / "paper_evidence"
FIG_DIR = REPO_ROOT / "manuscript" / "figures"

# Nature 2026 GPN-Star palette (extended with one clean teal for 4th pipeline arm)
GPN_BLUE   = "#3E76AD"   # MetaVerity (primary)
GPN_TEAL   = "#2B8A78"   # 4th arm / HQ highlight
GPN_TAN    = "#C9905B"   # TOFU-MAaPO
GPN_PLUM   = "#9166AB"   # metaWRAP
GPN_BRICK  = "#B84D4F"   # nf-core/mag / PC / threshold
GPN_DGRAY  = "#7F848A"
GPN_MGRAY  = "#B2B6BC"
GPN_LGRAY  = "#D8DCE0"

# MOSHPIT linework & module-frame accents
MOS_BLUE   = "#3E9FD6"
MOS_AMBER  = "#DF9A2B"
MOS_GREEN  = "#1F8A4C"
MOS_RED    = "#B51F24"
MOS_PILL   = "#EDEDED"
MOS_INK    = "#1A1A1A"
MOS_GRAY   = "#70757A"

# Verbatim MOSHPIT pastel palette
MOS_MINT   = "#C6E7D3"
MOS_CREAM  = "#F9ECDB"
MOS_ROSE   = "#EDC2C3"
MOS_SKY    = "#A1CFEB"

STATE_STYLE = {
    "valid_product":    (0, MOS_MINT,  "OK",    MOS_INK),
    "measured_zero":    (1, MOS_CREAM, "0",     "#6E4B00"),
    "valid_no_hit":     (2, "#EAEAEA", "n/a",   "#555555"),
    "missing_input":    (3, MOS_SKY,   "no_in", "#1E4363"),
    "missing_database": (4, "#DFD3EA", "no_db", "#4B2E66"),
    "failed":           (5, MOS_ROSE,  "fail",  "#7F1D1D"),
}
STATE_ORDER = ("valid_product", "measured_zero", "valid_no_hit", "missing_input", "missing_database", "failed")


def setup_pub_style() -> None:
    plt.rcParams.update({
        "font.family": "sans-serif",
        "font.sans-serif": ["Arial", "Helvetica", "DejaVu Sans"],
        "font.size": 8.0,
        "axes.titlesize": 8.8,
        "axes.titleweight": "bold",
        "axes.titlepad": 7,
        "axes.labelsize": 8.0,
        "axes.labelcolor": MOS_INK,
        "xtick.labelsize": 7.3,
        "ytick.labelsize": 7.3,
        "xtick.color": MOS_INK,
        "ytick.color": MOS_INK,
        "legend.fontsize": 7.0,
        "legend.frameon": False,
        "axes.spines.top": False,
        "axes.spines.right": False,
        "axes.linewidth": 0.65,
        "axes.edgecolor": "#333333",
        "axes.grid": False,
        "xtick.major.width": 0.65,
        "ytick.major.width": 0.65,
        "xtick.major.size": 2.8,
        "ytick.major.size": 2.8,
        "figure.dpi": 300,
        "savefig.dpi": 300,
        "pdf.fonttype": 42,
        "ps.fonttype": 42,
        "svg.fonttype": "none",
    })


def panel_label(ax, label: str, x: float = -0.16, y: float = 1.11) -> None:
    ax.text(x, y, label, transform=ax.transAxes, fontsize=11.5, fontweight="bold",
            va="top", ha="left", color=MOS_INK)


def save_fig(fig, stem: str) -> None:
    FIG_DIR.mkdir(parents=True, exist_ok=True)
    for ext in ("png", "pdf", "svg"):
        fig.savefig(FIG_DIR / f"{stem}.{ext}", bbox_inches="tight", pad_inches=0.14, facecolor="white")
    plt.close(fig)


# ---------------------------------------------------------------------------
# MOSHPIT flat vector primitives (Fig 1)
# ---------------------------------------------------------------------------
def _rbox(ax, x, y, w, h, fc="white", ec="#BDBDBD", lw=1.0, r=0.016, z=1):
    p = FancyBboxPatch((x, y), w, h, boxstyle=f"round,pad=0.0,rounding_size={r}",
                       facecolor=fc, edgecolor=ec, linewidth=lw, zorder=z)
    ax.add_patch(p)
    return p


def _db_icon(ax, cx, cy, w=0.028, h=0.046, ec=MOS_BLUE, label=""):
    ry = h * 0.22
    ax.add_patch(Rectangle((cx - w / 2, cy - h / 2 + ry / 2), w, h - ry, facecolor="white", edgecolor="none", zorder=4))
    ax.plot([cx - w / 2, cx - w / 2], [cy - h / 2 + ry / 2, cy + h / 2 - ry / 2], color=ec, lw=0.85, zorder=5)
    ax.plot([cx + w / 2, cx + w / 2], [cy - h / 2 + ry / 2, cy + h / 2 - ry / 2], color=ec, lw=0.85, zorder=5)
    ax.add_patch(Ellipse((cx, cy - h / 2 + ry / 2), w, ry, facecolor="white", edgecolor=ec, lw=0.85, zorder=4))
    ax.add_patch(Ellipse((cx, cy + h / 2 - ry / 2), w, ry, facecolor="white", edgecolor=ec, lw=0.85, zorder=6))
    for frac in (0.36, 0.66):
        ax.add_patch(Arc((cx, cy - h / 2 + h * frac), w, ry * 0.9, theta1=180, theta2=360, edgecolor=ec, lw=0.55, zorder=5))
    if label:
        ax.text(cx + w / 2 + 0.007, cy, label, ha="left", va="center", fontsize=6.1, color=MOS_INK, zorder=6)


def _table_icon(ax, cx, cy, w=0.052, h=0.052):
    x0, y0 = cx - w / 2, cy - h / 2
    ax.add_patch(Rectangle((x0, y0), w, h, facecolor="white", edgecolor="#333333", lw=0.95, zorder=4))
    ax.add_patch(Rectangle((x0, y0 + h * 0.72), w, h * 0.28, facecolor="#CFCFCF", edgecolor="#333333", lw=0.65, zorder=5))
    ax.add_patch(Rectangle((x0, y0), w * 0.28, h * 0.72, facecolor="#E6E6E6", edgecolor="#333333", lw=0.65, zorder=5))


def _report_icon(ax, cx, cy, w=0.036, h=0.048):
    for dx, dy in ((0.007, 0.006), (0.0, 0.0)):
        x0, y0 = cx - w / 2 + dx, cy - h / 2 + dy
        ax.add_patch(Rectangle((x0, y0), w, h, facecolor="white", edgecolor="#333333", lw=0.85, zorder=4 + (dx == 0)))
        for k in range(3):
            yy = y0 + h * (0.28 + k * 0.22)
            ax.plot([x0 + 0.006, x0 + w - 0.006], [yy, yy], color="#555555", lw=0.8, zorder=6)


def _qc_badge(ax, cx, cy, r=0.0075):
    ax.add_patch(Circle((cx, cy), r, facecolor="white", edgecolor=MOS_INK, lw=0.75, zorder=6))
    ax.plot([cx + r * 0.65, cx + r * 1.55], [cy - r * 0.65, cy - r * 1.55], color=MOS_INK, lw=1.1, zorder=6)
    ax.add_patch(Circle((cx + r * 0.15, cy - r * 0.1), r * 0.45, facecolor=MOS_BLUE, edgecolor="none", zorder=7))


def _floating_reads(ax, cx, cy, dark=True):
    rng = np.random.default_rng(7 if dark else 11)
    for i in range(13):
        dx = rng.uniform(-0.040, 0.025)
        dy = rng.uniform(-0.048, 0.048)
        ln = rng.uniform(0.012, 0.024)
        col = "#444444" if (dark and i % 3 == 0) else "#8C8C8C"
        ax.plot([cx + dx, cx + dx + ln], [cy + dy, cy + dy], color=col, lw=1.8, solid_capstyle="round", zorder=4)


def _floating_contigs(ax, cx, cy):
    segs = [(-0.036, 0.036, 0.038), (-0.028, 0.014, 0.020), (-0.040, 0.002, 0.002),
            (-0.008, 0.038, -0.014), (-0.034, 0.026, -0.032), (-0.016, 0.032, -0.048)]
    for x0, x1, dy in segs:
        ax.plot([cx + x0, cx + x1], [cy + dy, cy + dy], color="#8C8C8C", lw=2.3, solid_capstyle="round", zorder=4)


def _floating_mags(ax, cx, cy, full=True):
    centers = [(-0.026, 0.032, 0.019), (0.024, 0.026, 0.016), (-0.010, -0.016, 0.022)]
    if full:
        centers.append((0.032, -0.024, 0.013))
    for dx, dy, rad in centers:
        for t1, t2 in ((15, 110), (125, 225), (242, 355)):
            ax.add_patch(Arc((cx + dx, cy + dy), rad * 2, rad * 2, theta1=t1, theta2=t2,
                             edgecolor="#808080", lw=2.0, zorder=4))


def _arr(ax, x1, y1, x2, y2, col="#333333", lw=1.1, head="->"):
    ax.annotate("", xy=(x2, y2), xytext=(x1, y1),
                arrowprops=dict(arrowstyle=head, color=col, lw=lw, shrinkA=0, shrinkB=0, mutation_scale=10), zorder=3)


# ---------------------------------------------------------------------------
# Fig 1: Keep approved MOSHPIT-style Fig. 1A + clean Fig. 1B title
# ---------------------------------------------------------------------------
def build_fig1_architecture() -> None:
    fig = plt.figure(figsize=(11.8, 10.2))
    gs = fig.add_gridspec(2, 1, height_ratios=[1.18, 0.88], hspace=0.06)

    ax = fig.add_subplot(gs[0])
    ax.set_xlim(0, 1)
    ax.set_ylim(0, 1)
    ax.axis("off")
    _rbox(ax, 0.004, 0.02, 0.992, 0.95, fc="white", ec="#C0C0C0", lw=1.0, r=0.016, z=0)
    ax.text(0.018, 0.94, "A", fontsize=12.5, fontweight="bold", color=MOS_INK, va="top", ha="left")
    ax.text(0.46, 0.90, "Taxonomic classification & profiling", ha="center", va="center",
            fontsize=11.0, fontweight="bold", color=MOS_BLUE)
    ax.text(0.56, 0.072, "Functional annotation, virome & metabolic modeling", ha="center", va="center",
            fontsize=11.0, fontweight="bold", color=MOS_AMBER)

    ym = 0.50
    _floating_reads(ax, 0.072, ym, dark=True)
    ax.text(0.072, ym - 0.105, "reads\n(PE/SE/LR/SRA)", ha="center", va="top", fontsize=7.5, color=MOS_INK)
    _floating_reads(ax, 0.218, ym, dark=False)
    ax.text(0.218, ym - 0.105, "filtered\nreads", ha="center", va="top", fontsize=7.5, color=MOS_INK)
    _floating_contigs(ax, 0.368, ym)
    ax.text(0.368, ym - 0.105, "contigs", ha="center", va="top", fontsize=7.5, color=MOS_INK)
    _floating_mags(ax, 0.515, ym, full=True)
    ax.text(0.515, ym - 0.105, "MAGs", ha="center", va="top", fontsize=7.5, color=MOS_INK)
    _floating_mags(ax, 0.665, ym, full=False)
    ax.text(0.665, ym - 0.105, "dereplicated\nnrMAGs", ha="center", va="top", fontsize=7.5, color=MOS_INK)

    for x1, x2, lbl, has_qc, qx, qy in [
        (0.118, 0.168, "QC", True, 0.138, ym - 0.032),
        (0.268, 0.318, "assembly", False, 0, 0),
        (0.415, 0.464, "binning", True, 0.420, ym - 0.032),
        (0.566, 0.614, "dereplication", True, 0.580, ym - 0.032),
        (0.715, 0.778, "abundance\nestimation", False, 0, 0),
    ]:
        _arr(ax, x1, ym, x2, ym, "#333333", lw=1.0)
        ax.text((x1 + x2) / 2, ym + 0.018, lbl, ha="center", va="bottom", fontsize=6.5, style="italic", color=MOS_INK)
        if has_qc:
            _qc_badge(ax, qx, qy)

    _table_icon(ax, 0.822, ym)
    _table_icon(ax, 0.822, 0.805)
    _report_icon(ax, 0.822, 0.680)
    _table_icon(ax, 0.822, 0.235)
    _table_icon(ax, 0.944, 0.500)
    ax.text(0.944, 0.452, "6-state\nTSV / JSON\n(0 HTML)", ha="center", va="top", fontsize=5.8, color=MOS_GRAY)
    ax.plot([0.858, 0.888, 0.888, 0.858], [0.805, 0.805, 0.235, 0.235], color="#333333", lw=1.0, zorder=3)
    ax.plot([0.858, 0.888], [ym, ym], color="#333333", lw=1.0, zorder=3)
    _arr(ax, 0.888, ym, 0.912, ym, "#333333", lw=1.0)

    ax.plot([0.214, 0.214], [ym + 0.072, 0.820], color=MOS_BLUE, lw=1.25, zorder=2)
    _arr(ax, 0.214, 0.820, 0.788, 0.820, MOS_BLUE, lw=1.25)
    ax.plot([0.226, 0.226], [ym + 0.072, 0.788], color=MOS_BLUE, lw=1.15, zorder=2)
    _arr(ax, 0.226, 0.788, 0.788, 0.788, MOS_BLUE, lw=1.15)
    ax.plot([0.368, 0.368], [ym + 0.070, 0.680], color=MOS_BLUE, lw=1.15, zorder=2)
    _arr(ax, 0.368, 0.680, 0.788, 0.680, MOS_BLUE, lw=1.15)
    ax.plot([0.665, 0.665], [ym + 0.070, 0.680], color=MOS_BLUE, lw=1.15, zorder=2)
    ax.plot([0.515, 0.515], [ym + 0.070, 0.680], color=MOS_BLUE, lw=1.15, zorder=2)

    _db_icon(ax, 0.275, 0.858, ec=MOS_BLUE, label="Sylph GTDB-R220")
    _db_icon(ax, 0.275, 0.742, ec=MOS_BLUE, label="Kraken2 / SingleM*")
    _db_icon(ax, 0.545, 0.728, ec=MOS_BLUE, label="GTDB-Tk R220\nCheckM2 / GUNC / EukCC")

    for bx in (0.218, 0.368, 0.515, 0.665):
        ax.plot([bx, bx], [ym - 0.148 if bx in (0.218, 0.665) else ym - 0.130, 0.242], color=MOS_AMBER, lw=1.15, zorder=2)
    _arr(ax, 0.218, 0.242, 0.788, 0.242, MOS_AMBER, lw=1.25)
    _arr(ax, 0.218, 0.214, 0.788, 0.214, MOS_AMBER, lw=1.15)
    _db_icon(ax, 0.258, 0.168, ec=MOS_AMBER, label="HUMAnN 3.9\n(SGB guard)")
    _db_icon(ax, 0.425, 0.168, ec=MOS_AMBER, label="geNomad / CheckV\nvRhyme / PHAMB")
    _db_icon(ax, 0.600, 0.168, ec=MOS_AMBER, label="Bakta / eggNOG / Kofam\ndbCAN / MICOM medium")

    lx = 0.032
    _db_icon(ax, lx, 0.250, w=0.016, h=0.025, ec="#444444")
    ax.text(lx + 0.024, 0.250, "database", va="center", fontsize=6.2, color=MOS_INK)
    _qc_badge(ax, lx, 0.195, r=0.006)
    ax.text(lx + 0.024, 0.195, "quality control step", va="center", fontsize=6.2, color=MOS_INK)
    _table_icon(ax, lx, 0.140, w=0.022, h=0.022)
    ax.text(lx + 0.024, 0.140, "feature table (TSV)", va="center", fontsize=6.2, color=MOS_INK)
    _report_icon(ax, lx, 0.082, w=0.018, h=0.024)
    ax.text(lx + 0.024, 0.082, "read / taxon profile", va="center", fontsize=6.2, color=MOS_INK)

    axb = fig.add_subplot(gs[1])
    axb.set_xlim(0, 1)
    axb.set_ylim(0, 1)
    axb.axis("off")
    _rbox(axb, 0.004, 0.02, 0.992, 0.96, fc="white", ec="#C0C0C0", lw=1.0, r=0.016, z=0)
    axb.text(0.016, 0.955, "B", fontsize=12.5, fontweight="bold", color=MOS_INK, va="top", ha="left")
    axb.text(0.042, 0.952, "MetaVerity module architecture", fontsize=8.8, fontweight="bold", color=MOS_INK, va="top", ha="left")

    def _tile(px, py, pw, ph, title, lines):
        _rbox(axb, px, py, pw, ph, fc=MOS_PILL, ec="#BDBDBD", lw=0.65, r=0.009, z=3)
        axb.text(px + pw / 2, py + ph - 0.010, title, ha="center", va="top",
                 fontsize=5.8, fontweight="bold", color=MOS_INK, zorder=4)
        axb.text(px + pw / 2, py + (ph - 0.034) / 2, lines, ha="center", va="center",
                 fontsize=4.7, color="#333333", linespacing=1.25, zorder=4)

    _rbox(axb, 0.020, 0.455, 0.215, 0.450, fc="white", ec=MOS_BLUE, lw=2.0, r=0.018, z=2)
    _tile(0.030, 0.700, 0.195, 0.188, "Inputs & Entry Guards",
          "PE / SE FASTQ · HiFi / ONT / Hybrid\nSRA/ENA · contigs+BAM · bins_dir\n--from-step step2 · multi-lib CSV\nBare FASTA ambiguity guard\nnf-core/mag · metaWRAP · TOFU")
    _tile(0.030, 0.478, 0.195, 0.206, "QC, Trim & Dehost",
          "FastQC (zip only) · fastp (JSON only)\nMultiQC (data TSV only, 0 HTML)\nChopper (long reads)\nHostile / minimap2 host removal\nauto_resources.config (RAM clamp)")
    axb.text(0.1275, 0.425, "INPUTS & PREPROCESSING", ha="center", va="center", fontsize=6.5, fontweight="bold", color=MOS_BLUE)

    _rbox(axb, 0.020, 0.088, 0.215, 0.305, fc="white", ec=MOS_BLUE, lw=2.0, r=0.018, z=2)
    _tile(0.030, 0.228, 0.195, 0.148, "Quality & Domain Gate",
          "Tiara (prok/euk/organelle)\nCheckM2 (bacteria/archaea)\nGUNC (chimerism CSS ≤ 0.45)\nEukCC (fungi / eukaryote QC)")
    _tile(0.030, 0.104, 0.195, 0.110, "Dereplication & Quant",
          "skani ANI triangle + nrMAG derep\nCoverM matrix · 6-state index\ncohort_summary.tsv / index.json")
    axb.text(0.1275, 0.056, "QUALITY, DEREP & QUANT", ha="center", va="center", fontsize=6.5, fontweight="bold", color=MOS_BLUE)

    _rbox(axb, 0.258, 0.105, 0.212, 0.780, fc="white", ec=MOS_RED, lw=2.4, r=0.032, z=2)
    _tile(0.268, 0.720, 0.192, 0.148, "Orchestrator & Resume",
          "plan.json · SHA-256 cache diff\nAuto-resume (no flag needed)\nMissing-DB clean isolation\nAuto Slurm/local + GPU (--use-gpu)")
    _tile(0.268, 0.505, 0.192, 0.198, "Assembly, Polish & Map",
          "Short: MEGAHIT · metaSPAdes\nLong: metaMDBG · Flye · hifiasm-meta\nMyloasm · Hybrid: Racon · PyPOLCA\nMap: strobealign · minimap2\nSAMtools · grouped/coassembly")
    _tile(0.268, 0.275, 0.192, 0.212, "Multi-Binner Ensemble",
          "SemiBin2 (short & long-read)\nMetaBAT2 · VAMB · COMEBin (GPU)\nQuickBin · LorBin · REMAG (euk)\nMulti-sample depth binning")
    _tile(0.268, 0.125, 0.192, 0.132, "Refinement & Reassembly",
          "Binette ensemble · DAS Tool\nSPAdes borderline bin reassembly\nBorderline read extraction")
    axb.text(0.364, 0.062, "CORE ENGINE & ORCHESTRATOR", ha="center", va="center", fontsize=6.7, fontweight="bold", color=MOS_RED)

    _rbox(axb, 0.494, 0.460, 0.240, 0.445, fc="white", ec=MOS_GREEN, lw=2.0, r=0.018, z=2)
    _tile(0.504, 0.708, 0.220, 0.180, "Taxonomic & Read Profiling",
          "Sylph (GTDB-R220) · Kraken2 (75 GB)\nSingleM (+ appraise) · HUMAnN 3.9\n(HUMAnN 4 SGB auto-guard)\nGTDB-Tk R220 (--scratch_dir)")
    _tile(0.504, 0.480, 0.220, 0.210, "Functional & Pangenome",
          "Bakta · eggNOG-mapper\nKofamScan · run_dbcan (CAZy)\nMetaEuk (euk genes)\nPanaroo (adaptive -f 0.85)")
    axb.text(0.614, 0.430, "TAXONOMY, ANNOTATION & PANGENOME", ha="center", va="center", fontsize=6.3, fontweight="bold", color=MOS_GREEN)

    _rbox(axb, 0.494, 0.088, 0.240, 0.305, fc="white", ec=MOS_GREEN, lw=2.0, r=0.018, z=2)
    _tile(0.504, 0.225, 0.220, 0.150, "Virome & Plasmid Core",
          "geNomad (virus & plasmid)\nCheckV (completeness/quality)\nvRhyme · PHAMB (VAMB+geNomad)\niPHoP* (host, ext. DB)")
    _tile(0.504, 0.104, 0.220, 0.106, "Planned Gap (explicit)",
          "Dedicated viral de novo assembler\nCross-sample vOTU dereplication")
    axb.text(0.614, 0.056, "VIROME & PLASMID PROFILING", ha="center", va="center", fontsize=6.5, fontweight="bold", color=MOS_GREEN)

    _rbox(axb, 0.758, 0.460, 0.222, 0.445, fc="white", ec=MOS_GREEN, lw=2.0, r=0.018, z=2)
    _tile(0.768, 0.692, 0.202, 0.196, "4 Epistemic Calibration Gates",
          "1. Decoy Pruner + Pruning Alert\n2. Pre-Assembly KO Forecast\n3. Replicon Stratification\n4. τ = 0.30 Fullness Gate")
    _tile(0.768, 0.480, 0.202, 0.194, "Metabolic Modeling & Export",
          "CarveMe (SBML GEMs)\nMICOM LP-FBA (bundled medium)\nmetaverity export (BIOM / R / Py)\ndoctor · status · install-path · 20 cmds")
    axb.text(0.869, 0.430, "CALIBRATION, GEM & CLI", ha="center", va="center", fontsize=6.5, fontweight="bold", color=MOS_GREEN)

    _rbox(axb, 0.758, 0.088, 0.222, 0.305, fc="white", ec=MOS_GREEN, lw=2.0, r=0.018, z=2)
    _tile(0.768, 0.104, 0.202, 0.272, "Extended v1_stack Modules",
          "AMRFinderPlus · MOB-suite\nSpacePHARER · Macrel (AMPs)\nDRAM · MetaPhlAn 4\nPhaseFinder (invertons)\nMetaCHIP (HGT) · EukDetect\ninStrain / CoPTR (strains/growth)\ngutSMASH / antiSMASH (BGCs)")
    axb.text(0.869, 0.056, "EXTENDED MODULES (v1_stack)", ha="center", va="center", fontsize=6.3, fontweight="bold", color=MOS_GREEN)

    for yy in (0.680, 0.240):
        _arr(axb, 0.237, yy, 0.256, yy, MOS_INK, lw=1.2)
        _arr(axb, 0.472, yy, 0.492, yy, MOS_INK, lw=1.2)
        _arr(axb, 0.736, yy, 0.756, yy, MOS_INK, lw=1.2)

    save_fig(fig, "Fig1_architecture_and_routes")


# ---------------------------------------------------------------------------
# Fig 2: Mechanistic Calibration (replicon slope, raincloud, Pareto, CAMI II)
# ---------------------------------------------------------------------------
def build_fig2_mechanistic_calibration() -> None:
    stage_df = pd.read_csv(EVIDENCE_DIR / "phase0_stage_specific_recovery.tsv", sep="\t")
    grt = pd.read_csv(EVIDENCE_DIR / "phase0_genome_recovery_truth.tsv", sep="\t")
    cv_df = pd.read_csv(EVIDENCE_DIR / "phase0_metarecbias_cv_metrics.tsv", sep="\t")
    pareto_df = pd.read_csv(EVIDENCE_DIR / "zymo_pareto_frontier.tsv", sep="\t")
    alert_df = pd.read_csv(EVIDENCE_DIR / "cami_pruning_alert_samples.tsv", sep="\t")

    fig, axes = plt.subplots(2, 2, figsize=(11.2, 8.0))
    fig.subplots_adjust(hspace=0.44, wspace=0.30)

    # a: Stage-specific recovery decay curve (cleaner than raw bars!)
    ax = axes[0, 0]
    panel_label(ax, "a")
    cols = ["assembly_rate", "binning_rate", "correct_host_rate"]
    chr_row = stage_df[stage_df["replicon_type"] == "chromosome"].iloc[0]
    pls_row = stage_df[stage_df["replicon_type"] == "plasmid"].iloc[0]
    cv = [float(chr_row[c]) * 100 for c in cols]
    pv = [float(pls_row[c]) * 100 for c in cols]
    x = np.array([0, 1, 2])
    ax.plot(x, cv, "-o", color=GPN_BLUE, lw=2.2, ms=7.5, label=f"Chromosome (n = {int(chr_row['n_genes']):,})")
    ax.plot(x, pv, "-s", color=GPN_BRICK, lw=2.2, ms=7.0, label=f"Plasmid (n = {int(pls_row['n_genes']):,})")
    ax.fill_between(x, pv, cv, color=GPN_BRICK, alpha=0.09)
    for xi, c, p in zip(x, cv, pv):
        ax.text(xi, c + 2.0, f"{c:.1f}%", ha="center", va="bottom", fontsize=7.2, fontweight="bold", color=GPN_BLUE)
        ax.text(xi, p - 2.6, f"{p:.1f}%", ha="center", va="top", fontsize=7.2, fontweight="bold", color=GPN_BRICK)
    ax.annotate("−77.6% rel. loss\npost-assembly", xy=(1.5, 25.0), xytext=(1.5, 19.5),
                ha="center", va="top", fontsize=6.8, fontweight="bold", color=GPN_BRICK)
    ax.set_xticks(x)
    ax.set_xticklabels(["Assembly\ncontigs", "Genome\nbinning", "Correct host\nlinkage"])
    ax.set_xlim(-0.25, 2.25)
    ax.set_ylim(0, 62)
    ax.set_ylabel("Gene recovery rate (%)")
    ax.set_title("Replicon recovery decay (Phase 0)")
    ax.legend(loc="upper right")

    # b: Half-violin raincloud + box + diamond mean
    ax = axes[0, 1]
    panel_label(ax, "b")
    mis_d = np.log10(np.clip(grt[grt["mag_recovered"] == 0]["expected_mean_depth_x"], 0.05, None)).values
    rec_d = np.log10(np.clip(grt[grt["mag_recovered"] == 1]["expected_mean_depth_x"], 0.05, None)).values
    rng = np.random.default_rng(42)
    for pos, vals, col in ((0, mis_d, GPN_DGRAY), (1, rec_d, GPN_BLUE)):
        vp = ax.violinplot([vals], positions=[pos], widths=0.56, showmedians=False, showextrema=False)
        for body in vp["bodies"]:
            m = np.mean(body.get_paths()[0].vertices[:, 0])
            body.get_paths()[0].vertices[:, 0] = np.clip(body.get_paths()[0].vertices[:, 0], m, np.inf)
            body.set_facecolor(col)
            body.set_alpha(0.32)
            body.set_edgecolor(col)
            body.set_linewidth(0.8)
        ax.scatter(pos - 0.14 + rng.normal(0, 0.032, len(vals)), vals, s=11, alpha=0.52, color=col, edgecolors="none", zorder=2)
        q1, med, q3 = np.percentile(vals, [25, 50, 75])
        ax.plot([pos, pos], [q1, q3], color=MOS_INK, lw=2.2, zorder=4)
        ax.scatter([pos], [med], marker="D", s=34, facecolor="white", edgecolor=MOS_INK, lw=1.0, zorder=5)
    loco = cv_df[cv_df["split_type"] == "Leave-One-community_id-Out"].set_index("model")
    ax.text(0.03, 0.96,
            f"LOCO CV (n = 330, 10 comms)\nCheckM2:  AUROC {loco.loc['TruthMatched_CheckM2','auroc']:.3f} · Brier {loco.loc['TruthMatched_CheckM2','brier_score']:.3f}\n"
            f"LightGBM: AUROC {loco.loc['Oracle_LightGBM','auroc']:.3f} · Brier {loco.loc['Oracle_LightGBM','brier_score']:.3f}",
            transform=ax.transAxes, va="top", ha="left", fontsize=6.6, color="#333333")
    ax.set_xticks([0, 1])
    ax.set_xticklabels([f"Missed\n(n = {len(mis_d)})", f"Recovered\n(n = {len(rec_d)})"])
    ax.set_yticks([-1, 0, 1, 2])
    ax.set_yticklabels(["0.1×", "1×", "10×", "100×"])
    ax.set_xlim(-0.45, 1.45)
    ax.set_ylim(-1.4, 2.55)
    ax.set_ylabel(r"Expected mean depth ($\log_{10}$)")
    ax.set_title("Coverage cliff & KO forecasting")

    # c: Zymo Pareto frontier
    ax = axes[1, 0]
    panel_label(ax, "c")
    ax.axvspan(-4, 5, color="#ECF3F9", zorder=0, label="FP ≤ 5% target")
    tau_rows = pareto_df[pareto_df["method"].str.startswith("metauq_fp_gated")].sort_values("absent_fp_rate")
    ax.plot(tau_rows["absent_fp_rate"] * 100, tau_rows["rmse"], "-o", color=GPN_BLUE, lw=1.8, ms=4.5, label="MetaVerity frontier")
    t03 = tau_rows[tau_rows["tau"] == 0.30].iloc[0]
    ax.scatter([t03["absent_fp_rate"] * 100], [t03["rmse"]], s=85, color=GPN_TAN, zorder=6, edgecolor=MOS_INK, lw=0.9)
    ax.annotate(f"Default τ = 0.30\nRMSE {t03['rmse']:.4f} · FP {t03['absent_fp_rate']*100:.2f}%",
                xy=(t03["absent_fp_rate"] * 100, t03["rmse"]), xytext=(19, 0.162),
                arrowprops=dict(arrowstyle="->", color=MOS_INK, lw=0.8), fontsize=6.9, fontweight="bold", color=MOS_INK)
    for key, (lbl, col, mk, (dx, dy)) in {
        "raw": ("Raw", GPN_DGRAY, "s", (4, 0.002)),
        "inverse_completeness": ("1/Comp.", GPN_BLUE, "^", (4, 0.001)),
        "eisenhofer": ("Eisenhofer", GPN_PLUM, "D", (3, -0.003)),
        "metapoap_binomial_k3": ("MetaPOAP (k=3)", GPN_BRICK, "X", (-3, 0.003)),
    }.items():
        row = pareto_df[pareto_df["method"] == key].iloc[0]
        xv, yv = float(row["absent_fp_rate"]) * 100, float(row["rmse"])
        ax.scatter([xv], [yv], s=52, color=col, marker=mk, zorder=5, edgecolor="white", lw=0.5)
        ax.text(xv + dx, yv + dy, f"{lbl} ({yv:.3f}, {xv:.1f}%)", fontsize=6.5, color=col,
                ha="right" if dx < 0 else "left", va="center", fontweight="bold")
    ax.set_xlim(-4, 106)
    ax.set_ylim(0.140, 0.199)
    ax.set_xlabel("Absent-module false positive rate (%)")
    ax.set_ylabel("Module fullness RMSE (n = 46,800)")
    ax.set_title("Pathway fullness Pareto frontier (Zymo)")
    ax.legend(loc="lower right", fontsize=6.8)

    # d: CAMI II lollipop rescue
    ax = axes[1, 1]
    panel_label(ax, "d")
    x_pos = np.arange(len(alert_df))
    prec = alert_df["precision"].values * 100
    rec = alert_df["recall"].values * 100
    mouse = alert_df["environment"].values == "mouse"
    sx = int(mouse.sum()) - 0.5
    ax.axvline(sx, color="#D0D4D9", ls="--", lw=0.8)
    for i, (pr, rc, m) in enumerate(zip(prec, rec, mouse)):
        col = GPN_BLUE if m else GPN_PLUM
        ax.plot([i - 0.14, i - 0.14], [0, pr], color=col, lw=2.0, zorder=2)
        ax.scatter([i - 0.14], [pr], s=42, color=col, zorder=3, label="Precision (Mouse / Marine)" if i == 0 else "")
        ax.text(i - 0.14, pr + 2.5, f"{pr:.0f}", ha="center", va="bottom", fontsize=6.2, color=col, fontweight="bold")
        ax.plot([i + 0.14, i + 0.14], [0, rc], color=GPN_TAN, lw=2.0, zorder=2)
        ax.scatter([i + 0.14], [rc], s=42, marker="s", color=GPN_TAN, zorder=3, label="Recall (100% all)" if i == 0 else "")
    ax.text((sx - 0.5) / 2, 118, f"Mouse\nmean {prec[mouse].mean():.1f}%", ha="center", fontsize=6.7, color=GPN_BLUE, fontweight="bold")
    ax.text((sx + len(alert_df) - 0.5) / 2, 118, f"Marine\nmean {prec[~mouse].mean():.1f}%", ha="center", fontsize=6.7, color=GPN_PLUM, fontweight="bold")
    ax.set_xticks(x_pos)
    ax.set_xticklabels([f"S{r['sample'].split('_')[-1]}" for _, r in alert_df.iterrows()])
    ax.set_ylim(0, 136)
    ax.set_ylabel("Holdout alert score (%)")
    ax.set_xlabel("CAMI II sample ID")
    ax.set_title("CAMI II pruning alert rescue (8/8)", pad=22)
    ax.legend(loc="lower center", bbox_to_anchor=(0.5, 1.005), ncol=2, fontsize=6.6)

    save_fig(fig, "Fig2_stage_collapse_and_uncertainty")


# ---------------------------------------------------------------------------
# Fig 3: 4-Way Mori Mock + Real Human Gut PDAC-6 (vs nf-core/mag, TOFU, metaWRAP!)
# ---------------------------------------------------------------------------
def build_fig3_competitor_benchmark() -> None:
    comb4 = pd.read_csv(EVIDENCE_DIR / "mori_4way_combined_metrics.tsv", sep="\t")
    bins4 = pd.read_csv(EVIDENCE_DIR / "mori_4way_per_bin.tsv", sep="\t")
    samp = bins4[bins4["sample"].isin(["DRR466876_Cell", "DRR466894_DNA"])].copy()
    sub_comb = comb4[comb4["sample"].isin(["DRR466876_Cell", "DRR466894_DNA"])]

    mv_p6 = pd.read_csv(EVIDENCE_DIR / "metaverity_pdac6_per_bin.tsv", sep="\t")
    nfm_p6 = pd.read_csv(EVIDENCE_DIR / "nfcore_mag_pdac6_per_bin.tsv", sep="\t")
    tofu_p6_path = EVIDENCE_DIR / "tofu_pdac6_per_bin.tsv"
    tofu_p6 = pd.read_csv(tofu_p6_path, sep="\t") if tofu_p6_path.exists() else None

    pipe_order = ["metauq", "tofu_maapo", "metawrap", "nfcore_mag"]
    pipe_labels = {
        "metauq": "MetaVerity",
        "tofu_maapo": "TOFU-MAaPO 1.6.0",
        "metawrap": "metaWRAP 1.3.2",
        "nfcore_mag": "nf-core/mag 3.4.0",
    }
    pipe_colors = {
        "metauq": GPN_BLUE,
        "tofu_maapo": GPN_TAN,
        "metawrap": GPN_PLUM,
        "nfcore_mag": GPN_BRICK,
    }

    fig = plt.figure(figsize=(13.2, 8.9))
    gs = fig.add_gridspec(2, 3, hspace=0.46, wspace=0.38, width_ratios=[1.15, 1.0, 0.95])

    # --- ROW 1: Mori 18-genome ground-truth mock (4 pipelines, n=36 MAGs each) ---
    # a: 4-way quality & purity grouped bars
    ax = fig.add_subplot(gs[0, 0])
    panel_label(ax, "a")
    stats = {}
    for p in pipe_order:
        sc = sub_comb[sub_comb["pipeline"] == p]
        sb = samp[samp["pipeline"] == p]
        stats[p] = {
            "HQ rate": 100.0 * sc["hq_bins"].sum() / sc["n_bins"].sum(),
            "GUNC pass": 100.0 * sc["gunc_pass"].sum() / sc["gunc_evaluated"].sum(),
            "skani ≥85%": 100.0 * sc["skani_rec_99_85_95"].sum() / 36.0,
            "Purity": sb["skani_align_query"].mean(),
            "N50": sb["contig_n50"].median() / 1e3,
        }
    metrics = ["HQ rate", "GUNC pass", "skani ≥85%", "Purity"]
    x = np.arange(len(metrics))
    bw = 0.20
    for idx, p in enumerate(pipe_order):
        vals = [stats[p][m] for m in metrics]
        bars = ax.bar(x + (idx - 1.5) * bw, vals, width=bw, color=pipe_colors[p],
                      edgecolor="white", lw=0.4, label=pipe_labels[p])
        for b, v in zip(bars, vals):
            if p in ("metauq", "nfcore_mag") or v < 85:
                ax.text(b.get_x() + b.get_width() / 2, v + 0.7, f"{v:.1f}",
                        ha="center", va="bottom", fontsize=5.1, fontweight="bold" if p == "metauq" else "normal",
                        color=pipe_colors[p] if p == "metauq" else "#444444")
    ax.set_xticks(x)
    ax.set_xticklabels(["HQ\n(≥90/≤5%)", "GUNC\nnon-chim.", "skani ≥85%\nRef/≥95% Q", "Mean\npurity"])
    ax.set_ylim(66, 108)
    ax.set_ylabel("Percentage (n = 36 MAGs)")
    ax.set_title("Mori 4-way accuracy (16 CPU / 128 GiB)", pad=32)
    ax.legend(loc="lower center", bbox_to_anchor=(0.5, 1.005), ncol=2, fontsize=6.3, columnspacing=1.2)

    # b: Horizontal GPN-Star diamond-mean GUNC CSS boxplots
    ax = fig.add_subplot(gs[0, 1])
    panel_label(ax, "b", x=-0.26)
    pos = np.arange(len(pipe_order))[::-1]
    css_list = [samp[samp["pipeline"] == p]["gunc_css"].astype(float).values for p in pipe_order]
    bp = ax.boxplot(css_list, positions=pos, vert=False, widths=0.48, patch_artist=True,
                    showfliers=True, flierprops=dict(marker="d", ms=3.0, markerfacecolor="#333333", markeredgecolor="none"),
                    boxprops=dict(lw=0.75, color="#333333"), whiskerprops=dict(lw=0.75, color="#333333"),
                    capprops=dict(lw=0.75, color="#333333"), medianprops=dict(lw=1.1, color=MOS_INK))
    for patch, p in zip(bp["boxes"], pipe_order):
        patch.set_facecolor(pipe_colors[p])
        patch.set_alpha(0.86)
    for y0, vals, p in zip(pos, css_list, pipe_order):
        nfail = int((vals > 0.45).sum())
        ax.scatter([np.mean(vals)], [y0], marker="D", s=22, facecolor="white", edgecolor=MOS_INK, lw=0.85, zorder=5)
        ax.text(1.03, y0, f"{nfail}/36 fail", va="center", ha="left", fontsize=6.1,
                fontweight="bold" if p == "metauq" else "normal",
                color=GPN_BLUE if p == "metauq" else "#444444")
    ax.axvline(0.45, color=GPN_BRICK, ls="--", lw=0.95)
    ax.set_yticks(pos)
    ax.set_yticklabels(["MetaVerity", "TOFU-MAaPO", "metaWRAP", "nf-core/mag"], fontsize=7.1)
    ax.set_xlim(-0.04, 1.32)
    ax.set_xticks([0.0, 0.2, 0.4, 0.6, 0.8, 1.0])
    ax.set_xlabel("Per-bin GUNC CSS (limit 0.45)")
    ax.set_title("Chimera score (4× fewer vs nf-core)", pad=14)

    # c: 4-way normalized polar radar profile (pure white interior)
    ax_p = fig.add_subplot(gs[0, 2], projection="polar")
    ax_p.text(-0.22, 1.13, "c", transform=ax_p.transAxes, fontsize=11.5, fontweight="bold", color=MOS_INK)
    axes_lbl = ["HQ\nrate", "GUNC\npass", "skani\n≥85%", "Purity", "Contig\nN50", "Scope"]
    max_n50 = max(stats[p]["N50"] for p in pipe_order)
    scope_n = {"metauq": 100.0, "tofu_maapo": 15.0, "metawrap": 8.0, "nfcore_mag": 35.0}
    angles = np.linspace(0, 2 * np.pi, len(axes_lbl), endpoint=False).tolist() + [0.0]
    ax_p.set_theta_offset(np.pi / 2)
    ax_p.set_theta_direction(-1)
    ax_p.set_xticks(angles[:-1])
    ax_p.set_xticklabels(axes_lbl, fontsize=6.6, color=MOS_INK)
    ax_p.tick_params(axis="x", pad=8)
    ax_p.set_rlim(0, 108)
    ax_p.set_yticks([50, 100])
    ax_p.set_yticklabels(["50", "100"], fontsize=5.6, color=GPN_DGRAY)
    ax_p.grid(color="#DCDCDC", lw=0.6)
    ax_p.spines["polar"].set_color("#DCDCDC")
    for p in pipe_order:
        s = stats[p]
        vals = [s["HQ rate"], s["GUNC pass"], s["skani ≥85%"], s["Purity"], s["N50"] / max_n50 * 100.0, scope_n[p]]
        ax_p.plot(angles, vals + vals[:1], color=pipe_colors[p], lw=1.7 if p == "metauq" else 1.25, label=pipe_labels[p])
    ax_p.set_title("Normalized 4-way profile", fontsize=8.8, fontweight="bold", pad=22)

    # --- ROW 2: Real Human Gut Cohort (PDAC-6, matching TOFU-MAaPO protocol!) ---
    samples_p6 = ["ERR9295257", "ERR9295268", "ERR9295240", "ERR9295235", "ERR9190650", "ERR9190638"]

    # d: Per-sample real human gut MAG yield
    ax = fig.add_subplot(gs[1, 0])
    panel_label(ax, "d")
    xs = np.arange(len(samples_p6))
    arms = [("MetaVerity", mv_p6, GPN_BLUE)]
    if tofu_p6 is not None and len(tofu_p6) > 0:
        arms.append(("TOFU-MAaPO 1.6.0", tofu_p6, GPN_TAN))
    arms.append(("nf-core/mag 3.4.0", nfm_p6, GPN_BRICK))
    w = 0.78 / len(arms)
    for idx, (lbl, df, col) in enumerate(arms):
        cnts = [int((df["sample"] == s).sum()) for s in samples_p6]
        off = (idx - (len(arms) - 1) / 2) * w
        bars = ax.bar(xs + off, cnts, width=w, color=col, edgecolor="white", lw=0.4, label=f"{lbl} ({sum(cnts)} total)")
        for b, v in zip(bars, cnts):
            ax.text(b.get_x() + b.get_width() / 2, v + 1.2, f"{v}", ha="center", va="bottom",
                    fontsize=5.3 if len(arms) > 2 else 6.2, fontweight="bold" if lbl == "MetaVerity" else "normal", color=col)
    ax.set_xticks(xs)
    ax.set_xticklabels([s.replace("ERR", "") for s in samples_p6], rotation=28, ha="right", fontsize=6.9)
    ax.set_ylim(0, 88)
    ax.set_ylabel("Recovered MAGs per sample")
    ax.set_xlabel("Real human gut PDAC sample (ERR ID)")
    ax.set_title("Real gut PDAC-6 yield (5 win, 1 tie / 6)", pad=42 if len(arms) > 2 else 22)
    ax.legend(loc="lower center", bbox_to_anchor=(0.5, 1.005), ncol=1 if len(arms) > 2 else 2, fontsize=6.1)

    # e: Real gut completeness vs contamination scatter
    ax = fig.add_subplot(gs[1, 1])
    panel_label(ax, "e", x=-0.20)
    ax.add_patch(Rectangle((90, 0), 11.2, 5.0, facecolor="#EEF4F9", edgecolor=GPN_BLUE, lw=0.75, ls="--", zorder=0))
    ax.scatter(nfm_p6["completeness"], nfm_p6["contamination"], s=16, alpha=0.62, color=GPN_BRICK,
               marker="^", edgecolors="none", label="nf-core/mag (n=102)", zorder=2)
    if tofu_p6 is not None and len(tofu_p6) > 0:
        ax.scatter(tofu_p6["completeness"], tofu_p6["contamination"], s=16, alpha=0.64, color=GPN_TAN,
                   marker="s", edgecolors="none", label="TOFU-MAaPO (n=122)", zorder=2.5)
    ax.scatter(mv_p6["completeness"], mv_p6["contamination"], s=19, alpha=0.76, color=GPN_BLUE,
               edgecolors="none", label="MetaVerity (n=142)", zorder=3)
    ax.text(95.6, 5.3, "HQ zone\n(≥90 / ≤5%)", ha="center", va="bottom", fontsize=5.8, color=GPN_BLUE,
            bbox=dict(boxstyle="round,pad=0.14", fc="white", ec="none", alpha=0.88), zorder=5)
    ax.set_xlim(48, 101.6)
    ax.set_ylim(-0.3, 10.6)
    ax.set_xlabel("CheckM2 completeness (%)")
    ax.set_ylabel("CheckM2 contamination (%)")
    ax.set_title("PDAC-6 MAG quality distribution", pad=32 if (tofu_p6 is not None and len(tofu_p6) > 0) else 22)
    ax.legend(loc="lower center", bbox_to_anchor=(0.5, 1.005), ncol=2, fontsize=6.0, columnspacing=0.9)

    # f: Stacked HQ / MQ / LQ MAGs + honest trade-off summary
    ax = fig.add_subplot(gs[1, 2])
    panel_label(ax, "f", x=-0.20)

    def _tiers(df):
        hq = int(((df["completeness"] >= 90) & (df["contamination"] <= 5)).sum())
        mq = int(((df["completeness"] >= 50) & (df["contamination"] <= 10) & ~((df["completeness"] >= 90) & (df["contamination"] <= 5))).sum())
        lq = len(df) - hq - mq
        return hq, mq, lq

    arm_labels = [a[0].replace(" 3.4.0", "").replace(" 1.6.0", "") for a in arms]
    tiers = [_tiers(a[1]) for a in arms]
    xt = np.arange(len(arms))
    hqs = [t[0] for t in tiers]
    mqs = [t[1] for t in tiers]
    lqs = [t[2] for t in tiers]
    ax.bar(xt, hqs, width=0.56, color=GPN_BLUE, label="HQ (≥90 / ≤5%)")
    ax.bar(xt, mqs, width=0.56, bottom=hqs, color=GPN_TAN, alpha=0.88, label="MQ (≥50 / ≤10%)")
    ax.bar(xt, lqs, width=0.56, bottom=np.array(hqs) + np.array(mqs), color=GPN_LGRAY, label="LQ")
    for i, (h, m, l) in enumerate(tiers):
        ax.text(i, h / 2, f"{h}\nHQ", ha="center", va="center", fontsize=6.4, fontweight="bold", color="white")
        ax.text(i, h + m / 2, f"{m}\nMQ", ha="center", va="center", fontsize=5.9, color=MOS_INK)
        ax.text(i, h + m + l + 2.5, f"{h+m+l}", ha="center", va="bottom", fontsize=7.6, fontweight="bold", color=MOS_INK)
    ax.set_xticks(xt)
    ax.set_xticklabels(arm_labels, fontsize=6.8, fontweight="bold")
    ax.set_ylim(0, 174)
    ax.set_ylabel("Total MAGs (PDAC-6)")
    ax.set_title("HQ + MQ yield (80 vs 74 vs 59 HQ)", pad=32)
    ax.legend(loc="lower center", bbox_to_anchor=(0.5, 1.005), ncol=2, fontsize=6.0, columnspacing=0.9)

    fig.text(
        0.5, -0.020,
        "Equal allocation (16 CPU / 128 GiB). Mori mock scored uniformly by CheckM2+GUNC+skani (n=36 MAGs/arm); "
        "ATLAS 2.18.2 default error_correction discarded 99.78% of DRR466894 reads and failed BBMerge.\n"
        "PDAC-6: MetaVerity 142 MAGs (80 HQ, 86/98 nrMAG GUNC, med N50 16.6 kb); "
        "TOFU-MAaPO 1.6.0 122 MAGs (74 HQ, 104/122 GUNC, med N50 27.1 kb; SemiBin2 output_bins rescued & ERR9190650 COMEBin run on A100); "
        "nf-core/mag 3.4.0 102 MAGs (59 HQ, 72/102 GUNC, med N50 29.3 kb, 4h53m).",
        ha="center", va="top", fontsize=6.2, color="#4A4F55", linespacing=1.35,
    )

    save_fig(fig, "Fig3_competitor_benchmark")


# ---------------------------------------------------------------------------
# Fig 4: 3-Arm Engineering Resilience & PDAC-49 Decoy Pruning
# ---------------------------------------------------------------------------
def build_fig4_resilience_and_parslet() -> None:
    parslet_sum = pd.read_csv(EVIDENCE_DIR / "pdac49_parslet_summary.tsv", sep="\t")
    top20 = pd.read_csv(EVIDENCE_DIR / "pdac49_parslet_top20.tsv", sep="\t")

    fig = plt.figure(figsize=(11.4, 7.7))
    gs = fig.add_gridspec(2, 2, height_ratios=[1.0, 1.15], hspace=0.46, wspace=0.46)

    ax = fig.add_subplot(gs[0, 0])
    panel_label(ax, "a", x=-0.22)
    entries = [
        ("H1: Arm A (cold)",     1698.0, GPN_LGRAY, "21 done"),
        ("H1: Arm B (cold)",     1885.0, GPN_MGRAY, "24 done"),
        ("H1: Arm C (cached)",      9.0, GPN_BLUE,  "24 cached · 209×"),
        ("F1: Arm A (OOM)",       179.0, GPN_LGRAY, "FAIL"),
        ("F1: Arm B (OOM)",       178.0, GPN_MGRAY, "FAIL"),
        ("F1: Arm C (OOM)",       182.0, GPN_BLUE,  "PASS · 17 cached"),
        ("F2: Arm B (cold)",     1885.0, GPN_MGRAY, "24 done"),
        ("F2: Arm C (DB-swap)",    40.0, GPN_BLUE,  "13 cached · 47.1×"),
    ]
    ys = [0, 1, 2, 3.6, 4.6, 5.6, 7.2, 8.2]
    for y, (lbl, val, col, tag) in zip(ys, entries):
        ax.barh(y, val, height=0.62, color=col)
        ax.text(val * 1.18, y, f"{val:.0f}s  {tag}", va="center", ha="left", fontsize=6.4,
                fontweight="bold" if col == GPN_BLUE else "normal",
                color=GPN_BLUE if col == GPN_BLUE else MOS_INK)
    ax.set_xscale("log")
    ax.set_xlim(1, 75000)
    ax.set_yticks(ys)
    ax.set_yticklabels([e[0] for e in entries], fontsize=7.0)
    ax.invert_yaxis()
    ax.set_xlabel(r"Wall-clock runtime (s, $\log_{10}$)")
    ax.set_title("3-arm resilience runtime (ds1_mori)")

    ax = fig.add_subplot(gs[0, 1])
    panel_label(ax, "b", x=-0.16)
    metrics = ["S1 schema\nguard", "F1 OOM-137\nrecovery", "H1 re-run\nreuse", "F2 DB-swap\nreuse"]
    xp = np.arange(len(metrics))
    bw = 0.25
    ax.bar(xp - bw, [0, 0, 0, 0], width=bw, color=GPN_LGRAY, label="Arm A")
    ax.bar(xp, [100, 0, 0, 0], width=bw, color=GPN_PLUM, label="Arm B")
    bc = ax.bar(xp + bw, [100, 100, 100, 13.0 / 24.0 * 100.0], width=bw, color=GPN_BLUE, label="Arm C (MetaVerity)")
    for b in bc:
        ax.text(b.get_x() + b.get_width() / 2, b.get_height() + 2.5, f"{b.get_height():.0f}%",
                ha="center", va="bottom", fontsize=6.8, fontweight="bold", color=GPN_BLUE)
    ax.set_xticks(xp)
    ax.set_xticklabels(metrics, fontsize=7.1)
    ax.set_ylim(0, 126)
    ax.set_ylabel("Resilience / reuse rate (%)")
    ax.set_title("Guardrail, recovery & cache reuse", pad=22)
    ax.legend(loc="lower center", bbox_to_anchor=(0.5, 1.005), ncol=3, fontsize=6.9)

    ax = fig.add_subplot(gs[1, 0])
    panel_label(ax, "c", x=-0.22)
    raw_row = parslet_sum[parslet_sum["pipeline_arm"] == "raw_uncalibrated_sylph"].iloc[0]
    prn_row = parslet_sum[parslet_sum["pipeline_arm"] == "metauq_decoy_pruned_parslet"].iloc[0]
    cats = ["Detected\n(/ 2,000)", "Prev. ≥15%\n(/ 500)", "DE external\nAUROC"]
    rv = [raw_row["total_species_detected"] / 2000 * 100, raw_row["spain_prevalent_species_ge15pct"] / 500 * 100, raw_row["germany_external_auroc"] * 100]
    pv = [prn_row["total_species_detected"] / 2000 * 100, prn_row["spain_prevalent_species_ge15pct"] / 500 * 100, prn_row["germany_external_auroc"] * 100]
    rl = [f"{int(raw_row['total_species_detected']):,}", f"{int(raw_row['spain_prevalent_species_ge15pct'])}", f"{raw_row['germany_external_auroc']:.3f}"]
    pl = [f"{int(prn_row['total_species_detected']):,}\n(−37%)", f"{int(prn_row['spain_prevalent_species_ge15pct'])}\n(−44%)", f"{prn_row['germany_external_auroc']:.3f}\n(tied)"]
    xc = np.arange(len(cats))
    w = 0.34
    br = ax.bar(xc - w / 2, rv, width=w, color=GPN_LGRAY, label="Raw Sylph")
    bp = ax.bar(xc + w / 2, pv, width=w, color=GPN_BLUE, label="MetaVerity decoy-pruned")
    for b, lbl in zip(br, rl):
        ax.text(b.get_x() + b.get_width() / 2, b.get_height() + 2.0, lbl, ha="center", va="bottom", fontsize=6.7, color=MOS_INK)
    for b, lbl in zip(bp, pl):
        ax.text(b.get_x() + b.get_width() / 2, b.get_height() + 2.0, lbl, ha="center", va="bottom", fontsize=6.5, fontweight="bold", color=GPN_BLUE)
    ax.set_xticks(xc)
    ax.set_xticklabels(cats)
    ax.set_ylim(0, 122)
    ax.set_ylabel("Scaled percentage (%)")
    ax.set_title("PDAC-49 spurious taxa pruning", pad=22)
    ax.legend(loc="lower center", bbox_to_anchor=(0.5, 1.005), ncol=2, fontsize=6.8)

    ax = fig.add_subplot(gs[1, 1])
    panel_label(ax, "d", x=-0.38)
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
    ax.axvline(0, color="#888888", lw=0.7)
    for idx, row in top12.iterrows():
        ax.plot([row["es_auc_delta"], row["de_auc_delta"]], [idx, idx], color="#D6D6D6", lw=1.5, zorder=1)
        if int(row["sign_concordant"]) == 1:
            ax.text(max(row["es_auc_delta"], row["de_auc_delta"], 0.0) + 0.025, idx, "*",
                    va="center", ha="left", fontsize=9.0, fontweight="bold", color=GPN_BRICK)
    ax.scatter(top12["es_auc_delta"], yy, s=38, color=GPN_BLUE, label="Spain (n = 38)", zorder=3)
    ax.scatter(top12["de_auc_delta"], yy, s=38, color=GPN_TAN, label="Germany (n = 11)", zorder=3)
    ax.set_yticks(yy)
    ax.set_yticklabels(top12["short_name"], fontsize=7.0, style="italic")
    ax.set_xlim(-0.56, 0.34)
    ax.set_xlabel("AUC shift (PC − CTR; * sign-concordant)")
    ax.set_title("Top 12 Parslet biomarkers (Spain vs DE)", pad=22)
    ax.legend(loc="lower center", bbox_to_anchor=(0.45, 1.005), ncol=2, fontsize=6.9)

    save_fig(fig, "Fig4_engineering_resilience_ablation")


# ---------------------------------------------------------------------------
# Fig 5: Balanced PDAC-16 Multi-Omic & Community Metabolic Modeling
# ---------------------------------------------------------------------------
def build_fig5_pdac_clinical() -> None:
    cat = pd.read_csv(EVIDENCE_DIR / "pdac16_nrmag_catalog.tsv", sep="\t")
    samp = pd.read_csv(EVIDENCE_DIR / "pdac16_sample_summary.tsv", sep="\t")
    diff_ab = pd.read_csv(EVIDENCE_DIR / "pdac16_nrmag_diff_abundance.tsv", sep="\t")
    diff_fl = pd.read_csv(EVIDENCE_DIR / "pdac16_micom_flux_diff.tsv", sep="\t")

    fig = plt.figure(figsize=(11.8, 8.2))
    gs = fig.add_gridspec(2, 2, hspace=0.46, wspace=0.48)

    ax = fig.add_subplot(gs[0, 0])
    panel_label(ax, "a", x=-0.16)
    ax.add_patch(Rectangle((90, 0), 11.2, 5.0, facecolor="#EEF4F9", edgecolor=GPN_BLUE, lw=0.75, ls="--", zorder=0))
    gpass = cat["gunc_pass"] == True
    ax.scatter(cat.loc[gpass, "completeness"], cat.loc[gpass, "contamination"],
               s=22, alpha=0.80, color=GPN_BLUE, edgecolors="none", zorder=3,
               label=f"GUNC pass ({gpass.sum()}/{len(cat)}, {gpass.mean()*100:.1f}%)")
    ax.scatter(cat.loc[~gpass, "completeness"], cat.loc[~gpass, "contamination"],
               s=26, alpha=0.86, marker="x", color=GPN_BRICK, lw=0.95, zorder=4,
               label=f"GUNC flagged ({(~gpass).sum()}/{len(cat)})")
    hq_n = int(((cat["completeness"] >= 90) & (cat["contamination"] <= 5)).sum())
    ax.text(95.6, 5.3, f"HQ: {hq_n}/{len(cat)} ({hq_n/len(cat)*100:.1f}%)", ha="center", fontsize=6.6, fontweight="bold", color=GPN_BLUE)
    ax.text(0.03, 0.96,
            f"162 nrMAGs (252 bins) · 17,544 Panaroo\nMedian {cat['completeness'].median():.1f}% comp. / {cat['contamination'].median():.2f}% cont.",
            transform=ax.transAxes, va="top", ha="left", fontsize=6.4, color="#333333",
            bbox=dict(boxstyle="round,pad=0.25", fc="white", ec="#E0E0E0", lw=0.5, alpha=0.92), zorder=5)
    ax.set_xlabel("CheckM2 completeness (%)")
    ax.set_ylabel("CheckM2 contamination (%)")
    ax.set_xlim(48, 101.6)
    ax.set_ylim(-0.3, 10.8)
    ax.set_title("PDAC-16 nrMAG quality & GUNC (n = 162)")
    ax.legend(loc="lower left", fontsize=6.5, frameon=True, facecolor="white",
              edgecolor="#E0E0E0", framealpha=0.92, borderpad=0.35)

    ax = fig.add_subplot(gs[0, 1])
    panel_label(ax, "b", x=-0.16)
    samp_s = samp.sort_values(["cohort", "group", "micom_modeled_abundance_pct"], ascending=[False, True, False]).reset_index(drop=True)
    x = np.arange(len(samp_s))
    ax.bar(x, samp_s["micom_modeled_abundance_pct"],
           color=[GPN_BRICK if g == "PC" else GPN_BLUE for g in samp_s["group"]], width=0.72)
    med_cov = samp_s["micom_modeled_abundance_pct"].median()
    ax.axhline(med_cov, color=MOS_INK, ls="--", lw=0.8)
    ax.axvline(11.5, color="#CCCCCC", ls=":", lw=0.9)
    ax.text(5.5, 84, "Spain (n = 12)", ha="center", fontsize=6.9, color="#444444")
    ax.text(13.5, 84, "Germany\n(n = 4)", ha="center", fontsize=6.7, color="#444444")
    for i, r in samp_s.iterrows():
        ax.text(i, r["micom_modeled_abundance_pct"] + 1.5, f"{int(r['micom_models_active'])}",
                ha="center", va="bottom", fontsize=5.6, color=MOS_INK, zorder=5,
                bbox=dict(boxstyle="square,pad=0.14", fc="white", ec="none", alpha=0.96))
    handles = [
        Patch(facecolor=GPN_BRICK, label="PC (n = 8)"),
        Patch(facecolor=GPN_BLUE, label="CTR (n = 8)"),
        plt.Line2D([0], [0], color=MOS_INK, ls="--", lw=0.8, label=f"Median {med_cov:.1f}%"),
    ]
    ax.set_xticks(x)
    ax.set_xticklabels([s.replace("ERR", "") for s in samp_s["sample_id"]], rotation=50, ha="right", fontsize=6.2)
    ax.set_ylim(0, 94)
    ax.set_ylabel("MICOM modeled abundance (%)")
    ax.set_xlabel("Sample ERR ID (top = active GEM count)")
    ax.set_title("Per-sample MICOM coverage (16/16)", pad=22)
    ax.legend(handles=handles, loc="lower center", bbox_to_anchor=(0.5, 1.005), ncol=3, fontsize=6.7)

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
    ax.axvline(0, color="#888888", lw=0.7)
    for idx, r in top_ab.iterrows():
        ax.plot([r["es_delta"], r["de_delta"]], [idx, idx], color="#D6D6D6", lw=1.4, zorder=1)
        ax.text(0.05, idx, f"p={r['mwu_p']:.3f}", va="center", ha="left", fontsize=6.1, color="#555555")
    ax.scatter(top_ab["es_delta"], y, s=38, color=GPN_BLUE, label="Spain (6 vs 6)", zorder=3)
    ax.scatter(top_ab["de_delta"], y, s=38, color=GPN_TAN, label="Germany (2 vs 2)", zorder=3)
    ax.set_yticks(y)
    ax.set_yticklabels(top_ab["label"], fontsize=6.8, style="italic")
    ax.set_xlim(-1.60, 0.44)
    ax.set_xlabel("Relative abundance Δ (PC − CTR, %)")
    ax.set_title("Top 10 exploratory nrMAGs (21/21 concordant)", pad=22)
    ax.legend(loc="lower center", bbox_to_anchor=(0.45, 1.005), ncol=2, fontsize=6.8)

    ax = fig.add_subplot(gs[1, 1])
    panel_label(ax, "d", x=-0.28)
    top_fl = diff_fl.head(10).copy().iloc[::-1].reset_index(drop=True)
    yf = np.arange(len(top_fl))
    pc_eff = -top_fl["rank_biserial"].values
    ax.axvline(0, color="#888888", lw=0.7)
    for idx, (val, r) in enumerate(zip(pc_eff, top_fl.itertuples())):
        col = GPN_BRICK if val > 0 else GPN_BLUE
        ax.plot([0, val], [idx, idx], color=col, lw=1.5, zorder=2)
        ax.scatter([val], [idx], s=36, color=col, zorder=3)
        ax.text(val + (0.045 if val >= 0 else -0.045), idx, f"p={r.mwu_p:.4f}",
                va="center", ha="left" if val >= 0 else "right", fontsize=6.0, color="#555555")
    ax.set_yticks(yf)
    ax.set_yticklabels(top_fl["reaction"], fontsize=7.0)
    ax.set_xlim(-1.38, 1.38)
    ax.set_xlabel("PC enrichment (−rank-biserial: +PC red / −CTR blue)")
    ax.set_title("Top 10 exploratory MICOM fluxes (405/425 concordant)")
    fig.text(0.5, -0.01,
             "Exploratory Mann–Whitney U tests (n = 16 balanced; min BH-FDR = 0.328 nrMAG, 0.404 MICOM lp_fba_supplemented). "
             "All displayed features in c and d are sign-concordant across Spain and Germany.",
             ha="center", va="top", fontsize=6.5, color="#555555")

    save_fig(fig, "Fig5_pdac16_multiomic_clinical")


# ---------------------------------------------------------------------------
# Fig 6: Fresh Zero-Cache Verification Matrix (T01–T19 + summary strip)
# ---------------------------------------------------------------------------
def build_fig6_fresh_verification() -> None:
    fdir = EVIDENCE_DIR / "routes_fresh"
    stage_cols = ["qc", "assembly", "binning", "quality", "taxonomy", "abundance", "annotation", "models", "virome"]
    stage_names = ["QC", "Assembly", "Binning", "Quality", "Taxonomy", "Abundance", "Annotation", "Models/GEM", "Virome"]
    nice = {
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
        "t17b_humann4_guard": "T17b HUMAnN4",
        "t18b_euk_yeast": "T18b EukCC",
        "t19_singlem_absent": "T19 SingleM abs.",
    }
    rows = []
    for tsv in sorted(fdir.glob("*_cohort_summary.tsv")):
        key = tsv.name.replace("_cohort_summary.tsv", "")
        df = pd.read_csv(tsv, sep="\t")
        for _, r in df.iterrows():
            rows.append((f"{nice.get(key, key)}: {r['sample_id']} ({r['source']})", [str(r[c]) for c in stage_cols]))

    fig = plt.figure(figsize=(11.8, 8.6))
    gs = fig.add_gridspec(2, 1, height_ratios=[4.0, 0.85], hspace=0.28)

    ax = fig.add_subplot(gs[0])
    panel_label(ax, "a", x=-0.25, y=1.05)
    cmap = ListedColormap([STATE_STYLE[k][1] for k in STATE_ORDER])
    mat = np.array([[STATE_STYLE.get(v, (2,))[0] for v in vals] for _, vals in rows], dtype=float)
    ax.imshow(mat, cmap=cmap, aspect="auto", vmin=0, vmax=5, interpolation="nearest")
    for i, (_, vals) in enumerate(rows):
        for j, v in enumerate(vals):
            _, _, txt, tcol = STATE_STYLE.get(v, (2, "", v, MOS_INK))
            ax.text(j, i, txt, ha="center", va="center", fontsize=6.0, color=tcol)
    ax.set_xticks(np.arange(len(stage_names)))
    ax.set_xticklabels(stage_names, fontsize=7.8)
    ax.set_yticks(np.arange(len(rows)))
    ax.set_yticklabels([r[0] for r in rows], fontsize=6.3)
    ax.set_xticks(np.arange(-0.5, len(stage_names), 1), minor=True)
    ax.set_yticks(np.arange(-0.5, len(rows), 1), minor=True)
    ax.grid(which="minor", color="white", lw=1.0)
    ax.tick_params(which="minor", length=0)
    for sp in ax.spines.values():
        sp.set_visible(False)
    ax.set_title(f"Zero-cache OSC verification matrix ({len(rows)} sample-route rows, T01–T19)")
    ax.legend(handles=[Patch(facecolor=STATE_STYLE[k][1], edgecolor="#CCCCCC", lw=0.4, label=k) for k in STATE_ORDER],
              loc="upper center", bbox_to_anchor=(0.5, -0.055), ncol=6, fontsize=7.1)

    ax2 = fig.add_subplot(gs[1])
    ax2.set_xlim(0, 1)
    ax2.set_ylim(0, 1)
    ax2.axis("off")
    ax2.text(-0.018, 1.08, "b", transform=ax2.transAxes, fontsize=11.5, fontweight="bold", color=MOS_INK)
    ax2.text(0.008, 1.08, "Additional verified guardrails, GPU, plugins & online fetch", transform=ax2.transAxes,
             fontsize=8.6, fontweight="bold", color=MOS_INK, va="top")
    badges = [
        ("T01b Resume",   "42 CACHED / 1 DONE", MOS_MINT,  MOS_GREEN),
        ("T13 Guard",     "Bare FASTA exit 1",  MOS_CREAM, MOS_AMBER),
        ("T14/15 GPU",    "A100 · COMEBin OK",  MOS_SKY,   MOS_BLUE),
        ("T16 Kraken2",   "61.8% classified",   "#E3EEF6", GPN_BLUE),
        ("T17b HUMAnN4",  "Clean skip (exit 0)","#EAE3F1", GPN_PLUM),
        ("T18b EukCC",    "100.0% / 0.21%",     MOS_MINT,  MOS_GREEN),
        ("T20b ENA",      "ERR2027889 live",    "#D3EBE7", GPN_TEAL),
    ]
    cw = 0.132
    gap = (0.98 - len(badges) * cw) / (len(badges) - 1)
    for i, (t, b, fc, ec) in enumerate(badges):
        x0 = 0.01 + i * (cw + gap)
        _rbox(ax2, x0, 0.14, cw, 0.62, fc=fc, ec=ec, lw=1.1, r=0.018, z=2)
        ax2.text(x0 + cw / 2, 0.54, t, ha="center", va="center", fontsize=6.5, fontweight="bold", color=MOS_INK, zorder=3)
        ax2.text(x0 + cw / 2, 0.32, b, ha="center", va="center", fontsize=5.8, color="#333333", zorder=3)

    save_fig(fig, "Fig6_fresh_feature_verification")


def main() -> None:
    parser = argparse.ArgumentParser(description="Build MetaVerity publication figures (1-6).")
    parser.add_argument("--figures", nargs="+", default=["1", "2", "3", "4", "5", "6"])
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
