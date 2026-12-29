#!/usr/bin/env python3
"""Render MetaVerity figures from OSC evidence.

See manuscript/figures/FIGURE_SOURCES.md for the gallery links and design notes.
"""
from __future__ import annotations

import argparse
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Arc, Circle, Ellipse, FancyBboxPatch, Patch, Rectangle
import numpy as np
import pandas as pd

REPO_ROOT = Path(__file__).resolve().parents[1]
EVIDENCE_DIR = REPO_ROOT / "benchmark" / "paper_evidence"
FIG_DIR = REPO_ROOT / "manuscript" / "figures"

# Nature 2026 GPN-Star palette (extended with one clean teal for 4th pipeline arm)
GPN_BLUE   = "#3E76AD"   # MetaVerity (primary)
GPN_TEAL   = "#2B8A78"   # ATLAS
GPN_TAN    = "#C9905B"   # TOFU-MAaPO
GPN_PLUM   = "#9166AB"   # metaWRAP
GPN_BRICK  = "#B84D4F"   # nf-core/mag
# MOSHPIT linework & module-frame accents
MOS_BLUE   = "#3E9FD6"
MOS_AMBER  = "#DF9A2B"
MOS_GREEN  = "#1F8A4C"
MOS_RED    = "#B51F24"
MOS_PILL   = "#EDEDED"
MOS_INK    = "#1A1A1A"
MOS_GRAY   = "#70757A"

INK = "#1A1A1A"
GRAY = "#70757A"


def setup_pub_style() -> None:
    plt.rcParams.update({
        "svg.hashsalt": "metaverity",
        "font.family": "sans-serif",
        "font.sans-serif": ["Arial", "Helvetica", "DejaVu Sans"],
        "font.size": 8.0,
        "axes.titlesize": 8.8,
        "axes.titleweight": "bold",
        "axes.titlepad": 7,
        "axes.labelsize": 8.0,
        "axes.labelcolor": INK,
        "xtick.labelsize": 7.3,
        "ytick.labelsize": 7.3,
        "xtick.color": INK,
        "ytick.color": INK,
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


def save_fig(fig, stem: str) -> None:
    FIG_DIR.mkdir(parents=True, exist_ok=True)
    for ext in ("png", "pdf", "svg"):
        metadata = {"pdf": {"CreationDate": None}, "svg": {"Date": None}}.get(ext)
        fig.savefig(FIG_DIR / f"{stem}.{ext}", bbox_inches="tight", pad_inches=0.14,
                    facecolor="white", metadata=metadata)
    # Matplotlib wraps SVG path coordinates with trailing blanks.
    svg = FIG_DIR / f"{stem}.svg"
    svg.write_text("\n".join(line.rstrip() for line in svg.read_text().splitlines()) + "\n")
    plt.close(fig)


# ---------------------------------------------------------------------------
STAGE_LABELS = {
    "qc": "Read QC", "assembly": "Assembly", "binning": "Binning",
    "quality": "Genome QC", "taxonomy": "Taxonomy", "abundance": "Abundance",
    "annotation": "Annotation", "models": "Models", "virome": "Virome",
}

STATE_MARKS = {
    "valid_product": ("o", "#25877B", "Product"),
    "measured_zero": ("o", "#B87A24", "Measured zero"),
    "valid_no_hit": ("_", "#838C96", "No hit"),
    "missing_input": ("^", "#5279AC", "Missing input"),
    "missing_database": ("D", "#875C9C", "Missing database"),
    "failed": ("X", "#BD4845", "Failed"),
}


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

    ax.text(0.966, 0.922, "* optional / external DB", ha="right", va="center", fontsize=6.6, color=MOS_GRAY)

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


def build_fig2_mechanistic_calibration() -> None:
    stage = pd.read_csv(EVIDENCE_DIR / "phase0_stage_specific_recovery.tsv", sep="\t").set_index("replicon_type")
    truth = pd.read_csv(EVIDENCE_DIR / "phase0_genome_recovery_truth.tsv", sep="\t")
    frontier = pd.read_csv(EVIDENCE_DIR / "zymo_pareto_frontier.tsv", sep="\t")
    alerts = pd.read_csv(EVIDENCE_DIR / "cami_pruning_alert_samples.tsv", sep="\t")

    coral, slate, ink = "#AD484D", "#69717B", "#202225"
    with plt.rc_context({"axes.labelsize": 11.5, "xtick.labelsize": 10, "ytick.labelsize": 10,
                         "legend.fontsize": 10, "axes.linewidth": 0.85, "font.size": 10,
                         "xtick.major.width": 0.8, "ytick.major.width": 0.8}):
        fig, axes = plt.subplots(2, 2, figsize=(8.2, 6.6))
        fig.subplots_adjust(left=0.113, right=0.978, bottom=0.102, top=0.926, hspace=0.48, wspace=0.39)
        for ax, letter in zip(axes.flat, "abcd"):
            ax.text(-0.266, 1.12, letter, va="top", transform=ax.transAxes, fontsize=14, weight="bold")

        ax = axes[0, 0]
        cols = ["assembly_rate", "binning_rate", "correct_host_rate"]
        for replicon, color, marker in [("chromosome", slate, "o"), ("plasmid", coral, "s")]:
            rates = 100 * stage.loc[replicon, cols].to_numpy(float)
            ax.plot(range(3), rates, marker=marker, color=color, ms=6, lw=1.8,
                    markeredgecolor="white", markeredgewidth=0.65)
            ax.text(2.12, rates[-1], replicon.capitalize(), ha="left", va="center", color=color, fontsize=10.5)
        ax.set_xticks(range(3), ["Assembly", "Binning", "Host link"])
        ax.set_xlim(-0.22, 3.37)
        ax.set_ylim(0, 56)
        ax.set_ylabel("Gene recovery (%)")

        ax = axes[0, 1]
        depth = truth["expected_mean_depth_x"]
        if not (np.isfinite(depth) & (depth > 0)).all() or not truth["mag_recovered"].isin([0, 1]).all():
            raise ValueError("Expected positive finite depths and binary recovery status")
        log_depth = np.log10(depth)
        rng = np.random.default_rng(42)
        for i, color in enumerate((slate, coral)):
            vals = log_depth[truth["mag_recovered"] == i].to_numpy()
            body = ax.violinplot([vals], positions=[i], widths=0.78, showextrema=False)["bodies"][0]
            body.set(facecolor=color, edgecolor=color, linewidth=1.0, alpha=0.23)
            ax.scatter(i + rng.uniform(-0.14, 0.14, len(vals)), vals, color=color, alpha=0.54,
                       s=10, linewidths=0, zorder=2)
            q1, med, q3 = np.percentile(vals, [25, 50, 75])
            ax.vlines(i, q1, q3, color=ink, lw=2.4, zorder=3)
            ax.plot(i, med, "D", mfc="white", mec=ink, mew=1.1, ms=5.7, zorder=4)
        ax.set_xticks([0, 1], ["Missed", "Recovered"])
        ax.set_xlim(-0.54, 1.54)
        ax.set_yticks([-1, 0, 1, 2], ["0.1", "1", "10", "100"])
        ax.set_ylim(log_depth.min() - 0.18, log_depth.max() + 0.18)
        ax.set_ylabel("Expected mean depth (×)")

        ax = axes[1, 0]
        sweep = frontier[frontier["method"].str.startswith("metauq_fp_gated")].sort_values("absent_fp_rate")
        default = sweep[sweep["tau"] == 0.30].iloc[0]
        # A log(1+x) axis separates the low-FP thresholds and retains the zero-FP baselines.
        ax.set_xscale("function", functions=(np.log1p, np.expm1))
        ax.set_xlim(-0.20, 127)
        ax.set_xticks([0, 1, 5, 25, 100], ["0", "1", "5", "25", "100"])
        ax.set_ylim(0.141, 0.198)
        ax.set_yticks([0.15, 0.16, 0.17, 0.18, 0.19])
        ax.axvspan(0, 5, color="#F7EDEC", lw=0, zorder=0)
        ax.plot(sweep["absent_fp_rate"] * 100, sweep["rmse"], "o-", lw=1.6, ms=4.7, color=coral)
        at = (default["absent_fp_rate"] * 100, default["rmse"])
        ax.plot(*at, "o", ms=7.1, mfc=coral, mec="white", mew=0.9)
        ax.annotate(f"τ = {default['tau']:.2f}", at, xytext=(3.0, 0.161), fontsize=10.5, color=coral,
                    arrowprops=dict(arrowstyle="-", lw=0.85, color=coral, shrinkB=5))
        baselines = [
            ("raw", "Raw", "s", 7, 0),
            ("inverse_completeness", "1 / completeness", "^", 7, 0),
            ("metapoap_binomial_k3", "MetaPOAP", "X", -7, -1),
            ("eisenhofer", "Eisenhofer", "D", 0, 10),
        ]
        for key, name, marker, dx, dy in baselines:
            row = frontier[frontier["method"] == key].iloc[0]
            pt = (row["absent_fp_rate"] * 100, row["rmse"])
            ax.plot(*pt, marker=marker, color=slate, ms=6.2, mec="white", mew=0.65)
            ax.annotate(name, pt, xytext=(dx, dy), textcoords="offset points", va="center",
                        ha="left" if dx > 0 else "right" if dx < 0 else "center", color=ink)
        ax.set_ylabel("Module fullness RMSE")
        ax.set_xlabel("False positive rate (%)")

        ax = axes[1, 1]
        alerts = alerts.sort_values(["environment", "sample"], ascending=[False, True])
        x = np.arange(len(alerts))
        prec, rec = (alerts[col].to_numpy() * 100 for col in ["precision", "recall"])
        ax.vlines(x, prec, rec, color="#B4B6B9", lw=1.35)
        ax.scatter(x, rec, s=64, facecolor="white", edgecolor=slate, lw=1.25, label="Recall", zorder=3)
        ax.scatter(x, prec, s=21, color=coral, linewidths=0, label="Precision", zorder=4)
        nm = int((alerts["environment"] == "mouse").sum())
        ax.axvline(nm - 0.5, lw=0.75, ls="--", color="#BABDC0")
        ax.set_xticks(x, [s.split("_")[-1] for s in alerts["sample"]])
        ax.set_xlim(-0.6, len(x) - 0.4)
        ax.set_ylim(min(prec.min(), rec.min()) // 10 * 10 - 1, 104)
        ax.set_yticks(range(60, 101, 10))
        ax.set_ylabel("CAMI II alert score (%)")
        for mid, group in [((nm - 1) / 2, "Mouse"), ((nm + len(x) - 1) / 2, "Marine")]:
            ax.text(mid, -0.145, group, ha="center", va="top", transform=ax.get_xaxis_transform(), fontsize=11)
        ax.legend(loc="lower center", bbox_to_anchor=(0.5, 1.01), borderaxespad=0, ncol=2,
                  columnspacing=1.4, handlelength=1.0, handletextpad=0.4)
        save_fig(fig, "Fig2_stage_collapse_and_uncertainty")


# ---------------------------------------------------------------------------
# Fig 3: use per-sample bins throughout, never the pooled Mori catalog.
MORI_SAMPLES = ("DRR466876_Cell", "DRR466894_DNA")
PDAC_SAMPLES = ("ERR9295257", "ERR9295268", "ERR9295240", "ERR9295235", "ERR9190650", "ERR9190638")
BENCHMARK_ARMS = {
    "metauq": ("MetaVerity", "metaverity", GPN_BLUE, "o"),
    "tofu_maapo": ("TOFU-MAaPO 1.6.0", "tofu", GPN_TAN, "s"),
    "metawrap": ("metaWRAP 1.3.2", "metawrap", GPN_PLUM, "D"),
    "nfcore_mag": ("nf-core/mag 3.4.0", "nfcore_mag", GPN_BRICK, "^"),
    "atlas": ("ATLAS 2.18.2", "atlas", GPN_TEAL, "v"),
}
COMP_LIMITS = (48, 101.6)
CONT_LIMITS = (-0.3, 10.6)


def quality_tiers(df):
    hq = (df.completeness >= 90) & (df.contamination <= 5)
    mq = ~hq & (df.completeness >= 50) & (df.contamination <= 10)
    return int(hq.sum()), int(mq.sum()), int((~hq & ~mq).sum())


def outside_zoom(df):
    visible = df.completeness.between(*COMP_LIMITS) & df.contamination.between(*CONT_LIMITS)
    return df.loc[~visible]


def validate_bins(df, pipeline, samples):
    if (set(df["sample"]) != set(samples) or set(df.pipeline) != {pipeline}
            or df.bin_id.isna().any() or df.duplicated(["sample", "bin_id"]).any()):
        raise ValueError(f"{pipeline} has missing, duplicate or mismatched sample/bin IDs")
    if not (df.completeness.between(0, 100).all() and df.contamination.ge(0).all()
            and df.contig_n50.gt(0).all() and df.gunc_css.between(0, 1).all()
            and pd.api.types.is_bool_dtype(df.gunc_pass) and df.gunc_pass.notna().all()):
        raise ValueError(f"{pipeline} has invalid CheckM2 or GUNC data")


def benchmark_data():
    def mori_tables(suffix):
        return pd.concat([
            pd.read_csv(EVIDENCE_DIR / f"{prefix}_{suffix}.tsv", sep="\t")
            for prefix in ("mori_4way", "atlas_mori")
        ], ignore_index=True)

    summary = mori_tables("combined_metrics")
    bins = mori_tables("per_bin")
    mori, pdac, stats = {}, {}, {}
    for key, (_, stem, _, _) in BENCHMARK_ARMS.items():
        path = EVIDENCE_DIR / f"{stem}_pdac6_per_bin.tsv"
        # All five endpoints are now part of the comparison. A missing table is an error.
        df = pd.read_csv(path, sep="\t").rename(columns={"bin": "bin_id"})
        validate_bins(df, "metaverity" if key == "metauq" else key, PDAC_SAMPLES)
        pdac[key] = df

        d = bins[(bins.pipeline == key) & bins["sample"].isin(MORI_SAMPLES)]
        validate_bins(d, key, MORI_SAMPLES)
        sc = summary[(summary.pipeline == key) & summary["sample"].isin(MORI_SAMPLES)]
        if len(sc) != len(MORI_SAMPLES) or set(sc["sample"]) != set(MORI_SAMPLES):
            raise ValueError(f"Missing or duplicate Mori summary rows for {key}")
        for r in sc.itertuples():
            sub = d[d["sample"] == r.sample]
            hits = sub[(sub.skani_ani >= 99) & (sub.skani_align_ref >= 85) & (sub.skani_align_query >= 95)]
            observed = (len(sub), *quality_tiers(sub)[:2], len(sub), sub.gunc_pass.sum(), hits.skani_ref.nunique())
            expected = (r.n_bins, r.hq_bins, r.mq_bins, r.gunc_evaluated, r.gunc_pass, r.skani_rec_99_85_95)
            alignment_cols = ["skani_ref", "skani_ani", "skani_align_ref", "skani_align_query"]
            reported = sub[alignment_cols].notna().sum(axis=1)
            if (observed != expected or r.truth_genomes_total != 18 or hits.skani_ref.nunique() > 18
                    or not reported.eq(len(alignment_cols)).all()
                    or not sub[alignment_cols[1:]].dropna().apply(lambda x: x.between(0, 100)).all().all()
                    or not np.isclose(sub.skani_align_ref.mean(), r.skani_mean_align_ref, atol=.00051)
                    or not np.isclose(sub.skani_align_query.mean(), r.skani_mean_align_query, atol=.00051)):
                raise ValueError(f"Conflicting Mori scores for {key}, {r.sample}")
        mori[key] = d
        stats[key] = {
            "HQ": 100 * quality_tiers(d)[0] / len(d),
            "GUNC": 100 * d.gunc_pass.mean(),
            "skani": 100 * sc.skani_rec_99_85_95.sum() / sc.truth_genomes_total.sum(),
            "Query": d.skani_align_query.mean(),
            "N50": d.contig_n50.median() / 1000,
            "Reference": d.skani_align_ref.mean(),
        }
    return mori, pdac, stats


def benchmark_legend(pdac):
    """Document the full scatter and quantify exclusions in the previous zoom."""
    omitted = {k: outside_zoom(d) for k, d in pdac.items()}
    total = sum(map(len, omitted.values()))
    low = sum(quality_tiers(d)[2] for d in omitted.values())
    details = ", ".join(f"{BENCHMARK_ARMS[k][0].split()[0]} {len(d)}" for k, d in omitted.items())
    passes = ", ".join(f"{BENCHMARK_ARMS[k][0].split()[0]} {d.gunc_pass.sum()}/{len(d)}"
                       for k, d in pdac.items())
    limits = f"{COMP_LIMITS[0]}–{COMP_LIMITS[1]}% completeness and {CONT_LIMITS[0]}–{CONT_LIMITS[1]}% contamination"
    return f"""# Figure 3. Recovery and quality of genome bins

**a–c, Mori.** Each of two mock samples contributes 18 reference genomes. The pooled catalog is excluded. **a**, Percentage of references recovered at ≥99% skani ANI, ≥85% reference alignment and ≥95% query alignment. Each reference counts once per sample. **b**, Individual GUNC scores. Boxes span the interquartile range, lines mark medians, diamonds mark means and whiskers extend to the last observation within 1.5 interquartile ranges. The dashed line marks 0.45. The reported pass flag determines status. **c**, Rings mark 25%, 50%, 75% and 100%. HQ and GUNC show the fractions of high-quality and passing bins. Recovery uses panel a. Reference and Query are mean aligned fractions across bins with a reported match. Median N50 is relative to the largest median.

**d–f, PDAC-6.** **d**, Each group gives the number of bins before dereplication. The final four digits identify {", ".join(PDAC_SAMPLES)} in order. **e**, All {sum(map(len, pdac.values()))} CheckM2 results are plotted. The contamination axis uses log(1 + percentage), with ticks in original units. Shading marks the HQ thresholds. The previous zoom covered {limits}. **{total} bins lie outside the previous zoom ({details}).** Of these, {low} are low quality. All bins contribute to panels d–f. **f**, Bar segments show mutually exclusive tiers. HQ requires ≥90% completeness and ≤5% contamination. MQ requires ≥50% completeness and ≤10% contamination after excluding HQ. LQ comprises the remainder. Diamonds count bins that pass GUNC across all tiers ({passes}). The 86/98 result for a subset of the PDAC-16 representative catalog uses a different denominator and is excluded.

**Run scope.** The ATLAS comparison uses unrefined MetaBAT2 output on both datasets. The new Mori run used the PDAC-6 retry configuration in a clean directory. The earlier PDAC-6 run lost all reads during quality filtering. metaWRAP applied its native 50/10 refinement filter. ERR9190650 timed out at six hours during metaWRAP refinement and resumed from the completed binning outputs. TOFU denotes TOFU-MAaPO. Its PDAC-6 run timed out at six hours. On resume, a mapping task paired ERR9295235 contigs with ERR9295240 reads and failed. Scoring used the rescued five-binner output, including the compressed SemiBin2 bins missing from its export. COMEBin for ERR9190650 used an A100. All four other methods had higher median N50 on PDAC-6 than MetaVerity. ATLAS, TOFU and nf-core/mag had shorter recorded Mori runtimes, with different endpoints. The MetaVerity timer ends at Binette. See the [audit and comparable denominators](../../benchmark/paper_evidence/FIGURE_AUDIT.md) for versions, endpoints, resource use and failed runs.
"""


def build_fig3_competitor_benchmark() -> None:
    """Mori on the left and the six clinical samples on the right."""
    mori, pdac, stats = benchmark_data()

    def short(k):
        return BENCHMARK_ARMS[k][0].split()[0].replace("TOFU-MAaPO", "TOFU")

    def color(k):
        return BENCHMARK_ARMS[k][2]

    fig = plt.figure(figsize=(8.15, 9.1))
    left, right = .158, .608
    wide, high = .333, .208
    y_top, y_mid, y_bot = .693, .395, .094
    keys = list(dict.fromkeys([*mori, *pdac]))
    handles = [plt.Line2D([], [], linestyle="", color=color(k),
                         marker=BENCHMARK_ARMS[k][3], ms=6.8, label=short(k)) for k in keys]
    fig.legend(handles=handles, loc="center", bbox_to_anchor=(.5, .982), ncol=len(keys),
               fontsize=10.5, columnspacing=1.55, handletextpad=.35, handlelength=1)
    for x, title in ((.315, "Mori"), (.777, "PDAC-6")):
        fig.text(x, .931, title, fontsize=12, weight="bold", va="center", ha="center")
    for i, y in enumerate((y_top, y_mid, y_bot)):
        for j, x in enumerate((.02, .51)):
            fig.text(x, y + high + .006, "abcdef"[3*j+i], va="center", fontsize=14, weight="bold")

    def axes(x, y):
        ax = fig.add_axes([x, y, wide, high])
        ax.tick_params(labelsize=10)
        ax.xaxis.label.set_size(11)
        ax.yaxis.label.set_size(11)
        return ax

    a = axes(left, y_top)
    pos = np.arange(len(mori))[::-1]
    recovered = [stats[k]["skani"] for k in mori]
    bars = a.barh(pos, recovered, height=.64, color=[color(k) for k in mori])
    a.bar_label(bars, labels=[f"{v:.1f}" for v in recovered], fontsize=10, padding=4)
    a.set(yticks=pos, yticklabels=[short(k) for k in mori], xlim=(0, 108),
          xticks=[0, 25, 50, 75, 100], xlabel="Reference genomes recovered (%)")
    a.tick_params(axis="y", length=0, pad=6)

    b = axes(left, y_mid)
    css = [d.gunc_css.to_numpy() for d in mori.values()]
    bp = b.boxplot(css, positions=pos, orientation="horizontal", widths=.53, patch_artist=True,
                   showfliers=False, medianprops=dict(lw=1.2, color=INK))
    rng = np.random.default_rng(129)
    for y, patch, k, values in zip(pos, bp["boxes"], mori, css):
        patch.set_facecolor(matplotlib.colors.to_rgba(color(k), .5))
        patch.set_linewidth(.8)
        b.scatter(values, y + rng.uniform(-.2, .2, len(values)), color=color(k), s=9, zorder=1, alpha=.65, lw=0)
        b.scatter(values.mean(), y, marker="D", s=27, facecolor="white", edgecolor=INK, lw=.85, zorder=4)
    b.set(yticks=pos, yticklabels=[short(k) for k in mori], xlim=(-.025, 1.025),
          xticks=[0, .25, .5, .75, 1], xlabel="GUNC clade separation score")
    b.tick_params(axis="y", length=0, pad=6)
    b.axvline(.45, color="#8F9499", ls="--", lw=.95, zorder=0)

    # An unfilled profile with a common 0–100 scale. N50 alone is relative.
    c = fig.add_axes([left-.012, y_bot-.028, wide, high+.024], projection="polar")
    labels = ["HQ", "GUNC", "Recovery", "Query", "N50", "Reference"]
    angles = np.linspace(0, 2 * np.pi, len(labels), endpoint=False)
    c.set_theta_offset(np.pi / 2)
    c.set_theta_direction(-1)
    c.set_xticks(angles, labels, fontsize=10)
    for t, theta in zip(c.get_xticklabels(), angles):
        if abs(np.sin(theta)) > .1:
            t.set_ha("left" if np.sin(theta) > 0 else "right")
    c.tick_params(axis="x", pad=5)
    c.set_rlim(0, 103)
    c.set_yticks([25, 50, 75, 100], ["", "50", "", ""], fontsize=9.5, color="#64686D")
    c.set_rlabel_position(10)
    c.grid(color="#CCD0D4", lw=.7)
    c.spines["polar"].set_visible(False)
    max_n50 = max(s["N50"] for s in stats.values())
    for k, s in reversed(stats.items()):
        vals = [s["HQ"], s["GUNC"], s["skani"], s["Query"], 100 * s["N50"] / max_n50, s["Reference"]]
        c.plot(np.r_[angles, 0], vals + vals[:1], color=color(k), lw=1.4,
               marker=BENCHMARK_ARMS[k][3], ms=4, mfc="white", mew=.95)

    d = axes(right, y_top)
    xs = np.arange(len(PDAC_SAMPLES))
    width = .82 / len(pdac)
    for i, (k, data) in enumerate(pdac.items()):
        counts = data["sample"].value_counts().loc[list(PDAC_SAMPLES)]
        offset = (i - (len(pdac) - 1) / 2) * width
        d.bar(xs + offset, counts, width=width, color=color(k), edgecolor="white", lw=.35)
    d.set(xticks=xs, xticklabels=[s[-4:] for s in PDAC_SAMPLES],
          xlabel="Sample (last four digits)", ylabel="Recovered bins")
    d.set_ylim(0, np.ceil(d.get_ylim()[1] / 10) * 10)
    d.tick_params(axis="x", length=0, pad=6)
    d.margins(x=.03)

    e = axes(right, y_mid)
    e.add_patch(Rectangle((90, 0), 10, 5, facecolor="#EEF3F8", edgecolor="none", zorder=0))
    e.plot([90, 90, 100], [0, 5, 5], ls="--", lw=.95, color=GPN_BLUE, zorder=1)
    for k, data in reversed(pdac.items()):
        e.scatter(data.completeness, data.contamination, s=19, alpha=.64, color=color(k),
                  marker=BENCHMARK_ARMS[k][3], edgecolors="none")
    # Keep all bins visible even when a method produces many low-quality bins.
    e.set_yscale("function", functions=(np.log1p, np.expm1))
    upper = max(data.contamination.max() for data in pdac.values())
    e.set(xlim=(-2, 102), ylim=(-.13, np.expm1(np.log1p(upper) + .15)),
          xticks=[0, 25, 50, 75, 100], xlabel="Completeness (%)", ylabel="Contamination (%)")
    ticks = [v for v in (0, 1, 2, 5, 10, 25, 50, 100, 200, 500, 1000) if v <= upper]
    e.set_yticks(ticks, [str(v) for v in ticks])

    f = axes(right, y_bot)
    tiers = np.array([quality_tiers(data) for data in pdac.values()])
    xt = np.arange(len(pdac))
    cols = ["#355E87", "#95BDDA", "#DADDE0"]
    for j, (tier, col) in enumerate(zip(["HQ", "MQ", "LQ"], cols)):
        f.bar(xt, tiers[:, j], bottom=tiers[:, :j].sum(axis=1), width=.59, color=col, label=tier)
    passed = [data.gunc_pass.sum() for data in pdac.values()]
    f.scatter(xt, passed, s=28, marker="D", edgecolor="white", lw=.65, color=INK, label="GUNC pass", zorder=3)
    f.set(xticks=xt, xticklabels=[short(k) for k in pdac], ylabel="Recovered bins")
    f.set_ylim(0, np.ceil(f.get_ylim()[1] / 10) * 10)
    if len(pdac) > 3:
        plt.setp(f.get_xticklabels(), ha="right", rotation=30, rotation_mode="anchor")
    f.tick_params(axis="x", length=0, pad=6)
    f.legend(loc="lower center", bbox_to_anchor=(.51, 1.005), ncol=4, columnspacing=.8,
             fontsize=9.8, handlelength=.9, handletextpad=.4, borderaxespad=0)

    save_fig(fig, "Fig3_competitor_benchmark")
    (FIG_DIR / "Fig3_legend.md").write_text(benchmark_legend(pdac))


# ---------------------------------------------------------------------------
# Fig 4: 3-Arm Engineering Resilience & PDAC-49 Decoy Pruning
# ---------------------------------------------------------------------------
def build_fig4_resilience_and_parslet() -> None:
    runs = pd.read_csv(EVIDENCE_DIR / "resilience_3arm_runs.tsv", sep="\t")
    runs = runs[(runs["dataset"] == "ds1_mori") & (runs["kind"] == "REAL")].copy()
    runs["case"] = runs["case_id"].str.split("_").str[0]
    runs = runs[runs["case"].isin(["H1", "S1", "F1", "F2"])].set_index(["case", "arm"])
    if not runs.index.is_unique:
        raise ValueError("Multiple runs for the same Mori case and arm")
    summary = pd.read_csv(EVIDENCE_DIR / "pdac49_parslet_summary.tsv", sep="\t").set_index("pipeline_arm")
    paired = pd.read_csv(EVIDENCE_DIR / "pdac49_parslet_top20.tsv", sep="\t").nlargest(12, "parslet_score")

    blue, red, ink = "#457BA9", "#AE5556", "#202225"
    colors = {"Arm_A": "#CCD7DF", "Arm_B": "#83A9C8", "Arm_C": blue}
    with plt.rc_context({"axes.labelsize": 11.5, "xtick.labelsize": 10, "ytick.labelsize": 10,
                         "legend.fontsize": 10, "axes.linewidth": 0.85, "font.size": 10,
                         "xtick.major.width": 0.8, "ytick.major.width": 0.8}):
        fig = plt.figure(figsize=(8.2, 7.0))
        a = fig.add_axes([0.136, 0.607, 0.329, 0.301])
        b = fig.add_axes([0.652, 0.607, 0.331, 0.301])
        c = fig.add_axes([0.136, 0.096, 0.302, 0.368])
        d = fig.add_axes([0.682, 0.096, 0.301, 0.368])
        for letter, x, y in [("a", 0.017, 0.967), ("b", 0.511, 0.967),
                             ("c", 0.017, 0.527), ("d", 0.511, 0.527)]:
            fig.text(x, y, letter, fontsize=14, weight="bold", va="top")

        # F2 has no Arm A or B timing in the evidence table.
        centers, names = [], []
        row = 0
        for case, title in [("H1", "Baseline"), ("F1", "OOM"), ("F2", "DB swap")]:
            first = row
            for arm, color in colors.items():
                if (case, arm) not in runs.index:
                    continue
                sec = runs.loc[(case, arm), "wall_seconds"]
                a.barh(row, sec, color=color, height=0.76)
                a.text(sec * 1.14, row, f"{sec:,.0f}", color=ink, va="center", ha="left", fontsize=9.6)
                row += 1
            centers.append((first + row - 1) / 2)
            names.append(title)
            row += 0.60
        a.set_yticks(centers, names)
        a.set_ylim(row - 0.88, -0.72)
        a.set_xscale("log")
        a.set_xlim(1, 10500)
        a.set_xticks([1, 10, 100, 1000, 10000], ["1", "10", "100", "1,000", "10,000"])
        a.minorticks_off()
        a.tick_params(axis="y", length=0, pad=6)
        a.set_xlabel("Elapsed time (s, log scale)")
        a.legend(handles=[Patch(facecolor=col, label=name.replace("_", " ")) for name, col in colors.items()],
                 loc="lower center", bbox_to_anchor=(0.5, 1.02), borderaxespad=0, ncol=3,
                 columnspacing=0.9, handlelength=1.0, handletextpad=0.35)

        # Qualitative single-run outcomes and measured cache fractions have distinct units.
        b.set_xlim(-0.5, 2.5)
        b.set_ylim(3.5, -0.5)
        b.set_xticks(np.arange(3), [arm.replace("_", " ") for arm in colors])
        b.xaxis.tick_top()
        b.set_yticks(np.arange(4), ["Guard", "Recovery", "Baseline\nreuse", "DB swap\nreuse"])
        b.tick_params(length=0, pad=6)
        b.spines[:].set_visible(False)
        for edge in (-0.5, 1.5, 3.5):
            b.axhline(edge, color="#ADB7BE", lw=0.7, clip_on=False)
        for i, case in enumerate(["S1", "F1", "H1", "F2"]):
            for j, arm in enumerate(colors):
                if (case, arm) not in runs.index:
                    b.text(j, i, "—", ha="center", va="center", color="#777777")
                    continue
                run = runs.loc[(case, arm)]
                if case in ("S1", "F1"):
                    if case == "S1":
                        ok = run["exit_code"] != 0 and run["downstream_launched"] == 0
                    else:
                        ok = run["exit_code"] == 0 and run["tasks_failed"] > 0
                    b.text(j, i, "Pass" if ok else "Fail", ha="center", va="center",
                           fontsize=10.8, color=blue if ok else red)
                else:
                    cached = run["tasks_cached"]
                    total = cached + run["tasks_completed"]
                    b.text(j, i, f"{cached}/{total}", ha="center", va="center", fontsize=10.8, color=ink)

        # Spain-prevalent species are a subset of the detected species.
        arms = ["raw_uncalibrated_sylph", "metauq_decoy_pruned_parslet"]
        total = summary.loc[arms, "total_species_detected"].to_numpy()
        common = summary.loc[arms, "spain_prevalent_species_ge15pct"].to_numpy()
        x = np.arange(len(arms))
        c.bar(x, total, width=0.59, color="#C3D5E4", label="Detected")
        c.bar(x, common, width=0.59, color=blue, label="Prevalent")
        for i, (n, k) in enumerate(zip(total, common)):
            c.text(i, n + total.max() * 0.025, f"{n:,}", va="bottom", ha="center")
            c.text(i, k / 2, f"{k:,}", va="center", ha="center", color="white")
        c.set_xlim(-0.64, 1.64)
        c.set_ylim(0, 1.15 * total.max())
        c.set_xticks(x, ["Raw", "Pruned"])
        c.yaxis.set_major_formatter("{x:,.0f}")
        c.set_ylabel("Species count")
        c.legend(loc="lower center", bbox_to_anchor=(0.5, 1.025), borderaxespad=0,
                 handlelength=1.0, handletextpad=0.4, ncol=2, columnspacing=1.15)

        def short_name(label):
            words = label.split()[1:]
            if words[0] == "MAG:":
                words = words[1:]
            first, second = words[:2]
            if second == "bacterium":
                return first + " MAG" if "MAG:" in label else first + " " + words[2]
            return f"{first[0]}. {second}"

        y = np.arange(len(paired))
        es, de = paired["es_auc_delta"].to_numpy(), paired["de_auc_delta"].to_numpy()
        d.axvline(0, ls="--", color="#828A90", lw=0.8, zorder=0)
        for i, (s, g) in enumerate(zip(es, de)):
            d.plot([s, g], [i - 0.16, i + 0.16], color="#BAC2CA", lw=1.1, zorder=1)
        d.scatter(es, y - 0.16, s=24, marker="o", linewidth=0, color=blue, label="Spain", zorder=2)
        d.scatter(de, y + 0.16, s=24, marker="s", linewidth=0, color="#6B9E73", label="Germany", zorder=2)
        d.set_yticks(y, [short_name(name) for name in paired["contig_label"]], fontstyle="italic", fontsize=9.8)
        d.tick_params(axis="y", length=0, pad=5)
        for tick in d.get_yticklabels():
            if not tick.get_text()[1:].startswith(". "):
                tick.set_fontstyle("normal")
        d.set_ylim(len(paired) - 0.43, -0.65)
        d.set_xlim(-0.55, 0.30)
        d.set_xticks([-0.5, -0.25, 0, 0.25], ["−0.5", "−0.25", "0", "0.25"])
        d.set_xlabel("AUROC − 0.5")
        d.legend(loc="lower center", bbox_to_anchor=(0.5, 1.025), ncol=2,
                 borderaxespad=0, columnspacing=1.15, handlelength=0.9, handletextpad=0.4)
        save_fig(fig, "Fig4_engineering_resilience_ablation")


# ---------------------------------------------------------------------------
# Fig 5: Balanced PDAC-16 Multi-Omic & Community Metabolic Modeling
# ---------------------------------------------------------------------------
def build_fig5_pdac_clinical() -> None:
    """PDAC-16 representatives, modeled coverage and exploratory cohort effects."""
    cat = pd.read_csv(EVIDENCE_DIR / "pdac16_nrmag_catalog.tsv", sep="\t")
    samp = pd.read_csv(EVIDENCE_DIR / "pdac16_sample_summary.tsv", sep="\t")
    diff_ab = pd.read_csv(EVIDENCE_DIR / "pdac16_nrmag_diff_abundance.tsv", sep="\t")
    diff_fl = pd.read_csv(EVIDENCE_DIR / "pdac16_micom_flux_diff.tsv", sep="\t")
    teal, amber, gray = "#067589", "#D37B24", "#A3A9AD"
    fig = plt.figure(figsize=(7.8, 6.35))
    a = fig.add_axes([.095, .594, .361, .324])
    b = fig.add_axes([.603, .594, .363, .324])
    c = fig.add_axes([.204, .088, .252, .324])
    d = fig.add_axes([.603, .088, .363, .324])

    for ax, letter, x in zip((a, b, c, d), "abcd", [.006, .508, .006, .508]):
        fig.text(x, ax.get_position().y1 + .034, letter, va="center",
                 fontsize=14, fontweight="bold", color=INK)
        ax.tick_params(labelsize=10)
        ax.xaxis.label.set_size(11)
        ax.yaxis.label.set_size(11)

    def key(ax, items, x=.5):
        ax.legend(handles=items, loc="center", bbox_to_anchor=(x, 1.105),
                  ncol=len(items), fontsize=10, columnspacing=1.15, handlelength=1.1,
                  handletextpad=.35, borderaxespad=0)

    if not pd.api.types.is_bool_dtype(cat.gunc_pass) or cat.gunc_pass.isna().any():
        raise ValueError("Missing or malformed GUNC flag in representative catalog")
    passed = cat.gunc_pass
    a.add_patch(Rectangle((90, 0), 10, 5, facecolor="#E3F2F3", edgecolor="none"))
    a.plot([90, 90, 100], [0, 5, 5], ls="--", lw=1, color=teal, zorder=1)
    good = a.scatter(cat.completeness[passed], cat.contamination[passed],
                     s=23, color=teal, alpha=.68, lw=0, label="GUNC pass")
    flagged = a.scatter(cat.completeness[~passed], cat.contamination[~passed],
                        s=27, color=amber, marker="x", lw=1.25, label="Flagged")
    key(a, [good, flagged])
    a.set(xlim=(min(48, cat.completeness.min() - 2), 102),
          ylim=(-.45, max(10.5, cat.contamination.max() + .5)),
          xlabel="Completeness (%)", ylabel="Contamination (%)")
    a.set_xticks(np.arange(50, 101, 10))
    a.set_yticks(np.arange(0, 11, 2))

    groups = [("CTR", "Control", amber), ("PC", "PDAC", teal)]
    cohorts = ["Spain", "Germany"]
    markers = []
    for j, (group, label, color) in enumerate(groups):
        for i, cohort in enumerate(cohorts):
            sub = samp.loc[samp.group.eq(group) & samp.cohort.eq(cohort)]
            valid = sub.micom_models_active.gt(0) & sub.micom_modeled_abundance_pct.notna()
            values = np.sort(sub.loc[valid, "micom_modeled_abundance_pct"])
            pos = 2.5 * i + j
            # Offset close observations horizontally to preserve each measured value.
            offsets = []
            for k, value in enumerate(values):
                occupied = {offsets[h] for h in range(k) if value - values[h] < 2.2}
                offsets.append(next((j for j in [0., -.19, .19, -.38, .38] if j not in occupied), 0.))
            offsets = np.array(offsets) - np.mean(offsets) if offsets else np.array([])
            if len(values):
                b.hlines(np.median(values), pos - .32, pos + .32, lw=1.7, color=INK)
            mark = b.scatter(pos + offsets, values, s=47, color=color, edgecolors="white",
                             lw=.65, label=label, zorder=3)
            if i == 0:
                markers.append(mark)
            if not valid.all():
                b.text(pos, .03, f"{(~valid).sum()} NA", transform=b.get_xaxis_transform(),
                       color=GRAY, ha="center", fontsize=10)
    key(b, markers)
    b.set(xticks=[.5, 3.0], xticklabels=cohorts, xlim=(-.75, 4.25), ylim=(36, 80),
          yticks=[40, 50, 60, 70, 80], ylabel="MICOM coverage (%)")
    b.tick_params(axis="x", length=0, pad=6, labelsize=11)

    def species(row):
        if pd.isna(row.species):
            return f"{row.genus} sp." if pd.notna(row.genus) else row.genome_id
        genus, _, name = row.species.partition(" ")
        if not name or not genus.isalpha():
            return row.species
        return f"{genus[0]}. {name}"

    top = diff_ab.nsmallest(7, "mwu_p")
    y = np.arange(len(top))[::-1]
    c.hlines(y, top.es_delta, top.de_delta, color=gray, lw=1.2, zorder=1)
    es = c.scatter(top.es_delta, y, color=teal, s=34, label=cohorts[0])
    de = c.scatter(top.de_delta, y, color=amber, s=34, label=cohorts[1])
    key(c, [es, de], x=.35)
    c.set(ylim=(-.62, len(y)-.38), yticks=y, xlim=(-1.56, .045), xticks=[-1.5, -1, -.5, 0],
          xlabel="Δ abundance (pp)")
    c.set_yticklabels([species(r) for r in top.itertuples()], fontstyle="italic")
    c.spines["left"].set_visible(False)
    c.tick_params(axis="y", length=0, pad=5)
    c.axvline(0, color=gray, lw=.8)

    nominal = diff_fl.loc[diff_fl.mwu_p < .05]
    concordant = nominal.sign_concordant_es_de.eq(1)
    lim = np.arcsinh(nominal[["es_delta", "de_delta"]].abs().max().max()) * 1.07
    ticks = [-1000, -10, 0, 10, 1000]
    d.axvline(0, color=gray, lw=.8)
    d.axhline(0, color=gray, lw=.8)
    points = []
    for mask, color, label in [(concordant, teal, "Concordant"), (~concordant, amber, "Discordant")]:
        points.append(d.scatter(np.arcsinh(nominal.es_delta[mask]), np.arcsinh(nominal.de_delta[mask]),
                                s=22, lw=0, color=color, label=label, alpha=.63))
    d.set(xlim=(-lim, lim), ylim=(-lim, lim), xlabel="Δ flux in Spain", ylabel="Δ flux in Germany")
    for set_ticks in (d.set_xticks, d.set_yticks):
        set_ticks(np.arcsinh(ticks), ["−1k", "−10", "0", "10", "1k"])
    key(d, points)
    save_fig(fig, "Fig5_pdac16_multiomic_clinical")


# ---------------------------------------------------------------------------
# Fig 6: OSC verification
def build_fig6_fresh_verification() -> None:
    """One mark per input and stage, grouped by test in original TSV order."""
    tests = {
        "t01_pe_e2e": "Paired reads",
        "t02_ont_hybrid_defaultmed": "Default medium",
        "t03_multi_cohort": "Mixed inputs",
        "t04_step2_mags": "Existing MAGs",
        "t05_from_taxonomy": "Taxonomy",
        "t06_from_pathways": "Pathways",
        "t07_from_pangenome": "Pangenome",
        "t08_from_gem": "Metabolic models",
        "t09_from_quality": "Genome QC",
        "t10_nfcore_import": "nf-core/mag",
        "t11_missing_db_iso": "Missing databases",
        "t12_contigs_bam": "Contigs + BAM",
        "t15_comebin_gpu": "COMEBin (GPU)",
        "t16_kraken2": "Kraken2",
        "t17b_humann4_guard": "HUMAnN 4",
        "t18b_euk_yeast": "EukCC",
        "t19_singlem_absent": "SingleM absent",
    }
    folder = EVIDENCE_DIR / "routes_fresh"
    groups, separators = [], []
    marks = {state: [] for state in STATE_MARKS}
    xs = 157 + 40 * np.arange(len(STAGE_LABELS))
    y = 0
    for path in sorted(folder.glob("*_cohort_summary.tsv")):
        key = path.name.removesuffix("_cohort_summary.tsv")
        code = key.split("_", 1)[0].capitalize()
        table = pd.read_csv(path, sep="\t")
        if table.empty:
            raise ValueError(f"Empty test in {path}")
        if code in {"T04", "T10", "T15"}:
            separators.append(y + 5)
            y += 10
        # At most three symbols abreast. T03 preserves its six inputs in two lines.
        n_lines = (len(table) + 2) // 3
        groups.append((y + 11 + 5.5 * (n_lines - 1), code, tests.get(key, key)))
        for i, row in table.iterrows():
            line, slot = divmod(i, 3)
            width = min(3, len(table) - 3 * line)
            dx = (slot - (width - 1) / 2) * 10.4
            for x, stage in zip(xs, STAGE_LABELS):
                state = row[stage]
                if state not in marks:
                    raise ValueError(f"Unknown {stage} state {state!r} in {path}")
                marks[state].append((x + dx, y + 11 + 11 * line))
        y += 22 + 11 * (n_lines - 1)
    if not groups:
        raise ValueError(f"No stage summaries in {folder}")

    width, height = 503, y + 112
    fig = plt.figure(figsize=(width / 72, height / 72))
    ax = fig.add_axes((0, 0, 1, 1), xlim=(0, width), ylim=(y + 56, -56))
    ax.axis("off")
    ink = "#202931"
    for x, title in zip(xs, STAGE_LABELS.values()):
        ax.text(x, -6, title, fontsize=11, ha="left", va="center", rotation=48,
                rotation_mode="anchor", color=ink)
    for mid, code, title in groups:
        ax.text(0, mid, code, fontsize=10.3, color="#65717C", va="center")
        ax.text(32, mid, title, fontsize=11.3, color=ink, va="center")
    ax.hlines([0, *separators, y], 0, xs[-1] + 19, color="#C7CFD4", lw=0.65)
    for state, points in marks.items():
        marker, color, title = STATE_MARKS[state]
        x, z = np.array(points).reshape(-1, 2).T
        ax.plot(x, z, linestyle="none", marker=marker, markersize=8.2,
                markerfacecolor="white" if state == "measured_zero" else color,
                markeredgecolor=color, markeredgewidth=1.7 if state in {"measured_zero", "valid_no_hit"} else 0.3,
                label=f"{title} ({len(points)})")
    ax.legend(loc="center", bbox_to_anchor=((xs[-1] + 19) / 2, y + 29),
              bbox_transform=ax.transData, ncol=3, frameon=False, fontsize=10.8,
              handletextpad=0.55, handlelength=1, columnspacing=2.5, labelspacing=0.65)
    save_fig(fig, "Fig6_fresh_feature_verification")


def main() -> None:
    parser = argparse.ArgumentParser(description="Build MetaVerity publication figures (1-6).")
    parser.add_argument("--figures", nargs="+", choices=list("123456"), default=list("123456"))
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
