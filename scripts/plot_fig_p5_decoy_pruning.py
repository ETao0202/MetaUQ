#!/usr/bin/env python3
"""Generate publication vector figure Fig_P5 directly from verified OSC Job 13 outputs."""
from __future__ import annotations

import csv
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
IN_TSV = ROOT / "results" / "gate0b" / "strain_decoy_pruned" / "pruning_impact_summary.tsv"
OUT_SVG = ROOT / "figures" / "Fig_P5_sylph_decoy_pruning_impact.svg"
FONT = "Helvetica, Arial, sans-serif"


def main() -> None:
    rows = list(csv.DictReader(IN_TSV.open(), delimiter="\t"))
    short = {
        "COMM_01_LOW_SINGLE_STAG": "COMM_01\nLow Stag",
        "COMM_02_MED_SINGLE_STAG": "COMM_02\nMed Stag",
        "COMM_03_HIGH_SINGLE_STAG": "COMM_03\nHigh Stag",
        "COMM_07_MED_SINGLE_UNIF": "COMM_07\nMed Unif",
    }

    W, H = 920, 440
    lines = [
        f'<svg xmlns="http://www.w3.org/2000/svg" width="{W}" height="{H}" viewBox="0 0 {W} {H}">',
        "  <title>Fig P5: Sylph-Gated Strain-Decoy Pruning Impact (OSC Job 8839511)</title>",
        f'  <rect width="{W}" height="{H}" fill="#ffffff"/>',
        "  <style>",
        f"    .title {{ font: 700 15.5px {FONT}; fill: #111827; }}",
        f"    .sub {{ font: 400 11.5px {FONT}; fill: #4b5563; }}",
        f"    .panel {{ font: 700 13.5px {FONT}; fill: #111827; }}",
        f"    .axis {{ font: 400 11px {FONT}; fill: #374151; }}",
        f"    .axis-b {{ font: 600 11.5px {FONT}; fill: #1f2937; }}",
        f"    .val {{ font: 600 10.5px {FONT}; fill: #111827; }}",
        f"    .note {{ font: 400 10px {FONT}; fill: #6b7280; }}",
        "  </style>",
        '  <text x="28" y="32" class="title">Sylph-Gated Reference Pruning Eliminates Strain-Decoy Read Theft in Competitive Mapping</text>',
        '  <text x="28" y="52" class="sub">Verified CoverM competitive mapping (OSC Job 8839511): 100% decoy elimination in 3/4 communities, cutting L1 error to 0.000–0.022.</text>',
    ]

    # Panel A: Decoy Read Share (%) Before vs After
    ax0, ay0, apw, aph = 74, 102, 365, 240
    lines.append(f'  <text x="{ax0}" y="{ay0-16}" class="panel">A. Reads Misassigned to Absent Strain Decoys (%)</text>')
    for t in (0, 5, 10, 15, 20):
        y = ay0 + aph - (t / 20.0) * aph
        lines.append(f'  <line x1="{ax0}" y1="{y:.1f}" x2="{ax0+apw}" y2="{y:.1f}" stroke="#e5e7eb" stroke-width="1"/>')
        lines.append(f'  <text x="{ax0-8}" y="{y+4:.1f}" text-anchor="end" class="axis">{t}%</text>')
    lines.append(f'  <line x1="{ax0}" y1="{ay0}" x2="{ax0}" y2="{ay0+aph}" stroke="#1f2937" stroke-width="1.2"/>')
    lines.append(f'  <line x1="{ax0}" y1="{ay0+aph}" x2="{ax0+apw}" y2="{ay0+aph}" stroke="#1f2937" stroke-width="1.2"/>')
    lines.append(f'  <text x="22" y="{ay0+aph/2:.1f}" transform="rotate(-90 22 {ay0+aph/2:.1f})" text-anchor="middle" class="axis-b">Decoy Read Share (%)</text>')

    gw = apw / len(rows)
    bw = 28
    for i, r in enumerate(rows):
        cx = ax0 + (i + 0.5) * gw
        v0 = 100.0 * float(r["unpruned_decoy_read_share"])
        v1 = 100.0 * float(r["sylph_pruned_decoy_read_share"])
        h0 = (v0 / 20.0) * aph
        h1 = max((v1 / 20.0) * aph, 1.5)
        lines.append(f'  <rect x="{cx-bw-3:.1f}" y="{ay0+aph-h0:.1f}" width="{bw}" height="{h0:.1f}" rx="2" fill="#dc2626"/>')
        lines.append(f'  <text x="{cx-bw/2-3:.1f}" y="{ay0+aph-h0-5:.1f}" text-anchor="middle" class="val">{v0:.1f}%</text>')
        lines.append(f'  <rect x="{cx+3:.1f}" y="{ay0+aph-h1:.1f}" width="{bw}" height="{h1:.1f}" rx="2" fill="#10b981"/>')
        lines.append(f'  <text x="{cx+bw/2+3:.1f}" y="{ay0+aph-h1-5:.1f}" text-anchor="middle" class="val">{v1:.1f}%</text>')
        for li, part in enumerate(short[r["community_id"]].split("\n")):
            lines.append(f'  <text x="{cx:.1f}" y="{ay0+aph+18+li*13}" text-anchor="middle" class="axis">{part}</text>')

    # Panel B: L1 Composition Error vs Oracle Present-Only Reference
    bx0, by0, bpw, bph = 524, 102, 365, 240
    lines.append(f'  <text x="{bx0}" y="{by0-16}" class="panel">B. Relative Abundance L1 Error vs. Oracle Present-Only</text>')
    for t in (0.0, 0.08, 0.16, 0.24, 0.32):
        y = by0 + bph - (t / 0.32) * bph
        lines.append(f'  <line x1="{bx0}" y1="{y:.1f}" x2="{bx0+bpw}" y2="{y:.1f}" stroke="#e5e7eb" stroke-width="1"/>')
        lines.append(f'  <text x="{bx0-8}" y="{y+4:.1f}" text-anchor="end" class="axis">{t:.2f}</text>')
    lines.append(f'  <line x1="{bx0}" y1="{by0}" x2="{bx0}" y2="{by0+bph}" stroke="#1f2937" stroke-width="1.2"/>')
    lines.append(f'  <line x1="{bx0}" y1="{by0+bph}" x2="{bx0+bpw}" y2="{by0+bph}" stroke="#1f2937" stroke-width="1.2"/>')
    lines.append(f'  <text x="{bx0-44}" y="{by0+bph/2:.1f}" transform="rotate(-90 {bx0-44} {by0+bph/2:.1f})" text-anchor="middle" class="axis-b">L1 Error (lower is better)</text>')

    for i, r in enumerate(rows):
        cx = bx0 + (i + 0.5) * gw
        v0 = float(r["l1_vs_present_unpruned"])
        v1 = float(r["l1_vs_present_sylph_pruned"])
        h0 = (v0 / 0.32) * bph
        h1 = max((v1 / 0.32) * bph, 1.5)
        lines.append(f'  <rect x="{cx-bw-3:.1f}" y="{by0+bph-h0:.1f}" width="{bw}" height="{h0:.1f}" rx="2" fill="#dc2626"/>')
        lines.append(f'  <text x="{cx-bw/2-3:.1f}" y="{by0+bph-h0-5:.1f}" text-anchor="middle" class="val">{v0:.3f}</text>')
        lines.append(f'  <rect x="{cx+3:.1f}" y="{by0+bph-h1:.1f}" width="{bw}" height="{h1:.1f}" rx="2" fill="#10b981"/>')
        lines.append(f'  <text x="{cx+bw/2+3:.1f}" y="{by0+bph-h1-5:.1f}" text-anchor="middle" class="val">{v1:.3f}</text>')
        for li, part in enumerate(short[r["community_id"]].split("\n")):
            lines.append(f'  <text x="{cx:.1f}" y="{by0+bph+18+li*13}" text-anchor="middle" class="axis">{part}</text>')

    # Shared Legend
    lines.append(f'  <rect x="{bx0+12}" y="{by0+6}" width="10" height="10" fill="#dc2626"/>')
    lines.append(f'  <text x="{bx0+26}" y="{by0+15}" class="note">Unpruned Expanded Ref (+12 absent decoys)</text>')
    lines.append(f'  <rect x="{bx0+12}" y="{by0+22}" width="10" height="10" fill="#10b981"/>')
    lines.append(f'  <text x="{bx0+26}" y="{by0+31}" class="note">MetaUQ Sylph-Gated Pruned Ref</text>')

    lines.append('  <text x="28" y="424" class="note">Source: results/gate0b/strain_decoy_pruned/pruning_impact_summary.tsv (OSC Job 8839511, CoverM 0.8.0 + Sylph 1.0.0).</text>')
    lines.append("</svg>")
    OUT_SVG.write_text("\n".join(lines))
    print(f"Generated {OUT_SVG}")


if __name__ == "__main__":
    main()
