"""Opt-in Interactive HTML Dashboard for MetaUQ (`metauq report`).

Strictly separate from `metauq audit` so machine-readable audit/smoke directories
remain pure TSV/JSON with zero HTML clutter unless the user runs `metauq report`.
"""
from __future__ import annotations

import csv
import html
import json
from pathlib import Path


def _read_tsv(path: Path) -> list[dict[str, str]]:
    if not path.exists():
        return []
    with path.open() as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def _svg_bar(pct: float, color: str = "#2563eb") -> str:
    w = max(0.0, min(100.0, pct))
    return (
        f'<svg width="110" height="12" viewBox="0 0 110 12" aria-label="{w:.1f}%">'
        f'<rect x="0" y="1" width="100" height="10" rx="2" fill="#e2e8f0"/>'
        f'<rect x="0" y="1" width="{w:.1f}" height="10" rx="2" fill="{color}"/>'
        f"</svg>"
    )


def build_interactive_report(results_dir: Path, out_html: Path) -> Path:
    """Scan MetaUQ outputs under `results_dir` and render a self-contained HTML dashboard."""
    ledger_files = sorted(results_dir.rglob("cohort_evidence_ledger.json"))
    ledger = json.loads(ledger_files[0].read_text()) if ledger_files else {}
    summary_files = sorted(results_dir.rglob("cohort_evidence_summary.tsv"))
    summary_rows = _read_tsv(summary_files[0]) if summary_files else []
    status_rows = _read_tsv(results_dir / "auto" / "status.tsv")
    cluster_rows = _read_tsv(results_dir / "v1_nrmag_catalog" / "nrmag_clusters.tsv")

    rescue_rows: list[dict[str, str]] = []
    for p in sorted(results_dir.rglob("*_replicon_contigs.tsv")):
        sid = p.name.replace("_replicon_contigs.tsv", "")
        for r in _read_tsv(p):
            if r.get("metauq_action") in {
                "unbinned_plasmid_rescue",
                "binned_plasmid_host_mismatch_alert",
            }:
                r["sample_id"] = sid
                rescue_rows.append(r)

    n_samples = len(summary_rows) or len({r.get("sample_id", "") for r in status_rows if r.get("sample_id")})
    n_reps = len({r.get("representative_mag", "") for r in cluster_rows if r.get("representative_mag")})
    n_rescued = sum(1 for r in rescue_rows if r.get("metauq_action") == "unbinned_plasmid_rescue")
    n_mismatch = sum(1 for r in rescue_rows if r.get("metauq_action") == "binned_plasmid_host_mismatch_alert")
    guard_status = html.escape(str(ledger.get("meta", {}).get("guardrail_status", "NOT_RUN")))

    sample_trs = []
    for r in summary_rows:
        state = r.get("terminal_state", "UNKNOWN")
        badge_cls = "ok" if state == "SUCCESS" else "warn"
        ko = r.get("predicted_mean_ko_recovery") or "0"
        try:
            ko_pct = float(ko) * 100.0
        except ValueError:
            ko_pct = 0.0
        sample_trs.append(
            "<tr>"
            f"<td>{html.escape(r.get('sample_id', ''))}</td>"
            f"<td><span class='badge {badge_cls}'>{html.escape(state)}</span></td>"
            f"<td>{html.escape(r.get('assembly_grade', 'NA'))}</td>"
            f"<td>{_svg_bar(ko_pct)} {ko_pct:.1f}%</td>"
            f"<td>{html.escape(r.get('plasmid_bp_retention') or 'NA')}</td>"
            f"<td>{html.escape(r.get('unbinned_plasmid_rescue', '0'))}</td>"
            f"<td>{html.escape(r.get('rescued_feature_count', '0'))}</td>"
            "</tr>"
        )

    rescue_trs = []
    for r in rescue_rows[:200]:
        rescue_trs.append(
            "<tr>"
            f"<td>{html.escape(r.get('sample_id', ''))}</td>"
            f"<td>{html.escape(r.get('contig_id', ''))}</td>"
            f"<td>{html.escape(r.get('length_bp', ''))}</td>"
            f"<td>{html.escape(r.get('metauq_action', ''))}</td>"
            f"<td>{html.escape(r.get('rescue_confidence', ''))}</td>"
            f"<td>{html.escape(r.get('rescued_features', '') or r.get('host_coabundance_r', ''))}</td>"
            "</tr>"
        )

    doc = f"""<!doctype html>
<html lang="en">
<head>
<meta charset="utf-8"/>
<title>MetaUQ Evidence-Calibrated Dashboard</title>
<style>
  body {{ font-family: -apple-system, BlinkMacSystemFont, 'Segoe UI', Roboto, sans-serif; margin: 2rem; color: #0f172a; background: #f8fafc; }}
  h1 {{ margin-bottom: 0.25rem; }}
  .sub {{ color: #475569; margin-bottom: 1.5rem; }}
  .grid {{ display: grid; grid-template-columns: repeat(auto-fit, minmax(180px, 1fr)); gap: 1rem; margin-bottom: 2rem; }}
  .card {{ background: #fff; border: 1px solid #e2e8f0; border-radius: 10px; padding: 1rem 1.25rem; box-shadow: 0 1px 2px rgba(15,23,42,0.04); }}
  .kpi {{ font-size: 1.75rem; font-weight: 700; color: #1e293b; }}
  .lbl {{ font-size: 0.85rem; color: #64748b; }}
  table {{ width: 100%; border-collapse: collapse; background: #fff; border-radius: 10px; overflow: hidden; border: 1px solid #e2e8f0; margin-bottom: 2rem; }}
  th, td {{ padding: 0.6rem 0.85rem; border-bottom: 1px solid #f1f5f9; text-align: left; font-size: 0.9rem; }}
  th {{ background: #f1f5f9; font-weight: 600; cursor: pointer; }}
  .badge {{ padding: 0.15rem 0.5rem; border-radius: 999px; font-size: 0.78rem; font-weight: 600; }}
  .ok {{ background: #dcfce7; color: #166534; }}
  .warn {{ background: #fef3c7; color: #92400e; }}
  input.filter {{ padding: 0.45rem 0.75rem; border: 1px solid #cbd5e1; border-radius: 6px; margin-bottom: 0.75rem; width: 280px; }}
</style>
</head>
<body>
  <h1>MetaUQ Cohort Evidence Dashboard</h1>
  <div class="sub">Source: <code>{html.escape(str(results_dir))}</code> &middot; Guardrails: <strong>{guard_status}</strong></div>
  <div class="grid">
    <div class="card"><div class="kpi">{n_samples}</div><div class="lbl">Cohort Samples</div></div>
    <div class="card"><div class="kpi">{n_reps}</div><div class="lbl">nrMAG Representatives</div></div>
    <div class="card"><div class="kpi">{n_rescued}</div><div class="lbl">Rescued Unbinned Plasmids</div></div>
    <div class="card"><div class="kpi">{n_mismatch}</div><div class="lbl">Plasmid Host Alerts</div></div>
  </div>
  <h2>Sample Uncertainty &amp; Readiness Summary</h2>
  <input class="filter" type="search" placeholder="Filter samples..." oninput="filterTable(this, 'sampleTbl')"/>
  <table id="sampleTbl">
    <thead><tr><th>Sample</th><th>Terminal State</th><th>Assembly Grade</th><th>Predicted KO Recovery</th><th>Plasmid bp Retention</th><th>Rescued Plasmids</th><th>Rescued Features</th></tr></thead>
    <tbody>{''.join(sample_trs) or '<tr><td colspan="7">No cohort_evidence_summary.tsv rows found.</td></tr>'}</tbody>
  </table>
  <h2>Replicon Rescue &amp; Host Co-abundance Alerts</h2>
  <table id="rescueTbl">
    <thead><tr><th>Sample</th><th>Contig</th><th>Length (bp)</th><th>Action</th><th>Confidence</th><th>Features / Host r</th></tr></thead>
    <tbody>{''.join(rescue_trs) or '<tr><td colspan="6">No plasmid rescue or host mismatch alerts.</td></tr>'}</tbody>
  </table>
<script>
function filterTable(input, id) {{
  const q = input.value.toLowerCase();
  for (const tr of document.querySelectorAll('#' + id + ' tbody tr')) {{
    tr.style.display = tr.textContent.toLowerCase().includes(q) ? '' : 'none';
  }}
}}
</script>
</body>
</html>
"""
    out_html.parent.mkdir(parents=True, exist_ok=True)
    out_html.write_text(doc)
    return out_html
