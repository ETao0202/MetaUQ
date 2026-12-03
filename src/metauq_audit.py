"""Unified Cohort Evidence Ledger & Interactive HTML Audit Dashboard (Module 5: `metauq audit`).

Aggregates outputs from the 4 upstream MetaUQ calibration stages + Stage 3 Scientific
Integrity Guardrails (`--manifest`) into:
  1. `cohort_evidence_ledger.json` — machine-readable uncertainty, risk & guardrail ledger
  2. `cohort_evidence_summary.tsv` — flat sample-level summary table
  3. `metauq_report.html`          — standalone zero-dependency HTML audit dashboard
  4. `exports/parslet_clean_prevalence.tsv` (optional) — prevalence-purified table
"""
from __future__ import annotations

import csv
import html
import json
from dataclasses import asdict
from pathlib import Path

from src.metauq_guards import GuardViolation, validate_cohort_metadata
from src.schemas import METAUQ_VERSION


def _read_tsv(path: Path) -> list[dict[str, str]]:
    if not path or not path.exists():
        return []
    with path.open() as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def _sample_id_from_path(path: Path, suffix: str) -> str:
    name = path.name
    if name.endswith(suffix):
        return name[: -len(suffix)].rstrip("_.")
    return path.stem


def build_cohort_audit(
    input_dir: Path,
    output_dir: Path,
    fp_budget: float = 0.01,
    stack_name: str = "V1_Sylph_Strobealign_SemiBin2_geNomad_CheckM2",
    export_parslet: bool = False,
    manifest_path: Path | None = None,
) -> tuple[dict[str, object], list[GuardViolation]]:
    """Scan `input_dir` for MetaUQ module TSVs, run Stage 3 guardrails, and build ledger + HTML."""
    output_dir.mkdir(parents=True, exist_ok=True)

    violations: list[GuardViolation] = []
    if manifest_path is not None:
        manifest_rows = _read_tsv(manifest_path)
        violations = validate_cohort_metadata(manifest_rows)

    decoy_files = sorted(input_dir.rglob("*pruned_references.tsv"))
    forecast_files = sorted(input_dir.rglob("*ko_recovery_forecast.tsv"))
    replicon_contig_files = sorted(input_dir.rglob("*replicon_contigs.tsv"))
    replicon_summary_files = sorted(input_dir.rglob("*replicon_summary.tsv"))
    pathway_files = sorted(input_dir.rglob("*calibrated_pathways.tsv"))

    samples: dict[str, dict[str, object]] = {}

    def _ensure(sid: str) -> dict[str, object]:
        if sid not in samples:
            samples[sid] = {
                "sample_id": sid,
                "candidates_total": 0,
                "decoys_pruned": 0,
                "decoy_prune_rate": 0.0,
                "genomes_forecasted": 0,
                "predicted_assemblable_mags": 0,
                "predicted_mean_ko_recovery": None,
                "assembly_blindspots": 0,
                "assembly_grade": "NA",
                "chromosome_bp_retention": None,
                "plasmid_bp_retention": None,
                "unbinned_plasmid_rescue": 0,
                "rescued_feature_count": 0,
                "pathways_total": 0,
                "pathways_suppressed_fp_guard": 0,
                "pathways_imputed_above_tau": 0,
                "focus_modules_flagged": 0,
            }
        return samples[sid]

    prevalence_counts: dict[str, dict[str, int]] = {}
    replicon_rescue_records: list[dict[str, object]] = []
    pathway_risk_records: list[dict[str, object]] = []

    for f in decoy_files:
        sid = _sample_id_from_path(f, "_pruned_references.tsv")
        rec = _ensure(sid)
        rows = _read_tsv(f)
        tot = len(rows)
        pruned = sum(1 for r in rows if r.get("status") == "pruned")
        rec["candidates_total"] = tot
        rec["decoys_pruned"] = pruned
        rec["decoy_prune_rate"] = round(pruned / tot, 6) if tot else 0.0
        for r in rows:
            acc = r.get("accession", "")
            if not acc:
                continue
            pv = prevalence_counts.setdefault(acc, {"raw_candidates": 0, "retained_clean": 0})
            pv["raw_candidates"] += 1
            if r.get("status") == "retained":
                pv["retained_clean"] += 1

    for f in forecast_files:
        sid = _sample_id_from_path(f, "_ko_recovery_forecast.tsv")
        rec = _ensure(sid)
        rows = _read_tsv(f)
        if rows:
            vals = [float(r["expected_ko_recall"]) for r in rows]
            ge5_vals = [
                float(r["expected_ko_recall"])
                for r in rows
                if float(r.get("eff_cov", 0.0) or 0.0) >= 5.0
            ]
            # Evaluate mean KO recovery on assemblable >=5x stratum when present (prevents rare <1x dilution)
            mean_ko = (sum(ge5_vals) / len(ge5_vals)) if ge5_vals else (sum(vals) / len(vals))
            pred_mags = sum(1 for v in vals if v >= 0.50)
            n_blind = sum(1 for r in rows if r.get("risk_tier") == "assembly_blindspot")
            if len(rows) <= 30:
                grade = "A" if mean_ko >= 0.70 else ("B" if mean_ko >= 0.50 else ("C" if mean_ko >= 0.25 else "Skip-MAG"))
            else:
                grade = "A" if pred_mags >= 15 else ("B" if pred_mags >= 5 else ("C" if pred_mags >= 1 else "Skip-MAG"))
            rec["genomes_forecasted"] = len(rows)
            rec["predicted_assemblable_mags"] = pred_mags
            rec["predicted_mean_ko_recovery"] = round(mean_ko, 6)
            rec["assembly_blindspots"] = n_blind
            rec["assembly_grade"] = grade

    for f in replicon_summary_files:
        sid = _sample_id_from_path(f, "_replicon_summary.tsv")
        rec = _ensure(sid)
        for r in _read_tsv(f):
            cls = r.get("replicon_class")
            if cls == "chromosome":
                rec["chromosome_bp_retention"] = round(float(r.get("bp_retention", 0.0)), 6)
            elif cls == "plasmid":
                rec["plasmid_bp_retention"] = round(float(r.get("bp_retention", 0.0)), 6)
                rec["unbinned_plasmid_rescue"] = int(r.get("unbinned_rescue_contigs", 0))
                rec["rescued_feature_count"] = int(r.get("rescued_feature_count", 0) or 0)

    for f in replicon_contig_files:
        sid = _sample_id_from_path(f, "_replicon_contigs.tsv")
        _ensure(sid)
        for r in _read_tsv(f):
            if r.get("metauq_action") == "unbinned_plasmid_rescue":
                feats = [x for x in (r.get("rescued_features") or "").split(";") if x]
                replicon_rescue_records.append(
                    {
                        "sample_id": sid,
                        "contig_id": r["contig_id"],
                        "length_bp": int(r["length_bp"]),
                        "replicon_type": r["replicon_class"],
                        "plasmid_score": float(r.get("plasmid_score", 0.0)),
                        "binned": False,
                        "rescued_features": feats,
                    }
                )

    for f in pathway_files:
        sid = _sample_id_from_path(f, "_calibrated_pathways.tsv")
        rec = _ensure(sid)
        rows = _read_tsv(f)
        rec["pathways_total"] = len(rows)
        rec["pathways_suppressed_fp_guard"] = sum(
            1 for r in rows if r.get("imputation_gate") == "suppressed_fp_guard"
        )
        rec["pathways_imputed_above_tau"] = sum(
            1 for r in rows if r.get("imputation_gate") == "imputed_above_tau"
        )
        rec["focus_modules_flagged"] = sum(
            1 for r in rows if r.get("focus_flag") == "focus_module"
        )
        for r in rows:
            if r.get("imputation_gate") in {"suppressed_fp_guard", "imputed_above_tau"} or r.get("focus_flag") == "focus_module":
                pathway_risk_records.append(
                    {
                        "sample_id": sid,
                        "mag_id": r.get("bin_id", ""),
                        "module_id": r.get("module", ""),
                        "observed": float(r.get("observed", 0.0)),
                        "prior_calibrated": float(r.get("prior_calibrated", 0.0)),
                        "metauq_calibrated": float(r.get("metauq_calibrated", 0.0)),
                        "imputation_gate": r.get("imputation_gate", ""),
                        "focus_flag": r.get("focus_flag", "standard"),
                    }
                )

    sample_list = [samples[k] for k in sorted(samples)]
    ledger = {
        "meta": {
            "metauq_version": METAUQ_VERSION,
            "fp_budget": fp_budget,
            "stack": stack_name,
            "n_samples": len(sample_list),
            "guardrail_status": "FAILED" if any(v.severity == "ERROR" for v in violations) else "PASSED",
        },
        "guard_violations": [asdict(v) for v in violations],
        "sample_readiness": sample_list,
        "replicon_rescue": replicon_rescue_records[:5000],
        "pathway_calibration": pathway_risk_records[:5000],
    }

    ledger_path = output_dir / "cohort_evidence_ledger.json"
    ledger_path.write_text(json.dumps(ledger, indent=2) + "\n")

    summary_path = output_dir / "cohort_evidence_summary.tsv"
    if sample_list:
        with summary_path.open("w", newline="") as fh:
            w = csv.DictWriter(fh, fieldnames=list(sample_list[0].keys()), delimiter="\t")
            w.writeheader()
            w.writerows(sample_list)
    else:
        summary_path.write_text("sample_id\n")

    if export_parslet and prevalence_counts:
        exp_dir = output_dir / "exports"
        exp_dir.mkdir(parents=True, exist_ok=True)
        n_samp = max(len(decoy_files), 1)
        with (exp_dir / "parslet_clean_prevalence.tsv").open("w", newline="") as fh:
            w = csv.writer(fh, delimiter="\t")
            w.writerow(["accession", "raw_candidate_samples", "clean_retained_samples", "clean_prevalence", "prevalence_delta"])
            for acc in sorted(prevalence_counts):
                rc = prevalence_counts[acc]["raw_candidates"]
                cc = prevalence_counts[acc]["retained_clean"]
                w.writerow([acc, rc, cc, f"{cc / n_samp:.6f}", f"{(cc - rc) / n_samp:.6f}"])

    report_path = output_dir / "metauq_report.html"
    report_path.write_text(_render_html_report(ledger))
    return ledger, violations


def _render_html_report(ledger: dict[str, object]) -> str:
    meta = ledger["meta"]
    samples = ledger["sample_readiness"]
    rescues = ledger["replicon_rescue"]
    violations = ledger.get("guard_violations", [])
    tot_pruned = sum(int(s["decoys_pruned"]) for s in samples)
    tot_blind = sum(int(s["assembly_blindspots"]) for s in samples)
    tot_rescue = sum(int(s["unbinned_plasmid_rescue"]) for s in samples)
    tot_fp_sup = sum(int(s["pathways_suppressed_fp_guard"]) for s in samples)

    if violations:
        v_items = "".join(
            f"<li><strong>[{html.escape(v['severity'])}] {html.escape(v['check'])}</strong>: {html.escape(v['message'])}</li>"
            for v in violations
        )
        guard_banner = f'<div class="banner fail"><strong>Scientific Integrity Guardrails BLOCKED ({len(violations)} issue(s)):</strong><ul>{v_items}</ul></div>'
    else:
        guard_banner = '<div class="banner pass"><strong>Scientific Integrity Guardrails PASSED:</strong> No subject split leakage, mixed abundance denominators, or reference version drift detected.</div>'

    rows_html = []
    for s in samples:
        rows_html.append(
            "<tr>"
            f"<td>{html.escape(str(s['sample_id']))}</td>"
            f"<td>{s['assembly_grade']}</td>"
            f"<td>{s['decoys_pruned']}/{s['candidates_total']} ({float(s['decoy_prune_rate'])*100:.1f}%)</td>"
            f"<td>{s['predicted_mean_ko_recovery'] if s['predicted_mean_ko_recovery'] is not None else 'NA'}</td>"
            f"<td>{s['chromosome_bp_retention'] if s['chromosome_bp_retention'] is not None else 'NA'}</td>"
            f"<td>{s['plasmid_bp_retention'] if s['plasmid_bp_retention'] is not None else 'NA'}</td>"
            f"<td>{s['unbinned_plasmid_rescue']} (feat: {s['rescued_feature_count']})</td>"
            f"<td>{s['pathways_suppressed_fp_guard']} / {s['pathways_total']}</td>"
            "</tr>"
        )

    rescue_html = []
    for r in rescues[:100]:
        feats = ", ".join(r["rescued_features"]) if r["rescued_features"] else "-"
        rescue_html.append(
            "<tr>"
            f"<td>{html.escape(str(r['sample_id']))}</td>"
            f"<td>{html.escape(str(r['contig_id']))}</td>"
            f"<td>{r['length_bp']}</td>"
            f"<td>{r['plasmid_score']:.3f}</td>"
            f"<td>{html.escape(feats)}</td>"
            "</tr>"
        )

    return f"""<!DOCTYPE html>
<html lang="en">
<head>
<meta charset="utf-8">
<title>MetaUQ Cohort Evidence Audit Report</title>
<style>
  body {{ font-family: -apple-system, BlinkMacSystemFont, "Segoe UI", Roboto, sans-serif; margin: 28px; color: #1b2430; background: #f8fafc; }}
  h1 {{ margin-bottom: 4px; color: #0f172a; }}
  .sub {{ color: #475569; margin-bottom: 16px; font-size: 14px; }}
  .banner {{ padding: 12px 16px; border-radius: 8px; margin-bottom: 20px; font-size: 13.5px; }}
  .banner.pass {{ background: #ecfdf5; border: 1px solid #10b981; color: #065f46; }}
  .banner.fail {{ background: #fef2f2; border: 1px solid #ef4444; color: #991b1b; }}
  .banner ul {{ margin: 6px 0 0 18px; padding: 0; }}
  .cards {{ display: grid; grid-template-columns: repeat(4, 1fr); gap: 14px; margin-bottom: 24px; }}
  .card {{ background: #fff; border: 1px solid #e2e8f0; border-radius: 10px; padding: 14px 16px; box-shadow: 0 1px 2px rgba(0,0,0,0.04); }}
  .card .k {{ font-size: 12px; text-transform: uppercase; color: #64748b; letter-spacing: 0.04em; }}
  .card .v {{ font-size: 26px; font-weight: 700; color: #0f172a; margin-top: 4px; }}
  table {{ width: 100%; border-collapse: collapse; background: #fff; border: 1px solid #e2e8f0; border-radius: 8px; overflow: hidden; margin-bottom: 24px; font-size: 13px; }}
  th, td {{ padding: 9px 11px; text-align: left; border-bottom: 1px solid #e2e8f0; }}
  th {{ background: #f1f5f9; font-weight: 600; color: #334155; }}
  tr:hover {{ background: #f8fafc; }}
</style>
</head>
<body>
  <h1>MetaUQ Cohort Evidence Audit Report</h1>
  <div class="sub">Version {html.escape(str(meta['metauq_version']))} | Stack: {html.escape(str(meta['stack']))} | FP Budget: {meta['fp_budget']} | Samples: {meta['n_samples']}</div>
  {guard_banner}
  <div class="cards">
    <div class="card"><div class="k">Absent Decoys Pruned</div><div class="v">{tot_pruned}</div></div>
    <div class="card"><div class="k">Assembly Blindspots</div><div class="v">{tot_blind}</div></div>
    <div class="card"><div class="k">Unbinned Plasmids Rescued</div><div class="v">{tot_rescue}</div></div>
    <div class="card"><div class="k">Pathway FPs Suppressed</div><div class="v">{tot_fp_sup}</div></div>
  </div>
  <h2>Sample-Level Evidence Summary</h2>
  <table>
    <thead><tr><th>Sample</th><th>Grade</th><th>Decoys Pruned</th><th>Mean Pred KO Rec.</th><th>Chr bp Ret.</th><th>Plasmid bp Ret.</th><th>Rescued Plasmids</th><th>Pathway FP Guarded</th></tr></thead>
    <tbody>{''.join(rows_html) or '<tr><td colspan="8">No samples found.</td></tr>'}</tbody>
  </table>
  <h2>Unbinned Plasmid Rescue Queue (Top 100)</h2>
  <table>
    <thead><tr><th>Sample</th><th>Contig</th><th>Length (bp)</th><th>Plasmid Score</th><th>Rescued Features (AMR/VF/AMP)</th></tr></thead>
    <tbody>{''.join(rescue_html) or '<tr><td colspan="5">No unbinned plasmids flagged.</td></tr>'}</tbody>
  </table>
</body>
</html>
"""
