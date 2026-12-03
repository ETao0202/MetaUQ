"""Unified Cohort Evidence Ledger & Interactive HTML Audit Dashboard (Module 5: `metauq audit`).

Aggregates outputs from the 4 upstream MetaUQ calibration stages, per-stage SHA-256
provenance receipts (`*.verified.json`), and Scientific Integrity Guardrails (`--manifest`) into:
  1. `cohort_evidence_ledger.json` — machine-readable uncertainty, 5-state terminal status,
     stage provenance, and localized guardrail violations
  2. `cohort_evidence_summary.tsv` — flat sample-level summary table with explicit terminal_state
  3. `metauq_report.html`          — standalone zero-dependency HTML audit dashboard
  4. `exports/parslet_clean_prevalence.tsv` (optional) — prevalence-purified table
"""
from __future__ import annotations

import csv
import html
import json
from collections import Counter
from dataclasses import asdict
from pathlib import Path

from src.metauq_guards import (
    GuardViolation,
    classify_sample_terminal_state,
    validate_cohort_metadata,
)
from src.schemas import METAUQ_VERSION


def _read_tsv(path: Path) -> list[dict[str, str]]:
    if not path or not path.exists():
        return []
    with path.open() as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def _read_csv(path: Path) -> list[dict[str, str]]:
    if not path or not path.exists():
        return []
    with path.open() as fh:
        return list(csv.DictReader(fh))


def _sample_id_from_path(path: Path, suffix: str) -> str:
    name = path.name
    if name.endswith(suffix):
        return name[: -len(suffix)].rstrip("_.")
    return path.stem


def _load_stage_receipts(input_dir: Path) -> list[dict[str, object]]:
    receipts: list[dict[str, object]] = []
    for rf in sorted(input_dir.rglob("*.verified.json")):
        try:
            obj = json.loads(rf.read_text())
            if isinstance(obj, dict):
                obj.setdefault("receipt_file", rf.name)
                receipts.append(obj)
        except Exception as exc:
            receipts.append(
                {
                    "stage": rf.stem,
                    "path": str(rf),
                    "passed": False,
                    "failure_reason": f"corrupt_receipt:{exc}",
                    "receipt_file": rf.name,
                }
            )
    return receipts


def run_preflight_guard_report(
    manifest_path: Path,
    output_dir: Path,
    samplesheet_path: Path | None = None,
) -> tuple[dict[str, object], list[GuardViolation]]:
    """Run pre-downstream scientific-validity guardrails and emit localized JSON + HTML reports."""
    output_dir.mkdir(parents=True, exist_ok=True)
    manifest_rows = _read_tsv(manifest_path)

    expected_samples: set[str] | None = None
    expected_groups: dict[str, str] | None = None
    if samplesheet_path is not None and samplesheet_path.exists():
        ss_rows = _read_csv(samplesheet_path)
        expected_samples = {
            (r.get("sample_id") or "").strip()
            for r in ss_rows
            if (r.get("sample_id") or "").strip()
        }
        expected_groups = {
            (r.get("sample_id") or "").strip(): (r.get("group_id") or "").strip()
            for r in ss_rows
            if (r.get("sample_id") or "").strip() and (r.get("group_id") or "").strip()
        }

    violations = validate_cohort_metadata(
        manifest_rows,
        expected_samples=expected_samples,
        expected_sample_groups=expected_groups,
    )
    status = "FAILED" if any(v.severity == "ERROR" for v in violations) else "PASSED"
    report = {
        "metauq_version": METAUQ_VERSION,
        "guardrail_status": status,
        "manifest": str(manifest_path),
        "samplesheet": str(samplesheet_path) if samplesheet_path else "",
        "n_manifest_rows": len(manifest_rows),
        "n_violations": len(violations),
        "violations": [asdict(v) for v in violations],
    }
    (output_dir / "preflight_guard_report.json").write_text(json.dumps(report, indent=2) + "\n")
    (output_dir / "preflight_guard_report.html").write_text(_render_preflight_html(report))
    return report, violations


def build_cohort_audit(
    input_dir: Path,
    output_dir: Path,
    fp_budget: float = 0.01,
    stack_name: str = "V1_Sylph_Strobealign_SemiBin2_geNomad_CheckM2",
    export_parslet: bool = False,
    manifest_path: Path | None = None,
    samplesheet_path: Path | None = None,
) -> tuple[dict[str, object], list[GuardViolation]]:
    """Scan `input_dir` for MetaUQ module TSVs + provenance receipts, run guardrails, build ledger + HTML."""
    output_dir.mkdir(parents=True, exist_ok=True)

    expected_samples: set[str] | None = None
    expected_groups: dict[str, str] | None = None
    if samplesheet_path is not None and samplesheet_path.exists():
        ss_rows = _read_csv(samplesheet_path)
        expected_samples = {
            (r.get("sample_id") or "").strip()
            for r in ss_rows
            if (r.get("sample_id") or "").strip()
        }
        expected_groups = {
            (r.get("sample_id") or "").strip(): (r.get("group_id") or "").strip()
            for r in ss_rows
            if (r.get("sample_id") or "").strip() and (r.get("group_id") or "").strip()
        }

    violations: list[GuardViolation] = []
    if manifest_path is not None:
        manifest_rows = _read_tsv(manifest_path)
        violations = validate_cohort_metadata(
            manifest_rows,
            expected_samples=expected_samples,
            expected_sample_groups=expected_groups,
        )

    stage_provenance = _load_stage_receipts(input_dir)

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
                "terminal_state": "SUCCESS",
                "terminal_reason": "all_required_stages_verified",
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
    contigs_seen_per_sample: dict[str, int] = {}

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
            contigs_seen_per_sample[sid] = contigs_seen_per_sample.get(sid, 0) + int(r.get("total_contigs", 0) or 0)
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
            contigs_seen_per_sample[sid] = contigs_seen_per_sample.get(sid, 0) + 1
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

    # Ensure every expected sample (from samplesheet if supplied) receives an explicit terminal state
    if expected_samples:
        for sid in sorted(expected_samples):
            if sid not in samples:
                rec = _ensure(sid)
                rec["terminal_state"] = "STEP_FAILED"
                rec["terminal_reason"] = "expected_sample_missing_all_stage_outputs"

    # Compute explicit 5-state terminal status for every sample
    failed_receipts_by_sample: dict[str, list[str]] = {}
    for rp in stage_provenance:
        if not rp.get("passed", True):
            rname = str(rp.get("receipt_file") or rp.get("path") or "")
            for sid in samples:
                if sid in rname:
                    failed_receipts_by_sample.setdefault(sid, []).append(str(rp.get("failure_reason") or rp.get("reason") or "stage_failed"))

    for sid, rec in samples.items():
        if rec["terminal_state"] == "STEP_FAILED" and rec["terminal_reason"] == "expected_sample_missing_all_stage_outputs":
            continue
        has_failed_receipt = bool(failed_receipts_by_sample.get(sid))
        missing_ref = (
            rec["candidates_total"] > 0
            and rec["decoys_pruned"] == rec["candidates_total"]
            and rec["genomes_forecasted"] == 0
            and contigs_seen_per_sample.get(sid, 0) == 0
        )
        state, reason = classify_sample_terminal_state(
            step_failed=has_failed_receipt,
            missing_reference=missing_ref,
            genomes_detected=int(rec["genomes_forecasted"]),
            contigs_or_features=contigs_seen_per_sample.get(sid, 0) + int(rec["pathways_total"]),
            mean_ko_recovery=rec["predicted_mean_ko_recovery"] if isinstance(rec["predicted_mean_ko_recovery"], float) else None,
        )
        if has_failed_receipt:
            reason = ";".join(failed_receipts_by_sample[sid])
        rec["terminal_state"] = state
        rec["terminal_reason"] = reason

    sample_list = [samples[k] for k in sorted(samples)]
    terminal_counts: dict[str, int] = {}
    for s in sample_list:
        st = str(s["terminal_state"])
        terminal_counts[st] = terminal_counts.get(st, 0) + 1

    ledger = {
        "meta": {
            "metauq_version": METAUQ_VERSION,
            "fp_budget": fp_budget,
            "stack": stack_name,
            "n_samples": len(sample_list),
            "terminal_state_counts": terminal_counts,
            "n_stage_receipts": len(stage_provenance),
            "guardrail_status": "FAILED" if any(v.severity == "ERROR" for v in violations) else "PASSED",
        },
        "guard_violations": [asdict(v) for v in violations],
        "sample_readiness": sample_list,
        "stage_provenance": stage_provenance,
        "reference_comparisons": [json.loads(path.read_text()) for path in
                                  sorted(input_dir.rglob("*_reference_comparison.json"))],
        "reference_review_plan": next((json.loads(path.read_text()) for path in
                                       input_dir.rglob("reference_review_plan.json")), None),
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
        summary_path.write_text("sample_id\tterminal_state\tterminal_reason\n")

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


def _render_preflight_html(report: dict[str, object]) -> str:
    violations = report.get("violations", [])
    rows = []
    for v in violations:
        sids = ", ".join(v.get("sample_ids") or []) or "-"
        srcs = ", ".join(v.get("input_sources") or []) or "-"
        rows.append(
            "<tr>"
            f"<td>{html.escape(str(v['severity']))}</td>"
            f"<td>{html.escape(str(v['check']))}</td>"
            f"<td>{html.escape(sids)}</td>"
            f"<td>{html.escape(srcs)}</td>"
            f"<td>{html.escape(str(v['message']))}</td>"
            "</tr>"
        )
    return f"""<!DOCTYPE html>
<html lang="en">
<head><meta charset="utf-8"><title>MetaUQ Preflight Scientific Guard Report</title>
<style>body{{font-family:-apple-system,sans-serif;margin:28px;color:#1b2430}}table{{width:100%;border-collapse:collapse;font-size:13px}}th,td{{padding:8px 10px;border:1px solid #cbd5e1;text-align:left}}th{{background:#f1f5f9}}</style>
</head>
<body>
<h1>MetaUQ Preflight Scientific Guard Report</h1>
<p>Status: <strong>{html.escape(str(report['guardrail_status']))}</strong> | Manifest: {html.escape(str(report['manifest']))} | Violations: {report['n_violations']}</p>
<table>
<thead><tr><th>Severity</th><th>Check</th><th>Affected Samples</th><th>Input Sources</th><th>Diagnostic</th></tr></thead>
<tbody>{''.join(rows) or '<tr><td colspan="5">No scientific-validity violations detected.</td></tr>'}</tbody>
</table>
</body></html>
"""


def _render_html_report(ledger: dict[str, object]) -> str:
    meta = ledger["meta"]
    samples = ledger["sample_readiness"]
    rescues = ledger["replicon_rescue"]
    violations = ledger.get("guard_violations", [])
    provenance = ledger.get("stage_provenance", [])
    tot_pruned = sum(int(s["decoys_pruned"]) for s in samples)
    tot_blind = sum(int(s["assembly_blindspots"]) for s in samples)
    tot_rescue = sum(int(s["unbinned_plasmid_rescue"]) for s in samples)
    tot_fp_sup = sum(int(s["pathways_suppressed_fp_guard"]) for s in samples)

    if violations:
        v_items = []
        for v in violations:
            sids = ", ".join(v.get("sample_ids") or [])
            srcs = ", ".join(v.get("input_sources") or [])
            loc = f" | samples=[{html.escape(sids)}] | inputs=[{html.escape(srcs)}]" if (sids or srcs) else ""
            v_items.append(
                f"<li><strong>[{html.escape(v['severity'])}] {html.escape(v['check'])}</strong>: "
                f"{html.escape(v['message'])}{loc}</li>"
            )
        guard_banner = f'<div class="banner fail"><strong>Scientific Integrity Guardrails BLOCKED ({len(violations)} issue(s)):</strong><ul>{"".join(v_items)}</ul></div>'
    else:
        guard_banner = '<div class="banner pass"><strong>Scientific Integrity Guardrails PASSED:</strong> No sample/group mismatch, subject split leakage, mixed abundance denominators, or reference version drift detected.</div>'

    rows_html = []
    for s in samples:
        rows_html.append(
            "<tr>"
            f"<td>{html.escape(str(s['sample_id']))}</td>"
            f"<td><strong>{html.escape(str(s['terminal_state']))}</strong><br><small>{html.escape(str(s['terminal_reason']))}</small></td>"
            f"<td>{s['assembly_grade']}</td>"
            f"<td>{s['decoys_pruned']}/{s['candidates_total']} ({float(s['decoy_prune_rate'])*100:.1f}%)</td>"
            f"<td>{s['predicted_mean_ko_recovery'] if s['predicted_mean_ko_recovery'] is not None else 'NA'}</td>"
            f"<td>{s['chromosome_bp_retention'] if s['chromosome_bp_retention'] is not None else 'NA'}</td>"
            f"<td>{s['plasmid_bp_retention'] if s['plasmid_bp_retention'] is not None else 'NA'}</td>"
            f"<td>{s['unbinned_plasmid_rescue']} (feat: {s['rescued_feature_count']})</td>"
            f"<td>{s['pathways_suppressed_fp_guard']} / {s['pathways_total']}</td>"
            "</tr>"
        )

    comparison_rows = []
    for row in ledger.get("reference_comparisons", []):
        absent_shares = " → ".join(
            f"{row[key]:.2%}" if row[key] is not None else "NA"
            for key in ("full_absent_share", "pruned_absent_share")
        )
        comparison_rows.append(
            "<tr>"
            f"<td>{html.escape(row['sample_id'])}</td>"
            f"<td>{html.escape(row['first_observed_difference'])}</td>"
            f"<td>{html.escape(row['evidence_state'])}</td>"
            f"<td>{html.escape(row['truth_state'])}</td>"
            f"<td>{row['full_assigned_reads']:g} → {row['pruned_assigned_reads']:g}</td>"
            f"<td>{absent_shares}</td>"
            "</tr>"
        )
    review = ledger.get("reference_review_plan")
    comparison_html = ""
    if review:
        decisions = Counter(row["decision"] for row in review["samples"])
        comparison_html = (
            "<h2>Reference Review Decisions</h2>"
            f"<p>{decisions['run_full']} selected, "
            f"{decisions['review_budget_exhausted']} deferred by budget, "
            f"{decisions['not_triggered']} below the review criteria.</p>"
        )
    if comparison_rows:
        comparison_html += f"""
  <h2>Competitive Mapping Reference Comparison</h2>
  <table>
    <thead><tr><th>Sample</th><th>First Observed Difference</th><th>Mapping Evidence</th><th>Truth Labels</th><th>Assigned Reads (Full → Pruned)</th><th>Assigned Share to Known-Absent References</th></tr></thead>
    <tbody>{''.join(comparison_rows)}</tbody>
  </table>"""

    prov_html = []
    for rp in provenance[:200]:
        srcs = ", ".join(rp.get("input_sources") or []) or "-"
        sha = str(rp.get("sha256") or "")
        prov_html.append(
            "<tr>"
            f"<td>{html.escape(str(rp.get('stage', '')))}</td>"
            f"<td>{html.escape(str(rp.get('path', '')))}</td>"
            f"<td>{html.escape(srcs)}</td>"
            f"<td>{html.escape(str(rp.get('container_or_tool_version', '') or '-'))}</td>"
            f"<td>{html.escape(str(rp.get('db_version', '') or '-'))}</td>"
            f"<td><code>{html.escape(sha[:16]) if sha else '-'}</code></td>"
            f"<td>{'PASS' if rp.get('passed', False) else 'FAIL'} ({html.escape(str(rp.get('failure_reason') or rp.get('reason') or ''))})</td>"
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
  <div class="sub">Version {html.escape(str(meta['metauq_version']))} | Stack: {html.escape(str(meta['stack']))} | FP Budget: {meta['fp_budget']} | Samples: {meta['n_samples']} | Stage Receipts: {meta['n_stage_receipts']}</div>
  {guard_banner}
  <div class="cards">
    <div class="card"><div class="k">Absent Decoys Pruned</div><div class="v">{tot_pruned}</div></div>
    <div class="card"><div class="k">Assembly Blindspots</div><div class="v">{tot_blind}</div></div>
    <div class="card"><div class="k">Unbinned Plasmids Rescued</div><div class="v">{tot_rescue}</div></div>
    <div class="card"><div class="k">Pathway FPs Suppressed</div><div class="v">{tot_fp_sup}</div></div>
  </div>
  <h2>Sample-Level Evidence & Terminal State Summary</h2>
  <table>
    <thead><tr><th>Sample</th><th>Terminal State</th><th>Grade</th><th>Decoys Pruned</th><th>Mean Pred KO Rec.</th><th>Chr bp Ret.</th><th>Plasmid bp Ret.</th><th>Rescued Plasmids</th><th>Pathway FP Guarded</th></tr></thead>
    <tbody>{''.join(rows_html) or '<tr><td colspan="9">No samples found.</td></tr>'}</tbody>
  </table>
  {comparison_html}
  <h2>Per-Stage Provenance & Checksum Receipts</h2>
  <table>
    <thead><tr><th>Stage</th><th>Output</th><th>Input Sources</th><th>Tool / Container Version</th><th>DB Version</th><th>SHA-256 (16)</th><th>Status</th></tr></thead>
    <tbody>{''.join(prov_html) or '<tr><td colspan="7">No stage provenance receipts found.</td></tr>'}</tbody>
  </table>
  <h2>Unbinned Plasmid Rescue Queue (Top 100)</h2>
  <table>
    <thead><tr><th>Sample</th><th>Contig</th><th>Length (bp)</th><th>Plasmid Score</th><th>Rescued Features (AMR/VF/AMP)</th></tr></thead>
    <tbody>{''.join(rescue_html) or '<tr><td colspan="5">No unbinned plasmids flagged.</td></tr>'}</tbody>
  </table>
</body>
</html>
"""
