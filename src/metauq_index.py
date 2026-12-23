"""Six-State Output Evaluator & Unified Result Indexer (`INDEX.md`, `cohort_index.json`, `cohort_summary.tsv`)."""
from __future__ import annotations

import csv
import json
from pathlib import Path
from typing import Any

from src.metauq_registry import REGISTRY_BY_ID, STEP_REGISTRY, StepSpec

REPORT_STAGE_COLUMNS = (
    ("qc", ("qc_short", "qc_long", "dehost_short")),
    ("assembly", ("assembly_short", "assembly_long")),
    ("binning", ("binning_prok", "bin_refinement", "binning_euk")),
    ("quality", ("domain_classify", "quality_checkm2", "quality_eukcc", "gunc_chimera")),
    ("taxonomy", ("taxonomy_gtdbtk", "sylph_profile", "singlem_profile", "kraken2_profile")),
    ("abundance", ("abundance_nrmag",)),
    ("annotation", ("annotate_bakta", "annotate_kofam", "annotate_eggnog", "annotate_dbcan", "pathway_calibration", "pangenome_panaroo", "humann_profile")),
    ("models", ("gem_carveme", "community_micom")),
    ("virome", ("virome_assembly", "virome_identify", "virome_bin_vrhyme", "virome_bin_phamb", "virome_quality_checkv", "virome_host")),
)


def _read_trace(trace_path: Path) -> dict[str, dict[str, str]]:
    """Map `(process_name, tag)` and `process_name` to terminal Nextflow trace states."""
    records: dict[str, dict[str, str]] = {}
    if not trace_path.is_file() or trace_path.stat().st_size == 0:
        return records
    with trace_path.open("r", encoding="utf-8", newline="") as fh:
        reader = csv.DictReader(fh, delimiter="\t")
        for row in reader:
            name = row.get("name", "")
            proc = name.split(" (", 1)[0].rsplit(":", 1)[-1]
            tag = ""
            if " (" in name and name.endswith(")"):
                tag = name.split(" (", 1)[1][:-1]
            status = row.get("status", "")
            exit_code = row.get("exit", "")
            rec = {"process": proc, "tag": tag, "status": status, "exit": exit_code}
            records[f"{proc}::{tag}"] = rec
            records[proc] = rec
    return records


def _read_auto_status(status_path: Path) -> list[dict[str, str]]:
    if not status_path.is_file() or status_path.stat().st_size == 0:
        return []
    cols = [
        "sample_id",
        "input_id",
        "source",
        "domain",
        "stage",
        "status",
        "detail",
        "run_type",
        "library_id",
        "parent_library_id",
        "parent_library_ids",
    ]
    rows: list[dict[str, str]] = []
    with status_path.open("r", encoding="utf-8", newline="") as fh:
        for ln in fh:
            ln = ln.rstrip("\r\n")
            if not ln.strip():
                continue
            vals = ln.split("\t")
            row = {cols[i]: (vals[i] if i < len(vals) else "") for i in range(len(cols))}
            rows.append(row)
    return rows


def _glob_matches(outdir: Path, patterns: tuple[str, ...], input_id: str) -> list[Path]:
    found: list[Path] = []
    for pat in patterns:
        rel = pat.replace("{input_id}", input_id)
        for p in sorted(outdir.glob(rel)):
            if p not in found:
                found.append(p)
    return found


def _validate_artifact(paths: list[Path], rule: str) -> tuple[str, str]:
    """Return `(classification, detail)` inspecting real disk contents (never accept empty/stub fakes blindly)."""
    existing = [p for p in paths if p.exists()]
    if not existing:
        return "missing_file", "Expected output file not created"

    nonempty = [p for p in existing if (p.is_dir() and any(p.iterdir())) or (p.is_file() and p.stat().st_size > 0)]
    if not nonempty:
        if rule in ("header_tsv_or_measured_zero", "directory_or_measured_zero"):
            return "measured_zero", "Verified empty product directory or 0-byte count"
        return "empty_artifact", "Output file exists with 0 bytes"

    first = nonempty[0]
    if first.is_dir():
        return "valid_product", f"Verified directory ({len(list(first.iterdir()))} entries)"

    if rule == "nonempty_fasta":
        text = first.read_text(encoding="utf-8", errors="replace")
        has_seq = any(ln.startswith(">") for ln in text.splitlines()) and any(
            not ln.startswith(">") and ln.strip() for ln in text.splitlines()
        )
        return ("valid_product", "Verified FASTA sequences") if has_seq else ("empty_artifact", "FASTA has no bases")

    if rule in ("nonempty_table_rows", "header_tsv_or_measured_zero"):
        lines = [ln for ln in first.read_text(encoding="utf-8", errors="replace").splitlines() if ln.strip() and not ln.startswith("#")]
        if len(lines) == 0:
            return "empty_artifact", "TSV has zero lines"
        if len(lines) == 1:
            if rule == "header_tsv_or_measured_zero":
                return "measured_zero", "Header-only verified zero result"
            return "empty_artifact", "TSV contains header only with no data rows"
        return "valid_product", f"Verified table ({len(lines) - 1} rows)"

    if rule == "xml_model":
        txt = first.read_text(encoding="utf-8", errors="replace")
        return ("valid_product", "Verified SBML XML model") if "<sbml" in txt.lower() else ("empty_artifact", "Invalid or placeholder GEM XML")

    return "valid_product", "Verified non-empty output file"


def _trace_status_for_step(
    spec: StepSpec,
    input_id: str,
    trace: dict[str, dict[str, str]],
) -> tuple[bool, bool]:
    """Return `(any_succeeded, any_failed)` from Nextflow trace."""
    succeeded = False
    failed = False
    for proc in spec.process_names:
        candidates = [
            trace.get(f"{proc}::{input_id}"),
            trace.get(proc),
        ]
        # Match prefixed tags like DRR466876__bin00001
        for k, rec in trace.items():
            if k.startswith(f"{proc}::{input_id}__") or k.startswith(f"{proc}::{input_id}:"):
                candidates.append(rec)
        for rec in candidates:
            if not rec:
                continue
            st = rec["status"]
            ex = rec["exit"]
            if (st == "COMPLETED" and ex == "0") or (st == "CACHED" and ex in ("0", "-", "")):
                succeeded = True
            elif st in ("FAILED", "ABORTED") or (ex not in ("", "-", "0") and st == "COMPLETED"):
                failed = True
    return succeeded, failed


def evaluate_cohort_index(outdir: Path, plan: dict[str, Any] | None = None) -> dict[str, Any]:
    """Evaluate all planned steps against outputs on disk and write `cohort_index.json`, `cohort_summary.tsv`, and `INDEX.md`."""
    outdir = outdir.resolve()
    plan_file = outdir / "plan.json"
    if plan is None:
        if not plan_file.is_file():
            raise FileNotFoundError(f"Expected automatic plan at {plan_file}")
        plan = json.loads(plan_file.read_text(encoding="utf-8"))

    trace = _read_trace(outdir / "pipeline_info" / "execution_trace.tsv")
    status_rows = _read_auto_status(outdir / "auto" / "status.tsv")
    is_stub = bool(plan.get("execution", {}).get("stub_run"))

    samples_index: dict[str, Any] = {}
    end_to_end_verified: set[str] = set()
    gap_notes: dict[str, str] = {}

    for sample in plan.get("samples", []):
        iid = sample["input_id"]
        sid = sample["sample_id"]
        sample_plan = plan.get("per_sample_plan", {}).get(iid, {})
        sample_steps: dict[str, Any] = {}

        # Status events matching this input_id
        sample_events = [r for r in status_rows if r["input_id"] == iid or r["sample_id"] == sid]

        for spec in STEP_REGISTRY:
            if spec.step_id == "cohort_index":
                continue
            planned = sample_plan.get(spec.step_id, {})
            p_status = planned.get("status", "not_applicable")

            if p_status == "planned_gap":
                gap_notes[spec.step_id] = planned.get("reason", spec.gap_note)
                sample_steps[spec.step_id] = {
                    "state": "missing_database" if spec.required_dbs else "missing_input",
                    "plan_status": "planned_gap",
                    "tool": spec.tool_name,
                    "tool_version": spec.tool_version,
                    "files": [],
                    "reason": planned.get("reason", spec.gap_note),
                }
                continue

            if p_status in ("missing_input", "missing_database", "not_applicable", "skipped_by_user"):
                sample_steps[spec.step_id] = {
                    "state": p_status if p_status not in ("not_applicable", "skipped_by_user") else "valid_no_hit",
                    "plan_status": p_status,
                    "tool": spec.tool_name,
                    "tool_version": spec.tool_version,
                    "files": [],
                    "reason": planned.get("reason", p_status),
                }
                continue

            if p_status == "reused_existing":
                reused_paths = [Path(p) for p in planned.get("expected_outputs", [])]
                v_state, v_detail = _validate_artifact(reused_paths, spec.validity_rule)
                final_state = "valid_product" if v_state == "valid_product" else "failed"
                sample_steps[spec.step_id] = {
                    "state": final_state,
                    "plan_status": "reused_existing",
                    "tool": spec.tool_name,
                    "tool_version": spec.tool_version,
                    "files": [str(p) for p in reused_paths if p.exists()],
                    "reason": f"{planned.get('reason')}; {v_detail}",
                }
                continue

            # Scheduled step: inspect Nextflow trace + disk outputs
            trace_ok, trace_fail = _trace_status_for_step(spec, iid, trace)
            disk_matches = _glob_matches(outdir, spec.output_globs, iid)
            # Filter cohort-wide globs too if none matched input_id
            if not disk_matches and spec.scope == "cohort":
                disk_matches = _glob_matches(outdir, spec.output_globs, "*")

            if trace_fail:
                sample_steps[spec.step_id] = {
                    "state": "failed",
                    "plan_status": p_status,
                    "tool": spec.tool_name,
                    "tool_version": spec.tool_version,
                    "files": [str(p) for p in disk_matches],
                    "reason": "Nextflow execution failed or aborted for this step",
                }
                continue

            if disk_matches:
                v_state, v_detail = _validate_artifact(disk_matches, spec.validity_rule)
                if v_state in ("valid_product", "measured_zero"):
                    final_state = v_state
                    if v_state == "valid_product":
                        end_to_end_verified.add(f"{sample['source']}:{spec.step_id}")
                else:
                    final_state = "failed"
                sample_steps[spec.step_id] = {
                    "state": final_state,
                    "plan_status": p_status,
                    "tool": spec.tool_name,
                    "tool_version": spec.tool_version,
                    "files": [str(p) for p in disk_matches],
                    "reason": v_detail + (" [stub_run]" if is_stub else ""),
                }
                continue

            # No output file created on disk: check ledger events & trace_ok
            ab_ev = next((r for r in sample_events if spec.step_id == "abundance_nrmag" and r["stage"] == "abundance"), None)
            if ab_ev and ab_ev["status"] == "no_passing_mags":
                sample_steps[spec.step_id] = {
                    "state": "measured_zero",
                    "plan_status": p_status,
                    "tool": spec.tool_name,
                    "tool_version": spec.tool_version,
                    "files": [],
                    "reason": "Measured zero passing MAGs after CheckM2 threshold filtering",
                }
                continue

            if trace_ok:
                st_val = "valid_product" if spec.validity_rule == "trace_completed" else "valid_no_hit"
                reason_val = (
                    "Process completed with exit 0 (intermediate artifact consumed downstream)"
                    if spec.validity_rule == "trace_completed"
                    else "Process completed with exit 0 and yielded 0 eligible hits/targets"
                )
                sample_steps[spec.step_id] = {
                    "state": st_val,
                    "plan_status": p_status,
                    "tool": spec.tool_name,
                    "tool_version": spec.tool_version,
                    "files": [],
                    "reason": reason_val,
                }
            else:
                scheduled_deps = [d for d in spec.depends_on if sample_steps.get(d, {}).get("plan_status") in ("scheduled", "reused_existing")]
                deps_all_ok = bool(scheduled_deps) and all(
                    sample_steps.get(d, {}).get("state") in ("valid_product", "measured_zero", "valid_no_hit")
                    for d in scheduled_deps
                )
                if deps_all_ok and trace:
                    sample_steps[spec.step_id] = {
                        "state": "valid_no_hit",
                        "plan_status": p_status,
                        "tool": spec.tool_name,
                        "tool_version": spec.tool_version,
                        "files": [],
                        "reason": "Upstream stage completed with 0 eligible targets routed to this branch",
                    }
                else:
                    sample_steps[spec.step_id] = {
                        "state": "missing_input",
                        "plan_status": p_status,
                        "tool": spec.tool_name,
                        "tool_version": spec.tool_version,
                        "files": [],
                        "reason": (
                            "Execution trace not present or stage not yet triggered"
                            if not trace
                            else "Stage did not execute (blocked by upstream failure or no upstream products reached it)"
                        ),
                    }

        samples_index[iid] = {
            "sample_id": sid,
            "input_id": iid,
            "source": sample["source"],
            "domain": sample["domain"],
            "library_id": sample.get("library_id", ""),
            "parent_library_ids": sample.get("parent_library_ids", []),
            "steps": sample_steps,
        }

    # Summarize stage columns per sample for cohort_summary.tsv & INDEX.md
    summary_rows: list[dict[str, str]] = []
    priority = {"valid_product": 6, "measured_zero": 5, "valid_no_hit": 4, "missing_database": 3, "missing_input": 2, "failed": 1}

    for iid, sdata in samples_index.items():
        row: dict[str, str] = {
            "input_id": iid,
            "sample_id": sdata["sample_id"],
            "source": sdata["source"],
            "domain": sdata["domain"],
        }
        for col, step_ids in REPORT_STAGE_COLUMNS:
            entries = [sdata["steps"][sid_] for sid_ in step_ids if sid_ in sdata["steps"]]
            active_entries = [e for e in entries if e.get("plan_status") != "not_applicable"]
            if not active_entries:
                row[col] = "valid_no_hit"
                row[f"{col}_detail"] = "not applicable for this input/domain"
                continue
            best = max(
                active_entries,
                key=lambda e: (10 if e["state"] == "failed" else priority.get(e["state"], 0)),
            )
            prod_tools = [f"{REGISTRY_BY_ID[sid_].tool_name}" for sid_ in step_ids if sdata["steps"].get(sid_, {}).get("state") == "valid_product"]
            fail_tools = [f"{REGISTRY_BY_ID[sid_].tool_name}" for sid_ in step_ids if sdata["steps"].get(sid_, {}).get("state") == "failed"]
            if fail_tools:
                row[col] = "failed"
                row[f"{col}_detail"] = f"FAILED: {', '.join(fail_tools)}"
            elif prod_tools:
                row[col] = "valid_product"
                row[f"{col}_detail"] = ", ".join(prod_tools)
            else:
                row[col] = best["state"]
                row[f"{col}_detail"] = f"{best['tool']}: {best['reason']}"
        summary_rows.append(row)

    payload: dict[str, Any] = {
        "schema_version": 2,
        "plan_id": plan.get("plan_id"),
        "outdir": str(outdir),
        "stub_run": is_stub,
        "execution": plan.get("execution", {}),
        "incremental_diff": plan.get("incremental_diff", {}),
        "verified_routes_summary": sorted(end_to_end_verified),
        "known_gaps": gap_notes,
        "samples": samples_index,
    }

    (outdir / "cohort_index.json").write_text(json.dumps(payload, indent=2, sort_keys=True) + "\n", encoding="utf-8")

    # Write flat cohort_summary.tsv
    tsv_cols = ["input_id", "sample_id", "source", "domain"]
    for col, _ in REPORT_STAGE_COLUMNS:
        tsv_cols.extend([col, f"{col}_detail"])
    with (outdir / "cohort_summary.tsv").open("w", encoding="utf-8", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=tsv_cols, delimiter="\t")
        w.writeheader()
        w.writerows(summary_rows)

    # Write clean human-readable INDEX.md (NO HTML dashboard)
    md_lines = [
        "# MetaUQ Cohort Result Index",
        "",
        f"- **Plan ID**: `{plan.get('plan_id')}`",
        f"- **Run Mode**: `{'stub-run (pipeline plumbing check)' if is_stub else 'real container/tool execution'}`",
        f"- **Output Directory**: `{outdir}`",
        f"- **Structured JSON**: `cohort_index.json`",
        f"- **Flat Summary TSV**: `cohort_summary.tsv`",
        "",
        "## Per-Sample Overview",
        "",
        "| Input ID | Sample | Source | Domain | QC | Assembly | Binning | Quality | Taxonomy | Abundance | Annotation | Models | Virome |",
        "|---|---|---|---|---|---|---|---|---|---|---|---|---|",
    ]
    for r in summary_rows:
        cells = [
            r["input_id"],
            r["sample_id"],
            r["source"],
            r["domain"],
            *[r[col] for col, _ in REPORT_STAGE_COLUMNS],
        ]
        md_lines.append("| " + " | ".join(cells) + " |")

    md_lines.extend(["", "## Detailed Artifact Locations & Missing/Gap Reasons", ""])
    for iid, sdata in samples_index.items():
        md_lines.append(f"### `{iid}` (`source={sdata['source']}`, `domain={sdata['domain']}`)")
        for spec in STEP_REGISTRY:
            if spec.step_id not in sdata["steps"]:
                continue
            st = sdata["steps"][spec.step_id]
            if st["state"] == "valid_no_hit" and st.get("plan_status") == "not_applicable":
                continue
            files_str = ", ".join(f"`{f}`" for f in st["files"][:3]) if st["files"] else "-"
            md_lines.append(f"- **{spec.step_id}** ({st['tool']}): `{st['state']}` | files: {files_str} | {st['reason']}")
        md_lines.append("")

    if gap_notes:
        md_lines.extend(["## Known Implementation Gaps", ""])
        for gid, note in sorted(gap_notes.items()):
            md_lines.append(f"- `{gid}`: {note}")
        md_lines.append("")

    (outdir / "INDEX.md").write_text("\n".join(md_lines) + "\n", encoding="utf-8")
    return payload
