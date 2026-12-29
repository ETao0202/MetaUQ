"""Six-State Output Evaluator & Unified Result Indexer (`INDEX.md`, `cohort_index.json`, `cohort_summary.tsv`)."""
from __future__ import annotations

import csv
import json
from collections import Counter
from glob import escape
from pathlib import Path
from typing import Any

from src.metauq_registry import STEP_REGISTRY, StepSpec
from src.metauq_tool_status import optional_tool_results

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


# Literal shared tags declared by the workflows. Other tags are input-specific,
# including a few per-input alternatives in otherwise cohort-scoped steps.
_SHARED_TAGS = {
    "V1_MULTIQC": "cohort_multiqc",
    "V1_SKANI_TRIANGLE": "cohort_skani_ani",
    "V1_DEREP_NRMAG_SKANI": "cohort_nrmag_derep",
    "AUTO_COMBINE_CATALOGS": "competitive_mapping",
    "AUTO_GUNC": "catalog",
    "AUTO_GTDB_TK": "catalog",
    "V1_SINGLEM_APPRAISE": "cohort_appraise",
    "V1_BAKTA_ANNOTATE": "cohort_bakta",
    "METAUQ_SUMMARIZE_PATHWAYS": "cohort_pathways",
    "METAUQ_CALIBRATE_PATHWAYS": "cohort_pathways",
    "V1_PANAROO_PANGENOME": "cohort_pangenome",
    "V1_MICOM_COMMUNITY_FBA": "cohort_micom",
    "METAUQ_EXPORT": "cohort_export",
}


def _read_trace(trace_path: Path) -> dict[str, dict[str, str]]:
    """Keep the latest attempt for each (process, tag), never a cross-tag fallback."""
    records: dict[str, dict[str, str]] = {}
    if not trace_path.is_file() or trace_path.stat().st_size == 0:
        return records
    with trace_path.open("r", encoding="utf-8", newline="") as fh:
        for row in csv.DictReader(fh, delimiter="\t"):
            name = (row.get("name") or row.get("process") or "").strip()
            process, sep, suffix = name.partition(" (")
            proc = process.rsplit(":", 1)[-1]
            if not proc:
                continue
            tag = (row.get("tag") or "").strip()
            if tag in ("", "-"):
                tag = suffix[:-1] if sep and suffix.endswith(")") else ""
            key = f"{proc}::{tag}"
            attempt = (row.get("attempt") or "").strip()
            previous = records.get(key, {}).get("attempt", "")
            if attempt.isdecimal() and previous.isdecimal() and int(attempt) < int(previous):
                continue
            records[key] = {
                "process": proc, "tag": tag, "attempt": attempt,
                "status": (row.get("status") or "").strip(),
                "exit": (row.get("exit") or "").strip(),
                "submit": (row.get("submit") or "").strip(),
            }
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


def _owned_by(value: str, input_id: str, input_ids: tuple[str, ...], separators: tuple[str, ...]) -> bool:
    """Match a literal input or its child, preferring the most specific planned ID."""
    if value == input_id:
        return True
    if not value.startswith(input_id) or not value[len(input_id):].startswith(separators):
        return False
    # S__lib__item belongs to S__lib, even if S is also a planned input.
    return not any(
        len(other) > len(input_id) and value.startswith(other)
        and (other == value or value[len(other):].startswith(separators))
        for other in input_ids
    )


def _glob_matches(
    outdir: Path, patterns: tuple[str, ...], input_id: str,
    input_ids: tuple[str, ...] = (), *, cohort: bool = False,
) -> list[Path]:
    found: list[Path] = []
    for pat in patterns:
        # Shared QC reports and unconstrained directory globs cannot establish
        # that a particular input produced a result.
        if not cohort and "{input_id}" not in pat:
            if "*" not in pat:
                continue
            pat = pat.replace("*", "{input_id}*", 1)
        rel = pat.replace("{input_id}", escape(input_id))
        for p in sorted(outdir.glob(rel)):
            if "{input_id}*" in pat:
                part = pat.split("{input_id}", 1)[0].count("/")
                name = p.relative_to(outdir).parts[part]
                if not _owned_by(name, input_id, input_ids, ("_", ".", ":")):
                    continue
            if p not in found:
                found.append(p)
    return found


def _validate_humann_tables(paths: list[Path], input_id: str) -> tuple[str, str]:
    """HUMAnN's leading # identifies a header, including for one-row reports."""
    reports = {p.name: p for p in paths}
    for suffix in ("pathabundance", "genefamilies"):
        name = f"{input_id}_{suffix}.tsv"
        path = reports.get(name)
        if path is None or not path.is_file():
            return "missing_file", f"Missing HUMAnN report: {name}"
        try:
            with path.open(encoding="utf-8-sig") as stream:
                header = stream.readline().rstrip("\r\n").split("\t")
                if (len(header) < 2 or not header[0].startswith("#")
                        or not header[0][1:].strip() or not all(h.strip() for h in header[1:])):
                    return "empty_artifact", f"Invalid HUMAnN header: {name}"
                has_data = False
                for line_no, line in enumerate(stream, 2):
                    if not line.strip() or line.startswith("#"):
                        continue
                    fields = line.rstrip("\r\n").split("\t")
                    if len(fields) != len(header) or not all(f.strip() for f in fields):
                        return "empty_artifact", f"Invalid HUMAnN row {line_no}: {name}"
                    has_data = True
                if not has_data:
                    return "empty_artifact", f"No HUMAnN data rows: {name}"
        except (OSError, UnicodeError) as exc:
            return "empty_artifact", f"Unreadable HUMAnN report {name}: {exc}"
    return "valid_product", "Verified both HUMAnN tables"


def _validate_artifact(paths: list[Path], rule: str, input_id: str = "") -> tuple[str, str]:
    """Return `(classification, detail)` inspecting real disk contents (never accept empty/stub fakes blindly)."""
    if rule == "paired_intermediate":
        if len(paths) != 2 or not all(p.is_file() and p.stat().st_size for p in paths):
            return "empty_artifact", "Expected both nonempty paired FASTQ files"
        return "valid_product", "Both paired FASTQ files are present"
    if rule == "humann_tables":
        return _validate_humann_tables(paths, input_id)
    existing = [p for p in paths if p.exists()]
    if not existing:
        return "missing_file", "Expected output file not created"

    nonempty = [p for p in existing if (p.is_dir() and any(p.iterdir())) or (p.is_file() and p.stat().st_size > 0)]
    # A status receipt records the outcome. It is never itself the product.
    if rule == "directory_or_measured_zero":
        receipts = [p for p in existing if p.name.endswith("_status.tsv")]
        for receipt in receipts:
            with receipt.open(encoding="utf-8", newline="") as stream:
                rows = list(csv.DictReader(stream, delimiter="\t"))
            if len(rows) != 1 or (input_id and rows[0].get("sample_id") != input_id):
                return "empty_artifact", "Missing or mismatched status record"
            status = rows[0].get("status")
            if status in ("valid_no_hit", "measured_zero"):
                return status, f"Recorded {status} in {receipt.name}"
            if status != "valid_product":
                return "empty_artifact", f"Invalid or failed status in {receipt.name}"
        nonempty = [p for p in nonempty if p not in receipts]
        if receipts and not nonempty:
            return "empty_artifact", "Receipt reports a product but no product was found"

    if not nonempty:
        if rule == "directory_or_measured_zero" and all(p.is_dir() for p in existing):
            return "measured_zero", "Verified empty product directory"
        return "empty_artifact", "Output is empty without a recorded measurement"

    first = nonempty[0]
    if first.is_dir():
        return "valid_product", f"Verified directory ({len(list(first.iterdir()))} entries)"

    if rule == "eggnog_annotations":
        # Header and footer comments alone are not annotation evidence.
        for path in existing:
            if not path.is_file():
                return "empty_artifact", "Expected an eggNOG annotation file"
            with path.open(encoding="utf-8", errors="replace") as stream:
                if not any(line.strip() and not line.startswith("#") and "\t" in line for line in stream):
                    return "empty_artifact", "No eggNOG annotation rows"
        return "valid_product", "Verified eggNOG annotation rows"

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
    input_ids: tuple[str, ...] = (),
) -> tuple[bool, bool]:
    """Return success and failure evidence attributable to this input only."""
    succeeded = failed = False
    for key, rec in trace.items():
        proc, _, tag = key.partition("::")
        if proc not in spec.process_names:
            continue
        tag = rec.get("tag", tag)
        shared = (
            _SHARED_TAGS.get(proc) == tag if tag
            else spec.scope == "cohort" or proc in _SHARED_TAGS
        )
        if not shared and not _owned_by(tag, input_id, input_ids, ("__", ":")):
            continue
        st, ex = rec["status"], rec["exit"]
        if st in ("FAILED", "ABORTED") or (st in ("CACHED", "COMPLETED") and ex not in ("", "-", "0")):
            failed = True
        elif (st == "COMPLETED" and ex == "0") or (st == "CACHED" and ex in ("0", "-", "")):
            # A cohort report alone does not prove per-input work was completed.
            if shared and spec.scope != "cohort":
                continue
            # Only the final sort or long-read mapping can certify a consumed BAM.
            if proc not in ("V1_CONTIG_MAP_STROBEALIGN", "V1_CONTIG_MAP_STROBEALIGN_SE"):
                succeeded = True
    return succeeded, failed


def current_optional_tools(outdir: Path) -> dict[str, dict[str, Any]]:
    """Recheck live receipts for status without rewriting an archived index."""
    plan_file = outdir / "plan.json"
    if not plan_file.is_file():
        plan_file = outdir / "cohort_index.json"
    if not plan_file.is_file():
        return {}
    plan = json.loads(plan_file.read_text(encoding="utf-8"))
    samples = plan.get("samples", [])
    if isinstance(samples, dict):
        samples = samples.values()
    trace = _read_trace(outdir / "pipeline_info" / "execution_trace.tsv")
    return {
        sample["input_id"]: optional_tool_results(outdir, sample, plan.get("execution", {}), trace)
        for sample in samples
    }


def evaluate_cohort_index(outdir: Path, plan: dict[str, Any] | None = None) -> dict[str, Any]:
    """Evaluate all planned steps against outputs on disk and write `cohort_index.json`, `cohort_summary.tsv`, and `INDEX.md`."""
    outdir = outdir.resolve()
    plan_file = outdir / "plan.json"
    if plan is None:
        if not plan_file.is_file():
            raise FileNotFoundError(f"Expected automatic plan at {plan_file}")
        plan = json.loads(plan_file.read_text(encoding="utf-8"))

    plan_only = bool(plan.get("execution", {}).get("plan_only"))
    trace = {} if plan_only else _read_trace(outdir / "pipeline_info" / "execution_trace.tsv")
    status_rows = [] if plan_only else _read_auto_status(outdir / "auto" / "status.tsv")
    is_stub = bool(plan.get("execution", {}).get("stub_run"))

    samples_index: dict[str, Any] = {}
    end_to_end_verified: set[str] = set()
    gap_notes: dict[str, str] = {}

    samples = plan.get("samples", [])
    input_ids = tuple(sample["input_id"] for sample in samples)
    sample_counts = Counter(sample.get("sample_id") or sample["input_id"] for sample in samples)
    for sample in samples:
        iid = sample["input_id"]
        sid = sample.get("sample_id") or iid
        sample_plan = plan.get("per_sample_plan", {}).get(iid, {})
        sample_steps: dict[str, Any] = {}

        # Status events matching this input_id
        sample_events = [
            r for r in status_rows
            if r["input_id"] == iid or (
                not r["input_id"] and r["sample_id"] == sid and sample_counts[sid] == 1
            )
        ]

        events = {r["stage"]: r["status"] for r in sample_events}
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
                v_state, v_detail = _validate_artifact(reused_paths, spec.validity_rule, iid)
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
            # Fetch tags and FASTQ names use the accession, not the CSV sample alias.
            evidence_id = (sample.get("accession") or iid) if spec.step_id == "sra_fetch" else iid
            trace_ok, trace_fail = _trace_status_for_step(spec, evidence_id, trace, input_ids)
            disk_matches = [] if plan_only else _glob_matches(
                outdir, spec.output_globs, evidence_id, input_ids, cohort=spec.scope == "cohort",
            )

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

            # A zero-MAG run still publishes a header. An unrelated sample's
            # receipt, an error exit or an unaccompanied header is insufficient.
            zero_reason = None
            if spec.step_id == "abundance_nrmag" and events.get("abundance") == "no_passing_mags":
                if not disk_matches:
                    zero_reason = "No passing MAGs recorded for this input"
                elif len(disk_matches) == 1 and disk_matches[0].is_file():
                    with disk_matches[0].open(encoding="utf-8", errors="replace") as fh:
                        header = fh.readline().rstrip().split("\t")
                        if header[0] == "Genome" and len(header) > 1 and not any(line.strip() for line in fh):
                            zero_reason = "No passing MAGs, confirmed by the header-only abundance table"
            if spec.step_id == "binning_prok" and not disk_matches and events.get("binning") == "no_bins":
                zero_reason = "No bins recorded for this input"
            if (spec.step_id == "binning_euk" and not disk_matches and trace_ok
                    and events.get("euk_binning") == "no_bins"):
                zero_reason = "No eukaryotic bins recorded for this input"
            if zero_reason:
                sample_steps[spec.step_id] = {
                    "state": "measured_zero",
                    "plan_status": p_status,
                    "tool": spec.tool_name,
                    "tool_version": spec.tool_version,
                    "files": [str(p) for p in disk_matches],
                    "reason": zero_reason,
                }
                continue

            if disk_matches:
                v_state, v_detail = _validate_artifact(disk_matches, spec.validity_rule, iid)
                if v_state in ("valid_product", "measured_zero", "valid_no_hit"):
                    final_state = v_state
                    if v_state == "valid_product" and not is_stub:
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

            if trace_ok and spec.validity_rule in ("trace_completed", "paired_intermediate"):
                state = "valid_product"
                reason = "Execution confirmed by trace only (intermediate output not published)"
            else:
                # Neither unrelated trace rows nor a successful upstream step
                # establish a measured zero or no-hit for a missing output.
                state = "missing_input"
                reason = (
                    "Process completed without a verifiable output or recorded zero"
                    if trace_ok else "No matching execution record or output for this input"
                )
            sample_steps[spec.step_id] = {
                "state": state,
                "plan_status": p_status,
                "tool": spec.tool_name,
                "tool_version": spec.tool_version,
                "files": [],
                "reason": reason,
            }

        samples_index[iid] = {
            "sample_id": sid,
            "input_id": iid,
            "source": sample["source"],
            "domain": sample["domain"],
            "library_id": sample.get("library_id", ""),
            "parent_library_ids": sample.get("parent_library_ids", []),
            "steps": sample_steps,
            "stage_steps": {},
            "optional_tools": optional_tool_results(outdir, sample, plan.get("execution", {}), trace),
        }

    # Summarize stage columns per sample for cohort_summary.tsv & INDEX.md
    summary_rows: list[dict[str, str]] = []
    priority = {
        "failed": 6, "valid_product": 5, "measured_zero": 4,
        "missing_database": 3, "missing_input": 2, "valid_no_hit": 1,
    }

    for iid, sdata in samples_index.items():
        row: dict[str, str] = {
            "input_id": iid,
            "sample_id": sdata["sample_id"],
            "source": sdata["source"],
            "domain": sdata["domain"],
        }
        for col, step_ids in REPORT_STAGE_COLUMNS:
            # A stage may have a valid product alongside unavailable optional
            # steps. Preserve the original nine columns and expose both outcomes.
            coverage: dict[str, list[str]] = {}
            sdata["stage_steps"][col] = coverage
            active_entries = []
            for step_id in step_ids:
                entry = sdata["steps"][step_id]
                status = entry["plan_status"]
                category = status if status in ("not_applicable", "skipped_by_user", "planned_gap") else entry["state"]
                coverage.setdefault(category, []).append(step_id)
                if status not in ("not_applicable", "skipped_by_user"):
                    active_entries.append(entry)
            if not active_entries:
                row[col] = "valid_no_hit"
                row[f"{col}_detail"] = "skipped by user" if "skipped_by_user" in coverage else "not applicable for this input/domain"
                continue
            best = max(active_entries, key=lambda e: priority[e["state"]])
            row[col] = best["state"]
            if "failed" in coverage:
                detail = "FAILED: " + ", ".join(sdata["steps"][k]["tool"] for k in coverage["failed"])
            elif "valid_product" in coverage:
                detail = ", ".join(sdata["steps"][k]["tool"] for k in coverage["valid_product"])
            else:
                detail = f"{best['tool']}: {best['reason']}"
            for category in ("missing_database", "missing_input", "planned_gap", "skipped_by_user"):
                if category in coverage:
                    detail += f" | {category}: {', '.join(coverage[category])}"
            row[f"{col}_detail"] = detail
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

    # Keep optional tools and imported results out of the registry denominator.
    with (outdir / "optional_tools.tsv").open("w", encoding="utf-8", newline="") as fh:
        writer = csv.writer(fh, delimiter="\t", lineterminator="\n")
        writer.writerow(("input_id", "sample_id", "tool", "state", "reason"))
        for iid, sample in samples_index.items():
            for name, result in sample["optional_tools"].items():
                writer.writerow((iid, sample["sample_id"], name, result["state"], result["reason"]))

    # Write clean human-readable INDEX.md (NO HTML dashboard)
    mode = "workflow trace available" if trace else "files only (no workflow trace)"
    if is_stub:
        mode = "stub-run (pipeline plumbing check)"
    if plan_only:
        mode = "plan only (no workflow execution)"
    md_lines = [
        "# MetaUQ Cohort Result Index",
        "",
        f"- **Plan ID**: `{plan.get('plan_id')}`",
        f"- **Run Mode**: `{mode}`",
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

    md_lines.extend([
        "", "## Optional tool outcomes", "",
        "See `optional_tools.tsv` for each input. External imports do not verify a workflow run.", "",
        "| Input ID | Tool | State | Evidence |", "|---|---|---|---|",
    ])
    for iid, sample in samples_index.items():
        for name, result in sample["optional_tools"].items():
            md_lines.append(f"| {iid} | {name} | {result['state']} | {result['reason']} |")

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
