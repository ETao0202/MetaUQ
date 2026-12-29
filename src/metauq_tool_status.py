"""Read per-input optional tool receipts without treating them as registry steps."""
from __future__ import annotations

import csv
import hashlib
import json
from datetime import datetime
from pathlib import Path
import re
from typing import Any

from src.metauq_coptr import valid_estimate_token


_TOOLS = ("inStrain", "CoPTR")
_UNAVAILABLE = {
    "missing_input", "missing_tool", "unsupported_cli", "no_genes_profiled",
    "no_estimates", "stub", "failed",
}


def _result(state: str, reason: str, *files: Path) -> dict[str, Any]:
    return {"state": state, "reason": reason, "files": [str(p) for p in files]}


def _coptr_rows(path: Path) -> int:
    """Only tables with unambiguous columns and finite numeric estimates qualify."""
    with path.open(encoding="utf-8-sig", newline="") as stream:
        rows = csv.reader(stream, delimiter="\t", strict=True)
        header = next(rows, [])
        if header[:2] != ["genome", "log2_ptr"] or len(set(header)) != len(header):
            raise ValueError("Invalid CoPTR header")
        seen = set()
        for row in rows:
            if not row:
                continue
            if (len(row) != len(header) or not row[0].strip() or row[0] in seen
                    or not row[0].isprintable() or row[0] != row[0].strip()
                    or not valid_estimate_token(row[1])):
                raise ValueError("Invalid CoPTR estimate")
            seen.add(row[0])
        return len(seen)


def _import_result(receipt: Path, table: Path, iid: str, sid: str) -> dict[str, Any]:
    """An external import can never supply evidence for the workflow process."""
    try:
        data = json.loads(receipt.read_text(encoding="utf-8"))
        if (not isinstance(data, dict) or type(data.get("schema")) is not int
                or data["schema"] != 1 or data.get("input_id") != iid
                or data.get("sample_id", iid) != sid or data.get("source") != "coptr_csv"
                or data.get("source_column", iid) not in (iid, sid)
                or type(data.get("rows")) is not int or data["rows"] < 0
                or data.get("state") != ("imported" if data["rows"] else "no_estimates")
                or not all(isinstance(data.get(key), str) and re.fullmatch(r"[0-9a-f]{64}", data[key])
                           for key in ("table_sha256", "source_sha256"))):
            return _result("invalid_receipt", "Invalid or mismatched CoPTR import receipt")
    except (OSError, ValueError):
        return _result("invalid_receipt", "Unreadable CoPTR import receipt")
    try:
        digest = hashlib.sha256()
        with table.open("rb") as stream:
            for chunk in iter(lambda: stream.read(1048576), b""):
                digest.update(chunk)
        if digest.hexdigest() != data["table_sha256"] or _coptr_rows(table) != data["rows"]:
            return _result("invalid_product", "Imported table does not match its receipt")
    except (OSError, ValueError, csv.Error):
        return _result("invalid_product", "Missing or invalid imported table")
    return _result(data["state"], f"External import only ({data['rows']} estimates)", table)


def _profile_table(directory: Path) -> Path | None:
    """A directory, log or header alone is not an inStrain result."""
    for parent in (directory / "output", directory):
        for path in sorted(parent.glob("*_info.tsv")):
            if not path.is_file():
                continue
            with path.open(encoding="utf-8-sig", newline="") as stream:
                rows = csv.reader(stream, delimiter="\t", strict=True)
                header = next(rows, [])
                if len(header) > 1 and any(len(r) == len(header) and r[0].strip() for r in rows):
                    return path
    return None


def _product(tool: str, folder: Path, iid: str, since: float | None) -> dict[str, Any]:
    try:
        if tool == "CoPTR":
            path = folder / f"{iid}_coptr.tsv"
            if not path.is_file() or not _coptr_rows(path):
                return _result("invalid_product", "No verified CoPTR estimates")
        else:
            path = _profile_table(folder / f"{iid}_instrain")
            if path is None:
                return _result("invalid_product", "No populated inStrain table")
        if since is not None and path.stat().st_mtime + 1 < since:
            return _result("stale_output", "Table predates this attempt")
        return _result("completed", "Verified tool receipt and table", path)
    except (OSError, ValueError, csv.Error):
        return _result("invalid_product", "Unreadable or invalid result table")


def _strain_results(folder: Path, iid: str, sample: dict, execution: dict,
                    trace: dict[str, dict[str, str]]) -> dict[str, dict[str, Any]]:
    def both(state: str, reason: str) -> dict[str, dict[str, Any]]:
        return {tool: _result(state, reason) for tool in _TOOLS}

    analyses = execution.get("analyses")
    if isinstance(analyses, str):
        analyses = analyses.split(",")
    if analyses is not None and not {"all", "strains"} & {s.strip().lower() for s in analyses}:
        return both("skipped_by_user", "Not selected in this plan")
    if sample.get("source") not in ("short", "sra"):
        return both("not_applicable", "No strain process for this input type")
    if execution.get("plan_only"):
        return both("not_run", "Plan only")
    if execution.get("stub_run"):
        return both("stub", "Stub run")
    # _read_trace already resolves retries. Never borrow a sibling library's task.
    task = trace.get(f"V1_INSTRAIN_COPTR_STRAINS::{iid}")
    receipt = folder / f"{iid}_strain_status.tsv"
    if not task:
        if receipt.exists() or (folder / f"{iid}_coptr.tsv").exists() or (folder / f"{iid}_instrain").exists():
            return both("stale_output", "Files without a matching final task")
        return both("not_run", "No matching task")
    state, code = task["status"], task["exit"]
    if state in ("FAILED", "ABORTED") or code not in ("0", "", "-"):
        return both("failed", "Final task failed or aborted")
    if state != "CACHED" and (state != "COMPLETED" or code != "0"):
        return both("unverified", "No successful final task")
    since = None
    if state == "COMPLETED" and task.get("submit"):
        try:
            since = datetime.fromisoformat(task["submit"]).timestamp()
        except (ValueError, OverflowError, OSError):
            pass  # Some trace formats omit an interpretable submission timestamp.
    if not receipt.is_file():
        return both("missing_receipt", "No tool status receipt")
    try:
        if since is not None and receipt.stat().st_mtime + 1 < since:
            return both("stale_output", "Tool receipt predates this attempt")
        with receipt.open(encoding="utf-8-sig", newline="") as stream:
            rows = csv.DictReader(stream, delimiter="\t", strict=True)
            if rows.fieldnames != ["tool", "status"]:
                return both("invalid_receipt", "Unexpected tool receipt columns")
            states: dict[str, str] = {}
            for row in rows:
                tool = row["tool"]
                if tool not in _TOOLS or tool in states or None in row or not row["status"]:
                    return both("invalid_receipt", "Invalid or duplicate tool receipt rows")
                states[tool] = row["status"]
    except (OSError, UnicodeError, csv.Error):
        return both("invalid_receipt", "Unreadable tool receipt")

    result = {}
    for tool in _TOOLS:
        outcome = states.get(tool)
        if outcome == "completed":
            result[tool] = _product(tool, folder, iid, since)
        elif outcome in _UNAVAILABLE:
            result[tool] = _result(outcome, "Reported by the tool receipt")
        else:
            result[tool] = _result("invalid_receipt", "Unknown or missing tool status")
    return result


def optional_tool_results(outdir: Path, sample: dict, execution: dict,
                          trace: dict[str, dict[str, str]]) -> dict[str, dict[str, Any]]:
    iid = sample["input_id"]
    folder = outdir / "v1_strain_growth"
    result = _strain_results(folder, iid, sample, execution, trace)
    receipt = folder / f"{iid}_coptr_import.json"
    if receipt.is_file():
        result["CoPTR_import"] = _import_result(
            receipt, folder / f"{iid}_coptr_import.tsv", iid, sample.get("sample_id") or iid,
        )
    return result
