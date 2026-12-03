"""Audit failed attempts from a Nextflow trace and optional Slurm accounting."""

from __future__ import annotations

import csv
from pathlib import Path

from .metauq_assembly_evidence import tsv_rows


_SLURM_ACTIONS = {
    "OUT_OF_MEMORY": ("memory_limit", "retry_with_more_memory"),
    "TIMEOUT": ("time_limit", "retry_with_more_time"),
    "NODE_FAIL": ("node_failure", "retry_same_method"),
    "PREEMPTED": ("preempted", "retry_same_method"),
    "BOOT_FAIL": ("node_failure", "retry_same_method"),
    "CANCELLED": ("cancelled", "manual_review"),
}


def inspect_recovery(trace: Path, accounting: Path | None = None) -> dict:
    slurm = {}
    if accounting is not None:
        with accounting.open() as stream:
            records = csv.DictReader(stream, delimiter="|")
            if not {"JobIDRaw", "State"}.issubset(records.fieldnames or ()):
                raise ValueError(f"{accounting}: expected sacct -P --format=JobIDRaw,State,... with a header")
            for row in records:
                job = row["JobIDRaw"].strip()
                # Step states may describe a different failure from the parent allocation.
                if "." in job:
                    continue
                if job in slurm:
                    raise ValueError(f"{accounting}: duplicate Slurm job ID {job}")
                slurm[job] = row

    groups = {}
    counts = {"completed": 0, "cached": 0, "failed": 0, "aborted": 0}
    for row in tsv_rows(trace, {"name", "status", "exit", "native_id"}):
        state = row["status"].lower()
        if state in counts:
            counts[state] += 1
        groups.setdefault(row["name"], []).append(row)

    incidents = []
    for name, attempts in sorted(groups.items()):
        completed = any(row["status"] == "COMPLETED" for row in attempts)
        for row in attempts:
            if row["status"] not in {"FAILED", "ABORTED"}:
                continue
            job = slurm.get(row["native_id"], {})
            status_text = (job.get("State") or "").strip().split()
            state = status_text[0].rstrip("+") if status_text else None
            cause, action = _SLURM_ACTIONS.get(state, ("unresolved_failure", "manual_review"))
            if state is None and row["exit"] == "137":
                cause = "signal_137_unresolved"
            incidents.append({
                "task": name, "nextflow_status": row["status"], "exit": row["exit"],
                "attempt": row.get("attempt") or None, "native_id": row["native_id"],
                "slurm_state": state, "observed_cause": cause,
                "max_rss": job.get("MaxRSS") or None, "requested_memory": job.get("ReqMem") or None,
                "action": "none_completed_in_trace" if completed else action,
            })
    return {"task_counts": counts, "incidents": incidents}
