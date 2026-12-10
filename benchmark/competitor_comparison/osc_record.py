"""Write one evidence record for a Nextflow acceptance case (trace.raw required)."""
import csv
import json
import re
import sys
from pathlib import Path

GUARDS = {"S1_group_mismatch": "sample_group_mismatch", "S2_mixed_denom": "mixed_abundance_denominator",
          "S3_split_leakage": "subject_split_leakage"}
DOWNSTREAM = {"V1_SYLPH_PROFILE", "V1_MEGAHIT_ASSEMBLE", "V1_CONTIG_MAP_STROBEALIGN",
              "V1_SEMIBIN2_BIN", "V1_GENOMAD_CLASSIFY"}


def read_trace(path):
    if not path.is_file():
        raise ValueError("missing trace")
    with path.open(newline="") as f:
        reader = csv.DictReader(f, delimiter="\t")
        fields = {"task_id", "process", "name", "status", "exit", "native_id", "workdir"}
        if not fields.issubset(reader.fieldnames or ()):
            raise ValueError("missing trace columns")
        rows = list(reader)
    terminal = {"COMPLETED", "CACHED", "FAILED", "ABORTED"}
    if not rows or any(r["status"] not in terminal or not r["process"] for r in rows):
        raise ValueError("trace is empty or contains unfinished tasks")
    for row in rows:
        row["process"] = row["process"].rsplit(":", 1)[-1]
    return rows


def record(trace, rc, arm, case, cache, samples, outdir):
    result = {"trace_valid": False, "cache_mode": cache, "tasks_completed": None, "tasks_cached": None,
              "tasks_failed": None, "downstream_launched": None, "native_ids": [], "peak_task_rss_bytes": None,
              "evidence_status": "invalid", "detail": None}
    try:
        rows = read_trace(trace)
        launched = [r for r in rows if r["status"] != "CACHED"]
        cached = len(rows) - len(launched)
        result.update(trace_valid=True, tasks_cached=cached,
                      tasks_completed=sum(r["status"] == "COMPLETED" for r in rows),
                      tasks_failed=sum(r["status"] in {"FAILED", "ABORTED"} for r in rows),
                      downstream_launched=sum(r["process"] in DOWNSTREAM for r in launched),
                      native_ids=sorted({r["native_id"] for r in launched if r["native_id"] not in {"", "-"}}))
        rss = [r.get("peak_rss", "") for r in launched]
        if rss and all(re.fullmatch(r"\d+", val or "") for val in rss):
            result["peak_task_rss_bytes"] = max(map(int, rss))
        if cache == "cold" and cached:
            raise ValueError("cold run reused cached tasks")
        if case in GUARDS and arm in {"Arm_B", "Arm_C"}:
            failures = [r for r in rows if r["status"] == "FAILED"]
            if rc == 0 or not failures or result["downstream_launched"] != 0:
                raise ValueError("guard was not the verified cause of early failure")
            if any(r["process"] != "METAUQ_PREFLIGHT_GUARD" for r in failures):
                raise ValueError("failure outside preflight guard")
            report = json.loads((Path(failures[0]["workdir"]) / "preflight_guard_report.json").read_text())
            if not any(v.get("check") == GUARDS[case] and v.get("sample_ids") and v.get("input_sources")
                       for v in report["violations"]):
                raise ValueError("missing localized expected guard violation")
        elif case.startswith("F1_") and arm in {"Arm_A", "Arm_B"}:
            injected = any(r["process"] == "V1_SEMIBIN2_BIN" and r["exit"] == "137"
                           and r["status"] == "FAILED" for r in rows)
            if rc == 0 or not injected:
                raise ValueError("missing expected binning exit 137")
        elif rc:
            raise ValueError(f"unexpected workflow exit {rc}")
        elif case == "H1_healthy" or case in GUARDS or case.startswith("F1_"):
            data = json.loads((outdir / "05_cohort_audit/cohort_evidence_ledger.json").read_text())
            readiness = data["sample_readiness"]
            if (len(readiness) != len(samples) or
                {r["sample_id"] for r in readiness if r["terminal_state"] == "SUCCESS"} != samples):
                raise ValueError("missing successful per-sample outputs")
        if case.startswith("F1_") and arm == "Arm_C":
            failed = {r["name"] for r in rows if r["process"] == "V1_SEMIBIN2_BIN"
                      and r["exit"] == "137" and r["status"] == "FAILED"}
            succeeded = {r["name"] for r in rows if r["process"] == "V1_SEMIBIN2_BIN" and r["status"] == "COMPLETED"}
            assembly = [r["status"] for r in rows if r["process"] == "V1_MEGAHIT_ASSEMBLE"]
            if not failed or not failed <= succeeded or set(assembly) != {"CACHED"}:
                raise ValueError("missing verified binning retry or unexpected assembly recomputation")
        if case == "F2_db_version_swap":
            changed = {"V1_SYLPH_PROFILE", "METAUQ_FORECAST_RECOVERY", "METAUQ_PRUNE_DECOYS",
                       "V1_PRUNED_COMPETITIVE_MAP", "METAUQ_AUDIT"}
            reused = {"V1_MEGAHIT_ASSEMBLE", "V1_CONTIG_MAP_STROBEALIGN", "V1_SEMIBIN2_BIN"}
            for process in changed | reused:
                expected = "CACHED" if process in reused else "COMPLETED"
                if {r["status"] for r in rows if r["process"] == process} != {expected}:
                    raise ValueError(f"DB version trial lacks expected {expected} evidence for {process}")
        result["evidence_status"] = "observed"
    except (ValueError, OSError, KeyError, TypeError) as ex:
        result["detail"] = str(ex)
    return result


def main():
    dest, run_id, kind, dataset, arm, case, rc, wall, raw_trace, extra, cache, sample_path = sys.argv[1:]
    trace = Path(raw_trace)
    samples = set()
    if sample_path != "-":
        with Path(sample_path).open() as f:
            samples = {r["sample_id"] for r in csv.DictReader(f)}
        if not samples:
            raise ValueError("empty sample sheet")
    result = record(trace, int(rc), arm, case, cache, samples, trace.parent.parent)
    if case == "empty_plugin_reject":
        # Input validation can deliberately finish before Nextflow creates any tasks.
        log = Path(dest).parent / "empty_plugin.log"
        if int(rc) != 0 and log.is_file() and "[INPUT ERROR] plugin_only mode found 0 MetaUQ input files" in log.read_text():
            result.update(evidence_status="observed", detail="verified input-layer rejection")
    result.update(run_id=run_id, kind=kind, dataset=dataset, arm=arm, case_id=case, exit_code=int(rc),
                  wall_seconds=float(wall), trace_path=raw_trace, extra=json.loads(extra))
    with Path(dest).open("a") as f:
        f.write(json.dumps(result, allow_nan=False) + "\n")
    print(run_id, result["evidence_status"], result["detail"] or "")


if __name__ == "__main__":
    main()
