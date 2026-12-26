"""Zero-boilerplate Automation Utilities for MetaUQ (inspired by nf-core/mag & Aviary,
streamlined for HPC):
  1. `metauq doctor`           — 1-second preflight check of tools, DBs, disk/quota, and Stage 3 manifest guardrails.
  2. `metauq make-samplesheet` — auto-pairs FASTQ files in a directory into a validated `samplesheet.csv`.
"""
from __future__ import annotations

import csv
import os
import re
import shutil
import sys
from pathlib import Path

from src.metauq_guards import validate_cohort_metadata


R1_PATTERNS = [
    re.compile(r"^(.+?)(?:_R1(?:_001)?|_1)\.(?:fastq|fq)(?:\.gz)?$"),
]


def pair_fastq_directory(fastq_dir: Path) -> list[tuple[str, Path, Path]]:
    """Auto-detect paired-end FASTQ files in `fastq_dir` and return sorted (sample_id, r1, r2)."""
    files = sorted(
        p for p in fastq_dir.rglob("*")
        if p.is_file() and (p.name.endswith(".fastq.gz") or p.name.endswith(".fq.gz") or p.name.endswith(".fastq") or p.name.endswith(".fq"))
    )
    by_name = {p.name: p for p in files}
    pairs: list[tuple[str, Path, Path]] = []
    seen_ids: set[str] = set()

    for p in files:
        name = p.name
        m = R1_PATTERNS[0].match(name)
        if not m:
            continue
        sid = m.group(1)
        if sid in seen_ids:
            continue
        r2_candidates = [
            name.replace("_R1_001.", "_R2_001."),
            name.replace("_R1.", "_R2."),
            name.replace("_1.", "_2."),
        ]
        r2_path = None
        for cand in r2_candidates:
            if cand != name and cand in by_name and by_name[cand].parent == p.parent:
                r2_path = by_name[cand]
                break
        if r2_path is not None:
            pairs.append((sid, p.resolve(), r2_path.resolve()))
            seen_ids.add(sid)

    return sorted(pairs, key=lambda x: x[0])


def write_samplesheet(fastq_dir: Path, out_csv: Path) -> int:
    pairs = pair_fastq_directory(fastq_dir)
    out_csv.parent.mkdir(parents=True, exist_ok=True)
    with out_csv.open("w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["sample_id", "fastq_1", "fastq_2"])
        for sid, r1, r2 in pairs:
            w.writerow([sid, str(r1), str(r2)])
    return len(pairs)


def run_preflight_doctor(
    manifest_path: Path | None = None,
    db_paths: list[Path] | None = None,
    check_tools: list[str] | None = None,
) -> tuple[bool, list[str]]:
    """Run fast 1-second preflight diagnostics before launching heavy HPC runs."""
    report: list[str] = []
    ok = True

    py_ver = f"{sys.version_info.major}.{sys.version_info.minor}.{sys.version_info.micro}"
    report.append(f"[OK] Python {py_ver} | CPUs={os.cpu_count() or '?'}")

    # Disk space check on current working directory
    try:
        usage = shutil.disk_usage(Path.cwd())
        free_gb = usage.free / (1024 ** 3)
        tag = "[OK]" if free_gb >= 50 else "[WARN]"
        report.append(f"{tag} Disk free in {Path.cwd()}: {free_gb:.1f} GiB")
    except OSError:
        pass

    # Container runtime, scheduler, and GPU summary
    runtimes = [rt for rt in ("apptainer", "singularity", "docker") if shutil.which(rt)]
    if runtimes:
        report.append(f"[OK] Container runtime(s): {', '.join(runtimes)}")
    else:
        report.append("[WARN] No container runtime found on PATH (need apptainer, singularity, or docker)")

    if os.environ.get("SLURM_JOB_ID"):
        report.append(f"[OK] Inside active Slurm job ({os.environ['SLURM_JOB_ID']}) -> auto executor: local")
    elif shutil.which("sbatch"):
        report.append("[OK] Slurm available (sbatch) -> auto executor: slurm")
    else:
        report.append("[OK] No Slurm detected -> auto executor: local")

    if shutil.which("nvidia-smi"):
        report.append("[OK] GPU tool detected (nvidia-smi) -> --use-gpu available")

    for tool in (check_tools or []):
        loc = shutil.which(tool)
        if loc:
            report.append(f"[OK] tool '{tool}' -> {loc}")
        else:
            note = " (required)" if tool == "nextflow" else " (optional; containers supply it)"
            report.append(f"[WARN] tool '{tool}' not on PATH{note}")

    # Auto-detect database root & summarize readiness
    from src.metauq_orchestrator import discover_default_db_root, scan_databases

    db_root = discover_default_db_root()
    if db_root:
        dbs = scan_databases(db_root)
        ready = sorted(k for k, v in dbs.items() if v.get("available") and v.get("reason") != "bundled_default")
        missing = sorted(k for k, v in dbs.items() if not v.get("available"))
        report.append(f"[OK] DB root: {db_root} ({len(ready)} ready, {len(missing)} missing)")
        if ready:
            report.append(f"     Ready:   {', '.join(ready)}")
        if dbs["micom_medium"]["reason"] == "bundled_default":
            report.append("     Bundled: micom_medium")
        if missing:
            report.append(f"     Missing or incompatible: {', '.join(missing)}")
            for key in missing:
                reason = dbs[key]["reason"]
                if reason != f"missing_database ({key})":
                    report.append(f"     {key}: {reason}")
    else:
        report.append("[INFO] METAVERITY_DB_ROOT not set (set it or pass --db-root; DB-free routes still work)")

    for db in (db_paths or []):
        if db.exists():
            report.append(f"[OK] database path exists -> {db}")
        else:
            report.append(f"[FAIL] missing database path -> {db}")
            ok = False

    if manifest_path is not None:
        if not manifest_path.exists():
            report.append(f"[FAIL] manifest not found -> {manifest_path}")
            ok = False
        else:
            with manifest_path.open() as fh:
                rows = list(csv.DictReader(fh, delimiter="\t"))
            violations = validate_cohort_metadata(rows)
            if violations:
                ok = False
                for v in violations:
                    report.append(f"[FAIL] guardrail {v.check}: {v.message}")
            else:
                report.append(f"[OK] Stage 3 manifest guardrails PASSED ({len(rows)} rows)")

    return ok, report
