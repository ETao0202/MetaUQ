#!/usr/bin/env python3
"""Wrap a single-host competitor command or import Slurm per-allocation accounting."""
import argparse
import csv
import json
import math
import re
import resource
import subprocess
import sys
import time
from pathlib import Path


TERMINAL_STATES = {
    "BOOT_FAIL", "CANCELLED", "COMPLETED", "DEADLINE", "FAILED", "NODE_FAIL",
    "OUT_OF_MEMORY", "PREEMPTED", "REVOKED", "TIMEOUT",
}


def elapsed(raw):
    match = re.fullmatch(r"(?:(\d+)-)?(?:(\d+):)?(\d+):(\d+(?:\.\d+)?)", raw)
    if not match:
        raise ValueError(f"invalid TotalCPU duration {raw!r}")
    days, hours, minutes, seconds = match.groups()
    return int(days or 0)*86400 + int(hours or 0)*3600 + int(minutes)*60 + float(seconds)


def rss(raw):
    match = re.fullmatch(r"(\d+(?:\.\d+)?)([KMGTPE]?)", raw.strip(), re.I)
    if not match:
        raise ValueError(f"invalid MaxRSS {raw!r}")
    return round(float(match[1]) * (1024 ** (" KMGTPE".index(match[2].upper() or " "))))


def slurm_measurements(path, ids):
    cpu, memory, allocations = {}, {}, {}
    with path.open(newline="") as f:
        reader = csv.DictReader(f, delimiter="|", strict=True)
        fields = reader.fieldnames or []
        if len(set(fields)) != len(fields):
            raise ValueError("duplicate Slurm accounting column")
        if not {"JobIDRaw", "TotalCPU", "MaxRSS", "State"} <= set(fields):
            raise ValueError("missing Slurm accounting columns")
        for row in reader:
            if None in row or None in row.values():
                raise ValueError(f"wrong Slurm accounting column count at line {reader.line_num}")
            jid, _, step = row["JobIDRaw"].partition(".")
            if jid not in ids:
                continue
            if not step:
                if jid in cpu:
                    raise ValueError(f"duplicate allocation {jid}")
                state = (row["State"] or "").strip().removesuffix("+")
                # sacct can append a user ID to CANCELLED.
                if state.startswith("CANCELLED by "):
                    state = "CANCELLED"
                if state not in TERMINAL_STATES:
                    raise ValueError(f"nonterminal or unknown allocation state for {jid}: {state!r}")
                # Older exports omit the optional ExitCode column.
                code = row.get("ExitCode")
                if "ExitCode" in row and not re.fullmatch(r"[0-9]+:[0-9]+", code or ""):
                    raise ValueError(f"invalid Slurm ExitCode for {jid}: {code!r}")
                allocations[jid] = {"state": state, "exit_code": code}
                cpu[jid] = elapsed(row["TotalCPU"]) if row["TotalCPU"] else None
            if row["MaxRSS"] and step != "extern":
                memory[jid] = max(memory.get(jid, 0), rss(row["MaxRSS"]))
    if set(cpu) != ids:
        raise ValueError(f"missing Slurm allocations {sorted(ids - set(cpu))}")
    return {"slurm_allocations": allocations,
            "cpu_seconds": sum(cpu.values()) if None not in cpu.values() else None,
            "peak_task_rss_bytes": max(memory.values()) if memory.keys() == ids else None}


def main():
    p = argparse.ArgumentParser(description=__doc__)
    sp = p.add_subparsers(dest="mode", required=True)
    local = sp.add_parser("local")
    local.add_argument("--output", required=True, type=Path)
    local.add_argument("command", nargs=argparse.REMAINDER)
    slurm = sp.add_parser("slurm")
    slurm.add_argument("--output", required=True, type=Path)
    slurm.add_argument("--sacct", required=True, type=Path)
    slurm.add_argument("--jobs", required=True, help="comma-separated launched allocation IDs, excluding driver")
    slurm.add_argument("--wall-seconds", required=True, type=float)
    slurm.add_argument("--exit-code", required=True, type=int)
    args = p.parse_args()
    try:
        if args.mode == "local":
            cmd = args.command[1:] if args.command[:1] == ["--"] else args.command
            if not cmd:
                raise ValueError("missing command")
            start = time.monotonic()
            try:
                rc = subprocess.run(cmd).returncode
            except OSError as ex:
                print(ex, file=sys.stderr)
                rc = 127
            duration = time.monotonic() - start
            usage = resource.getrusage(resource.RUSAGE_CHILDREN)
            data = {"resource_source": "single-host-child-rusage", "exit_code": rc, "wall_seconds": duration,
                    "cpu_seconds": usage.ru_stime + usage.ru_utime,
                    "peak_task_rss_bytes": usage.ru_maxrss * (1 if sys.platform == "darwin" else 1024),
                    "command": cmd}
        else:
            if not math.isfinite(args.wall_seconds) or args.wall_seconds < 0:
                raise ValueError("invalid wall-time")
            ids = set(args.jobs.split(","))
            if not all(re.fullmatch(r"\d+(?:_\d+)?", i) for i in ids):
                raise ValueError("invalid Slurm allocation list")
            data = slurm_measurements(args.sacct, ids)
            if args.exit_code == 0:
                for jid, allocation in data["slurm_allocations"].items():
                    state, code = allocation["state"], allocation["exit_code"]
                    if state != "COMPLETED" or code not in (None, "0:0"):
                        status = f"{state} {code}" if code else state
                        raise ValueError(f"exit code 0 disagrees with allocation {jid}: {status}")
            data.update(resource_source="slurm-TotalCPU-MaxRSS", wall_seconds=args.wall_seconds,
                        exit_code=args.exit_code, jobs=sorted(ids), sacct_file=str(args.sacct))
        args.output.parent.mkdir(parents=True, exist_ok=True)
        with args.output.open("x") as f:
            json.dump(data, f, indent=2, allow_nan=False)
            f.write("\n")
    except (ValueError, OSError, csv.Error) as ex:
        p.exit(2, f"resource receipt error: {ex}\n")
    return rc if args.mode == "local" and rc >= 0 else (128-rc if args.mode == "local" else 0)


if __name__ == "__main__":
    sys.exit(main())
