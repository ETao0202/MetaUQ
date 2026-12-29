#!/usr/bin/env python3
"""Audit archived QC count tables, without opening reads or re-running any tool.

One row per short-read case. Separate paired and single-end reads. FastQC
tracks paired inputs here, so compare each pair of raw FastQC counts with
the corresponding fastp total before filtering. Other checks concern report
aggregation: MultiQC should preserve the multiset of FastQC counts and the
multiset of fastp (layout, before, after) rows. They cannot prove identity
when counts coincide. For corrected rechecks, --report-job also verifies
staged filenames, per-file counts and the completed report task. No
filenames are exported. These are repeated controls, not a cohort to pool.
"""
from __future__ import annotations

import argparse
import ast
from collections import Counter
import csv
from decimal import Decimal, InvalidOperation
import json
from pathlib import Path
import re
import zipfile


FIELDS = (
    "case", "job", "completed_tasks", "cached_tasks", "paired_inputs", "single_inputs",
    "fastqc_files", "fastqc_raw_reads", "paired_fastp_before", "paired_fastp_after",
    "single_fastp_before", "single_fastp_after", "paired_counts_matched",
    "multiqc_fastqc_rows", "multiqc_fastqc_agrees", "multiqc_fastp_rows",
    "multiqc_fastp_before", "multiqc_fastp_after", "missing_fastp_rows",
    "extra_fastp_rows", "multiqc_fastp_agrees",
)


def _read(path):
    with path.open(encoding="utf-8-sig", newline="") as f:
        return list(csv.DictReader(f, delimiter="\t", strict=True))


def _count(v):
    try:
        x = Decimal(str(v))
    except InvalidOperation as exc:
        raise ValueError("Expected a read count") from exc
    if not x.is_finite() or x < 0 or x != x.to_integral_value() or x > 2**63 - 1:
        raise ValueError("Invalid read count")
    return int(x)


def _fastqc(path):
    with zipfile.ZipFile(path) as report:
        member, = [name for name in report.namelist() if name.endswith("/fastqc_data.txt")]
        with report.open(member) as f:
            for line in f:
                if line.startswith(b"Total Sequences\t"):
                    return _count(line.split(b"\t")[1].decode("ascii").strip())
                if line.startswith(b">>END_MODULE"):
                    break
    raise ValueError("Missing FastQC total")


def _fastp(summary):
    before, after = summary["before_filtering"], summary["after_filtering"]
    n, passed = _count(before["total_reads"]), _count(after["total_reads"])
    if passed > n:
        raise ValueError("fastp output exceeds input")
    return ("paired" if "read2_mean_length" in before else "single", n, passed)


def _native_fastp(path):
    # Only parse the leading summary object, never use a command or read data.
    with path.open(encoding="utf-8") as f:
        start = f.read(8192)
    match = re.match(r'\s*\{\s*"summary"\s*:\s*', start)
    if match is None:
        raise ValueError("Missing leading fastp summary")
    summary, _ = json.JSONDecoder().raw_decode(start, match.end())
    return _fastp(summary)


def _published_counts(root, step):
    tasks = []
    pairs, singles, qc = [], [], []
    multi = 0
    for row in _read(root / "pipeline_info/execution_trace.tsv"):
        proc, _, tag = row["name"].partition(" (")
        proc = proc.split(":")[-1]
        if proc not in {"V1_FASTQC", "V1_FASTP_TRIM", "V1_FASTP_SE", "V1_MULTIQC"}:
            continue
        if row["status"] == "COMPLETED" and row["exit"] == "0":
            tasks.append("completed")
        elif row["status"] == "CACHED" and row["exit"] in ("0", "-", ""):
            tasks.append("cached")
        else:
            raise ValueError("Unsuccessful QC task")
        if proc == "V1_MULTIQC":
            multi += 1
            continue
        tag = tag.removesuffix(")")
        if not tag or Path(tag).name != tag or tag in (".", ".."):
            raise ValueError("Invalid task tag")
        {"V1_FASTQC": qc, "V1_FASTP_TRIM": pairs, "V1_FASTP_SE": singles}[proc].append(tag)
    if (multi != 1 or sorted(pairs) != sorted(qc) or not pairs + singles
            or len(set(pairs + singles)) != len(pairs + singles)
            or any(tasks.count(k) != int(step[k]) for k in ("completed", "cached"))
            or len(pairs + singles) != int(step["valid_product"])):
        raise ValueError("QC coverage disagrees with the archived trace or index")

    counts, summaries = [], []
    matched = 0
    for tag in pairs + singles:
        result = _native_fastp(root / f"v1_qc/fastp/{tag}_fastp.json")
        if (tag in pairs) != (result[0] == "paired"):
            raise ValueError("fastp layout disagrees with task")
        summaries.append(result)
        if tag in pairs:
            mates = [_fastqc(root / f"v1_qc/fastqc/{tag}_R{i}_fastqc.zip") for i in (1, 2)]
            counts.extend(mates)
            matched += int(sum(mates) == result[1])
    return counts, summaries, matched


def _sum(rows, index):
    return sum(r[index] for r in rows) if rows else "NA"


def audit_case(root, run, step):
    counts, summaries, matched = _published_counts(root, step)
    paired = [r for r in summaries if r[0] == "paired"]
    single = [r for r in summaries if r[0] == "single"]
    folder = root / "v1_qc/multiqc/multiqc_data"
    fastqc = [_count(r["Total Sequences"]) for r in _read(folder / "multiqc_fastqc.txt")]
    fastp = [_fastp(ast.literal_eval(r["summary"])) for r in _read(folder / "multiqc_fastp.txt")]
    missing = Counter(summaries) - Counter(fastp)
    extra = Counter(fastp) - Counter(summaries)
    return dict(
        case=run["case"], job=run["job"], completed_tasks=int(step["completed"]),
        cached_tasks=int(step["cached"]), paired_inputs=len(paired), single_inputs=len(single),
        fastqc_files=len(counts), fastqc_raw_reads=sum(counts) if counts else "NA",
        paired_fastp_before=_sum(paired, 1), paired_fastp_after=_sum(paired, 2),
        single_fastp_before=_sum(single, 1), single_fastp_after=_sum(single, 2),
        paired_counts_matched=matched, multiqc_fastqc_rows=len(fastqc),
        multiqc_fastqc_agrees=int(Counter(counts) == Counter(fastqc)),
        multiqc_fastp_rows=len(fastp), multiqc_fastp_before=_sum(fastp, 1),
        multiqc_fastp_after=_sum(fastp, 2), missing_fastp_rows=sum(missing.values()),
        extra_fastp_rows=sum(extra.values()), multiqc_fastp_agrees=int(not missing and not extra),
    )


def audit(root):
    runs = _read(root / "runs.tsv")
    records = {r["case"]: r for r in runs}
    selected = [s for s in _read(root / "steps.tsv") if s["step"] == "qc_short"]
    if (len(records) != len(runs) or not selected
            or len(set(s["case"] for s in selected)) != len(selected)):
        raise ValueError("Missing or duplicate QC records")
    result = []
    for step in selected:
        case = step["case"]
        run = records[case]
        if (not re.fullmatch(r"[a-zA-Z0-9_-]+", case) or run["slurm_state"] != "COMPLETED"
                or run["slurm_exit"] != "0:0" or int(step["other_attempts"]) or int(step["failed"])):
            raise ValueError("Unexpected case or incomplete run")
        result.append(audit_case(root / case, run, step))
    return result


def _fastqc_total(path):
    return ("total", _fastqc(path), "NA")


def identity_rows(root, summary, job):
    """Check the staged identifiers locally. Publish only case-specific ordinals."""
    case = summary["case"]
    trace, = _read(root / "recheck.tsv")
    if (trace["name"].partition(" (")[0].split(":")[-1] != "V1_MULTIQC"
            or trace["status"] != "COMPLETED" or trace["exit"] != "0"):
        raise ValueError(f"Missing successful MultiQC task for {case}")
    folder = root / "v1_qc/multiqc/multiqc_data"
    for module, suffix, size in (
        ("fastqc", "_fastqc.zip", summary["fastqc_files"]),
        ("fastp", "_fastp.json", summary["paired_inputs"] + summary["single_inputs"]),
    ):
        names = {p.name for p in (root / "inputs").glob("*" + suffix)}
        rows = _read(folder / f"multiqc_{module}.txt")
        reported = {row["Sample"]: row for row in rows}
        if len(names) != size or len(rows) != size or set(reported) != names:
            raise ValueError(f"Missing, duplicate or unexpected {module} identifier for {case}")
        for number, name in enumerate(sorted(names), 1):
            staged = root / "inputs" / name
            archived = root / "v1_qc" / module / name
            row = reported[name]
            if module == "fastqc":
                read_counts = _fastqc_total
                observed = ("total", _count(row["Total Sequences"]), "NA")
            else:
                read_counts = _native_fastp
                observed = _fastp(ast.literal_eval(row["summary"]))
            if not read_counts(archived) == read_counts(staged) == observed:
                raise ValueError(f"Per-file {module} counts disagree for {case}")
            yield (case, summary["job"], job, trace["status"], trace["exit"], module,
                   number, *observed, 1, 1)


def write_identities(root, summaries, job, output):
    if not job.isdecimal() or int(job) < 1:
        raise ValueError("Invalid report job")
    rows = [row for s in summaries for row in identity_rows(root / s["case"], s, job)]
    with output.open("x", encoding="utf-8", newline="") as stream:
        writer = csv.writer(stream, delimiter="\t", lineterminator="\n")
        writer.writerow(("case", "source_job", "report_job", "status", "exit", "module",
                         "ordinal", "layout", "before", "after", "name_matched", "counts_matched"))
        writer.writerows(rows)


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("audit_dir", type=Path)
    ap.add_argument("out", type=Path)
    ap.add_argument("--require-complete", action="store_true",
                    help="Return a failure after writing if any count checks disagree")
    ap.add_argument("--report-job", help="Verify recheck.tsv and write anonymous per-report receipts instead")
    args = ap.parse_args()
    rows = audit(args.audit_dir)
    if args.report_job:
        if any(r["paired_counts_matched"] != r["paired_inputs"] or not r["multiqc_fastqc_agrees"]
               or not r["multiqc_fastp_agrees"] for r in rows):
            raise ValueError("Aggregate QC count checks failed")
        write_identities(args.audit_dir, rows, args.report_job, args.out)
        return
    with args.out.open("x", encoding="utf-8", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=FIELDS, delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)
    issues = [r["case"] for r in rows if r["paired_counts_matched"] != r["paired_inputs"]
              or not r["multiqc_fastqc_agrees"] or not r["multiqc_fastp_agrees"]]
    print(f"{len(rows)} cases audited. Count discrepancies in {len(issues)} cases.")
    if issues and args.require_complete:
        raise SystemExit(1)


if __name__ == "__main__":
    main()
