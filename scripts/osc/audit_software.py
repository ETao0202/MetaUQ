"""Count processes in final OSC traces, independently of steps or products.

Use the audit directory with runs.tsv and a subdirectory per case. Unlisted
process names are pooled under a single label. No sample tag, file location
or private command is exported.
"""
from __future__ import annotations

import argparse
from collections import Counter
import csv
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parents[2]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from scripts.osc.summarize_verification import _checked_inputs, _trace_evidence
from src.metauq_registry import STEP_REGISTRY


AUXILIARY = frozenset({
    "AUTO_CATALOG_INPUT", "AUTO_CONTIG2BIN", "AUTO_METAEUK_MAG", "AUTO_STAGE_MAG",
    "METAUQ_AUDIT", "V1_INSTRAIN_COPTR_STRAINS",
})
FIELDS = ("case", "process", "completed", "cached", "other_attempts")
PUBLIC = {name for step in STEP_REGISTRY for name in step.process_names} | AUXILIARY


def counts(root, run):
    case = run["case"]
    if (run["slurm_state"], run["slurm_exit"]) != ("COMPLETED", "0:0"):
        raise ValueError("Incomplete allocation")
    samples, _ = _checked_inputs(case, root)
    if len(samples) != int(run["inputs"]):
        raise ValueError(f"Input count mismatch in {case}")
    _, attempts = _trace_evidence(case, root / "pipeline_info/execution_trace.tsv")
    public = {}
    for name, counter in attempts.items():
        label = name if name in PUBLIC else "UNLISTED"
        public.setdefault(label, Counter()).update(counter)
    totals = sum(public.values(), Counter())
    for key, column in zip(FIELDS[2:], ("tasks_completed", "tasks_cached", "other_attempts")):
        if totals[key] != int(run[column]):
            raise ValueError(f"{key} total mismatch in {case}")
    return [(case, label, *(counter[key] for key in FIELDS[2:]))
            for label, counter in sorted(public.items())]


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("audit_root", type=Path)
    parser.add_argument("destination", type=Path)
    args = parser.parse_args()
    with (args.audit_root / "runs.tsv").open(newline="", encoding="utf-8") as stream:
        runs = list(csv.DictReader(stream, delimiter="\t"))
    if not runs or len({r["case"] for r in runs}) != len(runs):
        raise ValueError("Missing or duplicate case")
    rows = [r for run in runs for r in counts(args.audit_root / run["case"], run)]
    with args.destination.open("x", encoding="utf-8", newline="") as stream:
        writer = csv.writer(stream, delimiter="\t", lineterminator="\n")
        writer.writerow(FIELDS)
        writer.writerows(rows)


if __name__ == "__main__":
    main()
