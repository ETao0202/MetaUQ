"""Render the registered step evidence and the process-level audit from frozen tables."""
from __future__ import annotations

from collections import Counter, defaultdict
import csv
from io import StringIO
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parents[2]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from src.metauq_registry import STEP_REGISTRY

EVIDENCE = ROOT / "benchmark" / "paper_evidence"
# A step groups alternatives. Its process counts cannot demonstrate that
# a particular binary ran, that a product is valid or that a rival lost.
LIMITS = {
    "sra_fetch": "Public download recovered from cache. Trace only.",
    "qc_short": "Cross-checked counting and report aggregation. No ranking of trimming accuracy.",
    "qc_long": "Long-read QC in the last traces is cached.",
    "dehost_short": "Only the minimap2 process appears. Standalone Hostile privacy tests are separate.",
    "sylph_profile": "No paired species-profile score against MetaPhlAn.",
    "forecast_recovery": "Simulation metrics are separate from the cohort runs.",
    "singlem_profile": "Paired and single-end records in one cached case.",
    "kraken2_profile": "One report, no common taxonomic accuracy score.",
    "humann_profile": "Cached compatible run. Database rejection was tested separately.",
    "assembly_short": "No matched MEGAHIT and metaSPAdes accuracy table. Larger default-correction run incomplete.",
    "assembly_long": "Independent myloasm, Flye, metaMDBG and hifiasm-meta checks do not cover every auto route.",
    "mapping": "Fresh evidence is intermediate. Some files were supplied or reused.",
    "binning_prok": "Shared workflow endpoints do not isolate the contribution of any one binner.",
    "bin_refinement": "Ensemble and DAS Tool observed. No matched refinement-only score.",
    "binning_euk": "Includes a zero-result control, no external ranking.",
    "domain_classify": "Classification output only.",
    "quality_checkm2": "Applied to final bins. Measures output quality, not CheckM2 accuracy.",
    "quality_eukcc": "Eukaryotic control is separate from the two bacterial benchmark sets.",
    "derep_nrmag": "Galah is a separate control. Cluster agreement with skani not measured.",
    "gunc_chimera": "Reported pass flags used on final bins. No detector comparison.",
    "abundance_nrmag": "Coverage summaries exist. No matched abundance error table.",
    "taxonomy_gtdbtk": "Classification reports, no matched taxonomic accuracy comparison.",
    "singlem_appraise": "Companion assessment, no independent method comparison.",
    "annotate_bakta": "Indexed annotation output.",
    "annotate_kofam": "Indexed annotation output.",
    "annotate_eggnog": "Includes the yeast annotation control.",
    "annotate_dbcan": "Indexed annotation output.",
    "pathway_calibration": "Separate Zymo estimator comparison, not an annotation tool ranking.",
    "pangenome_panaroo": "Indexed output, no competing pangenome software scored.",
    "gem_carveme": "CarveMe trace. No matched score with gapseq.",
    "community_micom": "Model outputs, no experimental validation implied.",
    "export_bundle": "Export evidence only.",
    "cohort_index": "Launcher output validated separately for each case.",
}


def records(name):
    with (EVIDENCE / f"osc_{name}.tsv").open(encoding="utf-8", newline="") as stream:
        return list(csv.DictReader(stream, delimiter="\t"))


def validated_index_cases(runs, receipts):
    """Count validated launcher products only when plan, index and summary agree."""
    expected = {r.get("case"): r for r in runs}
    if not expected or len(expected) != len(runs) or not all(expected):
        raise ValueError("Missing or duplicate run identifier")
    seen = set()
    flags = {"plan_id_match": "1", "input_sets_match": "1", "stub_run": "0",
             "plan_only": "0", "index_md_nonempty": "1"}
    for receipt in receipts:
        case = receipt.get("case")
        if case not in expected or case in seen:
            raise ValueError("Unexpected or duplicate index receipt")
        run = expected[case]
        size = run.get("inputs") or ""
        if (not run.get("job") or receipt.get("job") != run["job"]
                or run.get("slurm_state") != "COMPLETED" or run.get("slurm_exit") != "0:0"
                or not size.isdecimal() or int(size) <= 0
                or any(receipt.get(k) != size for k in ("plan_inputs", "index_inputs", "summary_rows"))
                or any(receipt.get(k) != v for k, v in flags.items())):
            raise ValueError(f"Invalid index receipt for {case}")
        seen.add(case)
    if seen != set(expected):
        raise ValueError("Missing index receipt")
    return seen


def render():
    steps, runs, processes = records("steps"), records("runs"), records("processes")
    indexed = validated_index_cases(runs, records("index_receipts"))
    used, cache = Counter(), Counter()
    by_step = defaultdict(list)
    for row in steps:
        by_step[row["step"]].append(row)
    for row in processes:
        used[row["process"]] += int(row["completed"])
        cache[row["process"]] += int(row["cached"])
    registered = {p for s in STEP_REGISTRY for p in s.process_names}
    auxiliary = sorted(used.keys() - registered)
    active = {p for p in registered if used[p] or cache[p]}
    table = StringIO()
    fields = ("step", "tools", "evidence", "completed_tasks", "cached_tasks", "cases_with_product",
              "trace_only_inputs", "zero_inputs", "processes_with_fresh_tasks",
              "processes_cached_only", "processes_without_tasks", "interpretation")
    writer = csv.writer(table, delimiter="\t", lineterminator="\n")
    writer.writerow(fields)
    summary = Counter()
    report = []
    for spec in STEP_REGISTRY:
        key = spec.step_id
        rows = by_step[key]
        names = spec.process_names
        done, reuse = sum(used[p] for p in names), sum(cache[p] for p in names)
        if (done, reuse) != tuple(sum(int(r[k]) for r in rows) for k in ("completed", "cached")):
            raise ValueError(f"Step and process counts disagree for {key}")
        state = "fresh" if done else "cached" if reuse else "unobserved"
        if key == "cohort_index":
            state = "launcher"
        summary[state] += 1
        products = sum(bool(int(r["valid_product"])) for r in rows) if state != "launcher" else len(indexed)
        notes = LIMITS.get(key)
        if key.startswith("virome_"):
            notes = "Planned gap." if spec.implemented_status == "planned_gap" else "Unverified."
        if not notes:
            raise ValueError(f"Missing evidence note for {key}")
        tools = spec.tool_name if not key.startswith("virome_") else "Unverified"
        proc_lists = [",".join(p for p in names if test(p)) or "-" for test in (
            lambda p: used[p], lambda p: cache[p] and not used[p], lambda p: not (used[p] or cache[p]))]
        writer.writerow([key, tools, state, done, reuse, products,
                         sum(int(r["trace_only"]) for r in rows), sum(int(r["measured_zero"]) for r in rows),
                         *proc_lists, notes])
        report.append(f"| {key} | {tools} | {state} | {done} | {reuse} | {products} | {notes} |")
    text = [
        "# Evidence for each registered step", "",
        f"Across {len(runs)} archived OSC cases, **{summary['fresh']} steps** have a fresh task, "
        f"**{summary['cached']}** have only cached tasks, **{summary['launcher']}** is verified outside "
        f"Nextflow and **{summary['unobserved']}** have no execution evidence. "
        f"The traces contain {sum(used.values())} new and {sum(cache.values())} cached tasks.", "",
        "The counts below describe the final traces of the 25 cases. Independent controls and later "
        "report rechecks stay separate. A fresh task can have cached companions. A case can contain "
        "several libraries or supplied products. Product counts describe cases with at least one "
        "indexed file or directory, including supplied files, without judging accuracy. A process can "
        "also finish without invoking every optional executable.", "",
        "[Comparison coverage](comparison-coverage.md) · [Case records](../benchmark/paper_evidence/osc_runs.tsv) · "
        "[Index receipts](../benchmark/paper_evidence/osc_index_receipts.tsv) · "
        "[Step and alternative counts](../benchmark/paper_evidence/osc_coverage.tsv) · "
        "[Per-process records](../benchmark/paper_evidence/osc_processes.tsv)", "",
        "| Registered step | Tool family | Evidence | Fresh tasks | Cached tasks | Cases with products | Scope |",
        "| --- | --- | --- | ---: | ---: | ---: | --- |", *report, "",
        "## Individual process names", "",
        f"The registry lists {len(registered)} distinct process names. {len(active)} occur in the final traces. "
        f"The traces also include {len(auxiliary)} supporting processes outside the registry. "
        "Rows without tasks include alternate routes and older process names. "
        "A missing name alone cannot establish that a package is broken.", "",
        "| Process | Step | Fresh tasks | Cached tasks |", "| --- | --- | ---: | ---: |",
    ]
    for spec in STEP_REGISTRY:
        for name in spec.process_names:
            text.append(f"| {name} | {spec.step_id} | {used[name]} | {cache[name]} |")
    for name in auxiliary:
        text.append(f"| {name} | outside registry | {used[name]} | {cache[name]} |")
    return table.getvalue(), "\n".join(text) + "\n"


if __name__ == "__main__":
    tsv, report = render()
    (EVIDENCE / "osc_coverage.tsv").write_text(tsv, encoding="utf-8")
    (ROOT / "docs" / "step-evidence.md").write_text(report, encoding="utf-8")
