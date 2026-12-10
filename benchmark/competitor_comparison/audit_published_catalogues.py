"""Re-evaluate existing core runs using published outputs, without launching Nextflow."""
import argparse
import json
from pathlib import Path

from src.metauq_catalogue_evidence import catalogue_evidence
from src.metauq_core_plan import plan_id, trace_evidence


def audit(plan_file, results):
    session = results / ".metauq"
    plan = json.loads(plan_file.read_text())
    if plan_file.read_bytes() != (session / "plan.json").read_bytes() or plan_id(plan) != plan["plan_id"]:
        raise ValueError(f"{plan_file}: frozen and executed plans differ")
    original = json.loads((session / "execution_receipt.json").read_text())
    if original["state"] != "verified" or original["plan_id"] != plan["plan_id"]:
        raise ValueError(f"{results}: an originally verified run is required")
    evidence = trace_evidence(plan, results / "pipeline_info/execution_trace.tsv", results / "auto/status.tsv")
    for key in ("trace_sha256", "status_sha256", "counts_by_task_status", "abundance_products"):
        if key in original and original[key] != evidence[key]:
            raise ValueError(f"{results}: published data differ from the {key} execution record")
    products = catalogue_evidence(plan, results, evidence["abundance_products"])
    if "catalogue_products" in original and products != original["catalogue_products"]:
        raise ValueError(f"{results}: representative sequences differ from the execution record")
    return {"plan_id": plan["plan_id"], "stub": plan["execution"]["stub_run"],
            "source_receipt_has_catalogue_hashes": "catalogue_products" in original,
            "counts_by_task_status": evidence["counts_by_task_status"], "abundance_products": evidence["abundance_products"],
            "catalogue_products": products, "verified": True}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--case", nargs=3, action="append", metavar=("NAME", "PLAN", "RESULTS"), required=True)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    cases = {}
    for name, plan_file, results in args.case:
        if name in cases:
            raise ValueError(f"Duplicate case: {name}")
        cases[name] = audit(Path(plan_file), Path(results))
    with args.output.open("x") as output:
        json.dump(cases, output, indent=2, sort_keys=True)
        output.write("\n")
