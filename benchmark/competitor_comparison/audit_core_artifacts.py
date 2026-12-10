"""Exercise core verification after perturbing a copy of a real run's published tables."""
import argparse
import csv
import json
from pathlib import Path
import shutil
import tempfile

from src.metauq_core_plan import file_digest, plan_id, trace_evidence
from src.metauq_export import export_downstream_bundle


def check(args):
    plan = json.loads(args.plan.read_text())
    if plan_id(plan) != plan["plan_id"] or plan["execution"]["stub_run"]:
        raise ValueError("A verified real-run plan is required")
    with tempfile.TemporaryDirectory() as temp:
        root = Path(temp)
        inputs = root / "results"
        quant = inputs / "v1_nrmag_quant"
        quant.mkdir(parents=True)
        for name in ("auto/status.tsv", "auto/input_libraries.tsv", "auto/quant_catalog/catalogue_members.tsv",
                     "pipeline_info/execution_trace.tsv"):
            target = inputs / name
            target.parent.mkdir(parents=True, exist_ok=True)
            shutil.copy2(args.results / name, target)
        for table in (args.results / quant.name).glob("*_nrmag_abundance.tsv"):
            shutil.copy2(table, quant)
        trace = inputs / "pipeline_info/execution_trace.tsv"
        ledger = inputs / "auto/status.tsv"
        def verify():
            return trace_evidence(plan, trace, ledger)
        original = verify()
        products = [p for p in original["abundance_products"] if p["state"] == "produced"]
        if not products:
            raise ValueError("The positive control needs a measured read library")
        table = quant / (products[0]["input_id"] + "_nrmag_abundance.tsv")
        text = table.read_text()
        lines = text.splitlines(keepends=True)
        outcomes = [{"case": "unaltered_positive", "state": "verified", "file_sha256": file_digest(table)}]
        for case, content in (("removed_table", None), ("zero_bytes", ""), ("header_only", lines[0])):
            if content is None:
                table.unlink()
            else:
                table.write_text(content)
            try:
                verify()
            except (FileNotFoundError, ValueError) as err:
                outcomes.append({"case": case, "state": "rejected", "error": type(err).__name__})
            else:
                raise AssertionError(f"{case} unexpectedly passed")
        # Remove one reported genome from every sample table. The independently
        # published membership manifest still fixes the row universe.
        table.write_text(text)
        with (inputs / "auto/quant_catalog/catalogue_members.tsv").open() as stream:
            members = list(csv.DictReader(stream, delimiter="\t"))
        if len(members) < 2:
            raise ValueError("This missing-genome control needs at least two reference members")
        genome = members[0]["genome_id"]
        with table.open() as stream:
            reader = csv.DictReader(stream, delimiter="\t")
            fields = reader.fieldnames
            original_rows = list(reader)
        abundance, = [field for field in fields if field.endswith("Relative Abundance (%)")]
        library = products[0]["input_id"]
        if not any(row["Genome"] == genome for row in original_rows):
            raise ValueError("The value control needs a measured row for its first catalogue member")
        for value, expected_state in (("0", "complete"), ("NA", "partial")):
            with table.open("w", newline="") as stream:
                writer = csv.DictWriter(stream, fieldnames=fields, delimiter="\t", lineterminator="\n")
                writer.writeheader()
                writer.writerows({**row, abundance: value} if row["Genome"] == genome else row
                                 for row in original_rows)
            evidence = verify()
            bundle = export_downstream_bundle(inputs, root / "bundle")
            state = json.loads(Path(bundle["status_json"]).read_text())
            with Path(bundle["abundance_tsv"]).open() as stream:
                cells = csv.DictReader(stream, delimiter="\t")
                written = next(row[library] for row in cells if row["genome_id"] == genome)
            value_matches = written == "NA" if value == "NA" else float(written) == 0
            if state["status"] != expected_state or not value_matches:
                raise AssertionError(f"Input value {value} changed during export")
            if ("biom_json" in bundle) != (value == "0"):
                raise AssertionError("BIOM output does not match the measurement state")
            if value == "0":
                biom = json.loads(Path(bundle["biom_json"]).read_text())
                index = [row["id"] for row in biom["rows"]].index(genome)
                col = [row["id"] for row in biom["columns"]].index(library)
                if biom["data"][index][col] != 0:
                    raise AssertionError("BIOM changed the observed zero")
            counts = {row["input_id"]: row["measured_values"] for row in evidence["abundance_products"]}
            expected_count = products[0]["measured_values"] - int(value == "NA")
            if counts[library] != expected_count:
                raise AssertionError("The receipt counts missing values as measured")
            outcomes.append({"case": "injected_zero" if value == "0" else "injected_NA", "genome": genome,
                             "input_id": library, "written_cell": written, "export_state": state["status"],
                             "measured_values_in_library": counts[library], "biom_exported": "biom_json" in bundle})
        with table.open("w", newline="") as stream:
            writer = csv.DictWriter(stream, fieldnames=fields, delimiter="\t", lineterminator="\n")
            writer.writeheader()
            writer.writerows({**row, abundance: "NA"} if row["Genome"] != "unmapped" else row
                             for row in original_rows)
        try:
            verify()
        except ValueError:
            outcomes.append({"case": "all_genome_measurements_missing", "state": "rejected"})
        else:
            raise AssertionError("A table without finite genome measurements passed as produced")
        table.write_text(text)
        for path in quant.glob("*.tsv"):
            original_lines = path.read_text().splitlines(keepends=True)
            path.write_text("".join(line for line in original_lines if line.split("\t", 1)[0] != genome))
        exported = export_downstream_bundle(inputs, root / "bundle")
        state = json.loads(Path(exported["status_json"]).read_text())
        with Path(exported["abundance_tsv"]).open() as stream:
            rows = csv.DictReader(stream, delimiter="\t")
            removed = next(row for row in rows if row["genome_id"] == genome)
        if state["status"] != "partial" or "biom_json" in exported or any(
                value != "NA" for key, value in removed.items() if key != "genome_id"):
            raise AssertionError("A missing catalogue row was reported as measured")
        outcomes.append({"case": "missing_genome_in_all_libraries", "state": "partial", "genome": genome,
                         "exported_cells": "NA", "biom": "omitted"})
        return {"source_plan_id": plan["plan_id"], "source_trace_sha256": original["trace_sha256"],
                "source_status_sha256": original["status_sha256"], "outcomes": outcomes}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--plan", type=Path, required=True)
    parser.add_argument("--results", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    report = check(args)
    with args.output.open("x") as out:
        json.dump(report, out, indent=2)
        out.write("\n")
