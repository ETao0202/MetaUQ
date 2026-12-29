"""Status and provenance checks using temporary text tables only."""
import argparse
from contextlib import redirect_stdout
import csv
import hashlib
import io
import json
import os
from pathlib import Path
import tempfile
import unittest
from unittest.mock import patch

from src import metauq_orchestrator as auto
from src.metauq_cli import cmd_status
from src.metauq_index import evaluate_cohort_index
from src.metauq_registry import STEP_REGISTRY


class ToolStatusTests(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.out = Path(tmp.name)
        self.folder = self.out / "v1_strain_growth"
        self.folder.mkdir()
        self.receipt = self.folder / "A_strain_status.tsv"
        self.table = self.folder / "A_coptr.tsv"
        self.import_table = self.folder / "A_coptr_import.tsv"
        self.import_receipt = self.folder / "A_coptr_import.json"
        self.sample = {"input_id": "A", "sample_id": "S", "source": "short", "domain": "auto"}
        self.plan = {"samples": [self.sample], "execution": {"analyses": "strains"}}

    def test_partial_results_show_missing_items_at_the_terminal(self):
        (self.out / "cohort_summary.tsv").write_text(
            "input_id\tsample_id\tquality\tquality_detail\n"
            "A\tS\tvalid_product\tproduct | missing_database: optional_qc\n"
        )
        output = io.StringIO()
        with redirect_stdout(output):
            cmd_status(argparse.Namespace(outdir=str(self.out)))
        self.assertIn("PART", output.getvalue())
        self.assertIn("missing_database: optional_qc", output.getvalue())

    def trace(self, *rows):
        path = self.out / "pipeline_info" / "execution_trace.tsv"
        path.parent.mkdir(exist_ok=True)
        path.write_text("name\tstatus\texit\tattempt\tsubmit\n" + "".join(
            f"WF:V1_INSTRAIN_COPTR_STRAINS ({row}\n" for row in rows
        ), encoding="utf-8")

    def receipt_for(self, coptr, instrain="missing_input"):
        self.receipt.write_text(f"tool\tstatus\ninStrain\t{instrain}\nCoPTR\t{coptr}\n", encoding="utf-8")

    def outcomes(self):
        payload = evaluate_cohort_index(self.out, self.plan)
        self.assertEqual(payload["verified_routes_summary"], [])
        self.assertEqual(len(STEP_REGISTRY), 39)
        return payload["samples"]["A"]["optional_tools"]

    def status(self):
        buf = io.StringIO()
        with redirect_stdout(buf):
            cmd_status(argparse.Namespace(outdir=self.out))
        return buf.getvalue()

    def imported(self, rows=1, body="row1\t0.25\n", **overrides):
        self.import_table.write_text("genome\tlog2_ptr\n" + body, encoding="utf-8")
        data = {
            "schema": 1, "source": "coptr_csv", "source_column": "A",
            "input_id": "A", "sample_id": "S", "source_sha256": "a" * 64,
            "table_sha256": hashlib.sha256(self.import_table.read_bytes()).hexdigest(),
            "rows": rows, "state": "imported" if rows else "no_estimates", **overrides,
        }
        self.import_receipt.write_text(json.dumps(data), encoding="utf-8")

    def test_negative_receipts_override_old_tables_and_display_in_all_reports(self):
        self.trace("A)\tCOMPLETED\t0\t1")
        self.table.write_text("genome\tlog2_ptr\nrow1\t0.12\n", encoding="utf-8")
        for state in ("missing_input", "no_estimates", "missing_tool", "unsupported_cli", "stub", "failed"):
            with self.subTest(state=state):
                self.receipt_for(state)
                tools = self.outcomes()
                self.assertEqual(tools["CoPTR"]["state"], state)
                self.assertEqual(tools["CoPTR"]["files"], [])
                self.assertEqual(tools["inStrain"]["state"], "missing_input")
                with (self.out / "optional_tools.tsv").open(encoding="utf-8") as stream:
                    results = {r["tool"]: r["state"] for r in csv.DictReader(stream, delimiter="\t")}
                self.assertEqual(results, {"CoPTR": state, "inStrain": "missing_input"})
                self.assertIn(f"| CoPTR | {state} |", (self.out / "INDEX.md").read_text())
                self.assertIn(f"CoPTR={state}", self.status())

    def test_exact_input_final_attempt_and_selection_take_precedence(self):
        self.receipt_for("completed")
        self.table.write_text("genome\tlog2_ptr\tnote\nrow1\t-0.1\tx\n", encoding="utf-8")
        self.trace("A__lib)\tCOMPLETED\t0\t1")
        self.assertEqual(self.outcomes()["CoPTR"]["state"], "stale_output")
        self.trace("A)\tFAILED\t1\t2", "A)\tCOMPLETED\t0\t1")
        self.assertEqual(self.outcomes()["CoPTR"]["state"], "failed")
        self.trace("A)\tCOMPLETED\t7\t1")
        self.assertEqual(self.outcomes()["CoPTR"]["state"], "failed")
        self.trace("A)\tCACHED\t-\t2", "A)\tFAILED\t1\t1")
        self.assertEqual(self.outcomes()["CoPTR"]["state"], "completed")
        self.plan["execution"] = {"analyses": "all", "stub_run": True}
        self.assertEqual(self.outcomes()["CoPTR"]["state"], "stub")
        self.plan["execution"] = {"analyses": "taxonomy,annotation"}
        self.assertEqual(self.outcomes()["CoPTR"]["state"], "skipped_by_user")
        self.plan["execution"] = {"analyses": "all", "plan_only": True}
        self.assertEqual(self.outcomes()["CoPTR"]["state"], "not_run")

    def test_missing_or_malformed_receipts_and_preexisting_outputs(self):
        self.assertEqual(self.outcomes()["CoPTR"]["state"], "not_run")
        self.trace("A)\tCOMPLETED\t0\t1\t2020-02-03 12:00:00.000")
        self.assertEqual(self.outcomes()["CoPTR"]["state"], "missing_receipt")
        self.receipt.write_text("tool\tstatus\nCoPTR\tcompleted\nCoPTR\tmissing_tool\n")
        self.assertEqual(self.outcomes()["CoPTR"]["state"], "invalid_receipt")
        self.receipt_for("completed")
        self.table.write_text("genome\tlog2_ptr\nrow1\t0\n")
        os.utime(self.table, (1, 1))
        self.assertEqual(self.outcomes()["CoPTR"]["state"], "stale_output")
        os.utime(self.receipt, (1, 1))
        self.assertEqual(self.outcomes()["inStrain"]["state"], "stale_output")

    def test_preview_skips_previous_execution_without_changing_the_plan_identity(self):
        self.trace("A)\tCOMPLETED\t0\t1")
        self.receipt_for("completed")
        self.table.write_text("genome\tlog2_ptr\nrow1\t0.25\n")
        old = self.out / "v1_sylph" / "A_sylph.tsv"
        old.parent.mkdir()
        old.write_text("header\nvalue\n")
        with patch.object(auto, "discover_inputs", return_value=[dict(self.sample, files={})]), \
                patch.object(auto, "evaluate_sample_step", return_value={"status": "scheduled"}), \
                patch.object(auto.shutil, "which", return_value=None), \
                patch.object(auto.subprocess, "run") as run:
            auto.launch_unified_auto("example", self.out, plan_only=True, db_root=self.out)
            run.assert_not_called()
        plan = json.loads((self.out / "plan.json").read_text())
        self.assertTrue(plan["execution"]["plan_only"])
        payload = evaluate_cohort_index(self.out)
        self.assertEqual(payload["verified_routes_summary"], [])
        self.assertIn("plan only", (self.out / "INDEX.md").read_text())
        self.assertIn("CoPTR=not_run", self.status())
        del plan["execution"]["plan_only"]
        self.assertEqual(plan["plan_id"], auto._compute_plan_id(plan))

    def test_completed_requires_nonempty_tables_and_finite_values(self):
        self.trace("A)\tCOMPLETED\t0\t1")
        self.receipt_for("completed", "completed")
        self.assertEqual(self.outcomes()["CoPTR"]["state"], "invalid_product")
        header = "genome\tlog2_ptr\n"
        for text in ("", header, "bad\tlog2_ptr\nrow1\t0\n", header + "row1\tNaN\n",
                     header + "row1\t0\nrow2\tinf\n", header + "\t0\n", header + "row1\t\n",
                     header + "row1\t0\nrow1\t1\n"):
            with self.subTest(text=text):
                self.table.write_text(text)
                self.assertEqual(self.outcomes()["CoPTR"]["state"], "invalid_product")
        self.table.write_text(header + "row1\t0\n")
        profile = self.folder / "A_instrain" / "output" / "A_genome_info.tsv"
        profile.parent.mkdir(parents=True)
        profile.write_text("col1\tcol2\n")
        self.assertEqual(self.outcomes()["inStrain"]["state"], "invalid_product")
        profile.write_text("col1\tcol2\none\ttwo\n")
        self.assertEqual({v["state"] for v in self.outcomes().values()}, {"completed"})

    def test_numeric_syntax_is_checked_even_with_consistent_receipts(self):
        self.trace("A)\tCOMPLETED\t0\t1")
        self.receipt_for("completed")
        for token in ("1_024", "１２.３", "1e999", "0x2", "1.5\u00a0"):
            with self.subTest(token=token):
                body = f"row1\t{token}\n"
                self.table.write_text("genome\tlog2_ptr\n" + body, encoding="utf-8")
                self.imported(body=body)
                results = self.outcomes()
                self.assertEqual(results["CoPTR"]["state"], "invalid_product")
                self.assertEqual(results["CoPTR_import"]["state"], "invalid_product")

    def test_import_is_separate_even_if_analysis_not_selected(self):
        self.plan["execution"]["analyses"] = "none"
        self.import_table.touch()
        self.assertNotIn("CoPTR_import", self.outcomes())
        self.imported()
        tools = self.outcomes()
        self.assertEqual(tools["CoPTR"]["state"], "skipped_by_user")
        self.assertEqual(tools["CoPTR_import"]["state"], "imported")
        self.assertIn("CoPTR_import=imported", self.status())
        self.import_table.write_text("genome\tlog2_ptr\nrow1\t0.99\n")
        self.assertIn("CoPTR_import=invalid_product", self.status())
        self.imported(rows=0, body="")
        self.assertEqual(self.outcomes()["CoPTR_import"]["state"], "no_estimates")
        del self.sample["sample_id"]
        self.imported(sample_id="A")
        self.assertEqual(self.outcomes()["CoPTR_import"]["state"], "imported")

    def test_unsafe_import_receipts_and_mismatched_counts_never_certify_results(self):
        for fields in ({"schema": True}, {"input_id": "A__lib"}, {"sample_id": "A"},
                       {"source": "other"}, {"source_column": "B"},
                       {"source_sha256": "bad"}, {"table_sha256": "0" * 64},
                       {"rows": 2}, {"rows": True}, {"state": "completed"}, {"body": "row1\tNaN\n"}):
            with self.subTest(fields=fields):
                self.imported(**fields)
                self.assertIn(self.outcomes()["CoPTR_import"]["state"], ("invalid_product", "invalid_receipt"))
        self.import_receipt.write_text("{", encoding="utf-8")
        self.assertEqual(self.outcomes()["CoPTR_import"]["state"], "invalid_receipt")


if __name__ == "__main__":
    unittest.main()
