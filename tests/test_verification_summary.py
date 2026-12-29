"""Aggregate verification evidence with no sample or filesystem identifiers."""
from pathlib import Path
import json
import tempfile
import unittest

from scripts.osc.summarize_verification import HEADER, summarize
from src.metauq_index import evaluate_cohort_index
from src.metauq_orchestrator import build_auto_plan


class AuditTests(unittest.TestCase):
    def setUp(self):
        temp = tempfile.TemporaryDirectory()
        self.addCleanup(temp.cleanup)
        self.out = Path(temp.name)
        self.plan = build_auto_plan("ERR123456", self.out, analyses="none", db_root=self.out)
        (self.out / "pipeline_info").mkdir()
        (self.out / "pipeline_info/execution_trace.tsv").write_text(
            "name\tstatus\texit\nAUTO_ANALYSIS:V1_SRA_FETCH (ERR123456)\tCACHED\t0\n"
        )
        evaluate_cohort_index(self.out, self.plan)

    def test_summary_counts_only_aggregate_events(self):
        rows = [dict(zip(HEADER, row)) for row in summarize("control", self.out)]
        self.assertNotIn("ERR123456", str(rows))
        self.assertNotIn(str(self.out), str(rows))
        fetch = next(row for row in rows if row["step"] == "sra_fetch")
        self.assertEqual((fetch["valid_product"], fetch["trace_only"], fetch["completed"], fetch["cached"]),
                         (0, 1, 0, 1))
        with self.assertRaises(ValueError):
            list(summarize("../private", self.out))

    def test_stub_and_stale_plan_are_rejected(self):
        for is_stub in (True, False):
            self.plan["execution"]["stub_run"] = is_stub
            self.plan["plan_id"] = "mismatched"
            (self.out / "plan.json").write_text(json.dumps(self.plan))
            with self.assertRaisesRegex(ValueError, "stub" if is_stub else "matching"):
                list(summarize("case", self.out))

    def test_preview_with_a_matching_plan_id_and_old_trace_is_rejected(self):
        for name in ("plan.json", "cohort_index.json"):
            path = self.out / name
            original = path.read_text()
            payload = json.loads(original)
            payload["execution"]["plan_only"] = True
            path.write_text(json.dumps(payload))
            with self.assertRaisesRegex(ValueError, "preview"):
                list(summarize("control", self.out))
            path.write_text(original)

    def trace(self, text):
        (self.out / "pipeline_info/execution_trace.tsv").write_text(text, encoding="utf-8")

    def by_step(self):
        return {row[1]: dict(zip(HEADER, row)) for row in summarize("case", self.out)}

    def test_explicit_skips_and_gaps_are_included_with_a_nonempty_final_field(self):
        self.plan["per_sample_plan"]["ERR123456"]["singlem_appraise"]["status"] = "planned_gap"
        (self.out / "plan.json").write_text(json.dumps(self.plan))
        evaluate_cohort_index(self.out, self.plan)
        rows = self.by_step()
        self.assertEqual(rows["humann_profile"]["skipped_by_user"], 1)
        self.assertEqual(rows["singlem_appraise"]["planned_gap"], 1)
        self.assertNotIn("qc_long", rows)
        self.assertEqual(rows["humann_profile"]["processes"], "-")
        self.assertTrue(all(row["processes"] for row in rows.values()))

    def test_stale_trace_cannot_claim_a_different_inputs_completion(self):
        self.trace("name\tstatus\texit\nWF:V1_SRA_FETCH (ERR1234567)\tCOMPLETED\t0\n")
        with self.assertRaisesRegex(ValueError, "trace_only"):
            self.by_step()

    def test_final_failure_overrides_earlier_success_or_cached_index(self):
        for status, code in [("FAILED", "1"), ("ABORTED", "-"), ("COMPLETED", "1"), ("CACHED", "1")]:
            with self.subTest(status=status):
                self.trace(
                    "name\tstatus\texit\n"
                    "WF:V1_SRA_FETCH (ERR123456)\tCOMPLETED\t0\n"
                    f"WF:V1_SRA_FETCH (ERR123456)\t{status}\t{code}\n"
                )
                with self.assertRaisesRegex(ValueError, "trace_only"):
                    self.by_step()
        evaluate_cohort_index(self.out, self.plan)
        row = self.by_step()["sra_fetch"]
        self.assertEqual((row["failed"], row["trace_only"]), (1, 0))
        self.assertEqual((row["completed"], row["other_attempts"]), (1, 1))

    def test_attempt_numbers_resolve_out_of_order_rows_without_losing_retries(self):
        self.trace(
            "name\tstatus\texit\tattempt\n"
            "WF:V1_SRA_FETCH (ERR123456)\tCOMPLETED\t0\t2\n"
            "WF:V1_SRA_FETCH (ERR123456)\tFAILED\t137\t1\n"
            "WF:UNREGISTERED (batch)\tFAILED\t1\t1\n"
            "WF:UNREGISTERED (batch)\tCACHED\t-\t2\n"
        )
        row = self.by_step()["sra_fetch"]
        self.assertEqual((row["trace_only"], row["completed"], row["other_attempts"]), (1, 1, 1))

    def test_accession_alias_and_legacy_cached_traces(self):
        self.plan["samples"][0]["accession"] = "ERR999999"
        (self.out / "plan.json").write_text(json.dumps(self.plan))
        for code in ["", "-", "0"]:
            with self.subTest(code=code):
                self.trace(
                    "process\ttag\tstatus\texit\n"
                    "WF:V1_SRA_FETCH\tERR999999\tFAILED\t1\n"
                    f"WF:V1_SRA_FETCH\tERR999999\tCACHED\t{code}\n"
                )
                evaluate_cohort_index(self.out, self.plan)
                row = self.by_step()["sra_fetch"]
                self.assertEqual((row["trace_only"], row["cached"], row["other_attempts"]), (1, 1, 1))

    def test_unknown_terminal_failures_or_incomplete_tasks_cannot_disappear(self):
        for status, code in [("FAILED", "1"), ("ABORTED", "-"), ("COMPLETED", "1"), ("RUNNING", "-")]:
            with self.subTest(status=status):
                self.trace(
                    "name\tstatus\texit\n"
                    "WF:V1_SRA_FETCH (ERR123456)\tCACHED\t0\n"
                    f"WF:UNREGISTERED (secret_label)\t{status}\t{code}\n"
                )
                with self.assertRaisesRegex(ValueError, "outside the registry") as caught:
                    self.by_step()
                self.assertNotIn("secret_label", str(caught.exception))

    def test_failed_task_cannot_be_hidden_by_a_planned_skip(self):
        self.trace(
            "name\tstatus\texit\n"
            "WF:V1_SRA_FETCH (ERR123456)\tCACHED\t-\n"
            "WF:V1_HUMANN_PROFILE (ERR123456)\tFAILED\t1\n"
        )
        with self.assertRaisesRegex(ValueError, "unaccounted.*humann_profile"):
            self.by_step()
