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
