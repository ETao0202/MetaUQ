import json
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest

from src.metareconcile.reference_review import reference_review_plan
from src.metauq_audit import build_cohort_audit


class TestReferenceReview(unittest.TestCase):
    def test_budget_orders_recovery_candidates_and_records_nonselection(self):
        header = "accession\tstatus\treason\tattribution_uncertainty\n"
        cases = {
            "stable": "a\tretained\tpassed_sylph_gate\t0.01\nb\tpruned\tnot_detected_by_sylph\t1\n",
            "same": "a\tretained\tpassed_sylph_gate\t0.6\n",
            "ambiguous": "a\tretained\tpassed_sylph_gate\t0.6\nb\tpruned\tnot_detected_by_sylph\t1\n",
            "lost": "a\tpruned\tnot_detected_by_sylph\t1\n",
            "observed": "a\tretained\tpassed_sylph_gate\t0.01\nb\tpruned\teff_cov<0.25\t0.3\n",
        }
        with TemporaryDirectory() as tmp:
            paths = []
            for sample, rows in cases.items():
                path = Path(tmp) / f"{sample}_pruned_references.tsv"
                path.write_text(header + rows)
                paths.append(path)
            decisions = reference_review_plan(paths, limit=2, threshold=0.1)
            result = {row["sample_id"]: row for row in decisions}
            self.assertEqual(result["lost"]["decision"], "run_full")
            self.assertEqual(result["observed"]["decision"], "run_full")
            self.assertEqual(result["ambiguous"]["decision"], "review_budget_exhausted")
            self.assertEqual(result["stable"]["decision"], "not_triggered")
            self.assertEqual(result["same"]["trigger"], "same_catalogue")
            self.assertIsNone(result["lost"]["max_observed_ambiguity"])
            audit_in = Path(tmp) / "audit_in"
            audit_in.mkdir()
            (audit_in / "reference_review_plan.json").write_text(json.dumps({"samples": decisions}))
            audit_out = Path(tmp) / "audit_out"
            ledger, _ = build_cohort_audit(audit_in, audit_out)
            self.assertEqual(ledger["reference_review_plan"]["samples"], decisions)
            self.assertIn("2 selected, 1 deferred by budget", (audit_out / "metauq_report.html").read_text())
