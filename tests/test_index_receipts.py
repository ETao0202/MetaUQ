"""The launcher writes the index outside the process trace. Require its own evidence."""
import unittest
from unittest.mock import patch

from scripts.osc import render_coverage as coverage


class IndexReceiptTests(unittest.TestCase):
    def setUp(self):
        self.runs = coverage.records("runs")
        self.receipts = coverage.records("index_receipts")

    def test_public_receipts_cover_each_case_including_shared_jobs(self):
        columns = (
            "case", "job", "plan_inputs", "index_inputs", "summary_rows",
            "plan_id_match", "input_sets_match", "stub_run", "plan_only", "index_md_nonempty",
        )
        self.assertEqual(len(self.receipts), 25)
        for row in self.receipts:
            self.assertEqual(tuple(row), columns)
        verified = coverage.validated_index_cases(self.runs, self.receipts[::-1])
        self.assertEqual(verified, {r["case"] for r in self.runs})
        self.assertEqual(len(verified), len(self.receipts))
        self.assertEqual(sum(int(r["index_inputs"]) for r in self.receipts), 39)
        launcher, = (r for r in coverage.records("coverage") if r["step"] == "cohort_index")
        self.assertEqual(launcher["evidence"], "launcher")
        self.assertEqual(int(launcher["cases_with_product"]), len(verified))

    def test_reject_missing_duplicate_or_unknown_cases(self):
        first, *others = self.receipts
        for rows in (others, [*self.receipts, first], [dict(first, case="unknown"), *others]):
            with self.subTest(cases=len(rows)), self.assertRaises(ValueError):
                coverage.validated_index_cases(self.runs, rows)
        with self.assertRaises(ValueError):
            coverage.validated_index_cases(self.runs + self.runs[:1], self.receipts)

    def test_reject_unmatched_jobs_counts_and_incomplete_indexes(self):
        first, *others = self.receipts
        for key, value in {
            "job": "0", "plan_inputs": "99", "index_inputs": "99", "summary_rows": "99",
            "plan_id_match": "0", "input_sets_match": "0", "stub_run": "1",
            "plan_only": "1", "index_md_nonempty": "0",
        }.items():
            with self.subTest(field=key), self.assertRaises(ValueError):
                coverage.validated_index_cases(self.runs, [{**first, key: value}, *others])

    def test_reject_unsuccessful_allocations(self):
        first, *others = self.runs
        for change in ({"slurm_state": "FAILED"}, {"slurm_exit": "1:0"}):
            with self.subTest(change=change), self.assertRaises(ValueError):
                coverage.validated_index_cases([{**first, **change}, *others], self.receipts)

    def test_matching_empty_or_malformed_counts_are_not_evidence(self):
        run = self.runs[0]
        receipt = next(r for r in self.receipts if r["case"] == run["case"])
        for size in ("0", "", "-1", "1.0"):
            invalid = dict(receipt, plan_inputs=size, index_inputs=size, summary_rows=size)
            with self.subTest(size=size), self.assertRaises(ValueError):
                coverage.validated_index_cases([dict(run, inputs=size)], [invalid])

    def test_renderer_cannot_infer_missing_receipt_from_run_count(self):
        read = coverage.records

        def incomplete(name):
            return self.receipts[1:] if name == "index_receipts" else read(name)

        with patch.object(coverage, "records", incomplete), self.assertRaises(ValueError):
            coverage.render()
