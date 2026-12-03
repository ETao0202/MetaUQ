import json
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest

from src.metareconcile.reference_comparison import compare_references
from src.metauq_audit import build_cohort_audit


class TestReferenceComparison(unittest.TestCase):
    def setUp(self):
        temp = TemporaryDirectory()
        self.addCleanup(temp.cleanup)
        self.root = Path(temp.name)
        self.candidates = self.save("candidates.tsv", "accession\tstatus\na\tretained\nb\tpruned\n")
        self.full = self.save("full.tsv", "Genome\tsample Read Count\na\t8\nb\t2\n")
        self.pruned = self.save("pruned.tsv", "Genome\tsample Read Count\na\t9\n")

    def save(self, name, text):
        path = self.root / name
        path.write_text(text)
        return path

    def compare(self, truth=None):
        return compare_references("s", self.candidates, self.full, self.pruned, "db1", truth)

    def test_truth_separates_absent_assignment_from_loss_of_coverage(self):
        truth = self.save("truth.tsv", "sample_id\taccession\tstatus\ns\ta\tpresent\ns\tb\tabsent\n")
        summary, details = self.compare(truth)
        self.assertEqual(summary["first_observed_difference"], "competitive_mapping")
        self.assertEqual(summary["full_absent_share"], 0.2)
        self.assertEqual(summary["pruned_absent_share"], 0)
        self.assertEqual(summary["assigned_reads_delta"], -1)
        self.assertEqual(summary["pruned_detected_true_references"], 1)
        self.assertEqual(details[1]["pruning_status"], "pruned")

    def test_missing_truth_and_missing_profile_rows_are_distinct(self):
        summary, _ = self.compare()
        self.assertEqual(summary["truth_state"], "unavailable")
        self.assertIsNone(summary["full_absent_share"])
        self.pruned.write_text("Genome\tRead Count\n")
        with self.assertRaisesRegex(ValueError, "pruned CoverM rows differ"):
            self.compare()

    def test_all_pruned_is_explicit_and_fraction_has_no_denominator(self):
        self.candidates.write_text("accession\tstatus\na\tpruned\nb\tpruned\n")
        self.pruned.write_text("Genome\tRead Count\n")
        truth = self.save("truth.tsv", "sample_id\taccession\tstatus\ns\ta\tpresent\ns\tb\tabsent\n")
        summary, _ = self.compare(truth)
        self.assertEqual(summary["evidence_state"], "NO_RETAINED_REFERENCE")
        self.assertEqual(summary["pruned_detected_true_references"], 0)
        self.assertIsNone(summary["pruned_absent_share"])

    def test_audit_surfaces_changes_without_claiming_accuracy(self):
        summary, _ = self.compare()
        self.save("s_reference_comparison.json", json.dumps(summary))
        output = self.root / "audit"
        ledger, _ = build_cohort_audit(self.root, output)
        self.assertEqual(ledger["reference_comparisons"], [summary])
        report = (output / "metauq_report.html").read_text()
        self.assertIn("Competitive Mapping Reference Comparison", report)
        self.assertIn("<td>unavailable</td>", report)
        self.assertIn("<td>NA → NA</td>", report)
