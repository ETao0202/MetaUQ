import json
import tempfile
import unittest
from pathlib import Path

from src.metauq_cli import build_parser
from src.metauq_guards import classify_evidence_state, validate_cohort_metadata


class TestMetaUQGuards(unittest.TestCase):
    def test_four_state_evidence_taxonomy(self) -> None:
        self.assertEqual(classify_evidence_state(False, True, 10.0, False), "compute_failed")
        self.assertEqual(classify_evidence_state(True, False, 10.0, False), "reference_absent")
        self.assertEqual(classify_evidence_state(True, True, 0.10, False), "insufficient_evidence")
        self.assertEqual(classify_evidence_state(True, True, 5.0, False), "not_detected")
        self.assertEqual(classify_evidence_state(True, True, 5.0, True), "detected")

    def test_blocks_subject_leakage_mixed_denominators_and_db_drift(self) -> None:
        rows = [
            {
                "sample_id": "S1",
                "subject_id": "P001",
                "split": "train",
                "abundance_denominator": "taxonomic_pct",
                "reference_version": "gtdb_r220",
            },
            {
                "sample_id": "S2",
                "subject_id": "P001",
                "split": "validation",
                "abundance_denominator": "sequence_pct",
                "reference_version": "gtdb_r214",
            },
        ]
        violations = validate_cohort_metadata(rows)
        checks = {v.check for v in violations}
        self.assertIn("subject_split_leakage", checks)
        self.assertIn("mixed_abundance_denominator", checks)
        self.assertIn("mixed_reference_version", checks)

    def test_clean_cohort_passes_with_zero_violations(self) -> None:
        rows = [
            {
                "sample_id": "S1",
                "subject_id": "P001",
                "split": "discovery",
                "abundance_denominator": "taxonomic_pct",
                "reference_version": "gtdb_r220",
            },
            {
                "sample_id": "S2",
                "subject_id": "P002",
                "split": "validation",
                "abundance_denominator": "taxonomic_pct",
                "reference_version": "gtdb_r220",
            },
        ]
        self.assertEqual(validate_cohort_metadata(rows), [])

    def test_audit_cli_blocks_corrupted_cohort_under_strict_guards(self) -> None:
        with tempfile.TemporaryDirectory() as td:
            root = Path(td)
            staged = root / "staged"
            out = root / "audit_out"
            staged.mkdir()
            manifest = root / "bad_manifest.tsv"
            manifest.write_text(
                "sample_id\tsubject_id\tsplit\tabundance_denominator\treference_version\n"
                "S1\tPATIENT_42\tdiscovery\ttaxonomic_pct\tgtdb_r220\n"
                "S2\tPATIENT_42\tvalidation\tsequence_pct\tgtdb_r214\n"
            )
            args = build_parser().parse_args(
                [
                    "audit",
                    "--input-dir",
                    str(staged),
                    "--output-dir",
                    str(out),
                    "--manifest",
                    str(manifest),
                    "--strict-guards",
                ]
            )
            with self.assertRaises(SystemExit):
                args.func(args)
            ledger = json.loads((out / "cohort_evidence_ledger.json").read_text())
            self.assertEqual(ledger["meta"]["guardrail_status"], "FAILED")
            self.assertEqual(len(ledger["guard_violations"]), 3)
            html_txt = (out / "metauq_report.html").read_text()
            self.assertIn("Scientific Integrity Guardrails BLOCKED", html_txt)


if __name__ == "__main__":
    unittest.main()
