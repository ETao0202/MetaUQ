"""Minimal text fixtures for paired HUMAnN reports. No external tools required."""
from pathlib import Path
import tempfile
import unittest

from src.metauq_index import evaluate_cohort_index


class HumannIndexTests(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.out = Path(tmp.name)
        root = self.out / "v1_humann"
        root.mkdir()
        self.pathways = root / "S_pathabundance.tsv"
        self.families = root / "S_genefamilies.tsv"
        self.pathways.write_text("# Pathway\tS_Abundance\nitem1\t0\n", encoding="utf-8")
        self.families.write_text("# Gene Family\tS_Abundance-RPKs\nitem2\t1.5\n", encoding="utf-8")

    def check_step(self, expected, **overrides):
        step = {"status": "scheduled", **overrides}
        plan = {
            "samples": [{"input_id": "S", "sample_id": "S", "source": "short", "domain": "auto"}],
            "per_sample_plan": {"S": {"humann_profile": step}},
        }
        index = evaluate_cohort_index(self.out, plan)
        report = index["samples"]["S"]["steps"]["humann_profile"]
        self.assertEqual(report["state"], expected, report)
        self.assertEqual("short:humann_profile" in index["verified_routes_summary"], expected == "valid_product")
        return report

    def test_hash_headers_and_one_data_row_per_report(self):
        report = self.check_step("valid_product")
        self.assertCountEqual(report["files"], [str(self.pathways.resolve()), str(self.families.resolve())])

    def test_both_reports_must_belong_to_the_same_input(self):
        for path in (self.pathways, self.families):
            with self.subTest(name=path.name):
                other = path.rename(path.with_name("S2" + path.name[1:]))
                self.assertIn(path.name, self.check_step("failed")["reason"])
                other.rename(path)

    def test_header_only_empty_malformed_and_unreadable_tables_fail(self):
        for path in (self.pathways, self.families):
            original = path.read_bytes()
            header = original.splitlines(keepends=True)[0]
            for bad in (b"", header, header + b"# note\n", header[2:] + b"x\t3\n",
                        header + b"x\n", header + b"x\t\n", original + b"y\t\xff\n"):
                with self.subTest(name=path.name, contents=bad):
                    path.write_bytes(bad)
                    self.assertIn(path.name, self.check_step("failed")["reason"])
            path.write_bytes(original)

    def test_success_trace_cannot_rescue_a_partial_pair(self):
        trace = self.out / "pipeline_info" / "execution_trace.tsv"
        trace.parent.mkdir()
        trace.write_text("name\tstatus\texit\nWF:V1_HUMANN_PROFILE (S)\tCOMPLETED\t0\n")
        self.families.unlink()
        self.check_step("failed")
        self.pathways.unlink()
        self.check_step("missing_input")

    def test_unscheduled_reports_do_not_certify_a_route(self):
        self.check_step("missing_database", status="missing_database", reason="database unavailable")
        self.check_step("valid_no_hit", status="skipped_by_user")
