"""Consistency checks for the public OSC record. Raw data stay on the cluster."""
import csv
import json
import math
import os
from pathlib import Path
import unittest

from scripts.osc.summarize_verification import HEADER, STATES
from src.metauq_registry import STEP_REGISTRY


ROOT = Path(__file__).resolve().parents[1] / "benchmark" / "paper_evidence"


def read(name):
    with (ROOT / f"osc_{name}.tsv").open(encoding="utf-8", newline="") as stream:
        return list(csv.DictReader(stream, delimiter="\t"))


class OscEvidence(unittest.TestCase):
    def test_case_counts_and_states(self):
        runs, steps = read("runs"), read("steps")
        count = {row["case"]: int(row["inputs"]) for row in runs}
        self.assertEqual(len(runs), len(count))
        self.assertEqual(set(count), {row["case"] for row in steps})
        self.assertEqual(tuple(steps[0]), HEADER)
        self.assertEqual(len(steps), len({(r["case"], r["step"]) for r in steps}))
        for run in runs:
            self.assertEqual((run["slurm_state"], run["slurm_exit"]), ("COMPLETED", "0:0"))
            self.assertEqual(run["other_attempts"], "0")
            self.assertGreater(int(run["tasks_completed"]) + int(run["tasks_cached"]), 0)
        for row in steps:
            self.assertEqual(sum(int(row[k]) for k in STATES), count[row["case"]])
            self.assertEqual(int(row["inputs"]), count[row["case"]])
            self.assertEqual((row["other_attempts"], row["failed"]), ("0", "0"))
            self.assertNotIn("/", row["processes"])
            if int(row["trace_only"]):
                self.assertGreater(int(row["completed"]) + int(row["cached"]), 0)

    def test_report_totals_match_final_traces(self):
        runs = read("runs")
        report = (ROOT.parents[1] / "docs" / "osc-verification.md").read_text(encoding="utf-8")
        completed = sum(int(row["tasks_completed"]) for row in runs)
        cached = sum(int(row["tasks_cached"]) for row in runs)
        for expected in (f"{len(runs)} non-stub cases", f"{completed} completed tasks",
                         f"{cached} cached tasks"):
            self.assertIn(f"**{expected}**", report)

    def test_report_step_coverage_includes_the_launcher_index_once(self):
        report = (ROOT.parents[1] / "docs" / "osc-verification.md").read_text(encoding="utf-8")
        registered = {item.step_id for item in STEP_REGISTRY}
        steps = read("steps")
        fresh = {r["step"] for r in steps if int(r["completed"])}
        observed = fresh | {r["step"] for r in steps if int(r["cached"])}
        self.assertNotIn("cohort_index", observed)
        observed.add("cohort_index")
        self.assertLessEqual(observed, registered)
        self.assertIn(f"**{len(observed)}/{len(registered)}**", report)
        self.assertIn(f"{100 * len(observed) / len(registered):.1f}%", report)
        self.assertIn(f"{len(fresh)} of the steps have at least one fresh completion", report)

    def test_benchmark_coverage_uses_scored_sample_bins(self):
        targets = {"metauq", "tofu_maapo", "metawrap", "nfcore_mag", "atlas"}
        with (ROOT / "mori_4way_per_bin.tsv").open(encoding="utf-8", newline="") as stream:
            mori = [r for r in csv.DictReader(stream, delimiter="\t") if r["sample"] != "nrmag_catalog"]
        with (ROOT / "atlas_mori_per_bin.tsv").open(encoding="utf-8", newline="") as stream:
            mori.extend(csv.DictReader(stream, delimiter="\t"))
        pdac = []
        for path in ROOT.glob("*_pdac6_per_bin.tsv"):
            with path.open(encoding="utf-8", newline="") as stream:
                pdac.extend(csv.DictReader(stream, delimiter="\t"))
        # Mori uses the project's old name, PDAC-6 uses the current one.
        for row in mori + pdac:
            if row["pipeline"] == "metaverity":
                row["pipeline"] = "metauq"
        for records, pipelines, n_samples in [(mori, targets, 2), (pdac, targets, 6)]:
            self.assertEqual({r["pipeline"] for r in records}, pipelines)
            samples = {r["sample"] for r in records}
            self.assertEqual(len(samples), n_samples)
            for pipeline in pipelines:
                self.assertEqual({r["sample"] for r in records if r["pipeline"] == pipeline}, samples)
            self.assertTrue(all(r["gunc_pass"] in ("True", "False") for r in records))
        scored = len({r["pipeline"] for r in mori}) + len({r["pipeline"] for r in pdac})
        report = (ROOT.parents[1] / "docs" / "osc-verification.md").read_text(encoding="utf-8")
        self.assertIn(f"**{scored}/{len(targets) * 2}**", report)

    def test_positive_and_negative_controls_are_separate(self):
        steps = {(r["case"], r["step"]): r for r in read("steps")}
        self.assertEqual(steps["dbAbsent", "quality_checkm2"]["missing_database"], "1")
        self.assertEqual(steps["dbPresent", "quality_checkm2"]["valid_product"], "1")
        self.assertEqual(steps["t17guard", "humann_profile"]["missing_database"], "1")
        self.assertEqual(steps["t17verified", "humann_profile"]["valid_product"], "1")
        self.assertEqual(steps["t19", "singlem_profile"]["valid_product"], "2")
        self.assertEqual(steps["yeast15", "annotate_eggnog"]["valid_product"], "1")
        self.assertIn("V1_COMEBIN_BIN", steps["t15pe", "binning_prok"]["processes"])

    def test_online_resume_does_not_count_cached_fetch_as_fresh(self):
        steps = {r["step"]: r for r in read("steps") if r["case"] == "t20"}
        fetch = steps["sra_fetch"]
        self.assertEqual((fetch["completed"], fetch["cached"], fetch["trace_only"]), ("0", "1", "1"))
        self.assertEqual(steps["export_bundle"]["valid_product"], "1")
        self.assertEqual(steps["export_bundle"]["completed"], "1")

    def test_tool_checks_keep_runtime_limits_distinct_from_success(self):
        rows = read("tool_checks")
        self.assertEqual(len(rows), len({r["job"] for r in rows}))
        self.assertEqual({r["tool"] for r in rows}, {"Hostile", "LorBin", "Racon", "CoPTR"})
        for row in rows:
            self.assertEqual((row["slurm_state"], row["slurm_exit"]), ("COMPLETED", "0:0"))
            self.assertRegex(row["log_sha256"], r"^[0-9a-f]{64}$")
            self.assertIn(row["scope"], {"runtime_guard", "software_test", "privacy_test",
                                         "numeric_simulation", "cli_only"})
        guards = {(r["tool"], r["observed"]) for r in rows if r["scope"] == "runtime_guard"}
        self.assertEqual(guards, {("CoPTR", "missing_tool"), ("CoPTR", "unsupported_cli")})
        self.assertIn(("CoPTR", "numeric_simulation"), {(r["tool"], r["scope"]) for r in rows})
        self.assertEqual({r["scope"] for r in rows if r["tool"] == "Racon"}, {"cli_only"})
        report = (ROOT.parents[1] / "docs" / "osc-verification.md").read_text(encoding="utf-8")
        for row in rows:
            self.assertIn(f"`{row['job']}`", report)

    def test_reporting_jobs_are_separate_from_scientific_endpoints(self):
        run = json.loads((ROOT / "osc_reporting_run.json").read_text(encoding="utf-8"))
        self.assertEqual(run["scope"], "reporting_software_only")
        jobs = {j["id"]: j for j in run["jobs"]}
        self.assertEqual(set(jobs), {"9395850", "9395855"})
        for j in jobs.values():
            self.assertEqual((j["state"], j["exit"]), ("COMPLETED", "0:0"))
        rows = read("reporting_checks")
        self.assertEqual({r["job"] for r in rows}, {"9395850"})
        before = {r["suite"]: r for r in rows if r["phase"] == "before"}
        after = {r["suite"]: r for r in rows if r["phase"] == "after"}
        self.assertEqual((len(rows), len(before), len(after)), (10, 3, 7))
        self.assertEqual(sum(int(r["test_methods"]) for r in after.values()), 56)
        for suite, r in before.items():
            self.assertEqual(r["test_methods"], after[suite]["test_methods"])
            self.assertEqual(r["result"], "fail")
            self.assertGreater(int(r["failure_events"]) + int(r["error_events"]), 0)
        for r in after.values():
            self.assertEqual((r["result"], r["failure_events"], r["error_events"]), ("pass", "0", "0"))
        checks = run["replayed_imports"]
        self.assertEqual(checks["job"], "9395855")
        for name, cells, values in (("archived_numeric", 20, 20), ("artificial", 4096, 2520)):
            case = checks[name]
            self.assertEqual(case["columns"] * case["rows"], cells)
            self.assertEqual((case["cells"], case["values"], case["entrypoints"]), (cells, values, 2))
        usage = run["accounting_recheck"]
        self.assertEqual(usage["slurm_allocations"]["9395850"],
                         {"state": jobs["9395850"]["state"], "exit_code": jobs["9395850"]["exit"]})
        self.assertEqual(usage["wall_seconds"], jobs["9395850"]["elapsed_seconds"])

    def test_reporting_recheck_keeps_expected_failures_separate(self):
        record = json.loads((ROOT / "osc_reporting_recheck.json").read_text(encoding="utf-8"))
        self.assertEqual(record["scope"], "reporting_software_only")
        job = record["job"]
        self.assertEqual((job["id"], job["state"], job["exit"]), ("9395869", "COMPLETED", "0:0"))
        self.assertEqual(record["unchanged_allocation_receipt"], "9395850")
        before, *after = record["suites"]
        self.assertEqual((before["phase"], before["suite"], before["exit_code"], before["result"]),
                         ("side_v1", "test_resource_receipt", 1, "FAILED (failures=4)"))
        suites = {row["suite"]: row["test_methods"] for row in after}
        self.assertEqual((len(after), len(suites), sum(suites.values())), (8, 8, 59))
        self.assertEqual(suites["test_resource_receipt"], before["test_methods"])
        self.assertEqual(suites["test_numeric_reports"], 1)
        for row in after:
            self.assertEqual((row["phase"], row["exit_code"], row["result"]), ("after", 0, "OK"))

    def test_public_checks(self):
        def scores(rows):
            result = {}
            for row in rows:
                key = (row["control"], row["check"])
                self.assertNotIn(key, result)
                observed, expected = row["observed"], row["expected"]
                self.assertTrue(observed and expected, key)
                if observed != expected:
                    self.assertTrue(math.isclose(float(observed), float(expected),
                                                 rel_tol=1e-8, abs_tol=1e-12), key)
                result[key] = expected
            return result

        recorded = scores(read("public_checks"))
        self.assertEqual(len(recorded), 20)
        # The runtime matrix supplies its own newly generated results.
        if fresh := os.getenv("METAVERITY_PUBLIC_CHECKS"):
            with Path(fresh).open(encoding="utf-8", newline="") as stream:
                current = scores(csv.DictReader(stream, delimiter="\t"))
            self.assertEqual(current, recorded)

    def test_database_fingerprints(self):
        checksums = read("database_checksums")
        self.assertEqual(len({r["resource"] for r in checksums}), 6)
        for row in checksums:
            self.assertRegex(row["sha256"], r"^[0-9a-f]{64}$")
