"""Checks for the public, anonymized process and QC audit."""
from collections import Counter
import csv
import io
import json
from pathlib import Path
import subprocess
import sys
import tempfile
import textwrap
import unittest

from scripts.osc.audit_software import PUBLIC
from scripts.osc.render_coverage import EVIDENCE, ROOT, records, render
from src.metauq_registry import STEP_REGISTRY


class CoverageReport(unittest.TestCase):
    def test_software_inventory_has_one_entry_per_catalogue_row(self):
        sections = (ROOT / "docs/modules.md").read_text(encoding="utf-8").split(
            "## Import and clean reads", 1)[1].split("## Frequently used parameters", 1)[0]
        names = [line.split("|")[1].strip() for line in sections.splitlines()
                 if line.startswith("|") and line.split("|")[1].strip() not in {"Tool", "---"}]
        with (EVIDENCE / "software_evidence.tsv").open(encoding="utf-8", newline="") as stream:
            rows = list(csv.DictReader(stream, delimiter="\t"))
        catalogue = [r["tool"] for r in rows if r["inventory"] == "catalogue"]
        self.assertEqual(len(catalogue), len(names))
        self.assertEqual(len(set(r["tool"] for r in rows)), len(rows))
        for name in names:
            matches = [t for t in catalogue if name == t or name.startswith(t + " ")]
            self.assertEqual(len(matches), 1, name)
        self.assertEqual(Counter(r["evidence"] for r in rows),
                         {"fresh": 33, "cache": 7, "isolated": 6, "indirect": 2,
                          "unverified": 18, "ci": 2, "control": 4})
        processes = records("processes")
        for r in rows:
            self.assertTrue(r["limit"].strip())
            if r["evidence"] in ("fresh", "cache"):
                tasks = [t for t in processes if t["process"] == r["source"]]
                self.assertTrue(tasks, r["tool"])
                done = sum(int(t["completed"]) for t in tasks)
                self.assertEqual(done > 0, r["evidence"] == "fresh", r["tool"])
                if not done:
                    self.assertGreater(sum(int(t["cached"]) for t in tasks), 0, r["tool"])

    def test_public_controls_and_comparison_observations_stay_separate(self):
        controls = records("public_checks")
        with (EVIDENCE / "module_comparison_audit.tsv").open(encoding="utf-8", newline="") as stream:
            comparisons = list(csv.DictReader(stream, delimiter="\t"))
        self.assertEqual(len(comparisons), 4)
        self.assertEqual({row["stage"]: row["control"] for row in comparisons},
                         {"assembly": "MetaQUAST", "binning": "AMBER",
                          "profiling": "OPAL", "dereplication": "Galah"})
        for row in comparisons:
            checks = [c for c in controls if c["control"] == row["stage"]]
            self.assertEqual(len(checks), int(row["control_checks"]))
            self.assertEqual(sum(c["check"] == "html_files" for c in checks), 1)
            self.assertEqual(row["paired_scores"], "not_found")
            self.assertTrue(row["limitation"].strip())

    def test_process_counts_match_each_allocation_without_counting_aliases_twice(self):
        processes = records("processes")
        runs = records("runs")
        self.assertEqual(len(processes), len({(r["case"], r["process"]) for r in processes}))
        self.assertEqual({r["case"] for r in processes}, {r["case"] for r in runs})
        self.assertLessEqual({r["process"] for r in processes}, PUBLIC)
        for run in runs:
            subset = [r for r in processes if r["case"] == run["case"]]
            for kind in ("completed", "cached", "other_attempts"):
                column = "tasks_" + kind if kind != "other_attempts" else kind
                self.assertEqual(sum(int(r[kind]) for r in subset), int(run[column]))
        for step in records("steps"):
            spec = next(s for s in STEP_REGISTRY if s.step_id == step["step"])
            tasks = [r for r in processes if r["case"] == step["case"] and r["process"] in spec.process_names]
            self.assertEqual({r["process"] for r in tasks}, set(step["processes"].split(",")) - {"-"})
            for kind in ("completed", "cached", "other_attempts"):
                self.assertEqual(sum(int(r[kind]) for r in tasks), int(step[kind]))

    def test_coverage_matches_all_steps_and_marks_cache_only_data(self):
        table, document = render()
        self.assertEqual(table, (EVIDENCE / "osc_coverage.tsv").read_text())
        self.assertEqual(document, (ROOT / "docs" / "step-evidence.md").read_text())
        rows = list(csv.DictReader(io.StringIO(table), delimiter="\t"))
        self.assertEqual([r["step"] for r in rows], [s.step_id for s in STEP_REGISTRY])
        self.assertEqual(Counter(r["evidence"] for r in rows),
                         {"fresh": 25, "cached": 7, "unobserved": 6, "launcher": 1})
        for spec, row in zip(STEP_REGISTRY, rows):
            groups = [n for k in ("processes_with_fresh_tasks", "processes_cached_only", "processes_without_tasks")
                      for n in row[k].split(",") if n != "-"]
            self.assertCountEqual(groups, spec.process_names)

    def test_report_recheck_includes_all_paired_and_single_end_libraries(self):
        original = {r["case"]: r for r in records("qc_counts")}
        rerun = records("qc_recheck")
        self.assertCountEqual([r["case"] for r in rerun], original.keys())
        self.assertEqual(sum(int(r["multiqc_fastp_rows"]) for r in rerun), 15)
        self.assertEqual(sum(int(r["multiqc_fastqc_rows"]) for r in rerun), 26)
        for row in rerun:
            source = original[row["case"]]
            self.assertEqual((row["report_job"], row["source_job"]), ("9395345", source["job"]))
            self.assertEqual((row["multiqc_fastqc_agrees"], row["multiqc_fastp_agrees"]), ("1", "1"))
            self.assertEqual(row["multiqc_fastqc_rows"], source["fastqc_files"])
            self.assertEqual((row["extra_fastp_rows"], row["missing_fastp_rows"]), ("0", "0"))
            self.assertEqual(int(row["multiqc_fastp_rows"]),
                             int(source["paired_inputs"]) + int(source["single_inputs"]))
            for key in ("before", "after"):
                totals = [source[f"{layout}_fastp_{key}"] for layout in ("single", "paired")]
                self.assertEqual(sum(int(n) for n in totals if n != "NA"), int(row[f"multiqc_fastp_{key}"]))

    def test_common_input_qc_checks_do_not_erase_the_encoding_discrepancy(self):
        trials = records("qc_synthetic")
        self.assertEqual(len({r["input_sha256"] for r in trials}), 4)
        expected = {"uniform": (35, 48000, 48000), "anchor": (34.975, 47940, 47940),
                    "halves": (25, 24000, 24000), "ramp": (23.375, 30000, 12000)}
        self.assertCountEqual((r["case"] for r in trials), expected.keys())
        for r in trials:
            self.assertRegex(r["input_sha256"], r"^[0-9a-f]{64}$")
            for label in ("expected", "fastqc", "fastp", "multiqc"):
                self.assertEqual(r[label + "_records"], "800")
            mean, q20, q30 = expected[r["case"]]
            self.assertEqual((float(r["expected_mean_q"]), float(r["fastp_mean_q"])), (mean, mean))
            self.assertEqual((int(r["fastp_q20_bases"]), int(r["fastp_q30_bases"])), (q20, q30))
            self.assertAlmostEqual(float(r["fastqc_mean_q"]), 4 if r["case"] == "uniform" else mean)


class MultiQCGuard(unittest.TestCase):
    def setUp(self):
        temporary = tempfile.TemporaryDirectory()
        self.addCleanup(temporary.cleanup)
        self.root = Path(temporary.name)
        (self.root / "multiqc_data").mkdir()
        module = (ROOT / "nextflow/modules/qc_sra.nf").read_text()
        section = module.split("process V1_MULTIQC {", 1)[1].split("stub:", 1)[0]
        self.assertIn("--fn_as_s_name", section)
        self.assertIn("--fullnames", section)
        self.assertIn("--no-report", section)
        code = textwrap.dedent(section.split("<<'CHECK_REPORTS'\n")[1].split("CHECK_REPORTS")[0])
        self.script = self.root / "guard.py"
        self.script.write_text(code)
        self.expected = []
        for name, count in [("first_fastp.json", 9), ("second_fastp.json", 10)]:
            summary = {"before_filtering": {"total_reads": 10}, "after_filtering": {"total_reads": count}}
            (self.root / name).write_text(json.dumps({"summary": summary}))
            self.expected.append((name, repr(summary)))

    def validate(self, entries):
        with (self.root / "multiqc_data/multiqc_fastp.txt").open("w", newline="") as stream:
            writer = csv.writer(stream, delimiter="\t")
            writer.writerow(["Sample", "summary"])
            writer.writerows(entries)
        return subprocess.run([sys.executable, str(self.script)], cwd=self.root, capture_output=True)

    def test_missing_duplicate_or_swapped_reports_cannot_pass(self):
        a, b = self.expected
        ok = self.validate([b, a])
        self.assertEqual(ok.returncode, 0, ok.stderr)
        for rows in ([a], [a, a], [a, b, b], [(b[0], a[1]), (a[0], b[1])]):
            with self.subTest(rows=rows):
                bad = self.validate(rows)
                self.assertNotEqual(bad.returncode, 0)
                self.assertIn(b"MultiQC", bad.stderr)
