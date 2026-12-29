"""Cross-check archived per-case QC counts. Use only invented counts in fixtures."""
import csv
import shutil
import json
from pathlib import Path
import tempfile
import unittest
import zipfile

from scripts.osc.audit_qc_counts import FIELDS, _count, audit_case, identity_rows


EVIDENCE = Path(__file__).resolve().parents[1] / "benchmark" / "paper_evidence"


def read_tsv(filename):
    with (EVIDENCE / filename).open(encoding="utf-8", newline="") as f:
        return list(csv.DictReader(f, delimiter="\t"))


class CountsTest(unittest.TestCase):
    def setUp(self):
        t = tempfile.TemporaryDirectory()
        self.addCleanup(t.cleanup)
        self.root = Path(t.name)
        self.qc = self.root / "v1_qc"
        self.reports = self.qc / "multiqc/multiqc_data"
        self.reports.mkdir(parents=True)
        for part in ("fastp", "fastqc"):
            (self.qc / part).mkdir()
        self.run = {"case": "demo", "job": "1"}
        self.step = {"valid_product": 3, "completed": 3, "cached": 3}
        names = ["lib", "lib2"]
        self.fastp = []
        (self.root / "pipeline_info").mkdir()
        self.trace = self.root / "pipeline_info/execution_trace.tsv"
        with self.trace.open("w") as f:
            print("name\tstatus\texit", file=f)
            for name in names:
                print(f"V1_FASTQC ({name})\tCACHED\t0", file=f)
                print(f"V1_FASTP_TRIM ({name})\tCOMPLETED\t0", file=f)
                for mate in (1, 2):
                    p = self.qc / "fastqc" / f"{name}_R{mate}_fastqc.zip"
                    with zipfile.ZipFile(p, "w") as archive:
                        archive.writestr("fixture/fastqc_data.txt", "Total Sequences\t10\n>>END_MODULE\n")
            print("V1_FASTP_SE (other)\tCACHED\t-", file=f)
            print("V1_MULTIQC\tCOMPLETED\t0", file=f)
        for name in names + ["other"]:
            before = {"total_reads": 20}
            if name in names:
                before["read2_mean_length"] = 1
            summary = {"before_filtering": before, "after_filtering": {"total_reads": 0}}
            self.fastp.append(summary)
            (self.qc / "fastp" / f"{name}_fastp.json").write_text(json.dumps({"summary": summary}))
        (self.reports / "multiqc_fastqc.txt").write_text("Total Sequences\n" + "10.0\n" * 4)

    def check_case(self, summaries):
        text = "summary\n" + "".join(str(summary) + "\n" for summary in summaries)
        (self.reports / "multiqc_fastp.txt").write_text(text)
        return audit_case(self.root, self.run, self.step)

    def test_same_stage_only_keeps_zeroes_and_repeated_counts(self):
        row = self.check_case(reversed(self.fastp))
        self.assertNotIn("lib", str(row))
        self.assertEqual(row["fastqc_raw_reads"], row["paired_fastp_before"])
        self.assertEqual((row["paired_inputs"], row["paired_counts_matched"]), (2, 2))
        self.assertEqual((row["single_fastp_before"], row["single_fastp_after"]), (20, 0))
        self.assertEqual(row["multiqc_fastp_before"], 60)
        self.assertEqual((row["paired_fastp_after"], row["multiqc_fastp_after"]), (0, 0))
        self.assertEqual((row["multiqc_fastp_agrees"], row["multiqc_fastqc_agrees"]), (1, 1))

    def test_same_totals_different_layout_and_dropped_rows_remain_visible(self):
        row = self.check_case(self.fastp[:1] + self.fastp[2:] * 2)
        self.assertEqual(row["multiqc_fastp_before"], 60)
        self.assertEqual((row["missing_fastp_rows"], row["extra_fastp_rows"]), (1, 1))
        self.assertEqual(row["multiqc_fastp_agrees"], 0)
        row = self.check_case(self.fastp[1:])
        self.assertEqual((row["missing_fastp_rows"], row["extra_fastp_rows"]), (1, 0))

    def test_identity_requires_a_fresh_task_and_one_row_per_staged_name(self):
        dest = self.root / "inputs"
        dest.mkdir()
        trace = self.root / "recheck.tsv"
        trace.write_text("name\tstatus\texit\nV1_MULTIQC (cohort_multiqc)\tCOMPLETED\t0\n")
        for module in ("fastp", "fastqc"):
            reports = sorted((self.qc / module).iterdir())
            tsv = self.reports / f"multiqc_{module}.txt"
            with tsv.open("w") as stream:
                print("Sample", "summary" if module == "fastp" else "Total Sequences",
                      sep="\t", file=stream)
                for report in reports:
                    shutil.copy(report, dest / report.name)
                    value = json.loads(report.read_text())["summary"] if module == "fastp" else 10
                    print(report.name, value, sep="\t", file=stream)
        summary = dict(self.run, fastqc_files=4, paired_inputs=2, single_inputs=1)

        def receipts():
            return list(identity_rows(self.root, summary, "12"))

        self.assertEqual(len(receipts()), 7)
        original = tsv.read_text()
        # Two equal totals can hide a duplicate or a renamed report.
        for changed in (original.replace(reports[0].name, reports[1].name),
                        original.replace(reports[0].name, "unknown"),
                        original.replace("10", "9", 1)):
            tsv.write_text(changed)
            with self.assertRaises(ValueError):
                receipts()
        tsv.write_text(original)
        trace.write_text(trace.read_text().replace("COMPLETED", "CACHED"))
        with self.assertRaisesRegex(ValueError, "successful"):
            receipts()


    def test_malformed_counts_or_failed_task_do_not_pass(self):
        for value in (-1, "1.1", "nan", "inf", ""):
            with self.subTest(count=value), self.assertRaises(ValueError):
                _count(value)
        self.trace.write_text(self.trace.read_text().replace("COMPLETED", "FAILED"))
        with self.assertRaisesRegex(ValueError, "Unsuccessful QC task"):
            self.check_case(self.fastp)


class PublishedCountsTest(unittest.TestCase):
    def test_receipts_reconcile_every_corrected_row(self):
        rows = read_tsv("osc_qc_identity.tsv")
        jobs = read_tsv("osc_audit_jobs.tsv")
        self.assertEqual({r["job"] for r in jobs},
                         {"9395294", "9395334", "9395345", "9395346", "9395455"})
        self.assertTrue(all((r["state"], r["exit"]) == ("COMPLETED", "0:0") for r in jobs))
        self.assertEqual(len(rows), 41)
        self.assertTrue(all((r["status"], r["exit"], r["name_matched"], r["counts_matched"])
                            == ("COMPLETED", "0", "1", "1") for r in rows))
        totals = read_tsv("osc_qc_recheck.tsv")
        self.assertEqual({r["case"] for r in totals}, {r["case"] for r in rows})
        for total in totals:
            subset = [r for r in rows if r["case"] == total["case"]]
            self.assertTrue(all((r["source_job"], r["report_job"]) ==
                                (total["source_job"], total["report_job"]) for r in subset))
            self.assertEqual({r["module"] for r in subset}, {"fastp", "fastqc"})
            for module in ("fastp", "fastqc"):
                group = [r for r in subset if r["module"] == module]
                n = int(total[f"multiqc_{module}_rows"])
                self.assertEqual(sorted(int(r["ordinal"]) for r in group), list(range(1, n+1)))
                if module == "fastp":
                    for k in ("before", "after"):
                        self.assertEqual(sum(int(r[k]) for r in group), int(total[f"multiqc_fastp_{k}"]))
                else:
                    self.assertTrue(all(r["after"] == "NA" for r in group))
                    self.assertEqual(sum(int(r["before"]) for r in group),
                                     sum(int(r["before"]) for r in subset if r["layout"] == "paired"))

    def test_snapshot_matches_trace_and_reports_the_missing_row(self):
        rows = read_tsv("osc_qc_counts.tsv")
        self.assertEqual(tuple(rows[0]), FIELDS)
        steps = {r["case"]: r for r in read_tsv("osc_steps.tsv") if r["step"] == "qc_short"}
        jobs = {r["case"]: r["job"] for r in read_tsv("osc_runs.tsv")}
        self.assertCountEqual([r["case"] for r in rows], list(steps))
        for r in rows:
            s = steps[r["case"]]
            self.assertEqual(r["job"], jobs[r["case"]])
            for key in ("completed", "cached"):
                self.assertEqual(r[f"{key}_tasks"], s[key])
            self.assertEqual(int(r["paired_inputs"]) + int(r["single_inputs"]), int(s["valid_product"]))
            self.assertEqual(r["paired_counts_matched"], r["paired_inputs"])
            self.assertEqual(r["fastqc_raw_reads"], r["paired_fastp_before"])
            self.assertEqual(r["multiqc_fastqc_agrees"], "1")
            for layout in ("paired", "single"):
                if int(r[f"{layout}_inputs"]):
                    self.assertLessEqual(int(r[f"{layout}_fastp_after"]), int(r[f"{layout}_fastp_before"]))
                else:
                    self.assertEqual((r[f"{layout}_fastp_before"], r[f"{layout}_fastp_after"]), ("NA", "NA"))
        self.assertEqual(sum(int(r["paired_inputs"]) for r in rows), 13)
        self.assertEqual(sum(int(r["single_inputs"]) for r in rows), 2)
        issues = [r for r in rows if r["multiqc_fastp_agrees"] != "1"]
        self.assertEqual([r["case"] for r in issues], ["t03"])
        gap, = issues
        self.assertEqual((gap["missing_fastp_rows"], gap["extra_fastp_rows"]), ("1", "0"))
        self.assertEqual((gap["paired_fastp_before"], gap["paired_fastp_after"]), ("60000", "59996"))
        self.assertEqual(gap["multiqc_fastp_before"], gap["single_fastp_before"])
        self.assertEqual(gap["multiqc_fastp_after"], gap["single_fastp_after"])
