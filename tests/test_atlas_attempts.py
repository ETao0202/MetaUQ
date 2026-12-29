"""Check ATLAS Mori submission history separately from scored benchmark results."""

import csv
import hashlib
from datetime import datetime
from pathlib import Path
import unittest


EVIDENCE = Path(__file__).resolve().parents[1] / "benchmark" / "paper_evidence"
ATTEMPTS = EVIDENCE / "atlas_mori_attempts.tsv"
FAILED = {"9296416", "9296871", "9297292", "9298501", "9299421", "9300376", "9302720"}
CANCELLED = {"9297776", "9300901"}


def has_two_sample_result(row):
    return (row["slurm_state"] == "COMPLETED" and row["slurm_exit"] == "0:0"
            and row["scored_samples"] == "2" and row["score_table"].endswith(".tsv"))


class AtlasMoriAttempts(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        with ATTEMPTS.open(newline="", encoding="utf-8") as stream:
            cls.rows = list(csv.DictReader(stream, delimiter="\t"))

    def test_historical_allocations_are_preserved(self):
        # New submissions may be appended without replacing the original attempts.
        jobs = {row["job"]: row for row in self.rows}
        self.assertEqual(len(jobs), len(self.rows))
        for job in FAILED | CANCELLED:
            with self.subTest(job=job):
                row = jobs[job]
                expected = ("CANCELLED", "0:0") if job in CANCELLED else ("FAILED", "1:0")
                self.assertEqual((row["slurm_state"], row["slurm_exit"]), expected)
                self.assertEqual(row["benchmark_status"], "unscored")
                self.assertEqual((row["scored_samples"], row["score_table"]), ("NA", "NA"))

    def test_attempt_status_and_duration(self):
        for row in self.rows:
            with self.subTest(job=row["job"]):
                start = datetime.fromisoformat(row["start_utc"])
                end = datetime.fromisoformat(row["end_utc"])
                self.assertGreaterEqual(end, start)
                self.assertEqual((end - start).total_seconds(), int(row["elapsed_seconds"]))
                if has_two_sample_result(row):
                    self.assertEqual(row["benchmark_status"], "scored")
                    table = Path(row["score_table"])
                    self.assertEqual(table.name, row["score_table"])
                    self.assertEqual(table.suffix, ".tsv")
                    self.assertTrue((EVIDENCE / table).is_file())
                else:
                    self.assertEqual(row["benchmark_status"], "unscored")
                    self.assertEqual(row["score_table"], "NA")
                    self.assertIn(row["scored_samples"], ("NA", "1"))

    def test_final_scoring_receipt_and_counts(self):
        def table(name):
            with (EVIDENCE / f"atlas_mori_{name}.tsv").open(newline="", encoding="utf-8") as source:
                return list(csv.DictReader(source, delimiter="\t"))

        self.assertTrue(has_two_sample_result(next(r for r in self.rows if r["job"] == "9389295")))
        checks = {r["job"]: r for r in table("scoring")}
        for job in ("9389318", "9389972"):
            self.assertEqual(checks[job]["slurm_state"], "FAILED")
            self.assertEqual(checks[job]["summary_sha256"], "NA")
        final = checks["9389992"]
        self.assertEqual((final["slurm_state"], final["slurm_exit"]), ("COMPLETED", "0:0"))
        for name, key in [("per_bin", "per_bin_sha256"), ("combined_metrics", "summary_sha256")]:
            raw = (EVIDENCE / f"atlas_mori_{name}.tsv").read_bytes()
            self.assertEqual(hashlib.sha256(raw).hexdigest(), final[key])
        counts = {r["sample"]: int(r["bin_fastas"]) for r in table("retention")}
        self.assertEqual(counts, {"DRR466876_Cell": 39, "DRR466894_DNA": 39})
        for sample, count in counts.items():
            rows = [r for r in table("per_bin") if r["sample"] == sample]
            self.assertEqual(len(rows), count)
            self.assertEqual(len({r["bin_id"] for r in rows}), count)
            ref_ids = {r["skani_ref"] for r in rows if float(r["skani_ani"]) >= 99
                       and float(r["skani_align_ref"]) >= 85 and float(r["skani_align_query"]) >= 95}
            record = next(r for r in table("combined_metrics") if r["sample"] == sample)
            self.assertEqual(len(ref_ids), int(record["skani_rec_99_85_95"]))
            self.assertEqual(int(record["truth_genomes_total"]), 18)

    def test_successful_exit_alone_cannot_establish_a_score(self):
        complete = dict(slurm_state="COMPLETED", slurm_exit="0:0", scored_samples="2",
                        score_table="example.tsv")
        self.assertTrue(has_two_sample_result(complete))
        for change in ({"slurm_state": "CANCELLED"}, {"slurm_exit": "1:0"},
                       {"scored_samples": "NA"}, {"scored_samples": "1"},
                       {"score_table": "NA"}, {"score_table": "0"}):
            with self.subTest(change=change):
                self.assertFalse(has_two_sample_result({**complete, **change}))
