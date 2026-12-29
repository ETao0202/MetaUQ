"""Exercise the resource receipt CLI with synthetic Slurm accounting only."""
import json
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path


SCRIPT = Path(__file__).resolve().parents[1] / "benchmark/competitor_comparison/resource_receipt.py"
HEADER = "JobIDRaw|State|ExitCode|TotalCPU|MaxRSS"


class ResourceReceiptTests(unittest.TestCase):
    def collect(self, *rows, jobs="42", exit_code=0, header=HEADER, error=None):
        with tempfile.TemporaryDirectory() as directory:
            source = Path(directory) / "sacct.txt"
            output = Path(directory) / "receipt.json"
            source.write_text("\n".join((header, *rows)) + "\n")
            result = subprocess.run(
                [sys.executable, str(SCRIPT), "slurm", "--jobs", jobs,
                 "--sacct", str(source), "--wall-seconds", "20", "--exit-code", str(exit_code),
                 "--output", str(output)], capture_output=True, text=True,
            )
            if error is not None:
                self.assertEqual(result.returncode, 2, result.stderr)
                self.assertIn(error, result.stderr)
                self.assertFalse(output.exists())
                return
            self.assertEqual(result.returncode, 0, result.stderr)
            return json.loads(output.read_text())

    def test_allocation_status_keeps_cpu_and_rss_scopes(self):
        doc = self.collect(
            "42|COMPLETED|0:0|00:00:07.5|",
            "42.batch|COMPLETED|0:0|00:00:07.5|8K",
            "42.extern|COMPLETED|0:0|00:00:01|9M",
            "43_1|COMPLETED|0:0|00:00:02|4K",
            "44|RUNNING||00:00:01|",
            jobs="43_1,42",
        )
        self.assertEqual(doc["slurm_allocations"], {
            "42": {"state": "COMPLETED", "exit_code": "0:0"},
            "43_1": {"state": "COMPLETED", "exit_code": "0:0"},
        })
        self.assertEqual(doc["exit_code"], 0)
        self.assertEqual(doc["jobs"], ["42", "43_1"])
        self.assertEqual(doc["cpu_seconds"], 9.5)
        self.assertEqual(doc["peak_task_rss_bytes"], 8192)
        self.assertEqual(doc["wall_seconds"], 20)
        self.assertEqual(doc["resource_source"], "slurm-TotalCPU-MaxRSS")

    def test_legacy_export_keeps_missing_exit_code_unknown(self):
        header = "JobIDRaw|State|TotalCPU|MaxRSS"
        doc = self.collect("42|COMPLETED|00:00:02|4K", header=header)
        self.assertIsNone(doc["slurm_allocations"]["42"]["exit_code"])
        self.collect("42|FAILED|00:00:02|4K", header=header, error="allocation 42: FAILED")

    def test_failure_receipt_preserves_driver_and_scheduler_codes(self):
        doc = self.collect("42|CANCELLED by 123|0:9|00:00:02|4K", exit_code=7)
        self.assertEqual(doc["exit_code"], 7)
        self.assertEqual(doc["slurm_allocations"]["42"], {"state": "CANCELLED", "exit_code": "0:9"})

    def test_one_bad_allocation_prevents_success_receipt(self):
        for status in ("TIMEOUT|0:0", "FAILED|1:0", "COMPLETED|1:0", "COMPLETED|0:9"):
            with self.subTest(status=status):
                self.collect("42|COMPLETED|0:0|00:00:01|4K", f"43|{status}|00:00:02|4K",
                             jobs="42,43", error="exit code 0 disagrees with allocation 43")

    def test_incomplete_accounting_is_rejected_even_for_nonzero_driver(self):
        for state in ("SUSPENDED", "RUNNING", "UNKNOWN", "", "COMPLETED extra"):
            with self.subTest(state=state):
                self.collect(f"42|{state}|0:0|00:00:02|4K", exit_code=1, error="allocation state for 42")
        for code in ("", "1", "0:?", "-1:0"):
            with self.subTest(code=code):
                self.collect(f"42|FAILED|{code}|00:00:02|4K", exit_code=1, error="invalid Slurm ExitCode")

    def test_duplicate_headers_cannot_hide_a_failure(self):
        for label, first, second in (("State", "FAILED", "COMPLETED"), ("ExitCode", "1:0", "0:0")):
            with self.subTest(label=label):
                fields = HEADER.split("|")
                row = "42|COMPLETED|0:0|00:00:02|4K".split("|")
                pos = fields.index(label)
                fields.insert(pos, label)
                row[pos:pos+1] = [first, second]
                self.collect("|".join(row), header="|".join(fields), error="duplicate Slurm accounting column")

    def test_ragged_accounting_rows_are_rejected(self):
        for row in ("42|COMPLETED|0:0|00:00:02", "42|COMPLETED|0:0|00:00:02|4K|FAILED"):
            with self.subTest(row=row):
                self.collect(row, error="wrong Slurm accounting column count")

    def test_missing_or_duplicate_allocation_is_rejected(self):
        row = "42|COMPLETED|0:0|00:00:01|4K"
        self.collect(row, row, error="duplicate allocation 42")
        self.collect(row, jobs="42,43", error="missing Slurm allocations ['43']")


if __name__ == "__main__":
    unittest.main()
