"""External CSV round trips use numbers only and never mark native work as successful."""
import csv
from hashlib import sha256
import json
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory
import unittest
from unittest.mock import patch

from src.metauq_coptr import HEADER, import_matrix
from src.metauq_index import evaluate_cohort_index

ROOT = Path(__file__).resolve().parents[1]


class TestCoPTRImport(unittest.TestCase):
    def setUp(self):
        temp = TemporaryDirectory()
        self.addCleanup(temp.cleanup)
        self.out = Path(temp.name)
        self.src = self.out / "numeric.csv"
        self.folder = self.out / "v1_strain_growth"
        self.samples = [{"input_id": iid, "sample_id": sid, "source": "short", "domain": "auto"}
                        for iid, sid in [("A", "one"), ("AB", "two"), ("ABC", "two")]]
        self.plan = {"samples": self.samples, "execution": {"analyses": ["strains"]},
                     "per_sample_plan": {s["input_id"]: {} for s in self.samples}}
        self.save()

    def save(self):
        (self.out / "plan.json").write_text(json.dumps(self.plan), encoding="utf-8")

    def source(self, text):
        self.src.write_text(text, encoding="utf-8")

    def test_command_line_reorders_columns_preserves_zero_and_missing(self):
        self.source(f"\ufeff{HEADER},ABC,one,AB\r\ng1,,0,0.35\r\ng2,NaN,-0.23,NA\r\n")
        for command in ([str(ROOT / "scripts/metaverity"), "index", str(self.out)],
                        [sys.executable, "-m", "src.metauq_cli", "index", "--outdir", str(self.out)]):
            result = subprocess.run([*command, "--coptr-csv", str(self.src)], cwd=ROOT,
                                    capture_output=True, text=True, check=True)
            self.assertIn("ABC no_estimates", result.stdout)
        data = json.loads((self.out / "cohort_index.json").read_text())
        self.assertIn("files only (no workflow trace)", (self.out / "INDEX.md").read_text())
        for iid, values in [("A", ["0", "-0.23"]), ("AB", ["0.35"]), ("ABC", [])]:
            table = self.folder / f"{iid}_coptr_import.tsv"
            info = json.loads(table.with_suffix(".json").read_text())
            self.assertEqual(info["source_sha256"], sha256(self.src.read_bytes()).hexdigest())
            self.assertEqual(info["table_sha256"], sha256(table.read_bytes()).hexdigest())
            with table.open(newline="") as handle:
                self.assertEqual([r["log2_ptr"] for r in csv.DictReader(handle, delimiter="\t")], values)
            tools = data["samples"][iid]["optional_tools"]
            self.assertEqual(tools["CoPTR_import"]["state"], "imported" if values else "no_estimates")
            self.assertNotEqual(tools["CoPTR"]["state"], "completed")
            self.assertFalse((self.folder / f"{iid}_coptr.tsv").exists())

    def test_unknown_duplicate_ambiguous_and_malformed_inputs_leave_nothing(self):
        for text in ["other,A\ng,1", f"{HEADER},bad\ng,1", f"{HEADER},two\ng,1",
                     f"{HEADER},A,one\ng,0,1", f"{HEADER},one,one\ng,1,1",
                     f"{HEADER},A\ng,1\ng,2", f"{HEADER},A\ng,1\nh,+inf",
                     f"{HEADER},A\nx,1,2", f"{HEADER},A\n,1", f"{HEADER},A\ng,abc"]:
            with self.subTest(text=text):
                self.source(text)
                with self.assertRaises(ValueError):
                    import_matrix(self.out, self.src)
                self.assertFalse(self.folder.exists())

    def test_rejects_nonportable_numbers_before_publishing_any_column(self):
        for value in ("1_024", "１２.３", "1e999"):
            with self.subTest(value=value):
                self.source(f"{HEADER},A,AB\nfirst,0,1\nsecond,2,{value}\n")
                with self.assertRaisesRegex(ValueError, "line 3, column 3"):
                    import_matrix(self.out, self.src)
                self.assertFalse(self.folder.exists())

    def test_preserves_signed_decimal_and_exponent_notation(self):
        self.source(f"{HEADER},A\nfirst, +.5 \nsecond,-2.E-3\nthird,1e+6\n")
        import_matrix(self.out, self.src)
        table = self.folder / "A_coptr_import.tsv"
        self.assertEqual(table.read_text(encoding="utf-8"),
                         "genome\tlog2_ptr\nfirst\t+.5\nsecond\t-2.E-3\nthird\t1e+6\n")

    def test_existing_results_survive_conflicting_import(self):
        self.source(f"{HEADER},A\ng,1")
        import_matrix(self.out, self.src)
        before = {p.name: p.read_bytes() for p in self.folder.iterdir()}
        self.source(f"{HEADER},AB,A\ng,8,2")
        with self.assertRaisesRegex(ValueError, "Conflicting"):
            import_matrix(self.out, self.src)
        self.assertEqual({p.name: p.read_bytes() for p in self.folder.iterdir()}, before)

    def test_changed_table_is_not_reported_as_imported(self):
        self.source(f"{HEADER},A\ng,1")
        import_matrix(self.out, self.src)
        (self.folder / "A_coptr_import.tsv").write_text("genome\tlog2_ptr\ng\t0.4\n")
        tools = evaluate_cohort_index(self.out)["samples"]["A"]["optional_tools"]
        self.assertEqual(tools["CoPTR_import"]["state"], "invalid_product")

    def test_failed_publish_rolls_back(self):
        self.source(f"{HEADER},A\ng,1")
        import os
        original = os.link

        def fail_second(source, dest):
            if dest.suffix == ".json":
                raise OSError("write failure")
            original(source, dest)

        with patch("src.metauq_coptr.os.link", side_effect=fail_second), self.assertRaises(OSError):
            import_matrix(self.out, self.src)
        self.assertEqual(list(self.folder.iterdir()), [])

    def test_stub_and_unsafe_ids_rejected(self):
        self.source(f"{HEADER},A\ng,1")
        self.plan["execution"]["stub_run"] = True
        self.save()
        with self.assertRaises(ValueError):
            import_matrix(self.out, self.src)
        self.plan["execution"]["stub_run"] = False
        self.samples[0]["input_id"] = "../outside"
        self.save()
        with self.assertRaises(ValueError):
            import_matrix(self.out, self.src)
