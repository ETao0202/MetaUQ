"""Exercise the public report interfaces on numbers only, without workflow execution."""
import csv
import hashlib
import json
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory
import unittest

ROOT = Path(__file__).resolve().parents[1]
HEADER = "log2(PTR):genome_id/sample_id"


def round_trip(content):
    """Check both entrypoints independently against the supplied numeric cells."""
    text = content.decode("utf-8-sig")
    header, *rows = csv.reader(text.splitlines())
    if header[0] != HEADER or len(set(header)) != len(header) or not rows:
        raise ValueError("Unexpected fixture")
    inputs = header[1:]
    if any(len(row) != len(header) for row in rows):
        raise ValueError("Ragged fixture")
    expected = {label: [(r[0], r[i]) for r in rows if r[i] not in {"", "NA", "NaN"}]
                for i, label in enumerate(inputs, 1)}
    check = unittest.TestCase()
    check.assertTrue(all(t.isascii() and t.isalnum() for t in inputs))
    samples = [dict(input_id=i, sample_id=i, source="short", domain="auto")
               for i in reversed(inputs)]
    plan = {"samples": samples, "execution": {"analyses": ["strains"]},
            "per_sample_plan": {i: {} for i in inputs}}
    with TemporaryDirectory() as tmp:
        source = Path(tmp) / "data.csv"
        source.write_bytes(content)
        root = Path(tmp)
        for entry in ("shell", "python"):
            out = root / entry
            out.mkdir()
            (out / "plan.json").write_text(json.dumps(plan), encoding="utf-8")
            cmd = ([str(ROOT / "scripts/metaverity"), "index", str(out)]
                   if entry == "shell" else
                   [sys.executable, "-m", "src.metauq_cli", "index", "--outdir", str(out)])
            subprocess.run([*cmd, "--coptr-csv", str(source)], cwd=ROOT,
                           text=True, capture_output=True, check=True, timeout=60)
            status = subprocess.run([str(ROOT / "scripts/metaverity"), "status", str(out)],
                                    cwd=ROOT, text=True, capture_output=True, check=True, timeout=60)
            data = json.loads((out / "cohort_index.json").read_text(encoding="utf-8"))
            check.assertEqual(set(data["samples"]), set(inputs))
            folder = out / "v1_strain_growth"
            check.assertEqual(len(list(folder.glob("*_coptr_import.tsv"))), len(inputs))
            check.assertFalse(list(folder.glob("*_coptr.tsv")))
            for label, cells in expected.items():
                table = folder / (label + "_coptr_import.tsv")
                with table.open(encoding="utf-8", newline="") as f:
                    parsed = csv.reader(f, delimiter="\t")
                    check.assertEqual(next(parsed), ["genome", "log2_ptr"])
                    check.assertEqual([tuple(r) for r in parsed], cells)
                receipt = json.loads(table.with_suffix(".json").read_text(encoding="utf-8"))
                check.assertEqual(receipt["rows"], len(cells))
                check.assertEqual(receipt["source_column"], label)
                check.assertEqual(receipt["source_sha256"], hashlib.sha256(content).hexdigest())
                check.assertEqual(receipt["table_sha256"], hashlib.sha256(table.read_bytes()).hexdigest())
                tools = data["samples"][label]["optional_tools"]
                state = "imported" if cells else "no_estimates"
                check.assertEqual(tools["CoPTR_import"]["state"], state)
                check.assertNotEqual(tools["CoPTR"]["state"], "completed")
                lines = [line for line in status.stdout.splitlines()
                         if line.startswith(label + "  ") and "CoPTR_import=" in line]
                check.assertEqual(len(lines), 1)
                check.assertIn("CoPTR_import=" + state, lines[0].split())
                check.assertNotIn("CoPTR=completed", lines[0].split())
    return {"columns": len(inputs), "rows": len(rows), "values": sum(map(len, expected.values())),
            "cells": len(rows) * len(inputs), "entrypoints": 2,
            "input_sha256": hashlib.sha256(content).hexdigest()}


def numeric_fixture():
    """Synthetic 64 by 64 matrix including missing values and a wholly empty column."""
    tokens = ("0", "NA", "1e-5", "-1.25", "NaN", "+.50", "", "1.")
    data = [[HEADER] + [f"id{j}" for j in range(64)]]
    for row in range(64):
        data.append([f"item{row}"] + [tokens[(row + j) % len(tokens)] for j in range(63)] + [""])
    return ("\ufeff" + "".join(",".join(r) + "\r\n" for r in data)).encode("utf-8")


class NumericReportTests(unittest.TestCase):
    def test_external_numeric_matrix_reaches_both_interfaces(self):
        result = round_trip(numeric_fixture())
        self.assertEqual((result["cells"], result["values"]), (4096, 2520))


if __name__ == "__main__":
    unittest.main()
