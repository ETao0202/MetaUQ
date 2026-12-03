import json
import tempfile
import unittest
from pathlib import Path

from src.metauq_cli import build_parser
from src.metauq_verify import verify_stage_deliverable


class TestMetaUQVerify(unittest.TestCase):
    def test_rejects_missing_empty_and_bad_schema_files(self) -> None:
        with tempfile.TemporaryDirectory() as td:
            root = Path(td)
            self.assertFalse(verify_stage_deliverable("assembly", root / "nope.fa", "fasta").passed)

            empty = root / "empty.tsv"
            empty.write_text("")
            r_emp = verify_stage_deliverable("sylph", empty, "tsv", required_cols=["Genome_file"])
            self.assertFalse(r_emp.passed)
            self.assertEqual(r_emp.reason, "empty_file")

            bad_cols = root / "bad.tsv"
            bad_cols.write_text("col_a\tcol_b\n1\t2\n")
            r_col = verify_stage_deliverable("binning", bad_cols, "tsv", required_cols=["contig_id", "bin_id"])
            self.assertFalse(r_col.passed)
            self.assertIn("missing_columns", r_col.reason)

    def test_accepts_valid_fasta_tsv_dir_and_emits_receipt(self) -> None:
        with tempfile.TemporaryDirectory() as td:
            root = Path(td)
            fa = root / "contigs.fa"
            fa.write_text(">c1\nACGT\n>c2\nTGCA\n")
            receipt = root / "assembly.verified.json"

            args = build_parser().parse_args(
                [
                    "verify-stage",
                    "--stage",
                    "megahit_assembly",
                    "--path",
                    str(fa),
                    "--kind",
                    "fasta",
                    "--min-records",
                    "2",
                    "--receipt",
                    str(receipt),
                ]
            )
            args.func(args)
            data = json.loads(receipt.read_text())
            self.assertTrue(data["passed"])
            self.assertEqual(data["record_count"], 2)
            self.assertEqual(len(data["sha256"]), 64)

            bdir = root / "bins"
            bdir.mkdir()
            (bdir / "bin.1.fa").write_text(">c1\nACGT\n")
            self.assertTrue(verify_stage_deliverable("semibin2", bdir, "dir", min_records=1).passed)


if __name__ == "__main__":
    unittest.main()
