"""Ensure every documented CLI command works through both `scripts/metaverity` and `src.metauq_cli`."""
from __future__ import annotations

import re
import subprocess
import sys
import unittest
from pathlib import Path

from src.metauq_cli import build_parser

REPO = Path(__file__).resolve().parents[1]
WRAPPER = REPO / "scripts" / "metaverity"

NEXTFLOW_SHORTCUTS = {"auto", "index", "plan", "core", "run", "test", "tune", "export", "status", "install-path"}


def _cli_subcommands() -> set[str]:
    parser = build_parser()
    for action in parser._actions:
        if action.__class__.__name__ == "_SubParsersAction":
            return set(action.choices.keys())
    return set()


def _documented_commands() -> set[str]:
    found: set[str] = set()
    pattern = re.compile(r"(?:\./scripts/metaverity|(?<![\w/.-])metaverity)\s+([a-z][a-z0-9_-]*)")
    for doc in [REPO / "README.md", *sorted((REPO / "docs").glob("*.md"))]:
        text = doc.read_text(encoding="utf-8")
        for match in pattern.finditer(text):
            found.add(match.group(1))
    return found


class TestCliDocsParity(unittest.TestCase):
    def test_wrapper_supports_all_cli_subcommands(self) -> None:
        cmds = _cli_subcommands()
        self.assertIn("preflight-guard", cmds)
        self.assertIn("doctor", cmds)
        for cmd in sorted(cmds):
            proc = subprocess.run(
                [str(WRAPPER), cmd, "--help"],
                capture_output=True,
                text=True,
                check=False,
            )
            self.assertEqual(
                proc.returncode,
                0,
                msg=f"`scripts/metaverity {cmd} --help` failed ({proc.returncode}): {proc.stderr}",
            )

    def test_every_documented_command_runs_help(self) -> None:
        documented = _documented_commands()
        self.assertTrue(documented, "Expected to find documented metaverity commands")
        valid = _cli_subcommands() | NEXTFLOW_SHORTCUTS
        unknown = sorted(documented - valid)
        self.assertEqual(unknown, [], msg=f"Docs mention unsupported subcommands: {unknown}")
        for cmd in sorted(documented):
            proc = subprocess.run(
                [str(WRAPPER), cmd, "--help"],
                capture_output=True,
                text=True,
                check=False,
            )
            self.assertEqual(
                proc.returncode,
                0,
                msg=f"Documented command `metaverity {cmd} --help` failed: {proc.stderr}",
            )

    def test_no_html_emitted_by_qc_or_test_config(self) -> None:
        qc = (REPO / "nextflow" / "modules" / "qc_sra.nf").read_text(encoding="utf-8")
        self.assertNotIn("emit: html", qc)
        self.assertNotIn('path("multiqc_report.html")', qc)
        cfg = (REPO / "nextflow.config").read_text(encoding="utf-8")
        self.assertNotIn("execution_report.html", cfg)
        self.assertNotIn("execution_timeline.html", cfg)
        self.assertFalse((REPO / "scripts" / "metauq").exists())
        self.assertTrue((REPO / "scripts" / "metaverity").is_file())

    def test_doctor_status_and_direct_path_shortcut(self) -> None:
        import tempfile

        doc = subprocess.run([str(WRAPPER), "doctor"], capture_output=True, text=True, check=False)
        self.assertEqual(doc.returncode, 0, msg=doc.stderr)
        self.assertIn("Python", doc.stdout)
        self.assertIn("Container runtime", doc.stdout)

        with tempfile.TemporaryDirectory() as td:
            out = Path(td)
            (out / "cohort_summary.tsv").write_text(
                "sample_id\tsource\tqc\tassembly\tbinning\tquality\ttaxonomy\tabundance\tannotation\tmodels\tvirome\n"
                "S01\tpaired\tvalid_product\tvalid_product\tvalid_product\tvalid_product\tvalid_product\tvalid_product\tvalid_product\tmissing_database\tmeasured_zero\n",
                encoding="utf-8",
            )
            st = subprocess.run([str(WRAPPER), "status", str(out)], capture_output=True, text=True, check=False)
            self.assertEqual(st.returncode, 0, msg=st.stderr)
            self.assertIn("S01", st.stdout)
            self.assertIn("no_db", st.stdout)
            self.assertIn("OK", st.stdout)

            # Direct path shortcut: `metaverity <INPUT> <OUTDIR> --plan-only`
            reads = out / "in_reads"
            reads.mkdir()
            (reads / "S01_R1.fastq").write_text("@r1\nACGT\n+\nIIII\n", encoding="utf-8")
            (reads / "S01_R2.fastq").write_text("@r1\nACGT\n+\nIIII\n", encoding="utf-8")
            run_dir = out / "res"
            direct = subprocess.run(
                [str(WRAPPER), str(reads), str(run_dir), "--plan-only"],
                capture_output=True,
                text=True,
                check=False,
            )
            self.assertEqual(direct.returncode, 0, msg=direct.stderr + direct.stdout)
            self.assertTrue((run_dir / "plan.json").is_file())


if __name__ == "__main__":
    unittest.main()
