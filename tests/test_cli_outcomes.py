"""Verify CLI output and exit codes using a mocked launcher, without running Nextflow."""
import io
import unittest
from contextlib import redirect_stderr, redirect_stdout
from pathlib import Path
from unittest.mock import patch

from src import metauq_cli as cli


class TestAutoOutcomes(unittest.TestCase):
    def setUp(self):
        self.stdout = io.StringIO()
        self.stderr = io.StringIO()
        launcher = patch.object(cli, "launch_unified_auto")
        self.launch = launcher.start()
        self.addCleanup(launcher.stop)
        self.launch.return_value = (0, {"plan": {"plan_id": "1234567890abcdef", "samples": [{}, {}]}})

    def invoke(self, *options):
        args = cli.build_parser().parse_args(["auto", "placeholder", *options])
        with redirect_stdout(self.stdout), redirect_stderr(self.stderr):
            args.func(args)

    def test_plan_only_points_to_plan_without_claiming_execution(self):
        self.invoke("output", "--plan-only")
        self.assertTrue(self.launch.call_args.kwargs["plan_only"])
        self.assertEqual(self.stdout.getvalue(),
                         "MetaVerity plan written (plan=1234567890ab, samples=2) -> output/plan.json\n")
        self.assertEqual(self.stderr.getvalue(), "")

    def test_completed_run_retains_existing_output_format(self):
        self.invoke("-o", "other output")
        self.assertEqual(self.launch.call_args.args, ("placeholder", Path("other output")))
        self.assertEqual(self.stdout.getvalue(),
                         "MetaVerity complete (plan=1234567890ab, samples=2) -> other output/cohort_summary.tsv\n")
        self.assertEqual(self.stderr.getvalue(), "")

    def test_stub_is_identified_as_a_stub(self):
        self.invoke("--stub-run")
        self.assertIn("stub run complete", self.stdout.getvalue())
        self.assertIn("metaverity_results/cohort_summary.tsv", self.stdout.getvalue())

    def test_failure_keeps_exit_code_and_does_not_require_a_plan(self):
        self.launch.return_value = (23, {})
        with self.assertRaises(SystemExit) as error:
            self.invoke("output")
        self.assertEqual(error.exception.code, 23)
        self.assertEqual(self.stdout.getvalue(), "")
        self.assertIn("failed (Nextflow exit code 23)", self.stderr.getvalue())
        self.assertIn("output", self.stderr.getvalue())

    def test_runtime_errors_exit_cleanly(self):
        for error, expected in (
            (RuntimeError("No container runtime found in PATH."), "No container runtime"),
            (FileNotFoundError(2, "No such file or directory", "nextflow"), "Nextflow"),
        ):
            with self.subTest(error=error):
                self.launch.side_effect = error
                with self.assertRaises(SystemExit) as caught:
                    self.invoke()
                self.assertIn("[AUTO RUNTIME ERROR]", str(caught.exception))
                self.assertIn(expected, str(caught.exception))
                self.assertEqual(self.stdout.getvalue(), "")

    def test_input_errors_keep_their_existing_prefix(self):
        for error in (ValueError("invalid option"), FileNotFoundError(2, "missing", "input.csv")):
            with self.subTest(error=error):
                self.launch.side_effect = error
                with self.assertRaises(SystemExit) as caught:
                    self.invoke("--plan-only")
                self.assertEqual(str(caught.exception), f"[AUTO INPUT ERROR] {error}")
                self.assertEqual(self.stdout.getvalue(), "")


if __name__ == "__main__":
    unittest.main()
