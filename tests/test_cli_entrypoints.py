"""Keep the Python package and Nextflow task entry points compatible."""
import json
import os
import shutil
from pathlib import Path
import re
import subprocess
import tempfile
import unittest

from src.metauq_cli import build_parser


ROOT = Path(__file__).resolve().parents[1]
MODULE = ROOT / "nextflow/modules/metauq/metauq_modules.nf"


class CliEntrypointTests(unittest.TestCase):
    def test_package_exports_both_names(self):
        # The CLI supports Python 3.10, where tomllib is not yet available.
        section = (ROOT / "pyproject.toml").read_text().split("[project.scripts]", 1)[1]
        scripts = dict(re.findall(r'^(\w+)\s*=\s*"([^"]+)"', section.split("[", 1)[0], re.M))
        for name in ("metaverity", "metauq"):
            self.assertEqual(scripts.get(name), "src.metauq_cli:main")

    def test_nextflow_commands_are_registered(self):
        parser = build_parser()
        choices = next(action.choices for action in parser._actions if action.dest == "command")
        commands = set()
        for path in [ROOT / "main.nf", *(ROOT / "nextflow").rglob("*.nf")]:
            content = path.read_text()
            self.assertNotRegex(content, r"(?m)^\s*metauq\s+", str(path))
            commands.update(re.findall(r"\$\{metaverityCli\(\)\}\s+([\w-]+)", content))
        self.assertTrue({"audit", "compare-references", "verify-stage"} <= commands)
        self.assertFalse(commands - set(choices), commands - set(choices))

    def test_task_resolves_the_cli_on_its_own_path(self):
        # Exercise the shell expression emitted by Nextflow with no host CLI on PATH.
        resolver = re.search(r"def metaverityCli\(\)\s*\{\s*return '([^']+)'", MODULE.read_text())
        self.assertIsNotNone(resolver)
        for names, expected in [
            (("metaverity",), "metaverity"),
            (("metauq",), "metauq"),
            (("metaverity", "metauq"), "metaverity"),
        ]:
            with self.subTest(names=names), tempfile.TemporaryDirectory(prefix="cli path ") as tmp:
                for name in names:
                    cmd = Path(tmp) / name
                    cmd.write_text(f'#!/bin/sh\necho "{name} $1"\nexit 23\n')
                    cmd.chmod(0o755)
                result = subprocess.run(
                    ["/bin/bash", "-eu", "-c", resolver[1] + " verify-stage"],
                    env={**os.environ, "PATH": tmp}, capture_output=True, text=True,
                )
                self.assertEqual(result.returncode, 23, result.stderr)
                self.assertEqual(result.stdout, f"{expected} verify-stage\n")


class LauncherPathTests(unittest.TestCase):
    """Use isolated local files only. Never submit a job or fetch a database."""

    def setUp(self):
        tmp = tempfile.TemporaryDirectory(prefix="launcher paths ")
        self.addCleanup(tmp.cleanup)
        self.root = Path(tmp.name).resolve()
        self.scripts = self.root / "scripts"
        self.scripts.mkdir()
        self.env = {"HOME": str(self.root), "PATH": f"{self.scripts}:{os.environ['PATH']}"}

    def run_script(self, path, *args, **settings):
        return subprocess.run(
            ["bash", str(path), *args], cwd=self.root, env={**self.env, **settings},
            capture_output=True, text=True, check=True,
        )

    def executable(self, name, body):
        path = self.scripts / name
        path.write_text("#!/bin/bash\nset -eu\n" + body + "\n")
        path.chmod(0o755)

    def test_osc_plan_accepts_current_and_legacy_settings(self):
        launcher = ROOT / "scripts/metaverity_osc.sh"
        self.assertIn("auto", self.run_script(launcher, "--help").stdout)
        db = self.root / "db"
        db.mkdir()
        medium = db / "micom_medium.tsv"
        medium.write_text("reaction\tflux\n")
        self.env.update(METAUQ_EXECUTOR="local", METAUQ_RUNTIME="singularity", METAUQ_DB_ROOT=str(db))
        cases = [
            ("local", "singularity", {}),
            ("slurm", "apptainer", {"METAVERITY_EXECUTOR": "slurm", "METAVERITY_RUNTIME": "apptainer"}),
        ]
        for executor, runtime, env in cases:
            with self.subTest(executor=executor):
                out = self.root / runtime
                self.run_script(launcher, "auto", "ERR2027889", out, "--plan-only", **env)
                plan = json.loads((out / "plan.json").read_text())
                self.assertEqual(plan["execution"]["executor"], executor)
                self.assertEqual(plan["execution"]["runtime"], runtime)
                self.assertEqual(plan["databases"]["micom_medium"]["path"], str(medium))

    def test_unified_launcher_resumes_the_same_input(self):
        # Record arguments and supply only the files needed to exercise the launcher.
        self.executable("metaverity", r'''
printf '%s\t%s\t%s\t%s\n' "$2" "$5" "$METAVERITY_EXECUTOR" "${6:-}" >> calls
mkdir -p "$3/v1_assembly" "$3/.metauq/work"
echo '{"execution":{"auto_resume_detected":true},"plan_id":"fixture"}' > "$3/plan.json"
for f in INDEX.md cohort_index.json cohort_summary.tsv; do echo fixture > "$3/$f"; done
''')
        (self.root / "reads").mkdir()
        self.run_script(
            ROOT / "scripts/osc/run_osc_unified_acceptance.sh", self.root, "out", "reads",
            METAVERITY_SCRATCH=str(self.root), METAUQ_DB_ROOT="legacy",
            METAVERITY_DB_ROOT="current", METAUQ_EXECUTOR="local",
        )
        prefix = f"{self.root}/reads\t{self.root}/current\tlocal\t"
        self.assertEqual((self.root / "calls").read_text().splitlines(), [prefix, prefix + "--resume"])

    def test_setup_uses_checkout_downloader_and_explicit_overrides(self):
        launcher = self.scripts / "metaverity_setup.sh"
        shutil.copyfile(ROOT / "scripts" / launcher.name, launcher)
        shutil.copyfile(ROOT / "nextflow.config", self.root / "nextflow.config")
        (self.root / "main.nf").touch()
        (self.root / "nextflow").mkdir()
        self.executable("uname", 'if [[ $1 == -s ]]; then echo Linux; else echo x86_64; fi')
        self.executable("apptainer", '[[ $1 == --version ]]')
        self.executable("metaverity_download_dbs.sh", 'printf "%s\\n" "$@" > calls\nmkdir -p "$4"')
        self.run_script(
            launcher, "--bundle", "core", "--phase", "databases", "--db-dir", "my databases",
            METAUQ_RUNTIME="docker", METAVERITY_RUNTIME="apptainer", METAVERITY_DB_ROOT="default",
        )
        self.assertEqual((self.root / "calls").read_text().splitlines(),
                         ["--runtime", "apptainer", "--db-dir", "my databases", "--tier", "core"])
