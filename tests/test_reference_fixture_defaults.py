"""The README launches this entry point outside the root nextflow.config."""
from pathlib import Path
import re
import unittest


ROOT = Path(__file__).resolve().parents[1]


class ReferenceFixtureDefaultsTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        entry = (ROOT / "benchmark/reference_comparison/main.nf").read_text()
        # The first include loads the pruning module transitively. Definitions
        # between the two includes would still be too late.
        header, _ = re.split(r"(?m)^[ \t]*include\b", entry, maxsplit=1)
        cls.defaults = dict(re.findall(r"(?m)^\s*params\.(\w+)\s*=\s*(\S+)", header))
        config = (ROOT / "nextflow.config").read_text().split("params {", 1)[1].split("\n}", 1)[0]
        cls.config = dict(re.findall(r"(?m)^\s*(\w+)\s*=\s*(\S+)", config))

    def test_pruning_defaults_match_root_before_module_load(self):
        module = (ROOT / "nextflow/modules/metauq/metauq_modules.nf").read_text()
        keys = set(re.findall(r"\bparams\.(prune_\w+)", module))
        self.assertTrue(keys)
        for key in sorted(keys):
            with self.subTest(parameter=key):
                self.assertIn(key, self.defaults)
                self.assertEqual(float(self.defaults[key]), float(self.config[key]))

    def test_profile_density_matches_synthetic_catalogue(self):
        fixture = ROOT / "benchmark/reference_comparison"
        density = re.search(r"sylph sketch .*?-c (\d+)", (fixture / "README.md").read_text())[1]
        self.assertIn(f"sylph_c: {density}", (fixture / "main.nf").read_text())

    def test_standalone_paths_and_included_module_settings(self):
        self.assertEqual(self.defaults.get("fixture_dir"), "'.'")
        self.assertEqual(self.defaults.get("outdir"), "'./mapping_results'")
        self.assertEqual(self.defaults.get("metauq_container"), "'metauq:local'")
        for key in ("osc_envs_root", "save_sra_reads", "save_clean_reads"):
            self.assertEqual(self.defaults.get(key), self.config[key], key)
