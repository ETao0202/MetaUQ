"""Cross-check declared version metadata against local pins without launching Nextflow."""
from __future__ import annotations

import re
import unittest
from pathlib import Path

from src.metauq_registry import REGISTRY_BY_ID, STEP_REGISTRY

ROOT = Path(__file__).resolve().parents[1]


def _containers() -> dict[str, str]:
    """Read the container directive of each process, resolving auto-mode import aliases."""
    directives = {}
    for path in (ROOT / "nextflow").rglob("*.nf"):
        text = path.read_text(encoding="utf-8")
        for name, body in re.findall(r"^process\s+(\w+)\s*\{(.*?)^\}", text, re.M | re.S):
            directive = re.search(r"^\s*container\s+(.+)$", body, re.M)
            if directive:
                directives[name] = directive[1]
    auto = (ROOT / "nextflow/workflows/auto_analysis.nf").read_text(encoding="utf-8")
    for original, alias in re.findall(r"\b(\w+)\s+as\s+(AUTO_\w+)\b", auto):
        if original in directives:
            directives[alias] = directives[original]
    return directives


class TestRegistryVersions(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.containers = _containers()

    def test_versions_from_process_tags(self):
        for step in STEP_REGISTRY:
            for process in step.process_names:
                with self.subTest(step=step.step_id, process=process):
                    directive = self.containers[process]
                    if "params.metauq_container" in directive or "params.lorbin_container" in directive:
                        continue  # Release and site-built metadata are checked separately.
                    if "/mulled-v2-" in directive:
                        continue  # The tag identifies a bundle, not a package version.
                    tag = re.search(r"quay\.io/biocontainers/[\w.-]+:([\w.]+)", directive)
                    self.assertIsNotNone(tag, directive)
                    self.assertRegex(step.tool_version, rf"(?<![\w.]){re.escape(tag[1])}(?![\w.])")

    def test_bundled_and_standalone_versions(self):
        # The shared image is digest-named. Its package versions are documented in modules.md.
        docs = (ROOT / "docs/modules.md").read_text(encoding="utf-8")
        minimap = re.search(r"\| minimap2 ([\d.]+) \|", docs)[1]
        bundled = re.search(r"minimap2 filtering image uses SAMtools (\d+\.\d+)", docs)[1]
        image = self.containers["V1_MINIMAP2_DEHOST"]
        self.assertIn("/mulled-v2-", image)
        for process in ("AUTO_HIFI_MAP", "AUTO_ONT_MAP"):
            self.assertEqual(self.containers[process], image)
        for step in ("dehost_short", "mapping"):
            versions = REGISTRY_BY_ID[step].tool_version
            self.assertIn(f" / {minimap} ", versions)
            self.assertIn(f"SAMtools {bundled}", versions)
        genomad = REGISTRY_BY_ID["virome_identify"].tool_version
        self.assertTrue(REGISTRY_BY_ID["virome_bin_phamb"].tool_version.endswith(f" + {genomad}"))

    def test_configurable_image_defaults(self):
        config = (ROOT / "nextflow.config").read_text(encoding="utf-8")
        directive = self.containers["V1_COMEBIN_BIN"]
        self.assertIn("params.comebin_gpu_container", directive)
        cpu = re.search(r"/comebin:([\d.]+)--", directive)[1]
        gpu = re.search(r"comebin_gpu_container\s*=\s*['\"][^'\"]+/comebin:([\d.]+)", config)[1]
        versions = REGISTRY_BY_ID["binning_prok"].tool_version
        self.assertIn(f"{cpu} (CPU)", versions)
        self.assertIn(f"{gpu} (GPU default)", versions)
        dockerfile = (ROOT / "containers/lorbin.Dockerfile").read_text(encoding="utf-8")
        lorbin = re.search(r"/dist/lorbin-([\d.]+)\.tar\.gz", dockerfile)[1]
        self.assertIn(f"LorBin {lorbin} (site build)", versions)

    def test_internal_tools_follow_project_release(self):
        release = (ROOT / "VERSION").read_text(encoding="utf-8").strip()
        for step in ("forecast_recovery", "pathway_calibration", "export_bundle", "cohort_index"):
            with self.subTest(step=step):
                self.assertEqual(REGISTRY_BY_ID[step].tool_version, release)
