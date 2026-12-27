"""Check plan status and generated launcher arguments without running Nextflow."""
from __future__ import annotations

import json
import os
import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch

from src import metauq_orchestrator as auto
from src.metauq_registry import REGISTRY_BY_ID, STEP_REGISTRY


class TestPlanConsistency(unittest.TestCase):
    def setUp(self) -> None:
        temp = tempfile.TemporaryDirectory()
        self.addCleanup(temp.cleanup)
        self.root = Path(temp.name).resolve()
        self.out = self.root / "output"
        self.input = self.root / "sample.fa"
        self.input.write_text(">mock\nACGT\n", encoding="utf-8")
        self.db = self.root / "db"
        self.db.mkdir()
        dbs = {name: {"available": True} for spec in STEP_REGISTRY for name in spec.required_dbs}
        db_scan = patch.object(auto, "scan_databases", return_value=dbs)
        self.scan = db_scan.start()
        self.addCleanup(db_scan.stop)

    def plan(self, entry="step2", **options):
        return auto.build_auto_plan(
            str(self.input), self.out, from_step=entry, domain="bacteria",
            db_root=self.db, runtime="none", **options,
        )

    def assert_skipped(self, plan, *steps):
        for step in steps:
            self.assertNotIn(step, plan["selected_steps"])
            for sample in plan["per_sample_plan"].values():
                self.assertEqual(sample[step]["status"], "skipped_by_user", step)
                self.assertEqual(sample[step]["expected_outputs"], [], step)

    def test_prebuilt_profiles_skip_qc_and_derep_even_without_databases(self):
        for entry in ("step2", "annotation", "taxonomy", "pathways", "pangenome", "gem"):
            with self.subTest(entry=entry):
                plan = self.plan(entry)
                self.assert_skipped(plan, "quality_checkm2", "derep_nrmag", "binning_prok",
                                    "bin_refinement", "binning_euk")
        self.scan.return_value = {}
        self.assert_skipped(self.plan(), "quality_checkm2", "derep_nrmag")
        self.assertEqual(self.plan("quality")["per_sample_plan"]["sample"]["quality_checkm2"]["status"],
                         "missing_database")

    def test_prebuilt_directory_does_not_reschedule_binning(self):
        folder = self.root / "prebuilt" / "sample"
        folder.mkdir(parents=True)
        self.input.rename(folder / "mock.fa")
        self.input = folder.parent
        plan = self.plan()
        self.assertEqual(plan["samples"][0]["source"], "bins_dir")
        self.assert_skipped(plan, "binning_prok", "bin_refinement", "quality_checkm2", "derep_nrmag")
        self.assertIn("annotate_bakta", plan["selected_steps"])
        self.assertIn("pathway_calibration", plan["selected_steps"])

    def test_explicit_skip_flags_override_entry_defaults_independently(self):
        for plan in (self.plan("quality"), self.plan("mag_qc"),
                     self.plan(skip_mag_qc=False, skip_mag_derep=False)):
            self.assertIn("quality_checkm2", plan["selected_steps"])
            self.assertIn("derep_nrmag", plan["selected_steps"])
        plan = self.plan("auto", input_role="genome", skip_mag_qc=True)
        self.assert_skipped(plan, "quality_checkm2")
        self.assertIn("derep_nrmag", plan["selected_steps"])
        plan = self.plan(skip_mag_qc=False)
        self.assertIn("quality_checkm2", plan["selected_steps"])
        self.assert_skipped(plan, "derep_nrmag")

    def test_optional_gates_match_registry_and_profile_defaults(self):
        self.assertLessEqual(auto._auto_options("none", None)[2], set(REGISTRY_BY_ID))
        full = self.plan("auto", input_role="genome")
        self.assertTrue(full["execution"]["enable_singlem"])
        self.assertTrue(full["execution"]["enable_export"])
        self.assertEqual(full["execution"]["plugins"], "cazy,eggnog,kofam")
        self.assert_skipped(full, "kraken2_profile", "humann_profile")
        gem = self.plan("gem")
        self.assertEqual(gem["execution"]["plugins"], "none")
        self.assertIn("gem_carveme", gem["selected_steps"])
        self.assert_skipped(gem, "annotate_bakta", "annotate_kofam", "annotate_dbcan",
                            "annotate_eggnog", "community_micom", "pangenome_panaroo")

    def test_selected_analyses_and_plugins_include_only_their_dependencies(self):
        plan = self.plan(analyses=" PaNgenome, COMMUNITY ")
        self.assertEqual(plan["execution"]["analyses"], "pangenome,community")
        for step in ("annotate_bakta", "pangenome_panaroo", "gem_carveme"):
            self.assertIn(step, plan["selected_steps"])
        self.assert_skipped(plan, "annotate_dbcan", "annotate_eggnog", "annotate_kofam",
                            "taxonomy_gtdbtk", "gunc_chimera")
        plan = self.plan(analyses="pathways")
        self.assertIn("pathway_calibration", plan["selected_steps"])
        self.assertEqual(plan["execution"]["plugins"], "kofam")
        plan = self.plan(analyses="pathways", plugins="none")
        self.assert_skipped(plan, "annotate_kofam", "pathway_calibration")
        plan = self.plan(analyses="none", plugins=" CaZy ")
        self.assertIn("annotate_bakta", plan["selected_steps"])
        self.assertIn("annotate_dbcan", plan["selected_steps"])
        self.assert_skipped(plan, "annotate_eggnog", "annotate_kofam")

    def test_yeast_annotation_uses_the_eukaryotic_reference(self):
        def plan():
            return auto.build_auto_plan(str(self.input), self.out, domain="eukaryote",
                                        input_role="genome", analyses="annotation",
                                        db_root=self.db, runtime="none")
        result = plan()["per_sample_plan"]["sample"]["annotate_eggnog"]
        self.assertEqual(result["status"], "missing_database")
        self.assertIn("metaeuk_proteins", result["reason"])
        self.scan.return_value["metaeuk_proteins"] = {"available": True}
        result = plan()["per_sample_plan"]["sample"]["annotate_eggnog"]
        self.assertEqual(result["status"], "scheduled")
        self.assertEqual(result["depends_on"], ["quality_eukcc"])
        self.assertEqual(result["expected_outputs"], ["auto/eukaryotic_functions/sample*.emapper.annotations"])

    def test_skipping_correction_is_opt_in_and_the_plan_records_it(self):
        self.assertFalse(self.plan()["execution"]["metaspades_only_assembler"])
        with self.assertRaisesRegex(ValueError, "requires --sr-assembler"):
            self.plan(metaspades_only_assembler=True)
        cfg = self.plan(sr_assembler="metaspades", metaspades_only_assembler=True,
                        use_gpu=True, bin_refiner="dastool")["execution"]
        self.assertTrue(cfg["metaspades_only_assembler"])
        self.assertTrue(cfg["use_gpu"])
        self.assertEqual(cfg["bin_refiner"], "dastool")

    def test_conflicting_selections_do_not_write_a_plan(self):
        for options in ({"analyses": "unrecognized"}, {"analyses": "all,gem"}, {"analyses": "gem, GEM"},
                        {"plugins": "none,cazy"}, {"plugins": "unknown"}):
            with self.subTest(**options), self.assertRaises(ValueError):
                self.plan(**options)
        self.assertFalse((self.out / "plan.json").exists())

    def test_launcher_respects_none_and_prefers_new_environment_names(self):
        new_site = self.root / "site.config"
        new_site.touch()
        env = {
            "METAVERITY_EXECUTOR": "local", "METAUQ_EXECUTOR": "slurm",
            "METAVERITY_RUNTIME": "docker", "METAUQ_RUNTIME": "singularity",
            "METAVERITY_SITE_CONFIG": str(new_site), "METAUQ_SITE_CONFIG": "old.config",
            "METAVERITY_DB_ROOT": str(self.db), "METAUQ_DB_ROOT": "old_db",
        }
        with patch.dict(os.environ, env, clear=True), \
                patch.object(auto, "_detect_host_resources", return_value=(2, 8)), \
                patch.object(auto.subprocess, "run") as run, \
                patch("src.metauq_index.evaluate_cohort_index", return_value={}):
            run.return_value.returncode = 0
            rc, result = auto.launch_unified_auto(
                str(self.input), self.out, from_step="step2", analyses="none", domain="bacteria",
            )
        self.assertEqual(rc, 0)
        run.assert_called_once()
        argv = run.call_args.args[0]
        self.assertEqual(argv[0], "nextflow")
        self.assertEqual(argv[argv.index("-C") + 1].split(",")[-1], str(new_site))
        self.assertEqual(argv[argv.index("-profile") + 1], "standard,docker")
        params = json.loads(Path(argv[argv.index("-params-file") + 1]).read_text())
        self.assertEqual(params["auto_db_root"], str(self.db))
        self.assertEqual(params["auto_analyses"], "none")
        self.assertEqual(params["auto_mag_plugins"], "")
        for flag in ("enable_singlem", "enable_export"):
            self.assertFalse(params[flag])
        for flag in ("skip_mag_qc", "skip_mag_derep"):
            self.assertTrue(params[flag])
        self.assert_skipped(result["plan"], "quality_checkm2", "derep_nrmag", "export_bundle",
                            "singlem_profile", "singlem_appraise", "annotate_bakta", "gem_carveme")

    def test_legacy_environment_fallback_and_explicit_overrides(self):
        legacy = {
            "METAUQ_EXECUTOR": "slurm", "METAUQ_RUNTIME": "singularity",
            "METAUQ_SITE_CONFIG": str(self.root / "old.config"), "METAUQ_DB_ROOT": str(self.db),
        }
        cases = [
            ({}, "slurm,singularity", "old.config", self.db),
            ({"executor": "local", "runtime": "none", "site_config": str(self.root / "local.config"),
              "db_root": self.root}, "standard", "local.config", self.root),
        ]
        with patch.dict(os.environ, legacy, clear=True), \
                patch.object(auto, "_detect_host_resources", return_value=(2, 8)), \
                patch.object(auto.subprocess, "run") as run, \
                patch("src.metauq_index.evaluate_cohort_index", return_value={}):
            run.return_value.returncode = 0
            for options, profiles, site, root in cases:
                with self.subTest(profiles=profiles):
                    auto.launch_unified_auto(str(self.input), self.out, from_step="gem", **options)
                    argv = run.call_args.args[0]
                    self.assertEqual(argv[argv.index("-profile") + 1], profiles)
                    self.assertEqual(argv[argv.index("-C") + 1].split(",")[-1], str(self.root / site))
                    params = json.loads(Path(argv[argv.index("-params-file") + 1]).read_text())
                    self.assertEqual(params["auto_db_root"], str(root))
                    self.assertEqual(params["auto_mag_plugins"], "")
                    self.assertEqual(params["auto_analyses"], "gem,audit,export")

    def test_invalid_environment_values_fail_before_execution(self):
        with patch.object(auto.subprocess, "run") as run:
            for key in ("METAVERITY_RUNTIME", "METAVERITY_EXECUTOR"):
                env = {"METAVERITY_RUNTIME": "none", key: "unsupported"}
                with self.subTest(key=key), patch.dict(os.environ, env, clear=True), self.assertRaisesRegex(ValueError, key):
                    auto.launch_unified_auto(str(self.input), self.out, from_step="step2", db_root=self.db)
            run.assert_not_called()

    def test_plan_only_works_without_runtime_and_never_executes_nextflow(self):
        with patch.dict(os.environ, {}, clear=True), patch.object(auto.shutil, "which", return_value=None), \
                patch.object(auto.subprocess, "run") as run, \
                patch("src.metauq_index.evaluate_cohort_index", return_value={}):
            rc, result = auto.launch_unified_auto(
                str(self.input), self.out, from_step="step2", db_root=self.db, plan_only=True,
            )
            self.assertEqual(rc, 0)
            self.assertTrue(Path(result["samplesheet"]).is_file())
            with self.assertRaisesRegex(RuntimeError, "No container runtime"):
                auto.launch_unified_auto(str(self.input), self.out, from_step="step2", db_root=self.db)
            run.assert_not_called()


if __name__ == "__main__":
    unittest.main()
