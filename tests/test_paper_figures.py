"""Regression checks for the data joins and denominators used in the paper."""
import importlib.util
from pathlib import Path
import unittest
from tempfile import TemporaryDirectory
from unittest.mock import patch

import pandas as pd

from scripts.analyze_pdac16_clinical import representative_rows

EVIDENCE = Path(__file__).resolve().parents[1] / "benchmark" / "paper_evidence"


def table(name):
    return pd.read_csv(EVIDENCE / (name + ".tsv"), sep="\t")


class RepresentativeQualityTests(unittest.TestCase):
    def test_catalog_and_differential_annotations_match_representative_members(self):
        members = table("pdac16_nrmag_clusters")
        self.assertFalse(members.member_mag.duplicated().any())
        self.assertTrue(members.groupby("cluster_id").member_mag.transform("size").eq(members.cluster_size).all())
        reps = representative_rows(members.iloc[::-1]).set_index("representative_mag")
        keys = ["cluster_id", "quality_score", "completeness", "contamination", "cluster_size"]
        for name in ["pdac16_nrmag_catalog", "pdac16_nrmag_diff_abundance"]:
            data = table(name).set_index("genome_id")
            pd.testing.assert_frame_equal(reps[keys].sort_index(), data[keys].sort_index(), check_names=False)
        self.assertEqual(len(reps), 162)
        self.assertEqual(((reps.completeness >= 90) & (reps.contamination <= 5)).sum(), 93)

    def test_bad_representative_membership_is_rejected(self):
        members = table("pdac16_nrmag_clusters")
        cluster = members[members.cluster_size.gt(1)].cluster_id.iloc[0]
        group = members[members.cluster_id == cluster]
        with self.assertRaises(ValueError):
            representative_rows(group[group.member_mag != group.representative_mag])
        with self.assertRaises(ValueError):
            representative_rows(pd.concat([group, group]))


@unittest.skipUnless(importlib.util.find_spec("matplotlib"), "optional plotting stack is absent")
class BenchmarkFigureTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        from scripts import make_paper_figures as figures
        cls.f = figures
        cls.mori, cls.pdac, cls.stats = figures.benchmark_data()

    def test_mori_excludes_dereplicated_catalog(self):
        self.assertEqual(set(self.mori), set(self.pdac))
        for key, d in self.mori.items():
            source = "atlas_mori" if key == "atlas" else "mori_4way"
            totals = table(source + "_combined_metrics")
            pooled = totals[(totals.pipeline == key) & (totals["sample"] != "nrmag_catalog")]
            self.assertEqual(set(d["sample"]), set(self.f.MORI_SAMPLES))
            self.assertEqual(d.groupby("sample").size().to_dict(), pooled.set_index("sample").n_bins.to_dict())
            self.assertEqual(pooled.truth_genomes_total.sum(), 36)
            self.assertAlmostEqual(self.stats[key]["skani"], 100 * pooled.skani_rec_99_85_95.sum() / 36)
            self.assertAlmostEqual(self.stats[key]["Reference"], d.skani_align_ref.mean())
            self.assertAlmostEqual(self.stats[key]["GUNC"], 100 * d.gunc_pass.mean())

    def test_previous_zoom_counts_by_pipeline(self):
        for key, expected in {"metauq": (142, 80, 51, 11, 7), "tofu_maapo": (122, 74, 43, 5, 4),
                              "nfcore_mag": (102, 59, 37, 6, 6), "atlas": (163, 33, 52, 78, 77),
                              "metawrap": (111, 60, 48, 3, 2)}.items():
            d = self.pdac[key]
            outside = self.f.outside_zoom(d)
            self.assertEqual((len(d), *self.f.quality_tiers(d), len(outside)), expected)
            self.assertEqual(self.f.quality_tiers(outside)[:2], (0, 0))
        bounds = pd.DataFrame({"completeness": [48, 101.6, 40], "contamination": [10.6, 0, 12]})
        self.assertEqual(len(self.f.outside_zoom(bounds)), 1)

    def test_atlas_sample_counts_match_completed_binning(self):
        qc = table("atlas_pdac6_retention")
        first = qc[qc.job_id.eq(9321710)].set_index("sample")
        retry = qc[qc.job_id.eq(9321800)].set_index("sample")
        self.assertTrue(first.BBDuk_output.eq(0).all())
        self.assertTrue(first.BBDuk_input.eq(retry.BBDuk_input).all())
        bins = self.pdac["atlas"]
        self.assertTrue(retry.bin_fastas.eq(bins["sample"].value_counts()).all())
        self.assertEqual(bins.gunc_pass.sum(), 121)

    def test_metawrap_counts_and_stage_timers_include_the_retry_once(self):
        runs = table("metawrap_pdac6_run_metrics")
        completed = runs[runs.job_state.eq("COMPLETED")].set_index("sample")
        bins = self.pdac["metawrap"]
        self.assertTrue(completed.index.is_unique)
        self.assertTrue(completed.bins.eq(bins["sample"].value_counts()).all())
        self.assertEqual(bins.gunc_pass.sum(), 91)
        stages = ["assembly_seconds", "binning_seconds", "refinement_seconds"]
        self.assertTrue(runs.groupby("sample")[stages].count().eq(1).all().all())
        metrics = table("benchmark_run_metrics").set_index(["cohort", "pipeline"])
        timer = metrics.loc[("PDAC6", "metawrap")]
        self.assertAlmostEqual(timer.seconds, runs[stages].sum().sum())
        self.assertEqual(timer.job_maxrss_kib, runs.maxrss_kib.max())

    def test_sample_scores_reproduce_shared_representative_scores(self):
        original = table("metaverity_pdac16_gunc").set_index("genome")
        scored = self.pdac["metauq"].set_index("bin_id")
        shared = scored.join(original, how="inner", validate="one_to_one")
        self.assertEqual((len(shared), shared.gunc_pass.sum(), scored.gunc_pass.sum()), (98, 86, 111))
        self.assertTrue(shared["pass.GUNC"].eq(shared.gunc_pass).all())
        self.assertTrue(shared.clade_separation_score.eq(shared.gunc_css).all())

    def test_zoom_legend_tracks_selected_arms(self):
        selection = {k: self.pdac[k] for k in ("metauq", "tofu_maapo", "nfcore_mag")}
        legend = self.f.benchmark_legend(selection)
        self.assertIn("17 bins lie outside the previous zoom", legend)
        self.assertIn("MetaVerity 111/142", legend)
        selection.pop("metauq")
        self.assertIn("10 bins lie outside the previous zoom", self.f.benchmark_legend(selection))

    def test_benchmark_scatter_covers_every_bin_and_legend_matches(self):
        f = self.f
        with TemporaryDirectory() as tmp, patch.object(f, "FIG_DIR", Path(tmp)), patch.object(f, "save_fig") as saved:
            f.build_fig3_competitor_benchmark()
            fig = saved.call_args.args[0]
            self.addCleanup(f.plt.close, fig)
            scatter, = [ax for ax in fig.axes if ax.get_xlabel() == "Completeness (%)"]
            self.assertEqual(len(scatter.collections), len(self.pdac))
            self.assertEqual(sum(len(c.get_offsets()) for c in scatter.collections), 640)
            for series in scatter.collections:
                for x, y in series.get_offsets():
                    self.assertTrue(scatter.viewLim.contains(x, y))
            generated = (Path(tmp) / "Fig3_legend.md").read_text()
        self.assertEqual(generated, (f.FIG_DIR / "Fig3_legend.md").read_text())

    def test_sample_bin_ids_and_flags_are_complete(self):
        for d in self.pdac.values():
            self.assertTrue(d.gunc_pass.notna().all())
            self.assertEqual(sum(self.f.quality_tiers(d)), len(d))
        mv = self.pdac["metauq"]
        for bad in [pd.concat([mv, mv.head(1)]), mv.assign(gunc_pass=None),
                    mv[mv["sample"] != self.f.PDAC_SAMPLES[0]]]:
            with self.assertRaises(ValueError):
                self.f.validate_bins(bad, "metaverity", self.f.PDAC_SAMPLES)
