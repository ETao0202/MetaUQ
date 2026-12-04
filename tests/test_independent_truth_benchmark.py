"""Unit tests for the frozen 3-arm independent ground-truth attribution benchmark."""

from __future__ import annotations

import json
import tempfile
import unittest
from pathlib import Path

from benchmark.independent_truth.run_independent_truth_benchmark import (
    main as bench_main,
    metauq_prune_catalogue,
    paired_bootstrap_ci,
    score_arm_counts,
    simple_prune_catalogue,
    summarize_benchmark,
)


class TestIndependentTruthBenchmark(unittest.TestCase):
    def test_frozen_catalogue_rules_accept_real_sylph_columns(self):
        with tempfile.TemporaryDirectory() as tmp:
            profile = Path(tmp) / "sylph.tsv"
            profile.write_text(
                "Genome_file\tTaxonomic_abundance\tEff_cov\tAdjusted_ANI\tContainment_ind\tkmers_reassigned\n"
                "/refs/G1.fna\t0\t0.01\t98\t80/100\t0\n"
                "/refs/G2.fna\t10\t0.05\t98\t80/100\t0\n"
                "/refs/G3.fna\t0\t0.009\t98\t80/100\t0\n"
            )
            candidates = ["G1", "G2", "G3", "G4"]
            self.assertEqual(simple_prune_catalogue(candidates, profile), {
                "G1": "retained", "G2": "retained", "G3": "pruned", "G4": "pruned",
            })
            states, detected = metauq_prune_catalogue(candidates, profile)
            self.assertEqual(states, {"G1": "pruned", "G2": "retained", "G3": "pruned", "G4": "pruned"})
            self.assertEqual(detected, {"G1", "G2", "G3"})

    def test_incomplete_mapping_or_comparison_fails(self):
        with self.assertRaisesRegex(ValueError, "CoverM rows differ"):
            score_arm_counts("S1", "full", ["G1", "G2"], {"G1", "G2"}, {"G1": 10}, {"G1"}, {})
        full = score_arm_counts("S1", "full", ["G1"], {"G1"}, {"G1": 10}, {"G1"}, {})
        with self.assertRaisesRegex(ValueError, "all three benchmark arms"):
            summarize_benchmark([full])
        with self.assertRaisesRegex(ValueError, "repeated benchmark arm"):
            summarize_benchmark([full, full])

    def test_scoring_and_failure_case_preservation(self):
        cands = ["G1", "G2", "G3_decoy"]
        truth = {"G1": "present", "G2": "present", "G3_decoy": "absent"}
        sylph_det = {"G1", "G2"}

        rows = [
            # Sample S1: MetaUQ cuts absent reads to 0 with 100% recall
            score_arm_counts("S1", "full", cands, set(cands), {"G1": 500, "G2": 400, "G3_decoy": 100}, sylph_det, truth, 1.0, 2.0),
            score_arm_counts("S1", "simple_prune", cands, {"G1", "G2", "G3_decoy"}, {"G1": 500, "G2": 400, "G3_decoy": 100}, sylph_det, truth, 1.0, 2.0),
            score_arm_counts("S1", "metauq_prune", cands, {"G1", "G2"}, {"G1": 550, "G2": 450}, sylph_det, truth, 0.8, 1.6),
            # Sample S2: MetaUQ loses G2 (50pp recall loss > 2pp ceiling) -> MUST be preserved in failure_cases
            score_arm_counts("S2", "full", cands, set(cands), {"G1": 700, "G2": 200, "G3_decoy": 100}, sylph_det, truth, 1.0, 2.0),
            score_arm_counts("S2", "simple_prune", cands, {"G1", "G2"}, {"G1": 750, "G2": 250}, sylph_det, truth, 0.9, 1.8),
            score_arm_counts("S2", "metauq_prune", cands, {"G1"}, {"G1": 900}, sylph_det, truth, 0.7, 1.4),
        ]

        arm_summary, paired, failures = summarize_benchmark(rows, max_recall_loss_pp=2.0)
        self.assertEqual(len(arm_summary), 3)
        self.assertEqual(len(failures), 1)
        self.assertEqual(failures[0]["sample_id"], "S2")
        self.assertIn("recall_loss_exceeded_ceiling", failures[0]["failure_reasons"])

        # Unsupported read share on S1 full = 100/1000 = 0.10, metauq = 0.0
        s1_full = [r for r in rows if r["sample_id"] == "S1" and r["arm"] == "full"][0]
        s1_uq = [r for r in rows if r["sample_id"] == "S1" and r["arm"] == "metauq_prune"][0]
        self.assertAlmostEqual(s1_full["unsupported_read_share"], 0.1)
        self.assertAlmostEqual(s1_uq["unsupported_read_share"], 0.0)

        # Paired uncertainty is deterministic
        ci = paired["metauq_vs_full"]["absent_read_share_delta"]
        self.assertEqual(ci["n_samples"], 2)
        self.assertAlmostEqual(ci["mean"], -0.1)
        self.assertEqual(ci, paired_bootstrap_ci([-0.1, -0.1]))

    def test_evaluate_cli_without_truth_leaves_truth_metrics_null(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            (root / "cands.txt").write_text("G1\nG2\n")
            (root / "S1_sylph.tsv").write_text(
                "Sample_file\tGenome_file\tTaxonomic_abundance\tSequence_abundance\tAdjusted_ANI\tEff_cov\tContainment_ind\tkmers_reassigned\n"
                "S1\tG1.fna\t100.0\t100.0\t99.5\t12.0\t95/100\t2\n"
            )
            (root / "S1_full.tsv").write_text("Genome\tRead Count\nG1\t900\nG2\t100\n")
            (root / "S1_simple.tsv").write_text("Genome\tRead Count\nG1\t950\nG2\t50\n")
            (root / "S1_metauq.tsv").write_text("Genome\tRead Count\nG1\t1000\n")
            (root / "manifest.tsv").write_text(
                "sample_id\tarm\tcandidates\tsylph_profile\tcoverm_profile\twall_seconds\tcpu_seconds\n"
                "S1\tfull\tcands.txt\tS1_sylph.tsv\tS1_full.tsv\t1.0\t2.0\n"
                "S1\tsimple_prune\tcands.txt\tS1_sylph.tsv\tS1_simple.tsv\t0.9\t1.8\n"
                "S1\tmetauq_prune\tcands.txt\tS1_sylph.tsv\tS1_metauq.tsv\t0.8\t1.6\n"
            )
            outdir = root / "out"
            bench_main(["evaluate", "--manifest", str(root / "manifest.tsv"), "--outdir", str(outdir)])
            payload = json.loads((outdir / "paired_uncertainty.json").read_text())
            self.assertEqual(payload["n_records"], 3)
            self.assertIsNone(payload["arm_summary"][0]["mean_absent_read_share"])
            self.assertAlmostEqual(payload["arm_summary"][0]["mean_unsupported_read_share"], 0.1)


if __name__ == "__main__":
    unittest.main()
