#!/usr/bin/env python3
"""Unit tests for MetaUQ Phase 0 mathematical invariants & anti-leakage rules."""

import os
import sys
import unittest

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), ".."))
sys.path.insert(0, os.path.join(ROOT, "src"))

from metarecbias.train_evaluate import (
    validate_feature_tier,
    make_group_cv_splits,
    auprc_score,
    paired_bootstrap_auprc_diff,
)
from metareconcile.reconcile_eval import (
    validate_observation_matrix,
    validate_simplex_theta,
    dirichlet_multinomial_loglik,
    attribute_read_mag_conflict,
)


class TestMathInvariants(unittest.TestCase):
    def test_observation_matrix_normalization(self):
        Q_valid = [[0.7, 0.2], [0.2, 0.5], [0.1, 0.3]]
        self.assertTrue(validate_observation_matrix(Q_valid))
        Q_bad = [[0.7, 0.2], [0.2, 0.2], [0.2, 0.3]]
        with self.assertRaises(ValueError):
            validate_observation_matrix(Q_bad)
        with self.assertRaises(ValueError):
            validate_observation_matrix([[1.0], [0.0, 1.0]])
        with self.assertRaises(ValueError):
            validate_observation_matrix([[float("nan")]])

    def test_simplex_support_validation(self):
        self.assertTrue(validate_simplex_theta([0.2, 0.3, 0.5]))
        with self.assertRaises(ValueError):
            validate_simplex_theta([0.2, 0.3, 0.6])
        with self.assertRaises(ValueError):
            validate_simplex_theta([-0.1, 0.6, 0.5])
        with self.assertRaises(ValueError):
            validate_simplex_theta([float("nan"), 0.5])

    def test_dm_rejects_non_integer_effective_counts(self):
        # Integer counts must succeed and be finite
        ll = dirichlet_multinomial_loglik([10, 5, 0], [0.5, 0.3, 0.2], concentration=20.0)
        self.assertLess(ll, 0.0)
        # Non-integer effective sample size (e.g. N_eff / VIF) MUST raise TypeError
        with self.assertRaises(TypeError):
            dirichlet_multinomial_loglik([10.5, 4.5, 0.0], [0.5, 0.3, 0.2], concentration=20.0)
        with self.assertRaises(ValueError):
            dirichlet_multinomial_loglik([1], [1.0], concentration=float("inf"))

    def test_feature_tier_isolation_blocks_oracle_leakage(self):
        # Oracle allows unobserved missing-gene features
        self.assertTrue(validate_feature_tier(["true_gene_gc_content", "mag_completeness_checkm2"], "oracle"))
        # Reference-free and reference-assisted MUST block Oracle features
        with self.assertRaises(ValueError):
            validate_feature_tier(["true_gene_gc_content", "mag_completeness_checkm2"], "reference_free")
        with self.assertRaises(ValueError):
            validate_feature_tier(["true_intragenome_repeat_fraction", "mag_completeness_checkm2"], "reference_assisted")
        # Reference-free MUST block reference-assisted priors
        with self.assertRaises(ValueError):
            validate_feature_tier(["prior_gene_family_replicon_class", "mag_completeness_checkm2"], "reference_free")
        with self.assertRaises(ValueError):
            validate_feature_tier(["expected_mean_depth_x", "is_plasmid"], "reference_assisted")
        self.assertTrue(validate_feature_tier(["prior_gene_family_replicon_class", "mag_completeness_checkm2"], "reference_assisted"))

    def test_zero_leakage_group_splits(self):
        records = [
            {"reference_genome_id": "G1", "species": "S1", "clade": "C1", "community_id": "M1", "gene_family": "F1"},
            {"reference_genome_id": "G2", "species": "S1", "clade": "C1", "community_id": "M2", "gene_family": "F1"},
            {"reference_genome_id": "G3", "species": "S2", "clade": "C2", "community_id": "M1", "gene_family": "F2"},
        ]
        for key in ("reference_genome_id", "species", "clade", "community_id", "gene_family"):
            splits = make_group_cv_splits(records, key)
            self.assertGreater(len(splits), 0)
            for grp, tr, te in splits:
                tr_vals = {records[i][key] for i in tr}
                te_vals = {records[i][key] for i in te}
                self.assertEqual(tr_vals.intersection(te_vals), set())

    def test_multicause_and_unresolved_conflict_attribution(self):
        # Simultaneous assembly fragmentation + binning failure + strain sharing
        causes = attribute_read_mag_conflict(
            read_abund=0.05, mag_abund=0.0, in_reference=True, mag_recovered=False,
            unbinned_contig_frac=0.4, assembly_n50=1200, close_strain_present=True
        )
        self.assertIn("Assembly_Fragmentation", causes)
        self.assertIn("Binning_Failure", causes)
        self.assertIn("Strain_Sharing", causes)
        # Unexplained disagreement must emit Unresolved
        unres = attribute_read_mag_conflict(
            read_abund=0.05, mag_abund=0.0, in_reference=True, mag_recovered=False,
            unbinned_contig_frac=0.0, assembly_n50=50000, close_strain_present=False
        )
        self.assertEqual(unres, ["Unresolved"])

    def test_paired_bootstrap_auprc(self):
        y = [1, 1, 1, 0, 0, 0, 1, 0, 1, 0]
        pa = [0.9, 0.85, 0.8, 0.2, 0.1, 0.3, 0.75, 0.4, 0.7, 0.15]
        pb = [0.5, 0.5, 0.5, 0.5, 0.5, 0.5, 0.5, 0.5, 0.5, 0.5]
        res = paired_bootstrap_auprc_diff(y, pa, pb, n_boot=200, seed=7)
        self.assertGreater(res["delta"], 0.0)

    def test_auprc_groups_tied_scores_at_the_same_threshold(self):
        self.assertAlmostEqual(auprc_score([1, 0, 0, 1], [0.5] * 4), 0.5)
        self.assertAlmostEqual(auprc_score([0, 1, 1, 0], [0.5] * 4), 0.5)


if __name__ == "__main__":
    unittest.main()
