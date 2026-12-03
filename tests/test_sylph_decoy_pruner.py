import unittest
from pathlib import Path

from src.metareconcile.sylph_decoy_pruner import (
    PruningConfig,
    SylphRecord,
    prune_reference_candidates,
)


class TestSylphDecoyPruner(unittest.TestCase):
    def test_prunes_undetected_and_low_containment_decoys(self) -> None:
        sylph = {
            "GCF_TRUE_1": SylphRecord("GCF_TRUE_1", "GCF_TRUE_1.fna", 12.5, 99.9, 21000, 21200, 5),
            "GCF_DECOY_LOW_C": SylphRecord("GCF_DECOY_LOW_C", "GCF_DECOY_LOW_C.fna", 0.10, 99.8, 2024, 22424, 200),
            "GCF_DECOY_REAS": SylphRecord("GCF_DECOY_REAS", "GCF_DECOY_REAS.fna", 1.2, 98.5, 4000, 20000, 6000),
        }
        candidates = ["GCF_TRUE_1", "GCF_DECOY_ABSENT", "GCF_DECOY_LOW_C", "GCF_DECOY_REAS"]
        retained, pruned = prune_reference_candidates(candidates, sylph, PruningConfig())
        self.assertEqual(retained, ["GCF_TRUE_1"])
        pruned_map = dict(pruned)
        self.assertEqual(pruned_map["GCF_DECOY_ABSENT"], "not_detected_by_sylph")
        self.assertIn("eff_cov", pruned_map["GCF_DECOY_LOW_C"])
        self.assertIn("reassigned_frac", pruned_map["GCF_DECOY_REAS"])

    def test_zero_leakage_purely_observable_inputs(self) -> None:
        # Ensure pruning does not depend on any ground-truth role/species labels
        sylph = {
            "A": SylphRecord("A", "A.fna", 5.0, 99.5, 18000, 20000, 10),
            "B": SylphRecord("B", "B.fna", 0.5, 93.0, 15000, 20000, 10),
        }
        retained, pruned = prune_reference_candidates(["A", "B"], sylph)
        self.assertEqual(retained, ["A"])
        self.assertEqual(len(pruned), 1)


if __name__ == "__main__":
    unittest.main()
