from pathlib import Path
import sys
from tempfile import TemporaryDirectory
import unittest
from unittest.mock import patch

import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts"))
import evaluate_read_based_ko_recovery as forecast


class TestReadBasedRecovery(unittest.TestCase):
    def test_profile_mislabelled_by_filename_is_rejected(self):
        with TemporaryDirectory() as tmp:
            profile = Path(tmp) / "c1_sylph_complete.tsv"
            profile.write_text(
                "Sample_file\tGenome_file\tEff_cov\tSequence_abundance\tAdjusted_ANI\n"
                "/reads/c2_R1.fastq\t/ref/example.fna\t2\t1\t99\n"
            )
            with self.assertRaisesRegex(ValueError, "expected reads for c1"):
                forecast.read_profile(profile, expected_community="c1")

    def test_missing_catalogue_and_missing_profile_are_distinct_abstentions(self):
        queries = pd.DataFrame({"assembly_accession": ["a", "b"]})
        profile = pd.DataFrame({
            "assembly_accession": pd.Series(dtype=str),
            "read_depth": pd.Series(dtype=float),
        })
        cases = forecast.join_evidence(queries, profile, {"b"})
        scored = forecast.predictions(pd.DataFrame(), cases)
        self.assertEqual(scored["evidence_state"].tolist(), [
            "reference_missing", "profile_not_reported",
        ])
        self.assertTrue(scored["two_stage"].isna().all())

    def test_crossed_holdout_excludes_same_community_and_species(self):
        evidence = pd.DataFrame([
            ("c1", "s1", "complete", "estimated"),
            ("c1", "s2", "complete", "estimated"),
            ("c2", "s1", "complete", "estimated"),
            ("c2", "s2", "complete", "estimated"),
            ("c1", "s1", "strain_missing", "estimated"),
        ], columns=["community_id", "species", "regime", "evidence_state"])

        def inspect_fold(train, cases):
            self.assertEqual(len(train), 1)
            self.assertTrue(set(train["community_id"]).isdisjoint(cases["community_id"]))
            self.assertTrue(set(train["species"]).isdisjoint(cases["species"]))
            self.assertEqual(set(train["regime"]), {"complete"})
            return cases

        with patch.object(forecast, "predictions", side_effect=inspect_fold) as check:
            result = forecast.benchmark(evidence)
        self.assertEqual(check.call_count, 4)
        self.assertEqual(len(result), len(evidence))


if __name__ == "__main__":
    unittest.main()
