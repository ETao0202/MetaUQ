"""Check the Mori table join with invented labels and numerical fixtures only."""

import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch

from scripts.osc import join_mori_scores as scores


class MoriScoreJoin(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.root = Path(tmp.name)
        labels = patch.object(scores, "SAMPLES", ("red", "blue"))
        labels.start()
        self.addCleanup(labels.stop)
        self.summary = self.write(
            "demo_summary.tsv",
            "pipeline sample truth_genomes_total n_bins hq_bins mq_bins gunc_evaluated gunc_pass",
            "demo red 18 2 1 1 2 1", "demo blue 18 2 1 1 2 1")
        for label in scores.SAMPLES:
            self.write(f"{label}/checkm2/quality_report.tsv",
                       "Name Completeness Contamination Contig_N50 Genome_Size Total_Contigs",
                       "a 90 5 20 40 2", "b 50 10 10 40 4")
            self.write(f"{label}/gunc/GUNC.progenomes_2.1.maxCSS_level.tsv",
                       "genome pass.GUNC clade_separation_score", "b false 0.7", "a true 0.2")
            self.write(f"{label}_skani.tsv",
                       "Query_file Ref_file ANI Align_fraction_ref Align_fraction_query",
                       "a.tsv x.tsv 100 85 95", "b.tsv x.tsv 99 86 95", "a.tsv y.tsv 99 99 99")

    def write(self, name, *lines):
        path = self.root / name
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_text("".join(line.replace(" ", "\t") + "\n" for line in lines), encoding="utf-8")
        return path

    def test_best_hit_per_query_and_one_recovery_per_reference_per_sample(self):
        rows, totals = scores.join(self.root, "demo")
        self.assertEqual([(r["sample"], r["bin_id"], r["skani_ref"]) for r in rows],
                         [("red", "a", "x"), ("red", "b", "x"), ("blue", "a", "x"), ("blue", "b", "x")])
        self.assertEqual([t["sample"] for t in totals], ["red", "blue"])
        for t in totals:
            self.assertEqual(t["median_contig_n50"], 15)
            self.assertEqual(t["skani_matched_18"], 1)
            self.assertEqual(t["skani_rec_99_85_95"], 1)
            self.assertEqual(t["skani_rec_99_90_95"], 0)

    def test_rejects_incomplete_duplicate_or_inconsistent_summary(self):
        lines = self.summary.read_text(encoding="utf-8").splitlines()
        for case, records in {
            "missing sample": lines[:2],
            "duplicate sample": lines + [lines[1]],
            "wrong count": lines[:2] + ["demo blue 18 3 1 1 2 1"],
        }.items():
            with self.subTest(case=case):
                self.write(self.summary.name, *records)
                with self.assertRaises(ValueError):
                    scores.join(self.root, "demo")

    def test_rejects_duplicate_or_unmatched_keys(self):
        for key in ("a", "c"):
            with self.subTest(key=key):
                self.write("blue/gunc/GUNC.progenomes_2.1.maxCSS_level.tsv",
                           "genome pass.GUNC clade_separation_score", "a true 0.2", f"{key} false 0.7")
                with self.assertRaises(ValueError):
                    scores.join(self.root, "demo")

    def test_empty_comparison_is_not_a_zero_score(self):
        self.write("blue_skani.tsv", "Query_file Ref_file ANI Align_fraction_ref Align_fraction_query")
        with self.assertRaisesRegex(ValueError, "No reference matches"):
            scores.join(self.root, "demo")

    def test_rejects_missing_column(self):
        self.write("blue_skani.tsv", "Query_file Ref_file ANI Align_fraction_ref", "a.tsv x.tsv 100 85")
        with self.assertRaises((KeyError, ValueError)):
            scores.join(self.root, "demo")
