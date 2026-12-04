import csv
import json
import tempfile
import unittest
from pathlib import Path

from src.metauq_cli import build_parser


class TestMetaUQCLI(unittest.TestCase):
    def test_calibrate_pathways_cli_enforces_fp_gate(self) -> None:
        with tempfile.TemporaryDirectory() as td:
            inp = Path(td) / "in.tsv"
            out = Path(td) / "out.tsv"
            inp.write_text(
                "bin_id\tmodule\tobserved\tprior_calibrated\n"
                "B1\tM00001\t0.50\t0.85\n"
                "B1\tM00176\t0.00\t0.15\n"
                "B1\tM00003\t0.00\t0.42\n"
            )
            args = build_parser().parse_args(
                [
                    "calibrate-pathways",
                    "--input",
                    str(inp),
                    "--output",
                    str(out),
                    "--tau",
                    "0.30",
                    "--focus-modules",
                    "M00176",
                ]
            )
            args.func(args)
            with out.open() as fh:
                rows = list(csv.DictReader(fh, delimiter="\t"))
            self.assertEqual(rows[0]["imputation_gate"], "observed_positive")
            self.assertAlmostEqual(float(rows[0]["metauq_calibrated"]), 0.85)
            self.assertEqual(rows[1]["imputation_gate"], "suppressed_fp_guard")
            self.assertEqual(rows[1]["focus_flag"], "focus_module")
            self.assertAlmostEqual(float(rows[1]["metauq_calibrated"]), 0.0)
            self.assertEqual(rows[2]["imputation_gate"], "imputed_above_tau")
            self.assertAlmostEqual(float(rows[2]["metauq_calibrated"]), 0.42)

    def test_calibrate_replicon_cli_flags_unbinned_plasmids_and_features(self) -> None:
        with tempfile.TemporaryDirectory() as td:
            inp = Path(td) / "contigs.tsv"
            feat = Path(td) / "features.tsv"
            out_c = Path(td) / "out_contigs.tsv"
            out_s = Path(td) / "out_summary.tsv"
            inp.write_text(
                "contig_id\tlength_bp\tbin_id\tplasmid_score\n"
                "c1\t50000\tbin.1\t0.05\n"
                "c2\t10000\tunbinned\t0.02\n"
                "p1\t8000\tunbinned\t0.92\n"
                "p2\t2000\tbin.1\t0.88\n"
            )
            feat.write_text(
                "contig_id\tfeature_type\tfeature_name\n"
                "p1\tAMR\tblaTEM-1\n"
                "p1\tAMP\tsmORF_412\n"
            )
            args = build_parser().parse_args(
                [
                    "calibrate-replicon",
                    "--input",
                    str(inp),
                    "--out-contigs",
                    str(out_c),
                    "--out-summary",
                    str(out_s),
                    "--feature-table",
                    str(feat),
                ]
            )
            args.func(args)
            with out_c.open() as fh:
                crows = {r["contig_id"]: r for r in csv.DictReader(fh, delimiter="\t")}
            self.assertEqual(crows["c1"]["metauq_action"], "binned_chromosome")
            self.assertEqual(crows["p1"]["metauq_action"], "unbinned_plasmid_rescue")
            self.assertEqual(crows["p1"]["rescued_features"], "AMR:blaTEM-1;AMP:smORF_412")

            with out_s.open() as fh:
                srows = {r["replicon_class"]: r for r in csv.DictReader(fh, delimiter="\t")}
            self.assertAlmostEqual(float(srows["chromosome"]["bp_retention"]), 50000 / 60000, places=5)
            self.assertAlmostEqual(float(srows["plasmid"]["bp_retention"]), 2000 / 10000, places=5)
            self.assertEqual(int(srows["plasmid"]["unbinned_rescue_contigs"]), 1)
            self.assertEqual(int(srows["plasmid"]["rescued_feature_count"]), 2)

    def test_forecast_recovery_cli_scores_sylph_profile(self) -> None:
        with tempfile.TemporaryDirectory() as td:
            prof = Path(td) / "sylph.tsv"
            out = Path(td) / "forecast.tsv"
            prof.write_text(
                "Sample_file\tGenome_file\tTaxonomic_abundance\tSequence_abundance\tAdjusted_ANI\tEff_cov\tANI_5-95_percentile\tEff_lambda\tLambda_5-95_percentile\tMedian_cov\tMean_cov_geq1\tContainment_ind\tNaive_ANI\tkmers_reassigned\tContig_name\n"
                "s1\tGCF_HIGH.fna\t50.0\t50.0\t99.9\t25.0\tNA\t1.0\tNA\t25\t25\t950/1000\t99.9\t0\tc1\n"
                "s1\tGCF_LOW.fna\t0.1\t0.1\t95.5\t0.3\tNA\t0.1\tNA\t1\t1\t50/1000\t95.5\t40\tc2\n"
            )
            args = build_parser().parse_args(
                ["forecast-recovery", "--sylph-profile", str(prof), "--output", str(out)]
            )
            args.func(args)
            with out.open() as fh:
                rows = {r["assembly_accession"]: r for r in csv.DictReader(fh, delimiter="\t")}
            self.assertGreater(
                float(rows["GCF_HIGH"]["expected_ko_recall"]),
                float(rows["GCF_LOW"]["expected_ko_recall"]),
            )
            self.assertEqual(rows["GCF_LOW"]["risk_tier"], "assembly_blindspot")
            self.assertEqual(rows["GCF_LOW"]["assembly_grade"], "Skip-MAG")

    def test_full_5command_audit_pipeline(self) -> None:
        with tempfile.TemporaryDirectory() as td:
            root = Path(td)
            stage_dir = root / "staged"
            audit_dir = root / "audit_out"
            stage_dir.mkdir()

            prof = root / "S01_sylph.tsv"
            prof.write_text(
                "Sample_file\tGenome_file\tTaxonomic_abundance\tSequence_abundance\tAdjusted_ANI\tEff_cov\tANI_5-95_percentile\tEff_lambda\tLambda_5-95_percentile\tMedian_cov\tMean_cov_geq1\tContainment_ind\tNaive_ANI\tkmers_reassigned\tContig_name\n"
                "s1\tGCF_TRUE.fna\t90.0\t90.0\t99.8\t20.0\tNA\t1.0\tNA\t20\t20\t900/1000\t99.8\t5\tc1\n"
            )
            cands = root / "S01_candidates.txt"
            cands.write_text("GCF_TRUE\nGCF_DECOY\n")

            contigs = root / "S01_contigs.tsv"
            contigs.write_text(
                "contig_id\tlength_bp\tbin_id\tplasmid_score\n"
                "c1\t40000\tbin.1\t0.04\n"
                "p1\t9000\tunbinned\t0.95\n"
            )
            feats = root / "S01_features.tsv"
            feats.write_text("contig_id\tfeature_type\tfeature_name\np1\tAMR\tblaCTX-M-15\n")

            pws = root / "S01_pathways.tsv"
            pws.write_text(
                "bin_id\tmodule\tobserved\tprior_calibrated\n"
                "bin.1\tM00176\t0.0\t0.18\n"
                "bin.1\tM00001\t0.8\t0.92\n"
            )

            p = build_parser()
            for argv in [
                ["prune-decoys", "--sylph-profile", str(prof), "--candidates", str(cands), "--output", str(stage_dir / "S01_pruned_references.tsv")],
                ["forecast-recovery", "--sylph-profile", str(prof), "--output", str(stage_dir / "S01_ko_recovery_forecast.tsv")],
                ["calibrate-replicon", "--input", str(contigs), "--feature-table", str(feats), "--out-contigs", str(stage_dir / "S01_replicon_contigs.tsv"), "--out-summary", str(stage_dir / "S01_replicon_summary.tsv")],
                ["calibrate-pathways", "--input", str(pws), "--output", str(stage_dir / "S01_calibrated_pathways.tsv"), "--tau", "0.30", "--focus-modules", "M00176"],
                ["audit", "--input-dir", str(stage_dir), "--output-dir", str(audit_dir), "--export-parslet"],
            ]:
                args = p.parse_args(argv)
                args.func(args)

            ledger = json.loads((audit_dir / "cohort_evidence_ledger.json").read_text())
            self.assertEqual(ledger["meta"]["n_samples"], 1)
            self.assertEqual(ledger["sample_readiness"][0]["decoys_pruned"], 1)
            self.assertEqual(ledger["sample_readiness"][0]["unbinned_plasmid_rescue"], 1)
            self.assertEqual(ledger["sample_readiness"][0]["rescued_feature_count"], 1)
            self.assertEqual(ledger["sample_readiness"][0]["pathways_suppressed_fp_guard"], 1)
            self.assertFalse((audit_dir / "metauq_report.html").exists())
            self.assertTrue((audit_dir / "cohort_evidence_summary.tsv").exists())
            self.assertTrue((audit_dir / "exports" / "parslet_clean_prevalence.tsv").exists())

    def test_forecast_recovery_wild_strain_ood_guard_and_clinical_grade(self) -> None:
        with tempfile.TemporaryDirectory() as td:
            root = Path(td)
            stage_dir = root / "staged"
            audit_dir = root / "audit_out"
            stage_dir.mkdir()
            prof = root / "GUT01_sylph.tsv"
            header = (
                "Sample_file\tGenome_file\tTaxonomic_abundance\tSequence_abundance\tAdjusted_ANI\t"
                "Eff_cov\tANI_5-95_percentile\tEff_lambda\tLambda_5-95_percentile\tMedian_cov\t"
                "Mean_cov_geq1\tContainment_ind\tNaive_ANI\tkmers_reassigned\tContig_name\n"
            )
            # Simulate a 300-species human gut sample vs GTDB-R220:
            # 20 abundant wild strains (ANI=97%, Eff_cov=25x, raw containment ~0.38 = 0.97^31)
            # + 280 rare <0.5x species
            lines = [header]
            for i in range(20):
                lines.append(
                    f"g1\tGCF_ABUND_{i:02d}.fna\t3.0\t3.0\t97.0\t25.0\tNA\t1.0\tNA\t25\t25\t380/1000\t97.0\t2\tc{i}\n"
                )
            for i in range(280):
                lines.append(
                    f"g1\tGCF_RARE_{i:03d}.fna\t0.05\t0.05\t96.5\t0.3\tNA\t0.1\tNA\t1\t1\t40/1000\t96.5\t10\tr{i}\n"
                )
            prof.write_text("".join(lines))

            p = build_parser()
            fc_out = stage_dir / "GUT01_ko_recovery_forecast.tsv"
            args = p.parse_args(["forecast-recovery", "--sylph-profile", str(prof), "--output", str(fc_out)])
            args.func(args)
            with fc_out.open() as fh:
                rows = {r["assembly_accession"]: r for r in csv.DictReader(fh, delimiter="\t")}
            self.assertGreaterEqual(float(rows["GCF_ABUND_00"]["expected_ko_recall"]), 0.60)
            self.assertEqual(rows["GCF_RARE_000"]["risk_tier"], "assembly_blindspot")

            args = p.parse_args(["audit", "--input-dir", str(stage_dir), "--output-dir", str(audit_dir)])
            args.func(args)
            ledger = json.loads((audit_dir / "cohort_evidence_ledger.json").read_text())
            s = ledger["sample_readiness"][0]
            self.assertEqual(s["predicted_assemblable_mags"], 20)
            self.assertEqual(s["assembly_grade"], "A")


if __name__ == "__main__":
    unittest.main()
