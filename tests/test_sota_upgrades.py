"""Tests for MetaUQ SOTA upgrades, UQ wiring, autotune, export, no-HTML policy, and TOFU-MAaPO ingestion."""
from __future__ import annotations

import csv
import gzip
import json
import tempfile
import unittest
from pathlib import Path

from src.metauq_cli import build_parser
from src.metauq_nfcore import ingest_nfcore_mag_outputs, is_nfcore_mag_dir

REPO = Path(__file__).resolve().parents[1]


class TestSotaUpgrades(unittest.TestCase):
    def test_calibrate_replicon_with_jgi_coverage_matrix_flags_host_mismatch(self) -> None:
        with tempfile.TemporaryDirectory() as td:
            root = Path(td)
            inp = root / "contigs.tsv"
            cov = root / "cohort_depth.txt"
            out_c = root / "out_contigs.tsv"
            out_s = root / "out_summary.tsv"

            inp.write_text(
                "contig_id\tlength_bp\tbin_id\tplasmid_score\n"
                "chr_1\t50000\tbin.1\t0.02\n"
                "pls_good\t6000\tbin.1\t0.92\n"
                "pls_bad\t5000\tbin.1\t0.91\n"
            )
            cov.write_text(
                "contigName\tcontigLen\ttotalAvgDepth\tS1.bam\tS1.bam-var\tS2.bam\tS2.bam-var\tS3.bam\tS3.bam-var\n"
                "chr_1\t50000\t20.0\t10.0\t1.0\t20.0\t1.0\t30.0\t1.0\n"
                "pls_good\t6000\t20.0\t12.0\t1.0\t22.0\t1.0\t32.0\t1.0\n"
                "pls_bad\t5000\t20.0\t30.0\t1.0\t20.0\t1.0\t10.0\t1.0\n"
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
                    "--coverage-matrix",
                    str(cov),
                ]
            )
            args.func(args)
            rows = {r["contig_id"]: r for r in csv.DictReader(out_c.open(), delimiter="\t")}
            self.assertEqual(rows["pls_good"]["metauq_action"], "binned_plasmid_host_confirmed")
            self.assertEqual(rows["pls_bad"]["metauq_action"], "binned_plasmid_host_mismatch_alert")
            self.assertGreater(float(rows["pls_good"]["host_coabundance_r"]), 0.99)
            self.assertLess(float(rows["pls_bad"]["host_coabundance_r"]), -0.99)

    def test_summarize_and_calibrate_pathways_end_to_end(self) -> None:
        with tempfile.TemporaryDirectory() as td:
            root = Path(td)
            kofam = root / "MAG1.kofam.tsv"
            kofam.write_text(
                "# gene KO thr score E-value\n"
                "*\tg1\tK00956\t100.0\t180.0\t1e-40\n"
                "*\tg2\tK00957\t100.0\t160.0\t1e-35\n"
                "*\tg3\tK00860\t100.0\t150.0\t1e-30\n"
            )
            cm2 = root / "MAG1.checkm2.tsv"
            cm2.write_text("Name\tCompleteness\tContamination\nMAG1\t80.0\t1.0\n")
            pw_tsv = root / "MAG1_pathways.tsv"
            cal_tsv = root / "MAG1_calibrated_pathways.tsv"

            p = build_parser()
            a1 = p.parse_args(
                [
                    "summarize-pathways",
                    "--annotations",
                    str(kofam),
                    "--checkm2",
                    str(cm2),
                    "--output",
                    str(pw_tsv),
                ]
            )
            a1.func(a1)
            a2 = p.parse_args(
                [
                    "calibrate-pathways",
                    "--input",
                    str(pw_tsv),
                    "--output",
                    str(cal_tsv),
                    "--tau",
                    "0.30",
                    "--focus-modules",
                    "M00176",
                ]
            )
            a2.func(a2)
            rows = {r["module"]: r for r in csv.DictReader(cal_tsv.open(), delimiter="\t")}
            self.assertIn("M00176", rows)
            self.assertEqual(rows["M00176"]["imputation_gate"], "observed_positive")
            self.assertEqual(rows["M00176"]["focus_flag"], "focus_module")
            self.assertGreater(float(rows["M00176"]["metauq_calibrated"]), 0.5)

    def test_auto_tune_infers_habitat_and_assembler(self) -> None:
        with tempfile.TemporaryDirectory() as td:
            root = Path(td)
            fq = root / "S1_R1.fastq.gz"
            with gzip.open(fq, "wt") as fh:
                for i in range(10):
                    fh.write(f"@r{i}\n" + ("ACGT" * 35) + "\n+\n" + ("I" * 140) + "\n")
            sylph = root / "S1_sylph.tsv"
            sylph.write_text(
                "Sample_file\tGenome_file\tTaxonomic_abundance\tContig_name\n"
                "S1\tFaecalibacterium_prausnitzii.fna\t42.0\tc1\n"
            )
            out_json = root / "tune.json"
            args = build_parser().parse_args(
                ["auto-tune", "--fastqs", str(fq), "--sylph-profiles", str(sylph), "--ram-gb", "128", "--output", str(out_json)]
            )
            args.func(args)
            data = json.loads(out_json.read_text())
            self.assertEqual(data["recommended"]["semibin_environment"], "human_gut")
            self.assertEqual(data["recommended"]["sr_assembler"], "metaspades")

    def test_export_downstream_bundle_complete(self) -> None:
        with tempfile.TemporaryDirectory() as td:
            root = Path(td)
            res = root / "results"
            (res / "v1_nrmag_quant").mkdir(parents=True)
            (res / "v1_votu_quant").mkdir(parents=True)
            (res / "auto" / "taxonomy" / "classification").mkdir(parents=True)

            (res / "v1_nrmag_quant" / "S01_nrmag_abundance.tsv").write_text(
                "Genome\tRelative Abundance (%)\tMean\tCovered Fraction\n"
                "S01__bin00001\t65.0\t20.0\t0.95\n"
            )
            (res / "v1_votu_quant" / "S01_votu_abundance.tsv").write_text(
                "Genome\tRelative Abundance (%)\tMean\tCovered Fraction\n"
                "vOTU_00001\t12.0\t8.0\t0.90\n"
            )
            (res / "auto" / "taxonomy" / "classification" / "gtdbtk.bac120.summary.tsv").write_text(
                "user_genome\tclassification\n"
                "S01__bin00001\td__Bacteria;p__Bacillota;c__Clostridia;o__Oscillospirales;f__Ruminococcaceae;g__Faecalibacterium;s__Faecalibacterium prausnitzii\n"
            )

            exp_dir = root / "export_out"
            p = build_parser()
            args = p.parse_args(["export", "--results-dir", str(res), "--output-dir", str(exp_dir)])
            args.func(args)

            status = json.loads((exp_dir / "export_status.json").read_text())
            self.assertEqual(status["status"], "complete")
            biom = json.loads((exp_dir / "metauq_biom.json").read_text())
            self.assertEqual(biom["shape"], [1, 1])
            self.assertTrue((exp_dir / "merged_votu_abundance.tsv").is_file())
            self.assertTrue((exp_dir / "load_phyloseq.R").is_file())
            self.assertTrue((exp_dir / "load_anndata.py").is_file())

    def test_no_interactive_html_report(self) -> None:
        self.assertFalse((REPO / "src/metauq_report.py").exists())
        cfg = (REPO / "nextflow.config").read_text()
        schema = json.loads((REPO / "nextflow_schema.json").read_text())["properties"]
        self.assertNotIn("enable_report", cfg)
        self.assertNotIn("enable_report", schema)
        with self.assertRaises(SystemExit):
            build_parser().parse_args(["report", "--results-dir", ".", "--output", "out.html"])

    def test_tofu_maapo_directory_ingestion(self) -> None:
        with tempfile.TemporaryDirectory() as td:
            root = Path(td)
            tofu = root / "tofu_out"
            (tofu / "megahit").mkdir(parents=True)
            (tofu / "magscot").mkdir(parents=True)
            (tofu / "megahit" / "S01.contigs.fa").write_text(">c1\nACGTACGT\n>c2_plasmid\nTGCATGCA\n")
            (tofu / "magscot" / "S01.contig_to_bin.tsv").write_text("contig_id\tbin_id\nc1\tS01_magscot_1\n")

            self.assertTrue(is_nfcore_mag_dir(tofu))
            out = root / "ingested"
            samples = ingest_nfcore_mag_outputs(tofu, out)
            self.assertEqual(samples, ["S01"])
            rows = {r["contig_id"]: r for r in csv.DictReader((out / "S01_contigs.tsv").open(), delimiter="\t")}
            self.assertEqual(rows["c1"]["bin_id"], "S01_magscot_1")
            self.assertEqual(rows["c2_plasmid"]["bin_id"], "unbinned")

    def test_sota_modules_and_params_wired(self) -> None:
        cfg = (REPO / "nextflow.config").read_text()
        schema = json.loads((REPO / "nextflow_schema.json").read_text())["properties"]
        sota = (REPO / "nextflow/modules/sota_modules.nf").read_text()
        for param in ("sr_assembler", "bin_refiner", "enable_vamb", "enable_metabat2", "enable_multi_sample_binning", "enable_reassemble_bins", "enable_singlem", "enable_humann", "enable_kraken2", "enable_export", "skip_missing_dbs"):
            self.assertIn(param, cfg)
            self.assertIn(param, schema)
        for proc in ("V1_METASPADES_ASSEMBLE", "V1_PYPOLCA_POLISH", "V1_VAMB_BIN", "V1_DASTOOL_REFINE", "V1_BINETTE_ENSEMBLE_REFINE", "V1_SPADES_REASSEMBLE_BINS", "V1_SINGLEM_PROFILE", "V1_SINGLEM_APPRAISE", "V1_HUMANN_PROFILE", "V1_KRAKEN2_PROFILE"):
            self.assertIn(f"process {proc}", sota)


if __name__ == "__main__":
    unittest.main()
