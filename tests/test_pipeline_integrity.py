import csv
import json
import tempfile
import unittest
from pathlib import Path

from src.metauq_audit import build_cohort_audit, run_preflight_guard_report
from src.metauq_cli import build_parser
from src.metauq_guards import (
    TERMINAL_STATES,
    classify_sample_terminal_state,
    validate_cohort_metadata,
)
from src.metauq_nfcore import ingest_nfcore_mag_outputs
from src.metauq_verify import verify_stage_deliverable, write_verification_receipt

REPO = Path(__file__).resolve().parents[1]


class TestPipelineIntegrity(unittest.TestCase):
    def test_five_state_sample_terminal_taxonomy(self) -> None:
        self.assertEqual(
            TERMINAL_STATES,
            ("SUCCESS", "NOT_DETECTED", "MISSING_REF", "INSUFFICIENT_EVIDENCE", "STEP_FAILED"),
        )
        self.assertEqual(classify_sample_terminal_state(step_failed=True)[0], "STEP_FAILED")
        self.assertEqual(classify_sample_terminal_state(missing_reference=True)[0], "MISSING_REF")
        self.assertEqual(classify_sample_terminal_state(genomes_detected=0, contigs_or_features=0)[0], "NOT_DETECTED")
        self.assertEqual(
            classify_sample_terminal_state(genomes_detected=2, mean_ko_recovery=0.12)[0],
            "INSUFFICIENT_EVIDENCE",
        )
        self.assertEqual(
            classify_sample_terminal_state(genomes_detected=5, mean_ko_recovery=0.81)[0],
            "SUCCESS",
        )

    def test_preflight_guard_localizes_sample_group_denominator_db_and_split_errors(self) -> None:
        with tempfile.TemporaryDirectory() as td:
            root = Path(td)
            ss = root / "samplesheet.csv"
            ss.write_text(
                "sample_id,group_id,fastq_1,fastq_2\n"
                "S1,grpA,S1_R1.fq.gz,S1_R2.fq.gz\n"
                "S2,grpB,S2_R1.fq.gz,S2_R2.fq.gz\n"
            )
            manifest = root / "corrupt_manifest.tsv"
            manifest.write_text(
                "sample_id\tgroup_id\tsubject_id\tsplit\tabundance_denominator\treference_version\tinput_source\n"
                "S1\tgrpA\tP100\ttrain\ttaxonomic_pct\tgtdb_r220\tS1_R1.fq.gz\n"
                "S2\tgrpWRONG\tP100\tval\tsequence_pct\tgtdb_r214\tS2_R1.fq.gz\n"
            )
            out = root / "preflight_out"
            report, violations = run_preflight_guard_report(manifest, out, ss)
            self.assertEqual(report["guardrail_status"], "FAILED")
            checks = {v.check: v for v in violations}
            self.assertIn("sample_group_mismatch", checks)
            self.assertIn("S2", checks["sample_group_mismatch"].sample_ids)
            self.assertIn("S2_R1.fq.gz", checks["sample_group_mismatch"].input_sources)
            self.assertIn("subject_split_leakage", checks)
            self.assertIn("mixed_abundance_denominator", checks)
            self.assertIn("mixed_reference_version", checks)
            self.assertTrue((out / "preflight_guard_report.json").exists())
            self.assertTrue((out / "preflight_guard_report.html").exists())

            # CLI must exit non-zero before downstream compute
            args = build_parser().parse_args(
                ["preflight-guard", "--manifest", str(manifest), "--samplesheet", str(ss), "--output-dir", str(out)]
            )
            with self.assertRaises(SystemExit):
                args.func(args)

    def test_stage_provenance_receipts_aggregated_into_audit_ledger_and_html(self) -> None:
        with tempfile.TemporaryDirectory() as td:
            root = Path(td)
            staged = root / "staged"
            staged.mkdir()
            fa = staged / "S1_contigs.fa"
            fa.write_text(">c1\nACGTACGT\n")
            res = verify_stage_deliverable(
                stage="megahit_assembly",
                path=fa,
                kind="fasta",
                min_records=1,
                input_sources=["S1_R1.fq.gz", "S1_R2.fq.gz"],
                container_or_tool_version="megahit:1.2.9",
                db_version="denovo",
            )
            write_verification_receipt(res, staged / "S1_assembly.verified.json")

            # Also add a minimal forecast file for S1 so S1 is SUCCESS
            (staged / "S1_ko_recovery_forecast.tsv").write_text(
                "sample_id\tgenome\teff_cov\texpected_ko_recall\trisk_tier\n"
                "S1\tGCF_1\t15.0\t0.85\trecoverable\n"
            )
            audit_out = root / "audit_out"
            ledger, violations = build_cohort_audit(staged, audit_out)
            self.assertEqual(violations, [])
            self.assertEqual(ledger["meta"]["n_stage_receipts"], 1)
            prov = ledger["stage_provenance"][0]
            self.assertEqual(prov["input_sources"], ["S1_R1.fq.gz", "S1_R2.fq.gz"])
            self.assertEqual(prov["container_or_tool_version"], "megahit:1.2.9")
            self.assertEqual(prov["db_version"], "denovo")
            self.assertEqual(len(prov["sha256"]), 64)
            self.assertEqual(ledger["sample_readiness"][0]["terminal_state"], "SUCCESS")

            html_txt = (audit_out / "metauq_report.html").read_text()
            self.assertIn("Per-Stage Provenance", html_txt)
            self.assertIn("megahit:1.2.9", html_txt)

    def test_native_nfcore_mag_ingestion(self) -> None:
        with tempfile.TemporaryDirectory() as td:
            root = Path(td)
            nf = root / "nfcore_mag_out"
            (nf / "Assembly" / "MEGAHIT").mkdir(parents=True)
            (nf / "GenomeBinning" / "MetaBAT2" / "bins").mkdir(parents=True)

            (nf / "Assembly" / "MEGAHIT" / "MEGAHIT-S01.contigs.fa").write_text(
                ">k141_1\n" + ("ACGT" * 2500) + "\n>k141_plasmid_2\n" + ("TGCA" * 1000) + "\n"
            )
            (nf / "GenomeBinning" / "MetaBAT2" / "bins" / "MEGAHIT-MetaBAT2-S01.1.fa").write_text(
                ">k141_1\n" + ("ACGT" * 2500) + "\n"
            )

            out = root / "ingested"
            samples = ingest_nfcore_mag_outputs(nf, out)
            self.assertEqual(samples, ["S01"])
            rows = list(csv.DictReader((out / "S01_contigs.tsv").open(), delimiter="\t"))
            self.assertEqual(len(rows), 2)
            by_id = {r["contig_id"]: r for r in rows}
            self.assertEqual(by_id["k141_1"]["bin_id"], "MEGAHIT-MetaBAT2-S01.1.fa")
            self.assertEqual(by_id["k141_plasmid_2"]["bin_id"], "unbinned")
            self.assertGreaterEqual(float(by_id["k141_plasmid_2"]["plasmid_score"]), 0.70)



    def test_configurable_ani_af_qc_and_pruning_parameters_wired(self):
        cfg = (REPO / "nextflow.config").read_text()
        schema = json.loads((REPO / "nextflow_schema.json").read_text())
        cohort_nf = (REPO / "nextflow/modules/cohort_nrmag.nf").read_text()
        stack_nf = (REPO / "nextflow/workflows/v1_reference_stack.nf").read_text()
        mod_nf = (REPO / "nextflow/modules/metauq/metauq_modules.nf").read_text()

        expected_params = [
            "derep_ani",
            "derep_af",
            "mag_min_completeness",
            "mag_max_contamination",
            "coverm_min_covered_fraction",
            "min_contig_len",
            "semibin_environment",
            "prune_min_ani",
            "prune_min_eff_cov",
            "prune_min_containment_frac",
            "prune_max_reassigned_frac",
            "skip_qc",
            "skip_fastp",
            "skip_host_removal",
            "save_clean_reads",
            "fastp_q",
            "fastp_min_len",
        ]
        schema_props = schema.get("properties", {})
        for p in expected_params:
            self.assertIn(p, cfg, f"Missing {p} in nextflow.config")
            self.assertIn(p, schema_props, f"Missing {p} in nextflow_schema.json")

        self.assertIn("params.derep_ani", cohort_nf)
        self.assertIn("params.derep_af", cohort_nf)
        self.assertIn("params.mag_min_completeness", cohort_nf)
        self.assertIn("params.mag_max_contamination", cohort_nf)
        self.assertIn("params.coverm_min_covered_fraction", cohort_nf)
        self.assertIn("process V1_FASTP_TRIM", stack_nf)
        self.assertIn("process V1_MINIMAP2_DEHOST", stack_nf)
        self.assertIn("params.semibin_environment", stack_nf)
        self.assertIn("params.min_contig_len", stack_nf)
        self.assertIn("params.prune_min_ani", mod_nf)
        self.assertIn("params.prune_min_eff_cov", mod_nf)

if __name__ == "__main__":
    unittest.main()
