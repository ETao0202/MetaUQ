"""End-to-end tests for MetaUQ unified input discovery, ambiguity guards, automatic plan.json, 6-state evaluation, vRhyme/PHAMB, and multi-input Nextflow stubs."""
from __future__ import annotations

import csv
import gzip
import json
import shutil
import tempfile
import unittest
from pathlib import Path

from src.metauq_index import evaluate_cohort_index
from src.metauq_orchestrator import (
    AmbiguousInputError,
    _detect_host_resources,
    _expand_third_party_dir,
    _write_auto_resource_config,
    build_auto_plan,
    discover_inputs,
    launch_unified_auto,
    resolve_container_runtime,
    scan_databases,
)

REPO = Path(__file__).resolve().parents[1]


def _write_fq(path: Path, header: str = "@read1") -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    seq = "ACGT" * 20
    qual = "I" * len(seq)
    opener = gzip.open if path.suffix == ".gz" else open
    with opener(path, "wt", encoding="utf-8") as fh:
        fh.write(f"{header}\n{seq}\n+\n{qual}\n")


def _write_fa(path: Path, records: list[tuple[str, str]]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text("".join(f">{name}\n{seq}\n" for name, seq in records), encoding="utf-8")


def _make_full_mock_dbs(db_root: Path) -> None:
    (db_root / "checkm2_db").mkdir(parents=True)
    (db_root / "checkm2_db" / "uniref100.KO.1.dmnd").write_text("dmnd\n")
    (db_root / "gtdbtk_db" / "metadata").mkdir(parents=True)
    (db_root / "gtdbtk_db" / "metadata" / "metadata.txt").write_text("VERSION_DATA=r220\n")
    (db_root / "gunc_db").mkdir(parents=True)
    (db_root / "gunc_db" / "gunc_db_progenomes2.1.dmnd").write_text("dmnd\n")
    (db_root / "bakta_db").mkdir(parents=True)
    (db_root / "bakta_db" / "version.json").write_text("{}\n")
    (db_root / "eggnog_db").mkdir(parents=True)
    (db_root / "eggnog_db" / "eggnog.db").write_text("db\n")
    (db_root / "eggnog_db" / "eggnog_proteins.dmnd").write_text("dmnd\n")
    (db_root / "dbcan_db").mkdir(parents=True)
    (db_root / "dbcan_db" / "CAZy.dmnd").write_text("dmnd\n")
    (db_root / "kofam_db" / "profiles").mkdir(parents=True)
    (db_root / "kofam_db" / "ko_list").write_text("K00001\n")
    (db_root / "genomad_db").mkdir(parents=True)
    (db_root / "genomad_db" / "version.txt").write_text("1.7\n")
    (db_root / "checkv_db" / "genome_db").mkdir(parents=True)
    (db_root / "eukcc_db" / "db_base").mkdir(parents=True)
    (db_root / "eukcc_db" / "db_base" / "db_info.json").write_text("{}\n")
    (db_root / "singlem_db").mkdir(parents=True)
    (db_root / "singlem_db" / "CONTENTS.json").write_text("{}\n")
    (db_root / "gtdb-r220-c200-dbv1.syldb").write_text("syldb\n")
    (db_root / "micom_medium.tsv").write_text("reaction\tflux\nEX_glc__D_e\t10.0\n")


class TestUnifiedAutomation(unittest.TestCase):
    def test_input_recognition_across_se_hybrid_bins_contigs_and_third_party(self) -> None:
        with tempfile.TemporaryDirectory() as td:
            root = Path(td)

            # 1. Bare FASTA triggers clear ambiguity error unless role specified
            bare_fa = root / "ambig.fa"
            _write_fa(bare_fa, [("c1", "ACGTACGT"), ("c2", "TGCATGCA")])
            with self.assertRaises(AmbiguousInputError) as cm:
                discover_inputs(str(bare_fa))
            self.assertIn("--input-role", str(cm.exception))

            # Explicit roles resolve cleanly
            self.assertEqual(discover_inputs(str(bare_fa), input_role="contigs")[0]["source"], "contigs_only")
            self.assertEqual(discover_inputs(str(bare_fa), input_role="genome")[0]["source"], "genome")

            # 2. Single-end short FASTQ file recognized cleanly
            se_fq = root / "se_sample.fastq.gz"
            _write_fq(se_fq, "@NS500:1:2:3:4 1:N:0:1")
            se = discover_inputs(str(se_fq))
            self.assertEqual(se[0]["source"], "short_se")

            # 3. Hybrid directory auto-linking when sample prefix matches short + HiFi
            hyb_dir = root / "hybrid_dir"
            _write_fq(hyb_dir / "S1_R1.fastq.gz", "@r1/1")
            _write_fq(hyb_dir / "S1_R2.fastq.gz", "@r1/2")
            _write_fq(hyb_dir / "S1_hifi.fastq.gz", "@m64001/1/ccs")
            hyb = discover_inputs(str(hyb_dir))
            self.assertEqual(len(hyb), 1)
            self.assertEqual(hyb[0]["source"], "hybrid")
            self.assertEqual(hyb[0]["long_read_platform"], "hifi")

            # 4. Existing third-party directory (metaWRAP & nf-core/mag dual bins + contigs)
            mw_dir = root / "metawrap_run"
            _write_fa(mw_dir / "BIN_REFINEMENT" / "metawrap_50_10_bins" / "bin.1.fa", [("c1", "ACGTACGT")])
            mw = discover_inputs(str(mw_dir))
            self.assertEqual(mw[0]["source"], "external_artifacts")
            self.assertEqual(mw[0]["external_layout"], "metawrap")

            nf_dir = root / "nfcore_run"
            _write_fa(nf_dir / "Assembly" / "MEGAHIT" / "MEGAHIT-S01.contigs.fa", [("c1", "ACGTACGT")])
            _write_fa(nf_dir / "GenomeBinning" / "SemiBin2" / "bins" / "SemiBin_0.fa", [("c1", "ACGTACGT")])
            nf = discover_inputs(str(nf_dir))
            self.assertEqual(nf[0]["external_layout"], "nfcore_mag")
            expanded = _expand_third_party_dir(nf_dir, "auto")
            self.assertTrue(any("bins_dir" in r for r in expanded))
            self.assertTrue(any("contigs" in r for r in expanded))

            # 5. Bundled default micom_medium fallback + container runtime resolution
            db_no_med = root / "dbs_no_med"
            db_no_med.mkdir()
            dbs = scan_databases(db_no_med)
            self.assertTrue(dbs["micom_medium"]["available"])
            self.assertEqual(dbs["micom_medium"]["reason"], "bundled_default")
            self.assertEqual(resolve_container_runtime("docker"), "docker")
            self.assertEqual(resolve_container_runtime(stub_run=True), "none")

    def test_automatic_plan_and_incremental_change_detection(self) -> None:
        with tempfile.TemporaryDirectory() as td:
            root = Path(td)
            bins = root / "sample_bins"
            _write_fa(bins / "mag1.fa", [("c1", "ACGTACGT" * 200)])
            _write_fq(root / "S_se.fastq.gz", "@read1")
            csv_path = root / "inputs.csv"
            csv_path.write_text(
                "sample_id,domain,single_reads,bins_dir\n"
                f"S_se,bacteria,{root / 'S_se.fastq.gz'},\n"
                f"S_bins,bacteria,,{bins}\n"
            )
            db_root = root / "dbs"
            _make_full_mock_dbs(db_root)
            # Remove bakta_db intentionally to verify missing_database does not stop CarveMe GEM
            shutil.rmtree(db_root / "bakta_db")

            outdir = root / "out"
            plan1 = build_auto_plan(str(csv_path), outdir, db_root=db_root, hash_inputs=True)
            self.assertTrue((outdir / "plan.json").is_file())
            self.assertFalse(plan1["execution"]["auto_resume_detected"])
            self.assertEqual(sorted(plan1["incremental_diff"]["changed_inputs"]), ["S_bins", "S_se"])

            # Check missing_input vs missing_database vs scheduled
            bins_plan = plan1["per_sample_plan"]["S_bins"]
            self.assertEqual(bins_plan["abundance_nrmag"]["status"], "missing_input")
            self.assertEqual(bins_plan["community_micom"]["status"], "missing_input")
            self.assertEqual(bins_plan["annotate_bakta"]["status"], "missing_database")
            self.assertEqual(bins_plan["gem_carveme"]["status"], "scheduled")
            self.assertEqual(plan1["per_sample_plan"]["S_se"]["virome_assembly"]["status"], "planned_gap")

            # Re-run unchanged -> incremental diff marks zero changes
            plan2 = build_auto_plan(str(csv_path), outdir, db_root=db_root, hash_inputs=True)
            self.assertTrue(plan2["execution"]["auto_resume_detected"])
            self.assertEqual(plan2["incremental_diff"]["changed_inputs"], [])
            self.assertEqual(sorted(plan2["incremental_diff"]["reused_unchanged_inputs"]), ["S_bins", "S_se"])

            # Modify ONLY S_se reads -> only S_se marked for recomputation
            _write_fq(root / "S_se.fastq.gz", "@read1_updated")
            plan3 = build_auto_plan(str(csv_path), outdir, db_root=db_root, hash_inputs=True)
            self.assertEqual(plan3["incremental_diff"]["changed_inputs"], ["S_se"])
            self.assertEqual(plan3["incremental_diff"]["reused_unchanged_inputs"], ["S_bins"])

    def test_six_state_evaluator_distinguishes_placeholder_and_measured_zero(self) -> None:
        with tempfile.TemporaryDirectory() as td:
            root = Path(td)
            fa = root / "b1.fa"
            _write_fa(fa, [("c1", "ACGTACGT")])
            csv_path = root / "bins.csv"
            csv_path.write_text(f"sample_id,domain,genome\nS1,bacteria,{fa}\n")
            db_root = root / "dbs"
            _make_full_mock_dbs(db_root)

            outdir = root / "out"
            plan = build_auto_plan(str(csv_path), outdir, db_root=db_root)

            # Valid GEM XML vs corrupted placeholder XML and valid CheckM2 vs empty Bakta
            gem_xml = outdir / "auto" / "gem" / "S1__input.xml"
            gem_xml.parent.mkdir(parents=True)
            gem_xml.write_text('<?xml version="1.0"?><sbml level="3"></sbml>\n')

            cm2 = outdir / "auto" / "quality" / "S1.batch_checkm2.tsv"
            cm2.parent.mkdir(parents=True)
            cm2.write_text("Name\tCompleteness\tContamination\nS1__input\t95.0\t1.0\n")

            bakta_empty = outdir / "auto" / "annotation" / "S1__input.bakta" / "S1__input.gff3"
            bakta_empty.parent.mkdir(parents=True)
            bakta_empty.write_text("")  # Empty artifact -> must be marked failed!

            idx = evaluate_cohort_index(outdir, plan)
            steps = idx["samples"]["S1"]["steps"]
            self.assertEqual(steps["gem_carveme"]["state"], "valid_product")
            self.assertEqual(steps["quality_checkm2"]["state"], "valid_product")
            self.assertEqual(steps["annotate_bakta"]["state"], "failed")
            self.assertEqual(steps["abundance_nrmag"]["state"], "missing_input")
            self.assertEqual(steps["community_micom"]["state"], "missing_input")
            self.assertTrue((outdir / "INDEX.md").is_file())
            self.assertTrue((outdir / "cohort_index.json").is_file())
            self.assertTrue((outdir / "cohort_summary.tsv").is_file())
            self.assertEqual(list(outdir.glob("*.html")), [])

    @unittest.skipUnless(shutil.which("nextflow") is not None, "Nextflow binary required for stub launch")
    def test_end_to_end_stub_across_multiple_input_routes_and_resume(self) -> None:
        with tempfile.TemporaryDirectory() as td:
            root = Path(td)
            d = root / "inputs"
            _write_fq(d / "pe_R1.fastq.gz", "@pe/1")
            _write_fq(d / "pe_R2.fastq.gz", "@pe/2")
            _write_fq(d / "se.fastq.gz", "@se1")
            _write_fq(d / "hyb_R1.fastq.gz", "@hyb/1")
            _write_fq(d / "hyb_R2.fastq.gz", "@hyb/2")
            _write_fq(d / "hyb_hifi.fastq.gz", "@m64001/1/ccs")
            _write_fa(d / "asm.fa", [("c1", "ACGTACGT")])
            (d / "asm.bam").write_bytes(b"BAM\x01stub")
            _write_fa(d / "bins_only" / "mag1.fa", [("m1", "ACGTACGT")])
            _write_fa(d / "vir.fa", [("v1", "GGCCAATTGGCC")])

            csv_path = root / "multi_inputs.csv"
            csv_path.write_text(
                "sample_id,library_id,domain,read_type,fastq_1,fastq_2,single_reads,long_reads,contigs,bam,bins_dir,viral_contigs\n"
                f"SamplePE,pe,bacteria,,{d / 'pe_R1.fastq.gz'},{d / 'pe_R2.fastq.gz'},,,,,,\n"
                f"SampleSE,se,bacteria,,,,{d / 'se.fastq.gz'},,,,,\n"
                f"SampleHyb,hyb,bacteria,hifi,{d / 'hyb_R1.fastq.gz'},{d / 'hyb_R2.fastq.gz'},,{d / 'hyb_hifi.fastq.gz'},,,,\n"
                f"SampleCB,cb,bacteria,,,,,,{d / 'asm.fa'},{d / 'asm.bam'},,\n"
                f"SampleBins,bins,bacteria,,,,,,,,{d / 'bins_only'},\n"
                f"SampleVir,vir,virus,,,,,,,,,{d / 'vir.fa'}\n"
            )
            db_root = root / "dbs"
            _make_full_mock_dbs(db_root)
            outdir = root / "multi_stub_out"

            rc, res = launch_unified_auto(
                str(csv_path),
                outdir,
                db_root=db_root,
                executor="local",
                runtime="none",
                stub_run=True,
                hash_inputs=True,
            )
            self.assertEqual(rc, 0)
            self.assertTrue((outdir / "plan.json").is_file())
            self.assertTrue((outdir / "INDEX.md").is_file())
            self.assertTrue((outdir / "cohort_index.json").is_file())
            self.assertTrue((outdir / "cohort_summary.tsv").is_file())

            trace_text = (outdir / "pipeline_info" / "execution_trace.tsv").read_text()
            for expected_proc in (
                "V1_FASTP_TRIM",
                "V1_FASTP_SE",
                "AUTO_HYBRID_PYPOLCA",
                "AUTO_CHECKM2_BATCH",
                "V1_QUANTIFY_NRMAG_MATRIX",
                "AUTO_QUANTIFY_SE",
                "AUTO_BAKTA_MAG",
                "AUTO_CARVEME_MAG",
                "V1_GENOMAD_CLASSIFY",
                "V1_VRHYME_VIRAL_BIN",
                "V1_PHAMB_VIRAL_BIN",
                "V1_CHECKV_QUALITY",
            ):
                self.assertIn(expected_proc, trace_text)

            # Verify SampleBins without reads has abundance/community marked missing_input while GEM succeeded
            bins_steps = res["index"]["samples"]["SampleBins__bins"]["steps"]
            self.assertEqual(bins_steps["abundance_nrmag"]["state"], "missing_input")
            self.assertEqual(bins_steps["community_micom"]["state"], "missing_input")
            self.assertEqual(bins_steps["gem_carveme"]["state"], "valid_product")

            # Verify automatic breakpoint resume reuses cached Nextflow tasks
            rc2, res2 = launch_unified_auto(
                str(csv_path),
                outdir,
                db_root=db_root,
                executor="local",
                runtime="none",
                stub_run=True,
                hash_inputs=True,
            )
            self.assertEqual(rc2, 0)
            self.assertTrue(res2["plan"]["execution"]["auto_resume_detected"])
            with (outdir / "pipeline_info" / "execution_trace.tsv").open() as fh:
                statuses = {r["status"] for r in csv.DictReader(fh, delimiter="\t")}
            self.assertIn("CACHED", statuses)

    def test_from_step_annotation_prebuilt_mags_and_resource_guard(self) -> None:
        with tempfile.TemporaryDirectory() as td:
            root = Path(td)

            # 1. Host resource config clamps eggNOG/Bakta memory & maxForks cleanly
            cfg = _write_auto_resource_config(root / "auto_resources.config", 16, 64)
            cfg_txt = cfg.read_text(encoding="utf-8")
            self.assertIn("executor.cpus = 16", cfg_txt)
            self.assertIn("executor.memory = 64.GB", cfg_txt)
            self.assertIn("maxForks = 1", cfg_txt)  # 64 // 72 = 1 concurrent eggNOG
            cpus, mem = _detect_host_resources(max_cpus=4, max_memory_gb=16)
            self.assertLessEqual(cpus, 4)
            self.assertLessEqual(mem, 16)

            # 2. Multi-sample pre-built MAG subdirectories + step2 direct entry
            mags_root = root / "prebuilt_mags"
            _write_fa(mags_root / "PatientA" / "mag1.fa", [("c1", "ACGTACGT" * 200)])
            _write_fa(mags_root / "PatientB" / "mag2.fa", [("c2", "TGCATGCA" * 200)])
            discovered = discover_inputs(str(mags_root), from_step="step2", domain="bacteria")
            self.assertEqual([d["sample_id"] for d in discovered], ["PatientA", "PatientB"])
            self.assertTrue(all(d["source"] == "bins_dir" for d in discovered))

    @unittest.skipUnless(shutil.which("nextflow"), "Nextflow is required for stub execution test")
    def test_from_step_step2_stub_skips_qc_and_derep(self) -> None:
        with tempfile.TemporaryDirectory() as td:
            root = Path(td)
            mags_root = root / "prebuilt_mags"
            _write_fa(mags_root / "PatientA" / "mag1.fa", [("c1", "ACGTACGT" * 200)])
            _write_fa(mags_root / "PatientB" / "mag2.fa", [("c2", "TGCATGCA" * 200)])

            # 3. Direct Step-2 run skips binning, CheckM2, and dRep even when checkm2_db is absent
            db_root = root / "dbs_no_checkm2"
            _make_full_mock_dbs(db_root)
            shutil.rmtree(db_root / "checkm2_db")
            outdir = root / "step2_out"
            rc, res = launch_unified_auto(
                str(mags_root),
                outdir,
                domain="bacteria",
                from_step="step2",
                db_root=db_root,
                executor="local",
                runtime="none",
                stub_run=True,
                hash_inputs=True,
            )
            self.assertEqual(rc, 0)
            self.assertTrue(res["plan"]["execution"]["skip_mag_qc"])
            self.assertTrue(res["plan"]["execution"]["skip_mag_derep"])

            trace_text = (outdir / "pipeline_info" / "execution_trace.tsv").read_text(encoding="utf-8")
            self.assertNotIn("AUTO_CHECKM2_BATCH", trace_text)
            self.assertNotIn("V1_DEREP_NRMAG_SKANI", trace_text)
            for expected_proc in ("AUTO_BAKTA_MAG", "AUTO_KOFAM", "AUTO_BACTERIAL_EGGNOG", "AUTO_DBCAN", "V1_PANAROO_PANGENOME", "AUTO_CARVEME_MAG"):
                self.assertIn(expected_proc, trace_text)

    def test_eukcc_glob_and_humann4_guard(self) -> None:
        from src.metauq_registry import REGISTRY_BY_ID
        self.assertIn("euk_quality/{input_id}*_eukcc.tsv", REGISTRY_BY_ID["quality_eukcc"].output_globs)
        with tempfile.TemporaryDirectory() as td:
            db_root = Path(td)
            choco = db_root / "humann_db" / "chocophlan"
            choco.mkdir(parents=True)
            (choco / "SGB36751_pangenome90.fna.gz").write_bytes(b"mock")
            dbs = scan_databases(db_root)
            self.assertFalse(dbs["humann_db"]["available"])
            self.assertIn("HUMAnN 4", dbs["humann_db"]["reason"])


if __name__ == "__main__":
    unittest.main()
