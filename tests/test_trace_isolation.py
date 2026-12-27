"""Regression tests for input-scoped provenance and stage coverage."""
import csv
import json
from pathlib import Path
import tempfile
import unittest

from src.metauq_index import (
    REPORT_STAGE_COLUMNS,
    _read_trace,
    _trace_status_for_step,
    evaluate_cohort_index,
)
from src.metauq_registry import REGISTRY_BY_ID


class TraceIsolationTests(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.out = Path(tmp.name)

    def write(self, relative, text):
        path = self.out / relative
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_text(text, encoding="utf-8")
        return path

    def trace(self, *lines):
        return _read_trace(self.write(
            "pipeline_info/execution_trace.tsv",
            "name\tstatus\texit\tattempt\n" + "\n".join(lines) + "\n",
        ))

    def index(self, inputs, *steps, stub=False, **other):
        plan = {
            "samples": [
                {"input_id": iid, "sample_id": iid.split("__")[0], "source": "short", "domain": "auto"}
                for iid in inputs
            ],
            "per_sample_plan": {
                iid: {**{k: {"status": "scheduled"} for k in steps}, **other}
                for iid in inputs
            },
            "execution": {"stub_run": stub},
        }
        return evaluate_cohort_index(self.out, plan)

    def summary(self):
        with (self.out / "cohort_summary.tsv").open(encoding="utf-8") as stream:
            return list(csv.DictReader(stream, delimiter="\t"))

    def test_library_checkm2_batch_does_not_leak_to_parent(self):
        self.write("auto/quality/A__lib.batch_checkm2.tsv", "Name\tCompleteness\nA__lib__bin1\t99\n")
        rows = self.index(["A", "A__lib"], "quality_checkm2")["samples"]
        self.assertEqual(rows["A"]["steps"]["quality_checkm2"]["state"], "missing_input")
        self.assertEqual(rows["A__lib"]["steps"]["quality_checkm2"]["state"], "valid_product")

    def test_eukaryotic_annotation_requires_data_after_comments(self):
        report = self.write("auto/eukaryotic_functions/A__input.emapper.annotations", "#query\tseed\n")
        def state():
            return self.index(["A"], "annotate_eggnog")["samples"]["A"]["steps"]["annotate_eggnog"]["state"]
        self.assertEqual(state(), "failed")
        report.write_text("#query\tseed\nentry\tmatch\n")
        self.assertEqual(state(), "valid_product")

    def test_remag_zero_needs_matching_status_and_trace(self):
        self.write("auto/status.tsv",
                   "A\tA\tshort\teukaryote\teuk_binning\tno_bins\n"
                   "B\tB\tshort\teukaryote\teuk_binning\tno_bins\n")
        self.trace("AUTO_ANALYSIS:AUTO_REMAG (A)\tCOMPLETED\t0\t1")
        rows = self.index(["A", "B"], "binning_euk")["samples"]
        self.assertEqual(rows["A"]["steps"]["binning_euk"]["state"], "measured_zero")
        self.assertEqual(rows["B"]["steps"]["binning_euk"]["state"], "missing_input")

    def test_unrelated_last_row_cannot_invent_success_or_failure(self):
        for status in ("COMPLETED\t0", "FAILED\t1"):
            with self.subTest(status=status):
                self.trace(f"AUTO_ANALYSIS:V1_SAMTOOLS_SORT_INDEX (B)\t{status}")
                samples = self.index(["A", "B"], "mapping")["samples"]
                self.assertEqual(samples["A"]["steps"]["mapping"]["state"], "missing_input")
                own_state = "valid_product" if status.startswith("COMPLETED") else "failed"
                self.assertEqual(samples["B"]["steps"]["mapping"]["state"], own_state)

    def test_zero_receipts_and_header_are_consistent(self):
        self.write("auto/status.tsv",
                   "A\tA\tshort\tauto\tabundance\tno_passing_mags\n"
                   "A\tA\tshort\tauto\tbinning\tno_bins\n")
        for sample in ("A", "B"):
            self.write(f"v1_nrmag_quant/{sample}_nrmag_abundance.tsv", "Genome\tMean\n")
        samples = self.index(["A", "B"], "abundance_nrmag", "binning_prok")["samples"]
        self.assertEqual(samples["A"]["steps"]["abundance_nrmag"]["state"], "measured_zero")
        self.assertEqual(samples["A"]["steps"]["binning_prok"]["state"], "measured_zero")
        self.assertEqual(samples["B"]["steps"]["abundance_nrmag"]["state"], "failed")
        self.assertEqual(samples["B"]["steps"]["binning_prok"]["state"], "missing_input")
        self.trace("V1_QUANTIFY_NRMAG_MATRIX (A)\tFAILED\t1")
        failed = self.index(["A"], "abundance_nrmag")["samples"]["A"]["steps"]
        self.assertEqual(failed["abundance_nrmag"]["state"], "failed")

    def test_retry_replaces_only_its_own_attempt(self):
        trace = self.trace(
            "WF:V1_SAMTOOLS_SORT_INDEX (X)\tFAILED\t137\t1",
            "WF:V1_SAMTOOLS_SORT_INDEX (X)\tCACHED\t-\t2",
            "WF:V1_SAMTOOLS_SORT_INDEX (X)\tFAILED\t137\t1",
            "WF:V1_SAMTOOLS_SORT_INDEX (Y)\tABORTED\t-",
            "WF:V1_SAMTOOLS_SORT_INDEX (Y)\tCOMPLETED\t0",
            "WF:V1_SAMTOOLS_SORT_INDEX (Z)\tCOMPLETED\t2",
        )
        spec = REGISTRY_BY_ID["mapping"]
        for iid in ["X", "Y"]:
            self.assertEqual(_trace_status_for_step(spec, iid, trace), (True, False))
        self.assertEqual(_trace_status_for_step(spec, "Z", trace), (False, True))

    def test_exact_input_and_children_prefer_longest_registered_id(self):
        trace = self.trace(
            "WF:V1_SAMTOOLS_SORT_INDEX (A2)\tFAILED\t1",
            "WF:V1_SAMTOOLS_SORT_INDEX (A__lib__item)\tCACHED\t0",
            "WF:V1_SAMTOOLS_SORT_INDEX (A__lib2:part)\tFAILED\t1",
        )
        spec = REGISTRY_BY_ID["mapping"]
        ids = ("A", "A2", "A__lib", "A__lib2")
        self.assertEqual(_trace_status_for_step(spec, "A", trace, ids), (False, False))
        self.assertEqual(_trace_status_for_step(spec, "A__lib", trace, ids), (True, False))
        self.assertEqual(_trace_status_for_step(spec, "A__lib2", trace, ids), (False, True))

    def test_genuinely_shared_and_untagged_processes(self):
        trace = self.trace(
            "WF:AUTO_GUNC (catalog)\tFAILED\t1",
            "WF:V1_PANAROO_PANGENOME\tCACHED\t-",
            "WF:V1_SAMTOOLS_SORT_INDEX\tFAILED\t1",
            "WF:V1_GTDBTK_CLASSIFY (S2)\tFAILED\t1",
            "WF:V1_MULTIQC (cohort_multiqc)\tCOMPLETED\t0",
        )
        for step, expected in {
            "gunc_chimera": (False, True), "pangenome_panaroo": (True, False),
            "mapping": (False, False), "taxonomy_gtdbtk": (False, False),
            "qc_short": (False, False),
        }.items():
            with self.subTest(step=step):
                self.assertEqual(_trace_status_for_step(REGISTRY_BY_ID[step], "S", trace), expected)

    def test_status_events_never_leak_between_libraries(self):
        self.write(
            "auto/status.tsv",
            "A\tA__l2\tshort\tauto\tabundance\tno_passing_mags\n"
            "A\t\tshort\tauto\tabundance\tno_passing_mags\n"
            "B\t\tshort\tauto\tabundance\tno_passing_mags\n",
        )
        d = self.index(["A__l1", "A__l2", "B__l3"], "abundance_nrmag")
        states = {k: row["steps"]["abundance_nrmag"]["state"] for k, row in d["samples"].items()}
        self.assertEqual(states, {"A__l1": "missing_input", "A__l2": "measured_zero", "B__l3": "measured_zero"})

    def test_artifacts_are_owned_and_current_failure_overrides_file(self):
        self.write("auto/gem/A2__item.xml", "<sbml/>")
        self.write("auto/gem/A__one__item.xml", "<sbml/>")
        self.write("auto/gem/A__two__item.xml", "<sbml/>")
        self.write("v1_qc/multiqc/multiqc_data/summary", "cohort")
        self.write("euk_quality/A2/eukcc.csv", "id,value\nA2,1\n")
        self.trace("WF:AUTO_CARVEME_MAG (A__two__item)\tFAILED\t1")
        d = self.index(["A", "A2", "A__one", "A__two"], "gem_carveme", "qc_short", "quality_eukcc")
        samples = d["samples"]
        for step in ["gem_carveme", "qc_short", "quality_eukcc"]:
            self.assertEqual(samples["A"]["steps"][step]["state"], "missing_input")
        self.assertEqual(samples["A2"]["steps"]["quality_eukcc"]["state"], "valid_product")
        self.assertEqual(samples["A__one"]["steps"]["gem_carveme"]["state"], "valid_product")
        self.assertEqual(samples["A__two"]["steps"]["gem_carveme"]["state"], "failed")

    def test_absent_artifacts_and_incomplete_trace_do_not_prove_zero(self):
        self.trace(
            "WF:V1_CONTIG_MAP_STROBEALIGN (A)\tCOMPLETED\t0",
            "WF:V1_SYLPH_PROFILE (A)\tCOMPLETED\t0",
            "WF:V1_SYLPH_PROFILE (B)\tFAILED\t1",
        )
        self.write("v1_qc/fastp/A_fastp.json", "{}")
        self.write("v1_sylph/C_sylph.tsv", "")
        self.write("v1_sylph/D_sylph.tsv", "header\n")
        d = self.index(["A", "B", "C", "D"], "qc_short", "mapping", "sylph_profile", "assembly_short")
        for step in ["mapping", "sylph_profile", "assembly_short"]:
            self.assertEqual(d["samples"]["A"]["steps"][step]["state"], "missing_input")
        self.assertEqual(d["samples"]["C"]["steps"]["sylph_profile"]["state"], "failed")
        self.assertEqual(d["samples"]["D"]["steps"]["sylph_profile"]["state"], "measured_zero")

    def test_mixed_group_retains_products_but_reports_missing_and_failed_steps(self):
        for name in ("S1", "S2"):
            self.write(f"v1_sylph/{name}_sylph.tsv", "header\nvalue\n")
        self.trace("WF:V1_KRAKEN2_PROFILE (S2)\tFAILED\t1")
        d = self.index(
            ["S1", "S2"], "sylph_profile", "kraken2_profile",
            singlem_profile={"status": "missing_database", "reason": "singlem_db unavailable"},
        )
        self.assertEqual(d, json.loads((self.out / "cohort_index.json").read_text()))
        rows = self.summary()
        self.assertEqual(len(rows[0]), 4 + 2 * len(REPORT_STAGE_COLUMNS))
        self.assertEqual([r["taxonomy"] for r in rows], ["valid_product", "failed"])
        for row in rows:
            self.assertIn("missing_database: singlem_profile", row["taxonomy_detail"])
            coverage = d["samples"][row["input_id"]]["stage_steps"]["taxonomy"]
            self.assertEqual(coverage["valid_product"], ["sylph_profile"])
            self.assertEqual(coverage["missing_database"], ["singlem_profile"])
            self.assertEqual(coverage["not_applicable"], ["taxonomy_gtdbtk"])
        self.assertIn("Kraken2", rows[1]["taxonomy_detail"])
        self.assertEqual(d["samples"]["S2"]["stage_steps"]["taxonomy"]["failed"], ["kraken2_profile"])

    def test_status_receipt_does_not_stand_in_for_a_product(self):
        for name, status in [("A", "valid_no_hit"), ("B", "valid_product"), ("C", "valid_product")]:
            self.write(f"v1_phamb/{name}/{name}_phamb_status.tsv", f"sample_id\tstatus\n{name}\t{status}\n")
        self.write("v1_phamb/C/phamb_viral_bins/item.fa", "product")
        d = self.index(["A", "B", "C"], "virome_bin_phamb")
        outcomes = [row["steps"]["virome_bin_phamb"]["state"] for row in d["samples"].values()]
        self.assertEqual(outcomes, ["valid_no_hit", "failed", "valid_product"])

    def test_explicit_tag_column_and_shared_failure(self):
        self.write(
            "pipeline_info/execution_trace.tsv",
            "process\ttag\tstatus\texit\n"
            "WF:V1_FASTP_TRIM\tS\tCOMPLETED\t0\n"
            "WF:V1_MULTIQC\tcohort_multiqc\tFAILED\t1\n",
        )
        self.write("v1_qc/fastp/S_fastp.json", "{}")
        d = self.index(["S", "S2"], "qc_short")
        self.assertTrue(all(x["steps"]["qc_short"]["state"] == "failed" for x in d["samples"].values()))

    def test_stub_products_do_not_certify_real_routes(self):
        self.write("v1_qc/fastp/S_fastp.json", "{}")
        d = self.index(["S"], "qc_short", stub=True)
        self.assertEqual(d["verified_routes_summary"], [])
        self.assertTrue(d["stub_run"])
