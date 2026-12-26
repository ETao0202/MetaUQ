"""Resource lookup and attribution without a network connection."""
import tempfile
import unittest
from pathlib import Path

from src.metauq_orchestrator import build_auto_plan, scan_databases
from src.metauq_index import evaluate_cohort_index


class ResourceTests(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.root = Path(tmp.name).resolve()

    def write(self, name, content="fixture"):
        file = self.root / name
        file.parent.mkdir(parents=True, exist_ok=True)
        file.write_text(content)
        return file

    def test_singlem_zenodo_wrapper_and_payload(self):
        wrapper = self.write("singlem_db/example.smpkg.zb/CONTENTS.json", "{}").parent
        payload = self.write(wrapper / "payload_directory/CONTENTS.json", "{}").parent
        for overrides in (None, {"singlem_db": wrapper}, {"singlem_db": payload}):
            self.assertEqual(scan_databases(self.root, overrides)["singlem_db"]["path"], str(payload))

    def test_checkm2_download_layout_matches_explicit_file(self):
        index = self.write("checkm2_db/CheckM2_database/uniref100.KO.1.dmnd")
        for overrides in (None, {"checkm2_db": index}):
            self.assertEqual(scan_databases(self.root, overrides)["checkm2_db"]["path"], str(index))

    def test_kraken_needs_all_three_parts(self):
        for name in ("hash", "opts", "taxo"):
            self.write(f"kraken2_db/{name}.k2d")
            self.assertEqual(scan_databases(self.root)["kraken2_db"]["available"], name == "taxo")

    def test_humann_missing_or_incompatible_files(self):
        def scan():
            return scan_databases(self.root)["humann_db"]

        self.write("humann_db/chocophlan/test.v201901_v31.ffn.gz")
        self.assertIn("uniref", scan()["reason"])
        self.write("humann_db/uniref/uniref90_201901b_full.dmnd")
        self.assertTrue(scan()["available"])
        mpa = self.root / "external"
        mpa.mkdir()
        (self.root / "humann_db/metaphlan").symlink_to(mpa)
        self.assertFalse(scan()["available"])
        self.write(mpa / "mpa_vOct22_db.pkl")
        self.assertIn("incompatible", scan()["reason"])
        (mpa / "mpa_vOct22_db.pkl").rename(mpa / "mpa_vJun23_db.pkl")
        self.assertIn("incomplete", scan()["reason"])
        for part in ("1", "2", "3", "4", "rev.1", "rev.2"):
            self.write(mpa / f"mpa_vJun23_db.{part}.bt2l")
        self.assertTrue(scan()["available"])
        self.write(mpa / "mpa_v31_db.pkl")
        self.assertFalse(scan()["available"])

    def test_read_alias_does_not_replace_archive_accession(self):
        out = self.root / "output"
        sheet = self.write("samples.csv", "sample_id,accession\nAlias,ERR123456\n")

        def make_plan():
            return build_auto_plan(str(sheet), out, analyses="none", db_root=self.root)

        plan = make_plan()
        self.write("output/pipeline_info/execution_trace.tsv",
                   "name\tstatus\texit\nV1_SRA_FETCH (ERR123456)\tCOMPLETED\t0\n")
        def fetch():
            return evaluate_cohort_index(out, plan)["samples"]["Alias"]["steps"]["sra_fetch"]

        self.assertIn("trace only", fetch()["reason"])
        self.write("output/00_sra_reads/ERR123456_1.fastq.gz")
        self.assertEqual(fetch()["state"], "failed")
        self.write("output/00_sra_reads/ERR123456_2.fastq.gz")
        self.assertEqual(len(fetch()["files"]), 2)
        sheet.write_text("sample_id,accession\nAlias,ERR234567\n")
        plan = make_plan()
        self.assertEqual(fetch()["state"], "missing_input")
        self.assertEqual(plan["input_fingerprints"]["Alias"]["accession"], "ERR234567")

    def test_nonexistent_explicit_host_index(self):
        with self.assertRaisesRegex(ValueError, "host-index"):
            build_auto_plan("ERR123456", self.root / "plan", analyses="none",
                            db_overrides={"host_index": str(self.root / "absent.mmi")})
