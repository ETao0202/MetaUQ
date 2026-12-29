"""Check Figures 3 and 5 against the published tables without running any workflow."""

import csv
from collections import Counter
from pathlib import Path
from statistics import median
import unittest


ROOT = Path(__file__).resolve().parents[1]
EVIDENCE = ROOT / "benchmark" / "paper_evidence"
MORI_SAMPLES = ("DRR466876_Cell", "DRR466894_DNA")
# Published name, Mori table key, PDAC-6 table prefix, recovered references per mock.
WORKFLOWS = (
    ("MetaVerity", "metauq", "metaverity", (17, 16)),
    ("TOFU-MAaPO", "tofu_maapo", "tofu", (15, 15)),
    ("metaWRAP", "metawrap", "metawrap", (14, 13)),
    ("nf-core/mag", "nfcore_mag", "nfcore_mag", (14, 14)),
    ("ATLAS", "atlas", "atlas", (6, 4)),
)


def rows(name, directory=EVIDENCE):
    with (directory / f"{name}.tsv").open(encoding="utf-8", newline="") as source:
        return list(csv.DictReader(source, delimiter="\t"))


def md_table(section, header):
    """Read a single pipe table, using the first column as its key."""
    (block,) = [part for part in section.split("\n\n") if part.startswith("| " + header + " |")]
    fields, _, *body = [
        [s.strip() for s in line.strip("|").split("|")] for line in block.splitlines()
    ]
    result = {}
    for key, *values in body:
        if fields[0] == "Workflow":
            key = key.split()[0]  # Version suffixes appear only in the bin tables.
        if key in result:
            raise AssertionError(f"Duplicate row in {header}: {key}")
        result[key] = dict(zip(fields[1:], values, strict=True))
    return result


def fraction(n, total):
    return f"{n}/{total} ({100 * n / total:.1f}%)"


def hq(row):
    return float(row["completeness"]) >= 90 and float(row["contamination"]) <= 5


class ManuscriptTotalsTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        folder = ROOT / "manuscript"
        supplement = (folder / "Supplementary_Tables.md").read_text(encoding="utf-8")
        s6b, s6c = supplement.split("## Supplementary Table S6B")[1].split("## Supplementary Table S6C")
        cls.mori, cls.pdac = s6b.split("### PDAC-6")
        cls.catalog = md_table(s6c, "Metric | Value | Notes")
        paper = (folder / "MetaUQ_manuscript.md").read_text(encoding="utf-8")
        cls.abstract = paper.split("## Abstract")[1].split("\n## ")[0]
        cls.results = paper.split("## 2. Results")[1].split("\n## ")[0].replace("**", "")

    def check_bin_table(self, bins, published):
        high = sum(map(hq, bins))
        usable = sum(float(r["completeness"]) >= 50 and float(r["contamination"]) <= 10
                     for r in bins)
        passed = sum(r["gunc_pass"] == "True" for r in bins)
        self.assertLessEqual({r["gunc_pass"] for r in bins}, {"True", "False"})
        self.assertEqual(tuple(int(published[k]) for k in ("Bins", "HQ", "MQ", "LQ")),
                         (len(bins), high, usable - high, len(bins) - usable))
        self.assertEqual(published["GUNC pass"], fraction(passed, len(bins)))
        n50 = median(float(r["contig_n50"]) for r in bins)
        self.assertEqual(published["Median N50 (kb)"], f"{n50 / 1000:.3f}")
        self.assertIn(f"{passed}/{len(bins)}", self.results)

    def test_mori_sample_totals_and_reference_ids(self):
        references = rows("external_mori_references", ROOT / "benchmark")
        ids = {r["assembly_accession"] for r in references}
        self.assertEqual((len(references), len(ids)), (18, 18))
        self.assertNotIn("", ids)
        quality = md_table(self.mori, "Workflow | Bins")
        recovery = md_table(self.mori, "Workflow | skani, cell")
        self.assertEqual(set(quality), {label for label, *_ in WORKFLOWS})
        self.assertEqual(set(recovery), set(quality))
        bins = rows("mori_4way_per_bin") + rows("atlas_mori_per_bin")
        totals = rows("mori_4way_combined_metrics") + rows("atlas_mori_combined_metrics")
        self.assertEqual(Counter((r["pipeline"], r["sample"]) for r in bins),
                         {(r["pipeline"], r["sample"]): int(r["n_bins"]) for r in totals})
        self.assertEqual(len(totals), 11)
        pooled = [r for r in bins if r["sample"] == "nrmag_catalog"]
        self.assertEqual(Counter(r["pipeline"] for r in pooled), {"metauq": 18})
        samples = [r for r in bins if r["sample"] in MORI_SAMPLES]
        self.assertEqual(len(samples), 222)
        self.assertEqual(len(samples) + len(pooled), len(bins))

        for label, key, _, expected in WORKFLOWS:
            with self.subTest(workflow=label):
                arm = [r for r in samples if r["pipeline"] == key]
                self.check_bin_table(arm, quality[label])
                exact = 0
                for sample, column, count in zip(MORI_SAMPLES, ("skani, cell", "skani, DNA"), expected):
                    self.assertEqual({r["skani_ref"] for r in arm if r["sample"] == sample}, ids)
                    (total,) = [r for r in totals if r["pipeline"] == key and r["sample"] == sample]
                    self.assertEqual(int(total["truth_genomes_total"]), len(ids))
                    self.assertEqual(int(total["skani_rec_99_85_95"]), count)
                    self.assertEqual(recovery[label][column], f"{count}/18")
                    recovered = total["recovered_ids"].split(",") if total["recovered_ids"] else []
                    self.assertEqual(len(recovered), len(set(recovered)))
                    self.assertLessEqual(set(recovered), ids)
                    self.assertEqual(len(recovered), int(total["truth_recovered"]))
                    exact += len(recovered)
                self.assertEqual(recovery[label]["skani, combined"], fraction(sum(expected), 36))
                self.assertEqual(recovery[label]["BLAST exact, combined"], f"{exact}/36")

    def test_pdac6_sample_counts(self):
        quality = md_table(self.pdac, "Workflow | Bins")
        self.assertEqual(set(quality), {label for label, *_ in WORKFLOWS})
        samples = md_table(self.pdac, "Sample")
        self.assertEqual(len(samples), 6)
        total = 0
        for label, _, prefix, _ in WORKFLOWS:
            with self.subTest(workflow=label):
                bins = rows(f"{prefix}_pdac6_per_bin")
                self.assertEqual(Counter(r["sample"] for r in bins),
                                 {sample: int(r[label]) for sample, r in samples.items()})
                self.check_bin_table(bins, quality[label])
                total += len(bins)
        self.assertEqual(total, 640)

    def test_pdac16_representative_counts(self):
        catalog = rows("pdac16_nrmag_catalog")
        self.assertEqual(len(catalog), 162)
        self.assertEqual(len({r["genome_id"] for r in catalog}), 162)
        self.assertEqual(len({r["cluster_id"] for r in catalog}), 162)
        self.assertEqual(sum(int(r["cluster_size"]) for r in catalog), 231)
        self.assertLessEqual({r["gunc_pass"] for r in catalog}, {"True", "False"})
        high = {r["genome_id"] for r in catalog if hq(r)}
        passed = {r["genome_id"] for r in catalog if r["gunc_pass"] == "True"}
        self.assertEqual((len(high), len(passed), len(high & passed)), (93, 128, 81))
        self.assertEqual(self.catalog["Nonredundant representatives"]["Value"], "162")
        for metric, count in (("HQ representatives", len(high)),
                              ("Representatives passing GUNC", len(passed)),
                              ("HQ representatives also passing GUNC", len(high & passed))):
            self.assertEqual(self.catalog[metric]["Value"], fraction(count, len(catalog)))
        completeness = median(float(r["completeness"]) for r in catalog)
        contamination = median(float(r["contamination"]) for r in catalog)
        self.assertEqual(self.catalog["Median representative completeness / contamination"]["Value"],
                         f"{completeness:.2f}% / {contamination:.3f}%")

    def test_illustrated_legends_and_route_counts(self):
        folder = ROOT / "manuscript"
        paper = (folder / "MetaUQ_manuscript.md").read_text(encoding="utf-8")
        guide = (folder / "figures/README.md").read_text(encoding="utf-8")
        legends = paper.split("## Figure Legends", 1)[1].split("### Figure ")[1:]
        self.assertEqual(len(legends), 6)
        for i, legend in enumerate(legends, 1):
            title, image, caption = legend.strip().split("\n\n", 2)
            self.assertTrue(title.startswith(f"{i}. "))
            self.assertIn(f"(figures/Fig{i}_", image)
            self.assertIn(caption, guide)
            for link in image.split("](")[1:]:
                self.assertTrue((folder / link.split(")")[0]).is_file())

        def outcomes(pattern):
            source, = EVIDENCE.glob(pattern)
            with source.open(encoding="utf-8", newline="") as f:
                return Counter(r[k] for r in csv.DictReader(f, delimiter="\t") for k in
                               ("qc", "assembly", "binning", "quality", "taxonomy",
                                "abundance", "annotation", "models", "virome"))

        self.assertEqual(outcomes("routes/02_*"), {"valid_no_hit": 1, "valid_product": 7,
                                                  "missing_input": 1})
        self.assertEqual(outcomes("routes_fresh/t03_*"),
                         {"valid_product": 40, "measured_zero": 2,
                          "valid_no_hit": 7, "missing_input": 5})
        self.assertIn("seven stages with products", self.results)
        self.assertNotIn("Fig. 2b** inset", paper)

    def test_manuscript_denominators_and_corrected_claims(self):
        for claim in ("862 sample-level bins", "222 from Mori", "640 from PDAC-6",
                      "80 HQ bins out of 142", "111/142, 78.2%",
                      "93/162 representatives (57.4%) met the HQ criteria",
                      "128/162 (79.0%) passed GUNC", "81/162 (50.0%) met both criteria"):
            self.assertIn(claim, self.results)
        for claim in ("33 of 36", "80 of 142", "162 representative genomes",
                      "93 (57.4%) met the HQ criteria", "128 (79.0%) passed GUNC",
                      "81 met both criteria"):
            self.assertIn(claim, self.abstract)


if __name__ == "__main__":
    unittest.main()
