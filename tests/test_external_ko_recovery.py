from pathlib import Path
import sys

import pandas as pd
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts"))
from benchmark_external_ko_recovery import external_training, score
from evaluate_read_based_ko_recovery import read_profile


def test_external_training_excludes_taxonomic_aliases_and_older_accessions():
    catalogue = pd.DataFrame({
        "assembly_accession": ["GCF_1.2", "GCF_2.1"],
        "species": ["Segatella copri", "Bacteroides uniformis"],
        "pilot_species_alias": ["Prevotella copri", None],
    })
    evidence = pd.DataFrame([
        ("GCF_1.1", "different name", "complete", "estimated"),
        ("GCF_3.1", "Prevotella copri", "complete", "estimated"),
        ("GCF_4.1", " Bacteroides uniformis ", "complete", "estimated"),
        ("GCF_5.1", "eligible", "complete", "estimated"),
        ("GCF_5.1", "eligible", "strain_missing", "estimated"),
        ("GCF_6.1", "eligible", "complete", "profile_not_reported"),
    ], columns=["assembly_accession", "species", "regime", "evidence_state"])
    assert external_training(evidence, catalogue).index.tolist() == [3]


def test_external_gzip_profile_and_no_bin_are_independent_of_forecast_abstention(tmp_path):
    profile = tmp_path / "sylph.tsv"
    profile.write_text(
        "Sample_file\tGenome_file\tEff_cov\tSequence_abundance\tAdjusted_ANI\n"
        "/reads/DRR1_R1.fastq.gz\ta.fna\t2\t1\t99\n"
    )
    assert read_profile(profile, expected_community="DRR1")["assembly_accession"].tolist() == ["a"]

    bins = tmp_path / "bins"
    bins.mkdir()
    (bins / "bin.1.fa").write_text(">contig1\n" + "A" * 100 + "\n")
    (bins / "bin.2.fa").write_text(">contig2\n" + "C" * 100 + "\n")
    references = tmp_path / "refs.tsv"
    references.write_text("a__protein1\tdb~K00001\na__protein2\tdb~K00002\nb__protein1\tdb~K00003\n")
    alignments = tmp_path / "blast.tsv"
    hit = "100\t100\t100\t1000\t1\t100\t1\t100\t0\t120\n"
    alignments.write_text("contig1\ta__chr\t" + hit + "contig2\ta__chr\t" + hit + "contig2\tb__chr\t" + hit)
    bin_hits = tmp_path / "diamond.tsv"
    bin_hits.write_text("bin.1Ωprotein\tdb~K00002\nbin.2Ωprotein\tdb~K00003\n")
    cases = pd.DataFrame({"assembly_accession": ["a", "b"],
                          "evidence_state": ["estimated", "profile_not_reported"]})
    result, labels = score(cases, references, alignments, bins, bin_hits, bin_count=2)
    assert result["ko_recall"].tolist() == [0.5, 0.0]
    assert result["evidence_state"].tolist() == ["estimated", "profile_not_reported"]
    assert labels["benchmark_host"].tolist() == ["a", None]
    with pytest.raises(ValueError, match="Bin count disagrees"):
        score(cases, references, alignments, bins, bin_hits, bin_count=1)
