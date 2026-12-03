#!/usr/bin/env python3
"""Score paired reference and expansion baselines in the two dependence controls."""

import argparse
from collections import Counter
from pathlib import Path
import shutil
import subprocess
from tempfile import TemporaryDirectory

import pandas as pd

from evaluate_observed_bin_recovery import fasta_lengths, read_best_hits
from score_gate0b_same_sample import align_species, l1_distance


def label_split_bins(bin_paths, ref_db, species, temporary, threads):
    if not bin_paths:
        return {}
    query = temporary / "half_a_bins.fa"
    with query.open("wb") as out:
        for name in bin_paths:
            with name.open("rb") as source:
                shutil.copyfileobj(source, out)
            out.write(b"\n")
    blast = temporary / "half_a_bins.blast6.tsv"
    subprocess.run([
        "blastn", "-query", str(query), "-db", str(ref_db),
        "-outfmt", "6 qseqid sseqid pident length qlen slen qstart qend sstart send evalue bitscore",
        "-perc_identity", "95", "-num_threads", str(threads), "-out", str(blast),
    ], check=True)
    hits = read_best_hits(blast)
    labels = {}
    for path in bin_paths:
        contigs = fasta_lengths(path)
        votes = Counter()
        for name, length in contigs.items():
            hosts = {hit[0] for hit in hits.get(name, (0, ()))[1]}
            if len(hosts) == 1:
                votes[next(iter(hosts))] += length
        top = votes.most_common(1)
        labels[path.stem] = species[top[0][0]] if top and 2 * top[0][1] > sum(contigs.values()) else ""
    return labels


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("project", type=Path)
    parser.add_argument("scratch", type=Path)
    parser.add_argument("split_job")
    parser.add_argument("--threads", type=int, default=4)
    args = parser.parse_args()
    root = args.project
    results = root / "results/gate0b"
    control = results / "dependence_controls"
    work = args.scratch / "work" / f"gate0b_readsplit_{args.split_job}"
    assembly = pd.read_csv(root / "benchmark/reference_genome_manifest.tsv", sep="\t")
    species = assembly.set_index("assembly_accession")["species"].to_dict()
    design = pd.read_csv(root / "benchmark/pilot_community_design.tsv", sep="\t")
    community = {int(cid.split("_")[1]): cid for cid in design["community_id"]}
    truth = pd.read_csv(root / "benchmark/pilot_community_abundances.tsv", sep="\t")
    labels = pd.read_csv(root / "results/phase0_observed_bins/all_bins.tsv", sep="\t", keep_default_na=False)
    discovery = set(community[i] for i in range(1, 9))
    fixed_catalog = {
        f"{r.community_id}_{r.bin_id}": r.benchmark_species
        for r in labels.itertuples(index=False) if r.community_id in discovery
    }

    metrics = []
    for regime, ids in (("readsplit", (2, 5, 6, 9)), ("fixed_discovery", (9, 10))):
        for cid in (community[i] for i in ids):
            true_ge = truth.loc[truth["community_id"] == cid].groupby("species")["true_ge_rel_abund"].sum()
            target = (true_ge / true_ge.sum()).to_dict()
            if regime == "readsplit":
                ref_only = control / f"{cid}_readsplit_ref_only.tsv"
                expanded = control / f"{cid}_readsplit_expanded_ref.tsv"
                names = (work / cid / "qc_mags.txt").read_text().splitlines()
                with TemporaryDirectory(dir=work / cid, prefix="score-") as workspace:
                    mag_labels = label_split_bins(
                        [Path(name) for name in names], args.scratch / "work" / cid / "truth/refdb",
                        species, Path(workspace), args.threads,
                    )
            else:
                ref_only = results / f"{cid}_coverm_species_missing.tsv"
                expanded = control / f"{cid}_crossfitted_expanded_ref.tsv"
                mag_labels = fixed_catalog
            ref_profile, n_ref_reads, _ = align_species(ref_only, species, {})
            expanded_profile, n_expanded_reads, _ = align_species(expanded, species, mag_labels)
            l1_ref = l1_distance(target, ref_profile)
            l1_expanded = l1_distance(target, expanded_profile)
            metrics.append({
                "regime": regime,
                "community_id": cid,
                "abundance_scale": "ge_rel_abund_from_mean_coverage",
                "reference_only_l1": l1_ref,
                "expanded_l1": l1_expanded,
                "delta_expanded_minus_reference": l1_expanded - l1_ref,
                "reference_only_mapped_reads": n_ref_reads,
                "expanded_mapped_reads": n_expanded_reads,
                "mag_identity": "benchmark_truth_for_scoring_only",
            })
    destination = root / "results/phase0_gate0b_controls"
    destination.mkdir(parents=True, exist_ok=True)
    summary = pd.DataFrame(metrics)
    summary.to_csv(destination / "paired_control_metrics.tsv", sep="\t", index=False)
    print(summary.to_string(index=False))


if __name__ == "__main__":
    main()
