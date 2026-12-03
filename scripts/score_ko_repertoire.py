#!/usr/bin/env python3
"""Measure reciprocal KO repertoire coverage under the installed CheckM2 annotator."""

import argparse
from collections import defaultdict
import csv
from pathlib import Path
import re

KO = re.compile(r"K\d{5}")


def ko_groups(diamond_file, group_delimiter):
    hits = defaultdict(set)
    with diamond_file.open() as source:
        for line in source:
            query, target, *_ = line.rstrip().split("\t", 2)
            group, separator, _ = query.partition(group_delimiter)
            if not separator:
                raise ValueError(f"{diamond_file}: missing group prefix in query {query!r}")
            hits[group].update(KO.findall(target.split("~", 1)[-1]))
    return hits


def table(path):
    with path.open() as source:
        return list(csv.DictReader(source, delimiter="\t"))


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("project", type=Path)
    parser.add_argument("scratch", type=Path)
    parser.add_argument("reference_diamond", type=Path)
    args = parser.parse_args()
    root = args.project
    expected = ko_groups(args.reference_diamond, "__")
    cohorts = defaultdict(list)
    for row in table(root / "benchmark/pilot_community_abundances.tsv"):
        if row["community_id"] != "COMM_00_SMOKE":
            cohorts[row["community_id"]].append(row["assembly_accession"])
    expected_accessions = {acc for group in cohorts.values() for acc in group}
    if set(expected) != expected_accessions:
        raise ValueError("Reference KO result does not cover the same assemblies as the pilot")
    labels = defaultdict(dict)
    for row in table(root / "results/phase0_observed_bins/all_bins.tsv"):
        if row["benchmark_host"]:
            labels[row["community_id"]][row["bin_id"]] = row["benchmark_host"]

    fields = [
        "community_id", "assembly_accession", "n_truth_ko", "n_recovered_ko",
        "n_shared_ko", "ko_recall", "ko_precision",
    ]
    results = []
    for cid, accessions in cohorts.items():
        diamond = args.scratch / "work" / cid / "qc/checkm2/diamond_output/DIAMOND_RESULTS.tsv"
        if not diamond.is_file():
            raise FileNotFoundError(diamond)
        recovered = defaultdict(set)
        for bin_id, kos in ko_groups(diamond, "Ω").items():
            if host := labels[cid].get(bin_id):
                recovered[host].update(kos)
        for accession in accessions:
            reference = expected[accession]
            observed = recovered[accession]
            shared = len(reference & observed)
            results.append((cid, accession, len(reference), len(observed), shared,
                            shared / len(reference) if reference else None,
                            shared / len(observed) if observed else None))
    destination = root / "results/phase0_ko_repertoire"
    destination.mkdir(parents=True, exist_ok=True)
    with (destination / "ko_repertoire_by_genome.tsv").open("w") as target:
        out = csv.writer(target, delimiter="\t", lineterminator="\n")
        out.writerow(fields)
        out.writerows(results)
    recall = [row[5] for row in results if row[5] is not None]
    print(f"Reference coverage: {len(expected)} genomes. Scored {len(recall)} community-genome pairs.")
    print(f"Mean per-genome KO repertoire recall: {sum(recall)/len(recall):.6f}")


if __name__ == "__main__":
    main()
