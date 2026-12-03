#!/usr/bin/env python3
"""Forecast and score per-reference KO recall in a held-out public mock community."""

import argparse
from collections import defaultdict
from pathlib import Path

import numpy as np
import pandas as pd

from evaluate_observed_bin_recovery import assign_bin_host, fasta_lengths, read_best_hits
from evaluate_read_based_ko_recovery import (
    BASELINES, evidence_tables, join_evidence, predictions, read_profile, summarise,
)
from score_ko_repertoire import ko_groups


def external_training(evidence, catalogue):
    ids = set(catalogue["assembly_accession"].str.split(".", regex=False).str[0])
    names = pd.concat([catalogue["species"], catalogue["pilot_species_alias"].dropna()])
    species = set(names.str.strip().str.casefold())
    return evidence.loc[
        (evidence["regime"] == "complete")
        & (evidence["evidence_state"] == "estimated")
        & ~evidence["species"].str.strip().str.casefold().isin(species)
        & ~evidence["assembly_accession"].str.split(".", regex=False).str[0].isin(ids)
    ]


def forecast(project, catalogue, run, profile):
    if catalogue[["assembly_accession", "species", "assembly_status"]].isna().any().any():
        raise ValueError("Every external reference needs an accession, species and assembly status")
    if not catalogue["assembly_accession"].is_unique:
        raise ValueError("Repeated assembly accessions in external reference manifest")
    if not catalogue["assembly_status"].isin(["complete", "scaffold", "contig"]).all():
        raise ValueError("Unknown external reference assembly status")
    primary_fields = ["assembly_accession", "species", "assembly_status"]
    query = join_evidence(
        catalogue[primary_fields], read_profile(profile, expected_community=run),
        set(catalogue["assembly_accession"]),
    )
    evidence = evidence_tables(project)
    training = external_training(evidence, catalogue)
    return predictions(training, query).assign(community_id=run, training_rows=len(training))


def score(forecasts, reference_hits, contig_hits, bin_dir, bin_hits, bin_count):
    ids = set(forecasts["assembly_accession"])
    expected = ko_groups(reference_hits, "__")
    if set(expected) != ids or any(not kos for kos in expected.values()):
        raise ValueError("Each declared reference must have a nonempty KO set")
    hits = read_best_hits(contig_hits)
    paths = sorted(bin_dir.glob("*.fa"))
    if len(paths) != bin_count:
        raise ValueError("Bin count disagrees with the assembly completion record")
    labels = {path.stem: assign_bin_host(fasta_lengths(path), hits) for path in paths}
    if not (set(labels.values()) - {None}) <= ids:
        raise ValueError("A bin matched a reference outside the benchmark manifest")
    observed = ko_groups(bin_hits, "Ω")
    if set(observed) - set(labels):
        raise ValueError("DIAMOND output contains unrecognized bin names")
    recovered = defaultdict(set)
    for bin_id, kos in observed.items():
        if host := labels[bin_id]:
            recovered[host].update(kos)

    truth = pd.DataFrame([
        (acc, len(expected[acc]), len(recovered[acc]), len(expected[acc] & recovered[acc]))
        for acc in sorted(ids)
    ], columns=["assembly_accession", "n_truth_ko", "n_recovered_ko", "n_shared_ko"])
    truth["ko_recall"] = truth["n_shared_ko"] / truth["n_truth_ko"]
    truth["ko_precision"] = truth["n_shared_ko"] / truth["n_recovered_ko"].replace(0, np.nan)
    label_table = pd.DataFrame(labels.items(), columns=["bin_id", "benchmark_host"])
    return forecasts.merge(truth, on="assembly_accession", validate="one_to_one"), label_table


def metrics(scored):
    complete = scored.loc[scored["assembly_status"] == "complete"].assign(regime="complete_refs")
    all_refs = scored.assign(regime="all_versioned_refs")
    return summarise(pd.concat([complete, all_refs], ignore_index=True))


def aggregate(run_manifest, catalogue, output):
    runs = pd.read_csv(run_manifest, sep="\t", usecols=["run_accession"])["run_accession"]
    expected = set(catalogue["assembly_accession"])
    if len(runs) == 0 or not runs.is_unique or runs.isna().any():
        raise ValueError("Invalid external run manifest")
    tables = []
    for run in runs:
        table = pd.read_csv(output / run / "forecasts_scored.tsv", sep="\t")
        if (set(table["community_id"]) != {run} or not table["assembly_accession"].is_unique
                or set(table["assembly_accession"]) != expected):
            raise ValueError(f"{run}: scored rows do not match the run and reference manifests")
        tables.append(table)
    scored = pd.concat(tables, ignore_index=True)
    estimates = scored.loc[scored["evidence_state"] == "estimated"]
    records = []
    for name, data in [("complete_refs", estimates.loc[estimates["assembly_status"] == "complete"]),
                       ("all_versioned_refs", estimates)]:
        candidate = (data["two_stage"] - data["ko_recall"]).abs()
        for baseline in BASELINES:
            difference = candidate - (data[baseline] - data["ko_recall"]).abs()
            records.append({"regime": name, "baseline": baseline, "n_pairs": len(data),
                            "n_runs": data["community_id"].nunique(),
                            "n_sources": data["assembly_accession"].nunique(),
                            "n_pairs_with_lower_error": (difference < 0).sum(),
                            "two_stage_minus_baseline_mae": difference.mean()})
    metrics(scored).to_csv(output / "metrics.tsv", sep="\t", index=False)
    pd.DataFrame(records).to_csv(output / "paired_mae_differences.tsv", sep="\t", index=False)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    actions = parser.add_subparsers(dest="action", required=True)
    predict = actions.add_parser("forecast")
    predict.add_argument("project", type=Path)
    predict.add_argument("catalogue", type=Path)
    predict.add_argument("run")
    predict.add_argument("profile", type=Path)
    predict.add_argument("output", type=Path)
    compare = actions.add_parser("score")
    compare.add_argument("forecast", type=Path)
    compare.add_argument("reference_hits", type=Path)
    compare.add_argument("contig_hits", type=Path)
    compare.add_argument("bin_dir", type=Path)
    compare.add_argument("bin_hits", type=Path)
    compare.add_argument("bin_count", type=int)
    compare.add_argument("output", type=Path)
    join = actions.add_parser("aggregate")
    join.add_argument("run_manifest", type=Path)
    join.add_argument("catalogue", type=Path)
    join.add_argument("output", type=Path)
    args = parser.parse_args()
    if args.action == "forecast":
        refs = pd.read_csv(args.catalogue, sep="\t", dtype=str)
        forecast(args.project, refs, args.run, args.profile).to_csv(args.output, sep="\t", index=False)
        return
    if args.action == "aggregate":
        refs = pd.read_csv(args.catalogue, sep="\t", dtype=str)
        aggregate(args.run_manifest, refs, args.output)
        return
    estimates = pd.read_csv(args.forecast, sep="\t")
    scored, labels = score(estimates, args.reference_hits, args.contig_hits,
                           args.bin_dir, args.bin_hits, args.bin_count)
    args.output.mkdir(parents=True, exist_ok=True)
    scored.to_csv(args.output / "forecasts_scored.tsv", sep="\t", index=False)
    metrics(scored).to_csv(args.output / "metrics.tsv", sep="\t", index=False)
    labels.to_csv(args.output / "bin_labels.tsv", sep="\t", index=False)


if __name__ == "__main__":
    main()
