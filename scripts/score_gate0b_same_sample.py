#!/usr/bin/env python3
"""Score same-sample CoverM baselines on a shared species GE scale."""

import argparse
from collections import defaultdict
from pathlib import Path
import sys

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))
from metareconcile.reconcile_eval import l1_distance

UNRESOLVED = "__unresolved_mag__"
FUSION_CATALOGS = ("expanded_ref", "species_missing", "mags")


def align_species(profile, references, mag_labels):
    observed = pd.read_csv(profile, sep="\t")
    if observed.empty or not observed["Genome"].is_unique:
        raise ValueError(f"{profile}: missing or duplicate genome rows")
    mean_col, = [c for c in observed.columns if c.endswith(" Mean")]
    count_col, = [c for c in observed.columns if c.endswith(" Read Count")]
    coverages = defaultdict(float)
    counts = observed[count_col].to_numpy()
    if not np.isfinite(counts).all() or not np.isfinite(observed[mean_col]).all():
        raise ValueError(f"{profile}: non-finite coverage or reads")
    for genome, mean in zip(observed["Genome"], observed[mean_col]):
        if genome in references:
            taxon = references[genome]
        elif genome in mag_labels:
            taxon = mag_labels[genome] or UNRESOLVED
        else:
            raise ValueError(f"{profile}: unexpected catalog identifier {genome!r}")
        coverages[taxon] += float(mean)
    denominator = sum(coverages.values())
    if denominator <= 0:
        return {UNRESOLVED: 1.0}, int(counts.sum()), 0.0
    fractions = {taxon: value / denominator for taxon, value in coverages.items()}
    return fractions, int(counts.sum()), denominator


def cross_validated_fusion(communities, species):
    """Fit convex weights to other communities without an independence assumption."""
    ids = list(communities)
    if len(ids) < 2:
        raise ValueError("Fusion needs at least two communities")
    truth = np.array([[communities[cid][0].get(taxon, 0) for taxon in species] for cid in ids])
    profiles = np.array([
        [[communities[cid][1][method].get(taxon, 0) for taxon in species] for method in FUSION_CATALOGS]
        for cid in ids
    ])
    # Prefer competitive mapping in exact ties.
    weights = np.array([
        (full / 20, ref / 20, (20 - full - ref) / 20)
        for full in range(20, -1, -1) for ref in range(21 - full)
    ])
    estimates = np.einsum("wm,cms->wcs", weights, profiles)
    errors = np.abs(estimates - truth).sum(axis=2)
    for column, community in enumerate(ids):
        train = np.arange(len(ids)) != column
        best = errors[:, train].mean(axis=1).argmin()
        yield {
            "community_id": community,
            "expanded_ref_weight": weights[best, 0],
            "species_missing_weight": weights[best, 1],
            "mags_weight": weights[best, 2],
            "fusion_l1": errors[best, column],
            "expanded_ref_l1": errors[0, column],
            "delta_fusion_minus_expanded": errors[best, column] - errors[0, column],
        }


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("project", type=Path)
    args = parser.parse_args()
    root = args.project
    truth = pd.read_csv(root / "benchmark/pilot_community_abundances.tsv", sep="\t")
    catalog = pd.read_csv(root / "benchmark/reference_genome_manifest.tsv", sep="\t")
    references = catalog.set_index("assembly_accession")["species"].to_dict()
    labels = pd.read_csv(root / "results/phase0_observed_bins/all_bins.tsv", sep="\t", keep_default_na=False)
    results = root / "results/gate0b"
    metric_rows = []
    profile_rows = []
    communities = {}
    for cid, true_rows in truth[truth["community_id"] != "COMM_00_SMOKE"].groupby("community_id"):
        true_ge = true_rows.groupby("species")["true_ge_rel_abund"].sum()
        true_ge = (true_ge / true_ge.sum()).to_dict()
        mag_labels = labels.loc[labels["community_id"] == cid].set_index("bin_id")["benchmark_species"].to_dict()
        method_profiles = {}
        for method in FUSION_CATALOGS:
            path = results / f"{cid}_coverm_{method}.tsv"
            if method == "mags" and not path.is_file():
                fractions, counts, total_depth = {UNRESOLVED: 1.0}, 0, 0.0
            else:
                fractions, counts, total_depth = align_species(path, references, mag_labels)
            method_profiles[method] = fractions
            for taxon in sorted(set(true_ge) | set(fractions)):
                profile_rows.append((cid, method, taxon, true_ge.get(taxon, 0), fractions.get(taxon, 0)))
            metric_rows.append({
                "community_id": cid,
                "method": method,
                "abundance_scale": "ge_rel_abund_from_mean_coverage",
                "l1_full_species_composition": l1_distance(true_ge, fractions),
                "unresolved_mean_coverage_share": fractions.get(UNRESOLVED, 0),
                "mapped_read_count_sum": counts,
                "mean_coverage_sum": total_depth,
                "mag_species_mapping": "benchmark_truth_for_scoring_only",
            })
        communities[cid] = (true_ge, method_profiles)
    output = root / "results/phase0_gate0b_baselines"
    output.mkdir(parents=True, exist_ok=True)
    table = pd.DataFrame(metric_rows)
    table.to_csv(output / "paired_species_ge_metrics.tsv", sep="\t", index=False)
    pd.DataFrame(profile_rows, columns=[
        "community_id", "method", "species", "truth_ge_rel_abund", "estimate_ge_rel_abund",
    ]).to_csv(output / "aligned_species_ge_profiles.tsv", sep="\t", index=False)
    pairs = table.pivot(index="community_id", columns="method", values="l1_full_species_composition")
    pairs["delta_expanded_minus_reference"] = pairs["expanded_ref"] - pairs["species_missing"]
    pairs.to_csv(output / "paired_l1_differences.tsv", sep="\t")
    all_species = sorted(set(references.values()) | {UNRESOLVED})
    fusion = pd.DataFrame(cross_validated_fusion(communities, all_species))
    fusion.to_csv(output / "cross_validated_simple_fusion.tsv", sep="\t", index=False)
    print(pairs.to_string())
    print(fusion.to_string(index=False))


if __name__ == "__main__":
    main()
