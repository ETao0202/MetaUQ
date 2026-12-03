#!/usr/bin/env python3
"""Evaluate and apply a pre-assembly, catalogue-assisted KO recovery forecast."""

import argparse
from pathlib import Path

import numpy as np
import pandas as pd

from evaluate_observed_bin_recovery import predict_fraction

REGIMES = ("complete", "strain_missing", "species_missing")
PROFILE_FIELDS = ["Eff_cov", "Sequence_abundance", "Adjusted_ANI"]
OBSERVED_FEATURES = ["log_read_depth", "log_sequence_abundance", "adjusted_ani"]
MODELS = ("poisson_depth", "calibrated_depth", "single_stage", "two_stage")
BASELINES = ("calibrated_depth", "single_stage")


def read_profile(path, expected_community=None):
    data = pd.read_csv(path, sep="\t", usecols=["Sample_file", "Genome_file", *PROFILE_FIELDS])
    if data["Sample_file"].nunique() > 1:
        raise ValueError(f"{path}: expected at most one read sample")
    if expected_community is not None and not data.empty:
        expected_read = f"{expected_community}_R1.fastq"
        actual_read = Path(data["Sample_file"].iloc[0]).name.removesuffix(".gz")
        if actual_read != expected_read:
            raise ValueError(f"{path}: expected reads for {expected_community}, found {actual_read}")
    raw = data[PROFILE_FIELDS].to_numpy(dtype=float)
    if not np.isfinite(raw).all() or (raw < 0).any() or (raw[:, 1:] > 100).any():
        raise ValueError(f"{path}: invalid coverage, percent abundance or ANI")
    accession = data["Genome_file"].map(lambda name: Path(name).stem)
    if not accession.is_unique:
        raise ValueError(f"{path}: repeated assembly IDs")
    return pd.DataFrame({
        "assembly_accession": accession,
        "read_depth": raw[:, 0],
        "log_read_depth": np.log1p(raw[:, 0]),
        "log_sequence_abundance": np.log1p(raw[:, 1]),
        "adjusted_ani": raw[:, 2] / 100,
    })


def join_evidence(queries, profile, membership):
    unexpected = set(profile["assembly_accession"]) - membership
    if unexpected:
        raise ValueError(f"Profiler reports assemblies outside its declared catalogue: {sorted(unexpected)}")
    merged = queries.merge(profile, on="assembly_accession", how="left", validate="one_to_one")
    in_catalogue = merged["assembly_accession"].isin(membership)
    merged["evidence_state"] = np.select(
        [~in_catalogue, merged["read_depth"].isna()],
        ["reference_missing", "profile_not_reported"],
        default="estimated",
    )
    return merged


def predictions(training, queries):
    """Fit only on observed read features. The truth fraction is a response."""
    res = queries.copy()
    for column in (*MODELS, "p_any_ko", "mean_recall_if_recovered"):
        res[column] = np.nan
    ready = res["evidence_state"] == "estimated"
    if not ready.any():
        return res
    if training.empty:
        raise ValueError("Cannot estimate recovery from an empty training fold")
    validate = res.loc[ready]
    target = training["ko_recall"]
    with_target = training.assign(recovery_fraction=target)
    positive = target > 0
    res.loc[ready, "poisson_depth"] = -np.expm1(-validate["read_depth"].to_numpy())
    res.loc[ready, "calibrated_depth"] = predict_fraction(with_target, validate, ["log_read_depth"])
    res.loc[ready, "single_stage"] = predict_fraction(with_target, validate, OBSERVED_FEATURES)
    probability = predict_fraction(
        training.assign(recovery_fraction=positive.astype(float)), validate, OBSERVED_FEATURES
    )
    mean_positive = (
        predict_fraction(with_target.loc[positive], validate, OBSERVED_FEATURES)
        if positive.any() else np.zeros(len(validate))
    )
    res.loc[ready, "p_any_ko"] = probability
    res.loc[ready, "mean_recall_if_recovered"] = mean_positive
    res.loc[ready, "two_stage"] = probability * mean_positive
    return res


def evidence_tables(root):
    truth = pd.read_csv(root / "results/phase0_ko_repertoire/ko_repertoire_by_genome.tsv", sep="\t")
    refs = pd.read_csv(root / "benchmark/reference_genome_manifest.tsv", sep="\t")
    catalogue = pd.read_csv(root / "results/osc_audit/sylph_reference_membership.tsv", sep="\t")
    abundance = pd.read_csv(root / "benchmark/pilot_community_abundances.tsv", sep="\t")
    ids = ["community_id", "assembly_accession"]
    expected = abundance.loc[abundance["community_id"] != "COMM_00_SMOKE", ids]
    if truth.duplicated(ids).any() or set(truth[ids].itertuples(index=False, name=None)) != set(expected.itertuples(index=False, name=None)):
        raise ValueError("KO truth must cover exactly the benchmark's community–assembly pairs")
    target = truth["ko_recall"]
    if target.isna().any() or not target.between(0, 1).all() or (truth["n_truth_ko"] <= 0).any():
        raise ValueError("Missing or invalid KO recovery targets")
    if not np.allclose(target, truth["n_shared_ko"] / truth["n_truth_ko"], rtol=0, atol=1e-9):
        raise ValueError("KO recall disagrees with the benchmark numerator and denominator")
    truth = truth.merge(refs[["assembly_accession", "species"]], on="assembly_accession", validate="many_to_one")
    if len(truth) != len(expected):
        raise ValueError("An assembly in the benchmark has no species mapping")
    memberships = {
        regime: set(catalogue.loc[catalogue["regime"] == regime, "assembly_accession"])
        for regime in REGIMES
    }
    if memberships["complete"] != set(refs["assembly_accession"]):
        raise ValueError("The complete profiler catalogue disagrees with the reference manifest")
    evidence = []
    for regime, membership in memberships.items():
        if not membership or not membership <= memberships["complete"]:
            raise ValueError(f"Invalid catalogue membership for {regime}")
        for cid, query in truth.groupby("community_id"):
            profile = read_profile(root / f"results/gate0b/{cid}_sylph_{regime}.tsv", expected_community=cid)
            evidence.append(join_evidence(query, profile, membership).assign(regime=regime))
    return pd.concat(evidence, ignore_index=True)


def benchmark(evidence):
    primary = evidence[(evidence["regime"] == "complete") & (evidence["evidence_state"] == "estimated")]
    folds = []
    for (community, species), cases in evidence.groupby(["community_id", "species"]):
        train = primary[(primary["community_id"] != community) & (primary["species"] != species)]
        folds.append(predictions(train, cases).assign(training_rows=len(train)))
    return pd.concat(folds, ignore_index=True)


def summarise(predicted):
    records = []
    for regime, data in predicted.groupby("regime", sort=False):
        scored = data[data["evidence_state"] == "estimated"]
        for name in MODELS:
            errors = scored[name] - scored["ko_recall"]
            records.append({
                "regime": regime,
                "model": name,
                "n_truth_pairs": len(data),
                "n_scored": len(scored),
                "n_reference_missing": (data["evidence_state"] == "reference_missing").sum(),
                "n_profile_not_reported": (data["evidence_state"] == "profile_not_reported").sum(),
                "mae": errors.abs().mean(),
                "rmse": np.sqrt((errors ** 2).mean()),
                "mean_signed_error": errors.mean(),
            })
    return pd.DataFrame(records)


def paired_effects(predicted, n_resamples=10_000, seed=20261201):
    """Describe paired held-out errors under resampling of whole communities."""
    rng = np.random.default_rng(seed)
    scored = predicted[predicted["evidence_state"] == "estimated"]
    records = []
    for regime, data in scored.groupby("regime", sort=False):
        main_error = (data["two_stage"] - data["ko_recall"]).abs()
        for baseline in BASELINES:
            difference = main_error - (data[baseline] - data["ko_recall"]).abs()
            groups = data.assign(difference=difference).groupby("community_id")["difference"].agg(["sum", "size"])
            picks = rng.integers(len(groups), size=(n_resamples, len(groups)))
            distribution = groups["sum"].to_numpy()[picks].sum(axis=1) / groups["size"].to_numpy()[picks].sum(axis=1)
            lo, hi = np.quantile(distribution, [0.025, 0.975])
            records.append({
                "regime": regime, "baseline": baseline, "n_pairs": len(data),
                "n_communities": len(groups), "communities_with_lower_mae": (groups["sum"] < 0).sum(),
                "two_stage_minus_baseline_mae": difference.mean(),
                "descriptive_community_bootstrap_low": lo,
                "descriptive_community_bootstrap_high": hi,
            })
    return pd.DataFrame(records)


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("project", type=Path, help="MetaUQ project with the Phase 0 evidence tables")
    parser.add_argument("--profile", type=Path, help="Single-sample Sylph profile to score with the pilot fit")
    parser.add_argument("--catalogue", type=Path, help="TSV with assembly_accession for the query catalogue")
    parser.add_argument("--output", type=Path, help="TSV destination for single-profile prediction")
    args = parser.parse_args()
    if bool(args.profile) != bool(args.catalogue) or bool(args.profile) != bool(args.output):
        parser.error("--profile, --catalogue and --output must be supplied together")
    evidence = evidence_tables(args.project)
    if args.profile:
        query = pd.read_csv(args.catalogue, sep="\t", usecols=["assembly_accession"])
        known = set(evidence["assembly_accession"])
        data = join_evidence(query, read_profile(args.profile), set(query["assembly_accession"]))
        data.loc[~data["assembly_accession"].isin(known), "evidence_state"] = "out_of_training_catalogue"
        train = evidence[(evidence["regime"] == "complete") & (evidence["evidence_state"] == "estimated")]
        results = predictions(train, data)
        results.to_csv(args.output, sep="\t", index=False)
        return
    results = benchmark(evidence)
    summary = summarise(results)
    out = args.project / "results/phase0_read_ko_forecast"
    out.mkdir(parents=True, exist_ok=True)
    results.to_csv(out / "heldout_predictions.tsv", sep="\t", index=False)
    summary.to_csv(out / "metrics.tsv", sep="\t", index=False)
    paired_effects(results).to_csv(out / "paired_mae_differences.tsv", sep="\t", index=False)
    print(summary.to_string(index=False))


if __name__ == "__main__":
    main()
