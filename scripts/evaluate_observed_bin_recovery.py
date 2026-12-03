#!/usr/bin/env python3
"""Compare CheckM2 and observed-bin features on host-adjudicable pilot bins."""

import argparse
from collections import Counter, defaultdict
from pathlib import Path

import numpy as np
import pandas as pd
from sklearn.linear_model import LogisticRegression
from sklearn.pipeline import make_pipeline
from sklearn.preprocessing import StandardScaler


def fasta_lengths(path):
    lengths = {}
    key = None
    with path.open() as source:
        for line in source:
            if line.startswith(">"):
                key = line[1:].split()[0]
                if key in lengths:
                    raise ValueError(f"{path}: duplicate contig {key}")
                lengths[key] = 0
            else:
                lengths[key] += len(line.strip())
    return lengths


def read_best_hits(path):
    hits = {}
    with path.open() as source:
        for line in source:
            qid, sid, identity, _, qlen, _, qs, qe, ss, se, _, score = line.rstrip().split("\t")
            if float(identity) < 99 or abs(int(qe) - int(qs)) + 1 < 0.95 * int(qlen):
                continue
            accession, replicon = sid.split("__", 1)
            start, end = sorted((int(ss), int(se)))
            hit = (accession, replicon, start, end)
            score = float(score)
            previous = hits.get(qid)
            if previous is None or score > previous[0]:
                hits[qid] = (score, {hit})
            elif score == previous[0]:
                previous[1].add(hit)
    return hits


def assign_bin_host(contigs, best_hits):
    """Require an unambiguous majority of all bin bases, including unaligned ones."""
    host_votes = Counter()
    for contig, length in contigs.items():
        if contig not in best_hits:
            continue
        sites = best_hits[contig][1]
        hosts = {site[0] for site in sites}
        if len(hosts) == 1:
            host_votes[next(iter(hosts))] += length
    if not host_votes:
        return None
    host, supporting_bp = host_votes.most_common(1)[0]
    return host if supporting_bp * 2 > sum(contigs.values()) else None


def score_bin(contigs, best_hits, loci):
    host = assign_bin_host(contigs, best_hits)
    if host is None:
        return None, 0, 0
    sites_by_replicon = defaultdict(list)
    for contig in contigs.keys() & best_hits.keys():
        sites = best_hits[contig][1]
        if len(sites) == 1:
            site_host, replicon, start, end = next(iter(sites))
            if site_host == host:
                sites_by_replicon[replicon].append((start, end))
    n_loci = 0
    n_recovered = 0
    for replicon, (starts, ends) in loci[host].items():
        n_loci += len(starts)
        threshold = np.ceil(0.8 * (ends - starts + 1))
        recovered = np.zeros(len(starts), dtype=bool)
        for lo, hi in sites_by_replicon[replicon]:
            shared = np.minimum(ends, hi) - np.maximum(starts, lo) + 1
            recovered |= shared >= threshold
        n_recovered += int(recovered.sum())
    return host, n_recovered, n_loci


def predict_fraction(train, test, columns):
    x_train = train[columns].to_numpy()
    outcomes = train["recovery_fraction"].to_numpy()
    if np.isclose(outcomes.mean(), 0) or np.isclose(outcomes.mean(), 1):
        return np.full(len(test), outcomes.mean())
    model = make_pipeline(StandardScaler(), LogisticRegression())
    # A weighted binary fit gives one unit of total weight to each training bin.
    model.fit(
        np.vstack((x_train, x_train)),
        np.repeat([1, 0], len(train)),
        logisticregression__sample_weight=np.concatenate((outcomes, 1 - outcomes)),
    )
    return model.predict_proba(test[columns].to_numpy())[:, 1]


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("project", type=Path)
    parser.add_argument("scratch", type=Path)
    args = parser.parse_args()
    root, scratch = args.project, args.scratch
    catalog = pd.read_csv(root / "benchmark/reference_genome_manifest.tsv", sep="\t")
    species = catalog.set_index("assembly_accession")["species"]
    design = pd.read_csv(root / "benchmark/pilot_community_design.tsv", sep="\t")
    coords = pd.read_csv(root / "results/ref_structural_features/ref_gene_features.tsv", sep="\t")
    keys = ["assembly_accession", "replicon_accession", "start_bp", "end_bp"]
    loci = defaultdict(dict)
    for (host, replicon), records in coords.drop_duplicates(keys).groupby(keys[:2]):
        loci[host][replicon] = (records["start_bp"].to_numpy(), records["end_bp"].to_numpy())

    rows = []
    for cid in design.loc[design["community_id"] != "COMM_00_SMOKE", "community_id"]:
        results = root / "results/gate0a" / cid
        work = scratch / "work" / cid
        bins = sorted((work / "refinement/binette/final_bins").glob("*.fa"))
        bins = bins or sorted((work / "metabat2").glob("*.fa"))
        if len(bins) != int((results / "bin_count.txt").read_text()):
            raise ValueError(f"{cid}: saved bin count disagrees with input FASTAs")
        if not bins:
            continue
        quality = pd.read_csv(results / "qc/checkm2/quality_report.tsv", sep="\t").set_index("Name")
        if not quality.index.is_unique or set(quality.index) != {p.stem for p in bins}:
            raise ValueError(f"{cid}: CheckM2 identities disagree with input FASTAs")
        best_hits = read_best_hits(results / "contigs_vs_ref.blast6.tsv")
        for path in bins:
            qc = quality.loc[path.stem]
            observed = fasta_lengths(path)
            host, recovered, denominator = score_bin(observed, best_hits, loci)
            rows.append({
                "community_id": cid,
                "bin_id": path.stem,
                "checkm2_completeness": float(qc["Completeness"]) / 100,
                "checkm2_contamination": float(qc["Contamination"]) / 100,
                "log_n50": float(np.log1p(qc["Contig_N50"])),
                "log_contig_count": float(np.log1p(len(observed))),
                "benchmark_host": host,
                "benchmark_species": species[host] if host else None,
                "n_recovered_loci": recovered if host else None,
                "n_truth_loci": denominator if host else None,
                "recovery_fraction": recovered / denominator if denominator else None,
            })
    bins = pd.DataFrame(rows)
    observed_columns = ["checkm2_completeness", "checkm2_contamination", "log_n50", "log_contig_count"]
    if not np.isfinite(bins[observed_columns].to_numpy()).all():
        raise ValueError("Non-finite observed bin feature")
    scored = bins.dropna(subset=["recovery_fraction"]).copy()
    if scored.empty:
        raise ValueError("No host-adjudicable bins to compare")
    predictions = []
    # Each test bin is scored once, withholding both its community and its species.
    for (community, taxon), test in scored.groupby(["community_id", "benchmark_species"]):
        train = scored[(scored["community_id"] != community) & (scored["benchmark_species"] != taxon)]
        if train.empty:
            raise ValueError(f"Empty training fold after withholding {community} and {taxon}")
        fold = test.copy()
        fold["checkm2_raw"] = fold["checkm2_completeness"]
        fold["checkm2_calibrated"] = predict_fraction(train, test, ["checkm2_completeness"])
        fold["observed_logistic"] = predict_fraction(train, test, observed_columns)
        predictions.append(fold)
    scores = pd.concat(predictions, ignore_index=True)
    metrics = []
    y = scores["recovery_fraction"].to_numpy()
    for name in ("checkm2_raw", "checkm2_calibrated", "observed_logistic"):
        p = scores[name].to_numpy()
        metrics.append({
            "model": name,
            "n_test_bins": len(y),
            "mean_absolute_fraction_error": np.mean(abs(p - y)),
            "bin_weighted_brier": np.mean(y * (1 - p) ** 2 + (1 - y) * p ** 2),
        })
    output = root / "results/phase0_observed_bins"
    output.mkdir(parents=True, exist_ok=True)
    bins.to_csv(output / "all_bins.tsv", sep="\t", index=False)
    scores.to_csv(output / "heldout_bin_predictions.tsv", sep="\t", index=False)
    pd.DataFrame(metrics).to_csv(output / "heldout_bin_metrics.tsv", sep="\t", index=False)
    print(f"Evaluated {len(scores)} host-adjudicable bins among {len(bins)} recovered bins.")


if __name__ == "__main__":
    main()
