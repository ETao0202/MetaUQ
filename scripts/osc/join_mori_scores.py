"""Join already-scored tabular Mori benchmark outputs for the paper.

No sequence files are opened here. Each input must cover both mock samples.
"""
from __future__ import annotations

import argparse
import csv
import math
from pathlib import Path
from statistics import mean, median


SAMPLES = ("DRR466876_Cell", "DRR466894_DNA")


def _read(path):
    with path.open(encoding="utf-8-sig", newline="") as stream:
        return list(csv.DictReader(stream, delimiter="\t", strict=True))


def _unique(rows, key):
    mapping = {r[key]: r for r in rows}
    if not rows or len(mapping) != len(rows) or not all(mapping):
        raise ValueError(f"Missing or duplicate {key} in scores")
    return mapping


def _percent(value):
    x = float(value)
    if not 0 <= x <= 100:
        raise ValueError(f"Invalid percentage {value}")
    return x


def _top_hits(rows):
    # Match the earlier four-arm records. Keep one comparison per query.
    by_query = {}
    for row in rows:
        query = Path(row["Query_file"]).stem
        hit = (_percent(row["ANI"]), _percent(row["Align_fraction_ref"]),
               _percent(row["Align_fraction_query"]), Path(row["Ref_file"]).stem)
        if query not in by_query or hit > by_query[query]:
            by_query[query] = hit
    return by_query


def join(scores: Path, pipeline: str):
    summary = _unique(_read(scores / f"{pipeline}_summary.tsv"), "sample")
    if set(summary) != set(SAMPLES):
        raise ValueError("Expected exactly the two Mori samples")
    all_bins, totals = [], []
    for sample in SAMPLES:
        source = summary[sample]
        root = scores / sample
        quality = _unique(_read(root / "checkm2/quality_report.tsv"), "Name")
        gunc = _unique(_read(root / "gunc/GUNC.progenomes_2.1.maxCSS_level.tsv"), "genome")
        best = _top_hits(_read(scores / f"{sample}_skani.tsv"))
        if not best:
            raise ValueError(f"No reference matches to audit for {sample}. Check the comparison log.")
        if set(quality) != set(gunc) or set(best) - set(quality):
            raise ValueError(f"Conflicting score identifiers for {sample}")
        if source["pipeline"] != pipeline or int(source["truth_genomes_total"]) != 18:
            raise ValueError(f"Wrong reference set or pipeline for {sample}")
        rows = []
        for key, record in sorted(quality.items()):
            g = gunc[key]
            flag = g["pass.GUNC"].strip().lower()
            n50, size, count = (int(record[k]) for k in ("Contig_N50", "Genome_Size", "Total_Contigs"))
            css = float(g["clade_separation_score"])
            contamination = float(record["Contamination"])
            if (min(n50, size, count) < 1 or not 0 <= css <= 1 or flag not in {"true", "false"}
                    or not math.isfinite(contamination) or contamination < 0):
                raise ValueError(f"Invalid score for {sample}/{key}")
            ani, ref, query, acc = best.get(key, (None, None, None, None))
            rows.append(dict(pipeline=pipeline, sample=sample, bin_id=key,
                             completeness=_percent(record["Completeness"]), contamination=contamination,
                             contig_n50=n50, genome_size=size, total_contigs=count, gunc_css=css,
                             gunc_pass=flag == "true", skani_ref=acc, skani_ani=ani,
                             skani_align_ref=ref, skani_align_query=query))

        hq = sum(r["completeness"] >= 90 and r["contamination"] <= 5 for r in rows)
        mq = sum(r["completeness"] >= 50 and r["contamination"] <= 10 for r in rows) - hq
        checks = dict(n_bins=len(rows), hq_bins=hq, mq_bins=mq, gunc_evaluated=len(rows),
                      gunc_pass=sum(r["gunc_pass"] for r in rows))
        if any(int(source[k]) != value for k, value in checks.items()):
            raise ValueError(f"Quality metrics disagree with original scorer for {sample}")
        matched = [r for r in rows if r["skani_ref"]]

        def recovered(min_ref):
            return len({r["skani_ref"] for r in matched if r["skani_ani"] >= 99
                        and r["skani_align_ref"] >= min_ref and r["skani_align_query"] >= 95})

        def average(field):
            return round(mean(r[field] for r in matched), 3)

        totals.append(dict(source, median_contig_n50=median(r["contig_n50"] for r in rows),
                           mean_contigs_per_bin=round(mean(r["total_contigs"] for r in rows), 1),
                           skani_matched_18=len({r["skani_ref"] for r in matched}),
                           skani_rec_99_85_95=recovered(85), skani_rec_99_90_95=recovered(90),
                           skani_mean_ani=average("skani_ani"), skani_mean_align_ref=average("skani_align_ref"),
                           skani_mean_align_query=average("skani_align_query")))
        all_bins.extend(rows)
    return all_bins, totals


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("scores", type=Path)
    parser.add_argument("out", type=Path)
    parser.add_argument("--pipeline", choices=["atlas", "nfcore_mag"], default="atlas")
    args = parser.parse_args()
    data = join(args.scores, args.pipeline)
    args.out.mkdir(parents=True, exist_ok=True)
    for suffix, records in zip(("per_bin", "combined_metrics"), data):
        path = args.out / f"{args.pipeline}_mori_{suffix}.tsv"
        with path.open("x", encoding="utf-8", newline="") as stream:
            writer = csv.DictWriter(stream, fieldnames=list(records[0]), delimiter="\t", lineterminator="\n")
            writer.writeheader()
            writer.writerows(records)


if __name__ == "__main__":
    main()
