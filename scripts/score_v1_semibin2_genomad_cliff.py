#!/usr/bin/env python3
"""Compare MetaBAT2 vs SemiBin2 replicon-stratified (chromosome vs plasmid) contig recovery,
correct-host assignment accuracy, and geNomad plasmid recall on COMM_07 and COMM_09.

Runs directly on OSC after Job 14 (14_upgrade_v1_env_and_semibin2_genomad.slurm).
"""
from __future__ import annotations

import csv
import gzip
from collections import defaultdict
from pathlib import Path
import sys


def load_replicon_types(manifest: Path) -> dict[str, tuple[str, str]]:
    """Return sseqid -> (assembly_accession, replicon_type)."""
    rep_info: dict[str, tuple[str, str]] = {}
    with manifest.open() as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            key = f"{r['assembly_accession']}__{r['replicon_accession']}"
            rep_info[key] = (r["assembly_accession"], r["replicon_type"])
    return rep_info


def load_contig_truth(blast6: Path, rep_info: dict[str, tuple[str, str]]) -> dict[str, tuple[str, str, int]]:
    """Assign each contig (>=1000 bp) its best BLAST hit: contig -> (assembly_accession, replicon_type, qlen)."""
    best: dict[str, tuple[float, str, str, int]] = {}
    with blast6.open() as fh:
        for line in fh:
            parts = line.rstrip("\n").split("\t")
            qseqid, sseqid = parts[0], parts[1]
            pident = float(parts[2])
            alen = int(parts[3])
            qlen = int(parts[4])
            bitscore = float(parts[11])
            if qlen < 1000 or pident < 99.0 or (alen / max(qlen, 1)) < 0.90:
                continue
            info = rep_info.get(sseqid)
            if info is None:
                continue
            prev = best.get(qseqid)
            if prev is None or bitscore > prev[0]:
                best[qseqid] = (bitscore, info[0], info[1], qlen)
    return {k: (v[1], v[2], v[3]) for k, v in best.items()}


def load_contig_to_bin(bins_dir: Path) -> dict[str, str]:
    c2b: dict[str, str] = {}
    if not bins_dir.exists():
        return c2b
    for fp in sorted(bins_dir.iterdir()):
        if not fp.is_file():
            continue
        name = fp.name
        if not (name.endswith(".fa") or name.endswith(".fna") or name.endswith(".fa.gz") or name.endswith(".fna.gz")):
            continue
        opener = gzip.open if name.endswith(".gz") else open
        with opener(fp, "rt") as fh:
            for line in fh:
                if line.startswith(">"):
                    c2b[line[1:].strip().split()[0]] = name
    return c2b


def infer_bin_hosts(
    c2b: dict[str, str], truth: dict[str, tuple[str, str, int]]
) -> dict[str, str]:
    """Assign each bin its majority chromosomal assembly_accession (by bp)."""
    bin_chr_bp: dict[str, dict[str, int]] = defaultdict(lambda: defaultdict(int))
    for cid, bid in c2b.items():
        tr = truth.get(cid)
        if tr is None:
            continue
        acc, rt, qlen = tr
        if rt == "chromosome":
            bin_chr_bp[bid][acc] += qlen
    hosts: dict[str, str] = {}
    for bid, acc_map in bin_chr_bp.items():
        hosts[bid] = max(acc_map.items(), key=lambda kv: kv[1])[0]
    return hosts


def load_genomad_plasmids(tsv: Path) -> set[str]:
    if not tsv.exists():
        return set()
    with tsv.open() as fh:
        return {r["seq_name"] for r in csv.DictReader(fh, delimiter="\t")}


def main() -> None:
    ess = Path(sys.argv[1])
    scratch = Path(sys.argv[2])
    rep_info = load_replicon_types(ess / "benchmark" / "reference_replicon_manifest.tsv")
    out_path = ess / "results" / "v1_multibinner_genomad" / "multibinner_replicon_cliff_summary.tsv"

    rows = []
    for cid in ("COMM_07_MED_SINGLE_UNIF", "COMM_09_MED_PLASMID_HIGH"):
        blast6 = ess / "results" / "gate0a" / cid / "contigs_vs_ref.blast6.tsv"
        truth = load_contig_truth(blast6, rep_info)
        mb2_c2b = load_contig_to_bin(scratch / "work" / cid / "metabat2")
        sb2_c2b = load_contig_to_bin(scratch / "work" / "v1_upgrade" / cid / "semibin2" / "output_bins")
        gn_plas = load_genomad_plasmids(ess / "results" / "v1_multibinner_genomad" / cid / "genomad_plasmids.tsv")

        for binner, c2b in (("MetaBAT2", mb2_c2b), ("SemiBin2", sb2_c2b)):
            bin_hosts = infer_bin_hosts(c2b, truth)
            for rtype in ("chromosome", "plasmid"):
                c_all = [(c, acc, l) for c, (acc, rt, l) in truth.items() if rt == rtype]
                tot_bp = sum(l for _, _, l in c_all)
                bin_bp = sum(l for c, _, l in c_all if c in c2b)
                corr_bp = sum(
                    l for c, acc, l in c_all if c in c2b and bin_hosts.get(c2b[c]) == acc
                )
                wrong_bp = bin_bp - corr_bp
                gn_bp = sum(l for c, _, l in c_all if c in gn_plas)
                rows.append(
                    {
                        "community_id": cid,
                        "binner": binner,
                        "replicon_type": rtype,
                        "n_assembled_contigs_ge1kb": len(c_all),
                        "assembled_bp": tot_bp,
                        "binned_bp": bin_bp,
                        "binning_bp_recovery_rate": f"{bin_bp / max(tot_bp, 1):.6f}",
                        "correct_host_bp": corr_bp,
                        "correct_host_bp_recovery_rate": f"{corr_bp / max(tot_bp, 1):.6f}",
                        "wrong_host_bp_share_among_binned": f"{wrong_bp / max(bin_bp, 1):.6f}",
                        "genomad_plasmid_tagged_bp_rate": f"{gn_bp / max(tot_bp, 1):.6f}",
                    }
                )

    out_path.parent.mkdir(parents=True, exist_ok=True)
    with out_path.open("w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0].keys()), delimiter="\t")
        w.writeheader()
        w.writerows(rows)
    print(f"Wrote {len(rows)} rows to {out_path}")
    for r in rows:
        print(
            f"  {r['community_id']} | {r['binner']:8s} | {r['replicon_type']:10s} | "
            f"bin={100*float(r['binning_bp_recovery_rate']):5.1f}% | "
            f"correct_host={100*float(r['correct_host_bp_recovery_rate']):5.1f}% | "
            f"wrong_host_in_bin={100*float(r['wrong_host_bp_share_among_binned']):5.1f}% | "
            f"geNomad={100*float(r['genomad_plasmid_tagged_bp_rate']):5.1f}%"
        )


if __name__ == "__main__":
    main()
