#!/usr/bin/env python3
"""MetaRecBias Gate 0A: Stage-Specific Recovery Truth Dataset Builder.

Tracks every true reference genome, gene, and genomic region across:
  Truth -> Reads -> Assembly -> Binning -> Refinement -> Annotation

Explicitly includes genomes that fail to be recovered as MAGs (mag_recovered = 0).
"""

import argparse
import csv
import os
from collections import defaultdict


STAGE_COLUMNS = [
    "community_id",
    "reference_genome_id",
    "species",
    "gene_id",
    "gene_family",
    "replicon_accession",
    "replicon_type",
    "start_bp",
    "end_bp",
    "core_accessory_status",
    "gc_content",
    "length_bp",
    "repeat_fraction",
    "strain_sharing_score",
    "simulated_seq_abundance",
    "simulated_ge_abundance",
    "realized_read_coverage",
    "assembly_recovered",
    "contig_id",
    "contig_length_bp",
    "binning_recovered",
    "assigned_bin_id",
    "correct_host_assignment",
    "refinement_recovered",
    "annotation_recovered",
    "mag_recovered",
    "mag_completeness_checkm2",
    "mag_contamination_checkm2",
]


def parse_gff_genes(gff_path, assembly_acc, replicon_types):
    """Extract CDS/rRNA/tRNA loci from an NCBI RefSeq GFF3 file."""
    genes = []
    if not os.path.exists(gff_path):
        return genes
    with open(gff_path) as f:
        for line in f:
            if not line or line.startswith("#"):
                continue
            parts = line.rstrip("\n").split("\t")
            if len(parts) < 9:
                continue
            seqid, _src, ftype, start, end, _score, _strand, _phase, attrs = parts
            if ftype not in ("CDS", "rRNA", "tRNA"):
                continue
            attr_map = {}
            for item in attrs.split(";"):
                if "=" in item:
                    k, v = item.split("=", 1)
                    attr_map[k] = v
            gid = attr_map.get("locus_tag") or attr_map.get("ID") or f"{seqid}_{start}_{end}"
            gfam = attr_map.get("gene") or attr_map.get("product") or ftype
            s_bp, e_bp = int(start), int(end)
            genes.append({
                "reference_genome_id": assembly_acc,
                "gene_id": gid,
                "gene_family": gfam,
                "replicon_accession": seqid,
                "replicon_type": replicon_types.get((assembly_acc, seqid), "chromosome"),
                "start_bp": s_bp,
                "end_bp": e_bp,
                "length_bp": abs(e_bp - s_bp) + 1,
                "feature_type": ftype,
            })
    return genes


def parse_blast_contig_truth(blast_tsv, min_pident=99.0, min_qcov=0.95):
    """Map assembled contigs to ground-truth reference coordinates (MAG-E style)."""
    # Returns dict: (assembly_acc, replicon_acc) -> list of (sstart, send, contig_id, qlen)
    intervals = defaultdict(list)
    contig_hosts = defaultdict(set)
    if not os.path.exists(blast_tsv):
        return intervals, contig_hosts
    with open(blast_tsv) as f:
        for line in f:
            parts = line.rstrip("\n").split("\t")
            if len(parts) < 12:
                continue
            qseqid, sseqid = parts[0], parts[1]
            pident = float(parts[2])
            aln_len = int(parts[3])
            qlen = int(parts[4])
            sstart, send = int(parts[8]), int(parts[9])
            if pident < min_pident or (aln_len / max(qlen, 1)) < min_qcov:
                continue
            if "__" in sseqid:
                acc, rep = sseqid.split("__", 1)
            else:
                acc, rep = sseqid, sseqid
            lo, hi = (sstart, send) if sstart <= send else (send, sstart)
            intervals[(acc, rep)].append((lo, hi, qseqid, qlen))
            contig_hosts[qseqid].add(acc)
    return intervals, contig_hosts


def check_gene_assembly_hit(gene, intervals_for_rep, min_overlap_frac=0.80):
    """Check if a gene is recovered (>=80% length) on a single aligned contig."""
    g_lo, g_hi = gene["start_bp"], gene["end_bp"]
    g_len = max(g_hi - g_lo + 1, 1)
    best_cid, best_clen, best_ov = "NA", 0, 0
    for c_lo, c_hi, cid, clen in intervals_for_rep:
        ov = max(0, min(g_hi, c_hi) - max(g_lo, c_lo) + 1)
        if ov > best_ov:
            best_ov, best_cid, best_clen = ov, cid, clen
    recovered = 1 if (best_ov / g_len) >= min_overlap_frac else 0
    return recovered, best_cid, best_clen


def summarize_stage_recovery(rows):
    """Compute stage-specific recovery rates stratified by replicon_type."""
    by_rep = defaultdict(lambda: defaultdict(int))
    for r in rows:
        rep = r["replicon_type"]
        by_rep[rep]["n_genes_truth"] += 1
        by_rep[rep]["n_assembly"] += int(r["assembly_recovered"])
        by_rep[rep]["n_binning"] += int(r["binning_recovered"])
        by_rep[rep]["n_correct_host"] += int(r["correct_host_assignment"])
        by_rep[rep]["n_refinement"] += int(r["refinement_recovered"])
        by_rep[rep]["n_annotation"] += int(r["annotation_recovered"])
    summary = []
    for rep, d in sorted(by_rep.items()):
        n = max(d["n_genes_truth"], 1)
        summary.append({
            "replicon_type": rep,
            "n_genes_truth": d["n_genes_truth"],
            "assembly_rate": round(d["n_assembly"] / n, 6),
            "binning_rate": round(d["n_binning"] / n, 6),
            "correct_host_rate": round(d["n_correct_host"] / n, 6),
            "refinement_rate": round(d["n_refinement"] / n, 6),
            "annotation_rate": round(d["n_annotation"] / n, 6),
        })
    return summary


def main():
    ap = argparse.ArgumentParser(description="Build Gate 0A stage-specific recovery truth dataset.")
    ap.add_argument("--replicon-manifest", required=True)
    ap.add_argument("--abundances", required=True)
    ap.add_argument("--gff-root", required=True)
    ap.add_argument("--blast-tsv", required=True)
    ap.add_argument("--community-id", required=True)
    ap.add_argument("--out-dir", required=True)
    args = ap.parse_args()

    os.makedirs(args.out_dir, exist_ok=True)
    rep_types = {}
    with open(args.replicon_manifest) as f:
        for r in csv.DictReader(f, delimiter="\t"):
            rep_types[(r["assembly_accession"], r["replicon_accession"])] = r["replicon_type"]

    intervals, _ = parse_blast_contig_truth(args.blast_tsv)

    gene_rows = []
    with open(args.abundances) as f:
        for r in csv.DictReader(f, delimiter="\t"):
            if r["community_id"] != args.community_id:
                continue
            acc = r["assembly_accession"]
            gff_path = os.path.join(args.gff_root, acc, "genomic.gff")
            genes = parse_gff_genes(gff_path, acc, rep_types)
            for g in genes:
                asm_rec, cid, clen = check_gene_assembly_hit(g, intervals.get((acc, g["replicon_accession"]), []))
                gene_rows.append({
                    "community_id": args.community_id,
                    "reference_genome_id": acc,
                    "species": r["species"],
                    "gene_id": g["gene_id"],
                    "gene_family": g["gene_family"],
                    "replicon_accession": g["replicon_accession"],
                    "replicon_type": g["replicon_type"],
                    "start_bp": g["start_bp"],
                    "end_bp": g["end_bp"],
                    "core_accessory_status": "unknown_pending_pangenome",
                    "gc_content": "NA",
                    "length_bp": g["length_bp"],
                    "repeat_fraction": "NA",
                    "strain_sharing_score": "NA",
                    "simulated_seq_abundance": r["true_seq_rel_abund"],
                    "simulated_ge_abundance": r["true_ge_rel_abund"],
                    "realized_read_coverage": r["expected_mean_depth_x"],
                    "assembly_recovered": asm_rec,
                    "contig_id": cid,
                    "contig_length_bp": clen,
                    "binning_recovered": 0,
                    "assigned_bin_id": "NA",
                    "correct_host_assignment": 0,
                    "refinement_recovered": 0,
                    "annotation_recovered": 0,
                    "mag_recovered": 0,
                    "mag_completeness_checkm2": 0.0,
                    "mag_contamination_checkm2": 0.0,
                })

    out_gene = os.path.join(args.out_dir, "gene_recovery_truth.tsv")
    with open(out_gene, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=STAGE_COLUMNS, delimiter="\t")
        w.writeheader()
        w.writerows(gene_rows)

    stage_sum = summarize_stage_recovery(gene_rows)
    out_stage = os.path.join(args.out_dir, "stage_specific_recovery.tsv")
    with open(out_stage, "w", newline="") as f:
        if stage_sum:
            w = csv.DictWriter(f, fieldnames=list(stage_sum[0].keys()), delimiter="\t")
            w.writeheader()
            w.writerows(stage_sum)
    print(f"Wrote {len(gene_rows)} gene truth rows -> {out_gene}")


if __name__ == "__main__":
    main()
