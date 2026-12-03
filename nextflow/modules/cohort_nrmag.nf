// Cohort-Level Assembly Modes (grouped / co-assembly) & Species-Level nrMAG Catalog
// Uses modern `skani` (10x faster than FastANI) + CheckM2 quality scoring (Completeness - 5*Contamination).

process V1_MEGAHIT_COASSEMBLE {
    tag "$group_id"
    label 'process_high'
    container 'quay.io/biocontainers/megahit:1.2.9--h43eeafb_5'
    publishDir "${params.outdir}/v1_coassembly", mode: 'copy', pattern: "*_{contigs.fa,assembly.verified.json}"

    input:
    tuple val(group_id), path(r1_list), path(r2_list)

    output:
    tuple val(meta), path("${group_id}_contigs.fa"),             emit: contigs
    tuple val(meta), path("${group_id}_assembly.verified.json"), emit: receipt

    script:
    meta = [id: group_id]
    def r1_csv = r1_list.collect { it.name }.join(',')
    def r2_csv = r2_list.collect { it.name }.join(',')
    """
    megahit -1 ${r1_csv} -2 ${r2_csv} -t ${task.cpus} -o megahit_out
    mv megahit_out/final.contigs.fa ${group_id}_contigs.fa
    rm -rf megahit_out
    metauq verify-stage --stage megahit_coassembly --path ${group_id}_contigs.fa --kind fasta \\
        --min-records 1 --receipt ${group_id}_assembly.verified.json
    """

    stub:
    meta = [id: group_id]
    """
    printf '>contig_1\\nACGTACGTACGT\\n' > ${group_id}_contigs.fa
    echo '{"stage":"megahit_coassembly","status":"stub"}' > ${group_id}_assembly.verified.json
    """
}

// Species-level (95% ANI) cohort nrMAG dereplication using `skani` + CheckM2 quality score
process V1_DEREP_NRMAG_SKANI {
    tag "cohort_nrmag_derep"
    label 'process_high'
    container 'quay.io/biocontainers/skani:0.2.2--ha6fb395_2'
    publishDir "${params.outdir}/v1_nrmag_catalog", mode: 'copy'

    input:
    path(bin_dirs)
    path(checkm2_tables)

    output:
    path("nrmag_catalog"),               emit: nrmag_dir
    path("nrmag_clusters.tsv"),          emit: clusters_tsv
    path("nrmag_derep.verified.json"),   emit: receipt

    script:
    """
    mkdir -p all_hq_bins nrmag_catalog
    python3 - <<'PY'
import csv, gzip, shutil
from pathlib import Path

qual = {}
for tsv in sorted(Path(".").glob("*_checkm2_quality.tsv")):
    sid = tsv.name.replace("_checkm2_quality.tsv", "")
    with tsv.open() as fh:
        for r in csv.DictReader(fh, delimiter="\\t"):
            comp = float(r.get("Completeness", 0.0))
            cont = float(r.get("Contamination", 100.0))
            if comp >= float("${params.mag_min_completeness}") and cont <= float("${params.mag_max_contamination}"):
                qual[f"{sid}__{r['Name']}"] = (comp - 5.0 * cont, comp, cont)

staged = []
for bdir in sorted(Path(".").glob("*_bins")):
    sid = bdir.name.replace("_bins", "")
    for fa in sorted(bdir.glob("*.fa*")):
        stem = fa.name.replace(".fa.gz", "").replace(".fna.gz", "").replace(".fa", "").replace(".fna", "")
        key = f"{sid}__{stem}"
        if qual and key not in qual:
            continue
        dst = Path("all_hq_bins") / f"{key}.fa"
        if fa.suffix == ".gz":
            with gzip.open(fa, "rb") as fin, dst.open("wb") as fout:
                shutil.copyfileobj(fin, fout)
        else:
            shutil.copy2(fa, dst)
        staged.append(dst)
print(f"Staged {len(staged)} passing MAGs for skani 95% ANI dereplication.")
PY

    if [ "\$(ls -1 all_hq_bins/*.fa 2>/dev/null | wc -l)" -gt 0 ]; then
        skani triangle -t ${task.cpus} --sparse all_hq_bins/*.fa > skani_pairs.tsv
    else
        touch skani_pairs.tsv
    fi

    python3 - <<'PY'
import csv, shutil
from collections import defaultdict
from pathlib import Path

qual = {}
for tsv in sorted(Path(".").glob("*_checkm2_quality.tsv")):
    sid = tsv.name.replace("_checkm2_quality.tsv", "")
    with tsv.open() as fh:
        for r in csv.DictReader(fh, delimiter="\\t"):
            comp = float(r.get("Completeness", 0.0))
            cont = float(r.get("Contamination", 100.0))
            qual[f"{sid}__{r['Name']}"] = (comp - 5.0 * cont, comp, cont)

mags = sorted(p.stem for p in Path("all_hq_bins").glob("*.fa"))
parent = {m: m for m in mags}
def find(x):
    while parent[x] != x:
        parent[x] = parent[parent[x]]
        x = parent[x]
    return x

if Path("skani_pairs.tsv").stat().st_size > 0:
    with open("skani_pairs.tsv") as fh:
        for line in fh:
            if line.startswith("Ref_file") or not line.strip():
                continue
            parts = line.rstrip("\\n").split("\\t")
            if len(parts) < 5:
                continue
            a, b = Path(parts[0]).stem, Path(parts[1]).stem
            ani = float(parts[2])
            af1, af2 = float(parts[3]), float(parts[4])
            if a in parent and b in parent and ani >= float("${params.derep_ani}") and max(af1, af2) >= float("${params.derep_af}"):
                ra, rb = find(a), find(b)
                if ra != rb:
                    parent[rb] = ra

clusters = defaultdict(list)
for m in mags:
    clusters[find(m)].append(m)

with open("nrmag_clusters.tsv", "w", newline="") as out:
    w = csv.writer(out, delimiter="\\t")
    w.writerow(["cluster_id", "representative_mag", "member_mag", "quality_score", "completeness", "contamination", "cluster_size"])
    for idx, (_, members) in enumerate(sorted(clusters.items()), start=1):
        cid = f"SGB_{idx:05d}"
        rep = max(members, key=lambda m: qual.get(m, (0.0, 0.0, 0.0))[0])
        shutil.copy2(Path("all_hq_bins") / f"{rep}.fa", Path("nrmag_catalog") / f"{rep}.fa")
        for m in sorted(members):
            qs, comp, cont = qual.get(m, (0.0, 0.0, 0.0))
            w.writerow([cid, rep, m, f"{qs:.2f}", f"{comp:.2f}", f"{cont:.2f}", len(members)])
PY

    metauq verify-stage --stage nrmag_derep --path nrmag_clusters.tsv --kind tsv \\
        --required-cols cluster_id,representative_mag,member_mag --min-records 0 \\
        --receipt nrmag_derep.verified.json
    """

    stub:
    """
    mkdir -p nrmag_catalog
    printf '>contig_1\\nACGTACGTACGT\\n' > nrmag_catalog/S01__bin.0.fa
    printf 'cluster_id\\trepresentative_mag\\tmember_mag\\tquality_score\\tcompleteness\\tcontamination\\tcluster_size\\nSGB_00001\\tS01__bin.0\\tS01__bin.0\\t92.50\\t95.00\\t0.50\\t1\\n' > nrmag_clusters.tsv
    echo '{"stage":"nrmag_derep","status":"stub"}' > nrmag_derep.verified.json
    """
}

// Quantify all cohort samples against the dereplicated nrMAG catalog -> ML/ParSlet-ready matrix
process V1_QUANTIFY_NRMAG_MATRIX {
    tag "$meta.id"
    label 'process_medium'
    container 'quay.io/biocontainers/coverm:0.7.0--hb4818e0_2'
    publishDir "${params.outdir}/v1_nrmag_quant", mode: 'copy'

    input:
    tuple val(meta), path(r1), path(r2)
    path(nrmag_dir)

    output:
    tuple val(meta), path("${meta.id}_nrmag_abundance.tsv"), emit: abundance

    script:
    """
    if [ "\$(ls -1 ${nrmag_dir}/*.fa 2>/dev/null | wc -l)" -gt 0 ]; then
        coverm genome -t ${task.cpus} -1 ${r1} -2 ${r2} \\
            --genome-fasta-directory ${nrmag_dir} -x fa \\
            -m relative_abundance mean covered_fraction \\
            --min-covered-fraction ${params.coverm_min_covered_fraction} \\
            -o ${meta.id}_nrmag_abundance.tsv
    else
        echo -e "Genome\\tRelative Abundance (%)\\tMean\\tCovered Fraction" > ${meta.id}_nrmag_abundance.tsv
    fi
    """

    stub:
    """
    echo -e 'Genome\\tRelative Abundance (%)\\tMean\\tCovered Fraction\\nS01__bin.0\\t45.2\\t18.4\\t0.91\\n' > ${meta.id}_nrmag_abundance.tsv
    """
}
