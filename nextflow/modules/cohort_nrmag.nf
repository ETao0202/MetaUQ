// Cohort-Level Assembly Modes (grouped / co-assembly) & Species-Level nrMAG Catalog
// Uses modern `skani` (10x faster than FastANI) + CheckM2 quality scoring (Completeness - 5*Contamination).

include { metaverityCli } from './metauq/metauq_modules'

process V1_MEGAHIT_COASSEMBLE {
    tag "$group_id"
    label 'process_high'
    container 'quay.io/biocontainers/megahit:1.2.9--h43eeafb_5'
    publishDir "${params.outdir}/v1_coassembly", mode: 'copy', pattern: "*_contigs.fa"

    input:
    tuple val(group_id), path(r1_list, stageAs: 'r1??/*'), path(r2_list, stageAs: 'r2??/*')

    output:
    tuple val(meta), path("${group_id}_contigs.fa"), emit: contigs

    script:
    meta = [id: group_id]
    def r1_csv = r1_list.collect { it.toString() }.join(',')
    def r2_csv = r2_list.collect { it.toString() }.join(',')
    """
    megahit -1 "${r1_csv}" -2 "${r2_csv}" -t ${task.cpus} -o megahit_out
    mv megahit_out/final.contigs.fa ${group_id}_contigs.fa
    rm -rf megahit_out
    """

    stub:
    meta = [id: group_id]
    """
    printf '>contig_1\\nACGTACGTACGT\\n' > ${group_id}_contigs.fa
    """
}

// Stage CheckM2-passing MAGs in MetaUQ container (guarantees Python3 regardless of skani image)
process V1_STAGE_HQ_MAGS {
    tag "cohort_nrmag_stage"
    label 'process_single'
    container "${params.metauq_container}"

    input:
    path(bin_dirs)
    path(checkm2_tables)

    output:
    path("all_hq_bins"), emit: hq_bins_dir

    script:
    """
    mkdir -p all_hq_bins
    python3 - <<'PY'
import csv, gzip, re, shutil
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
    sid = bdir.name.removesuffix("_bins")
    for fa in sorted(bdir.iterdir()):
        stem = re.sub(r"(?i)[.](?:fa|fna|fasta)(?:[.]gz)?\$", "", fa.name)
        if not fa.is_file() or stem == fa.name:
            continue
        key = f"{sid}__{stem}"
        if key not in qual:
            continue
        dst = Path("all_hq_bins") / f"{key}.fa"
        if fa.suffix.lower() == ".gz":
            with gzip.open(fa, "rb") as fin, dst.open("wb") as fout:
                shutil.copyfileobj(fin, fout)
        else:
            shutil.copy2(fa, dst)
        staged.append(dst)
print(f"Staged {len(staged)} passing MAGs for skani dereplication.")
PY
    """

    stub:
    """
    mkdir -p all_hq_bins
    printf '>contig_1\\nACGTACGTACGT\\n' > all_hq_bins/S01__bin.0.fa
    """
}

// Pure skani ANI triangle step (zero Python/MetaUQ dependency inside skani Biocontainer)
process V1_SKANI_TRIANGLE {
    tag "cohort_skani_ani"
    label 'process_high'
    container 'quay.io/biocontainers/skani:0.2.2--ha6fb395_2'

    input:
    path(hq_bins_dir)

    output:
    path("skani_pairs.tsv"), emit: pairs

    script:
    // skani reports pairs above its AF floor. Preserve pairs at the user's inclusive cutoff.
    def screeningAf = params.derep_af.toString().toBigDecimal() > 15 ? 15 : 0
    """
    shopt -s nullglob
    genomes=("${hq_bins_dir}"/*.fa)
    if (( \${#genomes[@]} > 1 )); then
        skani triangle -t ${task.cpus} --sparse --min-af ${screeningAf} "\${genomes[@]}" > skani_pairs.tsv
    else
        touch skani_pairs.tsv
    fi
    """

    stub:
    """
    touch skani_pairs.tsv
    """
}

// Cluster skani ANI graph + pick highest CheckM2 quality representative + verify-stage in MetaUQ container
process V1_DEREP_NRMAG_SKANI {
    tag "cohort_nrmag_derep"
    label 'process_single'
    container "${params.metauq_container}"
    publishDir { task.process.tokenize(':').last() == 'AUTO_FUNGAL_DEREP' ? "${params.outdir}/auto/fungal_catalog" : "${params.outdir}/v1_nrmag_catalog" }, mode: 'copy'

    input:
    path(hq_bins_dir)
    path(skani_pairs)
    path(checkm2_tables)

    output:
    path("nrmag_catalog"),               emit: nrmag_dir
    path("nrmag_clusters.tsv"),          emit: clusters_tsv
    path("nrmag_derep.verified.json"),   emit: receipt

    script:
    def p0_env = params.osc_envs_root ? "export PATH=\"${params.osc_envs_root}/metauq_phase0/bin:\$PATH\"" : ""
    """
    ${p0_env}
    mkdir -p nrmag_catalog
    python3 - <<'PY'
import csv, shutil
from collections import defaultdict
from pathlib import Path

qual = {}
for tsv in sorted(Path(".").glob("*_checkm2_quality.tsv")) + sorted(Path(".").glob("*_eukcc_quality.tsv")):
    sid = tsv.name.replace("_checkm2_quality.tsv", "")
    with tsv.open() as fh:
        for r in csv.DictReader(fh, delimiter="\\t"):
            comp = float(r.get("Completeness", 0.0))
            cont = float(r.get("Contamination", 100.0))
            mag_id = r.get("mag_id") or f"{sid}__{r['Name']}"
            qual[mag_id] = (comp - 5.0 * cont, comp, cont)

hq_dir = Path("${hq_bins_dir}")
mags = sorted(p.stem for p in hq_dir.glob("*.fa"))
parent = {m: m for m in mags}
def find(x):
    while parent[x] != x:
        parent[x] = parent[parent[x]]
        x = parent[x]
    return x

pairs_path = Path("${skani_pairs}")
if pairs_path.stat().st_size > 0:
    with pairs_path.open() as fh:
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
        shutil.copy2(hq_dir / f"{rep}.fa", Path("nrmag_catalog") / f"{rep}.fa")
        for m in sorted(members):
            qs, comp, cont = qual.get(m, (0.0, 0.0, 0.0))
            w.writerow([cid, rep, m, f"{qs:.2f}", f"{comp:.2f}", f"{cont:.2f}", len(members)])
PY

    ${metaverityCli()} verify-stage --stage nrmag_derep --path nrmag_clusters.tsv --kind tsv \\
        --required-cols cluster_id,representative_mag,member_mag --min-records 0 \\
        --tool-version "quay.io/biocontainers/skani:0.2.2--ha6fb395_2" \\
        --db-version "ani${params.derep_ani}_af${params.derep_af}" \\
        --receipt nrmag_derep.verified.json
    """

    stub:
    """
    mkdir -p nrmag_catalog
    printf 'cluster_id\\trepresentative_mag\\tmember_mag\\tquality_score\\tcompleteness\\tcontamination\\tcluster_size\\n' > nrmag_clusters.tsv
    shopt -s nullglob
    idx=0
    for genome in "${hq_bins_dir}"/*.fa; do
        cp "\$genome" nrmag_catalog/
        mag=\$(basename "\$genome" .fa)
        idx=\$((idx + 1))
        printf 'SGB_%05d\\t%s\\t%s\\t90.00\\t95.00\\t1.00\\t1\\n' "\$idx" "\$mag" "\$mag" >> nrmag_clusters.tsv
    done
    printf '{"stage":"nrmag_derep","status":"stub"}\\n' > nrmag_derep.verified.json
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
    printf 'Genome\\tRelative Abundance (%%)\\tMean\\tCovered Fraction\\n' > ${meta.id}_nrmag_abundance.tsv
    shopt -s nullglob
    for genome in "${nrmag_dir}"/*.fa; do
        printf '%s\\t1.0\\t18.5\\t0.94\\n' "\$(basename "\$genome" .fa)" >> ${meta.id}_nrmag_abundance.tsv
    done
    """
}
