// MetaUQ v1.0.0 — Input Ingestion (SRA/ENA), Pre/Post-QC (FastQC + MultiQC),
// and Replicon/Feature Helper Processes (zero-gap wiring across all 6 tiers).

process V1_SRA_FETCH {
    tag "$sra_id"
    label 'process_medium'
    container 'quay.io/biocontainers/sra-tools:3.1.1--h4304569_2'
    publishDir "${params.outdir}/00_sra_reads", mode: 'copy', enabled: params.save_sra_reads

    input:
    val(sra_id)

    output:
    tuple val(meta), path("${sra_id}_1.fastq.gz"), path("${sra_id}_2.fastq.gz"), emit: reads

    script:
    meta = [id: sra_id]
    """
    fasterq-dump --split-files --threads ${task.cpus} --temp \${TMPDIR:-.} ${sra_id}
    if [ -f "${sra_id}_1.fastq" ] && [ -f "${sra_id}_2.fastq" ]; then
        gzip -c ${sra_id}_1.fastq > ${sra_id}_1.fastq.gz
        gzip -c ${sra_id}_2.fastq > ${sra_id}_2.fastq.gz
        rm -f ${sra_id}_1.fastq ${sra_id}_2.fastq
    else
        echo "ERROR: ${sra_id} did not produce two paired FASTQ files" >&2
        exit 1
    fi
    """

    stub:
    meta = [id: sra_id]
    """
    printf '@r1/1\\nACGTACGT\\n+\\nIIIIIIII\\n' | gzip -c > ${sra_id}_1.fastq.gz
    printf '@r1/2\\nTGCATGCA\\n+\\nIIIIIIII\\n' | gzip -c > ${sra_id}_2.fastq.gz
    """
}

process V1_FASTQC {
    tag "$meta.id"
    label 'process_single'
    container 'quay.io/biocontainers/fastqc:0.12.1--hdfd78af_0'
    publishDir "${params.outdir}/v1_qc/fastqc", mode: 'copy', pattern: '*_fastqc.zip'

    input:
    tuple val(meta), path(r1, stageAs: 'r1/*'), path(r2, stageAs: 'r2/*')

    output:
    tuple val(meta), path("*_fastqc.zip"), emit: zip

    script:
    """
    mkdir reads_for_qc
    link_mate() {
        case "\$1" in
            *.[gG][zZ]) ln -s "../\$1" "reads_for_qc/\$2.fastq.gz" ;;
            *) ln -s "../\$1" "reads_for_qc/\$2.fastq" ;;
        esac
    }
    link_mate "${r1}" '${meta.id}_R1'
    link_mate "${r2}" '${meta.id}_R2'
    fastqc --quiet --threads ${task.cpus} --outdir . reads_for_qc/*
    rm -f *_fastqc.html
    """

    stub:
    """
    touch ${meta.id}_R1_fastqc.zip ${meta.id}_R2_fastqc.zip
    """
}

process V1_MULTIQC {
    tag "cohort_multiqc"
    label 'process_single'
    container 'quay.io/biocontainers/multiqc:1.25.1--pyhdfd78af_0'
    publishDir "${params.outdir}/v1_qc/multiqc", mode: 'copy', pattern: 'multiqc_data'

    input:
    path(qc_files)

    output:
    path("multiqc_data"), emit: data

    script:
    """
    multiqc --force --fn_as_s_name --fullnames --no-report .
    python3 - <<'CHECK_REPORTS'
    import ast
    import csv
    import json
    from pathlib import Path

    # Reports from different libraries can have identical internal input filenames.
    # Only the staged report filename is guaranteed to retain the library ID.
    for module, suffix in (("fastp", "_fastp.json"), ("fastqc", "_fastqc.zip")):
        expected = {p.name for p in Path(".").glob("*" + suffix)}
        if not expected:
            continue
        path = Path("multiqc_data") / ("multiqc_" + module + ".txt")
        with path.open(encoding="utf-8", newline="") as stream:
            rows = list(csv.DictReader(stream, delimiter=chr(9)))
        if len(rows) != len(expected) or {row["Sample"] for row in rows} != expected:
            raise SystemExit("MultiQC lost, duplicated or renamed a " + module + " report")
        if module == "fastp":
            for row in rows:
                with Path(row["Sample"]).open(encoding="utf-8") as src:
                    native = json.load(src)["summary"]
                summary = ast.literal_eval(row["summary"])
                for stage in ("before_filtering", "after_filtering"):
                    if summary[stage]["total_reads"] != native[stage]["total_reads"]:
                        raise SystemExit("MultiQC read count differs from the input fastp report")
    CHECK_REPORTS
    """

    stub:
    """
    mkdir -p multiqc_data
    printf 'sample\tstatus\n' > multiqc_data/multiqc_general_stats.txt
    """
}

// Extract geNomad-classified plasmid or viral contigs into dedicated FASTAs for MOB-suite / CheckV / iPHoP / SpacePHARER
process V1_EXTRACT_REPLICON_FASTAS {
    tag "$meta.id"
    label 'process_single'
    container "${params.metauq_container}"

    input:
    tuple val(meta), path(contigs), path(plasmid_summary), path(virus_summary)

    output:
    tuple val(meta), path("${meta.id}_plasmids.fa"), emit: plasmid_fasta
    tuple val(meta), path("${meta.id}_viruses.fa"),  emit: virus_fasta

    script:
    """
    python3 - <<'PY'
import csv

def load_ids(path, col="seq_name"):
    ids = set()
    with open(path) as fh:
        for r in csv.DictReader(fh, delimiter="\\t"):
            v = r.get(col, "").strip()
            if v:
                ids.add(v)
    return ids

plasmid_ids = load_ids("${plasmid_summary}")
virus_ids   = load_ids("${virus_summary}")

with open("${contigs}") as fin, \\
     open("${meta.id}_plasmids.fa", "w") as fp, \\
     open("${meta.id}_viruses.fa", "w") as fv:
    keep_p, keep_v = False, False
    for line in fin:
        if line.startswith(">"):
            cid = line[1:].split()[0]
            keep_p = cid in plasmid_ids
            keep_v = cid in virus_ids
        if keep_p:
            fp.write(line)
        if keep_v:
            fv.write(line)
PY
    """

    stub:
    """
    printf '>contig_p1\\nACGTACGTACGT\\n' > ${meta.id}_plasmids.fa
    printf '>contig_v1\\nTGCATGCATGCA\\n' > ${meta.id}_viruses.fa
    """
}

// Merge optional contig-level feature annotations (AMRFinderPlus AMR/VF + Macrel AMPs) for MetaUQ Replicon Rescue
process V1_MERGE_CONTIG_FEATURES {
    tag "$meta.id"
    label 'process_single'
    container "${params.metauq_container}"

    input:
    tuple val(meta), path(feature_files)

    output:
    tuple val(meta), path("${meta.id}_merged_features.tsv"), emit: merged_features

    script:
    """
    python3 - <<'PY'
import csv
from pathlib import Path

rows = []
for p in sorted(Path(".").glob("*.tsv")):
    if p.name == "${meta.id}_merged_features.tsv":
        continue
    with p.open() as fh:
        for r in csv.DictReader(fh, delimiter="\\t"):
            cid = r.get("contig_id", "").strip()
            if cid:
                rows.append((cid, r.get("feature_type", "FEATURE"), r.get("feature_name", "unknown")))

with open("${meta.id}_merged_features.tsv", "w", newline="") as out:
    w = csv.writer(out, delimiter="\\t")
    w.writerow(["contig_id", "feature_type", "feature_name"])
    w.writerows(rows)
PY
    """

    stub:
    """
    printf 'contig_id\\tfeature_type\\tfeature_name\\ncontig_p1\\tAMR\\ttet(W)\\n' > ${meta.id}_merged_features.tsv
    """
}

// Extract bacterial CRISPR spacers from assembled contigs for SpacePHARER phage-host matching
process V1_EXTRACT_CRISPR_SPACERS {
    tag "$meta.id"
    label 'process_single'
    container 'quay.io/biocontainers/minced:0.4.2--hdfd78af_1'
    publishDir "${params.outdir}/v1_spacepharer/spacers", mode: 'copy'

    input:
    tuple val(meta), path(contigs)

    output:
    tuple val(meta), path("${meta.id}_crispr_spacers.fna"), emit: spacers

    script:
    """
    minced -spacers ${contigs} ${meta.id}_minced.txt ${meta.id}_minced.gff || true
    if [ -f "${meta.id}_minced_spacers.fa" ]; then
        mv ${meta.id}_minced_spacers.fa ${meta.id}_crispr_spacers.fna
    else
        touch ${meta.id}_crispr_spacers.fna
    fi
    """

    stub:
    """
    printf '>spacer_1\\nACGTACGTACGTACGTACGTACGTACGTACGT\\n' > ${meta.id}_crispr_spacers.fna
    """
}
