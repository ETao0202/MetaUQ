process AUTO_LONG_QC {
    tag { meta.id }
    label 'process_medium'
    container 'quay.io/biocontainers/chopper:0.15.0--h7f49ad2_0'
    publishDir "${params.outdir}/auto/read_qc", mode: 'copy', pattern: '*.tsv'

    input:
    tuple val(meta), path(reads, stageAs: 'reads/*')

    output:
    tuple val(meta), path("${meta.id}.filtered.fastq.gz"), emit: reads
    path "${meta.id}.long_read_qc.tsv"

    script:
    """
    set -o pipefail
    input=(reads/*)
    if [[ "\${input[0]}" == *.[gG][zZ] ]]; then
        input_reads=\$(gzip -dc -- "\${input[0]}" | awk 'END {if (NR == 0 || NR % 4) exit 2; print NR/4}')
        gzip -dc -- "\${input[0]}" | chopper -l ${params.auto_lr_min_length} -q ${params.auto_lr_min_quality} --threads ${task.cpus} | gzip -c > '${meta.id}.filtered.fastq.gz'
    else
        input_reads=\$(awk 'END {if (NR == 0 || NR % 4) exit 2; print NR/4}' "\${input[0]}")
        chopper -i "\${input[0]}" -l ${params.auto_lr_min_length} -q ${params.auto_lr_min_quality} --threads ${task.cpus} | gzip -c > '${meta.id}.filtered.fastq.gz'
    fi
    kept_reads=\$(gzip -dc '${meta.id}.filtered.fastq.gz' | awk 'END {if (NR % 4) exit 2; print NR/4}')
    printf 'input_reads\\tretained_reads\\n%s\\t%s\\n' "\$input_reads" "\$kept_reads" > '${meta.id}.long_read_qc.tsv'
    if (( kept_reads == 0 )); then
        echo 'Long-read QC retained no reads. Check the FASTQ and filter settings.' >&2
        exit 2
    fi
    """

    stub:
    """
    printf '@example\nACGT\n+\nIIII\n' | gzip -c > '${meta.id}.filtered.fastq.gz'
    printf 'input_reads\tretained_reads\n1\t1\n' > '${meta.id}.long_read_qc.tsv'
    """
}

process AUTO_CLASSIFY_MAG {
    tag { meta.id }
    label 'process_medium'
    container 'quay.io/biocontainers/tiara:1.0.3'
    publishDir "${params.outdir}/auto/domain", mode: 'copy'

    input:
    tuple val(meta), path(genome, stageAs: 'genome/*')
    path implementation, stageAs: 'tiara_domain.py'

    output:
    tuple val(meta), path("${meta.id}.domain.tsv"), emit: domain

    script:
    """
    python3 tiara_domain.py genome/* '${meta.id}.domain.tsv' ${params.auto_domain_fraction} ${task.cpus}
    """

    stub:
    def domain = meta.domain == 'eukaryote' ? 'eukaryote' : 'bacteria'
    """
    printf 'domain\tsupported_fraction\ttotal_bp\n${domain}\t1.000000\t1000\n' > '${meta.id}.domain.tsv'
    """
}

process AUTO_CHECKM2_MAG {
    tag { meta.id }
    label 'process_medium'
    container 'quay.io/biocontainers/checkm2:1.1.0--pyh7e72e81_1'
    publishDir "${params.outdir}/auto/quality", mode: 'copy'

    input:
    tuple val(meta), path(genome, stageAs: 'genome/*')
    path database, stageAs: 'database.dmnd'

    output:
    tuple val(meta), path("${meta.id}.checkm2.tsv"), emit: quality

    script:
    """
    input=(genome/*)
    case "\${input[0]}" in
        *.[gG][zZ]) gzip -dc -- "\${input[0]}" > input.fna ;;
        *) ln -s "\${input[0]}" input.fna ;;
    esac
    checkm2 predict --threads ${task.cpus} --input input.fna --output-directory checkm2 --database_path database.dmnd
    test -s checkm2/quality_report.tsv
    cp checkm2/quality_report.tsv '${meta.id}.checkm2.tsv'
    """

    stub:
    """
    printf 'Name\tCompleteness\tContamination\ninput\t95.0\t1.0\n' > '${meta.id}.checkm2.tsv'
    """
}

process AUTO_CHECKM2_BATCH {
    tag { sample_id }
    label 'process_medium'
    container 'quay.io/biocontainers/checkm2:1.1.0--pyh7e72e81_1'
    publishDir "${params.outdir}/auto/quality", mode: 'copy'

    input:
    tuple val(sample_id), val(mag_pairs), path(genomes, stageAs: 'genomes/*')
    path database, stageAs: 'database.dmnd'

    output:
    tuple val(sample_id), path("${sample_id}.batch_checkm2.tsv"), emit: quality

    script:
    def pairJson = groovy.json.JsonOutput.toJson(mag_pairs)
    """
    mkdir -p prepared
    python3 - <<'PY'
import gzip, json, shutil
from pathlib import Path

pairs = json.loads('''${pairJson}''')
for mid, fname in pairs:
    src = Path('genomes') / fname
    dst = Path('prepared') / f"{mid}.fna"
    if src.suffix.lower() == '.gz':
        with gzip.open(src, 'rb') as fin, dst.open('wb') as fout:
            shutil.copyfileobj(fin, fout)
    else:
        shutil.copy2(src, dst)
PY
    checkm2 predict --threads ${task.cpus} --input prepared/*.fna --output-directory checkm2 --database_path database.dmnd --force
    test -s checkm2/quality_report.tsv
    cp checkm2/quality_report.tsv '${sample_id}.batch_checkm2.tsv'
    """

    stub:
    """
    printf 'Name\tCompleteness\tContamination\n' > '${sample_id}.batch_checkm2.tsv'
    for mid in ${mag_pairs.collect { "'${it[0]}'" }.join(' ')}; do
        printf '%s\t95.0\t1.0\n' "\$mid" >> '${sample_id}.batch_checkm2.tsv'
    done
    """
}

process AUTO_CONTIG2BIN {
    tag { meta.id }
    label 'process_single'
    container "${params.metauq_container}"

    input:
    tuple val(meta), path(bin_dir, stageAs: 'bins')

    output:
    tuple val(meta), path("${meta.id}_contig2bin.tsv"), emit: contig2bin

    script:
    """
    python3 - <<'PY'
import csv, gzip
from pathlib import Path

with open("${meta.id}_contig2bin.tsv", "w", newline="") as out:
    w = csv.writer(out, delimiter="\\t")
    w.writerow(["contig_id", "bin_id"])
    for fa in sorted(Path("bins").iterdir()):
        if not fa.is_file() or fa.stat().st_size == 0:
            continue
        opener = gzip.open if fa.suffix.lower() == ".gz" else open
        with opener(fa, "rt") as fh:
            for line in fh:
                if line.startswith(">"):
                    w.writerow([line[1:].split()[0], fa.name])
PY
    """

    stub:
    """
    printf 'contig_id\\tbin_id\\ncontig_1\\tbin.0.fa\\n' > '${meta.id}_contig2bin.tsv'
    """
}

process AUTO_BAKTA_MAG {
    tag { meta.id }
    label 'process_medium'
    container 'quay.io/biocontainers/bakta:1.12.2--pyhdfd78af_0'
    publishDir "${params.outdir}/auto/annotation", mode: 'copy'

    input:
    tuple val(meta), path(genome, stageAs: 'genome/*')
    path database, stageAs: 'database'

    output:
    tuple val(meta), path("${meta.id}.bakta/*.gff3"), path("${meta.id}.bakta/*.tsv"), emit: annotation
    tuple val(meta), path("${meta.id}.bakta/${meta.id}.faa"), emit: proteins

    script:
    """
    mkdir -p .tmp .bakta_tmp
    export TMPDIR="\$PWD/.tmp"
    input=(genome/*)
    bakta --meta --db database --threads ${task.cpus} --tmp-dir "\$PWD/.bakta_tmp" --prefix '${meta.id}' \\
        --output '${meta.id}.bakta' "\${input[0]}"
    rm -rf .tmp .bakta_tmp
    test -s '${meta.id}.bakta/${meta.id}.gff3'
    test -s '${meta.id}.bakta/${meta.id}.tsv'
    test -s '${meta.id}.bakta/${meta.id}.faa'
    """

    stub:
    """
    mkdir '${meta.id}.bakta'
    printf '##gff-version 3\n' > '${meta.id}.bakta/${meta.id}.gff3'
    printf '# feature\n' > '${meta.id}.bakta/${meta.id}.tsv'
    printf '>mock_gene\nMKA\n' > '${meta.id}.bakta/${meta.id}.faa'
    """
}

process AUTO_CARVEME_MAG {
    tag { meta.id }
    label 'process_medium'
    container 'quay.io/biocontainers/carveme:1.6.6--pyhdfd78af_1'
    publishDir "${params.outdir}/auto/gem", mode: 'copy'

    input:
    tuple val(meta), path(genome, stageAs: 'genome/*')

    output:
    tuple val(meta), path("${meta.id}.xml"), emit: model

    script:
    """
    input=(genome/*)
    case "\${input[0]}" in
        *.[gG][zZ]) gzip -dc -- "\${input[0]}" > input.fna ;;
        *) ln -s "\${input[0]}" input.fna ;;
    esac
    carve --solver scip --dna input.fna -o '${meta.id}.xml'
    test -s '${meta.id}.xml'
    """

    stub:
    """
    printf '<sbml/>\n' > '${meta.id}.xml'
    """
}

process AUTO_METAEUK_MAG {
    tag { meta.id }
    label 'process_high'
    container 'quay.io/biocontainers/eukcc:2.3.1--pyhdfd78af_0'
    publishDir "${params.outdir}/auto/eukaryotic_genes", mode: 'copy'

    input:
    tuple val(meta), path(genome, stageAs: 'genome/*')
    path proteins, stageAs: 'reference/*'

    output:
    tuple val(meta), path("${meta.id}.fas"), path("${meta.id}.headersMap.tsv"), emit: genes
    path "${meta.id}.gff", optional: true, emit: coordinates

    script:
    """
    input=(genome/*)
    case "\${input[0]}" in
        *.[gG][zZ]) gzip -dc -- "\${input[0]}" > input.fna ;;
        *) ln -s "\${input[0]}" input.fna ;;
    esac
    metaeuk easy-predict input.fna reference/* '${meta.id}' metaeuk_tmp --threads ${task.cpus}
    # MetaEuk 4 in the EukCC image writes a mapping per protein and no GFF.
    proteins_count=\$(awk '/^>/ {n++} END {print n+0}' '${meta.id}.fas')
    mapping_count=\$(awk 'NF {n++} END {print n+0}' '${meta.id}.headersMap.tsv')
    if [[ "\$proteins_count" != "\$mapping_count" ]]; then
        echo 'MetaEuk protein and header-map counts differ' >&2
        exit 1
    fi
    """

    stub:
    """
    printf '>protein\nMKA\n' > '${meta.id}.fas'
    printf 'protein\\t1\\n' > '${meta.id}.headersMap.tsv'
    """
}

process AUTO_EGGNOG_FUNCTION {
    tag { meta.id }
    label 'process_high'
    container 'quay.io/biocontainers/eggnog-mapper:2.1.13--pyhdfd78af_2'
    publishDir { "${params.outdir}/auto/${meta.domain == 'eukaryote' ? 'eukaryotic_functions' : 'mag_plugins/eggnog'}" }, mode: 'copy'

    input:
    tuple val(meta), path(proteins, stageAs: 'proteins/*')
    path database, stageAs: 'database'

    output:
    tuple val(meta), path("${meta.id}.emapper.annotations"), emit: annotation

    script:
    """
    mkdir -p .tmp
    export TMPDIR="\$PWD/.tmp"
    faa_in=\$(ls proteins/*.fa* | grep -v '\\.hypotheticals\\.faa\$' | head -n 1)
    emapper.py -m diamond -i "\$faa_in" --itype proteins --cpu ${task.cpus} --temp_dir "\$PWD/.tmp" --data_dir database -o '${meta.id}'
    rm -rf .tmp
    """

    stub:
    """
    printf '#query\tseed_ortholog\n' > '${meta.id}.emapper.annotations'
    """
}

process AUTO_STAGE_MAG {
    tag { meta.id }
    label 'process_single'
    container "${params.metauq_container}"

    input:
    tuple val(meta), path(genome, stageAs: 'genome/*'), val(scores)

    output:
    tuple path("${meta.id}.fa"), path("${meta.id}_${meta.domain == 'eukaryote' ? 'eukcc' : 'checkm2'}_quality.tsv"), emit: staged

    script:
    """
    input=(genome/*)
    case "\${input[0]}" in
        *.[gG][zZ]) gzip -dc -- "\${input[0]}" > "${meta.id}.fa" ;;
        *) cp -L -- "\${input[0]}" "${meta.id}.fa" ;;
    esac
    test -s "${meta.id}.fa"
    printf 'mag_id\\tCompleteness\\tContamination\\n%s\\t%s\\t%s\\n' \
        '${meta.id}' '${scores[0]}' '${scores[1]}' > "${meta.id}_${meta.domain == 'eukaryote' ? 'eukcc' : 'checkm2'}_quality.tsv"
    """
}

process AUTO_CATALOG_INPUT {
    tag 'quality_filtered'
    label 'process_single'
    container "${params.metauq_container}"

    input:
    path genomes, stageAs: 'mag_inputs/*'

    output:
    path 'candidate_mags'

    script:
    """
    mkdir candidate_mags
    shopt -s nullglob
    for genome in mag_inputs/*.fa; do
        cp -L -- "\$genome" candidate_mags/
    done
    """
}

process AUTO_QUANTIFY_LONG {
    tag { meta.id }
    label 'process_medium'
    container 'quay.io/biocontainers/coverm:0.7.0--hb4818e0_2'
    publishDir "${params.outdir}/v1_nrmag_quant", mode: 'copy'

    input:
    tuple val(meta), path(reads)
    path catalog

    output:
    tuple val(meta), path("${meta.id}_nrmag_abundance.tsv"), emit: abundance

    script:
    def mapper = meta.source == 'hifi' ? 'minimap2-hifi' : 'minimap2-ont'
    """
    shopt -s nullglob
    genomes=("${catalog}"/*.fa)
    if (( \${#genomes[@]} )); then
        coverm genome -t ${task.cpus} --single "${reads}" --mapper '${mapper}' \\
            --genome-fasta-directory "${catalog}" -x fa \\
            -m relative_abundance mean covered_fraction \\
            --min-covered-fraction ${params.coverm_min_covered_fraction} \\
            -o "${meta.id}_nrmag_abundance.tsv"
    else
        printf 'Genome\\tRelative Abundance (%%)\\tMean\\tCovered Fraction\\n' > "${meta.id}_nrmag_abundance.tsv"
    fi
    """

    stub:
    """
    printf 'Genome\\tRelative Abundance (%%)\\tMean\\tCovered Fraction\\n' > "${meta.id}_nrmag_abundance.tsv"
    shopt -s nullglob
    for genome in "${catalog}"/*.fa; do
        printf '%s\\t1.0\\t18.5\\t0.94\\n' "\$(basename "\$genome" .fa)" >> "${meta.id}_nrmag_abundance.tsv"
    done
    """
}

process AUTO_COMBINE_CATALOGS {
    tag 'competitive_mapping'
    label 'process_single'
    container "${params.metauq_container}"
    publishDir "${params.outdir}/auto/quant_catalog", mode: 'copy'

    input:
    path prok, stageAs: 'prok_catalog'
    path fungi, stageAs: 'fungal_catalog'

    path origins, stageAs: 'catalogue_lineage.tsv'
    path implementation, stageAs: 'fungal_catalog.py'

    output:
    path 'quant_catalog', emit: catalog
    path 'catalogue_members.tsv', emit: members
    path 'assembly_overlap.tsv', emit: overlaps
    path 'withheld_representatives.tsv', emit: withheld

    script:
    """
    python3 fungal_catalog.py
    """
}
