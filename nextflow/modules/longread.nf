process METAUQ_FLYE {
    tag { sample_id }
    label 'process_high'
    container 'quay.io/biocontainers/flye:2.9.7--py311h93bbee8_0'
    publishDir "${params.outdir}/longread_assembly", mode: 'copy'

    input:
    tuple val(sample_id), path(reads, stageAs: 'reads/*')
    val read_type

    output:
    tuple val(sample_id), path("${sample_id}_contigs.fa"), emit: contigs
    path "${sample_id}_assembly.gfa", emit: graph

    script:
    def preset = read_type == 'hifi' ? '--pacbio-hifi' : '--nano-hq'
    """
    flye --meta ${preset} reads/* --out-dir assembly --threads ${task.cpus}
    test -s assembly/assembly.fasta
    mv assembly/assembly.fasta '${sample_id}_contigs.fa'
    mv assembly/assembly_graph.gfa '${sample_id}_assembly.gfa'
    """

    stub:
    """
    printf '>contig_1\nACGT\n' > '${sample_id}_contigs.fa'
    printf 'H\tVN:Z:1.0\n' > '${sample_id}_assembly.gfa'
    """
}

process METAUQ_METAMDBG {
    tag { sample_id }
    label 'process_high'
    container 'quay.io/biocontainers/metamdbg:1.4--h3be2455_0'
    publishDir "${params.outdir}/longread_assembly", mode: 'copy'

    input:
    tuple val(sample_id), path(reads, stageAs: 'reads/*')
    val read_type

    output:
    tuple val(sample_id), path("${sample_id}_contigs.fa"), emit: contigs

    script:
    def preset = read_type == 'hifi' ? '--in-hifi' : '--in-ont'
    """
    metaMDBG asm --out-dir assembly ${preset} reads/* --threads ${task.cpus}
    gzip -dc assembly/contigs.fasta.gz > '${sample_id}_contigs.fa'
    test -s '${sample_id}_contigs.fa'
    """

    stub:
    """
    printf '>contig_1\nACGT\n' > '${sample_id}_contigs.fa'
    """
}

process METAUQ_HIFIASM_META {
    tag { sample_id }
    label 'process_high'
    container 'quay.io/biocontainers/hifiasm_meta:hamtv0.3.5--h5ca1c30_0'
    publishDir "${params.outdir}/longread_assembly", mode: 'copy'

    input:
    tuple val(sample_id), path(reads, stageAs: 'reads/*')
    val bloom_bits

    output:
    tuple val(sample_id), path("${sample_id}_contigs.fa"), emit: contigs
    path "${sample_id}_assembly.gfa", emit: graph

    script:
    """
    hifiasm_meta -f ${bloom_bits} -t ${task.cpus} -o assembly reads/*
    awk -F '\t' '\$1 == "S" && \$3 != "*" {print ">" \$2; print \$3}' assembly.p_ctg.gfa \
        > '${sample_id}_contigs.fa'
    test -s '${sample_id}_contigs.fa'
    mv assembly.p_ctg.gfa '${sample_id}_assembly.gfa'
    """

    stub:
    """
    printf '>contig_1\nACGT\n' > '${sample_id}_contigs.fa'
    printf 'H\tVN:Z:1.0\n' > '${sample_id}_assembly.gfa'
    """
}

process METAUQ_RACON_OVERLAPS {
    tag { sample_id }
    label 'process_medium'
    container 'quay.io/biocontainers/minimap2:2.31--h118bc1c_0'

    input:
    tuple val(sample_id), path(contigs, stageAs: 'assembly/*'), path(reads, stageAs: 'reads/*')
    val read_type

    output:
    tuple val(sample_id), path('overlaps.paf'), emit: overlaps

    script:
    def preset = read_type == 'hifi' ? 'map-hifi' : 'map-ont'
    """
    minimap2 -x ${preset} -t ${task.cpus} assembly/* reads/* > overlaps.paf
    if [ ! -s overlaps.paf ]; then
        echo 'Racon needs mapped reads. Check that the reads match the assembly and have sufficient coverage.' >&2
        exit 1
    fi
    """

    stub:
    """
    touch overlaps.paf
    """
}

process METAUQ_RACON_POLISH {
    tag { sample_id }
    label 'process_medium'
    container 'quay.io/biocontainers/racon:1.5.0--h077b44d_8'
    publishDir "${params.outdir}/longread_polishing", mode: 'copy'

    input:
    tuple val(sample_id), path(contigs, stageAs: 'assembly/*'), path(reads, stageAs: 'reads/*'), path(overlaps)

    output:
    tuple val(sample_id), path("${sample_id}_polished.fa"), emit: contigs

    script:
    """
    racon --include-unpolished -t ${task.cpus} reads/* "${overlaps}" assembly/* > '${sample_id}_polished.fa'
    test -s '${sample_id}_polished.fa'
    """

    stub:
    """
    cp assembly/* '${sample_id}_polished.fa'
    """
}

process METAUQ_LONGREAD_MAP {
    tag { sample_id }
    label 'process_medium'
    container 'quay.io/biocontainers/mulled-v2-66534bcbb7031a148b13e2ad42583020b9cd25c4:ad4c240457048f1d3cc0bd8c8fa39bf27d222eb7-0'
    publishDir "${params.outdir}/longread_mapping", mode: 'copy', enabled: params.save_lr_alignments

    input:
    tuple val(sample_id), path(contigs, stageAs: 'contigs.fa'), path(reads, stageAs: 'reads/*')
    val read_type

    output:
    tuple val(sample_id), path("${sample_id}.sorted.bam"), path("${sample_id}.sorted.bam.bai"), emit: alignments

    script:
    def preset = read_type == 'hifi' ? 'map-hifi' : 'map-ont'
    def mapping_threads = Math.max(1, (task.cpus as int) - 1)
    """
    set -o pipefail
    minimap2 -ax ${preset} -t ${mapping_threads} contigs.fa reads/* \
        | samtools sort -o '${sample_id}.sorted.bam' -
    samtools index '${sample_id}.sorted.bam'
    """

    stub:
    """
    touch '${sample_id}.sorted.bam' '${sample_id}.sorted.bam.bai'
    """
}

process METAUQ_SEMIBIN_LONGREAD {
    tag { sample_id }
    label 'process_high'
    container 'quay.io/biocontainers/semibin:2.1.0--pyhdfd78af_0'
    publishDir { "${params.outdir}/longread_binning/${sample_id}/semibin2" }, mode: 'copy'

    input:
    tuple val(sample_id), path(contigs, stageAs: 'contigs.fa'), path(bam), path(bai)

    output:
    path 'bins'
    tuple val(sample_id), path('bins'), emit: by_sample
    path 'bin_assignments.tsv'

    script:
    """
    set -o pipefail
    mkdir -p bins semibin
    printf 'contig_id\tbin_id\n' > bin_assignments.tsv
    if ! SemiBin2 single_easy_bin -i contigs.fa -b "${bam}" -o semibin \
        --sequencing-type long_read --threads ${task.cpus} > semibin2.log 2>&1; then
        cat semibin2.log >&2
        if grep -qiE "Number of bins prior to reclustering: 0|orfs\\.faa is empty" semibin2.log; then
            echo "SemiBin2 long-read yielded 0 bins prior to reclustering; emitting empty bin directory." >&2
        else
            exit 1
        fi
    else
        cat semibin2.log >&2
    fi
    shopt -s nullglob
    for bin in semibin/output_bins/*.fa.gz; do
        cp -- "\$bin" bins/
        bin_id=\${bin##*/}
        gzip -dc -- "\$bin" | awk -v id="\${bin_id%.fa.gz}" '/^>/ {print substr(\$1, 2) "\t" id}' \
            >> bin_assignments.tsv
    done
    """

    stub:
    """
    mkdir bins
    printf '>contig_1\nACGT\n' | gzip -c > bins/bin_0.fa.gz
    printf 'contig_id\tbin_id\ncontig_1\tbin_0\n' > bin_assignments.tsv
    """
}
