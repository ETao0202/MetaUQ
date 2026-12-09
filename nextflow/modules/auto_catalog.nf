process AUTO_GUNC {
    tag 'catalog'
    label 'process_medium'
    container 'quay.io/biocontainers/gunc:1.0.6--pyhdfd78af_0'
    publishDir "${params.outdir}/auto/chimera", mode: 'copy'

    input:
    path catalog
    path database, stageAs: 'db/*'

    output:
    path 'gunc_max_css.tsv', emit: report

    script:
    """
    gunc run --input_dir "${catalog}" --file_suffix .fa --db_file db/* \\
        --threads ${task.cpus} --out_dir gunc_out
    reports=(gunc_out/GUNC.*.maxCSS_level.tsv)
    test "\${#reports[@]}" -eq 1
    mv "\${reports[0]}" gunc_max_css.tsv
    """

    stub:
    """
    printf 'genome\tpass.GUNC\n' > gunc_max_css.tsv
    for genome in "${catalog}"/*.fa; do
        printf '%s\tTrue\n' "\$(basename "\$genome" .fa)" >> gunc_max_css.tsv
    done
    """
}

process AUTO_GTDB_TK {
    tag 'catalog'
    label 'process_high'
    memory { 64.GB * task.attempt }
    container 'quay.io/biocontainers/gtdbtk:2.4.0--pyhdfd78af_1'
    publishDir "${params.outdir}/auto/taxonomy", mode: 'copy'

    input:
    path catalog
    path database, stageAs: 'gtdb_data'

    output:
    path 'classification', emit: reports

    script:
    """
    export GTDBTK_DATA_PATH="\$PWD/gtdb_data"
    gtdbtk classify_wf --genome_dir "${catalog}" --extension fa --out_dir gtdbtk_out \\
        --cpus ${task.cpus} --pplacer_cpus 1 --skip_ani_screen
    mkdir classification
    shopt -s nullglob
    reports=(gtdbtk_out/*.summary.tsv gtdbtk_out/*.failed_genomes.tsv)
    for report in "\${reports[@]}"; do
        cp -L -- "\$report" classification/
    done
    if (( \${#reports[@]} == 0 )); then
        echo 'GTDB-Tk did not emit a summary or failed-genomes table.' >&2
        exit 1
    fi
    """

    stub:
    """
    mkdir classification
    printf 'user_genome\tclassification\n' > classification/gtdbtk.bac120.summary.tsv
    for genome in "${catalog}"/*.fa; do
        printf '%s\td__Bacteria\n' "\$(basename "\$genome" .fa)" >> classification/gtdbtk.bac120.summary.tsv
    done
    """
}

process AUTO_REMAG {
    tag { meta.id }
    label 'process_high'
    container 'quay.io/biocontainers/remag:0.6.2--pyhdfd78af_0'
    publishDir { "${params.outdir}/auto/eukaryotic_bins/${meta.id}" }, mode: 'copy'

    input:
    tuple val(meta), path(contigs, stageAs: 'assembly/*'), path(bam, stageAs: 'alignments.bam')

    output:
    tuple val(meta), path('bins'), emit: bins
    path 'bin_assignments.tsv'

    script:
    """
    remag assembly/* -c alignments.bam -o remag_out --threads ${task.cpus}
    if [[ ! -e remag_out/bins.csv && ! -d remag_out/bins ]]; then
        echo 'REMAG returned without its assignment table or bins directory; recovery is unknown.' >&2
        exit 2
    fi
    mkdir bins
    printf 'contig_id\tbin_id\n' > bin_assignments.tsv
    shopt -s nullglob
    for genome in remag_out/bins/*.{fa,fna,fasta}; do
        awk '/^>/ { headers++; next } NF && headers { bases += length(\$0) } END { exit !(headers && bases) }' "\$genome" || {
            echo "REMAG returned an empty or malformed FASTA: \$genome" >&2
            exit 2
        }
        cp -- "\$genome" bins/
        name="\$(basename "\$genome")"
        awk -v bin="\${name%.*}" '/^>/ { print substr(\$1, 2) "\t" bin }' "\$genome" >> bin_assignments.tsv
    done
    """

    stub:
    """
    mkdir bins
    printf '>euk_contig\nACGT\n' > bins/bin_0.fa
    printf 'contig_id\tbin_id\neuk_contig\tbin_0\n' > bin_assignments.tsv
    """
}

process AUTO_LORBIN {
    tag { sample_id }
    label 'process_high'
    container { params.lorbin_container }
    publishDir { "${params.outdir}/longread_binning/${sample_id}/lorbin" }, mode: 'copy'

    input:
    tuple val(sample_id), path(contigs, stageAs: 'contigs.fa'), path(bam), path(bai)

    output:
    tuple val(sample_id), path('bins'), emit: by_sample
    path 'bin_assignments.tsv'

    script:
    """
    export OMP_NUM_THREADS=${task.cpus} OPENBLAS_NUM_THREADS=${task.cpus} MKL_NUM_THREADS=${task.cpus}
    mkdir bins
    printf 'contig_id\tbin_id\n' > bin_assignments.tsv
    eligible=\$(awk '/^>/ { if (bp >= 1500) n++; bp = 0; next }
        { bp += length(\$0) }
        END { if (bp >= 1500) n++; print n + 0 }' contigs.fa)
    if (( eligible < 3 )); then
        exit 0
    fi
    LorBin bin -fa contigs.fa -b "${bam}" -o lorbin_out --num_process ${task.cpus}
    test -s lorbin_out/label.csv
    shopt -s nullglob
    for genome in lorbin_out/output_bins/*.fa; do
        cp -- "\$genome" bins/
        awk -v bin="\$(basename "\$genome" .fa)" '/^>/ { print substr(\$1, 2) "\t" bin }' "\$genome" >> bin_assignments.tsv
    done
    """

    stub:
    """
    mkdir bins
    printf '>contig_1\nACGT\n' > bins/bin_0.fa
    printf 'contig_id\tbin_id\ncontig_1\tbin_0\n' > bin_assignments.tsv
    """
}

process AUTO_DBCAN {
    tag { meta.id }
    label 'process_medium'
    container 'quay.io/biocontainers/dbcan:4.1.4--pyhdfd78af_0'
    publishDir "${params.outdir}/auto/mag_plugins/cazy", mode: 'copy'

    input:
    tuple val(meta), path(proteins, stageAs: 'proteins.faa')
    path database, stageAs: 'database'

    output:
    tuple val(meta), path("${meta.id}.dbcan.tsv"), emit: annotation

    script:
    """
    run_dbcan proteins.faa protein --db_dir database --out_dir dbcan_out \\
        --dia_cpu ${task.cpus} --hmm_cpu ${task.cpus} --dbcan_thread ${task.cpus}
    mv dbcan_out/overview.txt '${meta.id}.dbcan.tsv'
    """

    stub:
    """
    printf 'Gene ID\tHMMER\nmock_gene\tGH5\n' > '${meta.id}.dbcan.tsv'
    """
}

process AUTO_KOFAM {
    tag { meta.id }
    label 'process_medium'
    container 'quay.io/biocontainers/kofamscan:1.3.0--hdfd78af_2'
    publishDir "${params.outdir}/auto/mag_plugins/kofam", mode: 'copy'

    input:
    tuple val(meta), path(proteins, stageAs: 'proteins.faa')
    path database, stageAs: 'database'

    output:
    tuple val(meta), path("${meta.id}.kofam.tsv"), emit: annotation

    script:
    """
    exec_annotation -f detail-tsv --cpu ${task.cpus} -p database/profiles -k database/ko_list \\
        -o '${meta.id}.kofam.tsv' proteins.faa
    """

    stub:
    """
    printf '*\tmock_gene\tK00001\t100\t150\t1e-40\n' > '${meta.id}.kofam.tsv'
    """
}
