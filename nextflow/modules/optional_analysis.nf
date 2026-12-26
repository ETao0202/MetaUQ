process METAUQ_MYLOASM {
    tag { sample_id }
    label 'process_high'
    container 'quay.io/biocontainers/myloasm:0.7.1--h7f49ad2_0'
    publishDir "${params.outdir}/longread_assembly", mode: 'copy'

    input:
    tuple val(sample_id), path(reads, stageAs: 'reads/*')
    val read_type

    output:
    tuple val(sample_id), path("${sample_id}_contigs.fa"), emit: contigs
    path "${sample_id}_assembly.gfa", emit: graph

    script:
    def preset = read_type == 'hifi' ? '--hifi' : '--nano-r10'
    """
    myloasm reads/* ${preset} --threads ${task.cpus} --output-dir assembly --clean-dir
    test -s assembly/assembly_primary.fa
    test -s assembly/final_contig_graph.gfa
    mv assembly/assembly_primary.fa '${sample_id}_contigs.fa'
    mv assembly/final_contig_graph.gfa '${sample_id}_assembly.gfa'
    """

    stub:
    """
    printf '>contig_1\nACGT\n' > '${sample_id}_contigs.fa'
    printf 'H\tVN:Z:1.0\n' > '${sample_id}_assembly.gfa'
    """
}

process METAUQ_QUICKBIN {
    tag { sample_id ?: 'assembly' }
    label 'process_medium'
    container 'quay.io/biocontainers/bbmap:40.06--h09cc210_0'
    publishDir {
        sample_id ? "${params.outdir}/longread_binning/${sample_id}/quickbin" : "${params.outdir}/contig_binning"
    }, mode: 'copy'

    input:
    tuple val(sample_id), path(contigs, stageAs: 'assembly/*'), path(bam, stageAs: 'alignments.bam')

    output:
    path 'bins'
    path 'bin_assignments.tsv'
    path 'quickbin_report.tsv'
    tuple val(sample_id), path('bins'), emit: by_sample

    script:
    // A report enables QuickClade by default. Keep binning local and leave
    // taxonomy to the separate, database-backed workflow step.
    def heap_mb = (task.memory.toMega() * 0.75) as long
    """
    staged=(assembly/*)
    case "\${staged[0]}" in
        *.[gG][zZ]) gzip -dc assembly/* > contigs.fa ;;
        *) ln -s assembly/* contigs.fa ;;
    esac
    samtools faidx contigs.fa
    test -s contigs.fa.fai
    samtools view -H alignments.bam > alignment_header.sam
    if ! awk -F '\t' '
        NR == FNR { lengths[\$1] = \$2; next }
        \$1 == "@SQ" {
            name = ""; len = ""
            for (i = 2; i <= NF; i++) {
                if (\$i ~ /^SN:/) name = substr(\$i, 4)
                if (\$i ~ /^LN:/) len = substr(\$i, 4)
            }
            if (!(name in lengths) || lengths[name] != len) mismatch = 1
            delete lengths[name]
        }
        END {
            for (name in lengths) mismatch = 1
            exit (mismatch ? 1 : 0)
        }
    ' contigs.fa.fai alignment_header.sam; then
        echo 'The BAM reference names and lengths must match the assembly FASTA.' >&2
        exit 2
    fi

    mkdir bins
    quickbin.sh -Xmx${heap_mb}m in=contigs.fa alignments.bam out=bins/bin_%.fa \
        threads=${task.cpus} clade=f sketch=f report=quickbin_report.tsv

    printf 'contig_id\tbin_id\n' > bin_assignments.tsv
    for bin in bins/bin_*.fa; do
        if [[ -s "\$bin" ]]; then
            bin_id=\${bin##*/}
            awk -v id="\${bin_id%.fa}" '/^>/ { print substr(\$1, 2) "\t" id }' "\$bin" >> bin_assignments.tsv
        fi
    done
    """

    stub:
    """
    mkdir bins
    printf '>contig_1\nACGT\n' > bins/bin_0.fa
    printf 'contig_id\tbin_id\ncontig_1\tbin_0\n' > bin_assignments.tsv
    printf '#Num\tFile\n0\tbin_0.fa\n' > quickbin_report.tsv
    """
}

process METAUQ_EUKCC {
    tag { genome_id }
    label 'process_high'
    container 'quay.io/biocontainers/eukcc:2.3.1--pyhdfd78af_0'
    publishDir "${params.outdir}/euk_quality", mode: 'copy'

    input:
    tuple val(genome_id), path(genome, stageAs: 'genome/*')
    path database, stageAs: 'database'

    output:
    tuple val(genome_id), path("${genome_id}_eukcc.tsv")

    script:
    """
    staged=(genome/*)
    case "\${staged[0]}" in
        *.[gG][zZ]) gzip -dc genome/* > input.fa ;;
        *) ln -s genome/* input.fa ;;
    esac
    eukcc single --DNA --out eukcc_output --threads ${task.cpus} --db database input.fa
    awk -F '\t' 'NR == 1 {
        for (i = 1; i <= NF; i++) { if (\$i == "completeness") comp=i; if (\$i == "contamination") cont=i }
        width = NF
    }
    NR == 2 { valid = (comp && cont && NF == width) }
    END { exit !(NR == 2 && valid) }' eukcc_output/eukcc.tsv || {
        echo 'Expected one quality record with EukCC completeness and contamination fields.' >&2
        exit 2
    }
    mv eukcc_output/eukcc.tsv '${genome_id}_eukcc.tsv'
    """

    stub:
    """
    printf 'fasta\tcompleteness\tcontamination\tncbi_lng\tncbi_lng_names\ninput.fa\tNA\tNA\tNA\tNA\n' > '${genome_id}_eukcc.tsv'
    """
}
