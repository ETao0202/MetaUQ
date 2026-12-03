#!/usr/bin/env nextflow
nextflow.enable.dsl = 2

include { ATTACH_METAUQ_PLUGIN } from './workflows/nfcore_mag_attach'
include { V1_REFERENCE_STACK   } from './workflows/v1_reference_stack'

workflow {
    if (!params.input) {
        error "Please provide --input (cohort directory for plugin_only mode or samplesheet.csv for v1_stack mode)."
    }

    def no_feat = file("${projectDir}/modules/metauq/NO_FEATURES")

    if (params.mode == 'plugin_only') {
        def root = file(params.input)

        ch_sylph_only = Channel
            .fromPath(["${root}/*_sylph.tsv", "${root}/**/*_sylph.tsv"])
            .unique()
            .map { f ->
                def sid = f.name.replace('_sylph.tsv', '')
                tuple([id: sid], f)
            }

        ch_sylph_candidates = ch_sylph_only.map { meta, sylph ->
            def cand = file("${sylph.parent}/${meta.id}_candidates.txt")
            tuple(meta, sylph, cand)
        }.filter { meta, sylph, cand -> cand.exists() }

        ch_replicon = Channel
            .fromPath(["${root}/*_contigs.tsv", "${root}/**/*_contigs.tsv"])
            .unique()
            .map { f ->
                def sid = f.name.replace('_contigs.tsv', '')
                def feat = file("${f.parent}/${sid}_features.tsv")
                tuple([id: sid], f, feat.exists() ? feat : no_feat)
            }

        ch_pathways = Channel
            .fromPath(["${root}/*_pathways.tsv", "${root}/**/*_pathways.tsv"])
            .unique()
            .map { f ->
                def sid = f.name.replace('_pathways.tsv', '')
                tuple([id: sid], f)
            }

        ATTACH_METAUQ_PLUGIN(ch_sylph_candidates, ch_sylph_only, ch_replicon, ch_pathways)

    } else if (params.mode == 'v1_stack') {
        if (!params.sylph_db || !params.reference_candidates || !params.ref_genome_dir || !params.genomad_db) {
            error "v1_stack mode requires --sylph_db, --reference_candidates, --ref_genome_dir, and --genomad_db."
        }
        ch_reads = Channel
            .fromPath(params.input)
            .splitCsv(header: true)
            .map { row -> tuple([id: row.sample_id], file(row.fastq_1), file(row.fastq_2)) }

        def host_idx = params.host_index ? file(params.host_index) : no_feat

        V1_REFERENCE_STACK(
            ch_reads,
            host_idx,
            file(params.sylph_db),
            file(params.reference_candidates),
            file(params.ref_genome_dir),
            file(params.genomad_db),
            no_feat
        )
    } else {
        error "Unknown --mode '${params.mode}'. Supported: 'plugin_only', 'v1_stack'."
    }
}
