#!/usr/bin/env nextflow
nextflow.enable.dsl = 2

/*
========================================================================================
    MetaUQ v1.0.0 — Evidence-Calibrated, 6-Tier Modular Shotgun Metagenomics Pipeline
========================================================================================
    Modes  : --mode v1_stack (end-to-end WMS) | --mode plugin_only (zero-invasion attach)
    Tiers  : --tier core | clinical | gem_strain | frontier | full
----------------------------------------------------------------------------------------
*/

include { ATTACH_METAUQ_PLUGIN } from './nextflow/workflows/nfcore_mag_attach'
include { V1_REFERENCE_STACK   } from './nextflow/workflows/v1_reference_stack'
include { V1_SRA_FETCH         } from './nextflow/modules/qc_sra'

def printBanner() {
    log.info """
    =========================================================================
     MetaUQ v${workflow.manifest.version}  |  Evidence-Calibrated 6-Tier WMS Pipeline
    =========================================================================
     mode          : ${params.mode}
     tier          : ${params.tier}
     read_type     : ${params.read_type}
     assembly_mode : ${params.assembly_mode}
     input / sra   : ${params.input ?: (params.sra ?: params.sra_list)}
     outdir        : ${params.outdir}
     fp_budget     : ${params.fp_budget} (pathway_tau=${params.pathway_tau})
    =========================================================================
    """.stripIndent()
}

workflow {
    printBanner()

    def no_feat = file("${projectDir}/nextflow/modules/metauq/NO_FEATURES")

    if (params.mode == 'plugin_only') {
        if (!params.input) {
            error "plugin_only mode requires --input <cohort_dir> containing *_sylph.tsv / *_contigs.tsv / *_pathways.tsv."
        }
        def root = file(params.input)

        ch_sylph_only = Channel
            .fromPath(["${root}/*_sylph.tsv", "${root}/**/*_sylph.tsv"])
            .unique()
            .map { f -> tuple([id: f.name.replace('_sylph.tsv', '')], f) }

        ch_sylph_candidates = ch_sylph_only.map { meta, sylph ->
            def cand = file("${sylph.parent}/${meta.id}_candidates.txt")
            tuple(meta, sylph, cand)
        }.filter { meta, sylph, cand -> cand.exists() }

        ch_replicon = Channel
            .fromPath(["${root}/*_contigs.tsv", "${root}/**/*_contigs.tsv"])
            .unique()
            .map { f ->
                def sid  = f.name.replace('_contigs.tsv', '')
                def feat = file("${f.parent}/${sid}_features.tsv")
                tuple([id: sid], f, feat.exists() ? feat : no_feat)
            }

        ch_pathways = Channel
            .fromPath(["${root}/*_pathways.tsv", "${root}/**/*_pathways.tsv"])
            .unique()
            .map { f -> tuple([id: f.name.replace('_pathways.tsv', '')], f) }

        ATTACH_METAUQ_PLUGIN(ch_sylph_candidates, ch_sylph_only, ch_replicon, ch_pathways)

    } else if (params.mode == 'v1_stack') {
        if (!params.input && !params.sra && !params.sra_list) {
            error "v1_stack mode requires --input samplesheet.csv, --sra <SRR/ERR_ID>, or --sra_list <file.txt>."
        }
        if (!workflow.stubRun && (!params.sylph_db || !params.reference_candidates || !params.ref_genome_dir || !params.genomad_db)) {
            error "v1_stack mode requires --sylph_db, --reference_candidates, --ref_genome_dir, and --genomad_db (or run with -stub-run)."
        }

        if (params.sra || params.sra_list) {
            ch_sra_ids = params.sra
                ? Channel.from(params.sra.toString().split(',').collect { it.trim() }.findAll { it })
                : Channel.fromPath(params.sra_list).splitText().map { it.trim() }.filter { it && !it.startsWith('#') }
            V1_SRA_FETCH(ch_sra_ids)
            ch_reads      = V1_SRA_FETCH.out.reads
            ch_long_reads = Channel.empty()
        } else {
            ch_sheet = Channel.fromPath(params.input).splitCsv(header: true)
            ch_reads = ch_sheet.map { row ->
                def meta = [id: row.sample_id, group: row.containsKey('group_id') && row.group_id ? row.group_id : 'group_all']
                tuple(meta, file(row.fastq_1), file(row.fastq_2))
            }
            ch_long_reads = ch_sheet
                .filter { row -> row.containsKey('long_reads') && row.long_reads }
                .map { row ->
                    def meta = [id: row.sample_id, group: row.containsKey('group_id') && row.group_id ? row.group_id : 'group_all']
                    tuple(meta, file(row.long_reads))
                }
        }

        V1_REFERENCE_STACK(
            ch_reads,
            ch_long_reads,
            params.host_index           ? file(params.host_index)           : no_feat,
            params.sylph_db             ? file(params.sylph_db)             : no_feat,
            params.reference_candidates ? file(params.reference_candidates) : no_feat,
            params.ref_genome_dir       ? file(params.ref_genome_dir)       : no_feat,
            params.genomad_db           ? file(params.genomad_db)           : no_feat,
            params.checkm2_db           ? file(params.checkm2_db)           : no_feat,
            params.gunc_db              ? file(params.gunc_db)              : no_feat,
            params.gtdbtk_db            ? file(params.gtdbtk_db)            : no_feat,
            params.checkv_db            ? file(params.checkv_db)            : no_feat,
            params.iphop_db             ? file(params.iphop_db)             : no_feat,
            params.bakta_db             ? file(params.bakta_db)             : no_feat,
            no_feat
        )
    } else {
        error "Unknown --mode '${params.mode}'. Supported: 'plugin_only', 'v1_stack'."
    }
}
