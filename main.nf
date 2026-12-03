#!/usr/bin/env nextflow
nextflow.enable.dsl = 2

/*
========================================================================================
    MetaUQ v1.1.0 — Evidence-Calibrated, 6-Tier Modular Shotgun Metagenomics Pipeline
========================================================================================
    Modes  : --mode v1_stack (end-to-end WMS) | --mode plugin_only (zero-invasion attach)
    Tiers  : --tier core | clinical | gem_strain | frontier | full
----------------------------------------------------------------------------------------
*/

include { ATTACH_METAUQ_PLUGIN } from './nextflow/workflows/nfcore_mag_attach'
include { V1_REFERENCE_STACK   } from './nextflow/workflows/v1_reference_stack'
include { V1_SRA_FETCH         } from './nextflow/modules/qc_sra'
include { METAUQ_INGEST_NFCORE_MAG } from './nextflow/modules/metauq/metauq_modules'
include { validateParameters } from 'plugin/nf-schema'

def printBanner() {
    log.info """
    =========================================================================
     MetaUQ v${workflow.manifest.version}  |  Evidence-Calibrated 6-Tier WMS Pipeline
    =========================================================================
     mode          : ${params.mode}
     tier          : ${params.tier}
     read_type     : ${params.read_type}
     assembly_mode : ${params.assembly_mode}
     db_version    : ${params.db_version}
     input / sra   : ${params.input ?: (params.sra ?: params.sra_list)}
     manifest      : ${params.manifest ?: 'none'}
     outdir        : ${params.outdir}
     fp_budget     : ${params.fp_budget} (pathway_tau=${params.pathway_tau})
    =========================================================================
    """.stripIndent()
}

workflow {
    validateParameters()
    printBanner()

    if (params.reference_truth && !params.compare_references) {
        error "[CONFIG ERROR] --reference_truth requires --compare_references."
    }
    if (params.compare_references && params.mode != 'v1_stack') {
        error "[CONFIG ERROR] --compare_references requires --mode v1_stack."
    }

    def no_feat       = file("${projectDir}/nextflow/modules/metauq/NO_FEATURES")
    def manifest_file = params.manifest ? file(params.manifest) : no_feat
    if (params.manifest && !manifest_file.exists()) {
        error "[INPUT ERROR] --manifest file not found: '${params.manifest}'"
    }

    if (params.mode == 'plugin_only') {
        if (!params.input) {
            error "[CONFIG ERROR] plugin_only mode requires --input <cohort_dir> (MetaUQ TSVs or native nf-core/mag output directory)."
        }
        def root = file(params.input)
        if (!root.exists()) {
            error "[INPUT ERROR] --input directory does not exist: '${params.input}'"
        }

        // Detect native nf-core/mag output layout (Assembly/ or GenomeBinning/)
        def is_nfcore = new File(root.toString(), 'Assembly').isDirectory() || new File(root.toString(), 'GenomeBinning').isDirectory()

        def existing_sylph    = file("${root}/*_sylph.tsv")    + file("${root}/**/*_sylph.tsv")
        def existing_contigs  = file("${root}/*_contigs.tsv")  + file("${root}/**/*_contigs.tsv")
        def existing_pathways = file("${root}/*_pathways.tsv") + file("${root}/**/*_pathways.tsv")
        def has_direct_tsvs   = !(existing_sylph.isEmpty() && existing_contigs.isEmpty() && existing_pathways.isEmpty())

        // Fix Bug 4: never exit 0 silently on empty plugin_only input
        if (!is_nfcore && !has_direct_tsvs) {
            error "[INPUT ERROR] plugin_only mode found 0 MetaUQ input files (*_sylph.tsv, *_contigs.tsv, *_pathways.tsv) and no native nf-core/mag directories (Assembly/, GenomeBinning/) under '${params.input}'."
        }

        ch_sylph_only       = Channel.empty()
        ch_sylph_candidates = Channel.empty()
        ch_replicon         = Channel.empty()
        ch_pathways         = Channel.empty()

        if (is_nfcore && !has_direct_tsvs) {
            METAUQ_INGEST_NFCORE_MAG(Channel.value(root))
            ch_replicon = METAUQ_INGEST_NFCORE_MAG.out.contigs
                .flatten()
                .map { f -> tuple([id: f.name.replace('_contigs.tsv', '')], f, no_feat) }
            ch_sylph_only = METAUQ_INGEST_NFCORE_MAG.out.sylph
                .flatten()
                .map { f -> tuple([id: f.name.replace('_sylph.tsv', '')], f) }
            ch_pathways = METAUQ_INGEST_NFCORE_MAG.out.pathways
                .flatten()
                .map { f -> tuple([id: f.name.replace('_pathways.tsv', '')], f) }
        } else {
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
        }

        ATTACH_METAUQ_PLUGIN(ch_sylph_candidates, ch_sylph_only, ch_replicon, ch_pathways, manifest_file, no_feat)

    } else if (params.mode == 'v1_stack') {
        if (!params.input && !params.sra && !params.sra_list) {
            error "[CONFIG ERROR] v1_stack mode requires --input samplesheet.csv, --sra <SRR/ERR_ID>, or --sra_list <file.txt>."
        }
        if (!workflow.stubRun && (!params.sylph_db || !params.reference_candidates || !params.ref_genome_dir || !params.genomad_db)) {
            error "[CONFIG ERROR] v1_stack mode requires --sylph_db, --reference_candidates, --ref_genome_dir, and --genomad_db (or run with -stub-run)."
        }

        // Fix Bug 1: declare ch_reads and ch_long_reads in outer workflow scope
        ch_reads      = Channel.empty()
        ch_long_reads = Channel.empty()
        def ss_file       = no_feat

        if (params.sra || params.sra_list) {
            ch_sra_ids = params.sra
                ? Channel.from(params.sra.toString().split(',').collect { it.trim() }.findAll { it })
                : Channel.fromPath(params.sra_list, checkIfExists: true).splitText().map { it.trim() }.filter { it && !it.startsWith('#') }
            V1_SRA_FETCH(ch_sra_ids)
            ch_reads = V1_SRA_FETCH.out.reads
        } else {
            ss_file = file(params.input)
            if (!ss_file.exists()) {
                error "[INPUT ERROR] --input samplesheet not found: '${params.input}'"
            }
            def lines = ss_file.readLines().findAll { it.trim() }
            if (lines.size() < 2) {
                error "[INPUT ERROR] Samplesheet '${params.input}' has no sample rows."
            }
            def header = lines[0].split(',').collect { it.trim() }
            for (reqCol in ['sample_id', 'fastq_1', 'fastq_2']) {
                if (!(reqCol in header)) {
                    error "[INPUT ERROR] Samplesheet '${params.input}' missing required column '${reqCol}'. Found: ${header}"
                }
            }
            if (!workflow.stubRun) {
                def iSid = header.indexOf('sample_id')
                def iR1  = header.indexOf('fastq_1')
                def iR2  = header.indexOf('fastq_2')
                lines[1..-1].eachWithIndex { ln, idx ->
                    def cols = ln.split(',').collect { it.trim() }
                    def sid  = cols[iSid]
                    def f1   = file(cols[iR1])
                    def f2   = file(cols[iR2])
                    if (!f1.exists()) {
                        error "[INPUT ERROR] Sample '${sid}' (row ${idx + 2}) missing fastq_1: '${cols[iR1]}'"
                    }
                    if (!f2.exists()) {
                        error "[INPUT ERROR] Sample '${sid}' (row ${idx + 2}) missing fastq_2: '${cols[iR2]}'"
                    }
                }
            }

            ch_sheet = Channel.fromPath(params.input, checkIfExists: true).splitCsv(header: true)
            ch_reads = ch_sheet.map { row ->
                def meta = [id: row.sample_id.trim(), group: row.containsKey('group_id') && row.group_id ? row.group_id.trim() : 'group_all']
                tuple(meta, file(row.fastq_1.trim()), file(row.fastq_2.trim()))
            }
            ch_long_reads = ch_sheet
                .filter { row -> row.containsKey('long_reads') && row.long_reads }
                .map { row ->
                    def meta = [id: row.sample_id.trim(), group: row.containsKey('group_id') && row.group_id ? row.group_id.trim() : 'group_all']
                    tuple(meta, file(row.long_reads.trim()))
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
            no_feat,
            manifest_file,
            ss_file
        )
    } else {
        error "[CONFIG ERROR] Unknown --mode '${params.mode}'. Supported: 'plugin_only', 'v1_stack'."
    }
}
