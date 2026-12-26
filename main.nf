#!/usr/bin/env nextflow
nextflow.enable.dsl = 2

/*
========================================================================================
    MetaVerity v1.1.1 — Input-Driven, Epistemically Calibrated Shotgun Metagenomics Pipeline
========================================================================================
    Modes  : --mode v1_stack (end-to-end WMS) | --mode plugin_only (zero-invasion attach)
    Tiers  : --tier core | clinical | gem_strain | frontier | full
----------------------------------------------------------------------------------------
*/

include { ATTACH_METAUQ_PLUGIN } from './nextflow/workflows/nfcore_mag_attach'
include { V1_REFERENCE_STACK   } from './nextflow/workflows/v1_reference_stack'
include { AUTO_ANALYSIS; AUTO_PLAN } from './nextflow/workflows/auto_analysis'
include { V1_SRA_FETCH         } from './nextflow/modules/qc_sra'
include { METAUQ_INGEST_NFCORE_MAG } from './nextflow/modules/metauq/metauq_modules'
include { LONGREAD_ASSEMBLY; CONTIG_BINNING; EUK_QUALITY; printLongreadPresets } from './nextflow/workflows/optional_analysis'

def printHelp() {
    println '''
MetaVerity command guide

Choose one mode with --mode
  auto                 Automatic analysis from paired or long reads, accessions, contigs or MAGs
  plugin_only          Existing MetaUQ tables or an nf-core/mag result directory
  v1_stack             Paired FASTQs or public paired sequencing accessions
  longread_assembly    Long-read FASTQ sample sheet and optional binning
  contig_binning       Assembly FASTA plus --bam from the same assembly
  euk_quality          Eukaryotic MAG directory plus --eukcc_db

Automatic analysis options for --mode auto
  --input                     FASTQ directory or glob, FASTA, MAG directory or CSV
  --sra                       One or more public paired-read accessions, comma-separated
  --bam                       Alignment for one contig FASTA supplied with --input
  --auto_analyses             annotation,gem by default. Also accepts community,virome,compare,
                              taxonomy,chimera,euk_binning, or the presets all and none.
  --auto_lr_binner            quickbin, semibin2 or lorbin for HiFi/ONT
  --lr_assembler              Override the HiFi or ONT assembler in automatic mode
  --lr_polisher               none (default) or racon in auto or longread_assembly mode
  --save_lr_alignments        Save BAM and BAI from long-read mapping
  --enable_bin_refine         Refine short-read bins with COMEBin and Binette
  --derep_ani                 Custom skani ANI cutoff in percent, e.g. 99.9 (default 95)
  --derep_af                  Custom aligned fraction cutoff in percent (default 50)
  --auto_mag_plugins          Comma-separated selection of cazy,eggnog,kofam on bacterial MAGs
  --lorbin_container          Site-built LorBin 0.1.0 image or SIF path
  --micom_medium              Community medium TSV with reaction and flux.
                              Defaults to micom_medium.tsv in the database directory.
  --read_type                 Override long-read detection with hifi or ont
  --plan_only                 Print input routing without launching analysis tasks
  --auto_db_root              Database directory. Defaults to METAVERITY_DB_ROOT (legacy METAUQ_DB_ROOT).

Long-read options for --mode longread_assembly
  --input                     CSV with sample_id,long_reads
  --lr_preset                 Pick a combination from --list_longread_presets
  --read_type                 hifi or ont. A preset supplies the read type.
  --lr_assembler              myloasm, flye, metamdbg or hifiasm_meta (HiFi)
  --lr_binner                 none, quickbin or semibin2. Binning maps reads first.
  --save_lr_alignments        Publish the sorted BAM and BAI when binning
  --lr_hifiasm_bloom_bits     0 to 37 for hifiasm_meta. 0 is suitable for small tests.

Examples
  nextflow run . -profile apptainer --mode auto --input reads/
  nextflow run . -profile auto_full,apptainer --input reads/
  nextflow run . -profile auto_full,apptainer --input hifi.fastq.gz
  nextflow run . -profile auto_full --input reads/ --plan_only
  nextflow run . -profile test,docker
  nextflow run . --list_longread_presets

auto_full runs all applicable automatic stages and the cazy, eggnog and kofam plugins.
Set METAVERITY_DB_ROOT or --auto_db_root once before using the full profile.
Choose docker, apptainer or singularity for your runtime. Add slurm on a Slurm cluster.
'''
}

def checkSmokeRuntime() {
    def engine = workflow.containerEngine
    if (!(engine in ['apptainer', 'singularity']) || !workflow.profile.tokenize(',').contains('test')) {
        return
    }

    def lookup = new ProcessBuilder('sh', '-c', 'command -v "$1" >/dev/null 2>&1', 'metauq', engine)
    if (lookup.start().waitFor() != 0) {
        error "[RUNTIME ERROR] '${engine}' is missing from PATH. On macOS, use Docker Desktop with '-profile test,docker'. On Linux/HPC, install or load ${engine} and verify '${engine} --version' before retrying."
    }
}

def resolveGenomeDatabase(root) {
    if (root.resolve('version.txt').isFile()) {
        return root
    }
    def nested = root.resolve('genomad_db')
    if (nested.resolve('version.txt').isFile()) {
        return nested
    }
    error "[INPUT ERROR] --genomad_db must contain version.txt (checked '${root}' and '${nested}')."
}

def resolveCheckM2Database(root) {
    if (root.isFile() && root.name.endsWith('.dmnd')) {
        return root
    }
    def direct = root.resolve('uniref100.KO.1.dmnd')
    if (direct.isFile()) {
        return direct
    }
    def nested = root.resolve('CheckM2_database').resolve('uniref100.KO.1.dmnd')
    if (nested.isFile()) {
        return nested
    }
    error "[INPUT ERROR] --checkm2_db must point to the CheckM2 database file or its directory (checked '${root}')."
}

def printBanner() {
    log.info """
    =========================================================================
     MetaVerity v${workflow.manifest.version}  |  Epistemically Calibrated WMS Pipeline
    =========================================================================
     mode          : ${params.mode}
     tier          : ${params.tier}
     read_type     : ${params.lr_preset ? "from ${params.lr_preset}" : (params.mode == 'auto' && params.read_type == 'short' ? 'auto-detect' : params.read_type)}
     assembly_mode : ${params.assembly_mode}
     db_version    : ${params.db_version}
     input / sra   : ${params.core_plan_input ?: (params.input ?: (params.sra ?: params.sra_list))}
     manifest      : ${params.manifest ?: 'none'}
     outdir        : ${params.outdir}
     fp_budget     : ${params.fp_budget} (pathway_tau=${params.pathway_tau})
    =========================================================================
    """.stripIndent()
}

workflow {
    if (params.help || params.list_longread_presets) {
        if (params.help) {
            printHelp()
        }
        printLongreadPresets()
        exit(0)
    }
    if (params.plan_only.toString() == 'true' && params.mode != 'auto') {
        error '[CONFIG ERROR] --plan_only requires --mode auto or -profile auto_full.'
    }
    if ((params.core_plan_input && (params.mode != 'auto' || params.plan_only)) ||
        (params.core_plan_output && !params.plan_only)) {
        error '[CONFIG ERROR] Use scripts/metaverity plan --preset core or scripts/metaverity run --plan.'
    }
    checkSmokeRuntime()
    printBanner()

    if (!(params.assembly_mode in ['single', 'grouped', 'coassembly'])) {
        error "[CONFIG ERROR] Invalid --assembly_mode '${params.assembly_mode}'. Use single, grouped, or coassembly."
    }
    if (!(params.sr_assembler in ['megahit', 'metaspades'])) {
        error "[CONFIG ERROR] Invalid --sr_assembler '${params.sr_assembler}'. Use megahit or metaspades."
    }
    if (!(params.bin_refiner in ['binette', 'dastool'])) {
        error "[CONFIG ERROR] Invalid --bin_refiner '${params.bin_refiner}'. Use binette or dastool."
    }
    if (!(params.read_type in ['short', 'single', 'hifi', 'ont', 'hybrid'])) {
        error "[CONFIG ERROR] Invalid --read_type '${params.read_type}'. Use short, single, hifi, ont, or hybrid."
    }
    [derep_ani: params.derep_ani, derep_af: params.derep_af].each { name, value ->
        def percent = value.toString()
        if (!percent.isBigDecimal() || percent.toBigDecimal() <= 0 || percent.toBigDecimal() > 100) {
            error "[CONFIG ERROR] --${name} must be a percentage greater than 0 and at most 100."
        }
    }
    if (params.mode != 'longread_assembly' && (params.lr_preset || params.lr_binner)) {
        error '[CONFIG ERROR] --lr_preset and --lr_binner require --mode longread_assembly. Use --auto_lr_binner in auto mode.'
    }
    if (!(params.mode in ['auto', 'longread_assembly']) &&
        (params.lr_assembler || params.lr_hifiasm_bloom_bits != null || params.save_lr_alignments || params.lr_polisher != 'none')) {
        error '[CONFIG ERROR] Long-read assembly options require auto or longread_assembly mode.'
    }
    if (!(params.lr_polisher in ['none', 'racon', 'pypolca'])) {
        error '[CONFIG ERROR] --lr_polisher accepts none, racon, or pypolca.'
    }
    def comparison_flag = params.compare_references.toString().toLowerCase()
    if (!(comparison_flag in ['true', 'false'])) {
        error "[CONFIG ERROR] --compare_references must be true or false."
    }
    def compare_references = comparison_flag == 'true'
    def review_limit_value = params.reference_review_limit.toString()
    def review_threshold_value = params.reference_review_threshold.toString()
    if (!review_limit_value.isInteger() || review_limit_value.toInteger() < 0) {
        error "[CONFIG ERROR] --reference_review_limit must be a nonnegative integer."
    }
    if (!review_threshold_value.isBigDecimal() || !(review_threshold_value.toBigDecimal() in 0..1) &&
        (review_threshold_value.toBigDecimal() < 0 || review_threshold_value.toBigDecimal() > 1)) {
        error "[CONFIG ERROR] --reference_review_threshold must be between 0 and 1."
    }
    def review_limit = review_limit_value.toInteger()
    if (compare_references && review_limit > 0) {
        error "[CONFIG ERROR] Choose either --compare_references or --reference_review_limit."
    }
    if (params.reference_truth && params.mode != 'auto' && !compare_references && review_limit == 0) {
        error "[CONFIG ERROR] --reference_truth requires a reference comparison mode."
    }
    if ((review_limit > 0 && params.mode != 'v1_stack') ||
        (compare_references && !(params.mode in ['v1_stack', 'auto']))) {
        error '[CONFIG ERROR] --compare_references requires v1_stack or auto. --reference_review_limit requires v1_stack.'
    }

    def no_feat       = file("${projectDir}/nextflow/modules/metauq/NO_FEATURES")
    def manifest_file = params.manifest ? file(params.manifest) : no_feat
    if (params.manifest && !manifest_file.exists()) {
        error "[INPUT ERROR] --manifest file not found: '${params.manifest}'"
    }

    if (params.mode == 'auto') {
        if (params.plan_only.toString() == 'true') {
            AUTO_PLAN()
        } else {
            AUTO_ANALYSIS()
        }
    } else if (params.mode == 'plugin_only') {
        if (!params.input) {
            error "[CONFIG ERROR] plugin_only mode requires --input <cohort_dir> (MetaUQ TSVs or native nf-core/mag output directory)."
        }
        def root = file(params.input)
        if (!root.exists()) {
            error "[INPUT ERROR] --input directory does not exist: '${params.input}'"
        }

        // Detect native nf-core/mag or TOFU-MAaPO output layout
        def is_nfcore = new File(root.toString(), 'Assembly').isDirectory() ||
            new File(root.toString(), 'GenomeBinning').isDirectory() ||
            new File(root.toString(), 'Megahit').isDirectory() ||
            new File(root.toString(), 'megahit').isDirectory() ||
            new File(root.toString(), 'magscot').isDirectory()

        def existing_sylph    = files("${root}/*_sylph.tsv")    + files("${root}/**/*_sylph.tsv")
        def existing_contigs  = files("${root}/*_contigs.tsv")  + files("${root}/**/*_contigs.tsv")
        def existing_pathways = files("${root}/*_pathways.tsv") + files("${root}/**/*_pathways.tsv")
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
        if ([params.input, params.sra, params.sra_list].count { it } != 1) {
            error "[CONFIG ERROR] v1_stack requires exactly one input source: --input, --sra, or --sra_list."
        }
        if (params.read_type != 'short' && !params.input) {
            error "[CONFIG ERROR] Long-read modes require --input with paired FASTQs and a long_reads column."
        }
        if (!workflow.stubRun && (!params.sylph_db || !params.reference_candidates || !params.ref_genome_dir || !params.genomad_db)) {
            error "[CONFIG ERROR] v1_stack mode requires --sylph_db, --reference_candidates, --ref_genome_dir, and --genomad_db (or run with -stub-run)."
        }
        def sylph_path = params.sylph_db ? file(params.sylph_db, checkIfExists: !workflow.stubRun) : no_feat
        def candidates_path = params.reference_candidates ? file(params.reference_candidates, checkIfExists: !workflow.stubRun) : no_feat
        def references_path = params.ref_genome_dir ? file(params.ref_genome_dir, checkIfExists: !workflow.stubRun) : no_feat
        def genome_db = params.genomad_db ? file(params.genomad_db) : no_feat
        def checkm_db = params.checkm2_db ? file(params.checkm2_db) : no_feat
        def genome_db_version = 'stub'
        if (!workflow.stubRun) {
            if (!sylph_path.isFile() || !candidates_path.isFile() || !references_path.isDirectory()) {
                error "[INPUT ERROR] Supply a Sylph database file, reference accessions file and reference FASTA directory."
            }
            genome_db = resolveGenomeDatabase(genome_db)
            genome_db_version = genome_db.resolve('version.txt').text.trim()
            if (params.checkm2_db) {
                checkm_db = resolveCheckM2Database(checkm_db)
            }
        }

        // Fix Bug 1: declare ch_reads and ch_long_reads in outer workflow scope
        ch_reads      = Channel.empty()
        ch_long_reads = Channel.empty()
        def ss_file       = no_feat

        if (params.sra || params.sra_list) {
            def sra_ids = (params.sra ? params.sra.toString().split(',').toList() :
                file(params.sra_list, checkIfExists: true).readLines())
                .collect { it.trim() }.findAll { it && !it.startsWith('#') }
            if (!sra_ids || sra_ids.any { !(it ==~ /(?:SRR|ERR|DRR)\d+/) } || sra_ids.toSet().size() != sra_ids.size()) {
                error "[INPUT ERROR] Supply unique SRR, ERR or DRR accessions for paired sequencing runs."
            }
            V1_SRA_FETCH(Channel.fromList(sra_ids))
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
            ['sample_id', 'fastq_1', 'fastq_2'].each { reqCol ->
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

            ch_sheet = Channel.fromPath(params.input, checkIfExists: true).splitCsv(header: true).toList().flatMap { rows ->
                def sample_ids = rows.collect { row -> row.sample_id?.trim() }
                if (!sample_ids || sample_ids.any { !it } || sample_ids.toSet().size() != sample_ids.size()) {
                    error "[INPUT ERROR] Samplesheet must contain a unique, nonempty sample_id on every row."
                }
                if (params.assembly_mode == 'grouped' && params.read_type == 'short') {
                    def missing_group = rows.findAll { row -> !row.group_id?.trim() }.collect { row -> row.sample_id.trim() }
                    if (missing_group) {
                        error "[INPUT ERROR] Missing group_id for sample(s): ${missing_group.join(', ')}."
                    }
                }
                if (params.read_type != 'short') {
                    def missing_long = rows.findAll { row -> !row.long_reads?.trim() ||
                        (!workflow.stubRun && !file(row.long_reads.trim()).isFile()) }
                        .collect { row -> row.sample_id.trim() }
                    if (missing_long) {
                        error "[INPUT ERROR] Missing long_reads for sample(s): ${missing_long.join(', ')}."
                    }
                }
                rows
            }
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
            sylph_path,
            candidates_path,
            references_path,
            genome_db,
            genome_db_version,
            checkm_db,
            params.gunc_db              ? file(params.gunc_db)              : no_feat,
            params.gtdbtk_db            ? file(params.gtdbtk_db)            : no_feat,
            params.checkv_db            ? file(params.checkv_db)            : no_feat,
            params.iphop_db             ? file(params.iphop_db)             : no_feat,
            params.bakta_db             ? file(params.bakta_db)             : no_feat,
            no_feat,
            manifest_file,
            ss_file,
            compare_references,
            review_limit,
            review_threshold_value
        )
    } else if (params.mode == 'longread_assembly') {
        LONGREAD_ASSEMBLY()
    } else if (params.mode == 'contig_binning') {
        CONTIG_BINNING()
    } else if (params.mode == 'euk_quality') {
        EUK_QUALITY()
    } else {
        error "[CONFIG ERROR] Unknown --mode '${params.mode}'. Supported: auto, plugin_only, v1_stack, longread_assembly, contig_binning, euk_quality."
    }
}
