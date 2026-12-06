include {
    V1_FASTP_TRIM
    V1_MEGAHIT_ASSEMBLE
    V1_CONTIG_MAP_STROBEALIGN
    V1_SAMTOOLS_SORT_INDEX
    V1_SEMIBIN2_BIN
} from './v1_reference_stack'

include { V1_SRA_FETCH } from '../modules/qc_sra'
include { METAUQ_METAMDBG; METAUQ_FLYE; METAUQ_LONGREAD_MAP as AUTO_HIFI_MAP; METAUQ_LONGREAD_MAP as AUTO_ONT_MAP } from '../modules/longread'
include { METAUQ_QUICKBIN; METAUQ_EUKCC } from '../modules/optional_analysis'

include {
    AUTO_LONG_QC
    AUTO_CLASSIFY_MAG
    AUTO_CHECKM2_MAG
    AUTO_BAKTA_MAG
    AUTO_CARVEME_MAG
    AUTO_METAEUK_MAG
    AUTO_EUK_FUNCTION
} from '../modules/auto_analysis'

def autoInputFile(base, value, label, suffix) {
    def path = base.resolve(value).normalize()
    if (!(path.name ==~ suffix) || !path.isFile() || path.size() == 0) {
        error "[INPUT ERROR] ${label} needs a nonempty file of the expected type: '${path}'."
    }
    return path
}

def autoSamples(rows, base, defaultDomain, defaultPlatform) {
    if (!rows) {
        error '[INPUT ERROR] Supply a sample sheet with one or more inputs.'
    }
    def seen = [] as Set
    def accessions = [] as Set
    return rows.collect { row ->
        def id = row.sample_id?.toString()?.trim()
        if (!id || !(id ==~ /[A-Za-z0-9][A-Za-z0-9._-]{0,79}/) || !seen.add(id.toLowerCase(Locale.ROOT))) {
            error "[INPUT ERROR] Invalid or duplicate sample ID '${id}'."
        }
        def selected = ['fastq_1', 'fastq_2', 'long_reads', 'accession', 'genome', 'contigs', 'bam'].findAll { row[it]?.toString()?.trim() }
        def selectedSet = selected as Set
        def domain = (row.domain?.toString()?.trim() ?: defaultDomain).toLowerCase(Locale.ROOT)
        if (domain in ['fungi', 'fungus', 'eukarya']) {
            domain = 'eukaryote'
        }
        if (!(domain in ['auto', 'bacteria', 'archaea', 'eukaryote'])) {
            error "[INPUT ERROR] Invalid domain '${domain}' for '${id}'. Use auto, bacteria, archaea or eukaryote."
        }
        def meta = [id: id, sample: id, domain: domain]
        if (selectedSet == (['fastq_1', 'fastq_2'] as Set)) {
            def r1 = autoInputFile(base, row.fastq_1.trim(), "R1 for ${id}", /(?i).+\.(fq|fastq)(\.gz)?$/)
            def r2 = autoInputFile(base, row.fastq_2.trim(), "R2 for ${id}", /(?i).+\.(fq|fastq)(\.gz)?$/)
            if (r1.toRealPath() == r2.toRealPath()) {
                error "[INPUT ERROR] '${id}' uses the same file for R1 and R2."
            }
            return tuple(meta + [source: 'short'], r1, r2)
        }
        if (selected == ['accession']) {
            def accession = row.accession.trim().toUpperCase(Locale.ROOT)
            if (!(accession ==~ /(?:SRR|ERR|DRR)[0-9]+/) || !accessions.add(accession)) {
                error "[INPUT ERROR] Invalid or duplicate paired-read run accession '${accession}'."
            }
            return tuple(meta + [source: 'sra'], accession)
        }
        if (selected == ['long_reads']) {
            def platform = (row.read_type?.toString()?.trim() ?: defaultPlatform).toLowerCase(Locale.ROOT)
            if (!(platform in ['hifi', 'ont'])) {
                error "[INPUT ERROR] Long reads for '${id}' require read_type=hifi or ont."
            }
            return tuple(meta + [source: platform], autoInputFile(base, row.long_reads.trim(), "Long reads for ${id}", /(?i).+\.(fq|fastq)(\.gz)?$/))
        }
        if (selected == ['genome']) {
            return tuple(meta + [source: 'genome', id: (id + '__input')], autoInputFile(base, row.genome.trim(), "Genome for ${id}", /(?i).+\.(fa|fna|fasta)(\.gz)?$/))
        }
        if (selectedSet == (['contigs', 'bam'] as Set)) {
            return tuple(meta + [source: 'contigs_bam'],
                autoInputFile(base, row.contigs.trim(), "Contigs for ${id}", /(?i).+\.(fa|fna|fasta)(\.gz)?$/),
                autoInputFile(base, row.bam.trim(), "Alignment for ${id}", /(?i).+\.bam$/))
        }
        error "[INPUT ERROR] '${id}' requires one of: paired FASTQ, one accession, long_reads, genome, or contigs plus bam."
    }
}

def autoDatabase(root, configured, relative, marker, label) {
    def path = configured ? file(configured) : root?.resolve(relative)
    if (workflow.stubRun) {
        return path?.exists() ? path : file("${projectDir}/nextflow/modules/metauq/NO_FEATURES")
    }
    if (!path || (marker ? !path.resolve(marker).isFile() : !path.isFile())) {
        error "[CONFIG ERROR] ${label} is missing at '${path ?: relative}'. Set METAUQ_DB_ROOT or supply its database parameter."
    }
    return path
}

def autoCheckM2(root) {
    def path = params.checkm2_db ? file(params.checkm2_db) : root?.resolve('checkm2_db')
    if (path?.isDirectory()) {
        def direct = path.resolve('uniref100.KO.1.dmnd')
        path = direct.isFile() ? direct : path.resolve('CheckM2_database/uniref100.KO.1.dmnd')
    }
    return autoDatabase(root, path, 'checkm2_db/uniref100.KO.1.dmnd', null, 'CheckM2 DIAMOND v3')
}

def autoGenomeName(id) {
    id.replaceFirst(/(?i)\.(fa|fna|fasta)(\.gz)?$/, '').replaceAll(/[^A-Za-z0-9._-]/, '_')
}

def autoBinned(meta, directory) {
    def bins = directory.listFiles().findAll { candidate ->
        candidate.isFile() && candidate.size() > 0 && candidate.name ==~ /(?i).+\.(fa|fna|fasta)(\.gz)?$/
    }.sort { candidate -> candidate.name }
    if (!bins) {
        return [tuple(meta, 'binning', 'no_bins', '')]
    }
    return bins.withIndex().collect { genome, index ->
        def id = "${meta.sample}__bin${(index + 1).toString().padLeft(5, '0')}".toString()
        tuple(meta + [id: id], 'candidate', 'present', genome)
    }
}

def autoScores(report) {
    def lines = report.readLines().findAll { it.trim() }
    if (lines.size() != 2) {
        error "[OUTPUT ERROR] Expected exactly one genome in '${report}'."
    }
    def columns = lines[0].split('\t', -1).toList()
    def values = lines[1].split('\t', -1)
    def required = ['Completeness', 'Contamination']
    if (!required.every { columns.contains(it) && columns.indexOf(it) < values.size() }) {
        error "[OUTPUT ERROR] Missing quality fields in '${report}'."
    }
    def scores = required.collect { values[columns.indexOf(it)] }
    if (!scores.every { it.isBigDecimal() && it.toBigDecimal() >= 0 && it.toBigDecimal() <= 100 }) {
        error "[OUTPUT ERROR] Invalid quality fields in '${report}'."
    }
    return scores.collect { it.toBigDecimal() }
}

def autoStatus(meta, step, state, detail = '') {
    [meta.sample, meta.id, meta.source, meta.domain, step, state, detail, workflow.stubRun ? 'stub' : 'real'].join('\t')
}

workflow AUTO_ANALYSIS {
    main:
    if (!params.input || params.sra || params.sra_list) {
        error '[CONFIG ERROR] Auto analysis needs one --input. Use a CSV, genome FASTA/folder, or paired-run accession.'
    }
    if (!params.auto_domain_fraction.toString().isBigDecimal() ||
        params.auto_domain_fraction.toString().toBigDecimal() <= 0.5 ||
        params.auto_domain_fraction.toString().toBigDecimal() > 1) {
        error '[CONFIG ERROR] --auto_domain_fraction must be greater than 0.5 and at most 1.'
    }
    if (!params.auto_lr_min_length.toString().isInteger() || params.auto_lr_min_length.toString().toInteger() < 1 ||
        !params.auto_lr_min_quality.toString().isInteger() || params.auto_lr_min_quality.toString().toInteger() < 0) {
        error '[CONFIG ERROR] Auto long-read length and quality thresholds must be nonnegative integers (length at least 1).'
    }
    [params.mag_min_completeness, params.mag_max_contamination].each { value ->
        if (!value.toString().isBigDecimal() || value.toString().toBigDecimal() < 0 || value.toString().toBigDecimal() > 100) {
            error '[CONFIG ERROR] MAG completeness and contamination thresholds must be percentages between 0 and 100.'
        }
    }
    def inputSpec = params.input.toString()
    def inputPath = file(inputSpec)
    def defaultDomain = params.auto_domain.toString()
    def platform = params.read_type.toString()
    def rootPath = params.auto_db_root ?: System.getenv('METAUQ_DB_ROOT')
    def dbRoot = rootPath ? file(rootPath) : null

    def rows
    if (inputSpec ==~ /(?i)(SRR|ERR|DRR)[0-9]+/) {
        rows = Channel.value(autoSamples([[sample_id: inputSpec, accession: inputSpec]], inputPath.parent, defaultDomain, platform))
    } else if (inputPath.isDirectory()) {
        def genomes = inputPath.listFiles().findAll {
            it.isFile() && it.name ==~ /(?i).+\.(fa|fna|fasta)(\.gz)?$/
        }.sort { it.name }
        rows = Channel.value(autoSamples(genomes.collect {
            [sample_id: autoGenomeName(it.name), genome: it.name]
        }, inputPath, defaultDomain, platform))
    } else if (inputPath.isFile() && inputPath.name ==~ /(?i).+\.csv$/) {
        rows = Channel.of(inputPath).splitCsv(header: true, strip: true, quote: '"').toList()
            .map { records -> autoSamples(records, inputPath.parent, defaultDomain, platform) }
    } else {
        def field = inputPath.name ==~ /(?i).+\.(fq|fastq)(\.gz)?$/ ? 'long_reads' : 'genome'
        def stem = inputPath.name.replaceFirst(/(?i)\.(fa|fna|fasta|fq|fastq)(\.gz)?$/, '')
        rows = Channel.value(autoSamples([[sample_id: stem, (field): inputPath.name]], inputPath.parent, defaultDomain, platform))
    }

    resolved = rows.map { records ->
        def domains = records.collect { it[0].domain } as Set
        def unknown = domains.contains('auto')
        def prok = unknown || domains.contains('bacteria') || domains.contains('archaea')
        def bacteria = unknown || domains.contains('bacteria')
        def euk = unknown || domains.contains('eukaryote')
        def noDb = file("${projectDir}/nextflow/modules/metauq/NO_FEATURES")
        def eukProteinPath = params.metaeuk_proteins ? file(params.metaeuk_proteins) : dbRoot?.resolve('metaeuk_proteins.faa')
        def eggnogPath = params.eggnog_db ? file(params.eggnog_db) : dbRoot?.resolve('eggnog_db')
        if (euk && params.metaeuk_proteins && !eukProteinPath.isFile() && !workflow.stubRun) {
            error "[CONFIG ERROR] MetaEuk reference protein FASTA is missing: '${eukProteinPath}'."
        }
        if (euk && params.eggnog_db && (!eggnogPath.resolve('eggnog.db').isFile() || !eggnogPath.resolve('eggnog_proteins.dmnd').isFile()) && !workflow.stubRun) {
            error "[CONFIG ERROR] eggNOG needs eggnog.db and eggnog_proteins.dmnd in '${eggnogPath}'."
        }
        def eukGenes = euk && (eukProteinPath?.isFile() || (workflow.stubRun && params.metaeuk_proteins))
        def eukFunctions = eukGenes &&
            ((eggnogPath?.resolve('eggnog.db')?.isFile() && eggnogPath?.resolve('eggnog_proteins.dmnd')?.isFile()) ||
            (workflow.stubRun && params.eggnog_db))
        def checkm = prok ? autoCheckM2(dbRoot) : noDb
        def bakta = bacteria ? autoDatabase(dbRoot, params.bakta_db, 'bakta_db', 'version.json', 'Bakta database') : noDb
        def eukcc = euk ? autoDatabase(dbRoot, params.eukcc_db, 'eukcc_db', 'db_base/db_info.json', 'EukCC 2 database') : noDb
        return [records: records, checkm: checkm, bakta: bakta, eukcc: eukcc,
                eukGenes: eukGenes, eukFunctions: eukFunctions,
                metaeuk: eukProteinPath?.exists() ? eukProteinPath : noDb,
                eggnog: eggnogPath?.exists() ? eggnogPath : noDb]
    }

    inputs = resolved.flatMap { it.records }.branch { entry ->
        short_reads: entry[0].source == 'short'
        sra: entry[0].source == 'sra'
        long_reads: entry[0].source in ['hifi', 'ont']
        contigs_bam: entry[0].source == 'contigs_bam'
        genomes: true
    }
    V1_SRA_FETCH(inputs.sra.map { meta, accession -> accession })
    fromSra = inputs.sra.map { meta, accession -> tuple(accession, meta) }
        .join(V1_SRA_FETCH.out.reads.map { meta, r1, r2 -> tuple(meta.id, r1, r2) }, failOnMismatch: true, failOnDuplicate: true)
        .map { accession, meta, r1, r2 -> tuple(meta, r1, r2) }
    V1_FASTP_TRIM(inputs.short_reads.mix(fromSra))
    V1_MEGAHIT_ASSEMBLE(V1_FASTP_TRIM.out.trimmed_reads)
    V1_CONTIG_MAP_STROBEALIGN(V1_MEGAHIT_ASSEMBLE.out.contigs.join(
        V1_FASTP_TRIM.out.trimmed_reads, failOnMismatch: true, failOnDuplicate: true))
    V1_SAMTOOLS_SORT_INDEX(V1_CONTIG_MAP_STROBEALIGN.out.sam)
    V1_SEMIBIN2_BIN(V1_MEGAHIT_ASSEMBLE.out.contigs.join(
        V1_SAMTOOLS_SORT_INDEX.out.bam, failOnMismatch: true, failOnDuplicate: true))

    AUTO_LONG_QC(inputs.long_reads)
    longReads = AUTO_LONG_QC.out.reads.branch { meta, reads ->
        hifi: meta.source == 'hifi'
        ont: true
    }
    hifi = longReads.hifi.map { meta, reads -> tuple(meta.id, reads) }
    ont = longReads.ont.map { meta, reads -> tuple(meta.id, reads) }
    METAUQ_METAMDBG(hifi, 'hifi')
    METAUQ_FLYE(ont, 'ont')
    AUTO_HIFI_MAP(METAUQ_METAMDBG.out.contigs.join(hifi, failOnMismatch: true, failOnDuplicate: true), 'hifi')
    AUTO_ONT_MAP(METAUQ_FLYE.out.contigs.join(ont, failOnMismatch: true, failOnDuplicate: true), 'ont')

    longBins = METAUQ_METAMDBG.out.contigs.mix(METAUQ_FLYE.out.contigs)
        .join(AUTO_HIFI_MAP.out.alignments.mix(AUTO_ONT_MAP.out.alignments), failOnMismatch: true, failOnDuplicate: true)
        .map { id, contigs, bam, bai -> tuple(id, contigs, bam) }
    existingAlignments = inputs.contigs_bam.map { meta, contigs, bam -> tuple(meta.id, contigs, bam) }
    METAUQ_QUICKBIN(longBins.mix(existingAlignments))
    quickMeta = inputs.contigs_bam.mix(inputs.long_reads).map { entry -> tuple(entry[0].id, entry[0]) }
    quickBins = quickMeta.join(METAUQ_QUICKBIN.out.by_sample, failOnMismatch: true, failOnDuplicate: true)
        .map { id, meta, directory -> tuple(meta, directory) }

    candidates = V1_SEMIBIN2_BIN.out.bin_dir.mix(quickBins).flatMap { meta, directory -> autoBinned(meta, directory) }
        .branch { meta, step, state, genome ->
            bin: step == 'candidate'
            empty: true
        }
    genomes = inputs.genomes.mix(candidates.bin.map { meta, step, state, genome -> tuple(meta, genome) })
        .branch { meta, genome ->
            infer: meta.domain == 'auto'
            declared: true
        }
    AUTO_CLASSIFY_MAG(genomes.infer)
    inferred = genomes.infer.join(AUTO_CLASSIFY_MAG.out.domain, failOnMismatch: true, failOnDuplicate: true)
        .map { meta, genome, report ->
            def row = report.readLines()[1].split('\t', -1)
            return tuple(meta + [domain: row[0], evidence: "tiara_bp_fraction=${row[1]}"], genome)
        }
    routed = inferred.mix(genomes.declared.map { meta, genome -> tuple(meta + [evidence: 'declared_domain'], genome) })
    typed = routed.branch { meta, genome ->
        prok: meta.domain in ['bacteria', 'archaea']
        euk: meta.domain == 'eukaryote'
        unresolved: true
    }

    AUTO_CHECKM2_MAG(typed.prok, resolved.map { it.checkm })
    scored = typed.prok.join(AUTO_CHECKM2_MAG.out.quality, failOnMismatch: true, failOnDuplicate: true)
        .map { meta, genome, report ->
            def scores = autoScores(report)
            def passes = scores[0] >= params.mag_min_completeness.toString().toBigDecimal() &&
                scores[1] <= params.mag_max_contamination.toString().toBigDecimal()
            return tuple(meta, genome, passes, "completeness=${scores[0]};contamination=${scores[1]}")
        }
    acceptedBacteria = scored.filter { meta, genome, passed, detail -> passed && meta.domain == 'bacteria' }
        .map { meta, genome, passed, detail -> tuple(meta, genome) }
    AUTO_BAKTA_MAG(acceptedBacteria, resolved.map { it.bakta })
    AUTO_CARVEME_MAG(acceptedBacteria)

    eukQualityInput = typed.euk.map { meta, genome -> tuple(meta.id, genome) }
    METAUQ_EUKCC(eukQualityInput, resolved.map { it.eukcc })
    eukScored = typed.euk.map { meta, genome -> tuple(meta.id, meta, genome) }
        .join(METAUQ_EUKCC.out, failOnMismatch: true, failOnDuplicate: true)
        .combine(resolved.map { tuple(it.eukGenes, it.eukFunctions) })
    AUTO_METAEUK_MAG(eukScored.filter { id, meta, genome, quality, doGenes, doFunc -> doGenes }
        .map { id, meta, genome, quality, doGenes, doFunc -> tuple(meta, genome) }, resolved.map { it.metaeuk })
    AUTO_EUK_FUNCTION(AUTO_METAEUK_MAG.out.genes.combine(resolved.map { it.eukFunctions })
        .filter { meta, proteins, gff, doFunc -> doFunc && proteins.size() > 0 }
        .map { meta, proteins, gff, doFunc -> tuple(meta, proteins) }, resolved.map { it.eggnog })

    events = inputs.short_reads.mix(inputs.sra, inputs.long_reads, inputs.contigs_bam, inputs.genomes)
        .map { entry -> autoStatus(entry[0], 'input', 'validated') }
        .mix(
            candidates.empty.map { meta, step, state, genome -> autoStatus(meta, step, state) },
            routed.map { meta, genome -> autoStatus(meta, 'domain', meta.domain == 'undetermined' ? 'unresolved' : 'routed', meta.evidence) },
            scored.map { meta, genome, passed, detail -> autoStatus(meta, 'checkm2', passed ? 'passed_threshold' : 'below_quality_gate', detail) },
            AUTO_BAKTA_MAG.out.annotation.map { meta, gff, tsv -> autoStatus(meta, 'bakta', 'produced', "${meta.id}.gff3") },
            AUTO_CARVEME_MAG.out.model.map { meta, xml -> autoStatus(meta, 'gem', 'produced', xml.name) },
            eukScored.map { id, meta, genome, quality, doGenes, doFunc -> autoStatus(meta, 'eukcc', 'produced', quality.name) },
            eukScored.filter { id, meta, genome, quality, doGenes, doFunc -> !doGenes }
                .map { id, meta, genome, quality, doGenes, doFunc -> autoStatus(meta, 'metaeuk', 'missing_reference') },
            AUTO_METAEUK_MAG.out.genes.combine(resolved.map { it.eukFunctions })
                .map { meta, proteins, gff, doFunc ->
                    autoStatus(meta, 'metaeuk', proteins.size() > 0 ? 'produced' : 'no_predicted_genes',
                        doFunc ? 'eggnog_configured' : 'eggnog_database_unavailable')
                },
            AUTO_EUK_FUNCTION.out.annotation.map { meta, annotation -> autoStatus(meta, 'eggnog', 'produced', annotation.name) }
        )
    events.collectFile(name: 'status.tsv', storeDir: "${params.outdir}/auto",
        seed: 'sample_id\tgenome_id\tinput_type\tdomain\tstage\tstatus\tdetail\trun_type',
        sort: true, newLine: true)
}
