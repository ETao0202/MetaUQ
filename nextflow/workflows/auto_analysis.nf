include {
    V1_FASTP_TRIM
    V1_MEGAHIT_ASSEMBLE
    V1_CONTIG_MAP_STROBEALIGN
    V1_SAMTOOLS_SORT_INDEX
    V1_SEMIBIN2_BIN
    V1_GENOMAD_CLASSIFY
    V1_SYLPH_PROFILE
    V1_PRUNED_COMPETITIVE_MAP
    V1_MINIMAP2_DEHOST
} from './v1_reference_stack'

include { V1_SRA_FETCH; V1_FASTQC; V1_MULTIQC } from '../modules/qc_sra'
include { V1_MEGAHIT_COASSEMBLE; V1_SKANI_TRIANGLE; V1_DEREP_NRMAG_SKANI; V1_QUANTIFY_NRMAG_MATRIX } from '../modules/cohort_nrmag'
include {
    V1_CHECKV_QUALITY
    V1_MICOM_COMMUNITY_FBA
    V1_HOSTILE_DEHOST
    V1_COMEBIN_BIN
    V1_BINETTE_REFINE
} from '../modules/pro_modules'
include { METAUQ_PRUNE_DECOYS; METAUQ_COMPARE_REFERENCES; METAUQ_VERIFY_REFERENCE_MAP } from '../modules/metauq/metauq_modules'
include { METAUQ_LONGREAD_MAP as AUTO_HIFI_MAP; METAUQ_LONGREAD_MAP as AUTO_ONT_MAP } from '../modules/longread'
include { METAUQ_SEMIBIN_LONGREAD } from '../modules/longread'
include { AUTO_GUNC; AUTO_GTDB_TK; AUTO_REMAG; AUTO_LORBIN; AUTO_DBCAN; AUTO_KOFAM } from '../modules/auto_catalog'
include { METAUQ_QUICKBIN; METAUQ_EUKCC } from '../modules/optional_analysis'
include { ASSEMBLE_LONG_READS as AUTO_HIFI_ASSEMBLY; ASSEMBLE_LONG_READS as AUTO_ONT_ASSEMBLY } from './optional_analysis'

include {
    AUTO_LONG_QC
    AUTO_CLASSIFY_MAG
    AUTO_CHECKM2_MAG
    AUTO_BAKTA_MAG
    AUTO_CARVEME_MAG
    AUTO_METAEUK_MAG
    AUTO_EGGNOG_FUNCTION as AUTO_EUK_FUNCTION
    AUTO_EGGNOG_FUNCTION as AUTO_BACTERIAL_EGGNOG
    AUTO_STAGE_MAG
    AUTO_CATALOG_INPUT
    AUTO_QUANTIFY_LONG
} from '../modules/auto_analysis'

def autoInputFile(base, value, label, suffix) {
    def path = base.resolve(value).normalize()
    if (!(path.name ==~ suffix) || !path.isFile() || path.size() == 0) {
        error "[INPUT ERROR] ${label} needs a nonempty file of the expected type: '${path}'."
    }
    return path
}

def autoFastqPlatform(path) {
    def sampled = java.nio.file.Files.newInputStream(path).withCloseable { raw ->
        def content = path.name.toLowerCase(Locale.ROOT).endsWith('.gz') ?
            new java.util.zip.GZIPInputStream(raw) : raw
        new BufferedReader(new InputStreamReader(content, java.nio.charset.StandardCharsets.UTF_8)).withCloseable { reader ->
            reader.lines().limit(64).toList().collate(4)
        }
    }
    if (!sampled) {
        error "[INPUT ERROR] FASTQ '${path}' has no reads."
    }
    def detected = sampled.collect { record ->
        if (record.size() != 4 || !record[0].startsWith('@') || !record[1] ||
            !record[2].startsWith('+') || record[3].length() != record[1].length()) {
            error "[INPUT ERROR] Expected complete four-line FASTQ records in '${path}'."
        }
        def fields = record[0].split(/\s+/)
        if (fields[0] ==~ /(?i)@m[^\/\s]+\/[0-9]+\/ccs(?:\/(?:fwd|rev))?(?:\/[0-9]+_[0-9]+)?/) {
            return 'hifi'
        }
        if ((fields[0] ==~ /(?i)@[0-9a-f]{8}(?:-[0-9a-f]{4}){3}-[0-9a-f]{12}/) &&
            fields.drop(1).any { it ==~ /ch(?:=|:i:)[0-9]+/ }) {
            return 'ont'
        }
        return 'unknown'
    } as Set
    if (detected.size() > 1) {
        error "[INPUT ERROR] Conflicting read headers in '${path}'. Supply one consistently formatted FASTQ per input."
    }
    return detected.find { it != 'unknown' }
}

def autoSamples(rows, base, defaultDomain, defaultPlatform) {
    if (!rows) {
        error '[INPUT ERROR] No input files or accessions matched. Check the path, pattern, or sample sheet.'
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
        if (row.group_id?.trim()) {
            def group = row.group_id.trim()
            if (!(group ==~ /[A-Za-z0-9][A-Za-z0-9._-]{0,79}/)) {
                error "[INPUT ERROR] Invalid group_id '${group}' for '${id}'."
            }
            meta = meta + [group: group]
        }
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
            def reads = autoInputFile(base, row.long_reads.trim(), "Long reads for ${id}", /(?i).+\.(fq|fastq)(\.gz)?$/)
            def declared = row.read_type?.toString()?.trim()?.toLowerCase(Locale.ROOT)
            def platform = declared ?: (defaultPlatform == 'short' ? autoFastqPlatform(reads) : defaultPlatform)
            if (!(platform in ['hifi', 'ont'])) {
                error "[INPUT ERROR] Cannot assign a long-read platform to '${reads}'. Use --read_type hifi or ont, or set read_type in the sample sheet."
            }
            return tuple(meta + [source: platform], reads)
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

def autoReadPairs(reads) {
    def groups = reads.collect { path ->
        def match = path.name =~ /(?i)^(.+?)[._-]R?([12])(?:[._-]([0-9]+))?\.(?:fq|fastq)(?:\.gz)?$/
        if (!match.matches()) {
            error "[INPUT ERROR] Cannot identify R1 or R2 in '${path.name}'. Use paired FASTQ names or a sample sheet."
        }
        tuple(match[0][1], match[0][2], match[0][3] ?: '', path)
    }.groupBy { it[0] }
    return groups.sort { it.key }.collect { sample, mates ->
        def byMate = mates.groupBy { it[1] }
        if (mates.size() != 2 || byMate.keySet() != (['1', '2'] as Set) || mates[0][2] != mates[1][2]) {
            error "[INPUT ERROR] '${sample}' requires exactly one matched R1/R2 pair. Narrow the pattern or supply a sample sheet."
        }
        [sample_id: sample, fastq_1: byMate['1'][0][3].toString(), fastq_2: byMate['2'][0][3].toString()]
    }
}

def autoReadDirectory(reads, defaultPlatform) {
    def identified = reads.collect { path ->
        tuple(path, defaultPlatform == 'short' ? autoFastqPlatform(path) : defaultPlatform)
    }
    def longReads = identified.findAll { it[1] }.collect { path, platform ->
        [sample_id: path.name.replaceFirst(/(?i)\.(fq|fastq)(\.gz)?$/, ''),
            long_reads: path.toString(), read_type: platform]
    }
    def pairedReads = identified.findAll { !it[1] }.collect { it[0] }
    return autoReadPairs(pairedReads) + longReads
}

def autoAnalysisSelection(value, compare) {
    def choices = ['annotation', 'gem', 'community', 'virome', 'compare', 'taxonomy', 'chimera', 'euk_binning']
    def selection = value.toString().split(',', -1).collect { it.trim().toLowerCase(Locale.ROOT) }
    if (selection == ['all']) {
        selection = choices.toList()
    } else if (selection == ['none']) {
        selection = []
    } else if (!selection.every { it in choices } || (selection as Set).size() != selection.size()) {
        error '[CONFIG ERROR] --auto_analyses takes all, none, or a comma-separated selection of annotation,gem,community,virome,compare,taxonomy,chimera,euk_binning.'
    }
    if (selection.contains('community')) {
        selection = selection + 'gem'
    }
    if (compare) {
        selection = selection + 'compare'
    }
    return selection as Set
}

def autoDirectory(root, configured, relative, marker, label) {
    def path = configured ? file(configured) : root?.resolve(relative)
    if (path?.isDirectory() && !path.resolve(marker).exists()) {
        def nested = path.listFiles().findAll { it.isDirectory() && it.resolve(marker).exists() }
        if (nested.size() == 1) {
            path = nested.first()
        }
    }
    if (workflow.stubRun) {
        return path?.isDirectory() ? path : file("${projectDir}/nextflow/modules/metauq/NO_FEATURES")
    }
    if (!path?.isDirectory() || !path.resolve(marker).exists()) {
        error "[CONFIG ERROR] ${label} is missing at '${path ?: relative}'."
    }
    return path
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

def autoBinned(meta, directory, prefix = 'bin') {
    def bins = directory.listFiles().findAll { candidate ->
        candidate.isFile() && candidate.size() > 0 && candidate.name ==~ /(?i).+\.(fa|fna|fasta)(\.gz)?$/
    }.sort { candidate -> candidate.name }
    if (!bins) {
        return [tuple(meta, 'binning', 'no_bins', '')]
    }
    return bins.withIndex().collect { genome, index ->
        def id = "${meta.sample}__${prefix}${(index + 1).toString().padLeft(5, '0')}".toString()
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

def autoInputPlan(records, request) {
    def analyses = request.analyses
    def plugins = request.plugins
    def binner = request.lrBinner
    def refine = request.refine
    def polishStage = params.lr_polisher == 'racon' ? '>Racon' : ''
    def shortBinning = refine ? 'SemiBin2+COMEBin>Binette' : 'SemiBin2'
    def shortAssembly = params.assembly_mode == 'single' ? 'MEGAHIT' : 'MEGAHIT coassembly'
    def routes = [
        short: "fastp>${shortAssembly}>strobealign>${shortBinning}",
        sra: "SRA Toolkit>fastp>${shortAssembly}>strobealign>${shortBinning}",
        hifi: "Chopper>${request.assembler ?: 'metaMDBG'}${polishStage}>minimap2>${binner}",
        ont: "Chopper>${request.assembler ?: 'Flye'}${polishStage}>minimap2>${binner}",
        contigs_bam: 'QuickBin',
        genome: 'genome quality'
    ]
    def header = 'sample_id\tinput_type\tdomain\troute\tapplicable_analyses\tmag_plugins'
    def lines = records.collect { entry ->
        def meta = entry[0]
        def hasShort = meta.source in ['short', 'sra']
        def hasReads = meta.source in ['short', 'sra', 'hifi', 'ont']
        def canHaveBacteria = meta.domain in ['auto', 'bacteria']
        def conditions = [
            compare: hasShort,
            community: hasReads,
            virome: meta.source != 'genome',
            euk_binning: meta.source != 'genome' && meta.domain in ['auto', 'eukaryote'],
            gem: canHaveBacteria,
            taxonomy: meta.domain != 'eukaryote',
            chimera: meta.domain != 'eukaryote'
        ]
        def applicable = analyses.findAll { step -> !conditions.containsKey(step) || conditions[step] }
        [meta.sample, meta.source, meta.domain, routes[meta.source],
            applicable.sort().join(',') ?: '-', canHaveBacteria ? (plugins.join(',') ?: '-') : '-'].join('\t')
    }
    return ([header] + lines).join('\n')
}

def autoRequest() {
    if ([params.input, params.sra, params.sra_list].count { it } != 1) {
        error '[CONFIG ERROR] Auto analysis needs exactly one of --input, --sra, or --sra_list.'
    }
    def analyses = autoAnalysisSelection(params.auto_analyses, params.compare_references.toString() == 'true')
    if (params.enable_gtdbtk.toString() == 'true') {
        analyses.add('taxonomy')
    }
    if (params.enable_gunc.toString() == 'true') {
        analyses.add('chimera')
    }
    def plugins = params.auto_mag_plugins ? params.auto_mag_plugins.toString().split(',', -1).collect { it.trim() } : []
    if (!plugins.every { it in ['cazy', 'eggnog', 'kofam'] } || plugins.size() != (plugins as Set).size()) {
        error '[CONFIG ERROR] --auto_mag_plugins accepts a comma-separated selection of cazy,eggnog,kofam.'
    }
    def lrBinner = params.auto_lr_binner.toString()
    if (!(lrBinner in ['quickbin', 'semibin2', 'lorbin'])) {
        error '[CONFIG ERROR] --auto_lr_binner accepts quickbin, semibin2 or lorbin.'
    }
    def assembler = params.lr_assembler
    if (assembler && !(assembler in ['myloasm', 'flye', 'metamdbg', 'hifiasm_meta'])) {
        error '[CONFIG ERROR] --lr_assembler accepts myloasm, flye, metamdbg or hifiasm_meta.'
    }
    def bloom = params.lr_hifiasm_bloom_bits
    if (bloom != null && (assembler != 'hifiasm_meta' || !bloom.toString().isInteger() || !(bloom.toInteger() in 0..37))) {
        error '[CONFIG ERROR] --lr_hifiasm_bloom_bits requires hifiasm_meta and an integer from 0 to 37.'
    }
    if (params.reference_truth && !analyses.contains('compare')) {
        error '[CONFIG ERROR] --reference_truth requires compare in --auto_analyses or --compare_references.'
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
    def inputSpec = params.input?.toString()
    def inputPath = inputSpec && !(inputSpec =~ /[*?{\[]/) ? file(inputSpec) : null
    def defaultDomain = params.auto_domain.toString()
    def platform = params.read_type.toString().toLowerCase(Locale.ROOT)
    if (!(platform in ['short', 'hifi', 'ont'])) {
        error "[CONFIG ERROR] Auto mode accepts paired short reads or one long-read library per sample. Use v1_stack for hybrid input."
    }

    def rows
    if (params.bam) {
        if (!inputPath?.isFile() || !(inputPath.name ==~ /(?i).+[.](fa|fna|fasta)([.]gz)?$/)) {
            error '[INPUT ERROR] In auto mode --bam requires --input with one contig FASTA.'
        }
        def alignment = file(params.bam).toAbsolutePath()
        rows = Channel.value(autoSamples([[sample_id: autoGenomeName(inputPath.name),
            contigs: inputPath.name, bam: alignment.toString()]], inputPath.parent, defaultDomain, platform))
    } else if (params.sra || params.sra_list || inputSpec ==~ /(?i)(SRR|ERR|DRR)[0-9]+/) {
        def ids = params.sra ? params.sra.toString().split(',').toList() :
            (params.sra_list ? file(params.sra_list, checkIfExists: true).readLines() : [inputSpec])
        def accessions = ids.collect { it.trim().toUpperCase(Locale.ROOT) }.findAll { it && !it.startsWith('#') }
        rows = Channel.value(autoSamples(accessions.collect { [sample_id: it, accession: it] },
            file('.'), defaultDomain, platform))
    } else if (inputPath == null || inputPath.isDirectory()) {
        def entries = inputPath ? inputPath.listFiles().findAll { it.isFile() } : files(inputSpec, type: 'file')
        def reads = entries.findAll { it.name ==~ /(?i).+\.(fq|fastq)(\.gz)?$/ }.sort { it.toString() }
        def assemblies = entries.findAll { it.name ==~ /(?i).+\.(fa|fna|fasta)(\.gz)?$/ }.sort { it.toString() }
        def alignments = entries.findAll { it.name ==~ /(?i).+\.bam$/ }
        def base = file('.')
        if (reads && (assemblies || alignments)) {
            error '[INPUT ERROR] The input matches both reads and assemblies or alignments. Use a narrower pattern or a sample sheet.'
        }
        if (reads) {
            rows = Channel.value(autoSamples(autoReadDirectory(reads, platform), base, defaultDomain, platform))
        } else if (alignments) {
            if (assemblies.size() != 1 || alignments.size() != 1) {
                error '[INPUT ERROR] An assembly directory must contain one contig FASTA and one BAM. For additional input pairs, use a sample sheet.'
            }
            rows = Channel.value(autoSamples([[sample_id: autoGenomeName(assemblies.first().name),
                contigs: assemblies.first().toString(), bam: alignments.first().toString()]], base, defaultDomain, platform))
        } else {
            rows = Channel.value(autoSamples(assemblies.collect {
                [sample_id: autoGenomeName(it.name), genome: it.toString()]
            }, base, defaultDomain, platform))
        }
    } else if (inputPath.isFile() && inputPath.name ==~ /(?i).+\.csv$/) {
        rows = Channel.of(inputPath).splitCsv(header: true, strip: true, quote: '"').toList()
            .map { records -> autoSamples(records, inputPath.parent, defaultDomain, platform) }
    } else {
        def field = inputPath.name ==~ /(?i).+\.(fq|fastq)(\.gz)?$/ ? 'long_reads' : 'genome'
        def stem = inputPath.name.replaceFirst(/(?i)\.(fa|fna|fasta|fq|fastq)(\.gz)?$/, '')
        rows = Channel.value(autoSamples([[sample_id: stem, (field): inputPath.name]], inputPath.parent, defaultDomain, platform))
    }

    rows = rows.map { records ->
        if (assembler == 'hifiasm_meta' && records.any { it[0].source == 'ont' }) {
            error '[INPUT ERROR] hifiasm_meta requires PacBio HiFi reads. Select a different assembler for ONT.'
        }
        if (params.assembly_mode != 'single') {
            def shortReads = records.findAll { it[0].source in ['short', 'sra'] }
            if (!shortReads) {
                error '[INPUT ERROR] Co-assembly requires paired short-read samples.'
            }
            if (params.assembly_mode == 'grouped' && shortReads.any { !it[0].group }) {
                error '[INPUT ERROR] Grouped co-assembly needs a group_id for every paired sample in the CSV.'
            }
        }
        records
    }
    return [rows: rows, analyses: analyses, plugins: plugins, lrBinner: lrBinner, assembler: assembler,
        refine: params.enable_bin_refine.toString() == 'true']
}

workflow AUTO_PLAN {
    def request = autoRequest()
    request.rows.view { records ->
        autoInputPlan(records, request)
    }
}

workflow AUTO_ANALYSIS {
    main:
    def request = autoRequest()
    def analyses = request.analyses
    def plugins = request.plugins
    def lrBinner = request.lrBinner
    def rootPath = params.auto_db_root ?: System.getenv('METAUQ_DB_ROOT')
    def dbRoot = rootPath ? file(rootPath) : null

    resolved = request.rows.map { records ->
        def domains = records.collect { it[0].domain } as Set
        def unknown = domains.contains('auto')
        def prok = unknown || domains.contains('bacteria') || domains.contains('archaea')
        def canHaveBacteria = unknown || domains.contains('bacteria')
        def bacteria = (analyses.contains('annotation') || plugins) && canHaveBacteria
        def euk = unknown || domains.contains('eukaryote')
        def noDb = file("${projectDir}/nextflow/modules/metauq/NO_FEATURES")
        def eukProteinPath = params.metaeuk_proteins ? file(params.metaeuk_proteins) : dbRoot?.resolve('metaeuk_proteins.faa')
        def eggnogPath = params.eggnog_db ? file(params.eggnog_db) : dbRoot?.resolve('eggnog_db')
        if (euk && params.metaeuk_proteins && !eukProteinPath.isFile() && !workflow.stubRun) {
            error "[CONFIG ERROR] MetaEuk reference protein FASTA is missing: '${eukProteinPath}'."
        }
        if ((euk || plugins.contains('eggnog')) && params.eggnog_db && (!eggnogPath.resolve('eggnog.db').isFile() || !eggnogPath.resolve('eggnog_proteins.dmnd').isFile()) && !workflow.stubRun) {
            error "[CONFIG ERROR] eggNOG needs eggnog.db and eggnog_proteins.dmnd in '${eggnogPath}'."
        }
        def eukGenes = euk && analyses.contains('annotation') && (eukProteinPath?.isFile() || (workflow.stubRun && params.metaeuk_proteins))
        def eukFunctions = eukGenes &&
            ((eggnogPath?.resolve('eggnog.db')?.isFile() && eggnogPath?.resolve('eggnog_proteins.dmnd')?.isFile()) ||
            (workflow.stubRun && params.eggnog_db))
        def refine = request.refine && records.any { it[0].source in ['short', 'sra'] }
        def checkm = (prok || refine) ? autoCheckM2(dbRoot) : noDb
        def taxonomyDb = prok && analyses.contains('taxonomy')
            ? autoDirectory(dbRoot, params.gtdbtk_db, 'gtdbtk_db', 'metadata/metadata.txt', 'GTDB-Tk R220 database') : noDb
        if (taxonomyDb != noDb && !workflow.stubRun &&
            !taxonomyDb.resolve('metadata/metadata.txt').readLines().any { it.trim() ==~ /(?i)VERSION_DATA\s*=\s*r220/ }) {
            error '[CONFIG ERROR] GTDB-Tk 2.4.0 needs GTDB R220. Check VERSION_DATA in the database metadata.'
        }
        def chimeraDb = prok && analyses.contains('chimera')
            ? autoDatabase(dbRoot, params.gunc_db, 'gunc_db/gunc_db_progenomes2.1.dmnd', null, 'GUNC DIAMOND database') : noDb
        if (lrBinner == 'lorbin' && workflow.containerEngine && !params.lorbin_container && !workflow.stubRun &&
            records.any { it[0].source in ['hifi', 'ont'] }) {
            error '[CONFIG ERROR] Set --lorbin_container to a LorBin 0.1.0 image built from containers/lorbin.Dockerfile.'
        }
        def bakta = bacteria ? autoDatabase(dbRoot, params.bakta_db, 'bakta_db', 'version.json', 'Bakta database') : noDb
        def bacterialEggnog = canHaveBacteria && plugins.contains('eggnog')
            ? autoDirectory(dbRoot, params.eggnog_db, 'eggnog_db', 'eggnog.db', 'eggNOG database') : noDb
        if (bacterialEggnog != noDb && !bacterialEggnog.resolve('eggnog_proteins.dmnd').isFile() && !workflow.stubRun) {
            error '[CONFIG ERROR] eggNOG needs eggnog_proteins.dmnd alongside eggnog.db.'
        }
        def dbcan = canHaveBacteria && plugins.contains('cazy')
            ? autoDirectory(dbRoot, params.dbcan_db, 'dbcan_db', 'CAZy.dmnd', 'dbCAN 4.1 database') : noDb
        def kofam = canHaveBacteria && plugins.contains('kofam')
            ? autoDirectory(dbRoot, params.kofam_db, 'kofam_db', 'ko_list', 'KofamScan database') : noDb
        if (kofam != noDb && !kofam.resolve('profiles').isDirectory() && !workflow.stubRun) {
            error '[CONFIG ERROR] KofamScan needs profiles/ alongside ko_list.'
        }
        def eukcc = euk ? autoDatabase(dbRoot, params.eukcc_db, 'eukcc_db', 'db_base/db_info.json', 'EukCC 2 database') : noDb
        def hasShort = records.any { it[0].source in ['short', 'sra'] }
        def hasReads = records.any { it[0].source in ['short', 'sra', 'hifi', 'ont'] }
        def virome = analyses.contains('virome') && records.any { it[0].source != 'genome' }
        def compare = analyses.contains('compare') && hasShort
        def genomad = virome ? autoDirectory(dbRoot, params.genomad_db, 'genomad_db', 'version.txt', 'geNomad database') : noDb
        def checkv = virome ? autoDirectory(dbRoot, params.checkv_db, 'checkv_db', 'genome_db', 'CheckV database') : noDb
        def sylph = compare ? autoDatabase(dbRoot, params.sylph_db, 'gtdb-r220-c200-dbv1.syldb', null, 'Sylph database') : noDb
        def referenceList = compare ? autoDatabase(dbRoot, params.reference_candidates, 'reference_accessions.txt', null, 'reference candidate list') : noDb
        def references = compare ? (params.ref_genome_dir ? file(params.ref_genome_dir) : dbRoot?.resolve('ref_genomes')) : noDb
        if (compare && !references?.isDirectory() && !workflow.stubRun) {
            error '[CONFIG ERROR] Reference comparison needs --ref_genome_dir or ref_genomes/ under METAUQ_DB_ROOT.'
        }
        def medium = noDb
        if (analyses.contains('community') && hasReads) {
            medium = autoDatabase(dbRoot, params.micom_medium, 'micom_medium.tsv', null, 'MICOM medium TSV')
            if (!workflow.stubRun && !medium.withReader { reader ->
                reader.readLine()?.replaceFirst(/^\uFEFF/, '')?.split('\t')?.toList()?.containsAll(['reaction', 'flux'])
            }) {
                error '[CONFIG ERROR] The MICOM medium TSV needs reaction and flux columns.'
            }
        }
        return [records: records, checkm: checkm, bakta: bakta, eukcc: eukcc,
                genomad: genomad, checkv: checkv, sylph: sylph, candidateList: referenceList,
                references: references?.isDirectory() ? references : noDb, medium: medium,
                eukGenes: eukGenes, eukFunctions: eukFunctions,
                taxonomyDb: taxonomyDb, chimeraDb: chimeraDb,
                bacterialEggnog: bacterialEggnog, dbcan: dbcan, kofam: kofam,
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
    rawShort = inputs.short_reads.mix(fromSra)
    def doQc = params.skip_qc.toString() != 'true'
    def fastQc = doQc && params.enable_fastqc.toString() == 'true'
    def trim = doQc && params.skip_fastp.toString() != 'true'
    qcFiles = Channel.empty()
    if (fastQc) {
        V1_FASTQC(rawShort)
        qcFiles = V1_FASTQC.out.zip.flatMap { meta, files -> files }
    }
    trimmedShort = rawShort
    if (trim) {
        V1_FASTP_TRIM(rawShort)
        trimmedShort = V1_FASTP_TRIM.out.trimmed_reads
        qcFiles = qcFiles.mix(V1_FASTP_TRIM.out.qc_reports.map { meta, report, html -> report })
    }
    if (fastQc || trim) {
        V1_MULTIQC(qcFiles.collect())
    }
    if (params.skip_host_removal.toString() != 'true' && params.dehoster == 'hostile') {
        V1_HOSTILE_DEHOST(trimmedShort)
        cleanShort = V1_HOSTILE_DEHOST.out.clean_reads
    } else if (params.skip_host_removal.toString() != 'true' && params.host_index) {
        V1_MINIMAP2_DEHOST(trimmedShort, file(params.host_index, checkIfExists: true))
        cleanShort = V1_MINIMAP2_DEHOST.out.clean_reads
    } else {
        cleanShort = trimmedShort
    }
    if (params.assembly_mode == 'single') {
        V1_MEGAHIT_ASSEMBLE(cleanShort)
        shortContigs = V1_MEGAHIT_ASSEMBLE.out.contigs
        shortMapping = shortContigs.join(cleanShort, failOnMismatch: true, failOnDuplicate: true)
    } else {
        readsByGroup = cleanShort.map { meta, r1, r2 ->
            tuple(params.assembly_mode == 'coassembly' ? 'cohort_coasm' : meta.group, meta, r1, r2)
        }
        V1_MEGAHIT_COASSEMBLE(readsByGroup.map { group, meta, r1, r2 -> tuple(group, r1, r2) }.groupTuple())
        shortMapping = V1_MEGAHIT_COASSEMBLE.out.contigs.map { meta, contigs -> tuple(meta.id, contigs) }
            .combine(readsByGroup, by: 0)
            .map { group, contigs, meta, r1, r2 -> tuple(meta, contigs, r1, r2) }
        shortContigs = shortMapping.map { meta, contigs, r1, r2 -> tuple(meta, contigs) }
    }
    V1_CONTIG_MAP_STROBEALIGN(shortMapping)
    V1_SAMTOOLS_SORT_INDEX(V1_CONTIG_MAP_STROBEALIGN.out.sam)
    shortAlignments = shortContigs.join(
        V1_SAMTOOLS_SORT_INDEX.out.bam, failOnMismatch: true, failOnDuplicate: true)
    V1_SEMIBIN2_BIN(shortAlignments)
    shortBins = V1_SEMIBIN2_BIN.out.bin_dir
    if (request.refine) {
        V1_COMEBIN_BIN(shortAlignments)
        refinementInputs = shortContigs
            .join(V1_SEMIBIN2_BIN.out.bin_dir, failOnMismatch: true, failOnDuplicate: true)
            .join(V1_COMEBIN_BIN.out.bin_dir, failOnMismatch: true, failOnDuplicate: true)
        V1_BINETTE_REFINE(refinementInputs, resolved.map { it.checkm })
        shortBins = V1_BINETTE_REFINE.out.bin_dir
    }

    AUTO_LONG_QC(inputs.long_reads)
    longReads = AUTO_LONG_QC.out.reads.branch { meta, reads ->
        hifi: meta.source == 'hifi'
        ont: true
    }
    hifi = longReads.hifi.map { meta, reads -> tuple(meta.id, reads) }
    ont = longReads.ont.map { meta, reads -> tuple(meta.id, reads) }
    AUTO_HIFI_ASSEMBLY(hifi, 'hifi', request.assembler ?: 'metamdbg', params.lr_hifiasm_bloom_bits)
    AUTO_ONT_ASSEMBLY(ont, 'ont', request.assembler ?: 'flye', params.lr_hifiasm_bloom_bits)
    AUTO_HIFI_MAP(AUTO_HIFI_ASSEMBLY.out.contigs.join(hifi, failOnMismatch: true, failOnDuplicate: true), 'hifi')
    AUTO_ONT_MAP(AUTO_ONT_ASSEMBLY.out.contigs.join(ont, failOnMismatch: true, failOnDuplicate: true), 'ont')

    longAssemblies = AUTO_HIFI_ASSEMBLY.out.contigs.mix(AUTO_ONT_ASSEMBLY.out.contigs)
    longAlignments = longAssemblies
        .join(AUTO_HIFI_MAP.out.alignments.mix(AUTO_ONT_MAP.out.alignments), failOnMismatch: true, failOnDuplicate: true)
    existingAlignments = inputs.contigs_bam.map { meta, contigs, bam -> tuple(meta.id, contigs, bam) }
    quickAlignments = lrBinner == 'quickbin'
        ? existingAlignments.mix(longAlignments.map { id, contigs, bam, bai -> tuple(id, contigs, bam) })
        : existingAlignments
    METAUQ_QUICKBIN(quickAlignments)
    METAUQ_SEMIBIN_LONGREAD(longAlignments.filter { lrBinner == 'semibin2' })
    AUTO_LORBIN(longAlignments.filter { lrBinner == 'lorbin' })
    binMeta = inputs.contigs_bam.mix(inputs.long_reads).map { entry -> tuple(entry[0].id, entry[0]) }
    binned = binMeta.join(METAUQ_QUICKBIN.out.by_sample.mix(
        METAUQ_SEMIBIN_LONGREAD.out.by_sample, AUTO_LORBIN.out.by_sample),
        failOnMismatch: true, failOnDuplicate: true)
        .map { id, meta, directory -> tuple(meta, directory) }

    eukAlignments = shortAlignments.map { meta, contigs, bam, bai -> tuple(meta, contigs, bam) }
        .mix(inputs.contigs_bam, longAlignments.join(inputs.long_reads.map { meta, reads -> tuple(meta.id, meta) },
            failOnMismatch: true, failOnDuplicate: true)
            .map { id, contigs, bam, bai, meta -> tuple(meta, contigs, bam) })
        .filter { meta, contigs, bam -> analyses.contains('euk_binning') && meta.domain in ['auto', 'eukaryote'] }
    AUTO_REMAG(eukAlignments)
    eukBins = AUTO_REMAG.out.bins.flatMap { meta, directory ->
        autoBinned(meta + [domain: 'eukaryote', euk_binner: 'remag'], directory, 'euk')
    }.branch { meta, step, state, genome ->
        bin: step == 'candidate'
        empty: true
    }

    candidates = shortBins.mix(binned).flatMap { meta, directory -> autoBinned(meta, directory) }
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
        .filter { meta, genome -> !analyses.contains('euk_binning') || meta.domain != 'eukaryote' || meta.source == 'genome' }
        .mix(eukBins.bin.map { meta, step, state, genome -> tuple(meta + [evidence: 'remag_binning'], genome) })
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
            return tuple(meta, genome, passes, scores)
        }

    accepted = scored.filter { meta, genome, passed, scores -> passed }
        .map { meta, genome, passed, scores -> tuple(meta, genome, scores) }
    AUTO_STAGE_MAG(accepted)
    AUTO_CATALOG_INPUT(AUTO_STAGE_MAG.out.staged.map { genome, quality -> genome }.toList())
    catalogInput = AUTO_CATALOG_INPUT.out
    V1_SKANI_TRIANGLE(catalogInput)
    V1_DEREP_NRMAG_SKANI(catalogInput, V1_SKANI_TRIANGLE.out.pairs,
        AUTO_STAGE_MAG.out.staged.map { genome, quality -> quality }.toList())
    catalog = V1_DEREP_NRMAG_SKANI.out.nrmag_dir
    nonemptyCatalog = catalog.filter { directory -> directory.listFiles().any { it.name.endsWith('.fa') } }
    AUTO_GUNC(nonemptyCatalog.filter { analyses.contains('chimera') }, resolved.map { it.chimeraDb })
    AUTO_GTDB_TK(nonemptyCatalog.filter { analyses.contains('taxonomy') }, resolved.map { it.taxonomyDb })
    representatives = catalog.flatMap { directory ->
        directory.listFiles().findAll { it.isFile() && it.name.endsWith('.fa') }
            .collect { tuple(it.baseName, it) }
    }.join(accepted.map { meta, genome, scores -> tuple(meta.id, meta) }, failOnDuplicate: true)
        .map { id, genome, meta -> tuple(meta, genome) }

    bacterialReps = representatives.filter { meta, genome -> meta.domain == 'bacteria' }
    AUTO_BAKTA_MAG(bacterialReps.filter { analyses.contains('annotation') || plugins }, resolved.map { it.bakta })
    proteinSequences = AUTO_BAKTA_MAG.out.proteins.filter { meta, sequences -> sequences.size() > 0 }
    AUTO_BACTERIAL_EGGNOG(proteinSequences.filter { plugins.contains('eggnog') }, resolved.map { it.bacterialEggnog })
    AUTO_DBCAN(proteinSequences.filter { plugins.contains('cazy') }, resolved.map { it.dbcan })
    AUTO_KOFAM(proteinSequences.filter { plugins.contains('kofam') }, resolved.map { it.kofam })
    AUTO_CARVEME_MAG(bacterialReps.filter { analyses.contains('gem') })

    V1_QUANTIFY_NRMAG_MATRIX(cleanShort, catalog)
    AUTO_QUANTIFY_LONG(AUTO_LONG_QC.out.reads, catalog)
    abundances = V1_QUANTIFY_NRMAG_MATRIX.out.abundance.mix(AUTO_QUANTIFY_LONG.out.abundance)
    communityEvents = Channel.empty()
    if (analyses.contains('community')) {
        V1_MICOM_COMMUNITY_FBA(abundances.map { meta, tsv -> tsv }.toList(),
            AUTO_CARVEME_MAG.out.model.map { meta, xml -> xml }.toList(), resolved.map { it.medium })
        communityEvents = V1_MICOM_COMMUNITY_FBA.out.status.splitCsv(header: true, sep: '\t')
            .map { row -> autoStatus([id: row.sample_id, sample: row.sample_id, source: 'reads', domain: 'bacteria'],
                'community', row.status, "matched_relative_abundance_pct=${row.modeled_abundance_pct}") }
    }

    def longContigs = longAssemblies
        .join(inputs.long_reads.map { meta, reads -> tuple(meta.id, meta) }, failOnMismatch: true, failOnDuplicate: true)
        .map { id, contigs, meta -> tuple(meta, contigs) }
    def viromeInput = shortContigs.mix(longContigs,
        inputs.contigs_bam.map { meta, contigs, bam -> tuple(meta, contigs) })
    V1_GENOMAD_CLASSIFY(viromeInput.filter { analyses.contains('virome') }, resolved.map { it.genomad })
    V1_CHECKV_QUALITY(V1_GENOMAD_CLASSIFY.out.virus_fasta.filter { meta, fasta -> fasta.size() > 0 },
        resolved.map { it.checkv })

    V1_SYLPH_PROFILE(cleanShort.filter { analyses.contains('compare') }, resolved.map { it.sylph }, params.db_version)
    METAUQ_PRUNE_DECOYS(V1_SYLPH_PROFILE.out.profile.combine(resolved.map { it.candidateList })
        .map { meta, profile, candidateFile -> tuple(meta, profile, candidateFile) })
    mapInputs = cleanShort.filter { analyses.contains('compare') }
        .join(METAUQ_PRUNE_DECOYS.out.pruned_table, failOnMismatch: true, failOnDuplicate: true)
    V1_PRUNED_COMPETITIVE_MAP(mapInputs.flatMap { meta, r1, r2, pruned ->
        ['full', 'pruned'].collect { arm -> tuple(meta, r1, r2, pruned, arm) }
    }, resolved.map { it.references }, params.db_version)
    METAUQ_VERIFY_REFERENCE_MAP(V1_PRUNED_COMPETITIVE_MAP.out.abundance, params.db_version)
    branches = V1_PRUNED_COMPETITIVE_MAP.out.abundance.branch { meta, arm, profile, sources ->
        full: arm == 'full'
        pruned: true
    }
    pairedProfiles = branches.full.map { meta, arm, profile, sources -> tuple(meta, profile) }
        .join(branches.pruned.map { meta, arm, profile, sources -> tuple(meta, profile) },
            failOnMismatch: true, failOnDuplicate: true)
        .join(METAUQ_PRUNE_DECOYS.out.pruned_table, failOnMismatch: true, failOnDuplicate: true)
    def truth = params.reference_truth ? file(params.reference_truth, checkIfExists: true) :
        file("${projectDir}/nextflow/modules/metauq/NO_FEATURES")
    METAUQ_COMPARE_REFERENCES(pairedProfiles, truth, params.db_version)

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

    def cohortMeta = [id: 'catalog', sample: 'cohort', source: 'catalog', domain: 'prokaryote']
    events = inputs.short_reads.mix(inputs.sra, inputs.long_reads, inputs.contigs_bam, inputs.genomes)
        .map { entry -> autoStatus(entry[0], 'input', 'validated') }
        .mix(
            candidates.empty.map { meta, step, state, genome -> autoStatus(meta, step, state) },
            binned.map { meta, directory -> autoStatus(meta, 'binner', 'finished',
                meta.source == 'contigs_bam' ? 'quickbin' : lrBinner) },
            eukBins.empty.map { meta, step, state, genome -> autoStatus(meta, 'euk_binning', state, 'remag') },
            eukBins.bin.map { meta, step, state, genome -> autoStatus(meta, 'euk_binning', 'produced', 'remag') },
            AUTO_GUNC.out.report.map { report -> autoStatus(cohortMeta, 'chimera', 'produced', report.name) },
            AUTO_GTDB_TK.out.reports.map { reports -> autoStatus(cohortMeta, 'taxonomy', 'produced', reports.name) },
            routed.map { meta, genome -> autoStatus(meta, 'domain', meta.domain == 'undetermined' ? 'unresolved' : 'routed', meta.evidence) },
            scored.map { meta, genome, passed, scores -> autoStatus(meta, 'checkm2',
                passed ? 'passed_threshold' : 'below_quality_gate', "completeness=${scores[0]};contamination=${scores[1]}") },
            representatives.map { meta, genome -> autoStatus(meta, 'catalog', 'representative', genome.name) },
            abundances.map { meta, table -> autoStatus(meta, 'abundance',
                table.withReader { reader -> reader.readLine(); reader.readLine() != null } ? 'produced' : 'no_passing_mags', table.name) },
            inputs.contigs_bam.mix(inputs.genomes)
                .map { entry -> autoStatus(entry[0], 'abundance', 'missing_reads') },
            V1_GENOMAD_CLASSIFY.out.status.map { meta, status -> autoStatus(meta, 'virome', status.readLines()[1], status.name) },
            V1_CHECKV_QUALITY.out.checkv_quality.map { meta, report -> autoStatus(meta, 'checkv', 'produced', report.name) },
            inputs.genomes.filter { analyses.contains('virome') }
                .map { entry -> autoStatus(entry[0], 'virome', 'requires_sample_contigs') },
            METAUQ_COMPARE_REFERENCES.out.summary.map { meta, table -> autoStatus(meta, 'comparison', 'produced', table.name) },
            inputs.long_reads.mix(inputs.contigs_bam, inputs.genomes).filter { analyses.contains('compare') }
                .map { entry -> autoStatus(entry[0], 'comparison', 'requires_paired_short_reads') },
            inputs.contigs_bam.mix(inputs.genomes).filter { analyses.contains('community') }
                .map { entry -> autoStatus(entry[0], 'community', 'missing_reads') },
            communityEvents,
            AUTO_BAKTA_MAG.out.annotation.map { meta, gff, tsv -> autoStatus(meta, 'bakta', 'produced', "${meta.id}.gff3") },
            AUTO_BACTERIAL_EGGNOG.out.annotation.map { meta, report -> autoStatus(meta, 'mag_plugin_eggnog', 'produced', report.name) },
            AUTO_DBCAN.out.annotation.map { meta, report -> autoStatus(meta, 'mag_plugin_cazy', 'produced', report.name) },
            AUTO_KOFAM.out.annotation.map { meta, report -> autoStatus(meta, 'mag_plugin_kofam', 'produced', report.name) },
            AUTO_CARVEME_MAG.out.model.map { meta, xml -> autoStatus(meta, 'gem', 'produced', xml.name) },
            eukScored.map { id, meta, genome, quality, doGenes, doFunc -> autoStatus(meta, 'eukcc', 'produced', quality.name) },
            eukScored.filter { id, meta, genome, quality, doGenes, doFunc -> !doGenes && analyses.contains('annotation') }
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
