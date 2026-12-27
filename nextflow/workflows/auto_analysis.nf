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
include { V1_SAMTOOLS_SORT_INDEX as AUTO_EXTERNAL_SORT; V1_SAMTOOLS_SORT_INDEX as AUTO_SE_SORT } from './v1_reference_stack'
include { V1_METABAT2_BIN as AUTO_EXTERNAL_METABAT2 } from '../modules/sota_modules'
include { V1_SKANI_TRIANGLE as AUTO_FUNGAL_SKANI; V1_DEREP_NRMAG_SKANI as AUTO_FUNGAL_DEREP } from '../modules/cohort_nrmag'
include { AUTO_STAGE_MAG as AUTO_STAGE_FUNGAL_MAG; AUTO_CATALOG_INPUT as AUTO_FUNGAL_INPUT; AUTO_COMBINE_CATALOGS } from '../modules/auto_analysis'
include { fungalQuality } from '../modules/fungal_quality'
include { V1_MEGAHIT_COASSEMBLE; V1_SKANI_TRIANGLE; V1_DEREP_NRMAG_SKANI; V1_QUANTIFY_NRMAG_MATRIX } from '../modules/cohort_nrmag'
include {
    V1_CHECKV_QUALITY
    V1_MICOM_COMMUNITY_FBA
    V1_HOSTILE_DEHOST
    V1_COMEBIN_BIN
    V1_BINETTE_REFINE
    V1_INSTRAIN_COPTR_STRAINS
    V1_METAPHLAN4_ORTHOGONAL
    V1_PANAROO_PANGENOME
} from '../modules/pro_modules'
include {
    METAUQ_PREFLIGHT_GUARD
    METAUQ_PRUNE_DECOYS
    METAUQ_FORECAST_RECOVERY
    METAUQ_SUMMARIZE_PATHWAYS
    METAUQ_CALIBRATE_PATHWAYS
    METAUQ_COMPARE_REFERENCES
    METAUQ_VERIFY_REFERENCE_MAP
    METAUQ_AUDIT
    METAUQ_EXPORT
} from '../modules/metauq/metauq_modules'
include {
    V1_METASPADES_ASSEMBLE
    V1_PYPOLCA_POLISH
    V1_METABAT2_BIN
    V1_VAMB_BIN
    V1_DASTOOL_REFINE
    V1_BINETTE_ENSEMBLE_REFINE
    V1_EXTRACT_BORDERLINE_BIN_READS
    V1_SPADES_REASSEMBLE_BINS
    V1_SELECT_REASSEMBLED_BINS
    V1_SINGLEM_PROFILE
    V1_SINGLEM_APPRAISE
    V1_HUMANN_PROFILE
    V1_KRAKEN2_PROFILE
    V1_FASTP_SE
    V1_MEGAHIT_SE_ASSEMBLE
    V1_CONTIG_MAP_STROBEALIGN_SE
    V1_SYLPH_PROFILE_SE
    V1_SINGLEM_PROFILE_SE
    AUTO_QUANTIFY_SE
    AUTO_HYBRID_PYPOLCA
    V1_VRHYME_VIRAL_BIN
    V1_PHAMB_VIRAL_BIN
} from '../modules/sota_modules'
include { METAUQ_LONGREAD_MAP as AUTO_HIFI_MAP; METAUQ_LONGREAD_MAP as AUTO_ONT_MAP } from '../modules/longread'
include { METAUQ_SEMIBIN_LONGREAD } from '../modules/longread'
include { AUTO_GUNC; AUTO_GTDB_TK; AUTO_REMAG; AUTO_LORBIN; AUTO_DBCAN; AUTO_KOFAM } from '../modules/auto_catalog'
include { METAUQ_QUICKBIN; METAUQ_EUKCC } from '../modules/optional_analysis'
include { ASSEMBLE_LONG_READS as AUTO_HIFI_ASSEMBLY; ASSEMBLE_LONG_READS as AUTO_ONT_ASSEMBLY } from './optional_analysis'

include {
    AUTO_LONG_QC
    AUTO_CLASSIFY_MAG
    AUTO_CHECKM2_MAG
    AUTO_CHECKM2_BATCH
    AUTO_CONTIG2BIN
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
    def identifiers = rows.collect { row ->
        def sample = row.sample_id?.toString()?.trim()
        def library = row.library_id?.toString()?.trim()
        def single = row.parent_library_id?.toString()?.trim()
        def multiple = row.parent_library_ids?.toString()?.trim()
        if (single && multiple) error "[INPUT ERROR] Choose parent_library_id or parent_library_ids in each row."
        def parents = single ? [single] : (multiple ? multiple.split(';', -1).collect { it.trim() } : [])
        def valid = /[A-Za-z0-9][A-Za-z0-9._-]{0,79}/
        if (!(sample ==~ valid) || (library && !(library ==~ valid)) ||
            parents.any { !(it ==~ valid) } || (parents as Set).size() != parents.size()) {
            error "[INPUT ERROR] Invalid sample, library, or parent identifier in row '${row.sample_id}'."
        }
        [sample: sample, library: library, parents: parents]
    }
    identifiers.groupBy { it.sample.toLowerCase(Locale.ROOT) }.each { key, entries ->
        if (entries.collect { it.sample }.unique().size() != 1 ||
            (entries.size() > 1 && entries.any { !it.library })) {
            error "[INPUT ERROR] Invalid or duplicate sample ID '${key}'. Supply a distinct library_id on every repeated sample row."
        }
        def graph = entries.findAll { it.library }.collectEntries { [(it.library): it.parents] }
        entries.each { entry ->
            if (entry.parents && (!entry.library || !graph.keySet().containsAll(entry.parents))) {
                error "[INPUT ERROR] Unknown parent library for sample '${entry.sample}'."
            }
        }
        def resolved = [] as Set
        (0..graph.size()).any {
            def ready = graph.findAll { id, parents -> !resolved.contains(id) && resolved.containsAll(parents) }.keySet()
            resolved.addAll(ready)
            ready.isEmpty()
        }
        if (resolved.size() != graph.size()) error "[INPUT ERROR] Cyclic library lineage for '${key}'."
    }
    return rows.withIndex().collect { row, index ->
        def input = identifiers[index]
        def id = input.library ? "${input.sample}__${input.library}".toString() : input.sample
        if (!seen.add(id.toLowerCase(Locale.ROOT))) {
            error "[INPUT ERROR] Invalid or duplicate sample ID '${id}'."
        }
        def selected = ['fastq_1', 'fastq_2', 'single_reads', 'fastq_se', 'long_reads', 'accession', 'genome', 'bins_dir', 'contigs', 'bam', 'viral_contigs'].findAll { row[it]?.toString()?.trim() }
        def selectedSet = selected as Set
        def domain = (row.domain?.toString()?.trim() ?: defaultDomain).toLowerCase(Locale.ROOT)
        def declaredFungus = domain in ['fungi', 'fungus']
        if (domain in ['fungi', 'fungus', 'eukarya']) {
            domain = 'eukaryote'
        }
        if (!(domain in ['auto', 'bacteria', 'archaea', 'eukaryote', 'virus'])) {
            error "[INPUT ERROR] Invalid domain '${domain}' for '${id}'. Use auto, bacteria, archaea, eukaryote or virus."
        }
        def meta = [id: id, sample: input.sample, domain: domain, input_id: id]
        if (input.library) meta.library_id = input.library
        if (input.parents) meta.parent_library_ids = input.parents.join(';')
        if (input.parents.size() == 1) meta.parent_library_id = input.parents.first()
        if (declaredFungus) meta.declared_fungus = true
        if (row.group_id?.trim()) {
            def group = row.group_id.trim()
            if (!(group ==~ /[A-Za-z0-9][A-Za-z0-9._-]{0,79}/)) {
                error "[INPUT ERROR] Invalid group_id '${group}' for '${id}'."
            }
            meta = meta + [group: group]
        }
        def fqSeRaw = row.single_reads?.toString()?.trim() ?: row.fastq_se?.toString()?.trim()
        if (selectedSet.containsAll(['fastq_1', 'fastq_2', 'long_reads'] as Set)) {
            def r1 = autoInputFile(base, row.fastq_1.trim(), "R1 for ${id}", /(?i).+\.(fq|fastq)(\.gz)?$/)
            def r2 = autoInputFile(base, row.fastq_2.trim(), "R2 for ${id}", /(?i).+\.(fq|fastq)(\.gz)?$/)
            def reads = autoInputFile(base, row.long_reads.trim(), "Long reads for ${id}", /(?i).+\.(fq|fastq)(\.gz)?$/)
            def declared = row.read_type?.toString()?.trim()?.toLowerCase(Locale.ROOT)
            def platform = (declared in ['hifi', 'ont']) ? declared : autoFastqPlatform(reads)
            if (!(platform in ['hifi', 'ont'])) {
                error "[INPUT ERROR] Cannot assign a long-read platform to '${reads}'. Use --read_type hifi or ont, or set read_type in the sample sheet."
            }
            return tuple(meta + [source: 'hybrid', long_read_platform: platform], r1, r2, reads)
        }
        if (selectedSet == (['fastq_1', 'fastq_2'] as Set)) {
            def r1 = autoInputFile(base, row.fastq_1.trim(), "R1 for ${id}", /(?i).+\.(fq|fastq)(\.gz)?$/)
            def r2 = autoInputFile(base, row.fastq_2.trim(), "R2 for ${id}", /(?i).+\.(fq|fastq)(\.gz)?$/)
            if (r1.toRealPath() == r2.toRealPath()) {
                error "[INPUT ERROR] '${id}' uses the same file for R1 and R2."
            }
            return tuple(meta + [source: 'short'], r1, r2)
        }
        if (fqSeRaw && (selectedSet == (['single_reads'] as Set) || selectedSet == (['fastq_se'] as Set))) {
            def se = autoInputFile(base, fqSeRaw, "Single-end reads for ${id}", /(?i).+\.(fq|fastq)(\.gz)?$/)
            return tuple(meta + [source: 'short_se'], se)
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
            def platform = declared ?: (defaultPlatform in ['hifi', 'ont'] ? defaultPlatform : autoFastqPlatform(reads))
            if (!(platform in ['hifi', 'ont'])) {
                error "[INPUT ERROR] Cannot assign a long-read platform to '${reads}'. Use --read_type hifi or ont, or set read_type in the sample sheet."
            }
            return tuple(meta + [source: platform], reads)
        }
        if (selected == ['genome']) {
            return tuple(meta + [source: 'genome', id: (id + '__input'), binning_source: 'supplied_genome'], autoInputFile(base, row.genome.trim(), "Genome for ${id}", /(?i).+\.(fa|fna|fasta)(\.gz)?$/))
        }
        if (selected == ['bins_dir']) {
            def dir = base.resolve(row.bins_dir.trim()).normalize()
            if (!dir.isDirectory()) {
                error "[INPUT ERROR] bins_dir for ${id} is not a directory: '${dir}'."
            }
            return tuple(meta + [source: 'bins_dir', binning_source: 'supplied_bins'], dir)
        }
        if (selected == ['viral_contigs']) {
            return tuple(meta + [source: 'viral_contigs'], autoInputFile(base, row.viral_contigs.trim(), "Viral contigs for ${id}", /(?i).+\.(fa|fna|fasta)(\.gz)?$/))
        }
        if (selected == ['contigs']) {
            return tuple(meta + [source: 'contigs_only', assembly_key: base.resolve(row.contigs.trim()).toRealPath().toUri().toASCIIString()],
                autoInputFile(base, row.contigs.trim(), "Contigs for ${id}", /(?i).+\.(fa|fna|fasta)(\.gz)?$/))
        }
        if (selectedSet == (['contigs', 'bam'] as Set)) {
            return tuple(meta + [source: 'contigs_bam', assembly_key: base.resolve(row.contigs.trim()).toRealPath().toUri().toASCIIString()],
                autoInputFile(base, row.contigs.trim(), "Contigs for ${id}", /(?i).+\.(fa|fna|fasta)(\.gz)?$/),
                autoInputFile(base, row.bam.trim(), "Alignment for ${id}", /(?i).+\.bam$/))
        }
        error "[INPUT ERROR] '${id}' requires one of: paired FASTQ, single_reads, one accession, long_reads, hybrid, genome, bins_dir, contigs(+bam), or viral_contigs."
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
    def coreAuto = ['annotation', 'gem', 'community', 'virome', 'compare', 'taxonomy', 'chimera', 'euk_binning']
    def extendedAuto = ['forecast', 'pathways', 'strains', 'pangenome', 'singlem', 'humann', 'kraken2', 'audit', 'export']
    def choices = coreAuto + extendedAuto
    def selection = value.toString().split(',', -1).collect { it.trim().toLowerCase(Locale.ROOT) }
    if (selection == ['all']) {
        selection = ['annotation', 'gem', 'community', 'virome', 'compare', 'taxonomy', 'chimera', 'euk_binning',
                     'forecast', 'pathways', 'strains', 'pangenome', 'audit', 'export']
    } else if (selection == ['none']) {
        selection = []
    } else if (!selection.every { it in choices } || (selection as Set).size() != selection.size()) {
        error "[CONFIG ERROR] --auto_analyses takes all, none, or a comma-separated selection of ${choices.join(',')}."
    }
    if (selection.contains('community')) {
        selection = selection + 'gem'
    }
    if (selection.contains('pathways')) {
        selection = selection + 'annotation'
    }
    if (selection.contains('pangenome')) {
        selection = selection + 'annotation'
    }
    if (compare) {
        selection = selection + 'compare'
    }
    return selection as Set
}

def autoDirectoryOptional(root, configured, relative, marker) {
    def path = configured ? file(configured) : root?.resolve(relative)
    if (path?.isDirectory() && !path.resolve(marker).exists()) {
        def nested = path.toRealPath().listFiles().findAll { it.isDirectory() && it.resolve(marker).exists() }
        if (nested.size() == 1) {
            path = nested.first()
        }
    }
    return (path?.isDirectory() && path.resolve(marker).exists()) ? path : null
}

def autoHumannDbProblem(db) {
    def chocoDir = db.resolve('chocophlan')
    def choco = chocoDir.isDirectory() ? chocoDir.toRealPath().listFiles() : []
    if (choco.any { it.name.startsWith('SGB') && it.name.contains('_pangenome') && it.name.contains('.fna') }) {
        return 'HUMAnN 4 SGB files are incompatible with humann:3.9 (requires v201901_v31)'
    }
    if (!choco.any { it.name.contains('v201901_v31.ffn') && it.isFile() && it.size() > 0 }) {
        return 'Missing ChocoPhlAn v201901_v31 database'
    }
    def uniref = db.resolve('uniref')
    if (!uniref.isDirectory() || !uniref.toRealPath().listFiles()?.any { it.name.contains('201901') && it.name.endsWith('.dmnd') && it.isFile() && it.size() > 0 }) {
        return 'Missing HUMAnN 3 UniRef DIAMOND index'
    }
    def markers = db.resolve('metaphlan')
    if (markers.exists() || java.nio.file.Files.isSymbolicLink(markers)) {
        def idx = markers.isDirectory() ? markers.toRealPath().listFiles()?.findAll { it.name.startsWith('mpa_') && it.name.endsWith('.pkl') } : []
        if (idx?.size() != 1 || !idx[0].isFile() || !idx[0].size()) return 'Expected one local MetaPhlAn index'
        if (!(idx[0].name.startsWith('mpa_v3') || idx[0].name.startsWith('mpa_vJun23_'))) {
            return 'HUMAnN 3.9 needs MetaPhlAn v3 or vJun23'
        }
        def parts = ['1', '2', '3', '4', 'rev.1', 'rev.2']
        if (!['bt2l', 'bt2'].any { ext -> parts.every { part ->
            def piece = markers.resolve(idx[0].baseName + '.' + part + '.' + ext)
            piece.isFile() && piece.size() > 0
        } }) return 'Incomplete local MetaPhlAn Bowtie 2 index'
    }
    return null
}

def autoDatabaseOptional(root, configured, relative, marker) {
    def path = configured ? file(configured) : root?.resolve(relative)
    if (!path || (marker ? !path.resolve(marker).isFile() : !path.isFile())) {
        return null
    }
    return path
}

def resolveAutoDir(dbRoot, configured, relative, marker, label, required, skipMissing, noDb) {
    if (!required) return noDb
    if (skipMissing && !workflow.stubRun) {
        return autoDirectoryOptional(dbRoot, configured, relative, marker) ?: noDb
    }
    return autoDirectory(dbRoot, configured, relative, marker, label)
}

def resolveAutoDb(dbRoot, configured, relative, marker, label, required, skipMissing, noDb) {
    if (!required) return noDb
    if (skipMissing && !workflow.stubRun) {
        return autoDatabaseOptional(dbRoot, configured, relative, marker) ?: noDb
    }
    return autoDatabase(dbRoot, configured, relative, marker, label)
}

def autoDirectory(root, configured, relative, marker, label) {
    def path = configured ? file(configured) : root?.resolve(relative)
    if (path?.isDirectory() && !path.resolve(marker).exists()) {
        def nested = path.toRealPath().listFiles().findAll { it.isDirectory() && it.resolve(marker).exists() }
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

def autoCheckM2(root, skipMissing = false, noDb = null) {
    def path = params.checkm2_db ? file(params.checkm2_db) : root?.resolve('checkm2_db')
    if (path?.isDirectory()) {
        def direct = path.resolve('uniref100.KO.1.dmnd')
        path = direct.isFile() ? direct : path.resolve('CheckM2_database/uniref100.KO.1.dmnd')
    }
    if (skipMissing && !workflow.stubRun) {
        return autoDatabaseOptional(root, path, 'checkm2_db/uniref100.KO.1.dmnd', null) ?: noDb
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
        def id = "${meta.input_id ?: meta.id}__${prefix}${(index + 1).toString().padLeft(5, '0')}".toString()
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
    [meta.sample, meta.id, meta.source, meta.domain, step, state, detail, workflow.stubRun ? 'stub' : 'real', meta.library_id ?: '', meta.parent_library_id ?: '', meta.parent_library_ids ?: ''].join('\t')
}

def autoShortRoute() {
    def qc = params.skip_qc.toString() != 'true'
    def assembly = params.assembly_mode.toString()
    def vamb = params.enable_vamb.toString() == 'true'
    def metabat2 = params.enable_metabat2.toString() == 'true'
    def comebin = params.enable_bin_refine.toString() == 'true'
    def refiner = !(vamb || metabat2 || comebin) ? null :
        (params.bin_refiner == 'dastool' ? 'V1_DASTOOL_REFINE' :
            (vamb || metabat2 ? 'V1_BINETTE_ENSEMBLE_REFINE' : 'V1_BINETTE_REFINE'))
    def host = params.skip_host_removal.toString() == 'true' ? null :
        (params.dehoster == 'hostile' ? 'V1_HOSTILE_DEHOST' :
            (params.host_index ? 'V1_MINIMAP2_DEHOST' : null))
    return [
        fastqc: qc && params.enable_fastqc.toString() == 'true',
        trim: qc && params.skip_fastp.toString() != 'true',
        host: host,
        assembly_mode: assembly,
        assembler: assembly != 'single' ? 'V1_MEGAHIT_COASSEMBLE' :
            (params.sr_assembler == 'metaspades' ? 'V1_METASPADES_ASSEMBLE' : 'V1_MEGAHIT_ASSEMBLE'),
        vamb: vamb,
        metabat2: metabat2,
        comebin: comebin,
        refiner: refiner,
    ]
}

def coreInputPlan(records, request) {
    if (records.any { it[0].source == 'sra' }) {
        error '[PLAN ERROR] Download accessions before freezing a plan so every read file can be identified.'
    }
    def fungal = params.fungal_catalog.toString() == 'true'
    if ((request.analyses - (fungal ? ['euk_binning'] : [])) || request.plugins || params.manifest ||
        params.enable_singlem.toString() == 'true' ||
        params.enable_export.toString() == 'true' || params.cohort_summary.toString() == 'true') {
        error '[PLAN ERROR] The frozen core plan supports core routing and the optional fungal catalogue. Other analyses, plugins and cohort manifests use the direct run command.'
    }
    if (params.assembly_mode != 'single' && params.sr_assembler != 'megahit') {
        error '[PLAN ERROR] Grouped and cohort coassembly require MEGAHIT.'
    }
    def route = request.shortRoute
    def sources = records.collect { it[0].source } as Set
    def shortReads = sources.contains('short')
    def platforms = ['hifi', 'ont'].findAll { sources.contains(it) }
    def stages = []
    if (shortReads) {
        if (route.fastqc) stages.add('V1_FASTQC')
        if (route.trim) stages.add('V1_FASTP_TRIM')
        if (route.fastqc || route.trim) stages.add('V1_MULTIQC')
        if (route.host) stages.add(route.host)
        stages.addAll([route.assembler, 'V1_CONTIG_MAP_STROBEALIGN', 'V1_SAMTOOLS_SORT_INDEX', 'V1_SEMIBIN2_BIN'])
        if (route.vamb) stages.add('V1_VAMB_BIN')
        if (route.metabat2) stages.add('V1_METABAT2_BIN')
        if (route.comebin) stages.add('V1_COMEBIN_BIN')
        if (route.refiner) stages.add(route.refiner)
    }
    if (platforms) {
        stages.add('AUTO_LONG_QC')
        def assemblers = [myloasm:'METAUQ_MYLOASM', flye:'METAUQ_FLYE', metamdbg:'METAUQ_METAMDBG', hifiasm_meta:'METAUQ_HIFIASM_META']
        platforms.each { platform ->
            def assembler = request.assembler ?: (platform == 'ont' ? 'flye' : 'metamdbg')
            stages.add(assemblers[assembler])
            stages.add(platform == 'ont' ? 'AUTO_ONT_MAP' : 'AUTO_HIFI_MAP')
        }
        if (params.lr_polisher == 'racon') stages.addAll(['METAUQ_RACON_OVERLAPS', 'METAUQ_RACON_POLISH'])
        if (!(request.lrBinner in ['semibin2','quickbin'])) error '[PLAN ERROR] Frozen long-read plans support quickbin or semibin2.'
        stages.add(request.lrBinner == 'quickbin' ? 'METAUQ_QUICKBIN' : 'METAUQ_SEMIBIN_LONGREAD')
    }
    if (sources.contains('contigs_bam')) {
        stages.add('METAUQ_QUICKBIN')
        if (fungal && route.metabat2 && records.any { it[0].source == 'contigs_bam' && it[0].domain in ['auto','eukaryote'] }) {
            stages.addAll(['AUTO_EXTERNAL_SORT','AUTO_EXTERNAL_METABAT2'])
        }
    }
    def domains = records.collect { it[0].domain } as Set
    def infer = domains.contains('auto') || (fungal && records.any { it[0].domain == 'eukaryote' && it[0].source != 'genome' })
    def prok = infer || domains.contains('bacteria') || domains.contains('archaea')
    def euk = infer || domains.contains('eukaryote')
    def conditional = [:]
    if (infer) conditional['AUTO_CLASSIFY_MAG'] = 'a candidate MAG has no declared domain'
    if (prok) {
        conditional['AUTO_CHECKM2_BATCH'] = 'a prokaryotic candidate MAG is available'
        conditional['AUTO_STAGE_MAG'] = 'a candidate MAG passes the quality gate'
    }
    if (euk) conditional['METAUQ_EUKCC'] = 'a eukaryotic candidate MAG is available'
    stages.addAll(conditional.keySet())
    stages.addAll(['AUTO_CATALOG_INPUT', 'V1_SKANI_TRIANGLE', 'V1_DEREP_NRMAG_SKANI'])
    if (fungal) {
        if (records.any { it[0].source != 'genome' && it[0].domain in ['auto', 'eukaryote'] }) stages.add('AUTO_REMAG')
        conditional['AUTO_STAGE_FUNGAL_MAG'] = 'a fungal candidate passes the EukCC quality gate'
        stages.addAll(['AUTO_STAGE_FUNGAL_MAG', 'AUTO_FUNGAL_INPUT', 'AUTO_FUNGAL_SKANI', 'AUTO_FUNGAL_DEREP', 'AUTO_COMBINE_CATALOGS'])
    }
    if (shortReads) stages.add('V1_QUANTIFY_NRMAG_MATRIX')
    if (platforms) stages.add('AUTO_QUANTIFY_LONG')

    def rootPath = params.auto_db_root ?: System.getenv('METAVERITY_DB_ROOT') ?: System.getenv('METAUQ_DB_ROOT')
    def root = rootPath ? file(rootPath) : null
    def noDb = file("${projectDir}/nextflow/modules/metauq/NO_FEATURES")
    def checkm = prok || route.comebin ? autoCheckM2(root) : noDb
    def eukcc = resolveAutoDb(root, params.eukcc_db, 'eukcc_db', 'db_base/db_info.json', 'EukCC 2 database',
        euk, params.skip_missing_dbs.toString() == 'true', noDb)
    def dependencies = []
    if (checkm != noDb) dependencies.add(checkm.toString())
    if (eukcc != noDb && eukcc.resolve('db_base/db_info.json').isFile()) {
        dependencies.add(eukcc.resolve('db_base/db_info.json').toString())
    }
    if (route.host == 'V1_MINIMAP2_DEHOST') dependencies.add(file(params.host_index, checkIfExists: true).toString())

    def fields = [short: ['fastq_1','fastq_2'], ont: ['long_reads'], hifi: ['long_reads'], contigs_bam: ['contigs','bam'], genome: ['genome']]
    def samples = records.collect { record ->
        def meta = record[0]
        def sample = [sample_id: meta.sample, domain: meta.declared_fungus ? 'fungi' : meta.domain]
        fields[meta.source].eachWithIndex { key, idx ->
            def path = record[idx+1]
            if (path.toUri().scheme != 'file') error '[PLAN ERROR] A frozen input requires local or shared storage.'
            sample[key] = path.toString()
        }
        if (meta.source in ['hifi','ont']) sample.read_type = meta.source
        if (meta.group) sample.group_id = meta.group
        if (meta.library_id) sample.library_id = meta.library_id
        if (meta.parent_library_id) sample.parent_library_id = meta.parent_library_id
        else if (meta.parent_library_ids) sample.parent_library_ids = meta.parent_library_ids
        sample
    }.sort { a, b -> a.sample_id <=> b.sample_id ?: (a.library_id ?: '') <=> (b.library_id ?: '') }
    def settings = route + [
        db_version: params.db_version,
        derep_ani: params.derep_ani,
        derep_af: params.derep_af,
        mag_min_completeness: params.mag_min_completeness,
        mag_max_contamination: params.mag_max_contamination,
        coverm_min_covered_fraction: params.coverm_min_covered_fraction,
        semibin_environment: params.semibin_environment,
        fastp_q: params.fastp_q,
        fastp_min_len: params.fastp_min_len,
        save_clean_reads: params.save_clean_reads,
    ]
    if (route.metabat2) settings += [metabat2_min_contig_len: Math.max(1500, params.min_contig_len as int), metabat2_seed: params.metabat2_seed]
    if (platforms) settings += [lr_assembler: request.assembler, lr_binner: request.lrBinner, lr_polisher: params.lr_polisher,
        lr_min_length: params.auto_lr_min_length, lr_min_quality: params.auto_lr_min_quality]
    if (fungal) settings += [fungal_min_completeness: params.fungal_min_completeness, fungal_max_contamination: params.fungal_max_contamination]
    return [samples: samples, stages: stages.unique(), conditional_stages: conditional, settings: settings,
        dependencies: dependencies.sort(), nextflow_version: nextflow.version.toString()]
}

def autoInputPlan(records, request) {
    def analyses = request.analyses
    def plugins = request.plugins
    def binner = request.lrBinner
    def route = request.shortRoute
    def polishStage = params.lr_polisher == 'racon' ? '>Racon' : (params.lr_polisher == 'pypolca' ? '>PyPOLCA' : '')
    def srAsm = params.sr_assembler == 'metaspades' ? 'metaSPAdes' : 'MEGAHIT'
    def binners = ['SemiBin2']
    if (route.vamb) binners.add('VAMB')
    if (route.metabat2) binners.add('MetaBAT2')
    if (route.comebin) binners.add('COMEBin')
    def shortBinning = binners.join('+') +
        (route.refiner == 'V1_DASTOOL_REFINE' ? '>DAS Tool' : (route.refiner ? '>Binette' : ''))
    def shortAssembly = params.assembly_mode == 'single' ? srAsm : 'MEGAHIT coassembly'
    def shortSteps = [route.trim ? 'fastp' : null, shortAssembly, 'strobealign', shortBinning].findAll().join('>')
    def routes = [
        short: shortSteps,
        short_se: "fastp-SE>MEGAHIT-SE>strobealign-SE>${shortBinning}",
        sra: "SRA Toolkit>${shortSteps}",
        hifi: "Chopper>${request.assembler ?: 'metaMDBG'}${polishStage}>minimap2>${binner}",
        ont: "Chopper>${request.assembler ?: 'Flye'}${polishStage}>minimap2>${binner}",
        hybrid: "fastp+Chopper>${request.assembler ?: 'Flye'}>PyPOLCA>minimap2>${binner}",
        contigs_bam: 'QuickBin',
        contigs_only: 'contigs_qc/virome',
        bins_dir: 'supplied_bins>quality>catalog',
        viral_contigs: 'CheckV/host',
        genome: 'genome quality'
    ]
    def header = 'sample_id\tinput_type\tdomain\troute\tapplicable_analyses\tmag_plugins\tinput_id\tlibrary_id\tparent_library_ids'
    def lines = records.collect { entry ->
        def meta = entry[0]
        def hasShort = meta.source in ['short', 'short_se', 'sra', 'hybrid']
        def hasReads = meta.source in ['short', 'short_se', 'sra', 'hifi', 'ont', 'hybrid']
        def canHaveBacteria = meta.domain in ['auto', 'bacteria']
        def conditions = [
            compare: meta.source in ['short', 'sra'],
            forecast: hasShort,
            community: hasReads,
            virome: !(meta.source in ['genome', 'bins_dir']),
            euk_binning: !(meta.source in ['genome', 'bins_dir', 'contigs_only', 'viral_contigs']) && meta.domain in ['auto', 'eukaryote'],
            gem: canHaveBacteria && meta.source != 'viral_contigs',
            taxonomy: meta.domain != 'eukaryote' && meta.source != 'viral_contigs',
            chimera: meta.domain != 'eukaryote' && meta.source != 'viral_contigs'
        ]
        def applicable = analyses.findAll { step -> !conditions.containsKey(step) || conditions[step] }
        [meta.sample, meta.source, meta.domain, routes[meta.source],
            applicable.sort().join(',') ?: '-', canHaveBacteria ? (plugins.join(',') ?: '-') : '-',
            meta.input_id, meta.library_id ?: '', meta.parent_library_ids ?: ''].join('\t')
    }
    return ([header] + lines).join('\n')
}

def autoRequest() {
    if ([params.input, params.sra, params.sra_list, params.core_plan_input].count { it } != 1) {
        error '[CONFIG ERROR] Auto analysis needs exactly one of --input, --sra, or --sra_list.'
    }
    def analyses = autoAnalysisSelection(params.auto_analyses, params.compare_references.toString() == 'true')
    if (params.fungal_catalog.toString() == 'true') analyses.add('euk_binning')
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
    if (params.metabat2_seed != null && (!(params.metabat2_seed.toString() ==~ /[0-9]+/) ||
        params.metabat2_seed.toString().toBigInteger() > 4294967295L)) error '[CONFIG ERROR] MetaBAT2 seed must be an unsigned 32-bit integer.'
    def lrBinner = params.auto_lr_binner.toString()
    if (!(lrBinner in ['quickbin', 'semibin2', 'lorbin', 'ensemble'])) {
        error '[CONFIG ERROR] --auto_lr_binner accepts quickbin, semibin2, lorbin or ensemble.'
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
    [params.mag_min_completeness, params.mag_max_contamination, params.fungal_min_completeness, params.fungal_max_contamination].each { value ->
        if (!value.toString().isBigDecimal() || value.toString().toBigDecimal() < 0 || value.toString().toBigDecimal() > 100) {
            error '[CONFIG ERROR] MAG completeness and contamination thresholds must be percentages between 0 and 100.'
        }
    }
    def inputSpec = params.input?.toString()
    def inputPath = inputSpec && !(inputSpec =~ /[*?{\[]/) ? file(inputSpec) : null
    def defaultDomain = params.auto_domain.toString()
    def platform = params.read_type.toString().toLowerCase(Locale.ROOT)
    if (!(platform in ['short', 'single', 'hifi', 'ont', 'hybrid'])) {
        error "[CONFIG ERROR] --read_type accepts short, single, hifi, ont, or hybrid."
    }
    def roleOpt = params.input_role?.toString()?.toLowerCase(Locale.ROOT)
    if (roleOpt && !(roleOpt in ['genome', 'contigs', 'bins'])) {
        error "[CONFIG ERROR] --input_role accepts genome, contigs, or bins."
    }

    def saved = params.core_plan_input ?
        new groovy.json.JsonSlurper().parse(file(params.core_plan_input, checkIfExists: true).toFile()) : null
    def rows
    if (saved) {
        rows = Channel.value(autoSamples(saved.samples, file('.'), defaultDomain, platform))
    } else if (params.bam) {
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
        } else if (roleOpt == 'bins' && inputPath?.isDirectory()) {
            def fastaRe = /(?i).+\.(fa|fna|fasta)(\.gz)?$/
            def hasTop = assemblies.any { it.name ==~ fastaRe }
            def subBins = inputPath.listFiles().findAll { sub ->
                sub.isDirectory() && sub.listFiles()?.any { f -> f.isFile() && f.size() > 0 && f.name ==~ fastaRe }
            }.sort { it.name }
            if (!hasTop && subBins) {
                rows = Channel.value(autoSamples(subBins.collect { sub ->
                    [sample_id: sub.name, bins_dir: sub.toString()]
                }, base, defaultDomain, platform))
            } else {
                rows = Channel.value(autoSamples([[sample_id: inputPath.name, bins_dir: inputPath.toString()]], base, defaultDomain, platform))
            }
        } else {
            def field = roleOpt == 'contigs' ? 'contigs' : 'genome'
            rows = Channel.value(autoSamples(assemblies.collect {
                [sample_id: autoGenomeName(it.name), (field): it.toString()]
            }, base, defaultDomain, platform))
        }
    } else if (inputPath.isFile() && inputPath.name ==~ /(?i).+\.csv$/) {
        rows = Channel.of(inputPath).splitCsv(header: true, strip: true, quote: '"').toList()
            .map { records -> autoSamples(records, inputPath.parent, defaultDomain, platform) }
    } else {
        def isFq = inputPath.name ==~ /(?i).+\.(fq|fastq)(\.gz)?$/
        def field = isFq ? (platform == 'single' ? 'single_reads' : 'long_reads') : (roleOpt == 'contigs' ? 'contigs' : 'genome')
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
    def request = [rows: rows, analyses: analyses, plugins: plugins, lrBinner: lrBinner,
        assembler: assembler, shortRoute: autoShortRoute()]
    if (saved) {
        request.rows = rows.map { records ->
            def actual = coreInputPlan(records, request)
            if (actual.any { key, value -> saved[key] != value }) {
                error '[PLAN ERROR] The effective workflow differs from this plan. Create a new plan before running.'
            }
            records
        }
    }
    return request
}

workflow AUTO_PLAN {
    def request = autoRequest()
    if (params.core_plan_output) {
        request.rows.map { records -> coreInputPlan(records, request) }.subscribe { plan ->
            file(params.core_plan_output).text = groovy.json.JsonOutput.toJson(plan) + '\n'
        }
    } else {
        request.rows.view { records -> autoInputPlan(records, request) }
    }
}

workflow AUTO_ANALYSIS {
    main:
    def request = autoRequest()
    def analyses = request.analyses
    def plugins = request.plugins
    def lrBinner = request.lrBinner
    def shortRoute = request.shortRoute
    def rootPath = params.auto_db_root ?: System.getenv('METAVERITY_DB_ROOT') ?: System.getenv('METAUQ_DB_ROOT')
    def dbRoot = rootPath ? file(rootPath) : null

    resolved = request.rows.map { records ->
        def domains = records.collect { it[0].domain } as Set
        def unknown = domains.contains('auto') || (params.fungal_catalog.toString() == 'true' && records.any { it[0].domain == 'eukaryote' && it[0].source != 'genome' })
        def prok = unknown || domains.contains('bacteria') || domains.contains('archaea')
        def canHaveBacteria = unknown || domains.contains('bacteria')
        def bacteria = (analyses.contains('annotation') || plugins) && canHaveBacteria
        def euk = unknown || domains.contains('eukaryote')
        def noDb = file("${projectDir}/nextflow/modules/metauq/NO_FEATURES")
        def skipMissing = params.skip_missing_dbs.toString() == 'true'

        def eukProteinPath = params.metaeuk_proteins ? file(params.metaeuk_proteins) : dbRoot?.resolve('metaeuk_proteins.faa')
        def eggnogPath = params.eggnog_db ? file(params.eggnog_db) : dbRoot?.resolve('eggnog_db')
        if (euk && params.metaeuk_proteins && !eukProteinPath.isFile() && !workflow.stubRun && !skipMissing) {
            error "[CONFIG ERROR] MetaEuk reference protein FASTA is missing: '${eukProteinPath}'."
        }
        if ((euk || plugins.contains('eggnog')) && params.eggnog_db && (!eggnogPath.resolve('eggnog.db').isFile() || !eggnogPath.resolve('eggnog_proteins.dmnd').isFile()) && !workflow.stubRun && !skipMissing) {
            error "[CONFIG ERROR] eggNOG needs eggnog.db and eggnog_proteins.dmnd in '${eggnogPath}'."
        }
        def eukGenes = euk && analyses.contains('annotation') && (eukProteinPath?.isFile() || (workflow.stubRun && params.metaeuk_proteins))
        def eukFunctions = eukGenes &&
            ((eggnogPath?.resolve('eggnog.db')?.isFile() && eggnogPath?.resolve('eggnog_proteins.dmnd')?.isFile()) ||
            (workflow.stubRun && params.eggnog_db))
        def skipMagQc = params.skip_mag_qc.toString() == 'true'
        def refine = shortRoute.comebin && records.any { it[0].source in ['short', 'short_se', 'sra', 'hybrid'] }
        def checkm = ((prok && !skipMagQc) || refine) ? autoCheckM2(dbRoot, skipMissing, noDb) : noDb
        def taxonomyDb = resolveAutoDir(dbRoot, params.gtdbtk_db, 'gtdbtk_db', 'metadata/metadata.txt', 'GTDB-Tk R220 database', prok && analyses.contains('taxonomy'), skipMissing, noDb)
        if (taxonomyDb != noDb && !workflow.stubRun &&
            !taxonomyDb.resolve('metadata/metadata.txt').readLines().any { it.trim() ==~ /(?i)VERSION_DATA\s*=\s*r220/ }) {
            error '[CONFIG ERROR] GTDB-Tk 2.4.0 needs GTDB R220. Check VERSION_DATA in the database metadata.'
        }
        def chimeraDb = resolveAutoDb(dbRoot, params.gunc_db, 'gunc_db/gunc_db_progenomes2.1.dmnd', null, 'GUNC DIAMOND database', prok && analyses.contains('chimera'), skipMissing, noDb)
        if (lrBinner == 'lorbin' && workflow.containerEngine && !params.lorbin_container && !workflow.stubRun &&
            records.any { it[0].source in ['hifi', 'ont'] }) {
            error '[CONFIG ERROR] Set --lorbin_container to a LorBin 0.1.0 image built from containers/lorbin.Dockerfile.'
        }
        def bakta = resolveAutoDb(dbRoot, params.bakta_db, 'bakta_db', 'version.json', 'Bakta database', bacteria, skipMissing, noDb)
        def bacterialEggnog = resolveAutoDir(dbRoot, params.eggnog_db, 'eggnog_db', 'eggnog.db', 'eggNOG database', canHaveBacteria && plugins.contains('eggnog'), skipMissing, noDb)
        if (bacterialEggnog != noDb && !bacterialEggnog.resolve('eggnog_proteins.dmnd').isFile() && !workflow.stubRun) {
            if (skipMissing) { bacterialEggnog = noDb } else { error '[CONFIG ERROR] eggNOG needs eggnog_proteins.dmnd alongside eggnog.db.' }
        }
        def dbcan = resolveAutoDir(dbRoot, params.dbcan_db, 'dbcan_db', 'CAZy.dmnd', 'dbCAN 4.1 database', canHaveBacteria && plugins.contains('cazy'), skipMissing, noDb)
        def kofam = resolveAutoDir(dbRoot, params.kofam_db, 'kofam_db', 'ko_list', 'KofamScan database', canHaveBacteria && plugins.contains('kofam'), skipMissing, noDb)
        if (kofam != noDb && !kofam.resolve('profiles').isDirectory() && !workflow.stubRun) {
            if (skipMissing) { kofam = noDb } else { error '[CONFIG ERROR] KofamScan needs profiles/ alongside ko_list.' }
        }
        def eukcc = resolveAutoDb(dbRoot, params.eukcc_db, 'eukcc_db', 'db_base/db_info.json', 'EukCC 2 database', euk, skipMissing, noDb)
        def hasShort = records.any { it[0].source in ['short', 'short_se', 'sra', 'hybrid'] }
        def hasReads = records.any { it[0].source in ['short', 'short_se', 'sra', 'hifi', 'ont', 'hybrid'] }
        def virome = analyses.contains('virome') && records.any { !(it[0].source in ['genome', 'bins_dir']) }
        def compare = analyses.contains('compare') && records.any { it[0].source in ['short', 'sra'] }
        def genomad = resolveAutoDir(dbRoot, params.genomad_db, 'genomad_db', 'version.txt', 'geNomad database', virome, skipMissing, noDb)
        def checkv = resolveAutoDir(dbRoot, params.checkv_db, 'checkv_db', 'genome_db', 'CheckV database', virome, skipMissing, noDb)
        def sylph = compare ? resolveAutoDb(dbRoot, params.sylph_db, 'gtdb-r220-c200-dbv1.syldb', null, 'Sylph database', true, skipMissing, noDb) :
            ((analyses.contains('forecast') && hasShort) ? (autoDatabaseOptional(dbRoot, params.sylph_db, 'gtdb-r220-c200-dbv1.syldb', null) ?: noDb) : noDb)
        def referenceList = resolveAutoDb(dbRoot, params.reference_candidates, 'reference_accessions.txt', null, 'reference candidate list', compare, skipMissing, noDb)
        def references = compare ? (params.ref_genome_dir ? file(params.ref_genome_dir) : dbRoot?.resolve('ref_genomes')) : noDb
        if (compare && !references?.isDirectory() && !workflow.stubRun && !skipMissing) {
            error '[CONFIG ERROR] Reference comparison needs --ref_genome_dir or ref_genomes/ under METAUQ_DB_ROOT.'
        }
        def singlemDb = autoDirectoryOptional(dbRoot, params.singlem_db, 'singlem_db', 'CONTENTS.json') ?: noDb
        if (singlemDb != noDb && singlemDb.resolve('payload_directory/CONTENTS.json').isFile()) {
            singlemDb = singlemDb.resolve('payload_directory')
        }
        def humannDb = autoDirectoryOptional(dbRoot, params.humann_db, 'humann_db', 'chocophlan') ?: noDb
        if (humannDb != noDb && !workflow.stubRun && analyses.contains('humann')) {
            def problem = autoHumannDbProblem(humannDb)
            if (problem) {
                log.warn "[DB VERSION] ${problem}. Skipping V1_HUMANN_PROFILE."
                humannDb = noDb
            }
        }
        def kraken2Db = autoDirectoryOptional(dbRoot, params.kraken2_db, 'kraken2_db', 'hash.k2d') ?: noDb
        if (!workflow.stubRun && kraken2Db != noDb && analyses.contains('kraken2')) {
            if (!['hash.k2d', 'opts.k2d', 'taxo.k2d'].every { name ->
                def part = kraken2Db.resolve(name)
                part.isFile() && part.size() > 0
            }) {
                log.warn '[DB VERSION] Incomplete Kraken2 index. Skipping V1_KRAKEN2_PROFILE.'
                kraken2Db = noDb
            }
        }
        def medium = noDb
        if (analyses.contains('community') && hasReads) {
            def defaultMedium = file("${projectDir}/assets/default_micom_medium.tsv")
            medium = autoDatabaseOptional(dbRoot, params.micom_medium, 'micom_medium.tsv', null) ?: noDb
            if (medium == noDb) {
                if (!workflow.stubRun && defaultMedium.isFile()) {
                    medium = defaultMedium
                } else {
                    medium = resolveAutoDb(dbRoot, params.micom_medium, 'micom_medium.tsv', null, 'MICOM medium TSV', true, skipMissing, noDb)
                }
            }
            if (medium != noDb && !workflow.stubRun && !medium.withReader { reader ->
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
                singlemDb: singlemDb, humannDb: humannDb, kraken2Db: kraken2Db,
                prok: prok, bacteria: bacteria,
                metaeuk: eukProteinPath?.exists() ? eukProteinPath : noDb,
                eggnog: eggnogPath?.exists() ? eggnogPath : noDb]
    }

    def noFeatFile = file("${projectDir}/nextflow/modules/metauq/NO_FEATURES")
    def manifestFile = params.manifest ? file(params.manifest, checkIfExists: true) : noFeatFile
    def ssFile = (params.input && params.input.toString().endsWith('.csv')) ? file(params.input) : noFeatFile
    if (params.manifest) {
        METAUQ_PREFLIGHT_GUARD(manifestFile, ssFile)
        gatedRecords = resolved.combine(METAUQ_PREFLIGHT_GUARD.out.guard_ok).flatMap { info, _ok -> info.records }
    } else {
        gatedRecords = resolved.flatMap { it.records }
    }

    libraryLineage = gatedRecords.map { entry ->
        def meta = entry[0]
        [meta.input_id, meta.sample, meta.library_id ?: '', meta.parent_library_ids ?: '', meta.source].join('\t')
    }.collectFile(name: 'input_libraries.tsv', storeDir: "${params.outdir}/auto",
        seed: 'input_id\tsample_id\tlibrary_id\tparent_library_ids\tinput_type', sort: true, newLine: true)
    inputs = gatedRecords.branch { entry ->
        short_reads: entry[0].source == 'short'
        short_se: entry[0].source == 'short_se'
        sra: entry[0].source == 'sra'
        hybrid: entry[0].source == 'hybrid'
        long_reads: entry[0].source in ['hifi', 'ont']
        contigs_bam: entry[0].source == 'contigs_bam'
        contigs_only: entry[0].source == 'contigs_only'
        bins_dir: entry[0].source == 'bins_dir'
        viral_contigs: entry[0].source == 'viral_contigs'
        genomes: true
    }
    V1_SRA_FETCH(inputs.sra.map { meta, accession -> accession })
    fromSra = inputs.sra.map { meta, accession -> tuple(accession, meta) }
        .join(V1_SRA_FETCH.out.reads.map { meta, r1, r2 -> tuple(meta.id, r1, r2) }, failOnMismatch: true, failOnDuplicate: true)
        .map { accession, meta, r1, r2 -> tuple(meta, r1, r2) }
    hybridShortIn = inputs.hybrid.map { meta, r1, r2, lr -> tuple(meta + [hybrid_short: true], r1, r2) }
    rawShort = inputs.short_reads.mix(fromSra, hybridShortIn)
    def fastQc = shortRoute.fastqc
    def trim = shortRoute.trim
    qcFiles = Channel.empty()
    if (fastQc) {
        V1_FASTQC(rawShort)
        qcFiles = V1_FASTQC.out.zip.flatMap { meta, files -> files }
    }
    trimmedShort = rawShort
    if (trim) {
        V1_FASTP_TRIM(rawShort)
        trimmedShort = V1_FASTP_TRIM.out.trimmed_reads
        qcFiles = qcFiles.mix(V1_FASTP_TRIM.out.qc_reports.map { meta, report -> report })
    }
    trimmedSe = inputs.short_se
    if (trim) {
        V1_FASTP_SE(inputs.short_se)
        trimmedSe = V1_FASTP_SE.out.trimmed_reads
        qcFiles = qcFiles.mix(V1_FASTP_SE.out.qc_reports.map { meta, report -> report })
    }
    if (fastQc || trim) {
        V1_MULTIQC(qcFiles.collect())
    }
    if (shortRoute.host == 'V1_HOSTILE_DEHOST') {
        V1_HOSTILE_DEHOST(trimmedShort)
        cleanShort = V1_HOSTILE_DEHOST.out.clean_reads
    } else if (shortRoute.host == 'V1_MINIMAP2_DEHOST') {
        V1_MINIMAP2_DEHOST(trimmedShort, file(params.host_index, checkIfExists: true))
        cleanShort = V1_MINIMAP2_DEHOST.out.clean_reads
    } else {
        cleanShort = trimmedShort
    }
    cleanSe = trimmedSe

    singlemDbCh = resolved.flatMap { info -> (workflow.stubRun || info.singlemDb.name != 'NO_FEATURES') ? [info.singlemDb] : [] }
    humannDbCh  = resolved.flatMap { info -> (workflow.stubRun || info.humannDb.name != 'NO_FEATURES') ? [info.humannDb] : [] }
    kraken2DbCh = resolved.flatMap { info -> (workflow.stubRun || info.kraken2Db.name != 'NO_FEATURES') ? [info.kraken2Db] : [] }
    chimeraDbCh = resolved.flatMap { info -> (workflow.stubRun || info.chimeraDb.name != 'NO_FEATURES') ? [info.chimeraDb] : [] }
    taxonomyDbCh = resolved.flatMap { info -> (workflow.stubRun || info.taxonomyDb.name != 'NO_FEATURES') ? [info.taxonomyDb] : [] }
    baktaDbCh = resolved.flatMap { info -> (workflow.stubRun || info.bakta.name != 'NO_FEATURES') ? [info.bakta] : [] }
    eggnogBacDbCh = resolved.flatMap { info -> (workflow.stubRun || info.bacterialEggnog.name != 'NO_FEATURES') ? [info.bacterialEggnog] : [] }
    dbcanDbCh = resolved.flatMap { info -> (workflow.stubRun || info.dbcan.name != 'NO_FEATURES') ? [info.dbcan] : [] }
    kofamDbCh = resolved.flatMap { info -> (workflow.stubRun || info.kofam.name != 'NO_FEATURES') ? [info.kofam] : [] }

    // Read-based community representation & orthogonal profilers (PE + SE)
    if (analyses.contains('singlem') || params.enable_singlem.toString() == 'true') {
        smPe = cleanShort.combine(singlemDbCh)
        V1_SINGLEM_PROFILE(smPe.map { meta, r1, r2, db -> tuple(meta, r1, r2) }, smPe.map { meta, r1, r2, db -> db })
        smSe = cleanSe.combine(singlemDbCh)
        V1_SINGLEM_PROFILE_SE(smSe.map { meta, r1, db -> tuple(meta, r1) }, smSe.map { meta, r1, db -> db })
    }
    if (analyses.contains('humann')) {
        hmPe = cleanShort.combine(humannDbCh)
        V1_HUMANN_PROFILE(hmPe.map { meta, r1, r2, db -> tuple(meta, r1, r2) }, hmPe.map { meta, r1, r2, db -> db })
    }
    if (analyses.contains('kraken2')) {
        krPe = cleanShort.combine(kraken2DbCh)
        V1_KRAKEN2_PROFILE(krPe.map { meta, r1, r2, db -> tuple(meta, r1, r2) }, krPe.map { meta, r1, r2, db -> db })
    }

    nonHybridShort = cleanShort.filter { meta, r1, r2 -> meta.source in ['short', 'sra'] }
    hybridCleanShort = cleanShort.filter { meta, r1, r2 -> meta.source == 'hybrid' }

    if (shortRoute.assembly_mode == 'single') {
        if (shortRoute.assembler == 'V1_METASPADES_ASSEMBLE') {
            V1_METASPADES_ASSEMBLE(nonHybridShort)
            peContigs = V1_METASPADES_ASSEMBLE.out.contigs
        } else {
            V1_MEGAHIT_ASSEMBLE(nonHybridShort)
            peContigs = V1_MEGAHIT_ASSEMBLE.out.contigs
        }
        peMapping = peContigs.join(nonHybridShort, failOnMismatch: true, failOnDuplicate: true)
    } else {
        readsByGroup = nonHybridShort.map { meta, r1, r2 ->
            tuple(shortRoute.assembly_mode == 'coassembly' ? 'cohort_coasm' : meta.group, meta, r1, r2)
        }
        V1_MEGAHIT_COASSEMBLE(readsByGroup.map { group, meta, r1, r2 -> tuple(group, r1, r2) }.groupTuple())
        peMapping = V1_MEGAHIT_COASSEMBLE.out.contigs.map { meta, contigs -> tuple(meta.id, contigs) }
            .combine(readsByGroup, by: 0)
            .map { group, contigs, meta, r1, r2 -> tuple(meta, contigs, r1, r2) }
        peContigs = peMapping.map { meta, contigs, r1, r2 -> tuple(meta, contigs) }
    }
    V1_CONTIG_MAP_STROBEALIGN(peMapping)
    V1_SAMTOOLS_SORT_INDEX(V1_CONTIG_MAP_STROBEALIGN.out.sam)
    peAlignments = peContigs.join(
        V1_SAMTOOLS_SORT_INDEX.out.bam, failOnMismatch: true, failOnDuplicate: true)

    V1_MEGAHIT_SE_ASSEMBLE(cleanSe)
    seContigs = V1_MEGAHIT_SE_ASSEMBLE.out.contigs
    V1_CONTIG_MAP_STROBEALIGN_SE(seContigs.join(cleanSe, failOnMismatch: true, failOnDuplicate: true))
    AUTO_SE_SORT(V1_CONTIG_MAP_STROBEALIGN_SE.out.sam)
    seAlignments = seContigs.join(AUTO_SE_SORT.out.bam, failOnMismatch: true, failOnDuplicate: true)

    shortContigs = peContigs.mix(seContigs)
    shortAlignments = peAlignments.mix(seAlignments)
    checkmRefineDbCh = resolved.flatMap { info -> (workflow.stubRun || info.checkm.name != 'NO_FEATURES') ? [info.checkm] : [] }
    noCheckmRefineCh = resolved.flatMap { info -> (!workflow.stubRun && info.checkm.name == 'NO_FEATURES') ? [true] : [] }
    V1_SEMIBIN2_BIN(shortAlignments)
    def useVamb = shortRoute.vamb
    def useMetabat2 = shortRoute.metabat2
    if (useVamb) { V1_VAMB_BIN(shortAlignments) }
    if (useMetabat2) { V1_METABAT2_BIN(shortAlignments) }

    shortBinStream = V1_SEMIBIN2_BIN.out.bin_dir
    if (useVamb) { shortBinStream = shortBinStream.mix(V1_VAMB_BIN.out.bin_dir) }
    if (useMetabat2) { shortBinStream = shortBinStream.mix(V1_METABAT2_BIN.out.bin_dir) }

    if (shortRoute.comebin) {
        V1_COMEBIN_BIN(shortAlignments)
        if (shortRoute.refiner == 'V1_DASTOOL_REFINE') {
            V1_DASTOOL_REFINE(shortContigs.join(shortBinStream.mix(V1_COMEBIN_BIN.out.bin_dir).groupTuple(), failOnMismatch: true, failOnDuplicate: true))
            shortBins = V1_DASTOOL_REFINE.out.bin_dir
        } else if (shortRoute.refiner == 'V1_BINETTE_ENSEMBLE_REFINE') {
            binEns = shortContigs.join(shortBinStream.mix(V1_COMEBIN_BIN.out.bin_dir).groupTuple(), failOnMismatch: true, failOnDuplicate: true)
                .combine(checkmRefineDbCh)
            V1_BINETTE_ENSEMBLE_REFINE(binEns.map { m, c, dirs, db -> tuple(m, c, dirs) }, binEns.map { m, c, dirs, db -> db })
            shortBins = V1_BINETTE_ENSEMBLE_REFINE.out.bin_dir
                .mix(V1_SEMIBIN2_BIN.out.bin_dir.combine(noCheckmRefineCh).map { m, d, _ok -> tuple(m, d) })
        } else {
            refPaired = shortContigs
                .join(V1_SEMIBIN2_BIN.out.bin_dir, failOnMismatch: true, failOnDuplicate: true)
                .join(V1_COMEBIN_BIN.out.bin_dir, failOnMismatch: true, failOnDuplicate: true)
                .combine(checkmRefineDbCh)
            V1_BINETTE_REFINE(refPaired.map { m, c, b1, b2, db -> tuple(m, c, b1, b2) }, refPaired.map { m, c, b1, b2, db -> db })
            shortBins = V1_BINETTE_REFINE.out.bin_dir
                .mix(V1_SEMIBIN2_BIN.out.bin_dir.combine(noCheckmRefineCh).map { m, d, _ok -> tuple(m, d) })
        }
    } else if (useVamb || useMetabat2) {
        if (shortRoute.refiner == 'V1_DASTOOL_REFINE') {
            V1_DASTOOL_REFINE(shortContigs.join(shortBinStream.groupTuple(), failOnMismatch: true, failOnDuplicate: true))
            shortBins = V1_DASTOOL_REFINE.out.bin_dir
        } else {
            binEnsShort = shortContigs.join(shortBinStream.groupTuple(), failOnMismatch: true, failOnDuplicate: true)
                .combine(checkmRefineDbCh)
            V1_BINETTE_ENSEMBLE_REFINE(binEnsShort.map { m, c, dirs, db -> tuple(m, c, dirs) }, binEnsShort.map { m, c, dirs, db -> db })
            shortBins = V1_BINETTE_ENSEMBLE_REFINE.out.bin_dir
                .mix(V1_SEMIBIN2_BIN.out.bin_dir.combine(noCheckmRefineCh).map { m, d, _ok -> tuple(m, d) })
        }
    } else {
        shortBins = V1_SEMIBIN2_BIN.out.bin_dir
    }

    hybridLongIn = inputs.hybrid.map { meta, r1, r2, lr -> tuple(meta + [is_hybrid: true, source: meta.long_read_platform], lr) }
    allLongIn = inputs.long_reads.mix(hybridLongIn)
    AUTO_LONG_QC(allLongIn)
    longReads = AUTO_LONG_QC.out.reads.branch { meta, reads ->
        hifi: meta.source == 'hifi'
        ont: true
    }
    hifi = longReads.hifi.map { meta, reads -> tuple(meta.id, reads) }
    ont = longReads.ont.map { meta, reads -> tuple(meta.id, reads) }
    AUTO_HIFI_ASSEMBLY(hifi, 'hifi', request.assembler ?: 'metamdbg', params.lr_hifiasm_bloom_bits)
    AUTO_ONT_ASSEMBLY(ont, 'ont', request.assembler ?: 'flye', params.lr_hifiasm_bloom_bits)
    rawLongAsm = AUTO_HIFI_ASSEMBLY.out.contigs.mix(AUTO_ONT_ASSEMBLY.out.contigs)
    rawLongAsmByMeta = rawLongAsm
        .join(allLongIn.map { meta, reads -> tuple(meta.id, meta) }, failOnMismatch: true, failOnDuplicate: true)
        .branch { id, contigs, meta ->
            hybrid: meta.is_hybrid == true
            pure_long: true
        }
    AUTO_HYBRID_PYPOLCA(
        rawLongAsmByMeta.hybrid.map { id, contigs, meta -> tuple(id, meta, contigs) }
            .join(hybridCleanShort.map { meta, r1, r2 -> tuple(meta.id, r1, r2) }, failOnMismatch: true, failOnDuplicate: true)
            .map { id, meta, contigs, r1, r2 -> tuple(meta, contigs, r1, r2) }
    )
    longAssemblies = rawLongAsmByMeta.pure_long.map { id, contigs, meta -> tuple(id, contigs) }
        .mix(AUTO_HYBRID_PYPOLCA.out.contigs.map { meta, contigs -> tuple(meta.id, contigs) })
    longAsmSplit = longAssemblies
        .join(allLongIn.map { meta, reads -> tuple(meta.id, meta.source) }, failOnMismatch: true, failOnDuplicate: true)
        .branch { id, contigs, plat ->
            hifi: plat == 'hifi'
            ont: true
        }
    AUTO_HIFI_MAP(longAsmSplit.hifi.map { id, contigs, plat -> tuple(id, contigs) }.join(hifi, failOnMismatch: true, failOnDuplicate: true), 'hifi')
    AUTO_ONT_MAP(longAsmSplit.ont.map { id, contigs, plat -> tuple(id, contigs) }.join(ont, failOnMismatch: true, failOnDuplicate: true), 'ont')

    longAlignments = longAssemblies
        .join(AUTO_HIFI_MAP.out.alignments.mix(AUTO_ONT_MAP.out.alignments), failOnMismatch: true, failOnDuplicate: true)
    existingAlignments = inputs.contigs_bam.map { meta, contigs, bam -> tuple(meta.id, contigs, bam) }
    def lrEnsemble = lrBinner == 'ensemble'
    quickAlignments = (lrBinner == 'quickbin' || lrEnsemble)
        ? existingAlignments.mix(longAlignments.map { id, contigs, bam, bai -> tuple(id, contigs, bam) })
        : existingAlignments
    METAUQ_QUICKBIN(quickAlignments)
    METAUQ_SEMIBIN_LONGREAD(longAlignments.filter { lrBinner == 'semibin2' || lrEnsemble })
    AUTO_LORBIN(longAlignments.filter { lrBinner == 'lorbin' || (lrEnsemble && params.lorbin_container) })
    binMeta = inputs.contigs_bam.mix(allLongIn).map { entry -> tuple(entry[0].id, entry[0]) }

    if (lrEnsemble) {
        lrAllDirs = METAUQ_QUICKBIN.out.by_sample.join(longAssemblies.map { id, c -> tuple(id, true) }, failOnDuplicate: true)
            .map { id, d, _flag -> tuple(id, d) }
            .mix(METAUQ_SEMIBIN_LONGREAD.out.by_sample, AUTO_LORBIN.out.by_sample)
            .groupTuple()
        lrRefineIn = binMeta.join(longAssemblies, failOnMismatch: true, failOnDuplicate: true)
            .join(lrAllDirs, failOnMismatch: true, failOnDuplicate: true)
            .map { id, meta, contigs, dirs -> tuple(meta, contigs, dirs) }
        if (params.bin_refiner == 'dastool') {
            V1_DASTOOL_REFINE(lrRefineIn)
            lrRefined = V1_DASTOOL_REFINE.out.bin_dir
        } else {
            lrBinEns = lrRefineIn.combine(checkmRefineDbCh)
            V1_BINETTE_ENSEMBLE_REFINE(lrBinEns.map { m, c, dirs, db -> tuple(m, c, dirs) }, lrBinEns.map { m, c, dirs, db -> db })
            lrRefined = V1_BINETTE_ENSEMBLE_REFINE.out.bin_dir
        }
        binned = METAUQ_QUICKBIN.out.by_sample
            .join(inputs.contigs_bam.map { meta, contigs, bam -> tuple(meta.id, meta) }, failOnDuplicate: true)
            .map { id, directory, meta -> tuple(meta, directory) }
            .mix(lrRefined)
    } else {
        binned = binMeta.join(METAUQ_QUICKBIN.out.by_sample.mix(
            METAUQ_SEMIBIN_LONGREAD.out.by_sample, AUTO_LORBIN.out.by_sample),
            failOnMismatch: true, failOnDuplicate: true)
            .map { id, meta, directory -> tuple(meta, directory) }
    }

    eukAlignments = shortAlignments.map { meta, contigs, bam, bai -> tuple(meta, contigs, bam) }
        .mix(inputs.contigs_bam, longAlignments.join(allLongIn.map { meta, reads -> tuple(meta.id, meta) },
            failOnMismatch: true, failOnDuplicate: true)
            .map { id, contigs, bam, bai, meta -> tuple(meta, contigs, bam) })
        .filter { meta, contigs, bam -> analyses.contains('euk_binning') && meta.domain in ['auto', 'eukaryote'] }
    AUTO_REMAG(eukAlignments)
    eukBins = AUTO_REMAG.out.bins.flatMap { meta, directory ->
        autoBinned(meta + [domain: 'eukaryote', binning_source: 'remag'], directory, 'euk')
    }.branch { meta, step, state, genome ->
        bin: step == 'candidate'
        empty: true
    }

    def fungalMode = params.fungal_catalog.toString() == 'true'
    def ordinaryShort = shortRoute.refiner ?: 'V1_SEMIBIN2_BIN'
    ordinaryBins = shortBins.map { meta, directory -> tuple(meta + [binning_source: ordinaryShort], directory) }
        .mix(binned.map { meta, directory -> tuple(meta + [binning_source: meta.source == 'contigs_bam' ? 'quickbin' : lrBinner], directory) })
    candidates = ordinaryBins.flatMap { meta, directory -> autoBinned(meta, directory) }
        .branch { meta, step, state, genome ->
            bin: step == 'candidate'
            empty: true
        }
    extraEuk = Channel.empty()
    if (fungalMode && shortRoute.refiner) {
        extraEuk = V1_SEMIBIN2_BIN.out.bin_dir.map { meta, directory -> tuple(meta, directory, 'semibin2') }
        if (useMetabat2) extraEuk = extraEuk.mix(V1_METABAT2_BIN.out.bin_dir.map { meta, d -> tuple(meta, d, 'metabat2') })
        if (useVamb) extraEuk = extraEuk.mix(V1_VAMB_BIN.out.bin_dir.map { meta, d -> tuple(meta, d, 'vamb') })
        if (shortRoute.comebin) extraEuk = extraEuk.mix(V1_COMEBIN_BIN.out.bin_dir.map { meta, d -> tuple(meta, d, 'comebin') })
        extraEuk = extraEuk.filter { meta, directory, binner -> meta.domain in ['auto', 'eukaryote'] }
            .flatMap { meta, directory, binner -> autoBinned(meta + [binning_source: binner, euk_only: true], directory, binner) }
            .filter { meta, step, state, genome -> step == 'candidate' }
            .map { meta, step, state, genome -> tuple(meta, genome) }
    }
    if (fungalMode && useMetabat2) {
        external = inputs.contigs_bam.filter { meta, contigs, bam -> meta.domain in ['auto','eukaryote'] }
        AUTO_EXTERNAL_SORT(external.map { meta, contigs, bam -> tuple(meta, bam) })
        externalSorted = external.map { meta, contigs, bam -> tuple(meta, contigs) }
            .join(AUTO_EXTERNAL_SORT.out.bam, failOnMismatch: true, failOnDuplicate: true)
        AUTO_EXTERNAL_METABAT2(externalSorted)
        extraEuk = extraEuk.mix(AUTO_EXTERNAL_METABAT2.out.bin_dir.flatMap { meta, directory ->
            autoBinned(meta + [binning_source: 'metabat2', euk_only: true], directory, 'metabat2')
        }.filter { meta, step, state, genome -> step == 'candidate' }
         .map { meta, step, state, genome -> tuple(meta, genome) })
    }
    suppliedBins = inputs.bins_dir.flatMap { meta, directory -> autoBinned(meta, directory) }
        .branch { meta, step, state, genome ->
            bin: step == 'candidate'
            empty: true
        }
    genomes = inputs.genomes.mix(
        candidates.bin.map { meta, step, state, genome -> tuple(meta, genome) },
        suppliedBins.bin.map { meta, step, state, genome -> tuple(meta, genome) },
        extraEuk
    )
        .branch { meta, genome ->
            infer: meta.domain == 'auto' || (fungalMode && meta.source != 'genome' && meta.domain == 'eukaryote')
            declared: true
        }
    AUTO_CLASSIFY_MAG(genomes.infer, file("${projectDir}/nextflow/modules/tiara_domain.py"))
    inferred = genomes.infer.join(AUTO_CLASSIFY_MAG.out.domain, failOnMismatch: true, failOnDuplicate: true)
        .map { meta, genome, report ->
            def row = report.readLines()[1].split('\t', -1)
            return tuple(meta + [domain: row[0], evidence: "tiara_bp_fraction=${row[1]}"], genome)
        }
    routed = inferred.mix(genomes.declared.map { meta, genome -> tuple(meta + [evidence: 'declared_domain'], genome) })
        .filter { meta, genome -> !meta.euk_only || meta.domain == 'eukaryote' }
        .filter { meta, genome -> fungalMode || !analyses.contains('euk_binning') || meta.domain != 'eukaryote' || meta.source == 'genome' }
        .mix(eukBins.bin.map { meta, step, state, genome -> tuple(meta + [evidence: 'remag_binning'], genome) })
    typed = routed.branch { meta, genome ->
        prok: meta.domain in ['bacteria', 'archaea']
        euk: meta.domain == 'eukaryote'
        unresolved: true
    }

    if (params.skip_mag_qc.toString() == 'true') {
        scored = typed.prok.map { meta, genome -> tuple(meta, genome, true, [100.0, 0.0]) }
        accepted = typed.prok.map { meta, genome -> tuple(meta, genome, [100.0, 0.0]) }
    } else {
        // Batch CheckM2 per sample to eliminate per-MAG container startup overhead
        prokBatched = typed.prok
            .map { meta, genome -> tuple(meta.input_id ?: meta.sample, tuple(meta.id, genome.name), genome) }
            .groupTuple()
        checkmInputs = prokBatched.combine(checkmRefineDbCh)
        AUTO_CHECKM2_BATCH(
            checkmInputs.map { sample_id, pairs, gs, db -> tuple(sample_id, pairs, gs) },
            checkmInputs.map { sample_id, pairs, gs, db -> db }
        )
        batchScores = AUTO_CHECKM2_BATCH.out.quality.flatMap { sample_id, report ->
            def lines = report.readLines().findAll { it.trim() }
            def cols = lines[0].split('\t', -1).toList()
            def iName = cols.indexOf('Name')
            def iComp = cols.indexOf('Completeness')
            def iCont = cols.indexOf('Contamination')
            lines.drop(1).collect { ln ->
                def vals = ln.split('\t', -1)
                tuple(vals[iName], [vals[iComp].toBigDecimal(), vals[iCont].toBigDecimal()])
            }
        }
        // Only expect scores for candidates that had a database. Keep the strict
        // join so a partial report from a real CheckM2 task still fails.
        scored = typed.prok.combine(checkmRefineDbCh)
            .map { meta, genome, db -> tuple(meta.id, meta, genome) }
            .join(batchScores, failOnMismatch: true, failOnDuplicate: true)
            .map { id, meta, genome, scores ->
                def passes = scores[0] >= params.mag_min_completeness.toString().toBigDecimal() &&
                    scores[1] <= params.mag_max_contamination.toString().toBigDecimal()
                return tuple(meta, genome, passes, scores)
            }

        accepted = scored.filter { meta, genome, passed, scores -> passed }
            .map { meta, genome, passed, scores -> tuple(meta, genome, scores) }
    }
    AUTO_STAGE_MAG(accepted)
    AUTO_CATALOG_INPUT(AUTO_STAGE_MAG.out.staged.map { genome, quality -> genome }.toList())
    catalogInput = AUTO_CATALOG_INPUT.out
    derepReceiptCh = Channel.empty()
    if (params.skip_mag_derep.toString() == 'true') {
        catalog = catalogInput
    } else {
        V1_SKANI_TRIANGLE(catalogInput)
        V1_DEREP_NRMAG_SKANI(catalogInput, V1_SKANI_TRIANGLE.out.pairs,
            AUTO_STAGE_MAG.out.staged.map { genome, quality -> quality }.toList())
        catalog = V1_DEREP_NRMAG_SKANI.out.nrmag_dir
        derepReceiptCh = V1_DEREP_NRMAG_SKANI.out.receipt
    }
    nonemptyCatalog = catalog.filter { directory -> directory.listFiles().any { it.name.endsWith('.fa') } }

    guncPaired = nonemptyCatalog.filter { analyses.contains('chimera') }.combine(chimeraDbCh)
    AUTO_GUNC(guncPaired.map { cat, db -> cat }, guncPaired.map { cat, db -> db })

    gtdbPaired = nonemptyCatalog.filter { analyses.contains('taxonomy') }.combine(taxonomyDbCh)
    AUTO_GTDB_TK(gtdbPaired.map { cat, db -> cat }, gtdbPaired.map { cat, db -> db })

    if (analyses.contains('singlem') || params.enable_singlem.toString() == 'true') {
        appraiseIn = V1_SINGLEM_PROFILE.out.profile.mix(V1_SINGLEM_PROFILE_SE.out.profile)
            .map { it[1] }.toList().filter { !it.isEmpty() }.map { [it] }
            .combine(nonemptyCatalog).combine(singlemDbCh)
        V1_SINGLEM_APPRAISE(
            appraiseIn.map { profs, cat, db -> profs },
            appraiseIn.map { profs, cat, db -> cat },
            appraiseIn.map { profs, cat, db -> db }
        )
    }
    representatives = catalog.flatMap { directory ->
        directory.listFiles().findAll { it.isFile() && it.name.endsWith('.fa') }
            .collect { tuple(it.baseName, it) }
    }.join(accepted.map { meta, genome, scores -> tuple(meta.id, meta) }, failOnDuplicate: true)
        .map { id, genome, meta -> tuple(meta, genome) }

    bacterialReps = representatives.filter { meta, genome -> meta.domain == 'bacteria' }
    baktaPaired = bacterialReps.filter { analyses.contains('annotation') || plugins }.combine(baktaDbCh)
    AUTO_BAKTA_MAG(baktaPaired.map { meta, genome, db -> tuple(meta, genome) }, baktaPaired.map { meta, genome, db -> db })
    if (analyses.contains('pangenome')) {
        V1_PANAROO_PANGENOME(AUTO_BAKTA_MAG.out.annotation.map { meta, gff, tsv -> gff }.toList().filter { !it.isEmpty() })
    }
    proteinSequences = AUTO_BAKTA_MAG.out.proteins.filter { meta, sequences -> sequences.size() > 0 }
    eggnogPaired = proteinSequences.filter { plugins.contains('eggnog') }.combine(eggnogBacDbCh)
    AUTO_BACTERIAL_EGGNOG(eggnogPaired.map { m, s, db -> tuple(m, s) }, eggnogPaired.map { m, s, db -> db })
    dbcanPaired = proteinSequences.filter { plugins.contains('cazy') }.combine(dbcanDbCh)
    AUTO_DBCAN(dbcanPaired.map { m, s, db -> tuple(m, s) }, dbcanPaired.map { m, s, db -> db })
    kofamPaired = proteinSequences.filter { plugins.contains('kofam') }.combine(kofamDbCh)
    AUTO_KOFAM(kofamPaired.map { m, s, db -> tuple(m, s) }, kofamPaired.map { m, s, db -> db })
    AUTO_CARVEME_MAG(bacterialReps.filter { analyses.contains('gem') })

    calibratedPathways = Channel.empty()
    if (analyses.contains('pathways') && plugins.contains('kofam')) {
        pwGrouped = AUTO_KOFAM.out.annotation.map { meta, rep -> tuple([id: 'cohort_pathways'], rep) }.groupTuple()
        METAUQ_SUMMARIZE_PATHWAYS(pwGrouped.map { meta, reps -> tuple(meta, reps, []) }, file("${projectDir}/src"))
        METAUQ_CALIBRATE_PATHWAYS(METAUQ_SUMMARIZE_PATHWAYS.out.pathways)
        calibratedPathways = METAUQ_CALIBRATE_PATHWAYS.out.pathways.map { it[1] }
    }

    eukInputs = typed.euk.combine(resolved.map { it.eukcc })
    eukQualityInput = eukInputs.filter { meta, genome, db -> workflow.stubRun || db.name != 'NO_FEATURES' }
        .map { meta, genome, db -> tuple(meta.id, genome) }
    METAUQ_EUKCC(eukQualityInput, resolved.map { it.eukcc })
    eukScored = typed.euk.map { meta, genome -> tuple(meta.id, meta, genome) }
        .join(METAUQ_EUKCC.out, failOnDuplicate: true)
        .combine(resolved.map { tuple(it.eukGenes, it.eukFunctions) })
    fungalEvents = Channel.empty()
    quantCatalog = catalog
    if (params.fungal_catalog.toString() == 'true') {
        fungalScores = eukScored.map { id, meta, genome, report, genes, functions ->
            def quality = fungalQuality(report, params.fungal_min_completeness, params.fungal_max_contamination)
            tuple(meta, genome, quality)
        }
        fungalEvents = fungalScores.map { meta, genome, quality ->
            autoStatus(meta, 'fungal_catalog_qc', quality.state,
                "source=${meta.binning_source};lineage=${quality.fungal ? 'EukCC_Fungi' : 'unconfirmed'};completeness=${quality.comp};contamination=${quality.cont}")
        }
        fungalAccepted = fungalScores.filter { meta, genome, quality -> quality.state == 'passed_threshold' }
            .map { meta, genome, quality -> tuple(meta, genome, [quality.comp, quality.cont]) }
        AUTO_STAGE_FUNGAL_MAG(fungalAccepted)
        AUTO_FUNGAL_INPUT(AUTO_STAGE_FUNGAL_MAG.out.staged.map { genome, quality -> genome }.toList())
        AUTO_FUNGAL_SKANI(AUTO_FUNGAL_INPUT.out)
        AUTO_FUNGAL_DEREP(AUTO_FUNGAL_INPUT.out, AUTO_FUNGAL_SKANI.out.pairs,
            AUTO_STAGE_FUNGAL_MAG.out.staged.map { genome, quality -> quality }.toList())
        candidateOrigins = accepted.mix(fungalAccepted).map { meta, genome, scores ->
            def key = meta.assembly_key ?: meta.input_id
            if (meta.source in ['short','sra'] && shortRoute.assembly_mode != 'single') {
                key = shortRoute.assembly_mode == 'coassembly' ? 'cohort' : "group:${meta.group}"
            } else if (!meta.assembly_key) {
                key = "input:${key}"
            }
            [meta.id, meta.input_id, key, meta.binning_source].join('\t')
        }.ifEmpty('').collectFile(name: 'catalogue_lineage.tsv', storeDir: "${params.outdir}/auto",
            seed: 'genome_id\tinput_id\tassembly_key\tbinning_source', sort: true, newLine: true)
        AUTO_COMBINE_CATALOGS(catalog, AUTO_FUNGAL_DEREP.out.nrmag_dir, candidateOrigins,
            file("${projectDir}/nextflow/modules/fungal_catalog.py"))
        quantCatalog = AUTO_COMBINE_CATALOGS.out.catalog.first()
        fungalReps = AUTO_FUNGAL_DEREP.out.nrmag_dir.flatMap { directory ->
            directory.listFiles().findAll { it.name.endsWith('.fa') }.collect { tuple(it.baseName, it) }
        }.join(fungalAccepted.map { meta, genome, scores -> tuple(meta.id, meta) }, failOnDuplicate: true)
        withheldEvents = AUTO_COMBINE_CATALOGS.out.withheld.splitCsv(header: true, sep: '\t')
            .map { row -> tuple(row.genome_id, row.reason) }
            .join(accepted.mix(fungalAccepted).map { meta, genome, scores -> tuple(meta.id, meta) }, failOnDuplicate: true)
            .map { id, reason, meta -> autoStatus(meta, 'quant_catalog', 'withheld', reason) }
        fungalEvents = fungalEvents.mix(withheldEvents, fungalReps.map { id, genome, meta ->
            autoStatus(meta, 'fungal_catalog', 'representative', genome.name)
        })
    }
    V1_QUANTIFY_NRMAG_MATRIX(nonHybridShort, quantCatalog)
    AUTO_QUANTIFY_SE(cleanSe, quantCatalog)
    AUTO_QUANTIFY_LONG(AUTO_LONG_QC.out.reads, quantCatalog)
    abundances = V1_QUANTIFY_NRMAG_MATRIX.out.abundance
        .mix(AUTO_QUANTIFY_SE.out.abundance, AUTO_QUANTIFY_LONG.out.abundance)
    communityEvents = Channel.empty()
    mediumDbCh = resolved.flatMap { info -> (workflow.stubRun || info.medium.name != 'NO_FEATURES') ? [info.medium] : [] }
    if (analyses.contains('community')) {
        micomIn = abundances.map { meta, tsv -> tsv }.toList().filter { !it.isEmpty() }.map { [it] }
            .combine(AUTO_CARVEME_MAG.out.model.map { meta, xml -> xml }.toList().filter { !it.isEmpty() }.map { [it] })
            .combine(mediumDbCh)
        V1_MICOM_COMMUNITY_FBA(
            micomIn.map { ab, gems, med -> ab },
            micomIn.map { ab, gems, med -> gems },
            micomIn.map { ab, gems, med -> med }
        )
        communityEvents = V1_MICOM_COMMUNITY_FBA.out.status.splitCsv(header: true, sep: '\t')
            .map { row -> autoStatus([id: row.sample_id, sample: row.sample_id, source: 'reads', domain: 'bacteria'],
                'community', row.status, "matched_relative_abundance_pct=${row.modeled_abundance_pct}") }
    }

    longContigs = longAssemblies
        .join(allLongIn.map { meta, reads -> tuple(meta.id, meta) }, failOnMismatch: true, failOnDuplicate: true)
        .map { id, contigs, meta -> tuple(meta, contigs) }
    viromeInput = shortContigs.mix(longContigs,
        inputs.contigs_bam.map { meta, contigs, bam -> tuple(meta, contigs) },
        inputs.contigs_only.map { meta, contigs -> tuple(meta, contigs) })
    genomadDbCh = resolved.flatMap { info -> (workflow.stubRun || info.genomad.name != 'NO_FEATURES') ? [info.genomad] : [] }
    checkvDbCh = resolved.flatMap { info -> (workflow.stubRun || info.checkv.name != 'NO_FEATURES') ? [info.checkv] : [] }
    genomadPaired = viromeInput.filter { analyses.contains('virome') }.combine(genomadDbCh)
    V1_GENOMAD_CLASSIFY(genomadPaired.map { m, c, db -> tuple(m, c) }, genomadPaired.map { m, c, db -> db })
    checkvPaired = V1_GENOMAD_CLASSIFY.out.virus_fasta.filter { meta, fasta -> fasta.size() > 0 }
        .mix(inputs.viral_contigs)
        .combine(checkvDbCh)
    V1_CHECKV_QUALITY(checkvPaired.map { m, fa, db -> tuple(m, fa) }, checkvPaired.map { m, fa, db -> db })

    if (params.enable_vrhyme.toString() == 'true' && analyses.contains('virome')) {
        vrhymeIn = V1_GENOMAD_CLASSIFY.out.virus_fasta.filter { meta, fasta -> fasta.size() > 0 }
            .map { meta, fasta -> tuple(meta.id, meta, fasta) }
            .join(
                shortAlignments.map { meta, contigs, bam, bai -> tuple(meta.id, bam, bai) }
                    .mix(longAlignments.map { id, contigs, bam, bai -> tuple(id, bam, bai) }),
                failOnDuplicate: true
            )
            .map { id, meta, fasta, bam, bai -> tuple(meta, fasta, bam, bai) }
        V1_VRHYME_VIRAL_BIN(vrhymeIn)
    }
    if (params.enable_phamb.toString() == 'true' && useVamb && analyses.contains('virome')) {
        phambIn = V1_VAMB_BIN.out.bin_dir.map { meta, d -> tuple(meta.id, meta, d) }
            .join(V1_GENOMAD_CLASSIFY.out.virus_summary.map { meta, s -> tuple(meta.id, s) }, failOnDuplicate: true)
            .join(shortContigs.map { meta, c -> tuple(meta.id, c) }, failOnDuplicate: true)
            .map { id, meta, d, s, c -> tuple(meta, d, s, c) }
        V1_PHAMB_VIRAL_BIN(phambIn)
    }
    if (analyses.contains('strains')) {
        AUTO_CONTIG2BIN(shortBins.mix(binned))
    }
        if (analyses.contains('strains')) {
        V1_INSTRAIN_COPTR_STRAINS(
            V1_SAMTOOLS_SORT_INDEX.out.bam
                .join(shortContigs.filter { meta, c -> meta.source in ['short', 'sra'] }, failOnMismatch: true, failOnDuplicate: true)
                .join(AUTO_CONTIG2BIN.out.contig2bin.filter { meta, tsv -> meta.source in ['short', 'sra'] },
                    failOnDuplicate: true)
        )
    }

    // Pre-assembly Sylph KO recovery forecast + optional paired reference pruning comparison
    sylphReads = nonHybridShort.filter { analyses.contains('compare') || analyses.contains('forecast') }
        .combine(resolved.map { it.sylph })
        .filter { meta, r1, r2, sylphDb -> sylphDb.name != 'NO_FEATURES' || workflow.stubRun }
    V1_SYLPH_PROFILE(
        sylphReads.map { meta, r1, r2, sylphDb -> tuple(meta, r1, r2) },
        resolved.map { it.sylph },
        params.db_version
    )
    sylphSeReads = cleanSe.filter { analyses.contains('compare') || analyses.contains('forecast') }
        .combine(resolved.map { it.sylph })
        .filter { meta, se, sylphDb -> sylphDb.name != 'NO_FEATURES' || workflow.stubRun }
    V1_SYLPH_PROFILE_SE(
        sylphSeReads.map { meta, se, sylphDb -> tuple(meta, se) },
        sylphSeReads.map { meta, se, sylphDb -> sylphDb }
    )
    METAUQ_FORECAST_RECOVERY(V1_SYLPH_PROFILE.out.profile.mix(V1_SYLPH_PROFILE_SE.out.profile))
    compareReady = resolved.flatMap { info ->
        (workflow.stubRun || (info.sylph.name != 'NO_FEATURES' && info.candidateList.name != 'NO_FEATURES' && info.references.name != 'NO_FEATURES')) ? [true] : []
    }
    METAUQ_PRUNE_DECOYS(
        V1_SYLPH_PROFILE.out.profile.filter { analyses.contains('compare') }
            .combine(compareReady)
            .combine(resolved.map { it.candidateList })
            .map { meta, profile, _ok, candidateFile -> tuple(meta, profile, candidateFile) }
    )
    mapInputs = nonHybridShort.filter { analyses.contains('compare') }
        .combine(compareReady)
        .map { meta, r1, r2, _ok -> tuple(meta, r1, r2) }
        .join(METAUQ_PRUNE_DECOYS.out.pruned_table, failOnMismatch: true, failOnDuplicate: true)
        .combine(resolved.map { it.references })
    V1_PRUNED_COMPETITIVE_MAP(mapInputs.flatMap { meta, r1, r2, pruned, refs ->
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
    truth = params.reference_truth ? file(params.reference_truth, checkIfExists: true) : noFeatFile
    METAUQ_COMPARE_REFERENCES(pairedProfiles, truth, params.db_version)

    AUTO_METAEUK_MAG(eukScored.filter { id, meta, genome, quality, doGenes, doFunc -> doGenes }
        .map { id, meta, genome, quality, doGenes, doFunc -> tuple(meta, genome) }, resolved.map { it.metaeuk })
    AUTO_EUK_FUNCTION(AUTO_METAEUK_MAG.out.genes.combine(resolved.map { it.eukFunctions })
        .filter { meta, proteins, headerMap, doFunc -> doFunc && proteins.size() > 0 }
        .map { meta, proteins, headerMap, doFunc -> tuple(meta, proteins) }, resolved.map { it.eggnog })

    if (analyses.contains('audit') || params.cohort_summary.toString() == 'true') {
        auditInputs = Channel.empty()
            .mix(METAUQ_FORECAST_RECOVERY.out.forecast.map { it[1] })
            .mix(METAUQ_PRUNE_DECOYS.out.pruned_table.map { it[1] })
            .mix(calibratedPathways)
            .mix(METAUQ_COMPARE_REFERENCES.out.json.map { it[1] })
            .mix(derepReceiptCh)
            .collect()
        METAUQ_AUDIT(auditInputs, manifestFile, ssFile)
    }
    if (analyses.contains('export') || params.enable_export.toString() == 'true') {
        exportProvenance = libraryLineage
        if (params.fungal_catalog.toString() == 'true') {
            exportProvenance = exportProvenance.mix(AUTO_COMBINE_CATALOGS.out.members)
        }
        abReady = abundances.map { meta, tsv -> tsv }.toList().filter { !it.isEmpty() }
        if (abReady) {
            METAUQ_EXPORT(
                abReady,
                AUTO_GTDB_TK.out.reports.mix(exportProvenance).collect(),
                manifestFile,
                params.manifest != null,
                file("${projectDir}/src")
            )
        }
    }

    cohortMeta = [id: 'catalog', sample: 'cohort', source: 'catalog', domain: 'prokaryote']
    vrhymeEvents = (params.enable_vrhyme.toString() == 'true' && analyses.contains('virome'))
        ? V1_VRHYME_VIRAL_BIN.out.status.map { meta, st -> autoStatus(meta, 'virome_vrhyme', st.readLines()[1].split('\t', -1)[-1], st.name) }
        : Channel.empty()
    phambEvents = (params.enable_phamb.toString() == 'true' && useVamb && analyses.contains('virome'))
        ? V1_PHAMB_VIRAL_BIN.out.status.map { meta, st -> autoStatus(meta, 'virome_phamb', st.readLines()[1].split('\t', -1)[-1], st.name) }
        : Channel.empty()
    events = inputs.short_reads.mix(inputs.short_se, inputs.sra, inputs.hybrid, inputs.long_reads, inputs.contigs_bam, inputs.contigs_only, inputs.bins_dir, inputs.viral_contigs, inputs.genomes)
        .map { entry -> autoStatus(entry[0], 'input', 'validated') }
        .mix(
            fungalEvents,
            eukInputs.filter { meta, genome, db -> !workflow.stubRun && db.name == 'NO_FEATURES' }
                .map { meta, genome, db -> autoStatus(meta, 'eukcc', 'missing_database') },
            resolved.flatMap { info ->
                def misses = []
                if (!workflow.stubRun) {
                    if (info.prok && info.checkm.name == 'NO_FEATURES' && params.skip_mag_qc.toString() != 'true') misses << autoStatus(cohortMeta, 'checkm2', 'missing_database')
                    if (info.taxonomyDb.name == 'NO_FEATURES' && analyses.contains('taxonomy')) misses << autoStatus(cohortMeta, 'taxonomy', 'missing_database')
                    if (info.chimeraDb.name == 'NO_FEATURES' && analyses.contains('chimera')) misses << autoStatus(cohortMeta, 'chimera', 'missing_database')
                    if (info.bacteria && info.bakta.name == 'NO_FEATURES' && (analyses.contains('annotation') || plugins)) misses << autoStatus(cohortMeta, 'bakta', 'missing_database')
                    if (info.genomad.name == 'NO_FEATURES' && analyses.contains('virome')) misses << autoStatus(cohortMeta, 'virome', 'missing_database')
                    if (info.checkv.name == 'NO_FEATURES' && analyses.contains('virome')) misses << autoStatus(cohortMeta, 'checkv', 'missing_database')
                }
                misses
            },
            candidates.empty.map { meta, step, state, genome -> autoStatus(meta, step, state) },
            suppliedBins.empty.map { meta, step, state, genome -> autoStatus(meta, 'bins_dir', state) },
            binned.map { meta, directory -> autoStatus(meta, 'binner', 'finished',
                meta.source == 'contigs_bam' ? 'quickbin' : lrBinner) },
            eukBins.empty.map { meta, step, state, genome -> autoStatus(meta, 'euk_binning', state, 'remag') },
            eukBins.bin.map { meta, step, state, genome -> autoStatus(meta, 'euk_binning', 'produced', 'remag') },
            AUTO_GUNC.out.report.map { report -> autoStatus(cohortMeta, 'chimera', 'produced', report.name) },
            AUTO_GTDB_TK.out.reports.map { reports -> autoStatus(cohortMeta, 'taxonomy', 'produced', reports.name) },
            routed.map { meta, genome -> autoStatus(meta, 'domain', meta.domain == 'undetermined' ? 'unresolved' : 'routed', meta.evidence) },
            scored.map { meta, genome, passed, scores ->
                params.skip_mag_qc.toString() == 'true'
                    ? autoStatus(meta, 'checkm2', 'skipped_by_user', 'skip_mag_qc=true')
                    : autoStatus(meta, 'checkm2', passed ? 'passed_threshold' : 'below_quality_gate', "completeness=${scores[0]};contamination=${scores[1]}")
            },
            representatives.map { meta, genome -> autoStatus(meta, 'catalog', 'representative', genome.name) },
            abundances.combine(quantCatalog).map { meta, table, directory ->
                def populated = directory.listFiles().any { it.name.endsWith('.fa') }
                def state = populated ? 'produced' : 'no_passing_mags'
                if (populated && !table.withReader { reader -> reader.readLine(); reader.readLine()?.trim() }) {
                    error "[OUTPUT ERROR] No abundance records for a nonempty catalogue: '${table}'."
                }
                autoStatus(meta, 'abundance', state, table.name)
            },
            inputs.contigs_bam.mix(inputs.contigs_only, inputs.bins_dir, inputs.genomes, inputs.viral_contigs)
                .map { entry -> autoStatus(entry[0], 'abundance', 'missing_reads') },
            inputs.contigs_only.map { entry -> autoStatus(entry[0], 'binning', 'missing_input', 'requires_bam_or_reads') },
            V1_GENOMAD_CLASSIFY.out.status.map { meta, status -> autoStatus(meta, 'virome', status.readLines()[1], status.name) },
            V1_CHECKV_QUALITY.out.checkv_quality.map { meta, report -> autoStatus(meta, 'checkv', 'produced', report.name) },
            vrhymeEvents,
            phambEvents,
            inputs.genomes.mix(inputs.bins_dir).filter { analyses.contains('virome') }
                .map { entry -> autoStatus(entry[0], 'virome', 'requires_sample_contigs') },
            METAUQ_COMPARE_REFERENCES.out.summary.map { meta, table -> autoStatus(meta, 'comparison', 'produced', table.name) },
            inputs.long_reads.mix(inputs.contigs_bam, inputs.contigs_only, inputs.bins_dir, inputs.genomes, inputs.viral_contigs).filter { analyses.contains('compare') }
                .map { entry -> autoStatus(entry[0], 'comparison', 'requires_paired_short_reads') },
            inputs.contigs_bam.mix(inputs.contigs_only, inputs.bins_dir, inputs.genomes, inputs.viral_contigs).filter { analyses.contains('community') }
                .map { entry -> autoStatus(entry[0], 'community', 'missing_reads') },
            communityEvents,
            AUTO_BAKTA_MAG.out.annotation.map { meta, gff, tsv -> autoStatus(meta, 'bakta', 'produced', "${meta.id}.gff3") },
            AUTO_BACTERIAL_EGGNOG.out.annotation.map { meta, report -> autoStatus(meta, 'mag_plugin_eggnog', 'produced', report.name) },
            AUTO_DBCAN.out.annotation.map { meta, report -> autoStatus(meta, 'mag_plugin_cazy', 'produced', report.name) },
            AUTO_KOFAM.out.annotation.map { meta, report -> autoStatus(meta, 'mag_plugin_kofam', 'produced', report.name) },
            AUTO_CARVEME_MAG.out.model.map { meta, xml -> autoStatus(meta, 'gem', 'produced', xml.name) },
            eukScored.map { id, meta, genome, report, doGenes, doFunc ->
                def quality = fungalQuality(report, 0, 100)
                autoStatus(meta, 'eukcc', quality.comp == 'NA' || quality.cont == 'NA' ? 'no_estimate' : 'produced', report.name)
            },
            eukScored.filter { id, meta, genome, quality, doGenes, doFunc -> !doGenes && analyses.contains('annotation') }
                .map { id, meta, genome, quality, doGenes, doFunc -> autoStatus(meta, 'metaeuk', 'missing_reference') },
            AUTO_METAEUK_MAG.out.genes.combine(resolved.map { it.eukFunctions })
                .map { meta, proteins, headerMap, doFunc ->
                    autoStatus(meta, 'metaeuk', proteins.size() > 0 ? 'produced' : 'no_predicted_genes',
                        doFunc ? 'eggnog_configured' : 'eggnog_database_unavailable')
                },
            AUTO_EUK_FUNCTION.out.annotation.map { meta, annotation -> autoStatus(meta, 'eggnog', 'produced', annotation.name) }
        )
    events.collectFile(name: 'status.tsv', storeDir: "${params.outdir}/auto",
        seed: 'sample_id\tgenome_id\tinput_type\tdomain\tstage\tstatus\tdetail\trun_type\tlibrary_id\tparent_library_id\tparent_library_ids',
        sort: true, newLine: true)
}
