include { METAUQ_MYLOASM; METAUQ_QUICKBIN; METAUQ_EUKCC } from '../modules/optional_analysis'
include {
    METAUQ_FLYE
    METAUQ_METAMDBG
    METAUQ_HIFIASM_META
    METAUQ_RACON_OVERLAPS
    METAUQ_RACON_POLISH
    METAUQ_LONGREAD_MAP
    METAUQ_SEMIBIN_LONGREAD
} from '../modules/longread'

def longreadPresets() {
    [
        'hifi-assembly': [read_type: 'hifi', assembler: 'myloasm', binner: 'none'],
        'hifi-bins':     [read_type: 'hifi', assembler: 'metamdbg', binner: 'quickbin'],
        'ont-assembly': [read_type: 'ont',  assembler: 'flye', binner: 'none'],
        'ont-bins':     [read_type: 'ont',  assembler: 'flye', binner: 'quickbin']
    ]
}

def printLongreadPresets() {
    def rows = longreadPresets().collect { name, spec ->
        [name, spec.read_type, spec.assembler, spec.binner].join('\t')
    }
    println((['preset\tread_type\tassembler\tbinner'] + rows).join('\n'))
}

def idProblem(id, seen, label) {
    if (!(id ==~ /[A-Za-z0-9][A-Za-z0-9._-]*/)) {
        return "Invalid ${label} ID '${id}'. Use letters, numbers, dots, underscores or hyphens."
    }
    if (!seen.add(id.toLowerCase(Locale.ROOT))) {
        return "Duplicate ${label} ID '${id}'."
    }
    return null
}

workflow ASSEMBLE_LONG_READS {
    take:
    reads
    read_type
    assembler
    bloom_bits

    main:
    if (assembler == 'myloasm') {
        METAUQ_MYLOASM(reads, read_type)
        assemblies = METAUQ_MYLOASM.out.contigs
    } else if (assembler == 'flye') {
        METAUQ_FLYE(reads, read_type)
        assemblies = METAUQ_FLYE.out.contigs
    } else if (assembler == 'metamdbg') {
        METAUQ_METAMDBG(reads, read_type)
        assemblies = METAUQ_METAMDBG.out.contigs
    } else {
        METAUQ_HIFIASM_META(reads, bloom_bits == null ? 37 : bloom_bits.toInteger())
        assemblies = METAUQ_HIFIASM_META.out.contigs
    }

    if (params.lr_polisher == 'racon') {
        polishInputs = assemblies.join(reads, failOnMismatch: true, failOnDuplicate: true)
        METAUQ_RACON_OVERLAPS(polishInputs, read_type)
        METAUQ_RACON_POLISH(polishInputs.join(METAUQ_RACON_OVERLAPS.out.overlaps,
            failOnMismatch: true, failOnDuplicate: true))
        assemblies = METAUQ_RACON_POLISH.out.contigs
    }

    emit:
    contigs = assemblies
}

workflow LONGREAD_ASSEMBLY {
    def preset = [:]
    if (params.lr_preset) {
        preset = longreadPresets()[params.lr_preset]
        if (!preset) {
            error "[CONFIG ERROR] Unknown --lr_preset '${params.lr_preset}'. See --list_longread_presets."
        }
        if (!(params.read_type in ['short', preset.read_type])) {
            error "[CONFIG ERROR] --lr_preset '${params.lr_preset}' requires --read_type ${preset.read_type}."
        }
    }
    def read_type = preset.read_type ?: params.read_type
    def assembler = params.lr_assembler ?: (preset.assembler ?: 'myloasm')
    def binner = params.lr_binner ?: (preset.binner ?: 'none')
    if (!(read_type in ['hifi', 'ont'])) {
        error '[CONFIG ERROR] longread_assembly requires --read_type hifi or ont, or a --lr_preset.'
    }
    if (!(assembler in ['myloasm', 'flye', 'metamdbg', 'hifiasm_meta'])) {
        error "[CONFIG ERROR] Unsupported --lr_assembler '${assembler}'. See --help."
    }
    if (assembler == 'hifiasm_meta' && read_type != 'hifi') {
        error '[CONFIG ERROR] hifiasm_meta requires PacBio HiFi reads.'
    }
    if (!(binner in ['none', 'quickbin', 'semibin2'])) {
        error "[CONFIG ERROR] Unsupported --lr_binner '${binner}'. See --help."
    }
    if (params.save_lr_alignments && binner == 'none') {
        error '[CONFIG ERROR] --save_lr_alignments requires long-read binning.'
    }
    def bloom_bits = params.lr_hifiasm_bloom_bits
    if (bloom_bits != null && (assembler != 'hifiasm_meta' || !bloom_bits.toString().isInteger() ||
        !(bloom_bits.toInteger() in 0..37))) {
        error '[CONFIG ERROR] --lr_hifiasm_bloom_bits requires hifiasm_meta and an integer from 0 to 37.'
    }
    if (!params.input) {
        error '[CONFIG ERROR] longread_assembly requires --input <samplesheet.csv>.'
    }
    def sheet = file(params.input)
    if (!sheet.isFile()) {
        error "[INPUT ERROR] Long-read samplesheet not found: '${sheet}'."
    }

    ch_reads = Channel.of(sheet)
        .splitCsv(header: true, strip: true, quote: '"')
        .toList()
        .flatMap { rows ->
            if (!rows || !rows.first().keySet().containsAll(['sample_id', 'long_reads'])) {
                error '[INPUT ERROR] Supply sample_id,long_reads columns and at least one sample.'
            }
            def seen = [] as Set
            rows.collect { row ->
                def sample_id = row.sample_id ?: ''
                def problem = idProblem(sample_id, seen, 'sample')
                if (problem) {
                    error "[INPUT ERROR] ${problem}"
                }
                def read_path = row.long_reads ?: ''
                if (!(read_path ==~ /(?i).+\.(fq|fastq)(\.gz)?/)) {
                    error "[INPUT ERROR] Sample '${sample_id}' requires a .fq or .fastq file (optionally .gz)."
                }
                def reads = sheet.parent.resolve(read_path).normalize()
                if (!reads.isFile() || reads.size() == 0) {
                    error "[INPUT ERROR] Missing or empty FASTQ for '${sample_id}': '${reads}'."
                }
                tuple(sample_id, reads)
            }
        }

    ASSEMBLE_LONG_READS(ch_reads, read_type, assembler, bloom_bits)
    ch_contigs = ASSEMBLE_LONG_READS.out.contigs

    if (binner != 'none') {
        METAUQ_LONGREAD_MAP(ch_contigs.join(ch_reads, failOnMismatch: true, failOnDuplicate: true), read_type)
        ch_binning = ch_contigs.join(METAUQ_LONGREAD_MAP.out.alignments, failOnMismatch: true, failOnDuplicate: true)
        if (binner == 'quickbin') {
            METAUQ_QUICKBIN(ch_binning.map { sample_id, assembly, bam, bai -> tuple(sample_id, assembly, bam) })
        } else {
            METAUQ_SEMIBIN_LONGREAD(ch_binning)
        }
    }
}

workflow CONTIG_BINNING {
    if (!params.input || !params.bam) {
        error '[CONFIG ERROR] contig_binning requires --input <contigs.fasta> and --bam <alignments.bam>.'
    }
    def contigs = file(params.input)
    def bam = file(params.bam)
    if (!(contigs.name ==~ /(?i).+\.(fa|fna|fasta)(\.gz)?/) || !contigs.isFile() || contigs.size() == 0) {
        error "[INPUT ERROR] Supply a nonempty assembly FASTA at --input: '${contigs}'."
    }
    if (!(bam.name ==~ /(?i).+\.bam/) || !bam.isFile() || bam.size() == 0) {
        error "[INPUT ERROR] Supply a nonempty BAM at --bam: '${bam}'."
    }
    METAUQ_QUICKBIN(Channel.of(tuple('', contigs, bam)))
}

workflow EUK_QUALITY {
    if (!params.input || !params.eukcc_db) {
        error '[CONFIG ERROR] euk_quality requires --input <genome directory> and --eukcc_db <extracted database directory>.'
    }
    def root = file(params.input)
    def database = file(params.eukcc_db)
    if (!root.isDirectory()) {
        error "[INPUT ERROR] Genome directory not found: '${root}'."
    }
    if (!database.resolve('db_base').resolve('db_info.json').isFile()) {
        error "[INPUT ERROR] EukCC database must contain db_base/db_info.json: '${database}'."
    }

    def fasta_suffix = /(?i)\.(fa|fna|fasta)(\.gz)?$/
    def genomes = files("${root}/*", type: 'file').findAll { it.name =~ fasta_suffix }
    if (!genomes) {
        error "[INPUT ERROR] No FASTA genomes found in '${root}'."
    }
    def seen = [] as Set
    def entries = genomes.collect { genome ->
        def genome_id = genome.name.replaceFirst(fasta_suffix, '')
        def problem = idProblem(genome_id, seen, 'genome')
        if (problem) {
            error "[INPUT ERROR] ${problem}"
        }
        if (genome.size() == 0) {
            error "[INPUT ERROR] Empty genome FASTA: '${genome}'."
        }
        tuple(genome_id, genome)
    }
    METAUQ_EUKCC(Channel.fromList(entries), database)
}
