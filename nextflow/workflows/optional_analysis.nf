include { METAUQ_MYLOASM; METAUQ_QUICKBIN; METAUQ_EUKCC } from '../modules/optional_analysis'

def idProblem(id, seen, label) {
    if (!(id ==~ /[A-Za-z0-9][A-Za-z0-9._-]*/)) {
        return "Invalid ${label} ID '${id}'. Use letters, numbers, dots, underscores or hyphens."
    }
    if (!seen.add(id.toLowerCase(Locale.ROOT))) {
        return "Duplicate ${label} ID '${id}'."
    }
    return null
}

workflow LONGREAD_ASSEMBLY {
    if (!(params.read_type in ['hifi', 'ont'])) {
        error '[CONFIG ERROR] longread_assembly requires --read_type hifi or ont.'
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

    METAUQ_MYLOASM(ch_reads, params.read_type)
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
    METAUQ_QUICKBIN(contigs, bam)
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
