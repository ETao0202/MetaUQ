// MetaUQ v1.1.0 — Complete 6-Tier Resumable Nextflow DSL2 End-to-End Stack
// Every heavy stage is an isolated atomic process with portable containers, `stub:` blocks,
// and `metauq verify-stage` SHA-256 provenance receipts so `-resume` reuses all completed upstream work.

include {
    METAUQ_PREFLIGHT_GUARD;
    METAUQ_PRUNE_DECOYS;
    METAUQ_FORECAST_RECOVERY;
    METAUQ_CALIBRATE_REPLICON;
    METAUQ_CALIBRATE_PATHWAYS;
    METAUQ_SUMMARIZE_PATHWAYS;
    METAUQ_COMPARE_REFERENCES;
    METAUQ_PLAN_REFERENCE_REVIEW;
    METAUQ_VERIFY_STAGE;
    METAUQ_VERIFY_REFERENCE_MAP;
    METAUQ_AUDIT;
    METAUQ_EXPORT
} from '../modules/metauq/metauq_modules'

include {
    V1_METASPADES_ASSEMBLE;
    V1_PYPOLCA_POLISH;
    V1_METABAT2_BIN;
    V1_VAMB_BIN;
    V1_DASTOOL_REFINE;
    V1_BINETTE_ENSEMBLE_REFINE;
    V1_EXTRACT_BORDERLINE_BIN_READS;
    V1_SPADES_REASSEMBLE_BINS;
    V1_SELECT_REASSEMBLED_BINS;
    V1_SINGLEM_PROFILE;
    V1_SINGLEM_APPRAISE;
    V1_HUMANN_PROFILE;
    V1_KRAKEN2_PROFILE;
} from '../modules/sota_modules'

include {
    V1_FASTQC;
    V1_MULTIQC;
    V1_MERGE_CONTIG_FEATURES;
    V1_EXTRACT_CRISPR_SPACERS
} from '../modules/qc_sra'

include {
    V1_MEGAHIT_COASSEMBLE;
    V1_STAGE_HQ_MAGS;
    V1_SKANI_TRIANGLE;
    V1_DEREP_NRMAG_SKANI;
    V1_QUANTIFY_NRMAG_MATRIX
} from '../modules/cohort_nrmag'

include {
    V1_HOSTILE_DEHOST;
    V1_AMRFINDERPLUS;
    V1_MOBSUITE_PLASMID_TYPE;
    V1_COMEBIN_BIN;
    V1_BINETTE_REFINE;
    V1_GUNC_CHIMERA;
    V1_GTDBTK_CLASSIFY;
    V1_DRAM_METABOLISM;
    V1_GUTSMASH_ANTISMASH_DBCAN;
    V1_CHECKV_QUALITY;
    V1_IPHOP_HOST;
    V1_CARVEME_OR_GAPSEQ_GEM;
    V1_MICOM_COMMUNITY_FBA;
    V1_BAKTA_ANNOTATE;
    V1_PANAROO_PANGENOME;
    V1_INSTRAIN_COPTR_STRAINS;
    V1_METAPHLAN4_ORTHOGONAL;
    V1_EUK_TIARA_EUKDETECT_EUKCC;
    V1_LONGREAD_HYBRID_ASSEMBLE;
    V1_MACREL_AMP_MINING;
    V1_PHASEFINDER_INVERTONS;
    V1_METACHIP_HGT;
    V1_SPACEPHARER_CRISPR_HOST
} from '../modules/pro_modules'

process V1_FASTP_TRIM {
    tag "$meta.id"
    label 'process_medium'
    container 'quay.io/biocontainers/fastp:0.23.4--hadf994f_3'
    publishDir "${params.outdir}/v1_qc/fastp", mode: 'copy', pattern: '*_fastp.json'
    publishDir "${params.outdir}/v1_qc/trimmed_reads", mode: 'copy', pattern: "*_trimmed_R*.fastq.gz", enabled: params.save_clean_reads

    input:
    tuple val(meta), path(r1, stageAs: 'r1/*'), path(r2, stageAs: 'r2/*')

    output:
    tuple val(meta), path("${meta.id}_trimmed_R1.fastq.gz"), path("${meta.id}_trimmed_R2.fastq.gz"), emit: trimmed_reads
    tuple val(meta), path("${meta.id}_fastp.json"),                                                 emit: qc_reports

    script:
    def p0_env = params.osc_envs_root ? "export PATH=\"${params.osc_envs_root}/metauq_phase0/bin:\$PATH\"" : ""
    """
    ${p0_env}
    fastp -i "${r1}" -I "${r2}" \\
        -o ${meta.id}_trimmed_R1.fastq.gz -O ${meta.id}_trimmed_R2.fastq.gz \\
        -q ${params.fastp_q} -l ${params.fastp_min_len} -w ${task.cpus} \\
        --json ${meta.id}_fastp.json --html /dev/null
    if [ ! -s ${meta.id}_trimmed_R1.fastq.gz ] || grep -qE '"passed_filter_reads":[[:space:]]*0\\b' ${meta.id}_fastp.json; then
        echo "[WARN] 0 reads survived fastp -q ${params.fastp_q} -l ${params.fastp_min_len}; retrying with -Q (binned-Phred rescue)" >&2
        fastp -i "${r1}" -I "${r2}" \\
            -o ${meta.id}_trimmed_R1.fastq.gz -O ${meta.id}_trimmed_R2.fastq.gz \\
            -Q -l ${params.fastp_min_len} -w ${task.cpus} \\
            --json ${meta.id}_fastp.json --html /dev/null
    fi
    if [ ! -s ${meta.id}_trimmed_R1.fastq.gz ] || grep -qE '"passed_filter_reads":[[:space:]]*0\\b' ${meta.id}_fastp.json; then
        echo "[WARN] 0 reads survived -l ${params.fastp_min_len}; retrying with -Q -l 30" >&2
        fastp -i "${r1}" -I "${r2}" \\
            -o ${meta.id}_trimmed_R1.fastq.gz -O ${meta.id}_trimmed_R2.fastq.gz \\
            -Q -l 30 -w ${task.cpus} \\
            --json ${meta.id}_fastp.json --html /dev/null
    fi
    test -s ${meta.id}_trimmed_R1.fastq.gz && test -s ${meta.id}_trimmed_R2.fastq.gz
    """

    stub:
    """
    cp "${r1}" ${meta.id}_trimmed_R1.fastq.gz
    cp "${r2}" ${meta.id}_trimmed_R2.fastq.gz
    echo '{"summary":{"before_filtering":{"total_reads":100}}}' > ${meta.id}_fastp.json
    """
}

process V1_MINIMAP2_DEHOST {
    tag "$meta.id"
    label 'process_medium'
    container 'quay.io/biocontainers/mulled-v2-66534bcbb7031a148b13e2ad42583020b9cd25c4:ad4c240457048f1d3cc0bd8c8fa39bf27d222eb7-0'
    publishDir "${params.outdir}/v1_qc/clean_reads", mode: 'copy', pattern: "*_clean_R*.fastq.gz", enabled: params.save_clean_reads

    input:
    tuple val(meta), path(r1), path(r2)
    path(host_index)

    output:
    tuple val(meta), path("${meta.id}_clean_R1.fastq.gz"), path("${meta.id}_clean_R2.fastq.gz"), emit: clean_reads

    script:
    def p0_env = params.osc_envs_root ? "export PATH=\"${params.osc_envs_root}/metauq_phase0/bin:\$PATH\"" : ""
    """
    ${p0_env}
    minimap2 -ax sr -t ${task.cpus} ${host_index} ${r1} ${r2} \\
        | samtools fastq -@ ${task.cpus} -f 12 -F 256 \\
            -1 ${meta.id}_clean_R1.fastq.gz -2 ${meta.id}_clean_R2.fastq.gz \\
            -0 /dev/null -s /dev/null -n
    """

    stub:
    """
    cp ${r1} ${meta.id}_clean_R1.fastq.gz
    cp ${r2} ${meta.id}_clean_R2.fastq.gz
    """
}

process V1_SYLPH_PROFILE {
    tag "$meta.id"
    label 'process_medium'
    container 'quay.io/biocontainers/sylph:0.8.0--ha6fb395_0'
    publishDir "${params.outdir}/v1_sylph", mode: 'copy'

    input:
    tuple val(meta), path(r1), path(r2)
    path(sylph_db)
    val(db_version)

    output:
    tuple val(meta), path("${meta.id}_sylph.tsv"), emit: profile

    script:
    def p0_env = params.osc_envs_root ? "export PATH=\"${params.osc_envs_root}/metauq_phase0/bin:\$PATH\"" : ""
    def sketchArg = meta.sylph_c ? "-c ${meta.sylph_c as int}" : ''
    """
    ${p0_env}
    if ! sylph profile ${sketchArg} -t ${task.cpus} ${sylph_db} -1 ${r1} -2 ${r2} -o ${meta.id}_sylph.tsv 2>sylph.log; then
        cat sylph.log >&2
        exit 1
    fi
    cat sylph.log >&2
    if grep -Eq '[[:space:]]ERROR[[:space:]]' sylph.log; then exit 1; fi
    test -s ${meta.id}_sylph.tsv
    """

    stub:
    """
    printf 'Sample_file\\tGenome_file\\tTaxonomic_abundance\\tSequence_abundance\\tAdjusted_ANI\\tEff_cov\\n${meta.id}\\tGCF_000001.fna\\t55.0\\t55.0\\t99.1\\t18.5\\n' > ${meta.id}_sylph.tsv
    """
}

process V1_PRUNED_COMPETITIVE_MAP {
    tag "${meta.id}:${arm}"
    label 'process_medium'
    container 'quay.io/biocontainers/coverm:0.7.0--hb4818e0_2'
    publishDir "${params.outdir}/v1_competitive_map", mode: 'copy'

    input:
    tuple val(meta), path(r1), path(r2), path(pruned_table), val(arm)
    path(ref_genome_dir, stageAs: 'candidate_fasta_root')
    val(db_version)

    output:
    tuple val(meta), val(arm), path("${meta.id}_${arm}_abundance.tsv"), val(receipt_sources), emit: abundance
    tuple val(meta), path("${meta.id}_${arm == 'pruned' ? 'retained' : 'full'}_refs.txt"), emit: reference_list

    script:
    def p0_env = params.osc_envs_root ? "export PATH=\"${params.osc_envs_root}/metauq_phase0/bin:\$PATH\"" : ""
    def ref_list = "${meta.id}_${arm == 'pruned' ? 'retained' : 'full'}_refs.txt"
    receipt_sources = "${r1.name},${r2.name},${pruned_table.name}"
    """
    ${p0_env}
    set -euo pipefail
    awk -F'\\t' -v arm='${arm}' 'NR>1 && (arm=="full" || \$2=="retained") {print \$1}' '${pruned_table}' > '${ref_list}'
    mkdir mapped_catalogue
    shopt -s nullglob
    while read -r acc; do
        if [[ ! "\$acc" =~ ^[A-Za-z0-9_.-]+\$ ]]; then echo "Invalid reference identifier" >&2; exit 2; fi
        files=()
        for f in '${ref_genome_dir}'/"\$acc".{fna,fa,fasta} '${ref_genome_dir}'/"\${acc}"_*.{fna,fa,fasta}; do
            if [[ -s "\$f" ]]; then files+=("\$f"); fi
        done
        if (( \${#files[@]} != 1 )); then
            echo "Expected exactly one FASTA for reference \$acc; found \${#files[@]}" >&2
            exit 2
        fi
        ln -s "\$(cd "\$(dirname "\${files[0]}")" && pwd)/\$(basename "\${files[0]}")" "mapped_catalogue/\$acc.fna"
    done < '${ref_list}'

    if [[ -s '${ref_list}' ]]; then
        coverm genome -t ${task.cpus} -1 '${r1}' -2 '${r2}' \\
            --genome-fasta-directory mapped_catalogue -x fna \\
            -m mean count covered_fraction length \\
            --min-covered-fraction 0 \\
            -o ${meta.id}_${arm}_abundance.tsv
    else
        printf 'Genome\\tMean\\tRead Count\\tCovered Fraction\\tLength\\n' > ${meta.id}_${arm}_abundance.tsv
    fi
    """

    stub:
    def ref_list = "${meta.id}_${arm == 'pruned' ? 'retained' : 'full'}_refs.txt"
    receipt_sources = "${r1.name},${r2.name},${pruned_table.name}"
    """
    echo "GCF_000001" > '${ref_list}'
    printf 'Genome\\tMean\\tRead Count\\tCovered Fraction\\tLength\\nGCF_000001\\t18.5\\t12000\\t0.94\\t3200000\\n' > ${meta.id}_${arm}_abundance.tsv
    if [[ '${arm}' == 'full' ]]; then
        echo "GCF_000002" >> '${ref_list}'
        printf 'GCF_000002\\t0\\t0\\t0\\t3200000\\n' >> ${meta.id}_${arm}_abundance.tsv
    fi
    """
}

process V1_MEGAHIT_ASSEMBLE {
    tag "$meta.id"
    label 'process_high'
    container 'quay.io/biocontainers/megahit:1.2.9--h43eeafb_5'
    publishDir "${params.outdir}/v1_assembly", mode: 'copy', pattern: "*_contigs.fa"

    input:
    tuple val(meta), path(r1), path(r2)

    output:
    tuple val(meta), path("${meta.id}_contigs.fa"), emit: contigs

    script:
    def p0_env = params.osc_envs_root ? "export PATH=\"${params.osc_envs_root}/metauq_phase0/bin:\$PATH\"" : ""
    """
    ${p0_env}
    megahit -1 ${r1} -2 ${r2} -t ${task.cpus} -o megahit_out
    mv megahit_out/final.contigs.fa ${meta.id}_contigs.fa
    rm -rf megahit_out
    """

    stub:
    """
    printf '>contig_1\\nACGTACGTACGT\\n>contig_p1\\nTGCATGCATGCA\\n>contig_v1\\nGGCCAATTGGCC\\n' > ${meta.id}_contigs.fa
    """
}

process V1_CONTIG_MAP_STROBEALIGN {
    tag "$meta.id"
    label 'process_medium'
    container 'quay.io/biocontainers/strobealign:0.20.0--hab7d0fd_0'

    input:
    tuple val(meta), path(contigs), path(r1), path(r2)

    output:
    tuple val(meta), path("${meta.id}_mapped.sam"), emit: sam

    script:
    def p0_env = params.osc_envs_root ? "export PATH=\"${params.osc_envs_root}/metauq_phase0/bin:\$PATH\"" : ""
    """
    ${p0_env}
    strobealign -t ${task.cpus} ${contigs} ${r1} ${r2} > ${meta.id}_mapped.sam
    """

    stub:
    """
    touch ${meta.id}_mapped.sam
    """
}

process V1_SAMTOOLS_SORT_INDEX {
    tag "$meta.id"
    label 'process_medium'
    container 'quay.io/biocontainers/samtools:1.25--h9dcdb79_0'

    input:
    tuple val(meta), path(sam)

    output:
    tuple val(meta), path("${meta.id}_mapped.sorted.bam"), path("${meta.id}_mapped.sorted.bam.bai"), emit: bam

    script:
    def p0_env = params.osc_envs_root ? "export PATH=\"${params.osc_envs_root}/metauq_phase0/bin:\$PATH\"" : ""
    """
    ${p0_env}
    samtools sort -@ ${task.cpus} -T \${TMPDIR:-.}/${meta.id}_sort -o ${meta.id}_mapped.sorted.bam ${sam}
    samtools quickcheck ${meta.id}_mapped.sorted.bam
    samtools index -@ ${task.cpus} ${meta.id}_mapped.sorted.bam
    """

    stub:
    """
    touch ${meta.id}_mapped.sorted.bam ${meta.id}_mapped.sorted.bam.bai
    """
}

process V1_SEMIBIN2_BIN {
    tag "$meta.id"
    label 'process_high'
    container 'quay.io/biocontainers/semibin:2.1.0--pyhdfd78af_0'
    publishDir "${params.outdir}/v1_bins", mode: 'copy'

    input:
    tuple val(meta), path(contigs), path(bam), path(bai)

    output:
    tuple val(meta), path("${meta.id}_bins"),           emit: bin_dir
    tuple val(meta), path("${meta.id}_contig2bin.tsv"), emit: contig2bin

    script:
    def sb_env = params.osc_envs_root ? "export PATH=\"${params.osc_envs_root}/metauq_semibin2/bin:${params.osc_envs_root}/metauq_phase0/bin:\$PATH\"" : ""
    """
    if [ "${params.inject_fault_stage}" = "semibin2" ] && [ -n "${params.inject_fault_marker}" ]; then
        mkdir -p "\$(dirname "${params.inject_fault_marker}")"
        if (set -o noclobber; : > "${params.inject_fault_marker}") 2>/dev/null; then
            echo "[INJECTED FAULT] Simulated SemiBin2 transient failure (exit ${params.inject_fault_exit}) for ${meta.id}" >&2
            exit ${params.inject_fault_exit}
        elif [ ! -f "${params.inject_fault_marker}" ]; then
            echo "Could not write the SemiBin2 fault marker" >&2
            exit 2
        fi
    fi
    ${sb_env}
    eligible=\$(awk '/^>/{if (n>=1000) k++; n=0; next} {n+=length(\$0)} END{print k+(n>=1000)}' "${contigs}")
    if (( eligible < 4 )); then
        echo "SemiBin2 skipped: fewer than four eligible contigs" >&2
    elif ! SemiBin2 single_easy_bin \\
        -i ${contigs} -b ${bam} -o semibin2_out \\
        --threads ${task.cpus} --environment ${params.semibin_environment} > semibin2.log 2>&1; then
        cat semibin2.log >&2
        if grep -qiE "Number of bins prior to reclustering: 0|orfs\\.faa is empty" semibin2.log; then
            echo "SemiBin2 yielded 0 bins prior to reclustering; emitting empty bin directory." >&2
        else
            exit 1
        fi
    else
        cat semibin2.log >&2
    fi
    mkdir -p ${meta.id}_bins
    shopt -s nullglob
    bins=(semibin2_out/output_bins/*.fa*)
    if (( \${#bins[@]} )); then
        cp -L "\${bins[@]}" ${meta.id}_bins/
    fi

    python3 - <<'PY'
import csv, gzip
from pathlib import Path

with open("${meta.id}_contig2bin.tsv", "w", newline="") as out:
    w = csv.writer(out, delimiter="\\t")
    w.writerow(["contig_id", "bin_id"])
    for fa in sorted(Path("${meta.id}_bins").glob("*.fa*")):
        op = gzip.open if fa.suffix == ".gz" else open
        with op(fa, "rt") as fh:
            for line in fh:
                if line.startswith(">"):
                    w.writerow([line[1:].split()[0], fa.name])
PY
    """

    stub:
    """
    mkdir -p ${meta.id}_bins
    printf '>contig_1\\nACGTACGTACGT\\n' > ${meta.id}_bins/bin.0.fa
    printf 'contig_id\\tbin_id\\ncontig_1\\tbin.0.fa\\n' > ${meta.id}_contig2bin.tsv
    """
}

process V1_GENOMAD_CLASSIFY {
    tag "$meta.id"
    label 'process_high'
    container 'quay.io/biocontainers/genomad:1.11.2--pyhdfd78af_0'
    publishDir "${params.outdir}/v1_genomad", mode: 'copy'

    input:
    tuple val(meta), path(contigs, stageAs: 'contigs/*')
    path(genomad_db)

    output:
    tuple val(meta), path("${meta.id}_plasmid_summary.tsv"), emit: plasmid_summary
    tuple val(meta), path("${meta.id}_virus_summary.tsv"),   emit: virus_summary

    tuple val(meta), path("${meta.id}_plasmids.fa"), emit: plasmid_fasta
    tuple val(meta), path("${meta.id}_viruses.fa"), emit: virus_fasta
    tuple val(meta), path("${meta.id}_genomad_status.tsv"), emit: status

    script:
    def gn_env = params.osc_envs_root ? "export PATH=\"${params.osc_envs_root}/metauq_genomad/bin:${params.osc_envs_root}/metauq_phase0/bin:\$PATH\"" : ""
    """
    ${gn_env}
    python3 - <<'PY'
import gzip
from pathlib import Path

source, = Path("contigs").iterdir()
reader = gzip.open if source.suffix.lower() == ".gz" else open
with reader(source, "rt") as fin, open("eligible_contigs.fa", "w") as fout:
    hdr, seq = None, []
    for line in fin:
        if line.startswith(">"):
            if hdr is not None and sum(len(s.strip()) for s in seq) >= int("${params.min_contig_len}"):
                fout.write(hdr + "".join(seq))
            hdr, seq = line, []
        else:
            seq.append(line)
    if hdr is not None and sum(len(s.strip()) for s in seq) >= int("${params.min_contig_len}"):
        fout.write(hdr + "".join(seq))
PY
    if [ -s eligible_contigs.fa ]; then
        genomad end-to-end --cleanup --enable-score-calibration \\
            --threads ${task.cpus} eligible_contigs.fa genomad_out "${genomad_db}"
        cp genomad_out/eligible_contigs_summary/eligible_contigs_plasmid_summary.tsv ${meta.id}_plasmid_summary.tsv
        cp genomad_out/eligible_contigs_summary/eligible_contigs_virus_summary.tsv ${meta.id}_virus_summary.tsv
        cp genomad_out/eligible_contigs_summary/eligible_contigs_plasmid.fna ${meta.id}_plasmids.fa
        cp genomad_out/eligible_contigs_summary/eligible_contigs_virus.fna ${meta.id}_viruses.fa
        if [ -s ${meta.id}_viruses.fa ]; then
            status=produced
        else
            status=no_viral_candidates
        fi
    else
        printf 'seq_name\\tlength\\tplasmid_score\\n' > ${meta.id}_plasmid_summary.tsv
        printf 'seq_name\\tlength\\tvirus_score\\n' > ${meta.id}_virus_summary.tsv
        touch ${meta.id}_plasmids.fa ${meta.id}_viruses.fa
        status=no_eligible_contigs
    fi
    printf 'status\\n%s\\n' "\$status" > ${meta.id}_genomad_status.tsv
    rm -f eligible_contigs.fa
    """

    stub:
    """
    printf 'seq_name\\tplasmid_score\\ncontig_p1\\t0.92\\n' > ${meta.id}_plasmid_summary.tsv
    printf 'seq_name\\tvirus_score\\ncontig_v1\\t0.95\\n' > ${meta.id}_virus_summary.tsv
    printf '>contig_p1\\nACGTACGT\\n' > ${meta.id}_plasmids.fa
    printf '>contig_v1\\nTGCATGCA\\n' > ${meta.id}_viruses.fa
    printf 'status\\nproduced\\n' > ${meta.id}_genomad_status.tsv
    """
}

process V1_CHECKM2_QUALITY {
    tag "$meta.id"
    label 'process_medium'
    container 'quay.io/biocontainers/checkm2:1.1.0--pyh7e72e81_1'
    publishDir "${params.outdir}/v1_checkm2", mode: 'copy'

    input:
    tuple val(meta), path(bin_dir)
    path(checkm2_db)

    output:
    tuple val(meta), path("${meta.id}_checkm2_quality.tsv"), emit: quality_report

    script:
    def cm_env = params.osc_envs_root ? "export PATH=\"${params.osc_envs_root}/metauq_checkm2/bin:${params.osc_envs_root}/metauq_phase0/bin:\$PATH\"" : ""
    """
    ${cm_env}
    bins=()
    for bin in "${bin_dir}"/*.{fa,fna,fasta}{,.gz}; do
        if [[ -s "\$bin" ]]; then
            bins+=("\$bin")
        fi
    done
    if (( \${#bins[@]} )); then
        checkm2 predict --threads ${task.cpus} --input "\${bins[@]}" --output-directory checkm2_out \\
            --database_path "${checkm2_db}" --force
        cp checkm2_out/quality_report.tsv ${meta.id}_checkm2_quality.tsv
    else
        echo -e "Name\\tCompleteness\\tContamination" > ${meta.id}_checkm2_quality.tsv
    fi
    """

    stub:
    """
    printf 'Name\\tCompleteness\\tContamination\\nbin.0\\t95.0\\t0.5\\n' > ${meta.id}_checkm2_quality.tsv
    """
}

process V1_BUILD_REPLICON_TABLE {
    tag "$meta.id"
    label 'process_single'
    container "${params.metauq_container}"

    input:
    tuple val(meta), path(contigs), path(contig2bin), path(plasmid_summary)

    output:
    tuple val(meta), path("${meta.id}_contigs.tsv"), emit: replicon_input

    script:
    """
    python3 - <<'PY'
import csv

c2b = {}
with open("${contig2bin}") as fh:
    for r in csv.DictReader(fh, delimiter="\\t"):
        c2b[r["contig_id"]] = r["bin_id"]

pscore = {}
with open("${plasmid_summary}") as fh:
    for r in csv.DictReader(fh, delimiter="\\t"):
        pscore[r["seq_name"]] = float(r.get("plasmid_score", 0.0))

with open("${contigs}") as fh, open("${meta.id}_contigs.tsv", "w", newline="") as out:
    w = csv.writer(out, delimiter="\\t")
    w.writerow(["contig_id", "length_bp", "bin_id", "plasmid_score"])
    cid, clen = None, 0
    for line in fh:
        if line.startswith(">"):
            if cid is not None:
                w.writerow([cid, clen, c2b.get(cid, "unbinned"), f"{pscore.get(cid, 0.0):.4f}"])
            cid = line[1:].split()[0]
            clen = 0
        else:
            clen += len(line.strip())
    if cid is not None:
        w.writerow([cid, clen, c2b.get(cid, "unbinned"), f"{pscore.get(cid, 0.0):.4f}"])
PY
    """

    stub:
    """
    printf 'contig_id\\tlength_bp\\tbin_id\\tplasmid_score\\ncontig_1\\t50000\\tbin.0.fa\\t0.0100\\ncontig_p1\\t8000\\tunbinned\\t0.9200\\n' > ${meta.id}_contigs.tsv
    """
}

def asBool(v) {
    return (v instanceof Boolean) ? v : (v != null && v.toString().trim().toLowerCase() in ['true', '1', 'yes'])
}

workflow V1_REFERENCE_STACK {
    take:
    ch_reads       // [ meta, r1, r2 ]
    ch_long_reads  // [ meta, long_reads ] (empty for short-read)
    host_index
    sylph_db
    candidate_list
    ref_genome_dir
    genomad_db
    genomad_revision
    checkm2_db
    gunc_db
    gtdbtk_db
    checkv_db
    iphop_db
    bakta_db
    no_feat
    manifest_file
    samplesheet_file
    compare_references
    review_limit
    review_threshold

    main:
    // 0. Pre-Downstream Scientific-Validity Gate (blocks BEFORE assembly/binning/mapping compute)
    if (params.manifest) {
        METAUQ_PREFLIGHT_GUARD(manifest_file, samplesheet_file)
        ch_reads_gated = ch_reads
            .combine(METAUQ_PREFLIGHT_GUARD.out.guard_ok)
            .map { meta, r1, r2, _ok -> tuple(meta, r1, r2) }
    } else {
        ch_reads_gated = ch_reads
    }

    // Resolve tier presets + explicit feature flags (coerce string booleans safely for Nextflow 26 CLI)
    def is_clinical = params.tier in ['clinical', 'full']
    def is_gem      = params.tier in ['gem_strain', 'full']
    def is_frontier = params.tier in ['frontier', 'full']
    def is_full     = params.tier == 'full'

    def do_skip_qc     = asBool(params.skip_qc)
    def do_fastqc      = asBool(params.enable_fastqc) && !do_skip_qc
    def do_fastp       = !asBool(params.skip_fastp) && !do_skip_qc
    def do_dehost      = !asBool(params.skip_host_removal)
    def do_checkm2     = asBool(params.enable_checkm2) && (checkm2_db.name != 'NO_FEATURES' || workflow.stubRun)
    def do_gem         = asBool(params.enable_gem) || is_gem
    if (do_gem && !do_checkm2) {
        error '[CONFIG ERROR] GEM modeling in v1_stack requires CheckM2 and its database to build the shared MAG catalogue.'
    }
    def do_nrmag       = (asBool(params.enable_nrmag_derep) || do_gem) && do_checkm2
    def do_amr         = asBool(params.enable_amr) || is_clinical
    def do_mobsuite    = asBool(params.enable_mobsuite) || is_clinical
    def do_bin_refine  = (asBool(params.enable_bin_refine) || is_clinical) && (checkm2_db.name != 'NO_FEATURES' || workflow.stubRun)
    def do_gunc        = (asBool(params.enable_gunc) || is_clinical) && (gunc_db.name != 'NO_FEATURES' || workflow.stubRun)
    def do_gtdbtk      = (asBool(params.enable_gtdbtk) || is_clinical) && (gtdbtk_db.name != 'NO_FEATURES' || workflow.stubRun)
    def do_dram        = asBool(params.enable_dram) || is_clinical
    def do_bgc         = asBool(params.enable_bgc) || is_clinical
    def do_virome_host = (asBool(params.enable_virome_host) || is_clinical) && (checkv_db.name != 'NO_FEATURES' || workflow.stubRun) && (iphop_db.name != 'NO_FEATURES' || workflow.stubRun)
    def do_pangenome   = (asBool(params.enable_pangenome) || is_gem) && do_nrmag && (bakta_db.name != 'NO_FEATURES' || workflow.stubRun)
    def do_strains     = asBool(params.enable_strains) || is_gem
    def do_metaphlan4  = asBool(params.enable_metaphlan4) || is_gem
    def do_euk         = asBool(params.enable_euk) || is_full
    def do_amp         = asBool(params.enable_amp) || is_frontier
    def do_invertons   = asBool(params.enable_invertons) || is_frontier
    def do_hgt         = (asBool(params.enable_hgt) || is_frontier) && do_nrmag && do_gtdbtk
    def do_spacepharer = asBool(params.enable_spacepharer) || is_frontier
    def do_vamb        = asBool(params.enable_vamb) || is_full
    def do_metabat2    = asBool(params.enable_metabat2)
    def do_reassemble  = asBool(params.enable_reassemble_bins) && do_checkm2
    def do_singlem     = asBool(params.enable_singlem)
    def do_humann      = asBool(params.enable_humann) && params.humann_db
    def do_kraken2     = asBool(params.enable_kraken2) && params.kraken2_db

    // 1. Decoupled Read QC (FastQC + fastp) & Optional Host Decontamination (minimap2 or Hostile)
    ch_qc_collect = Channel.empty()
    if (do_fastqc) {
        V1_FASTQC(ch_reads_gated)
        ch_qc_collect = ch_qc_collect.mix(V1_FASTQC.out.zip.map { it[1] })
    }

    if (do_fastp) {
        V1_FASTP_TRIM(ch_reads_gated)
        ch_trimmed_reads = V1_FASTP_TRIM.out.trimmed_reads
        ch_qc_collect    = ch_qc_collect.mix(V1_FASTP_TRIM.out.qc_reports.map { it[1] })
    } else {
        ch_trimmed_reads = ch_reads_gated
    }

    if (do_dehost && params.dehoster == 'hostile') {
        V1_HOSTILE_DEHOST(ch_trimmed_reads)
        ch_clean_reads = V1_HOSTILE_DEHOST.out.clean_reads
        ch_qc_collect  = ch_qc_collect.mix(V1_HOSTILE_DEHOST.out.stats.map { it[1] })
    } else if (do_dehost && host_index.name != 'NO_FEATURES') {
        V1_MINIMAP2_DEHOST(ch_trimmed_reads, host_index)
        ch_clean_reads = V1_MINIMAP2_DEHOST.out.clean_reads
    } else {
        ch_clean_reads = ch_trimmed_reads
    }

    if (do_fastqc || do_fastp || (do_dehost && params.dehoster == 'hostile')) {
        V1_MULTIQC(ch_qc_collect.collect())
    }

    // 2. Pre-Assembly Profiling -> Zero-Shot Forecast & Decoy Pruning -> Competitive Mapping
    V1_SYLPH_PROFILE(ch_clean_reads, sylph_db, params.db_version)
    METAUQ_FORECAST_RECOVERY(V1_SYLPH_PROFILE.out.profile)
    METAUQ_PRUNE_DECOYS(
        V1_SYLPH_PROFILE.out.profile.map { meta, prof -> tuple(meta, prof, candidate_list) }
    )

    ch_map_inputs = ch_clean_reads.join(METAUQ_PRUNE_DECOYS.out.pruned_table, failOnMismatch: true, failOnDuplicate: true)
    ch_map_arms = ch_map_inputs.map { meta, r1, r2, table -> tuple(meta, r1, r2, table, 'pruned') }
    ch_review_plan = Channel.empty()
    ch_selected = Channel.empty()
    if (compare_references) {
        ch_selected = ch_map_inputs
    } else if (review_limit > 0) {
        METAUQ_PLAN_REFERENCE_REVIEW(
            METAUQ_PRUNE_DECOYS.out.pruned_table.map { it[1] }.collect(), review_limit, review_threshold
        )
        ch_decisions = METAUQ_PLAN_REFERENCE_REVIEW.out.decisions.splitCsv(header: true, sep: '\t')
            .map { row -> tuple(row.sample_id, row.decision) }
        ch_selected = ch_map_inputs.map { meta, r1, r2, table -> tuple(meta.id, meta, r1, r2, table) }
            .join(ch_decisions, failOnMismatch: true, failOnDuplicate: true)
            .filter { id, meta, r1, r2, table, decision -> decision == 'run_full' }
            .map { id, meta, r1, r2, table, decision -> tuple(meta, r1, r2, table) }
        ch_review_plan = METAUQ_PLAN_REFERENCE_REVIEW.out.json
    }
    if (compare_references || review_limit > 0) {
        ch_map_arms = ch_map_arms.mix(ch_selected.map { meta, r1, r2, table -> tuple(meta, r1, r2, table, 'full') })
    }
    V1_PRUNED_COMPETITIVE_MAP(ch_map_arms, ref_genome_dir, params.db_version)
    METAUQ_VERIFY_REFERENCE_MAP(V1_PRUNED_COMPETITIVE_MAP.out.abundance, params.db_version)
    ch_pruned_abundance = V1_PRUNED_COMPETITIVE_MAP.out.abundance
        .filter { meta, arm, profile, sources -> arm == 'pruned' }.map { meta, arm, profile, sources -> tuple(meta, profile) }
    ch_reference_comparisons = Channel.empty()
    if (compare_references || review_limit > 0) {
        ch_full_abundance = V1_PRUNED_COMPETITIVE_MAP.out.abundance
            .filter { meta, arm, profile, sources -> arm == 'full' }.map { meta, arm, profile, sources -> tuple(meta, profile) }
        ch_required = ch_selected.map { meta, r1, r2, table -> tuple(meta, table) }
            .join(ch_full_abundance, failOnMismatch: true, failOnDuplicate: true)
            .map { meta, table, full -> tuple(meta, tuple(table, full)) }
        ch_pairs = ch_required.join(ch_pruned_abundance, remainder: true, failOnDuplicate: true)
            .filter { meta, required, pruned -> required != null }
            .map { meta, required, pruned ->
                if (pruned == null) { error "Missing pruned reference profile for ${meta.id}" }
                tuple(meta, required[1], pruned, required[0])
            }
        truth = params.reference_truth ? file(params.reference_truth, checkIfExists: true) : no_feat
        METAUQ_COMPARE_REFERENCES(ch_pairs, truth, params.db_version)
        ch_reference_comparisons = METAUQ_COMPARE_REFERENCES.out.json.map { it[1] }
    }

    if (do_metaphlan4) {
        V1_METAPHLAN4_ORTHOGONAL(ch_clean_reads)
    }
    if (do_singlem) {
        V1_SINGLEM_PROFILE(ch_clean_reads, params.singlem_db ? file(params.singlem_db, checkIfExists: !workflow.stubRun) : no_feat)
    }
    if (do_humann) {
        V1_HUMANN_PROFILE(ch_clean_reads, file(params.humann_db, checkIfExists: !workflow.stubRun))
    }
    if (do_kraken2) {
        V1_KRAKEN2_PROFILE(ch_clean_reads, file(params.kraken2_db, checkIfExists: !workflow.stubRun))
    }

    // 3. Assembly (Short-Read Single [MEGAHIT/metaSPAdes] / Grouped / Co-Assembly OR Tier 5 Long-Read / Hybrid + PyPOLCA)
    ch_contigs = Channel.empty()
    ch_sample_contigs = Channel.empty()
    ch_for_align = Channel.empty()
    ch_asm_to_verify = Channel.empty()

    if (params.read_type in ['hifi', 'ont', 'hybrid']) {
        ch_lr_join = ch_long_reads.join(ch_clean_reads, failOnMismatch: true, failOnDuplicate: true)
        V1_LONGREAD_HYBRID_ASSEMBLE(ch_lr_join)
        ch_lr_draft = V1_LONGREAD_HYBRID_ASSEMBLE.out.contigs
        if (params.read_type == 'hybrid' || params.lr_polisher == 'pypolca') {
            V1_PYPOLCA_POLISH(ch_lr_draft.join(ch_clean_reads, failOnMismatch: true, failOnDuplicate: true))
            ch_contigs = V1_PYPOLCA_POLISH.out.contigs
        } else {
            ch_contigs = ch_lr_draft
        }
        ch_sample_contigs = ch_contigs
        ch_for_align      = ch_contigs.join(ch_clean_reads)
        ch_asm_to_verify  = ch_contigs.map { meta, fa -> tuple(meta, 'longread_assembly', fa, 'fasta', '', 1, 'long_reads', 'quay.io/biocontainers/flye:2.9.7--py311h93bbee8_0', 'denovo') }
    } else if (params.assembly_mode in ['grouped', 'coassembly']) {
        ch_grouped_reads = ch_clean_reads
            .map { meta, r1, r2 ->
                def grp = (params.assembly_mode == 'coassembly') ? 'cohort_coasm' : (meta.group ?: 'group_all')
                tuple(grp, r1, r2)
            }
            .groupTuple()
        V1_MEGAHIT_COASSEMBLE(ch_grouped_reads)
        ch_contigs = V1_MEGAHIT_COASSEMBLE.out.contigs
        ch_asm_to_verify = ch_contigs.map { meta, fa -> tuple(meta, 'megahit_coassembly', fa, 'fasta', '', 1, 'coassembly_reads', 'quay.io/biocontainers/megahit:1.2.9--h43eeafb_5', 'denovo') }

        ch_contigs_by_group = ch_contigs.map { meta, fa -> tuple(meta.id, fa) }
        ch_reads_by_group   = ch_clean_reads.map { meta, r1, r2 ->
            def grp = (params.assembly_mode == 'coassembly') ? 'cohort_coasm' : (meta.group ?: 'group_all')
            tuple(grp, meta, r1, r2)
        }
        ch_for_align = ch_contigs_by_group
            .combine(ch_reads_by_group, by: 0)
            .map { grp, contigs, meta, r1, r2 -> tuple(meta, contigs, r1, r2) }
        ch_sample_contigs = ch_for_align.map { meta, contigs, r1, r2 -> tuple(meta, contigs) }
    } else if (params.sr_assembler == 'metaspades') {
        V1_METASPADES_ASSEMBLE(ch_clean_reads)
        ch_contigs        = V1_METASPADES_ASSEMBLE.out.contigs
        ch_sample_contigs = ch_contigs
        ch_for_align      = ch_contigs.join(ch_clean_reads)
        ch_asm_to_verify  = ch_contigs.map { meta, fa -> tuple(meta, 'metaspades_assembly', fa, 'fasta', '', 1, "${meta.id}_clean_reads", 'quay.io/biocontainers/spades:4.3.0--hde4eca7_2', 'denovo') }
    } else {
        V1_MEGAHIT_ASSEMBLE(ch_clean_reads)
        ch_contigs        = V1_MEGAHIT_ASSEMBLE.out.contigs
        ch_sample_contigs = ch_contigs
        ch_for_align      = ch_contigs.join(ch_clean_reads)
        ch_asm_to_verify  = ch_contigs.map { meta, fa -> tuple(meta, 'megahit_assembly', fa, 'fasta', '', 1, "${meta.id}_clean_reads", 'quay.io/biocontainers/megahit:1.2.9--h43eeafb_5', 'denovo') }
    }

    // 4. Alignment (strobealign + samtools) -> Multi-Binner (SemiBin2 + COMEBin/VAMB/MetaBAT2 -> Binette/DAS Tool) + geNomad
    V1_CONTIG_MAP_STROBEALIGN(ch_for_align)
    V1_SAMTOOLS_SORT_INDEX(V1_CONTIG_MAP_STROBEALIGN.out.sam)

    ch_for_bin = ch_sample_contigs.join(V1_SAMTOOLS_SORT_INDEX.out.bam)
    V1_SEMIBIN2_BIN(ch_for_bin)
    ch_extra_bin_dirs = V1_SEMIBIN2_BIN.out.bin_dir

    if (do_vamb) {
        V1_VAMB_BIN(ch_for_bin)
        ch_extra_bin_dirs = ch_extra_bin_dirs.mix(V1_VAMB_BIN.out.bin_dir)
    }
    if (do_metabat2) {
        V1_METABAT2_BIN(ch_for_bin)
        ch_extra_bin_dirs = ch_extra_bin_dirs.mix(V1_METABAT2_BIN.out.bin_dir)
    }

    if (do_bin_refine) {
        V1_COMEBIN_BIN(ch_for_bin)
        if (params.bin_refiner == 'dastool') {
            ch_for_das = ch_sample_contigs.join(
                ch_extra_bin_dirs.mix(V1_COMEBIN_BIN.out.bin_dir).groupTuple(),
                failOnMismatch: true, failOnDuplicate: true
            )
            V1_DASTOOL_REFINE(ch_for_das)
            ch_final_bins = V1_DASTOOL_REFINE.out.bin_dir
        } else if (do_vamb || do_metabat2) {
            ch_for_ens = ch_sample_contigs.join(
                ch_extra_bin_dirs.mix(V1_COMEBIN_BIN.out.bin_dir).groupTuple(),
                failOnMismatch: true, failOnDuplicate: true
            )
            V1_BINETTE_ENSEMBLE_REFINE(ch_for_ens, checkm2_db)
            ch_final_bins = V1_BINETTE_ENSEMBLE_REFINE.out.bin_dir
        } else {
            ch_for_refine = ch_sample_contigs
                .join(V1_SEMIBIN2_BIN.out.bin_dir)
                .join(V1_COMEBIN_BIN.out.bin_dir)
            V1_BINETTE_REFINE(ch_for_refine, checkm2_db)
            ch_final_bins = V1_BINETTE_REFINE.out.bin_dir
        }
    } else if (do_vamb || do_metabat2) {
        if (params.bin_refiner == 'dastool' || !do_checkm2) {
            V1_DASTOOL_REFINE(ch_sample_contigs.join(ch_extra_bin_dirs.groupTuple()))
            ch_final_bins = V1_DASTOOL_REFINE.out.bin_dir
        } else {
            V1_BINETTE_ENSEMBLE_REFINE(ch_sample_contigs.join(ch_extra_bin_dirs.groupTuple()), checkm2_db)
            ch_final_bins = V1_BINETTE_ENSEMBLE_REFINE.out.bin_dir
        }
    } else {
        ch_final_bins = V1_SEMIBIN2_BIN.out.bin_dir
    }

    V1_GENOMAD_CLASSIFY(ch_sample_contigs, genomad_db)

    // 5. MAG Quality (CheckM2), Optional Targeted Edge-MAG Reassembly, Chimera (GUNC), Taxonomy (GTDB-Tk), and nrMAG Catalog
    ch_checkm2_to_verify = Channel.empty()
    ch_quality_reports = Channel.empty()
    if (do_checkm2) {
        V1_CHECKM2_QUALITY(ch_final_bins, checkm2_db)
        ch_quality_reports = V1_CHECKM2_QUALITY.out.quality_report
        if (do_reassemble) {
            ch_reasm_in = ch_final_bins
                .join(ch_quality_reports, failOnMismatch: true, failOnDuplicate: true)
                .join(V1_SAMTOOLS_SORT_INDEX.out.bam, failOnMismatch: true, failOnDuplicate: true)
            V1_EXTRACT_BORDERLINE_BIN_READS(ch_reasm_in)
            V1_SPADES_REASSEMBLE_BINS(V1_EXTRACT_BORDERLINE_BIN_READS.out.edge_reads_dir)
            V1_SELECT_REASSEMBLED_BINS(
                ch_final_bins
                    .join(ch_quality_reports, failOnMismatch: true, failOnDuplicate: true)
                    .join(V1_SPADES_REASSEMBLE_BINS.out.reassembled_dir, failOnMismatch: true, failOnDuplicate: true),
                checkm2_db
            )
            ch_final_bins = V1_SELECT_REASSEMBLED_BINS.out.bin_dir
            ch_quality_reports = V1_SELECT_REASSEMBLED_BINS.out.quality_report
        }
        ch_checkm2_to_verify = ch_quality_reports.map { meta, tsv ->
            tuple(meta, 'checkm2_quality', tsv, 'tsv', 'Name,Completeness,Contamination', 0, "${meta.id}_bins", 'quay.io/biocontainers/checkm2:1.1.0--pyh7e72e81_1', checkm2_db.name)
        }
    }
    if (do_gunc) {
        V1_GUNC_CHIMERA(ch_final_bins, gunc_db)
    }
    if (do_gtdbtk) {
        V1_GTDBTK_CLASSIFY(ch_final_bins, gtdbtk_db)
    }
    if (do_nrmag) {
        V1_STAGE_HQ_MAGS(
            ch_final_bins.map { it[1] }.collect(),
            ch_quality_reports.map { it[1] }.collect()
        )
        V1_SKANI_TRIANGLE(V1_STAGE_HQ_MAGS.out.hq_bins_dir)
        V1_DEREP_NRMAG_SKANI(
            V1_STAGE_HQ_MAGS.out.hq_bins_dir,
            V1_SKANI_TRIANGLE.out.pairs,
            ch_quality_reports.map { it[1] }.collect()
        )
        V1_QUANTIFY_NRMAG_MATRIX(ch_clean_reads, V1_DEREP_NRMAG_SKANI.out.nrmag_dir)
        if (do_singlem) {
            V1_SINGLEM_APPRAISE(
                V1_SINGLEM_PROFILE.out.profile.map { it[1] }.collect(),
                V1_DEREP_NRMAG_SKANI.out.nrmag_dir,
                params.singlem_db ? file(params.singlem_db, checkIfExists: !workflow.stubRun) : no_feat
            )
        }
    }

    // Container-isolated SHA-256 stage provenance verification (runs in MetaUQ container)
    ch_stage_verifications = Channel.empty()
        .mix(V1_SYLPH_PROFILE.out.profile.map { meta, tsv -> tuple(meta, 'sylph_profile', tsv, 'tsv', 'Genome_file,Eff_cov,Adjusted_ANI', 0, "${meta.id}_clean_reads,${sylph_db.name}", 'quay.io/biocontainers/sylph:0.8.0--ha6fb395_0', params.db_version) })
        .mix(ch_asm_to_verify)
        .mix(V1_SEMIBIN2_BIN.out.contig2bin.map { meta, tsv -> tuple(meta, 'semibin2_binning', tsv, 'tsv', 'contig_id,bin_id', 0, "${meta.id}_contigs.fa,${meta.id}_mapped.sorted.bam", 'quay.io/biocontainers/semibin:2.1.0--pyhdfd78af_0', params.semibin_environment) })
        .mix(V1_GENOMAD_CLASSIFY.out.plasmid_summary.map { meta, tsv -> tuple(meta, 'genomad_classify', tsv, 'tsv', 'seq_name,plasmid_score', 0, "${meta.id}_contigs.fa,${genomad_db.name}", 'quay.io/biocontainers/genomad:1.11.2--pyhdfd78af_0', genomad_revision) })
        .mix(ch_checkm2_to_verify)
    METAUQ_VERIFY_STAGE(ch_stage_verifications)

    // 6. Tier 2 & Tier 6 Contig-Level Clinical & Frontier Rescue (AMRFinderPlus + Macrel AMPs -> Replicon Audit)
    ch_feature_streams = Channel.empty()
    if (do_amr) {
        V1_AMRFINDERPLUS(ch_sample_contigs)
        ch_feature_streams = ch_feature_streams.mix(V1_AMRFINDERPLUS.out.feature_table)
    }
    if (do_amp) {
        V1_MACREL_AMP_MINING(ch_sample_contigs)
        ch_feature_streams = ch_feature_streams.mix(V1_MACREL_AMP_MINING.out.feature_table)
    }

    ch_for_rep_tbl = ch_sample_contigs
        .join(V1_SEMIBIN2_BIN.out.contig2bin)
        .join(V1_GENOMAD_CLASSIFY.out.plasmid_summary)
    V1_BUILD_REPLICON_TABLE(ch_for_rep_tbl)

    if (do_amr || do_amp) {
        V1_MERGE_CONTIG_FEATURES(ch_feature_streams.groupTuple())
        ch_for_cal_rep = V1_BUILD_REPLICON_TABLE.out.replicon_input
            .join(V1_MERGE_CONTIG_FEATURES.out.merged_features)
        METAUQ_CALIBRATE_REPLICON(ch_for_cal_rep)
    } else {
        METAUQ_CALIBRATE_REPLICON(
            V1_BUILD_REPLICON_TABLE.out.replicon_input.map { meta, tbl -> tuple(meta, tbl, no_feat) }
        )
    }

    // 7. Replicon-Extracted Plasmid & Viral Downstream (MOB-suite, CheckV+iPHoP, SpacePHARER)
    if (do_mobsuite) {
        V1_MOBSUITE_PLASMID_TYPE(V1_GENOMAD_CLASSIFY.out.plasmid_fasta)
    }
    if (do_virome_host) {
        V1_CHECKV_QUALITY(V1_GENOMAD_CLASSIFY.out.virus_fasta, checkv_db)
        V1_IPHOP_HOST(V1_GENOMAD_CLASSIFY.out.virus_fasta, iphop_db)
    }
    if (do_spacepharer) {
        V1_EXTRACT_CRISPR_SPACERS(ch_sample_contigs)
        V1_SPACEPHARER_CRISPR_HOST(V1_EXTRACT_CRISPR_SPACERS.out.spacers.join(V1_GENOMAD_CLASSIFY.out.virus_fasta))
    }

    // 8. Metabolism, Pathway FP-Calibration, GEMs/MICOM, Pangenome, Strains, Eukaryotes & Frontier HGT/Invertons
    ch_calibrated_pathways = Channel.empty()
    if (do_dram) {
        V1_DRAM_METABOLISM(ch_final_bins)
        pw_in = V1_DRAM_METABOLISM.out.annotations
            .join(do_checkm2 ? ch_quality_reports : V1_DRAM_METABOLISM.out.annotations.map { meta, ann -> tuple(meta, no_feat) },
                remainder: true, failOnDuplicate: true)
            .map { meta, ann, cm2 -> tuple(meta, [ann], cm2 && cm2.name != 'NO_FEATURES' ? [cm2] : []) }
        METAUQ_SUMMARIZE_PATHWAYS(pw_in, file("${projectDir}/src"))
        METAUQ_CALIBRATE_PATHWAYS(METAUQ_SUMMARIZE_PATHWAYS.out.pathways)
        ch_calibrated_pathways = METAUQ_CALIBRATE_PATHWAYS.out.pathways.map { it[1] }
    }
    if (do_bgc) {
        V1_GUTSMASH_ANTISMASH_DBCAN(ch_final_bins)
    }
    if (do_gem) {
        V1_CARVEME_OR_GAPSEQ_GEM(V1_DEREP_NRMAG_SKANI.out.nrmag_dir.map { tuple([id: 'catalog'], it) })
        community_medium = params.micom_medium ? file(params.micom_medium, checkIfExists: true) : no_feat
        V1_MICOM_COMMUNITY_FBA(
            V1_QUANTIFY_NRMAG_MATRIX.out.abundance.map { it[1] }.toList(),
            V1_CARVEME_OR_GAPSEQ_GEM.out.gem_dir.map { it[1] }.toList(),
            community_medium
        )
    }
    if (do_pangenome) {
        V1_BAKTA_ANNOTATE(V1_DEREP_NRMAG_SKANI.out.nrmag_dir, bakta_db)
        V1_PANAROO_PANGENOME(V1_BAKTA_ANNOTATE.out.gff_dir)
    }
    if (do_strains) {
        ch_strain_in = V1_SAMTOOLS_SORT_INDEX.out.bam
            .join(ch_sample_contigs)
            .join(V1_SEMIBIN2_BIN.out.contig2bin)
        V1_INSTRAIN_COPTR_STRAINS(ch_strain_in)
    }
    if (do_euk) {
        V1_EUK_TIARA_EUKDETECT_EUKCC(ch_sample_contigs.join(ch_clean_reads))
    }
    if (do_invertons) {
        V1_PHASEFINDER_INVERTONS(ch_sample_contigs.join(ch_clean_reads))
    }
    if (do_hgt) {
        V1_METACHIP_HGT(
            V1_DEREP_NRMAG_SKANI.out.nrmag_dir,
            V1_GTDBTK_CLASSIFY.out.summary.map { it[1] }.collect()
        )
    }

    ch_ledger = Channel.empty()
    if (asBool(params.cohort_summary) || asBool(params.export_parslet)) {
        ch_all = Channel.empty()
            .mix(METAUQ_PRUNE_DECOYS.out.pruned_table.map { it[1] })
            .mix(METAUQ_FORECAST_RECOVERY.out.forecast.map { it[1] })
            .mix(METAUQ_CALIBRATE_REPLICON.out.contigs.map { it[1] })
            .mix(METAUQ_CALIBRATE_REPLICON.out.summary.map { it[1] })
            .mix(ch_calibrated_pathways)
            .mix(METAUQ_VERIFY_STAGE.out.receipt.map { it[1] })
            .mix(METAUQ_VERIFY_REFERENCE_MAP.out.receipt.map { it[1] })
            .mix(ch_reference_comparisons)
            .mix(ch_review_plan)
            .collect()
        METAUQ_AUDIT(ch_all, manifest_file, samplesheet_file)
        ch_ledger = METAUQ_AUDIT.out.ledger_json
    }
    if (asBool(params.enable_export) && do_nrmag) {
        tax_in = do_gtdbtk ? V1_GTDBTK_CLASSIFY.out.summary.map { it[1] }.collect() : Channel.value([no_feat])
        ab_in = V1_QUANTIFY_NRMAG_MATRIX.out.abundance.map { it[1] }.collect()
        METAUQ_EXPORT(ab_in, tax_in, manifest_file, params.manifest != null, file("${projectDir}/src"))
    }

    emit:
    pruned_abundance = ch_pruned_abundance
    ledger           = ch_ledger
}
