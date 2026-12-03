// MetaUQ v1.1.0 — Complete 6-Tier Resumable Nextflow DSL2 End-to-End Stack
// Every heavy stage is an isolated atomic process with portable containers, `stub:` blocks,
// and `metauq verify-stage` SHA-256 provenance receipts so `-resume` reuses all completed upstream work.

include {
    METAUQ_PREFLIGHT_GUARD;
    METAUQ_PRUNE_DECOYS;
    METAUQ_FORECAST_RECOVERY;
    METAUQ_CALIBRATE_REPLICON;
    METAUQ_CALIBRATE_PATHWAYS;
    METAUQ_AUDIT
} from '../modules/metauq/metauq_modules'

include {
    V1_FASTQC;
    V1_MULTIQC;
    V1_EXTRACT_REPLICON_FASTAS;
    V1_MERGE_CONTIG_FEATURES;
    V1_EXTRACT_CRISPR_SPACERS
} from '../modules/qc_sra'

include {
    V1_MEGAHIT_COASSEMBLE;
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
    V1_CHECKV_IPHOP_VIRAL;
    V1_CARVEME_OR_GAPSEQ_GEM;
    V1_MICOM_COMMUNITY_FBA;
    V1_BAKTA_PANAROO_PANGENOME;
    V1_INSTRAIN_COPTR_STRAINS;
    V1_METAPHLAN4_ORTHOGONAL;
    V1_EUK_TIARA_EUKDETECT_EUKCC;
    V1_LONGREAD_HYBRID_ASSEMBLE;
    V1_MACREL_AMP_MINING;
    V1_PHASEFINDER_INVERTONS;
    V1_METACHIP_HGT;
    V1_SPACEPHARER_CRISPR_HOST
} from '../modules/pro_modules'

process V1_FASTP_HOST_CLEAN {
    tag "$meta.id"
    label 'process_medium'
    container 'quay.io/biocontainers/mulled-v2-66534bcbb7031a148b13e2ad42583020b9cd25c4:1679e915ddb9d6b4abda91880c4b48857d471bd8-0'
    publishDir "${params.outdir}/v1_qc/fastp", mode: 'copy', pattern: "*_fastp.{json,html}"

    input:
    tuple val(meta), path(r1), path(r2)
    path(host_index)

    output:
    tuple val(meta), path("${meta.id}_clean_R1.fastq.gz"), path("${meta.id}_clean_R2.fastq.gz"), emit: clean_reads
    tuple val(meta), path("${meta.id}_fastp.json"), path("${meta.id}_fastp.html"),               emit: qc_reports

    script:
    def p0_env = params.osc_envs_root ? "export PATH=\"${params.osc_envs_root}/metauq_phase0/bin:\$PATH\"" : ""
    """
    ${p0_env}
    fastp -i ${r1} -I ${r2} -o qc_R1.fq.gz -O qc_R2.fq.gz -w ${task.cpus} \\
        --json ${meta.id}_fastp.json --html ${meta.id}_fastp.html
    minimap2 -ax sr -t ${task.cpus} ${host_index} qc_R1.fq.gz qc_R2.fq.gz \\
        | samtools fastq -@ ${task.cpus} -f 12 -F 256 \\
            -1 ${meta.id}_clean_R1.fastq.gz -2 ${meta.id}_clean_R2.fastq.gz \\
            -0 /dev/null -s /dev/null -n
    rm -f qc_R1.fq.gz qc_R2.fq.gz
    """

    stub:
    """
    cp ${r1} ${meta.id}_clean_R1.fastq.gz
    cp ${r2} ${meta.id}_clean_R2.fastq.gz
    echo '{"summary":{"before_filtering":{"total_reads":100}}}' > ${meta.id}_fastp.json
    echo '<html>fastp stub</html>' > ${meta.id}_fastp.html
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
    tuple val(meta), path("${meta.id}_sylph.tsv"),           emit: profile
    tuple val(meta), path("${meta.id}_sylph.verified.json"), emit: receipt

    script:
    def p0_env = params.osc_envs_root ? "export PATH=\"${params.osc_envs_root}/metauq_phase0/bin:\$PATH\"" : ""
    """
    ${p0_env}
    sylph profile -t ${task.cpus} ${sylph_db} -1 ${r1} -2 ${r2} -o ${meta.id}_sylph.tsv
    metauq verify-stage --stage sylph_profile --path ${meta.id}_sylph.tsv --kind tsv \\
        --required-cols Genome_file,Eff_cov,Adjusted_ANI --min-records 0 \\
        --input-sources "${r1.name},${r2.name},${sylph_db.name}" \\
        --tool-version "quay.io/biocontainers/sylph:0.8.0--ha6fb395_0" \\
        --db-version "${db_version}" \\
        --receipt ${meta.id}_sylph.verified.json
    """

    stub:
    """
    printf 'Sample_file\\tGenome_file\\tTaxonomic_abundance\\tSequence_abundance\\tAdjusted_ANI\\tEff_cov\\n${meta.id}\\tGCF_000001.fna\\t55.0\\t55.0\\t99.1\\t18.5\\n' > ${meta.id}_sylph.tsv
    echo '{"stage":"sylph_profile","passed":true,"db_version":"${db_version}","status":"stub"}' > ${meta.id}_sylph.verified.json
    """
}

process V1_PRUNED_COMPETITIVE_MAP {
    tag "$meta.id"
    label 'process_medium'
    container 'quay.io/biocontainers/coverm:0.7.0--hb4818e0_2'
    publishDir "${params.outdir}/v1_competitive_map", mode: 'copy'

    input:
    tuple val(meta), path(r1), path(r2), path(pruned_table)
    path(ref_genome_dir)
    val(db_version)

    output:
    tuple val(meta), path("${meta.id}_pruned_abundance.tsv"),     emit: pruned_abundance
    tuple val(meta), path("${meta.id}_retained_refs.txt"),        emit: retained_list
    tuple val(meta), path("${meta.id}_pruned_map.verified.json"), emit: receipt

    script:
    def p0_env = params.osc_envs_root ? "export PATH=\"${params.osc_envs_root}/metauq_phase0/bin:\$PATH\"" : ""
    """
    ${p0_env}
    awk -F'\\t' 'NR>1 && \$2=="retained" {print \$1}' ${pruned_table} > ${meta.id}_retained_refs.txt
    mkdir -p pruned_refs
    while read -r acc; do
        [ -z "\$acc" ] && continue
        for f in ${ref_genome_dir}/\${acc}*.fna ${ref_genome_dir}/\${acc}*.fa ${ref_genome_dir}/\${acc}*.fasta; do
            [ -f "\$f" ] && ln -sf "\$(readlink -f "\$f")" pruned_refs/
        done
    done < ${meta.id}_retained_refs.txt

    if [ "\$(ls -1 pruned_refs | wc -l)" -gt 0 ]; then
        coverm genome -t ${task.cpus} -1 ${r1} -2 ${r2} \\
            --genome-fasta-directory pruned_refs -x fna \\
            -m mean count covered_fraction length \\
            --min-covered-fraction 0 \\
            -o ${meta.id}_pruned_abundance.tsv
    else
        echo -e "Genome\\tMean\\tRead Count\\tCovered Fraction\\tLength" > ${meta.id}_pruned_abundance.tsv
    fi
    metauq verify-stage --stage pruned_competitive_map --path ${meta.id}_pruned_abundance.tsv --kind tsv \\
        --required-cols Genome --min-records 0 \\
        --input-sources "${r1.name},${r2.name},${pruned_table.name}" \\
        --tool-version "quay.io/biocontainers/coverm:0.7.0--hb4818e0_2" \\
        --db-version "${db_version}" \\
        --receipt ${meta.id}_pruned_map.verified.json
    """

    stub:
    """
    echo "GCF_000001" > ${meta.id}_retained_refs.txt
    printf 'Genome\\tMean\\tRead Count\\tCovered Fraction\\tLength\\nGCF_000001\\t18.5\\t12000\\t0.94\\t3200000\\n' > ${meta.id}_pruned_abundance.tsv
    echo '{"stage":"pruned_competitive_map","passed":true,"db_version":"${db_version}","status":"stub"}' > ${meta.id}_pruned_map.verified.json
    """
}

process V1_MEGAHIT_ASSEMBLE {
    tag "$meta.id"
    label 'process_high'
    container 'quay.io/biocontainers/megahit:1.2.9--h43eeafb_5'
    publishDir "${params.outdir}/v1_assembly", mode: 'copy', pattern: "*_{contigs.fa,assembly.verified.json}"

    input:
    tuple val(meta), path(r1), path(r2)

    output:
    tuple val(meta), path("${meta.id}_contigs.fa"),             emit: contigs
    tuple val(meta), path("${meta.id}_assembly.verified.json"), emit: receipt

    script:
    def p0_env = params.osc_envs_root ? "export PATH=\"${params.osc_envs_root}/metauq_phase0/bin:\$PATH\"" : ""
    """
    ${p0_env}
    megahit -1 ${r1} -2 ${r2} -t ${task.cpus} -o megahit_out
    mv megahit_out/final.contigs.fa ${meta.id}_contigs.fa
    rm -rf megahit_out
    metauq verify-stage --stage megahit_assembly --path ${meta.id}_contigs.fa --kind fasta \\
        --min-records 1 \\
        --input-sources "${r1.name},${r2.name}" \\
        --tool-version "quay.io/biocontainers/megahit:1.2.9--h43eeafb_5" \\
        --db-version "denovo" \\
        --receipt ${meta.id}_assembly.verified.json
    """

    stub:
    """
    printf '>contig_1\\nACGTACGTACGT\\n>contig_p1\\nTGCATGCATGCA\\n>contig_v1\\nGGCCAATTGGCC\\n' > ${meta.id}_contigs.fa
    echo '{"stage":"megahit_assembly","passed":true,"status":"stub"}' > ${meta.id}_assembly.verified.json
    """
}

process V1_CONTIG_MAP_STROBEALIGN {
    tag "$meta.id"
    label 'process_medium'
    container 'quay.io/biocontainers/mulled-v2-2b8a3919c85e1650f67924f500f88c21963a4902:latest'

    input:
    tuple val(meta), path(contigs), path(r1), path(r2)

    output:
    tuple val(meta), path("${meta.id}_mapped.sorted.bam"), path("${meta.id}_mapped.sorted.bam.bai"), emit: bam

    script:
    def p0_env = params.osc_envs_root ? "export PATH=\"${params.osc_envs_root}/metauq_phase0/bin:\$PATH\"" : ""
    """
    ${p0_env}
    strobealign -t ${task.cpus} ${contigs} ${r1} ${r2} \\
        | samtools sort -@ 4 -T \${TMPDIR:-.}/${meta.id}_sort -o ${meta.id}_mapped.sorted.bam
    samtools quickcheck ${meta.id}_mapped.sorted.bam
    samtools index -@ 4 ${meta.id}_mapped.sorted.bam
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
    tuple val(meta), path("${meta.id}_bins"),                   emit: bin_dir
    tuple val(meta), path("${meta.id}_contig2bin.tsv"),         emit: contig2bin
    tuple val(meta), path("${meta.id}_semibin2.verified.json"), emit: receipt

    script:
    def p0_env = params.osc_envs_root ? "export PATH=\"${params.osc_envs_root}/metauq_phase0/bin:\$PATH\"" : ""
    def sb_env = params.osc_envs_root ? "export PATH=\"${params.osc_envs_root}/metauq_semibin2/bin:${params.osc_envs_root}/metauq_phase0/bin:\$PATH\"" : ""
    """
    if [ "${params.inject_fault_stage}" = "semibin2" ] && [ -n "${params.inject_fault_marker}" ] && [ ! -f "${params.inject_fault_marker}" ]; then
        mkdir -p "\$(dirname "${params.inject_fault_marker}")"
        touch "${params.inject_fault_marker}"
        echo "[INJECTED FAULT] Simulated SemiBin2 transient failure (exit ${params.inject_fault_exit}) for ${meta.id}" >&2
        exit ${params.inject_fault_exit}
    fi
    ${sb_env}
    SemiBin2 single_easy_bin \\
        -i ${contigs} -b ${bam} -o semibin2_out \\
        --threads ${task.cpus} --environment human_gut
    mkdir -p ${meta.id}_bins
    cp -L semibin2_out/output_bins/*.fa* ${meta.id}_bins/ || true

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
    ${p0_env}
    metauq verify-stage --stage semibin2_binning --path ${meta.id}_contig2bin.tsv --kind tsv \\
        --required-cols contig_id,bin_id --min-records 0 \\
        --input-sources "${contigs.name},${bam.name}" \\
        --tool-version "quay.io/biocontainers/semibin:2.1.0--pyhdfd78af_0" \\
        --db-version "human_gut" \\
        --receipt ${meta.id}_semibin2.verified.json
    """

    stub:
    """
    mkdir -p ${meta.id}_bins
    printf '>contig_1\\nACGTACGTACGT\\n' > ${meta.id}_bins/bin.0.fa
    printf 'contig_id\\tbin_id\\ncontig_1\\tbin.0.fa\\n' > ${meta.id}_contig2bin.tsv
    echo '{"stage":"semibin2_binning","passed":true,"status":"stub"}' > ${meta.id}_semibin2.verified.json
    """
}

process V1_GENOMAD_CLASSIFY {
    tag "$meta.id"
    label 'process_high'
    container 'quay.io/biocontainers/genomad:1.8.0--pyhdfd78af_0'
    publishDir "${params.outdir}/v1_genomad", mode: 'copy'

    input:
    tuple val(meta), path(contigs)
    path(genomad_db)

    output:
    tuple val(meta), path("${meta.id}_plasmid_summary.tsv"),   emit: plasmid_summary
    tuple val(meta), path("${meta.id}_virus_summary.tsv"),     emit: virus_summary
    tuple val(meta), path("${meta.id}_genomad.verified.json"), emit: receipt

    script:
    def p0_env = params.osc_envs_root ? "export PATH=\"${params.osc_envs_root}/metauq_phase0/bin:\$PATH\"" : ""
    def gn_env = params.osc_envs_root ? "export PATH=\"${params.osc_envs_root}/metauq_genomad/bin:${params.osc_envs_root}/metauq_phase0/bin:\$PATH\"" : ""
    """
    ${p0_env}
    python3 - <<'PY'
with open("${contigs}") as fin, open("contigs_ge1kb.fa", "w") as fout:
    hdr, seq = None, []
    for line in fin:
        if line.startswith(">"):
            if hdr is not None and sum(len(s) for s in seq) >= 1000:
                fout.write(hdr + "".join(seq))
            hdr, seq = line, []
        else:
            seq.append(line)
    if hdr is not None and sum(len(s) for s in seq) >= 1000:
        fout.write(hdr + "".join(seq))
PY
    ${gn_env}
    genomad end-to-end --cleanup --enable-score-calibration \\
        --threads ${task.cpus} contigs_ge1kb.fa genomad_out ${genomad_db}
    cp genomad_out/*_summary/*_plasmid_summary.tsv ${meta.id}_plasmid_summary.tsv
    cp genomad_out/*_summary/*_virus_summary.tsv   ${meta.id}_virus_summary.tsv
    rm -f contigs_ge1kb.fa
    ${p0_env}
    metauq verify-stage --stage genomad_classify --path ${meta.id}_plasmid_summary.tsv --kind tsv \\
        --required-cols seq_name,plasmid_score --min-records 0 \\
        --input-sources "${contigs.name},${genomad_db.name}" \\
        --tool-version "quay.io/biocontainers/genomad:1.8.0--pyhdfd78af_0" \\
        --db-version "${genomad_db.name}" \\
        --receipt ${meta.id}_genomad.verified.json
    """

    stub:
    """
    printf 'seq_name\\tplasmid_score\\ncontig_p1\\t0.92\\n' > ${meta.id}_plasmid_summary.tsv
    printf 'seq_name\\tvirus_score\\ncontig_v1\\t0.95\\n' > ${meta.id}_virus_summary.tsv
    echo '{"stage":"genomad_classify","passed":true,"status":"stub"}' > ${meta.id}_genomad.verified.json
    """
}

process V1_CHECKM2_QUALITY {
    tag "$meta.id"
    label 'process_medium'
    container 'quay.io/biocontainers/checkm2:1.0.2--pyh7cba7a3_0'
    publishDir "${params.outdir}/v1_checkm2", mode: 'copy'

    input:
    tuple val(meta), path(bin_dir)
    path(checkm2_db)

    output:
    tuple val(meta), path("${meta.id}_checkm2_quality.tsv"),   emit: quality_report
    tuple val(meta), path("${meta.id}_checkm2.verified.json"), emit: receipt

    script:
    def p0_env = params.osc_envs_root ? "export PATH=\"${params.osc_envs_root}/metauq_phase0/bin:\$PATH\"" : ""
    def cm_env = params.osc_envs_root ? "export PATH=\"${params.osc_envs_root}/metauq_checkm2/bin:${params.osc_envs_root}/metauq_phase0/bin:\$PATH\"" : ""
    """
    ${cm_env}
    if [ "\$(ls -1 ${bin_dir}/*.fa* 2>/dev/null | wc -l)" -gt 0 ]; then
        checkm2 predict --threads ${task.cpus} --input ${bin_dir} --output-directory checkm2_out \\
            --database_path ${checkm2_db}/uniref100.KO.1.dmnd -x fa --force || \\
        checkm2 predict --threads ${task.cpus} --input ${bin_dir} --output-directory checkm2_out \\
            --database_path ${checkm2_db}/uniref100.KO.1.dmnd -x fa.gz --force
        cp checkm2_out/quality_report.tsv ${meta.id}_checkm2_quality.tsv
    else
        echo -e "Name\\tCompleteness\\tContamination" > ${meta.id}_checkm2_quality.tsv
    fi
    ${p0_env}
    metauq verify-stage --stage checkm2_quality --path ${meta.id}_checkm2_quality.tsv --kind tsv \\
        --required-cols Name,Completeness,Contamination --min-records 0 \\
        --input-sources "${bin_dir.name}" \\
        --tool-version "quay.io/biocontainers/checkm2:1.0.2--pyh7cba7a3_0" \\
        --db-version "${checkm2_db.name}" \\
        --receipt ${meta.id}_checkm2.verified.json
    """

    stub:
    """
    printf 'Name\\tCompleteness\\tContamination\\nbin.0\\t95.0\\t0.5\\n' > ${meta.id}_checkm2_quality.tsv
    echo '{"stage":"checkm2_quality","passed":true,"status":"stub"}' > ${meta.id}_checkm2.verified.json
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

workflow V1_REFERENCE_STACK {
    take:
    ch_reads       // [ meta, r1, r2 ]
    ch_long_reads  // [ meta, long_reads ] (empty for short-read)
    host_index
    sylph_db
    candidate_list
    ref_genome_dir
    genomad_db
    checkm2_db
    gunc_db
    gtdbtk_db
    checkv_db
    iphop_db
    bakta_db
    no_feat
    manifest_file
    samplesheet_file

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

    // Resolve tier presets + explicit feature flags
    def is_clinical = params.tier in ['clinical', 'full']
    def is_gem      = params.tier in ['gem_strain', 'full']
    def is_frontier = params.tier in ['frontier', 'full']
    def is_full     = params.tier == 'full'

    def do_fastqc      = params.enable_fastqc
    def do_checkm2     = params.enable_checkm2 && (checkm2_db.name != 'NO_FEATURES' || workflow.stubRun)
    def do_nrmag       = params.enable_nrmag_derep && do_checkm2
    def do_amr         = params.enable_amr || is_clinical
    def do_mobsuite    = params.enable_mobsuite || is_clinical
    def do_bin_refine  = (params.enable_bin_refine || is_clinical) && (checkm2_db.name != 'NO_FEATURES' || workflow.stubRun)
    def do_gunc        = (params.enable_gunc || is_clinical) && (gunc_db.name != 'NO_FEATURES' || workflow.stubRun)
    def do_gtdbtk      = (params.enable_gtdbtk || is_clinical) && (gtdbtk_db.name != 'NO_FEATURES' || workflow.stubRun)
    def do_dram        = params.enable_dram || is_clinical
    def do_bgc         = params.enable_bgc || is_clinical
    def do_virome_host = (params.enable_virome_host || is_clinical) && (checkv_db.name != 'NO_FEATURES' || workflow.stubRun) && (iphop_db.name != 'NO_FEATURES' || workflow.stubRun)
    def do_gem         = params.enable_gem || is_gem
    def do_pangenome   = (params.enable_pangenome || is_gem) && do_nrmag && (bakta_db.name != 'NO_FEATURES' || workflow.stubRun)
    def do_strains     = params.enable_strains || is_gem
    def do_metaphlan4  = params.enable_metaphlan4 || is_gem
    def do_euk         = params.enable_euk || is_full
    def do_amp         = params.enable_amp || is_frontier
    def do_invertons   = params.enable_invertons || is_frontier
    def do_hgt         = (params.enable_hgt || is_frontier) && do_nrmag && do_gtdbtk
    def do_spacepharer = params.enable_spacepharer || is_frontier

    // 1. Pre-QC (FastQC) & Host Decontamination (fastp+minimap2 or Hostile)
    ch_qc_collect = Channel.empty()
    if (do_fastqc) {
        V1_FASTQC(ch_reads_gated)
        ch_qc_collect = ch_qc_collect.mix(V1_FASTQC.out.zip.map { it[1] })
    }

    if (params.dehoster == 'hostile') {
        V1_HOSTILE_DEHOST(ch_reads_gated)
        ch_clean_reads = V1_HOSTILE_DEHOST.out.clean_reads
        ch_qc_collect  = ch_qc_collect.mix(V1_HOSTILE_DEHOST.out.stats.map { it[1] })
    } else if (host_index.name != 'NO_FEATURES') {
        V1_FASTP_HOST_CLEAN(ch_reads_gated, host_index)
        ch_clean_reads = V1_FASTP_HOST_CLEAN.out.clean_reads
        ch_qc_collect  = ch_qc_collect.mix(V1_FASTP_HOST_CLEAN.out.qc_reports.map { it[1] })
    } else {
        ch_clean_reads = ch_reads_gated
    }

    if (do_fastqc || params.dehoster == 'hostile' || host_index.name != 'NO_FEATURES') {
        V1_MULTIQC(ch_qc_collect.collect())
    }

    // 2. Pre-Assembly Profiling -> Zero-Shot Forecast & Decoy Pruning -> Competitive Mapping
    V1_SYLPH_PROFILE(ch_clean_reads, sylph_db, params.db_version)
    METAUQ_FORECAST_RECOVERY(V1_SYLPH_PROFILE.out.profile)
    METAUQ_PRUNE_DECOYS(
        V1_SYLPH_PROFILE.out.profile.map { meta, prof -> tuple(meta, prof, candidate_list) }
    )

    ch_for_pruned_map = ch_clean_reads.join(METAUQ_PRUNE_DECOYS.out.pruned_table)
    V1_PRUNED_COMPETITIVE_MAP(ch_for_pruned_map, ref_genome_dir, params.db_version)

    if (do_metaphlan4) {
        V1_METAPHLAN4_ORTHOGONAL(ch_clean_reads)
    }

    // 3. Assembly (Short-Read Single / Grouped / Co-Assembly OR Tier 5 Long-Read / Hybrid)
    def ch_contigs = Channel.empty()
    def ch_sample_contigs = Channel.empty()
    def ch_for_align = Channel.empty()
    def ch_asm_receipts = Channel.empty()

    if (params.read_type in ['hifi', 'ont', 'hybrid']) {
        ch_lr_join = ch_long_reads.join(ch_clean_reads)
        V1_LONGREAD_HYBRID_ASSEMBLE(ch_lr_join)
        ch_contigs        = V1_LONGREAD_HYBRID_ASSEMBLE.out.contigs
        ch_sample_contigs = ch_contigs
        ch_for_align      = ch_contigs.join(ch_clean_reads)
        ch_asm_receipts   = V1_LONGREAD_HYBRID_ASSEMBLE.out.receipt.map { it[1] }
    } else if (params.assembly_mode in ['grouped', 'coassembly']) {
        ch_grouped_reads = ch_clean_reads
            .map { meta, r1, r2 ->
                def grp = (params.assembly_mode == 'coassembly') ? 'cohort_coasm' : (meta.group ?: 'group_all')
                tuple(grp, r1, r2)
            }
            .groupTuple()
        V1_MEGAHIT_COASSEMBLE(ch_grouped_reads)
        ch_contigs = V1_MEGAHIT_COASSEMBLE.out.contigs
        ch_asm_receipts = V1_MEGAHIT_COASSEMBLE.out.receipt.map { it[1] }

        ch_contigs_by_group = ch_contigs.map { meta, fa -> tuple(meta.id, fa) }
        ch_reads_by_group   = ch_clean_reads.map { meta, r1, r2 ->
            def grp = (params.assembly_mode == 'coassembly') ? 'cohort_coasm' : (meta.group ?: 'group_all')
            tuple(grp, meta, r1, r2)
        }
        ch_for_align = ch_contigs_by_group
            .combine(ch_reads_by_group, by: 0)
            .map { grp, contigs, meta, r1, r2 -> tuple(meta, contigs, r1, r2) }
        ch_sample_contigs = ch_for_align.map { meta, contigs, r1, r2 -> tuple(meta, contigs) }
    } else {
        V1_MEGAHIT_ASSEMBLE(ch_clean_reads)
        ch_contigs        = V1_MEGAHIT_ASSEMBLE.out.contigs
        ch_sample_contigs = ch_contigs
        ch_for_align      = ch_contigs.join(ch_clean_reads)
        ch_asm_receipts   = V1_MEGAHIT_ASSEMBLE.out.receipt.map { it[1] }
    }

    // 4. Alignment -> Deep Binning (SemiBin2 + optional COMEBin & Binette) + geNomad Virome/Plasmidome
    V1_CONTIG_MAP_STROBEALIGN(ch_for_align)

    ch_for_bin = ch_sample_contigs.join(V1_CONTIG_MAP_STROBEALIGN.out.bam)
    V1_SEMIBIN2_BIN(ch_for_bin)

    if (do_bin_refine) {
        V1_COMEBIN_BIN(ch_for_bin)
        ch_for_refine = ch_sample_contigs
            .join(V1_SEMIBIN2_BIN.out.bin_dir)
            .join(V1_COMEBIN_BIN.out.bin_dir)
        V1_BINETTE_REFINE(ch_for_refine, checkm2_db)
        ch_final_bins = V1_BINETTE_REFINE.out.bin_dir
    } else {
        ch_final_bins = V1_SEMIBIN2_BIN.out.bin_dir
    }

    V1_GENOMAD_CLASSIFY(ch_sample_contigs, genomad_db)

    // 5. MAG Quality (CheckM2), Chimera (GUNC), Taxonomy (GTDB-Tk), and Cohort skani 95% ANI nrMAG Catalog
    if (do_checkm2) {
        V1_CHECKM2_QUALITY(ch_final_bins, checkm2_db)
    }
    if (do_gunc) {
        V1_GUNC_CHIMERA(ch_final_bins, gunc_db)
    }
    if (do_gtdbtk) {
        V1_GTDBTK_CLASSIFY(ch_final_bins, gtdbtk_db)
    }
    if (do_nrmag) {
        V1_DEREP_NRMAG_SKANI(
            ch_final_bins.map { it[1] }.collect(),
            V1_CHECKM2_QUALITY.out.quality_report.map { it[1] }.collect()
        )
        V1_QUANTIFY_NRMAG_MATRIX(ch_clean_reads, V1_DEREP_NRMAG_SKANI.out.nrmag_dir)
    }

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
    if (do_mobsuite || do_virome_host || do_spacepharer) {
        ch_rep_extract = ch_sample_contigs
            .join(V1_GENOMAD_CLASSIFY.out.plasmid_summary)
            .join(V1_GENOMAD_CLASSIFY.out.virus_summary)
        V1_EXTRACT_REPLICON_FASTAS(ch_rep_extract)

        if (do_mobsuite) {
            V1_MOBSUITE_PLASMID_TYPE(V1_EXTRACT_REPLICON_FASTAS.out.plasmid_fasta)
        }
        if (do_virome_host) {
            V1_CHECKV_IPHOP_VIRAL(V1_EXTRACT_REPLICON_FASTAS.out.virus_fasta, checkv_db, iphop_db)
        }
        if (do_spacepharer) {
            V1_EXTRACT_CRISPR_SPACERS(ch_sample_contigs)
            ch_sp_in = V1_EXTRACT_CRISPR_SPACERS.out.spacers
                .join(V1_EXTRACT_REPLICON_FASTAS.out.virus_fasta)
            V1_SPACEPHARER_CRISPR_HOST(ch_sp_in)
        }
    }

    // 8. Metabolism, GEMs/MICOM, Pangenome, Strains, Eukaryotes & Frontier HGT/Invertons
    if (do_dram) {
        V1_DRAM_METABOLISM(ch_final_bins)
    }
    if (do_bgc) {
        V1_GUTSMASH_ANTISMASH_DBCAN(ch_final_bins)
    }
    if (do_gem) {
        V1_CARVEME_OR_GAPSEQ_GEM(ch_final_bins)
        V1_MICOM_COMMUNITY_FBA(
            V1_PRUNED_COMPETITIVE_MAP.out.pruned_abundance.map { it[1] }.collect(),
            V1_CARVEME_OR_GAPSEQ_GEM.out.gem_dir.map { it[1] }.collect()
        )
    }
    if (do_pangenome) {
        V1_BAKTA_PANAROO_PANGENOME(V1_DEREP_NRMAG_SKANI.out.nrmag_dir, bakta_db)
    }
    if (do_strains) {
        ch_strain_in = V1_CONTIG_MAP_STROBEALIGN.out.bam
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

    // 9. Unified Cohort Evidence Ledger & Interactive HTML Audit Report (with all stage provenance receipts)
    ch_all = Channel.empty()
        .mix(METAUQ_PRUNE_DECOYS.out.pruned_table.map { it[1] })
        .mix(METAUQ_FORECAST_RECOVERY.out.forecast.map { it[1] })
        .mix(METAUQ_CALIBRATE_REPLICON.out.contigs.map { it[1] })
        .mix(METAUQ_CALIBRATE_REPLICON.out.summary.map { it[1] })
        .mix(V1_SYLPH_PROFILE.out.receipt.map { it[1] })
        .mix(V1_PRUNED_COMPETITIVE_MAP.out.receipt.map { it[1] })
        .mix(ch_asm_receipts)
        .mix(V1_SEMIBIN2_BIN.out.receipt.map { it[1] })
        .mix(V1_GENOMAD_CLASSIFY.out.receipt.map { it[1] })
        .collect()

    METAUQ_AUDIT(ch_all, manifest_file, samplesheet_file)

    emit:
    pruned_abundance = V1_PRUNED_COMPETITIVE_MAP.out.pruned_abundance
    ledger           = METAUQ_AUDIT.out.ledger_json
    report           = METAUQ_AUDIT.out.html_report
}
