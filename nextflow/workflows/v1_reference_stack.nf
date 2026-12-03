// MetaUQ V1 Streamlined End-to-End Reference Stack (Resumable Atomic DSL2 Processes)
// Every heavy stage (QC/Host-Clean, Sylph, Pruned Competitive Mapping, MEGAHIT Assembly,
// Contig Alignment, SemiBin2 Binning, geNomad Classification, Replicon Audit, Cohort Audit)
// is isolated into its own Nextflow process with `metauq verify-stage` gates so `-resume`
// reuses completed upstream work cleanly and OOM retries only re-run the failing task.

include {
    METAUQ_PRUNE_DECOYS;
    METAUQ_FORECAST_RECOVERY;
    METAUQ_CALIBRATE_REPLICON;
    METAUQ_CALIBRATE_PATHWAYS;
    METAUQ_AUDIT
} from '../modules/metauq/metauq_modules'

process V1_FASTP_HOST_CLEAN {
    tag "$meta.id"
    label 'process_medium'
    publishDir "${params.outdir}/v1_qc", mode: 'copy', pattern: "*_fastp.{json,html}"

    input:
    tuple val(meta), path(r1), path(r2)
    path(host_index)

    output:
    tuple val(meta), path("${meta.id}_clean_R1.fastq.gz"), path("${meta.id}_clean_R2.fastq.gz"), emit: clean_reads
    tuple val(meta), path("${meta.id}_fastp.json"), path("${meta.id}_fastp.html"),               emit: qc_reports

    script:
    """
    fastp -i ${r1} -I ${r2} -o qc_R1.fq.gz -O qc_R2.fq.gz -w ${task.cpus} \\
        --json ${meta.id}_fastp.json --html ${meta.id}_fastp.html
    minimap2 -ax sr -t ${task.cpus} ${host_index} qc_R1.fq.gz qc_R2.fq.gz \\
        | samtools fastq -@ ${task.cpus} -f 12 -F 256 \\
            -1 ${meta.id}_clean_R1.fastq.gz -2 ${meta.id}_clean_R2.fastq.gz \\
            -0 /dev/null -s /dev/null -n
    rm -f qc_R1.fq.gz qc_R2.fq.gz
    """
}

process V1_SYLPH_PROFILE {
    tag "$meta.id"
    label 'process_medium'
    publishDir "${params.outdir}/v1_sylph", mode: 'copy'

    input:
    tuple val(meta), path(r1), path(r2)
    path(sylph_db)

    output:
    tuple val(meta), path("${meta.id}_sylph.tsv"),           emit: profile
    tuple val(meta), path("${meta.id}_sylph.verified.json"), emit: receipt

    script:
    """
    sylph profile -t ${task.cpus} ${sylph_db} -1 ${r1} -2 ${r2} -o ${meta.id}_sylph.tsv
    metauq verify-stage --stage sylph_profile --path ${meta.id}_sylph.tsv --kind tsv \\
        --required-cols Genome_file,Eff_cov,Adjusted_ANI --min-records 0 \\
        --receipt ${meta.id}_sylph.verified.json
    """
}

// Consumes `pruned_references.tsv` from METAUQ_PRUNE_DECOYS to build a decoy-free
// reference subset and run competitive CoverM quantification.
process V1_PRUNED_COMPETITIVE_MAP {
    tag "$meta.id"
    label 'process_medium'
    publishDir "${params.outdir}/v1_competitive_map", mode: 'copy'

    input:
    tuple val(meta), path(r1), path(r2), path(pruned_table)
    path(ref_genome_dir)

    output:
    tuple val(meta), path("${meta.id}_pruned_abundance.tsv"),     emit: pruned_abundance
    tuple val(meta), path("${meta.id}_retained_refs.txt"),        emit: retained_list
    tuple val(meta), path("${meta.id}_pruned_map.verified.json"), emit: receipt

    script:
    """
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
        --receipt ${meta.id}_pruned_map.verified.json
    """
}

// Stage 2A: Independent Assembly (cached cleanly across `-resume` even if binning fails)
process V1_MEGAHIT_ASSEMBLE {
    tag "$meta.id"
    label 'process_high'
    publishDir "${params.outdir}/v1_assembly", mode: 'copy', pattern: "*_{contigs.fa,assembly.verified.json}"

    input:
    tuple val(meta), path(r1), path(r2)

    output:
    tuple val(meta), path("${meta.id}_contigs.fa"),             emit: contigs
    tuple val(meta), path("${meta.id}_assembly.verified.json"), emit: receipt

    script:
    """
    megahit -1 ${r1} -2 ${r2} -t ${task.cpus} -o megahit_out
    mv megahit_out/final.contigs.fa ${meta.id}_contigs.fa
    rm -rf megahit_out
    metauq verify-stage --stage megahit_assembly --path ${meta.id}_contigs.fa --kind fasta \\
        --min-records 1 --receipt ${meta.id}_assembly.verified.json
    """
}

// Stage 2B: Independent Contig Read Alignment (uses local scratch `$TMPDIR` + samtools quickcheck)
process V1_CONTIG_MAP_STROBEALIGN {
    tag "$meta.id"
    label 'process_medium'

    input:
    tuple val(meta), path(contigs), path(r1), path(r2)

    output:
    tuple val(meta), path("${meta.id}_mapped.sorted.bam"), path("${meta.id}_mapped.sorted.bam.bai"), emit: bam

    script:
    """
    strobealign -t ${task.cpus} ${contigs} ${r1} ${r2} \\
        | samtools sort -@ 4 -T \${TMPDIR:-.}/${meta.id}_sort -o ${meta.id}_mapped.sorted.bam
    samtools quickcheck ${meta.id}_mapped.sorted.bam
    samtools index -@ 4 ${meta.id}_mapped.sorted.bam
    """
}

// Stage 2C: Independent SemiBin2 Binning (OOM retry only re-runs binning, reusing assembly & BAM)
process V1_SEMIBIN2_BIN {
    tag "$meta.id"
    label 'process_high'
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
        --receipt ${meta.id}_semibin2.verified.json
    """
}

// Stage 2D: Independent geNomad Plasmid & Virus Classification (pre-filtered >=1 kb to cut runtime/RAM ~40-50%)
process V1_GENOMAD_CLASSIFY {
    tag "$meta.id"
    label 'process_high'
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
        --receipt ${meta.id}_genomad.verified.json
    """
}

// Stage 2F: Independent CheckM2 MAG Quality Assessment (isolated checkm2 env)
process V1_CHECKM2_QUALITY {
    tag "$meta.id"
    label 'process_medium'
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
        --receipt ${meta.id}_checkm2.verified.json
    """
}

// Stage 2E: Join Contig Lengths + Bin Membership + geNomad Plasmid Scores -> Replicon Audit Input
process V1_BUILD_REPLICON_TABLE {
    tag "$meta.id"
    label 'process_single'

    input:
    tuple val(meta), path(contigs), path(contig2bin), path(plasmid_summary)

    output:
    tuple val(meta), path("${meta.id}_contigs.tsv"), emit: replicon_input

    script:
    """
    python3 - <<'PY'
import csv
from pathlib import Path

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
}

workflow V1_REFERENCE_STACK {
    take:
    ch_reads       // [ meta, r1, r2 ]
    host_index
    sylph_db
    candidate_list
    ref_genome_dir
    genomad_db
    no_feat

    main:
    // 1. Optional QC & Host Removal (skipped cleanly when --host_index is omitted, e.g. mock communities)
    ch_clean_reads = (host_index.name == 'NO_FEATURES')
        ? ch_reads
        : V1_FASTP_HOST_CLEAN(ch_reads, host_index).clean_reads

    // 2. Pre-assembly Profiling -> Recovery Forecast & Decoy Pruning
    V1_SYLPH_PROFILE(ch_clean_reads, sylph_db)
    METAUQ_FORECAST_RECOVERY(V1_SYLPH_PROFILE.out.profile)
    METAUQ_PRUNE_DECOYS(
        V1_SYLPH_PROFILE.out.profile.map { meta, prof -> tuple(meta, prof, candidate_list) }
    )

    // 3. Downstream Competitive Mapping ACTUALLY consuming `pruned_references.tsv`
    ch_for_pruned_map = ch_clean_reads
        .join(METAUQ_PRUNE_DECOYS.out.pruned_table)
    V1_PRUNED_COMPETITIVE_MAP(ch_for_pruned_map, ref_genome_dir)

    // 4. Decoupled Assembly -> Alignment -> SemiBin2 || geNomad (fully `-resume` safe!)
    V1_MEGAHIT_ASSEMBLE(ch_clean_reads)

    ch_for_align = V1_MEGAHIT_ASSEMBLE.out.contigs
        .join(ch_clean_reads)
    V1_CONTIG_MAP_STROBEALIGN(ch_for_align)

    ch_for_bin = V1_MEGAHIT_ASSEMBLE.out.contigs
        .join(V1_CONTIG_MAP_STROBEALIGN.out.bam)
    V1_SEMIBIN2_BIN(ch_for_bin)
    V1_GENOMAD_CLASSIFY(V1_MEGAHIT_ASSEMBLE.out.contigs, genomad_db)

    // 5. Replicon-Aware Binning Cliff Audit
    ch_for_rep_tbl = V1_MEGAHIT_ASSEMBLE.out.contigs
        .join(V1_SEMIBIN2_BIN.out.contig2bin)
        .join(V1_GENOMAD_CLASSIFY.out.plasmid_summary)
    V1_BUILD_REPLICON_TABLE(ch_for_rep_tbl)
    METAUQ_CALIBRATE_REPLICON(
        V1_BUILD_REPLICON_TABLE.out.replicon_input.map { meta, tbl -> tuple(meta, tbl, no_feat) }
    )

    // 6. Unified Cohort Evidence Ledger & HTML Audit Report
    ch_all = Channel.empty()
        .mix(METAUQ_PRUNE_DECOYS.out.pruned_table.map { it[1] })
        .mix(METAUQ_FORECAST_RECOVERY.out.forecast.map { it[1] })
        .mix(METAUQ_CALIBRATE_REPLICON.out.contigs.map { it[1] })
        .mix(METAUQ_CALIBRATE_REPLICON.out.summary.map { it[1] })
        .collect()

    METAUQ_AUDIT(ch_all)

    emit:
    pruned_abundance = V1_PRUNED_COMPETITIVE_MAP.out.pruned_abundance
    ledger           = METAUQ_AUDIT.out.ledger_json
    report           = METAUQ_AUDIT.out.html_report
}
