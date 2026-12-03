// Atomic MetaUQ v1.0.0 DSL2 Modules (all 5 calibration & audit commands)
// Portable across Docker, Apptainer/Singularity, Conda, and OSC Micromamba.

process METAUQ_PRUNE_DECOYS {
    tag "$meta.id"
    label 'process_single'
    container "${params.metauq_container}"
    publishDir "${params.outdir}/01_prune_decoys", mode: 'copy'

    input:
    tuple val(meta), path(sylph_profile), path(candidate_list)

    output:
    tuple val(meta), path("${meta.id}_pruned_references.tsv"), emit: pruned_table

    script:
    """
    metauq prune-decoys \\
        --sylph-profile ${sylph_profile} \\
        --candidates ${candidate_list} \\
        --output ${meta.id}_pruned_references.tsv
    """

    stub:
    """
    printf 'accession\\tstatus\\treason\\nGCF_000001\\tretained\\tstub\\n' > ${meta.id}_pruned_references.tsv
    """
}

process METAUQ_FORECAST_RECOVERY {
    tag "$meta.id"
    label 'process_single'
    container "${params.metauq_container}"
    publishDir "${params.outdir}/02_forecast_recovery", mode: 'copy'

    input:
    tuple val(meta), path(sylph_profile)

    output:
    tuple val(meta), path("${meta.id}_ko_recovery_forecast.tsv"), emit: forecast

    script:
    """
    metauq forecast-recovery \\
        --sylph-profile ${sylph_profile} \\
        --output ${meta.id}_ko_recovery_forecast.tsv
    """

    stub:
    """
    printf 'sample_id\\tgenome\\teff_cov\\tpred_ko_recall\\n${meta.id}\\tGCF_000001\\t15.0\\t0.92\\n' > ${meta.id}_ko_recovery_forecast.tsv
    """
}

process METAUQ_CALIBRATE_REPLICON {
    tag "$meta.id"
    label 'process_single'
    container "${params.metauq_container}"
    publishDir "${params.outdir}/03_calibrate_replicon", mode: 'copy'

    input:
    tuple val(meta), path(contig_table), path(feature_table)

    output:
    tuple val(meta), path("${meta.id}_replicon_contigs.tsv"), emit: contigs
    tuple val(meta), path("${meta.id}_replicon_summary.tsv"), emit: summary

    script:
    def feat_arg = feature_table.name != 'NO_FEATURES' ? "--feature-table ${feature_table}" : ""
    """
    metauq calibrate-replicon \\
        --input ${contig_table} \\
        --out-contigs ${meta.id}_replicon_contigs.tsv \\
        --out-summary ${meta.id}_replicon_summary.tsv \\
        --plasmid-threshold ${params.plasmid_threshold} \\
        ${feat_arg}
    """

    stub:
    """
    printf 'contig_id\\tlength_bp\\treplicon_class\\trescued\\ncontig_p1\\t5000\\tplasmid\\ttrue\\n' > ${meta.id}_replicon_contigs.tsv
    printf 'sample_id\\tplasmid_rescued_count\\n${meta.id}\\t1\\n' > ${meta.id}_replicon_summary.tsv
    """
}

process METAUQ_CALIBRATE_PATHWAYS {
    tag "$meta.id"
    label 'process_single'
    container "${params.metauq_container}"
    publishDir "${params.outdir}/04_calibrate_pathways", mode: 'copy'

    input:
    tuple val(meta), path(pathway_table)

    output:
    tuple val(meta), path("${meta.id}_calibrated_pathways.tsv"), emit: pathways

    script:
    def focus_arg = params.focus_modules ? "--focus-modules '${params.focus_modules}'" : ""
    """
    metauq calibrate-pathways \\
        --input ${pathway_table} \\
        --output ${meta.id}_calibrated_pathways.tsv \\
        --tau ${params.pathway_tau} \\
        ${focus_arg}
    """

    stub:
    """
    printf 'module_id\\tcalibrated_completeness\\nM00176\\t0.95\\n' > ${meta.id}_calibrated_pathways.tsv
    """
}

process METAUQ_AUDIT {
    tag "cohort_audit"
    label 'process_single'
    container "${params.metauq_container}"
    publishDir "${params.outdir}/05_cohort_audit", mode: 'copy'

    input:
    path(stage_files)

    output:
    path("cohort_evidence_ledger.json"), emit: ledger_json
    path("cohort_evidence_summary.tsv"), emit: summary_tsv
    path("metauq_report.html"),          emit: html_report
    path("exports/*"), optional: true,   emit: exports

    script:
    def parslet_arg = params.export_parslet ? "--export-parslet" : ""
    """
    mkdir -p staged_inputs
    cp -L ${stage_files} staged_inputs/
    metauq audit \\
        --input-dir staged_inputs \\
        --output-dir . \\
        --fp-budget ${params.fp_budget} \\
        --stack "${params.stack_label}" \\
        ${parslet_arg}
    """

    stub:
    """
    mkdir -p exports
    echo '{"version":"1.0.0","status":"stub"}' > cohort_evidence_ledger.json
    printf 'sample_id\\tassembly_grade\\nS01\\tA\\n' > cohort_evidence_summary.tsv
    echo '<html><body>MetaUQ Audit Stub</body></html>' > metauq_report.html
    """
}
