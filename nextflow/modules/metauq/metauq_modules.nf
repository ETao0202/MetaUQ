// Atomic MetaUQ DSL2 Modules (all 5 calibration commands)
// Ready to `include` directly inside nf-core/mag, MetaFlowX, or MetaUQ V1 Stack.

process METAUQ_PRUNE_DECOYS {
    tag "$meta.id"
    label 'process_single'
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
}

process METAUQ_FORECAST_RECOVERY {
    tag "$meta.id"
    label 'process_single'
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
}

process METAUQ_CALIBRATE_REPLICON {
    tag "$meta.id"
    label 'process_single'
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
}

process METAUQ_CALIBRATE_PATHWAYS {
    tag "$meta.id"
    label 'process_single'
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
}

process METAUQ_AUDIT {
    tag "cohort_audit"
    label 'process_single'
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
}
