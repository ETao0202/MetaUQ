// Atomic MetaUQ v1.1.0 DSL2 Modules (Preflight Guard + Native nf-core/mag Ingest + 5 Calibration/Audit Commands)
// Portable across Docker, Apptainer/Singularity, Conda, and OSC Micromamba.

process METAUQ_PREFLIGHT_GUARD {
    tag "preflight_guard"
    label 'process_single'
    container "${params.metauq_container}"
    publishDir "${params.outdir}/00_preflight_guard", mode: 'copy'
    errorStrategy 'terminate'

    input:
    path(manifest_file, stageAs: 'manifest_in.tsv')
    path(samplesheet_file, stageAs: 'samplesheet_in.csv')

    output:
    path("preflight_guard_report.json"), emit: report_json
    path("guard_ok.flag"),               emit: guard_ok

    script:
    def p0_env = params.osc_envs_root ? "export PATH=\"${params.osc_envs_root}/metauq_phase0/bin:\$PATH\"" : ""
    """
    ${p0_env}
    SS_ARG=""
    if [ -s "${samplesheet_file}" ] && [ "\$(tr -d '[:space:]' < "${samplesheet_file}" | wc -c)" -gt 0 ]; then
        SS_ARG="--samplesheet ${samplesheet_file}"
    fi
    metauq preflight-guard \\
        --manifest ${manifest_file} \\
        \${SS_ARG} \\
        --output-dir .
    touch guard_ok.flag
    """

    stub:
    """
    echo '{"guardrail_status":"PASSED","n_violations":0,"violations":[]}' > preflight_guard_report.json
    touch guard_ok.flag
    """
}

process METAUQ_INGEST_NFCORE_MAG {
    tag "ingest_nfcore_mag"
    label 'process_single'
    container "${params.metauq_container}"
    publishDir "${params.outdir}/00_ingested_nfcore_mag", mode: 'copy'

    input:
    path(nfcore_dir)

    output:
    path("ingested/*_contigs.tsv"),  emit: contigs
    path("ingested/*_sylph.tsv"),    optional: true, emit: sylph
    path("ingested/*_pathways.tsv"), optional: true, emit: pathways

    script:
    def p0_env = params.osc_envs_root ? "export PATH=\"${params.osc_envs_root}/metauq_phase0/bin:\$PATH\"" : ""
    """
    ${p0_env}
    metauq ingest-nfcore-mag --nfcore-dir ${nfcore_dir} --output-dir ingested
    """

    stub:
    """
    mkdir -p ingested
    printf 'contig_id\\tlength_bp\\tbin_id\\tplasmid_score\\ncontig_1\\t25000\\tbin.1.fa\\t0.0100\\n' > ingested/S01_contigs.tsv
    """
}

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
    def p0_env = params.osc_envs_root ? "export PATH=\"${params.osc_envs_root}/metauq_phase0/bin:\$PATH\"" : ""
    """
    ${p0_env}
    metauq prune-decoys \\
        --sylph-profile ${sylph_profile} \\
        --candidates ${candidate_list} \\
        --min-adjusted-ani ${params.prune_min_ani} \\
        --min-eff-cov ${params.prune_min_eff_cov} \\
        --min-containment-frac ${params.prune_min_containment_frac} \\
        --max-reassigned-frac ${params.prune_max_reassigned_frac} \\
        --output ${meta.id}_pruned_references.tsv
    """

    stub:
    """
    printf 'accession\\tstatus\\treason\\tread_theft_risk\\tattribution_uncertainty\\nGCF_000001\\tretained\\tstub\\t0.0100\\t0.0200\\nGCF_000002\\tpruned\\tnot_detected_by_sylph\\t1.0000\\t1.0000\\n' > ${meta.id}_pruned_references.tsv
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
    def p0_env = params.osc_envs_root ? "export PATH=\"${params.osc_envs_root}/metauq_phase0/bin:\$PATH\"" : ""
    """
    ${p0_env}
    metauq forecast-recovery \\
        --sylph-profile ${sylph_profile} \\
        --output ${meta.id}_ko_recovery_forecast.tsv
    """

    stub:
    """
    printf 'sample_id\\tgenome\\teff_cov\\texpected_ko_recall\\trisk_tier\\n${meta.id}\\tGCF_000001\\t15.0\\t0.92\\trecoverable\\n' > ${meta.id}_ko_recovery_forecast.tsv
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
    def p0_env = params.osc_envs_root ? "export PATH=\"${params.osc_envs_root}/metauq_phase0/bin:\$PATH\"" : ""
    def feat_arg = feature_table.name != 'NO_FEATURES' ? "--feature-table ${feature_table}" : ""
    """
    ${p0_env}
    metauq calibrate-replicon \\
        --input ${contig_table} \\
        --out-contigs ${meta.id}_replicon_contigs.tsv \\
        --out-summary ${meta.id}_replicon_summary.tsv \\
        --plasmid-threshold ${params.plasmid_threshold} \\
        ${feat_arg}
    """

    stub:
    """
    printf 'contig_id\\tlength_bp\\tbin_id\\tplasmid_score\\treplicon_class\\tmetauq_action\\ncontig_p1\\t5000\\tunbinned\\t0.92\\tplasmid\\tunbinned_plasmid_rescue\\n' > ${meta.id}_replicon_contigs.tsv
    printf 'replicon_class\\ttotal_contigs\\tbinned_contigs\\tbp_retention\\tunbinned_rescue_contigs\\trescued_feature_count\\nchromosome\\t1\\t1\\t1.0000\\t0\\t0\\nplasmid\\t1\\t0\\t0.0000\\t1\\t0\\n' > ${meta.id}_replicon_summary.tsv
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
    def p0_env = params.osc_envs_root ? "export PATH=\"${params.osc_envs_root}/metauq_phase0/bin:\$PATH\"" : ""
    def focus_arg = params.focus_modules ? "--focus-modules '${params.focus_modules}'" : ""
    """
    ${p0_env}
    metauq calibrate-pathways \\
        --input ${pathway_table} \\
        --output ${meta.id}_calibrated_pathways.tsv \\
        --tau ${params.pathway_tau} \\
        ${focus_arg}
    """

    stub:
    """
    printf 'bin_id\\tmodule\\tobserved\\tprior_calibrated\\tmetauq_calibrated\\tfp_risk_bound\\timputation_gate\\tfocus_flag\\nbin.0\\tM00176\\t0.90\\t0.95\\t0.950000\\t0.0010\\tobserved_positive\\tstandard\\n' > ${meta.id}_calibrated_pathways.tsv
    """
}

process METAUQ_VERIFY_STAGE {
    tag "${meta.id}:${stage}"
    label 'process_single'
    container "${params.metauq_container}"
    publishDir "${params.outdir}/00_stage_receipts", mode: 'copy'

    input:
    tuple val(meta), val(stage), path(target_file), val(kind), val(required_cols), val(min_records), val(input_sources), val(tool_version), val(db_version)

    output:
    tuple val(meta), path("${meta.id}_${stage}.verified.json"), emit: receipt

    script:
    def p0_env = params.osc_envs_root ? "export PATH=\"${params.osc_envs_root}/metauq_phase0/bin:\$PATH\"" : ""
    def req_arg = required_cols ? "--required-cols '${required_cols}'" : ""
    """
    ${p0_env}
    metauq verify-stage --stage '${stage}' --path '${target_file}' --kind '${kind}' \\
        ${req_arg} --min-records ${min_records} \\
        --input-sources '${input_sources}' \\
        --tool-version '${tool_version}' \\
        --db-version '${db_version}' \\
        --receipt '${meta.id}_${stage}.verified.json'
    """

    stub:
    """
    echo '{"stage":"${stage}","passed":true,"db_version":"${db_version}","status":"stub"}' > '${meta.id}_${stage}.verified.json'
    """
}

process METAUQ_VERIFY_REFERENCE_MAP {
    tag "${meta.id}:${arm}"
    label 'process_single'
    container "${params.metauq_container}"
    publishDir "${params.outdir}/v1_competitive_map", mode: 'copy'

    input:
    tuple val(meta), val(arm), path(profile), val(receipt_sources)
    val(db_version)

    output:
    tuple val(meta), path("${meta.id}_${arm}_map.verified.json"), emit: receipt

    script:
    def p0_env = params.osc_envs_root ? "export PATH=\"${params.osc_envs_root}/metauq_phase0/bin:\$PATH\"" : ""
    """
    ${p0_env}
    metauq verify-stage --stage '${arm}_competitive_map' --path '${profile}' --kind tsv \\
        --required-cols Genome --min-records 0 --input-sources '${receipt_sources}' \\
        --tool-version 'quay.io/biocontainers/coverm:0.7.0--hb4818e0_2' --db-version '${db_version}' \\
        --receipt '${meta.id}_${arm}_map.verified.json'
    """

    stub:
    """
    echo '{"stage":"${arm}_competitive_map","passed":true,"db_version":"${db_version}","status":"stub"}' > ${meta.id}_${arm}_map.verified.json
    """
}

process METAUQ_PLAN_REFERENCE_REVIEW {
    label 'process_single'
    container "${params.metauq_container}"
    publishDir "${params.outdir}/v1_reference_comparison", mode: 'copy'

    input:
    path(pruning_tables)
    val(limit)
    val(threshold)

    output:
    path('reference_review_plan.tsv'), emit: decisions
    path('reference_review_plan.json'), emit: json

    script:
    def p0_env = params.osc_envs_root ? "export PATH=\"${params.osc_envs_root}/metauq_phase0/bin:\$PATH\"" : ""
    """
    ${p0_env}
    metauq plan-reference-review --limit ${limit} --threshold ${threshold} \\
        --output reference_review_plan.tsv --json reference_review_plan.json -- ./*_pruned_references.tsv
    """

    stub:
    def p0_env = params.osc_envs_root ? "export PATH=\"${params.osc_envs_root}/metauq_phase0/bin:\$PATH\"" : ""
    """
    ${p0_env}
    metauq plan-reference-review --limit ${limit} --threshold ${threshold} \\
        --output reference_review_plan.tsv --json reference_review_plan.json -- ./*_pruned_references.tsv
    """
}

process METAUQ_COMPARE_REFERENCES {
    tag "$meta.id"
    label 'process_single'
    container "${params.metauq_container}"
    publishDir "${params.outdir}/v1_reference_comparison", mode: 'copy'

    input:
    tuple val(meta), path(full_profile), path(pruned_profile), path(candidates)
    path(truth)
    val(db_version)

    output:
    tuple val(meta), path("${meta.id}_reference_comparison.tsv"), emit: summary
    tuple val(meta), path("${meta.id}_reference_comparison_detail.tsv"), emit: details
    tuple val(meta), path("${meta.id}_reference_comparison.json"), emit: json

    script:
    def p0_env = params.osc_envs_root ? "export PATH=\"${params.osc_envs_root}/metauq_phase0/bin:\$PATH\"" : ""
    def truth_arg = truth.name == 'NO_FEATURES' ? '' : "--truth '${truth}'"
    """
    ${p0_env}
    metauq compare-references --sample-id '${meta.id}' --reference-version '${db_version}' \\
        --candidates '${candidates}' --full '${full_profile}' --pruned '${pruned_profile}' \\
        --summary ${meta.id}_reference_comparison.tsv --details ${meta.id}_reference_comparison_detail.tsv \\
        --json ${meta.id}_reference_comparison.json ${truth_arg}
    """

    stub:
    def p0_env = params.osc_envs_root ? "export PATH=\"${params.osc_envs_root}/metauq_phase0/bin:\$PATH\"" : ""
    """
    ${p0_env}
    metauq compare-references --sample-id '${meta.id}' --reference-version '${db_version}' \\
        --candidates '${candidates}' --full '${full_profile}' --pruned '${pruned_profile}' \\
        --summary ${meta.id}_reference_comparison.tsv --details ${meta.id}_reference_comparison_detail.tsv \\
        --json ${meta.id}_reference_comparison.json
    """
}

process METAUQ_AUDIT {
    tag "cohort_audit"
    label 'process_single'
    container "${params.metauq_container}"
    publishDir "${params.outdir}/05_cohort_audit", mode: 'copy'

    input:
    path(stage_files)
    path(manifest_file, stageAs: 'audit_manifest.tsv')
    path(samplesheet_file, stageAs: 'audit_samplesheet.csv')

    output:
    path("cohort_evidence_ledger.json"), emit: ledger_json
    path("cohort_evidence_summary.tsv"), emit: summary_tsv
    path("exports/*"), optional: true,   emit: exports

    script:
    def p0_env = params.osc_envs_root ? "export PATH=\"${params.osc_envs_root}/metauq_phase0/bin:\$PATH\"" : ""
    def parslet_arg = params.export_parslet ? "--export-parslet" : ""
    def has_manifest = params.manifest ? "--manifest ${manifest_file}" : ""
    def has_ss       = (params.mode == 'v1_stack' && params.input) ? "--samplesheet ${samplesheet_file}" : ""
    def strict_arg   = (params.manifest && params.strict_guards) ? "--strict-guards" : ""
    """
    ${p0_env}
    mkdir -p staged_inputs
    cp -L ${stage_files} staged_inputs/
    metauq audit \\
        --input-dir staged_inputs \\
        --output-dir . \\
        --fp-budget ${params.fp_budget} \\
        --stack "${params.stack_label}" \\
        ${parslet_arg} \\
        ${has_manifest} \\
        ${has_ss} \\
        ${strict_arg}
    """

    stub:
    """
    mkdir -p exports
    echo '{"meta":{"metauq_version":"1.2.0","n_samples":2,"guardrail_status":"PASSED","n_stage_receipts":0},"sample_readiness":[{"sample_id":"ERR9190637","terminal_state":"SUCCESS"},{"sample_id":"ERR9190638","terminal_state":"SUCCESS"}]}' > cohort_evidence_ledger.json
    printf 'sample_id\\tterminal_state\\tassembly_grade\\nERR9190637\\tSUCCESS\\tA\\nERR9190638\\tSUCCESS\\tA\\n' > cohort_evidence_summary.tsv
    """
}

process METAUQ_SUMMARIZE_PATHWAYS {
    tag "$meta.id"
    label 'process_single'
    container "${params.metauq_container}"

    input:
    tuple val(meta), path(annotation_files, stageAs: 'ann/*'), path(checkm2_files, stageAs: 'cm2/*')

    output:
    tuple val(meta), path("${meta.id}_pathways.tsv"), emit: pathways

    script:
    def p0_env = params.osc_envs_root ? "export PATH=\"${params.osc_envs_root}/metauq_phase0/bin:\$PATH\"" : ""
    """
    ${p0_env}
    cm_args=""
    shopt -s nullglob
    cm_list=(cm2/*.tsv)
    if (( \${#cm_list[@]} > 0 )); then
        cm_args="--checkm2 \${cm_list[*]}"
    fi
    metauq summarize-pathways \\
        --annotations ann/* \\
        --output ${meta.id}_pathways.tsv \\
        --default-bin-id ${meta.id} \\
        \${cm_args}
    """

    stub:
    """
    printf 'bin_id\\tmodule\\tobserved\\tprior_calibrated\\n${meta.id}\\tM00001\\t0.800000\\t0.850000\\n${meta.id}\\tM00176\\t0.000000\\t0.150000\\n' > ${meta.id}_pathways.tsv
    """
}

process METAUQ_EXPORT {
    tag "cohort_export"
    label 'process_single'
    container "${params.metauq_container}"
    publishDir "${params.outdir}/06_downstream_export", mode: 'copy'

    input:
    path(abundance_files, stageAs: 'inputs/*')
    path(taxonomy_files, stageAs: 'inputs/*')
    path(manifest_file, stageAs: 'export_manifest.tsv')
    val(has_manifest)
    path(cli_source, stageAs: 'src')

    output:
    path("export_bundle/*"), emit: bundle

    script:
    def p0_env = params.osc_envs_root ? "export PATH=\"${params.osc_envs_root}/metauq_phase0/bin:\$PATH\"" : ""
    def man_arg = has_manifest ? '--manifest export_manifest.tsv' : ''
    """
    ${p0_env}
    python3 -B -m src.metauq_cli export --results-dir inputs --output-dir export_bundle ${man_arg}
    """

    stub:
    """
    mkdir -p export_bundle
    printf 'genome_id\\tS01\\n' > export_bundle/merged_nrmag_abundance.tsv
    printf 'genome_id\\tDomain\\tPhylum\\tClass\\tOrder\\tFamily\\tGenus\\tSpecies\\n' > export_bundle/merged_taxonomy.tsv
    echo '{"id":"MetaUQ_nrMAG_Catalog","shape":[0,1]}' > export_bundle/metauq_biom.json
    """
}

process METAUQ_REPORT {
    tag "cohort_report"
    label 'process_single'
    container "${params.metauq_container}"
    publishDir "${params.outdir}/07_interactive_report", mode: 'copy'

    input:
    path(result_files, stageAs: 'inputs/*')

    output:
    path("metauq_dashboard.html"), emit: html

    script:
    def p0_env = params.osc_envs_root ? "export PATH=\"${params.osc_envs_root}/metauq_phase0/bin:\$PATH\"" : ""
    """
    ${p0_env}
    metauq report --results-dir inputs --output metauq_dashboard.html
    """

    stub:
    """
    echo '<html><body>MetaUQ Dashboard Stub</body></html>' > metauq_dashboard.html
    """
}
