// MetaUQ Nextflow DSL2 Plug-and-Play Calibration Modules
// Designed to drop directly into nf-core/mag, MetaFlowX, or custom WMS pipelines.

process METAUQ_PRUNE_DECOYS {
    tag "$meta.id"
    label 'process_single'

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

    input:
    tuple val(meta), path(contig_table)

    output:
    tuple val(meta), path("${meta.id}_replicon_contigs.tsv"), emit: contigs
    tuple val(meta), path("${meta.id}_replicon_summary.tsv"), emit: summary

    script:
    """
    metauq calibrate-replicon \\
        --input ${contig_table} \\
        --out-contigs ${meta.id}_replicon_contigs.tsv \\
        --out-summary ${meta.id}_replicon_summary.tsv
    """
}

process METAUQ_CALIBRATE_PATHWAYS {
    tag "$meta.id"
    label 'process_single'

    input:
    tuple val(meta), path(pathway_table)
    val tau

    output:
    tuple val(meta), path("${meta.id}_calibrated_pathways.tsv"), emit: pathways

    script:
    """
    metauq calibrate-pathways \\
        --input ${pathway_table} \\
        --output ${meta.id}_calibrated_pathways.tsv \\
        --tau ${tau}
    """
}
