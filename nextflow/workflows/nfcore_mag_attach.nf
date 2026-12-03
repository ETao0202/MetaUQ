// Zero-invasion attachment workflow for existing nf-core/mag, MetaFlowX, or custom outputs.
include {
    METAUQ_PREFLIGHT_GUARD;
    METAUQ_PRUNE_DECOYS;
    METAUQ_FORECAST_RECOVERY;
    METAUQ_CALIBRATE_REPLICON;
    METAUQ_CALIBRATE_PATHWAYS;
    METAUQ_AUDIT
} from '../modules/metauq/metauq_modules'

workflow ATTACH_METAUQ_PLUGIN {
    take:
    ch_sylph_candidates // [ meta, sylph_profile, candidate_list ]
    ch_sylph_only       // [ meta, sylph_profile ]
    ch_replicon         // [ meta, contig_table, feature_table_or_NO_FEATURES ]
    ch_pathways         // [ meta, pathway_table ]
    manifest_file
    samplesheet_file

    main:
    if (params.manifest) {
        METAUQ_PREFLIGHT_GUARD(manifest_file, samplesheet_file)
        ch_guard = METAUQ_PREFLIGHT_GUARD.out.guard_ok
        ch_sylph_candidates_g = ch_sylph_candidates.combine(ch_guard).map { m, s, c, _ok -> tuple(m, s, c) }
        ch_sylph_only_g       = ch_sylph_only.combine(ch_guard).map { m, s, _ok -> tuple(m, s) }
        ch_replicon_g         = ch_replicon.combine(ch_guard).map { m, c, f, _ok -> tuple(m, c, f) }
        ch_pathways_g         = ch_pathways.combine(ch_guard).map { m, p, _ok -> tuple(m, p) }
    } else {
        ch_sylph_candidates_g = ch_sylph_candidates
        ch_sylph_only_g       = ch_sylph_only
        ch_replicon_g         = ch_replicon
        ch_pathways_g         = ch_pathways
    }

    METAUQ_PRUNE_DECOYS(ch_sylph_candidates_g)
    METAUQ_FORECAST_RECOVERY(ch_sylph_only_g)
    METAUQ_CALIBRATE_REPLICON(ch_replicon_g)
    METAUQ_CALIBRATE_PATHWAYS(ch_pathways_g)

    ch_all_outputs = Channel.empty()
        .mix(METAUQ_PRUNE_DECOYS.out.pruned_table.map { it[1] })
        .mix(METAUQ_FORECAST_RECOVERY.out.forecast.map { it[1] })
        .mix(METAUQ_CALIBRATE_REPLICON.out.contigs.map { it[1] })
        .mix(METAUQ_CALIBRATE_REPLICON.out.summary.map { it[1] })
        .mix(METAUQ_CALIBRATE_PATHWAYS.out.pathways.map { it[1] })
        .collect()

    METAUQ_AUDIT(ch_all_outputs, manifest_file, samplesheet_file)

    emit:
    ledger  = METAUQ_AUDIT.out.ledger_json
    summary = METAUQ_AUDIT.out.summary_tsv
    report  = METAUQ_AUDIT.out.html_report
}
