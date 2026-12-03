// Zero-invasion attachment workflow for existing nf-core/mag, MetaFlowX, or custom outputs.
include {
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

    main:
    METAUQ_PRUNE_DECOYS(ch_sylph_candidates)
    METAUQ_FORECAST_RECOVERY(ch_sylph_only)
    METAUQ_CALIBRATE_REPLICON(ch_replicon)
    METAUQ_CALIBRATE_PATHWAYS(ch_pathways)

    ch_all_outputs = Channel.empty()
        .mix(METAUQ_PRUNE_DECOYS.out.pruned_table.map { it[1] })
        .mix(METAUQ_FORECAST_RECOVERY.out.forecast.map { it[1] })
        .mix(METAUQ_CALIBRATE_REPLICON.out.contigs.map { it[1] })
        .mix(METAUQ_CALIBRATE_REPLICON.out.summary.map { it[1] })
        .mix(METAUQ_CALIBRATE_PATHWAYS.out.pathways.map { it[1] })
        .collect()

    METAUQ_AUDIT(ch_all_outputs)

    emit:
    ledger  = METAUQ_AUDIT.out.ledger_json
    summary = METAUQ_AUDIT.out.summary_tsv
    report  = METAUQ_AUDIT.out.html_report
}
