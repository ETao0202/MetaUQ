# Evidence for each registered step

Across 25 archived OSC cases, **25 steps** have a fresh task, **7** have only cached tasks, **1** is verified outside Nextflow and **6** have no execution evidence. The traces contain 565 new and 118 cached tasks.

The counts below describe the final traces of the 25 cases. Independent controls and later report rechecks stay separate. A fresh task can have cached companions. A case can contain several libraries or supplied products. Product counts describe cases with at least one indexed file or directory, including supplied files, without judging accuracy. A process can also finish without invoking every optional executable.

[Comparison coverage](comparison-coverage.md) · [Case records](../benchmark/paper_evidence/osc_runs.tsv) · [Index receipts](../benchmark/paper_evidence/osc_index_receipts.tsv) · [Step and alternative counts](../benchmark/paper_evidence/osc_coverage.tsv) · [Per-process records](../benchmark/paper_evidence/osc_processes.tsv)

| Registered step | Tool family | Evidence | Fresh tasks | Cached tasks | Cases with products | Scope |
| --- | --- | --- | ---: | ---: | ---: | --- |
| sra_fetch | SRA Toolkit | cached | 0 | 1 | 0 | Public download recovered from cache. Trace only. |
| qc_short | FastQC + fastp + MultiQC | fresh | 15 | 25 | 12 | Cross-checked counting and report aggregation. No ranking of trimming accuracy. |
| qc_long | Chopper | cached | 0 | 3 | 2 | Long-read QC in the last traces is cached. |
| dehost_short | Hostile / minimap2 | fresh | 1 | 0 | 1 | Only the minimap2 process appears. Standalone Hostile privacy tests are separate. |
| sylph_profile | Sylph | cached | 0 | 5 | 4 | No paired species-profile score against MetaPhlAn. |
| forecast_recovery | MetaUQ Hurdle Forecaster | cached | 0 | 5 | 4 | Simulation metrics are separate from the cohort runs. |
| singlem_profile | SingleM | cached | 0 | 2 | 1 | Paired and single-end records in one cached case. |
| kraken2_profile | Kraken2 | fresh | 1 | 0 | 1 | One report, no common taxonomic accuracy score. |
| humann_profile | HUMAnN | cached | 0 | 1 | 1 | Cached compatible run. Database rejection was tested separately. |
| assembly_short | MEGAHIT / metaSPAdes | fresh | 6 | 8 | 13 | No matched MEGAHIT and metaSPAdes accuracy table. Larger default-correction run incomplete. |
| assembly_long | metaMDBG / Flye / hifiasm-meta (+ PyPOLCA) | cached | 0 | 4 | 3 | Independent myloasm, Flye, metaMDBG and hifiasm-meta checks do not cover every auto route. |
| mapping | strobealign / minimap2 + samtools | fresh | 13 | 18 | 2 | Fresh evidence is intermediate. Some files were supplied or reused. |
| binning_prok | SemiBin2 + MetaBAT2 + VAMB + COMEBin / QuickBin | fresh | 42 | 19 | 12 | Shared workflow endpoints do not isolate the contribution of any one binner. |
| bin_refinement | Binette / DAS Tool | fresh | 11 | 1 | 11 | Ensemble and DAS Tool observed. No matched refinement-only score. |
| binning_euk | REMAG | fresh | 1 | 3 | 2 | Includes a zero-result control, no external ranking. |
| domain_classify | Tiara | fresh | 20 | 1 | 10 | Classification output only. |
| quality_checkm2 | CheckM2 | fresh | 19 | 1 | 15 | Applied to final bins. Measures output quality, not CheckM2 accuracy. |
| quality_eukcc | EukCC | fresh | 7 | 2 | 7 | Eukaryotic control is separate from the two bacterial benchmark sets. |
| derep_nrmag | skani | fresh | 38 | 2 | 15 | Galah is a separate control. Cluster agreement with skani not measured. |
| gunc_chimera | GUNC | fresh | 8 | 1 | 9 | Reported pass flags used on final bins. No detector comparison. |
| abundance_nrmag | CoverM | fresh | 16 | 1 | 10 | Coverage summaries exist. No matched abundance error table. |
| taxonomy_gtdbtk | GTDB-Tk | fresh | 6 | 1 | 7 | Classification reports, no matched taxonomic accuracy comparison. |
| singlem_appraise | SingleM appraise | fresh | 1 | 0 | 1 | Companion assessment, no independent method comparison. |
| annotate_bakta | Bakta | fresh | 31 | 1 | 9 | Indexed annotation output. |
| annotate_kofam | KofamScan | fresh | 31 | 1 | 9 | Indexed annotation output. |
| annotate_eggnog | eggNOG-mapper | fresh | 32 | 1 | 10 | Includes the yeast annotation control. |
| annotate_dbcan | run_dbcan | fresh | 31 | 1 | 9 | Indexed annotation output. |
| pathway_calibration | MetaUQ Pathway Calibrator | fresh | 14 | 2 | 8 | Separate Zymo estimator comparison, not an annotation tool ranking. |
| pangenome_panaroo | Panaroo | fresh | 7 | 1 | 8 | Indexed output, no competing pangenome software scored. |
| gem_carveme | CarveMe | fresh | 29 | 1 | 9 | CarveMe trace. No matched score with gapseq. |
| community_micom | MICOM | fresh | 2 | 1 | 3 | Model outputs, no experimental validation implied. |
| virome_assembly | Unverified | unobserved | 0 | 0 | 0 | Planned gap. |
| virome_identify | Unverified | unobserved | 0 | 0 | 0 | Unverified. |
| virome_bin_vrhyme | Unverified | unobserved | 0 | 0 | 0 | Unverified. |
| virome_bin_phamb | Unverified | unobserved | 0 | 0 | 0 | Unverified. |
| virome_quality_checkv | Unverified | unobserved | 0 | 0 | 0 | Unverified. |
| virome_host | Unverified | unobserved | 0 | 0 | 0 | Unverified. |
| export_bundle | MetaUQ Downstream Exporter | fresh | 9 | 1 | 10 | Export evidence only. |
| cohort_index | MetaUQ Unified Result Index | launcher | 0 | 0 | 25 | Launcher output validated separately for each case. |

## Individual process names

The registry lists 75 distinct process names. 56 occur in the final traces. The traces also include 6 supporting processes outside the registry. Rows without tasks include alternate routes and older process names. A missing name alone cannot establish that a package is broken.

| Process | Step | Fresh tasks | Cached tasks |
| --- | --- | ---: | ---: |
| V1_SRA_FETCH | sra_fetch | 0 | 1 |
| V1_FASTQC | qc_short | 5 | 8 |
| V1_FASTP_TRIM | qc_short | 5 | 8 |
| V1_FASTP_SE | qc_short | 0 | 2 |
| V1_MULTIQC | qc_short | 5 | 7 |
| AUTO_LONG_QC | qc_long | 0 | 3 |
| V1_HOSTILE_DEHOST | dehost_short | 0 | 0 |
| V1_MINIMAP2_DEHOST | dehost_short | 1 | 0 |
| V1_SYLPH_PROFILE | sylph_profile | 0 | 4 |
| V1_SYLPH_PROFILE_SE | sylph_profile | 0 | 1 |
| METAUQ_FORECAST_RECOVERY | forecast_recovery | 0 | 5 |
| V1_SINGLEM_PROFILE | singlem_profile | 0 | 1 |
| V1_SINGLEM_PROFILE_SE | singlem_profile | 0 | 1 |
| V1_KRAKEN2_PROFILE | kraken2_profile | 1 | 0 |
| V1_HUMANN_PROFILE | humann_profile | 0 | 1 |
| V1_MEGAHIT_ASSEMBLE | assembly_short | 4 | 6 |
| V1_MEGAHIT_SE_ASSEMBLE | assembly_short | 0 | 2 |
| V1_METASPADES_ASSEMBLE | assembly_short | 2 | 0 |
| V1_MEGAHIT_COASSEMBLE | assembly_short | 0 | 0 |
| METAUQ_METAMDBG | assembly_long | 0 | 2 |
| METAUQ_FLYE | assembly_long | 0 | 1 |
| METAUQ_HIFIASM_META | assembly_long | 0 | 0 |
| METAUQ_MYLOASM | assembly_long | 0 | 0 |
| AUTO_HYBRID_PYPOLCA | assembly_long | 0 | 1 |
| V1_CONTIG_MAP_STROBEALIGN | mapping | 6 | 6 |
| V1_CONTIG_MAP_STROBEALIGN_SE | mapping | 0 | 2 |
| V1_SAMTOOLS_SORT_INDEX | mapping | 6 | 6 |
| AUTO_SE_SORT | mapping | 0 | 2 |
| AUTO_HIFI_MAP | mapping | 0 | 2 |
| AUTO_ONT_MAP | mapping | 1 | 0 |
| V1_SEMIBIN2_BIN | binning_prok | 10 | 4 |
| V1_VAMB_BIN | binning_prok | 9 | 5 |
| V1_METABAT2_BIN | binning_prok | 7 | 7 |
| V1_COMEBIN_BIN | binning_prok | 11 | 3 |
| METAUQ_QUICKBIN | binning_prok | 5 | 0 |
| METAUQ_SEMIBIN_LONGREAD | binning_prok | 0 | 0 |
| AUTO_LORBIN | binning_prok | 0 | 0 |
| V1_BINETTE_REFINE | bin_refinement | 0 | 0 |
| V1_BINETTE_ENSEMBLE_REFINE | bin_refinement | 10 | 1 |
| V1_DASTOOL_REFINE | bin_refinement | 1 | 0 |
| AUTO_REMAG | binning_euk | 1 | 3 |
| AUTO_CLASSIFY_MAG | domain_classify | 20 | 1 |
| AUTO_CHECKM2_BATCH | quality_checkm2 | 19 | 1 |
| V1_CHECKM2_QUALITY | quality_checkm2 | 0 | 0 |
| METAUQ_EUKCC | quality_eukcc | 7 | 2 |
| V1_SKANI_TRIANGLE | derep_nrmag | 19 | 1 |
| V1_DEREP_NRMAG_SKANI | derep_nrmag | 19 | 1 |
| AUTO_COMBINE_CATALOGS | derep_nrmag | 0 | 0 |
| AUTO_GUNC | gunc_chimera | 8 | 1 |
| V1_GUNC_CHIMERA | gunc_chimera | 0 | 0 |
| V1_QUANTIFY_NRMAG_MATRIX | abundance_nrmag | 11 | 1 |
| AUTO_QUANTIFY_SE | abundance_nrmag | 2 | 0 |
| AUTO_QUANTIFY_LONG | abundance_nrmag | 3 | 0 |
| AUTO_GTDB_TK | taxonomy_gtdbtk | 6 | 1 |
| V1_GTDBTK_CLASSIFY | taxonomy_gtdbtk | 0 | 0 |
| V1_SINGLEM_APPRAISE | singlem_appraise | 1 | 0 |
| AUTO_BAKTA_MAG | annotate_bakta | 31 | 1 |
| V1_BAKTA_ANNOTATE | annotate_bakta | 0 | 0 |
| AUTO_KOFAM | annotate_kofam | 31 | 1 |
| AUTO_BACTERIAL_EGGNOG | annotate_eggnog | 31 | 1 |
| AUTO_EUK_FUNCTION | annotate_eggnog | 1 | 0 |
| AUTO_DBCAN | annotate_dbcan | 31 | 1 |
| METAUQ_SUMMARIZE_PATHWAYS | pathway_calibration | 7 | 1 |
| METAUQ_CALIBRATE_PATHWAYS | pathway_calibration | 7 | 1 |
| V1_PANAROO_PANGENOME | pangenome_panaroo | 7 | 1 |
| AUTO_CARVEME_MAG | gem_carveme | 29 | 1 |
| V1_CARVEME_OR_GAPSEQ_GEM | gem_carveme | 0 | 0 |
| V1_MICOM_COMMUNITY_FBA | community_micom | 2 | 1 |
| V1_GENOMAD_CLASSIFY | virome_identify | 0 | 0 |
| V1_VRHYME_VIRAL_BIN | virome_bin_vrhyme | 0 | 0 |
| V1_PHAMB_VIRAL_BIN | virome_bin_phamb | 0 | 0 |
| V1_CHECKV_QUALITY | virome_quality_checkv | 0 | 0 |
| V1_IPHOP_HOST | virome_host | 0 | 0 |
| V1_SPACEPHARER_CRISPR_HOST | virome_host | 0 | 0 |
| METAUQ_EXPORT | export_bundle | 9 | 1 |
| AUTO_CATALOG_INPUT | outside registry | 24 | 1 |
| AUTO_CONTIG2BIN | outside registry | 7 | 1 |
| AUTO_METAEUK_MAG | outside registry | 1 | 0 |
| AUTO_STAGE_MAG | outside registry | 121 | 1 |
| METAUQ_AUDIT | outside registry | 19 | 0 |
| V1_INSTRAIN_COPTR_STRAINS | outside registry | 2 | 1 |
