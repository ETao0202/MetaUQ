# Output files

Paths are relative to `--outdir`. The fixture and `plugin_only` mode produce
the relevant audit outputs. Genome and abundance files require a core run.
Some paths depend on the stages you enable.
Use `-with-trace /path/to/execution_trace.tsv` to specify a trace location,
including for a fixture run with a custom output directory.

| Question | File or directory |
| --- | --- |
| Which tasks completed? | Check `pipeline_info/execution_trace.tsv`. With `--cohort_summary`, `05_cohort_audit/cohort_evidence_summary.tsv` also records one row per sample |
| What did trimming and QC find? | `v1_qc/fastp/*_fastp.json`, `v1_qc/fastqc/*_fastqc.zip`, and the MultiQC tables in `v1_qc/multiqc/multiqc_data/`. The MultiQC `Sample` field now uses the full report basename, including the extension, to avoid merging libraries. [QC audit](comparison-coverage.md#qc-reporting) |
| What taxa does Sylph report? | `v1_sylph/*_sylph.tsv` contains the profile and its reported abundance measures |
| How many reads mapped to the references? | `v1_competitive_map/*_pruned_abundance.tsv` reports counts, mean depth and covered fraction for the pruned catalogue. The full arm is available when comparison is requested |
| Where are the contigs and bins? | `v1_assembly/*_contigs.fa` or `v1_coassembly/*_contigs.fa`, and `v1_bins/*_bins/` with `*_contig2bin.tsv` |
| How complete or contaminated are the bins? | `v1_checkm2/*_checkm2_quality.tsv` |
| Where is the cohort MAG catalogue? | `v1_nrmag_catalog/nrmag_catalog/` and `v1_nrmag_catalog/nrmag_clusters.tsv` |
| How abundant are the catalogue MAGs? | `v1_nrmag_quant/*_nrmag_abundance.tsv` reports relative abundance in percent per sample |
| What changed after pruning? | `v1_reference_comparison/*_reference_comparison.tsv` and `*_reference_comparison_detail.tsv` report sample and reference-level changes |
| Which tasks failed or reused results? | `pipeline_info/execution_trace.tsv` reports task status and resource use |
| How can I inspect provenance programmatically? | Per-stage `*.verified.json` receipts and an optional `05_cohort_audit/cohort_evidence_ledger.json` |
| Where are the standalone long-read assembly results? | `longread_assembly/*_contigs.fa` and `*_assembly.gfa` |
| Where are the long-read mapping and binning results? | `longread_binning/<sample>/<binner>/` holds bins and membership TSVs. Add `--save_lr_alignments` for the sorted BAM and BAI in `longread_mapping/` |
| Where are the standalone QuickBin results? | `contig_binning/bins/`, `bin_assignments.tsv` and `quickbin_report.tsv` |
| Where are the standalone EukCC results? | `euk_quality/*_eukcc.tsv` contains one estimate per input genome, with `NA` for unestimated values |

A catalogue can be empty when no bins meet the configured criteria.
Truth-dependent scores in reference comparisons require matching truth labels.
See [usage](usage.md#6-compare-full-and-pruned-references) for the format.
