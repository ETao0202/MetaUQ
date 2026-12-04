# Changelog

All notable changes to **MetaUQ** are documented in this file.

## Unreleased

- Diagnose missing Apptainer or Singularity before starting fixture tasks, and document platform-specific quick starts and Nextflow launch-directory overrides.
- Run the three-arm attribution benchmark with the frozen catalogue rules, measure CPU usage, and reject missing CoverM rows or unpaired observations.
- Link the published acceptance record and document the status of independent benchmark evidence.

## [1.1.0] — 2026-12-03 (Automation Hardening, Reference Comparison & CLI Ergonomics)

### Added
- **Pre-Execution Scientific Preflight Guard (`metauq preflight-guard`)**: Blocks sample-group mismatches, mixed abundance denominators, DB version mismatches, and train/validation subject leakage before launching downstream assembly/binning compute, writing localized violation diagnostics (`preflight_guard_report.json`).
- **5-State Sample Terminal Taxonomy & Provenance Receipts**: Standardized terminal states (`SUCCESS`, `NOT_DETECTED`, `MISSING_REF`, `INSUFFICIENT_EVIDENCE`, `STEP_FAILED`) plus per-stage SHA-256 receipts (`metauq verify-stage`) aggregated into `cohort_evidence_ledger.json` and `metauq_report.html`.
- **Classified Bounded Retries & Recovery Audit (`metauq inspect-recovery`)**: Distinguishes transient resource/OOM failures (`137`/`140`/SLURM `OUT_OF_MEMORY`) from permanent input/schema errors, verifies assembly cache reuse after binning faults, and invalidates reference-dependent stages on `--db_version` change.
- **Paired Reference Comparison & Budgeted Review (`--compare_references`, `--reference_review_limit`)**: Runs identical reads and CoverM parameters on full vs. pruned reference sets, reporting attribution shifts without claiming ground-truth accuracy when truth is absent.
- **Independent Ground-Truth Benchmark Entrypoint (`benchmark/independent_truth/`)**: Frozen-threshold scorer comparing `full`, `simple_prune`, and `metauq_prune` with paired bootstrap uncertainty and full preservation of missed detections and failure cases.
- **Decoupled QC & One-Liner CLI Parameters**: Decoupled `V1_FASTP_TRIM` from `--host_index` for non-clinical datasets (`--skip_qc`, `--skip_fastp`, `--skip_host_removal`, `--save_clean_reads`, `--fastp_q`, `--fastp_min_len`) and exposed `--derep_ani`, `--derep_af`, `--mag_min_completeness`, `--mag_max_contamination`, `--coverm_min_covered_fraction`, `--min_contig_len`, `--semibin_environment`, and `--prune_*` flags.
- **Documentation**: Added the six-tier architecture diagram, module verification matrix, CLI examples, and [core acceptance records](results/core_pipeline_acceptance_v110/).

### Fixed

- Pin the public multi-platform MetaUQ image by digest, provide `ps` for Nextflow tracing, and verify the image with an anonymous Docker pull before tagging it.
- Isolate Python user packages and Hostile's cache. Standardize MultiQC's output filename and align geNomad and CheckM2 tool versions with their databases.
- Validate long-read input for each sample and cover paired reference attribution and six-tier workflow wiring in CI.

## [1.0.0] — 2026-12-02 (Final Release)

### Added
- **Root Nextflow DSL2 Pipeline (`main.nf`, `nextflow.config`, `nextflow_schema.json`)**: Directly runnable via `nextflow run <org>/MetaUQ -r v1.0.0 -profile <profile>`, supporting both `--mode v1_stack` (end-to-end WMS) and `--mode plugin_only` (zero-invasion attachment to `nf-core/mag`, `TOFU-MAaPO`, or custom outputs).
- **Direct SRA/ENA Auto-Fetch & MultiQC**: Built-in `--sra` / `--sra_list` input ingestion (`V1_SRA_FETCH`) plus `V1_FASTQC` and `V1_MULTIQC` cohort QC aggregation.
- **Complete 6-Tier Modular Wiring (`--tier core|clinical|gem_strain|frontier|full` + per-module `--enable_*` flags)**:
  - **Tier 1 (Core WMS + MetaUQ Calibration)**: `fastp` + `minimap2`/`Hostile` host removal, `Sylph`, `METAUQ_FORECAST_RECOVERY` (`ANI^31` containment normalization, `r = 0.9773` zero-shot on 20 PDAC patients), `METAUQ_PRUNE_DECOYS` (`-84.3%` decoy share), `CoverM`, `MEGAHIT` (single/grouped/co-assembly), `strobealign`, `SemiBin2`, `geNomad` (virome + plasmidome), `CheckM2`, `skani` 95% ANI cohort nrMAG dereplication + quantification, `METAUQ_CALIBRATE_REPLICON`, `METAUQ_CALIBRATE_PATHWAYS`, and unified `METAUQ_AUDIT` HTML/JSON ledger.
  - **Tier 2 (Clinical & Pro Microbiome)**: `NCBI AMRFinderPlus 4.2.7` (with replicon-aware unbinned plasmid rescue), `MOB-suite`, `COMEBin` + `Binette` CheckM2-native refinement, `GUNC`, `GTDB-Tk`, `DRAM`, `gutSMASH` + `dbCAN3`, and `CheckV` + `iPHoP`.
  - **Tier 3 (GEMs & Strain-Resolved WMS)**: `CarveMe`/`gapseq` GEM reconstruction, real executable `MICOM` cooperative-tradeoff FBA (`V1_MICOM_COMMUNITY_FBA`), `Bakta` + `Panaroo`, `inStrain` + `CoPTR`, and orthogonal `MetaPhlAn 4`.
  - **Tier 4 (Fungi & Microbial Eukaryotes)**: `Tiara` + `EukDetect` + `EukCC`.
  - **Tier 5 (Long-Read & Hybrid Assembly)**: `metaMDBG` (PacBio HiFi), `metaFlye` (ONT), and `metaFlye + Polypolish` (Hybrid).
  - **Tier 6 (Niche High-Impact Frontier)**: `Macrel` (antimicrobial peptide mining with unbinned-plasmid AMP rescue), `PhaseFinder` (DNA inverton phase variation), `MetaCHIP` (community HGT), and `SpacePHARER` (CRISPR spacer–phage host prediction).
- **Portability & Reproducibility**: Per-process Biocontainers/Seqera `container` directives, `docker`/`apptainer`/`singularity`/`conda`/`slurm_apptainer`/`osc_mamba`/`test` profiles, SHA-256 `metauq verify-stage` deliverable receipts, `metauq doctor` preflight, Stage 3 clinical anti-leakage guardrails, and `scripts/metauq_download_dbs.sh`.
- **Documentation Suite**: Publication-grade `README.md` plus `docs/installation.md`, `docs/usage.md`, `docs/modules.md`, and `docs/output.md`.
