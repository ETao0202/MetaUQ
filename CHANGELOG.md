# Changelog

All notable changes to **MetaUQ** are documented in this file.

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
