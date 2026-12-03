# MetaUQ V1–V3 Research Synthesis & Audit Trail

This archive preserves the strategic and methodological evolution from MetaUQ V1 through V3 that directly informed Phase 0.

## V1: Initial Landscape & 10-Direction Screening
- Benchmarked metaWRAP (2018), MetaflowX (NAR 2025), TOFU-MAaPO (Nat Commun 2026), bioBakery 3/4, Meteor2 (Microbiome 2025), nf-core/mag, nf-core/taxprofiler, MOSHPIT, CAMP, Metagenomics-Toolkit (2025), FAIRyMAGs (2026), and BugBuster (2025).
- Eliminated pure glue pipelines, ML assembly memory prediction (covered by Metagenomics-Toolkit & FAIRyMAGs), and downstream DA voting (covered by DAssemble).
- Identified uncertainty propagation (`MetaPropagate`) and species-specific detection limits (`MetaLOD`) as top-ranked read-based gaps.

## V2: Novelty Re-Audit & Mathematical Red-Team Fixes
- Corrected V1 novelty overclaim after auditing GASiC (2013), DiTASiC (2017), metaMix (2015), metakallisto (2017), mSWEEP (2020/2021), Snipe (2021), McLaren et al. (2019), Tourlousse et al. (2021), ALDEx2 scale uncertainty (2024/2025), and CroCoDeEL (2026).
- Replaced unidentifiable "true biological absence posterior" with a 4-state evidence classification (`Detected_HighConf`, `NotDetected_Above_LoD`, `Ambiguous_Taxonomic`, `Reference_Limited_or_Unresolved`).
- Replaced blind Rubin's Rules (double-counting variance + uncongeniality) with hierarchical measurement-error + full non-detection likelihood models; fixed host-depletion double counting and EIV-Net total covariance sign errors; bounded Conformal Prediction claims.

## V3: Dual-Track Expansion & Phase 0 Pivot
- Elevated Genome-Resolved Metagenomics to an equal v1.0 track alongside Read-Resolved Metagenomics (14 standard functional modules + 6 candidate original modules across V1.0/V2.0/V3.0).
- Audited TaxVAMB (Nat Biotechnol 2026), Kim et al. (Nat Commun 2026), Han et al. (Nat Commun 2025), MAG-E (2026), nf-core/mag v5 (Bioinformatics 2026), Arangasamy et al. (Brief Bioinform 2025), MetaPOAP (2018), Eisenhofer et al. (2023), Maguire et al. (2020), Nelson et al. (2020), Meziti et al. (2021), Albright & Louca (2023), and Pellegrinetti et al. (2026).
- Narrowed Phase 0 to strict empirical Go/No-Go validation of two core algorithms before any production Nextflow pipeline build:
  1. **MetaRecBias** (Gate 0A): stage-resolved, replicon-stratified genome & functional recovery bias modeling (Oracle vs Reference-Assisted vs Reference-Free, including unrecovered genomes).
  2. **MetaReconcile** (Gate 0B): scale-explicit Read–MAG reconciliation tested directly against simple expanded-reference competitive mapping across 5 dependence-controlled regimes.
