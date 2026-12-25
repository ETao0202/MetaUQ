# Supplementary Tables for MetaUQ

## Supplementary Table S1 | Phase 0 Ground-Truth Recovery Summary Across 10 Synthetic Communities (n = 330 Genomes)

| Community ID | Total Species | Recovered MAGs | Recovery Rate (%) | Mean Depth (x) | Median Depth Recovered (x) | Median Depth Missed (x) |
|---|---:|---:|---:|---:|---:|---:|
| `COMM_01_LOW_SINGLE_STAG` | 25 | 8 | 32.0% | 5.51 | 11.03 | 0.71 |
| `COMM_02_MED_SINGLE_STAG` | 25 | 14 | 56.0% | 17.55 | 15.28 | 1.91 |
| `COMM_03_HIGH_SINGLE_STAG` | 25 | 24 | 96.0% | 38.40 | 26.83 | 11.63 |
| `COMM_04_LOW_MULTI_STAG` | 46 | 8 | 17.4% | 3.17 | 10.00 | 0.74 |
| `COMM_05_MED_MULTI_STAG` | 46 | 14 | 30.4% | 10.10 | 23.39 | 1.43 |
| `COMM_06_HIGH_MULTI_STAG` | 46 | 19 | 41.3% | 19.64 | 13.53 | 3.36 |
| `COMM_07_MED_SINGLE_UNIF` | 25 | 15 | 60.0% | 14.41 | 14.41 | 14.41 |
| `COMM_08_MED_MULTI_UNIF` | 46 | 24 | 52.2% | 8.45 | 8.45 | 8.45 |
| `COMM_09_MED_PLASMID_HIGH` | 26 | 10 | 38.5% | 13.01 | 18.73 | 2.43 |
| `COMM_10_MED_PLASMID_LOW` | 20 | 13 | 65.0% | 20.27 | 20.24 | 2.62 |
| **Total / Aggregate** | **330** | **149** | **45.2%** | — | — | — |

---

## Supplementary Table S2 | Pre-Assembly KO Recovery Cross-Validation Metrics

| Split Type | Model | AUROC | AUPRC | Brier Score | Log Loss |
|---|---|---:|---:|---:|---:|
| Leave-One-Community-Out | `TruthMatched_CheckM2` | 0.8986 | 0.7007 | 0.1334 | 0.6434 |
| Leave-One-Community-Out | `Oracle_Logistic` | 0.9111 | 0.7293 | 0.0992 | 0.3039 |
| Leave-One-Community-Out | `Oracle_LightGBM` | 0.9185 | 0.7544 | 0.0964 | 0.2863 |
| Leave-One-Accession-Out | `Oracle_Logistic` | 0.9110 | 0.7266 | 0.0993 | 0.3037 |
| Leave-One-Accession-Out | `Oracle_LightGBM` | 0.9145 | 0.7380 | 0.0972 | 0.2885 |
| Leave-One-Species-Out | `Oracle_Logistic` | 0.9108 | 0.7264 | 0.0993 | 0.3039 |
| Leave-One-Species-Out | `Oracle_LightGBM` | 0.9138 | 0.7347 | 0.0975 | 0.2893 |

---

## Supplementary Table S3 | ZymoBIOMICS Module Fullness Pareto Frontier (n = 240 Bins, 46,800 Module Evaluations)

| Method | Threshold $\tau$ | MAE | RMSE | Bias | Absent FP Rate | MAE (Truth Present) | MAE (Truth Present, Obs Zero) |
|---|---:|---:|---:|---:|---:|---:|---:|
| `raw` | — | 0.0734 | 0.1921 | -0.0733 | 0.00% | 0.1087 | 0.5234 |
| `inverse_completeness` | — | 0.0809 | 0.1777 | -0.0175 | 0.00% | 0.1198 | 0.5234 |
| `observed_module_scaling` | — | 0.0797 | 0.1773 | -0.0211 | 0.00% | 0.1180 | 0.5234 |
| `eisenhofer` | — | 0.0758 | 0.1472 | +0.0009 | 23.56% | 0.0978 | 0.3706 |
| `metapoap_binomial_k3` | — | 0.0853 | 0.1744 | -0.0098 | 100.00% | 0.1173 | 0.4877 |
| `metauq_fp_gated` | 1.01 | 0.0732 | 0.1675 | -0.0162 | 0.00% | 0.1084 | 0.5234 |
| `metauq_fp_gated` | 0.60 | 0.0728 | 0.1657 | -0.0156 | 0.03% | 0.1077 | 0.5135 |
| `metauq_fp_gated` | 0.50 | 0.0723 | 0.1632 | -0.0149 | 0.09% | 0.1068 | 0.5005 |
| `metauq_fp_gated` | 0.40 | 0.0718 | 0.1600 | -0.0138 | 0.27% | 0.1056 | 0.4835 |
| **`metauq_fp_gated` (default)** | **0.30** | **0.0712** | **0.1555** | **-0.0115** | **1.10%** | **0.1036** | **0.4544** |
| `metauq_fp_gated` | 0.20 | 0.0715 | 0.1502 | -0.0071 | 4.70% | 0.1006 | 0.4108 |
| `metauq_fp_gated` | 0.10 | 0.0758 | 0.1472 | +0.0009 | 23.56% | 0.0978 | 0.3706 |

---

## Supplementary Table S4 | CAMI II Pruning Alert Holdout Validation (8/8 Sealed Samples)

| Environment | Sample | True Losses | Warnings | True Alerts | False Alerts | Precision | Recall | Risk Yield@10 | Abundance Yield@10 | Random Yield@10 |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `mouse` | `sample_6` | 93 | 101 | 93 | 8 | 92.08% | 100.0% | 10.00 | 10.00 | 9.21 |
| `mouse` | `sample_7` | 5 | 8 | 5 | 3 | 62.50% | 100.0% | 5.00 | 5.00 | 5.00 |
| `mouse` | `sample_8` | 42 | 43 | 42 | 1 | 97.67% | 100.0% | 9.00 | 10.00 | 9.77 |
| `mouse` | `sample_9` | 34 | 34 | 34 | 0 | 100.00% | 100.0% | 10.00 | 10.00 | 10.00 |
| `marine` | `sample_6` | 142 | 147 | 142 | 5 | 96.60% | 100.0% | 10.00 | 10.00 | 9.66 |
| `marine` | `sample_7` | 128 | 132 | 128 | 4 | 96.97% | 100.0% | 10.00 | 10.00 | 9.70 |
| `marine` | `sample_8` | 133 | 136 | 133 | 3 | 97.79% | 100.0% | 10.00 | 9.00 | 9.78 |
| `marine` | `sample_9` | 124 | 128 | 124 | 4 | 96.88% | 100.0% | 10.00 | 10.00 | 9.69 |

---

## Supplementary Table S5 | 3-Arm Workflow Engineering Resilience & Provenance Summary (`ds1_mori`)

| Run ID | Arm | Case | Exit Code | Wall Time (s) | Completed Tasks | Cached Tasks | Failed Tasks | Downstream Launched |
|---|---|---|---:|---:|---:|---:|---:|---:|
| `ds1_mori_armA_H1` | `Arm_A` | `H1_healthy` | 0 | 1,698 | 21 | 0 | 0 | 10 |
| `ds1_mori_armB_H1` | `Arm_B` | `H1_healthy` | 0 | 1,885 | 24 | 0 | 0 | 10 |
| `ds1_mori_armC_H1` | `Arm_C` | `H1_healthy (cached)` | 0 | 9 | 0 | 24 | 0 | 10 |
| `ds1_mori_Arm_A_S1_group_mismatch` | `Arm_A` | `S1_group_mismatch` | 0 (unblocked) | 10 | 1 | 22 | 0 | 10 |
| `ds1_mori_Arm_B_S1_group_mismatch` | `Arm_B` | `S1_group_mismatch` | 1 (blocked) | 9 | 0 | 0 | 1 | 0 |
| `ds1_mori_Arm_C_S1_group_mismatch` | `Arm_C` | `S1_group_mismatch` | 1 (blocked) | 9 | 0 | 0 | 1 | 0 |
| `ds1_mori_Arm_A_F1` | `Arm_A` | `F1_binning_oom137` | 1 | 179 | 1 | 16 | 1 | 10 |
| `ds1_mori_Arm_B_F1` | `Arm_B` | `F1_binning_oom137` | 1 | 178 | 2 | 16 | 1 | 10 |
| `ds1_mori_Arm_C_F1` | `Arm_C` | `F1_binning_oom137` | 0 (recovered) | 182 | 7 | 17 | 1 | 11 |
| `ds1_mori_Arm_C_F2` | `Arm_C` | `F2_db_version_swap` | 0 | 40 | 11 | 13 | 0 | 10 |
| `ds1_mori_compare_refs` | `Arm_C` | `compare_references_real` | 0 | 82 | 13 | 17 | 0 | 14 |

---

## Supplementary Table S6A | Completed OSC Multi-Route Automation Matrix (`01`–`09`)

| Route Run ID | Samples / Modalities | Verified Outcome & Provenance Highlights |
|---|---|---|
| `01_pe_bacteria_e2e` | `MockBac` (`short`) | 9/9 stage groups `valid_product` from raw PE FASTQ to CarveMe + MICOM + Virome |
| `02_contigs_bam` | `contigs` (`contigs_bam`) | Skips QC/Assembly (`valid_no_hit`), `CoverM` -> `missing_input` (no reads), 6/9 `valid_product` |
| `03_bins_no_reads` | `mag_plugin_fasta` (`bins_dir`) | Starts at CheckM2/GUNC/GTDB-Tk -> Bakta/CarveMe/MICOM (`valid_product`); Abundance/Virome -> `missing_input` |
| `04_multi_cohort` | 6 mixed routes (`short_se`, `hifi`, `short`, `contigs_bam`, `bins_dir`, `contigs_only`) | Selective branch gating; HiFi & contigs-only cleanly isolate `measured_zero` virome |
| `05_missing_db_isolation` | `mag_plugin_fasta` (ablated `gtdbtk_db`, `bakta_db`) | Taxonomy & Annotation isolate `missing_database`; CheckM2, CarveMe, MICOM finish cleanly |
| `06_nfcore_third_party_v2` | `nfcore` (`external_artifacts`: `bins_dir` + `Assembly/`) | Ingests third-party `nf-core/mag`; Tiara/GUNC/GTDB-Tk/Bakta/Panaroo/CarveMe `valid_product` |
| `08_ont_hybrid_defaultmed` | `SampleONT` (`ont`), `SampleHybrid` (`hybrid`), `MockBacDM` (`short`, `auto`) | ONT Flye + Hybrid PyPOLCA + EukCC (*Saccharomycetaceae* 45.96% comp) + Panaroo (`802 KB`) + bundled `default_micom_medium.tsv` |
| `09_mori_zymo_mock` | `DRR466876_Cell`, `DRR466894_DNA` (`short`, `auto`) | Full 9/9 stages `valid_product` (Binette, 18 nrMAGs, GUNC, GTDB-Tk, Panaroo, CarveMe, MICOM, inStrain, geNomad+vRhyme+PHAMB+CheckV) |

---

## Supplementary Table S6B | Matched 16-CPU / 128 GiB Mori 3-Way Competitor Benchmark

| Pipeline (Version) | Sample | Bins | HQ (`>=90/<=5`) | CheckM2 Comp (%) | CheckM2 Cont (%) | Median N50 (kb) | GUNC Pass (`CSS<=0.45`) | `skani` `>=85% Ref / >=95% Query` | `skani` Query Purity (%) | `canonical_bins` BLAST Exact (`>=0.90 / >=0.95`) | Stage Runtime / MaxRSS |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---|
| **`MetaUQ v1.1.1`** | `DRR466876_Cell` | 18 | **18 (100%)** | 99.89 | **0.849** | **145.1** | **17/18 (94.4%)** | **17/18 (94.4%)** | **99.39%** | 0/18 (0.624 / 0.682) | `107.7 min` (MAGs; pooled) |
| **`MetaUQ v1.1.1`** | `DRR466894_DNA` | 18 | **18 (100%)** | 99.86 | **0.849** | **147.9** | **17/18 (94.4%)** | **16/18 (88.9%)** | **99.19%** | 0/18 (0.587 / 0.639) | Full multi-omic end-to-end |
| **`MetaUQ v1.1.1`** | `nrmag_catalog` | 18 | **18 (100%)** | 99.89 | **0.783** | **145.1** | **17/18 (94.4%)** | 16/18 (88.9%) | **99.41%** | 0/18 (0.613 / 0.672) | Cross-sample derep catalog |
| `metaWRAP 1.3.2` | `DRR466876_Cell` | 18 | 18 (100%) | 99.91 | 0.957 | 129.3 | 15/18 (83.3%) | 14/18 (77.8%) | 98.70% | 2/18 (0.714 / 0.780) | `176.5 min` total |
| `metaWRAP 1.3.2` | `DRR466894_DNA` | 18 | 17 (94.4%) | 99.16 | 0.970 | 112.8 | 16/18 (88.9%) | 13/18 (72.2%) | 98.90% | 2/18 (0.707 / 0.782) | `37.05 GB` (`35.33 GiB`) MaxRSS |
| `TOFU-MAaPO 1.6.0`* | `DRR466876_Cell` | 18 | 18 (100%) | 99.41 | 1.054 | 135.0 | 14/18 (77.8%) | 15/18 (83.3%) | 98.89% | 0/18 (0.617 / 0.674) | `88.4 min` (`5,303 s`) |
| `TOFU-MAaPO 1.6.0`* | `DRR466894_DNA` | 18 | 18 (100%) | 99.88 | 0.942 | 142.2 | 16/18 (88.9%) | 15/18 (83.3%) | 98.53% | 0/18 (0.591 / 0.632) | `7.84 GB` (`7.48 GiB`) MaxRSS |

*\*Note: `TOFU-MAaPO 1.6.0`'s `SEMIBIN` step failed silently (`SemiBin2` `.fa.gz` output mismatch / missing `SemiBin` in PATH), emitting 0-byte TSVs (`COMPLETED`, exit 0); its refined bins came from MetaBAT2 + MaxBin2 + CONCOCT + COMEBin + MAGScoT.*

---

## Supplementary Table S6C | Balanced Cross-Cohort Clinical Validation (`10_pdac_16_cohort`) & Post-Fix Verification Batch (`MUQ_verify_v2`)

### 10_pdac_16_cohort Summary (`n = 16`: 8 PC vs 8 CTR, Spain `PRJEB38625` + Germany `PRJEB42013`; finished in job `9240119`, `00:11:31` resume)

| Metric | Value | Notes |
|---|---:|---|
| Samples Completing 9/9 Stage Groups | `16 / 16` (`100%`) | All `valid_product` in `cohort_summary.tsv` |
| Sample Bins / HQ Bins | `252` / `123` | Across 16 assemblies |
| Dereplicated nrMAGs (from `231` cluster rows) | `162` | `81/162` (`50.0%`) HQ, `162/162` MQ+ |
| Median CheckM2 Completeness / Contamination | `92.95%` / `1.60%` | Uniform `CheckM2 1.1.0` |
| GUNC Pass (`CSS <= 0.45`) | `128 / 162` (`79.0%`) | Median CSS `0.185` |
| GTDB R220 Species Assignments | `156 / 162` (`96.3%`) | `GTDB-Tk 2.4.0` |
| Panaroo Gene Clusters | `17,544` | `4.02 MB` `gene_presence_absence.csv` |
| Calibrated Pathway Evaluations | `2,592` | `162 nrMAGs x 16 modules` |
| geNomad Viruses / Plasmids | `8,159` / `4,590` | `235` CheckV MQ+/HQ/Complete; `4` PHAMB vbins; `0` vRhyme vbins |
| MICOM Modeled Abundance Coverage | `42.43%–74.53%` (med `55.38%`) | `27–119` active GEMs/sample; `lp_fba_supplemented` (`16/16` solved) |
| MICOM Community Growth (PC vs CTR) | `3.372` vs `3.318` | MWU `p = 0.959` (n.s.) |
| Exploratory Diff nrMAGs (`p < 0.05`) | `21 / 162` (`21/21` ES/DE concordant) | `0` at `FDR < 0.05` (min BH-FDR `0.328`) |
| Exploratory Diff MICOM Fluxes (`p < 0.05`) | `425 / 3,775` (`405/425` ES/DE concordant) | `0` at `FDR < 0.05` (min BH-FDR `0.404`) |

### Post-Fix Universal Node Verification (`MUQ_verify_v2`, job `9240118`, `16 CPU / 128 GiB`, zero `--site-config`, zero `--executor local`, `03:00:36`, `exit 0:0`)

| Route Run ID | Modality | Outcome |
|---|---|---|
| `v2_02_step2_mags` | Multi-sample `--from-step step2` `bins_dir` (no `checkm2_db`) | `GUNC`, `GTDB-Tk --scratch_dir`, `Bakta --tmp-dir`, `Kofam`, `eggNOG`, `dbCAN`, `Panaroo`, `CarveMe` all `valid_product`; `CoverM`/`Virome` `missing_input` |
| `v2_01_pe_e2e` | Raw paired-end FASTQ (`MockBac`, `domain=auto`) | `9/9` stage groups `valid_product` end-to-end |
| `v2_01_pe_e2e` (auto-resume) | Re-run without `--resume` flag | `42/43` tasks `CACHED`, `1` `COMPLETED`, `exit 0` |
| `v2_03_multi_cohort` | 6 mixed routes (`short_se`, `hifi`, `short`, `contigs_bam`, `bins_dir`, `contigs_only`) | Completed cleanly with exact 6-state provenance isolation |

---

## Supplementary Table S6D | Fresh Zero-Cache Comprehensive Feature Matrix (`fresh_all_523f8ba`, Jobs `9256473`, `9256474`, `9256593`, `9256594`, `9261158`, `9284467`)

| Job ID | Test ID / Feature | Verified Outcome |
|---|---|---|
| `9256473` (`5h21m`, `0:0`) | `[T01]` / `[T01b]` Raw PE `9/9` + flagless auto-resume | `9/9` `valid_product`; `42 CACHED / 1 COMPLETED` |
| `9256473` | `[T02]` ONT + Hybrid (`PyPOLCA`) + PE w/ bundled `default_micom_medium.tsv` | `SampleONT` & `MockBacDM` `9/9` `valid_product`; `SampleHybrid` `8/9` + `measured_zero` virome |
| `9256473` | `[T03]` 6-route heterogeneous CSV | All 6 routes completed with exact 6-state isolation |
| `9256474` (`5h26m`) | `[T04]`–`[T09]` `--from-step step2/taxonomy/pathways/pangenome/gem/quality` | All 6 intermediate profiles completed cleanly (`step2`–`gem` without `checkm2_db`; `quality` with `checkm2_db`) |
| `9256474` | `[T10]` Third-party `nf-core/mag` directory ingestion | Completed cleanly (`INDEX.md` emitted) |
| `9256593` (`21m46s`, `0:0`) | `[T14]`–`[T15]` `COMEBin 1.0.4 --use-gpu` (`NVIDIA A100-PCIE-40GB`) | `CUDA available: True`; `binning`/`quality`/`annotation` `valid_product` |
| `9256594` (`2h26m`, `0:0`) | `[T16]` `Kraken2` (`75 GB` standard DB) | `exit 0`; `80 KB` report (`61.81%` classified, `57.61%` *Lactobacillales*) |
| `9256594` | `[T19]` `SingleM` missing-DB isolation | `exit 0`; unaffected branches completed |
| `9261158` (`2h`, `TIMEOUT`) | `[T20b]` Live ENA `ERR2027889` auto-fetch (`V1_SRA_FETCH`) | Download succeeded; chained into `FastQC` → `fastp` → `MEGAHIT` → `Sylph` (walltime ended in assembly) |
| `9284467` (`2h11m`, `0:0`) | `[T11]` Missing-DB isolation (`gtdbtk_db` + `bakta_db`, `--input-role bins`) | `taxonomy`/`annotation` `missing_database`; `CheckM2`/`GUNC`/`CarveMe` `valid_product` |
| `9284467` | `[T12]` `contigs+bam` direct entry | `7/9` `valid_product` (`CoverM` `missing_input`) |
| `9284467` | `[T13]` Bare multi-contig FASTA ambiguity guard | `exit 1` with explicit `--input-role` / `--bam` / `--from-step` guidance |
| `9284467` | `[T17b]` `HUMAnN 4` SGB ChocoPhlAn preflight check | Emitted `[DB VERSION]` warning and cleanly skipped `V1_HUMANN_PROFILE` (`exit 0`, zero crash) |
| `9284467` | `[T18b]` `EukCC 2.3.1` (`YeastR64`) | `quality = valid_product (EukCC)` (`100.0%` completeness, `0.21%` contamination, *Saccharomycetaceae*) |
