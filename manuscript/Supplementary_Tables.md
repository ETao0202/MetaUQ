# Supplementary Tables for MetaUQ

## Supplementary Table S1 | Phase 0 Ground-Truth Recovery Summary Across 10 Synthetic Communities (330 genome–community observations across 46 accessions)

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

Tables S6A–D report historical stage summaries and job records. An existing or supplied product can satisfy a stage without a fresh invocation of every listed package. For the separate review of 25 cases, see [per-process evidence](../docs/step-evidence.md). The [COMEBin version discrepancy](../docs/osc-verification.md) remains unresolved. The inventory lists 1.0.3, while one GPU run used an image tagged 1.0.4 with an internal log reporting 1.0.2.

| Route Run ID | Samples / Modalities | Verified Outcome & Provenance Highlights |
|---|---|---|
| `01_pe_bacteria_e2e` | `MockBac` (`short`) | 9/9 stage groups `valid_product` from raw PE FASTQ to CarveMe + MICOM + Virome |
| `02_contigs_bam` | `contigs` (`contigs_bam`) | 7/9 `valid_product`, including assembly. QC was `valid_no_hit` and abundance was `missing_input`. |
| `03_bins_no_reads` | `mag_plugin_fasta` (`bins_dir`) | 5/9 `valid_product`, including supplied bins. QC and assembly recorded `valid_no_hit`. Abundance and virome recorded `missing_input`. |
| `04_multi_cohort` | 6 mixed routes (`short_se`, `hifi`, `short`, `contigs_bam`, `bins_dir`, `contigs_only`) | Selective branch gating; HiFi & contigs-only cleanly isolate `measured_zero` virome |
| `05_missing_db_isolation` | `mag_plugin_fasta` (ablated `gtdbtk_db`, `bakta_db`) | Taxonomy & Annotation isolate `missing_database`; CheckM2, CarveMe, MICOM finish cleanly |
| `06_nfcore_third_party_v2` | `nfcore` (`external_artifacts`: `bins_dir` + `Assembly/`) | Ingests third-party `nf-core/mag`; Tiara/GUNC/GTDB-Tk/Bakta/Panaroo/CarveMe `valid_product` |
| `08_ont_hybrid_defaultmed` | `SampleONT` (`ont`), `SampleHybrid` (`hybrid`), `MockBacDM` (`short`, `auto`) | ONT Flye + Hybrid PyPOLCA + EukCC (*Saccharomycetaceae* 45.96% comp) + Panaroo (`802 KB`) + bundled `default_micom_medium.tsv` |
| `09_mori_zymo_mock` | `DRR466876_Cell`, `DRR466894_DNA` (`short`, `auto`) | Full 9/9 stages `valid_product` (Binette, 18 nrMAGs, GUNC, GTDB-Tk, Panaroo, CarveMe, MICOM, inStrain, geNomad+vRhyme+PHAMB+CheckV) |

---

## Supplementary Table S6B | Five workflows on the Mori mock communities and PDAC-6 (Fig. 3)

We compared the sample bins available at each workflow’s recorded endpoint before dereplication. We used CheckM2 estimates to define three mutually exclusive quality tiers. High-quality (HQ) bins have ≥90% completeness and ≤5% contamination. Medium-quality (MQ) bins meet ≥50% completeness and ≤10% contamination after excluding HQ. All remaining bins are low quality (LQ). GUNC pass counts use the reported flag across all tiers, independent of the rounded clade separation score (CSS). The results describe workflow outputs and cannot isolate the effect of any one tool. MetaVerity is the figure label for MetaUQ, recorded as `metauq` in the run summaries.

### Mori sample bins and reference recovery (Fig. 3a–c)

| Workflow | Bins | HQ | MQ | LQ | Median N50 (kb) | GUNC pass | Time (min) | Job MaxRSS (GiB) |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| MetaVerity | 36 | 36 | 0 | 0 | 147.870 | 34/36 (94.4%) | 107.7 | 53.37 |
| TOFU-MAaPO 1.6.0 | 36 | 36 | 0 | 0 | 142.244 | 30/36 (83.3%) | 88.4 | 7.48 |
| metaWRAP 1.3.2 | 36 | 35 | 1 | 0 | 122.993 | 31/36 (86.1%) | 175.9 | 35.33 |
| nf-core/mag 3.4.0 | 36 | 34 | 2 | 0 | 143.478 | 28/36 (77.8%) | 51.5 | 6.39 |
| ATLAS 2.18.2 | 78 | 12 | 14 | 52 | 139.911 | 73/78 (93.6%) | 18.9 | 38.16 |

The cell (`DRR466876`) and DNA (`DRR466894`) mocks each contribute 18 references. Each reference counts once per sample, regardless of the number of matching bins. The pooled catalog is excluded. Recovery by skani requires ≥99% average nucleotide identity, ≥85% reference alignment and ≥95% query alignment. The two alignment columns average all bins with a reported match, including matches below the recovery thresholds. The separate BLAST exact-match measure requires an aligned fraction ≥0.90 and purity ≥0.95.

| Workflow | skani, cell | skani, DNA | skani, combined | Mean reference aligned | Mean query aligned | BLAST exact, combined |
|---|---:|---:|---:|---:|---:|---:|
| MetaVerity | 17/18 | 16/18 | 33/36 (91.7%) | 91.24% | 99.29% | 0/36 |
| TOFU-MAaPO | 15/18 | 15/18 | 30/36 (83.3%) | 91.64% | 98.71% | 0/36 |
| metaWRAP | 14/18 | 13/18 | 27/36 (75.0%) | 90.92% | 98.80% | 4/36 |
| nf-core/mag | 14/18 | 14/18 | 28/36 (77.8%) | 90.27% | 98.10% | 0/36 |
| ATLAS | 6/18 | 4/18 | 10/36 (27.8%) | 40.33% | 99.31% | 0/36 |

The [four-workflow summaries](../benchmark/paper_evidence/mori_4way_combined_metrics.tsv) and [ATLAS summary](../benchmark/paper_evidence/atlas_mori_combined_metrics.tsv) give per-sample CheckM2 means, N50 and alignment statistics.

### PDAC-6 sample bins (Fig. 3d–f)

| Workflow | Bins | HQ | MQ | LQ | Median N50 (kb) | GUNC pass | Time (min) | Job MaxRSS (GiB) |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| MetaVerity | 142 | 80 | 51 | 11 | 16.605 | 111/142 (78.2%) | — | — |
| TOFU-MAaPO 1.6.0 | 122 | 74 | 43 | 5 | 27.134 | 104/122 (85.2%) | — | — |
| metaWRAP 1.3.2 | 111 | 60 | 48 | 3 | 26.645 | 91/111 (82.0%) | 795.5 | 35.87 |
| nf-core/mag 3.4.0 | 102 | 59 | 37 | 6 | 29.275 | 72/102 (70.6%) | 293.2 | 9.19 |
| ATLAS 2.18.2 | 163 | 33 | 52 | 78 | 16.685 | 121/163 (74.2%) | 100.3 | 40.59 |

| Sample | MetaVerity | TOFU-MAaPO | metaWRAP | nf-core/mag | ATLAS |
|---|---:|---:|---:|---:|---:|
| ERR9295257 | 11 | 8 | 9 | 9 | 14 |
| ERR9295268 | 9 | 6 | 6 | 7 | 8 |
| ERR9295240 | 7 | 5 | 4 | 6 | 8 |
| ERR9295235 | 6 | 6 | 6 | 4 | 5 |
| ERR9190650 | 74 | 66 | 60 | 53 | 87 |
| ERR9190638 | 35 | 31 | 26 | 23 | 41 |

Fig. 3e includes all 640 bins. The previous plotting window omitted 96 LQ bins (7, 4, 2, 6 and 77 in column order). MetaVerity yielded the most HQ bins, while all four other workflows had higher median N50. The earlier GUNC result of 86/98 applies to PDAC-16 catalog representatives from these six samples. The sample-level comparison uses all 142 MetaVerity bins.

### Recorded endpoints and resource use

Mori runs used 16 workflow threads and requested 128 GiB. MaxRSS records the peak for the Slurm batch step. Dashes indicate unavailable six-sample measurements. The [run records](../benchmark/paper_evidence/benchmark_run_metrics.tsv) and [figure audit](../benchmark/paper_evidence/FIGURE_AUDIT.md) document different timer scopes and retries. Uniform scoring was timed separately.

- **MetaVerity**. The Mori timer runs from the first FastQC submission to the last Binette completion. Peak memory covers the full job, which later timed out and resumed in subsequent jobs. The PDAC-6 bins came from the 16-sample run.
- **TOFU-MAaPO**. The Mori workflow timer covers a run in which SemiBin returned empty tables and four binners contributed to refinement. On PDAC-6, the run timed out at six hours and resumed mapping failed with mismatched sample inputs. The scored output includes five binners, including compressed SemiBin2 bins missing from the export. The recorded A100 time covers only COMEBin for ERR9190650.
- **metaWRAP**. Native refinement applied a CheckM 50/10 filter before independent CheckM2 scoring. The Mori time sums two sample timers. The PDAC-6 time sums completed stages across two parallel slots, excluding input decompression and the interrupted refinement for ERR9190650. That sample resumed from completed binning. Concurrent stages contribute separately to the sum, which therefore exceeds the elapsed time for those stages. MaxRSS is the largest individual batch peak.
- **nf-core/mag**. Both values are workflow timers. On PDAC-6 the timer excludes subsequent uniform scoring.
- **ATLAS**. Both timers include the workflow check and end at unrefined MetaBAT2 output. The first PDAC-6 attempt lost all reads during quality filtering. The tables use the successful retry and a clean Mori run with the same configuration.

---

## Supplementary Table S6C | Exploratory PDAC-16 analysis and post-fix verification (`MUQ_verify_v2`)

### PDAC-16 cohort (`10_pdac_16_cohort`, Fig. 5)

Spain (`PRJEB38625`) contributed six cases and six controls, and Germany (`PRJEB42013`) contributed two of each. The final resumed job (`9240119`) took 11 min 31 s.

| Metric | Value | Notes |
|---|---:|---|
| Samples completing all nine stage groups | 16/16 (100%) | All groups recorded `valid_product` in `cohort_summary.tsv` |
| Sample bins before dereplication | 252 | 123 HQ across 16 assemblies |
| Nonredundant representatives | 162 | 231 cluster members. All 162 met at least the MQ thresholds. |
| HQ representatives | 93/162 (57.4%) | CheckM2 thresholds as in Table S6B |
| Median representative completeness / contamination | 94.49% / 1.435% | CheckM2 1.1.0 |
| Representatives passing GUNC | 128/162 (79.0%) | Reported pass flag, median CSS 0.185 |
| HQ representatives also passing GUNC | 81/162 (50.0%) | 81 of the 93 HQ representatives |
| GTDB R220 species assignments | 156/162 (96.3%) | GTDB-Tk 2.4.0 |
| Panaroo gene clusters | 17,544 | 4.02 MB `gene_presence_absence.csv` |
| Calibrated pathway evaluations | 2,592 | 162 representatives × 16 modules |
| geNomad viral contigs / plasmids | 8,159 / 4,590 | 235 CheckV medium quality or better, 4 PHAMB viral bins and 0 vRhyme viral bins |
| MICOM modeled abundance coverage | 42.43%–74.53% (median 55.38%) | 27–119 active models per sample, 16/16 solved with `lp_fba_supplemented` |
| MICOM community growth (cases vs controls) | 3.372 vs 3.318 | Mann–Whitney U test, p = 0.959 |
| Representative abundances with nominal p < 0.05 | 21/162 | 21/21 agreed in direction across countries, minimum adjusted p = 0.328 |
| MICOM fluxes with nominal p < 0.05 | 425/3,775 | 405/425 agreed in direction across countries, minimum adjusted p = 0.404 |

In 25 of 162 clusters, the first listed member differed from the designated representative. The corrected catalog and abundance annotations use each representative’s own completeness, contamination and quality score. Abundance effects, p values, adjusted p values, MICOM results and sample summaries were unchanged.

Both cohorts contributed to pooled feature selection, so agreement in direction is descriptive. Neither abundance nor modeled flux yielded a discovery at a 5% false discovery rate after Benjamini–Hochberg adjustment.

### Archived checks after corrections (`MUQ_verify_v2`, job `9240118`, `16 CPU / 128 GiB`, zero `--site-config`, zero `--executor local`, `03:00:36`, `exit 0:0`)

| Route Run ID | Modality | Outcome |
|---|---|---|
| `v2_02_step2_mags` | Multi-sample `--from-step step2` `bins_dir` (no `checkm2_db`) | `GUNC`, `GTDB-Tk --scratch_dir`, `Bakta --tmp-dir`, `Kofam`, `eggNOG`, `dbCAN`, `Panaroo`, `CarveMe` all `valid_product`; `CoverM`/`Virome` `missing_input` |
| `v2_01_pe_e2e` | Raw paired-end FASTQ (`MockBac`, `domain=auto`) | `9/9` stage groups `valid_product` end-to-end |
| `v2_01_pe_e2e` (auto-resume) | Re-run without `--resume` flag | `42/43` tasks `CACHED`, `1` `COMPLETED`, `exit 0` |
| `v2_03_multi_cohort` | 6 mixed routes (`short_se`, `hifi`, `short`, `contigs_bam`, `bins_dir`, `contigs_only`) | 54 outcomes in four observed states (40 products, two measured zeros, seven no hits and five missing inputs) |

---

## Supplementary Table S6D | Recorded tests and execution history (`fresh_all_523f8ba`, Jobs `9256473`, `9256474`, `9256593`, `9256594`, `9261158`, `9284467`)

| Job ID | Test ID / Feature | Verified Outcome |
|---|---|---|
| `9256473` (`5h21m`, `0:0`) | `[T01]` / `[T01b]` Raw PE `9/9` + flagless auto-resume | `9/9` `valid_product`; `42 CACHED / 1 COMPLETED` |
| `9256473` | `[T02]` ONT + Hybrid (`PyPOLCA`) + PE w/ bundled `default_micom_medium.tsv` | `SampleONT` & `MockBacDM` `9/9` `valid_product`; `SampleHybrid` `8/9` + `measured_zero` virome |
| `9256473` | `[T03]` 6-route heterogeneous CSV | Six inputs, 54 outcomes in four observed states (40 products, two measured zeros, seven no hits and five missing inputs) |
| `9256474` (`5h26m`) | `[T04]`–`[T09]` `--from-step step2/taxonomy/pathways/pangenome/gem/quality` | All 6 intermediate profiles completed cleanly (`step2`–`gem` without `checkm2_db`; `quality` with `checkm2_db`) |
| `9256474` | `[T10]` Third-party `nf-core/mag` directory ingestion | Completed cleanly (`INDEX.md` emitted) |
| `9256593` (`21m46s`, `0:0`) | `[T14]`–`[T15]` COMEBin GPU image tagged 1.0.4 (`NVIDIA A100-PCIE-40GB`) | `CUDA available: True`; `binning`/`quality`/`annotation` `valid_product` |
| `9256594` (`2h26m`, `0:0`) | `[T16]` `Kraken2` (`75 GB` standard DB) | `exit 0`; `80 KB` report (`61.81%` classified, `57.61%` *Lactobacillales*) |
| `9256594` | `[T19]` `SingleM` missing-DB isolation | `exit 0`; unaffected branches completed |
| `9261158` (`2h`, `TIMEOUT`) | `[T20b]` Live ENA `ERR2027889` auto-fetch (`V1_SRA_FETCH`) | Download succeeded; chained into `FastQC` → `fastp` → `MEGAHIT` → `Sylph` (walltime ended in assembly) |
| `9284467` (`2h11m`, `0:0`) | `[T11]` Missing-DB isolation (`gtdbtk_db` + `bakta_db`, `--input-role bins`) | `taxonomy`/`annotation` `missing_database`; `CheckM2`/`GUNC`/`CarveMe` `valid_product` |
| `9284467` | `[T12]` `contigs+bam` direct entry | `7/9` `valid_product` (`CoverM` `missing_input`) |
| `9284467` | `[T13]` Bare multi-contig FASTA ambiguity guard | `exit 1` with explicit `--input-role` / `--bam` / `--from-step` guidance |
| `9284467` | `[T17b]` `HUMAnN 4` SGB ChocoPhlAn preflight check | Emitted `[DB VERSION]` warning and cleanly skipped `V1_HUMANN_PROFILE` (`exit 0`, zero crash) |
| `9284467` | `[T18b]` `EukCC 2.3.1` (`YeastR64`) | `quality = valid_product (EukCC)` (`100.0%` completeness, `0.21%` contamination, *Saccharomycetaceae*) |
