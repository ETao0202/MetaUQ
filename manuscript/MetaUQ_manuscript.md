# MetaUQ: An Input-Driven, Epistemically Calibrated Metagenomic Workflow from Raw Reads to Community Metabolic Models

**Target Venues:** *Bioinformatics* (Original Paper) / *Briefings in Bioinformatics* / *GigaScience* / *Microbiome*  
**Repository:** [https://github.com/ETao0202/MetaUQ](https://github.com/ETao0202/MetaUQ)  
**Pinned Container Digest:** `ghcr.io/etao0202/metauq@sha256:1b9caf379c78f4dfab5e22a4fc3a6fe48f12f9a654e294c7c29d8dccd061fe04`

---

## Abstract

MetaUQ records the outcome of each metagenomic analysis stage so that users can distinguish a measured zero from a missing input, an unavailable database or a failed task. We assessed recovery and calibration in ten simulated communities and in independent benchmark controls. Across 330 genome–community observations, the distribution of expected depth differed between recovered and missed genomes but overlapped. For 46,800 module evaluations on Zymo bins, calibration reduced root mean squared error from 0.1921 to 0.1555. The observed false-positive rate among absent modules was 1.10%. In eight CAMI II samples, alert recall was 100% and mean precision was 88.1% in mouse gut and 97.1% in marine samples. In a five-workflow comparison on two Mori mock samples, MetaUQ recovered 33 of 36 sample–reference pairs (91.7%). All 36 MetaUQ bins met the benchmark’s high-quality (HQ) criteria and 34 passed GUNC. On six pancreatic ductal adenocarcinoma (PDAC) study samples, MetaUQ yielded the most HQ bins (80 of 142 bins) but had the lowest median contig N50 (16.6 kb) of the five workflows. In a separate analysis of 49 participants, pruning reduced the number of prevalent candidate species by 43.9%, with the same validation AUROC (0.7667) before and after pruning. In a balanced analysis of 16 samples (eight cases and eight controls), all nine stage groups produced outputs for each sample. Of 162 representative genomes, 93 (57.4%) met the HQ criteria, 128 (79.0%) passed GUNC and 81 met both criteria. GTDB assigned 156 representatives to species. MICOM models accounted for 42.4%–74.5% of sample abundance. No abundance or modeled flux difference met the 5% false discovery rate threshold.

---

## 1. Introduction

A missing value in a metagenomic analysis has several possible explanations. An assay may have returned zero, an analysis may have found no applicable result, or a required resource may have been unavailable. These distinctions matter when a study combines samples that enter a workflow at different stages.

MetaUQ records the state of each stage for each input. We asked how these records describe missing results, how estimates compare with known references in benchmark datasets, and how the outputs of five workflows differ on the same samples. We report recovery, quality indicators and timing separately because the workflows do not all stop at the same point. We also examine how representative selection and multiple testing affect the interpretation of a small case–control analysis.

---

## 2. Results

### 2.1 Input routes and reporting of stage outcomes

The workflow plan records which analyses apply to each input. The software directory in **Fig. 1** includes alternatives and planned modules. The execution index distinguishes six states. A valid product records an output, a measured zero records a completed measurement of zero, and no hit includes stages that do not apply. Missing inputs, unavailable databases and failed tasks have separate states.

For example, the archived contigs-and-alignment case had seven stages with products. QC was inapplicable and abundance estimation lacked an input. The supplied-bin case had five stages with products, including the binning stage because a product had been provided. An indexed product therefore need not represent a newly executed task (**Supplementary Table S6A**).

The 17 tests in **Fig. 6** contributed 30 input records and 270 stage outcomes. Of these, 157 had valid products, three were measured zeros, 58 had no hit or were inapplicable, 50 lacked inputs and two lacked a database. The zero recorded failures apply to tests that supplied stage summaries. A separate audit of 25 cases distinguishes newly completed tasks, cached tasks and index validation.

---

### 2.2 Gene recovery and expected depth in simulated communities

We followed 1,190,170 annotated genes in ten simulated communities (**Supplementary Table S1**). The fraction of the original 1,170,566 chromosomal genes represented at each successive stage was 50.51%, 41.31% and 31.45%. The corresponding fractions for the 19,604 plasmid genes were 48.50%, 15.30% and 10.84% (**Fig. 2a**). The plotted percentages use the starting totals throughout.

The 330 genome–community observations represent 46 distinct accessions. Median expected depth was 2.18× among the 181 missed observations and 14.41× among the 149 recovered observations (**Fig. 2b**). The distributions overlapped. A separate simulation in **Supplementary Table S2** compared predictors under leave-one-community-out validation. The truth-matched CheckM2 baseline had an AUROC of 0.8986 and Brier score of 0.1334. LightGBM using oracle features achieved 0.9185 and 0.0964, respectively. These estimates describe the simulation and cannot establish the performance of the deployed forecaster.

### 2.3 Module calibration and alert performance

Across 240 Zymo bins and 46,800 module–bin pairs, raw module fullness had a root mean squared error (RMSE) of 0.1921 and a false-positive rate of 0% among truly absent modules. Inverse-completeness scaling yielded an RMSE of 0.1777. Eisenhofer scaling had a lower RMSE of 0.1472 but an absent-module false-positive rate of 23.56%. The corresponding values for MetaPOAP were 0.1744 and 100% (**Fig. 2c**, **Supplementary Table S3**).

At τ = 0.30, MetaUQ had an RMSE of 0.1555, mean absolute error of 0.0712 and observed false-positive rate of 1.10%. The observed rate exceeded the nominal 1% target. The denominator comprises truly absent modules, so this rate differs from the false discovery rate among positive calls.

All eight CAMI II samples had 100% alert recall. Mean precision was 88.1% for mouse gut and 97.1% for marine samples (**Fig. 2d**, **Supplementary Table S4**). Precision varied by sample, reaching 62.5% in mouse gut sample 7. These metrics evaluate the alerts themselves.

---

### 2.4 Genome recovery and bin quality across five workflows (`Fig. 3`)

We compared MetaUQ (labeled MetaVerity in the figures), TOFU-MAaPO 1.6.0, metaWRAP 1.3.2, nf-core/mag 3.4.0 and ATLAS 2.18.2 on two Mori mock samples and six samples from the pancreatic ductal adenocarcinoma study (PDAC-6). CheckM2 and GUNC scores were available for all 862 sample-level bins before dereplication, including 222 from Mori and 640 from PDAC-6 (**Fig. 3**, **Supplementary Table S6B**).

**Mori mock communities.** Each sample contained 18 reference genomes. Across the 36 sample–reference pairs, MetaUQ recovered 33 (91.7%), TOFU-MAaPO 30, metaWRAP 27, nf-core/mag 28 and ATLAS 10 under the skani criteria (**Fig. 3a**). The separate BLAST exact-match assessment yielded two hits per sample for metaWRAP and none for the other four workflows. Mean reference alignment was highest for TOFU-MAaPO (91.64%, compared with 91.24% for MetaUQ). Mean query alignment was highest for ATLAS (99.31%, compared with 99.29% for MetaUQ) despite its lower mean reference alignment (40.33%).

All 36 bins from each of MetaUQ and TOFU-MAaPO met the high-quality (HQ) criteria, compared with 35/36 for metaWRAP, 34/36 for nf-core/mag and 12/78 for ATLAS. The GUNC pass rates were 34/36 (94.4%) for MetaUQ, 30/36 (83.3%) for TOFU-MAaPO, 31/36 (86.1%) for metaWRAP, 28/36 (77.8%) for nf-core/mag and 73/78 (93.6%) for ATLAS. MetaUQ had the highest median contig N50 (147.9 kb) on Mori (**Fig. 3b–c**).

**PDAC-6.** ATLAS yielded the most bins (163), of which 33 met the HQ criteria. MetaUQ yielded 80 HQ bins out of 142, compared with 74/122 for TOFU-MAaPO, 60/111 for metaWRAP and 59/102 for nf-core/mag (**Fig. 3d–f**). The GUNC pass rate for MetaUQ (111/142, 78.2%) was lower than for TOFU-MAaPO (104/122, 85.2%) and metaWRAP (91/111, 82.0%), and higher than for nf-core/mag (72/102, 70.6%) and ATLAS (121/163, 74.2%). Median contig N50 was 16.605 kb for MetaUQ, 27.134 kb for TOFU-MAaPO, 26.645 kb for metaWRAP, 29.275 kb for nf-core/mag and 16.685 kb for ATLAS.

**Timing and scope.** On Mori, the recorded times were 107.7 min for MetaUQ, 88.4 min for TOFU-MAaPO, 175.9 min for metaWRAP, 51.5 min for nf-core/mag and 18.9 min for ATLAS. MetaUQ’s timer ended at bin refinement, before the subsequent timeout and resumed analyses. The metaWRAP value sums two sample timers. ATLAS stopped at unrefined bins on both datasets. Differences in endpoints and retries preclude a comparison of end-to-end runtimes. Comparable six-sample timings were unavailable for MetaUQ and TOFU-MAaPO.

---

### 2.5 Workflow recovery and species profiles across cohorts

In the recorded Mori comparison, the baseline and validation-only arms completed cold runs in 1,698 and 1,885 s. The recovery arm reused all 24 tasks on a rerun and took 9 s. After a database change it reused 13 of 24 tasks and took 40 s. These timing differences include the effects of cache state. Under the injected failure, the first two arms stopped after 179 and 178 s, whereas the recovery arm completed in 182 s. The validation-only and recovery arms both detected the input mismatch (**Fig. 4a–b**, **Supplementary Table S5**).

In a separate analysis of 49 participants, the number of detected species fell from 1,999 to 1,260 after pruning. Among species detected in at least 15% of the Spanish cohort, counts fell from 424 to 238 (43.9%). The [German cohort AUROC](../benchmark/paper_evidence/pdac49_parslet_summary.tsv) was 0.7667 for both models. These observations do not establish which individual detections were false positives.

Among the 12 highest-ranked features, eight showed the same direction of association in Spain and Germany, three showed opposite directions and one had a centered German AUROC of zero (**Fig. 4c–d**). In the [full list of 20 features](../benchmark/paper_evidence/pdac49_parslet_top20.tsv), 15 agreed in direction.

---

### 2.6 Exploratory analysis of the PDAC-16 cohort (`Fig. 5`)

The PDAC-16 cohort included six cases and six controls from Spain (`PRJEB38625`) and two cases and two controls from Germany (`PRJEB42013`). All 16 samples had a `valid_product` status for each of nine stage groups (**Supplementary Table S6C**).

**Representative genomes.** Of 252 sample-level bins, 123 met the HQ criteria. The catalog comprised 162 clusters with 231 member bins. In 25 clusters the first listed member differed from the selected representative. We report the quality of the selected representative in each cluster. In total, **93/162 representatives (57.4%) met the HQ criteria**, 128/162 (79.0%) passed GUNC and **81/162 (50.0%) met both criteria** (**Fig. 5a**). Median CheckM2 completeness was 94.49% and median contamination was 1.435%. GTDB R220 assigned 156 representatives (96.3%) to species. Panaroo identified 17,544 gene clusters, and the pathway analysis covered 2,592 representative–module pairs (162 representatives × 16 modules).

**Viruses and plasmids.** Across the 16 samples, geNomad reported 8,159 viral contigs and 4,590 plasmid contigs. CheckV classified 235 viral contigs as medium quality or higher. PHAMB reported four viral bins and vRhyme reported none.

**Community models.** Active MICOM models covered 42.43%–74.53% of sample relative abundance (median 55.38%), with 27–119 active models per sample (**Fig. 5b**). Median modeled community growth was 3.372 for cases and 3.318 for controls (Mann–Whitney *p* = 0.959). The final resumed job took 11 min 31 s.

**Exploratory comparisons.** In pooled two-sided Mann–Whitney tests, 21 of 162 representatives had nominal *p* < 0.05 for abundance. All 21 differences had the same direction in Spain and Germany (**Fig. 5c**). Of 3,775 modeled reactions, 425 had nominal *p* < 0.05 for flux, with 405 differences in the same direction and 20 in opposite directions across cohorts (**Fig. 5d**). Both cohorts contributed to feature selection, so agreement in direction does not establish independent replication. No difference met the 5% false discovery rate threshold. The minimum Benjamini–Hochberg adjusted *p* values were 0.328 for abundance and 0.404 for flux.

---

## 3. Discussion

The six outcome states distinguish an observed zero or an empty result from missing resources and failed execution. This distinction matters when analyses start from different input types or reuse results from earlier runs. The scope of the software diagram in Fig. 1 extends beyond the execution evidence in Fig. 6.

The results illustrate three limits on interpreting the workflow comparisons.

1. **Reference recovery and bin quality measure different outcomes.** On Mori, MetaUQ and TOFU-MAaPO each produced 36 HQ bins, but they recovered 33 and 30 sample–reference pairs, respectively. ATLAS had a high GUNC pass rate (73/78) despite recovering 10 of 36 sample–reference pairs. A passing GUNC flag alone therefore gives limited information about reference recovery. On PDAC-6, MetaUQ produced the most HQ bins, but all four other workflows had a higher median N50. The comparison reflects the complete set of choices made by each workflow through its recorded endpoint. It cannot isolate the contribution of an individual binner or refinement tool (**Fig. 3**).
2. **Catalog selection changes the denominator.** The 142 MetaUQ sample bins in PDAC-6 and the 162 representatives from PDAC-16 describe different populations. For example, the GUNC pass rate was 111/142 in the six-sample comparison and 128/162 for the full representative catalog. Within that catalog, 81 representatives both passed GUNC and met the HQ criteria. These quality assessments are separate from the exploratory case–control tests, which yielded no discoveries after adjustment for multiple comparisons (**Fig. 5**).
3. **Execution evidence has a limited scope.** The [audit of 25 cases](../docs/comparison-coverage.md) recorded 565 completed tasks and 118 cached tasks. Evidence covered 33 of 39 registered steps. Of these, 25 had at least one newly completed task, seven had only cached tasks and one was the separately verified cohort index. The remaining six lacked execution evidence in those traces. None of the four proposed comparisons of individual tools had paired scores. The 20 successful public control checks establish that those controls returned expected results. They do not establish the relative accuracy of the tools. The 17 tests in **Fig. 6** have a different denominator because only tests with stage summaries contributed to that figure.

---

## 4. Methods

### 4.1 Input Discovery, Ambiguity Guards, and Incremental `plan.json` Engine
MetaUQ's Python orchestrator (`src/metauq_orchestrator.py`) discovers inputs recursively or from structured CSV/TSV samplesheets supporting `sample_id`, `library_id`, `group_id`, `domain`, `read_type`, `fastq_1`, `fastq_2`, `single_reads`, `long_reads`, `sra`, `contigs`, `bam`, `bins_dir`, `genome`, `viral_contigs`, and third-party artifact layouts (`metaWRAP`, `nf-core/mag` expanding both `Assembly/` contigs and `GenomeBinning/*/bins`). Bare FASTA files lacking paired BAM files raise `AmbiguousInputError` unless disambiguated via `--input-role contigs|genome`. Each discovered sample/library emits an explicit dependency DAG in `<outdir>/plan.json` governed by declarative step definitions (`src/metauq_registry.py`), SHA-256 input fingerprinting (`--hash_inputs`), and an automatic local database scanner (`scan_databases`). When `micom_medium.tsv` is not provided in `--db_dir`, MetaUQ falls back deterministically to its packaged Western-diet/AGORA medium (`assets/default_micom_medium.tsv`). Runtime selection (`resolve_container_runtime`) automatically probes `apptainer -> singularity -> docker` unless overridden.

### 4.2 Quality Control, Multi-Modality Assembly, Binning, and Multi-Domain Recovery
- **Short-read QC & ENA Phred Auto-Rescue:** `FastQC` and `fastp` (`0.23.4`, default `-q 20 -u 30 -n 5 -l 50`). When binned/quantized public archive Phred scores (such as ENA `Kartal 2022` `qmax=10`) empty `-q 20` outputs, `V1_FASTP_TRIM` and `V1_FASTP_SE` automatically cascade through `-Q -l 50` and `-Q -l 30` with strict `test -s` validation before downstream taxonomic (`Sylph 0.8.0`) or assembly (`MEGAHIT 1.2.9`, `metaSPAdes 4.3.0`) execution.
- **Long-Read & Hybrid Execution:** `Chopper` (`0.15.0`) trims HiFi/ONT reads prior to `metaMDBG` (`1.4`), `Flye` (`2.9.7`), `hifiasm_meta` (`hamtv0.3.5`), or `Myloasm` (`0.7.1`) assembly; hybrid short+long samples polish long-read assemblies with `PyPOLCA` (`0.5.0`) after `minimap2` (`2.31`) / `bwa` alignment.
- **Multi-Binner Ensemble & Refinement:** Ready contig/BAM pairs dispatch parallel `SemiBin2` (`2.1.0`), `MetaBAT2` (`2.18`), `VAMB` (`5.0.4`), `COMEBin` (version varies by record, see below), and `QuickBin`/`CONCOCT`, consolidated via `Binette` (`1.2.0`) or `DAS Tool`. Eukaryotic bins route via `Tiara` (`1.0.3`) to `EukCC` (`2.3.1`). Chromosomal plasmid linkage uses `geNomad` (`1.11.2`) and `REMAG` (`0.6.2`).
- **Prokaryotic QC, Dereplication & Quantification:** Filtered MAGs pass `CheckM2` (`1.1.0`), `GUNC` (`1.0.6`), `GTDB-Tk` (`2.4.0`), `skani` (`0.2.2`) species/strain dereplication (default 95%/99% ANI), and `CoverM` (`0.7.0`) relative abundance quantification.
- **Functional Annotation & Metabolic Modeling:** Non-redundant MAGs undergo `Bakta` (`1.12.2`), `eggNOG-mapper` (`2.1.13`), `run_dbcan` (`4.1.4`), `KofamScan` (`1.3.0`), `AMRFinderPlus` (`4.0.19`), and `Panaroo` (`1.5.0`) pangenomics, followed by `CarveMe` (`1.6.6`) SBML single-genome reconstruction and `MICOM` (`0.37.0`) community flux balance analysis.
- **Virome Discovery, Binning & Host Prediction:** `geNomad` (`1.11.2`) provirus/viral contigs pass `vRhyme` (`1.1.0`) and `PHAMB` (`VAMB` + `geNomad` + `VAMB`), `CheckV` (`1.1.1`) quality control, and `iPHoP` (`1.3.3`) host prediction.

The software inventory describes available modules. A historical stage result does not verify all executables grouped under that stage. The inventory lists COMEBin 1.0.3. A separate GPU run used image tag 1.0.4 and reported 1.0.2 in its log. We could not establish a single binary version across those records. The six virome steps have no current process evidence in the 25 audited cases.

### 4.3 Calibration measures
1. **Attribution Uncertainty & Read-Theft Risk (`sylph_decoy_pruner.py`):** From `Sylph` containment $c = n_c / d_c$, reassigned fraction $r = n_{\text{reas}} / (n_c + n_{\text{reas}})$, and ANI proximity $a = \text{clip}((\text{Adjusted\_ANI} - 90)/10, 0, 1)$, MetaUQ computes $\text{read\_theft\_risk} = \text{clip}(0.55 r + 0.45(1 - c), 0, 1)$ and $\text{attribution\_uncertainty} = \text{clip}(0.70 r + 0.30(1 - c)a, 0, 1)$. Default pruning thresholds retain candidates satisfying $\text{Eff\_cov} \ge 0.25$, $c \ge 0.15$, $\text{Adjusted\_ANI} \ge 95.0$, and $r \le 0.50$.
2. **Pre-Assembly KO Forecast (`sylph_forecaster.py`):** Employs 6 observable features ($\log(1+\text{Eff\_cov})$, $1/(1+\text{Eff\_cov})$, $\text{Adjusted\_ANI}/100$, $\min(1, (n_c/d_c)/\max(\text{ANI}^{31}, 0.10))$, $\log(1 + 100r)$, and $\log(1+N_{\text{detected}})$) calibrated in grouped cross-validation in simulations. Table S2 reports the oracle-feature estimates separately.
3. **Module calibration and observed false positives (`metauq_cli.py`):** For each `(bin, module)` entry with observed KO completeness $o$ and prior calibrated score $p \in [0, 1]$, MetaUQ reports:
   $$c_{\text{MetaUQ}} = \begin{cases} \text{clip}(p, 0, 1) & \text{if } o > 0 \text{ or } p \ge \tau \\ 0 & \text{otherwise} \end{cases}$$
   with default threshold $\tau = 0.30$ (`fp_budget = 0.01`, observed false-positive rate `0.011` in this benchmark).

### 4.4 Scope and denominators of the workflow comparisons

The [benchmark audit](../benchmark/paper_evidence/FIGURE_AUDIT.md) documents the five workflows, their recorded endpoints and the [scope of each timer](../benchmark/paper_evidence/benchmark_run_metrics.tsv). The Mori runs (`DRR466876_Cell` and `DRR466894_DNA`) used a 16-thread workflow setting and requested 128 GiB of memory. Scheduler reservations and measured peak memory differ. The benchmark excludes the pooled Mori catalog. For PDAC-6, the MetaUQ bins came from the corresponding six samples of the PDAC-16 run, before representative selection. ATLAS contributed unrefined output from retry runs on both datasets. Four binners contributed to TOFU-MAaPO on Mori because the SemiBin tables were empty. The PDAC-6 comparison used the recovered five-binner TOFU-MAaPO output after a timeout and mapping failure. The largest metaWRAP sample required a separate refinement run.

The CheckM2 tiers are specific to this benchmark. HQ denotes ≥90% completeness and ≤5% contamination. Medium quality (MQ) denotes ≥50% completeness and ≤10% contamination after excluding HQ bins. The remaining bins are low quality (LQ). GUNC status follows the reported pass flag. For Mori alone, reference recovery counts each reference once per sample at ≥99% skani average nucleotide identity, ≥85% reference alignment and ≥95% query alignment. Mean aligned fractions include all matched bins regardless of recovery status.

---

---

## 5. Code and data availability

The [MetaUQ repository](https://github.com/ETao0202/MetaUQ) contains [benchmark evidence](../benchmark/paper_evidence/FIGURE_AUDIT.md), [figure sources](figures/FIGURE_SOURCES.md), the [plotting script](../scripts/make_paper_figures.py) and [software verification records](../docs/comparison-coverage.md). The public tables omit raw sample data and local execution paths.

---

## Figure Legends

### Figure 1. Input routes and software modules in MetaUQ

[![Input routes and software modules in MetaUQ](figures/Fig1_architecture_and_routes.png)](figures/Fig1_architecture_and_routes.pdf)

**A** The central path follows reads through quality control (QC), assembly, binning and selection of nonredundant metagenome-assembled genomes (MAGs) to abundance estimates. Blue lines indicate taxonomic profiling. Orange lines indicate functional and other downstream analyses. Cylinders denote databases, magnifying glasses denote QC checks and table icons denote tabular outputs. An asterisk marks an optional dependency or an external database.

**B** The module directory groups software by function. MetaVerity is the name used for MetaUQ in the figures. Planned capabilities are labeled separately. Inclusion in the diagram describes the software design and does not establish that a module ran successfully.

### Figure 2. Gene recovery, sequencing depth and calibration

[![Gene recovery, sequencing depth and calibration](figures/Fig2_stage_collapse_and_uncertainty.png)](figures/Fig2_stage_collapse_and_uncertainty.pdf)

**a** Percentages of 1,170,566 chromosomal genes and 19,604 plasmid genes retained at each stage in ten simulated communities. Each series uses its original gene count as the denominator.

**b** Each point represents one genome in one community. Violin widths show density on a base-10 logarithmic depth scale. White diamonds mark medians and black bars mark interquartile ranges for missed (181) and recovered (149) observations.

**c** Root mean squared error (RMSE) of module fullness versus the false-positive rate among absent modules for 240 Zymo bins (46,800 bin–module pairs). The red curve varies the calibration threshold. At τ = 0.30, RMSE was 0.1555 and the observed rate was 1.10%. Shading marks 0–5% on the log(1 + percentage) axis.

**d** Alert recall (open circles) and precision (filled dots) for four mouse gut and four marine CAMI II samples. Lines join measurements from the same sample.

### Figure 3. Recovery and bin quality across five workflows

[![Recovery and bin quality across five workflows](figures/Fig3_competitor_benchmark.png)](figures/Fig3_competitor_benchmark.pdf)

**a–c** Two Mori samples yielded 222 bins. MetaVerity denotes MetaUQ and TOFU denotes TOFU-MAaPO. **a** Each of 18 references counts once per sample, giving 36 opportunities for recovery under the alignment criteria in Methods. **b** GUNC clade separation scores. Boxes span the interquartile range (IQR), lines mark medians, diamonds mark means and whiskers extend to the last observation within 1.5 IQRs. The dashed line marks 0.45. Pass counts use the reported flag. **c** Rings mark 25% increments. The six measures are the high-quality (HQ) fraction, GUNC pass fraction, recovery, mean aligned query and reference fractions, and median N50 relative to the largest median.

**d–f** Six PDAC study samples yielded 640 bins before dereplication. **d** Counts by sample and workflow. **e** Each point represents one bin. The vertical axis uses log(1 + contamination percentage). Shading indicates the HQ region. **f** HQ requires at least 90% completeness and at most 5% contamination. Medium quality requires at least 50% completeness and at most 10% contamination after excluding HQ bins. All other bins are low quality. Diamonds count GUNC passes across tiers. ATLAS supplied unrefined outputs. TOFU results include a recovery run.

### Figure 4. Workflow recovery tests and cross-cohort species profiles

[![Workflow recovery tests and cross-cohort species profiles](figures/Fig4_engineering_resilience_ablation.png)](figures/Fig4_engineering_resilience_ablation.pdf)

**a** Elapsed seconds on a logarithmic scale for three configurations on Mori. Arm A omits validation, B stops on validation failure and C adds recovery and cache reuse. Baselines for A and B are cold runs. C is a cached rerun. Out-of-memory times include failed attempts.

**b** Guard and recovery outcomes for an input mismatch and an injected failure, respectively. Fractions are cached tasks divided by cached plus completed tasks. Dashes indicate unmeasured conditions.

**c** Species detected before and after pruning. The darker bars show species present in at least 15% of the Spanish cohort.

**d** For the 12 highest-ranked Parslet features, lines connect the area under the receiver operating characteristic curve (AUROC) minus 0.5 in Spain (blue circles, 38 participants) and Germany (green squares, 11 participants). Pancreatic cancer was the positive class. Eight features had the same direction in both cohorts.

### Figure 5. Representative genome quality and exploratory differences in PDAC-16

[![Representative genome quality and exploratory differences in PDAC-16](figures/Fig5_pdac16_multiomic_clinical.png)](figures/Fig5_pdac16_multiomic_clinical.pdf)

**a** Each point represents one of 162 cluster representatives. Shading marks the high-quality region defined in Fig. 3f. Of 93 representatives in this region, 81 passed GUNC. Teal points denote passes and amber crosses denote flagged representatives.

**b** Fraction of sample abundance covered by active MICOM models. Points show individual samples and lines show group medians. Spain contributed six cases and six controls, Germany two of each.

**c** Case minus control differences in mean abundance, in percentage points, for the seven representatives with the smallest pooled two-sided Mann–Whitney p values.

**d** Mean case minus control differences in modeled reaction flux for 425 of 3,775 reactions with nominal p < 0.05. Directions agreed for 405 reactions and differed for 20. Both axes use an inverse hyperbolic sine scale with original-unit ticks (k = 1,000). Both cohorts contributed to feature selection. Minimum Benjamini–Hochberg adjusted p values were 0.328 for abundance and 0.404 for flux.

### Figure 6. Recorded outcomes across nine workflow stages

[![Recorded outcomes across nine workflow stages](figures/Fig6_fresh_feature_verification.png)](figures/Fig6_fresh_feature_verification.pdf)

Each mark represents one input record at one stage. Seventeen tests with cohort summaries contributed 30 records across nine stages (270 outcomes). Within each test, marks follow input order. T02 contains three records, T03 contains six on two lines and T04–T09 contain two each. All other rows contain one record.

Filled teal circles indicate valid products (157), open amber circles indicate measured zeros (3) and gray dashes indicate no hit or an inapplicable stage (58). Blue triangles mark missing inputs (50) and purple diamonds mark missing databases (2). No included record carried a failed status (red cross).

The denominator excludes tests without a stage summary. These observations cannot establish a pass rate for individual software packages or for the separate 39-step registry.
