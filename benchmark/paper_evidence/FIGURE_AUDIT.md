# Benchmark and figure audit

All bin counts are before dereplication unless a catalog is explicitly identified. The CheckM2 thresholds define operational tiers for this benchmark. HQ requires completeness ≥90% and contamination ≤5%. MQ excludes HQ and requires completeness ≥50% and contamination ≤10%. All other bins are LQ. GUNC counts use the reported flag even when the printed score is rounded.

## Mori mock communities

| Pipeline | MAGs | HQ | MQ | LQ | Median N50 (kb) | GUNC pass | Time (min) | Job MaxRSS (GiB) |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| MetaVerity | 36 | 36 | 0 | 0 | 147.870 | 34/36 (94.4%) | 107.7 | 53.37 |
| TOFU-MAaPO 1.6.0 | 36 | 36 | 0 | 0 | 142.244 | 30/36 (83.3%) | 88.4 | 7.48 |
| metaWRAP 1.3.2 | 36 | 35 | 1 | 0 | 122.993 | 31/36 (86.1%) | 175.9 | 35.33 |
| nf-core/mag 3.4.0 | 36 | 34 | 2 | 0 | 143.478 | 28/36 (77.8%) | 51.5 | 6.39 |
| ATLAS 2.18.2 | 78 | 12 | 14 | 52 | 139.911 | 73/78 (93.6%) | 18.9 | 38.16 |

Two samples contribute 18 reference genomes apiece. The pooled nrMAG catalog is excluded. A skani recovery requires ≥99% ANI, ≥85% aligned reference and ≥95% aligned query. The reference and query columns below are means of the per-bin fractions, independent of that cutoff. These are alignment metrics, distinct from the canonical BLAST exact-match calculation.

| Pipeline | skani recovered | Reference aligned | Query aligned |
| --- | ---: | ---: | ---: |
| MetaVerity | 33/36 | 91.24% | 99.29% |
| TOFU-MAaPO 1.6.0 | 30/36 | 91.64% | 98.71% |
| metaWRAP 1.3.2 | 27/36 | 90.92% | 98.80% |
| nf-core/mag 3.4.0 | 28/36 | 90.27% | 98.10% |
| ATLAS 2.18.2 | 10/36 | 40.33% | 99.31% |

[Run metrics](benchmark_run_metrics.tsv) record the source and scope of each timer. Slurm MaxRSS is for the batch step. Memory reservations are not measured peaks. Mori used a 16-thread workflow setting and 128 GiB request. The scheduler may reserve additional slots for memory.

- MetaVerity ran from the first FastQC submission to the second Binette completion in job 8977049. The multi-omic job later timed out. Its peak covers that whole job, not just refinement. Subsequent runs resumed through job 8986240. The time shown is for MAG production only.
- TOFU produced empty SemiBin tables on Mori. Four other binners contributed to refinement. It was faster than MetaVerity and had a slightly higher mean reference-aligned fraction.
- metaWRAP time sums the two recorded workflow timers (5,241 + 5,311 s). Slurm elapsed time including setup was 2 h 56 min 32 s. ATLAS recorded the shortest timer, with a different endpoint.
- The [nine earlier ATLAS attempts](atlas_mori_attempts.tsv) include seven failures and two cancellations. The DRR466894 log showed 99.78% read loss, and the last attempt still referred to corrected input. A cancelled job with exit code 0 does not establish a usable result.
- ATLAS 2.18.2 job `9389295` used a clean directory with the two [Mori gut mock samples](https://academic.oup.com/dnaresearch/article/30/3/dsad010/7179629) and the same configuration file as PDAC-6 job `9321800`. It completed 37 tasks. The timer includes the workflow check and ends at unrefined MetaBAT2 output. Both ATLAS comparisons use this endpoint. Their runtime and quality results do not represent a full default run with refinement.
- [Per-sample counts](atlas_mori_retention.tsv) show 39 bins for each sample. [Quality scores](atlas_mori_per_bin.tsv) cover all 78 bins. The [reference comparison](atlas_mori_combined_metrics.tsv) recovered 6 of 18 references in the cell mock and 4 of 18 in the DNA mock. Each reference counts once per sample. The pooled recovery is 10/36, even though all 78 bins have a match.
- Job `9389318` finished the quality tables and failed at the reference comparison because the file pattern excluded the reference extension. Job `9389972` produced the comparison tables but stopped before the final join because a shell variable was missing. Job `9389992` repeated both reference comparisons and completed the table join. Both reference tables were byte-identical to those from the preceding job. [Scoring records](atlas_mori_scoring.tsv) preserve the failed attempts.
- The [table join](../../scripts/osc/join_mori_scores.py) checks sample and bin identifiers, quality tiers, and reported GUNC flags. It keeps one highest-ANI match per bin and breaks ties by reference and query alignment fractions, then reference ID. As a cross-check, all 36 nf-core/mag rows and both sample summaries matched the earlier four-pipeline dataset.

## PDAC-6 gut metagenomes

| Pipeline | MAGs | HQ | MQ | LQ | Median N50 (kb) | GUNC pass | Time (min) | Job MaxRSS (GiB) |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| MetaVerity | 142 | 80 | 51 | 11 | 16.605 | 111/142 (78.2%) | — | — |
| TOFU-MAaPO 1.6.0 | 122 | 74 | 43 | 5 | 27.134 | 104/122 (85.2%) | — | — |
| metaWRAP 1.3.2 | 111 | 60 | 48 | 3 | 26.645 | 91/111 (82.0%) | 795.5 | 35.87 |
| nf-core/mag 3.4.0 | 102 | 59 | 37 | 6 | 29.275 | 72/102 (70.6%) | 293.2 | 9.19 |
| ATLAS 2.18.2 | 163 | 33 | 52 | 78 | 16.685 | 121/163 (74.2%) | 100.3 | 40.59 |

| Sample | MetaVerity | TOFU-MAaPO 1.6.0 | metaWRAP 1.3.2 | nf-core/mag 3.4.0 | ATLAS 2.18.2 |
| --- | ---: | ---: | ---: | ---: | ---: |
| ERR9295257 | 11 | 8 | 9 | 9 | 14 |
| ERR9295268 | 9 | 6 | 6 | 7 | 8 |
| ERR9295240 | 7 | 5 | 4 | 6 | 8 |
| ERR9295235 | 6 | 6 | 6 | 4 | 5 |
| ERR9190650 | 74 | 66 | 60 | 53 | 87 |
| ERR9190638 | 35 | 31 | 26 | 23 | 41 |
| Outside previous zoom | 7 | 4 | 2 | 6 | 77 |

The old zoom spanned 48–101.6% completeness and −0.3–10.6% contamination. Fig. 3e now displays the complete range. The vertical axis uses log(1 + contamination percentage). A dash in the resource table means no comparable six-sample measurement is available. Uniform scoring is timed separately from bin generation.

- MetaVerity bins come from the six corresponding samples of the 16-sample run. The CheckM2 task hashes identify the exact FASTAs. All original IDs, completeness, contamination and N50 values were checked before scoring. GUNC 1.0.6 with proGenomes 2.1 scored the sample bins in job 9321718 (17 min 57 s, 14.41 GiB peak). The 98 overlapping scores and pass flags all agreed. The older 86/98 is for representatives from the PDAC-16 catalog with IDs from these six samples. It is excluded from the sample-bin comparison.
- TOFU job 9296187 timed out at 6 h. Resumed mapping task e9/8f4023 staged ERR9295235 contigs with ERR9295240 reads, then failed to open the expected ERR9295235 read file. The assembly subworkflow uses unscoped Groovy variables. The staged mismatch is verified, but its exact cause was not independently isolated. The rescue used the compressed SemiBin2 output from output_bins instead of the empty output_recluster_bins export, retaining the five-binner comparison. A100 job 9306949 for ERR9190650 took 55 min 59 s and peaked at 13.09 GiB. This is one rescue job only.
- All TOFU and nf-core/mag PDAC-6 CheckM2 and GUNC rows matched the original scoring reports. Both pipelines have a higher median N50 than MetaVerity. The nf-core/mag workflow timer excludes the subsequent uniform scoring step.
- ATLAS job 9321710 stopped at MetaBAT2 after all six samples lost all reads at quality filtering. The separate retry 9321800 disabled end quality trimming for all samples and retained 96,949,368 of 110,309,140 reads entering BBDuk. Both configurations disabled pre-assembly correction and read merging. The [retention table](atlas_pdac6_retention.tsv) records both attempts. All 163 native sample-level MetaBAT2 bins were evaluated by CheckM2 and GUNC in job 9321814 (27 min 2 s). The timer covers only the successful retry to the binning endpoint. The 77 bins outside the previous zoom include 61 below 48% completeness and 16 above 10.6% contamination. ATLAS returned more bins than MetaVerity but fewer HQ bins. Its unrefined output differs from a quality-filtered endpoint.
- metaWRAP job array 9321705 used two parallel slots with 16 workflow threads and 128 GiB each. The largest sample (ERR9190650) reached the six-hour limit during refinement. Job 9334404 repeated only refinement on the three existing bin sets, leaving the incomplete attempt untouched. Job 9334405 scored the six completed outputs (21 min 9 s). The native 50/10 selection used CheckM before independent CheckM2 and GUNC scoring, so LQ bins are possible under the latter criteria. Its median N50 exceeds that of MetaVerity. The [sample timers](metawrap_pdac6_run_metrics.tsv) sum to 795.5 minutes across completed stages. This excludes input decompression and the interrupted refinement. Slurm times sum to 894.4 minutes including setup and the interrupted run. Both sums include concurrent tasks. Neither is a single elapsed wall time. MaxRSS is the largest individual batch step.
- No metaFun installation was found in the checked offline competitor and container directories. No metaFun software was downloaded.

## Representative-level correction and manuscript follow-up

The [member table](pdac16_nrmag_clusters.tsv) contains 231 members in 162 clusters. In 25 clusters the first member was different from the representative. Selecting the row where member_mag equals representative_mag gives 93/162 HQ (57.4%), including 81 that also passed GUNC. In total 128/162 passed GUNC. Median completeness is 94.49% and median contamination is 1.435%. The previous count of 81 HQ came from the first-member join. Its agreement with the corrected joint count is coincidental.

Only completeness, contamination and quality score changed in the [catalog](pdac16_nrmag_catalog.tsv) and [differential abundance annotations](pdac16_nrmag_diff_abundance.tsv). Abundance effects, p values, adjusted values, MICOM and sample summaries are unchanged. No adjusted p value was below 0.05.

The manuscript and supplementary tables were left untouched. Reconcile the abstract, catalog results and Fig. 5 legend with the corrected values, and update Supplementary Table S6C. Fig. 3 now has six panels and includes PDAC-6. Its legend and Table S6B describe an earlier comparison. Fig. 6 counts only routes with stage summaries. Marks are grouped by test and retain the order of individual input records. See [figure sources](../../manuscript/figures/FIGURE_SOURCES.md).
