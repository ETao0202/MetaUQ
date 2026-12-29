# MetaVerity figure references and legends

The [CNS Paper Figure Gallery](https://daydayup-xq.github.io/cns-paper-figure-gallery/) supplied visual references. Each row links to the exact gallery entry and published paper. All plotted observations come from [MetaVerity evidence](../../benchmark/paper_evidence). No data, image files or legends from those articles are embedded in the plots.

| Figure | Search terms | Gallery and paper | Layout used |
| --- | --- | --- | --- |
| 1 | metagenome, MOSHPIT | [Cell Genom Fig. 1](https://daydayup-xq.github.io/cns-paper-figure-gallery/#fig=cell-genomics-2026-pmc13689502) · [MOSHPIT: Accessible, reproducible metagenome data science on the QIIME 2 framework](https://doi.org/10.1016/j.xgen.2026.101366) | Original two-part design. The read-to-bin diagram uses blue and amber paths above and below the main sequence. Panel B groups modules by function. |
| 2 | calibration, precision, recovery | [Nature Fig. 2](https://daydayup-xq.github.io/cns-paper-figure-gallery/#fig=nature-2026-pmc13471189-fig2) · [An encyclopedia of human enhancer–gene regulatory interactions](https://doi.org/10.1038/s41586-026-10781-4) | Direct labels at curve endpoints, two muted colors, paired precision and recall symbols. |
| 3 | benchmark, performance, radar | [Nature Fig. 2](https://daydayup-xq.github.io/cns-paper-figure-gallery/#fig=nature-2026-pmc13736532-fig2) · [Predicting genome-wide functional constraints with GPN-Star](https://doi.org/10.1038/s41586-026-11005-5) | Aligned horizontal bars and box plots, mean diamonds, unfilled radial profiles on a shared scale. |
| 4 | ablation, performance | [Nature Fig. 4](https://daydayup-xq.github.io/cns-paper-figure-gallery/#fig=nature-2026-pmc13736532-fig4) · [Predicting genome-wide functional constraints with GPN-Star](https://doi.org/10.1038/s41586-026-11005-5) | Horizontal bars with end labels and the same colors for each configuration across conditions. |
| 4 | gut microbiome, cohort | [Nature Fig. 2](https://daydayup-xq.github.io/cns-paper-figure-gallery/#fig=nature-2026-pmc13626959-fig2) · [Maternal influences on infant gut microbiome and health](https://doi.org/10.1038/s41586-026-10922-9) | Taxon names on the left, cohort estimates around a zero reference line. |
| 5 | gut microbiome, cohort, abundance | [Nat Med Fig. 4](https://daydayup-xq.github.io/cns-paper-figure-gallery/#fig=nature-medicine-2026-pmc13768176-fig4) · [Effect of two common GVHD prophylaxis regimens on the gut microbiome in a randomized phase 3 trial](https://doi.org/10.1038/s41591-026-04712-z) | Teal and ochre group marks, paired taxon comparisons and one point per sample for model coverage. |
| 6 | benchmark, methods, heat map | [Nat Methods Fig. 2](https://daydayup-xq.github.io/cns-paper-figure-gallery/#fig=nature-methods-2026-pmc13736688-fig2) · [Benchmarking segmentation methods for spatial transcriptomics](https://doi.org/10.1038/s41592-026-03272-x) | Rows grouped by test, with a compact matrix of individual observations. Shape and color distinguish statuses. |

## Fig. 1. Input routes and modules

**A**, Read processing through assembly, binning, dereplication and abundance estimation. Blue branches indicate taxonomic and read profiling. Orange branches indicate functional, viral and metabolic analysis. An asterisk marks an optional dependency or external database. **B**, Software modules grouped by function. The planned capabilities are listed separately from implemented modules. See the [module catalogue](../../docs/modules.md).

## Fig. 2. Recovery, depth and calibration

**a**, Gene recovery at assembly, binning and assignment to the correct host, using 1,170,566 chromosomal and 19,604 plasmid genes. The fraction of plasmid genes recovered falls from 48.5% to 10.8% across these steps. **b**, Expected depth for 181 missed and 149 recovered genomes. Each point represents one genome–community observation across 46 distinct accessions. Violins are estimated on log₁₀ depth. White diamonds and black bars show medians and interquartile ranges.

**c**, Zymo module fullness error against false positives for absent modules. The horizontal coordinate uses log(1 + percentage). Shading marks rates up to 5%. The red curve varies the MetaVerity threshold. At τ = 0.30, RMSE is 0.1555 with a 1.10% false positive rate. The point at τ = 0.10 coincides with Eisenhofer. MetaPOAP uses k = 3. **d**, CAMI II pruning alerts by sample ID. All eight samples reach full recall. Mean precision is 88.1% in mouse and 97.1% in marine samples.

Separate leave-one-community-out estimates from ten simulated communities give AUROC and Brier score of 0.899 and 0.133 for truth-matched CheckM2, and 0.919 and 0.096 for LightGBM with oracle features. These estimates do not evaluate the clinical cohort.

Sources include the three `phase0_*.tsv` tables, `zymo_pareto_frontier.tsv` and `cami_pruning_alert_samples.tsv`.

## Fig. 3. Head-to-head benchmarks

The [generated legend](Fig3_legend.md) specifies denominators, scaling and the counts outside the former zoom window. The [audit](../../benchmark/paper_evidence/FIGURE_AUDIT.md) reports recovery, quality, resources and exceptions by pipeline. The Mori panels combine the original `mori_4way_*.tsv` tables with `atlas_mori_per_bin.tsv` and `atlas_mori_combined_metrics.tsv`. See `atlas_mori_attempts.tsv` and `atlas_mori_retention.tsv` for the retry history and sample counts. The clinical panels use `*_pdac6_per_bin.tsv`. Timers are in `benchmark_run_metrics.tsv`.

## Fig. 4. Resilience and decoy pruning

**a**, Mori elapsed time in seconds on a log scale. Arm A omits validation, B validates and stops on failure, and C adds recovery and cache reuse. Baseline times for A and B are cold runs. C reused 24 of 24 tasks on the baseline rerun and 13 of 24 after a database change. The 9 s rerun and 40 s database change are 209.4 and 47.1 times faster than the 1,885 s cold Arm B run. Times for the injected out-of-memory error include failed runs. **b**, Guard passes if inconsistent grouping stops execution before downstream work. Recovery passes if the workflow completes after a binning failure with exit code 137. Fractions report cached tasks over cached plus completed tasks. Dashes indicate unmeasured configurations.

**c**, Species detected by Sylph before and after pruning. Dark blue shows the subset present in at least 15% of the Spanish cohort. German validation AUROC was 0.7667 for both models. **d**, The 12 highest-ranked Parslet features. Each segment connects Spanish (38 participants) and German (11 participants) estimates of AUROC minus 0.5, with pancreatic cancer as the positive class. Eight features agree in direction. The two higher-rank labels refer to CP107211.1 and HF990512.1. The full top 20 contain 15 concordant features.

Sources are `resilience_3arm_runs.tsv`, `pdac49_parslet_summary.tsv` and `pdac49_parslet_top20.tsv`.

## Fig. 5. Exploratory PDAC-16 analysis

**a**, Quality of 162 nonredundant representative genomes from 231 bins. The shaded region contains the 93 with ≥90% completeness and ≤5% contamination. Of these, 81 also passed GUNC. Overall, 128 representatives passed. **b**, Fraction of abundance represented by active MICOM models. The 16 individual points include six cases and six controls from Spain and two of each from Germany. Horizontal lines mark group medians.

**c**, Differences in mean abundance in percentage points, cases minus controls, for the seven representatives with the smallest pooled two-sided Mann–Whitney p values. Of 162 tested representatives, 21 had nominal p < 0.05 and all 21 agreed in direction. **d**, Differences in mean modeled reaction flux for the 425 of 3,775 reactions with nominal p < 0.05. Directions agreed for 405 and differed for 20. Both axes use the inverse hyperbolic sine transform, with ticks in original units and k denoting thousands. The plotted fluxes are model predictions.

**Neither family produced a discovery at 5% FDR.** The minimum Benjamini–Hochberg adjusted p values were 0.328 for abundance and 0.404 for flux. The cohorts shown separately contributed to pooled feature selection.

Sources are `pdac16_nrmag_catalog.tsv`, `pdac16_nrmag_clusters.tsv`, `pdac16_sample_summary.tsv`, `pdac16_nrmag_diff_abundance.tsv` and `pdac16_micom_flux_diff.tsv`.

## Fig. 6. Fresh execution checks

Seventeen tests with cohort summaries supply 30 input records across nine stages. Each mark represents one recorded outcome. Within T02 read left to right as ONT, hybrid and paired reads. T03 shows single-end, HiFi and short reads in its first row, then contigs with BAM, bins and contigs alone. T04–T09 show CellMock then DnaMock. Other rows each have one input. Input order follows the [fresh summary files](../../benchmark/paper_evidence/routes_fresh).

Product indicates a valid output. Measured zero denotes a completed measurement of zero. No hit includes inapplicable stages. Missing inputs and missing databases have their own symbols. The denominator excludes tests without a cohort summary. A zero in the failed category applies only to these recorded stages.

## Regeneration

Run `python3 -W error scripts/make_paper_figures.py` from the project root with Matplotlib 3.10, NumPy and pandas. Use `--figures 1 3` to select figures. The script exports PNG, PDF and SVG and refreshes the Fig. 3 legend when rendering that figure. Clinical reanalysis uses SciPy. The repository test workflow specifies pandas below version 3.
