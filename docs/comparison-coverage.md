# Which software comparisons have been completed?

**29 December 2026** · [All 39 registered steps](step-evidence.md) · [OSC jobs and limitations](osc-verification.md) · [Figure 3](../manuscript/figures/Fig3_competitor_benchmark.png)

## Results by question

| Question | Evidence available | What this measures |
| --- | --- | --- |
| How do five pipelines compare at their recorded binning endpoints? | **10/10** pipeline and dataset combinations. [Mori and PDAC-6](../benchmark/paper_evidence/FIGURE_AUDIT.md) | Five pipelines per dataset, with 222 and 640 sample-level bins respectively. ATLAS used unrefined output. TOFU included a recovery run. |
| Do the individual tools give comparable results on matched data? | **0/4** of the [four proposed comparisons](../benchmark/public_controls/README.md#compare-workflows-on-labeled-data) have both arms scored in this evidence set. | The four rows below describe distinct scientific questions. QC is evaluated separately. An absent comparison has no numerical score. |
| Do the four public controls produce their expected outputs? | [20/20 checks](../benchmark/paper_evidence/osc_public_checks.tsv), including 16 assertions about values or identifiers and four checks for unwanted HTML. | MetaQUAST, AMBER, OPAL and Galah each run a small control. This tests the controls and their scoring code. |
| Can the QC reports be reconciled? | [12/12 rechecked cases](../benchmark/paper_evidence/osc_qc_recheck.tsv). All 15 fastp and 26 FastQC reports are now accounted for. | Staged filenames and counts. Trimming accuracy was not evaluated. |
| Which automatic workflow steps have execution evidence? | [33/39 steps](step-evidence.md), including 25 with fresh tasks, seven with cached tasks only and the launcher index. | A step can group several tools. The count does not certify each tool, version, database or input mode. |

### Proposed head-to-head module comparisons

The [four-row evidence audit](../benchmark/paper_evidence/module_comparison_audit.tsv) distinguishes a control fixture from a result for the proposed pair. The public OSC control file matched the repository copy byte for byte. We found no score table with both named alternatives evaluated on the same data in the archived public reports reviewed. The count 0/4 describes available evidence. It conveys no ranking or failure rate.

| Stage | Alternatives | Available evidence | Missing comparison |
| --- | --- | --- | --- |
| Assembly | MEGAHIT and metaSPAdes | Both have process records. MetaQUAST checked a known omission. | No paired accuracy table. Default error correction on the larger uniform-quality mock did not finish. |
| Binning | MetaUQ/SemiBin2 and MetaBAT2 | Both processes ran. AMBER scored its supplied gold and MetaBAT examples. | No paired assignment scores using the same evaluation set. The five-pipeline output cannot isolate either algorithm. |
| Species profiling | Sylph and MetaPhlAn 4 | A cached Sylph profile and MetaPhlAn work associated with HUMAnN. OPAL checked identity and abundance controls. Its supplied MetaPhlAn example used version 2. | No harmonized pair of species-level scores. |
| Dereplication | MetaUQ/skani and Galah | The skani processes ran. Galah handled a duplicate control. | No matched comparison of cluster assignments and representative choices. |

A separate [mixed-community pilot](../benchmark/competitor_comparison/osc_mixed_pilot.tsv) compared three pipelines using a common native MetaBAT2 endpoint. MetaUQ, TOFU and metaWRAP produced two, two and one bins respectively. This is a workflow comparison. The [refinement attempts](../benchmark/competitor_comparison/recommended/attempts.json) also distinguish a failed default TOFU run from the completed five-binner alternative.

## QC reporting

[Source audit](../benchmark/paper_evidence/osc_qc_counts.tsv) · [Recheck](../benchmark/paper_evidence/osc_qc_recheck.tsv) · [Synthetic comparison](../benchmark/paper_evidence/osc_qc_synthetic.tsv)

- OSC job `9395294` checked the original final reports. For all 13 paired inputs the sum of the two FastQC record counts equaled the corresponding fastp total before filtering. Two single-end inputs had fastp results only. Several cases reuse inputs.
- MultiQC retained all FastQC rows but only 14 of 15 fastp rows. In `t03` the original table contained only the 30,000 single-end records. The missing paired report recorded 60,000 before and 59,996 after filtering. This was a reporting omission. There is no evidence here that the underlying 60,000 records were lost.
- The aggregation now uses full staged report filenames as unique identifiers and checks names, cardinality and per-file fastp counts. This changes the MultiQC `Sample` column. OSC job `9395345` ran the revised Nextflow report process once for each of 12 cases on the original reports. It did not repeat the upstream processing. The `t03` report contains both rows and totals 90,000 before and 89,996 after. The original snapshot stays unchanged.
- A report-only trial found both inputs but wrote to an unexpected output directory. The final version uses the default data directory. An early synthetic check omitted one input from its test loop. The final job covered all four.

### Checks added after the first audit

The [41 per-file receipts](../benchmark/paper_evidence/osc_qc_identity.tsv) come from OSC job 9395455. This metadata-only check matched the MultiQC sample names to the complete set of staged report filenames. For each matched name it compared the counts from the archived, staged and aggregated reports, including fastp layout and before/after counts. Each of the 12 report tasks had a completed trace and exit code zero. Ordinals replace filenames in the public table. These checks establish consistency of reports within each case, without inferring participant identity or independent replication. The [scheduler receipts](../benchmark/paper_evidence/osc_audit_jobs.tsv) cover five audit and reporting jobs.

[Launcher checks](../benchmark/paper_evidence/osc_index_receipts.tsv) matched the plan and index identifiers, compared the input sets across the plan, index and summary, rejected stubs and plan previews, and checked that the Markdown index existed and was nonempty. The 25 cases contain 39 input records and share 24 distinct scheduler job IDs. Inputs can recur. The renderer now requires a unique valid receipt for every case before it counts any index products.

### FastQC and fastp on the same synthetic records

Job `9395346` used four sets of 800 artificial records, each 60 characters long. Each record had a constant assigned quality. The designed encoding used an offset of 33. FastQC 0.12.1 and fastp 0.23.4 agreed on all four record counts. MultiQC 1.25.1 preserved those FastQC totals. The means below are comparable because records have the same length and constant within-record quality.

| Input | Designed mean | FastQC | fastp before filtering | FastQC reported encoding |
| --- | ---: | ---: | ---: | --- |
| Uniform | 35 | 4 | 35 | Illumina 1.5 |
| One lower score | 34.975 | 34.975 | 34.975 | Sanger / Illumina 1.9 |
| Two equal groups | 25 | 25 | 25 | Sanger / Illumina 1.9 |
| Eight score levels | 23.375 | 23.375 | 23.375 | Sanger / Illumina 1.9 |

The uniform input alone had a 31-point difference, consistent with the different character offsets. This is a deliberately ambiguous synthetic case. Its discrepancy remains visible. The recheck does not reinterpret or recode any real input.

[Additional OSC reporting tests](osc-verification.md#reporting-qa-on-29-december) confirmed external CSV import and reporting under both entrypoints. They supply no new paired tool scores or automatic CoPTR estimates.

## Software-by-software inventory

The [72-row ledger](../benchmark/paper_evidence/software_evidence.tsv) covers all 60 entries in the nine software tables in [the catalogue](modules.md) and 12 additional named tools or candidates. Each row describes the evidence for the named software. This inventory includes scoring utilities and alternative tools, so it has a different denominator from registered steps. No software pass percentage is inferred.

| Evidence label | Entries | Interpretation |
| --- | ---: | --- |
| fresh | 33 | A corresponding process has at least one new task. The source column gives one example. |
| cache | 7 | Only cached records for the named process in the final traces. |
| isolated | 6 | Separate software checks with limits stated in the row. |
| indirect | 2 | Only a related or shared process was identified. |
| ci | 2 | [CLI or plugin checks](https://github.com/ETao0202/MetaUQ/actions/runs/52571206512) on the preceding snapshot. |
| control | 4 | Separate scoring or fixture checks. |
| unverified | 18 | The records reviewed do not establish a current automatic result, or the candidate is outside the comparison. |

## Scope of the remaining tools

| Area | Current evidence | Limit |
| --- | --- | --- |
| Read processing | FastQC, fastp, MultiQC and minimap2 have fresh tasks. Chopper and single-end fastp appear only in cached tasks in the 25 cases. | Separate Hostile privacy checks used synthetic records. There is no corresponding automatic Hostile run. |
| Assembly and mapping | The long-read auto traces show cached metaMDBG, Flye and PyPOLCA tasks. Independent tests covered myloasm and hifiasm-meta. Mapping records include strobealign, minimap2 and SAMtools. | Racon has command-line checks only. No complete evidence for the alternative coassembly route, optional bin reassembly or every long-read combination. |
| Binning and refinement | Fresh tasks include SemiBin2, MetaBAT2, VAMB, COMEBin and QuickBin. Binette ensemble and DAS Tool have task records. REMAG has separate eukaryotic records. | LorBin has isolated CLI, numeric and file tests. The separate long-read SemiBin and LorBin routes have no trace in the audited runs. The COMEBin image tag and internal logger version disagree. |
| Genome QC | CheckM2 and GUNC scores appear on all 862 sample-level bin rows. Tiara and EukCC have separate process records. | Quality assessors measure the output of the compared pipelines. These records do not rank the assessors. |
| Profiles, taxonomy and abundance | Kraken2, SingleM appraisal, GTDB-Tk and CoverM have fresh process records. SingleM profiling and HUMAnN have cache and retry evidence. | The optional inStrain/CoPTR process ran, but this alone cannot establish results for either executable. CoPTR numeric simulations and CSV import are verified separately. Native automatic estimates remain unverified. |
| Annotation and models | Bakta, KofamScan, eggNOG-mapper, dbCAN, MetaEuk, Panaroo, CarveMe and MICOM have process records. The [Zymo comparison](../benchmark/paper_evidence/zymo_metrics.tsv) separately evaluates four completeness estimators. | No independent accuracy comparison for each package. The yeast control covers a single reference. No verified gapseq comparison. |
| Extensions and virome | The six virome registry entries have no current process evidence. One is a planned gap. | Other [listed extensions](modules.md), including DRAM, MetaCHIP, MinCED, MOB-suite, AMRFinderPlus, Macrel, gutSMASH, PhaseFinder, EukDetect and antiSMASH, are not certified by this audit. No full metaFun comparison is included. |
| Reporting | Export and cohort index checks exist. The CLI separates missing software, missing input, incompatible CLI and external results. | A plan preview and a stub never count as executions. |

The [process ledger](../benchmark/paper_evidence/osc_processes.tsv) comes from OSC job `9395334`. It reconciles 565 completed and 118 cached task records against the 25 [case totals](../benchmark/paper_evidence/osc_runs.tsv). The [coverage table](../benchmark/paper_evidence/osc_coverage.tsv) lists every registered step with fresh, cache-only and unobserved process names. It excludes separate tool checks from this denominator.

To refresh the step report from the checked-in numeric evidence, run `python3 scripts/osc/render_coverage.py`. Tests cross-check every process against the step and allocation counts, preserve the original QC discrepancy and verify the corrected report counts.
