# Claims supported by the evidence

**ARIS result-to-claim review · 29 December 2026**

**Decision for the full claim — no.** The evidence does not show that every automatic feature passed or that all four proposed pairs have comparable scores. The fresh reviewer reported high confidence in that limit. This same-family Codex judgment remains provisional. The [integrity audit](EXPERIMENT_AUDIT.md) returned **WARN**. All 13 evidence prechecks located their cited values. Existence alone cannot establish support.

## What can be reported

| Figure | Supported interpretation | Boundary |
| --- | --- | --- |
| [1](manuscript/figures/Fig1_architecture_and_routes.pdf) | Workflow design, grouping of modules and outcome states. | The [72 software entries](benchmark/paper_evidence/software_evidence.tsv) have different kinds of evidence. Some lack current automatic results. |
| [2](manuscript/figures/Fig2_stage_collapse_and_uncertainty.pdf) | The simulations contain 330 observations from 46 accessions. Calibration reduced Zymo RMSE from 0.1921 to 0.1555. | The 0.9185 AUROC belongs to an oracle simulation. The observed 1.10% false-positive rate exceeded the nominal 1% target. |
| [3](manuscript/figures/Fig3_competitor_benchmark.pdf) | Five workflows have outputs on both datasets. MetaUQ recovered 33/36 Mori sample–reference pairs versus 30/36 for TOFU. On PDAC-6 the two had 80 and 74 HQ bins, respectively. | MetaUQ had a lower PDAC-6 GUNC pass fraction and median N50 than TOFU. Different endpoints and retries prevent a uniform speed ranking or attribution to one tool. |
| [4](manuscript/figures/Fig4_engineering_resilience_ablation.pdf) | The recorded comparison documents cache reuse and recovery. German AUROC remained 0.7667 in 11 participants. | Cold-run timings and reruns differ in cache state. An unchanged AUROC does not establish equivalence. |
| [5](manuscript/figures/Fig5_pdac16_multiomic_clinical.pdf) | Of 162 representatives, 93 met HQ criteria, 128 passed GUNC and 81 met both criteria. | No abundance or predicted flux comparison met the 5% false discovery rate threshold. The same two cohorts contributed to feature selection. |
| [6](manuscript/figures/Fig6_fresh_feature_verification.pdf) | The 17 tests with summaries yielded 157 product records among 270 outcomes. | Zero recorded failures applies to those summaries. [The separate 25-case audit](docs/step-evidence.md) is the source for registry coverage. |

## Comparison limits

The [four-pair ledger](benchmark/paper_evidence/module_comparison_audit.tsv) records 0/4 paired score tables. Assembly, binning, species profiling and dereplication each have a separate public control. The 20 control assertions include four checks for unexpected HTML. The OPAL example used MetaPhlAn 2. The proposed comparison specifies version 4.

The [reporting audit](docs/comparison-coverage.md#checks-added-after-the-first-audit) reconciled 41 corrected QC reports across 12 cases. One of four synthetic inputs still has a quality-encoding discrepancy. CoPTR has simulated numeric and CSV results only for the estimation claim. ATLAS scores describe unrefined outputs. No general statement of complete tool validation or biological accuracy follows.

The [ARIS procedure](https://github.com/wanshuiyin/Auto-claude-code-research-in-sleep/blob/8233d9718d90f6a6a72c8e73a8776973c4fed56a/skills/skills-codex/result-to-claim/SKILL.md) was applied to the archived results. [Reporting changes and remaining limitations](findings.md) are tracked separately.
