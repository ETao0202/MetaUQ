# MetaUQ experiment audit

**29 December 2026 · WARN · Provisional assessment**

Three fresh Codex sessions reviewed [the original snapshot](https://github.com/ETao0202/MetaUQ/tree/83a16585ea894a033a6a1332bfc822052ea4f75d) using the [ARIS experiment audit](https://github.com/wanshuiyin/Auto-claude-code-research-in-sleep/blob/8233d9718d90f6a6a72c8e73a8776973c4fed56a/skills/skills-codex/experiment-audit/SKILL.md). The reviewers inherited the same model family as the authoring session. Their exact model variants and effort settings were unavailable. All three completed their assigned reviews and returned WARN. The [machine-readable report](EXPERIMENT_AUDIT.json) records the input hashes at that commit. Later evidence is identified below. Private review logs and original report filenames stay local.

## What the figures establish

[The six illustrated legends](manuscript/MetaUQ_manuscript.md#figure-legends) and [supplementary tables](manuscript/Supplementary_Tables.md) distinguish the scope of each dataset. The execution audit and the scientific benchmarks answer separate questions.

| Check | QC | Execution coverage | Workflow comparison | Finding in the reviewed snapshot |
| --- | --- | --- | --- | --- |
| A. Reference provenance | Pass | Pass | Warn | The initial comparison package omitted the reference list. Expected QC counts for four simulations were declared, without an independently reproduced fixture generator. |
| B. Denominators and scaling | Pass | Pass | Pass | Unscaled counts reconcile. The relative N50 axis in Fig. 3c uses the largest workflow median for display. Recovery uses 36 sample–reference pairs. |
| C. Result records | Warn | Warn | Pass | The counts agree. Original summaries could not distinguish equal per-file totals or independently verify one index per case. |
| D. Metric use | Pass | Pass | Pass | Reviewed QC, coverage and score accounting functions have callers and recorded output. |
| E. Scope | Pass | Warn | Warn | Case counts include cache reuse and shared job identifiers. Workflows used different endpoints. No evidence of independent seed replication was supplied. |
| F. Evaluation type | Pass | Pass | Pass | Report consistency, instrumented checks and simulations are distinct from recovery against a reference list. Quality estimates alone are proxies for accuracy. |

The [QC tables](benchmark/paper_evidence/osc_qc_counts.tsv#L2-L13) and [corrected counts](benchmark/paper_evidence/osc_qc_recheck.tsv#L2-L13) identify a missing report in t03. The [four synthetic checks](benchmark/paper_evidence/osc_qc_synthetic.tsv#L2-L5) retain a 31-point disagreement in one quality mean. No trimming performance claim follows.

The [427 process rows](benchmark/paper_evidence/osc_processes.tsv) reconcile with [25 cases](benchmark/paper_evidence/osc_runs.tsv). Of 565 completed and 118 cached tasks, 391 completed and 114 cached tasks map to the registered steps. Six supporting process names account for the other 174 and four. [The process list](docs/step-evidence.md#individual-process-names) distinguishes 56 observed names from the 75 registered names. A missing process name does not identify a software defect.

## Follow-up checks and corrections

- **Report identity.** [OSC job 9395455](benchmark/paper_evidence/osc_audit_jobs.tsv) matched all 41 staged report names and counts, including the previously omitted fastp row. The [public receipts](benchmark/paper_evidence/osc_qc_identity.tsv) replace filenames with case-local ordinals. The check establishes consistency within the archive. A public reader cannot reconstruct the private filenames from these receipts.
- **Index products.** [25 per-case checks](benchmark/paper_evidence/osc_index_receipts.tsv) cover 39 input records. The renderer rejects absent or inconsistent evidence. The Markdown file check tests presence and nonzero length only.
- **Reference membership.** [Regression checks](tests/test_manuscript_totals.py) compare the IDs in all five Mori arms with [the 18-entry manifest](benchmark/external_mori_references.tsv) and separate the pooled catalog from sample bins. They also reconcile the [PDAC-16 catalog](benchmark/paper_evidence/pdac16_nrmag_catalog.tsv) with the paper. These are checks of archived values.
- **Publication text.** Figure 2 separates observations from oracle estimates. Figure 3 covers 222 Mori and 640 PDAC-6 bins. Figure 4 distinguishes cold runs and cache reuse. Figure 5 separates the 93 high-quality representatives from the 81 that also passed GUNC. Figure 6 describes 270 outcomes from 17 tests with summaries. Its zero failed marks do not give a suite-wide success rate.

## Reporting software review

**29 December 2026 · WARN · Provisional assessment**

One additional same-family reviewer examined [the reporting patch](https://github.com/ETao0202/MetaUQ/tree/ec841d5050e08f8585045c5f89575a16195d0a92). The reviewer verified all 13 input hashes, all 11 embedded code and test hashes, and the artificial numeric fixture. The review package lacked the original CSV, raw logs, baseline source and scheduler export, limiting independent verification. Only 23 of the initial 56 passing test methods had matching baseline suites. Running the same input through two interfaces measures consistency.

The review identified a way that duplicate column names could mask a failed scheduler job. We found no indication that this affected the reported allocation. The [OSC recheck](docs/osc-verification.md#aris-review-and-scheduler-recheck) reproduced the defect and verified the correction. The [machine-readable audit](EXPERIMENT_AUDIT.json) keeps this review and its follow-up separate from the original workflow findings.

## Remaining limits

The [four proposed pairs](benchmark/paper_evidence/module_comparison_audit.tsv) lack matched score tables in the reviewed evidence. The [20 public assertions](benchmark/paper_evidence/osc_public_checks.tsv) include four checks for unwanted HTML. Neither those assertions nor the ten workflow endpoints support a ranking of individual tools. The [step ledger](docs/step-evidence.md) records 25 steps with a new task, seven with only cache, one launcher product and six unverified steps. Separate [optional tool checks](docs/comparison-coverage.md#scope-of-the-remaining-tools) do not establish full integration.

The warnings remain visible after the corrections. No cross-family review, complete automatic validation of every optional route, or independent clinical replication is claimed.
