# OSC verification, December 2026

The run records cover **25 non-stub cases** on OSC Ascend. The final traces contain **565 completed tasks** and **118 cached tasks**. These cases include missing-resource controls and repeated inputs. They do not establish that every optional tool or parameter combination works.

| Evidence | What to check |
| --- | --- |
| [Runs and exit codes](../benchmark/paper_evidence/osc_runs.tsv) | Final Slurm allocation, case, input count and full trace counts. Some cases share an allocation. |
| [Per-step outcomes](../benchmark/paper_evidence/osc_steps.tsv) | Counts for products, trace-only evidence, zeros, missing resources, skips and failures. |
| [Public benchmark controls](../benchmark/paper_evidence/osc_public_checks.tsv) | All 20 checks passed against expected values. The controls include five assembly checks, three binning checks, seven profiling checks and five dereplication checks. |
| [Resource fingerprints](../benchmark/paper_evidence/osc_database_checksums.tsv) | SHA-256 digests for five downloaded archives and the yeast-only reference. [Database sources and layouts](verification.md#read-profiler-databases) document compatibility. |
| [Separate tool checks](../benchmark/paper_evidence/osc_tool_checks.tsv) | Eleven Slurm jobs with the scope, observed behavior and SHA-256 of the job log. None add a registry step or a benchmark score. |
| [Comparative benchmarks](../benchmark/paper_evidence/FIGURE_AUDIT.md) | Separate Mori and PDAC-6 comparisons. Timers, thresholds and unavailable runs are documented there. |

## Coverage by denominator

[Software comparison coverage](comparison-coverage.md) separates workflow endpoints from tool comparisons and describes the QC recheck. [All registered steps](step-evidence.md) lists individual process names and cache status.

| Question | Evidence | Interpretation |
| --- | --- | --- |
| Which registered steps have evidence? | **33/39** (84.6%) | 32 distinct steps have Nextflow task evidence, including cached tasks. One additional step is the launcher-generated cohort index verified in every case. 25 of the steps have at least one fresh completion in the final traces. |
| How many pipeline and dataset combinations have usable per-bin data? | **10/10** (100%) | All five pipelines have scores on both Mori and PDAC-6. The [Mori retry](../benchmark/paper_evidence/FIGURE_AUDIT.md#mori-mock-communities) uses the same unrefined ATLAS endpoint as PDAC-6. The separate metaFun candidate is outside this denominator. |
| How many public control assertions passed? | **20/20** (100%) | Sixteen assertions cover scores or identifiers and four check for unwanted HTML files. |

Step coverage counts a step once even when several tools can perform it. It is not an all-tools pass rate. A cached task can reflect a successful execution before a retry. The benchmark counts scored outputs, including rescued runs. For example, the six-sample ATLAS endpoint used unrefined bins, and the TOFU comparison involved a recovery after a mapping error. The 10/10 figure does not measure relative accuracy or end-to-end reliability.

## How to read the records

The runs used Nextflow 26.10.2 and Apptainer inside Slurm allocations with a local executor. The source labels in the runs table identify successive working copies during debugging. The application code in `r15` corresponds to [acb36bc](https://github.com/ETao0202/MetaUQ/commit/acb36bc2c8f3c6fa775803aa387d04992f242055). Earlier cases were run on earlier working copies. Some retries reused completed tasks.

The [summary script](../scripts/osc/summarize_verification.py) checks input and plan consistency, rejects stub runs and checks final attempts. The audit rebuilt indexes in separate directories from the original plans, traces and published files. It preserved the original indexes. It omits the launcher-generated cohort index and wholly inapplicable steps with no tasks.

- `completed`, `cached` and `other_attempts` count process attempts for the listed step. A task can map to more than one step. Some auxiliary tasks have no corresponding registry step. Use the runs table for totals.
- `valid_product` counts indexed inputs with a file or directory. A supplied file may count without a new task. Several inputs can refer to the same cohort product.
- `trace_only` confirms execution of an intermediate step without a published product. `measured_zero` records an observed zero. Neither a successful exit alone nor an absent file is sufficient evidence of a measured zero.
- Unavailable inputs, missing databases, explicit skips and planned gaps remain visible. Earlier plans can show missing resources for excluded analyses. In the yeast controls the prokaryotic catalogue tasks finished with no applicable input.

## Controls and retries

| Case or job | Observation |
| --- | --- |
| `9340992`, `9341091` | The database-free smoke test completed nine tasks. The public benchmark passed all 20 checks. |
| `9341253`, `9341260` | The [standalone tests](../tests/run_optional_containers.sh) checked myloasm, metaMDBG, Flye, hifiasm-meta and QuickBin on generated fixtures. The [reference comparison](../benchmark/reference_comparison/README.md) completed seven tasks. In that fixture the total assigned read count stayed at 16,000 and assignment to the absent reference fell from 325 to zero. |
| `9341221`, `9344330`, `9344335` | CLI controls covered installation in a disposable profile, doctor, tuning, input sheets, manifest validation, import, receipts, assembly and recovery audits, reference review and export. The frozen core plan verified five tasks on its first run and reused all five on resume. |
| `t01` through `t03` | The first paired run completed 38 tasks. The next invocation reused 37 and completed one. ONT, hybrid and mixed-input cases initially stopped at a QuickClade service error. Both completed after QuickBin's automatic external lookup was disabled. |
| `t04` through `t12` | Alternative entry points, nf-core/mag import and supplied alignment checks are listed separately in the runs table. In `t11` GTDB-Tk and Bakta were deliberately absent. Independent processing continued. Job `9341135_13` separately verified the expected nonzero exit for ambiguous FASTA input. |
| `dbAbsent`, `dbPresent` | The missing CheckM2 database produced a missing-database state without assigning quality or a representative. With a database the same genome passed the quality threshold. |
| `host6` | The synthetic filtering control reduced each mate from 8,000 to 4,000 reads. The empty downstream catalogue was recorded separately. |
| `t15pe` | GPU COMEBin used an A100, logged CUDA and 200 epochs, exited zero and published a roughly 2 MiB bin. The image tag was 1.0.4. Its logger identified itself as 1.0.2, so the internal software version remains uncertain. |
| `meta10`, `alternate` | Default metaSPAdes error correction completed on a small control. On the larger uniform-quality mock it did not finish within the trial windows. The larger run completed with explicit assembly-only mode and DAS Tool. Default correction on that input remains unverified. |
| `t16`, `t19` | Kraken2 produced a report. After the sort compatibility fix, SingleM produced 117 paired and 30 single-end data rows and eight appraisal rows. |
| `t17guard`, `t17verified` | The guard rejected incompatible HUMAnN data. A separate vOct22 profile also failed compatibility checks. With the vJun23 index, HUMAnN finished in job `9341283` but a misnamed CheckM2 link broke a downstream join. After correcting the links, job `9344355` reused the profile and finished. The gene family and pathway tables had 27,229 and 462 lines including headers. |
| `t18`, `yeast15` | The EukCC image's MetaEuk 4 wrote a protein file and header map. The workflow had expected a GFF. After the fix, a fresh [baker’s yeast reference](https://www.uniprot.org/proteomes/UP000002311) control produced 6,183 proteins with 6,183 header-map rows and 5,562 non-comment eggNOG annotation rows. No GFF was produced. |

## Public accession and restart history

Job `9340993` fetched 134,364,182 reads for public accession `ERR2027889` and completed the initial QC and profiling checks. The 12-hour allocation ended during assembly. After checking the paired input paths, timestamps, container and CPU settings, a site-specific restart in job `9356619` resumed from checkpoint 23. The assembly finished with 2,106,865 contigs. The restart used a temporary job-specific workflow and does not demonstrate automatic recovery inside an interrupted assembler.

The CPU allocation was stopped during COMEBin training when projected runtime exceeded the remaining wall time. Job `9364864` resumed on an A100, reused cached upstream tasks, completed 200 training epochs and exited successfully after 8 h 48 min. The final trace for this case contains 82 newly completed and 12 cached tasks. Fetch is recorded as a cached task with trace evidence only. The separate audit job `9364867` verified the final traces for all 25 cases.

## Separate tool checks

A successful Slurm exit here means the stated assertion passed. A negative test can succeed because a capability is unavailable. The checks do not establish a full sample-level run.

| Tool | What ran on OSC | What remains unverified |
| --- | --- | --- |
| CoPTR 1.1.4 | Job `9369296` passed two upstream file-handling tests under NumPy 1.x. NumPy warned that conversion of negative integers to unsigned values will fail in future versions. Job `9369327` ran the upstream numerical test on 20 simulations with a generated uniform distribution in place of the absent fixture. The two Pearson correlations with simulated values were 0.9979 and 0.9948, above the test threshold of 0.90. | These are synthetic numbers. There is no validated end-to-end growth table. |
| CoPTR 1.1.4 CLI and reporting | Jobs `9389307` and `9389326` ran the installed estimator on 20 synthetic numerical inputs, then [imported the CSV](verification.md#optional-tools-and-external-coptr-estimates). All 20 values and input IDs matched in the exported tables. Each run produced the same matrix and a Pearson correlation of 0.9978 with the known simulated values. The second run also passed 17 software checks on OSC. | This verifies the numeric test and the reporting interface. Both runs used the same simulated inputs. They do not verify automatic estimation on biological samples. |
| CoPTR integration | Job `9344427` confirmed `missing_tool` in the pinned inStrain image. Job `9369365` ran the updated Nextflow process on empty input with the separately installed [CoPTR 1.1.4](https://pypi.org/project/coptr/1.1.4/). Its [CLI](https://coptr.readthedocs.io/en/latest/quick-start.html) lacks the legacy options. The process reported `unsupported_cli` and published no placeholder table. | Installed software alone does not make the current interface usable. A failed help command still fails the task. |
| LorBin 0.1.0 | Jobs `9369295` and `9369313` checked argument parsing, normalization of a random 61 × 8 matrix, constant inputs, writes and rollback. The second job used Python 3.10.9 and seven pinned dependencies. | No container or end-to-end binning validation. |
| Hostile 2.0.2 | Job `9369328` used a writable private home. Of 16 random records, the expected eight remained and no original labels survived. Job `9389528` retained the expected 16 of 32 synthetic pairs with correct pairing, no original labels and matching audit counts. | Standalone privacy checks on synthetic records only. |
| Racon 1.5.0 | Job `9369329` checked the container version, help, rejection of an invalid option and an unsupported file extension. | CLI checks only. No consensus output was validated. |

## Reporting QA on 29 December

Three scheduler jobs exercised reporting code without running any analysis tools. They are separate from the 25 workflow cases and the [four proposed comparisons](../benchmark/paper_evidence/module_comparison_audit.tsv). No additional matched scores were produced.

### Numeric import and accounting regressions

Job `9395850` used the same new test files against [the baseline](https://github.com/ETao0202/MetaUQ/tree/0f58f6045e6dc7c35ec5e455096347a160f40e06) and [the first patch](https://github.com/ETao0202/MetaUQ/tree/ec841d5050e08f8585045c5f89575a16195d0a92). All three suites tested against both versions had failures on the baseline and passed after the changes. These suites cover 23 methods. Failure events can include multiple assertions per method. Four more suites ran only on the patch, bringing the total to 56 passing methods. See [the individual suite records](../benchmark/paper_evidence/osc_reporting_checks.tsv).

The previous importer could preserve nonportable numbers such as `1_024` as TSV text. Import and readback now require finite decimal or scientific notation with ASCII digits. Scheduler receipts now preserve allocation states and reject a reported success when the allocation timed out, failed, was cancelled or returned a nonzero exit or signal.

### Two report interfaces and a real scheduler record

Job `9395855` independently invoked the repository wrapper and Python CLI in separate temporary directories. Both entrypoints preserved all 20 values and identifiers from the same simulated CSV originally produced in job `9389326`. They also reproduced a 64 × 64 artificial matrix with 2,520 numeric entries and 1,576 missing cells, including a completely empty column. Both tests reversed the plan order to expose positional joins. The status output distinguished external imports from native processing. Reusing the same inputs across interfaces does not create independent samples.

A scheduler export for job `9395850` gave 6 seconds of wall time, 3.527 CPU seconds and 37,638,144 bytes of peak task RSS. The first patch read the completed allocation and its zero exit status correctly. The [job metadata and input hashes](../benchmark/paper_evidence/osc_reporting_run.json) describe these first two jobs and the files at commit `ec841d5`. Synthetic round-trip coverage can be checked with `python -m unittest discover -s tests -p test_numeric_reports.py`. The original OSC logs and earlier CSV remain private.

### ARIS review and scheduler recheck

A [separate ARIS review](../EXPERIMENT_AUDIT.md#reporting-software-review) found that a repeated `State` column could hide a failed allocation. Job [9395869](../benchmark/paper_evidence/osc_reporting_recheck.json) ran the same eight scheduler tests against both parser versions. The parser at `ec841d5` failed four subtests covering repeated `State` and `ExitCode` columns and rows with too few or too many fields. The revised parser rejected all four malformed inputs and reproduced the original receipt for job `9395850` byte for byte.

All eight suites passed on the revised version, covering 59 test methods. This count includes the expanded scheduler tests and one synthetic replay. It overlaps the earlier 56 methods and adds no scientific endpoint.

## Coverage limits

- The virome group was excluded from these real executions. Its six registry entries have no current process evidence. Stub checks and historical results cannot establish a current execution.
- Optional bin reassembly and some extended modules remain unverified. The yeast reference is specific to that control.
- The tables omit sample paths, underlying reads, database archives and raw logs. They record final traces. The retry history above explains selected earlier failures and cancellations.
