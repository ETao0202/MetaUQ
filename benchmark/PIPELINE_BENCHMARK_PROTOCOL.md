# MetaUQ Core Pipeline 3-Arm Benchmark Protocol (Locked Pre-Execution)

**Protocol Lock Date**: 2026-12-03 (locked *prior* to executing any 3-arm benchmark runs)  
**Target Standard**: *Nature Communications* Methods — Reproducible Pipeline Engineering Evaluation  
**Core Hypothesis**: Under identical inputs, tools, databases, concurrency, and resource budgets, MetaUQ detects scientific-validity errors earlier than a well-configured native Nextflow pipeline, reduces wasted recomputation after transient faults, and preserves complete per-sample provenance and 5-state terminal status records.

---

## 1. Experimental Arms (Controlled Variables)

All three arms run the exact same Nextflow DSL2 Core V1 stack (`Sylph` + `MEGAHIT` + `strobealign` + `SemiBin2` + `geNomad` + `MetaUQ` calibration/audit), identical tool versions, identical databases, identical thread/memory limits, and identical input FASTQ pairs:

| Arm | Configuration | Pre-Downstream Scientific Guard (`--manifest`) | Classified Bounded Auto-Retry (`104/134/137/140/143`) | Nextflow `-resume` Cache |
| :--- | :--- | :--- | :--- | :--- |
| **Arm A (Native Baseline)** | Native Nextflow + `-resume` (`errorStrategy='finish'`, `maxRetries=0`, no preflight guard) | Disabled | Disabled | Enabled |
| **Arm B (+ Evidence Checks)** | Arm A + `METAUQ_PREFLIGHT_GUARD` + 5-state terminal status + SHA-256 provenance receipts | **Enabled** | Disabled | Enabled |
| **Arm C (+ Auto-Recovery)** | Arm B + classified bounded retries (`maxRetries=2`, scaled RAM) + DB-version cache invalidation | **Enabled** | **Enabled** | Enabled |

---

## 2. Locked Test & Fault Suite (6 Cases per Dataset)

Executed identically on **Dataset 1** (2 public short-read paired FASTQs) and replicated independently on **Dataset 2** (2 independent public short-read paired FASTQs):

| Case ID | Category | Perturbation / Scenario | Expected Ground-Truth Behavior |
| :--- | :--- | :--- | :--- |
| **`H1_healthy`** | Healthy baseline | Clean paired FASTQs + valid cohort manifest (`sample_id`, `group_id`, `subject_id`, `split`, `abundance_denominator`, `reference_version`) | Completes with 0 false blocks; all samples reach `SUCCESS`; baseline checksums & wall-time recorded |
| **`S1_group_mismatch`** | Scientific error | Manifest assigns sample 2 to a conflicting `group_id` vs. `samplesheet.csv` | Intercepted **before** downstream compute (`0` assembly/mapping/binning tasks launched); report localizes sample ID + input source |
| **`S2_mixed_denom`** | Scientific error | Manifest mixes `taxonomic_pct` and `sequence_pct` denominators within the same cohort | Intercepted **before** downstream compute; report localizes offending samples + inputs |
| **`S3_split_leakage`** | Scientific error | Same `subject_id` appears in both `train` and `validation` splits | Intercepted **before** downstream compute; report localizes leaked subject, sample IDs & inputs |
| **`F1_binning_oom137`** | Transient fault | Inject single transient `exit 137` (OOM/SIGKILL) on `V1_SEMIBIN2_BIN` via one-shot fault marker | Arm C auto-recovers in-run (retry attempt 2 succeeds) while reusing `V1_MEGAHIT_ASSEMBLE` (zero assembly recompute); Arm A/B fail on attempt 1 and require manual `-resume` |
| **`F2_db_version_swap`** | Cache invalidation | Re-run with `-resume` after changing `--db_version` (`gtdb_r220` → `gtdb_r220_revB`) | All DB-dependent stages (`V1_SYLPH_PROFILE`, `METAUQ_FORECAST_RECOVERY`, `METAUQ_PRUNE_DECOYS`, `V1_PRUNED_COMPETITIVE_MAP`, `METAUQ_AUDIT`) recompute; DB-independent assembly/mapping/binning/geNomad remain `CACHED` |

---

## 3. Locked Scoring Rules & Parity Tolerance

1. **Scientific Error Interception Rate (SEIR)**:  
   `(# of S1–S3 runs aborted prior to any downstream compute task) / 3` per dataset.
2. **Healthy False-Positive Block Rate (FPBR)**:  
   `(# of H1 healthy runs or tasks erroneously blocked) / total H1 runs`.
3. **Automatic Recovery Success Rate (ARSR)**:  
   `(# of F1 runs completing full cohort audit automatically within a single invocation AND passing parity tolerance) / total F1 runs`.
4. **Recomputation Ratio & Savings**:  
   From Nextflow `execution_trace.tsv`, count `CACHED` vs. `COMPLETED` tasks and compute wall-time saved relative to full cold re-execution.
5. **Guardrail & Provenance Overhead**:  
   `WallTime(Arm C, H1) − WallTime(Arm A, H1)` (absolute seconds and percentage of Arm A wall-time).
6. **Recovery Output Parity Tolerance (F1 vs. H1)**:
   - Assembly contigs (`*_contigs.fa`): exact SHA-256 match.
   - Replicon retention (`chromosome_bp_retention`, `plasmid_bp_retention`): `|Δ| <= 1e-6`.
   - Sylph & KO recovery forecast: exact numeric match (`|Δ| <= 1e-6`).
   - Sample terminal state: identical 5-state classification for every sample.

---

## 4. Execution Environments Reported Separately

- **Local Executor Scope**: Nextflow `-profile osc_mamba` (`process.executor = 'local'`) executed on OSC compute/login environment with real public FASTQs and real databases.
- **SLURM Executor Scope**: Nextflow `-profile slurm_debug_mamba` (`process.executor = 'slurm'`, partition `debug-nextgen`, account `PCON0721`) verifying real SLURM job submission, trace capture, and `-resume` behavior.
- **Stub vs. Real Separation**: All stub runs are explicitly labeled `[STUB]` and restricted to dataflow/wiring verification (e.g., full 6-tier DAG & grouped coassembly channel joins); all acceptance and 3-arm benchmark scores derive strictly from `[REAL]` runs.
