# Independent Ground-Truth Attribution Benchmark Protocol (Frozen Pre-Execution)

**Protocol Lock Date**: 2026-12-03  
**Target Venue**: *Nature Communications* (Non-Clinical Metagenomic Workflow Automation)  
**Status**: Frozen prior to executing independent external truth runs (CAMI II data not yet run on this branch; see unverified items).

## 1. Falsifiable Hypothesis

On independent non-clinical metagenomic ground-truth data that were **never used for threshold tuning**, MetaUQ automatically detects reference-competition-induced attribution shifts and reduces read misattribution to known-absent references while keeping known-present reference recall loss within a pre-specified ceiling (`max_recall_loss_pp <= 2.0` percentage points at the cohort mean, or matched-recall Pareto dominance over naive pruning).

## 2. Independent Non-Clinical Ground-Truth Datasets (Zero Tuning Overlap)

Priority public datasets (none used in MetaUQ Phase 0 tuning):
1. **CAMI II Mouse Gut** (`doi:10.4126/FRL01-006421672`, 64 paired-end 150 bp short-read samples, 791 reference genomes, available from `https://data.cami-challenge.org/`).
   - Frozen evaluation subset: first 10 non-overlapping samples (`sample_0` through `sample_9`), ordered by official sample index before inspecting any profiling output.
2. **CAMI II Marine** ([shared archive for Marine, Plant-associated and Strain-madness](https://doi.org/10.4126/FRL01-006425521)).
   - Frozen replication subset: first 10 short-read samples (`sample_0` through `sample_9`) from the Marine dataset.

**Strict Truth Isolation**: Ground-truth presence/absence tables (`truth.tsv`: `sample_id`, `accession`, `status` in `{present, absent}`) are **never** read by Sylph, the simple pruning baseline, MetaUQ pruning, or CoverM; they enter exclusively in post-hoc scoring.

## 3. Frozen Experimental Arms (Identical Reads, Aligner & Parameters)

All three arms map the exact same paired-end FASTQ reads using the exact same aligner (`CoverM v0.7.0`, `coverm genome -m mean count covered_fraction length --min-covered-fraction 0`) and identical thread/memory limits:

| Arm | Catalogue Construction Rule (Frozen) | Purpose |
| :--- | :--- | :--- |
| **`full`** | All candidate references in the frozen reference catalogue (`db_version` pinned) | Unpruned native competitive mapping baseline |
| **`simple_prune`** | Retain any candidate detected in Sylph output with `Taxonomic_abundance > 0` (or `Eff_cov >= 0.01`) without ANI/containment decoy-competition filtering | Simple presence-filter baseline |
| **`metauq_prune`** | Benchmark configuration with `min_ani = 95.0`, `min_eff_cov = 0.05`, minimum containment `0.15` and maximum reassigned fraction `0.50` | MetaUQ decoy pruning using observable Sylph evidence |

The benchmark effective-coverage threshold of `0.05` is specific to this
protocol. Record the workflow parameter set separately when benchmarking a
production profile with different thresholds.

## 4. Frozen Scoring Metrics & Paired Uncertainty

For every sample $i \in \{1, \dots, N\}$ and arm $a \in \{\text{full}, \text{simple\_prune}, \text{metauq\_prune}\}$:
1. **Known-absent misattribution share**: $\text{Misattr}_i(a) = \frac{\sum_{g \in \text{Absent}_i} c_{i,g}(a)}{\sum_{g} c_{i,g}(a)}$ (undefined/`NA` if total assigned reads $= 0$).
2. **Known-present reference recall**: $\text{Recall}_i(a) = \frac{|\{g \in \text{Present}_i : c_{i,g}(a) > 0\}|}{|\text{Present}_i|}$.
3. **Total assigned reads**: $\sum_g c_{i,g}(a)$.
4. **Unsupported-reference read fraction**: fraction of assigned reads mapped to references lacking Sylph detection evidence (`reason == not_detected_by_sylph` in the observable pre-mapping table; defined even when ground truth is unavailable).
5. **Compute cost**: per-sample task CPU seconds (`user + sys`) and wall-clock seconds for catalogue construction, CoverM mapping and scoring. The Python runner reads process and child CPU usage. Shared Sylph profiling runs once per sample outside these arm totals.
6. **Sample-level paired uncertainty**: across all $N$ samples, compute paired differences $\Delta_i = \text{Metric}_i(\text{metauq\_prune}) - \text{Metric}_i(\text{baseline})$ for both `full` and `simple_prune`, reporting mean, median, 95% paired bootstrap confidence interval (`10,000` resamples, fixed seed `42`), and counts of improved / tied / degraded samples.
7. **Mandatory Failure-Case Preservation**: every sample where `metauq_prune` loses more than `2.0` percentage points of recall relative to `full` OR increases known-absent misattribution relative to `full` or `simple_prune` MUST be exported verbatim to `failure_cases.tsv`.

## 5. Reproducible Entrypoint

```bash
# End-to-end execution on a prepared independent CAMI II subset (requires sylph, coverm, metauq on PATH):
python3 benchmark/independent_truth/run_independent_truth_benchmark.py execute \
  --samplesheet /path/to/cami2_samplesheet.csv \
  --sylph-db /path/to/frozen_sylph.syldb \
  --candidates /path/to/frozen_candidates.txt \
  --ref-genome-dir /path/to/frozen_ref_fastas \
  --truth /path/to/cami2_truth.tsv \
  --db-version cami2_mouse_gut_v1 \
  --threads 8 \
  --outdir results/independent_truth/cami2_mouse_gut

# Post-hoc evaluation of already-generated per-arm CoverM + Sylph tables:
python3 benchmark/independent_truth/run_independent_truth_benchmark.py evaluate \
  --manifest /path/to/arm_tables_manifest.tsv \
  --truth /path/to/truth.tsv \
  --outdir results/independent_truth/eval_out
```
