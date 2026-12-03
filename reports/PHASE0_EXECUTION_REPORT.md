# MetaUQ Phase 0 Execution Report

**Report Timestamp:** 2026-11-30 23:38 EST  
**Local Repository:** `/Users/elias/MEta/MetaUQ`  
**OSC Repository:** `/fs/ess/PCON0721/Ke_lab/Elias/MetaUQ` (scratch: `/fs/scratch/PCON0721/MetaUQ`)  
**Status at Original Submission:** Wave 1 and Wave 2 submitted. See the December 1 acceptance and recovery notes for current evidence.

---

## 1. Completed Work (Verified)

1. **Repository Initialization & Scope Freeze (`/Users/elias/MEta/MetaUQ` & OSC synced)**
   - Created isolated repository structure (`literature/`, `src/metarecbias/`, `src/metareconcile/`, `tests/`, `workflows/`, `scripts/osc/`, `benchmark/`, `results/`, `reports/`, `figures/`).
   - Froze full V3 14-module + 6-original-candidate architecture (`PROJECT_SCOPE.md`) without premature Nextflow production coding.
   - Verified mandatory primary literature (`NOVELTY_AUDIT.md`): Albright & Louca (2023), Pellegrinetti et al. (2026), Meziti et al. (2021), Nelson et al. (2020), Maguire et al. (2020), MetaPOAP (2018), Eisenhofer et al. (2023), and MAG-E (`korem-lab/MAG-E`).

2. **Verified Complete Human Gut Reference Genome Manifest (Live NCBI Datasets v2 API)**
   - `benchmark/reference_genome_manifest.tsv`: **46 complete RefSeq genomes** (22 Gram-, 23 Gram+, 1 gut archaeon *Methanobrevibacter smithii*; GC% 27.0%–64.0%; 1.85–6.31 Mb; 11 multi-strain species clusters).
   - `benchmark/reference_replicon_manifest.tsv`: **82 verified replicons** including **35 known plasmids** across 26 plasmid-bearing genomes.
   - `benchmark/pilot_community_design.tsv` & `pilot_community_abundances.tsv`: 1 smoke community (`COMM_00_SMOKE`) + 10 independent Gate 0A/0B pilot communities (`COMM_01`–`COMM_10`).

3. **V3 Mathematical Fixes, Prototype Code & Unit Tests**
   - Implemented `src/metarecbias/build_recovery_truth.py`, `src/metarecbias/train_evaluate.py`, `src/metareconcile/reconcile_eval.py`, and `scripts/run_phase0_analysis_and_plots.py`.
   - `tests/test_math_invariants.py`: **7/7 tests passed** locally.

4. **OSC Environment Audit (`EXP-000` Completed)**
   - Verified `account=PCON0721`, active Ascend partition `nextgen` (269/271 nodes up; `batch`/`debug` inactive), `/fs/ess` 95% full (3.0 TB free), `/fs/scratch` 914 TB free, native `apptainer`, and shared lab DBs (`Shudi/kraken2_database`, `Elias/urolithin_search/GTDB_R232_reference_archive`).

---

## 2. OSC Execution Status (Submitted 2026-11-30 23:34–23:38 EST)

| Experiment | Wave | Script | OSC Job ID | Dependency | Status at Submission |
|---|---|---|---|---|---|
| `EXP-000B` | Wave 1 | `00b_setup_env_and_db_audit.slurm` | `8826143` | None | `PD` (Queued) |
| `EXP-001A` | Wave 1 | `01_download_pilot_genomes.slurm` | `8826144` | `afterok:8826143` | `PD (Dependency)` |
| `EXP-001B` | Wave 1 | `02_smoke_test_gate0a.slurm` | `8826145` | `afterok:8826144` | `PD (Dependency)` |
| `EXP-002` | Wave 1 | `03_run_gate0a_pilot.slurm` (`array=1-10`) | `8826146` | `afterok:8826145` | `PD (Dependency)` |
| `EXP-003` | Wave 1 | `04_run_gate0b_reconcile.slurm` | `8826147` | `afterok:8826146` | `PD (Dependency)` |
| `EXP-004` | Wave 2 | `05_w2_structural_mimag_skani.slurm` | `8826351` | `afterok:8826146` | `PD (Dependency)` |
| `EXP-005` | Wave 2 | `06_w2_gate0b_readsplit_crossfit.slurm` | `8826352` | `afterok:8826147` | `PD (Dependency)` |
| `EXP-006` | Wave 2 | `07_w2_analysis_and_plots.slurm` | `8826353` | `afterok:8826351:8826352` | `PD (Dependency)` |

- **Experimental Values & Figures P1–P6**: Pending real OSC job completion (submitted Job IDs ≠ completed analyses; zero fabricated results or placeholder figures).

---

## 3. Morning Check-In Protocol

1. Check all 8 job states:
   ```bash
   ssh tao0202@ascend.osc.edu 'sacct -j 8826143,8826144,8826145,8826146,8826147,8826351,8826352,8826353 --format=JobID,JobName%20,State,Elapsed,MaxRSS,ExitCode'
   ```
2. Sync compact results (`results/`, `figures/`, `logs/`) back to `/Users/elias/MEta/MetaUQ/`.
3. Audit all real outputs and failures, generate `Figure P5` (Read–MAG disagreement across all 5 regimes), and finalize the Gate 0 Go/Pivot/Stop decision.

## 4. December 1 acceptance and recovery

- OSC accounting shows that job `8826143` failed after 2 minutes 11 seconds. The main environment pinned Python 3.11, which could not resolve the available CheckM2 packages. The seven dependent jobs were cancelled before starting.
- Download job `8828200` completed. All 46 versioned reference assemblies were retrieved. Their 82 sequence accessions and lengths match `reference_replicon_manifest.tsv`. The SHA-256 manifest covers 138 genome FASTA, GFF3 and protein files. The downloader now distinguishes assembly FASTA from the CDS FASTA included in the same archive.
- Job `8828110` installed the core environment and failed while registering the separate CheckM2 environment because OSC home was over quota. Job `8828263` uses an isolated Python 3.12 CPU environment for CheckM2 and stores its package cache on scratch with home registration disabled. Smoke job `8828264` depends on that job. The full retry history is in `results/osc_audit/recovery_jobs.tsv`.
- All eight unit tests passed, including a regression test for average precision with tied predictions. The 11 shell scripts passed syntax checks. The analysis entry point was tested with missing inputs and a temporary two-community fixture. It rejects missing stage or QC evidence and labels its cross-validation metrics as simulation-only. CheckM2 features in this entry point are joined to reference hosts using ground truth. Deployable evaluation requires independently observed features and external gene-family priors.
- Gate 0 acceptance remains pending. Gate 0A still needs the deployable model evaluations and functional annotation endpoint. Gate 0B still needs scale-aligned reconciliation against the baselines, the independent-sample and decoy controls, and Figure P5. The stand-alone `NOVELTY_AUDIT.md` cited in the original handoff was absent from the local repository.
- The high- and low-plasmid conditions use different source genomes (26 versus 20). Their difference is descriptive and cannot isolate a plasmid-load effect from community composition. The profiling results should keep both the reference and dependence-control labels visible.
- The installed InSilicoSeq HiSeq model uses 126 bp reads. The benchmark's original expected-depth column used 150 bp. The expected depths were recalculated for all 335 community–assembly rows. Read-pair counts and both abundance columns were preserved.

## 5. Smoke acceptance and Gate 0A release

- Environment job `8828263` completed at 09:04 EST. CheckM2 1.1.0 passed database version and checksum verification. Conda package versions and explicit package lists are in `results/osc_audit/`.
- Smoke job `8828264` completed at 09:13 EST with exit `0:0`. Simulation, assembly, mapping, binning, truth alignment and CheckM2 each returned zero. Slurm measured 8 minutes 24 seconds of elapsed time and 6,936,012 KiB peak resident memory. Retained scratch usage after the run was 934 MiB. Five bins had 99.88–100% CheckM2 completeness and 0.01–0.63% contamination. These are the CheckM2 score ranges for the smoke run. Per-stage telemetry and the quality report are in `results/smoke/`.
- After validating telemetry and available scratch space, Gate 0A array `8829391` was submitted for all 10 pilot communities with at most three running concurrently. This recovery uses the MetaBAT2 and CheckM2 path. The optional alternative binner and refinement environment was deferred during the environment recovery.
- Job `8829400` depends on the complete array and computes sequence-level structural features, skani ANI/AF and bacterial RNA feature counts. Job `8829401` depends on `8829400` and builds the Gate 0A truth tables and simulation-only diagnostics. The RNA model is recorded per row. An archaea-appropriate assessment is still required before any archaeal MIMAG tier is assigned.
- Gate 0B still needs a scale-aligned evaluation against the baseline. The original Wave 2 profiling files and the Gate 0A simulation-only metrics cannot establish an improvement over expanded-reference competitive mapping.

## 6. Gate 0A partial completion and QC-only retry

- All ten tasks in `8829391` finished upstream simulation, assembly, mapping, binning and BLAST truth alignment. Seven published complete QC and truth outputs. Tasks 4, 6 and 9 failed while starting CheckM2 through `micromamba run`. The error was an empty-JSON parse failure, before CheckM2 produced a report.
- The three affected communities retain the BLAST alignments and 11, 31 and 16 bin FASTAs, respectively. Those tasks were re-submitted as `8831995`, using the same CheckM2 1.1.0 prefix and database via the executable directly. The resume path verifies prior stage telemetry and reuses the saved upstream artifacts.
- Original downstream jobs `8829400` and `8829401` were cancelled by the failed dependency. Replacement jobs `8831996` and `8831997` wait for QC recovery and structural analysis, respectively. The retry adds no Gate 0B run.

## 7. Ten-community QC and paired comparisons

- All three `8831995` tasks completed, in 3:41 to 4:28. All ten communities now have CheckM2 reports and truth alignments, covering 231 bins. Job `8831996` wrote 162,210 reference feature rows and proceeded to ANI and bacterial RNA QC. The diagnostics job `8831997` was released independently after the reference feature table and its inputs were verified.
- Job `8833422` compared raw CheckM2, recalibrated CheckM2, and a logistic model using completeness, contamination, N50 and contig count observed for each bin. It scored 186 of 231 bins whose host could be adjudicated by unique top contig alignments supporting more than half the bin's bases. Every test fold withheld both the community and host species. Mean absolute recovery-fraction error was 0.19271, 0.07932 and 0.07467, respectively. Brier scores were 0.23194, 0.18579 and 0.18535. The added features improved MAE by 0.00465 versus calibrated CheckM2 (10-community grouped bootstrap, 95% descriptive interval −0.00847 to +0.00062 for the signed model-minus-baseline difference). This conditional locus-recovery evaluation leaves out 45 unresolved bins and cannot establish unconditional genome or functional annotation recovery.
- Gate 0B baseline job `8833423` compares matched reference-only and QC-passed, dereplicated expanded-reference mapping with CoverM using the same estimator settings. Job `8833464` compares species profiles on a common genome-equivalent scale and adds a simple convex fusion control with weights fitted on other communities. The evaluator uses benchmark MAG identities to score the simulation. Jobs `8833433` and `8833486` generate and score the half-read and fixed-discovery controls. The holdout communities have separate simulated reads but can share source strains with discovery.
- The original half-read control `8833433` reached 17 bins for its first community. CheckM2 then failed because the temporary path exceeded the Unix-domain socket length limit. Job `8833546` reuses the verified bins and uses a short temporary path for CheckM2. Job `8833549` replaces the cancelled control-scoring job.
- The four `8833468` decoy tasks completed. Each added 12 absent strains from species present in the simulated community. Reads attributed to the absent strains accounted for 7.24–18.70% of mapped reads, despite identical mapped-read totals with and without the decoys. This is strain-level misassignment under competitive mapping. The raw profiles and aggregate counts are in `results/gate0b/strain_decoy/`.
- Job `8833497` completed the functional repertoire comparison across 330 community–reference-assembly pairs from all ten communities. Using the same DIAMOND database and hit thresholds on reference and MAG proteins, mean per-genome KO recall was 39.08%. The 150 nonempty predicted repertoires had 85.98% mean recall and 98.61% mean precision. The 180 empty predictions are included in the overall recall. The endpoint measures agreement in predicted KO repertoires from one annotator. Source counts are in `results/phase0_ko_repertoire/ko_repertoire_by_genome.tsv`.
- Jobs `8833423` and `8833464` completed the ten same-sample baseline and scoring runs. Mean species-level genome-equivalent L1 error was 0.22982 for the species-incomplete reference, 0.53051 for MAGs alone and 0.06091 for the expanded reference. The expanded reference reduced error in nine of ten communities. The simple convex fusion selected 100% expanded-reference weight in all ten held-out communities. Species labels for scored MAGs use simulation truth. Source tables are in `results/phase0_gate0b_baselines/`.
- CheckM2 1.1.0 emitted a scikit-learn version warning when loading its bundled scaler. The run used the locked OSC environment. This analysis did not measure sensitivity to the scaler's original scikit-learn version.
- **Interim decision: Pivot.** Calibrated CheckM2 and expanded competitive mapping are the current baselines. The four-feature model's incremental improvement over calibration was small and uncertain. The simple fusion added no same-sample benefit. Dependence-control scoring and the specified joint candidate remain open before a final MetaReconcile decision.

## 8. Competitive-code review and read-based recovery forecast

- The previously missing [novelty audit](../NOVELTY_AUDIT.md) now records pinned GitHub evidence and the scope of the competitive comparison.
- The read-based two-stage forecast uses only Sylph evidence available before assembly. It retains all 330 known-present targets as benchmark records, predicts only when the declared catalogue and profile support the target, and withholds both the community and species in each fold. In the complete-catalogue setting, its mean absolute KO recall error was 0.2430 versus 0.2920 for depth-only calibration and 0.2593 for a single-stage model with the same inputs. See the [held-out scores](../results/phase0_read_ko_forecast/metrics.tsv).
