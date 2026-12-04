# MetaUQ v1.1.0

**An Evidence-Calibrated, Self-Auditing 6-Tier Modular Nextflow DSL2 Shotgun Metagenomics Platform**

[![Version](https://img.shields.io/badge/version-v1.1.0-blue.svg)](CHANGELOG.md)
[![Nextflow](https://img.shields.io/badge/nextflow%20DSL2-%E2%89%A523.10.0-23aa62.svg)](https://www.nextflow.io/)
[![License: MIT](https://img.shields.io/badge/License-MIT-yellow.svg)](LICENSE)

**MetaUQ** is a resumable Nextflow DSL2 pipeline and a standalone Python calibration and audit CLI. `--mode v1_stack` runs the short-read core and can enable additional analysis modules. Long-read assembly with paired short-read evidence is available for PacBio HiFi, ONT, and hybrid inputs. `--mode plugin_only` accepts native [`nf-core/mag`](https://nf-co.re/mag/5.3.0/) assembly layouts or MetaUQ's documented normalized tables.

## Reference comparison and workflow audit

MetaUQ can run the same reads and CoverM settings against full and pruned
reference catalogues, report where the assignments changed, and attach the
comparison to a sample-level evidence ledger. If truth labels are unavailable,
the report shows the changes and leaves truth-dependent accuracy estimates blank.
The optional cohort manifest checks group membership, abundance denominators,
reference versions, and subject splits before downstream computation.

[nf-core/mag](https://nf-co.re/mag/5.3.0/) documents group-wise assembly and
binning. [TOFU-MAaPO](https://www.nature.com/articles/s41467-026-74033-9) reports
large-scale SRA processing and runtime comparisons. MetaUQ's [held-out benchmark
protocol](benchmark/independent_truth/PROTOCOL.md) specifies same-input mapping
controls and tracks absent-reference assignments, present-reference recall, and
compute cost. The independent CAMI II runs and matched cross-pipeline measurements
remain pending.

---

## Full 6-Tier Architecture & Verification Status

Start with the [installation and portability tutorial](docs/tutorial.md).
The [release acceptance record](https://github.com/ETao0202/MetaUQ/releases/download/v1.1.0/release-acceptance.md)
links test inputs, the exact Git revision, container provenance and real-data
traces. Use the tutorial's database and reference inputs for core examples.

![MetaUQ v1.1.0 6-Tier Architecture](docs/assets/metauq_architecture.svg)

The verification column summarizes each tier. Individual paths within a tier
have different evidence, including fixture tests, container probes, and
database-backed runs. See the release acceptance record for the tested scope.

### Complete Wired Software & Verification Matrix (35+ Tools)

| Tier | Stage | Wired Software / Modules | Verification |
| :--- | :--- | :--- | :---: |
| **Tier 0** | Ingestion, QC & Scientific Preflight | `sra-tools` (`fasterq-dump`), `FastQC`, `fastp` (decoupled from host removal), `minimap2` / `Hostile`, `MultiQC`, `nf-schema` (optional), `metauq preflight-guard` | **REAL** (`fastp` decoupled + CLI flags stub-verified) |
| **Tier 1** | Core Profiling, Assembly, Binning & Audit | `Sylph` (GTDB-R220), `metauq forecast-readiness`, `metauq prune-refs`, `CoverM` (`full` vs. `pruned` via `--compare_references`), `MEGAHIT`, `strobealign`, `SemiBin2`, `geNomad`, `CheckM2`, `skani` nrMAG, `metauq verify-stage` (SHA-256), `metauq audit` (JSON/HTML + 5-state statuses), `metauq inspect-recovery` | **REAL** (End-to-end Mori + PDAC + SLURM + `-resume` + OOM retry) |
| **Tier 2** | Clinical, MGEs, Multi-Binner & Functional | `NCBI AMRFinderPlus`, `MOB-suite`, `COMEBin`, `MetaBAT2`, `Binette`, `GUNC`, `GTDB-Tk`, `DRAM`, `gutSMASH`, `dbCAN3`, `CheckV`, `iPHoP` | **PARTIAL** (`AMRFinderPlus` real on 20 PDAC; remaining wired & stub-verified) |
| **Tier 3** | Metabolic Modeling, Strains & Pangenomics | `CarveMe`, `gapseq`, `MICOM`, `Bakta`, `Panaroo`, `inStrain`, `CoPTR`, `MetaPhlAn 4` | **STUB** |
| **Tier 4** | Frontier Niche & Eukaryotic Modules | `Macrel` (unbinned-plasmid AMP rescue), `Tiara`, `PhaseFinder`, `MetaCHIP`, `SpacePHARER` | **PARTIAL** (`Macrel` real on 4/4 PDAC pilot; remaining wired & stub-verified) |
| **Tier 5** | Long-read assembly and paired short-read evidence | `metaFlye` (PacBio HiFi or ONT), `strobealign` and `samtools` for short-read evidence | **STUB** |

### One-Liner CLI Parameter Cheat-Sheet

Override ANI/AF dereplication, QC trimming, host removal, MAG thresholds, binning environment, and reference-comparison pruning directly from the command line without editing config files:

```bash
# Example 1: Non-clinical environmental/marine dataset (fastp QC ON, no host genome needed, 98% ANI / 30% AF nrMAG)
nextflow run main.nf -profile docker --mode v1_stack --tier core \
    --input samplesheet.csv --outdir results_marine \
    --sylph_db ./metauq_dbs/gtdb-r220-c200-dbv1.syldb --genomad_db ./metauq_dbs/genomad_db \
    --reference_candidates ./accessions.txt --ref_genome_dir ./ref_genomes --checkm2_db ./metauq_dbs/checkm2_db \
    --skip_host_removal true --fastp_q 25 --fastp_min_len 75 --save_clean_reads true \
    --semibin_environment ocean --min_contig_len 1500 \
    --derep_ani 98 --derep_af 30 \
    --mag_min_completeness 70 --mag_max_contamination 5 \
    --compare_references true -resume

# Example 2: Species-level 95% ANI / 50% AF dereplication + custom decoy-pruning & CoverM thresholds
nextflow run main.nf -profile docker --mode v1_stack --tier core \
    --input samplesheet.csv --outdir results_95ani \
    --sylph_db ./metauq_dbs/gtdb-r220-c200-dbv1.syldb --genomad_db ./metauq_dbs/genomad_db \
    --reference_candidates ./accessions.txt --ref_genome_dir ./ref_genomes --checkm2_db ./metauq_dbs/checkm2_db \
    --derep_ani 95 --derep_af 50 \
    --coverm_min_covered_fraction 10 \
    --prune_min_ani 95.0 --prune_min_eff_cov 0.5 --prune_min_containment_frac 0.15 \
    --compare_references true -resume

# Example 3: Attach MetaUQ zero-invasion scientific & replicon audit to existing nf-core/mag outputs
nextflow run main.nf -profile docker --mode plugin_only \
    --input /path/to/nfcore_mag_outdir --manifest cohort_manifest.tsv --outdir results_audit
```

| Flag | Default | Purpose |
| :--- | :---: | :--- |
| `--skip_qc` / `--skip_fastp` / `--skip_host_removal` | `false` / `false` / `false` | Toggle full QC, `fastp` trimming, or host removal independently |
| `--fastp_q` / `--fastp_min_len` / `--save_clean_reads` | `20` / `50` / `false` | `fastp` Phred cutoff, minimum read length, and clean-FASTQ publishing |
| `--derep_ani` / `--derep_af` | `95` / `50` | `skani` nrMAG clustering ANI (%) and aligned fraction (%) |
| `--mag_min_completeness` / `--mag_max_contamination` | `50` / `10` | CheckM2 MQ/HQ MAG acceptance bounds (%) |
| `--semibin_environment` / `--min_contig_len` | `human_gut` / `1000` | SemiBin2 habitat model (`ocean`, `soil`, `human_gut`, etc.) & MEGAHIT min contig |
| `--coverm_min_covered_fraction` | `10` | Minimum covered genome fraction (%) for CoverM abundance |
| `--prune_min_ani` / `--prune_min_eff_cov` | `95.0` / `0.5` | Sylph decoy-pruner ANI and effective-coverage cutoffs |
| `--compare_references` / `--reference_review_limit` | `false` / `0` | Run paired `full` vs. `pruned` CoverM and emit budgeted JSON/HTML review |

---

## Verified Evidence & Benchmark Highlights

Every result below is strictly separated by evidence class (**Controlled Synthetic**, **Historical Replay**, **Real Pipeline Automation**, **Real Cohort**, and **Stub / Unverified**):

- **Core Pipeline Automation, Fault Recovery & 3-Arm Scientific Guardrails (Real OSC Runs, Jobs `8854497`, `8854768`, `8856445`, `8861904`, `8862071` on Mori `DRR466876` & `DRR466894`)**:
  - **Scientific Error Interception (`S1` group mismatch, `S2` mixed denominators, `S3` train/val split leakage)**: Native Nextflow (`Arm A`) intercepted **`0/3` (0%)** and launched all 10 downstream compute stages; MetaUQ (`Arm B` & `Arm C`) intercepted **`3/3` (100%)** in `7–9s` with `0` downstream compute tasks launched.
  - **Healthy Run False-Positive Rate (`H1`)**: **`0/1` (0%)** across all arms; both Mori samples reached `terminal_state=SUCCESS` (`assembly_grade=A`, `chromosome_bp_retention=96.4%`, `38` unbinned plasmids rescued per sample, `10` SHA-256 stage receipts verified).
  - **Transient `OOM-137` Fault Recovery (`F1_binning_oom137`)**: Under injected SemiBin2 exit `137`, `Arm A` (`rc=1`, `179s`) and `Arm B` (`rc=1`, `178s`) terminated; `Arm C` auto-retried and completed end-to-end (`rc=0`, `182s`, `17 CACHED`, `7 COMPLETED`, `1 FAILED` attempt recorded in `recovery_audit.json`).
  - **Selective DB-Version Cache Invalidation (`F2_db_version_swap`, `gtdb_r220 → gtdb_r220_revB`)**: `Arm C` completed in `40s` (`rc=0`), reusing `13` cached upstream tasks (MEGAHIT/strobealign/SemiBin2/geNomad) while recomputing only `11` DB-dependent tasks (`0` failed).
  - **Nextflow `-resume` Cache Reuse**: `24/24` tasks `CACHED` in `9.0s` (`Arm C` vs. `1885s` cold `Arm B`, **99.5% wall-time reduction**).
  - **Native `nf-core/mag` Plugin, Cross-Workflow Audit & Real SLURM Executor**: Real `--mode plugin_only` on Mori `nf-core/mag` layout passed locally (`rc=0`, `8s`, `4` tasks) and via real SLURM (`-profile slurm_debug_mamba`, `rc=0`, `177s`, SLURM child jobs `8862088`, `8862095`, `8862096`, `8862123`); `metauq audit-assemblies` confirmed exact `MEASURED` bin parity (`DRR466876`: `2,706` contigs, `23` bins, `96.13%` binned bp; `DRR466894`: `2,887` contigs, `22` bins, `96.45%` binned bp).
  - **Entrypoint & CLI Integrity**: Real plugin smoke (`rc=0`, `9` tasks), empty plugin negative rejection (`rc=1`, `0` tasks), grouped-assembly stub (`rc=0`, `28` tasks), full-tier SRA stub (`rc=0`, `72` tasks), and decoupled `fastp` QC + `--derep_ani 98 --derep_af 30` stub (`rc=0`, `11s`, `39` tasks) all pass.
- **Reference-Competition Pruning (`--compare_references`)**:
  - **Controlled Synthetic DNA Fixture (`results/reference_comparison/random_dna_summary.tsv`)**: Absent-reference assignments dropped from **`324 → 0`** (`2.03% → 0.00%`) while preserving total assigned reads (`16,000 → 16,000`) and `2/2` known-present references (`+0.34` CPU s on this minimal fixture).
  - **Historical Phase 0 Replay (`results/reference_comparison/phase0_replay.tsv`, 4 communities, 37 candidates / 25 present each)**: Unweighted mean absent-reference share fell from **`10.79% → 1.69%`**, while total known-present detections changed from **`100 → 93`** (all 7 missed detections in `COMM_01` and `COMM_02` preserved transparently).
  - **Real Ground-Truth-Free Run on Mori (`DRR466876` & `DRR466894`, Job `8862071`, `rc=0`, `82s`)**: Against the 39-genome `species_missing` catalog, naive unpruned CoverM assigned `3,294,429` (`DRR466876`) and `3,624,754` (`DRR466894`) reads, whereas MetaUQ flagged `NO_RETAINED_REFERENCE` (`0/39` retained, `0` assigned) and kept all truth-dependent metrics strictly `null` (`truth_state=unavailable`).
  - **Independent Held-Out Ground-Truth Benchmark (CAMI II)**: Frozen protocol and scoring harness ready (`benchmark/independent_truth/PROTOCOL.md`, `run_independent_truth_benchmark.py`); execution on held-out CAMI II subsets is **pending external dataset staging**.
- **Previously Completed Cohort Analyses (Real PDAC & Cross-Cohort)**:
  - **20 Real PDAC Patients ([Kartal et al. 2022](https://gut.bmj.com/content/71/7/1359))**: Zero-shot pre-assembly MQ/HQ MAG forecasting Pearson **`r = 0.9773`** (`21.1` predicted vs. `20.4` CheckM2 observed); `212` species-level `skani` nrMAGs; `11,818` viral contigs; `3,675` unbinned plasmids rescued; `83` clinical AMR genes (`NCBI AMRFinderPlus`) across `15/20` patients; `6` unbinned-plasmid AMPs (`Macrel`) across `4/4` pilot patients.
  - **Cross-Cohort Clinical Validation (Spain `n=38` → Germany `n=11`, [ParSlet 2026](https://academic.oup.com/bioinformatics/article/42/7/btag371/8715497))**: Zero subject leakage; `-37.0%` species noise reduction while preserving Germany AUROC (`0.7667`).
  - **Zymo Mock Community**: 240-MAG absent-module FPR `1.10%` vs. `23.56%`.

See [`results/core_pipeline_acceptance_v110/`](results/core_pipeline_acceptance_v110/) and [`results/reference_comparison/`](results/reference_comparison/) for full per-sample tables, SHA-256 parity checksums, and raw run records.

---

## Quick Start

> Follow the **[step-by-step tutorial](docs/tutorial.md)** for Docker, Apptainer, and site-configured Slurm.

### 1. Run the public smoke test without a clone or databases

Start from a fresh working directory. Choose the command for your runtime.

```bash
# macOS with Docker Desktop, or a Linux host with Docker
nextflow run ETao0202/MetaUQ -r v1.1.0 -profile test,docker

# Linux or HPC shell where apptainer --version succeeds
nextflow run ETao0202/MetaUQ -r v1.1.0 -profile test,apptainer
```

### 2. Run the core pipeline from paired FASTQs
```bash
# Run from a clone. Prepare the reference FASTAs and sample sheet using the tutorial.
bash scripts/metauq_download_dbs.sh --db-dir ./metauq_dbs --tier core

nextflow run ETao0202/MetaUQ -r main -profile docker \
    --mode v1_stack --tier core --input samplesheet.csv \
    --sylph_db ./metauq_dbs/gtdb-r220-c200-dbv1.syldb \
    --genomad_db ./metauq_dbs/genomad_db \
    --checkm2_db ./metauq_dbs/checkm2_db \
    --reference_candidates ./accessions.txt \
    --ref_genome_dir ./ref_genomes \
    --outdir ./results_core -resume
```

For a public paired run, replace `--input samplesheet.csv` with
`--sra <run_accession>` or `--sra_list <file>`.

### 3. Select Any Modular Tier (`--tier`)
- `--tier core`: FastQC/MultiQC, Host Clean, Sylph, Forecast, Decoy Pruning, CoverM, MEGAHIT, strobealign, SemiBin2, geNomad, CheckM2, `skani` nrMAG, Replicon Rescue, Cohort HTML Audit
- `--tier clinical`: Core + `AMRFinderPlus`, `MOB-suite`, `COMEBin` + `Binette`, `GUNC`, `GTDB-Tk`, `DRAM`, `gutSMASH` + `dbCAN3`, `CheckV` + `iPHoP`
- `--tier gem_strain`: Core + `CarveMe`/`gapseq` → `MICOM`, `Bakta` + `Panaroo`, `inStrain` + `CoPTR`, `MetaPhlAn 4`
- `--tier frontier`: Core + `Macrel` (plasmid AMP rescue), `PhaseFinder` (invertons), `MetaCHIP` (HGT), `SpacePHARER` (CRISPR–phage hosts)
- `--tier full`: All 6 tiers enabled simultaneously (`--read_type hifi|ont|hybrid` activates Tier 5 Long-Read/Hybrid assembly)

---

## Documentation
- **[Step-by-Step User Tutorial (Start Here)](docs/tutorial.md)**
- [Installation & Database Setup](docs/installation.md)
- [Usage Guide & CLI Reference](docs/usage.md)
- [6-Tier Module Catalog](docs/modules.md)
- [Output Directory & SHA-256 Receipts](docs/output.md)
- [Changelog (`v1.1.0`)](CHANGELOG.md)
- [Core Pipeline Acceptance Summaries (`v1.1.0`)](results/core_pipeline_acceptance_v110/)
- [Research Notes & Phase 0 Validation Logs](docs/research/)

## Repository Layout

```text
MetaUQ/
├── main.nf                     # Root Nextflow DSL2 entrypoint (v1_stack & plugin_only)
├── nextflow.config             # Profiles (docker, apptainer, conda, slurm_apptainer, osc_mamba, test)
├── nextflow_schema.json        # Standardized parameter schema
├── VERSION / CHANGELOG.md      # Release v1.1.0 metadata
├── pyproject.toml              # Zero-dependency `metauq` Python package & CLI
├── nextflow/                   # DSL2 workflows & 6-tier modular process definitions
├── src/                        # Core Python calibration, forecasting, guardrails & audit engine
├── tests/                      # Unit tests, mathematical invariants & smoke cohort fixtures
├── containers/                 # Lightweight MetaUQ Dockerfile
├── scripts/                    # Database bootstrapper, OSC launcher & benchmark scripts
├── docs/                       # Installation, usage, module catalog, output guide & research notes
└── results/                    # Verified benchmark & PDAC clinical cohort summaries
```
