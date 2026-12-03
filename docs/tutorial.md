# MetaUQ v1.1.0 Step-by-Step User Tutorial

Run MetaUQ end-to-end on **macOS**, **Linux workstations**, or **any SLURM HPC cluster** without manually compiling bioinformatics tools. All 35+ tools (`fastp`, `Sylph`, `CoverM`, `MEGAHIT`, `strobealign`, `SemiBin2`, `geNomad`, `CheckM2`, `skani`, etc.) and MetaUQ (`ghcr.io/etao0202/metauq:1.1.0`) run inside public containers.

## Step 0: Prerequisites & Platform Support (2 Minutes)

| Platform | `--mode plugin_only` (Audit / Replicon Rescue) | `--mode v1_stack` (Full Assembly / Binning / Profiling) |
| :--- | :---: | :---: |
| **Linux Workstation / Server** (Docker / Apptainer) | Fully supported | Fully supported |
| **Any HPC Cluster** (SLURM / PBS / SGE + Apptainer / Singularity) | Fully supported | Fully supported (recommended for real cohorts) |
| **macOS (Apple Silicon M1–M4)** | Fully supported (native Python or `arm64` Docker) | Smoke/stub only (most Biocontainers are `linux/amd64` + high RAM) |
| **Windows** | Requires WSL2 + Docker | Requires WSL2 + Docker (Nextflow does not support native Windows) |

1. Install **Nextflow (`>= 23.10.0`)** (requires Java `>= 17`) following the [official Nextflow installation guide](https://www.nextflow.io/docs/latest/install.html).
2. Ensure one container runtime is available:
   - **Laptop / Linux workstation**: [Docker Desktop](https://www.docker.com/products/docker-desktop/) or Docker Engine (`-profile docker`)
   - **HPC cluster**: Apptainer or Singularity (`-profile apptainer` or `-profile singularity`)

## Step 1: 1-Minute Smoke Test (No Clone or Databases Required)

```bash
# Laptop / server with Docker:
nextflow run ETao0202/MetaUQ -r main -profile test,docker

# Any HPC cluster with Apptainer (or replace apptainer with singularity):
nextflow run ETao0202/MetaUQ -r main -profile test,apptainer
```

Open `results/smoke_test_out/05_cohort_audit/metauq_report.html` in any browser to inspect the interactive cohort audit report.

## Step 2: Download Core Reference Databases (One-Time Setup, ~19 GB)

From a local clone of this repository, run the automated database bootstrapper (automatically uses Docker, Apptainer, or Singularity if `genomad` or `checkm2` is not installed locally):

```bash
bash scripts/metauq_download_dbs.sh --db-dir ./metauq_dbs --tier core
```

## Step 3: Prepare Your Inputs

### 3.1 `samplesheet.csv` (or skip and pass `--sra ERR9190637,ERR9190638`)
```csv
sample,fastq_1,fastq_2,group
S01,/abs/path/S01_R1.fastq.gz,/abs/path/S01_R2.fastq.gz,ocean_surface
S02,/abs/path/S02_R1.fastq.gz,/abs/path/S02_R2.fastq.gz,ocean_deep
```

### 3.2 Optional `manifest.tsv` (Pre-Compute Scientific Guardrails)
Blocks duplicate sample IDs, group mismatches, mixed denominators, and subject train/val split leakage *before* heavy assembly starts:
```tsv
sample_id	group	subject_id	batch	split	denominator
S01	ocean_surface	subj_1	B1	train	relative_abundance
S02	ocean_deep	subj_2	B1	val	relative_abundance
```

## Step 4: Run MetaUQ on Your Data

### Case A — Non-Clinical / Environmental Dataset (Custom QC + ANI/AF)
```bash
nextflow run ETao0202/MetaUQ -r main -profile docker \
    --mode v1_stack --tier core \
    --input samplesheet.csv --manifest manifest.tsv \
    --sylph_db ./metauq_dbs/gtdb-r220-c200-dbv1.syldb \
    --genomad_db ./metauq_dbs/genomad_db \
    --checkm2_db ./metauq_dbs/checkm2_db \
    --skip_host_removal true --fastp_q 25 --fastp_min_len 75 \
    --semibin_environment ocean --derep_ani 98 --derep_af 30 \
    --mag_min_completeness 70 --mag_max_contamination 5 \
    --outdir ./results_ocean -resume
```

### Case B — Any SLURM HPC Cluster (Zero Hardcoded Accounts)
Create a 4-line site config (`my_cluster.config`):
```groovy
process {
    queue          = 'general'
    clusterOptions = '--account=MY_ACCOUNT'
}
apptainer.cacheDir = "${HOME}/apptainer_cache"
```
Run with `-profile slurm,apptainer -c my_cluster.config`:
```bash
nextflow run ETao0202/MetaUQ -r main -profile slurm,apptainer -c my_cluster.config \
    --mode v1_stack --tier core --input samplesheet.csv \
    --sylph_db ./metauq_dbs/gtdb-r220-c200-dbv1.syldb \
    --genomad_db ./metauq_dbs/genomad_db \
    --checkm2_db ./metauq_dbs/checkm2_db \
    --outdir ./results_hpc -resume
```

### Case C — Paired Full vs. Pruned Reference Audit (`--compare_references`)
Add `--reference_candidates accessions.txt --ref_genome_dir ./ref_genomes --compare_references true` to your command.
- Each line in `accessions.txt` must be a bare genome ID matching `[A-Za-z0-9_.-]+` (for example `GCF_000005845.2`) corresponding to `<accession>.fna` in `--ref_genome_dir`.
- Do not pass `--reference_review_limit > 0` together with `--compare_references true` (the two modes are mutually exclusive).

### Case D — Zero-Invasion Plugin Mode on Existing `nf-core/mag` Outputs
```bash
nextflow run ETao0202/MetaUQ -r main -profile docker \
    --mode plugin_only --input /path/to/nfcore_mag_outdir --outdir ./results_audit
```

## Step 5: Inspect Your Outputs

| Output Path | Contents |
| :--- | :--- |
| `05_cohort_audit/metauq_report.html` | Interactive HTML cohort audit report |
| `05_cohort_audit/cohort_evidence_summary.tsv` | Per-sample 5-state terminal status, assembly grade, plasmid rescue |
| `05_cohort_audit/cohort_evidence_ledger.json` | Machine-readable provenance ledger + SHA-256 stage receipts |
| `v1_qc/fastp/` & `v1_qc/multiqc/` | `fastp` trimming reports & aggregated `MultiQC` report |
| `v1_reference_comparison/` | Per-sample `full` vs. `pruned` CoverM attribution shifts |
| `v1_nrmag/` | Non-redundant `skani` MAG catalog at your `--derep_ani` / `--derep_af` |
| `pipeline_info/execution_trace.tsv` | Task CPU/memory/cache/retry trace (auditable via `metauq inspect-recovery`) |

## Troubleshooting
- **`command not found: nextflow`**: Complete Step 0 and make sure Nextflow is on your `PATH`.
- **Offline HPC compute nodes**: Pre-pull `apptainer pull docker://ghcr.io/etao0202/metauq:1.1.0` on a login node and pass `--metauq_container /path/to/metauq_1.1.0.sif`.
- **Walltime or OOM interruption**: Re-run the exact same command with `-resume` to reuse all verified cached stages.
