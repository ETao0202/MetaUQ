# MetaUQ v1.1.0 tutorial

Start with the two-sample smoke test. For database-backed short-read analysis, use
a Linux x86-64 workstation or a cluster with shared storage. The same workflow
runs locally or through a scheduler with a site configuration.

| Platform | Smoke test | Core pipeline |
| --- | --- | --- |
| Linux x86-64 workstation | Docker or Apptainer | Local executor |
| Linux x86-64 HPC | Apptainer or Singularity | Site scheduler profile and shared storage |
| macOS on Apple Silicon | Docker Desktop | Use a Linux x86-64 host for the full container stack |
| Windows | WSL2 with Docker integration | WSL2 or a Linux HPC host |

## 1. Run the public smoke test

Install [Nextflow](https://www.nextflow.io/docs/latest/install.html) and use one
container runtime. CI uses Nextflow 24.04.4 and Java 17. The release was also
tested with Nextflow 26.10.7. Run from a fresh working directory. Nextflow reads
the launch directory's `nextflow.config` after the downloaded project's config,
so running from an older checkout can override the release image or profile.

**macOS and Docker hosts.** Start Docker Desktop on macOS or the Docker engine
on Linux, then run these commands.

```bash
docker info
nextflow run ETao0202/MetaUQ -r v1.1.0 -profile test,docker
```

**Linux or HPC with Apptainer.** Load your site's module if required. For
Singularity, check `singularity --version` and use `test,singularity`.

```bash
apptainer --version
nextflow run ETao0202/MetaUQ -r v1.1.0 -profile test,apptainer
```

If `apptainer: command not found` appears, the selected profile cannot launch
in that shell. Use the Docker command on native macOS. To use Apptainer on a Mac,
run Nextflow inside a [Linux VM with Apptainer installed](https://apptainer.org/docs/admin/latest/installation.html#mac).
The development branch checks for a missing Apptainer or Singularity command
before submitting smoke-test tasks.

No clone, databases, or GitHub login are required. A first run may take
longer while the runtime downloads the public image. The fixture workflow
writes `results_metauq_smoke/05_cohort_audit/metauq_report.html` and a
`cohort_evidence_summary.tsv` containing `S01_gut` and `S02_lowbio`.
See [GitHub Actions](https://github.com/ETao0202/MetaUQ/actions) for the published
Docker check. The default MetaUQ image is pinned to its verified multi-platform
digest. See the [v1.1.0 acceptance record](https://github.com/ETao0202/MetaUQ/releases/download/v1.1.0/release-acceptance.md)
for the tested environments and real-data runs. Use a tested Git tag or commit
with `-r` for reproducible research.

## 2. Prepare the core databases and references

Run the bootstrapper from a checkout. Allow about 20 GB for the core databases,
plus space for the reference FASTAs, raw reads and task intermediates.

```bash
git clone https://github.com/ETao0202/MetaUQ.git
cd MetaUQ
bash scripts/metauq_download_dbs.sh --db-dir ./metauq_dbs --tier core
```

Put reference genome FASTAs for your study in `ref_genomes/`. In `accessions.txt`,
list one accession per line. For example, `GCF_000005845.2` resolves to
`ref_genomes/GCF_000005845.2.fna`. Use accessions compatible with the chosen
Sylph index and record the source, version and checksums. These reference FASTAs
are separate from the downloadable Sylph index. Both are needed in core mode.

The geNomad path can be the directory containing `version.txt` or its
parent with a `genomad_db/` child. The CheckM2 path accepts the downloaded
database directory or the `.dmnd` file. This release uses CheckM2 1.1.0
with the scikit-learn 1.6.1 model runtime and
[DIAMOND database v3](https://doi.org/10.5281/zenodo.14897628). For an existing
CheckM2 1.0.x installation, download database v3 into a new directory.

## 3. Prepare input files

Save a paired FASTQ sample sheet as `samplesheet.csv`. Supply paths visible
from the compute nodes. Add `group_id` for grouped assembly.

```csv
sample_id,fastq_1,fastq_2,group_id
S01,/abs/path/S01_R1.fastq.gz,/abs/path/S01_R2.fastq.gz,ocean_surface
S02,/abs/path/S02_R1.fastq.gz,/abs/path/S02_R2.fastq.gz,ocean_deep
```

For public paired reads, replace `--input samplesheet.csv` with
`--sra <run_accession>` or `--sra_list <file>`.

An optional `manifest.tsv` enables cohort preflight checks. Match
`group_id` and `sample_id` to the sample sheet.

```tsv
sample_id	group_id	subject_id	split	abundance_denominator	reference_version
S01	ocean_surface	subj_1	train	sequence_pct	gtdb_r220
S02	ocean_deep	subj_2	val	sequence_pct	gtdb_r220
```

## 4. Run one of the supported entrypoints

**A. Docker on Linux x86-64.** The following example assumes an environmental
dataset, a valid manifest and downloaded databases.

```bash
nextflow run ETao0202/MetaUQ -r main -profile docker \
  --mode v1_stack --tier core --input samplesheet.csv --manifest manifest.tsv \
  --sylph_db ./metauq_dbs/gtdb-r220-c200-dbv1.syldb \
  --reference_candidates ./accessions.txt --ref_genome_dir ./ref_genomes \
  --genomad_db ./metauq_dbs/genomad_db --checkm2_db ./metauq_dbs/checkm2_db \
  --skip_host_removal --fastp_q 25 --fastp_min_len 75 \
  --semibin_environment ocean --derep_ani 98 --derep_af 30 \
  --mag_min_completeness 70 --mag_max_contamination 5 --outdir ./results_ocean -resume
```

**B. SLURM with Apptainer.** Save this as `my_cluster.config` and substitute your
real account, partition and absolute container cache path.

```groovy
process {
    queue = 'general'
    clusterOptions = '--account=MY_ACCOUNT'
}
apptainer.cacheDir = '/shared/project/metauq/apptainer_cache'
```

```bash
nextflow -c my_cluster.config run ETao0202/MetaUQ -r main -profile slurm,apptainer \
  --mode v1_stack --tier core --input samplesheet.csv \
  --sylph_db ./metauq_dbs/gtdb-r220-c200-dbv1.syldb \
  --reference_candidates ./accessions.txt --ref_genome_dir ./ref_genomes \
  --genomad_db ./metauq_dbs/genomad_db --checkm2_db ./metauq_dbs/checkm2_db \
  --outdir ./results_hpc -resume
```

**C. Compare references.** Add `--compare_references` to either core command
to produce paired full/pruned tables. For budgeted review pass
`--reference_review_limit N` on its own. When using a parameter file, set
`compare_references: true` as a YAML boolean.

**D. Audit an existing nf-core/mag run.** Use your site runtime profile and
the directory with the pipeline's published `Assembly/` outputs.

```bash
nextflow run ETao0202/MetaUQ -r main -profile docker \
  --mode plugin_only --input /path/to/nfcore_mag_outdir --outdir ./results_audit
```

## 5. Verify and preserve the outputs

| Path relative to the output directory | Contents |
| --- | --- |
| `05_cohort_audit/metauq_report.html` | Cohort HTML audit |
| `05_cohort_audit/cohort_evidence_summary.tsv` | Per-sample terminal state |
| `05_cohort_audit/cohort_evidence_ledger.json` | Stage receipts and evidence |
| `v1_qc/fastp/` and `v1_qc/multiqc/` | Trimming and aggregated QC |
| `v1_reference_comparison/` | Paired reference comparisons or review decisions |
| `v1_nrmag_catalog/` and `v1_nrmag_quant/` | Non-redundant MAG catalogue and abundance tables when enabled |
| `pipeline_info/execution_trace.tsv` | Task-level completion, caching and resource evidence |

Retain the commands, git revision, container digests, database versions,
parameter file, and execution trace with each benchmark. Offline clusters
need a shared cache of the images for the selected profile. Advanced tiers
require their own databases and real-data verification. PhaseFinder requires
a custom runtime with `PhaseFinder.py`. See [Usage](usage.md)
and the [reference benchmark](../benchmark/reference_comparison/README.md).
