# MetaVerity tutorial

Use the [from-scratch test guide](self-test.md#start-with-a-fresh-checkout)
to try the current GitHub version. It includes commands for FASTQ directories,
accessions, HiFi, ONT, assemblies with BAMs and existing MAGs.
The environment notes below apply to all of these. The commands farther down
for the original short-read workflow use the tagged release `v1.1.1`.

## 1. Identify your computer or cluster

On a Slurm cluster, start with the [HPC guide](hpc.md) for a shared storage
layout, container cache and submit settings.

```bash
hostname
uname -s -m
for tool in nextflow apptainer singularity docker sbatch; do
  command -v "$tool" || true
done
```

| What you see | What to choose |
| --- | --- |
| Your Mac and Docker Desktop is running | Use `docker` for the fixture |
| Linux and `docker info` succeeds | Use `docker` on that workstation |
| Linux and `apptainer --version` succeeds | Use `apptainer` |
| Linux and only `singularity --version` succeeds | Use `singularity` |
| `sbatch` on Linux | You have Slurm. Select a runtime separately, then use `slurm,apptainer` or `slurm,singularity` for real analysis |
| No container command on an HPC shell | Check `module avail` and the site's software guide for a runtime module |

OSC Ascend is Linux x86-64 with Slurm. The release was tested there with
Apptainer. Use [OSC's Ascend guide](https://www.osc.edu/resources/technical_support/supercomputers/ascend)
for current site procedures. The same release profiles can be used on another
Slurm cluster with that site's account, partition, shared paths and runtime.

Start Nextflow where the container command works. On native macOS, use
Docker Desktop. To run Apptainer on a Mac, use a
[Linux VM](https://apptainer.org/docs/admin/latest/installation.html#mac).
For the full database-backed tool stack, use Linux x86-64. CI uses
Nextflow 24.04.4 and Java 17. See the
[Nextflow installation guide](https://www.nextflow.io/docs/latest/install.html)
for compatible Java versions.

## 2. Run the public fixture

Use a fresh working directory. A `nextflow.config` from an older checkout
can override the downloaded project's settings.

```bash
mkdir -p metauq-demo
cd metauq-demo
```

### Mac or Linux with Docker

```bash
docker info
nextflow run ETao0202/MetaUQ -r main -latest -profile test,docker
```

### Linux or HPC with Apptainer or Singularity

Run the command that matches the runtime available in your shell. On an HPC,
follow your site's policy for running the small fixture on a compute allocation.

```bash
apptainer --version
nextflow run ETao0202/MetaUQ -r main -latest -profile test,apptainer
```

For a site that provides the `singularity` command:

```bash
singularity --version
nextflow run ETao0202/MetaUQ -r main -latest -profile test,singularity
```

Check that the summary contains two rows, one for each fixture sample:

```bash
cut -f1-3 results_metauq_smoke/05_cohort_audit/cohort_evidence_summary.tsv
```

The fixture uses bundled tables.

### Run a FASTQ or MAG directory

In the current checkout, set `METAVERITY_DB_ROOT` to your prepared
[database directory](auto.md#database-directory). Put paired files such as
`S01_R1.fastq.gz` and `S01_R2.fastq.gz` together in `reads/`. MetaVerity pairs
them by sample name.

```bash
./scripts/metaverity plan reads/
./scripts/metaverity run reads/ --outdir results
```

Replace `reads/` with `mags/` to start from one FASTA per existing MAG.
Use the [input examples](commands.md#choose-your-input) for long reads and
contig assemblies with matching BAMs.

Steps 3 and 4 cover the original short-read entry point in the tagged release
and show how to prepare a sample sheet for grouped assembly.

## 3. Prepare inputs and databases

### Paired FASTQs for the tagged release

Create `samplesheet.csv` in your working directory. Use paths readable by
the compute nodes. Add a `group_id` column if using grouped assembly.

```csv
sample_id,fastq_1,fastq_2
S01,/absolute/path/S01_R1.fastq.gz,/absolute/path/S01_R2.fastq.gz
S02,/absolute/path/S02_R1.fastq.gz,/absolute/path/S02_R2.fastq.gz
```

Use `--input samplesheet.csv`. A [cohort manifest](usage.md#1-input-formats)
is optional.

### Public paired SRA/ENA runs

Use `--sra DRR032968` for one paired run, or `--sra_list accessions_sra.txt`
with one public run accession per line. Choose exactly one of `--input`,
`--sra`, and `--sra_list`. This path requires network access from the job
running the download.

### Install the core databases

Use an existing compatible database installation when your site provides one.
To bootstrap the databases, allow about 20 GB for the reference installation
plus space for the FASTQs, reference genomes, and intermediate files.

```bash
git clone --branch v1.1.1 https://github.com/ETao0202/MetaUQ.git metauq-source
bash metauq-source/scripts/metaverity_download_dbs.sh --db-dir ./metauq_dbs --tier core
```

The bootstrapper installs the Sylph GTDB-R220 sketch, geNomad and
[CheckM2 DIAMOND v3](https://doi.org/10.5281/zenodo.14897628). Prepare
`accessions.txt` separately, with one reference genome accession per line,
and put the corresponding FASTAs in `ref_genomes/`. For example,
`GCF_000005845.2` can resolve to `ref_genomes/GCF_000005845.2.fna`.
Use a catalogue compatible with the Sylph sketch.

## 4. Run the short-read core

Create a file called `core.yml`. Set paths to your databases,
candidate list and FASTA directory. The paths shown match the preceding steps
when executed from the same working directory.

```yaml
mode: v1_stack
tier: core
sylph_db: ./metauq_dbs/gtdb-r220-c200-dbv1.syldb
reference_candidates: ./accessions.txt
ref_genome_dir: ./ref_genomes
genomad_db: ./metauq_dbs/genomad_db
checkm2_db: ./metauq_dbs/checkm2_db
outdir: ./metauq_run
```

### Linux workstation

Choose `docker`, `apptainer`, or `singularity` according to step 1. This
example uses Docker.

```bash
nextflow run ETao0202/MetaUQ -r v1.1.1 -profile docker \
  -params-file core.yml --input samplesheet.csv -resume
```

### Slurm cluster

Save a local `cluster.config`. Substitute your site's project account,
partition and a writable Apptainer cache directory on shared storage.
If your cluster assigns an account or partition automatically,
follow its documentation for which settings to omit.

```groovy
process {
    queue = 'YOUR_PARTITION'
    clusterOptions = '--account=YOUR_ACCOUNT'
}
apptainer.cacheDir = '/your/shared/project/apptainer_cache'
```

From a location allowed to submit Slurm jobs:

```bash
nextflow -c cluster.config run ETao0202/MetaUQ -r v1.1.1 -profile slurm,apptainer \
  -params-file core.yml --input samplesheet.csv -resume
```

For Singularity, use `slurm,singularity` and `singularity.cacheDir`.
Keep Nextflow's work directory and inputs accessible to the compute nodes.
Use `squeue --me` to see your jobs and preserve the work directory for `-resume`.

### Choose what runs

| You want | Run or add |
| --- | --- |
| Start from public sequencing accessions | Replace `--input samplesheet.csv` with `--sra DRR032968` or `--sra_list accessions_sra.txt` |
| Run full and pruned reference mapping on the same reads | Add `--compare_references` |
| Limit the number of extra mapping comparisons | Add `--reference_review_limit 10` by itself |
| Use group-wise short-read assembly | Add `--assembly_mode grouped` and supply a `group_id` for each sample |
| Select a binner habitat model | Set `--semibin_environment` to a listed value such as `soil` |
| Set optional branches and see their database requirements | See the [tool catalogue](modules.md) |

## 5. Read existing nf-core/mag outputs

Point to its published output directory with the `Assembly/` or
`GenomeBinning/` tree. Choose the runtime for your host. This example uses
Apptainer on Linux.

```bash
nextflow run ETao0202/MetaUQ -r v1.1.1 -profile apptainer \
  --mode plugin_only --input /path/to/nfcore_mag_outdir --outdir ./metauq_audit
```

## 6. Find your results

Start with the file that answers your question. See the
[output reference](output.md) for names and units.

| Looking for | Under your output directory |
| --- | --- |
| Species profiles and mapping counts | `v1_sylph/`, `v1_competitive_map/` |
| Assembled sequences and per-sample bins | `v1_assembly/`, `v1_bins/` |
| Genome quality and a non-redundant catalogue | `v1_checkm2/`, `v1_nrmag_catalog/` |
| Abundance for the non-redundant MAGs | `v1_nrmag_quant/` |
| Reference comparison or review decisions | `v1_reference_comparison/` |
| Task status and resource use | `pipeline_info/execution_trace.tsv` |
| Standalone myloasm contigs, QuickBin bins or EukCC scores | [Standalone analyses](usage.md#8-standalone-analyses) |

For an optional sample summary and JSON ledger at the end of a core run, add
`--cohort_summary`.

If a run fails, start with the process name in the terminal, then inspect
`.nextflow.log` and the failed task's `.command.err` under the work directory.
For reproducibility, record the release, run command, parameters and databases.
