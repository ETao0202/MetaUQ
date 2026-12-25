# Test MetaVerity on Slurm HPC

Launch Nextflow from a host where your center permits submitting jobs.
Nextflow submits its tasks to Slurm. Use the container runtime provided by
your center, generally Apptainer or Singularity. Open a new shell for the
following steps.

## Check the environment

```bash
hostname
uname -sm
command -v java nextflow sbatch
nextflow -version
squeue --me
apptainer --version
```

If the site provides Singularity, check `singularity --version` instead.
If a command is missing, load the corresponding module using your center's
software guide. The [runtime table](tutorial.md#1-identify-your-computer-or-cluster)
explains the available options.

## Set up shared storage

Replace the two paths with directories at your center. Choose a test root
that all compute nodes can access and that has enough quota for images, work
files and outputs. The database directory can be an existing shared copy.

```bash
export METAVERITY_TEST_ROOT=/path/to/shared/scratch/metauq-test
export METAVERITY_DB_ROOT=/path/to/shared/metauq-databases
export METAVERITY_EXECUTOR=slurm
export METAVERITY_RUNTIME=apptainer
export NXF_WORK="$METAVERITY_TEST_ROOT/work"
mkdir -p "$METAVERITY_TEST_ROOT/images" "$NXF_WORK"
cd "$METAVERITY_TEST_ROOT"
git clone https://github.com/ETao0202/MetaUQ.git
cd MetaUQ
git rev-parse HEAD
```

Create `$METAVERITY_TEST_ROOT/cluster.config` with your own Slurm account and
partition. If your site supplies either as a default, omit that setting.

```groovy
process {
    queue = 'YOUR_PARTITION'
    clusterOptions = '--account=YOUR_ACCOUNT'
}
apptainer.cacheDir = "${System.getenv('METAVERITY_TEST_ROOT')}/images"
```

With Singularity, set `METAVERITY_RUNTIME=singularity` in your shell and use
`singularity.cacheDir` in the configuration.

```bash
export METAVERITY_SITE_CONFIG="$METAVERITY_TEST_ROOT/cluster.config"
```

If compute nodes lack internet access, prepare images and databases from a
site-approved host and use the same shared locations. Put local FASTQs on
that shared filesystem if jobs cannot retrieve public accessions directly.
[Prepare images and databases](commands.md#prepare-the-released-installation).

## Submit a small test yourself

```bash
mkdir -p "$METAVERITY_TEST_ROOT/smoke/pipeline_info"
./scripts/metaverity test --outdir "$METAVERITY_TEST_ROOT/smoke" \
  -with-trace "$METAVERITY_TEST_ROOT/smoke/pipeline_info/execution_trace.tsv"
```

Wait for the run to finish. The first command below counts the task statuses.
The second lists the two fixture samples and their evidence states.

```bash
awk -F '\t' 'NR > 1 { print $5 }' "$METAVERITY_TEST_ROOT/smoke/pipeline_info/execution_trace.tsv" | sort | uniq -c
cut -f1-3 "$METAVERITY_TEST_ROOT/smoke/05_cohort_audit/cohort_evidence_summary.tsv"
```

Expect nine completed fixture tasks. Use `squeue --me` from another shell
while the workflow is running. Pending jobs have a Slurm reason in the queue.

## Submit your input

Use the same shell and checkout for the commands below. Change `reads/` to your
shared FASTQ directory, a public accession or another supported input.

```bash
./scripts/metaverity plan /path/to/shared/reads/
./scripts/metaverity core /path/to/shared/reads/ --outdir "$METAVERITY_TEST_ROOT/first-reads"
```

The preview prints the input routing without submitting jobs. The `core`
command runs the recovery and genome assessment stages. When the
[databases for your downstream analyses](auto.md#database-directory) are in
place, use `run` for the full preset or choose [specific analyses](commands.md#choose-what-runs).
Use the [input-by-input test table](self-test.md#choose-a-test-by-input) for
FASTQ, HiFi, ONT, MAG and assembly/BAM commands.

If you need to restart an interrupted run, use the same launch directory,
input, work directory and output path. Add `-resume` to reuse completed
tasks. Inspect `.nextflow.log`, the execution trace and `auto/status.tsv`
for results and skip reasons.

## Frozen multi-input core on Slurm

Load Nextflow and Python, set the database paths for your project, and use a shared project or scratch path for the run. The launcher creates the plan with input SHA-256 hashes and submits the tasks through Slurm. Set `METAVERITY_SITE_CONFIG` for your account, queue and resource limits. For a single existing compute allocation, set `METAVERITY_EXECUTOR=local` and supply a site configuration sized to that allocation.

```bash
module load nextflow/26.10.2 python/3.12
./scripts/metaverity_osc.sh core inputs.csv /path/to/run --fungal_catalog \
  --checkm2_db /path/to/uniref100.KO.1.dmnd --eukcc_db /path/to/eukcc2_db
./scripts/metaverity_osc.sh core-resume /path/to/run
```

Nextflow forwards the driver's TMPDIR into each Apptainer or Singularity task. The OSC launcher selects the explicit runtime TMPDIR override when supplied and falls back to /tmp if the resulting path exceeds 64 bytes. A custom short path should exist on the driver and workers and be visible in the container. The shared work directory still stores the execution cache. The second command resumes a previously started run. The plan, per-library abundance outcomes and file checksums are in the run directory and `results/.metauq/execution_receipt.json`. See the [input manifest](auto.md#freeze-the-inputs-and-execute-the-core-plan).
