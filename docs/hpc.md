# Test MetaUQ on Slurm HPC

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
export METAUQ_TEST_ROOT=/path/to/shared/scratch/metauq-test
export METAUQ_DB_ROOT=/path/to/shared/metauq-databases
export METAUQ_EXECUTOR=slurm
export METAUQ_RUNTIME=apptainer
export NXF_WORK="$METAUQ_TEST_ROOT/work"
mkdir -p "$METAUQ_TEST_ROOT/images" "$NXF_WORK"
cd "$METAUQ_TEST_ROOT"
git clone https://github.com/ETao0202/MetaUQ.git
cd MetaUQ
git rev-parse HEAD
```

Create `$METAUQ_TEST_ROOT/cluster.config` with your own Slurm account and
partition. If your site supplies either as a default, omit that setting.

```groovy
process {
    queue = 'YOUR_PARTITION'
    clusterOptions = '--account=YOUR_ACCOUNT'
}
apptainer.cacheDir = "${System.getenv('METAUQ_TEST_ROOT')}/images"
```

With Singularity, set `METAUQ_RUNTIME=singularity` in your shell and use
`singularity.cacheDir` in the configuration.

```bash
export METAUQ_SITE_CONFIG="$METAUQ_TEST_ROOT/cluster.config"
```

If compute nodes lack internet access, prepare images and databases from a
site-approved host and use the same shared locations. Put local FASTQs on
that shared filesystem if jobs cannot retrieve public accessions directly.
[Prepare images and databases](commands.md#prepare-the-released-installation).

## Submit a small test yourself

```bash
mkdir -p "$METAUQ_TEST_ROOT/smoke/pipeline_info"
./scripts/metauq test --outdir "$METAUQ_TEST_ROOT/smoke" \
  -with-trace "$METAUQ_TEST_ROOT/smoke/pipeline_info/execution_trace.tsv"
```

Wait for the run to finish. The first command below counts the task statuses.
The second lists the two fixture samples and their evidence states.

```bash
awk -F '\t' 'NR > 1 { print $5 }' "$METAUQ_TEST_ROOT/smoke/pipeline_info/execution_trace.tsv" | sort | uniq -c
cut -f1-3 "$METAUQ_TEST_ROOT/smoke/05_cohort_audit/cohort_evidence_summary.tsv"
```

Expect nine completed fixture tasks. Use `squeue --me` from another shell
while the workflow is running. Pending jobs have a Slurm reason in the queue.

## Submit your input

Use the same shell and checkout for the commands below. Change `reads/` to your
shared FASTQ directory, a public accession or another supported input.

```bash
./scripts/metauq plan /path/to/shared/reads/
./scripts/metauq core /path/to/shared/reads/ --outdir "$METAUQ_TEST_ROOT/first-reads"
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
