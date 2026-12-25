# Test MetaVerity yourself

Start by testing the downloaded checkout. Then use the commands below for
each input type you want to try. The tests of the earlier release farther
down use their own fixed revision.

On a cluster, follow the [HPC setup and fixture](hpc.md) first. After the fixture,
continue with [the input table](#choose-a-test-by-input) in the same shell.

## Start with a fresh checkout

```bash
git clone https://github.com/ETao0202/MetaUQ.git
cd MetaUQ
git rev-parse HEAD
./scripts/metaverity test
```

Install Java, Nextflow and one compatible runtime using the
[environment guide](tutorial.md#1-identify-your-computer-or-cluster).
The short commands use the available container runtime and choose Slurm
when `sbatch` is available. If your site needs an account, partition or
cache configuration, set `METAVERITY_SITE_CONFIG` to the path of your
[site configuration](tutorial.md#slurm-cluster) before running.

Set the output root to a writable directory with space for results and
intermediate files. On a cluster, use a location accessible on compute nodes.
Set `METAVERITY_DB_ROOT` to a prepared database directory before the real runs.

```bash
export METAVERITY_DB_ROOT=/absolute/path/to/databases
export METAVERITY_TEST_ROOT="${PWD%/*}/metauq-tests"
mkdir -p "$METAVERITY_TEST_ROOT"
```

`./scripts/metaverity plan INPUT` previews the full workflow's input routing and
proposed analyses. Use `core` to test recovery with the basic databases.
Use `run` to include the downstream analyses supported by the input.
[Database layout and module requirements](auto.md#database-directory).
For example, the following prepares the three core databases in the checkout
on Linux with Apptainer. Reuse a compatible site copy when available.

```bash
bash scripts/metaverity_setup.sh --runtime apptainer --bundle core --phase databases \
  --db-dir "$METAVERITY_DB_ROOT" --directory "$METAVERITY_TEST_ROOT/setup"
```

If the biological domain is unknown, the automatic workflow also needs
[the EukCC database](usage.md#assess-eukaryotic-mag-quality-with-eukcc). The
full workflow uses the additional databases for the stages it selects.

## Choose a test by input

Replace the example paths with your files. The paths in the output column
are relative to the output directory named in the example.

| Your input | What it should contain | Command | Inspect |
| --- | --- | --- | --- |
| Paired short reads in one directory | `S01_R1.fastq.gz` and `S01_R2.fastq.gz`, one pair per sample | `./scripts/metaverity core reads/ --outdir "$METAVERITY_TEST_ROOT/short"` | `auto/status.tsv`, `v1_nrmag_catalog/nrmag_clusters.tsv` |
| Paired reads in separate sample directories | `reads/S01/S01_R1.fastq.gz` and `reads/S01/S01_R2.fastq.gz` | `./scripts/metaverity core 'reads/*/*_R{1,2}.fastq.gz' --outdir "$METAVERITY_TEST_ROOT/nested"` | One input row per sample in `auto/status.tsv` |
| Public paired sequencing accession | A paired run such as `DRR466876` | `./scripts/metaverity core DRR466876 --outdir "$METAVERITY_TEST_ROOT/sra"` | SRA fetch and later sample tasks in `pipeline_info/execution_trace.tsv` |
| PacBio HiFi reads | One HiFi FASTQ per sample | `./scripts/metaverity core hifi.fastq.gz --read_type hifi --outdir "$METAVERITY_TEST_ROOT/hifi"` | `longread_assembly/`, `longread_binning/` |
| Oxford Nanopore reads | One ONT FASTQ per sample | `./scripts/metaverity core ont.fastq.gz --read_type ont --outdir "$METAVERITY_TEST_ROOT/ont"` | `longread_assembly/`, `longread_binning/` |
| Existing assembly with reads aligned | `assembly/contigs.fa` and an `assembly/aligned.bam` against exactly those contigs | `./scripts/metaverity core assembly/ --outdir "$METAVERITY_TEST_ROOT/assembly"` | `longread_binning/`, the `binner` row in `auto/status.tsv` |
| Existing bacterial MAGs | One FASTA per MAG in `mags/` | `./scripts/metaverity core mags/ --auto_domain bacteria --outdir "$METAVERITY_TEST_ROOT/mags"` | `auto/quality/`, `v1_nrmag_catalog/nrmag_clusters.tsv` |
| Existing fungal MAGs | One FASTA per genome in `fungal_mags/` | `./scripts/metaverity core fungal_mags/ --auto_domain fungi --outdir "$METAVERITY_TEST_ROOT/fungi"` | `euk_quality/` |
| Mixed inputs or custom FASTQ names | [CSV templates](auto.md#choose-the-input-you-have) with one input type per row. For multiple inputs, use unique sample IDs. | `./scripts/metaverity core samples.csv --outdir "$METAVERITY_TEST_ROOT/mixed"` | Expected sample IDs and input types in `auto/status.tsv` |

To compare ANI thresholds on the same bacterial MAGs, reuse the work
directory and give each run a distinct output folder.

```bash
./scripts/metaverity core mags/ --auto_domain bacteria --derep_ani 99 \
  --outdir "$METAVERITY_TEST_ROOT/ani-99" -w "$METAVERITY_TEST_ROOT/ani-work"
./scripts/metaverity core mags/ --auto_domain bacteria --derep_ani 99.9 \
  --outdir "$METAVERITY_TEST_ROOT/ani-99.9" -w "$METAVERITY_TEST_ROOT/ani-work" -resume
```

The numbers are examples. Compare the two `v1_nrmag_catalog/nrmag_clusters.tsv`
tables. Choose `--derep_af` separately if your study requires a different
alignment coverage cutoff. [How skani thresholds are applied](commands.md#set-ani-and-aligned-fraction).

## Try downstream analyses

Prepare the relevant databases, then use the same input or a catalogue from an
earlier run. The [command guide](commands.md#stages-in-the-full-preset) lists
the tools, required inputs and output location by stage.

```bash
./scripts/metaverity run reads/ --outdir "$METAVERITY_TEST_ROOT/full-reads"
./scripts/metaverity core mags/ --auto_domain bacteria --auto_analyses annotation,gem \
  --outdir "$METAVERITY_TEST_ROOT/mag-annotation"
```

The first command runs the full preset for the paired reads. Open
`auto/status.tsv` to see which stages ran and where a stage had no eligible
inputs. The second starts from existing bacterial MAGs and produces Bakta
annotations and CarveMe models for eligible catalogue representatives.
The [output guide](auto.md#find-the-results) lists the directories.

For grouped co-assembly, linked short and long libraries, alternate
assemblers, strain-level coverage and pangenome analysis, use
[the advanced input and workflow examples](commands.md#additional-workflows).

| Feature you want to check | Input to use | Where to start |
| --- | --- | --- |
| Grouped co-assembly | [CSV with `group_id`](auto.md#assemble-paired-samples-together) and two or more paired samples | `./scripts/metaverity core grouped.csv --assembly_mode grouped --outdir "$METAVERITY_TEST_ROOT/groups"`. Check `v1_coassembly/` and per-sample rows in `auto/status.tsv`. |
| Short-read consensus bins | Paired reads with sufficient depth to produce bins | `./scripts/metaverity core reads/ --enable_bin_refine --outdir "$METAVERITY_TEST_ROOT/refined"` |
| Long-read assembler comparison and polishing | The same HiFi or ONT reads in a FASTQ or CSV | [Select an assembler and Racon](auto.md#choose-a-long-read-assembler-and-polisher). Inspect the draft and polished FASTAs and the resulting bins. |
| Long-read assembly with short-read evidence | Short reads and long reads from each matched sample | [Combined input example](usage.md#3-long-read-assembly-with-paired-short-read-evidence) |
| Community metabolic modelling | Reads that recover bacterial MAGs, plus a [study medium](auto.md#database-directory) | `./scripts/metaverity core reads/ --auto_analyses community --outdir "$METAVERITY_TEST_ROOT/community"` |
| External workflow adapter | A completed nf-core/mag results directory | [Read nf-core/mag outputs](tutorial.md#5-read-existing-nf-coremag-outputs) |
| Compare tools against known answers | Public benchmark fixtures or your own matching truth tables | [Independent scoring tools](#6-independent-scoring-tools) |

## Test the earlier release

| What to test | Inputs | What a pass shows |
| --- | --- | --- |
| [Public fixture and resume](#1-public-fixture-and-resume) | Bundled tables | The runtime launches tasks and Nextflow reuses completed work |
| [Assembly and binning](#2-assembly-and-binning) | Reads generated from a public reference | myloasm and QuickBin produce their expected files |
| [Paired FASTQ or SRA workflow](#3-paired-fastq-or-sra-workflow) | Paired reads, core databases and references | Core steps run on the selected sample and publish their outputs |
| [Existing nf-core/mag results](tutorial.md#5-read-existing-nf-coremag-outputs) | The published `Assembly/` or `GenomeBinning/` directory | The adapter accepts existing outputs and produces a sample summary |
| [Eukaryotic MAG quality](#4-eukaryotic-mag-quality) | Public yeast genome and EukCC database | EukCC produces numerical quality estimates for the control |
| [Grouped and optional workflow wiring](#5-grouped-and-optional-workflow-wiring) | Generated fixture | Nextflow routes inputs through the selected branches |
| [Independent scoring tools](#6-independent-scoring-tools) | Small public controls with known answers | The evaluators produce and check quantitative results |

## First real input

From the current checkout, use **DRR466876**, a public Illumina paired WGS run
from the Mori mock community. Its two compressed FASTQs total about 0.69 GB.
[ENA run metadata](https://www.ebi.ac.uk/ena/browser/view/DRR466876) · [Source study](https://doi.org/10.1093/dnares/dsad010)

Prepare the [database directory](auto.md#database-directory) for the run.

```bash
./scripts/metaverity plan DRR466876
./scripts/metaverity run DRR466876 --outdir test-mori
```

To test directory input with the same public run, place the downloaded
`DRR466876_1.fastq.gz` and `DRR466876_2.fastq.gz` together in `reads/`.

```bash
./scripts/metaverity plan reads/
./scripts/metaverity run reads/ --outdir test-mori-folder
```

The preview should list one sample, `DRR466876`, with the `short` route.

In the selected output directory, `pipeline_info/execution_trace.tsv` lists
executed tasks and their status. `auto/status.tsv` lists the sample and MAG
decisions. Use the platform-specific and standalone checks below for long
reads, eukaryotic MAGs and other input types.

## Select a runtime and test directory

Run these commands in the shell where you will use Nextflow. On a cluster,
use a project filesystem accessible to compute nodes.

```bash
uname -s -m
java -version
nextflow -version
for tool in docker apptainer singularity sbatch; do
  command -v "$tool" || true
done
```

| Host | Set `RUNTIME` to | Confirm it works |
| --- | --- | --- |
| Mac or Linux with Docker, or Windows with Docker integration in WSL2 | `docker` | `docker info` |
| Linux or HPC with Apptainer | `apptainer` | `apptainer --version` |
| Linux or HPC with SingularityCE | `singularity` | `singularity --version` |

On Mac, start Docker Desktop before testing. The standalone tool fixtures
use Linux x86-64 images, so enable x86-64 emulation on Apple Silicon. On a
cluster, load the runtime your site provides and use a compute allocation
for the small checks if required by your site. For production scheduling,
see [Slurm configuration](tutorial.md#slurm-cluster). For compatibility,
use Nextflow 24.04.4 and Java 17 as in CI.

```bash
RUNTIME=docker
REV=80f5f40a3ed7f746684bf4f0e42e4ac200092039
mkdir -p metauq-self-test
cd metauq-self-test
TEST_ROOT="$PWD"
```

Set `RUNTIME` to the value from the table. Keep the same terminal for the
following commands. Choose a fresh test directory for an independent rerun.

## 1. Public fixture and resume

```bash
nextflow run ETao0202/MetaUQ -r "$REV" -profile "test,$RUNTIME" \
  --outdir "$TEST_ROOT/01-smoke" -w "$TEST_ROOT/work/smoke" \
  -with-trace "$TEST_ROOT/01-smoke/pipeline_info/execution_trace.tsv"

cut -f1-3 "$TEST_ROOT/01-smoke/05_cohort_audit/cohort_evidence_summary.tsv"
awk -F '\t' 'NR > 1 { print $5 }' "$TEST_ROOT/01-smoke/pipeline_info/execution_trace.tsv" | sort | uniq -c
```

Expect two samples, `S01_gut` and `S02_lowbio`, and nine `COMPLETED` tasks.
The low-biomass control reports `INSUFFICIENT_EVIDENCE` in the summary as expected.
The trace path is explicit so it follows the custom output directory even
when the test profile sets a default trace location. The fixture starts from
bundled tables. Use [check 3](#3-paired-fastq-or-sra-workflow) to test reads,
assembly and binning.

```bash
nextflow run ETao0202/MetaUQ -r "$REV" -profile "test,$RUNTIME" \
  --outdir "$TEST_ROOT/01-smoke" -w "$TEST_ROOT/work/smoke" \
  -with-trace "$TEST_ROOT/01-smoke/pipeline_info/execution_trace.tsv" -resume
awk -F '\t' 'NR > 1 { print $5 }' "$TEST_ROOT/01-smoke/pipeline_info/execution_trace.tsv" | sort | uniq -c
```

Expect nine `CACHED` tasks when the inputs and work directory are intact.

## 2. Assembly and binning

Checks 2, 5 and 6 use a checkout of the same revision. This clone also lets
you review the commands used by the test helper.

```bash
git clone --no-checkout https://github.com/ETao0202/MetaUQ.git "$TEST_ROOT/source"
git -C "$TEST_ROOT/source" checkout --detach "$REV"
```

With Python 3.10+, git, curl, SAMtools and Nextflow available, run the same
test used by Linux Docker and Apptainer CI. It uses two CPUs and up to
4 GB per task. Keep network access to NCBI and Quay.io for the first run.

```bash
(
  cd "$TEST_ROOT/source"
  bash tests/run_optional_containers.sh "$RUNTIME" "$TEST_ROOT/02-standalone"
)
```

| Tool | Inspect under `02-standalone/` | Pass |
| --- | --- | --- |
| myloasm | `assembly/longread_assembly/control_contigs.fa` and `control_assembly.gfa` | Both files contain data |
| QuickBin | `binning/contig_binning/bin_assignments.tsv` and `bins/bin_0.fa` | The control contig is assigned to `bin_0` |

The CI helper exercises Docker and Apptainer. Singularity users can run the
[individual workflow commands](usage.md#8-standalone-analyses) with
`-profile singularity`. Those examples also cover your own long reads
or an assembly and its BAM.

## 3. Paired FASTQ or SRA workflow

Use a Linux x86-64 workstation or cluster. First prepare the
[core configuration and sample sheet](tutorial.md#3-prepare-inputs-and-databases).
Place `core.yml` and `samplesheet.csv` in `$TEST_ROOT` if using the commands
below. For an initial run, use one paired sample with adequate depth. The
[installation guide](installation.md#prepare-the-core-databases) lists database
paths and storage requirements.

```bash
nextflow run ETao0202/MetaUQ -r "$REV" -profile "$RUNTIME" \
  -params-file "$TEST_ROOT/core.yml" --input "$TEST_ROOT/samplesheet.csv" \
  --outdir "$TEST_ROOT/03-fastq" -w "$TEST_ROOT/work/core" \
  -with-trace "$TEST_ROOT/03-fastq/pipeline_info/execution_trace.tsv"
```

To test public accession input, save one known paired accession per line
in `accessions_sra.txt`. Run from the network-enabled environment allowed
by your site.

```bash
nextflow run ETao0202/MetaUQ -r "$REV" -profile "$RUNTIME" \
  -params-file "$TEST_ROOT/core.yml" --sra_list "$TEST_ROOT/accessions_sra.txt" \
  --outdir "$TEST_ROOT/03-sra" -w "$TEST_ROOT/work/sra" \
  -with-trace "$TEST_ROOT/03-sra/pipeline_info/execution_trace.tsv"
```

For a scheduled run, add `-c cluster.config` before `run` and use
`-profile "slurm,$RUNTIME"` with Apptainer or Singularity.

```bash
awk -F '\t' 'NR > 1 {print $5, $4}' "$TEST_ROOT/03-fastq/pipeline_info/execution_trace.tsv"
find "$TEST_ROOT/03-fastq" -name '*_contigs.fa' -o -name '*_contig2bin.tsv'
```

Check the sample IDs throughout the trace. An accession run also has a fetch
task. Use the [output reference](output.md) to verify coverage, quality and
catalogue files. Bin counts and catalogue size depend on the data and quality
thresholds. When a selected optional task has no valid input, inspect the
upstream output and trace before recording its validation status.

### Try one optional setting at a time

Use the paired-read command above. Give each check a different `--outdir`
and trace path. Keep the same work directory and add `-resume` to reuse
eligible tasks.

| What to test | Add to the command | What to check |
| --- | --- | --- |
| Grouped assembly | `--assembly_mode grouped` and a `group_id` column in the CSV | One group assembly per group and one mapping task per sample |
| Reference comparison | `--compare_references` | Both arms in the trace and tables under `v1_reference_comparison/` |
| Bacterial MAG quality | `--enable_gunc --gunc_db "$GUNC_DB"` | With a compatible GUNC database file and bins, check `v1_gunc/*_gunc_report.tsv` |
| Genome taxonomy | `--enable_gtdbtk --gtdbtk_db "$GTDBTK_DB"` | With a compatible extracted GTDB-Tk database and bins, check `v1_gtdbtk/*_gtdbtk_summary.tsv` |
| Bin refinement | `--enable_bin_refine` | With the CheckM2 database and input bins, inspect `v1_comebin/` and `v1_binette/` |

For more selections, use the [module catalogue](modules.md).

## 4. Eukaryotic MAG quality

Prepare the [EukCC database](usage.md#assess-eukaryotic-mag-quality-with-eukcc)
or use a compatible site-managed copy. Set `EUKCC_DB` to the extracted
directory holding `db_base/db_info.json`. Use the public reference yeast
assembly `GCF_000146045.2` as a positive control.

```bash
test -s "$EUKCC_DB/db_base/db_info.json"
mkdir -p "$TEST_ROOT/yeast"
curl -fLsS --retry 3 -o "$TEST_ROOT/yeast/yeast_R64.fna.gz" \
  https://ftp.ncbi.nlm.nih.gov/genomes/all/GCF/000/146/045/GCF_000146045.2_R64/GCF_000146045.2_R64_genomic.fna.gz

nextflow run ETao0202/MetaUQ -r "$REV" -profile "$RUNTIME" \
  --mode euk_quality --input "$TEST_ROOT/yeast" --eukcc_db "$EUKCC_DB" \
  --outdir "$TEST_ROOT/04-eukcc" -w "$TEST_ROOT/work/eukcc" \
  -with-trace "$TEST_ROOT/04-eukcc/pipeline_info/execution_trace.tsv"

cut -f1-3 "$TEST_ROOT/04-eukcc/euk_quality/yeast_R64_eukcc.tsv"
```

Record the database version and the reported completeness and contamination.
An `NA` is an unestimated value. A complete positive-control check needs
numeric estimates from the full database. See the
[verification record](verification.md) for current test coverage.

## 5. Grouped and optional workflow wiring

From the checkout made in check 2, run the grouped-assembly, reference
comparison and standalone input/output regression tests. They use stub
tasks and do not need databases or analysis containers.

```bash
mkdir -p "$TEST_ROOT/bin"
curl -fLsS --retry 3 https://github.com/askimed/nf-test/releases/download/v0.9.2/nf-test-0.9.2.tar.gz \
  | tar -xz -C "$TEST_ROOT/bin"
(
  cd "$TEST_ROOT/source"
  "$TEST_ROOT/bin/nf-test" test tests/group_membership.nf.test \
    tests/reference_comparison.nf.test tests/optional_analysis.nf.test
)
```

Expect 13 passing tests. To inspect the full-preset task graph, use the
following stub command. The accession strings identify test samples.

```bash
nextflow -c "$TEST_ROOT/source/tests/nextflow.config" run "$TEST_ROOT/source/main.nf" \
  -stub-run --mode v1_stack --tier full --sra ERR9190637,ERR9190638 \
  --dehoster hostile --cohort_summary --outdir "$TEST_ROOT/05-full-stub" \
  -w "$TEST_ROOT/work/full-stub" \
  -with-trace "$TEST_ROOT/05-full-stub/pipeline_info/execution_trace.tsv"

cut -f4-5 "$TEST_ROOT/05-full-stub/pipeline_info/execution_trace.tsv"
```

Expect 95 completed stub tasks with these inputs at the pinned revision.
Stub outputs check wiring and file contracts. For real optional stages,
choose a specific module and consult its [database and input requirements](modules.md).
Record a stage as tested when the trace shows it ran on real inputs and the
published output matches the expected data type.

## 6. Independent scoring tools

Run four controls covering assembly, binning, profiling and dereplication.
The first run downloads pinned images and small public reference data.

```bash
python3 "$TEST_ROOT/source/benchmark/public_controls/run.py" all \
  --runtime "$RUNTIME" --threads 2 --outdir "$TEST_ROOT/06-scoring"
cat "$TEST_ROOT/06-scoring/checks.tsv"
```

Expect 20 passing checks. Keep `run.json`, the scores and the Nextflow trace
in your test directory. The [benchmark guide](../benchmark/public_controls/README.md)
describes using the evaluators on workflow outputs with independent ground truth.

## Inspect a failure

| What you see | What to check |
| --- | --- |
| `apptainer: command not found` | Confirm the runtime in the shell launching Nextflow. On native macOS use Docker Desktop |
| Cannot connect to the Docker daemon | Start Docker Desktop or check local Docker access with `docker info` |
| Container or database download fails | Check network access to the host and free space in your cache and work directories |
| Slurm rejects submission | Check the local account, partition and resource limits |
| A workflow task fails | Use the task work directory printed by Nextflow and open `.command.err` |
| Expected stage is absent | Check the selected mode, optional flags, database paths and upstream outputs |

Save `nextflow -version`, the command, the revision and the failed task log with
your test notes. Before sharing logs, review them for local paths or sample IDs.
