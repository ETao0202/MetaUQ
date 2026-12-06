# MetaUQ commands

| What you want | Start here |
| --- | --- |
| Test the installation in minutes | [Run the public fixture](#run-the-public-fixture) |
| Run all applicable automatic analyses | [Run everything with one command](#run-everything-with-one-command) |
| Start from a particular kind of input | [Choose your input](#choose-your-input) |
| Run a smaller set of analyses | [Choose what runs](#choose-what-runs) |
| Run a standalone stage or score a benchmark | [Standalone commands](#standalone-commands) |

The study commands use a checkout of MetaUQ. Run them from that checkout.
The launcher selects Apptainer, Singularity or Docker from your environment.
It selects Slurm when `sbatch` is available. The full database-backed workflow
is intended for Linux x86-64. The public fixture also supports Mac with Docker.

```bash
./scripts/metauq test
./scripts/metauq plan reads/
./scripts/metauq run reads/
```

Use `METAUQ_RUNTIME` or `METAUQ_EXECUTOR` to make the choice explicit. For a
cluster that requires a local Nextflow configuration, set
`METAUQ_SITE_CONFIG=/path/to/cluster.config` before running. Add `-resume` or
`--outdir NAME` after the input when needed.

| Where you run | Nextflow profile |
| --- | --- |
| Mac with Docker Desktop or Linux with Docker | `docker` |
| Linux with Apptainer | `apptainer` |
| Linux with Singularity | `singularity` |
| Slurm with Apptainer | `slurm,apptainer` |
| Slurm with Singularity | `slurm,singularity` |

## Run the public fixture

From a clean directory, run one of these against the tagged release:

```bash
nextflow run ETao0202/MetaUQ -r v1.1.1 -profile test,docker
nextflow run ETao0202/MetaUQ -r v1.1.1 -profile test,apptainer
nextflow run ETao0202/MetaUQ -r v1.1.1 -profile test,singularity
```

The fixture uses bundled tables and downloads the MetaUQ image. The
[acceptance guide](self-test.md) covers expected outputs and real-read tests.
To check changes in your current checkout, replace the repository and release
arguments with `.`.

## Run everything with one command

Set the shared database directory once for your shell. Put the study's MICOM
medium in that directory as `micom_medium.tsv`, with columns `reaction` and
`flux`. The [database layout](auto.md#database-directory) lists the remaining
entries and where to provide your reference catalogue.

```bash
export METAUQ_DB_ROOT=/path/to/metauq-databases
```

Then run the full automatic preset on your input.

```bash
./scripts/metauq run reads/
```

The output defaults to `results_metauq/`. To set the profile yourself on
Slurm, use the direct command with your
[site configuration](tutorial.md#slurm-cluster).

```bash
nextflow -c cluster.config run . -profile auto_full,slurm,apptainer --input reads/ --outdir results
```

Use `--micom_medium path.tsv` to override the shared medium for one study. Use `-resume` from the same launch
directory to reuse completed work.

`auto_full` enables the applicable standard stages, selected by input:
QC, assembly, binning, MAG quality and abundance, annotation, GEMs, taxonomy,
chimerism, eukaryotic binning, virome, reference comparison and MICOM. It also
enables dbCAN, eggNOG-mapper and KofamScan on bacterial MAGs.

MetaUQ pairs standard R1/R2 names and recognizes PacBio CCS and ONT FASTQ
headers. It can also route a directory with one contig FASTA and one matching
BAM to binning. A MAG directory starts at genome quality and annotation.
Reference comparison runs for paired short reads. Long reads use the
selected long-read binner.

Preview the identified input types and planned analyses before launching:

```bash
./scripts/metauq plan reads/
```

The preview reads input metadata and prints a table in the terminal.
Database checks run when you launch the analysis.

## Choose your input

Keep one R1/R2 pair per sample in a reads directory.

```text
reads/
  S01_R1.fastq.gz
  S01_R2.fastq.gz
  S02_R1.fastq.gz
  S02_R2.fastq.gz
```

| Starting data | Command from the checkout |
| --- | --- |
| Directory of paired FASTQs | `./scripts/metauq run reads/` |
| Selected pairs in a directory | `./scripts/metauq run 'reads/*_R{1,2}.fastq.gz'` |
| One subdirectory per sample, with sample IDs in FASTQ names | `./scripts/metauq run 'reads/*/*_R{1,2}.fastq.gz'` |
| One public paired sequencing run | `./scripts/metauq run DRR466876` |
| PacBio HiFi reads | `./scripts/metauq run hifi.fastq.gz --read_type hifi` |
| Oxford Nanopore reads | `./scripts/metauq run ont.fastq.gz --read_type ont` |
| One contig FASTA and its matching BAM in a directory | `./scripts/metauq run assembly/` |
| Explicit contig and BAM paths | `./scripts/metauq run contigs.fa --bam aligned.bam` |
| One FASTA per existing MAG | `./scripts/metauq run mags/` |
| Known fungal MAGs | `./scripts/metauq run fungal_mags/ --auto_domain fungi` |
| A mixture of input types or nonstandard filenames | `./scripts/metauq run samples.csv` using the [sample sheet templates](auto.md#choose-the-input-you-have) |

Replace `run` with `plan` to see the recognized samples and analysis routes.
A directory matches files at its top level. Use a quoted pattern for
subdirectories with filenames such as `S01_R1.fastq.gz`. If the sample name
appears only in the subdirectory name, use the
[paired-read CSV template](../examples/auto/short-reads.csv).
Keep raw reads, MAGs and assemblies in separate input directories. Each
FASTA in a directory of FASTAs is treated as an existing genome, so supply
an unbinned assembly with its BAM.

For several public paired runs, use the [Nextflow accession-list option](auto.md#choose-the-input-you-have).

## Choose what runs

For standard recovery, annotation and bacterial GEMs:

```bash
nextflow run . -profile apptainer --mode auto --input reads/ --outdir results
```

Add `--auto_analyses none` for the core stages only, or specify a
comma-separated list for the analyses you want.

| What you want | Argument |
| --- | --- |
| Gene annotation and bacterial GEMs | `--auto_analyses annotation,gem` |
| MAG taxonomy and chimerism | `--auto_analyses taxonomy,chimera` |
| Eukaryotic binning and annotation | `--auto_analyses euk_binning,annotation` |
| Add virome analysis | Include `virome` in `--auto_analyses` |
| Compare the full and pruned references | Include `compare` in `--auto_analyses` |
| Simulate community metabolism | Include `community` in `--auto_analyses` to enable GEMs and MICOM |
| Add bacterial functional annotations | `--auto_mag_plugins cazy,eggnog,kofam` or a subset |
| Use a different long-read binner | `--auto_lr_binner semibin2` or `--auto_lr_binner lorbin` with the [LorBin image](auto.md#choose-a-long-read-binner) |
| Find outputs and skip reasons | Open `results/auto/status.tsv` and the [output guide](auto.md#find-the-results) |
| Resume a previously started analysis | Add `-resume` and keep its work directory |

See the [tool catalogue](modules.md) for each tool's purpose, database,
and other flags.

## Standalone commands

Use these when you want just one stage or an existing workflow entry point.

```bash
nextflow run . --help
nextflow run . --list_longread_presets
```

| Stage | Command from the checkout |
| --- | --- |
| Assemble and bin HiFi from a CSV | `nextflow run . -profile apptainer --mode longread_assembly --lr_preset hifi-bins --input longreads.csv` |
| Assemble and bin ONT from a CSV | `nextflow run . -profile apptainer --mode longread_assembly --lr_preset ont-bins --input longreads.csv` |
| Bin an existing assembly with QuickBin | `nextflow run . -profile apptainer --mode contig_binning --input contigs.fa --bam aligned.bam` |
| Assess eukaryotic MAGs with EukCC | `nextflow run . -profile apptainer --mode euk_quality --input fungal_mags/ --eukcc_db /path/to/eukcc_db` |
| Read an existing nf-core/mag output directory | `nextflow run . -profile apptainer --mode plugin_only --input nfcore_results/` |
| Run the release's original short-read workflow | `nextflow run . -profile apptainer -params-file core.yml --input samplesheet.csv` |

The [short-read tutorial](tutorial.md#4-run-the-short-read-core) shows how to
create `core.yml`. The [usage guide](usage.md) covers cohort manifests,
paired short-plus-long input, individual `metauq` CLI commands and
advanced reference options. After installing the Python package, run
`metauq --help` or `metauq doctor --help`.

## Prepare the released installation

For the tagged release, download the setup script once.

```bash
curl -fsSLo metauq-setup.sh https://raw.githubusercontent.com/ETao0202/MetaUQ/setup-v1.1.1/scripts/metauq_setup.sh
```

| Setup action | Command |
| --- | --- |
| Prepare and test the fixture on a Mac with Docker Desktop | `bash metauq-setup.sh --bundle smoke --runtime docker --test` |
| Prepare core images and core databases on Linux | `bash metauq-setup.sh --bundle core --runtime apptainer` |
| Preview the full release image list | `bash metauq-setup.sh --bundle full --phase images --list` |
| Download the full release image bundle | `bash metauq-setup.sh --bundle full --phase images --runtime apptainer` |
| Download the core databases only | `bash metauq-setup.sh --bundle core --phase databases --runtime apptainer` |

The installer prepares the published release's core databases. Optional
references for `auto_full` follow the [database layout](auto.md#database-directory).
Add `--cache-dir`, `--db-dir` or `--directory` to use shared storage. Rerun the
same setup command after an interrupted download.

## Run from the prepared installation

```bash
nextflow -c ./metauq-setup/containers.config run ./metauq-setup/source-v1.1.1 -profile test,apptainer
```

Run the [tagged release's short-read core](tutorial.md#4-run-the-short-read-core)
using that source path and the prepared `core-databases.yml` as a starting
point for `core.yml`.

## Check the evaluation tools

```bash
python3 benchmark/public_controls/run.py all --runtime apptainer --outdir benchmark-controls
```

The [benchmark guide](../benchmark/public_controls/README.md#score-your-own-binning-runs)
also shows how to score multiple actual binners against a single truth set.
