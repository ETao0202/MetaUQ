# MetaVerity commands

| What you want | Start here |
| --- | --- |
| Test the installation in minutes | [Run the public fixture](#run-the-public-fixture) |
| Run all applicable automatic analyses | [Run everything with one command](#run-everything-with-one-command) |
| See what the full preset runs | [Stages in the full preset](#stages-in-the-full-preset) |
| Set the MAG clustering threshold | [Set ANI and aligned fraction](#set-ani-and-aligned-fraction) |
| Start from a particular kind of input | [Choose your input](#choose-your-input) |
| Run a smaller set of analyses | [Choose what runs](#choose-what-runs) |
| Refine bins, assemble as a group, profile strains or build a pangenome | [Additional workflows](#additional-workflows) |
| Run a standalone stage or score a benchmark | [Standalone commands](#standalone-commands) |

The study commands use a checkout of MetaUQ. Run them from that checkout.
The launcher selects Apptainer, Singularity or Docker from your environment.
It selects Slurm when `sbatch` is available. The full database-backed workflow
is intended for Linux x86-64. The public fixture also supports Mac with Docker.

```bash
./scripts/metaverity test
./scripts/metaverity plan reads/
./scripts/metaverity core reads/
./scripts/metaverity run reads/
```

Use `METAVERITY_RUNTIME` or `METAVERITY_EXECUTOR` to make the choice explicit. For a
cluster that requires a local Nextflow configuration, set
`METAVERITY_SITE_CONFIG=/path/to/cluster.config` before running. Add `-resume` or
`--outdir NAME` after the input when needed.

| Where you run | Nextflow profile |
| --- | --- |
| Mac with Docker Desktop or Linux with Docker | `docker` |
| Linux with Apptainer | `apptainer` |
| Linux with Singularity | `singularity` |
| Slurm with Apptainer | `slurm,apptainer` |
| Slurm with Singularity | `slurm,singularity` |

## Run the public fixture

From a clean directory, run the current workflow with your container runtime.

```bash
nextflow run ETao0202/MetaUQ -r main -latest -profile test,docker
nextflow run ETao0202/MetaUQ -r main -latest -profile test,apptainer
nextflow run ETao0202/MetaUQ -r main -latest -profile test,singularity
```

The fixture uses bundled tables and downloads the MetaVerity image. The
[acceptance guide](self-test.md) covers expected outputs and real-read tests.
To check changes in your current checkout, replace the repository and release
arguments with `.`.

## Run everything with one command

Set the shared database directory once for your shell. Put the study's MICOM
medium in that directory as `micom_medium.tsv`, with columns `reaction` and
`flux`. The [database layout](auto.md#database-directory) lists the remaining
entries and where to provide your reference catalogue.

```bash
export METAVERITY_DB_ROOT=/path/to/metauq-databases
```

Then run the full automatic preset on your input.

```bash
./scripts/metaverity run reads/
```

The output defaults to `results_metauq/`. To set the profile yourself on
Slurm, use the direct command with your
[site configuration](tutorial.md#slurm-cluster).

```bash
nextflow -c cluster.config run . -profile auto_full,slurm,apptainer --input reads/ --outdir results
```

Use `--micom_medium path.tsv` to override the shared medium for one study. Use `-resume` from the same launch
directory to reuse completed work.

Preview the identified input types and planned analyses before launching:

```bash
./scripts/metaverity plan reads/
```

The preview reads input metadata and prints a table in the terminal.
Database checks run when you launch the analysis.

## Stages in the full preset

`./scripts/metaverity run` selects `auto_full`. The workflow hands each stage's
files to the next stage using sample or MAG IDs. A single input can feed
several analyses when the required data and databases are available.

| Result | Tools | When it runs |
| --- | --- | --- |
| Short-read QC and preprocessing | SRA Toolkit, FastQC, fastp, MultiQC, optional host filtering | Paired reads or accession. QC archives, JSON and aggregate data tables are published. |
| Short-read contigs, alignments and bins | MEGAHIT, strobealign, SAMtools, SemiBin2, optional COMEBin and Binette | Paired short reads, with individual or shared assemblies |
| Long-read contigs, alignments and bins | Chopper → selected assembler → optional Racon → minimap2 and SAMtools → QuickBin, SemiBin2 or LorBin | HiFi or ONT reads. QuickBin is the default binner. |
| Bins from a previous assembly | QuickBin | One contig FASTA and its matching BAM |
| Eukaryotic bins and quality estimates | REMAG, Tiara, EukCC | REMAG uses contigs and alignments for eukaryotic recovery. Tiara helps route genome bins of unknown domain. EukCC assesses eukaryotic bins, including supplied fungal MAGs. |
| Nonredundant MAG catalogue, taxonomy and chimerism | CheckM2, skani, GTDB-Tk, GUNC | Bacterial and archaeal MAGs. Bins that pass CheckM2 enter the catalogue. |
| MAG coverage and abundance | CoverM | Short or long reads with a nonempty MAG catalogue |
| Bacterial gene functions and genome-scale models | Bakta, eggNOG-mapper, dbCAN, KofamScan, CarveMe | Bacterial catalogue representatives. The annotation branches use the proteins predicted by Bakta. CarveMe builds one model per MAG. |
| Eukaryotic gene prediction and function | MetaEuk, eggNOG-mapper | Eukaryotic MAGs with a protein reference. Functional annotation also needs the eggNOG databases. |
| Viral and plasmid candidates, plus viral quality estimates | geNomad, CheckV | Eligible contigs from reads or an existing assembly with BAM. CheckV runs when there are viral candidates. |
| Full and pruned reference comparison | Sylph, CoverM | Paired short reads and a reference catalogue. The same reads are mapped to both reference sets. |
| Community growth and exchange predictions | MICOM | Read-based MAG abundance, matching CarveMe models and a study medium |

Use the [output guide](auto.md#find-the-results) to locate the FASTA, BAM,
TSV and model files for each stage.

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
| Directory of paired FASTQs | `./scripts/metaverity run reads/` |
| Selected pairs in a directory | `./scripts/metaverity run 'reads/*_R{1,2}.fastq.gz'` |
| One subdirectory per sample, with sample IDs in FASTQ names | `./scripts/metaverity run 'reads/*/*_R{1,2}.fastq.gz'` |
| One public paired sequencing run | `./scripts/metaverity run DRR466876` |
| PacBio HiFi reads | `./scripts/metaverity run hifi.fastq.gz --read_type hifi` |
| Oxford Nanopore reads | `./scripts/metaverity run ont.fastq.gz --read_type ont` |
| One contig FASTA and its matching BAM in a directory | `./scripts/metaverity run assembly/` |
| Explicit contig and BAM paths | `./scripts/metaverity run contigs.fa --bam aligned.bam` |
| One FASTA per existing MAG | `./scripts/metaverity run mags/` |
| Known fungal MAGs | `./scripts/metaverity run fungal_mags/ --auto_domain fungi` |
| A mixture of input types or nonstandard filenames | `./scripts/metaverity run samples.csv` using the [sample sheet templates](auto.md#choose-the-input-you-have) |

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

Use `./scripts/metaverity core reads/` for recovery, genome quality and MAG
abundance with fewer databases. See the [database layout](auto.md#database-directory)
for CheckM2 and EukCC. Use `--auto_domain bacteria` for inputs of known bacterial origin.

For standard recovery, annotation and bacterial GEMs:

```bash
nextflow run . -profile apptainer --mode auto --input reads/ --outdir results
```

Add `--auto_analyses none` for the core stages only, or specify a
comma-separated list for the analyses you want.

| What you want | Argument |
| --- | --- |
| Gene annotation and bacterial GEMs | `--auto_analyses annotation,gem` |
| Run COMEBin and Binette on the same short-read assembly | `./scripts/metaverity run reads/ --enable_bin_refine` |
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

## Set ANI and aligned fraction

MetaVerity uses skani for MAG similarity. Set either cutoff as a percentage with
`--derep_ani` or `--derep_af`. The defaults are 95 and 50, respectively.
These examples use two different choices and output directories.

```bash
./scripts/metaverity run reads/ --derep_ani 99.9 --derep_af 80 --outdir catalogue-99.9
./scripts/metaverity core mags/ --derep_ani 99.2 --derep_af 70 --outdir catalogue-99.2
```

An edge requires ANI at or above the chosen cutoff and sufficient AF on at
least one genome. Clusters are connected components of those edges.
See `v1_nrmag_catalog/nrmag_clusters.tsv` for membership and
`v1_nrmag_catalog/nrmag_derep.verified.json` for the thresholds used.

## Additional workflows

For analyses in the short-read stack, start with the command that uses
[`core.yml` and paired inputs](tutorial.md#4-run-the-short-read-core), then
add the corresponding flags. The tool catalogue lists the database requirements.

| Result | Tools | Entry point |
| --- | --- | --- |
| One assembly per group or cohort | MEGAHIT | Use `./scripts/metaverity core grouped.csv --assembly_mode grouped` with a `group_id` column, or `./scripts/metaverity core reads/ --assembly_mode coassembly` for one shared assembly. Each sample is mapped against its assembly. |
| Refined MAGs from two binners | SemiBin2, COMEBin, Binette | `--enable_bin_refine` in the automatic or short-read stack, with the CheckM2 database |
| Alternative long-read assemblies and polishing | myloasm, hifiasm-meta, Flye, metaMDBG, Racon | [Choose an assembler and polisher](auto.md#choose-a-long-read-assembler-and-polisher) |
| Long-read assembly with paired short-read profiling and binning | Flye, Sylph, CoverM, SemiBin2 | [Combined short- and long-read inputs](usage.md#3-long-read-assembly-with-paired-short-read-evidence) |
| A marker-based community profile or strain-level evidence | MetaPhlAn 4, inStrain | `--enable_metaphlan4` or `--enable_strains` |
| Pathway summaries and gene families across related genomes | DRAM, Bakta, Panaroo | `--enable_dram` or `--enable_pangenome` |
| Additional contig, genome and comparative annotations | See the tool and input for each analysis | [Contig and replicon tools](modules.md#annotate-contig-and-replicon-evidence) · [Comparative and metabolic tools](modules.md#annotate-genes-and-model-metabolism) |
| Scores against known truth | MetaQUAST, AMBER, OPAL and catalogue comparisons | [Public benchmark controls](../benchmark/public_controls/README.md) |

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
paired short-plus-long input, individual `metaverity` CLI commands and
advanced reference options. After installing the Python package, run
`metaverity --help` or `metaverity doctor --help`.

## Prepare the released installation

For the tagged release, download the setup script once.

```bash
curl -fsSLo metauq-setup.sh https://raw.githubusercontent.com/ETao0202/MetaUQ/setup-v1.1.1/scripts/metaverity_setup.sh
```

| Setup action | Command |
| --- | --- |
| Prepare and test the fixture on a Mac with Docker Desktop | `bash metauq-setup.sh --bundle smoke --runtime docker --test` |
| Prepare core images and core databases on Linux | `bash metauq-setup.sh --bundle core --runtime apptainer` |
| Preview the full release image list | `bash metauq-setup.sh --bundle full --phase images --list` |
| Download the full release image bundle | `bash metauq-setup.sh --bundle full --phase images --runtime apptainer` |
| Download the core databases only | `bash metauq-setup.sh --bundle core --phase databases --runtime apptainer` |

The installer prepares the published release's core databases. When run from
a checkout, the full bundle uses its pinned registry images. Build
[LorBin separately](auto.md#choose-a-long-read-binner) if you select it.
Optional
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
