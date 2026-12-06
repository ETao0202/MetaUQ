# MetaUQ

A Nextflow pipeline for shotgun metagenomics from short reads, long reads, contigs or genome bins.

## Workflow overview

![MetaUQ workflow showing short-read profiling and MAG recovery, long-read assembly and binning, standalone inputs, and tools by analysis goal](docs/assets/metauq_workflow.svg)

[Download SVG](docs/assets/metauq_workflow.svg) · [Editable draw.io source](docs/assets/metauq_workflow.drawio) · [Tool inputs, outputs and databases](docs/modules.md)

For long-read assembly with paired short-read profiling and binning, see the
[combined input workflow](docs/usage.md#3-long-read-assembly-with-paired-short-read-evidence).

[![Latest release](https://img.shields.io/github/v/release/ETao0202/MetaUQ)](https://github.com/ETao0202/MetaUQ/releases/latest)
[![CI](https://github.com/ETao0202/MetaUQ/actions/workflows/metauq_ci.yml/badge.svg?branch=main)](https://github.com/ETao0202/MetaUQ/actions/workflows/metauq_ci.yml)
[![MIT license](https://img.shields.io/badge/license-MIT-blue.svg)](LICENSE)

[One-input analysis](docs/auto.md) · [Quick start](#quick-start) · [Tutorial](docs/tutorial.md) · [Test it yourself](docs/self-test.md) · [Commands](docs/commands.md) · [Tools](docs/modules.md) · [Outputs](docs/output.md) · [Benchmarks](benchmark/public_controls/README.md)

## Automatic analysis

```bash
nextflow run . -profile apptainer --mode auto --input reads/
```

After the one-time [database setup](docs/auto.md#database-directory), give MetaUQ paired reads, a public run accession, long reads, an existing assembly plus BAM, or genome FASTAs. A single run recovers and dereplicates MAGs, measures their abundance, and passes the same representatives to annotation and GEM reconstruction. Choose taxonomy, chimerism checks, eukaryotic binning, virome, reference comparison or community modeling with `--auto_analyses`. [Input templates and route guide](docs/auto.md)

## What MetaUQ does

- **Run a metagenome analysis.** Import paired reads, trim them, profile the
  sample, assemble contigs, bin genomes and quantify a non-redundant MAG catalogue.
- **Compare reference catalogues.** Map the same reads against the full and
  pruned references, then see where counts change. Add truth labels when
  you have them to score known-absent assignments and present-reference recall.
- **Check cohort inputs.** An optional manifest checks sample groups, abundance
  denominators, reference versions and subject overlap across cohort splits.
- **Choose an analysis by input and goal.** Assemble long reads, bin an
  existing assembly, assess eukaryotic MAGs or compare gene content.

## Software included

| Analysis | Tools | What you get |
| --- | --- | --- |
| [Import and clean reads](docs/modules.md#import-and-clean-reads) | SRA Toolkit, FastQC, fastp, MultiQC, Chopper, minimap2, Hostile | Paired FASTQs, quality metrics and host filtering |
| [Assemble and align](docs/modules.md#assemble-contigs-and-align-reads) | MEGAHIT, myloasm, Flye, metaMDBG, hifiasm-meta, strobealign, SAMtools | Short- or long-read contigs, assembly graphs and BAMs |
| [Build and refine bins](docs/modules.md#build-and-refine-mag-bins) | SemiBin2, QuickBin, LorBin, REMAG, COMEBin, Binette | MAG FASTAs, contig membership and refined bins |
| [Assess and classify genomes](docs/modules.md#assess-and-classify-genomes) | CheckM2, GUNC, GTDB-Tk, skani, Tiara, EukCC | Quality scores, taxonomic labels, catalogue representatives and eukaryotic MAG estimates |
| [Profile abundance and strain variation](docs/modules.md#measure-abundance-and-strain-variation) | Sylph, CoverM, MetaPhlAn 4, inStrain | Taxonomic profiles, mapping counts, coverage and variation |
| [Annotate genes and model metabolism](docs/modules.md#annotate-genes-and-model-metabolism) | DRAM, dbCAN, Bakta, MetaEuk, eggNOG-mapper, KofamScan, Panaroo, CarveMe, MICOM, MetaCHIP | Gene functions, pangenomes, metabolic simulations and comparative genomics |
| [Annotate contig and replicon evidence](docs/modules.md#annotate-contig-and-replicon-evidence) | geNomad, CheckV, iPHoP, MinCED, SpacePHARER, MOB-suite, AMRFinderPlus, Macrel | Specialized sequence annotation and evidence summaries |

MetaUQ wraps **48 third-party tools** in 80 Nextflow processes. The workflow references
47 pinned registry images plus a separately built LorBin image.
See the [tool catalogue](docs/modules.md) for inputs, outputs, selection and
database requirements for each group.

## Quick start

Print the workflow modes and long-read choices from your terminal.

```bash
nextflow run ETao0202/MetaUQ -r main -latest --help
nextflow run ETao0202/MetaUQ -r main -latest --list_longread_presets
```

Use the setup command to download the fixed workflow and prepare the
bundle you want. With Docker Desktop running on a Mac, this prepares the
fixture image and runs a quick test:

```bash
curl -fsSLo metauq-setup.sh https://raw.githubusercontent.com/ETao0202/MetaUQ/setup-v1.1.1/scripts/metauq_setup.sh && bash metauq-setup.sh --bundle smoke --runtime docker --test
```

For Linux x86-64 with Apptainer, this prepares the core images and databases:

```bash
curl -fsSLo metauq-setup.sh https://raw.githubusercontent.com/ETao0202/MetaUQ/setup-v1.1.1/scripts/metauq_setup.sh && bash metauq-setup.sh --bundle core --runtime apptainer
```

The [command reference](docs/commands.md) shows how to prepare the pinned
release's full image bundle, split image and database preparation into separate
steps, or reuse an HPC cache.

### Run the public fixture directly

Start with the [environment check](docs/tutorial.md#1-identify-your-computer-or-cluster).
The fixture needs Nextflow and one supported container runtime. It downloads
no reference databases and does not require cloning the repository.

| Where you are running | Pick this path |
| --- | --- |
| Your Mac with Docker Desktop | [Mac quick start](docs/tutorial.md#mac-or-linux-with-docker) |
| A Linux server with Docker | [Docker quick start](docs/tutorial.md#mac-or-linux-with-docker) |
| An HPC login shell with Apptainer or Singularity | [HPC and Slurm quick start](docs/tutorial.md#linux-or-hpc-with-apptainer-or-singularity) |
| You do not know which software your cluster provides | [Check the cluster](docs/tutorial.md#1-identify-your-computer-or-cluster) |

On Mac with Docker Desktop running, or on a Linux workstation with Docker:

```bash
nextflow run ETao0202/MetaUQ -r v1.1.1 -profile test,docker
```

On Linux with Apptainer available in the current shell:

```bash
nextflow run ETao0202/MetaUQ -r v1.1.1 -profile test,apptainer
```

Run from a fresh working directory. After the test, look for
`results_metauq_smoke/05_cohort_audit/cohort_evidence_summary.tsv`.
The fixture contains two sample IDs, `S01_gut` and `S02_lowbio`.

The [self-test guide](docs/self-test.md) walks through the fixture, resume,
real assembly and binning, optional-stage wiring, and independent scoring.

## Run your data

| Start with | Follow this path |
| --- | --- |
| Two FASTQ files per sample | [Create a sample sheet](docs/tutorial.md#paired-fastqs) |
| Public paired SRA or ENA accessions | [Choose the accession input](docs/tutorial.md#public-paired-sraena-runs) |
| PacBio HiFi or ONT R10.4 reads | [Choose a long-read assembler or assembly-and-binning preset](docs/usage.md#assemble-long-reads-with-myloasm) |
| An assembly FASTA and reads aligned to it | [Bin with QuickBin](docs/usage.md#bin-existing-contigs-with-quickbin) |
| A folder of microbial eukaryotic MAGs | [Assess genome quality with EukCC](docs/usage.md#assess-eukaryotic-mag-quality-with-eukcc) |
| Existing nf-core/mag files | [Read existing assembly outputs](docs/tutorial.md#5-read-existing-nf-coremag-outputs) |
| A real core run on an HPC cluster | [Submit with your site's Slurm settings](docs/tutorial.md#slurm-cluster) |

[Releases](https://github.com/ETao0202/MetaUQ/releases) · [Report a problem](https://github.com/ETao0202/MetaUQ/issues/new/choose) · [Contribute](CONTRIBUTING.md) · [Cite MetaUQ](CITATION.cff)
