# MetaUQ

[![Latest release](https://img.shields.io/github/v/release/ETao0202/MetaUQ)](https://github.com/ETao0202/MetaUQ/releases/latest)
[![CI](https://github.com/ETao0202/MetaUQ/actions/workflows/metauq_ci.yml/badge.svg?branch=main)](https://github.com/ETao0202/MetaUQ/actions/workflows/metauq_ci.yml)
[![MIT license](https://img.shields.io/badge/license-MIT-blue.svg)](LICENSE)

MetaUQ is a Nextflow pipeline for shotgun metagenomics. It takes paired FASTQs
or public sequencing accessions and produces taxonomic profiles, contigs, genome
bins, quality scores and abundance tables. It can also assemble long reads,
bin an existing assembly and assess eukaryotic MAG quality in standalone runs.
Use it to compare how different reference catalogues assign the same reads.

[Quick start](#quick-start) · [Tutorial](docs/tutorial.md) · [Test it yourself](docs/self-test.md) · [Commands](docs/commands.md) · [Tools](docs/modules.md) · [Outputs](docs/output.md) · [Benchmarks](benchmark/public_controls/README.md)

## Workflow overview

![MetaUQ workflow showing core stages, bundled tools, optional modules and analysis outputs](docs/assets/metauq_architecture.svg)

[Download SVG](docs/assets/metauq_architecture.svg) · [Editable draw.io source](docs/assets/metauq_architecture.drawio)

## What MetaUQ does

- **Run a metagenome analysis.** Import paired reads, trim them, profile the
  sample, assemble contigs, bin genomes and quantify a non-redundant MAG catalogue.
- **Compare reference catalogues.** Map the same reads against the full and
  pruned references, then see where counts change. Add truth labels when
  you have them to score known-absent assignments and present-reference recall.
- **Check cohort inputs.** An optional manifest checks sample groups, abundance
  denominators, reference versions and subject overlap across cohort splits.
- **Add modules selectively.** Choose optional bin refinement, functional
  annotation, strain analysis or long-read assembly as needed.

## Software included

| Stage | Tools | What you get |
| --- | --- | --- |
| Input and read QC | SRA Toolkit, FastQC, fastp, MultiQC, optional minimap2 or Hostile | Paired reads and QC metrics |
| Taxonomic profiling and reference mapping | Sylph, CoverM, MetaUQ | Taxon abundances, genome coverage, read counts and reference comparisons |
| Assembly and binning | MEGAHIT, strobealign, SAMtools, SemiBin2 | Contig FASTAs, MAG FASTAs and contig-to-bin tables |
| Genome quality and quantification | CheckM2, skani, CoverM, geNomad | Completeness and contamination, a non-redundant MAG catalogue, abundance tables and contig classification summaries |
| Optional refinement and taxonomy | COMEBin, Binette, GUNC, GTDB-Tk | Refined bins, chimerism checks and taxonomic labels |
| Optional functional and pangenome analysis | DRAM, dbCAN, Bakta, Panaroo | Functional annotations and gene families |
| Optional strain and metabolic analysis | inStrain, MetaPhlAn 4, CarveMe, MICOM | Strain profiles and metabolic models |
| Optional contig annotation | Tiara, AMRFinderPlus, Macrel, MOB-suite, CheckV, iPHoP, MinCED, SpacePHARER | Contig, replicon and associated annotations |
| Long-read assembly | myloasm, Flye | Contig FASTAs and, in standalone myloasm mode, assembly graphs |
| Standalone binning | QuickBin | MAG FASTAs and contig-to-bin assignments from an assembly and aligned reads |
| Eukaryotic MAG quality | EukCC | Per-MAG completeness and contamination estimates |
| Research extensions | MetaCHIP, PhaseFinder | Selected research outputs |

The workflow source has 59 Nextflow process definitions and references 41
container images. The [tool catalogue](docs/modules.md) lists bundled and
conditional tools, activation flags and database requirements.
See [verification](docs/verification.md) for test coverage.

## Quick start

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
| PacBio HiFi or ONT R10.4 reads | [Assemble with myloasm](docs/usage.md#assemble-long-reads-with-myloasm) |
| An assembly FASTA and reads aligned to it | [Bin with QuickBin](docs/usage.md#bin-existing-contigs-with-quickbin) |
| A folder of microbial eukaryotic MAGs | [Assess genome quality with EukCC](docs/usage.md#assess-eukaryotic-mag-quality-with-eukcc) |
| Existing nf-core/mag files | [Read existing assembly outputs](docs/tutorial.md#5-read-existing-nf-coremag-outputs) |
| A real core run on an HPC cluster | [Submit with your site's Slurm settings](docs/tutorial.md#slurm-cluster) |

[Releases](https://github.com/ETao0202/MetaUQ/releases) · [Report a problem](https://github.com/ETao0202/MetaUQ/issues/new/choose) · [Contribute](CONTRIBUTING.md) · [Cite MetaUQ](CITATION.cff)
