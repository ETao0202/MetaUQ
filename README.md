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

## Run from one input

Set `METAUQ_DB_ROOT` to your prepared [database directory](docs/auto.md#database-directory).
From the current checkout, run all applicable automatic stages with:

```bash
nextflow run . -profile auto_full,apptainer --input reads/ --outdir results
```

Use `auto_full,slurm,apptainer` on Slurm, or `auto_full,docker` where Docker
is available. Supply a paired FASTQ directory, a public accession, HiFi or ONT
FASTQ with its platform headers, contigs with a BAM, or existing MAGs.
Add `--plan_only` to preview the route.
[Copy the command for your input](docs/commands.md#choose-your-input).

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

Run the tagged release's public fixture from a clean directory. Choose the
line for your container runtime.

```bash
nextflow run ETao0202/MetaUQ -r v1.1.1 -profile test,docker
nextflow run ETao0202/MetaUQ -r v1.1.1 -profile test,apptainer
```

The fixture uses bundled tables. Its summary is
`results_metauq_smoke/05_cohort_audit/cohort_evidence_summary.tsv`.
The [command guide](docs/commands.md) covers Singularity, setup bundles,
shorter analysis presets, and standalone commands. The
[tutorial](docs/tutorial.md#1-identify-your-computer-or-cluster) helps you
identify the runtime on your cluster.

[Releases](https://github.com/ETao0202/MetaUQ/releases) · [Report a problem](https://github.com/ETao0202/MetaUQ/issues/new/choose) · [Contribute](CONTRIBUTING.md) · [Cite MetaUQ](CITATION.cff)
