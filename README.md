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

[Test on HPC](docs/hpc.md) · [Test each input type](docs/self-test.md#choose-a-test-by-input) · [Tutorial](docs/tutorial.md) · [Commands](docs/commands.md) · [Tools](docs/modules.md) · [Outputs](docs/output.md) · [Benchmarks](benchmark/public_controls/README.md)

| Start with | What MetaUQ connects |
| --- | --- |
| Paired FASTQs or a public accession | QC → single or grouped MEGAHIT assembly → per-sample mapping and binning → optional COMEBin and Binette refinement |
| HiFi or ONT FASTQs | Chopper → selected assembler → optional Racon → mapping → selected binner |
| An assembly with a matching BAM | QuickBin → genome quality and catalogue |
| A folder of MAG FASTAs | Genome quality → catalogue or eukaryotic assessment → selected annotation and bacterial GEMs |

Once a catalogue is ready, MetaUQ reuses its genome IDs for abundance,
taxonomy, annotation and community modelling. See [stage inputs and outputs](docs/commands.md#stages-in-the-full-preset).

## Run from a FASTQ or MAG directory

Set `METAUQ_DB_ROOT` to your prepared [database directory](docs/auto.md#database-directory).
Clone MetaUQ and pass the directory directly.

```bash
git clone https://github.com/ETao0202/MetaUQ.git
cd MetaUQ
./scripts/metauq plan reads/
./scripts/metauq run reads/
```

Use one pair per sample with names such as `S01_R1.fastq.gz` and
`S01_R2.fastq.gz`. For existing bins, pass `mags/` with one FASTA per MAG.
The launcher selects an available container runtime and uses Slurm when
`sbatch` is available. See the [input examples](docs/commands.md#choose-your-input)
for public accessions, long reads and assemblies with BAMs.
Use `./scripts/metauq core reads/` when you only need the recovery stages.
Adjust MAG dereplication with
[`--derep_ani` and `--derep_af`](docs/commands.md#set-ani-and-aligned-fraction).

## What MetaUQ does

- **Automatic analysis from reads to results.** The full preset connects short-
  or long-read assembly and binning to MAG quality, taxonomy, abundance,
  gene annotation, virome analysis, bacterial GEMs and community modelling.
  It also runs eukaryotic binning and compares full and pruned reference
  catalogues for paired short reads.
  [See which stages run for your input](docs/commands.md#stages-in-the-full-preset).
- **Additional workflows.** Choose grouped co-assembly, multi-binner
  refinement, additional long-read assemblers, strain profiling, pangenomics
  or DRAM pathway annotation. Start a stage with the reads, BAM, assembly
  or MAGs it needs.
  [Choose a workflow by the result you want](docs/commands.md#additional-workflows).
- **Compare and verify results.** Use known-truth controls to score
  assembly, binning or taxonomic profiles. Compare abundance from full and
  pruned references, validate sample definitions and inspect per-stage
  evidence for a cohort.
  [Benchmark controls](benchmark/public_controls/README.md) · [Reference comparison](docs/usage.md#6-compare-full-and-pruned-references).

## Software included

| Analysis | Tools | What you get |
| --- | --- | --- |
| [Import and clean reads](docs/modules.md#import-and-clean-reads) | SRA Toolkit, FastQC, fastp, MultiQC, Chopper, minimap2, Hostile | Paired FASTQs, quality metrics and host filtering |
| [Assemble and align](docs/modules.md#assemble-contigs-and-align-reads) | MEGAHIT, myloasm, Flye, metaMDBG, hifiasm-meta, Racon, strobealign, SAMtools | Short- or long-read contigs, polished contigs, graphs and BAMs |
| [Build and refine bins](docs/modules.md#build-and-refine-mag-bins) | SemiBin2, QuickBin, LorBin, REMAG, COMEBin, Binette | MAG FASTAs, contig membership and refined bins |
| [Assess and classify genomes](docs/modules.md#assess-and-classify-genomes) | CheckM2, GUNC, GTDB-Tk, skani, Tiara, EukCC | Quality scores, taxonomic labels, catalogue representatives and eukaryotic MAG estimates |
| [Profile abundance and strain variation](docs/modules.md#measure-abundance-and-strain-variation) | Sylph, CoverM, MetaPhlAn 4, inStrain | Taxonomic profiles, mapping counts, coverage and variation |
| [Annotate genes and model metabolism](docs/modules.md#annotate-genes-and-model-metabolism) | DRAM, dbCAN, Bakta, MetaEuk, eggNOG-mapper, KofamScan, Panaroo, CarveMe, MICOM, MetaCHIP | Gene functions, pangenomes, metabolic simulations and comparative genomics |
| [Annotate contig and replicon evidence](docs/modules.md#annotate-contig-and-replicon-evidence) | geNomad, CheckV, iPHoP, MinCED, SpacePHARER, MOB-suite, AMRFinderPlus, Macrel | Specialized sequence annotation and evidence summaries |

MetaUQ wraps **49 third-party tools** in 82 Nextflow processes. The workflow references
49 pinned registry images plus a separately built LorBin image.
See the [tool catalogue](docs/modules.md) for inputs, outputs, selection and
database requirements for each group.

## Quick start

Run the public fixture from a clean directory. Choose the
line for your container runtime.

```bash
nextflow run ETao0202/MetaUQ -r main -latest -profile test,docker
nextflow run ETao0202/MetaUQ -r main -latest -profile test,apptainer
```

The fixture uses bundled tables. Its summary is
`results_metauq_smoke/05_cohort_audit/cohort_evidence_summary.tsv`.
The [command guide](docs/commands.md) covers Singularity, setup bundles,
shorter analysis presets, and standalone commands. The
[tutorial](docs/tutorial.md#1-identify-your-computer-or-cluster) helps you
identify the runtime on your cluster.

[Releases](https://github.com/ETao0202/MetaUQ/releases) · [Report a problem](https://github.com/ETao0202/MetaUQ/issues/new/choose) · [Contribute](CONTRIBUTING.md) · [Cite MetaUQ](CITATION.cff)
