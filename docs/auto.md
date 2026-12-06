# Automatic analysis from one input

Point MetaUQ to a directory of paired FASTQs and it will match the R1/R2 files,
trim and assemble the reads, bin the contigs, assess the genomes and quantify a
nonredundant MAG catalogue. Annotation and bacterial genome-scale metabolic
models (GEMs) use the same catalogue representatives.

## Start from paired reads

From the MetaUQ checkout, check your runtime and point to your database directory.

```bash
nextflow -version
apptainer --version
export METAUQ_DB_ROOT=/path/to/metauq-databases
```

For files such as `reads/sample_R1.fastq.gz` and `reads/sample_R2.fastq.gz`, run:

```bash
nextflow run . -profile apptainer --mode auto \
  --input reads/ --outdir results
```

The workflow also matches names ending in `_1` and `_2` or `_R1_001` and
`_R2_001`. Use a quoted glob such as `'reads/*_R{1,2}.fastq.gz'` to select
part of a directory. A directory input reads files at its top level. Each
sample must resolve to one paired set.

On a Docker workstation select `-profile docker`. On Slurm select
`-profile slurm,apptainer` and add `-c site.config` if your cluster requires
an account, partition or other submit options. The
[environment guide](tutorial.md#1-identify-your-computer-or-cluster) covers
runtime selection. Append `-resume` to retry in the same run directory.

## Choose the input you have

| Input | Supply | Route |
| --- | --- | --- |
| Paired short reads | `--input reads/`, a quoted glob or a [CSV](../examples/auto/short-reads.csv) with `sample_id,fastq_1,fastq_2` | fastp → MEGAHIT → strobealign and SAMtools → SemiBin2 |
| Public paired reads | `--sra DRR466876`, comma-separated run accessions or `--sra_list runs.txt` with one accession per line | SRA Toolkit downloads the paired reads and sends them through the short-read route |
| PacBio HiFi or ONT | `--input reads.fastq.gz` with platform headers. Use `--read_type hifi` or `ont` for renamed headers. A [CSV](../examples/auto/long-reads.csv) can specify the platform per sample. | Chopper → metaMDBG (HiFi) or Flye (ONT) → minimap2 and SAMtools → QuickBin, SemiBin2 or LorBin |
| Existing assembly and alignment | `--input assembly/` with one contig FASTA and one BAM, or `--input contigs.fa --bam aligned.bam`. For multiple pairs use a [CSV](../examples/auto/contigs-bam.csv). | QuickBin checks that the BAM references match the FASTA and generates bins |
| Existing genomes or MAGs | `--input genome.fna.gz`, `--input mags/` or a [CSV](../examples/auto/genomes.csv) with `sample_id,genome,domain` | Each FASTA can contain multiple contigs from one genome. To bin a whole assembly, supply its contig FASTA with the matching BAM. |
| Different inputs in one run | [Mixed CSV](../examples/auto/mixed.csv), with one input type per row | Each sample follows its own route in the same run |

FASTQ and FASTA inputs can be gzip-compressed. Relative paths in a CSV
are resolved from the sample sheet's directory. An accession can also be
supplied as `--input DRR466876`.

### Assemble paired samples together

Use `--assembly_mode coassembly` for one MEGAHIT assembly for the entire
paired-read input. For one assembly per group, create a CSV with `group_id`.

```csv
sample_id,group_id,fastq_1,fastq_2
S01,groupA,reads/S01_R1.fastq.gz,reads/S01_R2.fastq.gz
S02,groupA,reads/S02_R1.fastq.gz,reads/S02_R2.fastq.gz
```

```bash
./scripts/metauq core grouped.csv --assembly_mode grouped --enable_bin_refine
```

Each sample is aligned back to its group's assembly and binned using that
sample's alignments. Use `v1_coassembly/` for the shared contigs and
`auto/status.tsv` for the individual sample records.

MetaUQ samples up to 16 FASTQ records to recognize PacBio CCS and ONT headers.
A directory can contain conventional paired short-read filenames alongside
recognized long-read files. Each long-read file is one sample. Merge chunks
from the same long-read library before supplying the file. When a single FASTQ
lacks platform information, supply the platform with `--read_type`. For mixed
inputs with ambiguous filenames or file types, use the CSV.
[PacBio CCS read IDs](https://pacbiofileformats.readthedocs.io/en/13.1/BAM.html#qname-convention) · [Oxford Nanopore FASTQ headers](https://software-docs.nanoporetech.com/output-specifications/26.01/read_formats/fastq/#record-structure)

Use `--plan_only` with the same input and analysis flags to print the proposed
routes. The plan applies to the supplied reads, contigs, or MAGs. Actual
taxonomic assignments and downstream eligibility are decided during the run.
[Preview command](commands.md#run-everything-with-one-command)

Tiara estimates domain for candidate MAGs whose domain is unspecified. The
default assignment requires support across at least 80% of total bin bases.
Set `--auto_domain bacteria`, `archaea` or `fungi` if you already know the
domain for the entire input. With mixed raw reads, keep `--auto_domain auto`.

CheckM2 scores bacterial and archaeal candidates. By default, the catalogue
requires at least 50% estimated completeness and at most 10% estimated
contamination. Use `--mag_min_completeness` and `--mag_max_contamination` to
adjust those thresholds. EukCC evaluates eukaryotic MAGs, including supplied
fungal genomes. This route can assess eukaryotic bins recovered from mixed
samples. Select `euk_binning` to recover eukaryotic bins with REMAG from the same contigs and alignments. For samples routed through REMAG, its bins feed EukCC and optional eukaryotic annotation. Supplied fungal MAGs enter directly at EukCC.

## Select downstream analyses

`annotation,gem` is the default. Supply a comma-separated list, `all`, or
`none`. QC, binning, quality assessment, catalogue generation and coverage
still run where the inputs support them.

| Selection | What runs | Additional requirement |
| --- | --- | --- |
| `annotation` | Bakta on bacterial catalogue MAGs. MetaEuk gene prediction and eggNOG functional annotation on eukaryotic MAGs when configured. | Bakta DB for bacteria. Eukaryotic annotation uses a protein reference and optionally eggNOG. |
| `gem` | CarveMe produces one SBML model for each bacterial catalogue MAG. | No external database. |
| `community` | MICOM uses the same catalogue IDs in the CoverM table and CarveMe models. MetaUQ enables `gem` automatically. | Reads and `--micom_medium` pointing to a tab-delimited file with `reaction` and `flux` columns. |
| `virome` | geNomad scans sample contigs and CheckV evaluates the viral predictions. | Assembled contigs, geNomad DB and CheckV DB. |
| `compare` | Sylph and paired CoverM runs compare the full and pruned references with the same clean reads and mapping settings. | Paired short reads, the Sylph DB, an accession list and the corresponding reference FASTAs. |
| `taxonomy` | GTDB-Tk classifies the bacterial and archaeal catalogue representatives. | A GTDB R220 reference package compatible with GTDB-Tk 2.4.0. |
| `chimera` | GUNC reports cross-lineage contamination and chimerism for the same catalogue. | GUNC DIAMOND reference database. |
| `euk_binning` | REMAG recovers eukaryotic candidates. EukCC assesses their quality. | Contigs and matching BAM from samples with `domain=auto` or `eukaryote`. REMAG 0.6.2 ships its reference models and marker database. |

With all applicable databases in place, run all automatic analyses and the
three bacterial functional annotation plugins in one invocation.

```bash
nextflow run . -profile auto_full,apptainer --input reads/ --outdir results
```

The full preset reads `micom_medium.tsv` from `METAUQ_DB_ROOT` when the input
includes reads. Set `--micom_medium medium.tsv` to use a study-specific file.
With `--mode auto`, use `--auto_analyses annotation,gem,virome` for a targeted
run without a medium or separate reference catalogue. To evaluate the reference comparison
against known labels, supply `--reference_truth truth.tsv` following the
[truth table format](usage.md#6-compare-full-and-pruned-references). Truth is
used for scoring after mapping.

## Choose a long-read assembler and polisher

Automatic mode uses metaMDBG for HiFi and Flye for ONT. To choose a different
assembler, pass `--lr_assembler myloasm`, `flye`, `metamdbg` or `hifiasm_meta`.
hifiasm-meta requires HiFi reads. Add `--lr_polisher racon` for one optional
consensus pass before the workflow creates the BAM used for binning.

```bash
./scripts/metauq core hifi.fastq.gz --read_type hifi --lr_assembler myloasm \
  --lr_polisher racon --save_lr_alignments --outdir hifi-polished
```

Find the draft in `longread_assembly/`, the polished FASTA in
`longread_polishing/` and the saved alignment in `longread_mapping/`.
Use `plan` in place of `core` to preview the assembly route. Racon is also
available in [standalone assembly](usage.md#choose-a-long-read-preset-or-tools).

## Choose a long-read binner

Set `--auto_lr_binner quickbin`, `semibin2` or `lorbin` for HiFi and ONT.
QuickBin is the default. Each produces a contig-to-bin TSV in
`longread_binning/<sample>/<binner>/`. The
[benchmark guide](../benchmark/public_controls/README.md#score-your-own-binning-runs)
shows how to score multiple binners against the same assembled contigs.

```bash
nextflow run . -profile apptainer --mode auto --input reads.fastq.gz \
  --read_type hifi --auto_lr_binner semibin2 \
  --auto_analyses annotation,taxonomy,chimera,euk_binning --outdir results
```

LorBin uses a separately built Linux x86-64 image. The image carries a
compatibility fix for marker-free inputs and small sets of remaining contigs.
On a Docker system, build it from this checkout with:

```bash
docker build --platform linux/amd64 -f containers/lorbin.Dockerfile \
  -t metauq-lorbin:0.1.0 containers
```

Select `--auto_lr_binner lorbin --lorbin_container metauq-lorbin:0.1.0` with Docker.
For Apptainer, set `--lorbin_container` to a site-provided SIF or a registry image
built from the same Dockerfile. For a native Linux environment, put the
LorBin 0.1.0 executable and its dependencies on PATH before launching Nextflow.

## Extend bacterial MAG annotation

Add `--auto_mag_plugins cazy,eggnog,kofam` to run dbCAN, eggNOG-mapper
and KofamScan on the proteins predicted by Bakta for each bacterial catalogue
representative. You can choose any subset of the three. Each output keeps its
catalogue MAG ID and receives a row in `auto/status.tsv`.

## Database directory

Reuse existing databases by placing them under `METAUQ_DB_ROOT` or by supplying
individual paths. The [setup command](commands.md) prepares the core databases
(Sylph, geNomad and CheckM2). Prepare the additional entries for the analyses
you select.

| Entry under `METAUQ_DB_ROOT` | Override | Used by |
| --- | --- | --- |
| `checkm2_db/uniref100.KO.1.dmnd` | `--checkm2_db` | CheckM2 1.1.0 DIAMOND v3. A nested `CheckM2_database/` is supported. |
| `bakta_db/version.json` | `--bakta_db` | Bakta 1.12.2 with a compatible extracted database. |
| `eukcc_db/db_base/db_info.json` | `--eukcc_db` | EukCC 2 reference directory. |
| `metaeuk_proteins.faa` | `--metaeuk_proteins` | Eukaryotic gene prediction. |
| `eggnog_db/eggnog.db` and `eggnog_db/eggnog_proteins.dmnd` | `--eggnog_db` | Optional annotation of MetaEuk proteins. |
| `genomad_db/version.txt` | `--genomad_db` | geNomad. One nested release directory is supported. |
| `gtdbtk_db/metadata/metadata.txt` | `--gtdbtk_db` | Extracted GTDB R220 reference package for GTDB-Tk 2.4.0. |
| `gunc_db/gunc_db_progenomes2.1.dmnd` | `--gunc_db` | GUNC DIAMOND reference database. |
| `dbcan_db/CAZy.dmnd` | `--dbcan_db` | Complete dbCAN 4.1-compatible database, including HMM indices. |
| `kofam_db/ko_list` and `kofam_db/profiles/` | `--kofam_db` | KofamScan KO thresholds and profiles. |
| `checkv_db/genome_db/` | `--checkv_db` | CheckV. One nested release directory is supported. |
| `gtdb-r220-c200-dbv1.syldb` | `--sylph_db` | Sylph for the paired reference comparison. |
| `micom_medium.tsv` | `--micom_medium` | Study medium for MICOM. Supply a TSV with reaction IDs and maximum uptake fluxes in the `reaction` and `flux` columns. |
| `reference_accessions.txt` and `ref_genomes/` | `--reference_candidates` and `--ref_genome_dir` | One accession per line, each matching exactly one uncompressed reference FASTA. |

When domain is inferred, configure CheckM2 and EukCC, and include Bakta
if selecting annotation. Declared fungal genome inputs can start with EukCC
alone. See the [tool catalogue](modules.md) for tool versions and upstream
database sources.

## Find the results

| Result | Path under `--outdir` |
| --- | --- |
| Sample and MAG stage status | `auto/status.tsv` |
| Short-read QC files and summary data | `v1_qc/fastqc/`, `v1_qc/fastp/` and `v1_qc/multiqc/multiqc_data/` |
| Short-read assembly | `v1_assembly/` or `v1_coassembly/` |
| Draft and polished long-read assemblies | `longread_assembly/` and `longread_polishing/` |
| CheckM2 and EukCC quality | `auto/quality/` and `euk_quality/` |
| Representative FASTAs and membership | `v1_nrmag_catalog/nrmag_catalog/` and `v1_nrmag_catalog/nrmag_clusters.tsv` |
| MAG taxonomy and chimerism | `auto/taxonomy/classification/` and `auto/chimera/gunc_max_css.tsv` |
| Eukaryotic bins and assignments | `auto/eukaryotic_bins/<sample>/` |
| dbCAN, eggNOG and KofamScan | `auto/mag_plugins/` |
| Per-sample MAG abundance | `v1_nrmag_quant/*_nrmag_abundance.tsv` |
| Functional annotation and bacterial GEMs | `auto/annotation/`, `auto/eukaryotic_genes/`, `auto/eukaryotic_functions/` and `auto/gem/` |
| Viral and plasmid candidates and CheckV quality | `v1_genomad/` and `v1_viral_qc_host/*_checkv_quality.tsv` |
| Paired reference comparison | `v1_reference_comparison/` |
| Community growth, exchanges and share of reads-based relative abundance with a model | `v1_micom_fba/` |

Look at `auto/status.tsv` for empty catalogues, missing raw reads or short
assemblies that have no eligible contigs for geNomad. Each stage that ran
records its evidential state in TSV. Model predictions depend on the supplied
medium and the fraction of sample relative abundance represented by a GEM.

[REMAG source and requirements](https://github.com/danielzmbp/remag/tree/v0.6.2) · [LorBin source and requirements](https://github.com/LorMeBioAI/LorBin)
