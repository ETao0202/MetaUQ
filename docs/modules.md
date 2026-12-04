# Module catalogue

The [tutorial](tutorial.md) covers installation and inputs. Use the
[verification record](verification.md) to see which paths have been exercised
with real inputs. The [workflow diagram](assets/metauq_architecture.svg)
illustrates the v1.1.1 layout.

## Core software

| Stage | Software | Purpose |
| --- | --- | --- |
| Public read input | SRA Toolkit 3.1.1 | Fetch paired FASTQs from a public run accession |
| Read quality | FastQC 0.12.1, fastp 0.23.4, MultiQC 1.25.1 | Collect quality metrics, trim reads and aggregate QC tables |
| Optional host removal | minimap2 with SAMtools, or Hostile 2.0.2 | Filter reads against a host reference |
| Taxonomic profiling | Sylph 0.8.0 | Screen the supplied reference sketch |
| Reference mapping | CoverM 0.7.0 | Count reads and report reference coverage |
| Assembly | MEGAHIT 1.2.9 | Assemble short reads per sample or group |
| Contig mapping and binning | strobealign 0.20.0, SAMtools 1.25, SemiBin2 2.1.0 | Map reads, sort alignments and partition contigs into bins |
| Genome quality and dereplication | CheckM2 1.1.0, skani 0.2.2, CoverM 0.7.0 | Score bins, select representative MAGs and quantify them |
| Contig classification | geNomad 1.11.2 | Produce contig classification summaries |
| Workflow checks | MetaUQ, optional nf-schema 2.0.0 | Validate inputs, compare reference arms and record output evidence |

## Optional software

Optional stages may need their own database, custom container or prerequisite
output. See [installation](installation.md) for database paths and
[verification](verification.md) for test scope.

| Use case | Software | How to select |
| --- | --- | --- |
| Bin refinement | COMEBin 1.0.3, Binette 1.2.0 | `--enable_bin_refine` and CheckM2 DIAMOND v3 |
| Bin quality and taxonomy | GUNC 1.0.6, GTDB-Tk 2.4.0 | `--enable_gunc` and/or `--enable_gtdbtk` with their databases |
| Functional and genome annotation | DRAM 1.5.0, dbCAN 4.1.4, Bakta 1.12.2 | `--enable_dram`, `--enable_bgc`, or `--enable_pangenome` depending on the output required |
| Pangenomes and strain profiling | Panaroo 1.5.0, inStrain 1.9.0, MetaPhlAn 4.1.1 | `--enable_pangenome`, `--enable_strains`, or `--enable_metaphlan4` |
| Metabolic models | CarveMe 1.6.6, MICOM 0.37.0 | `--enable_gem` |
| Long-read assembly | Flye 2.9.7 | `--read_type hifi`, `ont`, or `hybrid`, with paired short reads for downstream stages |
| Standalone long-read assembly | myloasm 0.7.1 | [`--mode longread_assembly`](usage.md#assemble-long-reads-with-myloasm) with HiFi or ONT R10.4 FASTQ |
| Standalone contig binning | QuickBin (BBTools 40.06) | [`--mode contig_binning`](usage.md#bin-existing-contigs-with-quickbin) with matching assembly FASTA and BAM |
| Eukaryotic MAG quality | EukCC 2.3.1 | [`--mode euk_quality`](usage.md#assess-eukaryotic-mag-quality-with-eukcc) with a local EukCC 2 database |
| Eukaryotic screening | Tiara 1.0.3 | `--enable_euk` |
| Additional annotation | AMRFinderPlus 4.0.19, MOB-suite 3.1.9, CheckV 1.1.1, iPHoP 1.3.3, Macrel 1.5.0, MetaCHIP 1.10.13, MinCED 0.4.2 and SpacePHARER | See the [workflow source](../nextflow/workflows/v1_reference_stack.nf) for stage selection |

Presets combine related paths. Use `--tier core` for a short-read run, then
choose `clinical`, `gem_strain`, `frontier` or individual flags as needed.
The `full` preset requests all optional short-read branches. Tool switches
still depend on supplied databases and inputs.

See [module definitions](../nextflow/modules/pro_modules.nf) for precise
container build tags. Conditional gapseq, CoPTR, gutSMASH and PhaseFinder
paths require runtimes that provide their executables.

## Frequently used parameters

| Parameter | Default | Purpose |
| --- | --- | --- |
| `--skip_qc`, `--skip_fastp`, `--skip_host_removal` | `false` | Control all read QC, trimming and host removal independently |
| `--fastp_q`, `--fastp_min_len`, `--save_clean_reads` | `20`, `50`, `false` | Trim at the given quality and minimum length, with optional FASTQ publishing |
| `--assembly_mode` | `single` | Group or co-assemble short-read inputs when appropriate |
| `--semibin_environment`, `--min_contig_len` | `human_gut`, `1000` | Set the SemiBin2 habitat model and minimum contig length in base pairs |
| `--derep_ani`, `--derep_af` | `95`, `50` | Set skani cluster ANI and aligned fraction in percent |
| `--mag_min_completeness`, `--mag_max_contamination` | `50`, `10` | Filter the non-redundant catalogue using CheckM2 percentages |
| `--coverm_min_covered_fraction` | `10` | Set the minimum covered genome percent for the non-redundant MAG abundance matrix |
| `--prune_min_ani`, `--prune_min_eff_cov` | `95.0`, `0.25` | Set production reference pruning thresholds |
| `--compare_references`, `--reference_review_limit` | `false`, `0` | Enable paired mapping or limit extra mapping to a set number of samples |

See [usage](usage.md) for examples and
[`nextflow_schema.json`](../nextflow_schema.json) for the parameter schema.
