# Tools by analysis goal

The tables list analysis tools by the input they accept and the output they produce. A package such as SRA Toolkit counts once within a table. External-runtime extensions and benchmark tools have their own entries below.

For execution status, see [comparison coverage](comparison-coverage.md) and [the list of observed and unobserved processes](step-evidence.md). A tool in this inventory can still lack a full run.

| Goal | Tool families | Count |
| --- | --- | ---: |
| [Import and clean reads](#import-and-clean-reads) | Read fetching, trimming, QC and host filtering | 7 |
| [Assemble contigs and align reads](#assemble-contigs-and-align-reads) | Short-read and long-read assemblers, consensus polishing, aligners and BAM handling | 8 |
| [Build and refine MAG bins](#build-and-refine-mag-bins) | Contig binning and reconciliation of candidate bins | 7 |
| [Assess and classify genomes](#assess-and-classify-genomes) | MAG quality, taxonomy, dereplication and eukaryotic screening | 6 |
| [Measure abundance and strain variation](#measure-abundance-and-strain-variation) | Community profiles, coverage and within-population variation | 4 |
| [Annotate genes and model metabolism](#annotate-genes-and-model-metabolism) | Gene annotation, pangenomes, metabolic models and comparative genomics | 10 |
| [Annotate contig and replicon evidence](#annotate-contig-and-replicon-evidence) | Specialized sequence annotation and evidence summaries | 8 |

Use the [tutorial](tutorial.md) for inputs and runtime selection and the
[installation guide](installation.md) for database preparation. Tool versions
below are the versions pinned by MetaUQ.

## Import and clean reads

| Tool | Input | Output and purpose | Where to use it |
| --- | --- | --- | --- |
| SRA Toolkit 3.1.1 | Public paired run accessions | Matching R1 and R2 FASTQs | `--sra` or `--sra_list` |
| FastQC 0.12.1 | FASTQs | Per-read-file quality metrics, including base quality, GC and adapters | Short-read QC |
| fastp 0.23.4 | Paired FASTQs | Trimmed pairs and a JSON QC summary | Short-read trimming |
| MultiQC 1.25.1 | FastQC archives and fastp JSON | Combined QC tables for comparing samples | Short-read QC aggregation in automatic and short-read workflows |
| minimap2 2.31 | Paired FASTQs and a host index, or long FASTQs and their assembly | Host-filtered short-read pairs or long-read coverage BAM with SAMtools | `--host_index` or a long-read binning choice |
| Chopper 0.15.0 | HiFi or ONT FASTQ | Reads filtered by length and base quality, with an output read count | Long-read input in `--mode auto` |
| Hostile 2.0.2 | Paired FASTQs and its reference index | Filtered pairs and a JSON read-count summary | Hostile route, with network access or a suitable index cache |

## Assemble contigs and align reads

| Tool | Input | Output and purpose | Where to use it |
| --- | --- | --- | --- |
| MEGAHIT 1.2.9 | Paired short reads | Contig FASTA assembled per sample or group | `--assembly_mode single\|grouped\|coassembly` |
| myloasm 0.7.1 | HiFi or ONT R10.4 FASTQ | Primary contigs and a GFA assembly graph | `--lr_assembler myloasm` in automatic or [standalone long-read assembly](usage.md#assemble-long-reads-with-myloasm) |
| metaFlye (Flye 2.9.7) | HiFi or high-quality ONT FASTQ | Contigs and a repeat-graph assembly | `--lr_assembler flye` or [assembly with paired short-read evidence](usage.md#3-long-read-assembly-with-paired-short-read-evidence) |
| metaMDBG 1.4 | HiFi or ONT R10.4 FASTQ | Polished contig FASTA from a minimizer-space assembler | `--lr_assembler metamdbg` |
| hifiasm-meta (hamtv0.3.5) | PacBio HiFi FASTQ | Primary contig FASTA and GFA graph | `--lr_assembler hifiasm_meta` |
| Racon 1.5.0 | Contigs, original long reads and minimap2 overlaps | Consensus-polished contigs for binning | `--lr_polisher racon` in automatic or standalone long-read assembly |
| strobealign 0.20.0 | Paired short reads and an assembly | Read-to-contig alignments used for coverage and binning | After assembly |
| SAMtools 1.25 | SAM or BAM alignments | Sorted and indexed BAM for downstream analysis | After strobealign. The minimap2 filtering image uses SAMtools 1.24 |

## Build and refine MAG bins

| Tool | Input | Output and purpose | Where to use it |
| --- | --- | --- | --- |
| SemiBin2 2.1.0 | Contigs and sorted read alignments | Candidate MAG FASTAs and a contig-to-bin table | Default short-read binner or `--lr_binner semibin2` in long-read mode |
| QuickBin (BBTools 40.06) | An assembly FASTA and its matching BAM | MAG FASTAs, membership TSV and a native summary | [Bin an existing assembly](usage.md#bin-existing-contigs-with-quickbin) |
| LorBin 0.1.0 | Long-read contigs and a matching sorted BAM | Prokaryotic candidate MAGs and contig-to-bin assignments | `--auto_lr_binner lorbin`, with the [site-built image](auto.md#choose-a-long-read-binner) |
| MetaBAT2 2.18 | Assembly and matching coverage BAM | Bins from depth and sequence composition | `--enable_metabat2` for short reads, or `--enable_metabat2 --fungal_catalog` for supplied contigs and BAM |
| REMAG 0.6.2 | Contig FASTA and a matching sorted BAM | Eukaryotic candidate MAGs and contig-to-bin assignments | `--fungal_catalog` in a saved core plan, or `--auto_analyses euk_binning` |
| COMEBin 1.0.3 | The same contigs and their BAM/BAM index | A second set of candidate bins based on contig sequence and coverage | `--enable_bin_refine` with the CheckM2 database |
| Binette 1.2.0 | SemiBin2 and COMEBin bins, source contigs and the CheckM2 database | Refined bin FASTAs and a quality table | Runs after both binners on the refinement route |

## Assess and classify genomes

| Tool | Input | Output and purpose | Where to use it |
| --- | --- | --- | --- |
| CheckM2 1.1.0 | Bacterial or archaeal MAG FASTAs and DIAMOND database | Estimated completeness and contamination per bin | Core MAG quality, with `--checkm2_db` |
| GUNC 1.0.6 | MAG FASTAs and a GUNC database file | Chimerism metrics for bins whose genes suggest mixed taxonomic lineages | `--auto_analyses chimera` or `--enable_gunc`, with `--gunc_db` |
| GTDB-Tk 2.4.0 | Bacterial or archaeal bins and a compatible GTDB reference package | Genome-level taxonomic assignments | `--auto_analyses taxonomy` or `--enable_gtdbtk`, with `--gtdbtk_db` |
| skani 0.2.2 | MAGs selected using CheckM2 scores | Pairwise ANI and aligned fraction used by MetaVerity to cluster genomes and choose catalogue representatives | Core dereplication and catalogue generation |
| Tiara 1.0.3 | Assembled contig FASTAs | Broad sequence classes, including bacterial, archaeal and eukaryotic categories | `--enable_euk` for contig screening |
| EukCC 2.3.1 | Eukaryotic MAG FASTAs and an EukCC 2 database | Per-MAG completeness and contamination estimated using lineage-aware markers | [Assess eukaryotic MAG quality](usage.md#assess-eukaryotic-mag-quality-with-eukcc) |

Tiara labels contigs by broad origin. EukCC estimates the completeness of
a eukaryotic genome bin. GTDB-Tk assigns bacterial and archaeal taxonomy,
while GUNC checks whether their bins contain signals of multiple lineages.
See the [Tiara documentation](https://ibe-uw.github.io/tiara/) and
[EukCC documentation](https://eukcc.readthedocs.io/en/latest/).

## Measure abundance and strain variation

| Tool | Input | Output and purpose | Where to use it |
| --- | --- | --- | --- |
| Sylph 0.8.0 | Paired reads and a reference sketch database | Genome-match evidence and taxonomic or sequence abundance estimates | Core taxonomy and pre-mapping reference screening |
| CoverM 0.7.0 | Reads and reference genomes or MAG catalogue | Mapping counts, depth, covered fraction and catalogue abundance | Core reference comparison and catalogue quantification |
| MetaPhlAn 4.1.1 | Reads and a marker database | Marker-based community taxonomic profile | `--enable_metaphlan4` for a second profile |
| inStrain 1.9.0 | BAM, contig FASTA and contig-to-bin mapping | Population microdiversity and coverage statistics, including SNVs and nucleotide diversity | `--enable_strains` after contig alignment and binning |

## Annotate genes and model metabolism

| Tool | Input | Output and purpose | Where to use it |
| --- | --- | --- | --- |
| DRAM 1.5.0 | Bins and configured DRAM databases | Gene functional annotations and a spreadsheet describing metabolic potential | `--enable_dram` |
| dbCAN 4.1.4 | Bins and compatible dbCAN databases | Candidate carbohydrate-active enzymes and related annotations | The `--enable_bgc` branch calls dbCAN for carbohydrate functions |
| Bakta 1.12.2 | Bacterial catalogue MAG FASTAs and the Bakta database | GFF3 gene and feature annotations for each genome | First stage of `--enable_pangenome` |
| MetaEuk | Eukaryotic MAG FASTA and a reference protein FASTA | Predicted proteins and a matching header map. GFF coordinates are published only when the tool writes them | Automatic eukaryotic annotation with `--metaeuk_proteins`, in the EukCC 2.3.1 image |
| eggNOG-mapper 2.1.13 | Predicted proteins and an eggNOG database | Functional ortholog annotations per protein | After MetaEuk in `--mode auto`, with `--eggnog_db` |
| KofamScan 1.3.0 | Bakta protein FASTA, KO profiles and score thresholds | KEGG Orthology profile matches | `--auto_mag_plugins kofam` |
| Panaroo 1.5.0 | GFF3 annotations from at least two genomes | A gene family presence–absence matrix | After Bakta on the pangenome route. Choose related genomes for interpretation |
| CarveMe 1.6.6 | MAG FASTA | One genome-scale metabolic model in SBML per reconstructed bin | `--enable_gem` |
| MICOM 0.37.0 | SBML models and abundance rows whose genome IDs match the model IDs | Simulated community growth rates and exchange fluxes under the model's medium | After reconstruction on the community metabolic modelling route |
| MetaCHIP 1.10.13 | Catalogue MAGs and genome taxonomic assignments | Candidate horizontal gene transfer events for comparative analysis | Comparative genomics branch, with a MAG catalogue and GTDB-Tk results |

## Annotate contig and replicon evidence

| Tool | Input | Output and purpose | Where it fits |
| --- | --- | --- | --- |
| geNomad 1.11.2 | Assembled contigs and a reference database | Classification summaries for candidate plasmid and viral contigs | Contig classification in the short-read stack |
| CheckV 1.1.1 | Assembled candidate viral sequences and CheckV database | A quality summary and completeness estimates | Quality assessment after contig classification |
| iPHoP 1.3.3 | Assembled candidate viral sequences and iPHoP reference database | Predicted microbial host labels and confidence scores | Host association annotation |
| MinCED 0.4.2 | Assembled contigs | Identified CRISPR arrays and their spacer sequences | CRISPR evidence annotation |
| SpacePHARER 5.c2e680a | CRISPR spacer evidence and candidate viral sequences | A table of candidate spacer-supported associations | Comparison of CRISPR evidence |
| MOB-suite 3.1.9 | Candidate plasmid sequences | Replicon type and predicted mobility classes | Plasmid annotation after contig classification |
| AMRFinderPlus 4.0.19 | Assembled contigs | A table of matches to curated resistance features | Genome feature annotation |
| Macrel 1.5.0 | Assembled contigs | A table of candidate antimicrobial peptides | Peptide annotation |

These summaries describe sequence matches, classifications and predictions.
See [output files](output.md) for interpreting the published MetaVerity artefacts.

## Tools outside the pinned workflow inventory

| Tool | Input | Output and purpose | Where it fits |
| --- | --- | --- | --- |
| gutSMASH | Bacterial genome sequences | Annotations of specialized primary metabolic gene clusters | Conditional executable in the specialized metabolism branch |
| gapseq | Genome FASTAs | Reconstructed genome-scale metabolic models | Alternative executable in the reconstruction branch when CarveMe is unavailable |
| CoPTR | Read alignment and coverage evidence | Replication estimates based on peak-to-trough ratios | [CSV import](verification.md#optional-tools-and-external-coptr-estimates) verified separately. The [native integration](osc-verification.md#separate-tool-checks) still lacks a compatible executable |
| PhaseFinder | Assembled contigs and paired reads | Read support for the two orientations of candidate invertible segments | Experimental branch requiring a custom runtime |

These four executables require an environment that supplies them. The
workflow uses Tiara for its in-stack eukaryotic screen and EukCC for
the standalone genome-quality mode. The specialized-metabolism task
calls dbCAN, with gutSMASH available as a conditional executable.

## Workflow utilities and scoring tools

| Tool | Input | Output and purpose |
| --- | --- | --- |
| MetaVerity CLI | Sample sheets, normalized tables or supported workflow outputs | Input checks, reference comparisons and cohort evidence tables |
| nf-schema | Workflow parameters and a schema | Parameter validation before running an analysis |
| MetaQUAST | An assembly and reference genomes | Genome fraction and misassembly metrics |
| AMBER | Predicted contig-to-bin assignments and gold-standard assignments | Reference-based binning accuracy, including base-pair F1 |
| OPAL | Predicted and reference taxonomic profiles | Detection and abundance agreement, including F1 and Bray–Curtis distance |
| Galah | Genome FASTAs and a genome quality table | Clusters and representative genomes for a dereplication comparison |

Run the scoring tools using the [benchmark controls](../benchmark/public_controls/README.md).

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
