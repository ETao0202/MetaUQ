# Automatic analysis from one input

Set up your database directory once. Then give MetaUQ a sample sheet, one genome FASTA, a genome FASTA directory, or a paired SRA run accession.

```bash
export METAUQ_DB_ROOT=/path/to/metauq-databases
nextflow run . -profile apptainer --mode auto --input samples.csv --outdir results -resume
```

Use the Docker profile on a Docker workstation or add your site's Slurm configuration on HPC. FASTA and FASTQ files may be gzip-compressed. Paths inside a sample sheet are relative to the CSV. For a single HiFi or ONT FASTQ, append `--read_type hifi` or `--read_type ont`. A CSV can provide the platform per sample, so it can combine both platforms in one submission.

## Choose the input you have

| Input | Files or columns | What runs |
| --- | --- | --- |
| [Paired short reads](../examples/auto/short-reads.csv) | `sample_id,fastq_1,fastq_2` | fastp → MEGAHIT → strobealign/SAMtools → SemiBin2 |
| Paired public SRA run | One SRR, ERR or DRR accession. A CSV can use `sample_id,accession`. | SRA Toolkit fetches the two read files and feeds the short-read route. |
| [HiFi or ONT](../examples/auto/long-reads.csv) | `sample_id,long_reads,read_type` | Chopper → metaMDBG for HiFi or metaFlye for ONT → minimap2/SAMtools → QuickBin |
| [Existing assembly and alignment](../examples/auto/contigs-bam.csv) | `sample_id,contigs,bam` | QuickBin checks that the BAM reference identifiers and lengths match the FASTA. |
| [Existing bacterial and fungal genomes](../examples/auto/genomes.csv) | `sample_id,genome,domain` or one FASTA/folder | Enters at genome assessment. Each FASTA represents one genome or MAG. |
| [Mixed input sheet](../examples/auto/mixed.csv) | One input per row, with all other input columns blank | Each row follows its own route in the same Nextflow run. |

With `domain=auto` or a blank domain, Tiara estimates the domain of each candidate MAG. The default decision requires support across at least 80% of total bin bases. Unclassified sequence contributes to the denominator. Unknown or mixed assignments are recorded as unresolved. On a file or a folder you can declare `--auto_domain bacteria`, `archaea`, or `fungi` when appropriate. A declared domain assigns the genome-analysis route. For raw samples with multiple domains leave the domain at `auto`.

- **Bacteria.** CheckM2 scores each genome. Genomes at or above 50% completeness and at or below 10% contamination go to Bakta functional annotation and CarveMe genome-scale metabolic modelling. The thresholds use `--mag_min_completeness` and `--mag_max_contamination`. A GEM is a reconstructed model for one genome.
- **Archaea.** CheckM2 scores each genome.
- **Eukaryotes, including declared fungi.** EukCC estimates genome quality. With a reference protein FASTA, MetaEuk predicts genes. When an eggNOG database is also present, eggNOG-mapper annotates the predicted proteins. The candidate bins from mixed reads can enter this route. Dedicated fungal binning and validated fungal MAG recovery from mixed raw reads are separate tasks.

## Database directory

| Entry | Used by |
| --- | --- |
| `checkm2_db/uniref100.KO.1.dmnd` | CheckM2 1.1.0 DIAMOND v3, including an optional nested `CheckM2_database/` directory |
| `bakta_db/version.json` | Bakta 1.12.2 with a compatible extracted database |
| `eukcc_db/db_base/db_info.json` | EukCC 2 reference directory |
| `metaeuk_proteins.faa` | Optional protein reference for eukaryotic gene prediction |
| `eggnog_db/eggnog.db` and `eggnog_db/eggnog_proteins.dmnd` | Optional eukaryotic protein annotation database |

Supply individual paths via `--checkm2_db`, `--bakta_db`, `--eukcc_db`, `--metaeuk_proteins` and `--eggnog_db` when your site uses a different layout. Inputs with unknown domains require all three quality and bacterial annotation databases, because either domain route can be selected. Eukaryotic inputs can run quality assessment with EukCC alone. The optional gene and functional results appear when their databases are present.

## Find the results

`results/auto/status.tsv` links each input and candidate MAG to its route and downstream state. The status identifies unresolved domains, groups with no bins, and bacterial genomes below the quality thresholds. The analysis folders publish CheckM2 TSV, Bakta GFF3/TSV, CarveMe SBML XML, and optional MetaEuk and eggNOG-mapper outputs. EukCC TSVs are in `results/euk_quality/`. Assemblies, contig memberships and bins go to the existing workflow output directories.

[CheckM2](https://github.com/chklovski/CheckM2) · [Bakta](https://github.com/oschwengers/bakta) · [CarveMe](https://github.com/cdanielmachado/carveme) · [EukCC](https://github.com/EBI-Metagenomics/EukCC) · [MetaEuk](https://github.com/soedinglab/metaeuk) · [eggNOG-mapper](https://github.com/eggnogdb/eggnog-mapper)
