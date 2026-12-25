# Automatic analysis from one input

Point MetaVerity to a directory of paired FASTQs and it will match the R1/R2 files,
trim and assemble the reads, bin the contigs, assess the genomes and quantify a
nonredundant MAG catalogue. Annotation and bacterial genome-scale metabolic
models (GEMs) use the same catalogue representatives.

## Start from paired reads

From the MetaVerity checkout, check your runtime and point to your database directory.

```bash
nextflow -version
apptainer --version
export METAVERITY_DB_ROOT=/path/to/metauq-databases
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

## Operational defaults & verified Step-2 / low-RAM behavior

When running via `./scripts/metaverity auto <INPUT> <OUTDIR>`:

- **Automatic resource clamping (`auto_resources.config`)**: MetaVerity reads Slurm (`SLURM_CPUS_ON_NODE`, `SLURM_MEM_PER_NODE`) or host OS limits and caps concurrency (`eggNOG-mapper` `72 GiB`, `GTDB-Tk` `maxForks = 1`, `GUNC` `maxForks = 1`, `Bakta` `24 GiB`, `KofamScan`/`dbCAN` `24 GiB`, `CarveMe` `10 GiB`) so standard `16 CPU / 128 GiB` nodes complete without OOM kills or custom site configs.
- **Auto executor inside Slurm allocations**: when `SLURM_JOB_ID` is already set, `--executor` defaults to `local` instead of submitting nested `sbatch` jobs.
- **Automatic breakpoint resume**: re-running `./scripts/metaverity auto <INPUT> <OUTDIR>` on an existing output directory automatically reuses cached Nextflow tasks (no `--resume` flag required).
- **Direct Step-2 / pre-built MAG entry (`--from-step`)**: pass `--from-step step2` (or `annotation`, `taxonomy`, `pathways`, `pangenome`, `gem`) with either a flat MAG folder or `<root>/<sample>/*.fa` subfolders to skip binning, CheckM2, and `skani` dereplication (works even when `checkm2_db` is absent). Use `--from-step quality` / `mag_qc` when you want CheckM2/EukCC to run.
- **Disambiguating bare FASTAs**: pass `--input-role genome`, `--input-role contigs`, or `--input-role bins` (or `--bam <file.bam>`). Passing a bare multi-contig FASTA without a role exits non-zero with explicit guidance.
- **Low-RAM `GTDB-Tk` & local temp isolation**: hosts `<192 GiB` RAM automatically pass `--scratch_dir gtdbtk_scratch --pplacer_cpus 1` to `gtdbtk classify_wf` (keep `~100 GB` free scratch disk). `Bakta` (`--tmp-dir`) and `eggNOG-mapper` (`--temp_dir`) write temporary files inside the task work directory rather than `/tmp`.
- **`MICOM`, `Panaroo`, and `HUMAnN` guards**:
  - `V1_MICOM_COMMUNITY_FBA` mutates exchange bounds directly (avoiding Cobra's slow `com.medium` setter), maps `_e` → `_m` community IDs, runs parallel GLPK workers with `timeout=600`, and applies `-1.0` trace background supplementation on minimal media (`lp_fba_supplemented` in `micom_status.tsv`).
  - `V1_PANAROO_PANGENOME` automatically passes `-f 0.85` for `>40` cross-species MAGs.
  - `V1_HUMANN_PROFILE` requires `HUMAnN 3` ChocoPhlAn (`v201901_v31`); `HUMAnN 4` `SGB*_pangenome*.fna.gz` directories are detected during preflight and cleanly skipped with a warning so other branches continue.
- **Valid `--analyses` values**: `all`, `none`, or comma-separated subset of `annotation`, `gem`, `community`, `virome`, `compare`, `taxonomy`, `chimera`, `euk_binning`, `forecast`, `pathways`, `strains`, `pangenome`, `singlem`, `humann`, `kraken2`, `audit`, `export`.
- **GPU acceleration**: pass `--use-gpu` on CUDA nodes to run `COMEBin` (`eikematthias/comebin:1.0.4`) with `--nv`.

## Freeze the inputs and execute the core plan

A saved plan records the exact input rows and core stages before submission. This route
is tested with Nextflow 26.10.7.
Set the prepared database directory first. This example declares `bacteria`
as the expected domain.

```bash
./scripts/metaverity plan reads/ --preset core --output core-plan.json \
  --outdir results --auto_domain bacteria
./scripts/metaverity run --plan core-plan.json
```

The first command resolves sample and library IDs, input file paths and the core workflow
settings into JSON. Review the selected stages, their conditions and the
required database paths there. The preview submits no tasks. Execution verifies
the plan and file fingerprints before invoking Nextflow. Generate a new plan
after changing inputs, workflow options or the site configuration. For a study
archive, add `--hash-inputs` when creating the plan to verify SHA-256 content
digests for the sequence and alignment files on each execution. Without this
option the launcher checks file sizes and modification times. To reuse
completed tasks after an interruption, repeat the execution command with
`-resume` and keep the `results/.metauq/` directory. After Nextflow exits,
the core runner checks each published representative FASTA against the cluster
membership table and records its sequence count, size and SHA-256. The combined
catalogue must contain the same sequences as the admitted source representatives.
A verified empty catalogue has an empty representative directory and a
header-only membership table. A fully cached resume also checks the catalogue
and abundance digests against the preceding successful run. These checks apply
to read, assembly and supplied-genome entry points. In both Binette refinement
routes, a successful tool run may select zero bins. MetaVerity requires the native
selection counts, per-binner quality records and empty final products to agree
before recording `no_bins / binette_selected_zero`. Other candidate sources
can continue to fungal assessment. The final core receipt checks the published
refinement outcome, its quality table, FASTAs and supporting zero-selection record.

Use `--executor slurm --runtime apptainer` when creating the plan for a Slurm
site, and set `METAVERITY_SITE_CONFIG` before planning if the site requires it.
The frozen core route accepts a directory, quoted glob or CSV sample sheet.
Use the following columns to link libraries and derived assemblies from the same
biological sample. A repeated sample requires distinct library IDs for every row.
An optional `parent_library_id` identifies one parent from the same sample.
For a jointly derived assembly, use `parent_library_ids` with semicolon-separated IDs.
The [five-input CSV template](../examples/auto/linked-inputs.csv) includes a jointly derived assembly and a fungal genome from that assembly.

```csv
sample_id,library_id,parent_library_id,domain,read_type,fastq_1,fastq_2,long_reads,contigs,bam,genome
soil1,paired,,auto,,soil_R1.fq.gz,soil_R2.fq.gz,,,,
soil1,hifi,,auto,hifi,,,soil_hifi.fq.gz,,,
soil1,assembly,hifi,auto,,,,,contigs.fa,coverage.bam,
soil1,yeast_mag,assembly,fungi,,,,,,,yeast.fa
```

```bash
./scripts/metaverity plan inputs.csv --preset core --output plan.json --outdir results \
  --executor slurm --runtime apptainer --fungal_catalog
./scripts/metaverity run --plan plan.json
```

Each read library gets its own assembly and abundance table. The table name
uses the sample and library IDs. The parent fields record provenance for
supplied files. Linked rows remain separate input routes. Use one biological
sample as the unit for between-sample inference. The frozen long-read route
offers QuickBin or SemiBin2.

With `--fungal_catalog`, REMAG and the ordinary binning route can both
contribute candidates. Ordinary bins enter EukCC when Tiara supports a
eukaryotic domain. Tiara receives a temporary FASTA with the original contig
IDs as headers, so depth annotations embedded in MetaBAT2 headers cannot shift
its output columns. An empty contig or a missing assignment for a contig of
at least 1,000 bp fails classification. Shorter contigs contribute to the
total-base denominator. For short-read refinement runs, eligible candidates from
the upstream binners also receive the domain check. For input contigs plus BAM,
`--enable_metabat2 --fungal_catalog` adds a MetaBAT2 candidate set alongside
QuickBin and REMAG. Source-specific IDs
and quality events preserve the origin of each candidate. A supplied MAG enters directly at quality assessment. Fungal
catalogue eligibility requires a numeric EukCC estimate, fungal lineage in
the EukCC report, and the configured `--fungal_min_completeness` and
`--fungal_max_contamination` thresholds (defaults 50 and 10 percent).
`auto/status.tsv` records absent estimates, unconfirmed lineage, threshold
failures and representative IDs with the originating sample and library.
A declared fungal label directs the quality route. The catalogue admission
uses the EukCC lineage. EukCC's placement estimates and the catalogue
thresholds require independent validation on the study's fungal controls.

The workflow dereplicates the eligible fungal and prokaryotic genomes
separately, then maps each read library competitively against their combined
representatives. After ANI clustering, any pair of representatives that
still assigns the same original contig from the same assembly to both bins
is withheld from joint quantification. The quality results remain available.
`auto/quant_catalog/assembly_overlap.tsv` lists shared contig counts and
bases and `withheld_representatives.tsv` records the affected IDs. Identically
named contigs in independent assemblies do not constitute shared origin.
Disjoint fragments of a source genome can survive dereplication. Report unique
source genomes against independent truth when assessing recovery.
`auto/quant_catalog/catalogue_members.tsv` lists each
representative's source catalogue. CoverM normalizes each genome's mean
coverage to the sum of catalogue genome coverages and scales the result by
the fraction of mapped reads. When both source genomes have full references
and read lengths are equal, divide each known source read count by its
genome length before comparing percentages. Record the raw read fractions
separately. [CoverM method](https://pmc.ncbi.nlm.nih.gov/articles/PMC11993303/). A MAG or contigs+BAM input alone has no associated
raw-read abundance measurement. Read-backed measurements for its representative
appear under the corresponding read libraries. The `auto/input_libraries.tsv`
table connects output identifiers to biological samples and their library
lineage. Downstream export writes `measurement_metadata.tsv` and carries the
same sample IDs into BIOM, phyloseq and AnnData. When the input ledger or catalogue identifies an entire missing read library or genome, the TSV retains its column or row as NA and the export receipt lists missing tables. Only a fully observed matrix is eligible for BIOM.

For additional analyses use the direct commands below.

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
./scripts/metaverity core grouped.csv --assembly_mode grouped --enable_bin_refine
```

Each sample is aligned back to its group's assembly and binned using that
sample's alignments. Use `v1_coassembly/` for the shared contigs and
`auto/status.tsv` for the individual sample records.

MetaVerity samples up to 16 FASTQ records to recognize PacBio CCS and ONT headers.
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
| `community` | MICOM uses the same catalogue IDs in the CoverM table and CarveMe models. MetaVerity enables `gem` automatically. | Reads and `--micom_medium` pointing to a tab-delimited file with `reaction` and `flux` columns. |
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

The full preset reads `micom_medium.tsv` from `METAVERITY_DB_ROOT` when the input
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
./scripts/metaverity core hifi.fastq.gz --read_type hifi --lr_assembler myloasm \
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

Reuse existing databases by placing them under `METAVERITY_DB_ROOT` or by supplying
individual paths. The [setup command](commands.md) prepares the core databases
(Sylph, geNomad and CheckM2). Prepare the additional entries for the analyses
you select.

| Entry under `METAVERITY_DB_ROOT` | Override | Used by |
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

After a successful saved-plan run, `results/.metauq/execution_receipt.json`
records the plan ID, trace and status-table digests, observed stages, and the
number of validated library inputs. Verification checks the task trace against
the required and conditional stages. A failed verification exits nonzero.
