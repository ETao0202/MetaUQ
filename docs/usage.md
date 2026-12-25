# Usage Guide

For automatic analysis from paired or long reads, accessions, contigs or MAGs,
start with the [one-command guide](commands.md#run-everything-with-one-command).
This page covers the original `v1_stack` workflow, `plugin_only` for existing
nf-core/mag results, and [standalone analyses](#8-standalone-analyses).

---

## 1. Input Formats

### Option A: Local Samplesheet (`--input samplesheet.csv`)
```csv
sample_id,fastq_1,fastq_2,group_id,long_reads
S01,/data/S01_R1.fastq.gz,/data/S01_R2.fastq.gz,cohort_A,
S02,/data/S02_R1.fastq.gz,/data/S02_R2.fastq.gz,cohort_A,
```
For short-read `--assembly_mode grouped` with a sample sheet, provide a
nonempty `group_id` for every sample. Use `--assembly_mode coassembly` to assemble
all samples together. Provide `long_reads` when using `--read_type hifi|ont|hybrid`.

For cohort checks, pass `--manifest manifest.tsv` with the following columns.
Match sample and group IDs to the sample sheet when supplying both files.

```tsv
sample_id	group_id	subject_id	split	abundance_denominator	reference_version
S01	cohort_A	subject_1	train	sequence_pct	gtdb_r220
S02	cohort_A	subject_2	val	sequence_pct	gtdb_r220
```


### Option B: Direct SRA / ENA Auto-Fetch (`--sra` or `--sra_list`)
```bash
nextflow run main.nf -profile docker --mode v1_stack --tier core \
    --sra DRR032968 \
    --sylph_db /data/metauq_dbs/gtdb-r220-c200-dbv1.syldb \
    --genomad_db /data/metauq_dbs/genomad_db \
    --checkm2_db /data/metauq_dbs/checkm2_db \
    --reference_candidates /data/candidates.txt \
    --ref_genome_dir /data/ref_genomes \
    --outdir ./metauq_public_run -resume
```

---

## 2. Running by Tier Preset (`--tier`)

Choose a preset with `--tier core|clinical|gem_strain|frontier|full`. Start
with the [core tutorial](tutorial.md#4-run-the-short-read-core).
The [module catalogue](modules.md) lists activation, dependencies and common
parameter defaults.


---

## 3. Long-read assembly with paired short-read evidence

Provide `fastq_1` and `fastq_2` for profiling and binning and `long_reads`
for metaFlye assembly for every sample. Choose `hifi` for PacBio HiFi or
`ont` for high-quality ONT reads. `hybrid` uses the ONT assembly preset
and the same paired short-read evidence stages. Use the same
[`core.yml` database settings](tutorial.md#4-run-the-short-read-core).

```bash
nextflow run . -profile apptainer -params-file core.yml \
  --read_type hifi --input lr_samplesheet.csv --outdir hifi_paired
nextflow run . -profile apptainer -params-file core.yml \
  --read_type hybrid --input hybrid_samplesheet.csv --outdir ont_paired
```

## 4. Audit existing `nf-core/mag` outputs
```bash
nextflow run main.nf -profile plugin_nfcore,docker \
    --input /path/to/existing_cohort_outputs \
    --fp_budget 0.01 --pathway_tau 0.30 \
    --outdir ./metauq_audit_out
```

## 5. Standalone `metaverity` CLI commands

Install the [Python CLI](installation.md#install-the-standalone-python-cli)
and run `metaverity --help` to see the subcommands. Each subcommand has its own
`--help` with required inputs and output flags.

| Command | Purpose |
| --- | --- |
| `metaverity doctor` | Check runtimes, databases and study inputs |
| `metaverity make-samplesheet` | Create a paired FASTQ CSV for modes that use one |
| `metaverity preflight-guard` | Check sample grouping, abundance denominators, database versions and study splits |
| `metaverity ingest-nfcore-mag` | Convert an nf-core/mag result directory to MetaVerity plugin inputs |
| `metaverity prune-decoys` | Select reference candidates using a Sylph profile |
| `metaverity forecast-recovery` | Estimate functional recovery from a Sylph profile |
| `metaverity calibrate-replicon` | Summarize replicon recovery from existing contig evidence |
| `metaverity calibrate-pathways` | Apply the pathway evidence threshold to existing scores |
| `metaverity compare-references` | Compare matching full and pruned abundance tables |
| `metaverity plan-reference-review` | Select samples for a limited number of full-reference comparisons |
| `metaverity audit-assemblies` | Summarize assembly and bin membership across workflows |
| `metaverity audit` | Write a machine-readable cohort evidence summary |
| `metaverity verify-stage` | Validate an output and write a SHA-256 receipt |
| `metaverity inspect-recovery` | Summarize completed, failed and retried tasks from logs |

## 6. Compare full and pruned references

With the normal `v1_stack` inputs and databases, set `compare_references: true`
in a YAML file passed with `-params-file`.
MetaVerity runs the same CoverM task with the same cleaned read pair and settings for
both catalogues. Each candidate accession must resolve to one nonempty FASTA in
`--ref_genome_dir`. Files can be named by accession or accession plus an underscore
suffix, with `.fna`, `.fa`, or `.fasta` extensions.

Supply `--reference_truth truth.tsv` to score a benchmark against sample-level
presence and absence labels. The TSV has three columns:

```tsv
sample_id	accession	status
S01	GCF_000001.1	present
S01	GCF_000002.1	absent
```

The pipeline writes a per-sample summary, per-accession detail, and JSON under
`v1_reference_comparison/`. The cohort JSON includes the mapping and truth states. Incomplete or unavailable truth leaves metrics requiring complete
labels blank. A missing expected CoverM row fails validation. Samples with
no retained reference or no assigned reads carry explicit evidence states.

The known-absent share divides counts assigned to labeled absent references by
the total counts assigned in that arm. Known-present detection uses any positive
count. These metrics measure catalogue-level read assignment and presence.

To validate parameter types, ranges, and enumerations before launching, run the
optional nf-schema preflight with the same parameter and profile arguments:

```bash
printf 'mode: v1_stack\ncompare_references: true\n' > comparison.yml
nextflow run validate_params.nf -plugins nf-schema@2.0.0 -params-file comparison.yml
```

The preflight requires the nf-schema plugin. The main workflow supports offline
execution and performs its own entrypoint checks. See the
[reference comparison benchmark](../benchmark/reference_comparison/README.md)
for an executable sample and observed metrics.

### Budgeted reference review

Set `--reference_review_limit 10` to run the full reference arm for up to ten
samples. The planner prioritizes samples with no retained reference, followed
by samples with Sylph-observed references that were pruned and samples above
`--reference_review_threshold`. Identical catalogues skip the comparison.
The threshold defaults to `0.10` and applies to the observed attribution score.
This score is a heuristic. The limit caps samples sent for review, and actual
CPU usage depends on the inputs. Every sample receives a decision in
`reference_review_plan.tsv`. Accuracy among selected samples describes that
subset. Use the exhaustive comparison to measure missed cases.

## 7. Compare assembly evidence and inspect recovery

Use `metaverity audit-assemblies --manifest assemblies.tsv --output evidence.tsv`.
The manifest has one row per assembly and binner with these columns:

```tsv
run_id	workflow	assembly_id	samples	assembler	binner	contigs	bin_evidence	bin_source
baseline	nf-core/mag	MEGAHIT-S1	S1	MEGAHIT	SemiBin2	S1.contigs.fa.gz	nfcore_map	contig_to_bin_map.tsv
candidate	MetaUQ	S1	S1	MEGAHIT	SemiBin2	S1_contigs.fa	metauq_map	S1_contig2bin.tsv
```

Paths are relative to the manifest or absolute. List every sample in a shared
assembly using a comma-separated `samples` field. The contigs input accepts
FASTA (including gzip) or a TSV of contig IDs and lengths. For a third workflow
with published bins, set `bin_evidence` to `bin_fastas` and provide a dedicated
directory for one assembly and binner. Missing membership leaves bin metrics
blank. Compare only identical sample sets, and record the assembler and binner
used for each run. These metrics describe assembled and binned sequence yield.

To inspect execution failures:

```bash
sacct -j "$JOB_IDS" -P --format=JobIDRaw,State,ReqMem,MaxRSS > accounting.psv
metaverity inspect-recovery --trace execution_trace.tsv --accounting accounting.psv --output recovery.json
```

The command reports completed and cached tasks, reconciles failures with
available scheduler evidence, and records recovery actions. Exit 137 alone
leaves the cause unresolved. Any execution retry uses the existing Nextflow
policy or a user-initiated resume.

## 8. Standalone analyses

These commands select the current `main` branch. Record the workflow revision
shown by Nextflow and use it with `-r` to repeat the same version later.
The examples use Apptainer on Linux x86-64. On a Docker workstation, use
`-profile docker`. The listed images are Linux x86-64 builds. On Apple
Silicon, Docker Desktop needs x86-64 emulation for these tools. On a Slurm cluster, use
[`-profile slurm,apptainer`](tutorial.md#slurm-cluster) with your site's account and partition.

### Assemble long reads with myloasm

Use the current `main` workflow to print the command guide and presets.

```bash
nextflow run ETao0202/MetaUQ -r main -latest --help
nextflow run ETao0202/MetaUQ -r main -latest --list_longread_presets
```

Create a `longreads.csv` file with one FASTQ per sample. Use absolute paths
or paths relative to the sample sheet. Gzip-compressed FASTQs are supported.
Pick `hifi` for PacBio HiFi or `ont` for ONT R10.4.

```csv
sample_id,long_reads
S01,reads/S01.fastq.gz
S02,reads/S02.fastq.gz
```

```bash
nextflow run ETao0202/MetaUQ -r main -profile apptainer \
  --mode longread_assembly --read_type hifi --input longreads.csv \
  --outdir myloasm_run
```

Look in `myloasm_run/longread_assembly` for `<sample>_contigs.fa` and
`<sample>_assembly.gfa`. This stage uses no external database.
See the [myloasm usage guide](https://myloasm-docs.github.io/usage/) for read
quality expectations and memory considerations.

### Choose a long-read preset or tools

| `--lr_preset` | Reads | Assembly | Binning |
| --- | --- | --- | --- |
| `hifi-assembly` | PacBio HiFi | myloasm | Assembly files |
| `hifi-bins` | PacBio HiFi | metaMDBG | QuickBin after minimap2 and SAMtools |
| `ont-assembly` | High-quality ONT R10.4 | metaFlye | Assembly files |
| `ont-bins` | High-quality ONT R10.4 | metaFlye | QuickBin after minimap2 and SAMtools |

```bash
nextflow run ETao0202/MetaUQ -r main -profile apptainer \
  --mode longread_assembly --lr_preset hifi-bins --input longreads.csv \
  --outdir hifi_bins
```

Override the assembler with `--lr_assembler myloasm|flye|metamdbg|hifiasm_meta`
or select one with an explicit `--read_type`. hifiasm-meta accepts HiFi reads.
For a small hifiasm-meta test, add `--lr_hifiasm_bloom_bits 0` to disable
its Bloom filter. For large datasets, match tool memory settings to the
sample and available resources.

Select `--lr_binner quickbin` for coverage-based binning or
`--lr_binner semibin2` for SemiBin2's long-read mode. SemiBin2 needs at
least four contigs that meet its length filter. `--lr_binner none` selects
assembly alone, including when you override a binning preset. Binning maps
the same reads back to their sample assembly and writes FASTAs and a
contig-to-bin TSV under `longread_binning/<sample>/<binner>/`. Add
`--save_lr_alignments` to publish the sorted BAM and BAI under
`longread_mapping/`. Candidate bins can be evaluated with a genome-quality
tool or scored against known truth.

The contig FASTAs are under `longread_assembly/`. myloasm, Flye and
hifiasm-meta also publish GFA. The metaMDBG wrapper publishes its primary
contig FASTA. Use a different `--outdir` for each comparison arm.

### Bin existing contigs with QuickBin

Supply a FASTA and one BAM of reads aligned to that assembly. MetaVerity compares
the BAM reference names and lengths with the FASTA before running QuickBin.
Use a separate output directory for each assembly.

```bash
nextflow run ETao0202/MetaUQ -r main -profile apptainer \
  --mode contig_binning --input contigs.fa.gz --bam aligned.sorted.bam \
  --outdir quickbin_run
```

Look in `quickbin_run/contig_binning` for `bins/`,
`bin_assignments.tsv` and `quickbin_report.tsv`. A run with no retained bins
has a header-only assignments table. The native report includes QuickBin's own
annotations. Use independent quality assessment for microbial MAG reporting.
See [QuickBin documentation](https://bbmap.org/tools/quickbin) for clustering defaults.

### Assess eukaryotic MAG quality with EukCC

On a Linux machine with access to the database server, prepare the EukCC 2
database once using the pinned container. Its default November 2026 database
download is approximately 6.6 GB compressed. Allow additional space for extraction.

```bash
mkdir -p eukcc_databases
apptainer exec docker://quay.io/biocontainers/eukcc:2.3.1--pyhdfd78af_0 \
  eukcc download_db --out "$PWD/eukcc_databases"
```

With Docker, mount the download directory so the extracted files are
available to subsequent Nextflow runs.

```bash
mkdir -p eukcc_databases
docker run --rm --platform linux/amd64 --user "$(id -u):$(id -g)" \
  --volume "$PWD/eukcc_databases:/db" quay.io/biocontainers/eukcc:2.3.1--pyhdfd78af_0 \
  eukcc download_db --out /db
```

Set `EUKCC_DB` to the extracted database directory printed by the command.
For Docker, use the corresponding host path under `eukcc_databases`.
The directory must contain `db_base/db_info.json`. You can also use a
compatible site-managed copy. Provide a folder of eukaryotic DNA FASTAs with one file
per MAG (`.fa`, `.fna`, `.fasta`, or their gzip-compressed variants).

```bash
nextflow run ETao0202/MetaUQ -r main -profile apptainer \
  --mode euk_quality --input eukaryotic_mags --eukcc_db "$EUKCC_DB" \
  --outdir eukcc_run
```

Look in `eukcc_run/euk_quality` for one `<mag>_eukcc.tsv` per genome.
EukCC reports `NA` where it cannot estimate completeness or contamination.
See the [EukCC documentation](https://eukcc.readthedocs.io/en/latest/)
and [MetaVerity verification scope](verification.md).
