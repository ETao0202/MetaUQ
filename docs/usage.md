# Usage Guide

MetaUQ v1.0.0 runs in two modes:
1. **`--mode v1_stack`** — Complete end-to-end 6-tier shotgun metagenomics workflow (from local FASTQ or SRA/ENA accessions to calibrated MAGs, virome, plasmidome, AMR/AMP rescue, and cohort HTML audit).
2. **`--mode plugin_only`** — Zero-invasion calibration layer attached directly onto existing `nf-core/mag`, `TOFU-MAaPO`, or custom outputs.

---

## 1. Input Formats

### Option A: Local Samplesheet (`--input samplesheet.csv`)
```csv
sample_id,fastq_1,fastq_2,group_id,long_reads
S01,/data/S01_R1.fastq.gz,/data/S01_R2.fastq.gz,cohort_A,
S02,/data/S02_R1.fastq.gz,/data/S02_R2.fastq.gz,cohort_A,
```
`group_id` (for `--assembly_mode grouped`) and `long_reads` (for `--read_type hifi|ont|hybrid`) are optional columns.

### Option B: Direct SRA / ENA Auto-Fetch (`--sra` or `--sra_list`)
```bash
nextflow run main.nf -profile docker,v1_gut \
    --sra ERR9190637,ERR9190638 \
    --sylph_db /data/metauq_dbs/gtdb-r220-c200-dbv1.syldb \
    --genomad_db /data/metauq_dbs/genomad_db \
    --checkm2_db /data/metauq_dbs/checkm2_db \
    --reference_candidates /data/candidates.txt \
    --ref_genome_dir /data/ref_genomes \
    --outdir ./pdac_results -resume
```

---

## 2. Running by Tier Preset (`--tier`)

| Preset | Activated Modules | Example Command |
| :--- | :--- | :--- |
| **`core`** (default) | FastQC + MultiQC, Host clean, Sylph, Zero-shot Forecast, Decoy Pruning, CoverM, MEGAHIT, strobealign, SemiBin2, geNomad, CheckM2, `skani` 95% ANI nrMAG catalog, Replicon Rescue, Cohort HTML Audit | `nextflow run main.nf --mode v1_stack --tier core ...` |
| **`clinical`** | Core + AMRFinderPlus (with unbinned plasmid AMR rescue), MOB-suite, COMEBin + Binette, GUNC, GTDB-Tk, DRAM, gutSMASH + dbCAN3, CheckV + iPHoP | `nextflow run main.nf --mode v1_stack --tier clinical ...` |
| **`gem_strain`** | Core + CarveMe/gapseq + MICOM community FBA, Bakta + Panaroo, inStrain + CoPTR, MetaPhlAn 4 | `nextflow run main.nf --mode v1_stack --tier gem_strain ...` |
| **`frontier`** | Core + Macrel (unbinned plasmid AMP rescue), PhaseFinder (DNA invertons), MetaCHIP (HGT), SpacePHARER (CRISPR–phage hosts) | `nextflow run main.nf --mode v1_stack --tier frontier ...` |
| **`full`** | All 6 Tiers (Core + Clinical + GEM/Strain + Eukaryotes + Frontier) | `nextflow run main.nf --mode v1_stack --tier full ...` |

Individual modules can also be toggled independently on top of `core`, e.g.:
```bash
nextflow run main.nf --mode v1_stack --tier core --enable_amr --enable_amp --enable_virome_host ...
```

---

## 3. Long-read assembly with paired short-read evidence

Provide `fastq_1` and `fastq_2` for profiling and binning and `long_reads`
for metaFlye assembly for every sample. Choose `hifi` for PacBio HiFi or
`ont` for high-quality ONT reads. `hybrid` uses the ONT assembly preset
and the same paired short-read evidence stages. This route has stub coverage.

```bash
nextflow run main.nf --mode v1_stack --read_type hifi --input lr_samplesheet.csv ...
nextflow run main.nf --mode v1_stack --read_type hybrid --input hybrid_samplesheet.csv ...
```

## 4. Zero-Invasion Plugin Mode (Attach to `nf-core/mag` or `TOFU-MAaPO`)
```bash
nextflow run main.nf -profile plugin_nfcore,docker \
    --input /path/to/existing_cohort_outputs \
    --fp_budget 0.01 --pathway_tau 0.30 \
    --outdir ./metauq_audit_out
```

## 5. Standalone `metauq` CLI Commands
```bash
metauq doctor                    # Preflight environment & tool verification
metauq prune-decoys ...          # Sylph-gated pre-mapping decoy pruning
metauq forecast-recovery ...     # Zero-shot pre-assembly MAG/KO recall forecast
metauq calibrate-replicon ...    # Replicon-aware unbinned plasmid/AMR/AMP rescue
metauq calibrate-pathways ...    # FP-budgeted Empirical Bayes pathway calibration
metauq audit ...                 # Unified cohort JSON ledger + interactive HTML report
metauq verify-stage ...          # SHA-256 deliverable integrity receipt
metauq compare-references ...    # Compare paired CoverM tables and optional truth labels
```

## 6. Compare full and pruned references

With the normal `v1_stack` inputs and databases, set `compare_references: true`
in a YAML file passed with `-params-file`.
MetaUQ runs the same CoverM task with the same cleaned read pair and settings for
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
`v1_reference_comparison/`. The cohort JSON and HTML surface the mapping and
truth states. Incomplete or unavailable truth leaves metrics requiring complete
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

Use `metauq audit-assemblies --manifest assemblies.tsv --output evidence.tsv`.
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
metauq inspect-recovery --trace execution_trace.tsv --accounting accounting.psv --output recovery.json
```

The command reports completed and cached tasks, reconciles failures with
available scheduler evidence, and records recovery actions. Exit 137 alone
leaves the cause unresolved. Any execution retry uses the existing Nextflow
policy or a user-initiated resume.
