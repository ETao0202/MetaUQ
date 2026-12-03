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

## 3. Long-Read (HiFi / ONT) & Hybrid Assembly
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
```
