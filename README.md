# MetaUQ v1.0.0

**An Evidence-Calibrated, 6-Tier Modular Nextflow DSL2 Shotgun Metagenomics Platform**

[![Version](https://img.shields.io/badge/version-v1.0.0-blue.svg)](CHANGELOG.md)
[![Nextflow](https://img.shields.io/badge/nextflow%20DSL2-%E2%89%A523.10.0-23aa62.svg)](https://www.nextflow.io/)
[![License: MIT](https://img.shields.io/badge/License-MIT-yellow.svg)](LICENSE)

**MetaUQ** is a production-grade, resumable Nextflow DSL2 pipeline and zero-dependency Python calibration engine for short-read, long-read (PacBio HiFi / ONT), and hybrid shotgun metagenomics (WMS). It runs either as a **complete end-to-end 6-tier WMS stack (`--mode v1_stack`)** or as a **zero-invasion calibration plugin (`--mode plugin_only`)** attached directly onto existing `nf-core/mag` or `TOFU-MAaPO` outputs.

---

## Why MetaUQ? Comparison vs. TOFU-MAaPO (*Nature Communications* 2026)

| Capability | [TOFU-MAaPO](https://github.com/ikmb/TOFU-MAaPO) (*Nat Commun* 2026) | **MetaUQ v1.0.0** |
| :--- | :---: | :---: |
| **Root Nextflow DSL2 + Direct SRA/ENA Auto-Fetch (`--sra`)** | Yes | **Yes** |
| **Pre/Post-QC (`FastQC` + `fastp` + `MultiQC`) & Host Removal** | Yes | **Yes** (`minimap2` or `Hostile`) |
| **Assembly Modes (Single / Grouped / Co-Assembly)** | Short-read only | **Short-read + Long-read (HiFi/ONT) + Hybrid** (`metaMDBG`, `metaFlye`, `Polypolish`) |
| **Modern MAG Quality & Dereplication** | CheckM1 + MAGScoT | **CheckM2 + `Binette` + `GUNC` + `skani` 95% ANI nrMAG** (`0.40s` on 408 MAGs) |
| **Zero-Shot Pre-Assembly MAG/KO Forecast (`Assembly Readiness Grade`)** | No | **Yes** (`r = 0.9773` on 20 real PDAC patients) |
| **Pre-Mapping Strain-Decoy Pruning** | No | **Yes** (`-84.3%` decoy read share, `-81.0%` L1 error) |
| **Virome, Plasmidome & Unbinned Clinical AMR/AMP Rescue** | No | **Yes** (`geNomad` + `CheckV` + `iPHoP` + `AMRFinderPlus` + `Macrel`) |
| **FP-Budgeted Pathway Completeness Calibration** | No | **Yes** (`1.10%` absent-module FPR, 21.4× lower than baseline) |
| **GEMs / Community FBA / Strains / Eukaryotes / Frontier Niche** | No | **Yes** (`CarveMe`/`gapseq`→`MICOM`, `inStrain`/`CoPTR`, `Tiara`, `PhaseFinder`, `MetaCHIP`, `SpacePHARER`) |
| **Per-Stage SHA-256 Receipts & Stage 3 Anti-Leakage Clinical Guardrails** | No | **Yes** (`metauq verify-stage` + `metauq audit` HTML/JSON ledger) |

---

## Architecture Overview

```mermaid
flowchart LR
    IN["FASTQ samplesheet / --sra"] --> QC["FastQC + fastp/Hostile + MultiQC"]
    QC --> SYLPH["Sylph GTDB-R220"]
    SYLPH --> FORE["MetaUQ Zero-Shot Forecast<br/>(Assembly Grade A/B/C/Skip)"]
    SYLPH --> PRUNE["MetaUQ Prune Decoys"] --> MAP["CoverM Competitive Map"]
    QC --> ASM["MEGAHIT / metaMDBG / metaFlye+Polypolish"]
    ASM --> ALIGN["strobealign + samtools quickcheck"]
    ALIGN --> BIN["SemiBin2 (+ COMEBin + Binette)"]
    BIN --> QCMAG["CheckM2 + GUNC + GTDB-Tk + skani nrMAG"]
    ASM --> GENO["geNomad (Virome + Plasmidome)"]
    ASM --> RESCUE["AMRFinderPlus + Macrel AMPs"]
    BIN & GENO & RESCUE --> REPCAL["MetaUQ Replicon Rescue"]
    GENO --> VHOST["MOB-suite / CheckV+iPHoP / SpacePHARER"]
    QCMAG --> FRONT["DRAM / gutSMASH / CarveMe→MICOM / Bakta+Panaroo / MetaCHIP"]
    FORE & PRUNE & REPCAL --> AUDIT["MetaUQ Cohort Ledger + HTML Report + ParSlet Export"]
```

---

## Verified Benchmark Highlights

- **Zero-Shot Pre-Assembly Forecasting (20 Real PDAC Patients, [Kartal et al. 2022](https://gut.bmj.com/content/71/7/1359))**: Mean predicted MQ/HQ MAGs **`21.1`** vs. observed CheckM2 ground truth **`20.4`** (**Pearson `r = 0.9773`**).
- **20-Patient PDAC Virome, Plasmidome, nrMAG & Dual AMR+AMP Rescue**: `911` SemiBin2 MAGs → `408` MQ+HQ (`211` HQ + `197` MQ) → **`212` species-level `skani` nrMAGs** (`0.40s`); **`11,818` viral contigs**, **`9,690` plasmid contigs**, **`3,675` unbinned plasmids rescued**; **`83` clinical AMR genes (`11.1%`)** rescued across `15/20` (75%) patients (`NCBI AMRFinderPlus 4.2.7`); **`6` unbinned-plasmid AMPs** rescued across `4/4` (100%) pilot patients (`Macrel 1.6.1`).
- **Cross-Cohort Clinical Validation (Spain Discovery `n=38` → Germany Validation `n=11`, [ParSlet 2026](https://academic.oup.com/bioinformatics/article/42/7/btag371/8715497))**: Stage 3 guardrails `PASSED` (zero subject leakage); **`-37.0%`** species noise reduction while preserving Germany AUROC (`0.7667`) and `75.0%` sign concordance.
- **Pre-Mapping Decoy Pruning & Pathway Calibration**: Decoy share reduced from `10.70%` → **`1.69%` (`-84.3%`)**; Zymo 240-MAG absent-module FPR **`1.10%`** vs. `23.56%` (**21.4× lower**).
- **Resumable Overhead**: End-to-end Nextflow DSL2 `-resume` verified (`21/21` tasks `CACHED`, MetaUQ calibration overhead `<0.5s` / `<22 MB`).

---

## Quick Start

### 1. Run the <1-Minute Smoke Test (No Heavy Databases Required)
```bash
pip install -e .
nextflow run main.nf -profile test
```

### 2. Run End-to-End directly from SRA/ENA (`--sra`) or Local Samplesheet (`--input`)
```bash
# Download core databases (~19 GB: Sylph GTDB-R220, geNomad, CheckM2)
bash scripts/metauq_download_dbs.sh --db-dir ./metauq_dbs --tier core

# Run Clinical + AMP Frontier Stack on SRA accessions with Docker/Apptainer
nextflow run main.nf -profile docker,v1_gut \
    --sra ERR9190637,ERR9190638 \
    --sylph_db ./metauq_dbs/gtdb-r220-c200-dbv1.syldb \
    --genomad_db ./metauq_dbs/genomad_db \
    --checkm2_db ./metauq_dbs/checkm2_db \
    --reference_candidates ./candidates.txt \
    --ref_genome_dir ./ref_genomes \
    --outdir ./results_pdac -resume
```

### 3. Select Any Modular Tier (`--tier`)
- `--tier core`: FastQC/MultiQC, Host Clean, Sylph, Forecast, Decoy Pruning, CoverM, MEGAHIT, strobealign, SemiBin2, geNomad, CheckM2, `skani` nrMAG, Replicon Rescue, Cohort HTML Audit
- `--tier clinical`: Core + `AMRFinderPlus`, `MOB-suite`, `COMEBin` + `Binette`, `GUNC`, `GTDB-Tk`, `DRAM`, `gutSMASH` + `dbCAN3`, `CheckV` + `iPHoP`
- `--tier gem_strain`: Core + `CarveMe`/`gapseq` → `MICOM`, `Bakta` + `Panaroo`, `inStrain` + `CoPTR`, `MetaPhlAn 4`
- `--tier frontier`: Core + `Macrel` (plasmid AMP rescue), `PhaseFinder` (invertons), `MetaCHIP` (HGT), `SpacePHARER` (CRISPR–phage hosts)
- `--tier full`: All 6 tiers enabled simultaneously (`--read_type hifi|ont|hybrid` activates Tier 5 Long-Read/Hybrid assembly)

---

## Documentation
- [Installation & Database Setup](docs/installation.md)
- [Usage Guide & CLI Reference](docs/usage.md)
- [6-Tier Module Catalog](docs/modules.md)
- [Output Directory & SHA-256 Receipts](docs/output.md)
- [Changelog (`v1.0.0`)](CHANGELOG.md)
- [Research Notes & Phase 0 Validation Logs](docs/research/)

## Repository Layout

```text
MetaUQ/
├── main.nf                     # Root Nextflow DSL2 entrypoint (v1_stack & plugin_only)
├── nextflow.config             # Profiles (docker, apptainer, conda, slurm_apptainer, osc_mamba, test)
├── nextflow_schema.json        # Standardized parameter schema
├── VERSION / CHANGELOG.md      # Release v1.0.0 metadata
├── pyproject.toml              # Zero-dependency `metauq` Python package & CLI
├── nextflow/                   # DSL2 workflows & 6-tier modular process definitions
├── src/                        # Core Python calibration, forecasting, guardrails & audit engine
├── tests/                      # Unit tests, mathematical invariants & smoke cohort fixtures
├── containers/                 # Lightweight MetaUQ Dockerfile
├── scripts/                    # Database bootstrapper, OSC launcher & benchmark scripts
├── docs/                       # Installation, usage, module catalog, output guide & research notes
└── results/                    # Verified benchmark & PDAC clinical cohort summaries
```
