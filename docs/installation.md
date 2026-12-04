# Installation & Database Setup

## 1. Prerequisites
- **Nextflow** with a compatible Java runtime. CI uses Nextflow `24.04.4` and Java 17.
- **Container runtime** Docker, Apptainer, or Singularity. See the [tutorial](tutorial.md) for the tested profiles and platform requirements.
- **Python** `>= 3.10` (only needed if running the standalone `metauq` CLI outside containers — zero heavy third-party dependencies required for the core calibration CLI)

## 2. Install the Standalone `metauq` CLI (Optional / Zero-Dependency)
```bash
git clone https://github.com/ETao0202/MetaUQ.git
cd MetaUQ
pip install -e .
metauq doctor
```

## 3. Run Directly from GitHub (No Manual Clone Required)
```bash
# Run the fixture audit without downloading reference databases.
nextflow run ETao0202/MetaUQ -r v1.1.0 -profile test,docker
```

Use `test,apptainer` on a Linux shell with Apptainer installed. On native macOS,
use Docker Desktop. Run the public smoke test from a fresh directory so a local
checkout's configuration cannot override the tagged release.

## 4. Automated Reference Database Setup
MetaUQ ships an automated database bootstrapper (`scripts/metauq_download_dbs.sh`) covering Sylph GTDB-R220, geNomad, CheckM2, and optional clinical databases (AMRFinderPlus, CheckV, GUNC):

```bash
# Core Tier (~19 GB total)
bash scripts/metauq_download_dbs.sh --db-dir /data/metauq_dbs --tier core

# Clinical / Full Tier (adds AMRFinderPlus, CheckV, GUNC)
bash scripts/metauq_download_dbs.sh --db-dir /data/metauq_dbs --tier clinical
```

| Database | Required For | Approx. Size | CLI Flag |
| :--- | :--- | :---: | :--- |
| **Sylph GTDB-R220** | Tier 1 Profiling, Forecast & Decoy Pruning | ~13 GB | `--sylph_db` |
| **geNomad DB** | Tier 1 Virome & Plasmidome Rescue | ~3.1 GB | `--genomad_db` |
| **CheckM2 DIAMOND v3** | Tier 1 MAG quality checks and Tier 2 bin refinement | ~3.0 GB | `--checkm2_db` |
| **Host Index (T2T-CHM13)** | Optional Host Removal (`minimap2`) | ~3.2 GB | `--host_index` |
| **GTDB-Tk R220** | Tier 2 Taxonomy & Tier 6 MetaCHIP HGT | ~110 GB | `--gtdbtk_db` |
| **GUNC / CheckV / iPHoP / Bakta** | Tier 2–3 Optional Deep Modules | Varies | `--gunc_db`, `--checkv_db`, `--iphop_db`, `--bakta_db` |
