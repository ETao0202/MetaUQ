#!/usr/bin/env bash
#SBATCH --job-name=metauq_pdac_manifest
#SBATCH --account=PCON0721
#SBATCH --partition=nextgen
#SBATCH --time=01:00:00
#SBATCH --cpus-per-task=4
#SBATCH --mem=8G
#SBATCH --output=/fs/ess/PCON0721/Ke_lab/Elias/MetaUQ/logs/17_pdac_manifest_%j.out
#SBATCH --error=/fs/ess/PCON0721/Ke_lab/Elias/MetaUQ/logs/17_pdac_manifest_%j.err

# Stage 5 Kickoff:
# Queries ENA Portal API for Kartal et al. 2022 (Gut) Spanish PDAC Discovery (PRJEB38625)
# and German PDAC Independent Validation (PRJEB42013) shotgun metagenome run manifests,
# plus clones Ke Lab's ParSlet (Bioinformatics 2026) repo to /fs/scratch for downstream validation.

set -euo pipefail
ESS="/fs/ess/PCON0721/Ke_lab/Elias/MetaUQ"
SCRATCH="/fs/scratch/PCON0721/MetaUQ"
PDAC_DIR="${ESS}/benchmark/pdac_kartal_2022"
mkdir -p "${PDAC_DIR}" "${SCRATCH}/pdac_kartal_2022/fastq" "${SCRATCH}/external_tools"

for PROJ in PRJEB38625 PRJEB42013; do
  curl -sS "https://www.ebi.ac.uk/ena/portal/api/filereport?accession=${PROJ}&result=read_run&fields=study_accession,sample_accession,secondary_sample_accession,run_accession,library_strategy,library_layout,read_count,base_count,fastq_ftp,sample_alias,sample_title&format=tsv" \
    > "${PDAC_DIR}/${PROJ}_ena_runs.tsv"
  echo "${PROJ}: $(wc -l < "${PDAC_DIR}/${PROJ}_ena_runs.tsv") lines"
done

if [ ! -d "${SCRATCH}/external_tools/ParSlet" ]; then
  git clone --depth 1 https://github.com/KelabatOSU/Feature_selection.git "${SCRATCH}/external_tools/ParSlet" || true
fi

ls -lh "${PDAC_DIR}" "${SCRATCH}/external_tools/ParSlet" 2>/dev/null || true
