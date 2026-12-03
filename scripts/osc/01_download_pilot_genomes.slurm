#!/usr/bin/env bash
#SBATCH --job-name=metauq_dl_refs
#SBATCH --account=PCON0721
#SBATCH --partition=nextgen
#SBATCH --time=01:30:00
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=16G
#SBATCH --output=/fs/ess/PCON0721/Ke_lab/Elias/MetaUQ/logs/01_dl_refs_%j.out
#SBATCH --error=/fs/ess/PCON0721/Ke_lab/Elias/MetaUQ/logs/01_dl_refs_%j.err

# MetaUQ Phase 0 — Step 01: Download 46 Verified Complete Gut RefSeq Genomes
set -euo pipefail

ESS_ROOT="/fs/ess/PCON0721/Ke_lab/Elias/MetaUQ"
SCRATCH_ROOT="/fs/scratch/PCON0721/MetaUQ"
MANIFEST="${ESS_ROOT}/benchmark/reference_genome_manifest.tsv"
OUT_DIR="${ESS_ROOT}/data/ref_genomes"
CHECKSUM_DIR="${ESS_ROOT}/results/checksums"

mkdir -p "${OUT_DIR}" "${CHECKSUM_DIR}" "${SCRATCH_ROOT}/bin"
dataset_cli=$(command -v datasets || true)
if [[ -z "${dataset_cli}" ]]; then
  dataset_cli="${SCRATCH_ROOT}/bin/datasets"
  if [[ ! -x "${dataset_cli}" ]]; then
    curl -fLsS --retry 3 https://ftp.ncbi.nlm.nih.gov/pub/datasets/command-line/v2/linux-amd64/datasets \
      -o "${dataset_cli}.tmp"
    chmod +x "${dataset_cli}.tmp"
    mv "${dataset_cli}.tmp" "${dataset_cli}"
  fi
fi
"${dataset_cli}" --version

# Prepare and validate the complete package before exposing it to downstream jobs.
STAGING=$(mktemp -d "${OUT_DIR}/.download.XXXXXXXX")
trap 'rm -rf -- "${STAGING}"' EXIT
awk -F '\t' 'NR > 1 { print $1 }' "${MANIFEST}" > "${STAGING}/accessions.txt"
if [[ ! -s "${STAGING}/accessions.txt" ]]; then
  echo "No accession IDs in ${MANIFEST}" >&2
  exit 1
fi

"${dataset_cli}" download genome accession --inputfile "${STAGING}/accessions.txt" \
  --include genome,gff3,cds,protein,seq-report --no-progressbar \
  --filename "${STAGING}/metauq_pilot_refs.zip"
unzip -q "${STAGING}/metauq_pilot_refs.zip" -d "${STAGING}/ncbi_dataset_unpack"

shopt -s nullglob
while IFS= read -r acc; do
  acc_dir="${STAGING}/ncbi_dataset_unpack/ncbi_dataset/data/${acc}"
  fastas=("${acc_dir}/${acc}_"*_genomic.fna)
  if [[ ${#fastas[@]} -ne 1 || ! -s "${fastas[0]:-}" || ! -s "${acc_dir}/genomic.gff" ]]; then
    echo "Missing or ambiguous genome FASTA or GFF3 for ${acc}" >&2
    exit 1
  fi
done < "${STAGING}/accessions.txt"

if [[ -e "${OUT_DIR}/ncbi_dataset_unpack" ]]; then
  mv "${OUT_DIR}/ncbi_dataset_unpack" "${OUT_DIR}/ncbi_dataset_unpack.previous.${SLURM_JOB_ID:-$$}"
fi
mv "${STAGING}/ncbi_dataset_unpack" "${OUT_DIR}/"
mv "${STAGING}/metauq_pilot_refs.zip" "${STAGING}/accessions.txt" "${OUT_DIR}/"
find "${OUT_DIR}/ncbi_dataset_unpack/ncbi_dataset/data" -type f \
  \( -name 'GCF_*_genomic.fna' -o -name genomic.gff -o -name protein.faa \) -print0 \
  | sort -z | xargs -0 sha256sum > "${CHECKSUM_DIR}/reference_genomes.sha256.tmp"
mv "${CHECKSUM_DIR}/reference_genomes.sha256.tmp" "${CHECKSUM_DIR}/reference_genomes.sha256"
printf 'Verified all %s accession packages.\n' "$(wc -l < "${OUT_DIR}/accessions.txt")"
