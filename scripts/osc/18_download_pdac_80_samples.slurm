#!/usr/bin/env bash
#SBATCH --job-name=metauq_pdac_dl
#SBATCH --account=PCON0721
#SBATCH --partition=nextgen
#SBATCH --array=1-80%12
#SBATCH --time=02:00:00
#SBATCH --cpus-per-task=2
#SBATCH --mem=4G
#SBATCH --output=/fs/ess/PCON0721/Ke_lab/Elias/MetaUQ/logs/18_pdac_dl_%A_%a.out
#SBATCH --error=/fs/ess/PCON0721/Ke_lab/Elias/MetaUQ/logs/18_pdac_dl_%A_%a.err

# Downloads balanced 80-sample Kartal 2022 PDAC Discovery (40 Spain) + Validation (40 Germany)
# paired-end shotgun FASTQs to /fs/scratch with automatic resume (`curl -C -`) and gzip integrity check.

set -euo pipefail
ESS="/fs/ess/PCON0721/Ke_lab/Elias/MetaUQ"
SCRATCH="/fs/scratch/PCON0721/MetaUQ"
MANIFEST="${ESS}/benchmark/pdac_kartal_2022/pdac_cross_cohort_manifest.tsv"
OUT_DIR="${SCRATCH}/pdac_kartal_2022/fastq"
mkdir -p "${OUT_DIR}"

LINE_NUM=$((SLURM_ARRAY_TASK_ID + 1))
ROW=$(sed -n "${LINE_NUM}p" "${MANIFEST}")
[ -z "${ROW}" ] && { echo "No row at line ${LINE_NUM}"; exit 0; }

SID=$(echo "${ROW}" | cut -f1)
COHORT=$(echo "${ROW}" | cut -f4)
URL1=$(echo "${ROW}" | cut -f9)
URL2=$(echo "${ROW}" | cut -f10)

F1="${OUT_DIR}/${SID}_1.fastq.gz"
F2="${OUT_DIR}/${SID}_2.fastq.gz"

echo "Downloading ${SID} (${COHORT})..."
if [ ! -s "${F1}" ] || ! gzip -t "${F1}" 2>/dev/null; then
  curl -fL --retry 5 --retry-delay 5 -C - -o "${F1}.tmp" "${URL1}"
  gzip -t "${F1}.tmp"
  mv "${F1}.tmp" "${F1}"
fi
if [ ! -s "${F2}" ] || ! gzip -t "${F2}" 2>/dev/null; then
  curl -fL --retry 5 --retry-delay 5 -C - -o "${F2}.tmp" "${URL2}"
  gzip -t "${F2}.tmp"
  mv "${F2}.tmp" "${F2}"
fi

echo "[VERIFIED] ${SID}: $(ls -lh "${F1}" "${F2}")"
