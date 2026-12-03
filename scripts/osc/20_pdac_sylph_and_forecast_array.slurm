#!/usr/bin/env bash
#SBATCH --job-name=metauq_pdac_sylph
#SBATCH --account=PCON0721
#SBATCH --partition=nextgen
#SBATCH --array=1-80%16
#SBATCH --time=01:00:00
#SBATCH --cpus-per-task=8
#SBATCH --mem=24G
#SBATCH --output=/fs/ess/PCON0721/Ke_lab/Elias/MetaUQ/logs/20_pdac_sylph_%A_%a.out
#SBATCH --error=/fs/ess/PCON0721/Ke_lab/Elias/MetaUQ/logs/20_pdac_sylph_%A_%a.err

# Runs Sylph GTDB-R220 profiling + MetaUQ `forecast-recovery` + `verify-stage` across all 80 PDAC samples.

set -euo pipefail
ESS="/fs/ess/PCON0721/Ke_lab/Elias/MetaUQ"
SCRATCH="/fs/scratch/PCON0721/MetaUQ"
MANIFEST="${ESS}/benchmark/pdac_kartal_2022/pdac_cross_cohort_manifest.tsv"
FQ_DIR="${SCRATCH}/pdac_kartal_2022/fastq"
DB="${SCRATCH}/db/sylph_gtdb_r220/gtdb-r220-c200-dbv1.syldb"
OUT_SYLPH="${ESS}/results/pdac_kartal_2022/v1_sylph"
OUT_FC="${ESS}/results/pdac_kartal_2022/02_forecast_recovery"

export HOME="${SCRATCH}/home_fake"
export TMPDIR="${SCRATCH}/tmp"
export PATH="${SCRATCH}/micromamba/envs/metauq_phase0/bin:${PATH}"
mkdir -p "${OUT_SYLPH}" "${OUT_FC}"

LINE_NUM=$((SLURM_ARRAY_TASK_ID + 1))
ROW=$(sed -n "${LINE_NUM}p" "${MANIFEST}")
[ -z "${ROW}" ] && exit 0
SID=$(echo "${ROW}" | cut -f1)

F1="${FQ_DIR}/${SID}_1.fastq.gz"
F2="${FQ_DIR}/${SID}_2.fastq.gz"
if [ ! -s "${F1}" ] || [ ! -s "${F2}" ]; then
  echo "[SKIP] Missing FASTQ for ${SID}"
  exit 0
fi

PROF="${OUT_SYLPH}/${SID}_sylph.tsv"
if [ ! -s "${PROF}" ]; then
  sylph profile -t "${SLURM_CPUS_PER_TASK}" "${DB}" -1 "${F1}" -2 "${F2}" -o "${PROF}"
fi

metauq verify-stage --stage sylph_profile --path "${PROF}" --kind tsv \
  --required-cols Genome_file,Eff_cov,Adjusted_ANI --min-records 0 \
  --receipt "${OUT_SYLPH}/${SID}_sylph.verified.json"

metauq forecast-recovery \
  --sylph-profile "${PROF}" \
  --output "${OUT_FC}/${SID}_ko_recovery_forecast.tsv"

echo "[DONE] ${SID} Sylph + forecast-recovery complete."
