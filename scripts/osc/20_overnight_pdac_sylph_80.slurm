#!/usr/bin/env bash
#SBATCH --job-name=metauq_pdac_syl80
#SBATCH --account=PCON0721
#SBATCH --partition=nextgen
#SBATCH --time=04:00:00
#SBATCH --cpus-per-task=16
#SBATCH --mem=32G
#SBATCH --output=/fs/ess/PCON0721/Ke_lab/Elias/MetaUQ/logs/20_overnight_sylph80_%j.out
#SBATCH --error=/fs/ess/PCON0721/Ke_lab/Elias/MetaUQ/logs/20_overnight_sylph80_%j.err

# Single-slot Slurm job: runs Sylph GTDB-R220 profiling + MetaUQ `verify-stage` + `forecast-recovery`
# across all downloaded PDAC Discovery (Spain) + Validation (Germany) samples.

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

N_DONE=0
while IFS=$'\t' read -r SID _REST; do
  F1="${FQ_DIR}/${SID}_1.fastq.gz"
  F2="${FQ_DIR}/${SID}_2.fastq.gz"
  [ ! -s "${F1}" ] || [ ! -s "${F2}" ] && { echo "[SKIP] ${SID} missing FASTQ"; continue; }

  PROF="${OUT_SYLPH}/${SID}_sylph.tsv"
  if [ ! -s "${PROF}" ]; then
    sylph profile -t "${SLURM_CPUS_PER_TASK}" "${DB}" -1 "${F1}" -2 "${F2}" -o "${PROF}"
  fi
  metauq verify-stage --stage sylph_profile --path "${PROF}" --kind tsv \
    --required-cols Genome_file,Eff_cov,Adjusted_ANI --min-records 0 \
    --receipt "${OUT_SYLPH}/${SID}_sylph.verified.json" >/dev/null
  metauq forecast-recovery --sylph-profile "${PROF}" \
    --output "${OUT_FC}/${SID}_ko_recovery_forecast.tsv" >/dev/null
  N_DONE=$((N_DONE + 1))
done < <(tail -n +2 "${MANIFEST}")

echo "Completed Sylph + forecast-recovery for ${N_DONE} PDAC samples."
