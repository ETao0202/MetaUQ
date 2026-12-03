#!/usr/bin/env bash
#SBATCH --job-name=metauq_pdac_dl_db
#SBATCH --account=PCON0721
#SBATCH --partition=nextgen
#SBATCH --time=06:00:00
#SBATCH --cpus-per-task=8
#SBATCH --mem=16G
#SBATCH --output=/fs/ess/PCON0721/Ke_lab/Elias/MetaUQ/logs/18_overnight_dl_db_%j.out
#SBATCH --error=/fs/ess/PCON0721/Ke_lab/Elias/MetaUQ/logs/18_overnight_dl_db_%j.err

# Single-slot Slurm job (avoids QOSMaxSubmitJobPerUserLimit):
# 1. Ensures Sylph GTDB-R220 c200 DB exists on /fs/scratch
# 2. Downloads all 80 balanced Kartal 2022 PDAC Discovery (40 ES) + Validation (40 DE) FASTQ pairs
#    with 6-way concurrency, resume (`curl -C -`), and `gzip -t` integrity checks.

set -euo pipefail
ESS="/fs/ess/PCON0721/Ke_lab/Elias/MetaUQ"
SCRATCH="/fs/scratch/PCON0721/MetaUQ"
MANIFEST="${ESS}/benchmark/pdac_kartal_2022/pdac_cross_cohort_manifest.tsv"
OUT_DIR="${SCRATCH}/pdac_kartal_2022/fastq"
DB_DIR="${SCRATCH}/db/sylph_gtdb_r220"
TARGET="${DB_DIR}/gtdb-r220-c200-dbv1.syldb"
mkdir -p "${OUT_DIR}" "${DB_DIR}"

if [ ! -s "${TARGET}" ]; then
  EXISTING=$(find /fs/ess/PCON0721 /fs/scratch/PCON0721 -maxdepth 5 -name "*gtdb*r220*.syldb" -size +1G 2>/dev/null | head -n 1 || true)
  if [ -n "${EXISTING}" ] && [ -s "${EXISTING}" ]; then
    echo "Symlinking existing lab Sylph GTDB-R220 DB: ${EXISTING}"
    ln -sf "${EXISTING}" "${TARGET}"
  else
    echo "Downloading Sylph GTDB-R220 c200 DB..."
    curl -fL --retry 5 --retry-delay 10 -C - -o "${TARGET}.tmp" \
      "https://storage.googleapis.com/sylph-stuff/gtdb-r220-c200-dbv1.syldb"
    mv "${TARGET}.tmp" "${TARGET}"
  fi
fi
echo "Sylph DB ready: $(ls -lh "${TARGET}")"

dl_one() {
  local sid="$1" url1="$2" url2="$3" out_dir="$4"
  local f1="${out_dir}/${sid}_1.fastq.gz"
  local f2="${out_dir}/${sid}_2.fastq.gz"
  if [ ! -s "${f1}" ] || ! gzip -t "${f1}" 2>/dev/null; then
    if curl -fsSL --retry 5 --retry-delay 5 -C - -o "${f1}.tmp" "${url1}" && gzip -t "${f1}.tmp" 2>/dev/null; then
      mv "${f1}.tmp" "${f1}"
    else
      echo "[WARN] Failed R1 for ${sid}" >&2
      rm -f "${f1}.tmp"
      return 0
    fi
  fi
  if [ ! -s "${f2}" ] || ! gzip -t "${f2}" 2>/dev/null; then
    if curl -fsSL --retry 5 --retry-delay 5 -C - -o "${f2}.tmp" "${url2}" && gzip -t "${f2}.tmp" 2>/dev/null; then
      mv "${f2}.tmp" "${f2}"
    else
      echo "[WARN] Failed R2 for ${sid}" >&2
      rm -f "${f2}.tmp"
      return 0
    fi
  fi
  echo "[OK] ${sid}"
}
export -f dl_one

tail -n +2 "${MANIFEST}" | awk -F'\t' '{print $1 "\t" $9 "\t" $10}' | \
  xargs -P 6 -n 3 bash -c 'dl_one "$1" "$2" "$3" "'"${OUT_DIR}"'"' _

echo "Downloaded paired FASTQ count: $(ls -1 "${OUT_DIR}"/*_1.fastq.gz 2>/dev/null | wc -l)"
