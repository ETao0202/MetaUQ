#!/usr/bin/env bash
#SBATCH --job-name=metauq_pdac_topup
#SBATCH --account=PCON0721
#SBATCH --partition=nextgen
#SBATCH --time=06:00:00
#SBATCH --cpus-per-task=4
#SBATCH --mem=8G
#SBATCH --output=/fs/ess/PCON0721/Ke_lab/Elias/MetaUQ/logs/18b_pdac_topup_%j.out
#SBATCH --error=/fs/ess/PCON0721/Ke_lab/Elias/MetaUQ/logs/18b_pdac_topup_%j.err

# Polite 2-concurrency top-up downloader for the remaining ~30 Kartal 2022 PDAC FASTQs
# that hit ENA rate-limiting at 6-way concurrency. Skips all already-verified gzipped FASTQs.

set -euo pipefail
ESS="/fs/ess/PCON0721/Ke_lab/Elias/MetaUQ"
SCRATCH="/fs/scratch/PCON0721/MetaUQ"
MANIFEST="${ESS}/benchmark/pdac_kartal_2022/pdac_cross_cohort_manifest.tsv"
OUT_DIR="${SCRATCH}/pdac_kartal_2022/fastq"
mkdir -p "${OUT_DIR}"

dl_one() {
  local sid="$1" url1="$2" url2="$3" out_dir="$4"
  local f1="${out_dir}/${sid}_1.fastq.gz"
  local f2="${out_dir}/${sid}_2.fastq.gz"
  if [ -s "${f1}" ] && [ -s "${f2}" ]; then
    return 0
  fi
  sleep 2
  if [ ! -s "${f1}" ]; then
    if curl -fsSL --retry 6 --retry-delay 10 -C - -o "${f1}.tmp" "${url1}" && gzip -t "${f1}.tmp" 2>/dev/null; then
      mv "${f1}.tmp" "${f1}"
    else
      echo "[WARN] Failed R1 for ${sid}" >&2
      rm -f "${f1}.tmp"
      return 0
    fi
  fi
  if [ ! -s "${f2}" ]; then
    if curl -fsSL --retry 6 --retry-delay 10 -C - -o "${f2}.tmp" "${url2}" && gzip -t "${f2}.tmp" 2>/dev/null; then
      mv "${f2}.tmp" "${f2}"
    else
      echo "[WARN] Failed R2 for ${sid}" >&2
      rm -f "${f2}.tmp"
      return 0
    fi
  fi
  echo "[TOPUP OK] ${sid}"
}
export -f dl_one

tail -n +2 "${MANIFEST}" | awk -F'\t' '{print $1 "\t" $9 "\t" $10}' | \
  xargs -P 2 -n 3 bash -c 'dl_one "$1" "$2" "$3" "'"${OUT_DIR}"'"' _

echo "Total paired PDAC FASTQs now on scratch: $(ls -1 "${OUT_DIR}"/*_1.fastq.gz 2>/dev/null | wc -l)"
