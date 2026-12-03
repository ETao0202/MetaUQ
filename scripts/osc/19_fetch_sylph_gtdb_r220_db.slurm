#!/usr/bin/env bash
#SBATCH --job-name=metauq_sylph_db
#SBATCH --account=PCON0721
#SBATCH --partition=nextgen
#SBATCH --time=02:00:00
#SBATCH --cpus-per-task=2
#SBATCH --mem=8G
#SBATCH --output=/fs/ess/PCON0721/Ke_lab/Elias/MetaUQ/logs/19_sylph_db_%j.out
#SBATCH --error=/fs/ess/PCON0721/Ke_lab/Elias/MetaUQ/logs/19_sylph_db_%j.err

# Ensures the official pre-built Sylph GTDB-R220 c200 database exists on /fs/scratch.

set -euo pipefail
SCRATCH="/fs/scratch/PCON0721/MetaUQ"
DB_DIR="${SCRATCH}/db/sylph_gtdb_r220"
TARGET="${DB_DIR}/gtdb-r220-c200-dbv1.syldb"
mkdir -p "${DB_DIR}"

if [ -s "${TARGET}" ]; then
  echo "Sylph GTDB-R220 DB already present: $(ls -lh "${TARGET}")"
  exit 0
fi

EXISTING=$(find /fs/ess/PCON0721 /fs/scratch/PCON0721 -maxdepth 5 -name "*gtdb*r220*.syldb" -size +1G 2>/dev/null | head -n 1 || true)
if [ -n "${EXISTING}" ] && [ -s "${EXISTING}" ]; then
  echo "Found existing lab GTDB-R220 Sylph DB: ${EXISTING} -> symlinking"
  ln -sf "${EXISTING}" "${TARGET}"
  exit 0
fi

echo "Downloading official Sylph GTDB-R220 c200 database..."
curl -fL --retry 5 --retry-delay 10 -C - \
  -o "${TARGET}.tmp" \
  "https://storage.googleapis.com/sylph-stuff/gtdb-r220-c200-dbv1.syldb"

mv "${TARGET}.tmp" "${TARGET}"
echo "Sylph GTDB-R220 DB ready: $(ls -lh "${TARGET}")"
