#!/usr/bin/env bash
# MetaUQ v1.0.0 — Automated Reference Database Bootstrapper
# Downloads and verifies core & optional databases so external users can run MetaUQ anywhere.
#
# Usage:
#   bash scripts/metauq_download_dbs.sh --db-dir /path/to/metauq_dbs --tier core
#   bash scripts/metauq_download_dbs.sh --db-dir /path/to/metauq_dbs --tier clinical

set -euo pipefail

DB_DIR="${PWD}/metauq_dbs"
TIER="core"

while [[ $# -gt 0 ]]; do
  case "$1" in
    --db-dir) DB_DIR="$2"; shift 2 ;;
    --tier)   TIER="$2"; shift 2 ;;
    -h|--help)
      echo "Usage: $0 --db-dir <DIR> [--tier core|clinical|full]"
      exit 0 ;;
    *) echo "Unknown argument: $1" >&2; exit 1 ;;
  esac
done

mkdir -p "${DB_DIR}"
echo "[MetaUQ DB Setup] Target directory: ${DB_DIR} | Tier: ${TIER}"

# 1. Sylph GTDB-R220 pre-sketched database (~13 GB)
if [ ! -f "${DB_DIR}/gtdb-r220-c200-dbv1.syldb" ]; then
  echo "[1/4] Downloading Sylph GTDB-R220 database..."
  curl -L --fail --retry 3 \
    -o "${DB_DIR}/gtdb-r220-c200-dbv1.syldb" \
    "http://faust.compbio.cs.cmu.edu/sylph-stuff/gtdb-r220-c200-dbv1.syldb"
else
  echo "[1/4] Sylph GTDB-R220 database already exists."
fi

# 2. geNomad viral + plasmid database (~3.1 GB)
if [ ! -d "${DB_DIR}/genomad_db" ]; then
  echo "[2/4] Downloading geNomad database..."
  if command -v genomad >/dev/null 2>&1; then
    genomad download-database "${DB_DIR}"
  else
    echo "  -> 'genomad' not in PATH; run inside container: genomad download-database ${DB_DIR}"
  fi
else
  echo "[2/4] geNomad database already exists."
fi

# 3. CheckM2 database (~3.0 GB)
if [ ! -d "${DB_DIR}/checkm2_db" ]; then
  echo "[3/4] Downloading CheckM2 database..."
  if command -v checkm2 >/dev/null 2>&1; then
    mkdir -p "${DB_DIR}/checkm2_db"
    checkm2 database --download --path "${DB_DIR}/checkm2_db"
  else
    echo "  -> 'checkm2' not in PATH; run inside container: checkm2 database --download --path ${DB_DIR}/checkm2_db"
  fi
else
  echo "[3/4] CheckM2 database already exists."
fi

# 4. Optional Tier 2+ databases (AMRFinderPlus, CheckV, GUNC)
if [[ "${TIER}" == "clinical" || "${TIER}" == "full" ]]; then
  echo "[4/4] Setting up Clinical Tier databases (AMRFinderPlus / CheckV / GUNC)..."
  if command -v amrfinder_update >/dev/null 2>&1; then
    amrfinder_update --database "${DB_DIR}/amrfinder_db" || true
  fi
  if command -v checkv >/dev/null 2>&1 && [ ! -d "${DB_DIR}/checkv_db" ]; then
    checkv download_database "${DB_DIR}/checkv_db" || true
  fi
  if command -v gunc >/dev/null 2>&1 && [ ! -d "${DB_DIR}/gunc_db" ]; then
    mkdir -p "${DB_DIR}/gunc_db"
    gunc download_db "${DB_DIR}/gunc_db" || true
  fi
else
  echo "[4/4] Core tier selected; skipping optional clinical databases."
fi

echo "[MetaUQ DB Setup] Done. Pass --sylph_db, --genomad_db, --checkm2_db to 'nextflow run main.nf'."
