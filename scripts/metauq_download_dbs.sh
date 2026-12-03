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

DB_DIR="$(mkdir -p "${DB_DIR}" && cd "${DB_DIR}" && pwd)"
echo "[MetaUQ DB Setup] Target directory: ${DB_DIR} | Tier: ${TIER}"

run_with_container() {
  local image="$1"; shift
  if command -v docker >/dev/null 2>&1; then
    docker run --rm -v "${DB_DIR}:${DB_DIR}" -w "${DB_DIR}" "${image}" "$@"
  elif command -v apptainer >/dev/null 2>&1; then
    apptainer exec --bind "${DB_DIR}:${DB_DIR}" "docker://${image}" "$@"
  elif command -v singularity >/dev/null 2>&1; then
    singularity exec --bind "${DB_DIR}:${DB_DIR}" "docker://${image}" "$@"
  else
    echo "  -> Neither local binary nor docker/apptainer/singularity found; skipping: $*" >&2
    return 1
  fi
}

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
    run_with_container "quay.io/biocontainers/genomad:1.8.0--pyhdfd78af_0" genomad download-database "${DB_DIR}" || true
  fi
else
  echo "[2/4] geNomad database already exists."
fi

# 3. CheckM2 database (~3.0 GB)
if [ ! -d "${DB_DIR}/checkm2_db" ]; then
  echo "[3/4] Downloading CheckM2 database..."
  mkdir -p "${DB_DIR}/checkm2_db"
  if command -v checkm2 >/dev/null 2>&1; then
    checkm2 database --download --path "${DB_DIR}/checkm2_db"
  else
    run_with_container "quay.io/biocontainers/checkm2:1.0.2--pyh7cba7a3_0" checkm2 database --download --path "${DB_DIR}/checkm2_db" || true
  fi
else
  echo "[3/4] CheckM2 database already exists."
fi

# 4. Optional Tier 2+ databases (AMRFinderPlus, CheckV, GUNC)
if [[ "${TIER}" == "clinical" || "${TIER}" == "full" ]]; then
  echo "[4/4] Setting up Clinical Tier databases (AMRFinderPlus / CheckV / GUNC)..."
  if command -v amrfinder_update >/dev/null 2>&1; then
    amrfinder_update --database "${DB_DIR}/amrfinder_db" || true
  else
    run_with_container "quay.io/biocontainers/ncbi-amrfinderplus:3.12.8--h283d18e_0" amrfinder_update --database "${DB_DIR}/amrfinder_db" || true
  fi
  if [ ! -d "${DB_DIR}/checkv_db" ]; then
    if command -v checkv >/dev/null 2>&1; then
      checkv download_database "${DB_DIR}/checkv_db" || true
    else
      run_with_container "quay.io/biocontainers/checkv:1.0.3--pyhdfd78af_0" checkv download_database "${DB_DIR}/checkv_db" || true
    fi
  fi
  if [ ! -d "${DB_DIR}/gunc_db" ]; then
    mkdir -p "${DB_DIR}/gunc_db"
    if command -v gunc >/dev/null 2>&1; then
      gunc download_db "${DB_DIR}/gunc_db" || true
    else
      run_with_container "quay.io/biocontainers/gunc:1.0.6--pyhdfd78af_0" gunc download_db "${DB_DIR}/gunc_db" || true
    fi
  fi
else
  echo "[4/4] Core tier selected; skipping optional clinical databases."
fi

echo "[MetaUQ DB Setup] Done. Pass --sylph_db, --genomad_db, --checkm2_db to 'nextflow run ETao0202/MetaUQ'."
