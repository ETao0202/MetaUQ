#!/usr/bin/env bash
# MetaVerity — Automated Reference Database Bootstrapper
# Downloads and verifies core, clinical, and full metagenomics databases.
#
# Usage:
#   bash scripts/metaverity_download_dbs.sh --db-dir /path/to/metauq_dbs --tier core
#   bash scripts/metaverity_download_dbs.sh --db-dir /path/to/metauq_dbs --tier full

set -Eeuo pipefail

DB_DIR="${PWD}/metauq_dbs"
TIER="core"
RUNTIME="auto"

while [[ $# -gt 0 ]]; do
  case "$1" in
    --db-dir) DB_DIR="$2"; shift 2 ;;
    --tier)   TIER="$2"; shift 2 ;;
    --runtime) RUNTIME="$2"; shift 2 ;;
    -h|--help)
      echo "Usage: $0 --db-dir <DIR> [--tier core|clinical|full|all] [--runtime auto|docker|apptainer|singularity]"
      exit 0 ;;
    *) echo "Unknown argument: $1" >&2; exit 1 ;;
  esac
done

case "$TIER" in
  core|clinical|full|all) ;;
  *) echo "Unsupported tier: $TIER" >&2; exit 1 ;;
esac
case "$RUNTIME" in
  auto|docker|apptainer|singularity) ;;
  *) echo "Unsupported container runtime: $RUNTIME" >&2; exit 1 ;;
esac

DB_DIR="$(mkdir -p "${DB_DIR}" && cd "${DB_DIR}" && pwd)"
echo "[MetaUQ DB Setup] Target directory: ${DB_DIR} | Tier: ${TIER}"

run_with_container() {
  local image="$1"; shift
  local engine="$RUNTIME"
  if [[ "$engine" == auto ]]; then
    if command -v apptainer >/dev/null 2>&1; then
      engine=apptainer
    elif command -v singularity >/dev/null 2>&1; then
      engine=singularity
    else
      engine=docker
    fi
  fi
  if [[ "$engine" == apptainer || "$engine" == singularity ]]; then
    "$engine" exec --cleanenv --env PYTHONNOUSERSITE=1 --bind "${DB_DIR}:${DB_DIR}" \
      --pwd "${DB_DIR}" "docker://${image}" "$@"
  elif command -v docker >/dev/null 2>&1 && docker info >/dev/null 2>&1; then
    docker run --rm --user "$(id -u):$(id -g)" -e PYTHONNOUSERSITE=1 \
      -v "${DB_DIR}:${DB_DIR}" -w "${DB_DIR}" "${image}" "$@"
  else
    echo "No usable container runtime found for: $*" >&2
    return 1
  fi
}

has_singlem_package() {
  local marker
  for marker in "${DB_DIR}/singlem_db/CONTENTS.json" "${DB_DIR}/singlem_db"/*/CONTENTS.json; do
    [[ -s "$marker" ]] && return 0
  done
  return 1
}

# 0. Bundled default MICOM medium TSV
REPO_ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd -P)"
if [[ ! -s "${DB_DIR}/micom_medium.tsv" && -s "${REPO_ROOT}/assets/default_micom_medium.tsv" ]]; then
  cp "${REPO_ROOT}/assets/default_micom_medium.tsv" "${DB_DIR}/micom_medium.tsv"
  echo "[Default] Installed bundled micom_medium.tsv into ${DB_DIR}/micom_medium.tsv"
fi

# 1. Sylph GTDB-R220 pre-sketched database (~13 GB)
if [[ ! -s "${DB_DIR}/gtdb-r220-c200-dbv1.syldb" ]]; then
  echo "[Core 1/3] Downloading Sylph GTDB-R220 database..."
  curl -fsSL --retry 3 \
    -o "${DB_DIR}/gtdb-r220-c200-dbv1.syldb.part" \
    "https://storage.googleapis.com/sylph-stuff/gtdb-r220-c200-dbv1.syldb"
  test -s "${DB_DIR}/gtdb-r220-c200-dbv1.syldb.part"
  mv "${DB_DIR}/gtdb-r220-c200-dbv1.syldb.part" "${DB_DIR}/gtdb-r220-c200-dbv1.syldb"
else
  echo "[Core 1/3] Sylph GTDB-R220 database already exists."
fi

# 2. geNomad viral + plasmid database (~3.1 GB)
if [[ ! -s "${DB_DIR}/genomad_db/version.txt" && ! -s "${DB_DIR}/genomad_db/genomad_db/version.txt" ]]; then
  echo "[Core 2/3] Downloading geNomad database..."
  if [[ "$RUNTIME" == auto ]] && command -v genomad >/dev/null 2>&1; then
    genomad download-database "${DB_DIR}"
  else
    run_with_container "quay.io/biocontainers/genomad:1.11.2--pyhdfd78af_0" genomad download-database "${DB_DIR}"
  fi
else
  echo "[Core 2/3] geNomad database already exists."
fi
if [[ ! -s "${DB_DIR}/genomad_db/version.txt" && ! -s "${DB_DIR}/genomad_db/genomad_db/version.txt" ]]; then
  echo "geNomad did not produce a database version.txt in ${DB_DIR}/genomad_db" >&2
  exit 1
fi

# 3. CheckM2 database (~3.0 GB)
if [[ ! -s "${DB_DIR}/checkm2_db/uniref100.KO.1.dmnd" && ! -s "${DB_DIR}/checkm2_db/CheckM2_database/uniref100.KO.1.dmnd" ]]; then
  echo "[Core 3/3] Downloading CheckM2 database..."
  mkdir -p "${DB_DIR}/checkm2_db"
  run_with_container "quay.io/biocontainers/checkm2:1.1.0--pyh7e72e81_1" \
    checkm2 database --download --no_write_json_db --path "${DB_DIR}/checkm2_db"
else
  echo "[Core 3/3] CheckM2 database already exists."
fi
if [[ ! -s "${DB_DIR}/checkm2_db/uniref100.KO.1.dmnd" && ! -s "${DB_DIR}/checkm2_db/CheckM2_database/uniref100.KO.1.dmnd" ]]; then
  echo "CheckM2 did not produce uniref100.KO.1.dmnd in ${DB_DIR}/checkm2_db" >&2
  exit 1
fi

# 4. Clinical tier databases (CheckV 1.1.1, GUNC 1.0.6)
if [[ "${TIER}" == "clinical" || "${TIER}" == "full" || "${TIER}" == "all" ]]; then
  echo "[Clinical] Setting up CheckV / GUNC..."
  if [[ ! -d "${DB_DIR}/checkv_db" ]]; then
    run_with_container "quay.io/biocontainers/checkv:1.1.1--pyh106432d_1" \
      checkv download_database "${DB_DIR}/checkv_db" || true
  fi
  if [[ ! -s "${DB_DIR}/gunc_db/gunc_db_progenomes2.1.dmnd" ]]; then
    mkdir -p "${DB_DIR}/gunc_db"
    run_with_container "quay.io/biocontainers/gunc:1.0.6--pyhdfd78af_0" \
      gunc download_db "${DB_DIR}/gunc_db"
  fi
fi

# 5. Full / All tier databases (GTDB-Tk R220, Bakta, eggNOG, dbCAN, KofamScan, SingleM, EukCC)
if [[ "${TIER}" == "full" || "${TIER}" == "all" ]]; then
  echo "[Full] Setting up GTDB-Tk / Bakta / eggNOG / dbCAN / KofamScan / SingleM / EukCC..."
  if [[ ! -f "${DB_DIR}/gtdbtk_db/metadata/metadata.txt" ]]; then
    echo "[Full] Downloading GTDB-Tk R220 reference package (~110 GB)..."
    mkdir -p "${DB_DIR}/gtdbtk_db"
    curl -fsSL --retry 3 "https://data.gtdb.ecogenomic.org/releases/release220/220.0/auxillary_files/gtdbtk_package/full_package/gtdbtk_r220_data.tar.gz" \
      | tar -xz -C "${DB_DIR}/gtdbtk_db" --strip-components=1
  fi
  if [[ ! -f "${DB_DIR}/bakta_db/version.json" ]]; then
    run_with_container "quay.io/biocontainers/bakta:1.12.2--pyhdfd78af_0" \
      bakta_db download --output "${DB_DIR}/bakta_db" --type light
  fi
  if [[ ! -f "${DB_DIR}/eggnog_db/eggnog.db" ]]; then
    mkdir -p "${DB_DIR}/eggnog_db"
    run_with_container "quay.io/biocontainers/eggnog-mapper:2.1.13--pyhdfd78af_2" \
      download_eggnog_data.py -y --data_dir "${DB_DIR}/eggnog_db"
  fi
  if [[ ! -f "${DB_DIR}/dbcan_db/CAZy.dmnd" ]]; then
    run_with_container "quay.io/biocontainers/dbcan:4.1.4--pyhdfd78af_0" \
      dbcan_build --cpus 4 --db-dir "${DB_DIR}/dbcan_db" --clean
  fi
  if [[ ! -s "${DB_DIR}/kofam_db/ko_list" || ! -d "${DB_DIR}/kofam_db/profiles" ]]; then
    mkdir -p "${DB_DIR}/kofam_db"
    curl -fsSL --retry 3 -o "${DB_DIR}/kofam_db/ko_list.gz" "https://www.genome.jp/ftp/db/kofam/ko_list.gz"
    gunzip -f "${DB_DIR}/kofam_db/ko_list.gz"
    curl -fsSL --retry 3 "https://www.genome.jp/ftp/db/kofam/profiles.tar.gz" | tar -xz -C "${DB_DIR}/kofam_db"
  fi
  if ! has_singlem_package; then
    run_with_container "quay.io/biocontainers/singlem:0.21.4--pyhdfd78af_2" \
      singlem data --output-directory "${DB_DIR}/singlem_db"
    if ! has_singlem_package; then
      echo "SingleM did not produce a metapackage under ${DB_DIR}/singlem_db" >&2
      exit 1
    fi
  fi
  if [[ ! -f "${DB_DIR}/eukcc_db/db_base/db_info.json" ]]; then
    mkdir -p "${DB_DIR}/eukcc_db"
    curl -fsSL --retry 3 "https://ftp.ebi.ac.uk/pub/databases/metagenomics/eukcc/eukcc2_db_ver_1.2.tar.gz" \
      | tar -xz -C "${DB_DIR}/eukcc_db" --strip-components=1
  fi
fi

echo "[MetaUQ DB Setup] Downloads finished. Check readiness with ./scripts/metaverity doctor. Export METAVERITY_DB_ROOT='${DB_DIR}' and run './scripts/metaverity run <input>'."
