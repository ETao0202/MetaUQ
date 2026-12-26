#!/usr/bin/env bash
set -euo pipefail

source_tag=setup-v1.1.1
bundle=smoke
phase=all
runtime=${METAVERITY_RUNTIME:-${METAUQ_RUNTIME:-auto}}
directory=./metauq-setup
cache_dir=
db_dir=${METAVERITY_DB_ROOT:-${METAUQ_DB_ROOT:-}}
list_only=false
run_test=false

usage() {
    cat <<'HELP'
Usage: bash metaverity_setup.sh [options]

  --bundle smoke|core|full
      smoke: MetaVerity image only (default).
      core: core workflow images and core reference databases.
      full: all pinned registry images and core reference databases.
  --phase images|databases|all  Prepare just one phase or both (default: all).
  --runtime auto|docker|apptainer|singularity
  --directory PATH              Setup directory (default: ./metauq-setup).
  --cache-dir PATH              Shared image directory for Apptainer/Singularity.
  --db-dir PATH                 Reuse or create this core database directory.
                                Defaults to METAVERITY_DB_ROOT or DIRECTORY/db.
  --list                        List the selected resources, then exit.
  --test                        Run the public fixture after preparation.
  -h, --help                    Show these options.

Core and full require Linux x86-64. A working container runtime is required
for downloads. The fixture run also requires Nextflow and a compatible Java.
HELP
}

fail() {
    printf 'MetaVerity setup: %s\n' "$*" >&2
    exit 1
}

while (($#)); do
    case "$1" in
        --bundle|--phase|--runtime|--directory|--cache-dir|--db-dir)
            (($# >= 2)) && [[ -n "$2" && "$2" != --* ]] || fail "Missing value for $1."
            case "$1" in
                --bundle) bundle=$2 ;;
                --phase) phase=$2 ;;
                --runtime) runtime=$2 ;;
                --directory) directory=$2 ;;
                --cache-dir) cache_dir=$2 ;;
                --db-dir) db_dir=$2 ;;
            esac
            shift 2
            ;;
        --list) list_only=true; shift ;;
        --test) run_test=true; shift ;;
        -h|--help) usage; exit 0 ;;
        *) fail "Unknown option $1. Use --help." ;;
    esac
done

case "$bundle" in smoke|core|full) ;; *) fail "Invalid bundle: $bundle." ;; esac
case "$phase" in images|databases|all) ;; *) fail "Invalid phase: $phase." ;; esac
case "$runtime" in auto|docker|apptainer|singularity) ;; *) fail "Invalid runtime: $runtime." ;; esac
[[ "$bundle:$phase" != smoke:databases ]] || fail "Select --bundle core or full to prepare databases."

if ! "$list_only"; then
    if [[ "$bundle" != smoke && "$(uname -s):$(uname -m)" != Linux:x86_64 ]]; then
        fail "Use --bundle smoke on this machine. Core and full are supported on Linux x86-64."
    fi
    if [[ "$runtime" == auto ]]; then
        if command -v apptainer >/dev/null 2>&1; then
            runtime=apptainer
        elif command -v singularity >/dev/null 2>&1; then
            runtime=singularity
        else
            runtime=docker
        fi
    fi
    command -v "$runtime" >/dev/null 2>&1 || fail "$runtime is missing. Install it or load your cluster's module."
    if [[ "$runtime" == docker ]]; then
        docker info >/dev/null 2>&1 || fail "The Docker service is unavailable. Start it or choose a working runtime."
        [[ -z "$cache_dir" ]] || fail "--cache-dir applies to Apptainer or Singularity."
    else
        "$runtime" --version
    fi
    if "$run_test"; then
        command -v nextflow >/dev/null 2>&1 || fail "The --test option requires Nextflow on PATH."
        nextflow -version >/dev/null || fail "Nextflow could not start. Check the Java installation."
    fi
fi

directory="$(mkdir -p "$directory" && cd "$directory" && pwd -P)"
db_dir=${db_dir:-"$directory/db"}
tmp="$(mktemp -d "$directory/.setup.XXXXXXXX")"
trap 'rm -rf "$tmp"' EXIT

script_dir="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd -P)"
source_dir="$script_dir/.."
if [[ "${script_dir##*/}" != scripts || ! -f "$source_dir/main.nf" || ! -f "$source_dir/nextflow.config" ]]; then
    source_dir="$directory/source-${source_tag#setup-}"
    if [[ ! -f "$source_dir/main.nf" ]]; then
        [[ ! -e "$source_dir" ]] || fail "Expected an unused source directory: $source_dir."
        printf 'Downloading MetaVerity source (%s)\n' "$source_tag" >&2
        curl --proto '=https' --fail --silent --show-error --location --retry 3 \
            -o "$tmp/source.tar.gz" \
            "https://github.com/ETao0202/MetaUQ/archive/refs/tags/$source_tag.tar.gz"
        mkdir "$tmp/source"
        tar -xzf "$tmp/source.tar.gz" -C "$tmp/source" --strip-components 1
        [[ -f "$tmp/source/main.nf" && -f "$tmp/source/nextflow.config" ]] || fail "Incomplete source archive."
        mv "$tmp/source" "$source_dir"
    fi
fi
source_dir="$(cd "$source_dir" && pwd -P)"

metauq_image="$(awk -F "'" '/^[[:space:]]*metauq_container[[:space:]]*=/ {print $2}' "$source_dir/nextflow.config")"
[[ "$metauq_image" == ghcr.io/etao0202/metauq@sha256:* ]] || fail "Could not read the pinned MetaVerity image."

images="$tmp/images.txt"
printf '%s\n' "$metauq_image" > "$images"
if [[ "$bundle" != smoke ]]; then
    find "$source_dir/nextflow" -type f -name '*.nf' -exec awk -F "'" -v bundle="$bundle" '
        /^process[[:space:]]/ {
            split($0, fields, /[[:space:]]+/)
            process = fields[2]
        }
        /^[[:space:]]*container[[:space:]]/ {
            if (bundle != "full" &&
                FILENAME !~ /\/(v1_reference_stack|cohort_nrmag)\.nf$/ &&
                process !~ /^(V1_SRA_FETCH|V1_FASTQC|V1_MULTIQC|V1_HOSTILE_DEHOST)$/)
                next
            if (NF == 1 && $0 ~ /params\.metauq_container/) next
            if (process == "AUTO_LORBIN" && $0 ~ /container[[:space:]]*\{[[:space:]]*params\.lorbin_container[[:space:]]*\}/) next
            if (process == "V1_COMEBIN_BIN" && $0 ~ /params\.comebin_gpu_container/) {
                print "quay.io/biocontainers/comebin:1.0.3--hdfd78af_0"
                next
            }
            if (NF != 3 || $2 !~ /^quay\.io\/biocontainers\//) {
                print "Unrecognized container declaration in " FILENAME > "/dev/stderr"
                exit 1
            }
            print $2
        }
    ' {} + >> "$images"
    LC_ALL=C sort -u -o "$images" "$images"
fi

print_images=false
download_databases=false
[[ "$phase" == databases ]] || print_images=true
if [[ "$bundle" != smoke && "$phase" != images ]]; then
    download_databases=true
fi
if "$list_only"; then
    if "$print_images"; then
        cat "$images"
    fi
    if "$download_databases"; then
        printf '%s\n' 'Core databases: Sylph GTDB-R220, geNomad, CheckM2 DIAMOND v3.'
    fi
    exit 0
fi

config="$directory/containers.config"
if [[ "$runtime" == docker ]]; then
    printf '// Docker uses its local image store.\n' > "$tmp/containers.config"
else
    cache_dir=${cache_dir:-"$directory/images"}
    cache_dir="$(mkdir -p "$cache_dir" && cd "$cache_dir" && pwd -P)"
    groovy_dir=${cache_dir//\\/\\\\}
    groovy_dir=${groovy_dir//\'/\\\'}
    printf "%s.cacheDir = '%s'\n" "$runtime" "$groovy_dir" > "$tmp/containers.config"
fi
mv "$tmp/containers.config" "$config"

if "$print_images"; then
    image_count="$(wc -l < "$images" | tr -d '[:space:]')"
    printf 'Preparing %s images with %s.\n' "$image_count" "$runtime"
    while IFS= read -r image; do
        if [[ "$runtime" == docker ]]; then
            docker pull "$image"
        else
            # Nextflow 24.04 and 26.10 derive OCI cache names by replacing / and :.
            filename="${image//\//-}"
            filename="${filename//:/-}.img"
            if [[ -s "$cache_dir/$filename" ]]; then
                printf 'Cached %s\n' "$image"
                continue
            fi
            # Build beside the destination so the final rename is atomic on HPC storage.
            pending="$(mktemp -d "$cache_dir/.metauq-pull.XXXXXXXX")"
            trap 'rm -rf "$tmp" "$pending"' EXIT
            "$runtime" pull "$pending/$filename" "docker://$image"
            [[ -s "$pending/$filename" ]] || fail "Empty image for $image."
            mv -f "$pending/$filename" "$cache_dir/$filename"
            rm -rf "$pending"
            trap 'rm -rf "$tmp"' EXIT
        fi
    done < "$images"
fi

if "$download_databases"; then
    # Older standalone release archives predate the CLI rename.
    downloader="$source_dir/scripts/metaverity_download_dbs.sh"
    if [[ ! -f "$downloader" && -f "$source_dir/scripts/metauq_download_dbs.sh" ]]; then
        downloader="$source_dir/scripts/metauq_download_dbs.sh"
    fi
    [[ -f "$downloader" ]] || fail "Missing database setup script in $source_dir/scripts."
    bash "$downloader" --runtime "$runtime" --db-dir "$db_dir" --tier core
    db_dir="$(cd "$db_dir" && pwd -P)"
    yaml_dir=${db_dir//\'/\'\'}
    cat > "$tmp/core-databases.yml" <<PARAMS
mode: v1_stack
tier: core
sylph_db: '$yaml_dir/gtdb-r220-c200-dbv1.syldb'
genomad_db: '$yaml_dir/genomad_db'
checkm2_db: '$yaml_dir/checkm2_db'
outdir: ./metauq_run
PARAMS
    mv "$tmp/core-databases.yml" "$directory/core-databases.yml"
    printf 'Core database parameters: %s/core-databases.yml\n' "$directory"
fi

printf 'Local workflow: %s\nNextflow configuration: %s\n' "$source_dir" "$config"
printf 'Run the fixture: nextflow -c %q run %q -profile %q\n' "$config" "$source_dir" "test,$runtime"
if "$run_test"; then
    mkdir -p "$directory/test"
    (cd "$directory/test" && nextflow -c "$config" run "$source_dir" -profile "test,$runtime")
    test -s "$directory/test/results_metauq_smoke/05_cohort_audit/cohort_evidence_summary.tsv" ||
        fail "The test did not write the expected sample summary."
fi
