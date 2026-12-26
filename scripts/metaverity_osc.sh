#!/usr/bin/env bash
# MetaVerity OSC launcher
#
# Usage:
#   ./scripts/metaverity_osc.sh auto <input> <outdir> [auto options]
#   ./scripts/metaverity_osc.sh core <inputs.csv> <run_directory> [core plan options]
#   ./scripts/metaverity_osc.sh core-resume <run_directory>
#   ./scripts/metaverity_osc.sh plugin <input_dir> [outdir]
#   ./scripts/metaverity_osc.sh gut    <samplesheet.csv> [outdir]
#   ./scripts/metaverity_osc.sh lowbio <samplesheet.csv> [outdir]
#   ./scripts/metaverity_osc.sh test
#
# Automatically handles:
#   - /fs/scratch routing for HOME, NXF_HOME, workDir, TMPDIR (never hits $HOME quota)
#   - Native Nextflow `-resume` (completed assembly/alignment/binning steps are always reused)
#   - Per-stage `metaverity verify-stage` receipts and TSV/JSON summaries

set -euo pipefail
MODE="${1:-help}"
repo=$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd -P)
SCRATCH="${METAVERITY_SCRATCH:-${METAUQ_SCRATCH:-/fs/scratch/PCON0721/MetaUQ}}"

# Keep CLI options ahead of current environment settings, then legacy settings.
if [[ "$MODE" == auto || "$MODE" == core || "$MODE" == core-resume ]]; then
    export METAVERITY_EXECUTOR="${METAVERITY_EXECUTOR:-${METAUQ_EXECUTOR:-slurm}}"
    export METAVERITY_RUNTIME="${METAVERITY_RUNTIME:-${METAUQ_RUNTIME:-apptainer}}"
    export METAVERITY_SITE_CONFIG="${METAVERITY_SITE_CONFIG:-${METAUQ_SITE_CONFIG:-}}"
    export METAVERITY_DB_ROOT="${METAVERITY_DB_ROOT:-${METAUQ_DB_ROOT:-}}"
    # Leave enough space for multiprocessing sockets under Apptainer/Singularity.
    core_tmpdir=${TMPDIR:-/tmp}
    case "$METAVERITY_RUNTIME" in
        apptainer)   core_tmpdir=${APPTAINERENV_TMPDIR:-$core_tmpdir} ;;
        singularity) core_tmpdir=${SINGULARITYENV_TMPDIR:-$core_tmpdir} ;;
    esac
    if (( $(printf '%s' "$core_tmpdir" | wc -c) > 64 )); then core_tmpdir=/tmp; fi
    export TMPDIR="$core_tmpdir"
fi

if [[ "$MODE" == auto ]]; then
    export HOME="${HOME:-${SCRATCH}/home_fake}"
    export NXF_HOME="${NXF_HOME:-${SCRATCH}/nxf_home}"
    if [[ -z $METAVERITY_DB_ROOT ]]; then
        if [[ -d "${SCRATCH}/unified_osc_dbs" ]]; then
            export METAVERITY_DB_ROOT="${SCRATCH}/unified_osc_dbs"
        elif [[ -d "${SCRATCH}/db" ]]; then
            export METAVERITY_DB_ROOT="${SCRATCH}/db"
        fi
    fi
    shift
    [[ $# -ge 2 || ${1:-} == --help || ${1:-} == -h ]] || { echo 'Usage: metaverity_osc.sh auto INPUT OUTDIR [options]' >&2; exit 2; }
    exec "$repo/scripts/metaverity" auto "$@"
fi
if [[ "$MODE" == core || "$MODE" == core-resume ]]; then
    if [[ "$MODE" == core-resume ]]; then
        [[ $# == 2 ]] || { echo 'Usage: metaverity_osc.sh core-resume RUN_DIRECTORY' >&2; exit 2; }
        if [[ -f "$2/results/.metauq/plan.json" ]]; then
            exec "$repo/scripts/metaverity" run --plan "$2/plan.json" -resume
        fi
        exec "$repo/scripts/metaverity" run --plan "$2/plan.json"
    fi
    [[ $# -ge 3 ]] || { echo 'Usage: metaverity_osc.sh core INPUT RUN_DIRECTORY [plan options]' >&2; exit 2; }
    input=$2
    run_dir=$3
    shift 3
    mkdir -p "$run_dir"
    run_dir=$(cd "$run_dir" && pwd -P)
    plan="$run_dir/plan.json"
    [[ ! -e "$plan" ]] || { echo "A frozen plan exists at $plan. Use core-resume for the original run." >&2; exit 2; }
    "$repo/scripts/metaverity" plan "$input" "$@" --preset core --no-overwrite --output "$plan" \
        --work-dir "$run_dir/work" --outdir "$run_dir/results" --hash-inputs
    exec "$repo/scripts/metaverity" run --plan "$plan"
fi

case "$MODE" in
  test|plugin|gut|lowbio) ;;
  *)
    echo "MetaVerity OSC launcher"
    echo "  $0 auto INPUT OUTDIR [options]"
    echo "  $0 core INPUT RUN_DIRECTORY [--fungal_catalog] # Freeze and run multi-input core"
    echo "  $0 core-resume RUN_DIRECTORY                  # Reuse the same plan"
    echo "  $0 test                                   # <1 min smoke test"
    echo "  $0 plugin <nfcore_or_staged_dir> [outdir] # Zero-invasion audit on existing results"
    echo "  $0 gut    <samplesheet.csv>      [outdir] # Full V1 gut/PDAC/IBD pipeline (-resume on)"
    echo "  $0 lowbio <samplesheet.csv>      [outdir] # Full V1 low-biomass/UTI pipeline (-resume on)"
    case "$MODE" in help|--help|-h) exit 0 ;; *) exit 2 ;; esac
    ;;
esac

INPUT="${2:-}"
ESS="$repo"
OUTDIR="${3:-${ESS}/results/metauq_run_$(date +%Y%m%d)}"

export HOME="${SCRATCH}/home_fake"
export NXF_HOME="${SCRATCH}/nxf_home"
export TMPDIR="${SCRATCH}/tmp"
export PATH="${SCRATCH}/micromamba/envs/metauq_phase0/bin:${SCRATCH}/bin:${PATH}"
mkdir -p "${HOME}" "${NXF_HOME}" "${TMPDIR}" "${OUTDIR}"

cd "${ESS}"

case "${MODE}" in
  test)
    nextflow run main.nf -profile test -resume \
      -work-dir "${SCRATCH}/nf_work_test" \
      --outdir "${SCRATCH}/nf_test_out"
    echo "Done! Open: ${SCRATCH}/nf_test_out/05_cohort_audit/cohort_evidence_summary.tsv"
    ;;
  plugin)
    [ -z "${INPUT}" ] && { echo "Usage: $0 plugin <nfcore_or_staged_dir> [outdir]"; exit 1; }
    nextflow run main.nf -profile osc_mamba,plugin_nfcore -resume \
      --input "${INPUT}" --outdir "${OUTDIR}" \
      -work-dir "${SCRATCH}/nf_work_plugin"
    echo "Done! Report: ${OUTDIR}/05_cohort_audit/cohort_evidence_summary.tsv"
    ;;
  gut)
    [ -z "${INPUT}" ] && { echo "Usage: $0 gut <samplesheet.csv> [outdir]"; exit 1; }
    nextflow run main.nf -profile osc_mamba,v1_gut -resume \
      --input "${INPUT}" --outdir "${OUTDIR}" \
      --genomad_db "${SCRATCH}/db/genomad_db/genomad_db" \
      --checkm2_db "${SCRATCH}/db/checkm2/CheckM2_database" \
      -work-dir "${SCRATCH}/nf_work_gut"
    echo "Done! Report: ${OUTDIR}/05_cohort_audit/cohort_evidence_summary.tsv"
    ;;
  lowbio)
    [ -z "${INPUT}" ] && { echo "Usage: $0 lowbio <samplesheet.csv> [outdir]"; exit 1; }
    nextflow run main.nf -profile osc_mamba,v1_lowbiomass -resume \
      --input "${INPUT}" --outdir "${OUTDIR}" \
      --genomad_db "${SCRATCH}/db/genomad_db/genomad_db" \
      --checkm2_db "${SCRATCH}/db/checkm2/CheckM2_database" \
      -work-dir "${SCRATCH}/nf_work_lowbio"
    echo "Done! Report: ${OUTDIR}/05_cohort_audit/cohort_evidence_summary.tsv"
    ;;
esac
