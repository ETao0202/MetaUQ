#!/usr/bin/env bash
# MetaUQ One-Command OSC Launcher (Zero-Boilerplate Automation for Ke Lab)
#
# Usage:
#   ./scripts/metauq_osc.sh auto <input> <outdir> [auto options]
#   ./scripts/metauq_osc.sh core <inputs.csv> <run_directory> [core plan options]
#   ./scripts/metauq_osc.sh core-resume <run_directory>
#   ./scripts/metauq_osc.sh plugin <input_dir> [outdir]
#   ./scripts/metauq_osc.sh gut    <samplesheet.csv> [outdir]
#   ./scripts/metauq_osc.sh lowbio <samplesheet.csv> [outdir]
#   ./scripts/metauq_osc.sh test
#
# Automatically handles:
#   - /fs/scratch routing for HOME, NXF_HOME, workDir, TMPDIR (never hits $HOME quota)
#   - Native Nextflow `-resume` (completed assembly/alignment/binning steps are always reused)
#   - Per-stage `metauq verify-stage` SHA-256 verification gates + unified HTML report

set -euo pipefail
MODE="${1:-help}"
if [[ "$MODE" == auto ]]; then
    repo=$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd -P)
    SCRATCH="${METAUQ_SCRATCH:-/fs/scratch/PCON0721/MetaUQ}"
    export HOME="${HOME:-${SCRATCH}/home_fake}"
    export NXF_HOME="${NXF_HOME:-${SCRATCH}/nxf_home}"
    if [[ -z ${METAUQ_DB_ROOT:-} ]]; then
        if [[ -d "${SCRATCH}/unified_osc_dbs" ]]; then
            export METAUQ_DB_ROOT="${SCRATCH}/unified_osc_dbs"
        elif [[ -d "${SCRATCH}/db" ]]; then
            export METAUQ_DB_ROOT="${SCRATCH}/db"
        fi
    fi
    core_tmpdir=${APPTAINERENV_TMPDIR:-${TMPDIR:-/tmp}}
    if (( $(printf '%s' "$core_tmpdir" | wc -c) > 64 )); then core_tmpdir=/tmp; fi
    export TMPDIR="$core_tmpdir"
    shift
    [[ $# -ge 2 ]] || { echo 'Usage: metauq_osc.sh auto INPUT OUTDIR [options]' >&2; exit 2; }
    export METAUQ_EXECUTOR="${METAUQ_EXECUTOR:-slurm}"
    export METAUQ_RUNTIME="${METAUQ_RUNTIME:-apptainer}"
    if [[ -n ${METAUQ_SITE_CONFIG:-} ]]; then
        set -- "$@" --site-config "$METAUQ_SITE_CONFIG"
    fi
    exec "$repo/scripts/metauq" auto "$@"
fi
if [[ "$MODE" == core || "$MODE" == core-resume ]]; then
    repo=$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd -P)
    # Nextflow forwards the host TMPDIR to Apptainer/Singularity after clearing the environment.
    # The OS limits an entire multiprocessing socket path to 107 usable bytes.
    core_tmpdir=${TMPDIR:-/tmp}
    case ${METAUQ_RUNTIME:-apptainer} in
        apptainer)   core_tmpdir=${APPTAINERENV_TMPDIR:-$core_tmpdir} ;;
        singularity) core_tmpdir=${SINGULARITYENV_TMPDIR:-$core_tmpdir} ;;
    esac
    case ${METAUQ_RUNTIME:-apptainer} in
        apptainer|singularity)
            core_tmp_bytes=$(printf '%s' "$core_tmpdir" | wc -c)
            if (( core_tmp_bytes > 64 )); then core_tmpdir=/tmp; fi
            export TMPDIR="$core_tmpdir"
            ;;
    esac
    if [[ "$MODE" == core-resume ]]; then
        [[ $# == 2 ]] || { echo 'Usage: metauq_osc.sh core-resume RUN_DIRECTORY' >&2; exit 2; }
        if [[ -f "$2/results/.metauq/plan.json" ]]; then
            exec "$repo/scripts/metauq" run --plan "$2/plan.json" -resume
        fi
        exec "$repo/scripts/metauq" run --plan "$2/plan.json"
    fi
    [[ $# -ge 3 ]] || { echo 'Usage: metauq_osc.sh core INPUT RUN_DIRECTORY [plan options]' >&2; exit 2; }
    input=$2
    run_dir=$3
    shift 3
    mkdir -p "$run_dir"
    run_dir=$(cd "$run_dir" && pwd -P)
    plan="$run_dir/plan.json"
    [[ ! -e "$plan" ]] || { echo "A frozen plan exists at $plan. Use core-resume for the original run." >&2; exit 2; }
    executor=${METAUQ_EXECUTOR:-slurm}
    if [[ -n ${METAUQ_SITE_CONFIG:-} ]]; then
        set -- "$@" --site-config "$METAUQ_SITE_CONFIG"
    fi
    "$repo/scripts/metauq" plan "$input" "$@" --preset core --no-overwrite --output "$plan" \
        --work-dir "$run_dir/work" --outdir "$run_dir/results" --hash-inputs \
        --executor "$executor" --runtime "${METAUQ_RUNTIME:-apptainer}"
    exec "$repo/scripts/metauq" run --plan "$plan"
fi

INPUT="${2:-}"
ESS="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd -P)"
SCRATCH="${METAUQ_SCRATCH:-/fs/scratch/PCON0721/MetaUQ}"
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
  *)
    echo "MetaUQ One-Command OSC Launcher"
    echo "  $0 core INPUT RUN_DIRECTORY [--fungal_catalog] # Freeze and run multi-input core"
    echo "  $0 core-resume RUN_DIRECTORY                  # Reuse the same plan"
    echo "  $0 test                                   # <1 min smoke test"
    echo "  $0 plugin <nfcore_or_staged_dir> [outdir] # Zero-invasion audit on existing results"
    echo "  $0 gut    <samplesheet.csv>      [outdir] # Full V1 gut/PDAC/IBD pipeline (-resume on)"
    echo "  $0 lowbio <samplesheet.csv>      [outdir] # Full V1 low-biomass/UTI pipeline (-resume on)"
    ;;
esac
