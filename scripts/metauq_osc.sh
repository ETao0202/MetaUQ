#!/usr/bin/env bash
# MetaUQ One-Command OSC Launcher (Zero-Boilerplate Automation for Ke Lab)
#
# Usage:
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
INPUT="${2:-}"
ESS="/fs/ess/PCON0721/Ke_lab/Elias/MetaUQ"
SCRATCH="/fs/scratch/PCON0721/MetaUQ"
OUTDIR="${3:-${ESS}/results/metauq_run_$(date +%Y%m%d)}"

export HOME="${SCRATCH}/home_fake"
export NXF_HOME="${SCRATCH}/nxf_home"
export TMPDIR="${SCRATCH}/tmp"
export PATH="${SCRATCH}/micromamba/envs/metauq_phase0/bin:${SCRATCH}/bin:${PATH}"
mkdir -p "${HOME}" "${NXF_HOME}" "${TMPDIR}" "${OUTDIR}"

cd "${ESS}"

case "${MODE}" in
  test)
    nextflow run nextflow/main.nf -profile test -resume \
      -work-dir "${SCRATCH}/nf_work_test" \
      --outdir "${SCRATCH}/nf_test_out"
    echo "Done! Open: ${SCRATCH}/nf_test_out/05_cohort_audit/metauq_report.html"
    ;;
  plugin)
    [ -z "${INPUT}" ] && { echo "Usage: $0 plugin <nfcore_or_staged_dir> [outdir]"; exit 1; }
    nextflow run nextflow/main.nf -profile osc_mamba,plugin_nfcore -resume \
      --input "${INPUT}" --outdir "${OUTDIR}" \
      -work-dir "${SCRATCH}/nf_work_plugin"
    echo "Done! Report: ${OUTDIR}/05_cohort_audit/metauq_report.html"
    ;;
  gut)
    [ -z "${INPUT}" ] && { echo "Usage: $0 gut <samplesheet.csv> [outdir]"; exit 1; }
    nextflow run nextflow/main.nf -profile osc_mamba,v1_gut -resume \
      --input "${INPUT}" --outdir "${OUTDIR}" \
      --genomad_db "${SCRATCH}/db/genomad_db/genomad_db" \
      --checkm2_db "${SCRATCH}/db/checkm2/CheckM2_database" \
      -work-dir "${SCRATCH}/nf_work_gut"
    echo "Done! Report: ${OUTDIR}/05_cohort_audit/metauq_report.html"
    ;;
  lowbio)
    [ -z "${INPUT}" ] && { echo "Usage: $0 lowbio <samplesheet.csv> [outdir]"; exit 1; }
    nextflow run nextflow/main.nf -profile osc_mamba,v1_lowbiomass -resume \
      --input "${INPUT}" --outdir "${OUTDIR}" \
      --genomad_db "${SCRATCH}/db/genomad_db/genomad_db" \
      --checkm2_db "${SCRATCH}/db/checkm2/CheckM2_database" \
      -work-dir "${SCRATCH}/nf_work_lowbio"
    echo "Done! Report: ${OUTDIR}/05_cohort_audit/metauq_report.html"
    ;;
  *)
    echo "MetaUQ One-Command OSC Launcher"
    echo "  $0 test                                   # <1 min smoke test"
    echo "  $0 plugin <nfcore_or_staged_dir> [outdir] # Zero-invasion audit on existing results"
    echo "  $0 gut    <samplesheet.csv>      [outdir] # Full V1 gut/PDAC/IBD pipeline (-resume on)"
    echo "  $0 lowbio <samplesheet.csv>      [outdir] # Full V1 low-biomass/UTI pipeline (-resume on)"
    ;;
esac
