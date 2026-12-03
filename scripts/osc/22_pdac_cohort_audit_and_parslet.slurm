#!/usr/bin/env bash
#SBATCH --job-name=metauq_pdac_audit
#SBATCH --account=PCON0721
#SBATCH --partition=nextgen
#SBATCH --time=00:30:00
#SBATCH --cpus-per-task=4
#SBATCH --mem=16G
#SBATCH --output=/fs/ess/PCON0721/Ke_lab/Elias/MetaUQ/logs/22_pdac_audit_%j.out
#SBATCH --error=/fs/ess/PCON0721/Ke_lab/Elias/MetaUQ/logs/22_pdac_audit_%j.err

# Aggregates all completed PDAC Discovery (Spain) + Validation (Germany) MetaUQ outputs
# via `metauq audit --manifest ... --strict-guards --export-parslet` into the unified
# Evidence Ledger, HTML Audit Report, and Spain vs Germany species matrices for ParSlet.

set -euo pipefail
ESS="/fs/ess/PCON0721/Ke_lab/Elias/MetaUQ"
SCRATCH="/fs/scratch/PCON0721/MetaUQ"
RES="${ESS}/results/pdac_kartal_2022"
MANIFEST="${ESS}/benchmark/pdac_kartal_2022/pdac_cross_cohort_manifest.tsv"

export HOME="${SCRATCH}/home_fake"
export PATH="${SCRATCH}/micromamba/envs/metauq_phase0/bin:${PATH}"

cd "${ESS}"
metauq audit \
  --input-dir "${RES}" \
  --output-dir "${RES}/05_cohort_audit" \
  --manifest "${MANIFEST}" \
  --strict-guards \
  --export-parslet \
  --fp-budget 0.01

echo "=== PDAC COHORT AUDIT COMPLETE ==="
ls -lh "${RES}/05_cohort_audit"
head -n 10 "${RES}/05_cohort_audit/cohort_evidence_summary.tsv" || true
