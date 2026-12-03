#!/usr/bin/env bash
#SBATCH --job-name=metauq_w2_plot
#SBATCH --account=PCON0721
#SBATCH --partition=nextgen
#SBATCH --time=02:00:00
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=32G
#SBATCH --output=/fs/ess/PCON0721/Ke_lab/Elias/MetaUQ/logs/07_w2_analysis_plot_%j.out
#SBATCH --error=/fs/ess/PCON0721/Ke_lab/Elias/MetaUQ/logs/07_w2_analysis_plot_%j.err

# MetaUQ Phase 0 Wave 2 — Step 07: Gate 0A truth tables, simulation-only CV and figures
set -euo pipefail

ESS_ROOT="/fs/ess/PCON0721/Ke_lab/Elias/MetaUQ"
SCRATCH_ROOT="/fs/scratch/PCON0721/MetaUQ"
export PATH="${SCRATCH_ROOT}/micromamba/envs/metauq_phase0/bin:${PATH}"

python3 "${ESS_ROOT}/scripts/run_phase0_analysis_and_plots.py" "${ESS_ROOT}" "${SCRATCH_ROOT}"
echo "Wave 2 Step 07 finished. Outputs in ${ESS_ROOT}/results/phase0_summary and ${ESS_ROOT}/figures"
