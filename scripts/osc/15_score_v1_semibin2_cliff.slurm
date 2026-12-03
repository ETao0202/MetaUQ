#!/usr/bin/env bash
#SBATCH --job-name=metauq_score_v1_cliff
#SBATCH --account=PCON0721
#SBATCH --partition=nextgen
#SBATCH --time=00:20:00
#SBATCH --cpus-per-task=4
#SBATCH --mem=16G
#SBATCH --output=/fs/ess/PCON0721/Ke_lab/Elias/MetaUQ/logs/15_score_v1_cliff_%j.out
#SBATCH --error=/fs/ess/PCON0721/Ke_lab/Elias/MetaUQ/logs/15_score_v1_cliff_%j.err

set -euo pipefail
ESS="/fs/ess/PCON0721/Ke_lab/Elias/MetaUQ"
SCRATCH="/fs/scratch/PCON0721/MetaUQ"
"${SCRATCH}/micromamba/envs/metauq_phase0/bin/python" \
  "${ESS}/scripts/score_v1_semibin2_genomad_cliff.py" "${ESS}" "${SCRATCH}"
