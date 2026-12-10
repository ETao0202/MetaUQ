#!/bin/bash
#SBATCH --account=PCON0721
#SBATCH --cpus-per-task=4
#SBATCH --mem=12G
#SBATCH --time=00:55:00
source /etc/profile.d/lmod.sh
set -euo pipefail
module load python/3.12
python_bin=$(command -v python3)
export PYTHONPATH=$2
export PATH="/fs/scratch/PCON0721/MetaUQ/micromamba/envs/metauq_phase0/bin:$PATH"
"$python_bin" "$1/score.py" "$@" "$SLURM_JOB_ID"
