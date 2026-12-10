#!/bin/bash
#SBATCH --account=PCON0721
#SBATCH --partition=nextgen
#SBATCH --job-name=MUQ_budget_score
#SBATCH --cpus-per-task=4
#SBATCH --mem=12G
#SBATCH --time=00:30:00
source /etc/profile.d/lmod.sh
set -euo pipefail
module load python/3.12
python_bin=$(command -v python3)
export PATH=/fs/scratch/PCON0721/MetaUQ/micromamba/envs/metauq_phase0/bin:$PATH
base=/fs/scratch/PCON0721/metauq-nc-impl-p3np1v11
job=${1:?pass the completed workflow allocation}
"$python_bin" "$base/routing_pe_blast.py" --scorers "$base/competitors" --truth "$base/competitors/score-8950168/truth.tsv" \
    --out "$base/runs/metauq-budget-score-$SLURM_JOB_ID" --run MetaUQ-ensemble "$job" "$base/runs/metauq-budget16-$job/analysis" 16CPU-128GiB
