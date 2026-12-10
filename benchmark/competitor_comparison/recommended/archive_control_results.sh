#!/bin/bash
#SBATCH --account=PCON0721
#SBATCH --partition=nextgen
#SBATCH --job-name=MUQ_control_archive
#SBATCH --cpus-per-task=1
#SBATCH --mem=2G
#SBATCH --time=00:10:00
source /etc/profile.d/lmod.sh
set -euo pipefail
module load python/3.12
base=/fs/scratch/PCON0721/metauq-nc-impl-p3np1v11
dest="/fs/ess/PCON0721/Ke_lab/Elias/MetaUQ-builds/evidence/control-finals-20261208/$SLURM_JOB_ID"
python3 "$base/scripts/archive_control_results.py" "$base" "$dest" "$@"
cd "$dest"
sha256sum --quiet -c SHA256SUMS
