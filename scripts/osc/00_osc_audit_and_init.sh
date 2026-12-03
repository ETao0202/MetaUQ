#!/usr/bin/env bash
# MetaUQ Phase 0 — Step 00: OSC Environment, Allocation, Quota & Shared DB Audit
# Usage (from local Mac terminal, single batched SSH call):
#   rsync -avz /Users/elias/MEta/MetaUQ/ tao0202@ascend.osc.edu:/fs/ess/PCON0721/Ke_lab/Elias/MetaUQ/
#   ssh tao0202@ascend.osc.edu 'bash -s' < /Users/elias/MEta/MetaUQ/scripts/osc/00_osc_audit_and_init.sh

set -euo pipefail

ESS_ROOT="/fs/ess/PCON0721/Ke_lab/Elias/MetaUQ"
SCRATCH_ROOT="/fs/scratch/PCON0721/MetaUQ"
AUDIT_DIR="${ESS_ROOT}/results/osc_audit"

mkdir -p "${ESS_ROOT}"/{data/ref_genomes,results/osc_audit,results/smoke,results/gate0a,results/gate0b,logs}
mkdir -p "${SCRATCH_ROOT}"/{work,sim_reads,assemblies,binning,db,tmp}

LOG="${AUDIT_DIR}/osc_audit_$(date +%Y%m%d_%H%M%S).txt"

{
  echo "=== METAUQ PHASE 0 OSC AUDIT ==="
  echo "Timestamp: $(date -Iseconds)"
  echo "Host: $(hostname)"
  echo "User: $(whoami)"
  echo "ID: $(id)"
  echo ""

  echo "=== SLURM ALLOCATIONS & PARTITIONS ==="
  sacctmgr -n show assoc where user="$(whoami)" format=account%15,partition%15,qos%20 2>&1 || true
  echo ""
  sinfo -s 2>&1 || true
  echo ""

  echo "=== DISK QUOTA & STORAGE ==="
  df -h /fs/ess/PCON0721 /fs/scratch/PCON0721 "$HOME" 2>&1 || true
  fs_quota /fs/ess/PCON0721 2>&1 || true
  echo ""

  echo "=== EXISTING LAB PROJECTS (COLLISION CHECK) ==="
  ls -la /fs/ess/PCON0721/Ke_lab/Elias/ 2>&1 || true
  echo ""

  echo "=== SHARED DATABASES CHECK ==="
  find /fs/ess/PCON0721/Ke_lab -maxdepth 3 \( -iname "*checkm*" -o -iname "*gunc*" -o -iname "*gtdb*" -o -iname "*metaphlan*" -o -iname "*kraken*" -o -iname "*sylph*" -o -iname "*genomad*" -o -iname "*eggnog*" \) 2>/dev/null | head -n 60 || true
  echo ""

  echo "=== SOFTWARE & CONDA/APPTAINER ENVIRONMENTS ==="
  for cmd in nextflow apptainer singularity conda mamba micromamba datasets iss megahit spades.py metabat2 SemiBin2 COMEBin vamb binette DAS_Tool checkm2 gunc barrnap tRNAscan-SE sylph metaphlan kraken2 bracken coverm minimap2 blastn skani prodigal pyrodigal genomad; do
    p=$(command -v "$cmd" 2>/dev/null || true)
    if [ -n "$p" ]; then
      echo "FOUND: ${cmd} -> ${p}"
    else
      echo "MISSING_IN_PATH: ${cmd}"
    fi
  done
  echo ""
  echo "=== CONDA ENVS ==="
  conda env list 2>&1 || true
  echo ""
  echo "=== RELEVANT LMOD MODULES ==="
  module avail 2>&1 | grep -iE "miniconda|mamba|python|nextflow|apptainer|singularity|blast|bowtie|samtools|spades|megahit|kraken" | head -n 50 || true
} | tee "${LOG}"

echo "Audit complete. Saved to: ${LOG}"
