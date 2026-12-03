#!/usr/bin/env bash
#SBATCH --job-name=metauq_pdac_amr
#SBATCH --account=PCON0721
#SBATCH --partition=nextgen
#SBATCH --time=04:00:00
#SBATCH --cpus-per-task=16
#SBATCH --mem=32G
#SBATCH --output=/fs/ess/PCON0721/Ke_lab/Elias/MetaUQ/logs/23_pdac_amr_%j.out
#SBATCH --error=/fs/ess/PCON0721/Ke_lab/Elias/MetaUQ/logs/23_pdac_amr_%j.err

# Tier 2 Pro Module Activation on OSC:
# 1. Installs isolated `metauq_amr` env (ncbi-amrfinderplus) + downloads latest NCBI RefGene AMR/VF DB on /fs/scratch
# 2. Runs NCBI AMRFinderPlus (`--plus`: AMR + Virulence + Stress) on all assembled Kartal 2022 PDAC patients
# 3. Feeds standardized `--feature-table` directly into `metauq calibrate-replicon` to quantify
#    clinical AMR & Virulence genes rescued from unbinned plasmids (Figure 5c!).

set -euo pipefail
ESS="/fs/ess/PCON0721/Ke_lab/Elias/MetaUQ"
SCRATCH="/fs/scratch/PCON0721/MetaUQ"
MAMBA="${SCRATCH}/micromamba/bin/micromamba"
ENV_P0="${SCRATCH}/micromamba/envs/metauq_phase0/bin"
ENV_AMR="${SCRATCH}/micromamba/envs/metauq_amr"
DB_AMR="${SCRATCH}/db/amrfinder_db"

export HOME="${SCRATCH}/home_fake"
export MAMBA_ROOT_PREFIX="${SCRATCH}/micromamba"
export CONDA_PKGS_DIRS="${SCRATCH}/micromamba/pkgs"
export XDG_CACHE_HOME="${SCRATCH}/cache"
export TMPDIR="${SLURM_TMPDIR:-${SCRATCH}/tmp}"
mkdir -p "${HOME}/.conda" "${DB_AMR}" "${CONDA_PKGS_DIRS}" "${XDG_CACHE_HOME}" "${TMPDIR}"

if [ ! -x "${ENV_AMR}/bin/amrfinder" ]; then
  "${MAMBA}" create -y -p "${ENV_AMR}" -c conda-forge -c bioconda ncbi-amrfinderplus
fi

if [ ! -d "${DB_AMR}/latest" ]; then
  PATH="${ENV_AMR}/bin:${PATH}" "${ENV_AMR}/bin/amrfinder_update" -d "${DB_AMR}"
fi

echo "AMRFinderPlus version: $(PATH="${ENV_AMR}/bin:${PATH}" "${ENV_AMR}/bin/amrfinder" --version)"

OUT_AMR="${ESS}/results/pdac_kartal_2022/v1_amrfinder"
OUT_REP="${ESS}/results/pdac_kartal_2022/03_calibrate_replicon"
mkdir -p "${OUT_AMR}" "${OUT_REP}"

N_DONE=0
for WDIR in "${SCRATCH}/pdac_kartal_2022/work"/*; do
  [ -d "${WDIR}" ] || continue
  SID=$(basename "${WDIR}")
  CONTIGS="${WDIR}/contigs.fa"
  REP_IN="${WDIR}/replicon_in.tsv"
  [ -s "${CONTIGS}" ] && [ -s "${REP_IN}" ] || continue

  RAW_AMR="${OUT_AMR}/${SID}_amrfinder.tsv"
  FEAT_TSV="${OUT_AMR}/${SID}_amr_features.tsv"
  if [ ! -s "${RAW_AMR}" ]; then
    PATH="${ENV_AMR}/bin:${PATH}" "${ENV_AMR}/bin/amrfinder" \
      --nucleotide "${CONTIGS}" --plus \
      --database "${DB_AMR}/latest" \
      --threads "${SLURM_CPUS_PER_TASK}" \
      --output "${RAW_AMR}"
  fi

  "${ENV_P0}/python3" - <<PY
import csv
with open("${RAW_AMR}") as fin, open("${FEAT_TSV}", "w", newline="") as fout:
    w = csv.writer(fout, delimiter="\t")
    w.writerow(["contig_id", "feature_type", "feature_name"])
    for r in csv.DictReader(fin, delimiter="\t"):
        cid = (r.get("Contig id") or "").strip()
        et = (r.get("Element type") or "AMR").strip()
        gs = (r.get("Gene symbol") or r.get("Element symbol") or "unknown").strip()
        if cid:
            w.writerow([cid, et, gs])
PY

  "${ENV_P0}/metauq" calibrate-replicon \
    --input "${REP_IN}" \
    --feature-table "${FEAT_TSV}" \
    --out-contigs "${OUT_REP}/${SID}_replicon_contigs.tsv" \
    --out-summary "${OUT_REP}/${SID}_replicon_summary.tsv"

  N_DONE=$((N_DONE + 1))
done

echo "Completed NCBI AMRFinderPlus + MetaUQ calibrate-replicon AMR/VF rescue on ${N_DONE} PDAC patients."
