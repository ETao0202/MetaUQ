#!/usr/bin/env bash
#SBATCH --job-name=metauq_v1_semibin2_genomad
#SBATCH --account=PCON0721
#SBATCH --partition=nextgen
#SBATCH --time=03:00:00
#SBATCH --cpus-per-task=16
#SBATCH --mem=64G
#SBATCH --output=/fs/ess/PCON0721/Ke_lab/Elias/MetaUQ/logs/14_v1_upgrade_%j.out
#SBATCH --error=/fs/ess/PCON0721/Ke_lab/Elias/MetaUQ/logs/14_v1_upgrade_%j.err

# Fixed MetaUQ V1 Upgrade Job:
# Uses TWO clean, conflict-free isolated micromamba environments in /fs/scratch:
#   1. metauq_semibin2 (python=3.11 strobealign semibin samtools)
#   2. metauq_genomad  (python=3.11 genomad)
# Then runs SemiBin2 + geNomad on COMM_07_MED_SINGLE_UNIF and COMM_09_MED_PLASMID_HIGH.

set -euo pipefail
ESS="/fs/ess/PCON0721/Ke_lab/Elias/MetaUQ"
SCRATCH="/fs/scratch/PCON0721/MetaUQ"
MAMBA="${SCRATCH}/micromamba/bin/micromamba"
ENV_SB="${SCRATCH}/micromamba/envs/metauq_semibin2"
ENV_GN="${SCRATCH}/micromamba/envs/metauq_genomad"
DB_GENOMAD="${SCRATCH}/db/genomad_db"
OUT_V1="${ESS}/results/v1_multibinner_genomad"

# Redirect HOME and all micromamba/conda/pip/XDG caches off $HOME (quota-limited) onto /fs/scratch
export HOME="${SCRATCH}/home_fake"
export MAMBA_ROOT_PREFIX="${SCRATCH}/micromamba"
export CONDA_PKGS_DIRS="${SCRATCH}/micromamba/pkgs"
export XDG_CACHE_HOME="${SCRATCH}/cache"
export TMPDIR="${SCRATCH}/tmp"

mkdir -p "${HOME}/.conda" "${SCRATCH}/db" "${OUT_V1}" "${ESS}/results/osc_audit" "${CONDA_PKGS_DIRS}" "${XDG_CACHE_HOME}" "${TMPDIR}"

if [ ! -x "${ENV_SB}/bin/SemiBin2" ] || [ ! -x "${ENV_SB}/bin/bedtools" ] || [ ! -x "${ENV_SB}/bin/hmmsearch" ]; then
  "${MAMBA}" install -y -p "${ENV_SB}" -c conda-forge -c bioconda \
    python=3.11 strobealign semibin samtools bedtools hmmer
fi

if [ ! -x "${ENV_GN}/bin/genomad" ]; then
  "${MAMBA}" create -y -p "${ENV_GN}" -c conda-forge -c bioconda \
    python=3.11 genomad
fi

if [ ! -d "${DB_GENOMAD}/genomad_db" ]; then
  mkdir -p "${DB_GENOMAD}"
  PATH="${ENV_GN}/bin:${PATH}" "${ENV_GN}/bin/genomad" download-database "${DB_GENOMAD}"
fi

{
  echo -e "tool\tversion"
  echo -e "strobealign\t$("${ENV_SB}/bin/strobealign" --version 2>&1 | head -n1)"
  echo -e "SemiBin2\t$("${ENV_SB}/bin/SemiBin2" --version 2>&1 | head -n1)"
  echo -e "genomad\t$("${ENV_GN}/bin/genomad" --version 2>&1 | head -n1)"
} > "${ESS}/results/osc_audit/verified_v1_tool_versions.tsv"

for CID in COMM_07_MED_SINGLE_UNIF COMM_09_MED_PLASMID_HIGH; do
  CONTIGS="${SCRATCH}/work/${CID}/megahit/final.contigs.fa"
  R1="${SCRATCH}/work/${CID}/sim/${CID}_R1.fastq"
  R2="${SCRATCH}/work/${CID}/sim/${CID}_R2.fastq"
  WDIR="${SCRATCH}/work/v1_upgrade/${CID}"
  mkdir -p "${WDIR}/semibin2" "${WDIR}/genomad" "${OUT_V1}/${CID}"

  PATH="${ENV_SB}/bin:${PATH}" "${ENV_SB}/bin/strobealign" -t "${SLURM_CPUS_PER_TASK}" "${CONTIGS}" "${R1}" "${R2}" \
    | "${ENV_SB}/bin/samtools" sort -@ 8 -o "${WDIR}/mapped.sorted.bam"
  "${ENV_SB}/bin/samtools" index -@ 8 "${WDIR}/mapped.sorted.bam"

  PATH="${ENV_SB}/bin:${PATH}" "${ENV_SB}/bin/SemiBin2" single_easy_bin \
    -i "${CONTIGS}" \
    -b "${WDIR}/mapped.sorted.bam" \
    -o "${WDIR}/semibin2" \
    --threads "${SLURM_CPUS_PER_TASK}" \
    --environment human_gut

  rm -f "${WDIR}/mapped.sorted.bam" "${WDIR}/mapped.sorted.bam.bai"

  PATH="${ENV_GN}/bin:${PATH}" "${ENV_GN}/bin/genomad" end-to-end --cleanup --enable-score-calibration \
    --threads "${SLURM_CPUS_PER_TASK}" \
    "${CONTIGS}" "${WDIR}/genomad" "${DB_GENOMAD}/genomad_db"

  cp "${WDIR}/genomad/final.contigs_summary/final.contigs_plasmid_summary.tsv" "${OUT_V1}/${CID}/genomad_plasmids.tsv"
  cp "${WDIR}/genomad/final.contigs_summary/final.contigs_virus_summary.tsv" "${OUT_V1}/${CID}/genomad_viruses.tsv"
  ls -1 "${WDIR}/semibin2/output_bins/"*.fa* > "${OUT_V1}/${CID}/semibin2_bin_list.txt" || true
done
echo "MetaUQ V1 isolated-env SemiBin2 + geNomad validation complete."
