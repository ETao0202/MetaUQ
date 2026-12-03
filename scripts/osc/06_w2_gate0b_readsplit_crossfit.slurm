#!/usr/bin/env bash
#SBATCH --job-name=metauq_w2_split
#SBATCH --account=PCON0721
#SBATCH --partition=nextgen
#SBATCH --time=06:00:00
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=16
#SBATCH --mem=64G
#SBATCH --output=/fs/ess/PCON0721/Ke_lab/Elias/MetaUQ/logs/06_w2_split_%j.out
#SBATCH --error=/fs/ess/PCON0721/Ke_lab/Elias/MetaUQ/logs/06_w2_split_%j.err

# Generate split-read and held-out-community comparison inputs.
set -euo pipefail

ESS_ROOT="/fs/ess/PCON0721/Ke_lab/Elias/MetaUQ"
SCRATCH_ROOT="/fs/scratch/PCON0721/MetaUQ"
THREADS="${SLURM_CPUS_PER_TASK:-16}"
export PATH="${SCRATCH_ROOT}/micromamba/envs/metauq_phase0/bin:${PATH}"
QC_BIN="${SCRATCH_ROOT}/micromamba/envs/metauq_checkm2/bin"
CHECKM2=(env "PATH=${QC_BIN}:${PATH}" "${QC_BIN}/checkm2")
DB=$(find "${SCRATCH_ROOT}/db/checkm2" -type f -name 'uniref100.KO.1.dmnd' -size +0c -print -quit)
[[ -n "${DB}" ]]
REF_LIST="${SCRATCH_ROOT}/db/gate0b_regimes/species_missing.txt"
test -s "${REF_LIST}"
OUT_DIR="${ESS_ROOT}/results/gate0b/dependence_controls"
RESUME_JOB="${1:-}"
if [[ -n "${RESUME_JOB}" && ! "${RESUME_JOB}" =~ ^[0-9]+$ ]]; then
  echo 'The checkpoint identifier must be a Slurm job number.' >&2
  exit 2
fi
SPLIT_WORK="${SCRATCH_ROOT}/work/gate0b_readsplit_${RESUME_JOB:-${SLURM_JOB_ID:?Run this script as a Slurm job}}"
mkdir -p "${OUT_DIR}" "${SPLIT_WORK}"

quality_catalog() {
  local bins="$1" qc="$2" output="$3"
  : > "${output}"
  if ! compgen -G "${bins}/*.fa" >/dev/null; then
    return
  fi
  test -s "${qc}"
  while IFS= read -r bin; do
    test -s "${bins}/${bin}.fa"
    printf '%s\n' "${bins}/${bin}.fa" >> "${output}"
  done < <(awk -F '\t' 'NR > 1 && $2 >= 50 && $3 < 10 { print $1 }' "${qc}")
}

profile() {
  local r1="$1" r2="$2" list="$3" out="$4"
  coverm genome -1 "${r1}" -2 "${r2}" --genome-fasta-list "${list}" \
    --methods mean count covered_fraction length --min-covered-fraction 0 -t "${THREADS}" \
    --dereplicate --dereplication-ani 99 --dereplication-aligned-fraction 60 \
    --dereplication-output-cluster-definition "${out%.tsv}_clusters.tsv" -o "${out}.tmp"
  [[ $(wc -l < "${out}.tmp") -gt 1 ]]
  mv "${out}.tmp" "${out}"
}

echo '=== Half A reconstruction, half B abundance ==='
for cid in COMM_02_MED_SINGLE_STAG COMM_05_MED_MULTI_STAG COMM_06_HIGH_MULTI_STAG COMM_09_MED_PLASMID_HIGH; do
  R1="${SCRATCH_ROOT}/work/${cid}/sim/${cid}_R1.fastq"
  R2="${SCRATCH_ROOT}/work/${cid}/sim/${cid}_R2.fastq"
  [[ -s "${R1}" && -s "${R2}" ]]
  SDIR="${SPLIT_WORK}/${cid}"
  mkdir -p "${SDIR}"/{halfA,halfB,mapA,binsA,tmp}
  export TMPDIR="${SDIR}/tmp"
  if [[ -s "${SDIR}/upstream_complete.txt" ]]; then
    test -s "${SDIR}/megahitA/final.contigs.fa"
    test -s "${SDIR}/mapA/depthA.txt"
    test -s "${SDIR}/halfB/R1.fq"
    test -s "${SDIR}/halfB/R2.fq"
    test "$(find "${SDIR}/binsA" -maxdepth 1 -name '*.fa' -size +0c | wc -l)" -eq "$(cat "${SDIR}/upstream_complete.txt")"
    echo "${cid}: resuming from reconstructed Half A bins"
  else
    # Both mates stay together because the same paired record indices define each half.
    for mate in 1 2; do
      input="${SCRATCH_ROOT}/work/${cid}/sim/${cid}_R${mate}.fastq"
      awk -v a="${SDIR}/halfA/R${mate}.fq" -v b="${SDIR}/halfB/R${mate}.fq" \
        '{ print > (int((NR-1)/4)%2 ? b : a) } END { if (NR % 4 != 0) exit 1 }' "${input}"
    done
    megahit -1 "${SDIR}/halfA/R1.fq" -2 "${SDIR}/halfA/R2.fq" -t "${THREADS}" -o "${SDIR}/megahitA"
    minimap2 -ax sr -t "${THREADS}" "${SDIR}/megahitA/final.contigs.fa" "${SDIR}/halfA/R1.fq" "${SDIR}/halfA/R2.fq" \
      | samtools sort -@ "${THREADS}" -o "${SDIR}/mapA/A.bam"
    samtools index "${SDIR}/mapA/A.bam"
    jgi_summarize_bam_contig_depths --outputDepth "${SDIR}/mapA/depthA.txt" "${SDIR}/mapA/A.bam"
    metabat2 -i "${SDIR}/megahitA/final.contigs.fa" -a "${SDIR}/mapA/depthA.txt" \
      -o "${SDIR}/binsA/bin" -t "${THREADS}" --seed 2026
    find "${SDIR}/binsA" -maxdepth 1 -name '*.fa' -size +0c | wc -l > "${SDIR}/upstream_complete.txt"
  fi
  if compgen -G "${SDIR}/binsA/*.fa" >/dev/null; then
    TMPDIR=/tmp "${CHECKM2[@]}" predict --threads "${THREADS}" --input "${SDIR}/binsA" --extension fa \
      --database_path "${DB}" --output-directory "${SDIR}/qc" --force
  fi
  quality_catalog "${SDIR}/binsA" "${SDIR}/qc/quality_report.tsv" "${SDIR}/qc_mags.txt"
  cat "${REF_LIST}" "${SDIR}/qc_mags.txt" > "${SDIR}/expanded_ref.txt"
  profile "${SDIR}/halfB/R1.fq" "${SDIR}/halfB/R2.fq" "${REF_LIST}" "${OUT_DIR}/${cid}_readsplit_ref_only.tsv"
  profile "${SDIR}/halfB/R1.fq" "${SDIR}/halfB/R2.fq" "${SDIR}/expanded_ref.txt" "${OUT_DIR}/${cid}_readsplit_expanded_ref.tsv"
done

echo '=== Fixed discovery catalog: COMM_01–08; held out: COMM_09–10 ==='
CATALOG="${SPLIT_WORK}/crossfit_catalog"
mkdir -p "${CATALOG}"/{mags,tmp}
export TMPDIR="${CATALOG}/tmp"
for cid in COMM_01_LOW_SINGLE_STAG COMM_02_MED_SINGLE_STAG COMM_03_HIGH_SINGLE_STAG COMM_04_LOW_MULTI_STAG COMM_05_MED_MULTI_STAG COMM_06_HIGH_MULTI_STAG COMM_07_MED_SINGLE_UNIF COMM_08_MED_MULTI_UNIF; do
  bins="${SCRATCH_ROOT}/work/${cid}/refinement/binette/final_bins"
  if ! compgen -G "${bins}/*.fa" >/dev/null; then
    bins="${SCRATCH_ROOT}/work/${cid}/metabat2"
  fi
  quality_catalog "${bins}" "${ESS_ROOT}/results/gate0a/${cid}/qc/checkm2/quality_report.tsv" "${CATALOG}/${cid}.txt"
  while IFS= read -r path; do
    ln -s "${path}" "${CATALOG}/mags/${cid}_$(basename "${path}")"
  done < "${CATALOG}/${cid}.txt"
done
cat "${REF_LIST}" > "${CATALOG}/expanded.txt"
find "${CATALOG}/mags" -maxdepth 1 -type l -name '*.fa' | sort >> "${CATALOG}/expanded.txt"
for held in COMM_09_MED_PLASMID_HIGH COMM_10_MED_PLASMID_LOW; do
  prefix="${SCRATCH_ROOT}/work/${held}/sim/${held}"
  [[ -s "${prefix}_R1.fastq" && -s "${prefix}_R2.fastq" ]]
  profile "${prefix}_R1.fastq" "${prefix}_R2.fastq" "${CATALOG}/expanded.txt" \
    "${OUT_DIR}/${held}_crossfitted_expanded_ref.tsv"
done
echo 'Gate 0B half-read and fixed-discovery control inputs complete.'
