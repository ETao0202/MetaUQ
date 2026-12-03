#!/usr/bin/env bash
#SBATCH --job-name=metauq_ext_score
#SBATCH --account=PCON0721
#SBATCH --partition=nextgen
#SBATCH --array=1-2
#SBATCH --time=02:00:00
#SBATCH --cpus-per-task=10
#SBATCH --mem=32G
#SBATCH --output=/fs/ess/PCON0721/Ke_lab/Elias/MetaUQ/logs/12_ext_score_%A_%a.out
#SBATCH --error=/fs/ess/PCON0721/Ke_lab/Elias/MetaUQ/logs/12_ext_score_%A_%a.err
set -euo pipefail

ESS=/fs/ess/PCON0721/Ke_lab/Elias/MetaUQ
SCRATCH=/fs/scratch/PCON0721/MetaUQ
export PATH="${SCRATCH}/micromamba/envs/metauq_phase0/bin:${PATH}"
CHECKM2="${SCRATCH}/micromamba/envs/metauq_checkm2/bin"
THREADS=${SLURM_CPUS_PER_TASK:?Run under Slurm}
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
line=$((SLURM_ARRAY_TASK_ID + 1))
run=$(cut -f1 "${ESS}/benchmark/external_mori_runs.tsv" | sed -n "${line}p")
[[ "${run}" =~ ^DRR[0-9]+$ ]]
work="${SCRATCH}/work/external_ko_mori/${run}"
ref="${SCRATCH}/work/external_ko_mori/references"
assembly="${work}/assembly"
[[ -s "${assembly}/done.tsv" && -s "${ref}/done.sha256" ]]
results="${ESS}/results/external_mori_ko"
mkdir -p "${results}"
exec 9>"${work}/score.lock"
flock -n 9
if [[ -s "${results}/${run}/metrics.tsv" ]]; then
  cat "${results}/${run}/metrics.tsv"
  exit 0
fi
stage=$(mktemp -d /tmp/metauq-score.XXXXXXXX)
publish=$(mktemp -d "${results}/.${run}.partial.XXXXXXXX")
trap 'rm -rf -- "${stage}" "${publish}"' EXIT
mkdir -p "${stage}/tmp"
# CheckM2's multiprocessing controller binds a Unix socket under TMPDIR.
export TMPDIR="${stage}/tmp"

sylph profile -t "${THREADS}" "${ref}/sylph_db.syldb" \
  -1 "${assembly}/reads/${run}_R1.fastq.gz" -2 "${assembly}/reads/${run}_R2.fastq.gz" \
  -o "${publish}/sylph_profile.tsv"
python "${ESS}/scripts/benchmark_external_ko_recovery.py" forecast "${ESS}" \
  "${ESS}/benchmark/external_mori_references.tsv" "${run}" "${publish}/sylph_profile.tsv" \
  "${publish}/forecast.tsv"
echo "$(date -Iseconds) ${run} forecast frozen before scoring"

bin_count=$(awk -F '\t' 'NR == 2 { print $5 }' "${assembly}/done.tsv")
[[ "${bin_count}" =~ ^[0-9]+$ ]]
shopt -s nullglob
bins=("${assembly}/bins/"*.fa)
[[ ${#bins[@]} -eq ${bin_count} ]]
blast="${stage}/contigs_vs_ref.tsv"
hits="${stage}/checkm2/diamond_output/DIAMOND_RESULTS.tsv"
if (( bin_count > 0 )); then
  cat "${bins[@]}" > "${stage}/binned_contigs.fna"
  blastn -query "${stage}/binned_contigs.fna" -db "${ref}/blastdb" \
    -outfmt '6 qseqid sseqid pident length qlen slen qstart qend sstart send evalue bitscore' \
    -perc_identity 95 -num_threads "${THREADS}" -out "${blast}"
  db=$(find "${SCRATCH}/db/checkm2" -type f -name 'uniref100.KO.1.dmnd' -size +0c -print -quit)
  test -n "${db}"
  env "PATH=${CHECKM2}:${PATH}" "${CHECKM2}/checkm2" predict --threads "${THREADS}" \
    --input "${assembly}/bins" --extension fa --database_path "${db}" \
    --output-directory "${stage}/checkm2" --force
  cp "${stage}/checkm2/quality_report.tsv" "${publish}/"
else
  mkdir -p "$(dirname "${hits}")"
  touch "${blast}" "${hits}"
fi
python "${ESS}/scripts/benchmark_external_ko_recovery.py" score "${publish}/forecast.tsv" \
  "${ref}/reference_ko_hits.tsv" "${blast}" "${assembly}/bins" "${hits}" "${bin_count}" "${publish}"
cp "${assembly}/done.tsv" "${publish}/assembly.tsv"
mv -T "${publish}" "${results}/${run}"
cat "${results}/${run}/metrics.tsv"
