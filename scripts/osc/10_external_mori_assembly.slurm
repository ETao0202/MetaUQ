#!/usr/bin/env bash
#SBATCH --job-name=metauq_ext_asm
#SBATCH --account=PCON0721
#SBATCH --partition=nextgen
#SBATCH --array=1-2
#SBATCH --time=02:30:00
#SBATCH --cpus-per-task=8
#SBATCH --mem=32G
#SBATCH --output=/fs/ess/PCON0721/Ke_lab/Elias/MetaUQ/logs/10_ext_asm_%A_%a.out
#SBATCH --error=/fs/ess/PCON0721/Ke_lab/Elias/MetaUQ/logs/10_ext_asm_%A_%a.err
set -euo pipefail

ESS=/fs/ess/PCON0721/Ke_lab/Elias/MetaUQ
SCRATCH=/fs/scratch/PCON0721/MetaUQ
export PATH="${SCRATCH}/micromamba/envs/metauq_phase0/bin:${PATH}"
THREADS=${SLURM_CPUS_PER_TASK:?Run under Slurm}
line=$((SLURM_ARRAY_TASK_ID + 1))
IFS=$'\t' read -r run sample mix pairs url1 md51 url2 md52 < <(sed -n "${line}p" "${ESS}/benchmark/external_mori_runs.tsv")
[[ "${run}" =~ ^DRR[0-9]+$ && -n "${md52}" ]]
work="${SCRATCH}/work/external_ko_mori/${run}"
mkdir -p "${work}"
exec 9>"${work}/assembly.lock"
flock -n 9
if [[ -s "${work}/assembly/done.tsv" ]]; then
  cat "${work}/assembly/done.tsv"
  exit 0
fi
stage=$(mktemp -d "${work}/assembly.partial.XXXXXXXX")
node_work=
trap 'rm -rf -- "${stage}"; if [[ -n "${node_work}" ]]; then rm -rf -- "${node_work}"; fi' EXIT
node_work=$(mktemp -d "${TMPDIR:-/tmp}/metauq_${run}.XXXXXXXX")
cache="${work}/read_cache"
mkdir -p "${cache}" "${stage}/megahit" "${node_work}/bins" "${node_work}/tmp"
ln -s "${cache}" "${stage}/reads"
export TMPDIR="${node_work}/tmp"

download() {
  local name=$1 url=$2 checksum=$3
  local file="${cache}/${name}" partial="${stage}/${name}.partial"
  if [[ -s "${file}" ]] && echo "${checksum}  ${file}" | md5sum --check; then
    return
  fi
  curl --fail --location --retry 3 --connect-timeout 15 --max-time 900 --silent --show-error \
    --output "${partial}" "${url}"
  echo "${checksum}  ${partial}" | md5sum --check
  mv "${partial}" "${file}"
}

r1="${run}_R1.fastq.gz"
r2="${run}_R2.fastq.gz"
download "${r1}" "${url1}" "${md51}"
download "${r2}" "${url2}" "${md52}"
echo "$(date -Iseconds) ${run} verified ENA mates"
cp "${cache}/${r1}" "${cache}/${r2}" "${node_work}/"
assembly_memory=$((SLURM_MEM_PER_NODE * 1024 * 1024 * 3 / 4))
megahit -1 "${node_work}/${r1}" -2 "${node_work}/${r2}" -t "${THREADS}" \
  --memory "${assembly_memory}" -o "${node_work}/megahit"
contigs="${node_work}/megahit/final.contigs.fa"
test -s "${contigs}"
map_threads=$((THREADS - 2))
minimap2 -ax sr -t "${map_threads}" "${contigs}" "${node_work}/${r1}" "${node_work}/${r2}" |
  samtools sort -@ 1 -T "${TMPDIR}/sort" -o "${node_work}/contigs.sorted.bam"
samtools index "${node_work}/contigs.sorted.bam"
jgi_summarize_bam_contig_depths --outputDepth "${node_work}/depth.txt" "${node_work}/contigs.sorted.bam"
metabat2 -i "${contigs}" -a "${node_work}/depth.txt" -o "${node_work}/bins/bin" -t "${THREADS}" --seed 1337
cp "${contigs}" "${node_work}/megahit/log" "${stage}/megahit/"
cp -R "${node_work}/bins" "${stage}/bins"
bin_count=$(find "${stage}/bins" -type f -name '*.fa' | wc -l | tr -d '[:space:]')
printf 'run_accession\tsample_accession\tmix\tread_pairs\tbin_count\n%s\t%s\t%s\t%s\t%s\n' \
  "${run}" "${sample}" "${mix}" "${pairs}" "${bin_count}" > "${stage}/done.tsv"
mv -T "${stage}" "${work}/assembly"
cat "${work}/assembly/done.tsv"
