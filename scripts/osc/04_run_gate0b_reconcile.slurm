#!/usr/bin/env bash
#SBATCH --job-name=metauq_gate0b
#SBATCH --account=PCON0721
#SBATCH --partition=nextgen
#SBATCH --time=06:00:00
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=16
#SBATCH --mem=64G
#SBATCH --output=/fs/ess/PCON0721/Ke_lab/Elias/MetaUQ/logs/04_gate0b_%j.out
#SBATCH --error=/fs/ess/PCON0721/Ke_lab/Elias/MetaUQ/logs/04_gate0b_%j.err

# MetaUQ Phase 0 — Step 04: Gate 0B MetaReconcile Pilot
# Collect same-sample baseline evidence for complete, strain-missing and species-missing catalogs.
set -euo pipefail

ESS_ROOT="/fs/ess/PCON0721/Ke_lab/Elias/MetaUQ"
SCRATCH_ROOT="/fs/scratch/PCON0721/MetaUQ"
export PATH="${SCRATCH_ROOT}/micromamba/envs/metauq_phase0/bin:${PATH}"
THREADS="${SLURM_CPUS_PER_TASK:-16}"
OUT_DIR="${ESS_ROOT}/results/gate0b"
DB_DIR="${SCRATCH_ROOT}/db/gate0b_regimes"

mkdir -p "${OUT_DIR}" "${DB_DIR}"/{complete,strain_missing,species_missing}

echo "=== Gate 0B: Building 3 Reference Regimes ==="
python3 - "${ESS_ROOT}" "${DB_DIR}" <<'PYEOF'
import csv, glob, os, sys
ess, db_dir = sys.argv[1], sys.argv[2]
ref_base = os.path.join(ess, "data/ref_genomes/ncbi_dataset_unpack/ncbi_dataset/data")
manifest = list(csv.DictReader(open(os.path.join(ess, "benchmark/reference_genome_manifest.tsv")), delimiter="\t"))

# Hold-out sets for controlled reference-incompleteness regimes
species_holdout = {"Bacteroides uniformis", "Roseburia intestinalis", "Akkermansia muciniphila", "Eggerthella lenta", "Fusobacterium nucleatum"}
strain_holdout_seen = set()

for r in manifest:
    acc = r["assembly_accession"]
    sp = r["species"]
    fnas = glob.glob(os.path.join(ref_base, acc, f"{acc}_*_genomic.fna"))
    if len(fnas) != 1:
        raise FileNotFoundError(f"Expected one downloaded assembly FASTA for {acc}")
    src = fnas[0]
    # 1. Complete reference
    os.symlink(src, os.path.join(db_dir, "complete", f"{acc}.fna")) if not os.path.exists(os.path.join(db_dir, "complete", f"{acc}.fna")) else None
    # 2. Strain-missing (keep only 1 representative strain per multi-strain species)
    if sp not in strain_holdout_seen:
        strain_holdout_seen.add(sp)
        dst = os.path.join(db_dir, "strain_missing", f"{acc}.fna")
        if not os.path.exists(dst): os.symlink(src, dst)
    # 3. Species-missing (remove 5 target species completely)
    if sp not in species_holdout:
        dst = os.path.join(db_dir, "species_missing", f"{acc}.fna")
        if not os.path.exists(dst): os.symlink(src, dst)
print("Prepared reference symlinks for complete, strain_missing, species_missing regimes.")
PYEOF

# One sample per invocation keeps the genome and read denominators traceable.
for reg in complete strain_missing species_missing; do
  sylph sketch -t "${THREADS}" "${DB_DIR}/${reg}"/*.fna -o "${DB_DIR}/${reg}_db"
done

coverm_profile() {
  local list="$1" out="$2"
  shift 2
  coverm genome -1 "${R1}" -2 "${R2}" --genome-fasta-list "${list}" \
    --methods mean count covered_fraction length --min-covered-fraction 0 -t "${THREADS}" -o "${out}.tmp" "$@"
  [[ $(wc -l < "${out}.tmp") -gt 1 ]]
  mv "${out}.tmp" "${out}"
}

find "${DB_DIR}/species_missing" -maxdepth 1 -name '*.fna' | sort > "${DB_DIR}/species_missing.txt"
while IFS= read -r cid; do
  R1="${SCRATCH_ROOT}/work/${cid}/sim/${cid}_R1.fastq"
  R2="${SCRATCH_ROOT}/work/${cid}/sim/${cid}_R2.fastq"
  [[ -s "${R1}" && -s "${R2}" ]] || { echo "${cid}: missing paired reads" >&2; exit 1; }
  export TMPDIR="${SCRATCH_ROOT}/work/${cid}/tmp_gate0b"
  mkdir -p "${TMPDIR}"
  for reg in complete strain_missing species_missing; do
    sylph profile -t "${THREADS}" "${DB_DIR}/${reg}_db.syldb" -1 "${R1}" -2 "${R2}" \
      -o "${OUT_DIR}/${cid}_sylph_${reg}.tsv"
  done

  QC_PATH="${ESS_ROOT}/results/gate0a/${cid}/qc/checkm2/quality_report.tsv"
  BIN_DIR="${SCRATCH_ROOT}/work/${cid}/refinement/binette/final_bins"
  if ! compgen -G "${BIN_DIR}/*.fa" >/dev/null; then
    BIN_DIR="${SCRATCH_ROOT}/work/${cid}/metabat2"
  fi
  MAG_LIST="${TMPDIR}/qc_mags.txt"
  EXP_LIST="${TMPDIR}/species_missing_plus_mags.txt"
  : > "${MAG_LIST}"
  if compgen -G "${BIN_DIR}/*.fa" >/dev/null; then
    [[ -s "${QC_PATH}" ]] || { echo "${cid}: missing MAG quality report" >&2; exit 1; }
    while IFS= read -r bin; do
      test -s "${BIN_DIR}/${bin}.fa"
      printf '%s\n' "${BIN_DIR}/${bin}.fa" >> "${MAG_LIST}"
    done < <(awk -F '\t' 'NR > 1 && $2 >= 50 && $3 < 10 { print $1 }' "${QC_PATH}")
  fi
  cat "${DB_DIR}/species_missing.txt" "${MAG_LIST}" > "${EXP_LIST}"
  if [[ -s "${MAG_LIST}" ]]; then
    coverm_profile "${MAG_LIST}" "${OUT_DIR}/${cid}_coverm_mags.tsv"
  fi
  coverm_profile "${DB_DIR}/species_missing.txt" "${OUT_DIR}/${cid}_coverm_species_missing.tsv" \
    --dereplicate --dereplication-ani 99 --dereplication-aligned-fraction 60 \
    --dereplication-output-cluster-definition "${OUT_DIR}/${cid}_species_missing_clusters.tsv"
  coverm_profile "${EXP_LIST}" "${OUT_DIR}/${cid}_coverm_expanded_ref.tsv" \
    --dereplicate --dereplication-ani 99 --dereplication-aligned-fraction 60 \
    --dereplication-output-cluster-definition "${OUT_DIR}/${cid}_expanded_ref_clusters.tsv"
done < <(awk -F '\t' 'NR > 1 && $1 != "COMM_00_SMOKE" { print $1 }' "${ESS_ROOT}/benchmark/pilot_community_design.tsv")

echo 'Gate 0B same-sample baseline profiling complete.'
