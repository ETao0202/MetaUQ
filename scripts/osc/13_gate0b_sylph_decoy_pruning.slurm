#!/usr/bin/env bash
#SBATCH --job-name=metauq_gate0b_sylph_prune
#SBATCH --account=PCON0721
#SBATCH --partition=nextgen
#SBATCH --array=1-3,7%2
#SBATCH --time=01:00:00
#SBATCH --cpus-per-task=12
#SBATCH --mem=32G
#SBATCH --output=/fs/ess/PCON0721/Ke_lab/Elias/MetaUQ/logs/13_sylph_prune_%A_%a.out
#SBATCH --error=/fs/ess/PCON0721/Ke_lab/Elias/MetaUQ/logs/13_sylph_prune_%A_%a.err

set -euo pipefail
ESS="/fs/ess/PCON0721/Ke_lab/Elias/MetaUQ"
SCRATCH="/fs/scratch/PCON0721/MetaUQ"
export PATH="${SCRATCH}/micromamba/envs/metauq_phase0/bin:${PATH}"
export PYTHONPATH="${ESS}:${PYTHONPATH:-}"

CID=$(sed -n "$((SLURM_ARRAY_TASK_ID+2))p" "${ESS}/benchmark/pilot_community_design.tsv" | cut -f1)
OUT="${ESS}/results/gate0b/strain_decoy_pruned"
JOB_WORK="${SCRATCH}/work/gate0b_sylph_prune/${SLURM_ARRAY_JOB_ID}/${CID}"
export TMPDIR="${JOB_WORK}/tmp"
mkdir -p "${TMPDIR}" "${OUT}"

# 1. Run Sylph-gated reference pruning on present + 12 absent strain decoys
python3 - "${ESS}" "${CID}" "${JOB_WORK}" <<'PYEOF'
import csv, sys
from pathlib import Path
from src.metareconcile.sylph_decoy_pruner import (
    PruningConfig, parse_sylph_profile, prune_reference_candidates
)

root, cid, work = Path(sys.argv[1]), sys.argv[2], Path(sys.argv[3])
cat_rows = list(csv.DictReader((root / f"results/gate0b/strain_decoy/{cid}_catalog.tsv").open(), delimiter="\t"))
candidates = [r["assembly_accession"] for r in cat_rows]
sylph = parse_sylph_profile(root / f"results/gate0b/{cid}_sylph_complete.tsv")
retained, pruned = prune_reference_candidates(candidates, sylph, PruningConfig())

base = root / "data/ref_genomes/ncbi_dataset_unpack/ncbi_dataset/data"
with (work / "pruned_catalog.txt").open("w") as fh:
    for acc in retained:
        fasta, = sorted((base / acc).glob(f"{acc}_*_genomic.fna"))
        print(fasta, file=fh)

with (work / "pruning_log.tsv").open("w", newline="") as fh:
    w = csv.writer(fh, delimiter="\t")
    w.writerow(["community_id", "assembly_accession", "status", "reason"])
    pruned_map = dict(pruned)
    for acc in candidates:
        if acc in pruned_map:
            w.writerow([cid, acc, "pruned", pruned_map[acc]])
        else:
            w.writerow([cid, acc, "retained", "passed_sylph_gate"])
PYEOF

# 2. Run CoverM competitive mapping ONLY on the Sylph-pruned reference set
READS="${SCRATCH}/work/${CID}/sim/${CID}"
dest="${OUT}/${CID}_sylph_pruned.tsv"
coverm genome -1 "${READS}_R1.fastq" -2 "${READS}_R2.fastq" \
  --genome-fasta-list "${JOB_WORK}/pruned_catalog.txt" \
  --methods mean count covered_fraction length \
  --min-covered-fraction 0 -t "${SLURM_CPUS_PER_TASK}" -o "${dest}.tmp"
test "$(wc -l < "${dest}.tmp")" -gt 1
mv "${dest}.tmp" "${dest}"
cp "${JOB_WORK}/pruning_log.tsv" "${OUT}/${CID}_pruning_log.tsv"
