#!/usr/bin/env bash
#SBATCH --job-name=metauq_gate0b_decoy
#SBATCH --account=PCON0721
#SBATCH --partition=nextgen
#SBATCH --array=1-3,7%2
#SBATCH --time=01:30:00
#SBATCH --cpus-per-task=12
#SBATCH --mem=32G
#SBATCH --output=/fs/ess/PCON0721/Ke_lab/Elias/MetaUQ/logs/08_decoy_%A_%a.out
#SBATCH --error=/fs/ess/PCON0721/Ke_lab/Elias/MetaUQ/logs/08_decoy_%A_%a.err

set -euo pipefail
ESS="/fs/ess/PCON0721/Ke_lab/Elias/MetaUQ"
SCRATCH="/fs/scratch/PCON0721/MetaUQ"
export PATH="${SCRATCH}/micromamba/envs/metauq_phase0/bin:${PATH}"
CID=$(sed -n "$((SLURM_ARRAY_TASK_ID+2))p" "${ESS}/benchmark/pilot_community_design.tsv" | cut -f1)
OUT="${ESS}/results/gate0b/strain_decoy"
JOB_WORK="${SCRATCH}/work/gate0b_decoy/${SLURM_ARRAY_JOB_ID}/${CID}"
export TMPDIR="${JOB_WORK}/tmp"
mkdir -p "${TMPDIR}" "${OUT}"

python3 - "${ESS}" "${CID}" "${JOB_WORK}" <<'PYEOF'
import csv
from pathlib import Path
import sys

root, community, work = Path(sys.argv[1]), sys.argv[2], Path(sys.argv[3])
with (root / "benchmark/pilot_community_abundances.tsv").open() as source:
    members = {
        row["assembly_accession"]: row["species"]
        for row in csv.DictReader(source, delimiter="\t") if row["community_id"] == community
    }
if len(members) != len(set(members.values())) or not members:
    raise ValueError(f"{community}: expected one source assembly per species")

with (root / "benchmark/reference_genome_manifest.tsv").open() as source:
    decoys = {
        row["assembly_accession"]: row["species"] for row in csv.DictReader(source, delimiter="\t")
        if row["species"] in members.values() and row["assembly_accession"] not in members
    }
if not decoys:
    raise ValueError(f"{community}: no matched absent strain candidates")

base = root / "data/ref_genomes/ncbi_dataset_unpack/ncbi_dataset/data"
with (work / "present.txt").open("w") as present, (work / "present_plus_decoys.txt").open("w") as expanded, (work / "catalog.tsv").open("w") as ledger:
    print("assembly_accession\tspecies\trole", file=ledger)
    for group, role in ((members, "present"), (decoys, "decoy")):
        for accession, species in sorted(group.items()):
            fasta, = sorted((base / accession).glob(f"{accession}_*_genomic.fna"))
            if role == "present":
                print(fasta, file=present)
            print(fasta, file=expanded)
            print(accession, species, role, file=ledger, sep="\t")
PYEOF

READS="${SCRATCH}/work/${CID}/sim/${CID}"
for catalog in present present_plus_decoys; do
  dest="${OUT}/${CID}_${catalog}.tsv"
  coverm genome -1 "${READS}_R1.fastq" -2 "${READS}_R2.fastq" \
    --genome-fasta-list "${JOB_WORK}/${catalog}.txt" --methods mean count covered_fraction length \
    --min-covered-fraction 0 -t "${SLURM_CPUS_PER_TASK}" -o "${dest}.tmp"
  test "$(wc -l < "${dest}.tmp")" -gt 1
  mv "${dest}.tmp" "${dest}"
done
cp "${JOB_WORK}/catalog.tsv" "${OUT}/${CID}_catalog.tsv"
