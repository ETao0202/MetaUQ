#!/usr/bin/env bash
#SBATCH --job-name=metauq_gate0a_ko
#SBATCH --account=PCON0721
#SBATCH --partition=nextgen
#SBATCH --time=02:00:00
#SBATCH --cpus-per-task=16
#SBATCH --mem=32G
#SBATCH --output=/fs/ess/PCON0721/Ke_lab/Elias/MetaUQ/logs/09_ko_%j.out
#SBATCH --error=/fs/ess/PCON0721/Ke_lab/Elias/MetaUQ/logs/09_ko_%j.err
set -euo pipefail

ESS=/fs/ess/PCON0721/Ke_lab/Elias/MetaUQ
SCRATCH=/fs/scratch/PCON0721/MetaUQ
CORE="${SCRATCH}/micromamba/envs/metauq_phase0/bin"
CHECKM2="${SCRATCH}/micromamba/envs/metauq_checkm2/bin"
DB=$(find "${SCRATCH}/db/checkm2" -type f -name 'uniref100.KO.1.dmnd' -size +0c -print -quit)
test -n "${DB}"
WORK="${SCRATCH}/work/gate0a_ko_${SLURM_JOB_ID:?Run as a Slurm job}"
mkdir -p "${WORK}/tmp"
"${CORE}/python" - "${ESS}" > "${WORK}/reference_proteins.faa" <<'PYEOF'
from pathlib import Path
import csv
import sys

root = Path(sys.argv[1])
download = root / "data/ref_genomes/ncbi_dataset_unpack/ncbi_dataset/data"
with (root / "benchmark/reference_genome_manifest.tsv").open() as source:
    for row in csv.DictReader(source, delimiter="\t"):
        accession = row["assembly_accession"]
        with (download / accession / "protein.faa").open() as fasta:
            for line in fasta:
                if line.startswith(">"):
                    print(f">{accession}__{line[1:].split()[0]}")
                else:
                    print(line, end="")
PYEOF

# Match the installed CheckM2 1.1.0 protein hit parameters.
"${CHECKM2}/diamond" blastp --db "${DB}" --query "${WORK}/reference_proteins.faa" \
  --out "${WORK}/reference_ko_hits.tsv" --outfmt 6 --max-target-seqs 1 \
  --query-cover 80 --subject-cover 80 --id 30 --evalue 1e-5 \
  --threads "${SLURM_CPUS_PER_TASK}" --tmpdir "${WORK}/tmp"
test -s "${WORK}/reference_ko_hits.tsv"
"${CORE}/python" "${ESS}/scripts/score_ko_repertoire.py" "${ESS}" "${SCRATCH}" "${WORK}/reference_ko_hits.tsv"
