#!/usr/bin/env bash
#SBATCH --job-name=metauq_ext_refs
#SBATCH --account=PCON0721
#SBATCH --partition=nextgen
#SBATCH --time=01:30:00
#SBATCH --cpus-per-task=8
#SBATCH --mem=24G
#SBATCH --output=/fs/ess/PCON0721/Ke_lab/Elias/MetaUQ/logs/11_ext_refs_%j.out
#SBATCH --error=/fs/ess/PCON0721/Ke_lab/Elias/MetaUQ/logs/11_ext_refs_%j.err
set -euo pipefail

ESS=/fs/ess/PCON0721/Ke_lab/Elias/MetaUQ
SCRATCH=/fs/scratch/PCON0721/MetaUQ
WORK="${SCRATCH}/work/external_ko_mori"
CORE="${SCRATCH}/micromamba/envs/metauq_phase0/bin"
CHECKM2="${SCRATCH}/micromamba/envs/metauq_checkm2/bin"
export PATH="${CORE}:${PATH}"
manifest="${ESS}/benchmark/external_mori_references.tsv"
db=$(find "${SCRATCH}/db/checkm2" -type f -name 'uniref100.KO.1.dmnd' -size +0c -print -quit)
test -n "${db}"
mkdir -p "${WORK}"
exec 9>"${WORK}/references.lock"
flock -n 9
if [[ -s "${WORK}/references/done.sha256" ]]; then
  cd "${WORK}/references"
  sha256sum --check done.sha256
  exit 0
fi
stage=$(mktemp -d "${WORK}/references.partial.XXXXXXXX")
trap 'rm -rf -- "${stage}"' EXIT
mkdir -p "${stage}/genomes" "${stage}/tmp"
awk -F '\t' 'NR > 1 { print $1 }' "${manifest}" > "${stage}/accessions.txt"
"${SCRATCH}/bin/datasets" download genome accession --inputfile "${stage}/accessions.txt" \
  --include genome,protein --no-progressbar --filename "${stage}/refs.zip"
unzip -q "${stage}/refs.zip" -d "${stage}/unpacked"

python - "${manifest}" "${stage}" <<'PY'
import csv
from pathlib import Path
import sys

manifest, stage = map(Path, sys.argv[1:])
package = stage / "unpacked/ncbi_dataset/data"
with (manifest.open() as source, (stage / "references.fna").open("w") as combined,
      (stage / "reference_proteins.faa").open("w") as proteins):
    for row in csv.DictReader(source, delimiter="\t"):
        accession = row["assembly_accession"]
        directory = package / accession
        genome, = directory.glob(f"{accession}_*_genomic.fna")
        length = 0
        with genome.open() as fasta, (stage / "genomes" / f"{accession}.fna").open("w") as named:
            for line in fasta:
                if line.startswith(">"):
                    line = f">{accession}__{line[1:].split()[0]}\n"
                else:
                    length += len(line.strip())
                named.write(line)
                combined.write(line)
        if length != int(row["genome_length_bp"]):
            raise ValueError(f"{accession}: reference length differs from published Table S1: {length}")
        with (directory / "protein.faa").open() as fasta:
            for line in fasta:
                if line.startswith(">"):
                    line = f">{accession}__{line[1:].split()[0]}\n"
                proteins.write(line)
        print(f"{accession}\t{length}")
PY

sylph sketch -t "${SLURM_CPUS_PER_TASK}" "${stage}/genomes/"*.fna -o "${stage}/sylph_db"
makeblastdb -in "${stage}/references.fna" -dbtype nucl -out "${stage}/blastdb"
"${CHECKM2}/diamond" blastp --db "${db}" --query "${stage}/reference_proteins.faa" \
  --out "${stage}/reference_ko_hits.tsv" --outfmt 6 --max-target-seqs 1 \
  --query-cover 80 --subject-cover 80 --id 30 --evalue 1e-5 \
  --threads "${SLURM_CPUS_PER_TASK}" --tmpdir "${stage}/tmp"
test -s "${stage}/reference_ko_hits.tsv"
cd "${stage}"
sha256sum references.fna reference_proteins.faa reference_ko_hits.tsv sylph_db.syldb genomes/*.fna > done.sha256
cd "${WORK}"
mv -T "${stage}" "${WORK}/references"
