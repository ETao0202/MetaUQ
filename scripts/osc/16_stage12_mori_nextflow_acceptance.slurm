#!/usr/bin/env bash
#SBATCH --job-name=metauq_mori_nf_e2e
#SBATCH --account=PCON0721
#SBATCH --partition=nextgen
#SBATCH --time=03:00:00
#SBATCH --cpus-per-task=16
#SBATCH --mem=64G
#SBATCH --output=/fs/ess/PCON0721/Ke_lab/Elias/MetaUQ/logs/16_mori_nf_e2e_%j.out
#SBATCH --error=/fs/ess/PCON0721/Ke_lab/Elias/MetaUQ/logs/16_mori_nf_e2e_%j.err

# Stage 1 & 2 Acceptance Run:
# Runs decoupled, verify-stage-gated MetaUQ V1_REFERENCE_STACK via Nextflow 26.10.7
# from raw Mori shotgun FASTQs (DRR466876, DRR466894) -> Sylph -> forecast-recovery +
# prune-decoys -> pruned CoverM competitive mapping -> MEGAHIT -> strobealign BAM ->
# SemiBin2 || geNomad -> calibrate-replicon -> metauq audit (JSON ledger + HTML report),
# followed by an automated `-resume` cache-reuse verification.

set -euo pipefail
ESS="/fs/ess/PCON0721/Ke_lab/Elias/MetaUQ"
SCRATCH="/fs/scratch/PCON0721/MetaUQ"
MORI="${SCRATCH}/work/external_ko_mori"
OUT="${ESS}/results/stage12_mori_e2e"
WORK="${SCRATCH}/nf_work_mori_e2e"

export HOME="${SCRATCH}/home_fake"
export NXF_HOME="${SCRATCH}/nxf_home"
export TMPDIR="${SCRATCH}/tmp"
export PATH="${SCRATCH}/micromamba/envs/metauq_phase0/bin:${SCRATCH}/bin:${PATH}"

mkdir -p "${HOME}" "${NXF_HOME}" "${TMPDIR}" "${OUT}"

SAMPLESHEET="${SCRATCH}/mori_e2e_samplesheet.csv"
cat > "${SAMPLESHEET}" <<EOF
sample_id,fastq_1,fastq_2
DRR466876,${MORI}/DRR466876/assembly/reads/DRR466876_R1.fastq.gz,${MORI}/DRR466876/assembly/reads/DRR466876_R2.fastq.gz
DRR466894,${MORI}/DRR466894/assembly/reads/DRR466894_R1.fastq.gz,${MORI}/DRR466894/assembly/reads/DRR466894_R2.fastq.gz
EOF

cd "${ESS}"
echo "=== [1/2] FRESH END-TO-END NEXTFLOW V1_STACK RUN ON MORI (DRR466876, DRR466894) ==="
nextflow run nextflow/main.nf \
  -profile osc_mamba \
  --mode v1_stack \
  --input "${SAMPLESHEET}" \
  --sylph_db "${MORI}/references/sylph_db.syldb" \
  --reference_candidates "${MORI}/references/accessions.txt" \
  --ref_genome_dir "${MORI}/references/genomes" \
  --genomad_db "${SCRATCH}/db/genomad_db/genomad_db" \
  --outdir "${OUT}" \
  -work-dir "${WORK}" \
  -ansi-log false

echo "=== [2/2] AUTOMATED -resume CACHE-REUSE VERIFICATION ==="
nextflow run nextflow/main.nf \
  -profile osc_mamba \
  --mode v1_stack \
  --input "${SAMPLESHEET}" \
  --sylph_db "${MORI}/references/sylph_db.syldb" \
  --reference_candidates "${MORI}/references/accessions.txt" \
  --ref_genome_dir "${MORI}/references/genomes" \
  --genomad_db "${SCRATCH}/db/genomad_db/genomad_db" \
  --outdir "${OUT}" \
  -work-dir "${WORK}" \
  -resume \
  -ansi-log false

echo "=== STAGE 1 & 2 MORI E2E ACCEPTANCE COMPLETE ==="
ls -lh "${OUT}/05_cohort_audit" "${OUT}/pipeline_info"
