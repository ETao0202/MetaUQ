#!/usr/bin/env bash
set -euo pipefail

# ==============================================================================
# MetaUQ Unified Auto Acceptance Suite for OSC (Slurm + Apptainer)
# Verifies 4 independent input routes + resume + missing-DB/missing-read isolation:
#   1. Paired FASTQ end-to-end (QC -> Assembly -> Binning -> Derep -> Abundance -> Annotation -> Bacterial GEM)
#   2. Existing contigs + BAM
#   3. Existing MAG / bins_dir (no reads -> abundance/MICOM missing_input, Annotation & GEM proceed)
#   4. Multi-library same biological sample (short + long + contigs + fungal genome)
#   5. Breakpoint resume (-resume on existing OUTDIR/plan.json)
#   6. Missing optional DB degradation (skip missing DBs without blocking valid branches)
# ==============================================================================

REPO_DIR="${1:-/fs/ess/PCON0721/Ke_lab/Elias/MetaUQ}"
RUN_ROOT="${2:-/fs/scratch/PCON0721/MetaUQ/unified_acceptance}"
PAIRED_DIR="${3:-}"
DB_ROOT="${METAUQ_DB_ROOT:-/fs/scratch/PCON0721/MetaUQ/db}"

SCRATCH="/fs/scratch/PCON0721/MetaUQ"
export HOME="${HOME:-${SCRATCH}/home_fake}"
export NXF_HOME="${NXF_HOME:-${SCRATCH}/nxf_home}"
core_tmpdir=${APPTAINERENV_TMPDIR:-${TMPDIR:-/tmp}}
if (( $(printf '%s' "$core_tmpdir" | wc -c) > 64 )); then core_tmpdir=/tmp; fi
export TMPDIR="$core_tmpdir"
export PATH="${SCRATCH}/micromamba/envs/metauq_phase0/bin:${SCRATCH}/bin:${PATH}"

mkdir -p "${RUN_ROOT}" "${HOME}" "${NXF_HOME}"
cd "${REPO_DIR}"

echo "=== [1] Paired-End FASTQ End-to-End (or Public SRA DRR466876) ==="
OUT_PE="${RUN_ROOT}/01_paired_e2e"
if [[ -n "${PAIRED_DIR}" ]]; then
    ./scripts/metauq auto "${PAIRED_DIR}" "${OUT_PE}" --db-root "${DB_ROOT}" --executor slurm --runtime apptainer
else
    ./scripts/metauq auto DRR466876 "${OUT_PE}" --db-root "${DB_ROOT}" --executor slurm --runtime apptainer
fi
test -s "${OUT_PE}/plan.json"
test -s "${OUT_PE}/INDEX.md"
test -s "${OUT_PE}/cohort_index.json"
test -s "${OUT_PE}/cohort_summary.tsv"

echo "=== [2] Existing Contigs + BAM Route ==="
OUT_CB="${RUN_ROOT}/02_contigs_bam"
CB_CSV="${RUN_ROOT}/contigs_bam_input.csv"
CONTIG_FILE=$(find "${OUT_PE}/v1_assembly" -maxdepth 2 -type f -name '*_contigs.fa' | head -n 1 || true)
BAM_FILE=$(find "${OUT_PE}/work" -type f -name '*_mapped.sorted.bam' | head -n 1 || true)
if [[ -n "${CONTIG_FILE}" && -n "${BAM_FILE}" ]]; then
    printf 'sample_id,contigs,bam,domain\nsample_cb,%s,%s,bacteria\n' "${CONTIG_FILE}" "${BAM_FILE}" > "${CB_CSV}"
    ./scripts/metauq auto "${CB_CSV}" "${OUT_CB}" --db-root "${DB_ROOT}" --executor slurm --runtime apptainer
    test -s "${OUT_CB}/INDEX.md"
fi

echo "=== [3] Existing Bins/MAG Directory Route (No Reads -> Annotation & GEM Run, Abundance Marked missing_input) ==="
OUT_BINS="${RUN_ROOT}/03_existing_bins_no_reads"
BINS_CSV="${RUN_ROOT}/bins_input.csv"
NRMAG_DIR="${OUT_PE}/v1_nrmag_catalog/nrmag_catalog"
if [[ -d "${NRMAG_DIR}" ]] && find "${NRMAG_DIR}" -maxdepth 1 -type f -name '*.fa' | grep -q .; then
    printf 'sample_id,bins_dir,domain\nbins_only,%s,bacteria\n' "${NRMAG_DIR}" > "${BINS_CSV}"
    ./scripts/metauq auto "${BINS_CSV}" "${OUT_BINS}" --db-root "${DB_ROOT}" --executor slurm --runtime apptainer
    grep -q 'missing_input' "${OUT_BINS}/cohort_summary.tsv"
    test -s "${OUT_BINS}/INDEX.md"
fi

echo "=== [4] Same-Sample Multi-Library Route ==="
OUT_MULTI="${RUN_ROOT}/04_multi_library"
if [[ -n "${PAIRED_DIR}" ]] && [[ -n "${CONTIG_FILE}" && -n "${BAM_FILE}" ]]; then
    R1=$(find "${PAIRED_DIR}" -maxdepth 1 -type f \( -name '*_R1*.fq*' -o -name '*_R1*.fastq*' -o -name '*_1*.f*q*' \) | sort | head -n 1)
    R2=$(find "${PAIRED_DIR}" -maxdepth 1 -type f \( -name '*_R2*.fq*' -o -name '*_R2*.fastq*' -o -name '*_2*.f*q*' \) | sort | head -n 1)
    MULTI_CSV="${RUN_ROOT}/multi_lib.csv"
    cat > "${MULTI_CSV}" <<CSV
sample_id,library_id,parent_library_ids,domain,fastq_1,fastq_2,contigs,bam,bins_dir
MultiS,short_lib,,auto,${R1},${R2},,,
MultiS,asm_lib,short_lib,auto,,,${CONTIG_FILE},${BAM_FILE},
MultiS,mag_lib,asm_lib,bacteria,,,,,${NRMAG_DIR}
CSV
    ./scripts/metauq auto "${MULTI_CSV}" "${OUT_MULTI}" --db-root "${DB_ROOT}" --executor slurm --runtime apptainer
    test -s "${OUT_MULTI}/INDEX.md"
fi

echo "=== [5] Breakpoint Resume Check ==="
./scripts/metauq auto DRR466876 "${OUT_PE}" --db-root "${DB_ROOT}" --executor slurm --runtime apptainer --resume || \
    ./scripts/metauq auto "${PAIRED_DIR:-DRR466876}" "${OUT_PE}" --db-root "${DB_ROOT}" --executor slurm --runtime apptainer --resume
python3 - "${OUT_PE}/plan.json" <<'PY'
import json, sys
p = json.loads(open(sys.argv[1]).read())
assert p["execution"]["auto_resume_detected"] is True
print("Resume plan verified:", p["plan_id"][:12])
PY

echo "=== [6] Missing-Database Isolation Check (Only checkm2_db present; missing Bakta/GTDB/geNomad/CheckV do not crash CheckM2/CarveMe) ==="
OUT_PARTIAL="${RUN_ROOT}/06_missing_db_isolation"
PARTIAL_DB="${RUN_ROOT}/partial_db"
mkdir -p "${PARTIAL_DB}"
if [[ -e "${DB_ROOT}/checkm2_db" ]]; then
    ln -sfn "${DB_ROOT}/checkm2_db" "${PARTIAL_DB}/checkm2_db"
fi
if [[ -n "${CONTIG_FILE}" && -n "${BAM_FILE}" ]]; then
    ./scripts/metauq auto "${CB_CSV}" "${OUT_PARTIAL}" --db-root "${PARTIAL_DB}" --executor slurm --runtime apptainer
    grep -q 'missing_database' "${OUT_PARTIAL}/cohort_summary.tsv"
    test -s "${OUT_PARTIAL}/INDEX.md"
fi

echo "=== OSC Unified Acceptance Suite Complete ==="
