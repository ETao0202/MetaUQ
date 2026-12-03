#!/usr/bin/env bash
#SBATCH --job-name=metauq_pdac_v1_mag
#SBATCH --account=PCON0721
#SBATCH --partition=nextgen
#SBATCH --array=1-24%8
#SBATCH --time=04:00:00
#SBATCH --cpus-per-task=16
#SBATCH --mem=48G
#SBATCH --output=/fs/ess/PCON0721/Ke_lab/Elias/MetaUQ/logs/21_pdac_v1_mag_%A_%a.out
#SBATCH --error=/fs/ess/PCON0721/Ke_lab/Elias/MetaUQ/logs/21_pdac_v1_mag_%A_%a.err

# Deep V1 Stack Assembly + SemiBin2 + geNomad (>=1kb pre-filtered) + CheckM2 + MetaUQ `calibrate-replicon`
# on a balanced 24-sample PDAC discovery+validation core (6 ES PC, 6 ES CTR, 6 DE PC, 6 DE CTR).
# Uses node-local $TMPDIR for sorting and cleans temporary BAMs immediately after binning.

set -euo pipefail
ESS="/fs/ess/PCON0721/Ke_lab/Elias/MetaUQ"
SCRATCH="/fs/scratch/PCON0721/MetaUQ"
MANIFEST="${ESS}/benchmark/pdac_kartal_2022/pdac_cross_cohort_manifest.tsv"
FQ_DIR="${SCRATCH}/pdac_kartal_2022/fastq"
ENV_P0="${SCRATCH}/micromamba/envs/metauq_phase0/bin"
ENV_SB="${SCRATCH}/micromamba/envs/metauq_semibin2/bin"
ENV_GN="${SCRATCH}/micromamba/envs/metauq_genomad/bin"
ENV_CM="${SCRATCH}/micromamba/envs/metauq_checkm2/bin"
DB_GN="${SCRATCH}/db/genomad_db/genomad_db"
DB_CM="${SCRATCH}/db/checkm2/CheckM2_database/uniref100.KO.1.dmnd"

export HOME="${SCRATCH}/home_fake"
export TMPDIR="${SLURM_TMPDIR:-${SCRATCH}/tmp}"
mkdir -p "${HOME}" "${TMPDIR}"

# Map array index 1..24 -> balanced 6 per group across lines 2..81 of manifest:
#   1..6  -> ES PC  (manifest rows 2..7)
#   7..12 -> ES CTR (manifest rows 22..27)
#   13..18 -> DE PC (manifest rows 42..47)
#   19..24 -> DE CTR (manifest rows 62..67)
IDX=$((SLURM_ARRAY_TASK_ID - 1))
GRP=$((IDX / 6))
OFF=$((IDX % 6))
LINE_NUM=$((2 + GRP * 20 + OFF))
ROW=$(sed -n "${LINE_NUM}p" "${MANIFEST}")
[ -z "${ROW}" ] && exit 0
SID=$(echo "${ROW}" | cut -f1)

F1="${FQ_DIR}/${SID}_1.fastq.gz"
F2="${FQ_DIR}/${SID}_2.fastq.gz"
if [ ! -s "${F1}" ] || [ ! -s "${F2}" ]; then
  echo "[SKIP] Missing FASTQ for ${SID}"
  exit 0
fi

WDIR="${SCRATCH}/pdac_kartal_2022/work/${SID}"
OUT_REP="${ESS}/results/pdac_kartal_2022/03_calibrate_replicon"
OUT_CM="${ESS}/results/pdac_kartal_2022/v1_checkm2"
mkdir -p "${WDIR}" "${OUT_REP}" "${OUT_CM}"

# 1. MEGAHIT assembly (skip if already verified)
CONTIGS="${WDIR}/contigs.fa"
if [ ! -s "${CONTIGS}" ]; then
  rm -rf "${WDIR}/megahit"
  "${ENV_P0}/megahit" -1 "${F1}" -2 "${F2}" -t "${SLURM_CPUS_PER_TASK}" -o "${WDIR}/megahit"
  mv "${WDIR}/megahit/final.contigs.fa" "${CONTIGS}"
  rm -rf "${WDIR}/megahit"
fi
"${ENV_P0}/metauq" verify-stage --stage megahit --path "${CONTIGS}" --kind fasta --min-records 1

# 2. strobealign + SemiBin2 (clean BAM immediately)
BINS_DIR="${WDIR}/semibin2/output_bins"
if [ ! -d "${BINS_DIR}" ] || [ "$(ls -1 "${BINS_DIR}"/*.fa* 2>/dev/null | wc -l)" -eq 0 ]; then
  BAM="${TMPDIR}/${SID}.sorted.bam"
  PATH="${ENV_SB}:${ENV_P0}:${PATH}" strobealign -t "${SLURM_CPUS_PER_TASK}" "${CONTIGS}" "${F1}" "${F2}" \
    | "${ENV_SB}/samtools" sort -@ 4 -T "${TMPDIR}/${SID}_sort" -o "${BAM}"
  "${ENV_SB}/samtools" quickcheck "${BAM}"
  "${ENV_SB}/samtools" index -@ 4 "${BAM}"
  PATH="${ENV_SB}:${ENV_P0}:${PATH}" SemiBin2 single_easy_bin \
    -i "${CONTIGS}" -b "${BAM}" -o "${WDIR}/semibin2" \
    --threads "${SLURM_CPUS_PER_TASK}" --environment human_gut
  rm -f "${BAM}" "${BAM}.bai"
fi

# 3. geNomad (>=1 kb pre-filtered for ~40-50% speedup & RAM savings)
PLAS="${WDIR}/genomad_plasmids.tsv"
if [ ! -s "${PLAS}" ]; then
  "${ENV_P0}/python3" - <<PY
with open("${CONTIGS}") as fin, open("${WDIR}/contigs_ge1kb.fa", "w") as fout:
    hdr, seq = None, []
    for line in fin:
        if line.startswith(">"):
            if hdr is not None and sum(len(s) for s in seq) >= 1000:
                fout.write(hdr + "".join(seq))
            hdr, seq = line, []
        else:
            seq.append(line)
    if hdr is not None and sum(len(s) for s in seq) >= 1000:
        fout.write(hdr + "".join(seq))
PY
  PATH="${ENV_GN}:${ENV_P0}:${PATH}" genomad end-to-end --cleanup --enable-score-calibration \
    --threads "${SLURM_CPUS_PER_TASK}" "${WDIR}/contigs_ge1kb.fa" "${WDIR}/genomad_out" "${DB_GN}"
  cp "${WDIR}/genomad_out/contigs_ge1kb_summary/contigs_ge1kb_plasmid_summary.tsv" "${PLAS}"
  rm -f "${WDIR}/contigs_ge1kb.fa"
fi

# 4. Build contig table & run MetaUQ calibrate-replicon
"${ENV_P0}/python3" - <<PY
import csv, gzip
from pathlib import Path

c2b = {}
for fa in sorted(Path("${BINS_DIR}").glob("*.fa*")):
    op = gzip.open if fa.suffix == ".gz" else open
    with op(fa, "rt") as fh:
        for line in fh:
            if line.startswith(">"):
                c2b[line[1:].split()[0]] = fa.name

pscore = {}
with open("${PLAS}") as fh:
    for r in csv.DictReader(fh, delimiter="\t"):
        pscore[r["seq_name"]] = float(r.get("plasmid_score", 0.0))

with open("${CONTIGS}") as fh, open("${WDIR}/replicon_in.tsv", "w", newline="") as out:
    w = csv.writer(out, delimiter="\t")
    w.writerow(["contig_id", "length_bp", "bin_id", "plasmid_score"])
    cid, clen = None, 0
    for line in fh:
        if line.startswith(">"):
            if cid is not None and clen >= 1000:
                w.writerow([cid, clen, c2b.get(cid, "unbinned"), f"{pscore.get(cid, 0.0):.4f}"])
            cid = line[1:].split()[0]
            clen = 0
        else:
            clen += len(line.strip())
    if cid is not None and clen >= 1000:
        w.writerow([cid, clen, c2b.get(cid, "unbinned"), f"{pscore.get(cid, 0.0):.4f}"])
PY

"${ENV_P0}/metauq" calibrate-replicon \
  --input "${WDIR}/replicon_in.tsv" \
  --out-contigs "${OUT_REP}/${SID}_replicon_contigs.tsv" \
  --out-summary "${OUT_REP}/${SID}_replicon_summary.tsv"

# 5. CheckM2 quality assessment on SemiBin2 bins
CM_OUT="${OUT_CM}/${SID}_checkm2_quality.tsv"
if [ ! -s "${CM_OUT}" ] && [ "$(ls -1 "${BINS_DIR}"/*.fa* 2>/dev/null | wc -l)" -gt 0 ]; then
  EXT="fa.gz"
  ls -1 "${BINS_DIR}"/*.fa >/dev/null 2>&1 && EXT="fa"
  PATH="${ENV_CM}:${ENV_P0}:${PATH}" checkm2 predict \
    --threads "${SLURM_CPUS_PER_TASK}" --input "${BINS_DIR}" \
    --output-directory "${WDIR}/checkm2_out" --database_path "${DB_CM}" -x "${EXT}" --force
  cp "${WDIR}/checkm2_out/quality_report.tsv" "${CM_OUT}"
fi

echo "[DONE] ${SID} full V1 assembly + SemiBin2 + geNomad + CheckM2 + calibrate-replicon complete."
