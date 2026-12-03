#!/usr/bin/env bash
#SBATCH --job-name=metauq_gate0a
#SBATCH --account=PCON0721
#SBATCH --partition=nextgen
#SBATCH --array=1-10
#SBATCH --time=08:00:00
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=16
#SBATCH --mem=64G
#SBATCH --output=/fs/ess/PCON0721/Ke_lab/Elias/MetaUQ/logs/03_gate0a_%A_%a.out
#SBATCH --error=/fs/ess/PCON0721/Ke_lab/Elias/MetaUQ/logs/03_gate0a_%A_%a.err

# MetaUQ Phase 0 — Step 03: Gate 0A Pilot Array (10 independent gut communities)
# Runs: InSilicoSeq -> MEGAHIT -> minimap2 -> MetaBAT2 (traditional) + SemiBin2 (deep) -> Binette/DAS_Tool -> CheckM2/GUNC/Barrnap/tRNAscan-SE + BLASTN ground truth
# IMPORTANT: Only submit AFTER 02_smoke_test_gate0a.slurm passes and resource budget is calibrated!
set -euo pipefail

ESS_ROOT="/fs/ess/PCON0721/Ke_lab/Elias/MetaUQ"
SCRATCH_ROOT="/fs/scratch/PCON0721/MetaUQ"
export MAMBA_ROOT_PREFIX="${SCRATCH_ROOT}/micromamba"
export PATH="${MAMBA_ROOT_PREFIX}/envs/metauq_phase0/bin:${MAMBA_ROOT_PREFIX}/envs/metauq_deepbin/bin:${PATH}"
CHECKM2_BIN="${MAMBA_ROOT_PREFIX}/envs/metauq_checkm2/bin"
CHECKM2=(env "PATH=${CHECKM2_BIN}:${PATH}" "${CHECKM2_BIN}/checkm2")
CHECKM2DB=$(find "${SCRATCH_ROOT}/db/checkm2" -type f -name 'uniref100.KO.1.dmnd' -size +0c -print -quit)
[[ -n "${CHECKM2DB}" ]] || { echo 'CheckM2 database is missing' >&2; exit 1; }
case "${1:-}" in
  ''|--resume-checkm2) ;;
  *) echo "Unknown argument: $1" >&2; exit 2 ;;
esac
DESIGN="${ESS_ROOT}/benchmark/pilot_community_design.tsv"
THREADS="${SLURM_CPUS_PER_TASK:-16}"

# Line index: header=1, COMM_00_SMOKE=2, COMM_01..COMM_10 = lines 3..12
LINE_NUM=$((SLURM_ARRAY_TASK_ID + 2))
IFS=$'\t' read -r CID SEED N_PAIRS DTIER SMODE AMODE MMODE N_GEN N_PL < <(sed -n "${LINE_NUM}p" "${DESIGN}")
N_READS=$((N_PAIRS * 2))

WDIR="${SCRATCH_ROOT}/work/${CID}"
RES_DIR="${ESS_ROOT}/results/gate0a/${CID}"
TELEM="${RES_DIR}/stage_telemetry.tsv"

run_stage() {
  local stage="$1" tool="$2" ver="$3"
  shift 3
  local t0=$(date +%s)
  local tlog="${RES_DIR}/${stage}_time.log"
  set +e
  /usr/bin/time -v "$@" 2> "${tlog}"
  local rc=$?
  set -e
  local dt=$(( $(date +%s) - t0 ))
  local rss=$(grep -i "Maximum resident set size" "${tlog}" | awk '{print $NF}' || echo "NA")
  echo -e "${CID}\t${stage}\t${tool}\t${ver}\t${rc}\t${dt}\t${rss}" >> "${TELEM}"
  return "${rc}"
}

if [[ "${1:-}" == --resume-checkm2 ]]; then
  awk -F '\t' -v cid="${CID}" '
    $1 == cid && $5 == 0 { passed[$2] = 1 }
    END {
      if (!(passed["simulation"] && passed["assembly_megahit"] && passed["mapping_contigs"] &&
            passed["mapping_ref_truth"] && passed["binning_metabat2"] && passed["ground_truth_blast"])) exit 1
    }' "${TELEM}" || { echo "${CID}: upstream telemetry has missing or failed stages" >&2; exit 1; }
  [[ -s "${WDIR}/truth/contigs_vs_ref.blast6.tsv" && -d "${WDIR}/metabat2" ]] || {
    echo "${CID}: saved upstream artifacts are missing" >&2; exit 1;
  }
  echo "${CID}: reusing verified assembly, bins and truth alignment for CheckM2"
else
  mkdir -p "${WDIR}"/{genomes,sim,megahit,mapping,metabat2,semibin2,refinement,qc,truth} "${RES_DIR}"
  printf 'community_id\tstage\ttool\ttool_version\texit_code\truntime_sec\tpeak_rss_kb\n' > "${TELEM}"

  # 0. Build community FASTA & abundance file
  python3 - "${ESS_ROOT}" "${WDIR}" "${CID}" <<'PYEOF'
import csv, glob, os, sys
ess, wdir, cid = sys.argv[1], sys.argv[2], sys.argv[3]
ref_base = os.path.join(ess, "data/ref_genomes/ncbi_dataset_unpack/ncbi_dataset/data")
ab_file = os.path.join(ess, "benchmark/pilot_community_abundances.tsv")
out_cat = os.path.join(wdir, "genomes/refs.fna")
out_ab = os.path.join(wdir, "genomes/abund.tsv")

with open(ab_file) as f, open(out_cat, "w") as fna_out, open(out_ab, "w") as ab_out:
    for r in csv.DictReader(f, delimiter="\t"):
        if r["community_id"] != cid:
            continue
        acc = r["assembly_accession"]
        fnas = glob.glob(os.path.join(ref_base, acc, f"{acc}_*_genomic.fna"))
        if not fnas:
            raise FileNotFoundError(f"Missing FASTA for {acc}")
        with open(fnas[0]) as fin:
            seq_ids, seq_lens = [], []
            cur_id, cur_len = None, 0
            for line in fin:
                if line.startswith(">"):
                    if cur_id:
                        seq_ids.append(cur_id); seq_lens.append(cur_len)
                    orig = line[1:].strip().split()[0]
                    cur_id = f"{acc}__{orig}"
                    cur_len = 0
                    fna_out.write(f">{cur_id}\n")
                else:
                    cur_len += len(line.strip())
                    fna_out.write(line)
            if cur_id:
                seq_ids.append(cur_id); seq_lens.append(cur_len)
        tot = sum(seq_lens)
        g_ab = float(r["true_seq_rel_abund"])
        for sid, slen in zip(seq_ids, seq_lens):
            ab_out.write(f"{sid}\t{g_ab * (slen / tot):.10f}\n")
PYEOF

  # 1. Read Simulation
  run_stage "simulation" "InSilicoSeq" "$(iss --version 2>&1 | head -n1 || echo NA)" \
    iss generate --genomes "${WDIR}/genomes/refs.fna" \
      --abundance_file "${WDIR}/genomes/abund.tsv" \
      --n_reads "${N_READS}" --model HiSeq --seed "${SEED}" --cpus "${THREADS}" \
      --output "${WDIR}/sim/${CID}"

  # 2. Assembly (MEGAHIT)
  rm -rf "${WDIR}/megahit"
  run_stage "assembly_megahit" "MEGAHIT" "$(megahit --version 2>&1 | head -n1 || echo NA)" \
    megahit -1 "${WDIR}/sim/${CID}_R1.fastq" -2 "${WDIR}/sim/${CID}_R2.fastq" \
            -t "${THREADS}" -o "${WDIR}/megahit"

  # 3. Read Mapping to Contigs & Reference Genomes (for realized coverage truth)
  run_stage "mapping_contigs" "minimap2" "$(minimap2 --version 2>&1 | head -n1 || echo NA)" \
    bash -o pipefail -c "minimap2 -ax sr -t ${THREADS} ${WDIR}/megahit/final.contigs.fa ${WDIR}/sim/${CID}_R1.fastq ${WDIR}/sim/${CID}_R2.fastq | samtools sort -@ ${THREADS} -o ${WDIR}/mapping/contigs.sorted.bam && samtools index ${WDIR}/mapping/contigs.sorted.bam && jgi_summarize_bam_contig_depths --outputDepth ${WDIR}/mapping/depth.txt ${WDIR}/mapping/contigs.sorted.bam"

  run_stage "mapping_ref_truth" "minimap2" "$(minimap2 --version 2>&1 | head -n1 || echo NA)" \
    bash -o pipefail -c "minimap2 -ax sr -t ${THREADS} ${WDIR}/genomes/refs.fna ${WDIR}/sim/${CID}_R1.fastq ${WDIR}/sim/${CID}_R2.fastq | samtools sort -@ ${THREADS} -o ${WDIR}/mapping/refs.sorted.bam && samtools index ${WDIR}/mapping/refs.sorted.bam"

  # 4. Traditional Binning Baseline (MetaBAT2)
  run_stage "binning_metabat2" "MetaBAT2" "$(metabat2 --help 2>&1 | grep -i version | head -n1 || echo NA)" \
    metabat2 -i "${WDIR}/megahit/final.contigs.fa" -a "${WDIR}/mapping/depth.txt" \
             -o "${WDIR}/metabat2/bin" -t "${THREADS}" --seed "${SEED}"

  # 5. Modern Deep-Learning Binning Baseline (SemiBin2)
  if command -v SemiBin2 >/dev/null 2>&1; then
    run_stage "binning_semibin2" "SemiBin2" "$(SemiBin2 --version 2>&1 | head -n1 || echo NA)" \
      SemiBin2 single_easy_bin -i "${WDIR}/megahit/final.contigs.fa" -b "${WDIR}/mapping/contigs.sorted.bam" \
               -o "${WDIR}/semibin2" -t "${THREADS}" --random-seed "${SEED}" --compression none || true
  fi

  # 6. Multi-Tool Refinement (Binette preferred, fallback DAS_Tool)
  if command -v binette >/dev/null 2>&1 && [ -d "${WDIR}/semibin2/output_bins" ]; then
    run_stage "refinement_binette" "Binette" "$(binette --version 2>&1 | head -n1 || echo NA)" \
      binette -d "${WDIR}/metabat2" "${WDIR}/semibin2/output_bins" \
              -c "${WDIR}/megahit/final.contigs.fa" -o "${WDIR}/refinement/binette" -t "${THREADS}" || true
  fi

  # 7. Ground-Truth Contig Alignment (BLASTN)
  run_stage "ground_truth_blast" "BLAST+" "$(blastn -version 2>&1 | head -n1 || echo NA)" \
    bash -c "makeblastdb -in ${WDIR}/genomes/refs.fna -dbtype nucl -out ${WDIR}/truth/refdb && blastn -query ${WDIR}/megahit/final.contigs.fa -db ${WDIR}/truth/refdb -outfmt '6 qseqid sseqid pident length qlen slen qstart qend sstart send evalue bitscore' -perc_identity 95 -num_threads ${THREADS} -out ${WDIR}/truth/contigs_vs_ref.blast6.tsv"
fi

# 8. Quality Control (CheckM2, GUNC, Barrnap, tRNAscan-SE) on refined (or MetaBAT2) bins
shopt -s nullglob
BIN_TARGET="${WDIR}/refinement/binette/final_bins"
bins=("${BIN_TARGET}"/*.fa)
if (( ${#bins[@]} == 0 )); then
  BIN_TARGET="${WDIR}/metabat2"
  bins=("${BIN_TARGET}"/*.fa)
fi
if (( ${#bins[@]} > 0 )); then
  cm2_ver=$("${CHECKM2[@]}" --version)
  run_stage "qc_checkm2" "CheckM2" "${cm2_ver}" \
    "${CHECKM2[@]}" predict --threads "${THREADS}" --input "${BIN_TARGET}" --extension fa \
    --database_path "${CHECKM2DB}" --output-directory "${WDIR}/qc/checkm2" --force
  [[ $(wc -l < "${WDIR}/qc/checkm2/quality_report.tsv") -eq $(( ${#bins[@]} + 1 )) ]]
else
  echo "${CID}: MetaBAT2/refinement returned zero bins"
fi
if command -v gunc >/dev/null 2>&1 && [ -n "${GUNC_DB:-}" ]; then
  run_stage "qc_gunc" "GUNC" "$(gunc --version 2>&1 | head -n1 || echo NA)" \
    gunc run --input_dir "${BIN_TARGET}" --file_suffix .fa --out_dir "${WDIR}/qc/gunc" --threads "${THREADS}" --db_file "${GUNC_DB}" || true
fi

# Copy compact key outputs to persistent ESS results
cp "${WDIR}/truth/contigs_vs_ref.blast6.tsv" "${RES_DIR}/"
if (( ${#bins[@]} > 0 )); then
  mkdir -p "${RES_DIR}/qc/checkm2"
  cp "${WDIR}/qc/checkm2/quality_report.tsv" "${RES_DIR}/qc/checkm2/"
fi
printf '%s\n' "${#bins[@]}" > "${RES_DIR}/bin_count.txt"
echo "Gate 0A community ${CID} finished."
