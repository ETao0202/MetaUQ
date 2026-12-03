#!/usr/bin/env bash
#SBATCH --job-name=metauq_smoke
#SBATCH --account=PCON0721
#SBATCH --partition=nextgen
#SBATCH --time=02:00:00
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=16
#SBATCH --mem=32G
#SBATCH --output=/fs/ess/PCON0721/Ke_lab/Elias/MetaUQ/logs/02_smoke_%j.out
#SBATCH --error=/fs/ess/PCON0721/Ke_lab/Elias/MetaUQ/logs/02_smoke_%j.err

# MetaUQ Phase 0 — Step 02: Gate 0A Smoke Test (COMM_00_SMOKE: 5 genomes, 1M PE reads)
# Runs: InSilicoSeq -> MEGAHIT -> minimap2 -> MetaBAT2 -> CheckM2 + BLAST ground truth
set -euo pipefail

ESS_ROOT="/fs/ess/PCON0721/Ke_lab/Elias/MetaUQ"
SCRATCH_ROOT="/fs/scratch/PCON0721/MetaUQ"
export MAMBA_ROOT_PREFIX="${SCRATCH_ROOT}/micromamba"
export PATH="${MAMBA_ROOT_PREFIX}/envs/metauq_phase0/bin:${PATH}"
CHECKM2=("${MAMBA_ROOT_PREFIX}/bin/micromamba" run -n metauq_checkm2 checkm2)
CHECKM2DB=$(find "${SCRATCH_ROOT}/db/checkm2" -type f -name 'uniref100.KO.1.dmnd' -size +0c -print -quit)
[[ -n "${CHECKM2DB}" ]] || { echo 'CheckM2 database is missing' >&2; exit 1; }
SMOKE_DIR="${SCRATCH_ROOT}/work/COMM_00_SMOKE"
OUT_LOG_TSV="${ESS_ROOT}/results/smoke/smoke_stage_telemetry.tsv"
THREADS="${SLURM_CPUS_PER_TASK:-16}"

mkdir -p "${SMOKE_DIR}"/{genomes,sim,megahit,mapping,metabat2,checkm2,truth} "${ESS_ROOT}/results/smoke"
echo -e "stage\ttool\ttool_version\texit_code\truntime_sec\tpeak_rss_kb\toutput_dir" > "${OUT_LOG_TSV}"

run_stage() {
  local stage="$1" tool="$2" ver="$3" outdir="$4"
  shift 4
  local t0=$(date +%s)
  local time_log="${SMOKE_DIR}/${stage}_time.txt"
  set +e
  /usr/bin/time -v "$@" 2> "${time_log}"
  local rc=$?
  set -e
  local t1=$(date +%s)
  local dt=$((t1 - t0))
  local rss=$(grep -i "Maximum resident set size" "${time_log}" | awk '{print $NF}' || echo "NA")
  echo -e "${stage}\t${tool}\t${ver}\t${rc}\t${dt}\t${rss}\t${outdir}" >> "${OUT_LOG_TSV}"
  if [ "${rc}" -ne 0 ]; then
    echo "STAGE FAILED: ${stage} (exit ${rc}). See ${time_log}" >&2
    tail -n 45 "${time_log}" >&2
    exit "${rc}"
  fi
}

# Prepare 5-genome FASTA & abundance list from pilot_community_abundances.tsv
python3 - "${ESS_ROOT}" "${SMOKE_DIR}" <<'PYEOF'
import csv, glob, os, sys
ess, sdir = sys.argv[1], sys.argv[2]
ref_base = os.path.join(ess, "data/ref_genomes/ncbi_dataset_unpack/ncbi_dataset/data")
ab_file = os.path.join(ess, "benchmark/pilot_community_abundances.tsv")
out_cat = os.path.join(sdir, "genomes/smoke_refs.fna")
out_ab = os.path.join(sdir, "genomes/smoke_abund.tsv")

with open(ab_file) as f, open(out_cat, "w") as fna_out, open(out_ab, "w") as ab_out:
    for r in csv.DictReader(f, delimiter="\t"):
        if r["community_id"] != "COMM_00_SMOKE":
            continue
        acc = r["assembly_accession"]
        fnas = glob.glob(os.path.join(ref_base, acc, f"{acc}_*_genomic.fna"))
        if not fnas:
            raise FileNotFoundError(f"Missing FASTA for {acc}")
        # Prefix headers with assembly_accession for unambiguous ground-truth mapping
        with open(fnas[0]) as fin:
            seq_ids = []
            seq_lens = []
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

# 1. Read Simulation (InSilicoSeq)
ISS_VER=$(iss --version 2>&1 | head -n1 || echo "unknown")
run_stage "simulation" "InSilicoSeq" "${ISS_VER}" "${SMOKE_DIR}/sim" \
  iss generate --genomes "${SMOKE_DIR}/genomes/smoke_refs.fna" \
    --abundance_file "${SMOKE_DIR}/genomes/smoke_abund.tsv" \
    --n_reads 2000000 --model HiSeq --seed 1000 --cpus "${THREADS}" \
    --output "${SMOKE_DIR}/sim/COMM_00_SMOKE"

# 2. Assembly (MEGAHIT)
MEGAHIT_VER=$(megahit --version 2>&1 | head -n1 || echo "unknown")
rm -rf "${SMOKE_DIR}/megahit"
run_stage "assembly" "MEGAHIT" "${MEGAHIT_VER}" "${SMOKE_DIR}/megahit" \
  megahit -1 "${SMOKE_DIR}/sim/COMM_00_SMOKE_R1.fastq" \
          -2 "${SMOKE_DIR}/sim/COMM_00_SMOKE_R2.fastq" \
          -t "${THREADS}" -o "${SMOKE_DIR}/megahit"

# 3. Mapping & Depth (minimap2 + samtools + jgi_summarize_bam_contig_depths)
MM2_VER=$(minimap2 --version 2>&1 | head -n1 || echo "unknown")
run_stage "mapping" "minimap2" "${MM2_VER}" "${SMOKE_DIR}/mapping" \
  bash -o pipefail -c "minimap2 -ax sr -t ${THREADS} ${SMOKE_DIR}/megahit/final.contigs.fa ${SMOKE_DIR}/sim/COMM_00_SMOKE_R1.fastq ${SMOKE_DIR}/sim/COMM_00_SMOKE_R2.fastq | samtools sort -@ ${THREADS} -o ${SMOKE_DIR}/mapping/sorted.bam && samtools index ${SMOKE_DIR}/mapping/sorted.bam && jgi_summarize_bam_contig_depths --outputDepth ${SMOKE_DIR}/mapping/depth.txt ${SMOKE_DIR}/mapping/sorted.bam"

# 4. Traditional Binning Baseline (MetaBAT2)
MB2_VER=$(metabat2 --help 2>&1 | grep -i version | head -n1 || echo "unknown")
run_stage "binning_metabat2" "MetaBAT2" "${MB2_VER}" "${SMOKE_DIR}/metabat2" \
  metabat2 -i "${SMOKE_DIR}/megahit/final.contigs.fa" \
           -a "${SMOKE_DIR}/mapping/depth.txt" \
           -o "${SMOKE_DIR}/metabat2/bin" -t "${THREADS}" --seed 1000

# 5. Ground-Truth Contig Alignment (BLASTN: MAG-E >=99% id)
BLAST_VER=$(blastn -version 2>&1 | head -n1 || echo "unknown")
run_stage "ground_truth_blast" "BLAST+" "${BLAST_VER}" "${SMOKE_DIR}/truth" \
  bash -c "makeblastdb -in ${SMOKE_DIR}/genomes/smoke_refs.fna -dbtype nucl -out ${SMOKE_DIR}/truth/refdb && blastn -query ${SMOKE_DIR}/megahit/final.contigs.fa -db ${SMOKE_DIR}/truth/refdb -outfmt '6 qseqid sseqid pident length qlen slen qstart qend sstart send evalue bitscore' -perc_identity 95 -num_threads ${THREADS} -out ${SMOKE_DIR}/truth/contigs_vs_ref.blast6.tsv"

# 6. CheckM2
CM2_VER=$("${CHECKM2[@]}" --version)
run_stage "qc_checkm2" "CheckM2" "${CM2_VER}" "${SMOKE_DIR}/checkm2" \
  "${CHECKM2[@]}" predict --threads "${THREADS}" --input "${SMOKE_DIR}/metabat2" --extension fa \
  --database_path "${CHECKM2DB}" --output-directory "${SMOKE_DIR}/checkm2" --force
[[ -s "${SMOKE_DIR}/truth/contigs_vs_ref.blast6.tsv" ]]
[[ $(wc -l < "${SMOKE_DIR}/checkm2/quality_report.tsv") -gt 1 ]]
cp "${SMOKE_DIR}/checkm2/quality_report.tsv" "${ESS_ROOT}/results/smoke/quality_report.tsv"

echo "Smoke test finished successfully. Telemetry:"
cat "${OUT_LOG_TSV}"
