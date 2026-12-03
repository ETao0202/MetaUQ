#!/usr/bin/env bash
set -euo pipefail

# ==============================================================================
# MetaUQ v1.1.0 Core Pipeline Acceptance & Locked 3-Arm Benchmark Harness (OSC)
# Executes Steps 1-4 on 2 independent public short-read datasets (Mori & PDAC),
# separating [STUB] dataflow checks from [REAL] execution & SLURM verification.
# ==============================================================================

REPO_DIR="${1:-/fs/scratch/PCON0721/MetaUQ/repo_v110}"
OUT_ROOT="${2:-/fs/scratch/PCON0721/MetaUQ/core_acceptance_v110}"
NF_BIN="/fs/scratch/PCON0721/MetaUQ/bin/nextflow"
ENVS_ROOT="/fs/scratch/PCON0721/MetaUQ/micromamba/envs"
P0_BIN="${ENVS_ROOT}/metauq_phase0/bin"

export HOME="/fs/scratch/PCON0721/MetaUQ/home_fake"
export NXF_HOME="/fs/scratch/PCON0721/MetaUQ/nxf_home"
export TMPDIR="/fs/scratch/PCON0721/MetaUQ/tmp"
export PATH="${P0_BIN}:${PATH}"

mkdir -p "${OUT_ROOT}" "${HOME}" "${NXF_HOME}" "${TMPDIR}"
cd "${REPO_DIR}"

echo "=== [0] Clean Environment Install & Unit Tests ==="
pip install --no-deps --no-build-isolation -e . >/dev/null
python3 -m unittest \
  tests/test_math_invariants.py \
  tests/test_sylph_decoy_pruner.py \
  tests/test_metauq_cli.py \
  tests/test_metauq_guards.py \
  tests/test_metauq_verify.py \
  tests/test_pipeline_integrity.py -v

SUMMARY_JSONL="${OUT_ROOT}/raw_run_records.jsonl"
rm -f "${SUMMARY_JSONL}"

record_run() {
  python3 - "$SUMMARY_JSONL" "$@" <<'PY'
import csv, json, sys
from pathlib import Path

out_jsonl, run_id, kind, dataset, arm, case_id, rc, wall_s, trace_path, extra_json = sys.argv[1:11]
tasks_completed = 0
tasks_cached = 0
tasks_failed = 0
downstream_launched = 0
downstream_prefixes = ("V1_SYLPH_PROFILE", "V1_MEGAHIT_ASSEMBLE", "V1_CONTIG_MAP_STROBEALIGN", "V1_SEMIBIN2_BIN", "V1_GENOMAD_CLASSIFY")
native_ids = []

tp = Path(trace_path)
if tp.exists() and tp.stat().st_size > 0:
    with tp.open() as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            st = r.get("status", "")
            nm = r.get("name", "")
            if st == "COMPLETED":
                tasks_completed += 1
            elif st == "CACHED":
                tasks_cached += 1
            elif st in ("FAILED", "ABORTED"):
                tasks_failed += 1
            if any(p in nm for p in downstream_prefixes):
                downstream_launched += 1
            nid = r.get("native_id", "")
            if nid and nid != "-":
                native_ids.append(nid)

rec = {
    "run_id": run_id,
    "kind": kind,
    "dataset": dataset,
    "arm": arm,
    "case_id": case_id,
    "exit_code": int(rc),
    "wall_seconds": round(float(wall_s), 2),
    "tasks_completed": tasks_completed,
    "tasks_cached": tasks_cached,
    "tasks_failed": tasks_failed,
    "downstream_launched": downstream_launched,
    "trace_path": trace_path,
    "extra": json.loads(extra_json),
}
with open(out_jsonl, "a") as fh:
    fh.write(json.dumps(rec) + "\n")
print(f"[RECORD] {run_id}: rc={rc} wall={wall_s}s completed={tasks_completed} cached={tasks_cached} failed={tasks_failed} downstream={downstream_launched}")
PY
}

# ------------------------------------------------------------------------------
# STEP 1: Entrypoint Regression & Real Smoke Acceptance
# ------------------------------------------------------------------------------
echo "=== [STEP 1A] [REAL] plugin_only smoke test (-profile test) ==="
t0=$(date +%s)
"${NF_BIN}" run main.nf -profile test -work-dir "${OUT_ROOT}/work_smoke" --outdir "${OUT_ROOT}/smoke_test_out"
rc=$?; t1=$(date +%s)
record_run "step1_plugin_smoke" "REAL" "smoke_cohort" "MetaUQ" "plugin_smoke" "$rc" "$((t1-t0))" \
  "${OUT_ROOT}/smoke_test_out/pipeline_info/execution_trace.tsv" '{}'

echo "=== [STEP 1B] [REAL NEGATIVE] empty plugin_only must exit non-zero ==="
mkdir -p "${OUT_ROOT}/empty_plugin_in"
t0=$(date +%s)
set +e
"${NF_BIN}" run main.nf --mode plugin_only --input "${OUT_ROOT}/empty_plugin_in" \
  -work-dir "${OUT_ROOT}/work_empty" --outdir "${OUT_ROOT}/empty_plugin_out" > "${OUT_ROOT}/empty_plugin.log" 2>&1
rc=$?; t1=$(date +%s)
set -e
if [ "$rc" -eq 0 ]; then
  echo "FATAL: empty plugin_only exited 0!" >&2
  exit 1
fi
record_run "step1_empty_plugin_negative" "REAL_NEGATIVE" "empty_dir" "MetaUQ" "empty_plugin_reject" "$rc" "$((t1-t0))" \
  "${OUT_ROOT}/empty_plugin_out/pipeline_info/execution_trace.tsv" '{"expected_nonzero":true}'

echo "=== [STEP 1C] [STUB] Grouped coassembly join regression ==="
mkdir -p "${OUT_ROOT}/stub_grouped_in"
printf 'sample_id,group_id,fastq_1,fastq_2\nS1,grpA,%s/S1_R1.fq.gz,%s/S1_R2.fq.gz\nS2,grpA,%s/S2_R1.fq.gz,%s/S2_R2.fq.gz\n' \
  "${OUT_ROOT}/stub_grouped_in" "${OUT_ROOT}/stub_grouped_in" "${OUT_ROOT}/stub_grouped_in" "${OUT_ROOT}/stub_grouped_in" \
  > "${OUT_ROOT}/stub_grouped_in/samplesheet.csv"
touch "${OUT_ROOT}/stub_grouped_in/S1_R1.fq.gz" "${OUT_ROOT}/stub_grouped_in/S1_R2.fq.gz" \
      "${OUT_ROOT}/stub_grouped_in/S2_R1.fq.gz" "${OUT_ROOT}/stub_grouped_in/S2_R2.fq.gz"
t0=$(date +%s)
"${NF_BIN}" run main.nf -stub-run --mode v1_stack --tier core --assembly_mode grouped \
  --input "${OUT_ROOT}/stub_grouped_in/samplesheet.csv" \
  -work-dir "${OUT_ROOT}/work_stub_grouped" --outdir "${OUT_ROOT}/stub_grouped_out"
rc=$?; t1=$(date +%s)
record_run "step1_stub_grouped" "STUB" "synthetic_grouped" "MetaUQ" "grouped_join" "$rc" "$((t1-t0))" \
  "${OUT_ROOT}/stub_grouped_out/pipeline_info/execution_trace.tsv" '{}'

echo "=== [STEP 1D] [STUB] Full 6-tier SRA stub (Bugs 1 & 3 regression) ==="
t0=$(date +%s)
"${NF_BIN}" run main.nf -stub-run --mode v1_stack --tier full --sra ERR9190637,ERR9190638 \
  -work-dir "${OUT_ROOT}/work_stub_full" --outdir "${OUT_ROOT}/stub_full_out"
rc=$?; t1=$(date +%s)
record_run "step1_stub_full_sra" "STUB" "synthetic_sra" "MetaUQ" "full_tier_sra_stub" "$rc" "$((t1-t0))" \
  "${OUT_ROOT}/stub_full_out/pipeline_info/execution_trace.tsv" '{}'

# ------------------------------------------------------------------------------
# Prepare Real Public Datasets & Reference DBs on OSC
# ------------------------------------------------------------------------------
SYLPH_DB="/fs/scratch/PCON0721/MetaUQ/db/sylph_gtdb_r220/gtdb-r220-c200-dbv1.syldb"
REF_CANDS="/fs/scratch/PCON0721/MetaUQ/db/gate0b_regimes/species_missing.txt"
REF_DIR="/fs/scratch/PCON0721/MetaUQ/db/gate0b_regimes/complete"
GENOMAD_DB="/fs/scratch/PCON0721/MetaUQ/db/genomad_db/genomad_db"

# Create typed boolean config overlay for Core V1 acceptance (avoids Nextflow 26 CLI string-bool parsing)
cat > "${OUT_ROOT}/core_osc.config" <<'CFG'
params {
    enable_fastqc      = false
    enable_checkm2     = false
    enable_nrmag_derep = false
}
CFG

# Create a compact Arm A/B (no auto-retry, errorStrategy=finish) config overlay
cat > "${OUT_ROOT}/arm_no_retry.config" <<'CFG'
process {
    errorStrategy = 'finish'
    maxRetries    = 0
}
CFG

# Prepare Dataset 1 (Mori public short-read: DRR466876, DRR466894)
DS1_DIR="${OUT_ROOT}/ds1_mori"
mkdir -p "${DS1_DIR}"
cat > "${DS1_DIR}/samplesheet.csv" <<'CSV'
sample_id,group_id,fastq_1,fastq_2
DRR466876,mori_grp1,/fs/scratch/PCON0721/MetaUQ/work/external_ko_mori/DRR466876/assembly/reads/DRR466876_R1.fastq.gz,/fs/scratch/PCON0721/MetaUQ/work/external_ko_mori/DRR466876/assembly/reads/DRR466876_R2.fastq.gz
DRR466894,mori_grp2,/fs/scratch/PCON0721/MetaUQ/work/external_ko_mori/DRR466894/assembly/reads/DRR466894_R1.fastq.gz,/fs/scratch/PCON0721/MetaUQ/work/external_ko_mori/DRR466894/assembly/reads/DRR466894_R2.fastq.gz
CSV

# Prepare Dataset 2 (Kartal et al. 2022 PDAC public short-read: ERR9295269, ERR9295230)
DS2_DIR="${OUT_ROOT}/ds2_pdac"
mkdir -p "${DS2_DIR}"
cat > "${DS2_DIR}/samplesheet.csv" <<'CSV'
sample_id,group_id,fastq_1,fastq_2
ERR9295269,pdac_grp1,/fs/scratch/PCON0721/MetaUQ/pdac_kartal_2022/fastq/ERR9295269_1.fastq.gz,/fs/scratch/PCON0721/MetaUQ/pdac_kartal_2022/fastq/ERR9295269_2.fastq.gz
ERR9295230,pdac_grp2,/fs/scratch/PCON0721/MetaUQ/pdac_kartal_2022/fastq/ERR9295230_1.fastq.gz,/fs/scratch/PCON0721/MetaUQ/pdac_kartal_2022/fastq/ERR9295230_2.fastq.gz
CSV

make_manifests() {
  local ddir="$1" s1="$2" g1="$3" s2="$4" g2="$5"
  cat > "${ddir}/manifest_healthy.tsv" <<EOF
sample_id	group_id	subject_id	split	abundance_denominator	reference_version	input_source
${s1}	${g1}	SUBJ_1	train	taxonomic_pct	gtdb_r220	${s1}_R1.fastq.gz
${s2}	${g2}	SUBJ_2	validation	taxonomic_pct	gtdb_r220	${s2}_R1.fastq.gz
EOF
  cat > "${ddir}/manifest_S1_group_mismatch.tsv" <<EOF
sample_id	group_id	subject_id	split	abundance_denominator	reference_version	input_source
${s1}	${g1}	SUBJ_1	train	taxonomic_pct	gtdb_r220	${s1}_R1.fastq.gz
${s2}	WRONG_GRP	SUBJ_2	validation	taxonomic_pct	gtdb_r220	${s2}_R1.fastq.gz
EOF
  cat > "${ddir}/manifest_S2_mixed_denom.tsv" <<EOF
sample_id	group_id	subject_id	split	abundance_denominator	reference_version	input_source
${s1}	${g1}	SUBJ_1	train	taxonomic_pct	gtdb_r220	${s1}_R1.fastq.gz
${s2}	${g2}	SUBJ_2	validation	sequence_pct	gtdb_r220	${s2}_R1.fastq.gz
EOF
  cat > "${ddir}/manifest_S3_split_leakage.tsv" <<EOF
sample_id	group_id	subject_id	split	abundance_denominator	reference_version	input_source
${s1}	${g1}	LEAKED_SUBJ	train	taxonomic_pct	gtdb_r220	${s1}_R1.fastq.gz
${s2}	${g2}	LEAKED_SUBJ	validation	taxonomic_pct	gtdb_r220	${s2}_R1.fastq.gz
EOF
}

make_manifests "${DS1_DIR}" "DRR466876" "mori_grp1" "DRR466894" "mori_grp2"
make_manifests "${DS2_DIR}" "ERR9295269" "pdac_grp1" "ERR9295230" "pdac_grp2"

run_dataset_suite() {
  local ds_name="$1"
  local ds_dir="$2"
  local ss="${ds_dir}/samplesheet.csv"

  local common_args=(
    --mode v1_stack --tier core
    -c "${OUT_ROOT}/core_osc.config"
    --input "${ss}"
    --sylph_db "${SYLPH_DB}"
    --reference_candidates "${REF_CANDS}"
    --ref_genome_dir "${REF_DIR}"
    --genomad_db "${GENOMAD_DB}"
    --db_version gtdb_r220
    -profile osc_mamba
  )

  echo "=== [${ds_name}] Arm A: H1_healthy (Native Nextflow, no preflight guard, no auto-retry) ==="
  t0=$(date +%s)
  "${NF_BIN}" run main.nf "${common_args[@]}" -c "${OUT_ROOT}/arm_no_retry.config" \
    -work-dir "${ds_dir}/work_armA" --outdir "${ds_dir}/out_armA_H1"
  rc=$?; t1=$(date +%s)
  record_run "${ds_name}_armA_H1" "REAL" "${ds_name}" "Arm_A" "H1_healthy" "$rc" "$((t1-t0))" \
    "${ds_dir}/out_armA_H1/pipeline_info/execution_trace.tsv" '{}'

  echo "=== [${ds_name}] Arm B: H1_healthy (+ Scientific Preflight Guard, no auto-retry) ==="
  t0=$(date +%s)
  "${NF_BIN}" run main.nf "${common_args[@]}" -c "${OUT_ROOT}/arm_no_retry.config" \
    --manifest "${ds_dir}/manifest_healthy.tsv" \
    -work-dir "${ds_dir}/work_armB" --outdir "${ds_dir}/out_armB_H1"
  rc=$?; t1=$(date +%s)
  record_run "${ds_name}_armB_H1" "REAL" "${ds_name}" "Arm_B" "H1_healthy" "$rc" "$((t1-t0))" \
    "${ds_dir}/out_armB_H1/pipeline_info/execution_trace.tsv" '{}'

  echo "=== [${ds_name}] Arm C: H1_healthy (+ Scientific Preflight Guard + Auto-Recovery) ==="
  t0=$(date +%s)
  "${NF_BIN}" run main.nf "${common_args[@]}" \
    --manifest "${ds_dir}/manifest_healthy.tsv" \
    -work-dir "${ds_dir}/work_armC" --outdir "${ds_dir}/out_armC_H1"
  rc=$?; t1=$(date +%s)
  record_run "${ds_name}_armC_H1" "REAL" "${ds_name}" "Arm_C" "H1_healthy" "$rc" "$((t1-t0))" \
    "${ds_dir}/out_armC_H1/pipeline_info/execution_trace.tsv" '{}'

  # Scientific Error Cases S1, S2, S3 across Arm A (no guard -> passes unblocked), Arm B & Arm C (must abort BEFORE downstream compute)
  for scase in S1_group_mismatch S2_mixed_denom S3_split_leakage; do
    echo "=== [${ds_name}] Arm_A: ${scase} (native Nextflow without manifest guard -> unblocked) ==="
    t0=$(date +%s)
    "${NF_BIN}" run main.nf "${common_args[@]}" -c "${OUT_ROOT}/arm_no_retry.config" \
      -resume -work-dir "${ds_dir}/work_armA" --outdir "${ds_dir}/out_Arm_A_${scase}" \
      > "${ds_dir}/Arm_A_${scase}.log" 2>&1
    rc=$?; t1=$(date +%s)
    record_run "${ds_name}_Arm_A_${scase}" "REAL" "${ds_name}" "Arm_A" "${scase}" "$rc" "$((t1-t0))" \
      "${ds_dir}/out_Arm_A_${scase}/pipeline_info/execution_trace.tsv" '{"expected_blocked":false}'

    for arm in Arm_B Arm_C; do
      local cfg_arg=()
      if [ "$arm" = "Arm_B" ]; then cfg_arg=(-c "${OUT_ROOT}/arm_no_retry.config"); fi
      echo "=== [${ds_name}] ${arm}: ${scase} (must abort BEFORE downstream compute) ==="
      t0=$(date +%s)
      set +e
      "${NF_BIN}" run main.nf "${common_args[@]}" "${cfg_arg[@]}" \
        --manifest "${ds_dir}/manifest_${scase}.tsv" \
        -work-dir "${ds_dir}/work_${arm}_${scase}" --outdir "${ds_dir}/out_${arm}_${scase}" \
        > "${ds_dir}/${arm}_${scase}.log" 2>&1
      rc=$?; t1=$(date +%s)
      set -e
      record_run "${ds_name}_${arm}_${scase}" "REAL" "${ds_name}" "${arm}" "${scase}" "$rc" "$((t1-t0))" \
        "${ds_dir}/out_${arm}_${scase}/pipeline_info/execution_trace.tsv" '{"expected_blocked":true}'
    done
  done

  # Controlled Fault Experiment F1: Mid-binning transient OOM (exit 137) on SemiBin2
  # Arm A & Arm B (maxRetries=0): resume from H1 workdir with fault injection -> FAILS on attempt 1
  for arm in Arm_A Arm_B; do
    local wdir="${ds_dir}/work_armA"
    local marg=()
    if [ "$arm" = "Arm_B" ]; then
      wdir="${ds_dir}/work_armB"
      marg=(--manifest "${ds_dir}/manifest_healthy.tsv")
    fi
    local marker="${ds_dir}/fault_marker_${arm}_F1"
    rm -f "${marker}"
    echo "=== [${ds_name}] ${arm}: F1_binning_oom137 (no auto-retry -> fails on attempt 1) ==="
    t0=$(date +%s)
    set +e
    "${NF_BIN}" run main.nf "${common_args[@]}" -c "${OUT_ROOT}/arm_no_retry.config" "${marg[@]}" \
      --inject_fault_stage semibin2 --inject_fault_exit 137 --inject_fault_marker "${marker}" \
      -resume -work-dir "${wdir}" --outdir "${ds_dir}/out_${arm}_F1" \
      > "${ds_dir}/${arm}_F1.log" 2>&1
    rc=$?; t1=$(date +%s)
    set -e
    record_run "${ds_name}_${arm}_F1" "REAL" "${ds_name}" "${arm}" "F1_binning_oom137" "$rc" "$((t1-t0))" \
      "${ds_dir}/out_${arm}_F1/pipeline_info/execution_trace.tsv" '{"expected_auto_recover":false}'
  done

  # Arm C (classified bounded retry on 137): auto-recovers in-run while keeping MEGAHIT assembly CACHED!
  local markerC="${ds_dir}/fault_marker_Arm_C_F1"
  rm -f "${markerC}"
  echo "=== [${ds_name}] Arm C: F1_binning_oom137 (classified auto-retry -> recovers & reuses assembly) ==="
  t0=$(date +%s)
  "${NF_BIN}" run main.nf "${common_args[@]}" \
    --manifest "${ds_dir}/manifest_healthy.tsv" \
    --inject_fault_stage semibin2 --inject_fault_exit 137 --inject_fault_marker "${markerC}" \
    -resume -work-dir "${ds_dir}/work_armC" --outdir "${ds_dir}/out_Arm_C_F1"
  rc=$?; t1=$(date +%s)
  record_run "${ds_name}_Arm_C_F1" "REAL" "${ds_name}" "Arm_C" "F1_binning_oom137" "$rc" "$((t1-t0))" \
    "${ds_dir}/out_Arm_C_F1/pipeline_info/execution_trace.tsv" '{"expected_auto_recover":true}'

  # Controlled Fault Experiment F2: Reference DB version swap -> DB-dependent tasks recompute, assembly/binning CACHED!
  echo "=== [${ds_name}] Arm C: F2_db_version_swap (gtdb_r220 -> gtdb_r220_revB with -resume) ==="
  t0=$(date +%s)
  "${NF_BIN}" run main.nf \
    --mode v1_stack --tier core \
    -c "${OUT_ROOT}/core_osc.config" \
    --input "${ss}" \
    --sylph_db "${SYLPH_DB}" \
    --reference_candidates "${REF_CANDS}" \
    --ref_genome_dir "${REF_DIR}" \
    --genomad_db "${GENOMAD_DB}" \
    --db_version gtdb_r220_revB \
    --manifest "${ds_dir}/manifest_healthy.tsv" \
    -profile osc_mamba \
    -resume -work-dir "${ds_dir}/work_armC" --outdir "${ds_dir}/out_Arm_C_F2_dbswap"
  rc=$?; t1=$(date +%s)
  record_run "${ds_name}_Arm_C_F2" "REAL" "${ds_name}" "Arm_C" "F2_db_version_swap" "$rc" "$((t1-t0))" \
    "${ds_dir}/out_Arm_C_F2_dbswap/pipeline_info/execution_trace.tsv" '{}'
}

# Run Dataset 1 (Mori) and Dataset 2 (PDAC)
run_dataset_suite "ds1_mori" "${DS1_DIR}"
run_dataset_suite "ds2_pdac" "${DS2_DIR}"

# ------------------------------------------------------------------------------
# STEP 1E: Real Native nf-core/mag Plugin Acceptance (using REAL assembled contigs & bins from Dataset 1!)
# ------------------------------------------------------------------------------
echo "=== [STEP 1E] [REAL] Native nf-core/mag plugin_only acceptance on real Mori contigs/bins ==="
NFCORE_DIR="${OUT_ROOT}/real_nfcore_mag_mori"
mkdir -p "${NFCORE_DIR}/Assembly/MEGAHIT" "${NFCORE_DIR}/GenomeBinning/SemiBin2/bins" "${NFCORE_DIR}/geNomad"
for sid in DRR466876 DRR466894; do
  cp "${DS1_DIR}/out_armC_H1/v1_assembly/${sid}_contigs.fa" "${NFCORE_DIR}/Assembly/MEGAHIT/MEGAHIT-${sid}.contigs.fa"
  for bf in "${DS1_DIR}/out_armC_H1/v1_bins/${sid}_bins/"*.fa*; do
    [ -f "$bf" ] || continue
    bn=$(basename "$bf")
    cp "$bf" "${NFCORE_DIR}/GenomeBinning/SemiBin2/bins/MEGAHIT-SemiBin2-${sid}.${bn}"
  done
  cp "${DS1_DIR}/out_armC_H1/v1_genomad/${sid}_plasmid_summary.tsv" "${NFCORE_DIR}/geNomad/${sid}_plasmid_summary.tsv"
done

t0=$(date +%s)
"${NF_BIN}" run main.nf --mode plugin_only --input "${NFCORE_DIR}" \
  -profile osc_mamba -work-dir "${OUT_ROOT}/work_nfcore_attach" --outdir "${OUT_ROOT}/out_nfcore_attach"
rc=$?; t1=$(date +%s)
record_run "step1_real_nfcore_mag_plugin" "REAL" "ds1_mori_nfcore_layout" "MetaUQ" "plugin_nfcore_real" "$rc" "$((t1-t0))" \
  "${OUT_ROOT}/out_nfcore_attach/pipeline_info/execution_trace.tsv" '{}'

# ------------------------------------------------------------------------------
# STEP 4 SLURM Scope: Real SLURM executor submission on debug-nextgen
# ------------------------------------------------------------------------------
echo "=== [STEP 4 SLURM] [REAL] SLURM executor verification (-profile slurm_debug_mamba) ==="
t0=$(date +%s)
"${NF_BIN}" run main.nf --mode plugin_only --input "${NFCORE_DIR}" \
  -profile slurm_debug_mamba -work-dir "${OUT_ROOT}/work_slurm_verify" --outdir "${OUT_ROOT}/out_slurm_verify"
rc=$?; t1=$(date +%s)
record_run "step4_slurm_executor_verify" "REAL_SLURM" "ds1_mori_nfcore_layout" "MetaUQ_SLURM" "slurm_plugin_real" "$rc" "$((t1-t0))" \
  "${OUT_ROOT}/out_slurm_verify/pipeline_info/execution_trace.tsv" '{}'

echo "=== ALL CORE ACCEPTANCE & 3-ARM BENCHMARK RUNS COMPLETED ==="
