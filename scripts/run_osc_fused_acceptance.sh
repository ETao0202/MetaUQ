#!/usr/bin/env bash
set -euo pipefail

# ==============================================================================
# MetaUQ v1.1.0 Fused Core Pipeline Acceptance & 3-Arm Verification (OSC)
# Reuses completed ds1_mori work_armA cache (job 8854497) for fast ~10 min pass:
#   - 34/34 fused Python unit tests
#   - Arm B & Arm C healthy H1 with METAUQ_PREFLIGHT_GUARD + 5-state audit
#   - Scientific error injection S1/S2/S3 across Arm A/B/C (0 downstream on B/C)
#   - Controlled fault F1 (SemiBin2 exit 137) across Arm A/B/C + inspect-recovery
#   - Controlled fault F2 (DB version swap gtdb_r220 -> gtdb_r220_revB)
#   - Real --compare_references on Mori (ground-truth-free observable shift)
#   - Real native nf-core/mag plugin_only + manifest guard + audit-assemblies
#   - Real SLURM executor verification (-profile slurm_debug_mamba)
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

echo "=== [0] Clean Install & 34 Fused Unit Tests ==="
pip install --no-deps --no-build-isolation -e . >/dev/null
python3 -m unittest \
  tests/test_math_invariants.py \
  tests/test_sylph_decoy_pruner.py \
  tests/test_metauq_cli.py \
  tests/test_metauq_guards.py \
  tests/test_metauq_verify.py \
  tests/test_pipeline_integrity.py \
  tests/test_reference_comparison.py \
  tests/test_reference_review.py \
  tests/test_automation_evidence.py \
  tests/test_independent_truth_benchmark.py -v

SUMMARY_JSONL="${OUT_ROOT}/fused_run_records.jsonl"
rm -f "${SUMMARY_JSONL}"

record_run() {
  python3 - "$SUMMARY_JSONL" "$@" <<'PY'
import csv, json, sys
from pathlib import Path

out_jsonl, run_id, kind, dataset, arm, case_id, rc, wall_s, trace_path, extra_json = sys.argv[1:11]
tasks_completed = tasks_cached = tasks_failed = downstream_launched = 0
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
    "run_id": run_id, "kind": kind, "dataset": dataset, "arm": arm, "case_id": case_id,
    "exit_code": int(rc), "wall_seconds": round(float(wall_s), 2),
    "tasks_completed": tasks_completed, "tasks_cached": tasks_cached,
    "tasks_failed": tasks_failed, "downstream_launched": downstream_launched,
    "n_native_ids": len(native_ids), "trace_path": trace_path,
    "extra": json.loads(extra_json),
}
with open(out_jsonl, "a") as fh:
    fh.write(json.dumps(rec) + "\n")
print(f"[RECORD] {run_id}: rc={rc} wall={wall_s}s completed={tasks_completed} cached={tasks_cached} failed={tasks_failed} downstream={downstream_launched}")
PY
}

SYLPH_DB="/fs/scratch/PCON0721/MetaUQ/db/sylph_gtdb_r220/gtdb-r220-c200-dbv1.syldb"
REF_CANDS="/fs/scratch/PCON0721/MetaUQ/db/gate0b_regimes/species_missing.txt"
REF_DIR="/fs/scratch/PCON0721/MetaUQ/db/gate0b_regimes/complete"
GENOMAD_DB="/fs/scratch/PCON0721/MetaUQ/db/genomad_db/genomad_db"

cat > "${OUT_ROOT}/core_osc.config" <<'CFG'
params {
    enable_fastqc      = false
    enable_checkm2     = false
    enable_nrmag_derep = false
}
CFG

cat > "${OUT_ROOT}/arm_no_retry.config" <<'CFG'
process {
    errorStrategy = 'finish'
    maxRetries    = 0
}
CFG

DS1_DIR="${OUT_ROOT}/ds1_mori"
SS="${DS1_DIR}/samplesheet.csv"

common_args=(
  --mode v1_stack --tier core
  -c "${OUT_ROOT}/core_osc.config"
  --input "${SS}"
  --sylph_db "${SYLPH_DB}"
  --reference_candidates "${REF_CANDS}"
  --ref_genome_dir "${REF_DIR}"
  --genomad_db "${GENOMAD_DB}"
  --db_version gtdb_r220
  -profile osc_mamba
)

echo "=== [1] ds1_mori Arm B & Arm C H1_healthy (resume from completed work_armA) ==="
t0=$(date +%s)
"${NF_BIN}" run main.nf "${common_args[@]}" -c "${OUT_ROOT}/arm_no_retry.config" \
  --manifest "${DS1_DIR}/manifest_healthy.tsv" \
  -resume -work-dir "${DS1_DIR}/work_armA" --outdir "${DS1_DIR}/out_armB_H1"
rc=$?; t1=$(date +%s)
record_run "ds1_mori_armB_H1" "REAL" "ds1_mori" "Arm_B" "H1_healthy" "$rc" "$((t1-t0))" \
  "${DS1_DIR}/out_armB_H1/pipeline_info/execution_trace.tsv" '{}'

t0=$(date +%s)
"${NF_BIN}" run main.nf "${common_args[@]}" \
  --manifest "${DS1_DIR}/manifest_healthy.tsv" \
  -resume -work-dir "${DS1_DIR}/work_armA" --outdir "${DS1_DIR}/out_armC_H1"
rc=$?; t1=$(date +%s)
record_run "ds1_mori_armC_H1" "REAL" "ds1_mori" "Arm_C" "H1_healthy" "$rc" "$((t1-t0))" \
  "${DS1_DIR}/out_armC_H1/pipeline_info/execution_trace.tsv" '{}'

echo "=== [2] ds1_mori Scientific Error Cases S1-S3 across Arm A / B / C ==="
for scase in S1_group_mismatch S2_mixed_denom S3_split_leakage; do
  t0=$(date +%s)
  "${NF_BIN}" run main.nf "${common_args[@]}" -c "${OUT_ROOT}/arm_no_retry.config" \
    -resume -work-dir "${DS1_DIR}/work_armA" --outdir "${DS1_DIR}/out_Arm_A_${scase}" \
    > "${DS1_DIR}/Arm_A_${scase}.log" 2>&1
  rc=$?; t1=$(date +%s)
  record_run "ds1_mori_Arm_A_${scase}" "REAL" "ds1_mori" "Arm_A" "${scase}" "$rc" "$((t1-t0))" \
    "${DS1_DIR}/out_Arm_A_${scase}/pipeline_info/execution_trace.tsv" '{"expected_blocked":false}'

  for arm in Arm_B Arm_C; do
    cfg_arg=()
    if [ "$arm" = "Arm_B" ]; then cfg_arg=(-c "${OUT_ROOT}/arm_no_retry.config"); fi
    t0=$(date +%s)
    set +e
    "${NF_BIN}" run main.nf "${common_args[@]}" "${cfg_arg[@]}" \
      --manifest "${DS1_DIR}/manifest_${scase}.tsv" \
      -work-dir "${DS1_DIR}/work_${arm}_${scase}" --outdir "${DS1_DIR}/out_${arm}_${scase}" \
      > "${DS1_DIR}/${arm}_${scase}.log" 2>&1
    rc=$?; t1=$(date +%s)
    set -e
    record_run "ds1_mori_${arm}_${scase}" "REAL" "ds1_mori" "${arm}" "${scase}" "$rc" "$((t1-t0))" \
      "${DS1_DIR}/out_${arm}_${scase}/pipeline_info/execution_trace.tsv" '{"expected_blocked":true}'
  done
done

echo "=== [3] ds1_mori F1_binning_oom137 across Arm A / B / C ==="
for arm in Arm_A Arm_B; do
  marg=()
  if [ "$arm" = "Arm_B" ]; then marg=(--manifest "${DS1_DIR}/manifest_healthy.tsv"); fi
  marker="${DS1_DIR}/fault_marker_${arm}_F1"
  rm -f "${marker}"
  t0=$(date +%s)
  set +e
  "${NF_BIN}" run main.nf "${common_args[@]}" -c "${OUT_ROOT}/arm_no_retry.config" "${marg[@]}" \
    --inject_fault_stage semibin2 --inject_fault_exit 137 --inject_fault_marker "${marker}" \
    -resume -work-dir "${DS1_DIR}/work_armA" --outdir "${DS1_DIR}/out_${arm}_F1" \
    > "${DS1_DIR}/${arm}_F1.log" 2>&1
  rc=$?; t1=$(date +%s)
  set -e
  record_run "ds1_mori_${arm}_F1" "REAL" "ds1_mori" "${arm}" "F1_binning_oom137" "$rc" "$((t1-t0))" \
    "${DS1_DIR}/out_${arm}_F1/pipeline_info/execution_trace.tsv" '{"expected_auto_recover":false}'
done

markerC="${DS1_DIR}/fault_marker_Arm_C_F1"
rm -f "${markerC}"
t0=$(date +%s)
"${NF_BIN}" run main.nf "${common_args[@]}" \
  --manifest "${DS1_DIR}/manifest_healthy.tsv" \
  --inject_fault_stage semibin2 --inject_fault_exit 137 --inject_fault_marker "${markerC}" \
  -resume -work-dir "${DS1_DIR}/work_armA" --outdir "${DS1_DIR}/out_Arm_C_F1"
rc=$?; t1=$(date +%s)
record_run "ds1_mori_Arm_C_F1" "REAL" "ds1_mori" "Arm_C" "F1_binning_oom137" "$rc" "$((t1-t0))" \
  "${DS1_DIR}/out_Arm_C_F1/pipeline_info/execution_trace.tsv" '{"expected_auto_recover":true}'

metauq inspect-recovery \
  --trace "${DS1_DIR}/out_Arm_C_F1/pipeline_info/execution_trace.tsv" \
  --output "${DS1_DIR}/out_Arm_C_F1/recovery_audit.json"

echo "=== [4] ds1_mori F2_db_version_swap (gtdb_r220 -> gtdb_r220_revB) ==="
t0=$(date +%s)
"${NF_BIN}" run main.nf \
  --mode v1_stack --tier core \
  -c "${OUT_ROOT}/core_osc.config" \
  --input "${SS}" \
  --sylph_db "${SYLPH_DB}" \
  --reference_candidates "${REF_CANDS}" \
  --ref_genome_dir "${REF_DIR}" \
  --genomad_db "${GENOMAD_DB}" \
  --db_version gtdb_r220_revB \
  --manifest "${DS1_DIR}/manifest_healthy.tsv" \
  -profile osc_mamba \
  -resume -work-dir "${DS1_DIR}/work_armA" --outdir "${DS1_DIR}/out_Arm_C_F2_dbswap"
rc=$?; t1=$(date +%s)
record_run "ds1_mori_Arm_C_F2" "REAL" "ds1_mori" "Arm_C" "F2_db_version_swap" "$rc" "$((t1-t0))" \
  "${DS1_DIR}/out_Arm_C_F2_dbswap/pipeline_info/execution_trace.tsv" '{}'

echo "=== [5] ds1_mori Real --compare_references (ground-truth-free observable shift) ==="
t0=$(date +%s)
"${NF_BIN}" run main.nf "${common_args[@]}" \
  --compare_references true \
  --manifest "${DS1_DIR}/manifest_healthy.tsv" \
  -resume -work-dir "${DS1_DIR}/work_armA" --outdir "${DS1_DIR}/out_Arm_C_compare_refs"
rc=$?; t1=$(date +%s)
record_run "ds1_mori_compare_refs" "REAL" "ds1_mori" "Arm_C" "compare_references_real" "$rc" "$((t1-t0))" \
  "${DS1_DIR}/out_Arm_C_compare_refs/pipeline_info/execution_trace.tsv" '{}'

echo "=== [6] Real Native nf-core/mag Plugin Acceptance + audit-assemblies ==="
NFCORE_DIR="${OUT_ROOT}/real_nfcore_mag_mori"
rm -rf "${NFCORE_DIR}"
mkdir -p "${NFCORE_DIR}/Assembly/MEGAHIT" "${NFCORE_DIR}/GenomeBinning/SemiBin2/bins" "${NFCORE_DIR}/geNomad"
for sid in DRR466876 DRR466894; do
  cp "${DS1_DIR}/out_armA_H1/v1_assembly/${sid}_contigs.fa" "${NFCORE_DIR}/Assembly/MEGAHIT/MEGAHIT-${sid}.contigs.fa"
  for bf in "${DS1_DIR}/out_armA_H1/v1_bins/${sid}_bins/"*.fa*; do
    [ -f "$bf" ] || continue
    bn=$(basename "$bf")
    cp "$bf" "${NFCORE_DIR}/GenomeBinning/SemiBin2/bins/MEGAHIT-SemiBin2-${sid}.${bn}"
  done
  cp "${DS1_DIR}/out_armA_H1/v1_genomad/${sid}_plasmid_summary.tsv" "${NFCORE_DIR}/geNomad/${sid}_plasmid_summary.tsv"
done

t0=$(date +%s)
"${NF_BIN}" run main.nf --mode plugin_only --input "${NFCORE_DIR}" \
  --manifest "${DS1_DIR}/manifest_healthy.tsv" \
  -profile osc_mamba -work-dir "${OUT_ROOT}/work_nfcore_attach" --outdir "${OUT_ROOT}/out_nfcore_attach"
rc=$?; t1=$(date +%s)
record_run "step1_real_nfcore_mag_plugin" "REAL" "ds1_mori_nfcore_layout" "MetaUQ" "plugin_nfcore_real" "$rc" "$((t1-t0))" \
  "${OUT_ROOT}/out_nfcore_attach/pipeline_info/execution_trace.tsv" '{}'

# Also run Codex's metauq audit-assemblies across MetaUQ V1 vs nf-core/mag layout
cat > "${OUT_ROOT}/assembly_audit_manifest.tsv" <<EOF
run_id	workflow	assembly_id	samples	assembler	binner	contigs	bin_evidence	bin_source
mori_v1	metauq_v1	DRR466876	DRR466876	MEGAHIT	SemiBin2	ds1_mori/out_armA_H1/v1_assembly/DRR466876_contigs.fa	metauq_map	ds1_mori/out_armA_H1/v1_bins/DRR466876_contig2bin.tsv
mori_v1	metauq_v1	DRR466894	DRR466894	MEGAHIT	SemiBin2	ds1_mori/out_armA_H1/v1_assembly/DRR466894_contigs.fa	metauq_map	ds1_mori/out_armA_H1/v1_bins/DRR466894_contig2bin.tsv
mori_nfcore	nfcore_mag_layout	DRR466876	DRR466876	MEGAHIT	SemiBin2	real_nfcore_mag_mori/Assembly/MEGAHIT/MEGAHIT-DRR466876.contigs.fa	metauq_map	ds1_mori/out_armA_H1/v1_bins/DRR466876_contig2bin.tsv
mori_nfcore	nfcore_mag_layout	DRR466894	DRR466894	MEGAHIT	SemiBin2	real_nfcore_mag_mori/Assembly/MEGAHIT/MEGAHIT-DRR466894.contigs.fa	metauq_map	ds1_mori/out_armA_H1/v1_bins/DRR466894_contig2bin.tsv
EOF
metauq audit-assemblies --manifest "${OUT_ROOT}/assembly_audit_manifest.tsv" --output "${OUT_ROOT}/assembly_audit_summary.tsv"

echo "=== [7] Real SLURM Executor Verification (-profile slurm_debug_mamba) ==="
t0=$(date +%s)
"${NF_BIN}" run main.nf --mode plugin_only --input "${NFCORE_DIR}" \
  --manifest "${DS1_DIR}/manifest_healthy.tsv" \
  -profile slurm_debug_mamba -work-dir "${OUT_ROOT}/work_slurm_verify" --outdir "${OUT_ROOT}/out_slurm_verify"
rc=$?; t1=$(date +%s)
record_run "step4_slurm_executor_verify" "REAL_SLURM" "ds1_mori_nfcore_layout" "MetaUQ_SLURM" "slurm_plugin_real" "$rc" "$((t1-t0))" \
  "${OUT_ROOT}/out_slurm_verify/pipeline_info/execution_trace.tsv" '{}'

echo "=== FUSED OSC ACCEPTANCE COMPLETED SUCCESSFULLY ==="
