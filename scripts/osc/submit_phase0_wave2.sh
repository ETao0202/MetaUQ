#!/usr/bin/env bash
# MetaUQ Phase 0 — Wave 2 Overnight Expansion Launcher
# Chains onto already-submitted Wave 1 Job IDs (8826146=Gate0A array, 8826147=Gate0B)
set -euo pipefail

ESS_ROOT="/fs/ess/PCON0721/Ke_lab/Elias/MetaUQ"
SCRIPTS="${ESS_ROOT}/scripts/osc"
JOB_LOG="${ESS_ROOT}/results/osc_audit/submitted_jobs.tsv"

J_GATE0A="${1:-8826146}"
J_GATE0B="${2:-8826147}"
TS=$(date -Iseconds)

J5=$(sbatch --parsable --dependency=afterok:${J_GATE0A} "${SCRIPTS}/05_w2_structural_mimag_skani.slurm")
echo -e "05_w2_struct_mimag\t${J5}\tafterok:${J_GATE0A}\t${TS}\t05_w2_structural_mimag_skani.slurm" >> "${JOB_LOG}"
echo "Submitted 05_w2_struct_mimag: Job ${J5} (afterok:${J_GATE0A})"

J6=$(sbatch --parsable --dependency=afterok:${J_GATE0B} "${SCRIPTS}/06_w2_gate0b_readsplit_crossfit.slurm")
echo -e "06_w2_readsplit_xfit\t${J6}\tafterok:${J_GATE0B}\t${TS}\t06_w2_gate0b_readsplit_crossfit.slurm" >> "${JOB_LOG}"
echo "Submitted 06_w2_readsplit_xfit: Job ${J6} (afterok:${J_GATE0B})"

J7=$(sbatch --parsable --dependency=afterok:${J5}:${J6} "${SCRIPTS}/07_w2_analysis_and_plots.slurm")
echo -e "07_w2_analysis_plot\t${J7}\tafterok:${J5}:${J6}\t${TS}\t07_w2_analysis_and_plots.slurm" >> "${JOB_LOG}"
echo "Submitted 07_w2_analysis_plot: Job ${J7} (afterok:${J5}:${J6})"

echo ""
echo "Wave 2 jobs chained onto Wave 1 (${J_GATE0A}, ${J_GATE0B})."
squeue -u "$(whoami)" -j "8826143,8826144,8826145,${J_GATE0A},${J_GATE0B},${J5},${J6},${J7}" -o "%.12i %.20j %.8t %.10M %R"
