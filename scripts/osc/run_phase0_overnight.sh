#!/usr/bin/env bash
# MetaUQ Phase 0 — Master Self-Chaining Slurm Launcher (Runs Overnight Automatically)
# Submits: 00b_env_setup -> 01_download_pilot_genomes -> 02_smoke_test_gate0a -> 03_run_gate0a_pilot (array 1-10) -> 04_run_gate0b_reconcile
# Every downstream job is strictly gated by --dependency=afterok so failures halt cleanly without wasting CPU-hours.

set -euo pipefail

ESS_ROOT="/fs/ess/PCON0721/Ke_lab/Elias/MetaUQ"
SCRIPTS="${ESS_ROOT}/scripts/osc"
JOB_LOG="${ESS_ROOT}/results/osc_audit/submitted_jobs.tsv"

mkdir -p "${ESS_ROOT}/logs" "${ESS_ROOT}/results/osc_audit"
echo -e "step\tjob_id\tdependency\tsubmitted_at\tscript" > "${JOB_LOG}"

TS=$(date -Iseconds)

J0=$(sbatch --parsable "${SCRIPTS}/00b_setup_env_and_db_audit.slurm")
echo -e "00b_env_setup\t${J0}\tnone\t${TS}\t00b_setup_env_and_db_audit.slurm" >> "${JOB_LOG}"
echo "Submitted 00b_env_setup: Job ${J0}"

J1=$(sbatch --parsable --dependency=afterok:${J0} "${SCRIPTS}/01_download_pilot_genomes.slurm")
echo -e "01_download_refs\t${J1}\tafterok:${J0}\t${TS}\t01_download_pilot_genomes.slurm" >> "${JOB_LOG}"
echo "Submitted 01_download_refs: Job ${J1} (afterok:${J0})"

J2=$(sbatch --parsable --dependency=afterok:${J1} "${SCRIPTS}/02_smoke_test_gate0a.slurm")
echo -e "02_smoke_test\t${J2}\tafterok:${J1}\t${TS}\t02_smoke_test_gate0a.slurm" >> "${JOB_LOG}"
echo "Submitted 02_smoke_test: Job ${J2} (afterok:${J1})"

J3=$(sbatch --parsable --dependency=afterok:${J2} "${SCRIPTS}/03_run_gate0a_pilot.slurm")
echo -e "03_gate0a_array\t${J3}\tafterok:${J2}\t${TS}\t03_run_gate0a_pilot.slurm" >> "${JOB_LOG}"
echo "Submitted 03_gate0a_array (1-10): Job ${J3} (afterok:${J2})"

J4=$(sbatch --parsable --dependency=afterok:${J3} "${SCRIPTS}/04_run_gate0b_reconcile.slurm")
echo -e "04_gate0b_reconcile\t${J4}\tafterok:${J3}\t${TS}\t04_run_gate0b_reconcile.slurm" >> "${JOB_LOG}"
echo "Submitted 04_gate0b_reconcile: Job ${J4} (afterok:${J3})"

echo ""
echo "All Phase 0 jobs chained cleanly on OSC Ascend (partition=nextgen, account=PCON0721)."
echo "Job manifest saved to: ${JOB_LOG}"
squeue -u "$(whoami)" -o "%.12i %.18j %.8t %.10M %.6D %R"
