#!/bin/bash
#SBATCH --account=PCON0721
#SBATCH --partition=nextgen
#SBATCH --job-name=MUQ_budget16
#SBATCH --cpus-per-task=16
#SBATCH --mem=128G
#SBATCH --time=01:40:00
source /etc/profile.d/lmod.sh
set -euo pipefail
module load nextflow/26.10.2 python/3.12
base=/fs/scratch/PCON0721/metauq-nc-impl-p3np1v11
dbroot=/fs/scratch/PCON0721/metauq-paper.jHImrcgq
release=/fs/ess/PCON0721/Ke_lab/Elias/MetaUQ-builds/core-22beb658b7b3
control="$base/runs/routing-pe-8949962"
run="$base/runs/metauq-budget16-$SLURM_JOB_ID"
mkdir "$run"
cd "$run"
export NXF_OFFLINE=true NXF_OPTS="-Xms256m -Xmx2g"
export NXF_APPTAINER_CACHEDIR="$control/images"
export APPTAINER_CACHEDIR="$dbroot/apptainer-cache"
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
export METAUQ_EXECUTOR=local METAUQ_RUNTIME=apptainer METAUQ_SITE_CONFIG="$run/site.config"
cat > "$METAUQ_SITE_CONFIG" <<CFG
executor {
    cpus = 16
    memory = '120 GB'
}
process {
    withLabel: 'process_single' { cpus = 1; memory = '2 GB' }
    withLabel: 'process_medium' { cpus = 16; memory = '60 GB' }
    withLabel: 'process_high' { cpus = 16; memory = '120 GB' }
}
params.min_contig_len = 2000
apptainer.cacheDir = '$control/images'
apptainer.runOptions = '-B $base -B $dbroot -B /fs/scratch/PCON0721/MetaUQ -B $release'
CFG
cp "$control/inputs.csv" inputs.csv
"$release/scripts/metauq_osc.sh" core "$run/inputs.csv" "$run/analysis" --fungal_catalog --enable_metabat2 --skip_qc \
    --semibin_environment global --checkm2_db "$dbroot/core-dbs/checkm2_db/CheckM2_database/uniref100.KO.1.dmnd" \
    --eukcc_db "$dbroot/euk-control/db/eukcc2_db_ver_2026-11"
cmp analysis/plan.json analysis/results/.metauq/plan.json
PYTHONPATH="$release" python3 -B -m src.metauq_cli export --results-dir analysis/results --output-dir bundle
