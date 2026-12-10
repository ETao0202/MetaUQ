#!/bin/bash
#SBATCH --account=PCON0721
#SBATCH --cpus-per-task=16
#SBATCH --mem=128G
#SBATCH --time=01:40:00
source /etc/profile.d/lmod.sh
set -euo pipefail
arm=tofu-five
root=$1
c=$2
base=$(dirname "$c")
data="$base/runs/fungal-8949931/mock"
run="$root/$arm-$SLURM_JOB_ID"
mkdir "$run"
cd "$run"
mkdir tmp input
export TMPDIR="${SLURM_TMPDIR:-/tmp}" APPTAINERENV_TMPDIR=/tmp
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
sha256sum "$data"/R{1,2}.fq.gz > input.sha256
    [[ $(git -C "$c/tofu" rev-parse HEAD) == 528e54842186bbf94186bbc84250827cbcfe71e1 ]]
    test -f "$root/tofu.ready"
    module load nextflow/24.10.4
    for mate in 1 2; do ln -s "$data/R$mate.fq.gz" "$run/input/mix_R$mate.fastq.gz"; done
    cat > alloc.config <<CFG
params.max_cpus = 16
params.max_memory = 120.GB
params.max_time = 80.min
executor.cpus = 16
executor.memory = 120.GB
apptainer.cacheDir = '$root/images'
apptainer.runOptions = '-B /fs/scratch'
CFG
    export NXF_OFFLINE=true NXF_OPTS="-Xms256m -Xmx3g" NXF_ANSI_LOG=false
    nextflow run "$c/tofu/main.nf" -profile quickstart -c alloc.config -w "$run/work" \
        -with-trace "$run/trace.tsv" --reads "$run/input/*_R{1,2}.fastq.gz" \
        --no_qc --only_paired --assembly --contigsminlength 2000 --semibin_environment global \
        --binner comebin,concoct,maxbin,semibin,metabat --skip_checkm --skip_gtdbtk --publish_rawbins --outdir "$run/results"
    test -s "$run/trace.tsv"
    test -d "$run/results/magscot"
