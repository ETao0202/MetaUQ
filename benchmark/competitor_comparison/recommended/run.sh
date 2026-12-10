#!/bin/bash
#SBATCH --account=PCON0721
#SBATCH --cpus-per-task=16
#SBATCH --mem=128G
#SBATCH --time=01:40:00
source /etc/profile.d/lmod.sh
set -euo pipefail
arm=$1
root=$2
c=$3
base=$(dirname "$c")
data="$base/runs/fungal-8949931/mock"
run="$root/$arm-$SLURM_JOB_ID"
mkdir "$run"
cd "$run"
mkdir tmp input
export TMPDIR="${SLURM_TMPDIR:-/tmp}" APPTAINERENV_TMPDIR=/tmp
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
sha256sum "$data"/R{1,2}.fq.gz > input.sha256
if [[ "$arm" == metawrap ]]; then
    test -s "$root/checkm1/hmms/checkm.hmm"
    [[ $(git -C "$c/metawrap" rev-parse HEAD) == 08d8379d0193b0e29785b256b00602f4fdf4b601 ]]
    first="$c/metawrap-pilot1"
    cmp "$first/fastq.sha256" input.sha256
    # Reuse the exact verified native cold assembly and decompressed pilot mates.
    sha256sum "$first/assembly/final_assembly.fasta" > reused-assembly.sha256
    python3 - "$run/checkm-config.json" <<'PY'
import json,sys
open(sys.argv[1],'w').write(json.dumps({'dataRoot':'/checkmv1','remoteManifestURL':'https://data.ace.uq.edu.au/public/CheckM_databases/','manifestType':'CheckM','remoteManifestName':'.dmanifest','localManifestName':'.dmanifest'}))
PY
    # The 1.2 dependency image lacks GNU stat; upstream uses only stat -c%s FILE.
    mkdir -p "$run/compat"
    cat > "$run/compat/stat" <<'PYCOMPAT'
#!/usr/bin/env python
from __future__ import print_function
import os
import sys
if len(sys.argv) != 3 or sys.argv[1] != "-c%s":
    sys.exit("expected stat -c%s FILE")
print(os.stat(sys.argv[2]).st_size)
PYCOMPAT
    chmod +x "$run/compat/stat"
    image="$c/metawrap_1.2_env.sif"
    run_mw() {
        apptainer exec --cleanenv --bind "$c/metawrap:/workflow:ro" --bind "$run:/bench" \
            --bind "$first:/prior:ro" --bind "$root/checkm1:/checkmv1:ro" \
            --bind "$run/checkm-config.json:/usr/local/lib/python2.7/site-packages/checkm/DATA_CONFIG:ro" \
            --pwd /bench "$image" env CHECKM_DATA_PATH=/checkmv1 OMP_NUM_THREADS=1 \
            PATH=/bench/compat:/workflow/bin:/usr/local/bin:/usr/bin:/bin /workflow/bin/metawrap "$@"
    }
    run_mw --version
    if [[ -n "${4:-}" ]]; then
        previous=$4
        mkdir "$run/binning"
        for source in metabat2_bins maxbin2_bins concoct_bins; do
            cp -a "$previous/binning/$source" "$run/binning/"
            for fasta in "$run/binning/$source"/*.fa; do
                inside=/bench/binning/$source/$(basename "$fasta")
                native=$(stat -c%s "$fasta")
                compatible=$(apptainer exec --cleanenv --bind "$run:/bench:ro" "$image" /bench/compat/stat -c%s "$inside")
                [[ "$native" == "$compatible" ]]
            done
        done
        sha256sum "$run"/binning/*/*.fa > reused-bins.sha256
        echo "$previous" > native_binning_reused.txt
    else
        run_mw binning -o /bench/binning -a /prior/assembly/final_assembly.fasta -l 2000 \
            -t 16 -m 120 --metabat2 --maxbin2 --concoct /prior/input/mix_1.fastq /prior/input/mix_2.fastq
    fi
    run_mw bin_refinement -o /bench/refinement -t 16 -m 120 \
        -A /bench/binning/metabat2_bins -B /bench/binning/maxbin2_bins -C /bench/binning/concoct_bins -c 50 -x 10
    test -d refinement/metawrap_50_10_bins
    test -s refinement/metawrap_50_10_bins.stats
elif [[ "$arm" == tofu ]]; then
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
        --skip_checkm --skip_gtdbtk --publish_rawbins --outdir "$run/results"
    test -s "$run/trace.tsv"
    test -d "$run/results/magscot"
else
    exit 2
fi
