#!/usr/bin/env bash
# Run one pinned competitor on the same paired FASTQs using its native workflow.
# On OSC use a dedicated compute allocation. This is an unrefined MetaBAT2 pilot.
set -eo pipefail
if [[ -f /etc/profile.d/lmod.sh ]]; then source /etc/profile.d/lmod.sh; fi
set -u
arm=$1
sources=$(realpath "$2")
read_dir=$(realpath "$3")
run=$4
mkdir "$run"
run=$(realpath "$run")
cd "$run"
exec > >(tee run.log) 2>&1
for file in "$read_dir"/R{1,2}.fq.gz; do gzip -t "$file"; done
sha256sum "$read_dir"/R{1,2}.fq.gz > fastq.sha256
cores=${SLURM_CPUS_PER_TASK:-8}
ram=32
export APPTAINER_CACHEDIR="$sources/cache-$arm"
export APPTAINER_TMPDIR="$run/tmp"
mkdir -p "$APPTAINER_TMPDIR" "$APPTAINER_CACHEDIR" "$run/input"
# These phase timestamps distinguish one-time environment acquisition from the native workflow.
date -u +%FT%TZ > prepare_started_utc.txt
case "$arm" in
  metawrap)
    expected=08d8379d0193b0e29785b256b00602f4fdf4b601
    [[ $(git -C "$sources/metawrap" rev-parse HEAD) == "$expected" ]]
    echo "$expected" > revision.txt
    image="$sources/metawrap_1.2_env.sif"
    if [[ ! -s "$image" ]]; then
      apptainer pull "$run/metawrap_env.sif" docker://quay.io/biocontainers/metawrap:1.2--0
      mv "$run/metawrap_env.sif" "$image"
    fi
    sha256sum "$image" > container.sha256
    # The container supplies dependencies. The official pinned checkout supplies the native scripts.
    for mate in 1 2; do gzip -dc "$read_dir/R$mate.fq.gz" > "$run/input/mix_${mate}.fastq"; done
    run_mw() {
      apptainer exec --cleanenv --bind "$sources/metawrap:/workflow:ro" --bind "$run:/bench" \
        --pwd /bench "$image" env PATH="/workflow/bin:/usr/local/bin:/usr/bin:/bin" /workflow/bin/metawrap "$@"
    }
    date -u +%FT%TZ > workflow_started_utc.txt
    run_mw --version
    run_mw assembly -1 /bench/input/mix_1.fastq -2 /bench/input/mix_2.fastq -l 2000 \
      -t "$cores" -m "$ram" --megahit -o /bench/assembly
    test -s assembly/final_assembly.fasta
    run_mw binning -o /bench/binning -a /bench/assembly/final_assembly.fasta -l 2000 \
      -t "$cores" -m "$ram" --metabat2 /bench/input/mix_1.fastq /bench/input/mix_2.fastq
    test -d binning/metabat2_bins
    ;;
  tofu)
    expected=528e54842186bbf94186bbc84250827cbcfe71e1
    [[ $(git -C "$sources/tofu" rev-parse HEAD) == "$expected" ]]
    echo "$expected" > revision.txt
    module load nextflow/24.10.4
    nextflow -version
    for mate in 1 2; do ln -s "$read_dir/R$mate.fq.gz" "$run/input/mix_R$mate.fastq.gz"; done
    mkdir -p "$sources/tofu-images"
    cat > alloc.config <<EOF
params.max_cpus = ${cores}
params.max_memory = ${ram}.GB
params.max_time = 45.min
executor.cpus = ${cores}
executor.memory = ${ram}.GB
apptainer.cacheDir = '${sources}/tofu-images'
apptainer.runOptions = '-B /fs/scratch'
EOF
    date -u +%FT%TZ > workflow_started_utc.txt
    nextflow run "$sources/tofu/main.nf" -profile quickstart -c alloc.config -w "$run/work" \
      -with-trace "$run/trace.tsv" --reads "$run/input/*_R{1,2}.fastq.gz" \
      --no_qc --only_paired --assembly --binner metabat --magscot false --skip_checkm --skip_gtdbtk \
      --contigsminlength 2000 --publish_megahit --publish_rawbins --outdir "$run/results"
    ;;
  *) echo "unsupported pilot arm: $arm" >&2; exit 2;;
esac
date -u +%FT%TZ > workflow_finished_utc.txt
