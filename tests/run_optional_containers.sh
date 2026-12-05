#!/usr/bin/env bash
set -euo pipefail

runtime=${1:?Specify docker or apptainer.}
root=${2:?Specify an absolute scratch directory.}
mkdir -p "$root"

# Generate reads from a fixed segment of a public model genome.
refseq=https://ftp.ncbi.nlm.nih.gov/genomes/all/GCF/000/009/045/GCF_000009045.1_ASM904v1
curl -fLsS --retry 3 -o "$root/reference.fna.gz" \
    "$refseq/GCF_000009045.1_ASM904v1_genomic.fna.gz"
printf '%s  %s\n' 1a9e4f66533db783e9ecb6727355993a16a00ef36fa512dcac2de39eff1ae8c5 \
    "$root/reference.fna.gz" | shasum -a 256 -c -

python3 - "$root" <<'PY'
import gzip
import random
import sys
from pathlib import Path

root = Path(sys.argv[1])
with gzip.open(root / 'reference.fna.gz', 'rt') as source:
    reference = ''.join(source.read().splitlines()[1:])[100000:340000]
assert len(reference) == 240000 and set(reference) <= set('ACGT')
(root / 'contigs.fa').write_text('>control\n' + '\n'.join(
    reference[i:i+80] for i in range(0, len(reference), 80)
) + '\n')
(root / 'longreads.csv').write_text('sample_id,long_reads\ncontrol,long.fastq.gz\n')

rng = random.Random(104)
with gzip.open(root / 'long.fastq.gz', 'wt') as output:
    for i in range(900):
        length = rng.randint(7000, 12000)
        start = rng.randrange(len(reference) - length + 1)
        read = reference[start:start + length]
        output.write(f'@read{i}\n{read}\n+\n{"I" * length}\n')

with (root / 'aligned.sam').open('w') as output:
    output.write(f'@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:control\tLN:{len(reference)}\n')
    for start in range(0, len(reference) - 99, 20):
        read = reference[start:start + 100]
        output.write(f'R{start}\t0\tcontrol\t{start + 1}\t60\t100M\t*\t0\t0\t{read}\t{"I" * 100}\n')
PY

samtools view -b -o "$root/aligned.bam" "$root/aligned.sam"
cat > "$root/resources.config" <<'CONFIG'
process {
    withName: 'METAUQ_(MYLOASM|FLYE|METAMDBG|HIFIASM_META)' { cpus = 2; memory = 4.GB }
    withName: 'METAUQ_(QUICKBIN|LONGREAD_MAP)' { cpus = 2; memory = 3.GB }
}
CONFIG

nextflow -log "$root/myloasm.log" run main.nf -w "$root/work" -c "$root/resources.config" \
    -profile "$runtime" --mode longread_assembly --read_type hifi \
    --input "$root/longreads.csv" --outdir "$root/assembly"
test -s "$root/assembly/longread_assembly/control_contigs.fa"
test -s "$root/assembly/longread_assembly/control_assembly.gfa"

nextflow -log "$root/hifi-bins.log" run main.nf -w "$root/work" -c "$root/resources.config" \
    -profile "$runtime" --mode longread_assembly --lr_preset hifi-bins --save_lr_alignments \
    --input "$root/longreads.csv" --outdir "$root/hifi-bins"
test -s "$root/hifi-bins/longread_assembly/control_contigs.fa"
samtools quickcheck "$root/hifi-bins/longread_mapping/control.sorted.bam"
test -s "$root/hifi-bins/longread_mapping/control.sorted.bam.bai"
test -s "$root/hifi-bins/longread_binning/control/quickbin/bins/bin_0.fa"

for assembler in flye hifiasm_meta; do
    options=(--lr_assembler "$assembler")
    if [[ "$assembler" == hifiasm_meta ]]; then
        options+=(--lr_hifiasm_bloom_bits 0)
    fi
    nextflow -log "$root/$assembler.log" run main.nf -w "$root/work" -c "$root/resources.config" \
        -profile "$runtime" --mode longread_assembly --read_type hifi "${options[@]}" \
        --input "$root/longreads.csv" --outdir "$root/$assembler"
    test -s "$root/$assembler/longread_assembly/control_contigs.fa"
    test -s "$root/$assembler/longread_assembly/control_assembly.gfa"
done

nextflow -log "$root/quickbin.log" run main.nf -w "$root/work" -c "$root/resources.config" \
    -profile "$runtime" --mode contig_binning --input "$root/contigs.fa" \
    --bam "$root/aligned.bam" --outdir "$root/binning"
grep -Fx $'control\tbin_0' "$root/binning/contig_binning/bin_assignments.tsv"
test -s "$root/binning/contig_binning/bins/bin_0.fa"
test -s "$root/binning/contig_binning/quickbin_report.tsv"
test -z "$(find "$root/assembly" "$root/binning" -name '*.html' -print -quit)"
