#!/usr/bin/env bash
set -euo pipefail

repo=$(cd "$(dirname "$0")/.." && pwd -P)
probe=$(mktemp -d)
trap 'rm -rf -- "$probe"' EXIT
cd "$probe"

cat > resources.config <<'CONFIG'
process {
    withLabel: 'process_single' { cpus = 1; memory = '256 MB' }
    withLabel: 'process_medium' { cpus = 1; memory = '256 MB' }
    withLabel: 'process_high' { cpus = 1; memory = '256 MB' }
}
CONFIG
mkdir r1 r2
printf '@read\nACGT\n+\nIIII\n' > r1/reads.fastq
cp r1/reads.fastq r2/reads.fastq
printf '>contig\nACGT\n' > genome.fa
printf 'placeholder\n' > fake.bam
cat > samples.csv <<'CSV'
sample_id,domain,fastq_1,fastq_2,long_reads,read_type,genome,contigs,bam,accession
short,auto,r1/reads.fastq,r2/reads.fastq,,,,,,
hifi,bacteria,,,r1/reads.fastq,hifi,,,,
ont,bacteria,,,r1/reads.fastq,ont,,,,
bacterium,bacteria,,,,,genome.fa,,,
archaeon,archaea,,,,,genome.fa,,,
fungus,fungi,,,,,genome.fa,,,
contigs,bacteria,,,,,,genome.fa,fake.bam,
sra,bacteria,,,,,,,,DRR466876
CSV

nextflow run "$repo/main.nf" -c resources.config -stub-run --mode auto --input samples.csv \
    --outdir mixed --metaeuk_proteins stub.faa --eggnog_db stub-eggnog
nextflow run "$repo/main.nf" -c resources.config -stub-run --mode auto --input genome.fa \
    --auto_domain bacteria --mag_min_completeness 99 --outdir filtered
nextflow run "$repo/main.nf" -c resources.config -stub-run --mode auto --input genome.fa \
    --auto_domain fungi --outdir fungal_qc

printf 'sample_id,fastq_1\ninvalid,r1/reads.fastq\n' > invalid.csv
if nextflow run "$repo/main.nf" -c resources.config -stub-run --mode auto --input invalid.csv > invalid.log 2>&1; then
    echo 'Incomplete read pair was accepted.' >&2
    exit 1
fi
grep -F "requires one of: paired FASTQ" invalid.log

python3 - <<'PY'
from pathlib import Path
import csv

def rows(result):
    with (Path(result) / "auto/status.tsv").open() as stream:
        return list(csv.DictReader(stream, delimiter="\t"))

mixed = rows("mixed")
modeled = {"short", "hifi", "ont", "bacterium", "contigs", "sra"}
assert {r["sample_id"] for r in mixed if r["stage"] == "gem"} == modeled
assert {r["sample_id"] for r in mixed if r["stage"] == "bakta"} == modeled
assert {r["sample_id"] for r in mixed if r["stage"] == "eukcc"} == {"fungus"}
assert {r["sample_id"] for r in mixed if r["stage"] == "eggnog"} == {"fungus"}
assert {r["run_type"] for r in mixed} == {"stub"}
assert any(r["sample_id"] == "archaeon" and r["stage"] == "checkm2" for r in mixed)
assert len(list(Path("mixed/auto/gem").glob("*.xml"))) == 6
assert (Path("mixed") / "auto/domain/short__bin00001.domain.tsv").is_file()
assert not list(Path("mixed").rglob("*.html"))

assert any(r["status"] == "below_quality_gate" for r in rows("filtered"))
assert not any(r["stage"] in {"bakta", "gem"} for r in rows("filtered"))
assert any(r["stage"] == "eukcc" for r in rows("fungal_qc"))
assert any(r["stage"] == "metaeuk" and r["status"] == "missing_reference" for r in rows("fungal_qc"))
PY
