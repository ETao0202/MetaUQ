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
    withName: 'AUTO_GTDB_TK' { memory = '256 MB' }
}
CONFIG
mkdir r1 r2 paired detect assembly_in
printf '@read\nACGT\n+\nIIII\n' > r1/reads.fastq
cp r1/reads.fastq r2/reads.fastq
cp r1/reads.fastq paired/fast_S1_R1_001.fastq
cp r2/reads.fastq paired/fast_S1_R2_001.fastq
printf '@m64001_251206_101010/45/ccs\nACGT\n+\nIIII\n' | gzip -c > detect/hifi.fastq.gz
printf '@987cf1ed-892c-402b-8b4c-be4458a14e40\tch:i:63\nACGT\n+\nIIII\n' > detect/ont.fastq
printf '@987cf1ed-892c-402b-8b4c-be4458a14e41 runid=example ch=15\nACGT\n+\nIIII\n' > detect/ont_legacy.fastq
cp r1/reads.fastq detect/short_R1.fastq
cp r2/reads.fastq detect/short_R2.fastq

printf 'reaction\tflux\nEX_glc__D_m\t10\n' > medium.tsv
printf '>contig\nACGT\n' > genome.fa
printf 'placeholder\n' > fake.bam
cat > samples.csv <<'CSV'
sample_id,domain,fastq_1,fastq_2,long_reads,read_type,genome,contigs,bam,accession
short,auto,r1/reads.fastq,r2/reads.fastq,,,,,,
hifi,bacteria,,,detect/hifi.fastq.gz,,,,,
ont,bacteria,,,detect/ont.fastq,,,,,
bacterium,bacteria,,,,,genome.fa,,,
archaeon,archaea,,,,,genome.fa,,,
fungus,fungi,,,,,genome.fa,,,
contigs,bacteria,,,,,,genome.fa,fake.bam,
sra,bacteria,,,,,,,,DRR466876
CSV

mkdir shared_db
cp medium.tsv shared_db/micom_medium.tsv
nextflow run "$repo/main.nf" -c resources.config -stub-run -profile auto_full --input samples.csv \
    --outdir mixed --metaeuk_proteins stub.faa --eggnog_db stub-eggnog --auto_db_root shared_db
test -n "$(find work -name micom_medium.tsv -print -quit)"
nextflow run "$repo/main.nf" -c resources.config -stub-run --mode auto --input 'paired/*.fastq' \
    --auto_domain bacteria --auto_analyses none --enable_bin_refine --outdir paired_out
test -s paired_out/v1_binette/fast_S1_refined_bins/refined.0.fa
test -s paired_out/v1_nrmag_catalog/nrmag_catalog/fast_S1__bin00001.fa
test -f paired_out/v1_qc/fastqc/fast_S1_R1_fastqc.zip
test -d paired_out/v1_qc/multiqc/multiqc_data
test -z "$(find paired_out/v1_qc -name '*.html' -print -quit)"
printf 'sample_id,group_id,fastq_1,fastq_2\nS1,G1,r1/reads.fastq,r2/reads.fastq\nS2,G1,paired/fast_S1_R1_001.fastq,paired/fast_S1_R2_001.fastq\n' > grouped.csv
nextflow run "$repo/main.nf" -c resources.config -stub-run --mode auto --input grouped.csv \
    --auto_domain bacteria --auto_analyses none --assembly_mode grouped --outdir grouped
test -s grouped/v1_coassembly/G1_contigs.fa
test -s grouped/v1_nrmag_catalog/nrmag_catalog/S1__bin00001.fa
test -s grouped/v1_nrmag_catalog/nrmag_catalog/S2__bin00001.fa
nextflow run "$repo/main.nf" -c resources.config -stub-run --mode auto --input genome.fa \
    --auto_domain bacteria --mag_min_completeness 99 --outdir filtered
nextflow run "$repo/main.nf" -c resources.config -stub-run --mode auto --input genome.fa \
    --auto_domain fungi --outdir fungal_qc

nextflow run "$repo/main.nf" -c resources.config -stub-run --mode auto --input genome.fa \
    --bam fake.bam --auto_domain bacteria --auto_analyses none --outdir direct_contigs
grep -F $'genome\tgenome\tcontigs_bam\tbacteria\tinput\tvalidated' direct_contigs/auto/status.tsv

for binner in semibin2 lorbin; do
    nextflow run "$repo/main.nf" -c resources.config -stub-run --mode auto --input r1/reads.fastq \
        --read_type ont --auto_domain bacteria --auto_analyses none --auto_lr_binner "$binner" --outdir "$binner"
    test -s "$binner/longread_binning/reads/$binner/bin_assignments.tsv"
    grep -F "$(printf 'reads\treads\tont\tbacteria\tbinner\tfinished\t%s' "$binner")" "$binner/auto/status.tsv"
done

nextflow run "$repo/main.nf" -c resources.config -stub-run --mode auto \
    --input detect/hifi.fastq.gz --auto_domain bacteria --auto_analyses none --lr_assembler myloasm \
    --lr_polisher racon --save_lr_alignments --outdir polished
test -s polished/longread_assembly/hifi_contigs.fa
test -s polished/longread_polishing/hifi_polished.fa
test -f polished/longread_mapping/hifi.sorted.bam
test -s polished/v1_nrmag_catalog/nrmag_catalog/hifi__bin00001.fa

if nextflow run "$repo/main.nf" --mode auto --input detect/ont.fastq \
    --plan_only --lr_assembler hifiasm_meta > wrong_assembler.log 2>&1; then
    echo 'An ONT input was accepted for a HiFi-only assembler.' >&2
    exit 1
fi
grep -F 'hifiasm_meta requires PacBio HiFi reads' wrong_assembler.log

printf 'sample_id,fastq_1\ninvalid,r1/reads.fastq\n' > invalid.csv
if nextflow run "$repo/main.nf" -c resources.config -stub-run --mode auto --input invalid.csv > invalid.log 2>&1; then
    echo 'Incomplete read pair was accepted.' >&2
    exit 1
fi
grep -F "requires one of: paired FASTQ" invalid.log

mkdir -p invalid_db/checkm2_db
touch invalid_db/checkm2_db/uniref100.KO.1.dmnd
printf 'bad_header\nvalue\n' > invalid_db/micom_medium.tsv
if nextflow run "$repo/main.nf" -c resources.config --mode auto --input 'paired/*.fastq' \
    --auto_analyses community --auto_domain bacteria --auto_db_root invalid_db > invalid_medium.log 2>&1; then
    echo 'A modeling run accepted a medium with an invalid header.' >&2
    exit 1
fi
grep -F 'The MICOM medium TSV needs reaction and flux columns.' invalid_medium.log

nextflow run "$repo/main.nf" -profile auto_full --input detect/ --plan_only > routes.log 2>&1
grep -F $'short\tshort\tauto\tfastp>MEGAHIT' routes.log
grep -F $'hifi\thifi\tauto\tChopper>metaMDBG' routes.log
grep -F $'ont\tont\tauto\tChopper>Flye' routes.log
grep -F $'ont_legacy\tont\tauto\tChopper>Flye' routes.log
if grep -E 'Submitted process|executor >' routes.log; then
    echo 'Preview launched a task.' >&2
    exit 1
fi

cp genome.fa assembly_in/contigs.fa
cp fake.bam assembly_in/aligned.bam
nextflow run "$repo/main.nf" -profile auto_full --input assembly_in/ --plan_only > assembly_route.log 2>&1
grep -F $'contigs\tcontigs_bam\tauto\tQuickBin' assembly_route.log

if nextflow run "$repo/main.nf" -profile auto_full --input r1/reads.fastq --plan_only > unknown_route.log 2>&1; then
    echo 'An unlabeled single FASTQ was routed as long reads.' >&2
    exit 1
fi
grep -F 'Use --read_type hifi or ont' unknown_route.log

# Exercise the real skip path without geNomad, a container, or its database.
cat > empty_contigs.nf <<NF
include { V1_GENOMAD_CLASSIFY } from '$repo/nextflow/workflows/v1_reference_stack'
workflow {
    V1_GENOMAD_CLASSIFY(Channel.of(tuple([id: 'small'], file('short.fa.gz'))), file('genome.fa'))
}
NF
printf '>contig\nACGT\n' | gzip -c > short.fa.gz
nextflow run empty_contigs.nf -c resources.config --min_contig_len 1000 \
    --outdir empty_contigs --osc_envs_root '' --metauq_container ''
grep -Fx 'no_eligible_contigs' empty_contigs/v1_genomad/small_genomad_status.tsv
test ! -s empty_contigs/v1_genomad/small_viruses.fa

# Missing optional CheckM2 data must not manufacture scores or break a strict join.
mkdir empty_db
nextflow run "$repo/main.nf" -c resources.config --mode auto --input genome.fa \
    --auto_domain bacteria --auto_analyses none --skip_missing_dbs true \
    --skip_mag_derep true --auto_db_root "$PWD/empty_db" --outdir no_checkm
grep -F $'\tcheckm2\tmissing_database\t' no_checkm/auto/status.tsv
if grep -Eq $'\t(checkm2\t(passed_threshold|below_quality_gate)|catalog\trepresentative)\t' no_checkm/auto/status.tsv; then
    echo "Unexpected quality decision without CheckM2 data" >&2
    exit 1
fi

# Empty membership and a missing optional executable are distinct from data.
cat > missing_tool.nf <<NF
include { V1_INSTRAIN_COPTR_STRAINS } from '$repo/nextflow/modules/pro_modules'
workflow {
    V1_INSTRAIN_COPTR_STRAINS(Channel.of(tuple([id: 'empty'], file('empty.bam'), file('empty.bai'), file('empty.fa'), file('membership.tsv'))))
}
NF
touch empty.bam empty.bai empty.fa
printf 'contig\tbin\n' > membership.tsv
if ! command -v coptr >/dev/null 2>&1; then
nextflow run missing_tool.nf -c resources.config --outdir toolcheck -ansi-log false --metauq_container ''
grep -Fx $'inStrain\tmissing_input' toolcheck/v1_strain_growth/empty_strain_status.tsv
grep -Fx $'CoPTR\tmissing_tool' toolcheck/v1_strain_growth/empty_strain_status.tsv
test ! -e toolcheck/v1_strain_growth/empty_coptr.tsv
fi

# An installed program with an incompatible interface must never emit a result.
mkdir test-cli
cat > test-cli/coptr <<'CLI'
#!/usr/bin/env bash
[[ "$*" == "estimate --help" ]] || exit 71
echo 'usage: coptr estimate [--min-reads N] coverage_map_folder out_file'
CLI
chmod +x test-cli/coptr
PATH="$PWD/test-cli:$PATH" nextflow run missing_tool.nf -c resources.config --outdir incompatible -ansi-log false --metauq_container ''
grep -Fx $'inStrain\tmissing_input' incompatible/v1_strain_growth/empty_strain_status.tsv
grep -Fx $'CoPTR\tunsupported_cli' incompatible/v1_strain_growth/empty_strain_status.tsv
test ! -e incompatible/v1_strain_growth/empty_coptr.tsv

# The real MICOM invocation must recognize unmatched catalogue IDs as missing evidence.
cat > unmatched.nf <<NF
include { V1_MICOM_COMMUNITY_FBA } from '$repo/nextflow/modules/pro_modules'
workflow {
    V1_MICOM_COMMUNITY_FBA(file('mismatch_nrmag_abundance.tsv'), file('different_genome.xml'), file('medium.tsv'))
}
NF
printf 'Genome\tRelative Abundance (%%)\tMean\nreference_GCF_001\t48.0\t30.0\n' > mismatch_nrmag_abundance.tsv
printf '<sbml/>\n' > different_genome.xml
nextflow run unmatched.nf -c resources.config --outdir unmatched
grep -Fx $'mismatch\tno_matched_models\t0.000000\t0' unmatched/v1_micom_fba/micom_status.tsv
test "$(wc -l < unmatched/v1_micom_fba/micom_growth_rates.tsv)" -eq 1

python3 - <<'PY'
from pathlib import Path
import csv

def rows(result):
    with (Path(result) / "auto/status.tsv").open() as stream:
        return list(csv.DictReader(stream, delimiter="\t"))

assert any(Path("mixed/auto/eukaryotic_genes").glob("*.headersMap.tsv"))
mixed = rows("mixed")
modeled = {"short", "hifi", "ont", "bacterium", "contigs", "sra"}
assert {r["sample_id"] for r in mixed if r["stage"] == "gem"} == modeled
assert {r["sample_id"] for r in mixed if r["stage"] == "bakta"} == modeled
assert {r["sample_id"] for r in mixed if r["stage"] == "eukcc"} == {"fungus", "short"}
assert {r["sample_id"] for r in mixed if r["stage"] == "eggnog"} == {"fungus", "short"}
assert {r["run_type"] for r in mixed} == {"stub"}
assert any(r["sample_id"] == "archaeon" and r["stage"] == "checkm2" for r in mixed)
assert len(list(Path("mixed/auto/gem").glob("*.xml"))) == 6
assert {r["sample_id"] for r in mixed if r["stage"] == "checkv"} == {"short", "hifi", "ont", "sra", "contigs"}
assert {r["sample_id"] for r in mixed if r["stage"] == "comparison" and r["status"] == "produced"} == {"short", "sra"}
assert {r["sample_id"] for r in mixed if r["stage"] == "community" and r["status"] == "stub"} == {
    "short", "hifi", "ont", "sra"
}
catalog = {path.stem for path in Path("mixed/v1_nrmag_catalog/nrmag_catalog").glob("*.fa")}
assert len(catalog) == 7
assert any(r["stage"] == "euk_binning" and r["sample_id"] == "short" for r in mixed)
assert any(r["stage"] == "eukcc" and r["genome_id"] == "short__euk00001" for r in mixed)
for relative, id_field in [("taxonomy/classification/gtdbtk.bac120.summary.tsv", "user_genome"),
                           ("chimera/gunc_max_css.tsv", "genome")]:
    with (Path("mixed/auto") / relative).open() as stream:
        assert {r[id_field] for r in csv.DictReader(stream, delimiter="\t")} == catalog
for plugin, suffix in [("cazy", ".dbcan.tsv"), ("kofam", ".kofam.tsv"), ("eggnog", ".emapper.annotations")]:
    paths = (Path("mixed/auto/mag_plugins") / plugin).glob(f"*{suffix}")
    assert {p.name.removesuffix(suffix) for p in paths} == {p.stem for p in Path("mixed/auto/gem").glob("*.xml")}
assert {path.stem for path in Path("mixed/auto/gem").glob("*.xml")} <= catalog
for table in Path("mixed/v1_nrmag_quant").glob("*.tsv"):
    with table.open() as stream:
        assert {row["Genome"] for row in csv.DictReader(stream, delimiter="\t")} == catalog
assert any(r["sample_id"] == "fast_S1" and r["stage"] == "input" for r in rows("paired_out"))
assert not any(r["stage"] in {"gem", "bakta"} for r in rows("paired_out"))
assert (Path("mixed") / "auto/domain/short__bin00001.domain.tsv").is_file()
assert not list(Path("mixed").rglob("*.html"))

assert any(r["status"] == "below_quality_gate" for r in rows("filtered"))
assert not any(r["stage"] in {"bakta", "gem"} for r in rows("filtered"))
assert any(r["stage"] == "eukcc" for r in rows("fungal_qc"))
assert any(r["stage"] == "metaeuk" and r["status"] == "missing_reference" for r in rows("fungal_qc"))
PY
