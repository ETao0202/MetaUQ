#!/usr/bin/env bash
#SBATCH --job-name=metauq_w2_struct
#SBATCH --account=PCON0721
#SBATCH --partition=nextgen
#SBATCH --time=06:00:00
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=16
#SBATCH --mem=64G
#SBATCH --output=/fs/ess/PCON0721/Ke_lab/Elias/MetaUQ/logs/05_w2_struct_%j.out
#SBATCH --error=/fs/ess/PCON0721/Ke_lab/Elias/MetaUQ/logs/05_w2_struct_%j.err

# MetaUQ Phase 0 Wave 2 — Step 05:
# 1. Reference genome structural ground-truth features (intragenome repeats, GC, strain-sharing)
# 2. Bacterial-model rRNA/tRNA component counts and skani MAG-to-reference ANI/AF
set -euo pipefail

ESS_ROOT="/fs/ess/PCON0721/Ke_lab/Elias/MetaUQ"
SCRATCH_ROOT="/fs/scratch/PCON0721/MetaUQ"
THREADS="${SLURM_CPUS_PER_TASK:-16}"
export PATH="${SCRATCH_ROOT}/micromamba/envs/metauq_phase0/bin:${SCRATCH_ROOT}/micromamba/envs/metauq_deepbin/bin:${PATH}"

REF_BASE="${ESS_ROOT}/data/ref_genomes/ncbi_dataset_unpack/ncbi_dataset/data"
STRUCT_DIR="${ESS_ROOT}/results/ref_structural_features"
mkdir -p "${STRUCT_DIR}"

echo "=== 1. Reference Genome Gene GC, Length & Intragenome Repeat Features ==="
python3 - "${ESS_ROOT}" "${REF_BASE}" "${STRUCT_DIR}/ref_gene_features.tsv" <<'PYEOF'
import csv, glob, os, sys
from collections import Counter

ess, ref_base, out_tsv = sys.argv[1], sys.argv[2], sys.argv[3]
rep_types = {}
with open(os.path.join(ess, "benchmark/reference_replicon_manifest.tsv")) as f:
    for r in csv.DictReader(f, delimiter="\t"):
        rep_types[(r["assembly_accession"], r["replicon_accession"])] = r["replicon_type"]

def read_fasta(path):
    seqs = {}
    cur, buf = None, []
    with open(path) as f:
        for line in f:
            if line.startswith(">"):
                if cur: seqs[cur] = "".join(buf).upper()
                cur = line[1:].strip().split()[0]
                buf = []
            else:
                buf.append(line.strip())
        if cur: seqs[cur] = "".join(buf).upper()
    return seqs

rows = []
complement = str.maketrans("ACGT", "TGCA")

def canonical_kmers(sequence, k=21):
    for i in range(len(sequence) - k + 1):
        kmer = sequence[i:i+k]
        if all(base in "ACGT" for base in kmer):
            yield min(kmer, kmer.translate(complement)[::-1])

with open(os.path.join(ess, "benchmark/reference_genome_manifest.tsv")) as f:
    manifest = list(csv.DictReader(f, delimiter="\t"))

for m in manifest:
    acc = m["assembly_accession"]
    fnas = glob.glob(os.path.join(ref_base, acc, f"{acc}_*_genomic.fna"))
    gff = os.path.join(ref_base, acc, "genomic.gff")
    if len(fnas) != 1 or not os.path.isfile(gff):
        raise FileNotFoundError(f"Expected one genome FASTA and an annotation GFF for {acc}")
    seqs = read_fasta(fnas[0])
    # Compute 21-mer intragenome repeat multiplicity on each genome
    kmer_counts = Counter()
    for s in seqs.values():
        kmer_counts.update(canonical_kmers(s))
    with open(gff) as gf:
        for line in gf:
            if not line or line.startswith("#"):
                continue
            p = line.rstrip("\n").split("\t")
            if len(p) < 9 or p[2] not in ("CDS", "rRNA", "tRNA"):
                continue
            seqid, ftype, s_bp, e_bp = p[0], p[2], int(p[3]), int(p[4])
            sub = seqs.get(seqid, "")[max(0, s_bp - 1):e_bp]
            if not sub:
                continue
            gc = (sub.count("G") + sub.count("C")) / max(len(sub), 1)
            gene_kmers = list(canonical_kmers(sub))
            rep_frac = sum(kmer_counts[kmer] > 1 for kmer in gene_kmers) / len(gene_kmers) if gene_kmers else None
            attrs = dict(item.split("=", 1) for item in p[8].split(";") if "=" in item)
            gid = attrs.get("locus_tag") or attrs.get("ID") or f"{seqid}_{s_bp}_{e_bp}"
            gfam = attrs.get("gene") or attrs.get("product") or ftype
            repeat_value = "NA" if rep_frac is None else f"{rep_frac:.4f}"
            rows.append((acc, m["species"], gid, gfam, ftype, seqid, rep_types[(acc, seqid)], s_bp, e_bp, len(sub), f"{gc:.4f}", repeat_value))

with open(out_tsv, "w") as out:
    out.write("assembly_accession\tspecies\tgene_id\tgene_family\tfeature_type\treplicon_accession\treplicon_type\tstart_bp\tend_bp\tlength_bp\tgc_content\trepeat_fraction\n")
    for r in rows:
        out.write("\t".join(map(str, r)) + "\n")
print(f"Extracted structural features for {len(rows)} reference genes -> {out_tsv}")
PYEOF

echo "=== 2. Pairwise Reference ANI (skani) for Strain-Sharing Ground Truth ==="
find "${REF_BASE}" -name 'GCF_*_genomic.fna' | sort > "${STRUCT_DIR}/ref_fastas.txt"
skani triangle -l "${STRUCT_DIR}/ref_fastas.txt" -t "${THREADS}" --full-matrix -o "${STRUCT_DIR}/ref_pairwise_ani.tsv"

echo "=== 3. RNA feature counts (bacterial models) & MAG-to-reference ANI ==="
MIMAG_OUT="${ESS_ROOT}/results/gate0a/mimag_and_skani_summary.tsv"
echo -e "community_id\tbin_id\trrna_5s\trrna_16s\trrna_23s\ttrna_count\trna_model" > "${MIMAG_OUT}.tmp"
for cid in COMM_01_LOW_SINGLE_STAG COMM_02_MED_SINGLE_STAG COMM_03_HIGH_SINGLE_STAG COMM_04_LOW_MULTI_STAG COMM_05_MED_MULTI_STAG COMM_06_HIGH_MULTI_STAG COMM_07_MED_SINGLE_UNIF COMM_08_MED_MULTI_UNIF COMM_09_MED_PLASMID_HIGH COMM_10_MED_PLASMID_LOW; do
  BIN_DIR="${SCRATCH_ROOT}/work/${cid}/refinement/binette/final_bins"
  [ -d "${BIN_DIR}" ] || BIN_DIR="${SCRATCH_ROOT}/work/${cid}/metabat2"
  [ -d "${BIN_DIR}" ] || continue
  # skani MAGs against reference genomes
  if command -v skani >/dev/null 2>&1; then
    ls "${BIN_DIR}"/*.fa 2>/dev/null > "${SCRATCH_ROOT}/work/${cid}/mag_list.txt" || true
    if [ -s "${SCRATCH_ROOT}/work/${cid}/mag_list.txt" ]; then
      skani dist --ql "${SCRATCH_ROOT}/work/${cid}/mag_list.txt" --rl "${STRUCT_DIR}/ref_fastas.txt" -t "${THREADS}" -o "${ESS_ROOT}/results/gate0a/${cid}/mag_vs_ref_skani.tsv"
    fi
  fi
  for b in "${BIN_DIR}"/*.fa; do
    [ -f "$b" ] || continue
    bname=$(basename "$b" .fa)
    bgff="${SCRATCH_ROOT}/work/${cid}/qc/${bname}.barrnap.gff"
    barrnap --kingdom bac --threads 4 --quiet "$b" > "${bgff}"
    r5=$(grep -c "Name=5S_rRNA" "${bgff}" || true)
    r16=$(grep -c "Name=16S_rRNA" "${bgff}" || true)
    r23=$(grep -c "Name=23S_rRNA" "${bgff}" || true)
    tout="${SCRATCH_ROOT}/work/${cid}/qc/${bname}.trna.txt"
    tRNAscan-SE -B -Q -o "${tout}" --thread 4 "$b" >/dev/null
    trna=$(awk '$2 ~ /^[0-9]+$/ {c++} END {print c+0}' "${tout}")
    echo -e "${cid}\t${bname}\t${r5}\t${r16}\t${r23}\t${trna}\tbacterial" >> "${MIMAG_OUT}.tmp"
  done
done
mv "${MIMAG_OUT}.tmp" "${MIMAG_OUT}"

echo "Wave 2 Step 05 finished."
