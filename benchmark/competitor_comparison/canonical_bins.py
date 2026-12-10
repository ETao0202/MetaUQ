"""Independent reference-based evaluation of final bin FASTAs on known communities."""
import gzip
import hashlib
import re
import subprocess
from collections import defaultdict

_COMPLEMENT = str.maketrans("ACGTURYSWKMBDHVN", "TGCAAYRSWMKVHDBN")


def sequences(path):
    opener = gzip.open if path.suffix == ".gz" else open
    name = None
    chunks = []
    seen = set()
    with opener(path, "rt", encoding="ascii") as handle:
        for line in handle:
            line = line.strip()
            if not line:
                continue
            if line.startswith(">"):
                if name is not None:
                    yield name, "".join(chunks)
                name = line[1:].split(maxsplit=1)[0] if line[1:].strip() else ""
                if not name or name in seen:
                    raise ValueError(f"{path}: empty or repeated FASTA identifier {name!r}")
                seen.add(name)
                chunks = []
            elif name is None or not re.fullmatch("[ACGTURYSWKMBDHVN]+", line, re.I):
                raise ValueError(f"{path}: invalid DNA FASTA")
            else:
                chunks.append(line.upper())
    if name is None:
        raise ValueError(f"{path}: empty FASTA")
    yield name, "".join(chunks)


def write_collection(records, fasta, prefix, *, reject_duplicate_bins):
    owners = {}
    lengths = defaultdict(int)
    signatures = set()
    with fasta.open("w", encoding="ascii") as out:
        for owner, path in records:
            digests = []
            for _, seq in sequences(path):
                if not seq:
                    raise ValueError(f"{path}: empty FASTA record")
                key = f"{prefix}{len(owners)}"
                owners[key] = owner
                lengths[owner] += len(seq)
                if reject_duplicate_bins:
                    forward = hashlib.sha256(seq.encode("ascii")).digest()
                    reverse = hashlib.sha256(seq.translate(_COMPLEMENT)[::-1].encode("ascii")).digest()
                    digests.append(min(forward, reverse))
                out.write(f">{key}\n{seq}\n")
            if reject_duplicate_bins:
                signature = hashlib.sha256(b"".join(sorted(digests))).digest()
                if signature in signatures:
                    raise ValueError(f"{path}: duplicate final bin sequences")
                signatures.add(signature)
    return owners, lengths


def _union_size(intervals):
    end = 0
    size = 0
    for left, right in sorted(intervals):
        size += max(0, right - max(left, end))
        end = max(end, right)
    return size


def _exact_intervals(start, end, btop):
    # BLAST endpoints are one-based and inclusive. Store half-open forward coordinates.
    step = 1 if end >= start else -1
    pos = start
    for token in re.findall(r"[0-9]+|[A-Z-]{2}", btop):
        if token.isdigit():
            span = int(token)
            following = pos + step * span
            if span:
                yield (pos - 1, following - 1) if step == 1 else (following, pos)
            pos = following
        elif token[1] != "-":
            pos += step  # mismatch or gap in query, consumes one subject base


def read_hits(output):
    # Retain only a unique highest-scoring locus per query. Equal-scoring repeated
    # loci carry no identifiable source. Thresholds apply after choosing the best hit.
    best = {}
    with output.open() as rows:
        for line in rows:
            q, s, bits, ident, qlen, qs, qe, ss, se, btop = line.split()
            score = float(bits)
            locus = (s, int(qs), int(qe), int(ss), int(se), btop)
            old = best.get(q)
            if old and old[0] > score:
                continue
            if old and old[0] == score:
                if old[1] != locus:
                    best[q] = (score, None, False)
                continue
            covers = (abs(int(qe) - int(qs)) + 1) / int(qlen)
            best[q] = (score, locus, float(ident) >= 95 and covers >= 0.90)
    return {q: locus for q, (_, locus, passes) in best.items() if passes and locus}


def build_truth(refs, directory, makeblastdb):
    fasta = directory / "truth.fa"
    owners, lengths = write_collection(refs, fasta, "r", reject_duplicate_bins=False)
    db = directory / "truth"
    subprocess.run([makeblastdb, "-in", str(fasta), "-dbtype", "nucl", "-out", str(db)],
                   check=True, stdout=subprocess.DEVNULL)
    return db, owners, lengths


def score_truth(query, owners, bp, truth, blastn, threads, output):
    db, target_owner, ref_bp = truth
    regions = defaultdict(lambda: defaultdict(list))
    exact = defaultdict(int)
    if owners:
        fields = "6 qseqid sseqid bitscore pident qlen qstart qend sstart send btop"
        subprocess.run([blastn, "-task", "megablast", "-query", str(query), "-db", str(db),
                        "-outfmt", fields, "-max_target_seqs", str(max(5, len(target_owner))),
                        "-dust", "no", "-num_threads", str(threads), "-out", str(output)], check=True)
        for q, (target, _, _, start, end, btop) in read_hits(output).items():
            bin_id = owners[q]
            genome = target_owner[target]
            intervals = list(_exact_intervals(start, end, btop))
            exact[bin_id, genome] += sum(y - x for x, y in intervals)
            regions[bin_id, genome][target].extend(intervals)
    rows = []
    recovered = set()
    matched = defaultdict(list)
    for bin_id, genome in regions:
        matched[bin_id].append(genome)
    for bin_id, size in bp.items():
        candidates = matched[bin_id]
        if candidates:
            genome = max(candidates, key=lambda g: (exact[bin_id, g], g))
            overlaps = regions[bin_id, genome]
            fraction = sum(_union_size(v) for v in overlaps.values()) / ref_bp[genome]
            purity = exact[bin_id, genome] / size
            if fraction >= 0.90 and purity >= 0.95:
                recovered.add(genome)
        else:
            genome, fraction, purity = None, 0.0, 0.0
        rows.append({"bin_id": bin_id, "bp": size, "matched_genome_id": genome,
                     "aligned_genome_fraction": fraction, "exact_base_purity": purity})
    return rows, recovered
