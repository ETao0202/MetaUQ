"""Build a competitive catalogue, abstaining on conflicting assignments of original contigs."""
from collections import defaultdict, Counter
import csv
from itertools import combinations
from pathlib import Path
import shutil


def write_table(path, fields, rows):
    with path.open("w", newline="") as stream:
        writer = csv.writer(stream, delimiter="\t", lineterminator="\n")
        writer.writerow(fields)
        writer.writerows(rows)


def fasta_lengths(path):
    name = None
    size = 0
    with path.open() as stream:
        for line in stream:
            if line.startswith(">"):
                if name is not None:
                    yield name, size
                name = line[1:].split()[0]
                size = 0
            else:
                size += len(line.strip())
    if name is not None:
        yield name, size


def combine(root):
    metadata = {}
    with (root / "catalogue_lineage.tsv").open(newline="") as stream:
        for row in csv.DictReader(stream, delimiter="\t"):
            genome = row["genome_id"]
            if genome in metadata:
                raise ValueError(f"Duplicate provenance for {genome}")
            metadata[genome] = row
    files = {}
    assemblies = defaultdict(list)
    for catalog in ["prok_catalog", "fungal_catalog"]:
        for fasta in sorted((root / catalog).glob("*.fa")):
            genome = fasta.stem
            if genome in files or genome not in metadata:
                raise ValueError(f"Duplicate representative or missing origin for {genome}")
            files[genome] = (catalog, fasta)
            origin = metadata[genome]
            if origin["binning_source"] != "supplied_genome":
                assemblies[origin["assembly_key"]].append(genome)
    pairs = Counter()
    shared_bp = Counter()
    for assembly, genomes in sorted(assemblies.items()):
        if len(genomes) < 2:
            continue
        owners = defaultdict(list)
        for genome in genomes:
            for contig, size in fasta_lengths(files[genome][1]):
                if size == 0 or any(prev == genome for prev, _ in owners[contig]):
                    raise ValueError(f"Empty or duplicate source contig {contig} in {genome}")
                owners[contig].append((genome, size))
        for contig, observations in owners.items():
            if len({size for _, size in observations}) != 1:
                raise ValueError(f"Inconsistent length of source contig {contig} in assembly {assembly}")
            for (first, size), (second, _) in combinations(observations, 2):
                key = (assembly, *sorted([first, second]))
                pairs[key] += 1
                shared_bp[key] += size
    ambiguous = {genome for _, a, b in pairs for genome in (a, b)}
    write_table(root / "assembly_overlap.tsv", ["assembly_key", "representative_a", "representative_b",
                "shared_contigs", "shared_bp"], [(*k, v, shared_bp[k]) for k, v in sorted(pairs.items())])
    output = root / "quant_catalog"
    output.mkdir()
    included, withheld = [], []
    for genome, (catalog, fasta) in sorted(files.items()):
        origin = metadata[genome]
        record = [genome, catalog, origin["input_id"], origin["assembly_key"], origin["binning_source"]]
        if genome in ambiguous:
            withheld.append(record + ["shared_source_contigs"])
        else:
            shutil.copyfile(fasta, output / fasta.name)
            included.append(record)
    fields = ["genome_id", "catalogue", "input_id", "assembly_key", "binning_source"]
    write_table(root / "catalogue_members.tsv", fields, included)
    write_table(root / "withheld_representatives.tsv", fields + ["reason"], withheld)


if __name__ == "__main__":
    combine(Path.cwd())
