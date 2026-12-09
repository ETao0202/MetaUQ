"""Classify a MAG by Tiara-supported bases using FASTA contig identifiers."""
import argparse
import csv
import gzip
from pathlib import Path
import subprocess


def prepare_input(fasta, clean_fasta):
    lengths = {}
    reader = gzip.open if fasta.suffix.lower() == '.gz' else open
    with reader(fasta, 'rt') as source, clean_fasta.open('w') as clean:
        name = None
        for line in source:
            if line.startswith('>'):
                fields = line[1:].split()
                if not fields or fields[0] in lengths:
                    raise ValueError(f'Empty or duplicate contig ID in {fasta}')
                name = fields[0]
                lengths[name] = 0
                # Tiara echoes complete headers in its TSV. MetaBAT2 appends depths with literal tabs.
                print('>' + name, file=clean)
            elif name is not None:
                clean.write(line)
                lengths[name] += len(line.strip())
    if not lengths or any(size == 0 for size in lengths.values()):
        raise ValueError(f'The genome {fasta} has an empty FASTA record or no sequences')
    return lengths


def supported_bases(report, lengths):
    bases = {'bacteria': 0, 'archaea': 0, 'eukaryote': 0}
    identified = set()
    with report.open() as table:
        reader = csv.DictReader(table, delimiter='\t')
        if not {'sequence_id', 'class_fst_stage'} <= set(reader.fieldnames or []):
            raise ValueError('Tiara output is missing required columns')
        for row in reader:
            name = row['sequence_id']
            if None in row or not row['class_fst_stage']:
                raise ValueError(f'Malformed Tiara record for {name}')
            if name not in lengths or name in identified:
                raise ValueError(f'Unexpected Tiara contig ID {name}')
            identified.add(name)
            kind = row['class_fst_stage']
            if kind == 'eukarya':
                kind = 'eukaryote'
            if kind in bases:
                bases[kind] += lengths[name]
    if not identified:
        raise ValueError('Tiara produced no classifications for an eligible genome')
    missing = sorted(name for name, size in lengths.items() if size >= 1000 and name not in identified)
    if missing:
        raise ValueError(f'Tiara omitted {len(missing)} eligible contigs, including {missing[0]}')
    return bases


def classify(fasta, output, threshold, threads):
    clean = output.parent / 'tiara_input.fa'
    lengths = prepare_input(fasta, clean)
    total = sum(lengths.values())
    domain, fraction = 'undetermined', 0.0
    if max(lengths.values()) >= 1000:
        report = output.parent / 'tiara.tsv'
        subprocess.run(['tiara', '-i', clean.name, '-o', report.name, '-t', str(threads), '-m', '1000'],
                       cwd=output.parent, check=True)
        bases = supported_bases(report, lengths)
        best = max(bases, key=bases.get)
        fraction = bases[best] / total
        if bases[best] and fraction >= threshold:
            domain = best
    with output.open('w', newline='') as stream:
        writer = csv.writer(stream, delimiter='\t', lineterminator='\n')
        writer.writerow(['domain', 'supported_fraction', 'total_bp'])
        writer.writerow([domain, f'{fraction:.6f}', total])


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('fasta', type=Path)
    parser.add_argument('output', type=Path)
    parser.add_argument('threshold', type=float)
    parser.add_argument('threads', type=int)
    args = parser.parse_args()
    classify(args.fasta, args.output, args.threshold, args.threads)
