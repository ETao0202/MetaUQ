"""Verify the native evidence for zero selected bins in Binette 1.2.0."""
import csv
import hashlib
import json
import math
from pathlib import Path
import re
import sys


QUALITY_COLUMNS = 'name origin is_original original_name completeness contamination score checkm2_model size N50 coding_density contig_count'.split()


def quality_rows(path):
    with path.open(newline='') as stream:
        reader = csv.DictReader(stream, delimiter='\t', strict=True)
        if reader.fieldnames != QUALITY_COLUMNS:
            raise ValueError(f'{path}: expected the Binette 1.2.0 quality header')
        rows = list(reader)
    if any(None in row or any(not row[col] for col in QUALITY_COLUMNS) for row in rows):
        raise ValueError(f'{path}: incomplete quality record')
    return rows


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def verify_zero(output, log_path, inputs):
    if len(inputs) < 2 or len({path.name for path in inputs}) != len(inputs):
        raise ValueError('Expected distinct upstream binners')
    bins = output / 'final_bins'
    if not bins.is_dir() or any(bins.iterdir()):
        raise ValueError('Expected an explicitly empty final_bins directory')
    mapping = output / 'final_contig_to_bin.tsv'
    if not mapping.is_file() or mapping.stat().st_size != 0:
        raise ValueError('Expected the empty native final_contig_to_bin.tsv')
    final = output / 'final_bins_quality_reports.tsv'
    if quality_rows(final):
        raise ValueError('Final quality rows disagree with zero selected bins')
    transcript = log_path.read_text(errors='replace')
    if re.findall(r'\bINFO\s+Selected\s+(\d+)\s+bins\b', transcript) != ['0']:
        raise ValueError('Expected an unambiguous native Selected 0 bins record')
    if re.findall(r'\bINFO\s+(\d+)/(\d+) selected bins have high quality\b', transcript) != [('0', '0')]:
        raise ValueError('Expected the matching native final quality-count record')
    reports = output / 'input_bins_quality_reports'
    expected = {f'input_bins_{i}.{directory.name}.tsv' for i, directory in enumerate(inputs, 1)}
    if {p.name for p in reports.glob('*.tsv')} != expected:
        raise ValueError('Native quality reports do not match the upstream bin collections')
    counts = {}
    hashes = {log_path.name: digest(log_path), final.name: digest(final), mapping.name: digest(mapping)}
    for i, directory in enumerate(inputs, 1):
        path = reports / f'input_bins_{i}.{directory.name}.tsv'
        rows = quality_rows(path)
        originals = [p.stem for p in directory.iterdir() if p.is_file() and p.suffix in ('.fa','.fna','.fasta')]
        names = [row['original_name'] for row in rows]
        if not originals or len(set(originals)) != len(originals) or sorted(names) != sorted(originals):
            raise ValueError(f'{path}: missing or inconsistent quality evidence for original bins')
        for row in rows:
            if row['origin'] != directory.name or row['is_original'] != 'True':
                raise ValueError(f'{path}: unexpected source collection or non-original bin')
            scores = [float(row[key]) for key in ('completeness','contamination','score')]
            if not all(map(math.isfinite, scores)) or min(scores[:2]) < 0 or int(row['size']) <= 0 or int(row['contig_count']) <= 0:
                raise ValueError(f'{path}: invalid numeric evidence for {row["name"]}')
        counts[directory.name] = len(rows)
        hashes[str(path.relative_to(output))] = digest(path)
    return {'tool': 'Binette 1.2.0', 'status': 'no_bins', 'selected_bins': 0,
            'original_bins_assessed': counts, 'native_file_sha256': hashes}


if __name__ == '__main__':
    try:
        proof = verify_zero(Path(sys.argv[1]), Path(sys.argv[2]), list(map(Path, sys.argv[4:])))
        Path(sys.argv[3]).write_text(json.dumps(proof, sort_keys=True, indent=2) + '\n')
    except (OSError, ValueError, csv.Error) as exc:
        sys.exit(f'[OUTPUT ERROR] Binette did not produce refined bin FASTAs. Unverified zero selection: {exc}')
