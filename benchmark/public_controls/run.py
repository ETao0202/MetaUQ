#!/usr/bin/env python3
"""Run small public controls for evaluating metagenome workflow outputs."""

import argparse
import csv
import gzip
import hashlib
import json
import math
import shutil
import subprocess
import sys
import tempfile
import time
from pathlib import Path
from urllib.request import urlopen


IMAGES = {
    'assembly': 'quay.io/biocontainers/quast@sha256:53ea4f48eb2ec623c13063e311b6e0a95b27abdf702312664e55457c04ce2881',
    'binning': 'quay.io/biocontainers/cami-amber@sha256:79d5ad9e9b01a4b6766d765d91aa398c9a063002c78c2fdbba2d7d020e3fbc83',
    'profiling': 'quay.io/biocontainers/cami-opal@sha256:5840350dc62394df70a91e8cb050b93d7ab64f3ebb74e5a17744e7bb929e4247',
    'dereplication': 'quay.io/biocontainers/galah@sha256:07446cae376011f4ce1c0800406f6f42a1a486363f4523237f30595ca666f914',
}
REFSEQ = 'https://ftp.ncbi.nlm.nih.gov/genomes/all/GCF/000/'
RAW_GITHUB = 'https://raw.githubusercontent.com/CAMI-challenge/'
WRAPPER = Path(__file__).with_name('tables_only.py')


def rows(path):
    with path.open(newline='') as stream:
        return list(csv.DictReader(stream, delimiter='\t'))


def row_table(path):
    with path.open(newline='') as stream:
        table = csv.reader(stream, delimiter='\t')
        next(table)
        return {name: values for name, *values in table}


def check(metric, observed, expected):
    if isinstance(expected, (int, float)):
        matches = math.isclose(observed, expected, rel_tol=1e-8, abs_tol=1e-12)
    else:
        matches = observed == expected
    if not matches:
        raise ValueError(f'{metric}: expected {expected}, observed {observed}')
    return (metric, observed, expected)


class Control:
    def __init__(self, name, runtime, threads, memory, out, scratch):
        self.name = name
        self.runtime = runtime
        self.threads = threads
        self.memory = memory
        self.out = out
        self.scratch = scratch
        self.inputs = []
        self.commands = []

    def fetch(self, name, url, digest):
        with urlopen(url, timeout=60) as stream:
            content = stream.read()
        if hashlib.sha256(content).hexdigest() != digest:
            raise ValueError(f'{name}: downloaded fixture does not match its SHA-256')
        (self.scratch / name).write_bytes(content)
        self.inputs.append({'file': name, 'url': url, 'sha256': digest})

    def run(self, *args):
        variables = [f'{var}={self.threads}' for var in ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS')]
        variables.append('MPLCONFIGDIR=/mnt/.matplotlib')
        image = IMAGES[self.name]
        if self.runtime == 'docker':
            command = [
                'docker', 'run', '--rm', '--platform', 'linux/amd64', '--network', 'none',
                '--cpus', str(self.threads), '--memory', f'{self.memory}g',
                '--user', f'{self.scratch.stat().st_uid}:{self.scratch.stat().st_gid}',
                '-v', f'{self.scratch}:/mnt', '-w', '/mnt',
            ]
            for variable in variables:
                command.extend(['--env', variable])
            command.append(image)
        else:
            command = [
                self.runtime, 'exec', '--cleanenv', '--bind', f'{self.scratch}:/mnt',
                '--pwd', '/mnt', '--env', ','.join(variables), f'docker://{image}',
            ]
        start = time.monotonic()
        with (self.out / 'tool.log').open('a', encoding='utf-8') as log:
            status = subprocess.run([*command, *args], stdout=log, stderr=subprocess.STDOUT, check=False)
        self.commands.append({'args': args, 'exit': status.returncode, 'elapsed_seconds': round(time.monotonic() - start, 3)})
        if status.returncode:
            raise ValueError(f'{self.name} exited {status.returncode}; see {self.out / "tool.log"}')

    def save(self, source, name=None):
        src = self.scratch / source
        shutil.copyfile(src, self.out / (name or src.name))

    def record(self, status):
        metadata = {
            'status': status, 'runtime': self.runtime, 'image': IMAGES[self.name],
            'threads': self.threads, 'inputs': self.inputs, 'commands': self.commands,
        }
        if self.runtime == 'docker':
            metadata['memory_limit_gib'] = self.memory
        (self.out / 'run.json').write_text(json.dumps(metadata, indent=2) + '\n')


def references(control):
    control.fetch('bsub.fna.gz', REFSEQ + '009/045/GCF_000009045.1_ASM904v1/GCF_000009045.1_ASM904v1_genomic.fna.gz',
                  '1a9e4f66533db783e9ecb6727355993a16a00ef36fa512dcac2de39eff1ae8c5')
    control.fetch('lactis.fna.gz', REFSEQ + '006/865/GCF_000006865.1_ASM686v1/GCF_000006865.1_ASM686v1_genomic.fna.gz',
                  '8bca93773083175003aade7a4b82dbb2fae16e167940f3a69249a754ea3bbb86')
    return [gzip.decompress((control.scratch / name).read_bytes()) for name in ('bsub.fna.gz', 'lactis.fna.gz')]


def assembly(control):
    first, second = references(control)
    stage = control.scratch
    (stage / 'bsub.fna').write_bytes(first)
    (stage / 'lactis.fna').write_bytes(second)
    (stage / 'all_present.fa').write_bytes(first + second)
    (stage / 'missing_lactis.fa').write_bytes(first)
    control.run('metaquast.py', '-r', 'bsub.fna,lactis.fna', '-t', str(control.threads),
                '--no-html', '--no-plots', '-o', 'tool', 'all_present.fa', 'missing_lactis.fa')
    report = row_table(stage / 'tool/combined_reference/report.tsv')
    complete, missing = map(float, report['Genome fraction (%)'])
    per_ref = row_table(stage / 'tool/summary/TSV/Genome_fraction.tsv')
    control.save('tool/combined_reference/report.tsv', 'combined_reference.tsv')
    control.save('tool/summary/TSV/Genome_fraction.tsv', 'genome_fraction.tsv')
    control.save('tool/summary/TSV/num_misassemblies.tsv', 'misassemblies.tsv')
    return [check('complete_genome_fraction_pct', complete, 100.0),
            check('missing_genome_fraction_pct', missing, 64.055),
            check('lactis_no_aligned_contigs', per_ref['lactis'][1], '-'),
            check('complete_misassemblies', int(report['# misassemblies'][0]), 0)]


def binning(control):
    base = RAW_GITHUB + 'AMBER/v2.0.8/test/'
    control.fetch('gsa_mapping.binning', base + 'gsa_mapping.binning', '73bd454d2bdac2f91c70b119200f45bc4d175d383e73a094465d1a04a8e0f02d')
    control.fetch('test_query.binning', base + 'test_query.binning', '9cca39504db517d699f0292ac196429b4919869de1910c13716f3e0740c802bc')
    shutil.copyfile(WRAPPER, control.scratch / WRAPPER.name)
    control.run('python', WRAPPER.name, 'amber', '-g', 'gsa_mapping.binning', '-l',
                'MetaBAT-example', '-o', 'tool', 'test_query.binning')
    results = {row['Tool']: row for row in rows(control.scratch / 'tool/results.tsv')}
    control.save('tool/results.tsv')
    control.save('tool/bin_metrics.tsv')
    control.save('tool/genome_metrics_cami1.tsv')
    return [check('gold_base_pair_f1', float(results['Gold standard']['f1_score_bp']), 1.0),
            check('metabat_fixture_base_pair_f1', float(results['MetaBAT-example']['f1_score_bp']), 0.6763570214873194)]


def profiling(control):
    base = RAW_GITHUB + 'OPAL/v1.0.13/data/'
    control.fetch('gold.profile', base + 'goldstandard_low_1.bin', '2034f9491e0d9dd53146611d22003da00a2a60a8a0933bba18bff0dbfd5fcf5b')
    control.fetch('metaphlan2.profile', base + 'furious_elion_13', '9642c7d5974eb3c8864ec32f6c8c96d91797cec699d47e1d517f563676e21039')
    stage = control.scratch
    lines = []
    for line in (stage / 'gold.profile').read_text().splitlines():
        if line and not line.startswith(('#', '@')):
            fields = line.split('\t')
            fields[4] = str(float(fields[4]) / 2)
            line = '\t'.join(fields)
        lines.append(line)
    (stage / 'half.profile').write_text('\n'.join(lines) + '\n')
    shutil.copyfile(WRAPPER, stage / WRAPPER.name)
    metrics = []
    for mode, flags in (('raw', []), ('normalized', ['-n'])):
        control.run('python', WRAPPER.name, 'opal', '-g', 'gold.profile', '-l',
                    'identity,half-abundance,MetaPhlAn-2-fixture', '-o', mode, *flags,
                    'gold.profile', 'half.profile', 'metaphlan2.profile')
        results = {(r['tool'], r['metric']): r['value'] for r in rows(stage / mode / 'results.tsv') if r['rank'] == 'species'}
        metrics.append(check(f'{mode}_identity_bray_curtis', float(results['identity', 'Bray-Curtis distance']), 0.0))
        metrics.append(check(f'{mode}_half_abundance_f1', float(results['half-abundance', 'F1 score']), 1.0))
        metrics.append(check(f'{mode}_half_abundance_bray_curtis', float(results['half-abundance', 'Bray-Curtis distance']), 1/3 if mode == 'raw' else 0.0))
        control.save(f'{mode}/results.tsv', f'{mode}_results.tsv')
    return metrics


def dereplication(control):
    stage = control.scratch
    first, second = references(control)
    (stage / 'lower_quality.fa').write_bytes(first)
    (stage / 'higher_quality.fna.gz').write_bytes(gzip.compress(first, mtime=0))
    (stage / 'distinct.fna').write_bytes(second)
    (stage / 'genomes.txt').write_text('lower_quality.fa\nhigher_quality.fna.gz\ndistinct.fna\n')
    (stage / 'quality.tsv').write_text(
        'Name\tCompleteness\tContamination\tCompleteness_Model_Used\tTranslation_Table_Used\n'
        'lower_quality\t75\t2\tcontrol\t11\nhigher_quality\t95\t1\tcontrol\t11\ndistinct\t100\t0\tcontrol\t11\n'
    )
    control.run('galah', 'cluster', '--threads', str(control.threads), '--ani', '95', '--min-aligned-fraction', '15',
                '--genome-fasta-list', 'genomes.txt', '--checkm2-quality-report', 'quality.tsv',
                '--output-cluster-definition', 'clusters.tsv', '--output-representative-list', 'representatives.tsv')
    clusters = {}
    for line in (stage / 'clusters.tsv').read_text().splitlines():
        representative, member = line.split('\t')
        clusters[Path(member).name] = Path(representative).name
    control.save('clusters.tsv')
    control.save('representatives.tsv')
    return [check('cluster_members', len(clusters), 3),
            check('representatives', len(set(clusters.values())), 2),
            check('duplicate_representative', clusters['lower_quality.fa'], 'higher_quality.fna.gz'),
            check('distinct_representative', clusters['distinct.fna'], 'distinct.fna')]


CONTROLS = {'assembly': assembly, 'binning': binning, 'profiling': profiling, 'dereplication': dereplication}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('control', choices=('all', *CONTROLS))
    parser.add_argument('--runtime', choices=('docker', 'apptainer', 'singularity'), required=True)
    parser.add_argument('--outdir', type=Path, default=Path('benchmark-output'))
    parser.add_argument('--threads', type=int, default=4)
    parser.add_argument('--memory-gib', type=int, default=4, help='Memory limit for Docker. On HPC use the scheduler request.')
    args = parser.parse_args()
    if args.threads < 1 or args.memory_gib < 1:
        parser.error('--threads and --memory-gib must be positive')
    if shutil.which(args.runtime) is None:
        parser.error(f'{args.runtime} is missing from PATH')
    out = args.outdir.resolve()
    if out.exists() and (not out.is_dir() or any(out.iterdir())):
        parser.error(f'{out} must be an empty directory or a new path')
    out.mkdir(parents=True, exist_ok=True)
    selected = CONTROLS if args.control == 'all' else {args.control: CONTROLS[args.control]}
    failed = []
    with (out / 'checks.tsv').open('w', newline='') as report:
        writer = csv.writer(report, delimiter='\t', lineterminator='\n')
        writer.writerow(['control', 'check', 'observed', 'expected'])
        for name, execute in selected.items():
            destination = out / name
            destination.mkdir()
            try:
                with tempfile.TemporaryDirectory(prefix=f'metauq-{name}-') as folder:
                    control = Control(name, args.runtime, args.threads, args.memory_gib, destination, Path(folder))
                    try:
                        checks = execute(control)
                        html_count = sum(1 for _ in control.scratch.rglob('*.html'))
                        checks.append(check('html_files', html_count, 0))
                    except Exception:
                        control.record('failed')
                        raise
                    control.record('passed')
                writer.writerows((name, *result) for result in checks)
                print(f'{name}: {len(checks)} checks passed', flush=True)
            except (OSError, ValueError, KeyError) as error:
                failed.append(name)
                print(f'{name}: {error}', file=sys.stderr, flush=True)
    return int(bool(failed))


if __name__ == '__main__':
    sys.exit(main())
