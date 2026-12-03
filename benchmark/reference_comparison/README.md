# Reference comparison benchmark

## Controlled mapping run

The generator creates 8,000 random paired-end fragments with two known
sources and one absent catalogue entry. A small patch of one sampled source
is closer to the absent entry than to its designated reference. The workflow
uses the production Sylph profile, pruning, CoverM, checksum and comparison
processes. Truth labels enter at scoring.

| Metric | Full catalogue | Pruned catalogue |
| --- | ---: | ---: |
| Reference entries | 3 | 2 |
| Assigned reads | 16,000 | 16,000 |
| Reads assigned to the known-absent entry | 324 | 0 |
| Assigned share to the known-absent entry | 2.025% | 0.000% |
| Known-present references receiving reads | 2/2 | 2/2 |

The run used Nextflow 24.04.4, Sylph 1.0.0 and CoverM 0.7.0 on Apple
Silicon with two requested CPUs per process. A separate timed run measured
0.34 additional task CPU seconds for the full arm, its checksum, and scoring.
This figure covers the generated fixture and excludes launcher overhead.

[Summary and per-reference counts](../../results/reference_comparison) ·
[CPU timings](../../results/reference_comparison/native_cpu.tsv)

From a local checkout with `nextflow`, `sylph`, `coverm` and `metauq` on PATH:

```bash
REPO="$(pwd)"
BENCHMARK_DIR="$(mktemp -d)"
cd "$BENCHMARK_DIR"
python3 "$REPO/benchmark/reference_comparison/make_fixture.py" fixture
sylph sketch -t 2 -c 5 -o fixture/fixture fixture/refs/*.fna
printf 'process.cpus = 2\n' > native.config
nextflow -c native.config run "$REPO/benchmark/reference_comparison/main.nf" \
  --fixture_dir fixture --outdir comparison_out -with-trace
```

## Archived Phase 0 replay

Replay the four simulated communities by scoring their previously generated
CoverM tables. This verifies the new report on larger existing catalogues.

```bash
python3 scripts/replay_reference_comparison.py . /tmp/phase0_replay.tsv
```

The unweighted mean share assigned to labeled absent references fell from
10.79% to 1.69%. Known-present reference detections across the four
communities fell from 100 to 93. The archived tables and the controlled
fixture cover assignments to known-absent references. Estimating errors
between two present taxa requires retained read assignments and read-level
truth. Independent cohorts are needed to estimate external performance.

[Per-community replay](../../results/reference_comparison/phase0_replay.tsv)

The budgeted policy can be replayed against the exhaustive arms:

```bash
python3 scripts/replay_reference_comparison.py . /tmp/phase0_replay.tsv \
  --review-limit 2 --review-output /tmp/phase0_budgeted_review.tsv
```

With a limit of two, the policy selected both communities where pruning
lost known-present reference detections. It deferred two other communities
where the counts also changed. This replay estimates selection behavior on
these four communities. It measures additional mapping jobs, and it cannot
estimate savings in CPU hours without timed runs on the same hardware.

[Budgeted replay](../../results/reference_comparison/phase0_budgeted_review.tsv)
