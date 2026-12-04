# Reproduce a reference comparison

Generate a small synthetic fixture with two sampled references and a
third, absent reference in the catalogue. The workflow exercises the
production Sylph, CoverM and comparison processes. Truth enters during
scoring.

From a checkout with Nextflow, Sylph, CoverM and the installed MetaUQ CLI:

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

Open the TSV and JSON files under `comparison_out/v1_reference_comparison/`.
The per-reference table records mapping counts for both arms along with
candidate and truth status. Each task's resource and completion information
is available in the Nextflow trace.
