# Contributing to MetaVerity

## Set up a development checkout

Use Python 3.10 or newer. The GitHub test jobs use Python 3.11 and
Nextflow 24.04.4 with Java 17.

```bash
python3 -m venv .venv
source .venv/bin/activate
python -m pip install -e . pytest 'pandas<3' scikit-learn
python -m pytest -q tests
nextflow run . -profile test
```

For changes involving reference comparison, run the focused nextflow tests
with [nf-test](https://www.nf-test.com/).

```bash
nf-test test tests/reference_comparison.nf.test
```

The workflow entry point is `main.nf`. Nextflow processes and workflows live
in `nextflow/`, the CLI and audit logic in `src/`, and test fixtures in
`tests/fixtures/`. Reproduction scripts and result summaries live in
`benchmark/` and `results/`.

## Propose changes

Open a pull request with the behavior you changed and the command used to
verify it. Document the relevant profile, input, expected outputs and
database versions for workflow changes. Indicate when evidence comes from a
stub, a fixture or a real-data run. Keep inputs small and use public
accessions or synthetic fixtures for reproducible reports.

For bugs, use the [issue template](https://github.com/ETao0202/MetaUQ/issues/new/choose).
