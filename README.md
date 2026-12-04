# MetaUQ

[![Release](https://img.shields.io/github/v/release/ETao0202/MetaUQ)](https://github.com/ETao0202/MetaUQ/releases/latest)
[![CI](https://github.com/ETao0202/MetaUQ/actions/workflows/metauq_ci.yml/badge.svg?branch=main)](https://github.com/ETao0202/MetaUQ/actions/workflows/metauq_ci.yml)
[![MIT license](https://img.shields.io/badge/license-MIT-blue.svg)](LICENSE)

MetaUQ runs shotgun metagenomics workflows in Nextflow and records
sample-level evidence about where results changed. It can compare full and
pruned reference catalogues on the same reads, check cohort metadata before
downstream analysis, and record output checksums in an audit report.

## Quick start

From a new working directory, run the command for your container runtime.
The two-sample fixture needs Nextflow and a working container runtime. It needs
no clone, reference database or GitHub account.

**macOS or Linux with Docker**

```bash
nextflow run ETao0202/MetaUQ -r v1.1.0 -profile test,docker
```

**Linux or HPC with Apptainer**

```bash
nextflow run ETao0202/MetaUQ -r v1.1.0 -profile test,apptainer
```

Open `results_metauq_smoke/05_cohort_audit/metauq_report.html`. The
[tutorial](docs/tutorial.md) covers runtime setup and site-specific Slurm
configuration.

## Run an analysis

| Task | Entry point |
| --- | --- |
| Run the short-read core on local FASTQs or a public accession | [Prepare inputs, databases and references](docs/tutorial.md#2-prepare-the-core-databases-and-references) |
| Audit existing nf-core/mag assembly outputs or normalized tables | [Audit mode](docs/usage.md#4-audit-existing-nf-coremag-outputs) |
| Compare read assignments or restrict additional mapping to a budget | [Paired reference comparison](docs/usage.md#6-compare-full-and-pruned-references) |
| Add optional modules or use long-read assembly | [Module catalogue](docs/modules.md) |
| Locate reports, receipts and execution traces | [Output reference](docs/output.md) |

## Verification and benchmarks

The v1.1.0 acceptance used macOS Docker, Linux Docker and OSC Apptainer. It
includes a real paired-FASTQ core run and records which tasks completed,
reused cached outputs or ran only as stubs. The benchmark records also
include recall losses. Independent CAMI II and matched cross-pipeline
measurements are pending.

[Verification and evidence](docs/verification.md) ·
[Release assets](https://github.com/ETao0202/MetaUQ/releases/tag/v1.1.0) ·
[Changelog](CHANGELOG.md)

## Contributing

See the [contribution guide](CONTRIBUTING.md) for development and test
commands. For support, [report a reproducible issue](https://github.com/ETao0202/MetaUQ/issues/new/choose).
For research use, [cite the software release](CITATION.cff) and record the
revision, container and database versions used. MetaUQ is released under the
[MIT license](LICENSE).
