# Verification

## Check the software on your machine

Run the [public fixture](tutorial.md#2-run-the-public-fixture) in a fresh
directory. The expected output is a TSV with two sample summaries and a
Nextflow trace listing nine successful tasks. The [self-test guide](self-test.md)
provides commands for this fixture and the other checks below.

| What was checked | Coverage |
| --- | --- |
| Public fixture | Docker on Linux and Apple Silicon, and Apptainer on OSC |
| Cluster submission | Generic Slurm configuration with site account and partition settings |
| Short-read core | A real public paired-FASTQ sample on Linux x86-64 |
| SRA input | A real public paired run through the fetch stage |
| Optional branches | Full-preset stub tests, with separate real tests for selected stages |
| Cross-workflow adapter | A small nf-core/mag-style directory exercised the audit input path |
| Standalone myloasm | Real Docker run through Nextflow with a synthetic HiFi community based on two reference segments. A separate public fixture runs in Docker and Apptainer CI |
| Standalone QuickBin | Real Docker run through Nextflow with a controlled two-genome assembly and matching BAM, plus a rejection test with a mismatched FASTA. A separate public fixture runs in Docker and Apptainer CI |
| Standalone EukCC | Container CLI and dependencies, Nextflow input validation and stub outputs, and a real Docker run that rejected malformed database metadata. A full database-backed quality estimate is pending |

See [CI](https://github.com/ETao0202/MetaUQ/actions) for checks per commit.
Use the [tool catalogue](modules.md) to choose optional branches relevant to
your study.

## Reproduce a controlled comparison

The [reference comparison example](../benchmark/reference_comparison/README.md)
generates a small fixture locally and exercises full and pruned mapping.
An independent reference-attribution benchmark is specified in the
[held-out protocol](../benchmark/independent_truth/PROTOCOL.md).
