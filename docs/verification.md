# Verification and benchmark evidence

## Release acceptance

The [v1.1.0 acceptance record](https://github.com/ETao0202/MetaUQ/releases/download/v1.1.0/release-acceptance.md)
identifies the source revision, container digest, public accessions and test
scope. The [release assets](https://github.com/ETao0202/MetaUQ/releases/tag/v1.1.0)
include task traces, a reference catalogue, a Sylph sketch and SHA-256 checksums.

| Evidence | Observed in v1.1.0 |
| --- | --- |
| Public fixture audit | Nine tasks and a report on Linux Docker, Apple Silicon Docker and OSC Apptainer |
| Slurm and Singularity profiles | Site-configured Slurm submitted nine fixture tasks. The Singularity profile ran through OSC's Apptainer compatibility command |
| Real short-read core | Public Mori sample `DRR466876` reached `SUCCESS`. The resumed trace lists 29 tasks, with 7 newly completed and 22 cached. CheckM2 reported 23 bins |
| Public SRA input | The standalone fetch stage downloaded paired `DRR032968` with 47,790 records in each mate |
| Advanced paths | Probes verified 38 container entry points. The full-tier stub exercised 95 tasks across 48 process definitions. Selected optional paths have real-data evidence |
| Cross-workflow adapter | A test with an nf-core/mag-style directory checked ingestion and audit output |

The [GitHub Actions runs](https://github.com/ETao0202/MetaUQ/actions) record the
checks for each commit. WSL2, standalone SingularityCE and non-Slurm schedulers
are outside the release acceptance matrix. See the [module catalogue](modules.md)
for optional runtime requirements.

## Scientific validation

| Experiment | Result and scope |
| --- | --- |
| [Controlled reference comparison](../benchmark/reference_comparison/README.md#controlled-mapping-run) | In a random-DNA fixture, 324 assignments to an absent reference fell to zero. Both present references were detected and 16,000 reads were assigned in each arm |
| [Archived reference comparison](../benchmark/reference_comparison/README.md#archived-phase-0-replay) | Across four communities, mean absent-reference assignment share fell from 10.79% to 1.69%. Present-reference detections fell from 100 to 93 |
| [Held-out CAMI II protocol](../benchmark/independent_truth/PROTOCOL.md) | Pending external runs. The three arms are the full catalogue, simple Sylph pruning and MetaUQ pruning. The protocol specifies paired accuracy and resource measurements |
| [Prior functional-recovery experiments](../reports/EXTERNAL_BENCHMARK.md) | Separate Zymo and Mori experiments report the original metrics and the cases where baseline methods performed better |

For automation and fault-recovery experiments, use the
[core acceptance records](../results/core_pipeline_acceptance_v110/). The
[archived v1.1.0 README](https://github.com/ETao0202/MetaUQ/blob/v1.1.0/README.md#verified-evidence--benchmark-highlights)
gives pointers to the earlier cohort and fault-injection results.

## Related workflows

[nf-core/mag](https://github.com/nf-core/mag) documents metagenome assembly,
binning and group-wise co-assembly. [TOFU-MAaPO](https://www.nature.com/articles/s41467-026-74033-9)
reports large-scale SRA processing and runtime comparisons. MetaUQ's paired
reference runs quantify how catalogue changes affect read assignment.
A matched run on shared inputs is needed to compare accuracy or resource use
across workflows.
