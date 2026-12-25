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
| Standalone EukCC | Full database-backed `EukCC 2.3.1` run verified on OSC (`YeastR64`: `100.0%` completeness, `0.21%` contamination, *Saccharomycetaceae*, `quality = valid_product`) |
| `metaverity auto` full OSC matrix (`16 CPU / 128 GiB`, zero `--site-config`) | Verified fresh zero-cache runs on OSC Ascend (`9256473`, `9256474`, `9256593`, `9256594`, `9284467`): PE `9/9` `valid_product`, automatic flagless resume (`42 CACHED / 1 COMPLETED`), SE, HiFi, ONT, Hybrid (`PyPOLCA`), `contigs+bam`, bare FASTA ambiguity guard (`exit 1`), third-party `nf-core/mag` import, missing-DB isolation (`gtdbtk_db`/`bakta_db`, `singlem_db`), `HUMAnN 4` SGB preflight skip, all `--from-step` profiles (`step2`, `taxonomy`, `pathways`, `pangenome`, `gem`, `quality`), `Kraken2` (`75 GB` standard DB), `COMEBin 1.0.4` A100 `--use-gpu`, and bundled `default_micom_medium.tsv` |
| Online ENA accession fetch | `V1_SRA_FETCH (ERR2027889)` verified live on OSC compute node (`9261158`), chaining into `FastQC` → `fastp` → `MEGAHIT` → `Sylph` (2h walltime ended during large assembly) |
| Clinical PDAC-16 end-to-end | `10_pdac_16_cohort` (`9240119` finished in `11m31s` resume): `16/16` samples `9/9` `valid_product`, `162` nrMAGs, `17,544` Panaroo clusters, `8,159` geNomad viruses (`235` CheckV MQ+), `4,590` plasmids, and `16/16` MICOM LP models |

See [CI](https://github.com/ETao0202/MetaUQ/actions) for checks per commit.
Use the [tool catalogue](modules.md) to choose optional branches relevant to
your study.

## Reproduce a controlled comparison

The [reference comparison example](../benchmark/reference_comparison/README.md)
generates a small fixture locally and exercises full and pruned mapping.
An independent reference-attribution benchmark is specified in the
[held-out protocol](../benchmark/independent_truth/PROTOCOL.md).
