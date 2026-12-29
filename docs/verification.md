# Verification

See the [December 2026 OSC report](osc-verification.md) for the latest indexed checks, retries, public controls and coverage limits.

## Reading the evidence

See the [software comparison audit](comparison-coverage.md) for differences between the five-pipeline benchmark, independent control fixtures and individual tool evidence. The [step table](step-evidence.md) identifies cached and unobserved alternatives.

Each OSC run exercises a specified input, configuration and set of resources.
A successful process may legitimately produce zero hits. A skipped database,
a planned gap, a cached task and a new product have different meanings.
Inspect the individual entries in `cohort_index.json` and the task trace before
interpreting a group in `cohort_summary.tsv`. For automated checks use the
[Actions page](https://github.com/ETao0202/MetaUQ/actions) for the relevant commit.
Branch pushes test the revision-specific image. Promoting a verified image to
release tags requires a tag matching `v<VERSION>` or a manual publish run on `main`.

### Optional tools and external CoPTR estimates

Use `metaverity status OUTDIR` to check inStrain and CoPTR separately for every
input. The summary marks a stage as `PART` when a reported product coexists with
a missing input, missing database or planned gap. The underlying status codes
remain in `cohort_summary.tsv`. A preview is marked as plan-only and ignores
previous workflow outputs. The detailed records appear in `optional_tools.tsv`,
`INDEX.md` and the per-input `optional_tools` field of `cohort_index.json`.

To attach a previously exported CoPTR 1.1.4 estimate matrix to a result directory
with a `plan.json`, use either the installed command or the repository wrapper.

```sh
metaverity index --outdir OUTDIR --coptr-csv estimates.csv
./scripts/metaverity index OUTDIR --coptr-csv estimates.csv
```

The first CSV field must be `log2(PTR):genome_id/sample_id`. Every remaining
column must match exactly one plan input or one unique sample identifier.
Only finite decimal literals with ASCII digits are accepted. A sign, a decimal
point and a base-ten exponent are optional. Digit separators and Unicode digits
are rejected, as are duplicate columns, duplicate row identifiers, ambiguous
matches and infinities. Blank cells, `NA` and `NaN` indicate missing values. Zero is a
valid number. An input with no finite values receives `no_estimates`.

Imports write separate `*_coptr_import.tsv` tables and JSON receipts with
checksums. Reindexing checks the table checksum, identifiers, numeric fields and row count.
Reimporting the same source is safe. Conflicting imports are refused.
`CoPTR_import=imported` records an external result. It does not clear a
`missing_tool` or `unsupported_cli` state in the native workflow or add to
the count of verified pipeline steps.

## Read profiler databases

| Resource | Layout under `METAVERITY_DB_ROOT` | Compatibility |
| --- | --- | --- |
| [SingleM](https://wwood.github.io/singlem/tools/data) | `singlem_db/CONTENTS.json` | The [S5.4.0 archive](https://zenodo.org/records/15232972) contains a wrapper manifest. The actual metapackage is in `payload_directory`. Auto discovery handles both this layout and a direct path. |
| [ChocoPhlAn](https://huttenhower.sph.harvard.edu/humann_data/chocophlan/full_chocophlan.v201901_v31.tar.gz) | `humann_db/chocophlan/*v201901_v31.ffn.gz` | HUMAnN 3.9 rejects HUMAnN 4 SGB files. |
| [UniRef90](https://huttenhower.sph.harvard.edu/humann_data/uniprot/uniref_annotated/uniref90_annotated_v201901b_full.tar.gz) | `humann_db/uniref/uniref90_201901b_full.dmnd` | Use the HUMAnN 3 DIAMOND release. |
| [MetaPhlAn metadata](https://cmprod1.cibio.unitn.it/biobakery4/metaphlan_databases/mpa_vJun23_CHOCOPhlAnSGB_202403.tar) and [Bowtie 2 index](https://cmprod1.cibio.unitn.it/biobakery4/metaphlan_databases/bowtie2_indexes/mpa_vJun23_CHOCOPhlAnSGB_202403_bt2.tar) | `humann_db/metaphlan/` | Supply exactly one `mpa_vJun23_CHOCOPhlAnSGB_202403.pkl` with all six matching decompressed index parts for offline use. The local directory is optional for sites managing MetaPhlAn separately. |
| Kraken2 | `kraken2_db/` | Requires the database files including `hash.k2d`, `opts.k2d` and `taxo.k2d`. |

The automatic launcher picks up an existing database root. HUMAnN and Kraken2
are separate optional resources. Use paired reads for these two profilers.
SingleM accepts both paired and single-end inputs. Its appraisal additionally
needs a nonempty catalogue. The profiler and appraisal are distinct checks.
A legacy vOct22 index can run MetaPhlAn yet produce a profile rejected by the
pinned HUMAnN version. Keep databases from other releases in separate roots.

## Check the software on your machine

Run the [public fixture](tutorial.md#2-run-the-public-fixture) in a fresh
directory. The expected output is a TSV with two sample summaries and a
Nextflow trace listing nine successful tasks. The [self-test guide](self-test.md)
provides commands for this fixture and the other checks below.

The following observations are historical. They apply to the specified runs.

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
| `metaverity auto` earlier OSC checks (`16 CPU / 128 GiB`, zero `--site-config`) | Verified fresh zero-cache runs on OSC Ascend (`9256473`, `9256474`, `9256593`, `9256594`, `9284467`): PE `9/9` `valid_product`, automatic flagless resume (`42 CACHED / 1 COMPLETED`), SE, HiFi, ONT, Hybrid (`PyPOLCA`), `contigs+bam`, bare FASTA ambiguity guard (nonzero exit), third-party `nf-core/mag` import, missing-DB isolation (`gtdbtk_db`/`bakta_db`, `singlem_db`), `HUMAnN 4` SGB preflight skip, selected `--from-step` profiles (`step2`, `taxonomy`, `pathways`, `pangenome`, `gem`, `quality`), `Kraken2` (`75 GB` standard DB), A100 device probe and a contigs+BAM QuickBin run (no COMEBin task), and bundled `default_micom_medium.tsv` |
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
