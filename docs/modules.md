# Module catalogue

The [tutorial](tutorial.md) covers installation and inputs. Use the
[verification record](verification.md) to see which paths have been exercised
with real inputs. The [workflow diagram](assets/metauq_architecture.svg)
illustrates the v1.1.0 layout.

| Selection | Workflow stages | Requirements |
| --- | --- | --- |
| `--tier core` | Ingestion, read QC, Sylph profiling, CoverM mapping, MEGAHIT, strobealign, SemiBin2, geNomad, CheckM2, skani and MetaUQ audit | [Core databases and reference FASTAs](tutorial.md#2-prepare-the-core-databases-and-references) |
| `--tier clinical` | Reference-backed annotation and quality modules, plus COMEBin and Binette | CheckM2, GUNC, GTDB-Tk, CheckV and iPHoP databases for their respective branches |
| `--tier gem_strain` | CarveMe and MICOM, Bakta and Panaroo, inStrain and MetaPhlAn | Bakta requires its database and a non-redundant MAG catalogue |
| `--enable_euk` | Tiara classification | Assembly contigs |
| `--read_type hifi\|ont\|hybrid` | Flye assembly with paired short reads for downstream evidence | A long-read file and both mate files for each sample. Stub coverage |
| `--tier frontier` | Optional research modules for additional annotation | Some paths require a custom runtime or prerequisite outputs |
| `--tier full` | Combines the clinical, metabolic and frontier presets and enables Tiara | Provide the inputs for the selected branches. The read type is set separately |

Optional processes are defined in
[`nextflow/modules/pro_modules.nf`](../nextflow/modules/pro_modules.nf).
The [workflow](../nextflow/workflows/v1_reference_stack.nf) defines their
activation and database requirements. For example, gapseq and CoPTR are
conditional on the selected runtime providing their executables, and the
PhaseFinder path needs a custom runtime. Use the resulting trace and
published outputs to confirm which stages ran.

## Frequently used parameters

| Parameter | Default | Purpose |
| --- | --- | --- |
| `--skip_qc`, `--skip_fastp`, `--skip_host_removal` | `false` | Control all read QC, trimming and host removal independently |
| `--fastp_q`, `--fastp_min_len`, `--save_clean_reads` | `20`, `50`, `false` | Trim at the given quality and minimum length, with optional FASTQ publishing |
| `--assembly_mode` | `single` | Group or co-assemble short-read inputs when appropriate |
| `--semibin_environment`, `--min_contig_len` | `human_gut`, `1000` | Set the SemiBin2 habitat model and minimum contig length in base pairs |
| `--derep_ani`, `--derep_af` | `95`, `50` | Set skani cluster ANI and aligned fraction in percent |
| `--mag_min_completeness`, `--mag_max_contamination` | `50`, `10` | Filter the non-redundant catalogue using CheckM2 percentages |
| `--coverm_min_covered_fraction` | `10` | Set the minimum covered genome percent for the non-redundant MAG abundance matrix |
| `--prune_min_ani`, `--prune_min_eff_cov` | `95.0`, `0.25` | Set production reference pruning thresholds |
| `--compare_references`, `--reference_review_limit` | `false`, `0` | Enable paired mapping or limit extra mapping to a set number of samples |

See [usage](usage.md) for examples and
[`nextflow_schema.json`](../nextflow_schema.json) for the parameter schema.
