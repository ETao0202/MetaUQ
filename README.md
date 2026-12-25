# MetaUQ

**An input-driven, epistemically calibrated Nextflow DSL2 pipeline for shotgun metagenomics — from raw reads, assemblies, or pre-built MAGs to taxonomy, abundance, functional pathways, pangenomes, viromes, and community metabolic models.**

![MetaUQ workflow showing short-read profiling and MAG recovery, long-read assembly and binning, standalone inputs, and tools by analysis goal](docs/assets/metauq_workflow.svg)

[Download SVG](docs/assets/metauq_workflow.svg) · [Editable draw.io source](docs/assets/metauq_workflow.drawio) · [Tool catalogue](docs/modules.md) · [Auto mode guide](docs/auto.md) · [Manuscript](manuscript/MetaUQ_manuscript.md) · [Figures](manuscript/figures/)

[![Latest release](https://img.shields.io/github/v/release/ETao0202/MetaUQ)](https://github.com/ETao0202/MetaUQ/releases/latest)
[![CI](https://github.com/ETao0202/MetaUQ/actions/workflows/metauq_ci.yml/badge.svg?branch=main)](https://github.com/ETao0202/MetaUQ/actions/workflows/metauq_ci.yml)
[![MIT license](https://img.shields.io/badge/license-MIT-blue.svg)](LICENSE)

---

## 1. Quick Start on Any New Server (3 Steps)

### Prerequisites
- **Linux** (tested on `16 CPU / 128 GiB RAM` standard nodes without manual config overrides)
- **Nextflow `24.04+` or `26.x`**
- **Python `3.10+`**
- **Container engine:** `apptainer`, `singularity`, or `docker` (auto-detected)
- **Disk space:** reserve **`~100 GB` temporary scratch** if running `GTDB-Tk` on hosts with `<192 GiB RAM` (`--scratch_dir` is enabled automatically)

### Step 1 — Clone & install the CLI
```bash
git clone https://github.com/ETao0202/MetaUQ.git
cd MetaUQ
python3 -m pip install -e .
```

### Step 2 — Prepare or point to databases
```bash
export METAUQ_DB_ROOT=/path/to/metauq-databases
# Optional: download databases automatically
bash scripts/metauq_download_dbs.sh --db-dir "$METAUQ_DB_ROOT" --tier full
# Optional: pre-pull container images for offline HPC clusters
bash scripts/metauq_setup.sh --directory ./metauq_setup --bundle core --phase images --list
```
> Missing optional databases **never crash the whole run**: MetaUQ skips only the affected steps and records `missing_database` in `INDEX.md` while every other ready branch completes. If `micom_medium.tsv` is absent, MetaUQ falls back to bundled `assets/default_micom_medium.tsv`.

### Step 3 — Run one command
```bash
./scripts/metauq auto <INPUT> <OUTDIR>
```
MetaUQ automatically discovers the input modality, scans `$METAUQ_DB_ROOT`, detects CPU/RAM limits (writing `<OUTDIR>/.metauq/auto_resources.config`), writes `<OUTDIR>/plan.json`, switches to `local` inside an active Slurm allocation (or `slurm` outside), executes parallel branches, **automatically resumes** when re-run on the same `<OUTDIR>`, and outputs `<OUTDIR>/INDEX.md`, `cohort_index.json`, and `cohort_summary.tsv`.

---

## 2. Copy-Paste Recipes for Every Input Type

| Starting input | Command |
|---|---|
| **Paired-end FASTQ folder** (`S01_R1.fastq.gz`, `S01_R2.fastq.gz`) | `./scripts/metauq auto reads/ results/` |
| **Single-end FASTQ folder** | `./scripts/metauq auto se_reads/ results/` |
| **PacBio HiFi reads** | `./scripts/metauq auto hifi_reads/ results/ --read-type hifi` |
| **Oxford Nanopore (ONT) reads** | `./scripts/metauq auto ont_reads/ results/ --read-type ont` |
| **Hybrid short + long reads** (same sample prefix or CSV) | `./scripts/metauq auto hybrid_reads/ results/` |
| **Public SRA / ENA accession** (CSV column: `accession`) | `./scripts/metauq auto samples_accession.csv results/` |
| **Existing assembly + matching BAM** | `./scripts/metauq auto contigs.fa results/ --bam aligned.sorted.bam` |
| **Bare FASTA — external genome / MAG** | `./scripts/metauq auto genome.fa results/ --input-role genome` |
| **Bare FASTA — unbinned assembly contigs** | `./scripts/metauq auto contigs.fa results/ --input-role contigs` |
| **Pre-built MAG bins folder** (flat `*.fa` or `<root>/<sample>/*.fa`) | `./scripts/metauq auto my_mags/ results/ --input-role bins` |
| **Third-party `nf-core/mag` / `metaWRAP` / `TOFU-MAaPO` directory** | `./scripts/metauq auto third_party_out/ results/` |
| **Multi-sample / multi-library CSV** | `./scripts/metauq auto samplesheet.csv results/ --hash-inputs` |
| **GPU-accelerated `COMEBin`** (CUDA node, `comebin:1.0.4` + `--nv`) | `./scripts/metauq auto reads/ results/ --use-gpu` |
| **Custom Slurm cluster** (account/queue overrides) | `./scripts/metauq auto reads/ results/ --executor slurm --site-config cluster.config` |
| **Preview `plan.json` without executing** | `./scripts/metauq auto reads/ results/ --plan-only` |
| **Automatic breakpoint resume** | Re-run the exact same `./scripts/metauq auto <INPUT> <OUTDIR>` command (no `--resume` flag needed) |

> **Ambiguity guard:** Passing a bare multi-contig FASTA without `--bam` or `--input-role` exits non-zero with explicit instructions so MetaUQ never silently misroutes contigs as a single genome (or vice versa).

### CSV samplesheet columns
Use any combination of:
`sample_id`, `library_id`, `parent_library_id`, `parent_library_ids`, `group_id`, `domain` (`auto` | `bacteria` | `archaea` | `eukaryote`), `read_type` (`hifi` | `ont`), `fastq_1`, `fastq_2`, `single_reads`, `long_reads`, `accession`, `contigs`, `bam`, `bins_dir`, `genome`, `viral_contigs`.

Example linked multi-library sheet: [`examples/auto/linked-inputs.csv`](examples/auto/linked-inputs.csv).

---

## 3. Start Directly from Step 2 / Pre-Built MAGs (`--from-step`)

If you already have assembled and QC'd MAGs, jump straight to downstream annotation, taxonomy, pathways, pangenomics, or GEM modeling — **no binning, CheckM2, or dereplication required** (even if `checkm2_db` is absent):

```bash
# Multi-sample subfolders (mags/PatientA/*.fa, mags/PatientB/*.fa) or flat MAG FASTAs:
./scripts/metauq auto my_mags/ results/ --from-step step2 --domain bacteria
```

| `--from-step` value | Skips CheckM2 & dRep? | Default analyses triggered |
|---|---|---|
| `auto` / `qc` / `assembly` / `binning` | No | Full workflow appropriate for the input |
| `quality` / `mag_qc` | No | Runs `CheckM2` / `EukCC` → `skani` derep → downstream |
| `taxonomy` | **Yes** | `taxonomy,chimera,annotation,pathways,pangenome,gem,audit,export` |
| `annotation` / `step2` | **Yes** | `annotation,pathways,pangenome,gem,taxonomy,chimera,audit,export` |
| `pathways` | **Yes** | `annotation,pathways,audit,export` |
| `pangenome` | **Yes** | `annotation,pangenome,audit,export` |
| `gem` | **Yes** | `gem,audit,export` (works with zero external DBs) |

You can also fine-tune manually with:
- `--skip-mag-qc` / `--skip-mag-derep`
- `--analyses <list>` — `all`, `none`, or comma-separated subset of:
  `annotation`, `gem`, `community`, `virome`, `compare`, `taxonomy`, `chimera`, `euk_binning`, `forecast`, `pathways`, `strains`, `pangenome`, `singlem`, `humann`, `kraken2`, `audit`, `export`
- `--plugins <list>` — comma-separated subset of `cazy,eggnog,kofam` (or `none`)
- `--threads <N>` / `--max-memory-gb <G>`
- `--sr-assembler megahit|metaspades` · `--bin-refiner binette|dastool` · `--assembly-mode single|grouped|coassembly`

---

## 4. Built-in Reliability Features (No Manual Config Required)

- **Host-clamped resource config (`auto_resources.config`)**: automatically caps concurrent `eggNOG-mapper` (`72 GiB`), `GTDB-Tk` (`maxForks=1`), `GUNC` (`maxForks=1`), `Bakta` (`24 GiB`), `KofamScan`/`dbCAN` (`24 GiB`), and `CarveMe` (`10 GiB`) to available Slurm/OS memory so `128 GiB` nodes do not OOM.
- **`GTDB-Tk` low-memory offloading**: hosts `<192 GiB` RAM automatically pass `--scratch_dir gtdbtk_scratch --pplacer_cpus 1`.
- **Process-local temp dirs**: `Bakta` (`--tmp-dir`) and `eggNOG-mapper` (`--temp_dir`) isolate scratch files inside the task workdir instead of filling node `/tmp` tmpfs.
- **`MICOM` fast LP solver**: mutates exchange bounds directly (avoiding Cobra's `O(N^2)` `com.medium` setter hang), maps `_e` → `_m` community IDs, runs parallel GLPK workers with `timeout=600`, and applies `-1.0` trace background supplementation on minimal media (`lp_fba_supplemented`, labeled honestly in `micom_status.tsv`).
- **Adaptive `Panaroo`**: switches to `-f 0.85` when `>40` cross-species MAGs are supplied and falls back cleanly on strict-trim errors.
- **ENA quantized-Phred `fastp` rescue**: automatically retries `-Q` when archive Phred scores (e.g., `qmax=10`) empty `-q 20` outputs.
- **`HUMAnN 4` SGB preflight check**: warns and cleanly skips `V1_HUMANN_PROFILE` if `humann_db/chocophlan` contains `HUMAnN 4` `SGB*_pangenome*.fna.gz` files incompatible with the bundled `humann:3.9` container.
- **Auto executor detection**: detects `SLURM_JOB_ID` and selects `local` inside active allocations instead of recursively calling `sbatch`.
- **`COMEBin` multi-threading & GPU toggle**: unblocks `OMP_NUM_THREADS=${task.cpus}` on CPU and switches to `eikematthias/comebin:1.0.4` with `--nv` when `--use-gpu` is passed.

---

## 5. Complete Feature & Tool Matrix (39 Registered Steps)

| Stage group | Tools included | External DB key | Status in `metauq auto` |
|---|---|---|---|
| **QC & Fetch** | SRA Toolkit, FastQC, fastp, MultiQC, Chopper, Hostile / minimap2 | optional `host_index` | Implemented & tested |
| **Read Profiling** | Sylph, MetaUQ Hurdle Forecaster | `sylph_db` | Implemented & tested |
| **Optional Read Plugins** | Kraken2 | `kraken2_db` | Implemented & tested (`75 GB` standard DB) |
| | SingleM (+ `appraise`) | `singlem_db` | Implemented (isolation tested; no OSC DB) |
| | HUMAnN (`3.9`) | `humann_db` (`v201901_v31`) | Implemented (HUMAnN 4 SGB auto-skipped) |
| **Assembly & Mapping** | MEGAHIT, metaSPAdes, metaMDBG, Flye, hifiasm-meta (+ PyPOLCA), strobealign, minimap2, SAMtools | none | Implemented & tested |
| **Binning & Refinement** | SemiBin2, MetaBAT2, VAMB, COMEBin (CPU / `--use-gpu`), QuickBin, Binette, DAS Tool, REMAG (euk) | `checkm2_db` (for Binette) | Implemented & tested |
| **Quality, Derep & Taxonomy** | Tiara, CheckM2, GUNC, EukCC, skani, CoverM, GTDB-Tk (R220) | `checkm2_db`, `gunc_db`, `eukcc_db`, `gtdbtk_db` | Implemented & tested |
| **Annotation & Pangenome** | Bakta, KofamScan, eggNOG-mapper, run_dbcan, MetaUQ Pathway Calibrator (`tau=0.30`), Panaroo | `bakta_db`, `kofam_db`, `eggnog_db`, `dbcan_db` | Implemented & tested |
| **Metabolic Modeling** | CarveMe (SBML GEM), MICOM (community FBA) | bundled `default_micom_medium.tsv` (or custom `micom_medium.tsv`) | Implemented & tested |
| **Virome & Plasmids** | geNomad, CheckV, vRhyme, PHAMB (VAMB + geNomad) | `genomad_db`, `checkv_db` | Implemented & tested |
| | iPHoP (host prediction) | `iphop_db` | Implemented (`v1_reference_stack`; no OSC DB) |
| | Dedicated viral de novo assembler | — | Explicit `planned_gap` |
| **Provenance & Export** | `plan.json`, SHA-256 cache diff, 6-state `INDEX.md` / `cohort_index.json` / `cohort_summary.tsv`, `export_bundle` | none | Implemented & tested |

> Additional tools wired in `nextflow/workflows/v1_reference_stack.nf` (not yet part of default `metauq auto`): `SpacePHARER`, `MOB-suite`, `AMRFinderPlus`, `Macrel`, `DRAM`, `MetaPhlAn 4`, `PhaseFinder`.

---

## 6. Six-State Result Index & Standalone CLI Subcommands

Every stage in `cohort_summary.tsv` and `INDEX.md` reports one of six explicit states (empty or placeholder outputs never pass as success):

`valid_product` · `measured_zero` · `valid_no_hit` · `missing_input` · `missing_database` · `failed`

### Standalone `metauq` CLI commands
| Command | Purpose |
|---|---|
| `metauq auto <input> <outdir>` | One-command discovery → `plan.json` → run/resume → `INDEX.md` |
| `metauq index --outdir <dir>` | Rebuild `INDEX.md`, `cohort_index.json`, and `cohort_summary.tsv` |
| `metauq plan` / `metauq run` | Freeze and execute a validated `core` execution plan |
| `metauq doctor` | Fast preflight check of tools, databases, and manifest |
| `metauq make-samplesheet` | Pair FASTQs into a validated Nextflow CSV |
| `metauq preflight-guard` | Validate sample/group schemas, denominators, DB versions, and splits |
| `metauq ingest-nfcore-mag` | Convert `nf-core/mag` outputs into MetaUQ inputs |
| `metauq verify-stage` | Verify stage output schema and emit SHA-256 receipt |
| `metauq prune-decoys` | Prune absent decoy references using observable `Sylph` metrics |
| `metauq forecast-recovery` | Predict pre-assembly KO recovery and blindspots |
| `metauq calibrate-replicon` | Audit chromosome vs. plasmid binning collapse |
| `metauq summarize-pathways` / `metauq calibrate-pathways` | Aggregate KOs and apply FP-gated fullness calibration (`--tau 0.30`) |
| `metauq compare-references` / `metauq plan-reference-review` | Compare paired full vs. pruned `CoverM` profiles |
| `metauq audit` / `metauq audit-assemblies` / `metauq inspect-recovery` | Cohort evidence ledger, assembly membership, and Slurm/Nextflow retry audit |
| `metauq auto-tune` | Recommend assembler, habitat model, and binning strategy |
| `metauq export` | Export merged abundance matrices, taxonomy, BIOM JSON, and R/Python loaders |

---

## 7. Quick Public Smoke Test (No Databases Needed)

```bash
nextflow run ETao0202/MetaUQ -r main -latest -profile test,docker
nextflow run ETao0202/MetaUQ -r main -latest -profile test,apptainer
```

Outputs `results_metauq_smoke/05_cohort_audit/cohort_evidence_summary.tsv`.

---

## 8. Known Boundaries & Honest Scope Notes

- **Fresh non-OSC cluster cold start**: lightweight Docker/Apptainer smoke runs pass on GitHub Actions (`5/5` CI + GHCR container verification), while full multi-omic real-DB execution has been verified on OSC Ascend (`16 CPU / 128 GiB` nodes and `A100` GPU).
- **Optional heavy DBs not hosted on OSC**: `singlem_db` (`~40 GB`) and `iphop_db` (`~100+ GB`) were tested for graceful isolation only.
- **`HUMAnN` DB version**: the bundled container is `humann:3.9` (requires ChocoPhlAn `v201901_v31`); `HUMAnN 4` SGB databases are auto-detected and cleanly skipped.
- **`MICOM` solver & diet medium**: the open container ships `GLPK` (LP FBA). For strict dietary flux quantification, supply a complete `AGORA2` medium TSV via `micom_medium.tsv` (otherwise MetaUQ uses `assets/default_micom_medium.tsv` with `-1.0` trace background labeled `lp_fba_supplemented`).
- **Virome gaps**: standalone viral de novo assembly (`virome_assembly`) and cross-sample vOTU dereplication are not yet bundled.

---

## Documentation
- [Auto mode & linking guide](docs/auto.md)
- [Command reference](docs/commands.md)
- [HPC setup guide](docs/hpc.md)
- [Installation guide](docs/installation.md)
- [Tool & module catalogue](docs/modules.md)
- [Output guide](docs/output.md)
- [Self-test guide](docs/self-test.md)
- [Tutorial](docs/tutorial.md)
- [Verification notes](docs/verification.md)
- [Benchmarks](benchmark/public_controls/README.md)
