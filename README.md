# MetaVerity

**An input-driven, epistemically calibrated Nextflow DSL2 pipeline for shotgun metagenomics — from raw reads, assemblies, or pre-built MAGs to taxonomy, abundance, functional pathways, pangenomes, viromes, and community metabolic models.**

![MetaVerity workflow showing short-read profiling and MAG recovery, long-read assembly and binning, standalone inputs, and tools by analysis goal](docs/assets/metauq_workflow.svg)

[Download SVG](docs/assets/metauq_workflow.svg) · [Editable draw.io source](docs/assets/metauq_workflow.drawio) · [Tool catalogue](docs/modules.md) · [Auto mode guide](docs/auto.md) · [Manuscript](manuscript/MetaUQ_manuscript.md) · [Figures](manuscript/figures/)

[![Latest release](https://img.shields.io/github/v/release/ETao0202/MetaUQ)](https://github.com/ETao0202/MetaUQ/releases/latest)
[![CI](https://github.com/ETao0202/MetaUQ/actions/workflows/metauq_ci.yml/badge.svg?branch=main)](https://github.com/ETao0202/MetaUQ/actions/workflows/metauq_ci.yml)
[![MIT license](https://img.shields.io/badge/license-MIT-blue.svg)](LICENSE)

---

[Figures and legends](manuscript/figures/README.md) · [Six-page figure guide](manuscript/MetaUQ_figure_guide.pdf) · [Comparison audit](EXPERIMENT_AUDIT.md) · [Claim limits](CLAIMS_FROM_RESULTS.md)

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
export METAVERITY_DB_ROOT=/path/to/metauq-databases
# Optional: download databases automatically
bash scripts/metaverity_download_dbs.sh --db-dir "$METAVERITY_DB_ROOT" --tier full
# Optional: pre-pull container images for offline HPC clusters
bash scripts/metaverity_setup.sh --directory ./metauq_setup --bundle core --phase images --list
```
> Use `./scripts/metaverity doctor` to inspect database availability. The automatic launcher records missing optional data in `INDEX.md` and can continue independent steps. Check [read profiler requirements](docs/verification.md#read-profiler-databases) separately. A successful download or a completed workflow does not establish that every optional process ran.


### Step 3 — Run one command (shortest form)
```bash
# Permanently add `metaverity` to your shell PATH (one time):
./scripts/metaverity install-path

# Check environment, disk, GPU, Slurm, and auto-detected databases:
metaverity doctor

# Launch any input directly (`auto` and `OUTDIR` are both optional!):
metaverity <INPUT> [OUTDIR]

# Check sample/stage statuses in a compact terminal table (no HTML):
metaverity status <OUTDIR>
```
MetaVerity automatically discovers the input modality, scans `$METAVERITY_DB_ROOT` (or common local folders like `./databases`), detects CPU/RAM limits (writing `<OUTDIR>/.metauq/auto_resources.config`), writes `<OUTDIR>/plan.json`, switches to `local` inside an active Slurm allocation (or `slurm` outside), executes parallel branches, **automatically resumes** when re-run on the same `<OUTDIR>`, and outputs `<OUTDIR>/cohort_summary.tsv`, `cohort_index.json`, and plain-text `INDEX.md` (**no HTML reports**).

---

## 2. Copy-Paste Recipes for Every Input Type

| Starting input | Command |
|---|---|
| **Paired-end FASTQ folder** (`S01_R1.fastq.gz`, `S01_R2.fastq.gz`) | `./scripts/metaverity auto reads/ results/` |
| **Single-end FASTQ folder** | `./scripts/metaverity auto se_reads/ results/` |
| **PacBio HiFi reads** | `./scripts/metaverity auto hifi_reads/ results/ --read-type hifi` |
| **Oxford Nanopore (ONT) reads** | `./scripts/metaverity auto ont_reads/ results/ --read-type ont` |
| **Hybrid short + long reads** (same sample prefix or CSV) | `./scripts/metaverity auto hybrid_reads/ results/` |
| **Public SRA / ENA accession** (CSV column: `accession`) | `./scripts/metaverity auto samples_accession.csv results/` |
| **Existing assembly + matching BAM** | `./scripts/metaverity auto contigs.fa results/ --bam aligned.sorted.bam` |
| **Bare FASTA — external genome / MAG** | `./scripts/metaverity auto genome.fa results/ --input-role genome` |
| **Bare FASTA — unbinned assembly contigs** | `./scripts/metaverity auto contigs.fa results/ --input-role contigs` |
| **Pre-built MAG bins folder** (flat `*.fa` or `<root>/<sample>/*.fa`) | `./scripts/metaverity auto my_mags/ results/ --input-role bins` |
| **Third-party `nf-core/mag` / `metaWRAP` / `TOFU-MAaPO` directory** | `./scripts/metaverity auto third_party_out/ results/` |
| **Multi-sample / multi-library CSV** | `./scripts/metaverity auto samplesheet.csv results/ --hash-inputs` |
| **GPU-accelerated `COMEBin`** (CUDA node, `comebin:1.0.4` + `--nv`) | `./scripts/metaverity auto reads/ results/ --use-gpu` |
| **Custom Slurm cluster** (account/queue overrides) | `./scripts/metaverity auto reads/ results/ --executor slurm --site-config cluster.config` |
| **Preview `plan.json` without executing** | `./scripts/metaverity auto reads/ results/ --plan-only` |
| **Automatic breakpoint resume** | Re-run the exact same `./scripts/metaverity auto <INPUT> <OUTDIR>` command (no `--resume` flag needed) |

> **Ambiguity guard:** Passing a bare multi-contig FASTA without `--bam` or `--input-role` exits non-zero with explicit instructions so MetaVerity never silently misroutes contigs as a single genome (or vice versa).

### CSV samplesheet columns
Use any combination of:
`sample_id`, `library_id`, `parent_library_id`, `parent_library_ids`, `group_id`, `domain` (`auto` | `bacteria` | `archaea` | `eukaryote`), `read_type` (`hifi` | `ont`), `fastq_1`, `fastq_2`, `single_reads`, `long_reads`, `accession`, `contigs`, `bam`, `bins_dir`, `genome`, `viral_contigs`.

Example linked multi-library sheet: [`examples/auto/linked-inputs.csv`](examples/auto/linked-inputs.csv).

---

## 3. Start Directly from Step 2 / Pre-Built MAGs (`--from-step`)

If you already have assembled and QC'd MAGs, jump straight to downstream annotation, taxonomy, pathways, pangenomics, or GEM modeling — **no binning, CheckM2, or dereplication required** (even if `checkm2_db` is absent):

```bash
# Multi-sample subfolders (mags/PatientA/*.fa, mags/PatientB/*.fa) or flat MAG FASTAs:
./scripts/metaverity auto my_mags/ results/ --from-step step2 --domain bacteria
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
- `--host-index FILE.mmi` selects an explicit local minimap2 index for paired-read host removal
- `--analyses <list>` — `all`, `none`, or comma-separated subset of:
  `annotation`, `gem`, `community`, `virome`, `compare`, `taxonomy`, `chimera`, `euk_binning`, `forecast`, `pathways`, `strains`, `pangenome`, `singlem`, `humann`, `kraken2`, `audit`, `export`
- `--plugins <list>` — comma-separated subset of `cazy,eggnog,kofam` (or `none`)
- `--threads <N>` / `--max-memory-gb <G>`
- `--metaspades-only-assembler` explicitly skips read error correction for pre-corrected single assemblies. This option requires `--sr-assembler metaspades` and is recorded in `plan.json`.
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

## 5. Feature and tool matrix (39 registered steps)

The registry groups alternative tools and entry routes. See [which tools were compared](docs/comparison-coverage.md), [evidence for every step](docs/step-evidence.md) and [verification notes](docs/verification.md) for tested inputs and exclusions. For each sample, check `cohort_index.json` → `steps` and `stage_steps` for missing inputs, skipped steps and failed attempts. One successful tool can produce a stage result while a second tool lacks its database.

| Stage group | Tools included | External DB key | Status in `metaverity auto` |
|---|---|---|---|
| **QC & Fetch** | SRA Toolkit, FastQC, fastp, MultiQC (data only, no HTML), Chopper, Hostile / minimap2 | optional `host_index` | Available by input and configuration |
| **Read Profiling** | Sylph, MetaVerity Hurdle Forecaster | `sylph_db` | Available by input and configuration |
| **Optional Read Plugins** | Kraken2 | `kraken2_db` | Implemented & tested (`75 GB` standard DB) |
| | SingleM (+ `appraise`) | `singlem_db` | Paired and single-end reads with a local metapackage |
| | HUMAnN (`3.9`) | `humann_db` (`v201901_v31`) | Paired reads with compatible HUMAnN 3 data |
| **Assembly, Polishing & Mapping** | MEGAHIT, metaSPAdes, metaMDBG, Flye, hifiasm-meta, Myloasm, Racon, PyPOLCA, strobealign, minimap2, SAMtools | none | Available by input and configuration |
| **Binning, Reassembly & Refinement** | SemiBin2, MetaBAT2, VAMB, COMEBin (CPU / `--use-gpu`), QuickBin, LorBin, Binette, DAS Tool, REMAG (euk), SPAdes bin reassembly | `checkm2_db` (for Binette) | Available by input and configuration |
| **Quality, Derep & Taxonomy** | Tiara, CheckM2, GUNC, EukCC, skani, CoverM, GTDB-Tk (R220) | `checkm2_db`, `gunc_db`, `eukcc_db`, `gtdbtk_db` | Available by input and configuration |
| **Annotation & Pangenome** | Bakta, KofamScan, eggNOG-mapper, run_dbcan, MetaEuk, MetaVerity Pathway Calibrator (`tau=0.30`), Panaroo | `bakta_db`, `kofam_db`, `eggnog_db`, `dbcan_db` | Available by input and configuration |
| **Metabolic Modeling** | CarveMe (SBML GEM), MICOM (community FBA) | bundled `default_micom_medium.tsv` (or custom `micom_medium.tsv`) | Available by input and configuration |
| **Virome & Plasmids** | geNomad, CheckV, vRhyme, PHAMB (VAMB + geNomad) | `genomad_db`, `checkv_db` | Available by input and configuration |
| | iPHoP (host prediction) | `iphop_db` | Not verified in the current OSC checks |
| | Dedicated viral de novo assembler | — | Explicit `planned_gap` |
| **Provenance & Export** | `plan.json`, SHA-256 cache diff, 6-state `cohort_summary.tsv` / `cohort_index.json` / plain `INDEX.md`, `export_bundle`, `status`, `doctor`, `install-path` | none | Available by input and configuration |

The optional `strains` process writes a per-input `*_strain_status.tsv`. The pinned inStrain runtime on OSC lacks CoPTR. That runtime reports `missing_tool`. A separate installation of CoPTR 1.1.4 reports `unsupported_cli` because the legacy interface is incompatible. Neither state produces a CoPTR table. [Import an existing CoPTR CSV](docs/verification.md#optional-tools-and-external-coptr-estimates) to record external estimates separately. The [OSC numerical tests](docs/osc-verification.md#separate-tool-checks) cover the estimator and import, with no automatic sample-level result.

> Additional **10+ extended modules** wired in `nextflow/modules/pro_modules.nf` / `v1_reference_stack.nf` (not yet enabled by default in `metaverity auto`): `AMRFinderPlus`, `MOB-suite`, `SpacePHARER`, `Macrel`, `DRAM`, `MetaPhlAn 4`, `PhaseFinder`, `MetaCHIP` (HGT), `inStrain` / `CoPTR` (strains/growth), `gutSMASH` / `antiSMASH` (BGCs), and `EukDetect` (eukaryote taxonomy).

---

## 6. Six-State Result Index & Standalone CLI Subcommands

Every stage in `cohort_summary.tsv` and `INDEX.md` reports one of six explicit states (empty or placeholder outputs never pass as success):

`valid_product` · `measured_zero` · `valid_no_hit` · `missing_input` · `missing_database` · `failed`

### Standalone `metaverity` CLI commands
| Command | Purpose |
|---|---|
| `metaverity auto <input> <outdir>` | One-command discovery → `plan.json` → run/resume → `INDEX.md` |
| `metaverity index --outdir <dir>` | Rebuild `INDEX.md`, `cohort_index.json`, and `cohort_summary.tsv` |
| `metaverity plan` / `metaverity run` | Freeze and execute a validated `core` execution plan |
| `metaverity doctor` | Fast preflight check of tools, databases, and manifest |
| `metaverity make-samplesheet` | Pair FASTQs into a validated Nextflow CSV |
| `metaverity preflight-guard` | Validate sample/group schemas, denominators, DB versions, and splits |
| `metaverity ingest-nfcore-mag` | Convert `nf-core/mag` outputs into MetaVerity inputs |
| `metaverity verify-stage` | Verify stage output schema and emit SHA-256 receipt |
| `metaverity prune-decoys` | Prune absent decoy references using observable `Sylph` metrics |
| `metaverity forecast-recovery` | Predict pre-assembly KO recovery and blindspots |
| `metaverity calibrate-replicon` | Audit chromosome vs. plasmid binning collapse |
| `metaverity summarize-pathways` / `metaverity calibrate-pathways` | Aggregate KOs and apply FP-gated fullness calibration (`--tau 0.30`) |
| `metaverity compare-references` / `metaverity plan-reference-review` | Compare paired full vs. pruned `CoverM` profiles |
| `metaverity audit` / `metaverity audit-assemblies` / `metaverity inspect-recovery` | Cohort evidence ledger, assembly membership, and Slurm/Nextflow retry audit |
| `metaverity auto-tune` | Recommend assembler, habitat model, and binning strategy |
| `metaverity export` | Export merged abundance matrices, taxonomy, BIOM JSON, and R/Python loaders |

---

## 7. Quick Public Smoke Test (No Databases Needed)

```bash
nextflow run ETao0202/MetaUQ -r main -latest -profile test,docker
nextflow run ETao0202/MetaUQ -r main -latest -profile test,apptainer
```

Outputs `results_metauq_smoke/05_cohort_audit/cohort_evidence_summary.tsv`.

---

## 8. Known Boundaries & Honest Scope Notes

- [GitHub Actions](https://github.com/ETao0202/MetaUQ/actions) reports checks by commit. The automated tests include small real controls and simulated workflows. Neither covers every configuration.
- The [OSC verification report](docs/osc-verification.md) links the job records, per-step outcomes and untested routes. See [Verification](docs/verification.md) for database compatibility.
- The pinned HUMAnN 3.9 container requires matching ChocoPhlAn, UniRef and MetaPhlAn releases. All three are checked when the local MetaPhlAn directory is present.
- **`MICOM` solver & diet medium**: the open container ships `GLPK` (LP FBA). For strict dietary flux quantification, supply a complete `AGORA2` medium TSV via `micom_medium.tsv` (otherwise MetaVerity uses `assets/default_micom_medium.tsv` with `-1.0` trace background labeled `lp_fba_supplemented`).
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
