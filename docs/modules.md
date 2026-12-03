# Module catalogue

See the [tutorial](tutorial.md) for the release's runtime requirements and the [verification matrix](../README.md#full-6-tier-architecture--verification-status) for test coverage.

| Tier | Domain | Tools Wired in `main.nf` | Toggle Flag / Preset |
| :---: | :--- | :--- | :--- |
| **Tier 1** | **Core WMS + MetaUQ Calibration** | `SRA-tools`, `FastQC`, `fastp`, `minimap2`/`Hostile`, `MultiQC`, `Sylph`, `CoverM`, `MEGAHIT` (single/grouped/coasm), `strobealign`, `SemiBin2`, `geNomad`, `CheckM2`, `skani` (95% ANI nrMAG), `metauq` (5-stage calibration + SHA-256 `verify-stage`) | Always on (`--tier core`) |
| **Tier 2** | **Clinical & Pro Microbiome** | `NCBI AMRFinderPlus 4.2`, `MOB-suite`, `COMEBin` + `Binette`, `GUNC`, `GTDB-Tk`, `DRAM`, `gutSMASH` + `dbCAN3`, `CheckV` + `iPHoP` | `--tier clinical` or `--enable_amr`, `--enable_mobsuite`, `--enable_bin_refine`, `--enable_gunc`, `--enable_gtdbtk`, `--enable_dram`, `--enable_bgc`, `--enable_virome_host` |
| **Tier 3** | **GEMs & Strain-Resolved WMS** | `CarveMe` / `gapseq` → `MICOM` community FBA, `Bakta` + `Panaroo`, `inStrain` + `CoPTR`, `MetaPhlAn 4` | `--tier gem_strain` or `--enable_gem`, `--enable_pangenome`, `--enable_strains`, `--enable_metaphlan4` |
| **Tier 4** | **Fungi & Microbial Eukaryotes** | `Tiara` (+ `EukDetect` / `EukCC`) | `--tier full` or `--enable_euk` |
| **Tier 5** | **Long-Read & Hybrid Assembly** | `metaFlye` (PacBio HiFi or ONT), with paired short-read evidence via `strobealign` and `samtools` | `--read_type hifi\|ont\|hybrid` |
| **Tier 6** | **Niche High-Impact Frontier** | `Macrel` (AMP mining + plasmid AMP rescue), `PhaseFinder` (DNA invertons), `MetaCHIP` (community HGT), `SpacePHARER` (CRISPR–phage host matching) | `--tier frontier` or `--enable_amp`, `--enable_invertons`, `--enable_hgt`, `--enable_spacepharer` |

### Why MetaUQ Goes Beyond Standard MAG Pipelines (e.g., TOFU-MAaPO, nf-core/mag)
- **Zero-Shot Pre-Assembly Forecasting**: Predicts sample-level assemblable MQ/HQ MAG count and `Assembly Readiness Grade (A/B/C/Skip-MAG)` before spending compute on assembly (`r = 0.9773` on 20 real PDAC patients).
- **Pre-Mapping Strain-Decoy Pruning**: Removes absent strain decoys prior to competitive mapping (`-84.3%` decoy read share, `-81.0%` abundance L1 error vs. CoverM default).
- **Replicon-Aware Binning-Cliff Rescue**: Explicitly audits chromosome vs. plasmid binning loss and rescues clinical AMR/VF genes (`83` unbinned plasmid AMR genes across `15/20` PDAC patients) and antimicrobial peptides (`Macrel` unbinned plasmid AMPs across `4/4` pilot patients) that standard MAG-only pipelines silently drop.
- **FP-Budgeted Pathway Calibration**: Achieves `1.10%` absent-module FPR (21.4× lower than prior completeness correction baselines) with tunable `0% / 1% / 5%` FP budgets.
- **Stage 3 Clinical Guardrails & ParSlet Export**: Automatically checks for subject leakage across multi-center cohorts and exports clean feature matrices ready for downstream ML/ParSlet validation.
