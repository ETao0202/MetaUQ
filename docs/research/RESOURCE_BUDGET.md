# MetaUQ Phase 0 Resource Budget (OSC Slurm)

> **Status:** Preliminary estimate pending live OSC quota, allocation, and smoke-test audit (Section 10 of Phase 0 protocol). No large-scale Slurm jobs will be submitted until the smoke test measures actual CPU-hours, peak RSS, and peak disk.

## Planned Phase 0 Compute Envelope (Gate 0A + Gate 0B)

| Stage | Scope | Estimated Node Request | Estimated CPU-h | Estimated Peak Disk (`/fs/scratch`) | Notes |
|---|---|---|---|---|---|
| 0. OSC & Smoke Test | 1 small synthetic community (5 genomes, 1M PE reads) | 8 cores, 32 GB RAM, 1h | < 10 | < 5 GB | Must run first to calibrate real resource consumption |
| 1. Reference Genomes | 30–60 complete human gut bacterial genomes (RefSeq GCF) + replicon annotations | Login/transfer or 2c job | < 2 | < 1 GB | Stored in persistent project dir |
| 2. Gate 0A Simulation | 6–12 independent simulated communities (`InSilicoSeq` / MAG-E style) | 16 cores, 32 GB RAM | 50–150 | 30–80 GB | 5–15M PE reads per community |
| 3. Assembly (`MEGAHIT`, `metaSPAdes`) | 6–12 communities × 2 assemblers | 16–32 cores, 64–128 GB RAM | 200–600 | 50–150 GB | Use `$TMPDIR` for sorting/temp files |
| 4. Binning & Refinement | `MetaBAT2`, `SemiBin2`, `COMEBin`/`TaxVAMB`, `Binette`/`DAS Tool`, `CheckM2`, `GUNC`, `Barrnap`, `tRNAscan-SE` | 16 cores, 64 GB RAM (+ optional 1 GPU for SemiBin2/TaxVAMB) | 200–500 (10–25 GPU-h) | 50–100 GB | Reuse lab-installed CheckM2/GUNC/GTDB databases |
| 5. Gate 0B Profiling | `Sylph`, `MetaPhlAn`, `Kraken2/Bracken` (optional), `CoverM`, expanded-ref mapping | 16 cores, 64 GB RAM | 100–250 | 30–60 GB | Across 4 reference regimes |
| 6. Modeling & Figures | `MetaRecBias` + `MetaReconcile` prototypes + Figures P1–P6 | 8–16 cores, 32 GB RAM | < 50 | < 10 GB | Pure Python/R |
| **Total Phase 0 Pilot** | **6–12 simulated communities** | — | **~600–1,600 CPU-h** | **~200–450 GB peak** | **Updated after smoke test** |
