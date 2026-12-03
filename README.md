# MetaUQ

**An Evidence-Calibrated, Dual-Track (Read-Resolved & Genome-Resolved) Metagenomics Framework**

> **Current Stage:** Phase 0 — Scientific Validation & Repository Initialization (Gate 0A / Gate 0B).  
> Production Nextflow DSL2 pipeline development is gated on empirical validation of the two candidate methodological cores (**MetaRecBias** and **MetaReconcile**).

## Overview

MetaUQ is designed as a comprehensive, modular shotgun metagenomics (WMS) platform covering both **read-resolved** and **genome-resolved** workflows across 14 standard functional modules and 6 candidate methodological modules (see [PROJECT_SCOPE.md](PROJECT_SCOPE.md)).

Rather than building a monolithic glue script, Phase 0 strictly tests whether two core methodological hypotheses hold on real assemblies, binnings, and ground-truth communities before committing to full v1.0 pipeline engineering:

1. **MetaRecBias** — Stage-resolved, replicon- and region-specific genome and functional recovery bias modeling (`Truth → Reads → Assembly → Binning → Refinement → Annotation`), explicitly separating Oracle, Reference-Assisted, and Reference-Free deployable models and accounting for unrecovered genomes.
2. **MetaReconcile** — Read–MAG evidence reconciliation under explicit abundance scales (`seq_rel_abund`, `ge_rel_abund`, `coverage_depth`), benchmarked directly against simple expanded-reference competitive mapping, read-splitting, and cross-fitted/independent-sample reference expansion.

## Phase 0 read-based recovery forecast

Run `python scripts/evaluate_read_based_ko_recovery.py .` with NumPy, pandas and scikit-learn. The benchmark predicts expected KO recall before assembly from saved Sylph profiles and scores the forecast against the pilot's KO repertoire truth. Each fold withholds both the test community and the target species. The results report separate coverage for complete, strain-incomplete and species-incomplete profiles. See [the GitHub audit and benchmark results](NOVELTY_AUDIT.md).

The [external benchmark report](reports/EXTERNAL_BENCHMARK.md) records the matched Zymo MAG module correction comparison and the separate Mori raw-read KO recall benchmark.

## Repository Layout

```text
MetaUQ/
├── README.md
├── PROJECT_SCOPE.md
├── SCIENTIFIC_HYPOTHESES.md
├── NOVELTY_AUDIT.md
├── DECISION_LOG.md
├── DATA_PROVENANCE.md
├── SOFTWARE_REGISTRY.tsv
├── DATABASE_REGISTRY.tsv
├── RESOURCE_BUDGET.md
├── EXPERIMENT_REGISTRY.tsv
├── literature/          # V1–V3 research reports and curated literature notes
├── src/                 # Prototype & core Python/R source code (metarecbias, metareconcile)
├── tests/               # Unit, mathematical invariant, and anti-leakage tests
├── workflows/           # Future Nextflow DSL2 modules (gated on Phase 0 Go)
├── scripts/             # OSC/Slurm job scripts, manifest builders, data prep
├── benchmark/           # Gate 0A & Gate 0B simulation and evaluation configs
├── results/             # Raw/processed outputs (truth tables, metrics, logs)
├── reports/             # Phase 0 execution reports (PHASE0_EXECUTION_REPORT.md)
└── figures/             # Preliminary figures (P1–P6) with source data & plotting code
```

## Phase 0 Execution Rules

- No production pipeline expansion until Gate 0A (MetaRecBias) and Gate 0B (MetaReconcile) pass quantitative Go criteria.
- All heavy compute runs on OSC compute nodes via Slurm (never on login nodes).
- Every tool run records input/output manifests, exact software version, exit code, wall-clock runtime, CPU-hours, peak RSS, peak disk, and full logs. All failures are preserved verbatim.
