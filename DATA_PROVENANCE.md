# MetaUQ Data Provenance (Phase 0)

## 1. Gate 0A & Gate 0B Reference Genomes (Verified via NCBI Datasets v2 API)

- **Source:** NCBI RefSeq Complete Genomes (`filters.assembly_level=complete_genome`, `filters.assembly_source=refseq`), queried on `2026-11-30`.
- **Manifests:**
  - `benchmark/reference_genome_manifest.tsv` — Verified `GCF_*` assembly accessions, organism/strain names, TaxIDs, Gram/Domain classification, selection tags, genome lengths, GC%, chromosome/plasmid counts, and RefSeq release dates.
  - `benchmark/reference_replicon_manifest.tsv` — Exact replicon-level RefSeq accessions (`NC_*` / `NZ_*`), replicon types (`chromosome` vs `plasmid`), molecule names, lengths, and GC%.
- **Download Method (OSC Compute/Transfer Node):** Official NCBI `datasets download genome accession --inputfile ... --include genome,gff3,cds,protein,seq-report` (or direct RefSeq FTP URLs resolved from `assembly_summary_refseq.txt`), with SHA256 checksum verification written to `results/checksums/reference_genomes.sha256`.

## 2. Simulated Communities (Gate 0A & Gate 0B)

- **Design File:** `benchmark/pilot_community_design.tsv` (10 independent simulated gut communities covering low/medium/high depth, single-strain vs closely related multi-strain mixes, uniform vs staggered log-normal abundance, and high/low plasmid & MGE load).
- **Simulator:** The current OSC scripts use `InSilicoSeq 2.0.1` with the built-in HiSeq model and fixed community seeds. The installed model uses 126 bp reads. The abundance manifest calculates expected depth as planned pairs × 2 × 126 × sequence relative abundance / assembly length. Realized coverage requires read-level evidence.
- **Anti-Leakage Partitioning:** All communities are generated with distinct RNG seeds and explicitly tagged with `community_id`, `species_cluster`, `clade`, `genome_accession`, and `gene_family` for Leave-One-Genome-Out, Leave-One-Species-Out, Leave-One-Clade-Out, and Leave-One-Community-Out splits.

## 3. Public Validation Datasets (Deferred Until Post-Gate-0 Go)

No large-scale clinical FASTQ cohorts (e.g., CRC 6-cohort ENA sets, HMP2 IBDMDB, Treichel 2026 Mock-stag-24/70, CAMI II) will be downloaded until Gate 0A and Gate 0B pass on the 6–12 simulated complete-genome pilot communities.

## 4. Small External Mock Benchmarks

- The Mori mock uses versioned references from Table S1. `benchmark/external_mori_references.tsv` records assembly accession, strain, assembly level, published sequence length and species aliases for training exclusion. `benchmark/external_mori_runs.tsv` records the two paired HiSeq runs and the ENA FASTQ MD5 values. The OSC reference job verifies the sequence lengths and records SHA256 checksums over the retained sequences and annotation inputs in scratch. [Study and supplement](https://pmc.ncbi.nlm.nih.gov/articles/PMC10229288/)
- The Zymo module benchmark uses DRAM and CheckM tables from `anttonalberdi/completeness_function_bias` at commit `22966c3867c8172646d29b1e6724bbfa638886b0`. [Pinned source tables](https://github.com/anttonalberdi/completeness_function_bias/tree/22966c3867c8172646d29b1e6724bbfa638886b0/data)
