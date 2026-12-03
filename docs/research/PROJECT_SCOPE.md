# MetaUQ Project Scope (Frozen V3 Architecture)

## 1. Product Positioning

MetaUQ is an evidence-calibrated shotgun metagenomics (WMS) platform with **two equal first-class tracks**:
1. **Read-Resolved Metagenomics**
2. **Genome-Resolved Metagenomics**

Supported execution modes (`--mode`): `rapid`, `read`, `genome`, `hybrid`, `adaptive`, `clinical`, `full`, `custom`.  
Supported entry points (`--input_type`): `fastq`, `sra`, `contigs`, `bins`, `mags`, `references`, `tax_table`, `func_table`.

## 2. Frozen 14 Standard Functional Modules

| # | Module | Core Scope |
|---|---|---|
| 01 | Data Management | SRA/ENA download, FASTQ validation, schema-checked metadata, Database Manager (versioning, checksums, caching) |
| 02 | Preprocessing | Read QC (`fastp`), host removal (T2T-CHM13v2.0 + GRCh38), cross-sample contamination audit (`CroCoDeEL`) |
| 03 | Taxonomic Profiling | Bacteria, Archaea (`Sylph`, `SingleM`, `MetaPhlAn 4`, `Kraken2/Bracken`), Fungi & Microeukaryotes (`EukDetect`, `Tiara`/`EukRep`) |
| 04 | Functional Profiling | Read-based gene/KO/pathway (`HUMAnN 4`, gene catalogs) & read-based ARG (`ARGs-OAP`/`ShortBRED`) |
| 05 | Assembly | Short-read (`MEGAHIT`, `metaSPAdes`), Long-read (`metaMDBG`, `metaFlye`), Hybrid, Co-assembly, Targeted assembly, `MetaQUAST`/`DeepMM` |
| 06 | Binning | Traditional (`MetaBAT2`), Deep-learning (`SemiBin2`, `COMEBin`, `GenomeFace`), Taxonomy-aware (`TaxVAMB`), Single/Multi-sample & Ensemble |
| 07 | MAG Processing | Refinement (`Binette`, `MAGScoT`/`DAS Tool`, `BinSPreader`), purification (`GUNC`, `Deepurify`, `COBRA`, reassembly), `CheckM2` + MIMAG (`Barrnap`, `tRNAscan-SE`), dereplication (`dRep`/`Galah`), `GTDB-Tk`, `CoverM`, genome/gene catalogs |
| 08 | Comparative Genomics | Pangenome (`Panaroo`/`PPanGGOLiN`), phylogeny (`IQ-TREE`/`FastTree`), core/accessory genome analysis |
| 09 | Strain Analysis | SNV/microdiversity (`inStrain`, `StrainPhlAn 4`), longitudinal tracking, replication rate (`iRep`/`CoPTR`) |
| 10 | Virome & Mobilome | Virus/plasmid (`geNomad`, `CheckV`), phage-host (`iPHoP`, CRISPR spacer), `MOB-suite`, `CRISPRCasTyper`, `DefenseFinder`/`PADLOC`, MGE (`IntegronFinder`/`MobileElementFinder`), HGT (`MetaCHIP`) |
| 11 | Functional Discovery | KO/COG/CAZy (`Pyrodigal`, `eggNOG-mapper`, `dbCAN`), ARG/VF (`AMRFinderPlus`, `RGI`) + genomic context, BGC (`antiSMASH`/`GECCO`), AMP (`Macrel`) |
| 12 | Statistical Analysis | Alpha/Beta diversity, ordination, PERMANOVA, DA (`MaAsLin 3`, `ANCOM-BC2`, `ALDEx2`, `LinDA`), prevalence vs. positive abundance, batch (`MMUPHin`), cross-study meta-analysis, longitudinal models, leakage-proof ML (`SIAMCAT`, LOSO) |
| 13 | Microbial Ecology | Association networks (`SPRING`, `SPIEC-EASI`), GEMs (`CarveMe`, `MICOM`), community dynamics (`cNODE`, gLV), source tracking (`FEAST`) |
| 14 | Reporting & Visualization | Interactive HTML, `MultiQC`, publication figures (SVG/PDF/PNG), standardized exports (TSV, Parquet, BIOM, FASTA, GFF), full FAIR provenance |

## 3. Six Candidate Original Methodological Modules

*(Subject to empirical validation before promotion to v1.0 methodological claims)*

1. **MetaRecBias** *(Phase 0 Priority #1)* — Stage-resolved, replicon- and region-specific genome & functional recovery bias modeling.
2. **MetaReconcile** *(Phase 0 Priority #2)* — Scale-explicit Read–MAG evidence reconciliation and multi-cause conflict attribution.
3. **MetaLOD** — Sample- and taxon-specific LoB/LoD/LoQ and 4-state evidence classification.
4. **MetaBinUQ** — Calibrated contig-to-bin assignment probabilities with 5-state abstention.
5. **MetaStats** — Measurement- and censoring-aware downstream statistical inference (no double-counting, MNAR sensitivity).
6. **MetaAdaptive** — Evidence-driven workflow routing (conditional on Pareto dominance over static rules).

## 4. Phased Release Roadmap (V1.0 / V2.0 / V3.0)

| Capability | V1.0 (Paper Release) | V2.0 (Extended) | V3.0 (Full Ecosystem) |
|---|---|---|---|
| Full Read-based & Assembly/Binning/MAG/Catalog/Functional | Yes | Yes | Yes |
| MetaRecBias & MetaReconcile | After Gate 0 Go | Yes | Yes |
| Core Stats, Visualization, Virus/Plasmid | Yes | Yes | Yes |
| Multi-kingdom (Fungi/Euk) | Basic | Yes | Yes |
| CRISPR/Defense, AMP/BGC, Metabolic Modeling | Optional | Yes | Yes |
| Adaptive Workflow | Conditional | Yes | Yes |
| Advanced HGT / Longitudinal Strain Tracking | — | Yes | Yes |
| GUI / Web Platform | — | Optional | Yes |
| Multi-omics Integration & LLM Agent Interface | — | — | Yes / Optional |

## 5. Phase 0 Gate Policy

Full Nextflow DSL2 engineering is **frozen** until Gate 0A (MetaRecBias) and Gate 0B (MetaReconcile) complete on real simulated ground-truth assemblies and pass quantitative Go criteria.
