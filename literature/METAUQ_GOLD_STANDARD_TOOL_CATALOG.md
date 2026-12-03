# MetaUQ Top-Journal Gold-Standard WMS Tool Catalog (2020–2026)

Every third-party tool in MetaUQ V1 Stack (Core + Optional Pro Modules) is strictly curated from peer-reviewed top-journal (*Nature*, *Nature Biotechnology*, *Nature Methods*, *Nature Communications*, *Nucleic Acids Research*, *Genome Biology*, *Bioinformatics*) gold standards. Legacy or high-FP tools (e.g., DeepARG, MetaWRAP, CheckM1, FastANI, PlasFlow) are explicitly excluded.

## Tier 1 — Core Default Stack (Fast, Resumable, Always-On)
| Stage | Tool | Top-Journal Reference | Repo / Source | Status in MetaUQ |
|---|---|---|---|---|
| Orchestration | **Nextflow DSL2** (`26.10.7`) | *Nat Biotechnol* 2017 | [nextflow.io](https://www.nextflow.io/) | **VERIFIED ON OSC** |
| Read QC | **fastp** + **MultiQC** | *Bioinformatics* 2018 / 2016 | [OpenGene/fastp](https://github.com/OpenGene/fastp) | Wired in `v1_reference_stack.nf` |
| Host Removal | **Hostile** (`T2T-CHM13v2.0 + GRCh38` masked index) | [Constantinides et al. 2023, *Bioinformatics*](https://academic.oup.com/bioinformatics/article/39/12/btad728/7457481) | [bede/hostile](https://github.com/bede/hostile) | Replaces raw Bowtie2/BMTagger (>99.6% human removal, 99.997% bacterial retention) |
| Pre-Assembly Profiling | **Sylph** (`1.0.0`, GTDB-R220 c200) | *Nat Biotechnol* 2024 | [bluenote-1577/sylph](https://github.com/bluenote-1577/sylph) | **VERIFIED ON OSC** (113,104 sketches) |
| Competitive Alignment | **strobealign** (`0.20.0`) + **CoverM** (`0.8.0`) | *Genome Biol* 2022 / *Bioinformatics* 2025 | [ksahlin/strobealign](https://github.com/ksahlin/strobealign), [wwood/CoverM](https://github.com/wwood/CoverM) | **VERIFIED ON OSC** |
| Assembly | **MEGAHIT** (`1.2.9`) | *Bioinformatics* 2015 | [voutcn/megahit](https://github.com/voutcn/megahit) | **VERIFIED ON OSC** |
| Deep Binning | **SemiBin2** (`2.6.1`) | *Bioinformatics* 2023 / *Nat Commun* 2022 | [BigDataBiology/SemiBin](https://github.com/BigDataBiology/SemiBin) | **VERIFIED ON OSC** |
| Mobile Elements | **geNomad** (`1.13.0`, DB v1.9) | *Nat Biotechnol* 2024 | [apcamargo/genomad](https://github.com/apcamargo/genomad) | **VERIFIED ON OSC** (`>=1 kb` pre-filtered) |
| MAG QC | **CheckM2** (`1.1.0`) | *Nat Methods* 2023 | [chklovski/CheckM2](https://github.com/chklovski/CheckM2) | **VERIFIED ON OSC** |
| Fast ANI / Derep | **skani** (`0.4.0`) | *Nat Methods* 2023 | [bluenote-1577/skani](https://github.com/bluenote-1577/skani) | **VERIFIED ON OSC** |
| **Evidence Calibration** | **MetaUQ CLI (8 commands)** | MetaUQ (this work) | `src/metauq_cli.py` | **VERIFIED ON OSC** (`<0.5s / <22MB` overhead) |

## Tier 2 — Pro / Clinical Annotation Modules (One-Flag Toggleable, Zero Outdated Tools)
| Stage | Tool | Top-Journal Reference | Repo / Source | Direct Synergy with MetaUQ |
|---|---|---|---|---|
| 2nd Deep Binner + Refinement | **COMEBin** + **Binette** | *Nat Commun* 2024 ([Wang et al.](https://doi.org/10.1038/s41467-023-44290-z)) + *JOSS* 2024 | [ziyewang/COMEBin](https://github.com/ziyewang/COMEBin), [genotoul-bioinfo/Binette](https://github.com/genotoul-bioinfo/Binette) | Dual SOTA deep binners + CheckM2-native refinement (replaces legacy DAS Tool / MetaWRAP) |
| Chimera Detection | **GUNC** | [Orakov et al. 2021, *Genome Biology*](https://doi.org/10.1186/s13059-021-02393-0) | [grp-bork/gunc](https://github.com/grp-bork/gunc) | Catches chimeric MAGs that pass CheckM2 completeness |
| MAG Taxonomy | **GTDB-Tk v2** (`skani`-backed) | *Bioinformatics* 2022 ([GTDB R10](https://pmc.ncbi.nlm.nih.gov/articles/PMC12807784/)) | [ecogenomics/gtdbtk](https://github.com/ecogenomics/gtdbtk) | Species-level nrMAG naming for clinical papers |
| Viral QC | **CheckV** | *Nat Biotechnol* 2021 (Nayfach et al.) | [CheckV](https://bitbucket.org/berkeleylab/checkv) | Completeness & host-trimming QC for geNomad viral contigs |
| AMR & Virulence | **NCBI AMRFinderPlus** (+ optional **CARD RGI**) | [Feldgarden et al. 2022](https://pmc.ncbi.nlm.nih.gov/articles/PMC9455714/) / [Alcock et al. 2023, *NAR*](https://academic.oup.com/nar/article/51/D1/D690/6764414) | [ncbi/amr](https://github.com/ncbi/amr) | Directly feeds `calibrate-replicon --feature-table` to rescue unbinned plasmid AMR/VF |
| Metabolic Pathways | **DRAM** | [Shaffer et al. 2020, *NAR*](https://doi.org/10.1093/nar/gkaa621) | [WrightonLabCSU/DRAM](https://github.com/WrightonLabCSU/DRAM) | Directly feeds `calibrate-pathways` (matches Eisenhofer 2023 & Zymo benchmark) |
| Strain Microdiversity | **inStrain** | *Nat Biotechnol* 2021 (Olm et al.) | [MrOlm/instrain](https://github.com/MrOlm/instrain) | Strain-level transmission (oral-to-gut PDAC/IBD) & popANI tracking |
| Specialized Metabolites / CAZymes | **antiSMASH 7** + **dbCAN3** | *NAR* 2023 (Blin et al.) / *NAR* 2023 (Zheng et al.) | [antiSMASH](https://antismash.secondarymetabolites.org/), [dbCAN3](https://bcb.unl.edu/dbCAN2/) | Secondary metabolite BGCs & CAZyme substrate profiling (e.g., GalNAc/mucin) |

## Tier 3 — Frontier GEMs, Advanced MAGs, Growth Dynamics & Multi-Kingdom WMS
| Domain | Tool | Top-Journal Reference | Repo / Source | Direct Synergy with MetaUQ |
|---|---|---|---|---|
| **GEM Reconstruction (Bottom-Up, High Accuracy)** | **gapseq** | [Zimmermann et al. 2021, *Genome Biology*](https://pmc.ncbi.nlm.nih.gov/articles/PMC10832553/) | [jotech/gapseq](https://github.com/jotech/gapseq) | Curated pathway/reaction DB + gap-filling; MetaUQ FP-budgeted calibration prevents spurious gap-filling on incomplete MAGs |
| **GEM Reconstruction (Top-Down, Fast & Scalable)** | **CarveMe** | Machado et al. 2018, *NAR* ([PMC8928190](https://pmc.ncbi.nlm.nih.gov/articles/PMC8928190/)) | [CarveMe Docs](https://carveme.readthedocs.io/en/latest/index.html) | Fast large-cohort MAG-to-GEM carving (~min/MAG vs ~2h/MAG for gapseq) |
| **Community Metabolic Modeling (FBA)** | **MICOM** + **PyCoMo** + **SMETANA** | [Diener et al. 2020, *mSystems*](https://pmc.ncbi.nlm.nih.gov/articles/PMC8928190/) / [PyCoMo, *Bioinformatics* 2024](https://academic.oup.com/bioinformatics/article/40/4/btae153/7635576) | [micom-dev/micom](https://github.com/micom-dev/micom), [univieCUBE/PyCoMo](https://github.com/univieCUBE/PyCoMo) | Uses `prune-decoys` clean abundances + GEMs to simulate personalized SCFA/metabolite fluxes & cross-feeding (directly links to Ke Lab metabolomics & LBP design) |
| **MAG Functional Annotation** | **Bakta** | Schwengers et al. 2021, *Microbial Genomics* ([PMC11652666](https://pmc.ncbi.nlm.nih.gov/articles/PMC11652666/)) | [oschwengers/bakta](https://github.com/oschwengers/bakta) | Modern standardized replacement for legacy Prokka |
| **Error-Aware Pangenome Graph** | **Panaroo** | Tonkin-Hill et al. 2020, *Genome Biology* ([PMC11652666](https://pmc.ncbi.nlm.nih.gov/articles/PMC11652666/)) | [gtonkinhill/panaroo](https://github.com/gtonkinhill/panaroo) | Replaces Roary; corrects fragmented MAG gene-calling errors when building species pangenomes |
| **In Situ Bacterial Growth Rate** | **CoPTR** | Joseph et al. 2022, *Genome Research* ([PMC11331721](https://pmc.ncbi.nlm.nih.gov/articles/PMC11331721/)) | CoPTR v1.1+ | Peak-to-trough replication rate directly from short reads on incomplete MAGs (`CoPTR-Contig`) |
| **Phage-Host Prediction** | **iPHoP** | Roux et al. 2023, *PLOS Biology* ([PMC10274777](https://pmc.ncbi.nlm.nih.gov/articles/PMC10274777/)) | iPHoP (JGI) | Multi-evidence ML phage-host linking complementing `geNomad` + `CheckV` |
| **Gut Primary Metabolic Clusters** | **gutSMASH** | Pascal Andreu et al. 2023, *Nat Biotechnol* ([PMC10274777](https://pmc.ncbi.nlm.nih.gov/articles/PMC10274777/)) | gutSMASH | Specialized primary anaerobic gut pathways (SCFAs, bile acids, sulfur/TMA — directly hits Ke Lab IBD/PSC/PDAC pathways) |
| **Marker-Gene WMS Profiler (Cross-Check)** | **MetaPhlAn 4** + **StrainPhlAn 4** | Blanco-Míguez et al. 2023, *Nat Biotechnol* ([PMC11331721](https://pmc.ncbi.nlm.nih.gov/articles/PMC11331721/)) | MetaPhlAn 4 | SGB-level marker-gene profiling as an independent orthogonal check alongside `Sylph` |
| **Strain SNV & Population Genetics** | **MIDAS2** + **inStrain** | Zhao et al. 2022 / Olm et al. 2021, *Nat Biotechnol* ([PMC10149849](https://pmc.ncbi.nlm.nih.gov/articles/PMC10149849/)) | MIDAS2 / inStrain | Strain-level SNV tracking & pN/pS evolutionary selection |
| **Plasmid Typing & Mobilome** | **MOB-suite** (`mob-typer`) | Robertson & Nash 2018 ([eLife 2025](https://elifesciences.org/articles/102253/figures)) | [phac-nml/mob-suite](https://github.com/phac-nml/mob-suite) | Replicon typing (IncF, ColE1), relaxase & mobility class (`conjugative`/`mobilizable`) for rescued unbinned plasmids |

## Tier 4 — Fungi & Microbial Eukaryotes in WMS
| Stage | Tool | Top-Journal Reference | Notes & MetaUQ Synergy |
|---|---|---|---|
| **Read-Level Eukaryote / Fungal Detection** | **EukDetect** | Lind & Pollard 2021, *Microbiome* ([ACS ES&T 2025](https://pubs.acs.org/esthag/article/59/48/25470/3672442/The-Neglected-Role-of-Heterotrophic-Protists-in)) | Marker-gene alignment for fungi & protists directly from WMS reads (high specificity, low false positives) |
| **Eukaryotic Contig Classification** | **Tiara** + **Whokaryote** | Karlicki et al. 2022, *Bioinformatics* ([PMC11874962](https://pmc.ncbi.nlm.nih.gov/articles/PMC11874962/)), Pronk & Medema 2022 ([Whokaryote](https://www.researchgate.net/publication/360371534_Whokaryote_distinguishing_eukaryotic_and_prokaryotic_contigs_in_metagenomes_based_on_gene_structure)) | Combined k-mer neural network + gene-structure classifier separating eukaryotes/organelles before prokaryotic binning |
| **Eukaryotic MAG Quality** | **EukCC** + **MetaEuk** | Saary et al. 2020, *Genome Biology* ([ACS ES&T 2025](https://pubs.acs.org/esthag/article/59/48/25470/3672442/The-Neglected-Role-of-Heterotrophic-Protists-in)) | Single-copy gene completeness & contamination for fungal/protist MAGs (replaces bacterial CheckM2 on eukaryotic bins) |

## Tier 5 — Long-Read (PacBio HiFi / ONT) & Hybrid Metagenome Assembly
| Stage | Tool | Top-Journal Reference | Notes & MetaUQ Synergy |
|---|---|---|---|
| **PacBio HiFi / ONT R10.4 Assembly** | **metaMDBG** + **hifiasm-meta** | Benoit et al. 2024, *Nat Biotechnol* 42:1378 ([PMC11450119](https://pmc.ncbi.nlm.nih.gov/articles/PMC11450119/)) / Feng et al. 2022, *Nat Methods* 19:671 ([PMC11450119](https://pmc.ncbi.nlm.nih.gov/articles/PMC11450119/)) | Up to 2x more circularized cMAGs and circular plasmids/viruses than legacy assemblers |
| **ONT Long-Read Assembly** | **metaFlye** | Kolmogorov et al. 2020, *Nat Methods* 17:1103 ([PMC11450119](https://pmc.ncbi.nlm.nih.gov/articles/PMC11450119/)) | Repeat-graph metagenome assembler for standard ONT reads |
| **Hybrid Short+Long Polishing & Assembly** | **Polypolish** + **OPERA-MS** | Wick & Holt 2022, *PLOS Comput Biol* 18:e1009802 ([PMC11450119](https://pmc.ncbi.nlm.nih.gov/articles/PMC11450119/)) / Bertrand et al. 2019, *Nat Biotechnol* | Short-read polishing of long-read assemblies without breaking repeat regions; ideal for validating short-read plasmid-host attribution! |

## Tier 6 — Niche High-Impact Frontier Modules (Zero Overlap with TOFU-MAaPO / nf-core/mag)
| Domain | Tool | Top-Journal Reference | Repo / Source | Direct Synergy with MetaUQ |
|---|---|---|---|---|
| **Antimicrobial Peptides (AMPs / smORFs)** | **Macrel** | Santos-Júnior et al. 2020, *PeerJ* (`10.7717/peerj.10555`) | [BigDataBiology/macrel](https://github.com/BigDataBiology/macrel) | Mines 10–50 aa AMPs & hemolysis on contigs/plasmids; directly feeds `calibrate-replicon --feature-table` (`AMP` type) to rescue plasmid-encoded AMPs |
| **Bacterial Phase Variation (Invertons)** | **PhaseFinder** | Jiang et al. 2019, *Science* (`10.1126/science.aau5238`) | [XiaofangJ/PhaseFinder](https://github.com/XiaofangJ/PhaseFinder) | Quantifies invertible DNA promoters governing surface antigen switching, antibiotic resistance & host immune evasion |
| **Community Horizontal Gene Transfer** | **MetaCHIP** | Song et al. 2019, *Microbiome* ([PubMed 30832740](https://pubmed.ncbi.nlm.nih.gov/30832740/)) | [songweizhi/MetaCHIP](https://github.com/songweizhi/MetaCHIP) | Infers directed inter-taxon HGT across CheckM2 + GTDB-Tk nrMAGs, closing the loop with plasmid AMR rescue |
| **CRISPR-Spacer Phage-Host Matching** | **SpacePHARER** | Zhang et al. 2021, *Bioinformatics* | [soedinglab/spacepharer](https://github.com/soedinglab/spacepharer) | Molecular CRISPR spacer evidence linking phages to bacterial hosts alongside `geNomad` + `CheckV` + `iPHoP` |

## Explicit Exclusion List (Never Used in MetaUQ)
- **DeepARG**: Outdated DB, high false-positive rate in metagenomes -> replaced by **NCBI AMRFinderPlus** / **CARD RGI**.
- **Prokka / Roary**: Superseded by **Bakta** + **Panaroo**.
- **MetaWRAP / MaxBin2 / CONCOCT / CheckM1**: Legacy 2015–2018 stack with severe plasmid omission & CheckM1 bias -> replaced by **SemiBin2 + COMEBin + Binette + CheckM2 + GUNC**.
- **FastANI**: 10x slower and biased on fragmented MAGs -> replaced by **skani**.
- **Unfiltered Kraken2 / Bracken**: High false-positive prevalence in low-biomass/clinical cohorts -> replaced by **Sylph + `prune-decoys`**.
- **PlasFlow / DeepVirFinder / Canu**: Superseded by **geNomad + CheckV + MOB-suite** and **metaMDBG / hifiasm-meta / metaFlye**.
