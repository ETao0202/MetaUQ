# MetaVerity Figures — CNS Reference Gallery Blueprints & Reusable Prompts

All references, DOIs, palettes, and structural layouts below were retrieved directly from [`daydayup-xq/cns-paper-figure-gallery`](https://github.com/daydayup-xq/cns-paper-figure-gallery) (`api/v1/curated.json`, `data/figures.json`, and `data/result_figures.json`) and inspected visually at high resolution before redesigning `scripts/make_paper_figures.py` (`Fig1`–`Fig6`).

## 1. Unified MetaVerity Palette (Nature / Cell Genomics Derived)

| Role | Hex | Origin | Usage |
|---|---|---|---|
| Deep Navy | `#294D76` | *Nature* 2025 (`PMC12727508`, curated colorblind-safe) | Primary structural headers, Chromosome bars, Spain cohort |
| Steel Blue | `#3E70A6` | *Nature* 2026 GPN-Star Fig. 2 (`PMC13736532`) | Taxonomy bus, `metaWRAP`, CTR group |
| Sky Blue | `#7BAFCD` | *Nature* 2025 (`PMC11711098`, curated colorblind-safe) | Soft accents, data-progression tiles |
| Teal / Forest | `#2B8A78` | *Cell Genomics* 2026 MOSHPIT Fig. 1 (`PMC13689502`) | `MetaVerity`, `valid_product`, recovered MAGs, GUNC pass |
| Warm Amber | `#D99A2B` | *Nature* 2026 GPN-Star / MOSHPIT functional bus | Function/GEM/virome bus, `TOFU-MAaPO`, Germany cohort, `measured_zero` |
| Coral / Brick | `#C95B48` | *Nature* 2026 GPN-Star / *Nature* 2026 gut sweeps | Plasmid collapse, PC enrichment, GUNC chimera threshold |
| Muted Plum | `#8B6BA8` | *Nature* 2026 GPN-Star Fig. 2 (`#c1a2d6` darkened for print) | `missing_database` state, Eisenhofer baseline |
| Neutral Slate | `#8C929A` | Universal *Nature* baseline neutral | Uncalibrated / raw / missed baselines |
| Soft Mist | `#EEF2F6` / `#F5F7FA` | *Cell Genomics* 2026 MOSHPIT frame fills | Subtle panel callouts & alternating bands |

---

## 2. Per-Figure Real CNS References & Copy-Ready Prompts

### Fig 1 — `Fig1_architecture_and_routes`
- **Primary Reference**: **MOSHPIT** — *Cell Genomics* 2026, Fig. 1 (`doi:10.1016/j.xgen.2026.101366`, `PMC13689502`, gallery ID `cell-genomics-2026-pmc13689502`).
  - Original palette: `['#c6e7d3', '#bab9b9', '#f9ecdb', '#edc2c3', '#a1cfeb']`.
  - Borrowed structure: White rounded outer container with crisp thin border; horizontal left-to-right data-progression spine (`reads → filtered → contigs → MAGs → nrMAGs → abundance`) with minimal vector glyph icons, **upper blue bus** (`Taxonomy / Read Profiling`) and **lower warm-amber bus** (`Function, Virome & GEM`), cylindrical DB icons feeding each tool stage, and a central crimson orchestrator hub (`plan.json` + 6-state gate).
- **Secondary Reference**: **Metax** — *Cell* 2026, Fig. 1 (`doi:10.1016/j.cell.2026.08.024`, gallery ID `cell-2026-10-1016-j-cell-2026-08-024`).
  - Original palette: `['#daecf5', '#b7b7b7', '#6bb5dd', '#f7e2c8', '#5198b6']`.
  - Borrowed detail: Clean numbered stage badges and crisp mini status indicators separating true hits vs spurious/missing states.
- **Copy-Ready Design Prompt (for conceptual redraws)**:
  > Flat vector scientific architecture schematic in the style of *Cell Genomics* (MOSHPIT Fig. 1). Pure white background, clean Arial/Helvetica sans-serif typography, 0.8 pt rounded rectangular containers with generous whitespace. Left side shows a horizontal progression of metagenomic data artifacts drawn as minimal geometric icons (paired/long reads → filtered reads → contigs → MAG bins → dereplicated nrMAGs → abundance matrix), bridged by a blue top bus for taxonomic profiling and a warm-amber bottom bus for functional annotation, virome, and community metabolic modeling. Cylindrical database icons attach vertically above/below the buses. A muted crimson circular orchestrator hub (`plan.json`) connects input discovery, auto-resume, and epistemic calibration gates to a six-state provenance output bar (`valid_product`, `measured_zero`, `valid_no_hit`, `missing_input`, `missing_database`, `failed`). No drop shadows, no 3D bevels, no gradients, print-ready 300 DPI.

---

### Fig 2 — `Fig2_stage_collapse_and_uncertainty`
- **Primary Reference**: **GPN-Star** — *Nature* 2026, Fig. 2 (`doi:10.1038/s41586-026-11005-5`, `PMC13736532`, gallery ID `nature-2026-pmc13736532-fig2`).
  - Original palette: `['#a5a4a4', '#b6d0e9', '#e3edf6', '#d4a87d', '#c1a2d6']`.
  - Borrowed structure: Bold lowercase panel tags (`a`–`d`), thin 0.7 pt left/bottom spines, clean white gridless/subtle-dashed backgrounds, crisp direct numeric labels, shaded benchmark zones.
- **Secondary Reference**: **Human gut microbiome sweeps** — *Nature* 2026, Fig. 3 (`doi:10.1038/s41586-026-10476-w`, `PMC13322978`, gallery ID `nature-2026-pmc13322978-fig3`).
  - Original palette: `['#daa4a8', '#a7a7a7', '#edd2d4', '#c88485', '#8a8a8a']`.
  - Borrowed detail: Minimalist distribution overlays with dashed medians and crisp point strips for recovered vs missed coverage distributions.
- **Copy-Ready Design Prompt**:
  > Multi-panel *Nature* quantitative benchmark figure (2×2 grid, bold lowercase panel letters `a`–`d`). Pure white canvas, top/right spines removed, thin 0.7 pt axes, subtle dashed y-gridlines. Use muted colorblind-safe palette (navy `#294D76`, teal `#2B8A78`, coral `#C95B48`, amber `#D99A2B`, plum `#8B6BA8`, slate gray `#8C929A`). Panel a: grouped bar chart with direct percentage labels and clean curved loss-annotation arrow. Panel b: split/paired distribution half-violins with jittered points, thick median ticks, and compact frameless LOCO-CV metric callout. Panel c: Pareto frontier line with shaded low-FP target band and distinct markers for baselines. Panel d: holdout sample grouped bars tinted softly by environment (mouse vs marine) with horizontal mean lines.

---

### Fig 3 — `Fig3_competitor_benchmark`
- **Primary Reference**: **GPN-Star** — *Nature* 2026, Fig. 2 (`doi:10.1038/s41586-026-11005-5`, `PMC13736532`, gallery ID `nature-2026-pmc13736532-fig2`).
  - Borrowed signature element: **Multi-metric polar / radar chart** directly comparing 3 competing tools (`MetaVerity`, `metaWRAP 1.3.2`, `TOFU-MAaPO 1.6.0`) across normalized quality, non-chimerism, recovery, purity, contiguity, and feature-scope axes!
- **Copy-Ready Design Prompt**:
  > Publication-grade *Nature* 3-way pipeline benchmark (2×2 + integrated radar panel, `a`–`d`). Compare three pipelines using teal `#2B8A78` (MetaVerity), steel blue `#3E70A6` (metaWRAP), and warm amber `#D99A2B` (TOFU-MAaPO). Include: (a) clean grouped summary bars with tight value labels; (b) thin-stroke boxplots with jittered per-bin dots and a brick-red dashed chimera threshold line (`CSS = 0.45`); (c) normalized multi-axis polar/radar profile with translucent fills (0.14 alpha) and clean radial rings; (d) minimal 3-column capability matrix with crisp white grid borders and flat pastel fills.

---

### Fig 4 — `Fig4_engineering_resilience_ablation`
- **Primary Reference**: **Synergistic degradation of fucoidans in the ocean** — *Nature* 2026, Fig. 4 (`doi:10.1038/s41586-026-10980-z`, `PMC13668718`, gallery ID `nature-2026-pmc13668718-fig4`).
  - Original palette: `['#80b1d3', '#fa8072', '#006063', '#aab4b5', '#468b8e']`.
  - Borrowed detail: Clean ocean-teal/salmon contrast, crisp lollipop/horizontal-comparison layouts for engineering ablations and cohort biomarker concordance.
- **Copy-Ready Design Prompt**:
  > *Nature* systems-engineering and ablation figure (2×2 layout, `a`–`d`). Use deep teal `#006063` / `#2B8A78`, soft blue `#3E70A6`, salmon coral `#C95B48`, and neutral gray `#8C929A`. (a) Log-scale horizontal bar comparison grouped cleanly into Healthy/OOM/DB-Swap bands with inline speedup annotations (`209×`, `47.1×`). (b) Grouped vertical scorecard percentages. (c) Before/after paired dumbbell/slope or side-by-side bars showing decoy pruning (`1,999 → 1,260`, `424 → 238`, AUROC preserved). (d) Diverging lollipop chart around `x = 0` with italicized species labels, distinct dots for Spain (`#294D76`) vs Germany (`#D99A2B`), and subtle concordance asterisks.

---

### Fig 5 — `Fig5_pdac16_multiomic_clinical`
- **Primary Reference**: **Human gut microbiome sweeps** — *Nature* 2026, Fig. 2 & Fig. 3 (`doi:10.1038/s41586-026-10476-w`, `PMC13322978`).
- **Secondary Reference**: **Synergistic ocean degradation** — *Nature* 2026, Fig. 4 (`doi:10.1038/s41586-026-10980-z`).
- **Copy-Ready Design Prompt**:
  > Clinical multi-omic microbiome figure in *Nature* style (2×2 layout, `a`–`d`). (a) Scatter plot of CheckM2 completeness vs contamination with translucent shaded HQ corner (`≥90% / ≤5%`), teal filled circles for GUNC-pass MAGs and brick-red `×` markers for flagged MAGs. (b) Ordered per-sample bar plot of MICOM modeled abundance grouped under subtle shaded Spain/Germany background bands with crisp haloed active-GEM counts above bars and dashed median line. (c) Diverging lollipop chart of top 10 cross-cohort concordant nrMAG species with full non-truncated italic labels and inline `p` values. (d) Diverging lollipop/stem plot of top 10 concordant MICOM reaction flux shifts (`+PC` coral `#C95B48` vs `+CTR` steel blue `#3E70A6`), exact `p` labels, and a clean bottom footnote stating exploratory `n = 16` / `min BH-FDR`.

---

### Fig 6 — `Fig6_fresh_feature_verification`
- **Primary Reference**: **GPN-Star** *Nature* 2026 Fig. 2 matrix clarity + **MOSHPIT** *Cell Genomics* 2026 color-coded plugin status chips.
- **Purpose**: Visualizes the fresh zero-cache Dec 2026 full-feature verification suite (`T01`–`T19` from `benchmark/paper_evidence/routes_fresh/`), plus clean verified milestone cards for `T13` (ambiguity guard `exit 1`), `T14/T15` (A100 CUDA `COMEBin`), `T16` (`Kraken2 75 GB`), `T17b` (`HUMAnN 4` clean skip), `T18b` (`EukCC 2.3.1`), and `T20b` (live ENA fetch `ERR2027889`).
- **Note**: Every cell in Fig 6a comes directly from real OSC `cohort_summary.tsv` outputs harvested under `benchmark/paper_evidence/routes_fresh/`.
