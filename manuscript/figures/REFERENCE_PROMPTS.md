# MetaVerity Figures — Verbatim Prompts from CNS Paper Figure Gallery

Every prompt block below was copied **verbatim** inside the built-in browser from the live **CNS Paper Figure Gallery** ([`https://daydayup-xq.github.io/cns-paper-figure-gallery/`](https://daydayup-xq.github.io/cns-paper-figure-gallery/)) by clicking **`🤖 Copy AI Plot Prompt`**, **`Python`**, **`📋 Copy Agent Prompt`**, and **`🤖 Copy AI Prompt`** (`agent.html`).

---

## 1. Verbatim Prompts Copied from Live Site Modals

### A. Metax — *Cell* (2026-09-11, Fig. 1 — `📐 Architecture & Pipeline`)
- **DOI**: `10.1016/j.cell.2026.08.024`
- **Button**: `🤖 Copy AI Plot Prompt`
```text
Please help me design a publication-grade scientific figure inspired by Cell (2026-09-11, Fig. 1): - Visual paradigm: 📐 Architecture & Pipeline | Discipline: 🧬 Life Sciences & Med - Canvas size / aspect ratio: 477 x 921 px - Color palette: ["#daecf5","#b7b7b7","#6bb5dd","#f7e2c8","#5198b6"] - Reference HD image: https://ars.els-cdn.com/content/image/1-s2.0-S0092867426009979-gr1_lrg.jpg - Reference notes: Taxonomic profiling is fundamental to microbiome research, yet achieving high species-level accuracy remains challenging for complex communities that span bacteria, viruses, eukaryotes, and archaea, and these limitations are exacerbated in low-biomass, host-dominated samples. We introduce Metax, a cross-domain… Keep multi-panel typography crisp (Arial/Helvetica, bold a/b/c panel labels), remove top/right spines, and provide complete matplotlib/ggplot2 code.
```
- **Button**: `Python` palette export
```python
# Cell (2026-09-11) - Fig. 1 | 10.1016/j.cell.2026.08.024
import matplotlib.pyplot as plt
import seaborn as sns
palette = ["#daecf5","#b7b7b7","#6bb5dd","#f7e2c8","#5198b6"]
sns.set_theme(style="ticks", context="paper")
sns.set_palette(palette)
plt.rcParams["axes.spines.top"] = False
plt.rcParams["axes.spines.right"] = False
```

### B. MOSHPIT — *Cell Genomics* (2026-09-24, Fig. 1 — `📐 Architecture & Pipeline`)
- **DOI**: `10.1016/j.xgen.2026.101366` | `PMC13689502`
- **Button**: `🤖 Copy AI Plot Prompt`
```text
Please help me design a publication-grade scientific figure inspired by Cell Genomics (2026-09-24, Fig. 1): - Visual paradigm: 📐 Architecture & Pipeline | Discipline: 🧬 Life Sciences & Med - Canvas size / aspect ratio: 759 x 654 px - Color palette: ["#c6e7d3","#bab9b9","#f9ecdb","#edc2c3","#a1cfeb"] - Reference HD image: https://ars.els-cdn.com/content/image/1-s2.0-S2666979X26002284-gr1_lrg.jpg - Reference notes: Metagenome sequencing has revolutionized functional microbiome analysis across diverse ecosystems but is fraught with technical hurdles. We introduce MOSHPIT (MOdular SHotgun metagenome Pipelines with Integrated provenance Tracking; https://moshpit.qiime2.org)-software built on the QIIME 2/rachis framework (Q2F) that… Keep multi-panel typography crisp (Arial/Helvetica, bold a/b/c panel labels), remove top/right spines, and provide complete matplotlib/ggplot2 code.
```

### C. GPN-Star — *Nature* (2026-09-09, Fig. 2 — `📈 Quantitative & Benchmark`)
- **DOI**: `10.1038/s41586-026-11005-5` | `PMC13736532`
- **Button**: `🤖 Copy AI Plot Prompt`
```text
Please help me design a publication-grade scientific figure inspired by Nature (2026-09-09, Fig. 2): - Visual paradigm: 📈 Quantitative & Benchmark | Discipline: 🧬 Life Sciences & Med - Canvas size / aspect ratio: 685 x 470 px - Color palette: ["#a5a4a4","#b6d0e9","#e3edf6","#d4a87d","#c1a2d6"] - Reference HD image: https://media.springernature.com/full/springer-static/image/art%3A10.1038%2Fs41586-026-11005-5/MediaObjects/41586_2026_11005_Fig2_HTML.png - Reference notes: Performance of GPN-Star on human genome-wide variant effect prediction.Classification performance measured by AUPRC is shown in a–c and e–h; bar heights and dot positions indicate the AUPRC computed on the complete benchmark set and the error bars are 95% confidence intervals from 1,000 class-stratified bootstrap… Keep multi-panel typography crisp (Arial/Helvetica, bold a/b/c panel labels), remove top/right spines, and provide complete matplotlib/ggplot2 code.
```

### D. `✨ Curated & Agent` Modal (`📋 Copy Agent Prompt`)
```text
Search all 13,048 Cell/Nature/Science Hero & Experimental Result figures from the CNS Paper Figure Gallery static Agent API: - LLM auto-discovery guide (1-hop & 2-hop recipes): https://daydayup-xq.github.io/cns-paper-figure-gallery/llms.txt - Machine-readable manifest (facets, topics, inverted index): https://daydayup-xq.github.io/cns-paper-figure-gallery/api/v1/manifest.json - Topic shortcuts: https://daydayup-xq.github.io/cns-paper-figure-gallery/api/v1/search/topics.json - Verified curated flagship palettes (roles + layout_notes): https://daydayup-xq.github.io/cns-paper-figure-gallery/api/v1/curated.json - Interactive / JSON browser endpoint: https://daydayup-xq.github.io/cns-paper-figure-gallery/agent.html?q=<keyword>&section=all&limit=10&format=json Pick the closest reference plates (Hero Fig. 1 and/or Result Fig. 2-4), strictly follow palette roles and layout cues, and generate plotting code.
```

### E. `agent.html` (`🤖 Copy AI Prompt`, default curated view)
```text
Use these 12 CNS Paper Figure Gallery references (query: "default", section: all) for scientific figure layout and palette design: 1. Science (2026-06-11, Fig. 1, characterization) | palette=["#0072B4","#E18826","#BD3C2A","#208950","#7976B1","#6F9CAC"] | https://pmc-oa-opendata.s3.amazonaws.com/PMC13322399.1/nihms-2190982-f0001.webp 2. Nature (2025-11-10, Fig. 1, pipeline) | palette=["#294D76","#6E97C3","#A3BFDC","#F2AF89"] | https://media.springernature.com/full/springer-static/image/art%3A10.1038%2Fs41586-025-09848-5/MediaObjects/41586_2025_9848_Fig1_HTML.png 3. Cell (2025-08-15, Figure 1., mechanism) | palette=["#293371","#723E7E","#565891","#4786BB","#B69CBA"] | https://ars.els-cdn.com/content/image/1-s2.0-S0092867425008554-gr1_lrg.jpg 4. Science (2025-07-17, Fig. 1, multipanel) | palette=["#4E81E9","#B20103","#762E7A"] | https://pmc-oa-opendata.s3.amazonaws.com/PMC13698566.1/nihms-2215399-f0001.webp 5. Nature (2025-05-28, Fig. 1, pipeline) | palette=["#F7C113","#7CAED3","#F37621","#4F8798","#A6B188"] | https://media.springernature.com/full/springer-static/image/art%3A10.1038%2Fs41586-025-09048-1/MediaObjects/41586_2025_9048_Fig1_HTML.png 6. Nature (2025-03-20, Fig. 1, pipeline) | palette=["#4961CB","#E26A53","#DAEEFA","#FFF5B4","#FFECEC"] | https://media.springernature.com/full/springer-static/image/art%3A10.1038%2Fs41586-025-08897-0/MediaObjects/41586_2025_8897_Fig1_HTML.png 7. Science (2025-02-13, Figure 1., mechanism) | palette=["#3073AC","#2AB0C0","#F9C82D","#F99179","#AAC32F"] | https://pmc-oa-opendata.s3.amazonaws.com/PMC12288761.1/nihms-2090701-f0002.webp 8. Nature (2025-01-08, Fig. 1, pipeline) | palette=["#7BAFCD","#FF9263","#D5E0EF","#DFEEE8"] | https://media.springernature.com/full/springer-static/image/art%3A10.1038%2Fs41586-024-08328-6/MediaObjects/41586_2024_8328_Fig1_HTML.png Full API manifest: https://daydayup-xq.github.io/cns-paper-figure-gallery/api/v1/manifest.json
```

---

## 2. How `scripts/make_paper_figures.py` Applies the Exact Reference Visuals

| Figure | Matched Real CNS Plate | Concrete Visual Rules Applied |
|---|---|---|
| `Fig1` | **MOSHPIT** *Cell Genomics* 2026 Fig. 1A+B | Floating flat gray read bars / contig bars / broken circular MAG rings on pure white (zero busy inner boxes), magnifying-glass QC badges, clean sky-blue top arrow bus (`#4DA3D9`) & warm-amber bottom arrow bus (`#E09E36`) with cylindrical DB icons → table/report icons; Panel B reproduces MOSHPIT's thick colored-outline module frames (blue input/QC, crimson circular core, green downstream) with light-gray plugin pills! |
| `Fig2` | **GPN-Star** *Nature* 2026 Fig. 2 | Pure white gridless canvas, hairline 0.65 pt left/bottom spines, bold lowercase `a`–`d`, exact GPN-Star muted palette (`#4A80B8`, `#C9905B`, `#9E75B4`, `#B84D4F`, `#9C9FA4`, `#D2D5D9`), frameless inline annotations, clean diamond-mean markers. |
| `Fig3` | **GPN-Star** *Nature* 2026 Fig. 2a/d/i | Sorted-bar style metrics, GPN-Star Fig. 2d horizontal/vertical boxplots with white-black **diamond medians**, and clean white-interior **radar/polar profile** (`#4A80B8`, `#9E75B4`, `#B84D4F` linework like Fig. 2i!). |
| `Fig4` | **GPN-Star** *Nature* 2026 Fig. 2 | Pure white gridless horizontal bars (log scale), clean resilience bars, paired PDAC-49 pruning bars, and minimalist diverging dumbbell plot (no chartjunk, no grid boxes). |
| `Fig5` | **GPN-Star** *Nature* 2026 Fig. 2h/j + **Metax** palette | Pure white scatter plots with faint dashed HQ box, clean per-sample bar coverage (no cluttered fills), diverging dot/lollipop plots with italic species labels & exact `p` values. |
| `Fig6` | **MOSHPIT** pastel palette (`#c6e7d3`, `#bab9b9`, `#f9ecdb`, `#edc2c3`, `#a1cfeb`) | Soft pastel 6-state matrix directly matching MOSHPIT's extracted website palette + clean minimal verification cards. |
