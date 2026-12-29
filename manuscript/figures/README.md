# MetaUQ 读图指南

[打开六页中英双语图册](../MetaUQ_figure_guide.pdf) · [论文全文与英文图注](../MetaUQ_manuscript.md#figure-legends) · [数据与绘图说明](FIGURE_SOURCES.md) · [核验范围](../../docs/comparison-coverage.md)

## 图 1　不同输入如何进入同一套流程？

先读 A 的主线和分支，再看 B 的模块分工。图中列出的是软件设计范围，实际运行证据见图 6 和逐步核验表。

[![流程与模块](Fig1_architecture_and_routes.png)](Fig1_architecture_and_routes.pdf)

**Figure 1. Input routes and software modules in MetaUQ.**

**A** The central path follows reads through quality control (QC), assembly, binning and selection of nonredundant metagenome-assembled genomes (MAGs) to abundance estimates. Blue lines indicate taxonomic profiling. Orange lines indicate functional and other downstream analyses. Cylinders denote databases, magnifying glasses denote QC checks and table icons denote tabular outputs. An asterisk marks an optional dependency or an external database.

**B** The module directory groups software by function. MetaVerity is the name used for MetaUQ in the figures. Planned capabilities are labeled separately. Inclusion in the diagram describes the software design and does not establish that a module ran successfully.

## 图 2　哪些观测能解释结果缺失？

图 a、b 量化不同阶段的回收情况。图 c、d 分别报告校准误差和预警表现。深度分布彼此重叠，不能从图上划定通用阈值。

[![回收与校准](Fig2_stage_collapse_and_uncertainty.png)](Fig2_stage_collapse_and_uncertainty.pdf)

**Figure 2. Gene recovery, sequencing depth and calibration.**

**a** Percentages of 1,170,566 chromosomal genes and 19,604 plasmid genes retained at each stage in ten simulated communities. Each series uses its original gene count as the denominator.

**b** Each point represents one genome in one community. Violin widths show density on a base-10 logarithmic depth scale. White diamonds mark medians and black bars mark interquartile ranges for missed (181) and recovered (149) observations.

**c** Root mean squared error (RMSE) of module fullness versus the false-positive rate among absent modules for 240 Zymo bins (46,800 bin–module pairs). The red curve varies the calibration threshold. At τ = 0.30, RMSE was 0.1555 and the observed rate was 1.10%. Shading marks 0–5% on the log(1 + percentage) axis.

**d** Alert recall (open circles) and precision (filled dots) for four mouse gut and four marine CAMI II samples. Lines join measurements from the same sample.

## 图 3　五套流程的回收率和质量如何比较？

左列比较 Mori 的 36 个样本与参考基因组组合，右列比较 PDAC-6 的 640 个分箱。各流程的输出阶段不同，不能由此给单个分箱工具排名。

[![五流程比较](Fig3_competitor_benchmark.png)](Fig3_competitor_benchmark.pdf)

**Figure 3. Recovery and bin quality across five workflows.**

**a–c** Two Mori samples yielded 222 bins. MetaVerity denotes MetaUQ and TOFU denotes TOFU-MAaPO. **a** Each of 18 references counts once per sample, giving 36 opportunities for recovery under the alignment criteria in Methods. **b** GUNC clade separation scores. Boxes span the interquartile range (IQR), lines mark medians, diamonds mark means and whiskers extend to the last observation within 1.5 IQRs. The dashed line marks 0.45. Pass counts use the reported flag. **c** Rings mark 25% increments. The six measures are the high-quality (HQ) fraction, GUNC pass fraction, recovery, mean aligned query and reference fractions, and median N50 relative to the largest median.

**d–f** Six PDAC study samples yielded 640 bins before dereplication. **d** Counts by sample and workflow. **e** Each point represents one bin. The vertical axis uses log(1 + contamination percentage). Shading indicates the HQ region. **f** HQ requires at least 90% completeness and at most 5% contamination. Medium quality requires at least 50% completeness and at most 10% contamination after excluding HQ bins. All other bins are low quality. Diamonds count GUNC passes across tiers. ATLAS supplied unrefined outputs. TOFU results include a recovery run.

## 图 4　恢复运行节省了多少时间，物种结果又有何变化？

图 a、b 对照冷启动、缓存复用和故障恢复。图 c、d 展示两个队列中的物种检出和关联方向，检出数下降本身不能证明删去的都是假阳性。

[![运行恢复与队列比较](Fig4_engineering_resilience_ablation.png)](Fig4_engineering_resilience_ablation.pdf)

**Figure 4. Workflow recovery tests and cross-cohort species profiles.**

**a** Elapsed seconds on a logarithmic scale for three configurations on Mori. Arm A omits validation, B stops on validation failure and C adds recovery and cache reuse. Baselines for A and B are cold runs. C is a cached rerun. Out-of-memory times include failed attempts.

**b** Guard and recovery outcomes for an input mismatch and an injected failure, respectively. Fractions are cached tasks divided by cached plus completed tasks. Dashes indicate unmeasured conditions.

**c** Species detected before and after pruning. The darker bars show species present in at least 15% of the Spanish cohort.

**d** For the 12 highest-ranked Parslet features, lines connect the area under the receiver operating characteristic curve (AUROC) minus 0.5 in Spain (blue circles, 38 participants) and Germany (green squares, 11 participants). Pancreatic cancer was the positive class. Eight features had the same direction in both cohorts.

## 图 5　病例组与对照组的差异有多可靠？

162 个代表基因组中，93 个达到高质量标准，其中 81 个还通过 GUNC。两个队列共同参与特征筛选，丰度和模型通量的差异均未通过多重检验校正。

[![PDAC-16 探索性分析](Fig5_pdac16_multiomic_clinical.png)](Fig5_pdac16_multiomic_clinical.pdf)

**Figure 5. Representative genome quality and exploratory differences in PDAC-16.**

**a** Each point represents one of 162 cluster representatives. Shading marks the high-quality region defined in Fig. 3f. Of 93 representatives in this region, 81 passed GUNC. Teal points denote passes and amber crosses denote flagged representatives.

**b** Fraction of sample abundance covered by active MICOM models. Points show individual samples and lines show group medians. Spain contributed six cases and six controls, Germany two of each.

**c** Case minus control differences in mean abundance, in percentage points, for the seven representatives with the smallest pooled two-sided Mann–Whitney p values.

**d** Mean case minus control differences in modeled reaction flux for 425 of 3,775 reactions with nominal p < 0.05. Directions agreed for 405 reactions and differed for 20. Both axes use an inverse hyperbolic sine scale with original-unit ticks (k = 1,000). Both cohorts contributed to feature selection. Minimum Benjamini–Hochberg adjusted p values were 0.328 for abundance and 0.404 for flux.

## 图 6　没有失败记录，是否意味着全部功能通过？

17 项测试留下 30 条输入记录，共 270 个阶段结果。只有 157 个标为有效产物。未命中、缺输入、缺数据库和测得零值各有不同含义。

[![阶段核验](Fig6_fresh_feature_verification.png)](Fig6_fresh_feature_verification.pdf)

**Figure 6. Recorded outcomes across nine workflow stages.**

Each mark represents one input record at one stage. Seventeen tests with cohort summaries contributed 30 records across nine stages (270 outcomes). Within each test, marks follow input order. T02 contains three records, T03 contains six on two lines and T04–T09 contain two each. All other rows contain one record.

Filled teal circles indicate valid products (157), open amber circles indicate measured zeros (3) and gray dashes indicate no hit or an inapplicable stage (58). Blue triangles mark missing inputs (50) and purple diamonds mark missing databases (2). No included record carried a failed status (red cross).

The denominator excludes tests without a stage summary. These observations cannot establish a pass rate for individual software packages or for the separate 39-step registry.
