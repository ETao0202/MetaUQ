# MetaUQ 竞品代码核查与同口径验证

核查日期为 2026 年 12 月 1 日。优先核对 V1–V3 调研中覆盖双轨流程、MAG 真值评估、功能恢复及计算自动化的仓库。下表固定到核查时的提交。重点项目查看了工作流或方法源文件，其他项目的判断来自仓库入口和作者文档。

## GitHub 实现

| 项目 | 代码或文档中核实的能力 |
| --- | --- |
| MetaflowX | Nextflow 工作流连接读段分类和功能分析、组装、非冗余基因目录、多个分箱器、bin 质控和定量。[工作流源码](https://github.com/01life/MetaflowX/blob/c815413e6bb3216ef8e576bd703cbd0a0321a3f2/workflows/metassembly.nf) |
| TOFU-MAaPO | 质量控制、短读长分类与通路定量、SRA 输入和 MAG 工作流已有统一编排。论文提供独立性能测试仓库。[工作流源码](https://github.com/ikmb/TOFU-MAaPO/blob/91119d596457d4c5f2d1d5f908bfcf0f87cf01d3/workflows/tofumaapo.nf) · [论文复现代码](https://github.com/ikmb/TOFUpaper) |
| nf-core/mag 和 nf-core/taxprofiler | 前者有组装、分箱、质控、提纯等模块，后者有并行的多分类器和多数据库配置。[mag 工作流](https://github.com/nf-core/mag/blob/db7772f748fd160aabc0e7fde40c15ea8f388664/workflows/mag.nf) · [taxprofiler](https://github.com/nf-core/taxprofiler/tree/96f7b7b0f89224e3c37ba342a8e824f6dbd36393) |
| MAG-E | 能生成模拟样本和 contig–真值基因组匹配，按 pipeline、基因组与 contig 属性评估。最终默认流程先以至少一个流程的 recall ≥ 0.7、precision ≥ 0.9 定义可恢复集合，再做流程比较。[评分源码](https://github.com/korem-lab/MAG-E/blob/86e901c8307d1176e5675ff90c3babd5eabbb8cb/maggie/evaluation.py) · [参数入口](https://github.com/korem-lab/MAG-E/blob/86e901c8307d1176e5675ff90c3babd5eabbb8cb/maggie/cli.py) |
| MetaPOAP | 输入 MAG 完整度、污染度与途径标记信息，计算途径检测的假阴性和假阳性统计量。[命令行源码](https://github.com/lmward/MetaPOAP/blob/fed0c75783d2bda840e26b0d26f4dedec1460914/MetaPOAP_cl.py) |
| Eisenhofer 等 | 发表的代码拟合门级分类与完整度的交互来估计模块完整性，并用分箱 contig 子采样评估功能缺失。[模型源码](https://github.com/anttonalberdi/completeness_function_bias/blob/22966c3867c8172646d29b1e6724bbfa638886b0/code/Step2_Fit_Fullness-Completeness_GLMMs.R) |
| CompleteR | 用 GTDB 树上邻域和功能性状表插补已有 MAG 的个别基因注释。源码利用最近邻树距离及权重，并保留已观测的性状。[插补源码](https://github.com/anttonalberdi/completer/blob/25d55d8db0e3e800bc1b12adea81b0ca48e5892c/R/imputer.R) |
| Metagenomics-Toolkit 和 FAIRyMAGs | 前者已把峰值 RAM 预测接入组装，后者有 Galaxy 工作流、版本化复现资料和内存预测研究。因此资源预测及 FAIR 编排属于已有能力。[Toolkit](https://github.com/metagenomics/metagenomics-tk/tree/a0424c52c4796f77b1cf388f8385ddeb71912c92) · [FAIRyMAGs](https://github.com/usegalaxy-eu/FAIRyMAGs/tree/3b394ad11c8ea14dbdb4e462113e61cd381f0d28) |
| Meteor2 和 bioBakery | Meteor2 从基因目录提供分类、功能和群体遗传结构分析；bioBakery 已有从 reads 到 MAG 和物种级簇的 Nextflow 流程。[Meteor2](https://github.com/metagenopolis/meteor/tree/e7d4d0714a33969485f6fe3391ba99ba157b20b0) · [bioBakery Nextflow](https://github.com/biobakery/biobakery-nextflow/tree/fd1a3dfd21b570c6ead758505e10437f66bf6608) |
| MOSHPIT 和 CAMP | MOSHPIT 有 QIIME 2 工作流与内置溯源基础；CAMP 有可独立复用的 reads 到 MAG 模块。[MOSHPIT](https://github.com/bokulich-lab/MOSHPIT/tree/530103923a16efecdfde231715316e727092198c) · [Meta-CAMP](https://github.com/Meta-CAMP) |
| metaWRAP 和 BugBuster | 现有工作流覆盖组装与 binning、质控或注释，以及多个可单独执行的阶段。[metaWRAP](https://github.com/bxlab/metaWRAP/tree/08d8379d0193b0e29785b256b00602f4fdf4b601) · [BugBuster](https://github.com/gene2dis/BugBuster/tree/fe169a65c31e46e702e25fac061a10a53004f2e4) |

另有一项影响 Gate 0B 主张的近邻。MetaMAG Explorer 的作者资料介绍了把 MAG 纳入参考数据库的工作流。作者报道的 GitHub 地址在此次查询中返回 404，因此这项仅按作者描述记录，源码层面尚未验证。扩展参考库应作为强基线。 [作者项目说明](https://github.com/msatti123/msatti123) · [作者机构收录](https://pure.au.dk/portal/en/publications/metamag-explorer-a-database-augmenting-pipeline-for-genome-resolv-3/)

## 已实现的差异

MetaUQ 增加分箱前的参考辅助 KO 恢复预测。输入是同一流程生成的 Sylph 有效深度、读段相对丰度和校正 ANI。模型首先估计能恢复至少一个参考 KO 的概率，然后估计有恢复时的 KO 召回比例，两者相乘得到期望召回。预测时不需要该样本的 MAG、模拟预期深度、真值宿主或 KO 召回标签。模型输入及 KO 标签来自原 Phase 0 实算产物。

回放含 10 个群落、330 个已知存在的群落–参考组装组合，保留零 KO 恢复的组合。每个外层折从训练数据排除测试群落的全部行及测试物种的全部行。训练使用完整库的读段结果，冻结后分别测完整库、缺株库和缺种库。缺参考条目或 Sylph 未报告时输出相应证据状态，召回率留空。该设计把参考库可用性与受支持样本误差同时记录。

| 参考库 | 可评分组合 / 全部 | 仅深度校准 MAE | 同特征单阶段 MAE | 两阶段 MAE |
| --- | ---: | ---: | ---: | ---: |
| 完整 | 296/330 | 0.2920 | 0.2593 | 0.2430 |
| 缺株 | 259/330 | 0.3059 | 0.2920 | 0.2766 |
| 缺种 | 254/330 | 0.3014 | 0.2682 | 0.2527 |

完整库里，两阶段比深度校准减少了 16.8% MAE，比同特征单阶段减少了 6.3%。三种目录中，两阶段在各自可评分组合上的社区平均 MAE 均优于同特征单阶段，10 个群落均为同一方向。完整库两阶段减单阶段的配对 MAE 差为 −0.0162（重采样固定折预测的 10 个群落，95% 描述性区间 −0.0208 到 −0.0115）。缺种库中有 43 个源组装被直接排除，另有 33 个在目录内但 Sylph 未报告。

这些是合成群落中已知存在的组装条件下的恢复预测。物种在模型训练中被留出，但完整库索引含有其参考，因而主结果属于参考辅助评估。未验证新环境、新组装器或新外部群落的迁移，也未对外部仓库运行同一终点的头对头基准。MAG-E、MetaPOAP、CompleteR 输出的原生终点与这个建模目标不同。可主张的是新增预测能力和同口径内部基线增益。

## 复现

以下命令使用带 NumPy、pandas 和 scikit-learn 的 Python，在 MetaUQ 根目录运行。

```bash
python scripts/evaluate_read_based_ko_recovery.py .
python -m pytest -q
```

同类单样本 Sylph TSV 可以用 `--profile`、`--catalogue` 和 `--output` 一并传入。目录 TSV 需有 `assembly_accession` 列。预测使用这批 Phase 0 数据拟合，对超出训练参考目录的组装保留未评分状态。外层回放及评估表见 [metrics.tsv](results/phase0_read_ko_forecast/metrics.tsv)、[paired_mae_differences.tsv](results/phase0_read_ko_forecast/paired_mae_differences.tsv) 和 [heldout_predictions.tsv](results/phase0_read_ko_forecast/heldout_predictions.tsv)。
