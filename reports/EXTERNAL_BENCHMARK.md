# MetaUQ 外部功能恢复验收

## Eisenhofer 模块校正对打

同一批 240 个 Zymo 子采样 MAG 与各自 8 个已发表的完整参考基因组比较，覆盖 195 个共同 KEGG 模块。保留作者设计的 70%、80% 和 90% 子采样，每档 80 个 MAG。使用 DRAM 输出的模块完成分数，先按 `bin_id` 对齐元数据，再按来源物种找到完整参考。度量单位是单个 MAG 的模块分数（0–1），在同样的 46,800 个值上计算误差。[论文](https://pmc.ncbi.nlm.nih.gov/articles/PMC9935889/) · [固定版本源码和数据](https://github.com/anttonalberdi/completeness_function_bias/tree/22966c3867c8172646d29b1e6724bbfa638886b0)

| 方法 | MAE | RMSE | 真值为 0 时的正预测比例 |
| --- | ---: | ---: | ---: |
| 原始 DRAM 分数 | 0.0734 | 0.1921 | 0.0% |
| 按 CheckM 完整度反比放大 | 0.0809 | 0.1777 | 0.0% |
| Eisenhofer 作者模型 | 0.0758 | 0.1472 | 23.6% |
| 按模型估计的损失缩放现有模块证据 | 0.0797 | 0.1772 | 0.0% |

作者方法运行其 GitHub 的 Step 1 和 Step 2，沿用 Step 5 的加法校正、差值前四舍五入与范围截断。将 Step 1 按表头读取 RefSeq 列的代码改为按第一列读取，以兼容本地 R 对 UTF-8 BOM 的处理。实验方法使用同一拟合曲线，按完整与观测条件的期望比值缩放原始证据，上限为 CheckM 完整度的倒数。Zymo 真值未用于拟合任何新参数。

实验方法在平均绝对误差与均方根误差上均落后于作者方法。240 个 MAG 中有 2,188 个真实非零却完全没有观测证据的模块值，保零策略在这些值上的 MAE 为 0.5234，作者方法为 0.3706。作者方法同时将 23.6% 真值为零的模块推为正值。原始 DRAM 分数的总体 MAE 最小，作者方法的 RMSE 最小。各 MAG 有共同的来源与子采样过程，46,800 个值仅用于描述误差。[总体结果](../results/external_zymo_module_fullness/metrics.tsv) · [按来源](../results/external_zymo_module_fullness/metrics_by_source.tsv) · [按子采样深度](../results/external_zymo_module_fullness/metrics_by_subsample_rate.tsv)

```bash
git clone https://github.com/anttonalberdi/completeness_function_bias.git
git -C completeness_function_bias checkout 22966c3867c8172646d29b1e6724bbfa638886b0
Rscript scripts/benchmark_external_module_fullness.R completeness_function_bias results/external_zymo_module_fullness
```

## Mori 组装前 KO 召回

起始样本为同一组 18 株肠道菌的两种制备，选用公开的两份 Illumina HiSeq 配对 shotgun 测序。`DRR466894` 为 DNA 混合样本，`DRR466876` 为细胞混合样本。二者约有 405 万和 366 万对原始 reads。逐一核对补表 S1 的参考版本、菌株、组装等级和序列长度。共有 9 个完整参考、3 个 contig 级参考和 6 个 scaffold 级参考。[论文及数据说明](https://pmc.ncbi.nlm.nih.gov/articles/PMC10229288/) · [补表 S1](https://pmc-oa-opendata.s3.amazonaws.com/PMC10229288.1/dsad010_suppl_supplementary_table.xlsx) · [NCBI BioProject](https://www.ncbi.nlm.nih.gov/bioproject/PRJDB10817)

使用补表中的参考建立 Sylph 索引。沿用 Phase 0 特征和模型规格，训练仅使用 Phase 0 拟合样本，剔除在外部群落出现的物种名、核对过的分类别名及同一组装的不同版本。296 条候选训练记录中保留 212 条，排除 8 个重叠物种。用同一来源的 reads 实际运行 MEGAHIT、MetaBAT2 和 CheckM2。基于原 Phase 0 的 BLAST 判定，将严格多数已明确归属的 contig 碱基映射到来源基因组。用相同 DIAMOND 数据库和筛选阈值生成参考与 MAG 的 KO 集，按来源基因组取归属 MAG 的 KO 并集计算召回。没有归属 MAG 时真值恢复为零，Sylph 未报告时模型留空。先以完整参考为主分析，再以全部 18 个版本化参考为敏感性分析。输出召回误差与预测覆盖率，样本仅代表一个实验室 mock。

OSC 使用作业 `8836103` 组装和分箱，`8836120` 准备参考，`8836470_2` 和 `8836471_1` 评分。初次评分 `8836137_2` 因 CheckM2 的 multiprocessing Unix socket 路径超长而退出。重跑将评分临时文件移至短路径的节点本地盘并复用原始组装。CheckM2 1.1.0 输出了 scikit-learn 反序列化版本提示。评分以它保留的 DIAMOND KO 命中集合为依据，CheckM2 预测的完整度和污染率仅作审计记录。

| 参考范围 | 已评分组合 | Poisson 深度 MAE | 校准深度 MAE | 同特征单阶段 MAE | MetaUQ 两阶段 MAE |
| --- | ---: | ---: | ---: | ---: | ---: |
| 完整参考 | 18/18 | 0.0563 | 0.2082 | 0.1937 | 0.1689 |
| 全部参考 | 36/36 | 0.2259 | 0.2955 | 0.2789 | 0.2670 |

完整参考主分析中，两阶段比同特征单阶段 MAE 低 12.8%，18 个配对中有 17 个误差较低。Poisson 深度基线的 MAE 和 RMSE 最小。完整参考的实际召回均值为 0.944，深度为 11.0–60.0×，使 `1 − exp(−depth)` 约为 1。两阶段预测均值为 0.802，平均低估 0.142。全部参考中，两阶段 RMSE 为 0.3833，Poisson 为 0.4212，Poisson 仍有较低的 MAE。草图参考的 18 个组合中有 6 个 KO 零恢复。原评分要求 contig 的最佳单段命中覆盖至少 95% 查询长度，草图参考上的零恢复可能混合了组装或分箱失败与参考碎片造成的归属困难。

细胞和 DNA 样本各有 37 和 35 个 MAG，通过来源判定的分别是 28 和 25 个。Sylph 分别报告了全部 18 个目标。这是同一个高深度、已知参考的外部群落，两个制备共享菌株。这里的配对差用于描述误差。Eisenhofer 复跑使用的是组装后的模块分数，Mori 验收使用组装前的 KO 召回预测。在这两项验收中，MetaUQ 的实验方法和预测都未在主要 MAE 指标上超过各自表现最好的对照。[Mori 总体结果](../results/external_mori_ko/metrics.tsv) · [配对误差](../results/external_mori_ko/paired_mae_differences.tsv) · [细胞混合样本](../results/external_mori_ko/DRR466876/metrics.tsv) · [DNA 混合样本](../results/external_mori_ko/DRR466894/metrics.tsv)
