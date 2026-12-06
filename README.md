# 拟南芥 GSE289042 RNA-seq 差异表达与 GO 富集分析

本研究比较 GSE289042 中拟南芥 Col-0 叶片的正常供水组和中度水分胁迫组，每组 4 个生物学重复。

[GitHub 仓库](https://github.com/wy43380-blip/GSE289042-arabidopsis-rnaseq)

## 数据来源

原始计数来自 NCBI GEO 系列 GSE289042。官方文件为 `GSE289042_raw_counts.txt.gz`，SHA256 为 `637e842f4e66157d6d18e72566ca5b8bf993d884e09de1fcff3777cfabb7af85`。[GEO 系列记录](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE289042) · [官方计数下载](https://ftp.ncbi.nlm.nih.gov/geo/series/GSE289nnn/GSE289042/suppl/GSE289042_raw_counts.txt.gz)

原研究为 Illouz-Eliaz N, Yu J, Swift J, et al. Drought recovery in plants triggers a cell-state-specific immune activation. *Nature Communications*, 2025, 16: 8095. [DOI 10.1038/s41467-025-63467-2](https://doi.org/10.1038/s41467-025-63467-2)

`data/` 提供原始小数和取整后的两份 8 样本派生矩阵。样本编号、GEO 登录号和分组见 `data/source_sample_metadata.csv`。[数据来源说明](data/README.md)

## 运行环境

论文使用 Windows 11 x64 和 R 4.6.1。主要软件包版本为 DESeq2 1.52.0、edgeR 4.10.7、limma 3.68.5、AnnotationDbi 1.74.0、org.At.tair.db 3.22.0 和 GO.db 3.23.1。制图使用 ggplot2 4.0.3、pheatmap 1.0.13、ggrepel 0.9.8、patchwork 1.3.2 和 ragg 1.5.2。主分析的随机种子为 `20261118`。[会话记录](sessionInfo.txt)

## 复现步骤

```sh
git clone https://github.com/wy43380-blip/GSE289042-arabidopsis-rnaseq
cd GSE289042-arabidopsis-rnaseq
Rscript scripts/00_install.R
Rscript run_all.R
```

安装脚本在 `library/` 中安装当前 R 环境缺失的包。复算时使用上列版本可对照论文结果。本地没有原始计数文件时，`run_all.R` 在预处理阶段调用 `data/download_data.R` 下载并校验文件。如已存在该文件，先核对 SHA256 再读取。校验失败会中止运行。

## 脚本与论文对应关系

| 脚本 | 对应章节及分析内容 |
| --- | --- |
| `scripts/00_install.R` | §2.10、附表 A1，安装缺失的 R 依赖 |
| `scripts/01_prepare.R` | §2.1–2.4、附表 A1，核对 GEO 文件与样本编号，整理、取整和过滤计数 |
| `scripts/02_DESeq2_QC.R` | §2.5–2.7、§2.9–2.10、附表 A1，计算大小因子和 VST，检查样本，拟合差异模型并排除低深度样本重算 |
| `scripts/03_edgeR_sensitivity.R` | §2.10、附表 A1，比较 edgeR 小数与取整计数结果，并与 DESeq2 对照 |
| `scripts/04_GO_enrichment.R` | §2.8、附表 A1，构建 GO BP 注释，按表达方向富集并比较背景与样本范围 |
| `scripts/05_paper_figures.R` | §2.9、附表 A1，绘制图 5、6、9，并保存热图行序和 Wald 区间 |
| `run_all.R` | 附录 A，顺序执行预处理、分析和绘图脚本 |

## 结果文件

表 4 的 DEG 名单见 `results/DESeq2_DEGs.csv`。以 `padj < 0.05` 且 `|log2FC| > 1` 筛选，共检出 885 个 DEG，其中上调 291 个、下调 594 个。下表列出附表 B1 的结果文件及对应图件。图件位于 `figures/`。

| 附表 B1 文件 | 对应内容 |
| --- | --- |
| `results/QC_sample_metrics.csv` | 表 3、图 1 和图 2。图件为 `01_QC_depth` 和 `02_VST_distribution` |
| `results/sample_correlations.csv`、`results/PCA_coordinates.csv` | 图 3 和图 4。图件为 `03_sample_correlation` 和 `04_PCA` |
| `results/DESeq2_all_results.csv`、`results/DESeq2_DEGs.csv` | 表 4、图 5 和图 6。图件为 `05_volcano_MA` 和 `07_top50_heatmap` |
| `figures/07_top50_heatmap_row_order.csv` | 图 6 中 50 个 AGI 编号的行序 |
| `results/GO_BP_primary_all_terms.csv`、`results/GO_BP_gene_mapping.csv`、`results/GO_mapping_coverage.csv`、`results/GO_background_gene_membership.csv` | 主背景受检术语、基因与术语映射、注释覆盖及背景成员 |
| `results/GO_BP_primary_significant.csv` | 表 5、图 7 和图 8。图件为 `11_GO_Up` 和 `11_GO_Down` |
| `results/marker_gene_results.csv` | 表 6、图 9。图件为 `08_marker_effects` |
| `figures/08_marker_effects_data.csv` | 图 9 的 log₂FC 与 95% Wald 区间 |
| `results/sensitivity_depth_comparison.csv` | 表 7、图 10。图件为 `09_depth_sensitivity` |
| `results/sensitivity_method_comparison.csv` | 表 7、图 11。图件为 `10_method_sensitivity` |
| `results/GO_BP_all_backgrounds.csv`、`results/GO_without_Col_W_1_all_terms.csv`、`results/GO_summary.csv` | GO 背景和排除 Col_W_1 的对照结果 |

## 许可

分析代码采用 [MIT 许可证](LICENSE)。GEO 原始数据的出处和使用条款见 GEO 记录及原研究。
