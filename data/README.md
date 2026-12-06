# GSE289042 数据来源

| 项目 | 记录 |
| --- | --- |
| GEO 系列号 | [GSE289042](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE289042) |
| 官方计数文件 | [GSE289042_raw_counts.txt.gz](https://ftp.ncbi.nlm.nih.gov/geo/series/GSE289nnn/GSE289042/suppl/GSE289042_raw_counts.txt.gz) |
| SHA256 | `637e842f4e66157d6d18e72566ca5b8bf993d884e09de1fcff3777cfabb7af85` |

`source_sample_metadata.csv` 记录官方计数矩阵的列名与 GEO 样本登录号的对应关系。分析选用 Col_W_1 至 Col_W_4 和 Col_D_1 至 Col_D_4。

`counts_original_fractional.csv` 存放这 8 个样本的原始小数计数。第一列为 AGI 基因编号。`counts_rounded_for_DESeq2.csv` 存放以 R 的 `round()` 函数转换后的计数。两张表均保留 32,223 个特征，低表达过滤在分析时执行。

在仓库根目录运行 `Rscript data/download_data.R` 可获取并校验官方计数文件。文件保存于 `data/GSE289042_raw_counts.txt.gz`。材料清单和结果索引见[仓库 README](../README.md)。
