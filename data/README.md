# data/ — 数据放置目录

本目录包含一份参考图谱（`protein_gene_map.tsv`，随仓库提供），其余**原始 GWAS/表达数据不在库内**。
请按 README.md 的 "Data sources" 表从公开渠道下载，并将文件放入本目录
（文件名需与脚本中一致），即可端到端复现：

| 文件名 | 来源 | 说明 |
|---|---|---|
| `protein_gene_map.tsv` | 随仓库提供 | 蛋白 → 基因 / 染色体 /起止位点图谱；供 `scripts/14_information_boundary.R` 的 cis 审计使用。列：`id protein gene uniprot_acc chr start end` |
| `finn_tbi_full.vcf.gz` | FinnGen 全量摘要统计下载（OpenGWAS `/gwasinfo/files` 端点） | FinnGen 非 concussive TBI 结局 VCF（约 400 MB），经 `scripts/05c_build_finn_outcome.R` 流式筛选 |
| `prot_a_snp_list.txt` | 由暴露 SNP 提取脚本生成 | prot-a 暴露面板 SNP 列表（`02_extract_ivs.R` 产物） |
| `finn_tbi_outcome.txt.gz` | 本地生成 | FinnGen 结局 TwoSampleMR 格式（`05c_build_finn_outcome.R` 产物） |
| `gain_outcome.txt.gz` | Zenodo record 5826420 | GAIN TBI 6 个月 GOSE 结局 |
| `GSE104687_*.csv(.gz)` / `GSE104687_series_matrix.txt.gz` | GEO | bulk RNA-seq（376 样本） |
| `GSE209552_*.csv.gz` | GEO | 单核 RNA-seq |
| `exposure_ids.csv` / `prot_a_ids.txt` | OpenGWAS | 暴露面板 ID 清单 |

**重要**：OpenGWAS JWT token 属于个人凭证，**严禁**放入本目录或任何提交内容；
请将其配置在仓库外的 `.Renviron`（已被 `.gitignore` 排除）或系统环境变量中。
