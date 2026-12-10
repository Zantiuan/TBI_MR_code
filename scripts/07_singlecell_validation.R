# ===== 路径配置（请勿提交任何凭证）=====
# 方式一：cd 到仓库根目录后运行  Rscript scripts/xxx.R
# 方式二：TBI_MR_ROOT=/path/to/repo Rscript scripts/xxx.R
ROOT <- Sys.getenv("TBI_MR_ROOT", unset = ".")
DATA <- file.path(ROOT, "data")
OUT  <- ROOT
FIG  <- file.path(ROOT, "figures")
BASE <- ROOT

# 07_singlecell_validation.R
# GSE209552 重型 TBI 单核转录组 (基因水平 count matrix)
# 验证候选蛋白基因在 TBI 核 vs 对照核中的表达
library(limma)
library(data.table)
library(ggplot2)

DATA <- file.path(BASE, "data")
OUT   <- file.path(BASE, "results")
FIG   <- file.path(BASE, "figures")
dir.create(OUT, showWarnings = FALSE, recursive = TRUE)
dir.create(FIG, showWarnings = FALSE, recursive = TRUE)

cat("=== 加载 GSE209552 单核基因 count matrix ===\n")
cnt <- fread(file.path(DATA, "GSE209552_TBI_gene_count.csv.gz"))
cat("行数(基因):", nrow(cnt), " 总列数:", ncol(cnt), "\n")

# 注释 7 列: V1(行索引), Geneid, Chr, Start, End, Strand, Length; 之后为 7 个样本
anno_cols <- names(cnt)[1:7]
sample_cols <- names(cnt)[-(1:7)]
cat("样本:", sample_cols, "\n")

# 分组: 列名含 ctrl 为对照, 其余为 TBI
grp <- ifelse(grepl("ctrl", sample_cols, ignore.case = TRUE), "Control", "TBI")
cat("分组: TBI =", sum(grp == "TBI"), " Control =", sum(grp == "Control"), "\n")

# 构建表达矩阵 (基因 x 样本)
mat <- as.matrix(cnt[, sample_cols, with = FALSE])
rownames(mat) <- cnt$Geneid
mat <- mat[rowSums(mat) > 0, ]
cat("表达矩阵:", nrow(mat), "基因 x", ncol(mat), "样本\n")

# log2-CPM
cpm <- log2(t(t(mat) / rowSums(mat)) * 1e6 + 1)

design <- model.matrix(~ grp, data = data.frame(grp = factor(grp, levels = c("Control", "TBI"))))
fit <- eBayes(lmFit(cpm, design))
# 关键: topTable 基因名在 rownames, 转 data.table 前先取出
tt <- topTable(fit, number = Inf, sort.by = "none")
gene_names <- rownames(tt)
dt <- as.data.table(tt)
dt[, gene := gene_names]
cat("gene 列示例:", paste(head(dt$gene, 5), collapse=", "), "\n")
lf_col <- if ("logFC" %in% colnames(dt)) "logFC" else grep("^logFC", colnames(dt), value = TRUE)[1]
dt[, adj_P := adj.P.Val]
fwrite(dt, file.path(OUT, "sc_de_all.tsv"))
cat("单核差异表达表已保存\n")

# 候选基因验证
cand_file <- file.path(OUT, "candidate_proteins_prot_a.tsv")
map_file <- file.path(BASE, "protein_gene_map.tsv")
if (file.exists(cand_file) && file.exists(map_file)) {
  cand <- fread(cand_file)
  map <- fread(map_file)
  cand_genes <- map[id %in% cand$id.exposure, gene]
  cand_genes <- cand_genes[!is.na(cand_genes)]
  cat("候选基因数:", length(unique(cand_genes)), "\n")

  hit <- dt[gene %in% unique(cand_genes), .(gene, logFC, adj_P)]
  hit[, fdr := p.adjust(adj_P, method = "BH")]
  hit[, direction := ifelse(logFC > 0, "up", "down")]
  fwrite(hit, file.path(OUT, "sc_candidate_genes.tsv"))

  cat("\n=== 候选基因在 TBI 单核中的表达方向 ===\n")
  print(hit[, .(gene, logFC, fdr, direction)], nrowmax = 50)
  n_expr <- sum(hit$fdr < 0.1)
  n_dir  <- sum(hit$direction == "up")
  cat("FDR<0.1 的候选基因数:", n_expr, "/", nrow(hit), "\n")
  cat("方向一致(上调)数:", n_dir, "\n")

  # 方向分布图
  p <- ggplot(hit, aes(x = direction, fill = direction)) +
    geom_bar() +
    scale_fill_manual(values = c("up" = "#d62728", "down" = "#2ca02c")) +
    theme_bw() +
    labs(title = "Candidate genes in TBI single nuclei",
         x = "Expression direction", y = "Number of genes")
  ggsave(file.path(FIG, "sc_candidate_direction.png"), p,
         width = 6, height = 5, dpi = 150)
} else {
  cat("候选蛋白或映射文件不存在, 跳过单核验证\n")
}

cat("=== 单核验证完成 ===\n")
