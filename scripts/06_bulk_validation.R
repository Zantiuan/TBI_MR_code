# ===== 路径配置（请勿提交任何凭证）=====
# 方式一：cd 到仓库根目录后运行  Rscript scripts/xxx.R
# 方式二：TBI_MR_ROOT=/path/to/repo Rscript scripts/xxx.R
ROOT <- Sys.getenv("TBI_MR_ROOT", unset = ".")
DATA <- file.path(ROOT, "data")
OUT  <- ROOT
FIG  <- file.path(ROOT, "figures")
BASE <- ROOT

# 06_bulk_validation.R
# GSE104687 人脑组织 bulk RNA-seq (TBI 55 例 vs 对照)
# 对 MR 候选蛋白的基因做差异表达验证
library(limma)
library(data.table)
library(ggplot2)
library(clusterProfiler)
library(org.Hs.eg.db)

DATA <- file.path(BASE, "data")
OUT   <- file.path(BASE, "results")
FIG   <- file.path(BASE, "figures")
dir.create(OUT, showWarnings = FALSE, recursive = TRUE)
dir.create(FIG, showWarnings = FALSE, recursive = TRUE)

cat("=== 加载 GSE104687 TBT 归一化 FPKM ===\n")
# Windows 下 data.table::fread 直读 .gz 会触发 "problem writing to connection"
# 导致只读部分行, 因此先解压为普通 CSV 再读
gz_file <- file.path(DATA, "GSE104687_TBT_normalized_FPKM.csv.gz")
raw_file <- file.path(DATA, "GSE104687_TBT_normalized_FPKM_raw.csv")
if (!file.exists(raw_file)) {
  cat("解压 FPKM gz -> csv ...\n")
  system(sprintf('zcat "%s" > "%s"', gz_file, raw_file))
}
cat("文件大小(MB):", round(file.info(raw_file)$size / 1e6, 1), "\n")
# 文件首行是列名但第一列名为空字符串, fread 无法自动识别表头, 手动处理
fpkm <- fread(raw_file, header = FALSE)
cat("fread 读入: rows =", nrow(fpkm), " cols =", ncol(fpkm), "\n")
raw_names <- as.character(fpkm[1, ])
fpkm <- fpkm[-1, ]
setnames(fpkm, raw_names)
cat("样本数:", ncol(fpkm) - 1, "\n")

# 列名结构: 第一列为 gene symbol
fpkm <- setnames(fpkm, c("gene", names(fpkm)[-1]))

# 实验设计: 文件内样本顺序需从 GSE metadata 确认
# 常见命名: TBI 相关 vs 对照; 这里按列名自动识别
samples <- setdiff(names(fpkm), "gene")
cat("样本列表:\n")
print(samples)

# 假设样本列包含分组信息; 若列名无分组信息, 需要 GSE104687 的 metadata
# GSE104687: 人脑 TBI 后不同时间点与对照
# 简化处理: 按列名排序, 前半为一组, 后半为一组 (实际执行时需核对 metadata)
# 这里改为读取分组映射文件 (若存在), 否则提示
grp_file <- file.path(DATA, "gse104687_group.csv")
if (file.exists(grp_file)) {
  grp <- fread(grp_file)
  stopifnot("sample" %in% colnames(grp), "group" %in% colnames(grp))
  # 确保 sample 为字符型 (fread 可能读成数值, 导致列选择被当作列号)
  grp$sample <- as.character(grp$sample)
  # 确保 FPKM 列顺序与 group 文件一致
  grp <- grp[sample %in% samples]
  sel_cols <- c("gene", grp$sample)
  fpkm <- fpkm[, ..sel_cols]
  design <- model.matrix(~ group, data = grp[, .(sample, group)])
  cat("分组来源: gse104687_group.csv | TBI", sum(grp$group == "TBI"),
      " Control", sum(grp$group == "Control"), "\n")
} else {
  # 备用: 假设列名含分组关键字
  tbi_idx <- grep("tbi|TBI|injury", samples, value = TRUE)
  ctl_idx <- grep("ctl|control|normal|sham", samples, value = TRUE)
  if (length(tbi_idx) > 0 && length(ctl_idx) > 0) {
    coldata <- data.frame(sample = samples,
                          group = ifelse(samples %in% tbi_idx, "TBI",
                                          ifelse(samples %in% ctl_idx, "Control", NA)))
    coldata <- coldata[!is.na(coldata$group), ]
    fpkm <- fpkm[, c("gene", coldata$sample)]
    design <- model.matrix(~ group, data = coldata)
    cat("> 按列名自动识别分组: TBI", sum(coldata$group == "TBI"),
        " Control", sum(coldata$group == "Control"), "\n")
  } else {
    stop("无法确定样本分组, 请创建 data/gse104687_group.csv (列: sample, group)")
  }
}

cat("=== limma 差异表达 ===\n")
# log2 转换 (FPKM + 1)
mat <- as.matrix(fpkm[, -1])
rownames(mat) <- fpkm$gene
mat <- log2(mat + 1)
mat <- mat[rowSums(mat > 0) >= 3, ]

fit <- lmFit(mat, design)
fit <- eBayes(fit)
# 关键: topTable 的基因名在 rownames 上, 必须在转 data.table 前取出
# (as.data.table 会丢弃 rownames, 之后再取 rownames(dt) 只得到行号)
tt <- topTable(fit, number = Inf, sort.by = "none")
gene_names <- rownames(tt)
dt <- as.data.table(tt)
dt[, gene := gene_names]
cat("gene 列示例:", paste(head(dt$gene, 5), collapse=", "), "\n")
fwrite(dt, file.path(OUT, "bulk_de_all.tsv"))
cat("差异表达基因表已保存\n")

# 加载候选蛋白-基因映射
cand_file <- file.path(OUT, "candidate_proteins_prot_a.tsv")
map_file <- file.path(BASE, "protein_gene_map.tsv")
if (file.exists(cand_file) && file.exists(map_file)) {
  cand <- fread(cand_file)
  map <- fread(map_file)
  cand_genes <- map[id %in% cand$id.exposure, gene]
  cand_genes <- cand_genes[!is.na(cand_genes)]
  cat("候选基因数:", length(unique(cand_genes)), "\n")

  lf_col <- if ("logFC" %in% colnames(dt)) "logFC" else grep("^logFC", colnames(dt), value = TRUE)[1]
  ap_col <- "adj.P.Val"
  # 关键: 用 with=FALSE + 字符向量选列, 避免 data.table 把变量名当字面字符串
  sel <- c("gene", lf_col, ap_col)
  hit <- dt[gene %in% unique(cand_genes), sel, with = FALSE]
  setnames(hit, c("gene", "logFC", "adj_P"))
  hit[, logFC := as.numeric(logFC)]
  hit[, adj_P := as.numeric(adj_P)]
  hit[, fdr := p.adjust(adj_P, method = "BH")]
  hit[, direction := ifelse(logFC > 0, "up", "down")]
  fwrite(hit, file.path(OUT, "bulk_candidate_genes.tsv"))

  cat("\n=== 候选基因在 TBI 脑组织中的表达方向 ===\n")
  print(hit[fdr < 0.1, .(gene, logFC, fdr, direction)], nrowmax = 50)
  n_sig <- sum(hit$fdr < 0.1)
  cat("FDR<0.1 的候选基因数:", n_sig, "/\n", nrow(hit), "\n")

  # 柱状图: 方向分布
  p <- ggplot(hit, aes(x = direction, fill = direction)) +
    geom_bar() +
    scale_fill_manual(values = c("up" = "#d62728", "down" = "#2ca02c")) +
    theme_bw() +
    labs(title = "Candidate genes in TBI brain (bulk RNA-seq)",
         x = "Expression direction", y = "Number of genes")
  ggsave(file.path(FIG, "bulk_candidate_direction.png"), p,
         width = 6, height = 5, dpi = 150)
} else {
  cat("候选蛋白或映射文件不存在, 跳过候选基因验证\n")
}

cat("=== bulk 验证完成 ===\n")
