# ===== 路径配置（请勿提交任何凭证）=====
# 方式一：cd 到仓库根目录后运行  Rscript scripts/xxx.R
# 方式二：TBI_MR_ROOT=/path/to/repo Rscript scripts/xxx.R
ROOT <- Sys.getenv("TBI_MR_ROOT", unset = ".")
DATA <- file.path(ROOT, "data")
OUT  <- ROOT
FIG  <- file.path(ROOT, "figures")
BASE <- ROOT

# 12_sc_expression_context.R
# GSE209552 单核数据: 候选基因的脑组织表达语境证据
# (处理后矩阵无细胞类型注释, 故做表达检测/脑区一致性, 不做细胞类型定位)
suppressMessages({library(data.table)})


cnt  <- fread(file.path(DATA, "GSE209552_TBI_gene_count.csv.gz"))
sample_cols <- names(cnt)[-(1:7)]
cat("样本:", sample_cols, "\n")
# 脑区标签: LF / RF / IFP
region <- sub("_.*", "", sub("^DA", "DA", sample_cols))
# 从样本名提取区域缩写: nr2_LF -> LF, nr16_RF -> RF, nr11_IFP -> IFP
reg <- sapply(sample_cols, function(s) {
  m <- regmatches(s, regexpr("_(LF|RF|IFP)", s))
  if (length(m) > 0) sub("_", "", m) else "Other"
})
cat("区域标签:", paste(names(reg), reg, collapse = " | "), "\n")
grp <- ifelse(grepl("ctrl", sample_cols, ignore.case = TRUE), "Control", "TBI")

mat <- as.matrix(cnt[, sample_cols, with = FALSE])
rownames(mat) <- cnt$Geneid
mat <- mat[!is.na(rownames(mat)), ]
# log2-CPM (与 07 脚本一致)
lib <- colSums(mat)
cpm <- t(t(mat) / lib) * 1e6
logcpm <- log2(cpm + 1)

cand <- fread(file.path(OUT, "results", "candidate_proteins_prot_a.tsv"))
pmap <- fread(file.path(OUT, "protein_gene_map.tsv"))
cg <- merge(cand[, .(id.exposure, exposure)], pmap[, .(id, gene)],
            by.x = "id.exposure", by.y = "id", all.x = TRUE)
cg <- cg[!is.na(gene)]

rows <- list()
for (i in seq_len(nrow(cg))) {
  g <- cg$gene[i]
  if (!(g %in% rownames(logcpm))) {
    rows[[length(rows) + 1]] <- data.table(
      gene = g, exposure = cg$exposure[i], detected = FALSE,
      mean_logcpm = NA_real_, n_samples_detected = 0L,
      mean_tbi = NA_real_, mean_ctrl = NA_real_,
      regional_consistency = NA_character_)
    next
  }
  v <- logcpm[g, ]
  det <- v > 1  # log2(CPM+1) > 1 即 CPM > 1
  mean_l <- mean(v, na.rm = TRUE)
  n_det <- sum(det)
  v_tbi <- v[grp == "TBI"]
  v_ctl <- v[grp == "Control"]
  # 脑区一致性: 各区域内样本间表达是否均高于阈值
  reg_stats <- sapply(unique(reg), function(rg) {
    idx <- names(reg)[reg == rg]
    if (all(v[idx] > 1, na.rm = TRUE)) "all_regions" else if (any(v[idx] > 1, na.rm = TRUE)) "partial" else "none"
  })
  consistency <- if (all(reg_stats == "all_regions")) "all regions expressed"
                  else if (sum(reg_stats == "all_regions") + sum(reg_stats == "partial") > 0)
                    paste(names(reg_stats)[reg_stats != "none"],
                          vapply(names(reg_stats)[reg_stats != "none"], function(x) reg_stats[x], character(1)),
                          collapse = "; ")
                  else "not detected"
  rows[[length(rows) + 1]] <- data.table(
    gene = g, exposure = cg$exposure[i], detected = TRUE,
    mean_logcpm = mean_l, n_samples_detected = as.integer(n_det),
    mean_tbi = mean(v_tbi, na.rm = TRUE), mean_ctrl = mean(v_ctl, na.rm = TRUE),
    regional_consistency = consistency)
}
res <- rbindlist(rows)
fwrite(res, file.path(OUT, "results", "sc_expression_context.tsv"))
cat("\n=== 单核表达语境分析完成 ===\n")
cat("在脑核样本中可检出(mean log2CPM>1)的基因数:", sum(res$detected & res$mean_logcpm > 1), "/", nrow(res), "\n")
print(res[, .(gene, mean_logcpm, n_samples_detected, mean_tbi, mean_ctrl, regional_consistency)])
