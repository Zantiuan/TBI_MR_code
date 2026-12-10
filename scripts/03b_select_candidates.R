# ===== 路径配置（请勿提交任何凭证）=====
# 方式一：cd 到仓库根目录后运行  Rscript scripts/xxx.R
# 方式二：TBI_MR_ROOT=/path/to/repo Rscript scripts/xxx.R
ROOT <- Sys.getenv("TBI_MR_ROOT", unset = ".")
DATA <- file.path(ROOT, "data")
OUT  <- ROOT
FIG  <- file.path(ROOT, "figures")
BASE <- ROOT

# 候选蛋白分层筛选 (在 03 发现阶段完成后运行)
# 策略: 优先 FDR<0.05; 若为空则用名义显著 p<0.01 + 多方法方向一致 + 敏感性通过
library(data.table)


summ <- fread(file.path(OUT, "results", "mr_all_prot_a.tsv"))
cat("总蛋白数:", nrow(summ), "\n")
cat("FDR<0.05:", sum(summ$fdr < 0.05, na.rm = TRUE), "\n")
cat("FDR<0.10:", sum(summ$fdr < 0.10, na.rm = TRUE), "\n")
cat("p<0.01:", sum(summ$p_ivw < 0.01, na.rm = TRUE), "\n")

# 方向一致性: IVW / MR-Egger / Weighted median 三者同向
summ[, dir_consistent := {
  s <- sign(c(b_ivw, b_egger, b_wm))
  s <- s[!is.na(s)]
  length(s) >= 2 && all(s == s[1])
}, by = seq_len(nrow(summ))]

# 敏感性通过: MR-Egger 截距 p>=0.05 (无水平多效性) 且 Steiger 方向正确
summ[, sens_pass := (is.na(p_mr_egger) | p_mr_egger >= 0.05) &
                     (is.na(steiger_p) | steiger_p < 0.05)]

# 分层 Tier 1: FDR<0.05
t1 <- summ[fdr < 0.05 & sens_pass, ]
# Tier 2: FDR<0.10 或 p<0.01, 且方向一致 + 敏感性通过
t2 <- summ[(fdr < 0.10 | p_ivw < 0.01) & dir_consistent & sens_pass &
           !(id.exposure %in% t1$id.exposure), ]
# Tier 3: p<0.05 且方向一致 (探索性, 仅在 1+2 为空时)
t3 <- summ[p_ivw < 0.05 & dir_consistent & sens_pass &
           !(id.exposure %in% c(t1$id.exposure, t2$id.exposure)), ]

cat("Tier1 (FDR<0.05):", nrow(t1), "\n")
cat("Tier2 (FDR<0.10 or p<0.01 + 方向一致):", nrow(t2), "\n")
cat("Tier3 (p<0.05 + 方向一致, 探索性):", nrow(t3), "\n")

# 选择候选: 优先 Tier1, 否则 Tier1+Tier2, 仍为空则用 Tier3
if (nrow(t1) >= 3) {
  cand <- t1; tier <- "Tier1 FDR<0.05"
} else if (nrow(t1) + nrow(t2) >= 3) {
  cand <- rbind(t1, t2); tier <- "Tier1+Tier2"
} else {
  cand <- rbind(t1, t2, t3[1:min(10, nrow(t3))]); tier <- "Tier1+2+3 (exploratory)"
}
cat("最终候选策略:", tier, " 候选数:", nrow(cand), "\n")

# 按 p 值排序, 限制最多 15 个 (下游分析可行)
setorder(cand, p_ivw)
if (nrow(cand) > 15) cand <- cand[1:15]

cand[, tier := tier]
fwrite(cand, file.path(OUT, "results", "candidate_proteins_prot_a.tsv"))
cat("已写出候选蛋白:", nrow(cand), "\n")
print(cand[, .(id.exposure, exposure, nsnp, b_ivw, p_ivw, fdr, dir_consistent, sens_pass)])
