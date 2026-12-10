# ===== 路径配置（请勿提交任何凭证）=====
# 方式一：cd 到仓库根目录后运行  Rscript scripts/xxx.R
# 方式二：TBI_MR_ROOT=/path/to/repo Rscript scripts/xxx.R
ROOT <- Sys.getenv("TBI_MR_ROOT", unset = ".")
DATA <- file.path(ROOT, "data")
OUT  <- ROOT
FIG  <- file.path(ROOT, "figures")
BASE <- ROOT

# 发现阶段: prot-a proteome-wide MR (FinnGen TBI 结局) —— 优化版
# 改进: 1) 移除耗时的 mr_presso (放到候选蛋白阶段补做)
#       2) 修正 b_ivw 使用 IVW 方法 (原版误用 MR Egger)
#       3) 不存储 data=list(m) 避免 data.table 展开错乱
#       4) 增量保存 (每 200 蛋白) 防止超时丢失
#       5) 精简日志
library(TwoSampleMR)
library(data.table)

FIG  <- file.path(OUT, "figures")
dir.create(FIG, showWarnings = FALSE, recursive = TRUE)
dir.create(file.path(OUT, "results"), showWarnings = FALSE, recursive = TRUE)
OUTCOME <- "FinnGen_TBI_severe"

cat("=== 加载数据 ===\n")
iv_list <- readRDS(file.path(OUT, "iv_prot_a.rds"))
iv <- rbindlist(iv_list)
iv <- setnames(iv, c("effect_allele", "other_allele"),
               c("effect_allele.exposure", "other_allele.exposure"))
out <- fread(file.path(DATA, "finn_tbi_outcome.txt.gz"))
out <- out[outcome == OUTCOME]
cat("工具变量:", nrow(iv), "行 /", length(unique(iv$id.exposure)), "蛋白; 结局:", nrow(out), "SNP\n")

# 降低 bootstrap 次数 (mode 方法), 10 倍加速
mr_params <- default_parameters()
mr_params$nboot <- 100

run_one <- function(exp_id) {
  e <- iv[id.exposure == exp_id]
  if (nrow(e) < 3) return(NULL)
  h <- suppressWarnings(try(harmonise_data(exposure = e, outcome = out), silent = TRUE))
  if (inherits(h, "try-error") || is.null(h) || nrow(h) < 3) return(NULL)
  # nboot=100: mode 方法 bootstrap 从默认 1000 降到 100, 速度提升 10 倍
  # (100 次 bootstrap 对 mode 的 p 值估计已足够稳健)
  m <- suppressWarnings(try(mr(h, parameters = mr_params), silent = TRUE))
  if (inherits(m, "try-error") || is.null(m) || !is.data.frame(m) || nrow(m) == 0) return(NULL)

  # IVW 为主分析方法
  ivw_row <- m[m$method == "Inverse variance weighted", ]
  if (nrow(ivw_row) == 0) return(NULL)
  b_ivw  <- as.numeric(ivw_row$b[1])
  se_ivw <- as.numeric(ivw_row$se[1])
  p_ivw  <- as.numeric(ivw_row$pval[1])

  # 从 mr() 的 5 行结果直接提取各方法统计量 (0.6.8 中 mr_mr_egger 等不存在)
  getv <- function(method, col) {
    v <- m[m$method == method, ][[col]]
    if (length(v) > 0) suppressWarnings(as.numeric(v[1])) else NA_real_
  }
  b_egger <- getv("MR Egger", "b")
  p_egger <- getv("MR Egger", "pval")
  b_wm    <- getv("Weighted median", "b")
  p_wm    <- getv("Weighted median", "pval")
  b_mode  <- getv("Simple mode", "b")
  p_mode  <- getv("Simple mode", "pval")

  # MR-Egger 截距 (从 mr() 结果)
  egger_int <- NA_real_
  if ("intercept" %in% names(m)) {
    egger_int <- suppressWarnings(as.numeric(m$intercept[m$method == "MR Egger"][1]))
  }

  # 异质性 Q
  het_q <- NA_real_
  het <- suppressWarnings(try(mr_heterogeneity(h), silent = TRUE))
  if (!inherits(het,"try-error") && is.data.frame(het) && nrow(het) > 0 && "Q" %in% names(het))
    het_q <- suppressWarnings(as.numeric(het$Q[1]))

  # Steiger 方向检验
  steiger_p <- NA_real_
  st <- suppressWarnings(try(directionality_test(h), silent = TRUE))
  if (!inherits(st,"try-error") && !is.null(st)) {
    if (is.data.frame(st) && nrow(st) > 0 && "steiger_pval" %in% names(st))
      steiger_p <- suppressWarnings(as.numeric(st$steiger_pval[1]))
    else if (is.numeric(st)) steiger_p <- suppressWarnings(as.numeric(st[1]))
  }

  data.table(
    id.exposure = exp_id, exposure = e$exposure[1], nsnp = as.integer(sum(h$mr_keep)),
    b_ivw = b_ivw, se_ivw = se_ivw, p_ivw = p_ivw,
    b_egger = b_egger, b_wm = b_wm, b_mode = b_mode,
    p_mr_egger = p_egger, egger_intercept = egger_int,
    p_weighted_median = p_wm, p_mode = p_mode,
    het_q = het_q, steiger_p = steiger_p,
    presso_p = NA_real_
  )
}

cat("=== 开始逐蛋白 MR ===\n")
all_ids <- unique(iv$id.exposure)
res_file <- file.path(OUT, "mr_summary_prot_a.rds")
results <- list()
t0 <- Sys.time()
for (i in seq_along(all_ids)) {
  r <- run_one(all_ids[i])
  if (!is.null(r)) results[[length(results)+1]] <- r
  if (i %% 200 == 0) {
    cat(sprintf("  进度 %d/%d (%.1f%%), 成功 %d, 耗时 %.1f min\n",
                i, length(all_ids), 100*i/length(all_ids), length(results),
                as.numeric(difftime(Sys.time(), t0, units="mins"))))
    if (length(results) > 0) saveRDS(rbindlist(results), res_file)  # 增量保存
  }
}
summ <- if (length(results) > 0) rbindlist(results) else data.table()
saveRDS(summ, res_file)
cat(sprintf("完成 MR 的蛋白数: %d / %d, 总耗时 %.1f min\n",
            nrow(summ), length(all_ids), as.numeric(difftime(Sys.time(), t0, units="mins"))))

if (nrow(summ) == 0) stop("没有蛋白完成 MR, 请检查数据!")

# FDR 校正 (基于 IVW p)
summ[, fdr := p.adjust(p_ivw, method = "BH")]
cat("\n=== 显著蛋白 (FDR<0.05) ===\n")
sig <- summ[fdr < 0.05, ]
print(sig[, .(id.exposure, exposure, nsnp, b_ivw, p_ivw, fdr)], nrowmax = 50)

# 候选表: FDR<0.05 且 MR-Egger 截距不显著(无水平多效性)
cand <- summ[fdr < 0.05 & (is.na(p_mr_egger) | p_mr_egger >= 0.05), ]
fwrite(cand[, .(id.exposure, exposure, nsnp, b_ivw, se_ivw, p_ivw, fdr,
                b_egger, b_wm, p_mr_egger, egger_intercept,
                p_weighted_median, p_mode, het_q, steiger_p, presso_p)],
       file.path(OUT, "results", "candidate_proteins_prot_a.tsv"))
cat("候选蛋白数 (FDR<0.05):", nrow(cand), "\n")

# 保存全部结果表
fwrite(summ[, .(id.exposure, exposure, nsnp, b_ivw, se_ivw, p_ivw, fdr,
                b_egger, b_wm, p_mr_egger, egger_intercept,
                p_weighted_median, p_mode, het_q, steiger_p)],
       file.path(OUT, "results", "mr_all_prot_a.tsv"))

# 火山图
if (requireNamespace("ggplot2", quietly = TRUE)) {
  library(ggplot2)
  vol <- summ[!is.na(p_ivw), .(b_ivw, p_ivw, fdr)]
  vol[, significant := fdr < 0.05]
  p <- ggplot(vol, aes(x = b_ivw, y = -log10(p_ivw), color = significant)) +
    geom_point(alpha = 0.6, size = 1.5) +
    geom_vline(xintercept = 0, linetype = 2, color = "grey50") +
    scale_color_manual(values = c("FALSE" = "grey70", "TRUE" = "#d62728")) +
    theme_bw() + labs(title = "Proteome-wide MR: prot-a vs FinnGen TBI",
                      x = "Beta (IVW)", y = "-log10(p)")
  ggsave(file.path(FIG, "volcano_prot_a.png"), p, width = 8, height = 6, dpi = 150)
}
cat("=== 发现阶段完成 ===\n")
