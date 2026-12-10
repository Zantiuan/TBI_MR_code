# ===== 路径配置（请勿提交任何凭证）=====
# 方式一：cd 到仓库根目录后运行  Rscript scripts/xxx.R
# 方式二：TBI_MR_ROOT=/path/to/repo Rscript scripts/xxx.R
ROOT <- Sys.getenv("TBI_MR_ROOT", unset = ".")
DATA <- file.path(ROOT, "data")
OUT  <- ROOT
FIG  <- file.path(ROOT, "figures")
BASE <- ROOT

# 03_resume_mr.R —— 断点续跑发现阶段 MR
# 读取已保存的部分结果, 只跑缺失蛋白, 合并后生成完整结果表
library(TwoSampleMR)
library(data.table)

FIG  <- file.path(OUT, "figures")
dir.create(FIG, showWarnings = FALSE, recursive = TRUE)
res_file <- file.path(OUT, "mr_summary_prot_a.rds")

iv_list <- readRDS(file.path(OUT, "iv_prot_a.rds"))
iv <- rbindlist(iv_list)
iv <- setnames(iv, c("effect_allele", "other_allele"),
               c("effect_allele.exposure", "other_allele.exposure"))
out <- fread(file.path(DATA, "finn_tbi_outcome.txt.gz"))
out <- out[outcome == "FinnGen_TBI_severe"]

mr_params <- default_parameters(); mr_params$nboot <- 100

run_one <- function(exp_id) {
  e <- iv[id.exposure == exp_id]
  if (nrow(e) < 3) return(NULL)
  h <- suppressWarnings(try(harmonise_data(exposure = e, outcome = out), silent = TRUE))
  if (inherits(h, "try-error") || is.null(h) || nrow(h) < 3) return(NULL)
  m <- suppressWarnings(try(mr(h, parameters = mr_params), silent = TRUE))
  if (inherits(m, "try-error") || !is.data.frame(m) || nrow(m) == 0) return(NULL)
  ivw_row <- m[m$method == "Inverse variance weighted", ]
  if (nrow(ivw_row) == 0) return(NULL)
  getv <- function(method, col) {
    v <- m[m$method == method, ][[col]]
    if (length(v) > 0) suppressWarnings(as.numeric(v[1])) else NA_real_
  }
  het_q <- NA_real_
  het <- suppressWarnings(try(mr_heterogeneity(h), silent = TRUE))
  if (!inherits(het,"try-error") && is.data.frame(het) && nrow(het)>0 && "Q" %in% names(het))
    het_q <- suppressWarnings(as.numeric(het$Q[1]))
  steiger_p <- NA_real_
  st <- suppressWarnings(try(directionality_test(h), silent = TRUE))
  if (!inherits(st,"try-error") && !is.null(st)) {
    if (is.data.frame(st) && nrow(st)>0 && "steiger_pval" %in% names(st))
      steiger_p <- suppressWarnings(as.numeric(st$steiger_pval[1]))
    else if (is.numeric(st)) steiger_p <- suppressWarnings(as.numeric(st[1]))
  }
  data.table(
    id.exposure = exp_id, exposure = e$exposure[1], nsnp = as.integer(sum(h$mr_keep)),
    b_ivw = as.numeric(ivw_row$b[1]), se_ivw = as.numeric(ivw_row$se[1]),
    p_ivw = as.numeric(ivw_row$pval[1]),
    b_egger = getv("MR Egger","b"), b_wm = getv("Weighted median","b"),
    b_mode = getv("Simple mode","b"),
    p_mr_egger = getv("MR Egger","pval"),
    egger_intercept = if ("intercept" %in% names(m)) getv("MR Egger","intercept") else NA_real_,
    p_weighted_median = getv("Weighted median","pval"),
    p_mode = getv("Simple mode","pval"),
    het_q = het_q, steiger_p = steiger_p, presso_p = NA_real_
  )
}

# 读取已保存结果
saved <- if (file.exists(res_file)) readRDS(res_file) else data.table()
done_ids <- if (nrow(saved) > 0) saved$id.exposure else character(0)
all_ids <- unique(iv$id.exposure)
todo <- setdiff(all_ids, done_ids)
cat("已完成:", length(done_ids), " 待跑:", length(todo), "\n")

t0 <- Sys.time()
results <- list()
for (i in seq_along(todo)) {
  r <- run_one(todo[i])
  if (!is.null(r)) results[[length(results)+1]] <- r
  if (i %% 200 == 0) {
    cat(sprintf("  续跑进度 %d/%d, 耗时 %.1f min\n", i, length(todo),
                as.numeric(difftime(Sys.time(), t0, units="mins"))))
    if (length(results) > 0) saveRDS(rbindlist(list(saved, rbindlist(results))), res_file)
  }
}
summ <- rbindlist(list(saved, rbindlist(results)), use.names = TRUE, fill = TRUE)
saveRDS(summ, res_file)
cat(sprintf("合并完成: %d 蛋白 (新增 %d), 耗时 %.1f min\n",
            nrow(summ), length(results), as.numeric(difftime(Sys.time(), t0, units="mins"))))

if (nrow(summ) < 100) stop("蛋白数过少, 检查数据!")

# FDR 校正
summ[, fdr := p.adjust(p_ivw, method = "BH")]
cat("FDR<0.05:", sum(summ$fdr < 0.05, na.rm=TRUE), "\n")
cat("p<0.01:", sum(summ$p_ivw < 0.01, na.rm=TRUE), "\n")

# 保存全部结果表
fwrite(summ[, .(id.exposure, exposure, nsnp, b_ivw, se_ivw, p_ivw, fdr,
                b_egger, b_wm, b_mode, p_mr_egger, egger_intercept,
                p_weighted_median, p_mode, het_q, steiger_p)],
       file.path(OUT, "results", "mr_all_prot_a.tsv"))

# 候选表 (先按严格标准; 03b 脚本会做分层筛选覆盖)
cand <- summ[fdr < 0.05 & (is.na(p_mr_egger) | p_mr_egger >= 0.05), ]
fwrite(cand[, .(id.exposure, exposure, nsnp, b_ivw, se_ivw, p_ivw, fdr,
                b_egger, b_wm, p_mr_egger, egger_intercept,
                p_weighted_median, p_mode, het_q, steiger_p, presso_p)],
       file.path(OUT, "results", "candidate_proteins_prot_a.tsv"))
cat("严格候选数:", nrow(cand), "\n")

# 火山图
library(ggplot2)
vol <- summ[!is.na(p_ivw), .(b_ivw, p_ivw, fdr)]
vol[, significant := fdr < 0.05]
p <- ggplot(vol, aes(x=b_ivw, y=-log10(p_ivw), color=significant)) +
  geom_point(alpha=0.6, size=1.5) + geom_vline(xintercept=0, linetype=2, color="grey50") +
  scale_color_manual(values=c("FALSE"="grey70","TRUE"="#d62728")) + theme_bw() +
  labs(title="Proteome-wide MR: prot-a vs FinnGen TBI", x="Beta (IVW)", y="-log10(p)")
ggsave(file.path(FIG, "volcano_prot_a.png"), p, width=8, height=6, dpi=150)
cat("=== 发现阶段 MR 全部完成 ===\n")
