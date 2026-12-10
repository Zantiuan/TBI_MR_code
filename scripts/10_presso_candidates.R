# ===== 路径配置（请勿提交任何凭证）=====
# 方式一：cd 到仓库根目录后运行  Rscript scripts/xxx.R
# 方式二：TBI_MR_ROOT=/path/to/repo Rscript scripts/xxx.R
ROOT <- Sys.getenv("TBI_MR_ROOT", unset = ".")
DATA <- file.path(ROOT, "data")
OUT  <- ROOT
FIG  <- file.path(ROOT, "figures")
BASE <- ROOT

# 10_presso_candidates.R
# 对 15 个候选蛋白补做 MR-PRESSO 全局检验 + 离群检验 + 畸变检验
suppressMessages({library(TwoSampleMR); library(data.table); library(MRPRESSO)})


iv   <- rbindlist(readRDS(file.path(OUT, "iv_prot_a.rds")))
iv   <- setnames(iv, c("effect_allele", "other_allele"),
                c("effect_allele.exposure", "other_allele.exposure"))
out  <- fread(file.path(DATA, "finn_tbi_outcome.txt.gz"))
out  <- out[outcome == "FinnGen_TBI_severe"]
cand <- fread(file.path(OUT, "results", "candidate_proteins_prot_a.tsv"))
cat("候选蛋白数:", nrow(cand), "\n")

run_presso <- function(exp_id, exposure_name) {
  e <- iv[id.exposure == exp_id]
  if (nrow(e) < 5) return(NULL)
  h <- suppressWarnings(try(harmonise_data(exposure = e, outcome = out), silent = TRUE))
  if (inherits(h, "try-error") || nrow(h) < 5) {
    cat("  [跳过]", exp_id, "harmonise 失败\n")
    return(NULL)
  }
  r <- suppressWarnings(try(
    mr_presso(BetaOutcome  = "beta.outcome",
              BetaExposure = "beta.exposure",
              SdOutcome    = "se.outcome",
              SdExposure   = "se.exposure",
              data         = as.data.frame(h),
              OUTLIERtest  = TRUE,
              DISTORTIONtest = TRUE,
              SignifThreshold = 0.05,
              NbDistribution  = 1000,
              seed           = 12345), silent = TRUE))
  if (inherits(r, "try-error")) {
    cat("  [错误]", exp_id, attr(r, "condition")$message, "\n")
    return(NULL)
  }
  pr <- r[["MR-PRESSO results"]]
  gt_p <- as.numeric(pr[["Global Test"]]$Pvalue)
  gt_p <- if (is.na(gt_p) && is.character(pr[["Global Test"]]$Pvalue))
    as.numeric(substr(pr[["Global Test"]]$Pvalue, 2, nchar(pr[["Global Test"]]$Pvalue))) else gt_p
  ot <- pr[["Outlier Test"]]
  n_out <- if (!is.null(ot)) sum(as.numeric(ot$Pvalue) <= 0.05, na.rm = TRUE) else 0L
  dt_test <- pr[["Distortion Test"]]
  dist_p <- if (!is.null(dt_test) && !is.null(dt_test$Pvalue))
    as.numeric(dt_test$Pvalue) else NA_real_
  mr_res <- r[["Main MR results"]]
  corr <- mr_res[mr_res$`MR Analysis` == "Outlier-corrected", ]
  data.table(
    id.exposure = exp_id, exposure = exposure_name,
    nsnp_presso = nrow(h),
    presso_global_p = ifelse(is.na(gt_p), NA_real_, as.numeric(gt_p)),
    presso_outlier_n = as.integer(n_out),
    presso_distortion_p = dist_p,
    presso_corrected_beta = if (nrow(corr) > 0) suppressWarnings(as.numeric(corr$`Causal Estimate`[1])) else NA_real_,
    presso_corrected_p    = if (nrow(corr) > 0) suppressWarnings(as.numeric(corr$`P-value`[1])) else NA_real_
  )
}

cat("=== 开始 MR-PRESSO (15 蛋白, 预计约 15 分钟) ===\n")
res_list <- lapply(seq_len(nrow(cand)), function(i) {
  cat("[", i, "]", cand$id.exposure[i], cand$exposure[i], "...\n", sep = "")
  run_presso(cand$id.exposure[i], cand$exposure[i])
})
res <- rbindlist(Filter(Negate(is.null), res_list))
saveRDS(res, file.path(OUT, "results", "presso_prot_a.rds"))
fwrite(res, file.path(OUT, "results", "presso_prot_a.tsv"))

# 合并进候选表
cand2 <- merge(cand, res, by = c("id.exposure", "exposure"), all.x = TRUE)
fwrite(cand2, file.path(OUT, "results", "candidate_proteins_prot_a.tsv"))
cat("\n=== MR-PRESSO 完成 ===\n")
cat("全局检验 P<0.05 的蛋白数:", sum(res$presso_global_p < 0.05, na.rm = TRUE), "/", nrow(res), "\n")
print(res[, .(id.exposure, exposure, nsnp_presso, presso_global_p, presso_outlier_n, presso_corrected_beta)])
