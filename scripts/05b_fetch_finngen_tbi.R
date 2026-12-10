# ===== 路径配置（请勿提交任何凭证）=====
# 方式一：cd 到仓库根目录后运行  Rscript scripts/xxx.R
# 方式二：TBI_MR_ROOT=/path/to/repo Rscript scripts/xxx.R
ROOT <- Sys.getenv("TBI_MR_ROOT", unset = ".")
DATA <- file.path(ROOT, "data")
OUT  <- ROOT
FIG  <- file.path(ROOT, "figures")
BASE <- ROOT

# 05b_fetch_finngen_tbi.R
# 获取 FinnGen TBI (finn-b-TRAUMBRAIN_NONCONCUS) 全量结局数据
# 使用 ieugwasr::associations() 直接调用, 30 SNP/批 (已验证稳定)
library(TwoSampleMR)
library(ieugwasr)
library(data.table)
library(jsonlite)

DATA  <- file.path(OUT, "data")

FINN_ID <- "finn-b-TRAUMBRAIN_NONCONCUS"
BATCH   <- 30  # 已验证稳定的批次大小

cat("=== 加载 prot-a IV SNP ===\n")
iv_list <- readRDS(file.path(OUT, "iv_prot_a.rds"))
iv <- rbindlist(iv_list)
iv_snps <- unique(iv$SNP)
all_iv_snps <- unique(iv$SNP)
cat("唯一 SNP 数:", length(iv_snps), "\n")

out_file <- file.path(DATA, "finn_tbi_outcome.txt.gz")

# 断点续传
if (file.exists(out_file)) {
  cat("已有结果文件, 检查进度...\n")
  existing <- fread(out_file)
  cat("已有行数:", nrow(existing), "\n")
  done_snps <- unique(existing$SNP)
  iv_snps <- setdiff(iv_snps, done_snps)
  cat("剩余 SNP 数:", length(iv_snps), "\n")
} else {
  existing <- NULL
}

cat("开始查询 FinnGen TBI (", BATCH, " SNP/批) ...\n", sep="")
n_batches <- ceiling(length(iv_snps) / BATCH)
cat("总批数:", n_batches, "\n")

all_rows <- list()
if (!is.null(existing) && nrow(existing) > 0) {
  all_rows[[length(all_rows) + 1]] <- existing
}

fetch_batch <- function(batch) {
  # 最多重试 3 次, 指数退避避免限流
  for (attempt in 1:3) {
    raw_res <- try(associations(variants = batch, id = FINN_ID), silent = TRUE)

    if (inherits(raw_res, "try-error")) {
      cat("  尝试", attempt, ": 请求错误\n")
      Sys.sleep(15 * attempt)
      next
    }

    # associations() 可能返回 data.frame 或 response 对象
    if (is.data.frame(raw_res)) {
      return(raw_res)
    } else if (class(raw_res)[1] == "response") {
      j <- try(fromJSON(rawToChar(raw_res$content)), silent = TRUE)
      if (inherits(j, "try-error")) {
        cat("  尝试", attempt, ": JSON 解析错误\n")
        Sys.sleep(15 * attempt)
        next
      }
      if (is.data.frame(j)) {
        return(j)
      } else if (is.list(j) && "message" %in% names(j)) {
        cat("  尝试", attempt, ": API 限流或错误:", substr(j$message, 1, 80), "\n")
        Sys.sleep(15 * attempt)
        next
      }
    }
    Sys.sleep(15 * attempt)
  }
  return(NULL)
}

for (i in seq(1, n_batches)) {
  batch <- iv_snps[(i - 1) * BATCH + 1 : min(i * BATCH, length(iv_snps))]

  res_df <- fetch_batch(batch)

  if (is.null(res_df) || nrow(res_df) == 0) {
    cat("批次", i, "/", n_batches, ": 无数据, 跳过\n")
    next
  }

  # 保留精确匹配
  res_df <- res_df[res_df$rsid %in% batch, ]
  if (nrow(res_df) > 0) {
    all_rows[[length(all_rows) + 1]] <- res_df
  }

  n_total <- sum(vapply(all_rows, function(x) if (is.data.frame(x) && !is.null(x)) nrow(x) else 0L, 0L))
  cat("批次", i, "/", n_batches, ": 本批匹配", nrow(res_df), "行, 累计", n_total, "行\n")

  # 请求间隔, 避免 API 限流
  Sys.sleep(3)

  # 每 10 批保存一次中间结果, 防止中断
  if (i %% 10 == 0 && length(all_rows) > 0) {
    interim <- rbindlist(all_rows, fill = TRUE)
    interim <- setnames(interim,
                        c("rsid", "ea", "nea", "eaf", "beta", "se", "p", "n"),
                        c("SNP", "effect_allele.outcome", "other_allele.outcome",
                          "eaf.outcome", "beta.outcome", "se.outcome",
                          "pval.outcome", "samplesize.outcome"))
    interim[, c("id.outcome", "outcome") := list(FINN_ID, "FinnGen_TBI_severe")]
    interim <- interim[, .(SNP, id.outcome, outcome, beta.outcome, se.outcome,
                           effect_allele.outcome, other_allele.outcome,
                           eaf.outcome, pval.outcome, samplesize.outcome)]
    fwrite(interim, out_file)
  }
}

if (length(all_rows) > 0) {
  finn <- rbindlist(all_rows, fill = TRUE)
  finn <- setnames(finn,
                   c("rsid", "ea", "nea", "eaf", "beta", "se", "p", "n"),
                   c("SNP", "effect_allele.outcome", "other_allele.outcome",
                     "eaf.outcome", "beta.outcome", "se.outcome",
                     "pval.outcome", "samplesize.outcome"))
  finn[, c("id.outcome", "outcome") := list(FINN_ID, "FinnGen_TBI_severe")]
  finn <- finn[, .(SNP, id.outcome, outcome, beta.outcome, se.outcome,
                   effect_allele.outcome, other_allele.outcome,
                   eaf.outcome, pval.outcome, samplesize.outcome)]
  fwrite(finn, out_file)
  cat("\n=== 完成 ===\n")
  cat("FinnGen TBI 结局 SNP 行数:", nrow(finn), "\n")
  cat("覆盖 prot-a IV SNP 的比例:",
      round(nrow(finn) / length(all_iv_snps) * 100, 2), "%\n")
} else {
  cat("未获取到任何 FinnGen 数据!\n")
}
cat("DONE\n")
