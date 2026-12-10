# ===== 路径配置（请勿提交任何凭证）=====
# 方式一：cd 到仓库根目录后运行  Rscript scripts/xxx.R
# 方式二：TBI_MR_ROOT=/path/to/repo Rscript scripts/xxx.R
ROOT <- Sys.getenv("TBI_MR_ROOT", unset = ".")
DATA <- file.path(ROOT, "data")
OUT  <- ROOT
FIG  <- file.path(ROOT, "figures")
BASE <- ROOT

# 批量提取 OpenGWAS prot-a / prot-b 的 cis pQTL 工具变量
# tophits 字段: id, trait, chr, position, rsid, ea, nea, eaf, beta, se, p, n
# 转换为 TwoSampleMR 暴露数据格式 (0.6.x: beta.exposure 等)
library(ieugwasr)
library(data.table)
library(TwoSampleMR)


to_mr_exposure <- function(th, id) {
  if (is.null(th) || length(th$rsid) == 0) return(NULL)
  d <- data.table(
    SNP          = th$rsid,
    id.exposure  = id,
    exposure     = unique(th$trait),
    effect_allele = th$ea,
    other_allele  = th$nea,
    beta.exposure = th$beta,
    se.exposure   = th$se,
    eaf.exposure  = th$eaf,
    pval.exposure = th$p,
    samplesize.exposure = th$n,
    chr          = as.integer(th$chr),
    pos          = as.integer(th$position)
  )
  d <- unique(d, by = c("SNP", "effect_allele", "other_allele"))
  d
}

extract_one <- function(id, pval = 1e-5) {
  th <- try(tophits(id = id, pval = pval, clump = 1, r2 = 0.01, kb = 2000), silent = TRUE)
  if (inherits(th, "try-error") || is.null(th)) return(NULL)
  to_mr_exposure(th, id)
}

run_batch <- function(id_file, out_rds, start_chunk = 1, chunk_size = 250, pval = 1e-5) {
  ids <- fread(id_file, header = FALSE)$V1
  n <- length(ids)
  all_iv <- list()
  ok <- 0; fail <- 0
  for (i in seq(start_chunk, by = chunk_size, length.out = ceiling(n / chunk_size))) {
    idx <- seq(i, min(i + chunk_size - 1, n))
    batch <- lapply(ids[idx], extract_one, pval = pval)
    batch <- Filter(Negate(is.null), batch)
    all_iv <- c(all_iv, batch)
    ok <- ok + length(batch)
    fail <- fail + (length(idx) - length(batch))
    cat(sprintf("[%s] chunk %d-%d done | success %d / %d | fail %d\n",
                format(Sys.time(), "%H:%M:%S"), i, min(i + chunk_size - 1, n), ok, n, fail))
    saveRDS(all_iv, out_rds)
    Sys.sleep(0.3)
  }
  cat(sprintf("FINAL %s: success %d / %d, fail %d\n", out_rds, ok, n, fail))
  invisible(all_iv)
}

# prot-a 发现队列
args <- commandArgs(trailingOnly = TRUE)
mode <- if (length(args) > 0 && args[1] == "prot_b") "prot_b" else "prot_a"

if (mode == "prot_a") {
  run_batch(file.path(DATA, "prot_a_ids.txt"),
            file.path(OUT, "iv_prot_a.rds"),
            start_chunk = if (length(args) > 1) as.integer(args[2]) else 1)
} else {
  run_batch(file.path(DATA, "prot_b_ids.txt"),
            file.path(OUT, "iv_prot_b.rds"),
            start_chunk = if (length(args) > 1) as.integer(args[2]) else 1)
}
