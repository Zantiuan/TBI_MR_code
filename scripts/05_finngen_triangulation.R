# ===== 路径配置（请勿提交任何凭证）=====
# 方式一：cd 到仓库根目录后运行  Rscript scripts/xxx.R
# 方式二：TBI_MR_ROOT=/path/to/repo Rscript scripts/xxx.R
ROOT <- Sys.getenv("TBI_MR_ROOT", unset = ".")
DATA <- file.path(ROOT, "data")
OUT  <- ROOT
FIG  <- file.path(ROOT, "figures")
BASE <- ROOT

# FinnGen 三角验证: 候选蛋白 -> GAIN TBI 结局 vs FinnGen TBI 结局 方向一致性
# 数据: finn-b-TRAUMBRAIN_NONCONCUS (OpenGWAS 公开, 按 SNP 查询)
library(ieugwasr)
library(TwoSampleMR)
library(data.table)


FINN_ID <- "finn-b-TRAUMBRAIN_NONCONCUS"
GAIN_OUTCOME <- "GAIN_TBI_6m_GOSE_unfavorable"

cand <- fread(file.path(OUT, "results", "candidate_proteins_prot_a.tsv"))
iv_list <- readRDS(file.path(OUT, "iv_prot_a.rds"))
iv <- rbindlist(iv_list)
iv <- setnames(iv, c("effect_allele", "other_allele"),
               c("effect_allele.exposure", "other_allele.exposure"))
cat("候选蛋白数:", nrow(cand), "\n")

# 收集候选蛋白的全部 IV SNP
cand_ids <- cand$id.exposure
iv_cand <- iv[id.exposure %in% cand_ids]
cat("候选蛋白 IV SNP 数(去重前):", nrow(iv_cand), "\n")
snps <- unique(iv_cand$SNP)
cat("去重 SNP 数:", length(snps), "\n")

# 分批查询 FinnGen (每批 500, 只保留精确匹配 target_snp==rsid 且 proxy==FALSE)
cat("=== 查询 FinnGen ===\n")
finn <- rbindlist(lapply(split(snps, ceiling(seq_along(snps) / 500)), function(batch) {
  r <- try(associations(variants = as.character(batch), id = FINN_ID), silent = TRUE)
  if (inherits(r, "try-error") || is.null(r) || nrow(r) == 0) return(NULL)
  d <- as.data.table(r)
  d <- d[rsid %in% batch & (is.na(proxy) | !proxy)]
  d
}))
if (is.null(finn) || nrow(finn) == 0) {
  cat("FinnGen 查询失败，跳过三角验证\n")
  quit(save = "no", status = 1)
}
cat("FinnGen 匹配 SNP 行数:", nrow(finn), "\n")

# 转换 FinnGen 结局为 TwoSampleMR 格式
finn <- setnames(finn, c("rsid", "beta"), c("SNP", "beta.outcome"))
finn[, c("se.outcome", "effect_allele.outcome", "other_allele.outcome",
         "eaf.outcome", "pval.outcome", "samplesize.outcome")] <-
  finn[, .(se, ea, nea, eaf, p, n)]
finn[, c("id.outcome", "outcome") := list("FINN_TBI", "FINN_TBI")]
finn[, chr := as.integer(chr)]
finn[, pos := as.integer(position)]
saveRDS(finn, file.path(DATA, "finn_tbi.rds"))
cat("FinnGen 结局表已保存\n")

gain <- fread(file.path(DATA, "gain_outcome.txt.gz"))
gain <- gain[phenotype == GAIN_OUTCOME]
gain <- setnames(gain, c("TRUE.beta", "TRUE.se", "effect_allele", "other_allele",
                         "eaf", "pval", "samplesize"),
                c("beta.outcome", "se.outcome", "effect_allele.outcome",
                  "other_allele.outcome", "eaf.outcome", "pval.outcome",
                  "samplesize.outcome"))
gain[, c("id.outcome", "outcome") := list(GAIN_OUTCOME, GAIN_OUTCOME)]

run_triangulate <- function(exp_id) {
  e <- iv[id.exposure == exp_id]
  if (nrow(e) < 3) return(NULL)
  # GAIN
  h1 <- try(harmonise_data(exposure = e, outcome = gain), silent = TRUE)
  m1 <- if (!inherits(h1, "try-error") && nrow(h1) >= 3) mr(h1) else NULL
  # FinnGen
  o2 <- finn[SNP %in% e$SNP]
  if (nrow(o2) < 3) return(NULL)
  h2 <- try(harmonise_data(exposure = e, outcome = o2), silent = TRUE)
  m2 <- if (!inherits(h2, "try-error") && nrow(h2) >= 3) mr(h2) else NULL
  b1 <- if (!is.null(m1)) as.numeric(m1$b[m1$method == "MR Egger"][1]) else NA_real_
  p1 <- if (!is.null(m1)) as.numeric(m1$pval[m1$method == "MR Egger"][1]) else NA_real_
  b2 <- if (!is.null(m2)) as.numeric(m2$b[m2$method == "MR Egger"][1]) else NA_real_
  p2 <- if (!is.null(m2)) as.numeric(m2$pval[m2$method == "MR Egger"][1]) else NA_real_
  same_dir <- if (!is.na(b1) && !is.na(b2)) sign(b1) == sign(b2) else NA
  data.table(id.exposure = exp_id, b_gain = b1, p_gain = p1,
             b_finn = b2, p_finn = p2, same_direction = same_dir)
}

cat("=== 三角验证 ===\n")
res <- lapply(cand$id.exposure, run_triangulate)
res <- rbindlist(Filter(Negate(is.null), res))
saveRDS(res, file.path(OUT, "triangulation_finngen.rds"))
cat("\n=== 方向一致性 ===\n")
print(res, nrowmax = 50)
if (nrow(res) > 0) cat("一致比例:", mean(res$same_direction, na.rm = TRUE), "\n")
fwrite(res, file.path(OUT, "results", "triangulation_finngen.tsv"))
cat("=== 三角验证完成 ===\n")
