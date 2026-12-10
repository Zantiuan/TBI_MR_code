# ===== 路径配置（请勿提交任何凭证）=====
# 方式一：cd 到仓库根目录后运行  Rscript scripts/xxx.R
# 方式二：TBI_MR_ROOT=/path/to/repo Rscript scripts/xxx.R
ROOT <- Sys.getenv("TBI_MR_ROOT", unset = ".")
DATA <- file.path(ROOT, "data")
OUT  <- ROOT
FIG  <- file.path(ROOT, "figures")
BASE <- ROOT

# 05_triangulation_gain.R
# 三角验证: 候选蛋白在 FinnGen TBI (主结局) vs GAIN TBI 结局的 MR 方向一致性
# FinnGen TBI 数据已从 05b 脚本下载 (finn_tbi_outcome.txt.gz), 无需再调用 API
library(TwoSampleMR)
library(data.table)


FINN_OUTCOME <- "FinnGen_TBI_severe"
GAIN_OUTCOME <- "GAIN_TBI_6m_GOSE_unfavorable"

cat("=== 加载数据 ===\n")
cand <- fread(file.path(OUT, "results", "candidate_proteins_prot_a.tsv"))
cat("候选蛋白数:", nrow(cand), "\n")

iv_list <- readRDS(file.path(OUT, "iv_prot_a.rds"))
iv <- rbindlist(iv_list)
iv <- setnames(iv, c("effect_allele", "other_allele"),
               c("effect_allele.exposure", "other_allele.exposure"))

# FinnGen TBI 结局 (已下载)
finn <- fread(file.path(DATA, "finn_tbi_outcome.txt.gz"))
finn <- finn[outcome == FINN_OUTCOME]
cat("FinnGen TBI 结局 SNP 行数:", nrow(finn), "\n")

# GAIN TBI 结局 (已下载)
gain <- fread(file.path(DATA, "gain_outcome.txt.gz"))
gain <- gain[phenotype == GAIN_OUTCOME]
gain <- setnames(gain, c("TRUE.beta", "TRUE.se", "effect_allele", "other_allele",
                         "eaf", "pval", "samplesize"),
                c("beta.outcome", "se.outcome", "effect_allele.outcome",
                  "other_allele.outcome", "eaf.outcome", "pval.outcome",
                  "samplesize.outcome"))
gain[, c("id.outcome", "outcome") := list(GAIN_OUTCOME, GAIN_OUTCOME)]
cat("GAIN TBI 结局 SNP 行数:", nrow(gain), "\n")

run_triangulate <- function(exp_id) {
  e <- iv[id.exposure == exp_id]
  if (nrow(e) < 3) return(NULL)
  # FinnGen TBI
  h1 <- try(harmonise_data(exposure = e, outcome = finn), silent = TRUE)
  m1 <- if (!inherits(h1, "try-error") && nrow(h1) >= 3) mr(h1) else NULL
  # GAIN TBI
  h2 <- try(harmonise_data(exposure = e, outcome = gain), silent = TRUE)
  m2 <- if (!inherits(h2, "try-error") && nrow(h2) >= 3) mr(h2) else NULL
  # 与主分析一致, 方向判断使用 IVW 效应
  b1 <- if (!is.null(m1)) as.numeric(m1$b[m1$method == "Inverse variance weighted"][1]) else NA_real_
  p1 <- if (!is.null(m1)) as.numeric(m1$pval[m1$method == "Inverse variance weighted"][1]) else NA_real_
  b2 <- if (!is.null(m2)) as.numeric(m2$b[m2$method == "Inverse variance weighted"][1]) else NA_real_
  p2 <- if (!is.null(m2)) as.numeric(m2$pval[m2$method == "Inverse variance weighted"][1]) else NA_real_
  same_dir <- if (!is.na(b1) && !is.na(b2)) sign(b1) == sign(b2) else NA
  data.table(id.exposure = exp_id,
             exposure = e$exposure[1],
             nsnp_finn = nrow(h1), nsnp_gain = nrow(h2),
             b_finn = b1, p_finn = p1,
             b_gain = b2, p_gain = p2,
             same_direction = same_dir)
}

cat("=== 三角验证 ===\n")
res <- lapply(cand$id.exposure, run_triangulate)
res <- rbindlist(Filter(Negate(is.null), res))
saveRDS(res, file.path(OUT, "triangulation_finngen.rds"))
cat("\n=== 方向一致性 ===\n")
print(res, nrowmax = 50)
if (nrow(res) > 0) {
  n_both <- sum(!is.na(res$same_direction), na.rm = TRUE)
  n_same <- sum(res$same_direction, na.rm = TRUE)
  cat("\n两队列均有 MR 结果的蛋白数:", n_both, "\n")
  cat("方向一致比例:", round(n_same / n_both, 3), " (", n_same, "/", n_both, ")\n", sep = "")
}
fwrite(res, file.path(OUT, "results", "triangulation_finngen.tsv"))
cat("=== 三角验证完成 ===\n")
