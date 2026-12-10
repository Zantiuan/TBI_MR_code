# ===== 路径配置（请勿提交任何凭证）=====
# 方式一：cd 到仓库根目录后运行  Rscript scripts/xxx.R
# 方式二：TBI_MR_ROOT=/path/to/repo Rscript scripts/xxx.R
ROOT <- Sys.getenv("TBI_MR_ROOT", unset = ".")
DATA <- file.path(ROOT, "data")
OUT  <- ROOT
FIG  <- file.path(ROOT, "figures")
BASE <- ROOT

library(data.table)
raw <- fread(file.path(DATA, "finn_tbi_filtered.tsv"), header = FALSE,
             col.names = c("SNP","REF","ALT","beta","se","pval","eaf","ss","nc"))
cat("筛选 SNP 行数:", nrow(raw), "\n")
raw[, beta := as.numeric(beta)]
raw[, se   := as.numeric(se)]
raw[, pval := as.numeric(pval)]
raw[, eaf  := as.numeric(eaf)]
raw <- raw[!is.na(beta) & !is.na(se)]
cat("有效 SNP:", nrow(raw), "\n")
total_n <- 218792L
out <- data.table(
  SNP                   = raw$SNP,
  id.outcome            = "finn-b-TRAUMBRAIN_NONCONCUS",
  outcome               = "FinnGen_TBI_severe",
  beta.outcome          = raw$beta,
  se.outcome            = raw$se,
  effect_allele.outcome = raw$ALT,
  other_allele.outcome  = raw$REF,
  eaf.outcome           = raw$eaf,
  pval.outcome          = raw$pval,
  samplesize.outcome    = total_n
)
cat("结局文件行数:", nrow(out), "\n")
fwrite(out, file.path(DATA, "finn_tbi_outcome.txt.gz"), sep = "\t", compress = "gzip")
cat("已保存 finn_tbi_outcome.txt.gz\n")
print(head(out, 5))
