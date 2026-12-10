# ===== 路径配置（请勿提交任何凭证）=====
# 方式一：cd 到仓库根目录后运行  Rscript scripts/xxx.R
# 方式二：TBI_MR_ROOT=/path/to/repo Rscript scripts/xxx.R
ROOT <- Sys.getenv("TBI_MR_ROOT", unset = ".")
DATA <- file.path(ROOT, "data")
OUT  <- ROOT
FIG  <- file.path(ROOT, "figures")
BASE <- ROOT

# 贝叶斯共定位: 对候选蛋白运行 coloc.abf (coloc 5.2.3)
# 输入: candidate_proteins_prot_a.tsv, iv_prot_a.rds, finn_tbi_outcome.txt.gz, protein_gene_map.tsv
suppressMessages({library(coloc); library(TwoSampleMR); library(data.table)})

OUTCOME <- "FinnGen_TBI_severe"
WINDOW_KB <- 500  # cis 窗口 ±500kb (与稿件 5.5 节一致)

pmap <- fread(file.path(OUT, "protein_gene_map.tsv"))
cand <- fread(file.path(OUT, "results", "candidate_proteins_prot_a.tsv"))
iv <- rbindlist(readRDS(file.path(OUT, "iv_prot_a.rds")))
iv <- setnames(iv, c("effect_allele", "other_allele"),
               c("effect_allele.exposure", "other_allele.exposure"))
out <- fread(file.path(DATA, "finn_tbi_outcome.txt.gz"))
out <- out[outcome == OUTCOME]
cat("候选蛋白数:", nrow(cand), " 结局 SNP:", nrow(out), "\n")

run_coloc <- function(exp_id) {
  info <- pmap[id == exp_id]
  if (nrow(info) == 0 || is.na(info$gene) || is.na(info$chr)) return(NULL)
  e <- iv[id.exposure == exp_id]
  # cis 窗口: 若缺 start/end 则用 SNP 位置中位数 ±1Mb
  if (!is.na(info$start) && !is.na(info$end)) {
    e_cis <- e[chr == as.integer(info$chr) &
               pos >= as.integer(info$start) - WINDOW_KB*1000 &
               pos <= as.integer(info$end) + WINDOW_KB*1000]
  } else {
    med <- median(e$pos, na.rm = TRUE)
    e_cis <- e[chr == as.integer(info$chr) & abs(pos - med) < 1e6]
  }
  if (nrow(e_cis) < 2) return(NULL)
  o <- out[SNP %in% e_cis$SNP]
  if (nrow(o) < 2) return(NULL)
  h <- suppressWarnings(try(harmonise_data(exposure = e_cis, outcome = o), silent = TRUE))
  if (inherits(h, "try-error") || nrow(h) < 2) return(NULL)

  # coloc 5.2.3 check_dataset 要求(精确):
  #   - 识别的列名: beta, varbeta, pvalues, MAF(大写), snp, position, N, type, sdY
  #   - type 是 dataset 级单值 "quant"/"cc", 不作为每行列
  #   - beta+varbeta 路径: 提供 beta 和 varbeta(=se^2)
  #   - quant 且无 sdY: 必须有 MAF + N
  #   - MAF 必须严格 (0,1)
  pos <- if ("pos" %in% names(h)) as.numeric(h$pos) else rep(0, nrow(h))
  maf1 <- as.numeric(h$eaf.exposure); maf2 <- as.numeric(h$eaf.outcome)
  # MAF 折到 (0, 0.5]
  maf1 <- pmin(maf1, 1 - maf1); maf2 <- pmin(maf2, 1 - maf2)
  d1 <- list(snp = as.character(h$SNP), position = pos,
             beta = as.numeric(h$beta.exposure),
             varbeta = as.numeric(h$se.exposure)^2,
             MAF = maf1, N = as.integer(h$samplesize.exposure[1]), type = "quant")
  d2 <- list(snp = as.character(h$SNP), position = pos,
             beta = as.numeric(h$beta.outcome),
             varbeta = as.numeric(h$se.outcome)^2,
             MAF = maf2, N = as.integer(h$samplesize.outcome[1]), type = "quant")
  # 去除任何缺失 (只对 SNP 级向量过滤; N/type 是标量保持不动)
  snp_level <- c("snp", "position", "beta", "varbeta", "MAF")
  ok <- complete.cases(d1$snp, d1$position, d1$beta, d1$varbeta, d1$MAF,
                       d2$beta, d2$varbeta, d2$MAF) & d1$MAF > 0 & d1$MAF < 1 &
        d2$MAF > 0 & d2$MAF < 1
  for (v in snp_level) { d1[[v]] <- d1[[v]][ok]; d2[[v]] <- d2[[v]][ok] }
  if (length(d1$snp) < 2) return(NULL)

  # suppressWarnings + capture.output 抑制 coloc 内部摘要打印与警告
  res <- try({
    suppressWarnings(capture.output(r <- coloc.abf(d1, d2, p1 = 1e-4, p2 = 1e-4, p12 = 1e-5)))
    r
  }, silent = TRUE)
  if (inherits(res, "try-error")) {
    cat("  [coloc失败]", exp_id, ":", substr(attr(res,"condition")$message, 1, 60), "\n")
    return(NULL)
  }
  # coloc.abf 返回 list, PP.H*.abf 在 $summary 中
  sm <- res$summary
  data.table(id.exposure = exp_id, exposure = e$exposure[1], gene = info$gene[1],
             nsnp_cis = length(d1$snp),
             PP.H4 = as.numeric(sm["PP.H4.abf"]), PP.H3 = as.numeric(sm["PP.H3.abf"]),
             PP.H2 = as.numeric(sm["PP.H2.abf"]), PP.H1 = as.numeric(sm["PP.H1.abf"]))
}

cat("=== 运行共定位 (cis ±500kb) ===\n")
res_list <- lapply(cand$id.exposure, run_coloc)
res <- rbindlist(Filter(Negate(is.null), res_list))
saveRDS(res, file.path(OUT, "coloc_prot_a.rds"))
cat("\n=== 共定位结果 ===\n")
if (nrow(res) > 0) {
  setorder(res, -PP.H4)
  print(res, nrowmax = 20)
  fwrite(res, file.path(OUT, "results", "coloc_prot_a.tsv"))
  cat("PP.H4>0.8 的基因数:", nrow(res[PP.H4 > 0.8]), "\n")
  cat("PP.H4>0.5 的基因数:", nrow(res[PP.H4 > 0.5]), "\n")
} else {
  cat("无蛋白完成共定位\n")
  fwrite(data.table(id.exposure=character(), exposure=character(), gene=character(),
                    nsnp_cis=integer(), PP.H4=numeric(), PP.H3=numeric(),
                    PP.H2=numeric(), PP.H1=numeric()),
         file.path(OUT, "results", "coloc_prot_a.tsv"))
}
cat("=== 共定位完成 ===\n")
