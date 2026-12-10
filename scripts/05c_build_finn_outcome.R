# ===== 路径配置（请勿提交任何凭证）=====
# 方式一：cd 到仓库根目录后运行  Rscript scripts/xxx.R
# 方式二：TBI_MR_ROOT=/path/to/repo Rscript scripts/xxx.R
ROOT <- Sys.getenv("TBI_MR_ROOT", unset = ".")
DATA <- file.path(ROOT, "data")
OUT  <- ROOT
FIG  <- file.path(ROOT, "figures")
BASE <- ROOT

# 05c_build_finn_outcome.R
# 从 FinnGen TBI 全量 VCF.gz 中筛选 prot-a SNP，转换为 TwoSampleMR 结局格式
# 无 bcftools，使用 zcat + awk 流式筛选

library(data.table)


vcf_file   <- file.path(DATA, "finn_tbi_full.vcf.gz")
snp_file   <- file.path(DATA, "prot_a_snp_list.txt")
out_file   <- file.path(DATA, "finn_tbi_outcome.txt.gz")
tmp_file   <- file.path(DATA, "finn_tbi_filtered.tsv")

cat("=== 步骤 1: awk 流式筛选 VCF ===\n")

# 先获取总样本量（从 SAMPLE META 行）
total_line <- system2("zcat", c('"' , vcf_file, '"'), stdout = TRUE) |>
  grep("^##SAMPLE=", value = TRUE)
cat("SAMPLE META:\n", total_line, "\n")

# 提取 TotalCases / TotalControls
tot_cases <- NA_integer_
tot_ctrls <- NA_integer_
if (!is.null(total_line)) {
  tc <- regmatches(total_line, regexec("TotalCases=(\\d+)", total_line))[[1]]
  tt <- regmatches(total_line, regexec("TotalControls=(\\d+)", total_line))[[1]]
  if (length(tc) > 0) tot_cases <- as.integer(tc[2])
  if (length(tt) > 0) tot_ctrls <- as.integer(tt[2])
}
total_n <- tot_cases + tot_ctrls
cat(sprintf("总病例: %s, 总对照: %s, 总样本量: %d\n",
            tot_cases, tot_ctrls, total_n))

# awk 脚本: 读取 SNP 集合，筛选匹配行，提取字段
awk_script <- '
BEGIN {
  FS = "\t";
  while ((getline line < snp_file) > 0) {
    line = gsub(/\r/, "", line);
    snp[line] = 1;
  }
  close(snp_file);
  n_match = 0;
}
/^##/ { next }
/^#/  { next }
$3 in snp {
  n_match++;
  # $1=CHROM $2=POS $3=ID $4=REF $5=ALT $6=QUAL $7=FILTER $8=INFO $9=FORMAT $10=sample
  fmt = $9;
  samp = $10;
  split(fmt, f, ":");
  split(samp, v, ":");
  # 按 FORMAT 子字段名定位值
  es = ""; se = ""; lp = ""; af = ""; ss = ""; nc = "";
  for (i = 1; i <= length(f); i++) {
    if      (f[i] == "ES") es = v[i];
    else if (f[i] == "SE") se = v[i];
    else if (f[i] == "LP") lp = v[i];
    else if (f[i] == "AF") af = v[i];
    else if (f[i] == "SS") ss = v[i];
    else if (f[i] == "NC") nc = v[i];
  }
  # LP = -log10(p) => p = 10^(-LP)
  if (lp != "" && lp+0 > 0) {
    p = 10^(-lp);
  } else {
    p = 1;
  }
  # effect_allele = ALT, other_allele = REF
  # ES 相对于 ALT，直接作为 beta
  print $3 "\t" $4 "\t" $5 "\t" es "\t" se "\t" p "\t" af "\t" ss "\t" nc;
}
END {
  print "MATCHED:" n_match > "/dev/stderr";
}
'

# 写入临时 awk 脚本文件
awk_file <- file.path(DATA, "filter_vcf.awk")
fwrite(data.table(script = awk_script), awk_file, col.names = FALSE, quote = FALSE)

cat("正在筛选...（427MB VCF，请稍候）\n")
cmd <- sprintf('zcat "%s" | awk -v snp_file="%s" -f "%s" > "%s"',
               vcf_file, snp_file, awk_file, tmp_file)
system(cmd)

cat("=== 步骤 2: 读取筛选结果并转换为 TwoSampleMR 格式 ===\n")

# 读取筛选结果（第一行是列头）
raw <- fread(tmp_file, header = FALSE, col.names = c(
  "SNP", "REF", "ALT", "beta", "se", "pval", "eaf", "ss", "nc"
))
cat(sprintf("筛选到 SNP 行数: %d\n", nrow(raw)))

# 统计匹配率
cat(sprintf("prot-a SNP 列表总数: 70958, VCF 匹配: %d (%.1f%%)\n",
            nrow(raw), 100 * nrow(raw) / 70958))

# 检查缺失值
cat("beta 缺失:", sum(is.na(raw$beta)), "\n")
cat("se 缺失:", sum(is.na(raw$se)), "\n")
cat("pval 缺失:", sum(is.na(raw$pval)), "\n")
cat("eaf 缺失:", sum(is.na(raw$eaf)), "\n")
cat("ss 缺失:", sum(is.na(raw$ss)), "\n")

# 转换数值
raw[, beta := as.numeric(beta)]
raw[, se   := as.numeric(se)]
raw[, pval := as.numeric(pval)]
raw[, eaf  := as.numeric(eaf)]
raw[, ss   := as.numeric(ss)]
raw[, nc   := as.numeric(nc)]

# 去除 beta 或 se 缺失的行
raw <- raw[!is.na(beta) & !is.na(se) & beta != "" & se != ""]
cat(sprintf("有效 SNP（beta & se 非空）: %d\n", nrow(raw)))

# 构建 TwoSampleMR 结局格式
# 列: SNP, id.outcome, outcome, beta.outcome, se.outcome,
#     effect_allele.outcome, other_allele.outcome,
#     eaf.outcome, pval.outcome, samplesize.outcome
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
  samplesize.outcome    = ifelse(!is.na(raw$ss) & raw$ss != "", raw$ss, total_n)
)

cat(sprintf("结局文件总行数: %d\n", nrow(out)))

# 保存
fwrite(out, out_file, col.names = TRUE, sep = "\t", compress = "gzip")
cat(sprintf("已保存: %s\n", out_file))

# 输出前几行检查
cat("\n前 5 行预览:\n")
print(head(out, 5))

# 清理临时文件
unlink(tmp_file)
unlink(awk_file)

cat("\n=== FinnGen TBI 结局数据构建完成 ===\n")
