# ===== 路径配置（请勿提交任何凭证）=====
# 方式一：cd 到仓库根目录后运行  Rscript scripts/xxx.R
# 方式二：TBI_MR_ROOT=/path/to/repo Rscript scripts/xxx.R
ROOT <- Sys.getenv("TBI_MR_ROOT", unset = ".")
DATA <- file.path(ROOT, "data")
OUT  <- ROOT
FIG  <- file.path(ROOT, "figures")
BASE <- ROOT

# 13_triangulation_figures.R
# P1 图表补全: 15 个候选蛋白的 MR 漏斗图 + FinnGen/GAIN 三角验证森林图
# 漏斗图需要 SNP 级数据, 森林图需要 IVW 的 b/se, 因此对 15 候选 × 2 结局重跑 MR
library(TwoSampleMR)
library(data.table)
library(ggplot2)
library(patchwork)
library(ggrepel)

FIG  <- file.path(OUT, "figures")
dir.create(FIG, showWarnings = FALSE, recursive = TRUE)

FINN_OUTCOME <- "FinnGen_TBI_severe"
GAIN_OUTCOME <- "GAIN_TBI_6m_GOSE_unfavorable"

cat("=== 加载数据 ===\n")
cand <- fread(file.path(OUT, "results", "candidate_proteins_prot_a.tsv"))
cat("候选蛋白数:", nrow(cand), "\n")

iv_list <- readRDS(file.path(OUT, "iv_prot_a.rds"))
iv <- rbindlist(iv_list)
iv <- setnames(iv, c("effect_allele", "other_allele"),
               c("effect_allele.exposure", "other_allele.exposure"))

finn <- fread(file.path(DATA, "finn_tbi_outcome.txt.gz"))
finn <- finn[outcome == FINN_OUTCOME]

gain <- fread(file.path(DATA, "gain_outcome.txt.gz"))
gain <- gain[phenotype == GAIN_OUTCOME]
gain <- setnames(gain, c("TRUE.beta", "TRUE.se", "effect_allele", "other_allele",
                         "eaf", "pval", "samplesize"),
                c("beta.outcome", "se.outcome", "effect_allele.outcome",
                  "other_allele.outcome", "eaf.outcome", "pval.outcome",
                  "samplesize.outcome"))
gain[, c("id.outcome", "outcome") := list(GAIN_OUTCOME, GAIN_OUTCOME)]

# 基因符号映射 (来自 drug_target_chembl.tsv, 15 候选全覆盖)
gmap <- fread(file.path(OUT, "results", "drug_target_chembl.tsv"))
gmap <- gmap[, .SD[1], by = exposure][, .(exposure, gene)]
gene_of <- gmap$gene[match(cand$exposure, gmap$exposure)]
cand[, gene_symbol := gene_of]
stopifnot(!any(is.na(cand$gene_symbol)))

mr_params <- default_parameters()
mr_params$nboot <- 100  # 与发现阶段一致的加速设置

run_one <- function(exp_id, outcome_dt) {
  e <- iv[id.exposure == exp_id]
  if (nrow(e) < 3) return(NULL)
  h <- suppressWarnings(try(harmonise_data(exposure = e, outcome = outcome_dt), silent = TRUE))
  if (inherits(h, "try-error") || is.null(h) || nrow(h) < 3) return(NULL)
  m <- suppressWarnings(try(mr(h, parameters = mr_params), silent = TRUE))
  if (inherits(m, "try-error") || !is.data.frame(m) || nrow(m) == 0) return(NULL)
  ivw <- m[m$method == "Inverse variance weighted", ]
  if (nrow(ivw) == 0) return(NULL)
  list(
    ivw_b  = as.numeric(ivw$b[1]),
    ivw_se = as.numeric(ivw$se[1]),
    ivw_p  = as.numeric(ivw$pval[1]),
    snp    = as.data.table(h)[, .(SNP, beta.exposure, se.exposure, beta.outcome, se.outcome, mr_keep)]
  )
}

cat("=== 逐蛋白重跑双结局 MR ===\n")
rows <- list(); snp_all <- list(); t0 <- Sys.time()
for (i in seq_len(nrow(cand))) {
  r1 <- run_one(cand$id.exposure[i], finn)
  r2 <- run_one(cand$id.exposure[i], gain)
  if (!is.null(r1) || !is.null(r2)) {
    rows[[length(rows)+1]] <- data.table(
      id.exposure = cand$id.exposure[i], exposure = cand$exposure[i],
      gene_symbol = cand$gene_symbol[i],
      nsnp_finn  = if (!is.null(r1)) nrow(r1$snp) else NA_integer_,
      b_finn     = if (!is.null(r1)) r1$ivw_b  else NA_real_,
      se_finn    = if (!is.null(r1)) r1$ivw_se else NA_real_,
      p_finn     = if (!is.null(r1)) r1$ivw_p  else NA_real_,
      nsnp_gain  = if (!is.null(r2)) nrow(r2$snp) else NA_integer_,
      b_gain     = if (!is.null(r2)) r2$ivw_b  else NA_real_,
      se_gain    = if (!is.null(r2)) r2$ivw_se else NA_real_,
      p_gain     = if (!is.null(r2)) r2$ivw_p  else NA_real_
    )
    if (!is.null(r1)) snp_all[[length(snp_all)+1]] <- cbind(data.table(id.exposure = cand$id.exposure[i], cohort = "FinnGen"), r1$snp)
    if (!is.null(r2)) snp_all[[length(snp_all)+1]] <- cbind(data.table(id.exposure = cand$id.exposure[i], cohort = "GAIN"),   r2$snp)
  }
  if (i %% 5 == 0) cat(sprintf("  进度 %d/%d, %.1f min\n", i, nrow(cand),
                                as.numeric(difftime(Sys.time(), t0, units="mins"))))
}
tri <- rbindlist(rows)
tri[, same_direction := ifelse(!is.na(b_finn) & !is.na(b_gain), sign(b_finn) == sign(b_gain), NA)]

# 与既有 triangulation_finngen.tsv 核对 (beta 应一致)
old <- fread(file.path(OUT, "results", "triangulation_finngen.tsv"))
chk <- old[, .(id.exposure, b_finn_old = b_finn)]
tri[, b_finn_old := chk$b_finn_old[match(tri$id.exposure, chk$id.exposure)]]
d <- tri[!is.na(b_finn_old), .SD[, .(max_abs_diff = max(abs(b_finn - b_finn_old)))]]
cat("FinnGen beta 与历史结果最大偏差:", as.numeric(d$max_abs_diff[[1]]), "\n")

fwrite(tri[, .(id.exposure, exposure, gene_symbol,
               nsnp_finn, b_finn, se_finn, p_finn,
               nsnp_gain, b_gain, se_gain, p_gain, same_direction)],
       file.path(OUT, "results", "triangulation_finngen.tsv"))
fwrite(rbindlist(snp_all), file.path(OUT, "results", "snp_level_funnel.tsv"))
cat("三角验证表已更新 (含 se 列); SNP 级数据已保存\n")

## ---------- 图 1: 15 候选蛋白 MR 漏斗图 (5×3 面板, 基于 FinnGen 主结局) ----------
funnel_list <- lapply(seq_len(nrow(tri)), function(i) {
  sp <- rbindlist(snp_all)[id.exposure == tri$id.exposure[i] & cohort == "FinnGen"]
  sp <- sp[!is.na(beta.exposure) & !is.na(beta.outcome)]
  b <- tri$b_finn[i]
  ggplot(sp, aes(x = beta.exposure, y = beta.outcome)) +
    geom_vline(xintercept = b, linetype = 2, color = "grey40") +
    geom_hline(yintercept = 0, linetype = 3, color = "grey75") +
    geom_point(aes(size = 1/se.exposure), color = "#2c7fb8", alpha = 0.85) +
    scale_size(range = c(1, 4), name = "1/SE") +
    theme_bw(base_size = 7) +
    labs(title = sprintf("%s\nIVW β=%.3f, p=%.2g", tri$gene_symbol[i], b, tri$p_finn[i]),
         x = NULL, y = NULL)
})
# 按 p 值升序排列面板 (最显著在左上)
ord <- order(tri$p_finn, na.last = TRUE)
funnel_list <- funnel_list[ord]
wrap_plots(funnel_list, ncol = 3, nrow = 5) +
  plot_annotation(
    title = "MR funnel plots of 15 candidate proteins (prot-a pQTL vs FinnGen non-concussive TBI)",
    subtitle = "Each point: one instrument SNP (x: effect on exposure; y: effect on outcome). Dashed line: IVW estimate.")
ggsave(file.path(FIG, "funnel_candidates_prot_a.png"), width = 14, height = 15, dpi = 200)
ggsave(file.path(FIG, "funnel_candidates_prot_a.pdf"), width = 14, height = 15)
cat("漏斗图已保存: funnel_candidates_prot_a.png/.pdf\n")

## ---------- 图 2: 三角验证森林图 (FinnGen vs GAIN, IVW 95% CI) ----------
tri_sorted <- tri[order(p_finn, na.last = TRUE)]
tri_sorted[, ci_lo_finn := b_finn - 1.96*se_finn]
tri_sorted[, ci_hi_finn := b_finn + 1.96*se_finn]
tri_sorted[, ci_lo_gain := b_gain - 1.96*se_gain]
tri_sorted[, ci_hi_gain := b_gain + 1.96*se_gain]
tri_sorted[, y := seq_len(.N)]
tri_sorted[, exposure_lab := sprintf("%s (%s)", gene_symbol, substr(exposure, 1, 28))]

forest <- rbind(
  data.table(y = tri_sorted$y, cohort = "FinnGen TBI (diagnosis)",
             b = tri_sorted$b_finn, lo = tri_sorted$ci_lo_finn, hi = tri_sorted$ci_hi_finn,
             p = tri_sorted$p_finn, gene = tri_sorted$gene_symbol, exposure_lab = tri_sorted$exposure_lab),
  data.table(y = tri_sorted$y, cohort = "GAIN TBI (6-month GOSE)",
             b = tri_sorted$b_gain, lo = tri_sorted$ci_lo_gain, hi = tri_sorted$ci_hi_gain,
             p = tri_sorted$p_gain, gene = tri_sorted$gene_symbol, exposure_lab = tri_sorted$exposure_lab)
)
forest <- forest[!is.na(b)]
forest[, p_lab := sprintf("%.1e", p)]

p_forest <- ggplot(forest, aes(x = b, y = y, color = cohort)) +
  geom_vline(xintercept = 0, linetype = 2, color = "grey60") +
  geom_pointrange(aes(xmin = lo, xmax = hi), size = 0.8) +
  geom_point(size = 2.5) +
  scale_color_manual(values = c("FinnGen TBI (diagnosis)" = "#2c7fb8",
                                "GAIN TBI (6-month GOSE)" = "#d95f02"),
                     name = "Outcome cohort") +
  scale_x_continuous(breaks = seq(-0.4, 0.4, 0.1)) +
  scale_y_continuous(breaks = tri_sorted$y, labels = tri_sorted$exposure_lab) +
  theme_bw(base_size = 10) +
  theme(axis.text.y = element_text(size = 7.5)) +
  labs(x = "IVW effect estimate (beta) with 95% CI", y = NULL,
       title = "Triangulation across outcome phenotypes: 15 candidate proteins")
ggsave(file.path(FIG, "forest_triangulation.png"), p_forest, width = 9, height = 8, dpi = 200)
ggsave(file.path(FIG, "forest_triangulation.pdf"), p_forest, width = 9, height = 8)
cat("森林图已保存: forest_triangulation.png/.pdf\n")
cat("=== 图表任务完成 ===\n")
