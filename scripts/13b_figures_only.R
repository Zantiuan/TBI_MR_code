# ===== 路径配置（请勿提交任何凭证）=====
# 方式一：cd 到仓库根目录后运行  Rscript scripts/xxx.R
# 方式二：TBI_MR_ROOT=/path/to/repo Rscript scripts/xxx.R
ROOT <- Sys.getenv("TBI_MR_ROOT", unset = ".")
DATA <- file.path(ROOT, "data")
OUT  <- ROOT
FIG  <- file.path(ROOT, "figures")
BASE <- ROOT

# 13b_figures_only.R
# 仅绘图: 基于 13 号脚本已保存的 SNP 级数据与三角验证表生成漏斗图与森林图
library(data.table)
library(ggplot2)
library(patchwork)

FIG <- file.path(OUT, "figures")

tri <- fread(file.path(OUT, "results", "triangulation_finngen.tsv"))
snp <- fread(file.path(OUT, "results", "snp_level_funnel.tsv"))

## ---------- 图 1: 15 候选蛋白 MR 漏斗图 (5×3 面板, FinnGen 主结局) ----------
funnel_list <- lapply(seq_len(nrow(tri)), function(i) {
  sp <- snp[id.exposure == tri$id.exposure[i] & cohort == "FinnGen"]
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
ord <- order(tri$p_finn, na.last = TRUE)
funnel_list <- funnel_list[ord]
wrap_plots(funnel_list, ncol = 3, nrow = 5) +
  plot_annotation(
    title = "MR funnel plots of 15 candidate proteins (prot-a pQTL vs FinnGen non-concussive TBI)",
    subtitle = "Each point: one instrument SNP (x: effect on exposure; y: effect on outcome). Dashed line: IVW estimate.")
ggsave(file.path(FIG, "funnel_candidates_prot_a.png"), width = 14, height = 15, dpi = 200)
ggsave(file.path(FIG, "funnel_candidates_prot_a.pdf"), width = 14, height = 15)
cat("漏斗图已保存: funnel_candidates_prot_a.png/.pdf\n")

## ---------- 图 2: 三角验证森林图 ----------
tri_sorted <- tri[order(p_finn, na.last = TRUE)]
tri_sorted[, ci_lo_finn := b_finn - 1.96*se_finn]
tri_sorted[, ci_hi_finn := b_finn + 1.96*se_finn]
tri_sorted[, ci_lo_gain := b_gain - 1.96*se_gain]
tri_sorted[, ci_hi_gain := b_gain + 1.96*se_gain]
tri_sorted[, y := seq_len(.N)]
tri_sorted[, exposure_lab := sprintf("%s (%s)", gene_symbol, substr(exposure, 1, 28))]

forest <- rbind(
  data.table(y = tri_sorted$y, cohort = "FinnGen TBI (diagnosis)",
             b = tri_sorted$b_finn, lo = tri_sorted$ci_lo_finn, hi = tri_sorted$ci_hi_finn),
  data.table(y = tri_sorted$y, cohort = "GAIN TBI (6-month GOSE)",
             b = tri_sorted$b_gain, lo = tri_sorted$ci_lo_gain, hi = tri_sorted$ci_hi_gain)
)
forest <- forest[!is.na(b)]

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
