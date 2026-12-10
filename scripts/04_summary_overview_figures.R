# ===== 路径配置（请勿提交任何凭证）=====
# 方式一：cd 到仓库根目录后运行  Rscript scripts/xxx.R
# 方式二：TBI_MR_ROOT=/path/to/repo Rscript scripts/xxx.R
ROOT <- Sys.getenv("TBI_MR_ROOT", unset = ".")
DATA <- file.path(ROOT, "data")
OUT  <- ROOT
FIG  <- file.path(ROOT, "figures")
BASE <- ROOT

# 生成 2x2 多面板汇总图 + 红色候选蛋白版火山图
# 数据：TBI_MR/results/ 下既有结果文件
library(data.table)
library(ggplot2)
library(patchwork)

res <- file.path(OUT, "results")
fig <- file.path(OUT, "figures")

summ <- fread(file.path(res, "mr_all_prot_a.tsv"))
cand <- fread(file.path(res, "candidate_proteins_prot_a.tsv"))
tri  <- fread(file.path(res, "triangulation_finngen.tsv"))
bulk <- fread(file.path(res, "bulk_candidate_genes.tsv"))
sc   <- fread(file.path(res, "sc_candidate_genes.tsv"))

cat("候选蛋白数:", nrow(cand), "| 三角验证行数:", nrow(tri), "\n")

# 候选蛋白基因符号映射（来自三角验证表）
cand_gene <- setNames(tri$gene_symbol, tri$id.exposure)

# ---------- Panel A: 火山图（红色 = 15 个候选蛋白） ----------
vol <- summ[!is.na(p_ivw), .(id.exposure, b_ivw, p_ivw)]
vol[, is_cand := id.exposure %in% cand$id.exposure]
cat("候选蛋白在全图中标记数:", sum(vol$is_cand), "\n")

top5 <- vol[vol$is_cand][order(p_ivw)][1:min(5, .N)]
label_df <- data.table(
  b_ivw = top5$b_ivw,
  p_ivw = top5$p_ivw,
  label = unname(cand_gene[top5$id.exposure])
)

p_vol <- ggplot(vol, aes(x = b_ivw, y = -log10(p_ivw), color = is_cand)) +
  geom_point(alpha = 0.6, size = 1.3) +
  geom_text(data = label_df, aes(label = label, color = NULL), size = 2.6,
            nudge_y = 10, show.legend = FALSE) +
  geom_vline(xintercept = 0, linetype = 2, color = "grey60") +
  scale_color_manual(
    values = c("FALSE" = "grey75", "TRUE" = "#d62728"),
    labels = c("FALSE" = "other proteins (n = 3,207)",
               "TRUE"  = "candidate proteins (n = 15)"),
    name = "Category") +
  labs(title = "(A) Discovery volcano plot",
       x = "Beta (IVW)", y = "-log10(p)") +
  theme_bw(base_size = 11)

ggsave(file.path(fig, "volcano_prot_a_candidates_red.png"),
       p_vol, width = 8, height = 6, dpi = 300)
cat("已生成 volcano_prot_a_candidates_red.png\n")

# ---------- Panel B: 候选蛋白四种 MR 方法 p 值热图 ----------
hm_b <- cand[, .(id.exposure, p_ivw, p_mr_egger, p_weighted_median, p_mode)]
hm_b[, gene := cand_gene[id.exposure]]
hm_b <- hm_b[order(p_ivw)]
hm_b_m <- melt(hm_b, id.vars = "gene",
               measure.vars = c("p_ivw", "p_mr_egger", "p_weighted_median", "p_mode"),
               variable.name = "method", value.name = "p")
hm_b_m[, logp := -log10(p)]
hm_b_m[, method := factor(method,
  levels = c("p_ivw", "p_mr_egger", "p_weighted_median", "p_mode"),
  labels = c("IVW", "MR-Egger", "Wtd median", "Mode"))]

p_hm_b <- ggplot(hm_b_m, aes(x = method, y = gene, fill = logp)) +
  geom_tile(color = "white", size = 0.4) +
  scale_fill_gradient(low = "#f7f7f7", high = "#2c7bb6", name = "-log10(p)") +
  labs(title = "(B) Candidate proteins across MR methods", x = NULL, y = NULL) +
  theme_bw(base_size = 11) +
  theme(axis.text.x = element_text(size = 10))

# ---------- Panel C: 三角验证热图（FinnGen vs GAIN beta） ----------
hm_c <- tri[, .(gene_symbol, b_finn, b_gain, same_direction)]
hm_c <- hm_c[order(b_finn)]
hm_c_m <- melt(hm_c, id.vars = "gene_symbol",
               measure.vars = c("b_finn", "b_gain"),
               variable.name = "cohort", value.name = "beta")
hm_c_m[, cohort := factor(cohort,
  levels = c("b_finn", "b_gain"), labels = c("FinnGen", "GAIN"))]

p_hm_c <- ggplot(hm_c_m, aes(x = cohort, y = gene_symbol, fill = beta)) +
  geom_tile(color = "white", size = 0.4) +
  scale_fill_gradient2(low = "#2166ac", mid = "white", high = "#d62728",
                      midpoint = 0, name = "Beta (IVW)") +
  labs(title = "(C) Triangulation: FinnGen vs GAIN", x = NULL, y = NULL) +
  theme_bw(base_size = 11) +
  theme(axis.text.x = element_text(size = 10))

# ---------- Panel D: 表达验证热图（bulk vs scRNA logFC） ----------
expr_genes <- unique(c(bulk$gene, sc$gene))
expr <- data.table(gene = expr_genes)
expr[, bulk_lfc := bulk$logFC[match(gene, bulk$gene)]]
expr[, sc_lfc   := sc$logFC[match(gene, sc$gene)]]
expr_m <- melt(expr, id.vars = "gene",
               measure.vars = c("bulk_lfc", "sc_lfc"),
               variable.name = "context", value.name = "logFC")
expr_m[, context := factor(context,
  levels = c("bulk_lfc", "sc_lfc"), labels = c("Bulk RNA", "scRNA"))]

p_hm_d <- ggplot(expr_m, aes(x = context, y = gene, fill = logFC)) +
  geom_tile(color = "white", size = 0.4) +
  scale_fill_gradient2(low = "#2166ac", mid = "white", high = "#d62728",
                      midpoint = 0, name = "logFC") +
  labs(title = "(D) Expression context (bulk / scRNA)", x = NULL, y = NULL) +
  theme_bw(base_size = 11) +
  theme(axis.text.x = element_text(size = 10))

# ---------- 分别输出 4 个面板 PNG（供 Python 精确拼接） ----------
panels <- list(
  a = p_vol,
  b = p_hm_b,
  c = p_hm_c,
  d = p_hm_d
)
for (nm in names(panels)) {
  ggsave(file.path(fig, sprintf("panel_%s.png", nm)),
         panels[[nm]], width = 6.2, height = 5.2, dpi = 300,
         bg = "white", limitsize = FALSE)
}
cat("已生成 4 个面板 PNG\n")

# ---------- 组合 2x2（备选：patchwork 版，可能留白） ----------
composite <- (p_vol + p_hm_b) / (p_hm_c + p_hm_d) +
  plot_layout(nrow = 2, ncol = 2,
              widths = c(1, 1),
              heights = c(0.85, 1)) +
  plot_annotation(
    title = "Summary of the TBI plasma-proteome MR analysis",
    subtitle = "(A) Discovery volcano plot; (B) candidate proteins across MR methods;
               (C) cross-cohort triangulation; (D) expression context") &
  theme(plot.title = element_text(size = 13, face = "bold", hjust = 0.5, margin = margin(b = 6)),
        plot.subtitle = element_text(size = 9.5, hjust = 0.5, color = "grey30", margin = margin(b = 10)))

ggsave(file.path(fig, "summary_overview_2x2.png"),
       composite, width = 13, height = 4.4, dpi = 300, limitsize = FALSE)
cat("已生成 summary_overview_2x2.png\n")
