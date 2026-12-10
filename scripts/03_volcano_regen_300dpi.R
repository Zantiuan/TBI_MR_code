# ===== 路径配置（请勿提交任何凭证）=====
# 方式一：cd 到仓库根目录后运行  Rscript scripts/xxx.R
# 方式二：TBI_MR_ROOT=/path/to/repo Rscript scripts/xxx.R
ROOT <- Sys.getenv("TBI_MR_ROOT", unset = ".")
DATA <- file.path(ROOT, "data")
OUT  <- ROOT
FIG  <- file.path(ROOT, "figures")
BASE <- ROOT

# 重新生成火山图（300 dpi，投稿分辨率），绘图代码与 03_mr_discovery.R 保持一致
library(data.table)
library(ggplot2)

FIG <- file.path(OUT, "figures")

summ <- fread(file.path(OUT, "results", "mr_all_prot_a.tsv"))
cat("读取蛋白数:", nrow(summ), "\n")

vol <- summ[!is.na(p_ivw), .(b_ivw, p_ivw, fdr)]
vol[, significant := fdr < 0.05]
cat("显著蛋白数 (FDR<0.05):", sum(vol$significant), "\n")

p <- ggplot(vol, aes(x = b_ivw, y = -log10(p_ivw), color = significant)) +
  geom_point(alpha = 0.6, size = 1.5) +
  geom_vline(xintercept = 0, linetype = 2, color = "grey50") +
  scale_color_manual(values = c("FALSE" = "grey70", "TRUE" = "#d62728")) +
  theme_bw() + labs(title = "Proteome-wide MR: prot-a vs FinnGen TBI",
                    x = "Beta (IVW)", y = "-log10(p)")

ggsave(file.path(FIG, "volcano_prot_a_300dpi.png"), p,
       width = 8, height = 6, dpi = 300)
cat("已生成:", file.path(FIG, "volcano_prot_a_300dpi.png"), "\n")
