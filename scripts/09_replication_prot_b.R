# ===== 路径配置（请勿提交任何凭证）=====
# 方式一：cd 到仓库根目录后运行  Rscript scripts/xxx.R
# 方式二：TBI_MR_ROOT=/path/to/repo Rscript scripts/xxx.R
ROOT <- Sys.getenv("TBI_MR_ROOT", unset = ".")
DATA <- file.path(ROOT, "data")
OUT  <- ROOT
FIG  <- file.path(ROOT, "figures")
BASE <- ROOT

# 复制阶段: 用 prot-b 独立队列对候选蛋白进行 MR 复制验证
# 输入: candidate_proteins_prot_a.tsv (候选), iv_prot_b.rds (prot-b 工具变量), finn_tbi_outcome.txt.gz
# 输出: replication_prot_b.tsv, replication_summary
library(TwoSampleMR)
library(data.table)
library(dplyr)
library(ggplot2)

FIG   <- file.path(OUT, "figures")
dir.create(FIG, showWarnings = FALSE, recursive = TRUE)
dir.create(file.path(OUT, "results"), showWarnings = FALSE, recursive = TRUE)

OUTCOME <- "FinnGen_TBI_severe"

cat("=== 加载数据 ===\n")
cand <- fread(file.path(OUT, "results", "candidate_proteins_prot_a.tsv"))
cat("候选蛋白数:", nrow(cand), "\n")

ivb_list <- readRDS(file.path(OUT, "iv_prot_b.rds"))
ivb <- rbindlist(ivb_list)
ivb <- setnames(ivb, c("effect_allele", "other_allele"),
               c("effect_allele.exposure", "other_allele.exposure"))
cat("prot-b 工具变量行数:", nrow(ivb), " 覆盖蛋白数:", length(unique(ivb$id.exposure)), "\n")

out <- fread(file.path(DATA, "finn_tbi_outcome.txt.gz"))
out <- out[outcome == OUTCOME]
cat("结局 SNP 行数:", nrow(out), "\n")

# 候选蛋白 -> 在 prot-b 中的 ID 映射 (通过蛋白名匹配)
cand_names <- cand$exposure
map_row <- function(nm) {
  hit <- ivb[exposure == nm, .(id.exposure, nsnp = .N), by = "id.exposure"]
  hit
}
rep_list <- lapply(cand_names, map_row)
rep_list <- Filter(function(x) !is.null(x) && nrow(x) > 0, rep_list)
if (length(rep_list) == 0) {
  cat("prot-b 中未匹配到候选蛋白, 复制阶段无法执行\n")
} else {
  ids_to_rep <- unique(unlist(lapply(rep_list, function(x) x$id.exposure)))
  cat("在 prot-b 中匹配到的候选蛋白数:", length(ids_to_rep), "\n")

  mr_params <- default_parameters(); mr_params$nboot <- 100

  run_rep <- function(exp_id) {
    e <- ivb[id.exposure == exp_id]
    if (nrow(e) < 3) return(NULL)
    h <- try(harmonise_data(exposure = e, outcome = out), silent = TRUE)
    if (inherits(h, "try-error") || nrow(h) < 3) return(NULL)
    m <- try(mr(h, parameters = mr_params), silent = TRUE)
    if (inherits(m, "try-error") || !is.data.frame(m) || nrow(m) == 0) return(NULL)
    ivw <- m[m$method == "Inverse variance weighted", ]
    if (nrow(ivw) == 0) return(NULL)
    eg <- m[m$method == "MR Egger", ]
    egger_p <- if (nrow(eg) > 0) as.numeric(eg$pval[1]) else NA_real_
    het <- try(mr_heterogeneity(h), silent = TRUE)
    het_q <- if (!inherits(het,"try-error") && is.data.frame(het) && nrow(het)>0 && "Q" %in% names(het))
               as.numeric(het$Q[1]) else NA_real_
    data.table(
      id.exposure = exp_id,
      exposure = e$exposure[1],
      nsnp = as.integer(sum(h$mr_keep)),
      b_ivw = as.numeric(ivw$b[1]),
      se_ivw = as.numeric(ivw$se[1]),
      p_ivw = as.numeric(ivw$pval[1]),
      p_mr_egger = egger_p,
      het_q = het_q
    )
  }

  rep_res <- lapply(ids_to_rep, run_rep)
  rep_res <- Filter(Negate(is.null), rep_res)
  rep <- rbindlist(rep_res)
  saveRDS(rep, file.path(OUT, "replication_prot_b.rds"))

  # 与发现阶段合并比较方向一致性 (prot-a/b 的 id.exposure 不同, 按蛋白名 exposure 匹配)
  merged <- cand[, .(exposure, id_discovery = id.exposure, b_discovery = b_ivw,
                     p_discovery = p_ivw, fdr)] |>
    merge(rep[, .(exposure, id_replication = id.exposure, b_replication = b_ivw,
                  p_replication = p_ivw, nsnp_rep = nsnp)], by = "exposure", all.x = TRUE)
  merged[, direction_consistent := sign(b_discovery) == sign(b_replication)]
  merged[, replicated := !is.na(p_replication) & p_replication < 0.05 & direction_consistent]
  fwrite(merged, file.path(OUT, "results", "replication_prot_b.tsv"))
  cat("\n=== 复制阶段结果 ===\n")
  print(merged, nrowmax = 50)
  cat("方向一致且复制显著的蛋白数:", sum(merged$replicated, na.rm = TRUE), "\n")

  # 复制森林图
  if (nrow(merged[!is.na(b_replication)]) > 0) {
    sub <- merged[!is.na(b_replication), .(exposure, b_discovery, b_replication)]
    sub <- sub[order(p_discovery)]
    sub[, grp := paste0(exposure, "\ndiscovery | replication")]
    p <- ggplot(sub, aes(x = b_discovery, y = factor(exposure, level = sub$exposure))) +
      geom_point(aes(color = "Discovery (prot-a)"), size = 3) +
      geom_point(aes(x = b_replication, color = "Replication (prot-b)"), size = 3, shape = 17) +
      geom_vline(xintercept = 0, linetype = 2, color = "grey50") +
      scale_color_manual(values = c("Discovery (prot-a)" = "#1f77b4", "Replication (prot-b)" = "#ff7f0e")) +
      theme_bw() + theme(axis.text.y = element_blank()) +
      labs(title = "Replication of candidate proteins in prot-b", x = "Beta (IVW)", color = NULL)
    ggsave(file.path(FIG, "replication_prot_b.png"), p, width = 8, height = max(4, 0.35 * nrow(sub)), dpi = 150)
  }
}

cat("=== 复制阶段完成 ===\n")
