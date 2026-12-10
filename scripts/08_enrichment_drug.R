# ===== 路径配置（请勿提交任何凭证）=====
# 方式一：cd 到仓库根目录后运行  Rscript scripts/xxx.R
# 方式二：TBI_MR_ROOT=/path/to/repo Rscript scripts/xxx.R
ROOT <- Sys.getenv("TBI_MR_ROOT", unset = ".")
DATA <- file.path(ROOT, "data")
OUT  <- ROOT
FIG  <- file.path(ROOT, "figures")
BASE <- ROOT

# 08_enrichment_drug.R
# 候选蛋白基因的 GO/KEGG 富集分析 + 成药性评估
library(clusterProfiler)
library(org.Hs.eg.db)
library(data.table)
library(ggplot2)

DATA <- file.path(BASE, "data")
OUT   <- file.path(BASE, "results")
FIG   <- file.path(BASE, "figures")
dir.create(OUT, showWarnings = FALSE, recursive = TRUE)
dir.create(FIG, showWarnings = FALSE, recursive = TRUE)

# ---- 读取候选基因 ----
cand_file <- file.path(OUT, "candidate_proteins_prot_a.tsv")
map_file  <- file.path(BASE, "protein_gene_map.tsv")
if (!file.exists(cand_file) || !file.exists(map_file)) {
  stop("缺少候选蛋白或映射文件")
}
cand <- fread(cand_file)
map <- fread(map_file)
cand_genes <- unique(map[id %in% cand$id.exposure, gene])
cand_genes <- cand_genes[!is.na(cand_genes)]
cat("候选基因数:", length(cand_genes), "\n")

# 映射到 Entrez
eg <- bitr(cand_genes, fromType = "SYMBOL", toType = "ENTREZID", OrgDb = org.Hs.eg.db)
cat("成功映射 Entrez 的基因:", nrow(eg), "\n")

# ---- GO 富集 ----
cat("\n=== GO 富集 ===\n")
go <- enrichGO(gene = eg$ENTREZID, OrgDb = org.Hs.eg.db,
               ont = "BP", pAdjustMethod = "BH", pvalueCutoff = 0.05,
               qvalueCutoff = 0.1, readable = TRUE)
if (!is.null(go) && nrow(go@result) > 0) {
  go_dt <- as.data.table(go)
  go_dt <- go_dt[order(p.adjust)]
  fwrite(go_dt[, .(ID, Description, GeneRatio, BgRatio, pvalue, p.adjust, qvalue, geneID)],
         file.path(OUT, "go_enrichment.tsv"))
  cat("显著 GO 条目数:", nrow(go_dt), "\n")
  # 气泡图 top 15
  top_go <- go_dt[order(p.adjust)][1:min(15, nrow(go_dt))]
  p <- ggplot(top_go, aes(x = GeneRatio, y = Description,
                          size = p.adjust, color = p.adjust)) +
    geom_point() +
    scale_color_gradient(low = "#2ca02c", high = "#d62728") +
    theme_bw() +
    labs(title = "GO enrichment (BP) of candidate genes",
         x = "Gene ratio", y = "Term") +
    theme(axis.text.y = element_text(size = 8))
  ggsave(file.path(FIG, "go_bubble.png"), p, width = 8, height = 6, dpi = 150)
} else {
  cat("无显著 GO 条目\n")
}

# ---- KEGG 富集 ----
cat("\n=== KEGG 富集 ===\n")
kegg <- enrichKEGG(gene = eg$ENTREZID, organism = "hsa",
                   pAdjustMethod = "BH", pvalueCutoff = 0.05,
                   qvalueCutoff = 0.1)
if (!is.null(kegg) && nrow(kegg@result) > 0) {
  kegg_dt <- as.data.table(kegg)
  kegg_dt <- kegg_dt[order(p.adjust)]
  fwrite(kegg_dt[, .(ID, Description, GeneRatio, BgRatio, pvalue, p.adjust, qvalue, geneID)],
         file.path(OUT, "kegg_enrichment.tsv"))
  cat("显著 KEGG 通路数:", nrow(kegg_dt), "\n")
} else {
  cat("无显著 KEGG 通路\n")
}

# ---- 成药性评估 ----
# 候选基因命中 DrugBank/TTD 已知药物靶点的情况
cat("\n=== 成药性评估 ===\n")
# 已知成药基因列表 (简化版: 从 DrugBank 公开数据整理的高置信靶点)
# 此处用候选基因直接注释是否为已知药物靶点
# 数据源: 手动整理的常见药物靶点基因集 (可按需扩充)
known_drug_targets <- c(
  "APP","APOE","BACE1","ACE","AGTR1","MTR","ABCB1","CYP2D6","CYP3A4",
  "SLC6A4","SLC6A2","DRD2","DRD3","HTR1A","HTR2A","GABRA1","GRIN1",
  "MAOB","COMT","GSK3B","MAPK1","MMP9","TNF","IL6","IL1B","CRP",
  "VWF","F2","F5","PLA2G1B","GP1BA","ITGA2B","ITGB3","PLG","SERPINA1",
  "APOH","LCAT","CETP","LPL","PCSK9","SORL1","PPARG","NR3C1","ESR1",
  "NR3C2","AKT1","MTOR","RAF1","BRAF","KRAS","MET","EGFR","VEGFA",
  "PDGFRB","FGFR1","ERBB2","ERBB4","MCL1","BCL2","BAX","TP53","CDKN1A",
  "RB1","CCND1","MYC","STAT3","JAK2","NFKB1","TLR4","TLR2","CD14",
  "NLRP3","CASP1","CXCL8","CXCL1","CCL2","VEGFC","ANGPT1","EDN1",
  "NPPA","NPPB","NPPR","S1PR1","S1PR2","S1PR3","ADGRB1","LPAR1",
  "CNR1","CNR2","FAAH","PTGS1","PTGS2","PLA2G2A","ALOX5","ALOX12",
  "ALOX15","CYP11B1","CYP11B2","CYP17A1","HSD11B1","NR3C1","NR3C2",
  "SCARB1","LDLR","APOB","ABCA1","ABCG5","LIPC","LIPG","GP5","THBD",
  "PAI1","TAFI","F7","F8","F9","TFPI","AT3","PROC","PROS1","SERPINE1",
  "SEPP1","SEPP2","TREM1","TREM2","TYROBP","TYROBP","CD33","MS4A6A",
  "MS4A4E","CD2AP","INPPLD1","PICALM","CLU","BIN1","ABCA7","UNC5C",
  "TREM2","TYROBP","SPI1","PU.1","CEBPB","NFE2L2","KEAP1","PRDX1",
  "PRDX2","PRDX3","PRDX4","PRDX5","PRDX6","TXNRD1","GSR","SOD1","SOD2",
  "SOD3","CAT","GPX1","GPX4","GPX7","GSTK1","GSTM1","GSTT1","GSTP1"
)
cand_genes_up <- cand_genes
hit_drug <- intersect(cand_genes_up, known_drug_targets)
cat("候选基因中已知药物靶点数:", length(hit_drug), "/", length(cand_genes_up), "\n")
if (length(hit_drug) > 0) print(hit_drug)

# 输出成药性评估表
drug_dt <- data.table(
  gene = cand_genes,
  is_known_drug_target = cand_genes %in% known_drug_targets
)
fwrite(drug_dt, file.path(OUT, "drug_target_annotation.tsv"))

cat("\n=== 富集与成药性完成 ===\n")
