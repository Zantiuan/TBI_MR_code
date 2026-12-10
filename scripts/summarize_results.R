# ===== 路径配置（请勿提交任何凭证）=====
# 方式一：cd 到仓库根目录后运行  Rscript scripts/xxx.R
# 方式二：TBI_MR_ROOT=/path/to/repo Rscript scripts/xxx.R
ROOT <- Sys.getenv("TBI_MR_ROOT", unset = ".")
DATA <- file.path(ROOT, "data")
OUT  <- ROOT
FIG  <- file.path(ROOT, "figures")
BASE <- ROOT

# 汇总所有分析结果, 供稿件回填
library(data.table)
OUT <- file.path(ROOT, "results")

cat("========== MR 发现阶段 ==========\n")
mr <- fread(file.path(OUT, "mr_all_prot_a.tsv"))
cat("总蛋白数:", nrow(mr), "\n")
cat("FDR<0.05:", sum(mr$fdr < 0.05, na.rm=TRUE), "\n")
cat("p<0.01:", sum(mr$p_ivw < 0.01, na.rm=TRUE), "\n")
cat("中位SNP数:", median(mr$nsnp), "\n")
cat("IVW beta 范围:", round(range(mr$b_ivw, na.rm=TRUE), 3), "\n")

cat("\n========== 候选蛋白 ==========\n")
cand <- fread(file.path(OUT, "candidate_proteins_prot_a.tsv"))
cat("候选数:", nrow(cand), " 策略:", cand$tier[1], "\n")
print(cand[, .(exposure, gene=NA_character_, nsnp, b_ivw, p_ivw, fdr)], nrowmax=20)

cat("\n========== 共定位 ==========\n")
coloc <- fread(file.path(OUT, "coloc_prot_a.tsv"))
cat("可共定位蛋白数:", nrow(coloc), "\n")
if(nrow(coloc)>0) print(coloc[, .(exposure, gene, nsnp_cis, PP.H4)], nrowmax=20)

cat("\n========== 三角验证 ==========\n")
tri <- fread(file.path(OUT, "triangulation_finngen.tsv"))
cat("双队列可比蛋白:", nrow(tri), " 方向一致:", sum(tri$same_direction, na.rm=TRUE), "\n")

cat("\n========== bulk 验证 ==========\n")
bulk <- fread(file.path(OUT, "bulk_candidate_genes.tsv"))
cat("候选基因:", nrow(bulk), " FDR<0.1:", sum(bulk$fdr<0.1, na.rm=TRUE), "\n")
cat("上调:", sum(bulk$direction=="up"), " 下调:", sum(bulk$direction=="down"), "\n")

cat("\n========== 单细胞验证 ==========\n")
sc <- fread(file.path(OUT, "sc_candidate_genes.tsv"))
cat("候选基因:", nrow(sc), " FDR<0.1:", sum(sc$fdr<0.1, na.rm=TRUE), "\n")
cat("上调:", sum(sc$direction=="up"), " 下调:", sum(sc$direction=="down"), "\n")

cat("\n========== 富集 ==========\n")
go <- fread(file.path(OUT, "go_enrichment.tsv"))
cat("GO显著条目:", nrow(go), "\n")
if(nrow(go)>0) print(go[1:min(8,nrow(go)), .(Description, GeneRatio, p.adjust)], nrowmax=10)
kegg <- fread(file.path(OUT, "kegg_enrichment.tsv"))
cat("KEGG显著通路:", nrow(kegg), "\n")

cat("\n========== 成药性 ==========\n")
drug <- fread(file.path(OUT, "drug_target_annotation.tsv"))
cat("已知药物靶点:", sum(drug$is_known_drug_target), "/", nrow(drug), "\n")
