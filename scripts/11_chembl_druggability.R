# ===== 路径配置（请勿提交任何凭证）=====
# 方式一：cd 到仓库根目录后运行  Rscript scripts/xxx.R
# 方式二：TBI_MR_ROOT=/path/to/repo Rscript scripts/xxx.R
ROOT <- Sys.getenv("TBI_MR_ROOT", unset = ".")
DATA <- file.path(ROOT, "data")
OUT  <- ROOT
FIG  <- file.path(ROOT, "figures")
BASE <- ROOT

# 11_chembl_druggability.R
# 用 ChEMBL 开放 API 对 15 个候选基因查询药物-靶点关联 (mechanism 资源, max_phase 口径)
suppressMessages({library(jsonlite); library(data.table)})

BASE <- "https://www.ebi.ac.uk/chembl/api/data"

cand <- fread(file.path(OUT, "results", "candidate_proteins_prot_a.tsv"))
pmap <- fread(file.path(OUT, "protein_gene_map.tsv"))
cand_gene <- merge(cand[, .(id.exposure, exposure)], pmap[, .(id, gene)],
                   by.x = "id.exposure", by.y = "id", all.x = TRUE)
cand_gene <- cand_gene[!is.na(gene)]
cat("候选蛋白数:", nrow(cand_gene), " 有基因注释:", nrow(cand_gene), "\n")

phase_label <- function(p) {
  ifelse(p == 4, "Approved",
         ifelse(p == 3, "Phase III",
                ifelse(p == 2, "Phase II",
                       ifelse(p == 1, "Phase I",
                              ifelse(p == 0, "Preclinical", "No phase")))))
}

fetch_json <- function(url) {
  try(fromJSON(url, simplifyVector = FALSE), silent = TRUE)
}

chembl_for_gene <- function(gene) {
  # 1. 搜索靶点
  url_s <- sprintf("%s/target/search.json?q=%s&search_type=entity_name&organism_id=9606&limit=50", BASE, gene)
  tg <- fetch_json(url_s)
  Sys.sleep(0.4)
  targets <- if (is.list(tg) && "targets" %in% names(tg)) tg$targets else NULL
  if (is.null(targets) || length(targets) == 0) return(NULL)
  # 2. 校验基因符号出现在靶点组件中
  verify <- function(tgt) {
    comps <- tgt$target_components
    if (is.null(comps)) return(FALSE)
    for (c in comps) {
      syns <- c$target_component_synonyms
      if (!is.null(syns)) {
        if (any(sapply(syns, function(s) tolower(s$component_synonym) == tolower(gene)))) return(TRUE)
      }
      desc <- tolower(c$component_description)
      if (desc == tolower(gene)) return(TRUE)
    }
    return(FALSE)
  }
  hits <- Filter(verify, targets)
  if (length(hits) == 0) return(NULL)
  # 3. 对每个验证通过的靶点查 mechanism 关联
  rows <- list()
  for (t in hits[1:min(2, length(hits))]) {
    tid <- t$target_chembl_id
    url_m <- sprintf("%s/mechanism.json?target_chembl_id=%s&limit=100", BASE, tid)
    mec <- fetch_json(url_m)
    Sys.sleep(0.4)
    mecs <- if (is.list(mec) && "mechanisms" %in% names(mec)) mec$mechanisms else NULL
    if (is.null(mecs) || length(mecs) == 0) {
      rows[[length(rows) + 1]] <- data.table(
        target_chembl_id = tid, target_name = t$pref_name,
        n_mechanisms = 0L, max_phase = 0L,
        moa_at_max = "", example_drugs = "")
      next
    }
    mp <- max(vapply(mecs, function(m) as.numeric(m$max_phase[[1]]), numeric(1)), na.rm = TRUE)
    best <- mecs[vapply(mecs, function(m) as.numeric(m$max_phase[[1]]), numeric(1)) == mp]
    # 取 max_phase 药物的示例名称 (最多 5 个)
    drug_ids <- unique(best$molecule_chembl_id)[1:min(5, length(unique(best$molecule_chembl_id)))]
    drug_names <- vapply(drug_ids, function(d) {
      url_d <- sprintf("%s/molecule/%s.json", BASE, d)
      dj <- fetch_json(url_d)
      Sys.sleep(0.3)
      if (is.list(dj) && "pref_name" %in% names(dj)) as.character(dj$pref_name[[1]]) else d
    }, character(1))
    moa <- paste(unique(best$mechanism_of_action), collapse = "; ")
    rows[[length(rows) + 1]] <- data.table(
      target_chembl_id = tid, target_name = t$pref_name,
      n_mechanisms = as.integer(length(mecs)), max_phase = as.integer(mp),
      moa_at_max = moa, example_drugs = paste(drug_names, collapse = "; "))
  }
  do.call(rbind, rows)
}

res_list <- lapply(seq_len(nrow(cand_gene)), function(i) {
  g <- cand_gene$gene[i]
  cat("[", i, "]", g, cand_gene$exposure[i], "\n", sep = "")
  r <- chembl_for_gene(g)
  if (is.null(r)) {
    data.table(gene = g, exposure = cand_gene$exposure[i],
               target_chembl_id = NA_character_, target_name = NA_character_,
               n_mechanisms = 0L, max_phase = 0L, moa_at_max = "", example_drugs = "")
  } else {
    cbind(data.table(gene = g, exposure = cand_gene$exposure[i]), r)
  }
})
res <- rbindlist(res_list)
res[, phase_label := phase_label(max_phase)]
fwrite(res, file.path(OUT, "results", "drug_target_chembl.tsv"))
saveRDS(res, file.path(OUT, "results", "drug_target_chembl.rds"))
cat("\n=== ChEMBL 成药性查询完成 ===\n")
cat("命中药物靶点关联(max_phase>=1)的基因数:", sum(res$max_phase >= 1), "/", nrow(res), "\n")
print(res[max_phase >= 1, .(gene, exposure, max_phase, phase_label, n_mechanisms, moa_at_max, example_drugs)])
