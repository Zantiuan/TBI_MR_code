# ============================================================================
# 15_cis_only_sensitivity.R
# cis-only sensitivity analysis (post hoc, exploratory).
#
# Reuses ONLY data already present in the project -- no re-download:
#   * iv_prot_a.rds              retained prot-a instrument sets (with chr/pos)
#   * protein_gene_map.tsv       protein -> gene / chr / start / end (gene body)
#   * finn_tbi_outcome.txt.gz    filtered FinnGen non-concussive TBI outcome
#
# Design (per user specification):
#   1. cis SNP = instrument within +/-1 Mb of the gene body, P < 1e-5.
#      One lead cis SNP (smallest exposure P) per protein -> Wald ratio.
#      All cis SNPs retained for step 4.
#   2. Wald ratio: beta = beta_out / beta_x (sign carried by beta_x),
#      SE = SE_out / |beta_x| (delta method), OR = exp(beta),
#      95% CI = exp(beta +/- 1.96*SE), two-sided p from normal.
#      F = beta_x^2 / SE_x^2; single-SNP R^2 = 2*f*(1-f)*beta_x^2.
#      Allele direction is taken AS-IS from the main harmonisation
#      (harmonise_data action = 2); no second alignment step.
#   3. Benjamini-Hochberg FDR over all lead-SNP p-values; report FDR<0.05 count
#      and the 10 smallest p-values.
#   4. For proteins with >=2 genome-wide-significant cis SNPs (P < 5e-8),
#      multi-SNP IVW; MR-Egger intercept when >=3. Direction agreement with
#      the lead-SNP Wald ratio reported as a percentage.
#   5. Cross-check: how many of the 15 exploratory candidates fall in the cis
#      subset, and whether cis direction agrees with the main trans estimate.
#   6. Output: Supplementary Table S5 (one row per lead cis protein) + a
#      plain-text summary consumed when writing Results section 3.3.
#
# IMPLEMENTATION NOTE: all cis instruments from all proteins are collected into
# ONE exposure table and harmonised in a single call to harmonise_data(action=2).
# Allele/strand handling is per-SNP, so this is identical to calling it per
# protein but far faster.
#
# Run from repo root:  Rscript scripts/15_cis_only_sensitivity.R
# Paths honour TBI_MR_ROOT (default "."), matching other scripts in this repo.
# ============================================================================
suppressPackageStartupMessages({
  library(data.table)
  library(TwoSampleMR)
})

ROOT  <- Sys.getenv("TBI_MR_ROOT", unset = ".")
DATA  <- file.path(ROOT, "data")
RES   <- file.path(ROOT, "results")
dir.create(RES, showWarnings = FALSE, recursive = TRUE)

iv    <- readRDS(file.path(DATA, "iv_prot_a.rds"))          # list of data.tables
# Read as data.frame (NOT fread/data.table): `pmap[pmap$id == id, ]` relies on
# base data.frame semantics. Under data.table the column `id` shadows the loop
# variable and the comparison becomes always-TRUE (the original 2.0% bug).
pmap  <- read.delim(file.path(DATA, "protein_gene_map.tsv"), stringsAsFactors = FALSE)
out   <- fread(file.path(DATA, "finn_tbi_outcome.txt.gz"))  # harmonised-ready outcome
cand  <- fread(file.path(RES,  "candidate_proteins_prot_a.tsv"))
mall  <- fread(file.path(RES,  "mr_all_prot_a.tsv"))

WIN   <- 1e6      # +/-1 Mb around gene body
P_CIS <- 1e-5
P_GW  <- 5e-8

cat("iv proteins:", length(iv), " pmap rows:", nrow(pmap),
    " outcome SNPs:", nrow(out), " candidates:", nrow(cand), "\n")

# ---------------------------------------------------------------------------
# Step 1: collect every cis instrument into one exposure table.
# ---------------------------------------------------------------------------
ids <- unlist(lapply(iv, function(d) d$id.exposure[1]))
nm_prot <- unlist(lapply(iv, function(d) d$exposure[1]))

cis_list    <- list()   # exposure-format rows (for harmonise_data)
gene_of     <- character(0)
chr_of      <- integer(0)
n_cis_raw   <- integer(0)   # per protein: count of pre-harmonisation cis SNPs
n_gw_raw    <- integer(0)   # per protein: count of GW-significant cis SNPs
kept_ids    <- character(0)
kept_names  <- character(0)

for (i in seq_along(iv)) {
  id   <- ids[i]
  d    <- as.data.table(iv[[i]])
  info <- pmap[pmap$id == id, ]
  if (nrow(info) == 0 || is.na(info$gene[1]) || is.na(info$chr[1])) next
  chr <- suppressWarnings(as.integer(info$chr[1]))
  if (is.na(chr)) next   # X/Y / alt contigs have no numeric iv chr -> no cis match
  lo  <- as.numeric(info$start[1]) - WIN
  hi  <- as.numeric(info$end[1])   + WIN

  mask <- !is.na(d$chr) & !is.na(d$pos) & d$chr == chr &
          d$pos >= lo & d$pos <= hi &
          !is.na(d$pval.exposure) & d$pval.exposure < P_CIS
  dcis <- d[mask]
  if (nrow(dcis) == 0) next

  cis_list[[length(cis_list) + 1L]] <- data.table(
    SNP                    = dcis$SNP,
    id.exposure            = dcis$id.exposure,
    exposure               = dcis$exposure,
    effect_allele.exposure = dcis$effect_allele,
    other_allele.exposure  = dcis$other_allele,
    beta.exposure          = dcis$beta.exposure,
    se.exposure            = dcis$se.exposure,
    eaf.exposure           = dcis$eaf.exposure,
    pval.exposure          = dcis$pval.exposure,
    chr                    = chr,
    pos                    = dcis$pos
  )
  gene_of    <- c(gene_of, info$gene[1])
  chr_of     <- c(chr_of, chr)
  n_cis_raw  <- c(n_cis_raw, nrow(dcis))
  n_gw_raw   <- c(n_gw_raw, sum(!is.na(dcis$pval.exposure) & dcis$pval.exposure < P_GW))
  kept_ids   <- c(kept_ids, id)
  kept_names <- c(kept_names, nm_prot[i])
}

EXP <- rbindlist(cis_list)
names(gene_of) <- names(chr_of) <- kept_ids
cat("proteins with >=1 raw cis SNP:", length(kept_ids),
    " total cis SNP rows:", nrow(EXP), "\n")

# One harmonisation call for ALL cis instruments (action = 2, same as main).
h <- suppressWarnings(harmonise_data(exposure = EXP, outcome = out, action = 2))
h <- as.data.table(h)
h <- h[mr_keep == TRUE]
cat("harmonised cis SNP rows (mr_keep):", nrow(h), "\n")
if (nrow(h) == 0) stop("No harmonised cis instruments")

# Attach per-protein annotation via an explicit join (robust to name shadowing)
ann <- data.table(
  id.exposure = kept_ids,
  gene        = gene_of,
  cis_chr     = chr_of,
  n_cis       = n_cis_raw,
  n_gw        = n_gw_raw
)
h <- merge(h, ann, by = "id.exposure", all.x = TRUE)
# harmonise_data drops chr/pos; attach SNP position from the exposure table
pos_map <- setNames(EXP$pos, EXP$SNP)
h[, pos := as.integer(pos_map[SNP])]

# ---------------------------------------------------------------------------
# Steps 2-3: lead cis SNP per protein -> Wald ratio -> BH FDR
# ---------------------------------------------------------------------------
setorder(h, id.exposure, pval.exposure)
lead <- h[, .SD[1], by = id.exposure]

bx <- lead$beta.exposure; sx <- lead$se.exposure
by <- lead$beta.outcome; sy <- lead$se.outcome
f  <- lead$eaf.exposure
ok <- !is.na(bx) & !is.na(sx) & !is.na(by) & !is.na(sy) & bx != 0
lead <- lead[ok]
bx <- lead$beta.exposure; sx <- lead$se.exposure
by <- lead$beta.outcome; sy <- lead$se.outcome; f <- lead$eaf.exposure

wald_b  <- by / bx
wald_se <- sy / abs(bx)
pval    <- 2 * pnorm(-abs(wald_b / wald_se))
f_x     <- (bx / sx)^2
r2      <- ifelse(!is.na(f), 2 * f * (1 - f) * bx^2, NA_real_)

S5 <- lead[, .(
  id_exposure = id.exposure,
  protein     = exposure,
  gene        = gene,
  cis_snp     = SNP,
  chr_pos     = paste0(cis_chr, ":", pos),
  EA          = effect_allele.exposure,
  OA          = other_allele.exposure,
  EAF         = eaf.exposure,
  beta_x      = beta.exposure,
  se_x        = se.exposure,
  F           = (beta.exposure / se.exposure)^2,
  R2          = ifelse(!is.na(eaf.exposure),
                       2 * eaf.exposure * (1 - eaf.exposure) * beta.exposure^2,
                       NA_real_),
  beta_out    = beta.outcome,
  se_out      = se.outcome,
  wald_beta   = wald_b,
  OR          = exp(wald_b),
  CI_low      = exp(wald_b - 1.96 * wald_se),
  CI_high     = exp(wald_b + 1.96 * wald_se),
  pval        = pval,
  n_cis       = n_cis,
  n_cis_gw    = n_gw
)]
S5[, FDR := p.adjust(pval, method = "BH")]
setkey(S5, pval)
fwrite(S5, file.path(RES, "Supplementary_Table_S5_cis_only.csv"))

# ---------------------------------------------------------------------------
# Step 4: multi-SNP IVW (+ Egger) for proteins with >=2 GW-significant cis SNPs
# ---------------------------------------------------------------------------
multi_ids <- S5[n_cis_gw >= 2, id_exposure]
multi_rows <- list()
for (id in multi_ids) {
  gw <- h[id.exposure == id & !is.na(pval.exposure) & pval.exposure < P_GW]
  if (nrow(gw) < 2) next
  # mr_ivw() is the same estimator used by mr() but takes vectors directly
  # (no per-call data preparation), so 242 proteins complete quickly.
  ivw <- suppressWarnings(try(mr_ivw(
    b_exp = gw$beta.exposure, b_out = gw$beta.outcome,
    se_exp = gw$se.exposure, se_out = gw$se.outcome,
    parameters = default_parameters()), silent = TRUE))
  if (inherits(ivw, "try-error") || is.null(ivw$b)) next
  b_ivw <- as.numeric(ivw$b); se_ivw <- as.numeric(ivw$se); p_ivw <- as.numeric(ivw$pval)
  b_eg <- NA_real_; p_eg_int <- NA_real_
  if (nrow(gw) >= 3) {
    # mr_egger_regression returns intercept as `b_i` and its p-value as `pval_i`
    eg <- suppressWarnings(try(mr_egger_regression(
      b_exp = gw$beta.exposure, b_out = gw$beta.outcome,
      se_exp = gw$se.exposure, se_out = gw$se.outcome), silent = TRUE))
    if (!inherits(eg, "try-error") && is.list(eg) && !is.null(eg$b_i)) {
      b_eg <- as.numeric(eg$b_i); p_eg_int <- as.numeric(eg$pval_i)
    }
  }
  lb <- S5[id_exposure == id, wald_beta]
  multi_rows[[length(multi_rows) + 1L]] <- data.table(
    id_exposure = id, gene = S5[id_exposure == id, gene][1], n_gw_cis = nrow(gw),
    ivw_beta = b_ivw, ivw_se = se_ivw, ivw_p = p_ivw,
    egger_intercept = b_eg, egger_intercept_p = p_eg_int,
    lead_wald_beta = lb,
    direction_agree = as.integer(sign(b_ivw) == sign(lb))
  )
}
MULTI <- if (length(multi_rows)) rbindlist(multi_rows) else data.table()
if (nrow(MULTI)) fwrite(MULTI, file.path(RES, "cis_only_multisnp_sensitivity.tsv"), sep = "\t")

# ---------------------------------------------------------------------------
# Step 5: cross-check against the 15 exploratory candidates
# ---------------------------------------------------------------------------
cand_ids <- cand$id.exposure
hit <- S5[id_exposure %in% cand_ids]
trans_b <- setNames(mall$b_ivw, mall$id.exposure)
cross <- data.table(
  id_exposure = hit$id_exposure, gene = hit$gene,
  cis_beta = hit$wald_beta,
  trans_beta = trans_b[hit$id_exposure],
  direction_agree = as.integer(sign(hit$wald_beta) == sign(trans_b[hit$id_exposure]))
)
if (nrow(cross)) fwrite(cross, file.path(RES, "cis_only_candidate_crosscheck.tsv"), sep = "\t")

# ---------------------------------------------------------------------------
# Step 6: plain-text summary for manuscript writing
# ---------------------------------------------------------------------------
sink(file.path(RES, "cis_only_summary.txt"))
cat("cis_only_summary\n================\n")
cat("proteins_raw_cis:", length(kept_ids), "\n")
cat("proteins_analysed:", nrow(S5), "\n")
cat("cis_snp_rows_harmonised:", nrow(h), "\n")
cat("lead p smallest:", sprintf("%.4g", min(S5$pval)), "\n")
cat("lead FDR smallest:", sprintf("%.4g", min(S5$FDR)), "\n")
cat("n_FDR_lt_0.05:", sum(S5$FDR < 0.05), "\n")
cat("median_abs_wald_beta:", sprintf("%.4f", median(abs(S5$wald_beta))), "\n")
cat("median_F:", sprintf("%.3f", median(S5$F)), "\n")
cat("median_R2:", sprintf("%.4f", median(S5$R2, na.rm = TRUE)), "\n")
cat("proteins_n_cis_gw_ge2:", length(multi_ids), "\n")
if (nrow(MULTI)) {
  cat("multiSNP_n:", nrow(MULTI), "\n")
  cat("multiSNP_direction_agree:", sum(MULTI$direction_agree), "/", nrow(MULTI), "=",
      sprintf("%.1f%%", 100 * mean(MULTI$direction_agree)), "\n")
  cat("multiSNP_n_with_egger:", sum(!is.na(MULTI$egger_intercept)), "\n")
} else cat("multiSNP_n: 0\n")
cat("candidates_in_cis:", nrow(cross), "\n")
if (nrow(cross)) cat("candidates_direction_agree:", sum(cross$direction_agree), "/", nrow(cross), "\n")
cat("\nTop 10 smallest p (lead Wald ratio):\n")
print(as.data.table(S5[order(pval)][seq_len(min(10, .N)), .(protein, gene, cis_snp, pval, FDR, OR, CI_low, CI_high)]))
cat("\nCandidate cross-check:\n")
if (nrow(cross)) print(cross) else cat("(none)\n")
sink()

cat("DONE. Table S5 rows:", nrow(S5), " multiSNP rows:", nrow(MULTI), "\n")
