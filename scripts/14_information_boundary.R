#!/usr/bin/env Rscript
# ---------------------------------------------------------------------------
# 14_information_boundary.R
#
# Quantifies the information content of trans-pQTL instrument sets and the
# detectability boundary of the proteome-wide MR scan. This script reproduces:
#   * results/Supplementary_Table_S4_per_protein_F.csv  (per-protein F distribution)
#   * figures/Figure_information.png                    (main-text Figure 2)
#
# It also prints to stdout every quantity quoted in the Results section:
#   F statistics, Sigma(beta_x^2), R-squared, MAF structure, the 95% CI upper
#   bound distribution, the cis instrument coverage, and the candidate chain.
#
# Run from the repository root, or set TBI_MR_ROOT:
#   Rscript scripts/14_information_boundary.R
#   TBI_MR_ROOT=/path/to/repo Rscript scripts/14_information_boundary.R
#
# Inputs (intermediate caches produced by scripts 02 and 03, not tracked):
#   iv_prot_a.rds            list of per-protein instrument data frames
#   mr_summary_prot_a.rds    data frame of per-protein MR summaries
#   protein_gene_map.tsv     protein -> gene / chromosome / position map
# All are read from ROOT (the repository root).
# ---------------------------------------------------------------------------

ROOT <- Sys.getenv("TBI_MR_ROOT", unset = ".")

iv <- readRDS(file.path(ROOT, "iv_prot_a.rds"))
ms <- readRDS(file.path(ROOT, "mr_summary_prot_a.rds"))
pmap <- read.delim(file.path(ROOT, "data", "protein_gene_map.tsv"), stringsAsFactors = FALSE)

dir.create(file.path(ROOT, "results"), showWarnings = FALSE)
dir.create(file.path(ROOT, "figures"), showWarnings = FALSE)

# --- constants: FinnGen non-concussive TBI outcome -------------------------
n_case    <- 3193
n_control <- 215599

# ===========================================================================
# 1. Per-protein F-statistic distribution -> Supplementary Table S4
# ===========================================================================
rows <- list()
for (i in seq_along(iv)) {
  d <- iv[[i]]
  if (is.null(d) || nrow(d) == 0) next
  f <- (d$beta.exposure / d$se.exposure)^2
  f <- f[is.finite(f)]
  if (length(f) == 0) next
  rows[[length(rows) + 1]] <- data.frame(
    id_exposure = as.character(d$id.exposure[1]),
    protein     = as.character(d$exposure[1]),
    n_snp       = length(f),
    mean_F      = mean(f),
    median_F    = median(f),
    min_F       = min(f),
    max_F       = max(f),
    n_F_lt_10   = sum(f < 10),
    pct_F_lt_10 = 100 * sum(f < 10) / length(f),
    stringsAsFactors = FALSE
  )
}
s4 <- do.call(rbind, rows)
write.csv(s4, file.path(ROOT, "results", "Supplementary_Table_S4_per_protein_F.csv"),
          row.names = FALSE)

allF <- unlist(lapply(iv, function(d) {
  f <- (d$beta.exposure / d$se.exposure)^2
  f[is.finite(f)]
}))

# ===========================================================================
# 2. Instrument-set information: Sigma(beta_x^2), R-squared, MAF structure
# ===========================================================================
# R-squared is summed per SNP: R2_i = 2*f_i*(1-f_i)*beta_i^2. Because beta^2
# and MAF are strongly negatively correlated, R-squared CANNOT be reproduced
# by plugging a single MAF (e.g. the median) into the formula.
r2 <- vapply(iv, function(d) {
  f <- d$eaf.exposure
  sum(2 * f * (1 - f) * d$beta.exposure^2, na.rm = TRUE)
}, numeric(1))

s2 <- vapply(iv, function(d) sum(d$beta.exposure^2, na.rm = TRUE), numeric(1))

eaf_all <- unlist(lapply(iv, function(d) d$eaf.exposure))
bx_all  <- unlist(lapply(iv, function(d) d$beta.exposure))
maf_all <- pmin(eaf_all, 1 - eaf_all)
ok <- !is.na(maf_all) & !is.na(bx_all)
maf <- maf_all[ok]
bx2 <- bx_all[ok]^2

weight_maf <- weighted.mean(maf, bx2)   # beta^2-weighted mean MAF
# effect-weighted "equivalent" MAF that reproduces the median R-squared
s_med <- median(s2)
r_med <- median(r2)
f_eq  <- (1 - sqrt(1 - 2 * r_med / s_med)) / 2

# ===========================================================================
# 3. Detectability boundary: null-centred 95% exclusion bounds, exp(1.96*SE_ivw) (OR)
# ===========================================================================
# Upper bound under beta=0: exp(1.96 * SE_ivw). We compute the bound per
# protein FIRST, then summarise -- the median of the bounds (1.092), not
# exp(1.96 * median SE), is the reported quantity.
up <- exp(1.96 * ms$se_ivw)

# ===========================================================================
# 4. cis instrument coverage (post hoc, within the retained instrument sets)
# ---------------------------------------------------------------------------
# NOTE FOR AUTHORS / REVIEWERS: this is the corrected cis audit. An earlier
# one-off script used `pmap[id==id]` (missing comma + duplicate variable name),
# which in R resolves `id` to the data.frame column, making the comparison
# always TRUE and silently using the FIRST gene's locus for every protein.
# That bug produced 63/3222 (2.0%) cis proteins. The correct per-protein
# lookup below gives 670/3222 (20.8%) with >=1 cis instrument (P<1e-5),
# 529/3222 (16.4%) with >=1 genome-wide-significant cis instrument (P<5e-8),
# and 242/3222 (7.5%) with >=2 genome-wide-significant cis instruments.
# The revised manuscript (rev18_V4) now reports these corrected values.
# ===========================================================================
ids <- unlist(lapply(iv, function(d) d$id.exposure[1]))
cis <- vapply(seq_along(iv), function(i) {
  id <- ids[i]; d <- iv[[i]]
  info <- pmap[pmap$id == id, ]
  if (nrow(info) == 0 || is.na(info$gene[1]) || is.na(info$chr[1])) return(NA_real_)
  chr  <- as.integer(info$chr[1])
  lo   <- as.numeric(info$start[1]) - 1e6
  hi   <- as.numeric(info$end[1])   + 1e6
  mask <- !is.na(d$chr) & !is.na(d$pos) & d$chr == chr &
          d$pos >= lo & d$pos <= hi
  as.numeric(sum(mask))
}, numeric(1))

cis_gw <- vapply(seq_along(iv), function(i) {
  id <- ids[i]; d <- iv[[i]]
  info <- pmap[pmap$id == id, ]
  if (nrow(info) == 0 || is.na(info$chr[1])) return(NA_real_)
  chr  <- as.integer(info$chr[1])
  lo   <- as.numeric(info$start[1]) - 1e6
  hi   <- as.numeric(info$end[1])   + 1e6
  mask <- !is.na(d$chr) & !is.na(d$pos) & d$chr == chr &
          d$pos >= lo & d$pos <= hi & !is.na(d$pval.exposure) &
          d$pval.exposure < 5e-8
  as.numeric(sum(mask))
}, numeric(1))

# ===========================================================================
# 5. Main-text Figure 2: information + detectability boundary
# ===========================================================================
png(file.path(ROOT, "figures", "Figure_information.png"),
    width = 2400, height = 1000, res = 300)
par(mfrow = c(1, 2), mar = c(4.5, 4.5, 2.5, 1), cex.lab = 1.0, cex.axis = 0.9)
hist(s2, breaks = 60, col = "#6baed6", border = "white",
     main = "A  Instrument-set information",
     xlab = expression(Sigma*beta[x]^2), ylab = "Number of proteins")
abline(v = median(s2), col = "#b2182b", lwd = 2, lty = 2)
legend("topright", legend = paste0("median = ", round(median(s2), 2)),
       col = "#b2182b", lty = 2, bty = "n", cex = 0.9)
hist(up, breaks = 60, col = "#74c476", border = "white",
     main = "B  Null-centred 95% exclusion bound",
     xlab = "95% exclusion bound, exp(1.96 x SE) (OR)", ylab = "Number of proteins",
     xlim = c(1, quantile(up, .99)))
abline(v = median(up), col = "#b2182b", lwd = 2, lty = 2)
legend("topright", legend = paste0("median = ", round(median(up), 3)),
       col = "#b2182b", lty = 2, bty = "n", cex = 0.9)
dev.off()

# ===========================================================================
# 6. Report all quoted quantities
# ===========================================================================
cat("=== F statistics (all instruments) ===\n")
cat("n instruments:", length(allF),
    " mean F:", round(mean(allF), 2),
    " median F:", round(median(allF), 2),
    " min F:", round(min(allF), 2),
    " n(F<10):", sum(allF < 10), "\n")

cat("\n=== Sigma(beta_x^2) per protein ===\n")
cat("median:", round(median(s2), 3),
    " IQR:", round(quantile(s2, .25), 2), "-", round(quantile(s2, .75), 2), "\n")

cat("\n=== R-squared per protein (summed per SNP) ===\n")
cat("median:", round(median(r2), 4),
    " IQR:", round(quantile(r2, .25), 3), "-", round(quantile(r2, .75), 3), "\n")
cat("median MAF:", round(median(maf), 4),
    " mean MAF:", round(mean(maf), 4),
    " beta2-weighted MAF:", round(weight_maf, 4),
    " equivalent MAF:", round(f_eq, 4), "\n")
cat("corr(log MAF, log beta2):",
    round(cor(log(maf), log(bx2)), 3), "\n")
cat("NOTE: plugging median MAF (", round(median(maf), 3),
    ") into 2f(1-f)Sigma(beta^2) gives ",
    round(2 * median(maf) * (1 - median(maf)) * s_med, 3),
    " -- an OVER-estimate. Do not report this value.\n", sep = "")

cat("\n=== Null-centred 95% exclusion bound exp(1.96*SE), per protein then summarised ===\n")
cat("median:", round(median(up), 4),
    " IQR:", round(quantile(up, .25), 4), "-", round(quantile(up, .75), 4),
    " 95th:", round(quantile(up, .95), 4),
    " max:", round(max(up), 4), "\n")

cat("\n=== cis coverage (gene +/- 1Mb, within retained clumped sets) ===\n")
cat("proteins:", length(cis),
    " with >=1 cis (P<1e-5):", sum(cis > 0, na.rm = TRUE),
    " with >=1 cis GW (P<5e-8):", sum(cis_gw > 0, na.rm = TRUE),
    " with >=2 cis GW:", sum(cis_gw >= 2, na.rm = TRUE), "\n")

cat("\nWrote:\n  results/Supplementary_Table_S4_per_protein_F.csv\n",
    "  figures/Figure_information.png\n", sep = "")
