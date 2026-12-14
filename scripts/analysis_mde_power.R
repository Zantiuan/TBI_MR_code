# Minimum detectable effect (MDE) and statistical power analysis
# Two-sample MR of the plasma proteome (3,222 proteins) against the FinnGen
# non-concussive TBI outcome (finn-b-TRAUMBRAIN_NONCONCUS).
#
# Per-SNP variance of the outcome association (logOR scale) under the standard
# approximation for a standardized exposure:
#   SE_snp = sqrt(1/(n_case * p(1-p)) + 1/(n_control * p(1-p))),  p = MAF
# IVW estimate averages k independent instruments:
#   SE_IVW = SE_snp / sqrt(k)
# MDE at 80% power (two-sided alpha = 0.05):
#   MDE_logOR = (z_0.975 + z_0.80) * SE_IVW,  z_0.975 + z_0.80 = 2.802
#   MDE_OR = exp(MDE_logOR)
# Output: results/mde_power_analysis.tsv

n_case    <- 3193
n_control <- 215599
z_crit    <- qnorm(0.975) + qnorm(0.80)   # 2.802

mafs <- c(0.05, 0.10, 0.15, 0.20, 0.25, 0.30)
ks   <- c(1, 5, 10, 15, 20, 23, 25, 30)  # 23 = observed median number of IVs;
                                          # 1 = single-SNP analysis; 5 = few effective
                                          # independent SNPs under LD

rows <- lapply(mafs, function(maf) {
  p     <- maf
  se_snp <- sqrt(1 / (n_case * p * (1 - p)) + 1 / (n_control * p * (1 - p)))
  lapply(ks, function(k) {
    data.frame(
      MAF            = maf,
      k_instruments  = k,
      SE_per_SNP     = se_snp,
      SE_IVW         = se_snp / sqrt(k),
      MDE_logOR      = z_crit * se_snp / sqrt(k),
      MDE_OR         = exp(z_crit * se_snp / sqrt(k)),
      stringsAsFactors = FALSE
    )
  })
})

out <- do.call(rbind, unlist(rows, recursive = FALSE))
dir.create("results", showWarnings = FALSE)
write.table(out, file.path("results", "mde_power_analysis.tsv"),
            sep = "\t", row.names = FALSE, col.names = TRUE, quote = FALSE)
cat("Wrote results/mde_power_analysis.tsv\n")
print(out)
