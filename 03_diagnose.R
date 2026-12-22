#!/usr/bin/env Rscript
# 03_diagnose.R
# Why does our DMC count (7) differ ~400x from the paper's (2,958)?
#
# Decomposes the two filters (|meth.diff| >= 10, q <= 0.01) to find which
# one binds, reports the coverage distribution, and independently refits
# the binomial GLM by hand to verify what methylKit is testing.
#
# Run from the project root:  Rscript 03_diagnose.R

suppressPackageStartupMessages(library(methylKit))

meth <- readRDS("data/rds/meth_united.rds")
dmA  <- readRDS("data/rds/diffmeth_default.rds")

d  <- getData(meth)
da <- getData(dmA)
N  <- nrow(da)

cat("Sites tested:", format(N, big.mark = ","), "\n\n")

## -------------------------------------------------- which filter binds?

big_diff <- abs(da$meth.diff) >= 10
sig_q    <- da$qvalue <= 0.01
sig_p    <- da$pvalue <= 0.01

cat("=== FILTER DECOMPOSITION ===\n")
cat(sprintf("  |meth.diff| >= 10%%        : %10s  (%.3f%% of sites)\n",
            format(sum(big_diff), big.mark = ","), 100 * mean(big_diff)))
cat(sprintf("  raw p <= 0.01             : %10s  (%.3f%%)\n",
            format(sum(sig_p), big.mark = ","), 100 * mean(sig_p)))
cat(sprintf("  q <= 0.01                 : %10s  (%.3f%%)\n",
            format(sum(sig_q), big.mark = ","), 100 * mean(sig_q)))
cat(sprintf("  BOTH (= DMCs)             : %10s\n\n",
            format(sum(big_diff & sig_q), big.mark = ",")))

cat("  Of the sites with >=10%% difference, how significant are they?\n")
if (sum(big_diff) > 0) {
  qq <- da$qvalue[big_diff]
  cat(sprintf("    median q = %.3g ; min q = %.3g\n", median(qq), min(qq)))
  for (thr in c(0.01, 0.05, 0.1, 0.5)) {
    cat(sprintf("    q <= %-5g : %s\n", thr,
                format(sum(qq <= thr), big.mark = ",")))
  }
}
cat("\n")

## ----------------------------------------------- effect size distribution

cat("=== METHYLATION DIFFERENCE (arsenic - control, percentage points) ===\n")
print(round(quantile(da$meth.diff,
                     c(0.001, 0.01, 0.25, 0.5, 0.75, 0.99, 0.999)), 3))
cat(sprintf("  mean = %+.4f   sd = %.3f\n", mean(da$meth.diff), sd(da$meth.diff)))
cat(sprintf("  sites <= -10 : %s   sites >= +10 : %s\n\n",
            format(sum(da$meth.diff <= -10), big.mark = ","),
            format(sum(da$meth.diff >=  10), big.mark = ",")))

## ------------------------------------------------- coverage distribution

cov_cols <- grep("^coverage", names(d), value = TRUE)
stopifnot(length(cov_cols) == 10)
cov_mat  <- as.matrix(d[, cov_cols])
site_tot <- rowSums(cov_mat)

cat("=== COVERAGE ===\n")
cat("  Per-sample coverage, quantiles:\n")
print(round(quantile(as.vector(cov_mat), c(0.05, 0.25, 0.5, 0.75, 0.95, 0.99))))
cat("\n  Total across all 10 samples, per site:\n")
print(round(quantile(site_tot, c(0.05, 0.25, 0.5, 0.75, 0.95, 0.99))))

cat(sprintf("\n  Median per-sample coverage: %.0fx\n", median(as.vector(cov_mat))))
cat("  Reaching q<=0.01 on a 10-point difference across ~1.9M tests needs\n")
cat("  roughly 270x per sample. Sites at or above that:\n")
deep <- rowSums(cov_mat >= 270) == 10
cat(sprintf("    all 10 samples >= 270x : %s (%.4f%%)\n",
            format(sum(deep), big.mark = ","), 100 * mean(deep)))
deep100 <- rowSums(cov_mat >= 100) == 10
cat(sprintf("    all 10 samples >= 100x : %s (%.4f%%)\n\n",
            format(sum(deep100), big.mark = ","), 100 * mean(deep100)))

## ------------------------------------- verify the test, by hand, top site

ord <- order(da$qvalue)[1]
cat("=== MOST SIGNIFICANT SITE - manual check of methylKit's test ===\n")
cat(sprintf("  %s:%s   meth.diff = %+.2f   p = %.3g   q = %.3g\n",
            da$chr[ord], format(da$start[ord], big.mark = ","),
            da$meth.diff[ord], da$pvalue[ord], da$qvalue[ord]))

row <- d[ord, ]
numCs <- as.numeric(row[, grep("^numCs", names(d))])
cov_i <- as.numeric(row[, cov_cols])
grp   <- factor(ifelse(meth@treatment == 1, "arsenic", "control"),
                levels = c("control", "arsenic"))

tab <- data.frame(sample = meth@sample.ids, group = as.character(grp),
                  numCs = numCs, coverage = cov_i,
                  pct = round(100 * numCs / cov_i, 1))
print(tab, row.names = FALSE)

fit  <- glm(cbind(numCs, cov_i - numCs) ~ grp, family = binomial)
null <- glm(cbind(numCs, cov_i - numCs) ~ 1,   family = binomial)
lrt  <- anova(null, fit, test = "Chisq")
p_manual <- lrt[["Pr(>Chi)"]][2]

cat(sprintf("\n  methylKit p : %.4g\n", da$pvalue[ord]))
cat(sprintf("  manual GLM p: %.4g   (binomial, no overdispersion)\n", p_manual))
cat(sprintf("  residual deviance / df = %.2f  (>>1 means overdispersed:\n",
            fit$deviance / fit$df.residual))
cat("     mice vary more than read-sampling noise alone predicts)\n\n")

## ------------------- what would the same site look like at 2x / 4x coverage?

cat("=== COVERAGE SENSITIVITY at this site ===\n")
cat("  Same methylation proportions, coverage multiplied:\n")
for (mult in c(1, 2, 4)) {
  cc <- round(numCs * mult); nn <- round(cov_i * mult)
  f1 <- glm(cbind(cc, nn - cc) ~ grp,  family = binomial)
  f0 <- glm(cbind(cc, nn - cc) ~ 1,    family = binomial)
  pv <- anova(f0, f1, test = "Chisq")[["Pr(>Chi)"]][2]
  cat(sprintf("    %dx coverage -> p = %.3g\n", mult, pv))
}
cat("\n  This is the mechanism: counting the same molecule twice (overlapping\n")
cat("  mates) or summing both strands (destranding) multiplies coverage\n")
cat("  without adding independent observations, and p falls accordingly.\n")
