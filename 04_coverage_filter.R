#!/usr/bin/env Rscript
# 04_coverage_filter.R
#
# The unfiltered run's most significant site (chr2:98,666,393) carried
# ~250,000x coverage against a genome median of 30x. That is not a
# measurement of one CpG; it is reads from many copies of a repeat
# collapsing onto one representative position. Its effect size was
# -1.26 points, yet p = 1e-93, purely from coverage.
#
# Neither this analysis nor the paper applied a coverage ceiling. This
# script adds one (99.9th percentile per sample, methylKit's standard)
# and recalls DMCs, so we can see:
#   - how many sites the ceiling removes
#   - whether the DMC count changes
#   - what the genome-wide overdispersion actually looks like
#
# Run from the project root:  caffeinate -i Rscript 04_coverage_filter.R

suppressPackageStartupMessages(library(methylKit))

CORES    <- 4
HI_PERC  <- 99.9   # coverage ceiling, per sample
N_SAMPLE <- 5000   # sites sampled for the overdispersion distribution

cat("methylKit version:", as.character(packageVersion("methylKit")), "\n\n")

## ------------------------------------ what the ceiling will remove, first

meth_unf <- readRDS("data/rds/meth_united.rds")
dm_unf   <- readRDS("data/rds/diffmeth_default.rds")
d_unf    <- getData(meth_unf)
da_unf   <- getData(dm_unf)

cov_cols <- grep("^coverage", names(d_unf), value = TRUE)
cov_mat  <- as.matrix(d_unf[, cov_cols])

cat("=== COVERAGE TAIL (unfiltered) ===\n")
print(round(quantile(as.vector(cov_mat),
                     c(0.5, 0.99, 0.999, 0.9999, 0.99999, 1))))
cat("\n")

sig <- which(da_unf$qvalue <= 0.01)
cat(sprintf("=== THE %d SITES WITH q <= 0.01 (unfiltered) ===\n", length(sig)))
insp <- data.frame(
  site      = sprintf("%s:%s", da_unf$chr[sig],
                      format(da_unf$start[sig], big.mark = ",")),
  meth.diff = round(da_unf$meth.diff[sig], 2),
  qvalue    = signif(da_unf$qvalue[sig], 3),
  med_cov   = round(apply(cov_mat[sig, , drop = FALSE], 1, median)),
  passes10  = abs(da_unf$meth.diff[sig]) >= 10
)
insp <- insp[order(-insp$med_cov), ]
print(insp, row.names = FALSE)
cat(sprintf("\n  median coverage of these sites : %s\n",
            format(round(median(insp$med_cov)), big.mark = ",")))
cat(sprintf("  genome-wide median coverage    : %s\n\n",
            format(round(median(as.vector(cov_mat))), big.mark = ",")))

## -------------------------------- genome-wide overdispersion distribution

cat("=== OVERDISPERSION, ", N_SAMPLE, " random sites ===\n", sep = "")
cat("  (residual deviance / df from a binomial GLM; 1 = binomial noise only)\n")

grp <- factor(ifelse(meth_unf@treatment == 1, "arsenic", "control"),
              levels = c("control", "arsenic"))
numC_cols <- grep("^numCs", names(d_unf), value = TRUE)

set.seed(1)
idx  <- sample(nrow(d_unf), min(N_SAMPLE, nrow(d_unf)))
disp <- vapply(idx, function(i) {
  cc <- as.numeric(d_unf[i, numC_cols])
  nn <- as.numeric(d_unf[i, cov_cols])
  if (any(nn == 0)) return(NA_real_)
  f <- suppressWarnings(glm(cbind(cc, nn - cc) ~ grp, family = binomial))
  if (f$df.residual == 0) return(NA_real_)
  f$deviance / f$df.residual
}, numeric(1))
disp <- disp[is.finite(disp)]

print(round(quantile(disp, c(0.05, 0.25, 0.5, 0.75, 0.95, 0.99)), 2))
cat(sprintf("  mean = %.2f ; sites with dispersion > 2 : %.1f%%\n",
            mean(disp), 100 * mean(disp > 2)))
cat("  Model A assumes this value is 1 everywhere.\n\n")

## ----------------------------------------------- re-read with the ceiling

samples   <- read.csv("samples.csv", stringsAsFactors = FALSE)
cov_files <- file.path("data/methylation",
                       paste0(samples$run, "_1_val_1_bismark_bt2_pe.bismark.cov.gz"))
treatment <- ifelse(samples$group == "arsenic", 1L, 0L)

cat("Re-reading coverage files ...\n")
myobj <- methRead(location  = as.list(cov_files),
                  sample.id = as.list(samples$sample),
                  assembly  = "mm10",
                  treatment = treatment,
                  context   = "CpG",
                  pipeline  = "bismarkCoverage",
                  mincov    = 10)

cat(sprintf("Applying coverage ceiling at the %.1fth percentile ...\n", HI_PERC))
filt <- filterByCoverage(myobj, lo.count = 10, lo.perc = NULL,
                         hi.count = NULL, hi.perc = HI_PERC)

before <- sapply(myobj, function(x) nrow(getData(x)))
after  <- sapply(filt,  function(x) nrow(getData(x)))
cat("\nSites per sample, before -> after ceiling:\n")
print(data.frame(sample = samples$sample, before = before, after = after,
                 removed = before - after,
                 pct = round(100 * (before - after) / before, 3)),
      row.names = FALSE)
cat("\n")

cat("Uniting ...\n")
meth_f <- unite(filt)
n_f <- nrow(getData(meth_f))
cat(sprintf("CpGs after ceiling : %s  (unfiltered: %s)\n\n",
            format(n_f, big.mark = ","),
            format(nrow(d_unf), big.mark = ",")))

saveRDS(meth_f, "data/rds/meth_united_covfilt.rds")

## ------------------------------------------------------ recall DMCs

call_dmcs <- function(m, od, label) {
  cat("=== ", label, " ===\n", sep = "")
  t0 <- Sys.time()
  dm <- calculateDiffMeth(m, overdispersion = od, test = "Chisq",
                          mc.cores = CORES)
  cat("  elapsed:", round(difftime(Sys.time(), t0, units = "mins"), 1), "min\n")
  hypo  <- getMethylDiff(dm, difference = 10, qvalue = 0.01, type = "hypo")
  hyper <- getMethylDiff(dm, difference = 10, qvalue = 0.01, type = "hyper")
  nh <- nrow(getData(hypo)); nhy <- nrow(getData(hyper))
  dd <- getData(dm)
  cat(sprintf("  sites with |diff| >= 10 : %s\n",
              format(sum(abs(dd$meth.diff) >= 10), big.mark = ",")))
  cat(sprintf("  sites with q <= 0.01    : %s\n",
              format(sum(dd$qvalue <= 0.01), big.mark = ",")))
  cat(sprintf("  hypoDMCs  : %6s   (paper: 2,958)\n", format(nh, big.mark = ",")))
  cat(sprintf("  hyperDMCs : %6s   (paper:   905)\n\n", format(nhy, big.mark = ",")))
  list(diff = dm, hypo = hypo, hyper = hyper, n_hypo = nh, n_hyper = nhy)
}

Af <- call_dmcs(meth_f, "none", "A. defaults, coverage-filtered")
Bf <- call_dmcs(meth_f, "MN",   "B. overdispersion MN, coverage-filtered")

saveRDS(Af$diff, "data/rds/diffmeth_default_covfilt.rds")
saveRDS(Bf$diff, "data/rds/diffmeth_overdispersion_covfilt.rds")

## ---------------------------------------------------------------- summary

cat("=== SUMMARY: DMC COUNTS ACROSS ALL FOUR RUNS ===\n")
dmB_unf <- readRDS("data/rds/diffmeth_overdispersion.rds")
nh_unfB <- nrow(getData(getMethylDiff(dmB_unf, difference = 10,
                                      qvalue = 0.01, type = "hypo")))
nhy_unfB <- nrow(getData(getMethylDiff(dmB_unf, difference = 10,
                                       qvalue = 0.01, type = "hyper")))
nh_unfA <- nrow(getData(getMethylDiff(dm_unf, difference = 10,
                                      qvalue = 0.01, type = "hypo")))
nhy_unfA <- nrow(getData(getMethylDiff(dm_unf, difference = 10,
                                       qvalue = 0.01, type = "hyper")))

summ <- data.frame(
  coverage_ceiling = c("none", "none", "99.9%", "99.9%"),
  model            = c("defaults", "overdispersion MN",
                       "defaults", "overdispersion MN"),
  hypoDMC          = c(nh_unfA, nh_unfB, Af$n_hypo, Bf$n_hypo),
  hyperDMC         = c(nhy_unfA, nhy_unfB, Af$n_hyper, Bf$n_hyper)
)
print(summ, row.names = FALSE)
cat("\n  paper: 2,958 hypo / 905 hyper\n\n")

dir.create("results", showWarnings = FALSE)
write.csv(summ, "results/dmc_counts_all_runs.csv", row.names = FALSE)
write.csv(insp, "results/unfiltered_significant_sites.csv", row.names = FALSE)
write.csv(data.frame(dispersion = round(disp, 3)),
          "results/overdispersion_sample.csv", row.names = FALSE)

cat("Wrote:\n")
cat("  results/dmc_counts_all_runs.csv\n")
cat("  results/unfiltered_significant_sites.csv\n")
cat("  results/overdispersion_sample.csv\n")
cat("  data/rds/meth_united_covfilt.rds\n")
cat("  data/rds/diffmeth_*_covfilt.rds\n")
