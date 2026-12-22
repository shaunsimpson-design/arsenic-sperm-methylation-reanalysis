#!/usr/bin/env Rscript
# 06_paperstyle.R
#
# The decisive comparison. Same BAMs, same R pipeline, same statistics.
# The ONLY difference is extraction:
#
#   our pipeline     : -p (overlapping mates collapsed)
#                      --ignore_r2 2 --ignore_3prime 2 --ignore_3prime_r2 1
#   paper-style      : --include_overlap (both mates counted)
#                      no M-bias exclusions
#
# If paper-style returns DMCs in the low thousands from the same
# alignments that honestly contain none, the mechanism is demonstrated
# rather than inferred.
#
# Run from the project root:  caffeinate -i Rscript 06_paperstyle.R

suppressPackageStartupMessages(library(methylKit))

CORES <- 4

cat("methylKit version:", as.character(packageVersion("methylKit")), "\n\n")

samples   <- read.csv("samples.csv", stringsAsFactors = FALSE)
treatment <- ifelse(samples$group == "arsenic", 1L, 0L)
ps_files  <- file.path("data/methylation_paperstyle",
                       paste0(samples$run, "_1_val_1_bismark_bt2_pe.bismark.cov.gz"))

missing <- ps_files[!file.exists(ps_files)]
if (length(missing)) stop("Missing:\n  ", paste(missing, collapse = "\n  "))

## ---------------------------------------------------------------- read

cat("Reading paper-style coverage files (mincov = 10) ...\n")
ps <- methRead(location  = as.list(ps_files),
               sample.id = as.list(samples$sample),
               assembly  = "mm10",
               treatment = treatment,
               context   = "CpG",
               pipeline  = "bismarkCoverage",
               mincov    = 10)

cat("Uniting ...\n")
meth_ps <- unite(ps)
d_ps    <- getData(meth_ps)
saveRDS(meth_ps, "data/rds/meth_united_paperstyle.rds")

## ------------------------------------------------- our data, for contrast

meth_ours <- readRDS("data/rds/meth_united.rds")
d_ours    <- getData(meth_ours)

cov_of <- function(dd) as.matrix(dd[, grep("^coverage", names(dd))])
c_ps   <- cov_of(d_ps)
c_ours <- cov_of(d_ours)

cat("\n=== CpG COUNT ===\n")
cat(sprintf("  paper-style processing : %10s   (paper reported: 2,039,237)\n",
            format(nrow(d_ps), big.mark = ",")))
cat(sprintf("  our processing         : %10s\n",
            format(nrow(d_ours), big.mark = ",")))
cat(sprintf("  ratio paper-style/paper: %10.3f\n\n", nrow(d_ps) / 2039237))

cat("=== COVERAGE, per sample ===\n")
q <- c(0.25, 0.5, 0.75, 0.95, 0.99)
cmp <- rbind(`paper-style` = round(quantile(as.vector(c_ps),   q)),
             ours          = round(quantile(as.vector(c_ours), q)))
print(cmp)

## --------------------------- empirical inflation factor at matched sites

k_ps   <- paste(d_ps$chr,   d_ps$start,   sep = ":")
k_ours <- paste(d_ours$chr, d_ours$start, sep = ":")
m      <- match(k_ours, k_ps)
ok     <- !is.na(m)

cat(sprintf("\n  CpGs present in both: %s\n",
            format(sum(ok), big.mark = ",")))
ratio <- rowSums(c_ps[m[ok], , drop = FALSE]) / rowSums(c_ours[ok, , drop = FALSE])
cat("  Coverage ratio (paper-style / ours) at matched sites:\n")
print(round(quantile(ratio, c(0.05, 0.25, 0.5, 0.75, 0.95)), 3))
cat(sprintf("  median inflation factor: %.2fx\n\n", median(ratio)))

## ------------------------------------------------------- group means

pct <- function(dd, i) {
  100 * dd[[paste0("numCs", i)]] / dd[[paste0("coverage", i)]]
}
sem <- function(x) sd(x) / sqrt(length(x))

means_ps <- sapply(seq_len(10), function(i) mean(pct(d_ps, i)))
ctl <- means_ps[treatment == 0]; ars <- means_ps[treatment == 1]

cat("=== GROUP MEANS, paper-style processing ===\n")
print(data.frame(sample = samples$sample, group = samples$group,
                 mean_pct = round(means_ps, 3)), row.names = FALSE)
cat(sprintf("\n  control : %.2f +/- %.2f %%   (paper: 42.13 +/- 0.04)\n",
            mean(ctl), sem(ctl)))
cat(sprintf("  arsenic : %.2f +/- %.2f %%   (paper: 41.90 +/- 0.06)\n",
            mean(ars), sem(ars)))
cat(sprintf("  difference: %+.3f points      (paper: -0.23)\n",
            mean(ars) - mean(ctl)))
cat(sprintf("  t-test p = %.4f\n\n", t.test(ctl, ars)$p.value))

## ---------------------------------------------------------- DMC calling

run_dmc <- function(m, label) {
  cat("=== ", label, " ===\n", sep = "")
  t0 <- Sys.time()
  dm <- calculateDiffMeth(m, overdispersion = "none", test = "Chisq",
                          mc.cores = CORES)
  g <- getData(dm)
  nh  <- sum(g$qvalue <= 0.01 & g$meth.diff <= -10)
  nhy <- sum(g$qvalue <= 0.01 & g$meth.diff >=  10)
  cat(sprintf("  elapsed: %.1f min\n",
              as.numeric(difftime(Sys.time(), t0, units = "mins"))))
  cat(sprintf("  sites tested    : %s\n", format(nrow(g), big.mark = ",")))
  cat(sprintf("  |diff| >= 10    : %s\n",
              format(sum(abs(g$meth.diff) >= 10), big.mark = ",")))
  cat(sprintf("  q <= 0.01       : %s\n",
              format(sum(g$qvalue <= 0.01), big.mark = ",")))
  cat(sprintf("  hypoDMC : %s   (paper: 2,958)\n",
              format(nh, big.mark = ",")))
  cat(sprintf("  hyperDMC: %s   (paper:   905)\n\n",
              format(nhy, big.mark = ",")))
  list(dm = dm, n_hypo = nh, n_hyper = nhy)
}

A <- run_dmc(meth_ps, "Paper-style data, paper's method, no ceiling")
saveRDS(A$dm, "data/rds/diffmeth_paperstyle.rds")

cat("Applying a 1000x ceiling to the paper-style data ...\n")
ps_f <- filterByCoverage(ps, lo.count = 10, lo.perc = NULL,
                         hi.count = 1000, hi.perc = NULL)
meth_ps_f <- unite(ps_f)
B <- run_dmc(meth_ps_f, "Paper-style data, 1000x ceiling")

## ---------------------------------------------------------------- summary

ours_A <- readRDS("data/rds/diffmeth_default.rds")
g_ours <- getData(ours_A)

summ <- data.frame(
  extraction = c("ours (overlaps collapsed)", "ours (overlaps collapsed)",
                 "paper-style (overlaps kept)", "paper-style (overlaps kept)"),
  ceiling    = c("none", "1000x", "none", "1000x"),
  hypoDMC    = c(sum(g_ours$qvalue <= 0.01 & g_ours$meth.diff <= -10),
                 0,  # from 05_ceiling_sweep
                 A$n_hypo, B$n_hypo),
  hyperDMC   = c(sum(g_ours$qvalue <= 0.01 & g_ours$meth.diff >= 10),
                 0,
                 A$n_hyper, B$n_hyper)
)

cat("=== FINAL COMPARISON ===\n")
print(summ, row.names = FALSE)
cat("\n  paper: 2,958 hypo / 905 hyper\n")
cat("  Same alignments throughout. Every difference above is extraction.\n\n")

dir.create("results", showWarnings = FALSE)
write.csv(summ, "results/paperstyle_comparison.csv", row.names = FALSE)
write.csv(data.frame(sample = samples$sample, group = samples$group,
                     mean_pct = round(means_ps, 3)),
          "results/paperstyle_group_means.csv", row.names = FALSE)
cat("Wrote results/paperstyle_comparison.csv\n")
cat("Wrote results/paperstyle_group_means.csv\n")
