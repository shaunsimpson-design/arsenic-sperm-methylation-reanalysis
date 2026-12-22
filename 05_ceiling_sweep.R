#!/usr/bin/env Rscript
# 05_ceiling_sweep.R
#
# Two questions:
#   1. What coverage did the 8 unfiltered DMCs actually have?
#   2. Is "0 DMCs after filtering" robust to where the ceiling is set,
#      or an artifact of cutting at the 99.9th percentile (163x)?
#
# The coverage tail jumps from 163x (99.9%) to 2,682x (99.99%). The
# pileup artifacts live above that jump; legitimately deep CpG islands
# live below it. A ceiling at 163x discards both. This sweeps several
# absolute ceilings to separate the two.
#
# Model A only (methylKit defaults = the paper's method), since the
# question is whether any DMC survives at all.
#
# Run from the project root:  caffeinate -i Rscript 05_ceiling_sweep.R

suppressPackageStartupMessages(library(methylKit))

CORES    <- 4
CEILINGS <- c(NA, 5000, 2000, 1000, 500, 200)   # NA = no ceiling

cat("methylKit version:", as.character(packageVersion("methylKit")), "\n\n")

## ------------------------------- Q1: coverage of the 8 unfiltered DMCs

meth_unf <- readRDS("data/rds/meth_united.rds")
dm_unf   <- readRDS("data/rds/diffmeth_default.rds")
d_unf    <- getData(meth_unf)
da_unf   <- getData(dm_unf)

cov_cols  <- grep("^coverage", names(d_unf), value = TRUE)
numC_cols <- grep("^numCs",    names(d_unf), value = TRUE)
cov_mat   <- as.matrix(d_unf[, cov_cols])

is_dmc <- da_unf$qvalue <= 0.01 & abs(da_unf$meth.diff) >= 10
w      <- which(is_dmc)

cat("=== THE", length(w), "DMCs FROM THE UNFILTERED RUN ===\n")
if (length(w)) {
  dmc_tab <- data.frame(
    site      = sprintf("%s:%s", da_unf$chr[w],
                        format(da_unf$start[w], big.mark = ",")),
    meth.diff = round(da_unf$meth.diff[w], 2),
    qvalue    = signif(da_unf$qvalue[w], 3),
    min_cov   = apply(cov_mat[w, , drop = FALSE], 1, min),
    med_cov   = round(apply(cov_mat[w, , drop = FALSE], 1, median)),
    max_cov   = apply(cov_mat[w, , drop = FALSE], 1, max)
  )
  dmc_tab <- dmc_tab[order(-dmc_tab$med_cov), ]
  print(dmc_tab, row.names = FALSE)
  cat(sprintf("\n  genome-wide median coverage: %.0fx\n",
              median(as.vector(cov_mat))))
  cat(sprintf("  99.9th percentile          : %.0fx\n",
              quantile(as.vector(cov_mat), 0.999)))
  cat("  A DMC whose median coverage sits far above 30x owes its\n")
  cat("  significance to depth rather than to a consistent difference.\n\n")

  # per-sample detail for the single most significant DMC
  top <- w[which.min(da_unf$qvalue[w])]
  cat("--- per-sample values at the most significant DMC ---\n")
  print(data.frame(
    sample   = meth_unf@sample.ids,
    group    = ifelse(meth_unf@treatment == 1, "arsenic", "control"),
    numCs    = as.numeric(d_unf[top, numC_cols]),
    coverage = as.numeric(d_unf[top, cov_cols]),
    pct      = round(100 * as.numeric(d_unf[top, numC_cols]) /
                     as.numeric(d_unf[top, cov_cols]), 1)
  ), row.names = FALSE)
  cat("\n")
  write.csv(dmc_tab, "results/unfiltered_dmcs_with_coverage.csv",
            row.names = FALSE)
}

## ------------------------------------------- Q2: sweep absolute ceilings

samples   <- read.csv("samples.csv", stringsAsFactors = FALSE)
cov_files <- file.path("data/methylation",
                       paste0(samples$run, "_1_val_1_bismark_bt2_pe.bismark.cov.gz"))
treatment <- ifelse(samples$group == "arsenic", 1L, 0L)

cat("Reading coverage files once ...\n")
myobj <- methRead(location  = as.list(cov_files),
                  sample.id = as.list(samples$sample),
                  assembly  = "mm10",
                  treatment = treatment,
                  context   = "CpG",
                  pipeline  = "bismarkCoverage",
                  mincov    = 10)
cat("done.\n\n")

rows <- list()

for (ceil in CEILINGS) {
  label <- if (is.na(ceil)) "none" else sprintf("%dx", ceil)
  cat("=== ceiling:", label, "===\n")

  obj <- if (is.na(ceil)) myobj else
    filterByCoverage(myobj, lo.count = 10, lo.perc = NULL,
                     hi.count = ceil, hi.perc = NULL)

  m <- unite(obj)
  dd <- getData(m)
  n_sites <- nrow(dd)

  dm <- calculateDiffMeth(m, overdispersion = "none", test = "Chisq",
                          mc.cores = CORES)
  g <- getData(dm)

  n_big  <- sum(abs(g$meth.diff) >= 10)
  n_q    <- sum(g$qvalue <= 0.01)
  n_hypo <- sum(g$qvalue <= 0.01 & g$meth.diff <= -10)
  n_hyp  <- sum(g$qvalue <= 0.01 & g$meth.diff >=  10)

  cmat <- as.matrix(dd[, grep("^coverage", names(dd))])
  cat(sprintf("  CpGs            : %s\n", format(n_sites, big.mark = ",")))
  cat(sprintf("  median coverage : %.0fx   max: %s\n",
              median(as.vector(cmat)),
              format(max(cmat), big.mark = ",")))
  cat(sprintf("  |diff| >= 10    : %s\n", format(n_big, big.mark = ",")))
  cat(sprintf("  q <= 0.01       : %s\n", format(n_q, big.mark = ",")))
  cat(sprintf("  hypoDMC / hyperDMC : %d / %d   (paper: 2,958 / 905)\n\n",
              n_hypo, n_hyp))

  rows[[label]] <- data.frame(
    ceiling = label, CpGs = n_sites,
    median_cov = round(median(as.vector(cmat))),
    max_cov = max(cmat), n_bigdiff = n_big, n_qsig = n_q,
    hypoDMC = n_hypo, hyperDMC = n_hyp
  )
}

summ <- do.call(rbind, rows)

cat("=== CEILING SWEEP SUMMARY ===\n")
print(summ, row.names = FALSE)
cat("\n  paper: 2,958 hypo / 905 hyper\n")
cat("  If hypoDMC stays at 0 across every ceiling, the absence of\n")
cat("  site-level DMCs is not an artifact of where the cut was made.\n\n")

dir.create("results", showWarnings = FALSE)
write.csv(summ, "results/ceiling_sweep.csv", row.names = FALSE)
cat("Wrote results/ceiling_sweep.csv\n")
cat("Wrote results/unfiltered_dmcs_with_coverage.csv\n")
