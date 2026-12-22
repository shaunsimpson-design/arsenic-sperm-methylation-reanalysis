#!/usr/bin/env Rscript
# 01_baseline.R
# Reproduction of baseline numbers from Nohara et al. 2020,
# Epigenetics & Chromatin 13:53 (GSE150650 / SRP261822).
#
# Targets from the paper:
#   CpGs covered >=10x in all 10 samples : 2,039,237
#   Mean CpG methylation, control        : 42.13 +/- 0.04 %
#   Mean CpG methylation, arsenic        : 41.90 +/- 0.06 %
#
# Their definition (Methods): methylation of a CpG = C / (C + T);
# the group average is the MEAN OF PER-CPG PERCENTAGES, not a
# coverage-weighted pooled average. This script follows that.
#
# Run from the project root:  Rscript 01_baseline.R

suppressPackageStartupMessages(library(methylKit))

cat("methylKit version:", as.character(packageVersion("methylKit")), "\n")
cat("R version:        ", R.version.string, "\n\n")

## ---------------------------------------------------------------- inputs

samples <- read.csv("samples.csv", stringsAsFactors = FALSE)
stopifnot(nrow(samples) == 10)

cov_files <- file.path("data/methylation",
                       paste0(samples$run, "_1_val_1_bismark_bt2_pe.bismark.cov.gz"))

missing <- cov_files[!file.exists(cov_files)]
if (length(missing)) {
  stop("Missing coverage files:\n  ", paste(missing, collapse = "\n  "))
}

# control = 0, arsenic = 1
treatment <- ifelse(samples$group == "arsenic", 1L, 0L)

cat("Samples:\n")
print(data.frame(sample = samples$sample,
                 group  = samples$group,
                 run    = samples$run))
cat("\n")

## ------------------------------------------------------------- read data
# mincov = 10 applies the paper's per-sample coverage floor at read time.

cat("Reading coverage files (mincov = 10) ...\n")
myobj <- methRead(location  = as.list(cov_files),
                  sample.id = as.list(samples$sample),
                  assembly  = "mm10",
                  treatment = treatment,
                  context   = "CpG",
                  pipeline  = "bismarkCoverage",
                  mincov    = 10)

per_sample_sites <- sapply(myobj, function(x) nrow(getData(x)))
names(per_sample_sites) <- samples$sample
cat("\nCpGs passing >=10x, per sample:\n")
print(per_sample_sites)
cat("\n")

## ----------------------------------------------------------------- unite
# Default unite() keeps only positions present in EVERY sample,
# which is the paper's "commonly detected in all ten samples".
# destrand = FALSE because bismarkCoverage files carry no strand column.

cat("Uniting samples (this is the slow step) ...\n")
meth <- unite(myobj, destrand = FALSE)
d <- getData(meth)
cat("Done.\n\n")

dir.create("data/rds", showWarnings = FALSE, recursive = TRUE)
saveRDS(meth, "data/rds/meth_united.rds")
cat("Saved united object to data/rds/meth_united.rds\n\n")

## ------------------------------------------------------------ CpG counts
# The paper never says whether unplaced scaffolds were kept, and that
# choice alone moves the total. Report it three ways.

main_chr <- paste0("chr", c(1:19, "X", "Y"))

n_all      <- nrow(d)
n_main     <- sum(d$chr %in% main_chr)
n_no_chrM  <- sum(d$chr != "chrM")

cat("=== CpG COUNT (paper: 2,039,237) ===\n")
cat(sprintf("  all contigs                : %10s\n", format(n_all, big.mark = ",")))
cat(sprintf("  chr1-19, X, Y only         : %10s\n", format(n_main, big.mark = ",")))
cat(sprintf("  all contigs except chrM    : %10s\n", format(n_no_chrM, big.mark = ",")))
cat(sprintf("  ratio (all / paper)        : %10.2f\n", n_all / 2039237))
cat("  A ratio near 1 means no destranding; near 2 means the paper destranded.\n\n")

## ------------------------------------------------- per-sample methylation

pct_meth <- function(dat, i) {
  numCs <- dat[[paste0("numCs", i)]]
  cov   <- dat[[paste0("coverage", i)]]
  100 * numCs / cov
}

# main-chromosome subset, used for the group comparison
dm <- d[d$chr %in% main_chr, ]

sample_means_all  <- sapply(seq_len(10), function(i) mean(pct_meth(d,  i)))
sample_means_main <- sapply(seq_len(10), function(i) mean(pct_meth(dm, i)))

res <- data.frame(sample      = samples$sample,
                  group       = samples$group,
                  mean_all    = round(sample_means_all,  3),
                  mean_main   = round(sample_means_main, 3),
                  stringsAsFactors = FALSE)

cat("=== PER-SAMPLE MEAN CpG METHYLATION (%) ===\n")
print(res, row.names = FALSE)
cat("\n")

## ------------------------------------------------------- group summaries

sem <- function(x) sd(x) / sqrt(length(x))

summarise_group <- function(values, groups, label) {
  ctl <- values[groups == "control"]
  ars <- values[groups == "arsenic"]
  tt  <- t.test(ctl, ars)
  cat(sprintf("--- %s ---\n", label))
  cat(sprintf("  control : %.2f +/- %.2f %%   (paper: 42.13 +/- 0.04)\n",
              mean(ctl), sem(ctl)))
  cat(sprintf("  arsenic : %.2f +/- %.2f %%   (paper: 41.90 +/- 0.06)\n",
              mean(ars), sem(ars)))
  cat(sprintf("  difference (arsenic - control): %+.3f points\n",
              mean(ars) - mean(ctl)))
  cat(sprintf("  Student t-test p = %.4f\n\n", tt$p.value))
  invisible(tt)
}

cat("=== GROUP MEANS (mean of per-sample means, +/- SEM across 5 mice) ===\n")
summarise_group(res$mean_all,  res$group, "all contigs")
summarise_group(res$mean_main, res$group, "chr1-19, X, Y only")

## -------------------------------------------------- per-chromosome table
# Comparable to the paper's Fig 1b.

ctl_idx <- which(samples$group == "control")
ars_idx <- which(samples$group == "arsenic")

ctl_mat <- sapply(ctl_idx, function(i) pct_meth(d, i))
ars_mat <- sapply(ars_idx, function(i) pct_meth(d, i))

chrom_tab <- data.frame(
  chr      = d$chr,
  ctl_mean = rowMeans(ctl_mat),
  ars_mean = rowMeans(ars_mat),
  stringsAsFactors = FALSE
)

by_chr <- aggregate(cbind(ctl_mean, ars_mean) ~ chr, data = chrom_tab, FUN = mean)
by_chr$n_CpG <- as.integer(table(chrom_tab$chr)[by_chr$chr])
by_chr$diff  <- by_chr$ars_mean - by_chr$ctl_mean

# order main chromosomes first, in natural order
by_chr$ord <- match(by_chr$chr, c(main_chr, "chrM"))
by_chr <- by_chr[order(is.na(by_chr$ord), by_chr$ord, by_chr$chr), ]
by_chr$ord <- NULL

cat("=== PER-CHROMOSOME (main chromosomes; full table written to results/) ===\n")
print(transform(by_chr[by_chr$chr %in% c(main_chr, "chrM"), ],
                ctl_mean = round(ctl_mean, 2),
                ars_mean = round(ars_mean, 2),
                diff     = round(diff, 3)),
      row.names = FALSE)
cat("\n")

## ---------------------------------------------------------------- output

dir.create("results", showWarnings = FALSE)
write.csv(res,    "results/per_sample_methylation.csv", row.names = FALSE)
write.csv(by_chr, "results/per_chromosome_methylation.csv", row.names = FALSE)

counts <- data.frame(
  measure = c("CpGs, all contigs",
              "CpGs, chr1-19 X Y",
              "CpGs, all except chrM",
              "paper reported"),
  n = c(n_all, n_main, n_no_chrM, 2039237)
)
write.csv(counts, "results/cpg_counts.csv", row.names = FALSE)

cat("Wrote:\n")
cat("  results/cpg_counts.csv\n")
cat("  results/per_sample_methylation.csv\n")
cat("  results/per_chromosome_methylation.csv\n")
cat("  data/rds/meth_united.rds  (input for the DMC step)\n")
