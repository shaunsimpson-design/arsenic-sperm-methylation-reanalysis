#!/usr/bin/env Rscript
# 02_dmc.R
# Differentially methylated cytosines, Nohara et al. 2020 (GSE150650).
#
# Paper's definition (Methods):
#   "DMCs were defined as CpGs with q-value <= 0.01 by the logistic
#    regression method and >= 10% methylation differences between two groups."
#
# Paper's result:
#   2,958 hypoDMCs   (hypomethylated in arsenic)
#     905 hyperDMCs
#   ratio hypo:hyper = 3.27
#   chrY carried the highest percentage of hypoDMCs, chrX second.
#
# This script calls DMCs two ways on the same data:
#   (A) methylKit defaults - no overdispersion correction. This is the
#       paper's method as described.
#   (B) overdispersion = "MN" - accounts for biological variability between
#       animals beyond binomial read-sampling noise. Robustness test.
#
# The gap between A and B is the result: how much of the published DMC
# count survives a model that does not treat reads as independent replicates.
#
# Run from the project root:  caffeinate -i Rscript 02_dmc.R

suppressPackageStartupMessages(library(methylKit))

CORES <- 4   # raise if RAM allows; each core forks the data

cat("methylKit version:", as.character(packageVersion("methylKit")), "\n\n")

## ---------------------------------------------------------------- inputs

rds <- "data/rds/meth_united.rds"
if (!file.exists(rds)) stop("Missing ", rds, " - run 01_baseline.R first.")

meth <- readRDS(rds)
cat("Loaded united object:", nrow(getData(meth)), "CpGs,",
    length(meth@sample.ids), "samples\n")
cat("Sample order :", paste(meth@sample.ids, collapse = ", "), "\n")
cat("Treatment    :", paste(meth@treatment,  collapse = ", "), "\n")
cat("  (0 = control, 1 = arsenic; meth.diff is arsenic minus control,\n")
cat("   so negative = hypomethylated in arsenic = hypoDMC)\n\n")

main_chr <- paste0("chr", c(1:19, "X", "Y"))

## ------------------------------------------------------------ DMC caller

call_dmcs <- function(meth, overdispersion, label) {
  cat("=== ", label, " ===\n", sep = "")
  cat("Running calculateDiffMeth(overdispersion = \"", overdispersion,
      "\") ...\n", sep = "")
  t0 <- Sys.time()

  dm <- calculateDiffMeth(meth,
                          overdispersion = overdispersion,
                          test           = "Chisq",
                          mc.cores       = CORES)

  cat("  elapsed:", round(difftime(Sys.time(), t0, units = "mins"), 1),
      "minutes\n")

  hypo  <- getMethylDiff(dm, difference = 10, qvalue = 0.01, type = "hypo")
  hyper <- getMethylDiff(dm, difference = 10, qvalue = 0.01, type = "hyper")

  n_hypo  <- nrow(getData(hypo))
  n_hyper <- nrow(getData(hyper))

  cat(sprintf("  hypoDMCs  : %6s   (paper: 2,958)\n",
              format(n_hypo, big.mark = ",")))
  cat(sprintf("  hyperDMCs : %6s   (paper:   905)\n",
              format(n_hyper, big.mark = ",")))
  cat(sprintf("  hypo:hyper: %6.2f   (paper:  3.27)\n",
              ifelse(n_hyper > 0, n_hypo / n_hyper, NA)))
  cat("\n")

  list(diff = dm, hypo = hypo, hyper = hyper,
       n_hypo = n_hypo, n_hyper = n_hyper, label = label)
}

## ------------------------------------------------- (A) the paper's method

A <- call_dmcs(meth, "none", "A. methylKit defaults (paper's method)")

## --------------------------------------------- (B) overdispersion-corrected

B <- call_dmcs(meth, "MN", "B. Overdispersion-corrected (robustness test)")

## -------------------------------------------------------- the comparison

cat("=== ROBUSTNESS TEST RESULT ===\n")
cat(sprintf("  hypoDMCs  %s -> %s  (%.1f%% retained)\n",
            format(A$n_hypo, big.mark = ","),
            format(B$n_hypo, big.mark = ","),
            100 * B$n_hypo / max(A$n_hypo, 1)))
cat(sprintf("  hyperDMCs %s -> %s  (%.1f%% retained)\n",
            format(A$n_hyper, big.mark = ","),
            format(B$n_hyper, big.mark = ","),
            100 * B$n_hyper / max(A$n_hyper, 1)))

# how many of A's hypoDMCs are also in B
key <- function(x) paste(getData(x)$chr, getData(x)$start, sep = ":")
shared_hypo  <- length(intersect(key(A$hypo),  key(B$hypo)))
shared_hyper <- length(intersect(key(A$hyper), key(B$hyper)))
cat(sprintf("  hypoDMCs in both models : %s\n",
            format(shared_hypo, big.mark = ",")))
cat(sprintf("  hyperDMCs in both models: %s\n\n",
            format(shared_hyper, big.mark = ",")))

## ------------------------------------------- per-chromosome, paper Fig 1c/d

all_sites <- getData(meth)
sites_per_chr <- table(all_sites$chr)

chr_table <- function(res) {
  h  <- getData(res$hypo)
  hy <- getData(res$hyper)
  chrs <- names(sites_per_chr)
  data.frame(
    chr       = chrs,
    n_CpG     = as.integer(sites_per_chr[chrs]),
    n_hypo    = as.integer(table(factor(h$chr,  levels = chrs))),
    n_hyper   = as.integer(table(factor(hy$chr, levels = chrs))),
    stringsAsFactors = FALSE
  )
}

ct <- chr_table(A)
ct$pct_hypo  <- 100 * ct$n_hypo  / ct$n_CpG
ct$pct_hyper <- 100 * ct$n_hyper / ct$n_CpG

ct$ord <- match(ct$chr, c(main_chr, "chrM"))
ct <- ct[order(is.na(ct$ord), ct$ord, ct$chr), ]
ct$ord <- NULL

cat("=== PER-CHROMOSOME DMCs, model A (paper Fig 1c/1d) ===\n")
print(transform(ct[ct$chr %in% c(main_chr, "chrM"), ],
                pct_hypo  = round(pct_hypo,  4),
                pct_hyper = round(pct_hyper, 4)),
      row.names = FALSE)
cat("\n")

top <- ct[ct$chr %in% main_chr, ]
top <- top[order(-top$pct_hypo), ][1:5, ]
cat("Chromosomes with the highest % hypoDMCs (paper: chrY first, chrX second):\n")
print(transform(top, pct_hypo = round(pct_hypo, 4),
                pct_hyper = round(pct_hyper, 4)), row.names = FALSE)
cat("\n")

## ---------------------------------------------------------------- output

dir.create("results", showWarnings = FALSE)
dir.create("data/rds", showWarnings = FALSE, recursive = TRUE)

saveRDS(A$diff, "data/rds/diffmeth_default.rds")
saveRDS(B$diff, "data/rds/diffmeth_overdispersion.rds")

summary_tab <- data.frame(
  model     = c("A: defaults (paper method)", "B: overdispersion MN"),
  hypoDMC   = c(A$n_hypo,  B$n_hypo),
  hyperDMC  = c(A$n_hyper, B$n_hyper),
  paper_hypo  = c(2958, 2958),
  paper_hyper = c(905, 905)
)
write.csv(summary_tab, "results/dmc_counts.csv", row.names = FALSE)
write.csv(ct,          "results/dmc_per_chromosome.csv", row.names = FALSE)

# BED files for the annotation step (0-based half-open)
write_bed <- function(obj, path) {
  d <- getData(obj)
  if (nrow(d) == 0) { file.create(path); return(invisible()) }
  bed <- data.frame(chr = d$chr, start = d$start - 1, end = d$end,
                    name = sprintf("%.2f", d$meth.diff),
                    score = round(-log10(pmax(d$qvalue, 1e-300)), 2),
                    strand = ".")
  write.table(bed, path, sep = "\t", quote = FALSE,
              row.names = FALSE, col.names = FALSE)
}

write_bed(A$hypo,  "results/hypoDMC_default.bed")
write_bed(A$hyper, "results/hyperDMC_default.bed")
write_bed(B$hypo,  "results/hypoDMC_overdispersion.bed")
write_bed(B$hyper, "results/hyperDMC_overdispersion.bed")

cat("Wrote:\n")
cat("  results/dmc_counts.csv\n")
cat("  results/dmc_per_chromosome.csv\n")
cat("  results/hypoDMC_default.bed       (for HOMER annotation)\n")
cat("  results/hyperDMC_default.bed\n")
cat("  results/hypoDMC_overdispersion.bed\n")
cat("  results/hyperDMC_overdispersion.bed\n")
cat("  data/rds/diffmeth_*.rds\n")
