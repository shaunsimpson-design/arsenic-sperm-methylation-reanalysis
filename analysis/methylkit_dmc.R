#!/usr/bin/env Rscript
# Reanalysis of Nohara et al. 2020 (Epigenetics & Chromatin 13:53, GSE150650)
# F1 mouse sperm RRBS, 5 control vs 5 gestational-arsenic.
#
# Purpose: run the published analysis with the tool the paper used (methylKit),
# then vary only the two settings the paper left at their defaults -- the
# multiple-testing method and the overdispersion correction -- and see what
# happens to the DMC list.
#
# Run from the project root:  Rscript analysis/methylkit_dmc.R
suppressPackageStartupMessages(library(methylKit))

cores <- min(8, max(1, parallel::detectCores() - 2))   # cap forks: the united object is ~0.5 GB and each worker copies
dir.create("results", showWarnings = FALSE)

runs <- sprintf("SRR117958%02d", 7:16)
ids  <- c(paste0("C", 1:5), paste0("A", 1:5))
files <- as.list(file.path("data/methylation",
          paste0(runs, "_1_val_1_bismark_bt2_pe.bismark.cov.gz")))
stopifnot(all(file.exists(unlist(files))))
treatment <- c(rep(0, 5), rep(1, 5))   # 0 = control, 1 = arsenic

obj <- methRead(files, sample.id = as.list(ids), assembly = "mm10",
                treatment = treatment, context = "CpG",
                pipeline = "bismarkCoverage", mincov = 1)

# The paper kept CpGs "commonly detected in all ten samples with 10 or more
# coverage". hi.perc = 99.9 is methylKit's standard guard against PCR-duplicate
# stacks; without it a handful of positions carry millions of reads.
filt <- filterByCoverage(obj, lo.count = 10, lo.perc = NULL,
                         hi.count = NULL, hi.perc = 99.9)

# .cov files carry no strand column, so destranding is not possible from them;
# it would need Bismark's cytosine report.
meth <- unite(filt, destrand = FALSE)
cat(sprintf("CpGs covered in all ten samples: %d\n", nrow(meth)))

## ---- the level the paper's global claim lives at: the mouse ----------------
pm <- colMeans(percMethylation(meth), na.rm = TRUE)
ctl <- pm[treatment == 0]; ars <- pm[treatment == 1]
cat(sprintf("control %.3f%% (sd %.3f)   arsenic %.3f%% (sd %.3f)   diff %+.3f\n",
            mean(ctl), sd(ctl), mean(ars), sd(ars), mean(ars) - mean(ctl)))
print(t.test(ars, ctl))

obs  <- mean(ars) - mean(ctl)
combs <- combn(10, 5)
perm <- apply(combs, 2, function(i) mean(pm[i]) - mean(pm[-i]))
cat(sprintf("exact permutation p (one-sided) = %.4f over %d splits\n",
            mean(perm <= obs), ncol(combs)))

## ---- the same test under three decision rules ------------------------------
count_dmc <- function(d, label) {
  hypo  <- nrow(getMethylDiff(d, difference = 10, qvalue = 0.01, type = "hypo"))
  hyper <- nrow(getMethylDiff(d, difference = 10, qvalue = 0.01, type = "hyper"))
  cat(sprintf("%-46s hypo %7d   hyper %7d\n", label, hypo, hyper))
  data.frame(rule = label, hypo = hypo, hyper = hyper)
}

# (1) exactly the paper: methylKit defaults, i.e. adjust = "SLIM",
#     overdispersion = "none".
d_paper <- calculateDiffMeth(meth, overdispersion = "none",
                             adjust = "SLIM", mc.cores = cores)
# (2) same test and same p-values, standard FDR control instead of SLIM.
d_bh    <- calculateDiffMeth(meth, overdispersion = "none",
                             adjust = "BH", mc.cores = cores)
# (3) same again, but letting mouse-to-mouse variation into the model.
d_od    <- calculateDiffMeth(meth, overdispersion = "MN", test = "F",
                             adjust = "BH", mc.cores = cores)

summ <- rbind(
  count_dmc(d_paper, "paper's settings (SLIM, no overdispersion)"),
  count_dmc(d_bh,    "Benjamini-Hochberg instead of SLIM"),
  count_dmc(d_od,    "Benjamini-Hochberg + overdispersion (MN)"))
summ <- rbind(summ, data.frame(rule = "published figures", hypo = 2958, hyper = 905))
write.csv(summ, "results/dmc_counts_by_rule.csv", row.names = FALSE)

saveRDS(list(meth = meth, paper = d_paper, bh = d_bh, od = d_od),
        "results/methylkit_objects.rds")
cat("\nwrote results/dmc_counts_by_rule.csv\n")
sessionInfo()
