#!/usr/bin/env Rscript
# 09_replicate.R
#
# Independent replicate: GSE150500 (Nohara et al. 2020, experiment 2).
# Ten samples, 5 control / 5 arsenic, HiSeq 2500, paired ~95 bp reads.
#
# What this tests, in order:
#   1. Does the global hypomethylation effect replicate?
#   2. Do the DMC counts replicate under paper-style and honest extraction?
#   3. On the CpG set shared by all 20 samples: how many DMCs are shared
#      between the two experiments, and is that more than chance?
#      (the 2025 follow-up reported 2,837 / 1,503 hypoDMCs with 21 in
#       common and zero hyperDMCs in common)
#   4. Do effect sizes correlate between experiments at the same CpGs?
#   5. Do the shared DMCs carry the double-counting signature (inflation
#      ratio paper-style/honest) more than other DMCs?
#   6. Does the retrotransposon enrichment replicate, and is it again
#      bidirectional with LINE/LTR only and matched coverage?
#
# Run from the project root:  caffeinate -i Rscript 09_replicate.R

suppressPackageStartupMessages({
  library(methylKit)
  library(GenomicRanges)
})

CORES <- 4
dir.create("results", showWarnings = FALSE)

samples2 <- read.csv("samples_exp2.csv", stringsAsFactors = FALSE)
stopifnot(nrow(samples2) == 10)
trt2 <- ifelse(samples2$group == "arsenic", 1L, 0L)

kkey   <- function(df) paste(df$chr, df$start, sep = ":")
sumcov <- function(d) rowSums(as.matrix(d[, grep("^coverage", names(d))]))
sem    <- function(x) sd(x) / sqrt(length(x))
pctmat <- function(d) sapply(seq_len(10), function(i)
  100 * d[[paste0("numCs", i)]] / d[[paste0("coverage", i)]])

read_arm <- function(dir, label) {
  f <- file.path(dir, paste0(samples2$run, "_1_val_1_bismark_bt2_pe.bismark.cov.gz"))
  stopifnot(all(file.exists(f)))
  cat("Reading", label, "coverage files (mincov = 10) ...\n")
  x <- methRead(location  = as.list(f),
                sample.id = as.list(samples2$sample),
                assembly  = "mm10",
                treatment = trt2,
                context   = "CpG",
                pipeline  = "bismarkCoverage",
                mincov    = 10)
  cat("  uniting ...\n")
  unite(x, destrand = FALSE)
}

run_dmc <- function(m, label) {
  t0 <- Sys.time()
  dm <- calculateDiffMeth(m, overdispersion = "none", test = "Chisq",
                          mc.cores = CORES)
  g  <- getData(dm)
  nh <- sum(g$qvalue <= 0.01 & g$meth.diff <= -10)
  ny <- sum(g$qvalue <= 0.01 & g$meth.diff >=  10)
  cat(sprintf("[%s]\n  tested %s | hypoDMC %s | hyperDMC %s | %.1f min\n",
              label, format(nrow(g), big.mark = ","),
              format(nh, big.mark = ","), format(ny, big.mark = ","),
              as.numeric(difftime(Sys.time(), t0, units = "mins"))))
  list(dm = dm, g = g[, c("chr", "start", "meth.diff", "pvalue", "qvalue")],
       n_hypo = nh, n_hyper = ny)
}

cat("methylKit version:", as.character(packageVersion("methylKit")), "\n\n")

## ============================================================
## (1) Experiment 2, paper-style arm
## ============================================================
cat("=== (1) EXPERIMENT 2, PAPER-STYLE ARM ===\n")
meth2_ps <- read_arm("data/methylation_paperstyle", "exp2 paper-style")
d2ps  <- getData(meth2_ps)
p2ps  <- pctmat(d2ps)
cat(sprintf("exp2 paper-style CpGs (>=10x in all 10): %s\n",
            format(nrow(d2ps), big.mark = ",")))
saveRDS(meth2_ps, "data/rds/meth_united_paperstyle_exp2.rds")

m <- colMeans(p2ps)
cat(sprintf("  control : %.2f +/- %.2f %%\n", mean(m[trt2 == 0]), sem(m[trt2 == 0])))
cat(sprintf("  arsenic : %.2f +/- %.2f %%\n", mean(m[trt2 == 1]), sem(m[trt2 == 1])))
cat(sprintf("  difference: %+.3f points  (t-test p = %.4g)\n",
            mean(m[trt2 == 1]) - mean(m[trt2 == 0]),
            t.test(m[trt2 == 0], m[trt2 == 1])$p.value))

chrs <- c(paste0("chr", 1:19), "chrX", "chrY")
chrd <- sapply(chrs, function(ch) {
  ii <- which(d2ps$chr == ch)
  if (length(ii) < 100) return(NA)
  mean(p2ps[ii, trt2 == 1]) - mean(p2ps[ii, trt2 == 0])
})
cat("\nChromosome mean differences (arsenic - control), exp2 paper-style:\n")
print(round(chrd, 3))
cat("\n")

## ============================================================
## (2) Experiment 2, honest arm
## ============================================================
cat("=== (2) EXPERIMENT 2, HONEST ARM ===\n")
meth2_ours <- read_arm("data/methylation", "exp2 honest")
d2ours <- getData(meth2_ours)
p2ours <- pctmat(d2ours)
cat(sprintf("exp2 honest CpGs (>=10x in all 10): %s\n",
            format(nrow(d2ours), big.mark = ",")))
saveRDS(meth2_ours, "data/rds/meth_united_exp2.rds")

m <- colMeans(p2ours)
cat(sprintf("  control : %.2f +/- %.2f %%\n", mean(m[trt2 == 0]), sem(m[trt2 == 0])))
cat(sprintf("  arsenic : %.2f +/- %.2f %%\n", mean(m[trt2 == 1]), sem(m[trt2 == 1])))
cat(sprintf("  difference: %+.3f points  (t-test p = %.4g)\n\n",
            mean(m[trt2 == 1]) - mean(m[trt2 == 0]),
            t.test(m[trt2 == 0], m[trt2 == 1])$p.value))

write.csv(data.frame(sample = samples2$sample, group = samples2$group,
                     mean_pct_paperstyle = round(colMeans(p2ps), 3),
                     mean_pct_honest     = round(colMeans(p2ours), 3)),
          "results/replicate_group_means.csv", row.names = FALSE)

## ============================================================
## (3) DMC calls, experiment 2
## ============================================================
cat("=== (3) DMC CALLS, EXPERIMENT 2 ===\n")
dmc_or_cache <- function(rds, dmfun, label) {
  g_rds <- sub("\\.rds$", "_g.rds", rds)
  if (file.exists(rds) && file.exists(g_rds)) {
    cat("[", label, "] cached\n", sep = "")
    return(readRDS(g_rds))
  }
  r <- dmfun()
  saveRDS(r$dm, rds)
  saveRDS(r$g, g_rds)
  r$g
}
g2ps   <- dmc_or_cache("data/rds/diffmeth_exp2_paperstyle.rds",
                       function() run_dmc(meth2_ps, "E2 paper-style, own CpG set"))
g2ours <- dmc_or_cache("data/rds/diffmeth_exp2_honest.rds",
                       function() run_dmc(meth2_ours, "E2 honest, own CpG set"))
invisible(gc())

## ============================================================
## (4) Shared 20-sample CpG set and overlap
## ============================================================
cat("\n=== (4) SHARED 20-SAMPLE CpG SET AND OVERLAP ===\n")
meth1_ps <- readRDS("data/rds/meth_united_paperstyle.rds")
d1ps <- getData(meth1_ps)
k1 <- kkey(d1ps); k2 <- kkey(d2ps)
shared <- sort(intersect(k1, k2))
N <- length(shared)
cat(sprintf("exp1 CpGs %s | exp2 CpGs %s | shared (>=10x in all 20) %s\n",
            format(length(k1), big.mark = ","), format(length(k2), big.mark = ","),
            format(N, big.mark = ",")))
i1 <- match(shared, k1)
i2 <- match(shared, k2)

shared_rds <- "data/rds/replicate_shared.rds"
if (file.exists(shared_rds)) {
  st <- readRDS(shared_rds)
  g1s <- st$g1s; g2s <- st$g2s
  cat("using cached shared-set DMC tables\n")
} else {
  m1s <- select(meth1_ps, i1)
  m2s <- select(meth2_ps, i2)
  r1s <- run_dmc(m1s, "E1 paper-style, shared CpG set")
  r2s <- run_dmc(m2s, "E2 paper-style, shared CpG set")
  g1s <- r1s$g; g2s <- r2s$g
  saveRDS(list(g1s = g1s, g2s = g2s, shared = shared, N = N), shared_rds)
  rm(m1s, m2s, r1s, r2s)
}
invisible(gc())

s1h <- g1s$qvalue <= 0.01 & g1s$meth.diff <= -10
s1y <- g1s$qvalue <= 0.01 & g1s$meth.diff >=  10
s2h <- g2s$qvalue <= 0.01 & g2s$meth.diff <= -10
s2y <- g2s$qvalue <= 0.01 & g2s$meth.diff >=  10

overlap_stats <- function(s1, s2, label) {
  n1 <- sum(s1); n2 <- sum(s2); obs <- sum(s1 & s2)
  ex <- n1 * n2 / N
  pois  <- if (obs == 0) 1 else ppois(obs - 1, ex, lower.tail = FALSE)
  hyper <- if (obs == 0) 1 else phyper(obs - 1, n1, N - n1, n2, lower.tail = FALSE)
  data.frame(set = label, n_exp1 = n1, n_exp2 = n2, observed = obs,
             expected = round(ex, 2),
             ratio = ifelse(ex > 0, round(obs / ex, 2), NA),
             p_poisson = signif(pois, 3), p_hypergeom = signif(hyper, 3))
}

ov <- rbind(
  overlap_stats(s1h, s2h, "hypoDMC (q<=0.01 & <=-10%)"),
  overlap_stats(s1y, s2y, "hyperDMC (q<=0.01 & >=10%)"),
  overlap_stats(abs(g1s$meth.diff) >= 10, abs(g2s$meth.diff) >= 10,
                "large difference (|diff|>=10%, no q)"),
  overlap_stats(g1s$meth.diff <= -10, g2s$meth.diff <= -10,
                "large hypo (diff<=-10%, no q)"),
  overlap_stats(g1s$meth.diff >= 10, g2s$meth.diff >= 10,
                "large hyper (diff>=10%, no q)")
)
cat("\nOverlap between experiments on the shared CpG set:\n")
print(ov, row.names = FALSE)
cat("\nPublished (2025 follow-up, their shared set): hypo 2,837 vs 1,503, common 21;",
    " hyper 690 vs 402, common 0\n")
cat(sprintf("Expected hypo overlap from published counts at our N: 2837*1503/N = %.2f\n",
            2837 * 1503 / N))
write.csv(ov, "results/replicate_overlap.csv", row.names = FALSE)

cat("\nEffect-size correlation across the shared CpG set:\n")
cor_row <- function(x, y, label) {
  ok <- is.finite(x) & is.finite(y)
  r  <- cor(x[ok], y[ok])
  rho <- cor(x[ok], y[ok], method = "spearman")
  cat(sprintf("  %-45s n=%9s  Pearson r=%+.4f  Spearman=%+.4f\n",
              label, format(sum(ok), big.mark = ","), r, rho))
  data.frame(subset = label, n = sum(ok), pearson = round(r, 4),
             spearman = round(rho, 4))
}
big <- abs(g1s$meth.diff) >= 10 | abs(g2s$meth.diff) >= 10
dmc <- s1h | s1y | s2h | s2y
cor_df <- rbind(
  cor_row(g1s$meth.diff, g2s$meth.diff, "all shared CpGs"),
  cor_row(g1s$meth.diff[big], g2s$meth.diff[big],
          "CpGs large-diff in either experiment"),
  cor_row(g1s$meth.diff[dmc], g2s$meth.diff[dmc],
          "CpGs DMC in either experiment"),
  cor_row(g1s$meth.diff[s1h & s2h], g2s$meth.diff[s1h & s2h],
          "shared hypoDMCs")
)
write.csv(cor_df, "results/replicate_effect_correlation.csv", row.names = FALSE)

## ============================================================
## (5) Double-counting signature of the shared DMCs
## ============================================================
cat("\n=== (5) DOUBLE-COUNTING SIGNATURE OF SHARED DMCs ===\n")
d1ours <- getData(readRDS("data/rds/meth_united.rds"))
c1ps <- sumcov(d1ps);  c1oh <- sumcov(d1ours)
c2ps <- sumcov(d2ps);  c2oh <- sumcov(d2ours)

m1o <- match(shared, kkey(d1ours))
m2o <- match(shared, kkey(d2ours))
cov1ps <- unname(c1ps[i1]);   cov2ps <- unname(c2ps[i2])
cov1oh <- unname(c1oh[m1o]);  cov2oh <- unname(c2oh[m2o])
infl1 <- unname(cov1ps / cov1oh)
infl2 <- unname(cov2ps / cov2oh)

grp <- function(idx, label) {
  if (length(idx) == 0)
    return(data.frame(group = label, n = 0, median_cov_exp1 = NA_real_,
                      median_cov_exp2 = NA_real_, median_infl_exp1 = NA_real_,
                      median_infl_exp2 = NA_real_, pct_infl_ge15_exp1 = NA_real_,
                      pct_infl_ge15_exp2 = NA_real_))
  data.frame(group = label, n = length(idx),
             median_cov_exp1 = unname(median(cov1ps[idx], na.rm = TRUE)),
             median_cov_exp2 = unname(median(cov2ps[idx], na.rm = TRUE)),
             median_infl_exp1 = round(unname(median(infl1[idx], na.rm = TRUE)), 3),
             median_infl_exp2 = round(unname(median(infl2[idx], na.rm = TRUE)), 3),
             pct_infl_ge15_exp1 = round(100 * unname(mean(infl1[idx] >= 1.5, na.rm = TRUE)), 1),
             pct_infl_ge15_exp2 = round(100 * unname(mean(infl2[idx] >= 1.5, na.rm = TRUE)), 1))
}
idx_both_h <- which(s1h & s2h)
idx_both_y <- which(s1y & s2y)
sig_df <- rbind(
  grp(seq_len(N), "shared CpG background"),
  grp(which(s1h), "exp1 hypoDMC (shared set)"),
  grp(which(s2h), "exp2 hypoDMC (shared set)"),
  grp(idx_both_h, "shared hypoDMC (both experiments)"),
  grp(which(s1y), "exp1 hyperDMC (shared set)"),
  grp(which(s2y), "exp2 hyperDMC (shared set)"),
  grp(idx_both_y, "shared hyperDMC (both experiments)")
)
sig_df$median_cov_exp1 <- round(sig_df$median_cov_exp1)
sig_df$median_cov_exp2 <- round(sig_df$median_cov_exp2)
print(sig_df, row.names = FALSE)
write.csv(sig_df, "results/replicate_inflation_signature.csv", row.names = FALSE)

mk_detail <- function(idx, tag) {
  if (length(idx) == 0) return(NULL)
  data.frame(site = shared[idx], chr = g1s$chr[idx], start = g1s$start[idx],
             exp1_diff = round(g1s$meth.diff[idx], 2),
             exp1_q = signif(g1s$qvalue[idx], 3),
             exp2_diff = round(g2s$meth.diff[idx], 2),
             exp2_q = signif(g2s$qvalue[idx], 3),
             exp1_cov_paperstyle = cov1ps[idx], exp2_cov_paperstyle = cov2ps[idx],
             exp1_cov_honest = cov1oh[idx], exp2_cov_honest = cov2oh[idx],
             exp1_inflation = round(infl1[idx], 2),
             exp2_inflation = round(infl2[idx], 2),
             kind = tag)
}
det <- rbind(mk_detail(idx_both_h, "shared hypoDMC"),
             mk_detail(idx_both_y, "shared hyperDMC"))
if (!is.null(det)) {
  print(det, row.names = FALSE)
  write.csv(det, "results/replicate_shared_dmcs.csv", row.names = FALSE)
}

## ============================================================
## (6) Repeat enrichment, experiment 2
## ============================================================
cat("\n=== (6) REPEAT ENRICHMENT, EXPERIMENT 2 ===\n")
RMSK <- "genome/rmsk.txt.gz"
stopifnot(file.exists(RMSK))

keep <- c(rep("NULL", 5), "character", "integer", "integer", "NULL",
          "character", "character", "character", "character", rep("NULL", 4))
rm_df <- read.table(RMSK, sep = "\t", quote = "", comment.char = "",
                    colClasses = keep,
                    col.names = c(rep("x", 5), "genoName", "genoStart",
                                  "genoEnd", "x", "strand", "repName",
                                  "repClass", "repFamily", rep("x", 4)))
rmsk <- GRanges(seqnames = rm_df$genoName,
                ranges   = IRanges(rm_df$genoStart + 1, rm_df$genoEnd),
                repName   = rm_df$repName,
                repClass  = rm_df$repClass,
                repFamily = rm_df$repFamily)
rm(rm_df); invisible(gc())
cat(sprintf("%s repeat records\n", format(length(rmsk), big.mark = ",")))

to_gr <- function(df) GRanges(df$chr, IRanges(df$start, df$start))
classify <- function(sites, field = "repClass") {
  h <- findOverlaps(sites, rmsk, select = "first")
  out <- rep("none", length(sites)); ok <- !is.na(h)
  out[ok] <- mcols(rmsk)[[field]][h[ok]]
  out
}
fam_hit <- function(sites, pattern) {
  h <- findOverlaps(sites, rmsk, select = "first")
  nm <- rep("", length(sites)); ok <- !is.na(h)
  nm[ok] <- rmsk$repName[h[ok]]
  grepl(pattern, nm)
}
enrich <- function(fg_cls, bg_cls, classes) {
  do.call(rbind, lapply(classes, function(cl) {
    a <- sum(fg_cls == cl); b <- length(fg_cls) - a
    c_ <- sum(bg_cls == cl); d <- length(bg_cls) - c_
    ft <- fisher.test(matrix(c(a, b, c_, d), 2))
    data.frame(class = cl, n_fg = a, pct_fg = 100 * a / length(fg_cls),
               pct_bg = 100 * c_ / length(bg_cls),
               odds_ratio = unname(ft$estimate), p = ft$p.value)
  }))
}
MAIN <- c("LINE", "LTR", "SINE", "DNA", "Simple_repeat", "none")
PATTERNS <- c(L1Md_A = "^L1Md_A", L1Md_F = "^L1Md_F",
              L1Md_T = "^L1Md_T", IAPE = "^IAPE")

bg_ps2   <- to_gr(d2ps)
bg_ours2 <- to_gr(d2ours)
cat("Classifying backgrounds ...\n")
bgcls_ps   <- classify(bg_ps2)
bgcls_ours <- classify(bg_ours2)
fam_bg_ps   <- lapply(PATTERNS, function(p) fam_hit(bg_ps2, p))
fam_bg_ours <- lapply(PATTERNS, function(p) fam_hit(bg_ours2, p))

sets2 <- list(
  "1. E2 paper-style hypoDMC (q<=.01 & >=10%)" =
    list(gr = to_gr(g2ps[g2ps$qvalue <= 0.01 & g2ps$meth.diff <= -10, ]), arm = "ps"),
  "2. E2 paper-style hypo >=10% (no q filter)" =
    list(gr = to_gr(g2ps[g2ps$meth.diff <= -10, ]), arm = "ps"),
  "3. E2 honest hypo >=10% (no q filter)" =
    list(gr = to_gr(g2ours[g2ours$meth.diff <= -10, ]), arm = "ours"),
  "4. E2 honest hyper >=10% (direction control)" =
    list(gr = to_gr(g2ours[g2ours$meth.diff >= 10, ]), arm = "ours")
)

class_res <- list(); fam_res <- list()
for (nm in names(sets2)) {
  cat("\n===", nm, "===\n")
  arm <- sets2[[nm]]$arm
  fg <- classify(sets2[[nm]]$gr)
  bg <- if (arm == "ps") bgcls_ps else bgcls_ours
  r <- enrich(fg, bg, MAIN)
  r$p <- signif(r$p, 3)
  print(transform(r, pct_fg = round(pct_fg, 2), pct_bg = round(pct_bg, 2),
                  odds_ratio = round(odds_ratio, 2)), row.names = FALSE)
  r$set <- nm; class_res[[nm]] <- r

  for (pn in names(PATTERNS)) {
    fgf <- fam_hit(sets2[[nm]]$gr, PATTERNS[[pn]])
    bgf <- if (arm == "ps") fam_bg_ps[[pn]] else fam_bg_ours[[pn]]
    ft <- fisher.test(matrix(c(sum(fgf), sum(!fgf), sum(bgf), sum(!bgf)), 2))
    fam_res[[paste(nm, pn)]] <- data.frame(
      set = nm, family = pn, n_fg = sum(fgf),
      pct_fg = round(100 * mean(fgf), 3), pct_bg = round(100 * mean(bgf), 3),
      odds_ratio = round(unname(ft$estimate), 2), p = signif(ft$p.value, 3))
  }
}
class_df <- do.call(rbind, class_res); rownames(class_df) <- NULL
fam_df   <- do.call(rbind, fam_res);   rownames(fam_df) <- NULL
cat("\nNamed subfamilies, experiment 2:\n")
print(fam_df, row.names = FALSE)
write.csv(class_df, "results/replicate_repeat_class_enrichment.csv", row.names = FALSE)
write.csv(fam_df,   "results/replicate_repeat_family_enrichment.csv", row.names = FALSE)

## Coverage control, experiment 2 (honest arm coverage)
cat("\nCoverage by repeat class, exp2 honest arm (summed over 10 samples):\n")
tot2 <- sumcov(d2ours)
cov_tab <- do.call(rbind, lapply(c("LINE", "LTR", "SINE", "none"), function(cl) {
  v <- tot2[bgcls_ours == cl]
  data.frame(class = cl, n = length(v), q25 = quantile(v, .25),
             median = median(v), q75 = quantile(v, .75))
}))
print(cov_tab, row.names = FALSE)
write.csv(cov_tab, "results/replicate_coverage_by_repeat.csv", row.names = FALSE)

cat("\nDone.\n")
