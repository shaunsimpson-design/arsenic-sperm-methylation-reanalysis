#!/usr/bin/env Rscript
# 07_annotate.R
#
# Tests the paper's central biological claim: that hypomethylated DMCs
# concentrate in retrotransposons, specifically L1MdA promoters and
# IAPE 5'LTRs.
#
# The question this answers is whether that enrichment tracks STATISTICAL
# SIGNIFICANCE or merely EFFECT SIZE. Four site sets are annotated against
# the same repeat database, each against its own CpG background:
#
#   1. paper-style hypoDMCs      (>=10% difference AND q <= 0.01)
#   2. paper-style hypo, >=10%   (effect size only, no significance filter)
#   3. our hypo, >=10%           (effect size only; we have no significant sites)
#   4. our hyper, >=10%          (direction control)
#
# If sets 1 and 2 show the same enrichment, significance adds nothing and
# the pattern is a property of where large methylation differences occur.
# If set 3 matches as well, the pattern survives the processing artifact
# entirely and is a separate finding from the DMC count.
#
# Run from the project root:  Rscript 07_annotate.R

suppressPackageStartupMessages({
  library(methylKit)
  library(GenomicRanges)
})

RMSK_URL <- "https://hgdownload.soe.ucsc.edu/goldenPath/mm10/database/rmsk.txt.gz"
RMSK     <- "genome/rmsk.txt.gz"

## ------------------------------------------------------- repeat database

dir.create("genome", showWarnings = FALSE)
if (!file.exists(RMSK)) {
  cat("Downloading mm10 RepeatMasker table (~150 MB) ...\n")
  download.file(RMSK_URL, RMSK, mode = "wb")
}

cat("Reading RepeatMasker table ...\n")
# UCSC rmsk schema: bin swScore milliDiv milliDel milliIns genoName genoStart
#                   genoEnd genoLeft strand repName repClass repFamily
#                   repStart repEnd repLeft id
keep <- c(rep("NULL", 5), "character", "integer", "integer", "NULL",
          "character", "character", "character", "character", rep("NULL", 4))

t0 <- Sys.time()
rm_df <- read.table(RMSK, sep = "\t", quote = "", comment.char = "",
                    colClasses = keep,
                    col.names = c(rep("x", 5), "genoName", "genoStart",
                                  "genoEnd", "x", "strand", "repName",
                                  "repClass", "repFamily", rep("x", 4)))
cat(sprintf("  %s repeat records in %.1f min\n",
            format(nrow(rm_df), big.mark = ","),
            as.numeric(difftime(Sys.time(), t0, units = "mins"))))

# UCSC genoStart is 0-based half-open; GRanges is 1-based inclusive
rmsk <- GRanges(seqnames = rm_df$genoName,
                ranges   = IRanges(rm_df$genoStart + 1, rm_df$genoEnd),
                repName  = rm_df$repName,
                repClass = rm_df$repClass,
                repFamily = rm_df$repFamily)
rm(rm_df); invisible(gc())

cat("  repeat classes:\n")
print(head(sort(table(rmsk$repClass), decreasing = TRUE), 8))
cat("\n")

## ------------------------------------------------------------ site sets

to_gr <- function(df) GRanges(df$chr, IRanges(df$start, df$start))

meth_ours <- readRDS("data/rds/meth_united.rds")
dm_ours   <- getData(readRDS("data/rds/diffmeth_default.rds"))
meth_ps   <- readRDS("data/rds/meth_united_paperstyle.rds")
dm_ps     <- getData(readRDS("data/rds/diffmeth_paperstyle.rds"))

bg_ours <- to_gr(getData(meth_ours))
bg_ps   <- to_gr(getData(meth_ps))

sets <- list(
  "1. paper-style hypoDMC (q<=.01 & >=10%)" =
    list(gr = to_gr(dm_ps[dm_ps$qvalue <= 0.01 & dm_ps$meth.diff <= -10, ]),
         bg = bg_ps),
  "2. paper-style hypo >=10% (no q filter)" =
    list(gr = to_gr(dm_ps[dm_ps$meth.diff <= -10, ]), bg = bg_ps),
  "3. our hypo >=10% (no q filter)" =
    list(gr = to_gr(dm_ours[dm_ours$meth.diff <= -10, ]), bg = bg_ours),
  "4. our hyper >=10% (direction control)" =
    list(gr = to_gr(dm_ours[dm_ours$meth.diff >= 10, ]), bg = bg_ours)
)

cat("Site set sizes:\n")
for (nm in names(sets))
  cat(sprintf("  %-42s %s\n", nm, format(length(sets[[nm]]$gr), big.mark = ",")))
cat("\n")

## ------------------------------------------------------- class annotation

# assign each site the class of the first repeat it falls in, else "none"
classify <- function(sites, field = "repClass") {
  hits <- findOverlaps(sites, rmsk, select = "first")
  out  <- rep("none", length(sites))
  ok   <- !is.na(hits)
  out[ok] <- mcols(rmsk)[[field]][hits[ok]]
  out
}

enrich <- function(fg_cls, bg_cls, classes) {
  res <- lapply(classes, function(cl) {
    a <- sum(fg_cls == cl); b <- length(fg_cls) - a
    c_ <- sum(bg_cls == cl); d <- length(bg_cls) - c_
    ft <- fisher.test(matrix(c(a, b, c_, d), 2))
    data.frame(class = cl,
               n_fg = a, pct_fg = 100 * a / length(fg_cls),
               pct_bg = 100 * c_ / length(bg_cls),
               odds_ratio = unname(ft$estimate),
               p = ft$p.value)
  })
  do.call(rbind, res)
}

MAIN <- c("LINE", "LTR", "SINE", "DNA", "Simple_repeat", "none")

all_res <- list()
for (nm in names(sets)) {
  cat("=== ", nm, " ===\n", sep = "")
  fg <- classify(sets[[nm]]$gr)
  bg <- classify(sets[[nm]]$bg)
  r  <- enrich(fg, bg, MAIN)
  r$p <- signif(r$p, 3)
  print(transform(r, pct_fg = round(pct_fg, 2), pct_bg = round(pct_bg, 2),
                  odds_ratio = round(odds_ratio, 2)), row.names = FALSE)
  cat("\n")
  r$set <- nm
  all_res[[nm]] <- r
}

## ------------------------------------------- the specific families claimed

cat("=== L1MdA AND IAPE (the paper's specific claims) ===\n")
fam_hit <- function(sites, pattern) {
  h <- findOverlaps(sites, rmsk, select = "first")
  nm <- rep("", length(sites))
  ok <- !is.na(h)
  nm[ok] <- rmsk$repName[h[ok]]
  grepl(pattern, nm)
}

PATTERNS <- c(L1Md_A = "^L1Md_A", L1Md_F = "^L1Md_F",
              L1Md_T = "^L1Md_T", IAPE = "^IAPE")

fam_rows <- list()
for (nm in names(sets)) {
  for (pn in names(PATTERNS)) {
    fg <- fam_hit(sets[[nm]]$gr, PATTERNS[[pn]])
    bg <- fam_hit(sets[[nm]]$bg, PATTERNS[[pn]])
    ft <- fisher.test(matrix(c(sum(fg), sum(!fg),
                               sum(bg), sum(!bg)), 2))
    fam_rows[[paste(nm, pn)]] <- data.frame(
      set = nm, family = pn, n_fg = sum(fg),
      pct_fg = round(100 * mean(fg), 3),
      pct_bg = round(100 * mean(bg), 3),
      odds_ratio = round(unname(ft$estimate), 2),
      p = signif(ft$p.value, 3))
  }
}
fam <- do.call(rbind, fam_rows)
print(fam, row.names = FALSE)

cat("\n  Compare set 1 against set 2: does requiring significance change\n")
cat("  the enrichment, or is it already present from effect size alone?\n")
cat("  Compare set 2 against set 3: does the pattern survive honest\n")
cat("  read counting? Set 4 is the direction control.\n\n")

dir.create("results", showWarnings = FALSE)
write.csv(do.call(rbind, all_res), "results/repeat_class_enrichment.csv",
          row.names = FALSE)
write.csv(fam, "results/repeat_family_enrichment.csv", row.names = FALSE)
cat("Wrote results/repeat_class_enrichment.csv\n")
cat("Wrote results/repeat_family_enrichment.csv\n")
