suppressPackageStartupMessages({library(methylKit); library(GenomicRanges)})
keep <- c(rep("NULL",5),"character","integer","integer",rep("NULL",3),"character",rep("NULL",5))
nms  <- c(rep("x",5),"genoName","genoStart","genoEnd",rep("x",3),"repClass",rep("x",5))
rm_df <- read.table("genome/rmsk.txt.gz", sep="\t", quote="", comment.char="",
                    colClasses=keep, col.names=nms)
rmsk <- GRanges(rm_df$genoName, IRanges(rm_df$genoStart+1, rm_df$genoEnd),
                repClass=rm_df$repClass)
m   <- getData(readRDS("data/rds/meth_united.rds"))
gr  <- GRanges(m$chr, IRanges(m$start, m$start))
h   <- findOverlaps(gr, rmsk, select="first")
cls <- rep("none", nrow(m)); cls[!is.na(h)] <- rmsk$repClass[h[!is.na(h)]]
tot <- rowSums(m[, grep("^coverage", names(m))])
for (cl in c("LINE","LTR","SINE","none")) {
  v <- tot[cls == cl]
  cat(sprintf("%-5s n=%9s  q25=%5.0f  median=%5.0f  q75=%5.0f\n",
      cl, format(length(v), big.mark=","), quantile(v,.25), median(v), quantile(v,.75)))
}
