# Gestational arsenic and F1 sperm methylation: a reanalysis of GSE150650

A reanalysis of [Nohara et al. 2020](https://doi.org/10.1186/s13072-020-00375-3),
from raw reads through to differential methylation, using our own Snakemake
pipeline (Trim Galore, Bismark, mm10) and an independent implementation of the
statistics.

**One sentence:** the paper's genome-wide conclusion reproduces cleanly and
convincingly, but its list of 3,863 differentially methylated cytosines does not
survive standard multiple-testing control, and at this sequencing depth no such
list could.

![Reanalysis of GSE150650](arsenic_rrbs_reanalysis.png)

*Ten F1 sperm RRBS samples (5 control, 5 gestational arsenic) reprocessed from
SRA. Analysis set: 1,913,183 CpGs with 10x to 99.9th-percentile coverage in all
ten mice. (a) each mouse's average methylation; points are the ten mice, not
reads. (b) the same contrast computed within each chromosome. (c) how many CpGs
reach each p-value, against the number chance alone would give. (d) the smallest
difference a two-proportion test can resolve at a genome-wide threshold, against
pooled coverage per group.*

## What reproduced

| Quantity | Published | This reanalysis |
|---|---|---|
| CpGs at 10x or more in all ten samples | 2,039,237 | 1,913,183 |
| Average methylation, control | 42.13% | 43.76% |
| Average methylation, arsenic | 41.90% | 43.52% |
| Difference between groups | -0.23 points | -0.24 points |
| Spread between mice, control | 0.04 (SEM) | 0.03 (SEM) |
| Spread between mice, arsenic | 0.06 (SEM) | 0.05 (SEM) |

The CpG set lands within 6% of the published count, and the quantity the paper's
headline rests on, the gap between the two groups, matches to within 0.01 of a
percentage point. The absolute level sits about 1.7 points higher throughout,
which is expected: this pipeline excludes the end-of-read positions that the
M-bias plots flagged, and uses a current Bismark rather than the 2020 version.

The effect is not marginal. Every one of the five control mice has higher average
methylation than every one of the five arsenic mice, so the groups do not overlap
at all. With five against five there are 252 ways to split ten mice into two
groups, and the observed split is the most extreme of them: the exact permutation
p-value is 0.0040, the smallest this design can produce. Welch's t-test gives
p = 0.0071. The shift also runs the same way on all 20 chromosomes carrying enough
CpGs to measure (sign test p = 1.9e-06), and on 16 of those 20 the two groups of
mice again do not overlap.

So: **gestational arsenic lowers F1 sperm methylation genome-wide, and this
dataset supports that claim strongly.**

## What did not reproduce

| Decision rule | hypoDMCs | hyperDMCs |
|---|---|---|
| Published (methylKit defaults) | 2,958 | 905 |
| Same test, Benjamini-Hochberg | 0 | 0 |
| Same test, BH plus overdispersion correction | 0 | 0 |

Not a single CpG clears q <= 0.01 with a 10-point difference once p-values are
corrected by Benjamini-Hochberg. The per-CpG test used here is the one methylKit's
logistic regression performs: with a single binary predictor the fitted
probabilities are the group-pooled rates, so the likelihood-ratio statistic is
computable in closed form rather than by fitting 1.9 million GLMs.

Three independent lines of evidence say the published list is mostly noise.

**The arithmetic of the cutoff.** 3,863 CpGs is a p-value of about 7e-4. Across
1,913,183 tests, chance alone delivers roughly 1,331 CpGs at that threshold. The
implied false-discovery rate is therefore about 34%, not the 1% the q <= 0.01
label suggests.

**The resolution of the experiment.** Median pooled coverage is 154 reads per
group per CpG. At that depth a two-proportion test needs about a 30-point
difference to clear a genome-wide threshold; a 10-point difference would need
roughly 1,512 reads per group, about ten times what the experiment has. Only 14
CpGs in the whole dataset show a difference of 30 points or more.

**The paper's own replicate.** The same group later tabulated DMCs from two
independent RRBS experiments on this model
([Nohara et al. 2025](https://doi.org/10.1186/s13072-025-00569-7), Table 2):
2,837 hypoDMCs in one, 1,503 in the other, and 21 shared. Chance overlap between
two random lists of that size would be about 2. So the lists do agree about
tenfold better than chance, which means some real signal is in there, but only
1.4% of the smaller list replicates. A list with a true 1% false-discovery rate
would overlap far more.

There is genuine signal in the p-values: 34,991 CpGs fall below p = 0.01 where
19,132 are expected, a 1.83-fold enrichment, roughly 15,900 CpGs more than chance.
The signal is real. It is just spread too thinly across too many sites for any one
site to be named at this depth.

## Why the published analysis produced a list anyway

methylKit's `calculateDiffMeth` defaults to `adjust = "SLIM"` for multiple testing
and `overdispersion = "none"`
([Akalin et al. 2012](https://doi.org/10.1186/gb-2012-13-10-r87); package
documentation). The paper's methods specify the logistic regression and the
q <= 0.01 and 10% thresholds but do not name a correction method, so the defaults
apply. Both defaults push in the same direction here:

- `overdispersion = "none"` treats each sequencing read as an independent
  observation. In this data the ten mice differ from one another about 35 times
  more than read sampling alone predicts (between-mouse SD 0.097 points, against
  0.0028 expected). Treating reads as replicates inflates every per-site test.
- `adjust = "SLIM"` is not Benjamini-Hochberg. Running the same p-values through
  BH, as above, returns nothing.

`analysis/methylkit_dmc.R` settles this directly: it runs real methylKit on these
files under all three rules, changing nothing but those two arguments.

## What this means for the biology

The paper's central claim stands and is well supported: arsenic in utero leaves
the F1 sperm methylome globally hypomethylated, consistently across chromosomes.
What does not follow from this data is the site-level story built on top of it,
including the enrichment of specific hypoDMCs in LINE and LTR retrotransposons,
because that enrichment was computed on a DMC list that is roughly one-third
chance. The retrotransposon finding may well be true; the 2025 replicate and the
later-generation studies point that way. But it needs to be tested on aggregates
that the data can support, not on individually called cytosines.

## What to do next

1. Run `analysis/methylkit_dmc.R` to confirm that SLIM versus BH is the whole
   difference.
2. Move the retrotransposon question to the level this data can carry: average
   methylation per repeat family per mouse, then a test across the ten mice.
   Five numbers against five, as in panel (a), instead of 1.9 million tests.
3. Run the pipeline on GSE150500, the sibling experiment, and check whether the
   global shift replicates where the DMC lists did not.

## Reproducing this

```
snakemake --cores 14                 # reads to per-CpG coverage files
python3 analysis/reanalysis.py       # the analysis in this report
Rscript analysis/methylkit_dmc.R     # the same thing in methylKit
```

Coverage: the published methods and numbers quoted here came to me as an
automatic summary of the PubMed Central full text rather than the text itself, so
check any exact figure against the paper before reusing it. The 2,039,237 CpG
count, the 42.13% and 41.90% averages, the 2,958 and 905 DMC counts and the
q <= 0.01 with 10% difference rule all come from that summary of the 2020 paper;
the 2,837 / 1,503 / 21 replicate figures come from Table 2 of the 2025 paper.

Free in PubMed Central:
[Nohara et al. 2020](https://pmc.ncbi.nlm.nih.gov/articles/PMC7709384/),
[Nohara et al. 2025](https://pmc.ncbi.nlm.nih.gov/articles/PMC11737231/)
