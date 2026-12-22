# Arsenic and sperm DNA methylation: a reanalysis

Reproduction and robustness testing of **Nohara et al. (2020), *Epigenetics & Chromatin* 13:53**, "Gestational arsenic exposure induces site-specific DNA hypomethylation in active retrotransposon subfamilies in offspring sperm in mice" ([doi:10.1186/s13072-020-00375-3](https://doi.org/10.1186/s13072-020-00375-3)).

Raw data: [GSE150650](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE150650) / SRA study SRP261822.

---

## Summary

Two findings, both from the same alignments:

**1. The global effect replicates.** Gestational arsenic exposure lowers average sperm CpG methylation in F1 males by **−0.245 percentage points** (t-test p = 0.0070), against the published −0.23. The five control mice are completely separated from the five arsenic mice. This holds regardless of processing choices.

**2. The site-level findings do not survive honest read counting.** The published 2,958 hypo- and 905 hyper-methylated cytosines (DMCs) are reproduced here (3,332 / 1,023) **only when overlapping paired-end mate calls are counted twice**. With each DNA molecule counted once, the same alignments and the same statistics yield **7 hypoDMCs and 1 hyperDMC**, falling to **zero** under any coverage ceiling tested.

The measured coverage inflation from double-counting is **1.99× at the median**, distributed bimodally: each CpG is either untouched (1.00×) or counted exactly twice (2.00×), depending on whether it falls inside the mate overlap.

---

## Why this matters

Read 1 and Read 2 sequence the same DNA fragment from opposite ends. Where they overlap, a CpG is observed twice from a single molecule. Counting both observations doubles apparent coverage without adding independent information.

methylKit's logistic regression treats per-site coverage as the number of independent Bernoulli trials. Doubling it roughly halves the variance of the proportion estimate, which approximately squares the p-value. Across ~2 million tests under Benjamini–Hochberg correction, that moves thousands of sites across the significance threshold.

RRBS is unusually exposed to this. MspI fragments are size-selected to roughly 40–220 bp against 151 bp reads, so most read pairs overlap along most of their length. The double-counting is near-universal in this library type rather than occasional.

Bismark's methylation extractor collapses mate overlaps by default in paired-end mode (`--no_overlap`). The published analysis used methylKit's `read.bismark()` on alignment files, which processes alignment records independently.

---

## Results

### Baseline reproduction

| Quantity | Published | This analysis | Paper-style processing |
|---|---|---|---|
| CpGs (≥10× in all 10 samples) | 2,039,237 | 1,921,094 | 2,135,275 |
| Control mean methylation | 42.13 ± 0.04% | 43.82 ± 0.03% | 41.80 ± 0.03% |
| Arsenic mean methylation | 41.90 ± 0.06% | 43.58 ± 0.05% | 41.56 ± 0.05% |
| Group difference | −0.23 | −0.245 | −0.238 |
| t-test p | — | 0.0070 | 0.0065 |

"Paper-style processing" means the same BAM files re-extracted with `--include_overlap` and without M-bias exclusions. Everything downstream is identical.

The group difference — the quantity the biological claim rests on — reproduces to within 0.015 points under either processing choice.

### Chromosome-level pattern

The published report that chrY is most affected, chrX second, reproduces:

| Chromosome | Arsenic − control (points) |
|---|---|
| chrY | −1.994 |
| chrX | −0.597 |
| autosomes | −0.126 to −0.305 |
| chrM | +0.233 (12 CpGs) |

chrM serves as an internal control: mitochondrial DNA is essentially unmethylated, measured here at 2.8–3.1%.

### Differentially methylated cytosines

DMC criteria follow the paper: q ≤ 0.01 by logistic regression, ≥10% methylation difference.

| Extraction | Coverage ceiling | hypoDMC | hyperDMC |
|---|---|---|---|
| Overlaps collapsed (this analysis) | none | 7 | 1 |
| Overlaps collapsed | 1000× | 0 | 0 |
| Overlaps kept (paper-style) | none | 3,332 | 1,023 |
| Overlaps kept | 1000× | 3,322 | 1,020 |
| — | *published* | *2,958* | *905* |

The hypo:hyper ratio is 3.26 under paper-style processing against 3.27 published — a derived quantity that was not targeted.

### Effect sizes are unaffected by any of this

| | ≥10% difference | q ≤ 0.01 |
|---|---|---|
| Overlaps collapsed | 28,216 | 22 |
| Overlaps kept | 34,491 | 11,050 |

Sites with large methylation differences are abundant in both. What changes by 500-fold is how many reach significance.

### Coverage ceiling sweep

Applied to the overlaps-collapsed data. The number of sites with ≥10% differences is identical (28,216) at every threshold.

| Ceiling | CpGs removed | q ≤ 0.01 | DMCs |
|---|---|---|---|
| none | — | 22 | 8 |
| 5000× | 21 | 11 | 3 |
| 2000× | 345 | 11 | 3 |
| 1000× | 635 | 0 | 0 |
| 500× | 819 | 0 | 0 |
| 200× | 1,907 | 0 | 0 |

Removing 635 CpGs — 0.033% of the data — removes every statistically significant site. The 21 deepest CpGs in the genome (0.001% of sites) carry half the q-significant results, against a baseline DMC rate of 0.0004%.

These are two distinct artifacts. Local pileup at a few collapsed loci produces the 8 DMCs seen here and is removable by a ceiling. Genome-wide 2× inflation from mate double-counting produces ~3,300 and is not, because no individual site looks like an outlier.

### Overdispersion

Sampling 5,000 random sites, the residual-deviance-to-df ratio of a binomial GLM has median **0.88** (mean 0.94); 7.5% of sites exceed 2. Between-animal variability is close to what binomial read sampling predicts, so the paper's choice not to apply overdispersion correction is defensible at typical sites. Overdispersion is not the explanation for the discrepancy.

---

## Pipeline

```
SRA → Trim Galore → Bismark (mm10) → methylation extractor → methylKit
```

Orchestrated with Snakemake; one sample is downloaded, trimmed, aligned and extracted before the next begins, so peak disk stays near one sample's requirement.

### Processing decisions

| Decision | Reason |
|---|---|
| `--rrbs` trimming | MspI-digested libraries (Boyle et al. protocol). Removes end-repair-biased bases: 2 bp from Read 1 3′ end, 2 bp from Read 2 5′ end |
| `--no_poly_g` | HiSeq X Ten uses four-colour chemistry. Poly-G tails are an artifact of two-colour instruments (NovaSeq, NextSeq) where a dark cycle is called as G. Trim Galore's auto-detection flagged 109 of 1,000,000 reads (0.01%) — a false positive on this platform |
| No deduplication | Bismark documentation specifies that deduplication is not appropriate for RRBS, amplicon or other target-enrichment libraries, where identical start positions are expected |
| Single Bismark instance, `-p 6` | 24 GB RAM. Bismark requires ~10–16 GB per instance; `--parallel 4` on the mouse genome would need ~48 GB. Giving Bowtie2 six search threads instead gave a 5.1× speedup (5 h 52 m → 1 h 09 m per sample) at identical mapping efficiency |
| `--ignore_r2 2 --ignore_3prime 2 --ignore_3prime_r2 1` | Derived from M-bias analysis (below) |
| `destrand = FALSE` | Bismark coverage files carry no strand column. Confirmed unnecessary: the paper's CpG count is bracketed by the two processing modes without destranding |
| No coverage ceiling in the primary analysis | The published analysis applied none; adding one would make this something other than a reproduction. Reported separately as a sensitivity analysis |

### M-bias exclusions

The M-bias report for C1 showed three artifacts at read ends:

- **Read 2, positions 1–2**: 3.6% and 26.6% methylation against ~45% immediately after. This is the documented end-repair fill-in bias, where fragment ends are repaired with unmethylated cytosines. `--rrbs` trimming already clips 2 bp; the bias extended two positions further in this dataset.
- **Read 1, positions 150–151**: 24.3% and 14.7%, at two to three times neighbouring coverage. `--rrbs` removes the extra 2 bp only from reads where adapter was detected; reads from fragments exactly 150–151 bp long end at the filled-in fragment end with no adapter and retain the bias.
- **Read 2, position 149**: 100% methylated with zero unmethylated calls across 6,548 observations — biologically impossible.

`--ignore_3prime 2` additionally removed a hidden artifact at **Read 1 position 120**, which rose from 27.1% to 40.25% once applied. The 155,039 calls removed at that position averaged ~2% methylation: a population of reads sharing a fragment end mid-read, carrying the same fill-in bias but appearing in the middle of the M-bias plot rather than at its edge. Trimming only the full-length reads would have missed it.

Total cost: 3.3% of methylation calls.

The bias profile was verified to be identical between groups by comparing C1 against A1 (arsenic): per-position correlation 0.998 (Read 1) and 0.997 (Read 2), mean difference 0.01 and 0.05 points. A group-specific bias profile could have manufactured apparent arsenic effects; it does not exist here.

One residual feature, Read 2 position 44 at ~39.8%, is present identically in both groups and was left in place.

### Quality control, all 10 samples

| Metric | Range |
|---|---|
| Mapping efficiency | 63.9 – 64.8% (control mean 64.50%, arsenic mean 64.44%) |
| CHH methylation | 0.5% in every sample (bisulfite conversion ≈ 99.5%) |
| Strand distribution | OT and OB only; zero CTOT/CTOB, confirming a directional library |

The 0.06-point difference in mean mapping efficiency between groups is smaller than the spread within either group. No technical difference between groups could masquerade as an arsenic effect.

---

## Reproducing this

```bash
conda env create -f environment.lock.yml
conda activate rrbs

# download mm10 and build the bisulfite index (once, several hours)
mkdir -p genome/mm10 && cd genome/mm10
curl -O https://hgdownload.soe.ucsc.edu/goldenPath/mm10/bigZips/mm10.fa.gz
gunzip mm10.fa.gz && bismark_genome_preparation .

# full pipeline, 10 samples (~12 hours on 14 cores)
snakemake --cores 14

# analysis
Rscript 01_baseline.R          # CpG count, group means
Rscript 02_dmc.R               # DMC calling, two statistical models
Rscript 03_diagnose.R          # filter decomposition, GLM verification
Rscript 04_coverage_filter.R   # coverage ceiling, overdispersion distribution
Rscript 05_ceiling_sweep.R     # ceiling sensitivity
Rscript 06_paperstyle.R        # the decisive comparison
```

Paper-style extraction, for `06_paperstyle.R`:

```bash
mkdir -p data/methylation_paperstyle
for bam in data/aligned/*_pe.bam; do
  b=$(basename "$bam" .bam)
  bismark_methylation_extractor -p --include_overlap --gzip --bedGraph \
    -o data/methylation_paperstyle "$bam"
  rm -f data/methylation_paperstyle/C??_*_"$b".txt.gz
done
```

Raw sequencing data, alignments and genome indices are not in this repository; everything is regenerable from the SRA accessions in `samples.csv`.

---

## Limitations

**The published pipeline is inferred, not inspected.** The conclusion that the original analysis double-counted mate overlaps rests on six independent quantities agreeing under that assumption — CpG count, both group means, the group difference, both DMC counts, and the hypo:hyper ratio — together with the fact that `read.bismark()` processes alignment records independently. The authors' code was not available.

**A 13% residual in DMC counts is unexplained.** Paper-style processing gives 3,332/1,023 against 2,958/905. Candidate sources: methylKit 0.9.4 versus 1.38.0, the 4.7% larger CpG set recovered here, and six years of Bismark and Trim Galore changes.

**The retrotransposon claim has not been tested.** The paper's central biological finding is that hypoDMCs concentrate in L1MdA promoters and IAPE 5′LTRs. Whether that enrichment is a property of the significant sites or of large methylation differences generally — which are abundant here and unaffected by any processing choice — requires RepeatMasker annotation and is not addressed.

**Mappability is not controlled.** 14.4% of read pairs align ambiguously and are discarded. Young, near-identical repeat families such as L1MdA and IAPE are exactly where this loss concentrates, which could bias any repeat-level analysis independently of the issues above.

**The independent replicate has not been analyzed.** [GSE150500](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE150500) is a second experiment from the same laboratory. The authors' 2025 follow-up reported 21 hypoDMCs in common between the two experiments, out of 2,837 and 1,503 respectively, and zero hyperDMCs in common. If both sets are overlap-inflated, near-zero overlap is the expected outcome.

**M-bias exclusions were derived from one control sample** and verified on one arsenic sample, not all ten.

---

## What this does not claim

The arsenic effect on global sperm methylation is reproduced here and is not in question. Nothing in this analysis bears on whether gestational arsenic exposure affects the offspring sperm methylome — the evidence that it does survives every processing choice tested.

What does not survive is the identification of specific cytosines as differentially methylated.

---

## Software

| | Version |
|---|---|
| Bismark | 3.1.0 (Rust) |
| Bowtie2 | via bioconda |
| Trim Galore | via bioconda |
| R | 4.6.1 |
| methylKit | 1.38.0 |
| Snakemake | 9.27.0 |
| Reference genome | mm10 (UCSC) |

Exact package versions: `environment.lock.yml`. Platform: macOS, Apple Silicon.

The original analysis used Bismark (Perl), methylKit 0.9.4 and HOMER v4.10.

---

## Data

Nohara K, Nakabayashi K, Okamura K, Suzuki T, Suzuki S, Hata K. Gestational arsenic exposure induces site-specific DNA hypomethylation in active retrotransposon subfamilies in offspring sperm in mice. *Epigenetics & Chromatin*. 2020;13:53.

Pregnant C3H/HeN dams received drinking water with 85 ppm sodium arsenite from gestational day 8 to 18. Sperm was collected from F1 males at 17–19 weeks. Five animals per group, RRBS on an Illumina HiSeq X Ten, paired-end 151 bp.

| Sample | Group | SRA run |
|---|---|---|
| C1–C5 | control | SRR11795807–811 |
| A1–A5 | arsenic | SRR11795812–816 |
