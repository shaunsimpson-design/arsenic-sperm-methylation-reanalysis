# Arsenic and sperm DNA methylation: a reanalysis

Reproduction and robustness testing of **Nohara et al. (2020), *Epigenetics & Chromatin* 13:53**, "Gestational arsenic exposure induces site-specific DNA hypomethylation in active retrotransposon subfamilies in offspring sperm in mice" ([doi:10.1186/s13072-020-00375-3](https://doi.org/10.1186/s13072-020-00375-3)).

Raw data: [GSE150650](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE150650) / SRA study SRP261822.

---

## Summary

Four findings, from one set of alignments.

**1. The global effect replicates.** Gestational arsenic exposure lowers average sperm CpG methylation in F1 males by **−0.245 percentage points** (t-test p = 0.0070), against the published −0.23. The five control mice are completely separated from the five arsenic mice. This holds regardless of processing choices.

**2. The site-level DMC counts do not survive honest read counting.** The published 2,958 hypo- and 905 hyper-methylated cytosines are reproduced here (3,332 / 1,023) **only when overlapping paired-end mate calls are counted twice**. With each DNA molecule counted once, the same alignments and the same statistics yield **7 hypoDMCs and 1 hyperDMC**, falling to **zero** under any coverage ceiling tested. Measured coverage inflation from double-counting is **1.99× at the median**, distributed bimodally — each CpG either untouched or counted exactly twice.

**3. The retrotransposon localization is real and independent of that artifact.** Large methylation differences concentrate in LINE and LTR elements at **3–4× background**, unchanged by read counting (LINE OR 3.68 under honest counting against 3.48 paper-style). It is specific to those classes — SINEs sit flat at OR 0.98 — and is not explained by coverage or mappability.

**4. But it is not hypomethylation-specific.** Hypermethylated sites are enriched in the same families at 85–100% of the magnitude (LTR: hyper OR 3.24 against hypo 3.16). The young active families do carry a genuine hypomethylation excess — IAPE is 75.0% hypo against a 70.2% genome-wide baseline — but that is a **1.2× directional effect on top of a 4× non-directional one**.

The paper's biology is directionally correct and its localization claim holds. What shrinks under scrutiny is the magnitude of the directional component, and the identification of specific cytosines as significant.

---

## Why read counting matters here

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

### Repeat annotation

Four site sets were annotated against the mm10 RepeatMasker track, each against its own CpG background. Sets 1 and 2 differ only by the significance filter; sets 2 and 3 differ only by read counting; set 4 is the direction control.

**Repeat class (odds ratio against matched background):**

| Class | background | 1. paper-style DMC | 2. paper-style ≥10% | 3. honest ≥10% | 4. honest hyper |
|---|---|---|---|---|---|
| LINE | 8.3% | 4.06 | 3.48 | 3.68 | 2.95 |
| LTR | 6.6% | 2.73 | 3.25 | 3.16 | **3.24** |
| SINE | 4.3% | 0.65 | 0.98 | 0.98 | 1.14 |
| DNA | 0.4% | 0.53 | 1.09 | 1.10 | 0.98 |
| Simple repeat | 1.1% | 0.40 | 0.29 | 0.28 | 0.16 |

**Named subfamilies:**

| Family | background | 1. paper-style DMC | 2. paper-style ≥10% | 3. honest ≥10% | 4. honest hyper |
|---|---|---|---|---|---|
| L1Md_A | 1.64% | 4.32 | 3.38 | 3.45 | 2.96 |
| L1Md_F | 3.59% | 3.78 | 3.44 | 3.84 | 3.08 |
| L1Md_T | 1.61% | 3.18 | 2.75 | 2.78 | 2.57 |
| IAPE | 0.78% | 4.50 | 5.48 | 5.19 | 4.03 |

Three things follow.

**Significance contributes little.** Set 1 against set 2 changes the enrichment only marginally, and for IAPE it rises when the q-filter is dropped (4.50 → 5.48). The pattern is a property of large methylation differences, not of which ones cleared FDR.

**Read counting contributes nothing.** Set 2 against set 3 is near-identical across all four families and all repeat classes. Unlike the DMC counts, the localization result is untouched by the overlap artifact.

**Direction contributes less than the paper implies.** Set 4 — sites moving opposite to the paper's claim — is enriched in the same families at 85–100% of the magnitude, with p down to 10⁻²⁹⁶. For the LTR class as a whole the enrichment is non-directional outright (3.16 hypo, 3.24 hyper).

### Decomposing the directional effect

Across all 28,216 large-difference sites, 70.2% are hypomethylated in arsenic, reflecting the global effect. By region:

| Region | % of large differences hypomethylated |
|---|---|
| IAPE | 75.0% |
| L1Md_F | 74.2% |
| LINE (all) | 73.6% |
| L1Md_A | 73.1% |
| L1Md_T | 71.8% |
| **genome-wide** | **70.2%** |
| LTR (all) | 69.8% |
| outside repeats | 69.0% |
| SINE | 67.1% |

All four named families sit above the genome-wide baseline, in the direction the paper claims, and for IAPE the excess is roughly 3.6 standard errors. The effect is real. It is a 1.6 to 4.8 percentage-point excess on a 70% baseline, not a four-fold enrichment.

That IAPE ranks highest is consistent with established biology rather than with arsenic targeting it: IAP elements are the canonical mouse metastable epialleles, the family underlying agouti viable yellow, and among the most methylation-variable sequences in the genome.

### Coverage control

If CpGs inside repeats carried lower coverage, their differences would be larger by sampling noise alone, producing exactly this bidirectional enrichment.

| Class | CpGs | q25 | median | q75 |
|---|---|---|---|---|
| LINE | 160,174 | 257 | 367 | 457 |
| LTR | 127,074 | 225 | 310 | 409 |
| SINE | 82,175 | 227 | 308 | 407 |
| outside repeats | 1,492,326 | 230 | 305 | 387 |

(Summed across all 10 samples.)

LINE CpGs carry 20% *more* coverage than non-repeat CpGs, not less — higher coverage means lower sampling variance, so LINEs are enriched among large-difference sites despite being measured more precisely than average. The artifact would have had to work in the opposite direction.

The decisive comparison is SINE against LTR: median coverage 308 and 310, matched to within 1%, with enrichment 0.98 and 3.16. Same coverage, same class of repetitiveness, three-fold different result. Coverage and mappability are excluded by direct matching rather than by inference.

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
| Experiment 2 downloaded from the NCBI S3 bucket, not `prefetch` | `prefetch` throttled to ~70 KB/s and dropped transfers, and ENA dropped connections mid-transfer under concurrency and intermittently served a stale md5. NCBI's public SRA bucket (`sra-pub-run-odp.s3.amazonaws.com`) sustains ~4.5 MB/s across 8 parallel 16 MB ranges and is reliable, so the `.sra` is fetched by `scripts/range_download.sh` and unpacked locally by `fasterq-dump` |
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

# independent replicate, GSE150500 (10 samples, ~2x95 bp reads)
# download=s3 pulls the .sra from NCBI's S3 bucket in parallel 16 MB ranges
snakemake --cores 14 --config samples=samples_exp2.csv download=s3

# analysis
Rscript 01_baseline.R            # CpG count, group means
Rscript 02_dmc.R                 # DMC calling, two statistical models
Rscript 03_diagnose.R            # filter decomposition, GLM verification
Rscript 04_coverage_filter.R     # coverage ceiling, overdispersion distribution
Rscript 05_ceiling_sweep.R       # ceiling sensitivity
Rscript 06_paperstyle.R          # the decisive read-counting comparison
Rscript 07_annotate.R            # repeat class and subfamily enrichment
Rscript 08_coverage_by_repeat.R  # coverage control for the enrichment
```

Paper-style extraction, required before `06_paperstyle.R`:

```bash
mkdir -p data/methylation_paperstyle
for bam in data/aligned/*_pe.bam; do
  b=$(basename "$bam" .bam)
  bismark_methylation_extractor -p --include_overlap --gzip --bedGraph \
    -o data/methylation_paperstyle "$bam"
  rm -f data/methylation_paperstyle/C??_*_"$b".txt.gz
done
```

`07_annotate.R` downloads the mm10 RepeatMasker table on first run (~150 MB).

Raw sequencing data, alignments and genome indices are not in this repository; everything is regenerable from the SRA accessions in `samples.csv`.

---

## Limitations

**The published pipeline is inferred, not inspected.** The conclusion that the original analysis double-counted mate overlaps rests on six independent quantities agreeing under that assumption — CpG count, both group means, the group difference, both DMC counts, and the hypo:hyper ratio — together with the fact that `read.bismark()` processes alignment records independently. The authors' code was not available.

**A 13% residual in DMC counts is unexplained.** Paper-style processing gives 3,332/1,023 against 2,958/905. Candidate sources: methylKit 0.9.4 versus 1.38.0, the 4.7% larger CpG set recovered here, and six years of Bismark and Trim Galore changes.

**Each CpG is assigned to one repeat.** `findOverlaps(select = "first")` resolves nested and overlapping annotations arbitrarily. Nesting is common — a SINE inside an L1 3′ region, an internal element inside its own LTR — so subfamily-level assignments carry some misattribution. Class-level results are robust to this; the L1Md_A against L1Md_F distinction is less so.

**Mappability is controlled at class level but not within families.** The SINE comparison excludes mappability as an explanation for LINE and LTR enrichment, since SINEs are equally repetitive, equally covered, and show none. But 14.4% of read pairs still align ambiguously and are discarded, and that loss concentrates in the youngest, most identical copies. Within a family, the elements actually measured are therefore biased toward the more diverged copies — which affects statements about *which* L1Md subfamily is most affected more than it affects the enrichment itself.

**The independent replicate has not been analyzed.** [GSE150500](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE150500) is a second experiment from the same laboratory. The authors' 2025 follow-up reported 21 hypoDMCs in common between the two experiments, out of 2,837 and 1,503 respectively, and zero hyperDMCs in common. If both sets are overlap-inflated, near-zero overlap is the expected outcome. The pipeline is configured for it (`samples_exp2.csv`, run accessions SRR11785721-730). It differs from experiment 1 in three ways that matter: Illumina HiSeq 2500 rather than HiSeq X Ten, paired 95 bp reads rather than 151 bp, and 17.2-22.3 million read pairs per sample rather than 23.1-31.6 million. The M-bias exclusions carried over from C1 are end-relative and should transfer, but the internal artifact at Read 1 position 120 was a product of 150-151 bp fragments and must be looked for again in the experiment-2 M-bias files before those coverage files are trusted.

**M-bias exclusions were derived from one control sample** and verified on one arsenic sample, not all ten.

**The directional excess was not tested formally.** The 75.0% against 70.2% hypo fraction in IAPE is reported with an approximate standard error, not a model accounting for the correlation between neighbouring CpGs within the same element.

---

## What this does not claim

The arsenic effect on global sperm methylation is reproduced here and is not in question. Nothing in this analysis bears on whether gestational arsenic exposure affects the offspring sperm methylome — the evidence that it does survives every processing choice tested.

Nor does it dispute that methylation differences concentrate in retrotransposons. That result replicates, is specific to LINE and LTR classes, and withstands the coverage and mappability controls applied here.

What does not survive is the identification of specific cytosines as statistically significant, and the implication that the retrotransposon enrichment is a hypomethylation phenomenon rather than a bidirectional one with a modest hypomethylation tilt.

---

## Software

| | Version |
|---|---|
| Bismark | 3.1.0 (Rust) |
| Bowtie2 | via bioconda |
| Trim Galore | via bioconda |
| R | 4.6.1 |
| methylKit | 1.38.0 |
| GenomicRanges | via Bioconductor |
| Snakemake | 9.27.0 |
| Reference genome | mm10 (UCSC) |
| Repeat annotation | UCSC RepeatMasker, mm10 |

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
