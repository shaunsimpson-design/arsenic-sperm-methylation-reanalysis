#!/usr/bin/env python3
"""Reanalysis of GSE150650 F1 sperm RRBS straight from Bismark .cov.gz files.

Reproduces, without methylKit:
  * the CpG set the paper used (>=10x in all ten samples)
  * each group's average methylation
  * the per-CpG test methylKit's logistic regression performs
  * the same test with the mouse, not the read, as the replicate

Run from the project root:  python3 analysis/reanalysis.py
"""
import numpy as np, pandas as pd
from itertools import combinations
from scipy import stats
from scipy.special import xlogy
from pathlib import Path

D = Path("data/methylation")
RUNS = [f"SRR117958{i:02d}" for i in range(7, 17)]
SAMPLES = [f"C{i}" for i in range(1, 6)] + [f"A{i}" for i in range(1, 6)]
GROUP = np.array([0]*5 + [1]*5)

def load(run):
    df = pd.read_csv(D / f"{run}_1_val_1_bismark_bt2_pe.bismark.cov.gz", sep="\t",
                     header=None, names=["chrom", "start", "end", "pct", "m", "u"],
                     usecols=["chrom", "start", "m", "u"],
                     dtype={"chrom": str, "start": np.int64, "m": np.int32, "u": np.int32})
    return df

chrom_ids, dat = {}, {}
for s, r in zip(SAMPLES, RUNS):
    df = load(r)
    for c in df["chrom"].unique():
        chrom_ids.setdefault(c, len(chrom_ids))
    key = (df["chrom"].map(chrom_ids).to_numpy(np.int64) << 32) | df["start"].to_numpy(np.int64)
    m, u = df["m"].to_numpy(np.int32), df["u"].to_numpy(np.int32)
    o = np.argsort(key, kind="stable")
    dat[s] = dict(key=key[o], m=m[o], cov=(m + u)[o])

# methylKit's filterByCoverage(lo.count=10, hi.perc=99.9), then unite()
keep = None
for s in SAMPLES:
    d = dat[s]
    ok = (d["cov"] >= 10) & (d["cov"] <= np.percentile(d["cov"], 99.9))
    keep = d["key"][ok] if keep is None else np.intersect1d(keep, d["key"][ok], assume_unique=True)

M = np.empty((10, len(keep)), np.int32); C = np.empty_like(M)
for i, s in enumerate(SAMPLES):
    d = dat[s]; idx = np.searchsorted(d["key"], keep)
    M[i], C[i] = d["m"][idx], d["cov"][idx]
print(f"CpGs covered in all ten samples: {len(keep):,}")

pct = 100.0 * M / C
per_mouse = pct.mean(axis=1)
ctl, ars = per_mouse[GROUP == 0], per_mouse[GROUP == 1]
print(f"control {ctl.mean():.3f}% (sd {ctl.std(ddof=1):.3f})  "
      f"arsenic {ars.mean():.3f}% (sd {ars.std(ddof=1):.3f})  "
      f"diff {ars.mean()-ctl.mean():+.3f} points")
print(f"Welch t-test p = {stats.ttest_ind(ars, ctl, equal_var=False).pvalue:.4f}")
obs = ars.mean() - ctl.mean()
perm = np.array([np.mean(per_mouse[list(c)]) - np.mean(per_mouse[[i for i in range(10) if i not in c]])
                 for c in combinations(range(10), 5)])
print(f"exact permutation p = {np.mean(perm <= obs):.4f} over {len(perm)} splits")

# per-CpG test on group-pooled counts (what a binomial GLM with one binary term fits)
cov, meth = C.astype(float), M.astype(float)
Mc, Nc = meth[GROUP == 0].sum(0), cov[GROUP == 0].sum(0)
Ma, Na = meth[GROUP == 1].sum(0), cov[GROUP == 1].sum(0)
pc, pa = Mc / Nc, Ma / Na
p0 = (Mc + Ma) / (Nc + Na)
diff = 100.0 * (pa - pc)
G = np.nan_to_num(2.0 * (xlogy(Mc, pc/p0) + xlogy(Nc-Mc, (1-pc)/(1-p0))
                       + xlogy(Ma, pa/p0) + xlogy(Na-Ma, (1-pa)/(1-p0))),
                  nan=0.0, posinf=0.0, neginf=0.0)
p_lr = stats.chi2.sf(G, 1)

pg = np.where(GROUP[:, None] == 0, pc, pa)
var = cov * pg * (1 - pg)
phi = np.where(var > 0, (meth - cov*pg)**2 / np.maximum(var, 1e-12), 0.0).sum(0) / 8
p_od = stats.f.sf(G / np.maximum(phi, 1.0), 1, 8)

def bh(p):
    o = np.argsort(p, kind="stable"); q = np.empty_like(p)
    q[o] = np.minimum.accumulate((p[o] * len(p) / np.arange(1, len(p)+1))[::-1])[::-1]
    return np.clip(q, 0, 1)

big = np.abs(diff) >= 10
for name, q in (("Benjamini-Hochberg", bh(p_lr)), ("BH + overdispersion", bh(p_od))):
    sig = (q <= 0.01) & big
    print(f"{name:<22} hypo {int((sig & (diff <= -10)).sum()):>6,}  "
          f"hyper {int((sig & (diff >= 10)).sum()):>6,}")
print(f"published figures      hypo  2,958  hyper    905")
