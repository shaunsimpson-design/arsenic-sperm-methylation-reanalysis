# Superseded

This file is an early draft from before the read-counting diagnosis. Its central
conclusions — that the published DMC list does not reproduce at all, that the
retrotransposon enrichment is an artifact of that list, and that experiment 1
yields zero DMCs under any analysis — were superseded by the findings in
[README.md](README.md).

What changed:

- The published DMC counts reproduce under paper-style extraction (overlapping
  paired-end mate calls counted twice): 3,332 / 1,023 against 2,958 / 905. The
  counts in this draft (1,913,183 CpGs, 43.76% / 43.52%) came from a
  coverage-filtered set that was later dropped.
- With overlaps collapsed ("honest" counting) the same pipeline gives 7 hypoDMCs
  and 1 hyperDMC at baseline, and zero under a 1000× coverage ceiling — not zero
  at baseline as stated here.
- The retrotransposon enrichment is real and independent of read counting:
  LINE/LTR at 3–4× background, bidirectional, coverage-controlled.
- Experiment 2 (GSE150500) has now been analyzed: the global effect, chromosome
  pattern, retrotransposon enrichment, and the 21 shared hypoDMCs reported in
  2025 all reproduce, and the shared DMCs carry the double-counting signature in
  both experiments.

See [README.md](README.md) for the current analysis, and
[results/09_replicate.log](results/09_replicate.log) for the experiment-2 run.
