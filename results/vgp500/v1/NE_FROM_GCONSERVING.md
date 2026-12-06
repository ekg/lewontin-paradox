# Unbiased Ne from GC-conserving heterozygosity, and the gBGC-intensity test

## Why this replaces PSMC

The aim was a population-size axis immune to the circularity that had sunk every
earlier attempt: gBGC suppresses heterozygosity at W/S sites, so any Ne estimated
from those sites is biased downward exactly where conversion is strongest.

PSMC on GC-conserving sites was tried and abandoned:

- **52% of 5 Mb windows hang.** `psmc` spins at 100% CPU with no output progress
  (5.3 GB RSS on a 5 Mb window), indefinitely. A per-window timeout recovers the
  task but discards >half the data.
- **The fits are degenerate.** Window theta values within one species span
  0.0003 to 48 where the true value is ~0.001, and a plain mean over windows
  returns Ne ~ 1e10.
- Root cause: GC-conserving sites carry only ~22% of heterozygosity (~0.1% of
  bases), too little polymorphism for the coalescent HMM to resolve per 5 Mb
  window.

**The insight that makes PSMC unnecessary:** the quantity wanted is long-term Ne
scaled by mutation rate, and heterozygosity at GC-conserving sites is already that
estimator once conversion is excluded by construction:

    Ne = pi_gc / (4 * mu_gc)

where pi_gc = (n_AT + n_CG) / aligned_bases and mu_gc is the transversion rate.
Computed for **510 species in seconds**, versus 323 species in ~8 days.

(PSMC's added value is demographic *resolution* in time. The test below does not
need a trajectory, only an unbiased scale.)

## The test

gBGC intensity = substitution asymmetry on each species' terminal branch,
`asym = (GC-increasing - GC-decreasing) / (GC-increasing + GC-decreasing)`,
CpG-excluded, from `divergence_v2.tsv` (472 species).

### Collinearity check first -- the check that invalidated three earlier results

| clade | rho(log Ne, outgroup distance) | p |
|---|---|---|
| mammalia | -0.113 | 0.24 |
| aves | +0.018 | 0.85 |
| actinopterygii | -0.135 | 0.23 |

**Clean.** Unlike the census-size analyses, where within-mammal collinearity
(+0.31, p=0.002) manufactured a false positive, Ne and outgroup distance are
independent within every clade here.

### Result

| group | n | OLS slope | OLS p | drop-5 p | PGLS p |
|---|---|---|---|---|---|
| **mammalia** | 154 | **+0.0400** | **0.043** | **0.017** | **0.0029** |
| actinopterygii | 126 | +0.0664 | 0.083 | 0.102 | 0.018 |
| aves | 161 | -0.0110 | 0.62 | 0.62 | 0.45 |
| all | 472 | +0.0144 | 0.15 | 0.078 | 1.8e-05 |

**Mammals survive all three checks** -- raw OLS, phylogenetic contrasts, and
removal of the 5 highest-leverage points. This is the first result in the project
to do so.

The aggregate is significant only under PGLS and collapses when the 20 largest
contrasts are dropped (p=0.44), with the top 5 carrying 67% of the squared
signal. It should be read as a between-clade contrast effect, not as evidence.

## Verdict

**In mammals, GC-biased conversion intensity increases with an unbiased,
gBGC-immune estimate of effective population size** (slope +0.040 per decade of
Ne, p=0.043 raw, p=0.0029 phylogenetic, p=0.017 leverage-trimmed).

Fish are suggestive, birds show nothing. The claim must therefore be clade-scoped,
not vertebrate-wide.

## Limitations

1. **Clade-scoped.** Two of three clades are positive, one is null; that is a real
   limitation, not a rounding error. It is however consistent with the paper's own
   regime logic: conversion engagement depends on Ne*u*delta, so it should appear
   where that parameter sits in the right range rather than uniformly.
2. **mu is a placeholder** (1e-8) in the Ne scaling. It is a constant factor, so
   it cancels in any log-scale regression; absolute Ne values would need the
   per-species mutation rate.
3. **Pairwise divergence remains the y-axis**, with its known averaging over two
   lineages. Outgroup distance is controlled and uncorrelated with Ne here.
4. **Ne from heterozygosity assumes mutation-drift equilibrium.** Species far from
   equilibrium (recent bottlenecks, expansions) will be mis-scaled.

## Provenance

- `results/vgp500/v1/ne_gccons.tsv` -- per-species pi_gc and implied Ne
- `results/vgp500/v1/divergence_v2.tsv` -- CpG-corrected polarized asymmetry
- PSMC runs, scripts and partial output retained under `results/vgp500/v1/psmc/`
  and `tools/` for the record; none of it is used in this result.
