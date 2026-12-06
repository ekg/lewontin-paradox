# Ne vs gBGC intensity: pooled clade taxonomy

## Stage 1 -- clade pooling (this changes the answer)

The `class` labels in the primary dataset split single clades: ray-finned fish
arrive as Actinopterygii / Teleostei / Chondrostei / Holostei / Actinopteri,
reptiles as Reptilia / Squamata / Testudines. With unpooled labels a "clade"
regression is fitted on a handful of tips and the fish signal is diluted across
four labels.

Pooled: fish = ray-finned + cartilaginous + jawless; reptilia = reptile labels;
mammalia, aves, amphibia kept. n = 423 analysed, 49 excluded for no class match
or no divergence record (stated, not silently dropped).

| clade | n | OLS slope | OLS p | PGLS slope | PGLS p | top-1 contrast share | drop-5 p |
|---|---|---|---|---|---|---|---|
| **fish** | 140 | +0.0370 | 0.194 | **+0.1581** | **1.1e-06** | **0.179** | **0.0096** |
| **mammalia** | 110 | +0.0400 | 0.043 | +0.0345 | 0.0029 | 0.567 | 0.083 |
| aves | 117 | -0.0110 | 0.617 | +0.0070 | 0.454 | 0.629 | 0.158 |
| amphibia | 19 | +0.1365 | 0.177 | +0.0835 | 0.471 | 0.383 | 0.877 |
| reptilia | 37 | -0.0183 | 0.349 | +0.0091 | 0.841 | 0.409 | 0.333 |

**Interaction test `asym ~ log10(Ne)*clade`: F(4,413) = 1.810, p = 0.126.**
No clade's slope differs from any other's. Comparisons of *significance* across
clades are therefore not meaningful; the clades are statistically
indistinguishable.

**Pooling reversed the earlier reading.** With fish split across four labels
(n=82) the fish PGLS was +0.097, p=0.018. Pooled (n=140) it is +0.158,
p=1.1e-06, and the top contrast carries only 18% of the signal. Meanwhile the
mammal result, which looked robust before, has 57% of its signal in a single
contrast and does not survive dropping the 5 largest. **Fish is the robust clade;
mammals is the fragile one.**

## Stage 2 -- mutation-rate sensitivity

`Ne = pi_gc/(4*mu)` uses a constant mu = 1e-8. A constant divisor cannot bias a
log-scale slope, but mu varies with life history across species and could be
confounded with Ne. Sensitivity check using a mutation-free proxy measured on the
same site classes:

    R_gc = pi_gc / d_gc        (pi = 4Ne*mu, d = 2*mu*t  =>  R = 2Ne/t)

cor(log d_gc, log pi_gc) = +0.154, so the proxy is not degenerate.

| clade | n | PGLS, constant mu | PGLS, mu-free |
|---|---|---|---|
| **fish** | 128 | +0.192 (5.2e-08) | **+0.099 (0.00059)** |
| mammalia | 110 | +0.034 (0.0029) | +0.018 (0.093) |
| aves | 117 | +0.007 (0.45) | +0.004 (0.68) |
| amphibia | 19 | +0.083 (0.47) | +0.0001 (0.999) |
| reptilia | 37 | +0.009 (0.84) | -0.004 (0.902) |

**Only fish survives both framings.** Mammals are significant under a constant mu
and marginal (p=0.093) when mu is allowed to vary -- consistent with the leverage
result, and the reason to trust fish over mammals here.

## Stage 3 -- figure

`results/vgp500/v1/figs/fig20_ne_vs_gbgc.png` (script `analysis/fig20_ne_vs_gbgc.R`).
It shows the pooled raw fit as **null** (+0.010/decade, p=0.35) with neither
clade pulling the pooled line, plus per-clade fits and the asym=0 null.

The honest visual message: there is no pooled relationship. Within fish there is a
positive one that survives every check applied; within mammals a weaker one that
does not; birds are flat.

## Verdict

**In fishes, GC-biased conversion intensity increases with an unbiased,
conversion-immune estimate of effective population size** -- PGLS +0.158,
p=1.1e-06, leverage-robust (drop-5 p=0.0096), and robust to replacing a constant
mutation rate with a divergence-anchored proxy (p=0.00059). Mammals show the same
sign but not robustly. Birds, amphibians and reptiles show nothing. The clades do
not differ significantly from one another (p=0.126), so this is a
best-supported-example claim, not a claim that fish are qualitatively different.
