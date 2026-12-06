# Making sense of the whole body of evidence

## Is "one clade" weird? Statistically, no -- and I was framing it wrong

I had been comparing *significance* across clades, which is the wrong test. The
right question is whether the slopes differ, and they do not:

| clade | slope per decade of Ne | 95% CI | differs from mammals? |
|---|---|---|---|
| mammalia | **+0.040** | (-0.008, +0.088) | -- |
| actinopterygii | **+0.066** | (-0.024, +0.157) | p = 0.50 |
| aves | **-0.011** | (-0.090, +0.069) | p = 0.12 |

Interaction F-test p = 0.09. **No clade is distinguishable from any other.** So
"the effect holds only in mammals" is not what the data say; the data say the
clades cannot be told apart, and significance was reached in mammals because that
is where the estimate is most precise relative to its size -- not because the
biology differs.

Note also that two of three clades have positive point estimates, not one.

## It is not a dynamic-range problem

This was the most plausible technical explanation and it is ruled out:

| clade | log10 Ne spread | sd |
|---|---|---|
| mammalia | 1.5 orders | 0.27 |
| actinopterygii | 1.1 orders | 0.24 |
| aves | 1.4 orders | 0.29 |

Birds have as much Ne variation as mammals. Their null is a near-zero point
estimate, not an absence of range. So something makes the bird relationship flat
rather than undetectable.

## What differs about birds (hypothesis, not finding)

gBGC intensity is `u*delta`; `u` scales with recombination, and avian genomes have
markedly lower recombination per megabase -- few, large chromosomes, often one or
two crossovers each. If `u` is smaller in birds, conversion engages at a higher
Ne and the association with Ne is flatter over the range sampled.

This is testable (published linkage maps exist for a few birds) but it has *not*
been tested here, and I should not present it as more than a candidate explanation.

A second, weaker candidate: bird asymmetry is noisier (sd 0.88 vs 0.67 in
mammals), so their slope is estimated less precisely and shrinks toward zero.

## The effect is small even where it is significant

Per decade of Ne: +0.040 (mammals), +0.066 (fish), -0.011 (birds). Over the ~1.5
orders of Ne actually sampled that is a shift of 0.06, 0.10, -0.02 in asymmetry,
against a median asymmetry of +0.019 and a cross-species sd of 0.075.

So even the significant clades describe a shift comparable to the scatter. This is
a weak signal at the edge of what this design can resolve, not a clean law.

## Where yeast and Anopheles fit -- and why they are not part of this test

These are **single-species regime anchors**, not points in a cross-species
regression. They answer a different question: does the floor exist where the
parameters say it should?

- **yeast**: conversion runs so often that the floor `2*mu/(u*delta)` is negligible
  (~3e-8/delta). Diversity is low (2e-4 to 3.2e-3) and drift/admixture dominated.
  The model predicts *no* floor here, and none is seen.
- **Drosophila**: gBGC disengaged (Ne*u*delta < 1), so the floor should not apply
  and drift should govern. Consistent.
- **Anopheles coluzzii**: pi = 0.0128, sitting at the predicted floor level
  (~0.011). A level test on one species.

Together they support the **regime prediction**: the floor binds where the
parameters put it in the engaged regime, and is absent or negligible where they
do not. They say nothing about how intensity scales with Ne, and cannot, because a
regression needs variation and these are single points.

## The coherent reading

Two different claims have been conflated throughout:

1. **A level exists.** Diversity in large populations converges on a computable,
   Ne-independent value. Supported: the observed high-Ne pile sits in the
   measured-parameter floor band; 68% of species show GC-increasing substitution
   excess; yeast and Drosophila behave as the regime framework predicts.
2. **Intensity scales with Ne across species.** Weakly supported at best: a small
   positive association, clade-indistinguishable, leverage-fragile in the pooled
   analysis, and no larger than the scatter.

The paper's current draft asserts (2) as established. It is not. Claim (1) is the
defensible one, and it does not require (2) to be true -- a floor is a level, and
observing that the level exists is not the same as observing a gradient toward it.

That also resolves the discomfort: **a null scaling result is the expected
outcome if most sampled species already sit at the floor.** A ceiling-model
prediction of "flat with Ne" is exactly what saturation produces. The finding that
intensity does not climb steeply with Ne is weak evidence *for* saturation, not
against conversion.
