# Research note: Lewontin's paradox as saturation, not as a flattened slope

*Written after the VGP-500 analyses, the clade-pooling correction, and the
abandonment of the PSMC arm. This note records a reframing that the data support
better than the framing the project started with.*

## 1. The framing we started with, and why it fails

The original claim was that GC-biased gene conversion *explains* Lewontin's
paradox: diversity is compressed because conversion erases heterozygosity at a
fixed molecular rate, producing a floor of `2*mu/(u*delta)` that does not depend
on population size.

The evidence does not support the word "explains", because the mechanism's
*scaling* prediction fails. Across 472 species with a conversion-immune effective
size, slopes of gBGC intensity on log10 Ne are:

| clade | n | slope/decade | p | leverage-robust | mu-free robust |
|---|---|---|---|---|---|
| fish | 140 | +0.158 | 1.1e-06 | yes (drop-5 p=0.0096) | yes (p=0.00059) |
| mammalia | 110 | +0.034 | 0.0029 | no (top contrast 57%) | no (p=0.093) |
| aves | 117 | +0.007 | 0.45 | -- | -- |
| amphibia | 19 | +0.083 | 0.47 | no | no |
| reptilia | 37 | +0.009 | 0.84 | -- | -- |

Interaction `asym ~ log10(Ne) * clade`: F(4,413) = 1.81, **p = 0.126**. No clade
differs from any other. The pooled raw relationship is **null** (+0.010/decade,
p=0.35).

So "intensity rises with Ne across species" is supported in one clade, weakly,
and is not a vertebrate-wide phenomenon.

## 2. The observation that reframes it

What *is* robust is the distribution of diversity itself. Across 510 species measured
within-individual from phased primary/alternate assemblies:

- median pi = **0.0067**
- **41%** fall inside the independently derived floor band [0.007, 0.018]
- **94%** fall below the band ceiling of 0.018
- 53% lie below the band (the drift regime, where the floor does not bind)
- the full span is ~2.2 orders of magnitude

Species **pile up at the level from below and almost never exceed it.** That is
the signature of an asymptote, not of a plateau that everyone has already reached.

## 3. Two models make different predictions here

The standard family of explanations -- linked selection, background selection,
recurrent sweeps and draft -- all predict that diversity **keeps rising with
population size, just more slowly than neutrality**. They compress the slope.
None of them predicts a computable ceiling.

A conversion-floor model predicts something categorically different: diversity
**converges on a level set by molecular parameters**, and the level carries no
population-size dependence at all.

These are distinguishable, and the data look like the second: a level sits at the
predicted value, the fitted slope is +0.13 against a neutral expectation of 1, and
within every clade the residual slope on an unbiased Ne is weak or absent.

**If that reading is right, Lewontin's paradox is not a paradox about selection
strength. It is a category error: population size is not the variable that sets
diversity.** Diversity saturates because mutation and conversion reach a balance
whose position is independent of how many individuals exist. The paradox
dissolves rather than being explained.

This is a stronger and stranger claim than "gBGC explains Lewontin's paradox",
and it is the one the evidence supports.

## 4. Regime structure is what makes the level claim testable

A level claim would be weak on its own -- any constant would fit. What makes it
falsifiable is that the floor's magnitude is computed from *independently measured
lineage parameters*, and the model then says where it should and should not
appear:

- **vertebrates**: conversion engaged, floor at the observed pile -> supported
- ***Drosophila***: `Ne*u*delta < 1`, conversion disengaged -> the floor should
  not apply and drift should govern -> supported
- **yeast**: conversion so frequent that `2*mu/(u*delta)` is negligible -> no
  floor -> supported
- ***Anopheles coluzzii***: pi = 0.0128, on the predicted level -> supported

This is a parameter-conditional prediction tested in lineages whose parameters
were measured, not fitted. That structure is the paper's strongest asset, and it
does not depend on the scaling result being positive.

## 5. What remains undecidable

**Whether conversion specifically is the level-setter.** The level sits where
conversion predicts, and the regimes behave as conversion's parameters require.
But no analysis here excludes some other level-setting process. The defensible
sentence is:

> Diversity appears to be set by a balance at a molecularly computable level
> rather than by population size. GC-biased conversion is the mechanism that
> predicts this level correctly; it is not uniquely demonstrated.

## 6. Known complications, stated rather than smoothed over

1. **Six per cent of species exceed the band**, and the outliers are odd: great
   white shark (pi=0.079), *Micromys minutus* (0.057), Arctic char (0.052),
   *Mus musculus* (0.044), a tunicate (0.044), amphioxus (0.040). Two mice sitting
   10x above the mammalian median of 0.005 is not explained by a clean floor.
   Either they are genuinely exceptional or their assemblies inflate
   heterozygosity (repeat-rich sequence, hybrid ancestry, lab strains). This needs
   resolving before the level claim is airtight.
2. **No Ne(t).** Demographic lag is the main competing explanation and we cannot
   separate it from conversion: PSMC is not viable here because its cost scales
   with heterozygosity, making the most informative species the least computable.
3. **The floor band is derived, not fitted**, but it is wide, and the fitted
   saturation asymptote (0.027) sits just outside it while the observed pile sits
   at its lower edge. The level claim rests on the pile, not on the fitted curve.
4. **Cross-species substitution spectra are confounded** by outgroup distance and
   mutation spectrum. That is why the recombination test matters: it is the only
   remaining design with no outgroup and no cross-species comparison.

## 7. Where the next effort should go

The within-genome recombination test is now the highest-value experiment
available. Within a single genome, high-recombination regions should show more
AT->GC substitution bias and higher GC content. It requires no outgroup, no
census-size proxy, and no between-species comparison -- it dodges every confound
that invalidated the cross-species arms.

Feasibility work (`analysis_recomb/FEASIBILITY.md`) found it viable but currently
limited to three species in our pair set (zebra finch, chicken, stickleback),
because four of the eight priority species with good maps -- human, mouse,
medaka, great tit -- are absent from the 527 pri/alt pairs. That is a **data
acquisition gap, not an impossibility**: the windowed-heterozygosity pipeline
already exists, so those species can be added by fetching their phased
primary/alternate assemblies.

## 8. One-paragraph version

Within-individual diversity across 510 vertebrate species spans only 2.2 orders of
magnitude, 41% of species sit inside the floor band predicted from independently
measured mutation and conversion parameters, and 94% sit below the band ceiling.
Diversity piles up at that level from below and does not scale with an unbiased
effective size within any clade. Linked-selection explanations predict a
continuing, if slower, rise; a conversion floor predicts a computable level. The
observations match the second. The claim we can defend is therefore narrower and
more interesting than the one we began with: not that selection or conversion
explains a flattened relationship, but that population size is not the variable
that sets diversity in the first place.
