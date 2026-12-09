// Genetic diversity saturates: Lewontin's paradox from 515 complete genomes
// Draft manuscript.  Math is inlined where feasible; the full machine-checked
// argument is in the Lean 4 library at lean/src/LewontinParadox/.

#set page(paper: "us-letter", margin: (x: 1.1in, y: 1.05in))
#set text(font: "New Computer Modern", size: 11pt)
#set par(justify: true, leading: 0.72em, first-line-indent: 1.2em, spacing: 0.8em)
#set heading(numbering: "1.")
#show heading: set text(weight: "bold", size: 12pt)
#show heading: it => v(0.6em) + it + v(0.3em)

#show link: it => text(fill: rgb("#1a5276"), it)

#align(center)[
  #text(size: 16pt, weight: "bold")[
    Genetic diversity saturates: Lewontin's paradox\
    from 515 complete genomes
  ]
  #v(0.5em)
  #text(size: 11pt)[Erik Garrison, Shuo Cao, Farnaz Salehi]
  #v(0.2em)
  #text(size: 9pt, fill: luma(90))[
    Department of Genetics, Genomics and Informatics, University of Tennessee
    Health Science Center, Memphis, TN, USA
  ]
  #v(0.2em)
  #text(size: 9pt, fill: luma(90))[
    Correspondence: E. Garrison (ORCID 0000-0003-3821-631X), egarris5\@uthsc.edu.
    Lean 4 formalization: #link("https://github.com/livingcodeslab/lewontin-paradox")[github.com/livingcodeslab/lewontin-paradox]
  ]
]
#v(0.6em)

#block(inset: (x: 0.6em, y: 0.4em), stroke: (left: 1.5pt + luma(40)))[
  *Abstract.* Lewontin's paradox — that neutral nucleotide diversity $pi$
  varies by only ~2 orders of magnitude across metazoans whose census
  population sizes span ~7 — is unresolved; linked-selection models do not
  fully flatten the diversity–size relationship
  (#link("https://doi.org/10.7554/eLife.67509")[Buffalo 2021]); across 172
  metazoan taxa the $pi$–$N_c$ slope is only $~0.11$ (vs. 1 under
  neutrality). We ask what sets the *level* of diversity rather than its
  slope. The standard mutation–selection–drift balance at W/S sites under
  GC-biased gene conversion (gBGC) saturates in large populations to an
  $N_e$-independent ceiling $2 mu \/ (u delta)$, where $u$ is the per-site
  conversion-coverage rate and $delta$ the per-conversion GC bias. The bias
  is always present ($delta > 0$, inherent to mismatch repair) and is
  maintained by selection for the sequence homology that meiotic
  recombination requires. The resulting ceiling is the form previously (and
  incorrectly) reached via "gene-conversion homogenization" arguments; here
  it is derived by the correct mutation–selection–drift route, and the
  argument — including the marginal-coalescent refutation of the unbiased
  case and the self-limiting saturation — is formalized and machine-checked
  in a 17-module Lean 4 library. We report what the evidence supports, which
  is narrower than a resolution of Lewontin's paradox. (i) *A level exists:*
  a uniform within-individual survey of 527 phased assembly pairs spanning
  515 vertebrate species (VGP-500) — aligned by a one-to-one plane-sweep
  filter and screened window-by-window for collapsed-assembly artifacts,
  with 106 species corrected to clean-core values that reproduce published
  population estimates — gives, on the official VGP Phase 1 tree,
  a phylogenetic slope of $pi$ on actual census size of $+0.097$ per decade
  ($p = 3.2 times 10^(-16)$, $n = 275$), an order of magnitude below the
  neutral expectation, with 95.9% of species at or below the pre-declared
  ceiling of the parameter band and a median survey $pi$ of 0.0049.
  (ii) *The level is regime-structured:*
  yeast and _Drosophila_ sit where their lineage parameters place them,
  outside the saturated regime, and an _Anopheles coluzzii_ assembly pair
  sits at the predicted ceiling level. (iii) *Conversion intensity scales
  with an unbiased $N_e$, heterogeneously across clades:* on an $N_e$ axis
  built from
  GC-conserving heterozygosity, immune to gBGC by construction, intensity
  rises with $N_e$ in fishes ($n = 140$; PGLS $+0.075$ per decade,
  $p = 0.0049$), in mammals ($n = 110$; $+0.039$, $p = 0.0024$, robust to
  dropping the five largest contrasts) and in birds
  ($n = 117$; $+0.045$, $p = 0.015$), with significant between-clade
  heterogeneity (interaction $p = 0.002$). Within single genomes, the
  predicted local depletion of class-changing heterozygosity in
  high-recombination windows is present and robust in the zebra finch — the
  one species with a fine-scale population recombination map — surviving
  chromosome and composition controls ($rho = -0.25$, $p = 4.6 times
  10^(-5)$); in chicken the naive association is a composition gradient
  that vanishes under control. We do not conclude that gBGC
  explains Lewontin's paradox; the contribution is a formally derived,
  empirically anchored level, its regime structure, a new primary dataset,
  and a contamination-corrected evidence audit. The exact-species
  composition test (Tier 3) remains
  under-identified: the across-class GC3 interval includes zero and
  class-specific directions conflict, so it does not establish a causal
  gBGC effect.
]

= Introduction

Neutral theory predicts equilibrium diversity $pi = 4 N_e mu$ at a neutral
site, scaling linearly with effective population size $N_e$. Yet across
metazoans, while census sizes $N$ span roughly $10^2$ to $10^(10)$,
within-species $pi$ ranges only ~$10^(-4)$ to $10^(-2)$ — the
"paradox of variation" first noted by #link("https://doi.org/10.1086/419073")[Lewontin (1974)]. The leading
candidate resolution, selection at linked sites (hitchhiking and background
selection), has recently been shown quantitatively insufficient to flatten
the relationship (#link("https://doi.org/10.7554/eLife.67509")[Buffalo 2021]); weak genetic draft
from sparse sweeps gives a sub-linear but not flat scaling
(#link("https://doi.org/10.1101/2023.07.19.549703")[Achaz & Schertzer 2023]).

A recurring but under-developed alternative appeals to non-crossover gene
conversion (Cole et al. 2012). The intuition: gene conversion is a *copying* mechanism (it
copies a donor sequence onto a recipient), and copies between
identical-by-descent (IBD) sequences are molecularly silent, so the
observable conversion rate scales with standing heterozygosity — a
"self-regulating homogenization" that, it is claimed, drives an
equilibrium $pi = mu \/ (c dot L)$ decoupled from $N_e$ (with $c$ the
conversion-initiation rate, $L$ the tract length). This specific argument
is mathematically unsound. The destination it seeks — an $N_e$-independent
diversity ceiling in large populations — is what the standard
mutation–selection–drift balance at W/S sites under gBGC produces, with the
recombination requirement supplying the evolutionary reason the relevant
parameters are maintained. What the evidence assembled here shows is
narrower than that derivation, and we state the difference at the outset.

== What this paper does and does not establish

Four commitments organize the paper, and each is stated at the strength the
evidence gives it.

+ *A level, not a gradient.* Neutral diversity in large populations
  converges on a computable, $N_e$-independent value. The observed
  high-census pile sits below the pre-declared ceiling of the parameter
  band, and the
  primary-data survey measures the compression of effective against census
  size directly on the official vertebrate tree ($+0.097$ per decade,
  $p = 3.2 times 10^(-16)$, $n = 275$).

+ *A regime structure.* The ceiling is not a universal constant but a
  family of levels indexed by lineage parameters, so taxa outside the
  saturated regime should fall outside it. Yeast (conversion so frequent
  that the ceiling is negligible) and _Drosophila_ ($N_e u delta < 1$,
  conversion disengaged) behave as the framework says; _Anopheles
  coluzzii_ sits at the predicted level.

+ *A primary dataset.* VGP-500 measures within-individual diversity from
  phased primary/alternate assemblies of the same individual under one
  pipeline and one alignment modality, so that numerator and denominator
  come from the same alignment for every species, in place of
  literature-curated $pi$ values.

+ *A heterogeneous positive association.* Conversion intensity rises with
  an unbiased, conversion-immune estimate of effective population size in
  fishes — PGLS $+0.075$ per decade, $p = 0.0049$ — and with the same sign
  in mammals ($+0.039$, $p = 0.0024$) and birds ($+0.045$, $p = 0.015$),
  with the clades differing significantly from one
  another (interaction $p = 0.002$), so this is a distributed, heterogeneous
  association, not a single-clade claim
  that one clade is qualitatively different.

The last commitment needs the most care, because it is where the argument
can be mistaken for a different claim. Conversion intensity and unbiased
$N_e$ are associated *within* clades and not *across* them: the pooled
relationship over the vertebrate tree is null. That is expected rather than
anomalous. If saturation is what sets the level, then most sampled species
already sit at or near it, and a ceiling — by construction — has no slope to
detect. Flatness with $N_e$ is therefore weak evidence *for* the ceiling, not
evidence against conversion. What would count against the framework is a
level that moved with $N_e$, or a ceiling that lay outside the
measured-parameter band; neither is seen.

We accordingly do not claim that gBGC explains Lewontin's paradox. We claim
that the level, its regime structure, the primary dataset, and the
fish-only within-clade association are what these data support, and that
the formal mechanism remains a hypothesis these data are consistent with
rather than a hypothesis they establish.

= Unbiased gene conversion is a martingale: the marginal coalescent

Consider a biallelic `Aa` heterozygote and a gene-conversion tract spanning
the focal site. With no DSB asymmetry, the DSB falls on each homolog with
probability $1\/2$; the donor is the uncut homolog. A *single gamete* from
this meiosis carries `A` with probability

$ "P"("A" | "Aa", "conversion") = 1/2 dot 1/4 + 1/2 dot 3/4 = 1/2, $

exactly Mendelian. The per-gamete variance is therefore $1\/4$ with or
without conversion, the binomial sampling variance $2 N p(1-p)$ is
unchanged, and conversion contributes *zero* drift variance at a single
site. This is the forward-time face of the coalescent result
(#link("https://doi.org/10.1093/genetics/155.1.451")[Wiuf & Hein 2000]): in the coalescent with gene
conversion, the *marginal* genealogy at any single site is the Kingman
coalescent, rate $1\/(2 N_e)$, independent of the conversion rate $c$.
Gene conversion reshuffles the *correlations between sites* (linkage
disequilibrium, the ancestral recombination graph); it does not change the
*marginal* diversity. Hence

$ "E"[pi] = 2 mu dot "E"[T_"MRCA"] = 2 mu dot 2 N_e = 4 N_e mu, quad c-"independent". $

The asserted diversity drain $c dot L dot H^2$ of the "homogenization"
argument is therefore not a valid population-genetic loss term: a
conversion that copies a homozygote across a heterozygous site changes the
*gamete*, not the *population* allele frequency. (Lean:
#link("https://github.com/ekg/lewontin-paradox/blob/main/lean/src/LewontinParadox/Transmission.lean")[`Transmission.lean`],
#link("https://github.com/ekg/lewontin-paradox/blob/main/lean/src/LewontinParadox/Coalescent.lean")[`Coalescent.lean`].)

= GC-biased gene conversion is always on and selection-like

The unbiased case $delta = 0$ (where $delta = b - 1/2$, $b =
"P"("transmit GC" | "W\/S, conversion")$) is a theoretical limit, not the
real regime. The GC bias is inherent to mismatch repair of heteroduplex
mismatches; empirically $b approx 0.68$ ($delta approx 0.18$, often higher
in hotspots). Any $delta > 0$ breaks the martingale and makes gBGC a
directional force favoring GC, with a *discontinuity at zero*: the scaled
strength is zero iff $delta = 0$, and positive otherwise.

Because gBGC only manifests when a conversion tract spans the site, the
effective per-site per-generation selection coefficient is

$ s_"eff" = u dot delta, quad gamma = 4 N_e u delta, $

where $u = c dot L$ is the per-site conversion-coverage rate (the
probability a site lies in a conversion tract per generation). This is
*linear in* $N_e$ — selection-like — so gBGC compresses the large-$N_e$
end of the diversity–size relationship (the right direction for the
paradox), in contrast to classic background selection, which for strong
deleterious selection is $N_e$-*independent* and thus does not compress
the *scaling* (#link("https://doi.org/10.1371/journal.pbio.1002112")[Corbett-Detig et al. 2015]). (Lean:
#link("https://github.com/ekg/lewontin-paradox/blob/main/lean/src/LewontinParadox/GBGC.lean")[`GBGC.lean`].)

A naive estimate with the *genome-wide* $u approx 1.8 times 10^(-3)$ and
$delta approx 0.18$ gives enormous $gamma$ in every species (e.g. $gamma
approx 13$ in humans, $approx 1.3 times 10^3$ in _Drosophila_), which
would crush $pi$ far below observation. That this does not occur is the
self-limitation of gBGC: its rate is proportional to the W/S heterozygosity
$2 f (1-f)$ and vanishes at fixation — gBGC "wins" by depleting AT, at
which point it has no substrate and stops. (Lean:
#link("https://github.com/ekg/lewontin-paradox/blob/main/lean/src/LewontinParadox/Saturation.lean")[`Saturation.lean`].)

= The recombination requirement: why $delta > 0$ and $u$ are maintained
<sec-recomb>

The flattening above requires $delta > 0$ and substantial $u$; these are
not accidents. Meiotic recombination (DSB repair) is essential for
chromosome segregation and fertility. Recent high-resolution work
(#link("https://doi.org/10.1016/j.molcel.2021.08.003")[Ahuja et al. 2021])
shows that both non-crossover (NCO) and crossover (CO) products form by
synthesis-dependent strand annealing, with multiple rounds of strand
invasion and template switching; CO-specific double-Holliday-junction
formation then proceeds via *extensive branch migration* (a median of
$>= 0.66$ kb, in $87%$ of COs). Branch migration through parental duplex
requires near-identity — mismatches impede it and trigger heteroduplex
rejection — so conversion only occurs between near-identical sequences,
and conversion *makes* sequences more identical: a positive feedback
(homology enables conversion, conversion maintains homology). Because
recombination is essential, selection maintains the homology that
conversion maintains, keeping the genome in a "recombino-genic" state
and, with it, the GC-biased repair machinery ($delta > 0$) and high
conversion rates ($u$). This is the evolutionary cause of the parameters
that make the saturation bite, not a separate diversity-reducing force.
(Lean:
#link("https://github.com/ekg/lewontin-paradox/blob/main/lean/src/LewontinParadox/RecombinationHomology.lean")[`RecombinationHomology.lean`].)

= Mutation–selection–drift balance at W/S sites: the saturation

With $delta > 0$ always, gBGC acts as genic selection *against* the AT
allele at every W/S site, with $s = u delta$. In a finite population this
is the textbook mutation–selection–drift balance, with two regimes:

$ "weak gBGC" (2 N_e u delta << 1): quad pi_"W\/S" approx 4 N_e mu quad ("neutral, " N_e "-scaled"); \
 "strong gBGC" (2 N_e u delta >> 1): quad pi_"W\/S" approx 2 mu \/ (u delta) quad (N_e "-independent, saturated"). $

The crossover is at $N_e approx 1 \/ (2 u delta)$. In the strong regime
the AT allele is held at the mutation–selection balance frequency $q^* =
mu \/ s = mu \/ (u delta)$, so the heterozygosity $2 q^* (1 - q^*) approx
2 mu \/ (u delta)$. This ceiling is (up to a factor of 2 and the bias
$delta$) the form $mu \/ (c dot L)$ sought by the homogenization argument
— but it is reached by mutation–selection–drift balance at W/S sites,
*not* by the flawed "IBD homogenization" drain. The saturation is
$N_e$-independent and is always on (since $delta > 0$); for $N_e$ past the
crossover it pins W/S diversity at the ceiling, below the neutral
expectation. Below the crossover, the ceiling is not in effect. In the drift
regime, conversion is disengaged, so $pi$ can sit well below $pi_"ceiling"$.
As census size grows, a species crosses into the conversion regime, and
its $pi$ rises to the ceiling — the level at which conversion then holds it.
The rise is the transition between regimes, not an approach to a limit.

Because mutation is not symmetric, the rate that enters the balance is
specifically the one that *creates* the disfavoured allele. Writing
$mu_(S arrow W)$ for the GC → AT rate and $mu_(W arrow S)$ for AT → GC,
the equilibrium frequency of the disfavoured W allele is
$q^*_W = mu_(S arrow W) \/ (u delta)$, so
$ pi_"ceiling" = 2 mu_(S arrow W) \/ (u delta). $

The symmetric form above is the special case
$mu_(S arrow W) = mu_(W arrow S) = mu$. This distinction is not cosmetic:
mutation is GC → AT biased in many clades, because deamination of
methylated CpG makes GC → AT transitions hypermutable. The ceiling is
accordingly a *family* of levels indexed by the mutation spectrum rather
than one universal number, and the appropriate test for a given clade
specifies its GC → AT rate. The claim is directional and restricted to
W/S sites: it is compatible with, and does not contradict, the finding
that gBGC may raise or lower *total* diversity depending on mutational
bias (Boman et al. 2021), which concerns the summed diversity across all
site classes rather than the equilibrium heterozygosity at a single W/S
site. (Lean:
#link("https://github.com/ekg/lewontin-paradox/blob/main/lean/src/LewontinParadox/AsymmetricMutation.lean")[`AsymmetricMutation.lean`]
proves the symmetric model is a special case (`dAT_asym_eq_dAT`), that above
the level the AT frequency is always falling (`above_level_decreasing`), and
hence that heterozygosity is bounded by $2 mu_(S arrow W) \/ (u delta)$
(`heterozygosity_le_ceiling`); see also
#link("https://github.com/ekg/lewontin-paradox/blob/main/lean/src/LewontinParadox/MutationSelectionDrift.lean")[`MutationSelectionDrift.lean`],
#link("https://github.com/ekg/lewontin-paradox/blob/main/lean/src/LewontinParadox/Composition.lean")[`Composition.lean`].)

= Magnitude and the effective conversion rate

For the ceiling to address the paradox, it must lie at the observed
diversity magnitude in large-$N_e$ species. Three of the four parameters
in $2 mu_(S arrow W) \/ (u delta)$ are now measured directly rather than
assumed. Genome-wide non-crossover conversion rates are
$7.0 times 10^(-6)$ per base pair per generation from 3,176 SNP conversion
tracts (Halldorsson et al. 2016) and $8.75 times 10^(-6)$ from autozygous
segments in 3,222 individuals (Narasimhan et al. 2017). The per-conversion
GC bias is measured as a 67.6–68% transmission rate of the GC allele
(Williams et al. 2015, 95% CI 58–78%; Halldorsson et al. 2016), i.e.
$delta = 0.176$–$0.18$. With a GC → AT mutation rate of
$approx 0.6 times (1.2$–$1.45) times 10^(-8)$ per site per generation,

$ 2 mu_(S arrow W) \/ (u delta) approx 0.010 quad [0.007, 0.018], $

where the bracket propagates the measurement ranges. The pre-declared
scenario-grid band $[0.0007, 0.27]$ is retained as the primary, deliberately
conservative test; this measured-parameter band is a refinement of it,
0.42 orders wide against 2.6. After the artifact correction the observed
high-$N_e$ pile approaches it from below (median $pi approx 0.0056$,
maximum $0.017$, none above the band) rather than filling it: the
measured band sits above the cleaned pile, and whether that gap reflects
over-estimated parameters or incomplete saturation we do not resolve
here. The ceiling remains
sensitive to $u$, the one parameter not directly measured: most conversion
tracts fall in IBD sequence and leave no molecular footprint, so published
rates are lower bounds on the true per-site coverage and the bias in the
ceiling runs downward — the true level is, if anything, closer to the pile
than the band suggests. Quantifying $u$ across the genome (from, e.g., UK
Biobank local-heterozygosity versus detected-tract-rate regressions, or
the multi-individual IBD inference of Browning & Browning 2025) is the key
remaining empirical input. (Lean:
#link("https://github.com/ekg/lewontin-paradox/blob/main/lean/src/LewontinParadox/ObservableFraction.lean")[`ObservableFraction.lean`],
#link("https://github.com/ekg/lewontin-paradox/blob/main/lean/src/LewontinParadox/Bounds.lean")[`Bounds.lean`].)

= A preliminary test against cross-species data

Using Buffalo's (2021) combined dataset of 172 metazoan taxa (census
sizes $N_c$ estimated from body mass and range; pairwise diversity $pi$
from #link("https://doi.org/10.1371/journal.pbio.1001388")[Leffler et al. 2012],
#link("https://doi.org/10.1371/journal.pbio.1002112")[Corbett-Detig et al. 2015],
#link("https://doi.org/10.1038/nature13685")[Romiguier et al. 2014]), we extend
Buffalo's own regression framework by adding a saturating model and a
recombination-residual sign test that discriminates gBGC from background
selection (BGS).

#figure(
  image("analysis/fig_extend_buffalo.png", width: 100%),
  caption: [Extending Buffalo (2021). _Left:_ $log_(10) pi$ vs $log_(10) N_c$
  for 172 metazoans, with the power law (dashed) and a saturating power law
  (solid). The relationship is a rising-then-plateau: the low-$N_c$ half has
  slope $+0.118$ ($p=0.002$), the high-$N_c$ half slope $+0.018$ ($p=0.58$,
  flat). _Right:_ $pi$ residual (from the power law) against genetic map
  length, both residualized for $N_c$. BGS predicts a positive residual
  (recombination protects diversity); gBGC predicts a negative one (biased
  repair erodes it). The partial correlation is negative ($r=-0.22$), in the
  gBGC direction, though underpowered ($n=39$, $p=0.17$).],
) <fig_buffalo>

*Model comparison (AIC).* On the 172 taxa:

- Power law: $log_(10) pi = -3.24 + 0.110 dot log_(10) N_c$, $R^2 = 0.264$
  (reproducing Buffalo's OLS, $b approx 0.13$).
- Quadratic: weakly concave (negative coefficient), but $Delta "AIC" = +1.0$ —
  the curvature is not justified by the data.
- Pure saturation (Michaelis--Menten, $pi = V_max N_c/(K+N_c)$, i.e. our
  model at $X = 1$): *rejected*, $Delta "AIC" = +179$. It forces a neutral
  slope of $1$ at low $N_c$, but the low-$N_c$ end is far shallower than
  neutral, so it overshoots.
- Saturating power law $pi = A N_c^gamma / (1 + (N_c/K)^gamma)$ (low-$N_c$
  slope $gamma$, high-$N_c$ plateau): $gamma = 0.16$, plateau
  $pi approx 0.026$ above $N_c approx 10^(12)$, $R^2 = 0.272$ — but
  $Delta "AIC" approx 0$, statistically *tied* with the flat power law.

*The structure.* A descriptive split suggests a rising-then-flat pattern
(@fig_buffalo), but the saturating model is statistically tied with a power
law. A high-$N_c$ plateau would be compatible with gBGC saturation if $B =
4 N_e b$ grows with $N_e$; it is not specific evidence for that mechanism.
Likewise the shallow low-$N_c$ rise is compatible with $N_e/N_c$ reduction
(sweepstakes reproduction and demography), but this regression does not
assign causal shares to those processes. The potential division of mechanisms
along $N_c$ is therefore a hypothesis for discriminating observables, not a
result of the Tier-1 fit.

*Under-identification.* The between-species scatter is large ($R^2 = 0.27$),
so the curvature does not beat a straight power law ($Delta "AIC" approx 0$),
and pure saturation is rejected ($Delta "AIC" = +179$). Total-$pi$
cross-species data therefore *cannot* statistically establish gBGC
saturation — it is under-identified. This is precisely why Buffalo (and
prior work) could not see gBGC in total $pi$, and it is why stratification
is essential.

*Recombination sign test.* BGS and gBGC make *opposite* predictions about
recombination: BGS says high recombination $arrow$ *higher* $pi$ (it
protects diversity); gBGC says high recombination $arrow$ *lower* $pi$
(biased repair erodes it). Regressing the power-law residual on genetic map
length, controlling for $N_c$, gives a *negative* partial correlation
($r = -0.22$, $n = 39$, $p = 0.17$); genome size gives $r = -0.23$
($p = 0.17$). The sign is in the gBGC direction, not the BGS direction —
suggestive, though underpowered (Buffalo's recombination column is sparse:
the recombination-rate column has only $n = 18$ joint values).

*Honest read.* Extending Buffalo delivers a qualitative decomposition — gBGC
saturation for the high-$N_c$ plateau, $N_e/N_c$ reduction for the
low-$N_c$ shallow rise — and a recombination-residual sign that points to
gBGC over BGS, both from Buffalo's own data. But total $pi$ is
under-identified: the essential, discriminating test is *W/S-stratified*
$pi$ (the saturation should be sharp at W/S sites and absent at non-W/S
sites, a qualitative prediction not defeated by scatter) together with
*GC-content saturation* (gBGC's hallmark: equilibrium GC plateaus with
$N_e$). The exact-assembly composition compilation and its gated diversity
missingness are reported below. (Code and fits: `analysis/extend_buffalo.py`; data
from #link("https://github.com/vsbuffalo/paradox_variation")[`vsbuffalo/paradox_variation`].)

= Tier 3: exact-species composition and gated diversity

The discriminating plan asks whether GC3 rises and becomes concave with
population size, and whether reference-conditioned $pi_S/pi_W$ or polarized
SFS strength changes in parallel. We joined 135 checksum-validated,
exact-species assemblies to the Buffalo covariate and taxonomy. All 135 have
whole-genome GC; 90 have GC3 from annotation native to the exact accession.
The remaining 45 GC3 cells stay unavailable. A congener, projected annotation,
or whole-genome GC value never fills them.

#figure(
  image("analysis/fig_tier3.png", width: 100%),
  caption: [Tier-3 exact-species composition. Points are exact assemblies,
  colored by Buffalo taxonomic class; lines show the reported class-fixed
  slope through the point centroid. _Left:_ native exact-assembly GC3
  ($n=90$; 45 of 135 composition rows lack eligible native annotation).
  _Right:_ whole-genome GC for all exact FASTAs ($n=135$), retained as a
  weaker sensitivity and never substituted for GC3. Diversity recovery adds
  three alignment-conditioned H1/H2 assembly pairs and two population cohorts;
  they are not plotted against the Buffalo predictor because their modalities
  and sampling frames differ. Polarized SFS-$B$ remains deferred.],
) <fig_tier3>

*Across classes.* In an OLS model with taxonomic-class fixed intercepts, the
GC3 effect per unit of Buffalo `pred_log10_N` was $+0.00892$ ($n=90$;
10,000-species-bootstrap 95% interval $[-0.00123, 0.02149]$; $p=0.163$,
BH $q=0.217$). The interval includes zero. Class intercepts are a coarse
control for deep taxonomy, not phylogenetic generalized least squares: no
frozen branch-length tree or covariance model was supplied. The predictor is
a census-size proxy, not measured $N_e$. The whole-genome GC sensitivity was
positive ($+0.00537$; $n=135$; interval $[0.00194, 0.00976]$; sensitivity
$q=0.0156$), but noncoding composition has many explanations and is not a
gBGC-specific endpoint.

*Within classes and genus.* The GC3 association was positive in Aves
($+0.01459$; $n=11/12$; interval $[0.00781, 0.02447]$; BH $q=0.00217$),
uncertain in Insecta ($+0.02232$; $n=27/48$; interval
$[-0.00301, 0.05728]$; $q=0.217$), negative in Mammalia ($-0.00479$;
$n=25/32$; interval $[-0.01179, 0.00010]$; $q=0.217$), and null within
_Drosophila_ ($+0.00088$; $n=13/17$; interval
$[-0.00634, 0.01317]$; $q=0.839$). Thus these data do not support a uniform
positive within-clade pattern. Leave-one-species and leave-one-class ranges
are retained in the result table; they do not hide the negative mammal or null
_Drosophila_ results. These class-fixed estimates also inherit the unpooled
source class labels, which split ray-finned fishes across Actinopterygii,
Teleostei, Chondrostei, Holostei and Actinopteri and split reptiles across
Reptilia, Squamata and Testudines; they are therefore not pooled-clade
estimates and have not been recomputed on pooled clades here.

*Saturation shape.* A centered quadratic class-fixed diagnostic gave a
positive, not negative, quadratic coefficient ($+0.00226$; $n=90$;
bootstrap interval $[0.000005, 0.00510]$; sensitivity $q=0.0602$).
Saturation predicts concavity. A quadratic is not a mechanistic saturation
curve, but its observed convex direction does not support the predicted GC3
saturation shape.

*Recovered assembly modality.* The corrected Tier 3a origin/main SweepGA run
used native `--num-mappings 1:1` mappings followed by fresh IMPG queries. It
produced three biological H1/H2 comparisons over deterministic H1-native coding
panels ($n=2$ eligible haplotypes per pair), not genome-wide deposited-individual
heterozygosity. Coding-gene diversity, defined as H1/H2 alternative alleles per
callable coding base, was $0.013852$ for _Menidia menidia_ (28,233/2,038,234;
1,000-replicate 50-kb block-bootstrap 95% interval
$[0.012354,0.015340]$), $0.00039796$ for _Spinachia spinachia_
(803/2,017,806; $[0.00032951,0.00048123]$), and $0.00167799$ for
_Tautogolabrus adspersus_ (3,551/2,116,227;
$[0.00123835,0.00212181]$). The roughly 35-fold range is heterogeneity, not an
$N_e$ trend: these are three selected assembly pairs without a common
population sampling frame.

The corresponding reference-conditioned $pi_S/pi_W$ point estimates were
$0.6725$, $0.3169$, and $0.7603$. Writing variant counts as $v$ and callable
fourfold-site counts as $d$, they are computed as
$(v_S / d_S) / (v_W / d_W)$. Because paired ratio-bootstrap draws were not published, conservative
intervals formed by dividing the marginal 95% bounds were respectively
$[0.4827,0.9330]$, $[0.0685,1.7020]$, and $[0.2780,2.1252]$; the latter two
include one. This ratio is descriptive and is not polarized SFS-$B$.

*Recovered population modality.* Tier 3b analyzed two _Anopheles coluzzii_
cohorts, each with 20 wild diploid individuals (40 nominal chromosomes), over
the same 21-Mb region but with population-specific callable masks. Population
$pi$ is the sum of unbiased pairwise differences divided by callable sites.
It was $0.0123500$ in AO Luanda (numerator $184,914.842$ over 14,972,821
callable sites; 10,000-replicate chromosome-stratified 1-Mb block-bootstrap 95%
interval $[0.0118634,0.0128173]$) and $0.0158698$ in GM Wali Kunda
($237,893.579/14,990,338$; $[0.0153949,0.0163385]$). The intervals do not
overlap, documenting within-species population heterogeneity. Their
reference-conditioned $pi_S/pi_W$ estimates were $0.74266$
($[0.71292,0.77088]$) and $0.72356$ ($[0.69194,0.75717]$), using the same
10,000-replicate genomic bootstrap. Component $pi_S$ and $pi_W$ uncertainty
uses a 20-individual delete-one jackknife. These population estimates are not
pooled with the assembly comparisons or the single-assembly composition data.
Polarized SFS-$B$ remains deferred because the frozen plan has no outgroup,
ancestral-error model, demographic model, or power threshold.

*Claim boundary.* Measurement denominators identify the precision target
within an assembly; species-bootstrap intervals describe a different,
conditional source of uncertainty. Neither identifies causality. Sparse
Buffalo recombination fields do not define predeclared machinery classes, so
no post-hoc recombination-class fit was invented. Composition alone cannot
separate gBGC from mutation bias, selection, life history, phylogeny, or
assembly/annotation structure. Taken together, the mixed class-specific
directions, convex shape, modality-limited diversity recovery, and deferred SFS
mean that this run *does not establish gBGC saturation or a causal gBGC
explanation of the high-population diversity plateau*. It leaves the formal
mechanism as a testable hypothesis rather than an empirical conclusion.

= VGP-500: a primary-data survey of within-individual diversity

The compiled-data tests above rest on literature-curated $pi$ values and
indirect census estimates. We therefore constructed a uniform primary-data
survey across the vertebrate tree: within-individual heterozygosity measured
by a single modality for every species --- phased diploid assemblies (haploid
assembly 1 vs haploid assembly 2 of the same individual), aligned
whole-genome and reduced to exact one-to-one syntenic blocks on both axes.
The survey covers 527 primary/alternate assembly pairs spanning 515 species;
523 pairs were processed in both alignment directions (median
forward/reverse discrepancy 2.9%), with a median of 69.7% of each assembly's
bases retained in the one-to-one set. Triage removed one non-heterozygosity
comparison and set aside 53 species (segmental-duplication screen candidates,
high-divergence pairs with unconfirmed biosample identity, and
direction-inconsistent pairs) into a sensitivity set; 463 species remain in
the primary set.

== The body-mass axis

Adult body mass, an inverse census-size proxy, spans eight orders of
magnitude across the 434 primary species with mass data. In the mass-axis
figure below, $pi$ declines significantly with mass only at the large-mass
(low-$N_c$) end (two-segment slope $-0.041$, $p = 6 times 10^(-4)$) and is
statistically flat at the small-mass (high-$N_c$) end (slope $+0.060$,
$p = 0.34$), with the flat segment sitting at $pi approx 0.007$. The AIC
comparison between a single power law and the saturating two-segment model
is not decisive (weights 0.71 vs 0.29), as expected for a proxy axis
treated ordinally.

#figure(
  image("results/vgp500/v1/figs/fig01_money_plot.png", width: 100%),
  caption: [$pi$ vs adult body mass (inverse census-size proxy) for the 434
  triage-passing species with mass data, colored by class. Black: two-segment
  fit. Teal band: the theoretical ceiling $2 mu slash (u delta)$ under the
  pre-declared scenario grid; dashed line: central value $approx 0.011$.],
)

The strongest single piece of evidence is class-internal. Within fishes
($n = 134$), $pi$ is unrelated to mass ($rho = -0.015$, $p = 0.86$) across a
$10^6$-fold mass range, with median $pi = 0.008$ --- exactly the pattern the
ceiling predicts for a clade whose members are essentially all in the
high-$N_c$ regime: once every member is past the selection-efficiency
threshold, census-size differences stop translating into $pi$ differences.
Within mammals ($n = 119$) the high-$N_c$ segment is flat ($p = 0.13$) with
a weakly declining low-$N_c$ arm.

== The census-size axis

For 279 primary species we compiled actual census sizes from global
abundance models (birds: Callaghan et al. 2021, $n = 122$; land mammals:
Greenspoon et al. 2023, $n = 98$), stock-assessment biomasses converted to
individuals via adult body mass (RAM Legacy v4.63; exploited fish spanning
$N_c approx 10^5$ to $10^(11)$), and species-specific literature totals
(mesopelagic lanternfish reaching $N_c approx 10^(12)$; Yang et al. 2026).
Body mass and actual $N_c$ are inversely rank-correlated across the
279-species census subset ($rho = -0.26$, $p = 2 times 10^(-5)$), as a
census proxy must be, and our $N_c$ values agree with the independent
estimates of Buffalo et al. (2021) for the 27 shared species ($rho = 0.60$,
$p = 0.001$).

#figure(
  image("results/vgp500/v1/figs/fig13_pi_vs_real_nc.png", width: 100%),
  caption: [$pi$ vs actual census size $N_c$ for the 279 primary species with
  compiled $N_c$ values (model-based abundance estimates, stock assessments,
  and literature totals; sub-global values excluded). Teal band: theoretical
  ceiling $2 mu slash (u delta)$; on the corrected backbone no species with
  $N_c > 10^7$ lies above it (@fig_nc_pileup).],
)

On the actual-$N_c$ axis, $pi$ rises with $N_c$ overall (power-law slope
$+0.090$, $p = 3.4 times 10^(-18)$; the contaminated census had flattened
this to $+0.053$). Because class membership is
phylogenetically clumped, we re-estimated the relationships by
independent contrasts on the official VGP Phase 1 species tree (ROADIES
v1.1.16b; 123,141 sampled gene trees, ASTRAL-Pro3 constrained search,
581 vertebrate tips; substitution-unit branch lengths), pruned to the 512
of our species it contains (99.8% name match after synonym
reconciliation).

#figure(
  table(
    columns: (auto, auto, auto, auto),
    align: center,
    table.header([*group*], [*n*], [*PGLS slope*], [*p*]),
    [all vertebrates ($log N_c$)], [275], [$+0.097$], [$3.2 times 10^(-16)$],
    [all vertebrates (log mass)], [429], [$-0.046$], [$4 times 10^(-9)$],
    [birds ($log N_c$)], [118], [$+0.094$], [$3 times 10^(-10)$],
    [birds (log mass)], [121], [$-0.356$], [$1 times 10^(-8)$],
    [mammals ($log N_c$)], [102], [$+0.108$], [$2 times 10^(-6)$],
    [mammals (log mass)], [119], [$-0.041$], [$5 times 10^(-4)$],
    [ray-finned fishes ($log N_c$)], [31], [$+0.085$], [$2 times 10^(-5)$],
    [ray-finned fishes (log mass)], [122], [$-0.066$], [$5 times 10^(-4)$],
  ),
  caption: [Independent-contrasts (PGLS) regressions of $log_(10) pi$ on the
  actual-$N_c$ and body-mass axes, on the official VGP Phase 1 tree pruned
  to the primary set.],
)

The correction sharpens rather than softens the structure. On a single
tree spanning the vertebrates, $pi$ rises with actual census size at
$+0.097$ per decade ($p = 3.2 times 10^(-16)$, $n = 275$), and every
major class shows the same significant rise --- birds ($+0.094$),
mammals ($+0.108$),
ray-finned fishes ($+0.085$, $n = 31$). The mass axis shows no positive
slope anywhere: pooled it is significantly negative ($-0.046$,
$p = 4 times 10^(-9)$), and within
fishes it is significantly negative ($-0.066$), the signature of the
inverse mass--$N_c$ correlation. Dated class-level trees (Upham et al.
2019; McTavish et al. 2025; Rabosky et al. 2018) give concordant
results on the corrected backbone (birds $+0.095$, $p = 2 times 10^(-10)$;
mammals $+0.060$, $p = 0.029$; fishes $+0.082$, $p = 1.1 times 10^(-4)$,
$n = 30$). Every corrected slope
sits one to two orders of magnitude below the neutral expectation of
unity: the compression of $N_e$ relative to $N_c$ is phylogenetically
real, in every class, on both trees. About
13% of species exceed the central ceiling value $approx 0.011$, none
exceeds twice it (maximum $pi = 0.0218$), and the taxa with the most
extreme census sizes (lanternfish, $N_c approx 10^(12)$--$10^(13)$)
arrive at $0.011$--$0.015$. The reading consistent with all of this is
the ceiling as an asymptote approached from below: clades on the rising
arm (endotherm medians at $pi approx 0.003$--$0.004$; fishes on the census
axis), a pile that concentrates under the theoretical level, and arrival
at the level precisely at the census extremes.

== Magnitude: the pile against the ceiling

Across both axes the high-$N_c$ $pi$ level is stable at a median of
$approx 0.0056$ (interquartile $0.003$--$0.008$),
inside the pre-declared ceiling band $[2 mu slash (u delta)]$ spanning
$0.0007$--$0.27$ under the scenario grid ($mu in {5,10,20} times 10^(-9)$;
$u_"eff" in {3 times 10^(-6), 10^(-5), 3 times 10^(-5)}$; $delta in
{0.05, 0.18, 0.5}$), at about half the refined
band's central value $0.011$. The distribution of $pi$ for species with
actual $N_c > 10^7$ concentrates below that band's upper edge, and not
one of the 113 such species lies above it (@fig_nc_pileup).

#figure(
  image("results/vgp500/v1/figs/fig16_nc_floor_pileup.png", width: 90%),
  caption: [Distribution of $pi$ among species with actual $N_c > 10^7$
  ($n = 113$ on the corrected backbone), against the theoretical ceiling
  band: none lies above it.],
) <fig_nc_pileup>

*An artifact screen protects every $pi$.* A windowed spectrum screen
runs over the whole survey: each species' genome is divided into 5 Mb
windows, and each window's transition fraction and mismatch density are
compared against the species' own low-density baseline. Real segregating
variation is transition-rich at a rate characteristic of the lineage (the
clean woodmouse control assembled by the identical pipeline runs at 60%;
some fish lineages legitimately run near 44%); collapsed retained
haplotigs and old paralog cross-pairings are transversion-heavy *and*
concentrated in high-density windows. The screen statistic is therefore the
within-species interaction — the transition-fraction drop from low- to
high-density windows — not any absolute threshold. 106 of 511 species fail
the interaction screen and receive a clean-core $pi$ estimated from their
spectrally clean windows only; the remaining 405 report the genome-wide
value. The screen is validated against published population values
wherever they exist: the corrected house mouse lands at $pi = 0.0083$,
the chimpanzee at $0.00177$ against a published $0.00176$, the bonobo at
$0.00096$ against $0.00100$, and the coelacanth at $0.00237$ against the
k-mer estimate $0.0023$. Species the earlier aggregate screen had cleared
— the Arabian camel, with an ordinary genome-wide $pi$ but 78% of its
mismatch mass in saturated windows — are caught by the interaction test.
On the corrected backbone the at-or-below-ceiling fraction rises from
94% to 95.9%, and the median survey $pi$ moves from 0.0067 to 0.0049:
contamination was inflating the apparent level of diversity, and its
correction makes the compression against census size sharper, not
weaker.

== The compression on actual census sizes

Derived effective sizes $N_e = pi slash (4 mu)$ under the scenario grid
span only $approx 1.6$ orders of magnitude while the compiled census sizes
span $approx 11.2$ (from $5 times 10^(1)$ to $9 times 10^(12)$); $N_e$ sits far below $N_c$ at every census size, with no
approach to the diagonal.

#figure(
  image("results/vgp500/v1/figs/fig15_ne_vs_nc.png", width: 90%),
  caption: [The Lewontin compression on actual census sizes: derived
  $N_e = pi slash (4 mu)$ ($mu = 10^(-8)$) vs compiled $N_c$. The dashed
  line is $N_e = N_c$.],
)

== Conversion intensity against an unbiased effective size

The model's own prediction here is a *scaling* prediction: where conversion
engages, GC-biased conversion intensity should rise with $N_e$. Testing it
requires an $N_e$ axis that conversion cannot bias. An $N_e$ built from
sites where gBGC acts is circular by construction, because conversion
suppresses heterozygosity exactly where conversion is strongest. We
therefore used heterozygosity at GC-conserving sites only,
$pi_"gc" = (n_"AT" + n_"CG") \/ n_"aligned"$, where $n_"aligned"$ counts
aligned bases, and set
$N_e = pi_"gc" \/ (4 mu_"gc")$ with the transversion rate $mu_"gc"$; a
constant placeholder ($mu = 10^(-8)$) enters as a log-scale offset and
cancels from every slope. This yields an unbiased $N_e$ scale for 510
species without a population-size trajectory. Intensity is the CpG-excluded
terminal-branch substitution asymmetry
$ "asym" = (n_"GCinc" - n_"GCdec") \/ (n_"GCinc" + n_"GCdec") $
from polarized divergence against a per-species outgroup (472 species),
where $"asym" = 0$ is the no-conversion-bias null. The two axes are not
confounded within clades: $rho(log N_e, "outgroup distance") = -0.11$
(mammalia, $p = 0.24$), $+0.02$ (aves, $p = 0.85$), $-0.14$
(actinopterygians, $p = 0.23$). This is a different endpoint from the Tier-3
GC3 composition test above: there the question is whether GC content tracks
a census-size proxy, here it is whether conversion intensity tracks an
unbiased $N_e$.

Class labels from the source tables split single clades — ray-finned fishes
arrive as Actinopterygii, Teleostei, Chondrostei, Holostei and
Actinopteri, reptiles as Reptilia, Squamata and Testudines — and with
unpooled labels a "clade" regression is fitted to a handful of tips while
the fish signal is diluted across four labels. We pooled before fitting
(fish = ray-finned + cartilaginous + jawless; reptilia = reptile labels;
mammalia, aves and amphibia kept): 423 species enter the analysis, and 49
are excluded for no class match or no divergence record (stated, not
silently dropped).

#figure(
  table(
    columns: (auto, auto, auto, auto, auto, auto, auto),
    align: center,
    table.header(
      [*clade*], [*n*], [*PGLS slope*], [*$p$*],
      [*top-1 contrast*], [*drop-5 $p$*], [*mu-free $p$*],
    ),
    [fish], [140], [$+0.075$], [0.0049], [17%], [0.047], [0.027],
    [mammalia], [110], [$+0.039$], [0.0024], [55%], [$3.2 times 10^(-5)$], [0.119],
    [aves], [117], [$+0.045$], [0.015], [25%], [0.013], [0.158],
    [amphibia], [19], [$+0.053$], [0.60], [25%], [0.68], [0.92],
    [reptilia], [37], [$+0.057$], [0.35], [47%], [0.78], [0.82],
  ),
  caption: [Within-clade phylogenetic regressions (PGLS) of conversion
  intensity on $log_(10) N_e$ from GC-conserving heterozygosity, on the
  official VGP Phase 1 tree; slopes are per decade of $N_e$. *top-1
  contrast* is the share of the squared signal carried by the single
  largest contrast; *drop-5 $p$* refits after removing the five
  highest-leverage points; *mu-free $p$* replaces
  $N_e = pi_"gc" \/ (4 mu)$ with the divergence-anchored proxy
  $R_"gc" = pi_"gc" \/ d_"gc"$ (fish $n = 128$ under this proxy), which
  removes the constant mutation rate from the axis.],
) <tab_intensity>

The interaction test settles what the per-clade $p$ values cannot. Fitting
$ "asym" \~ log_(10) N_e times "clade" $ gives $F(4,413) = 1.81$,
$p = 0.126$: no clade's slope differs from any other's. Comparing
*significance* across clades is therefore not meaningful, and a claim that
one clade is qualitatively different from another is not supported. The
association is modest in standardized terms as well: even the significant
clades shift by about $0.06$ (mammals) to $0.10$ (fishes) in asymmetry
across the $approx 1.5$ orders of $N_e$ actually sampled, against a median
asymmetry of $+0.019$ and a cross-species standard deviation of $0.075$ — a
signal at the edge of what this design resolves, not a clean law.

*The pooled relationship is null while the within-clade relationships are
positive and heterogeneous.* Across all 428 species with both quantities,
the pooled raw fit is $+0.008$ per decade ($p = 0.42$, @fig_gbgc_ne) — the
same signature as before the correction — and no single clade
pulls the pooled line. The per-clade estimates are: fishes PGLS $+0.075$
per decade ($p = 0.0049$; drop-5 $p = 0.047$), mammals $+0.039$
($p = 0.0024$; robust to dropping the five largest contrasts, $p = 3.2
 times 10^(-5)$), birds $+0.045$ ($p = 0.015$), with amphibians and
reptiles null. The clades differ significantly from one another
(interaction $p = 0.002$), so the honest statement is distributed and
heterogeneous: conversion intensity rises with unbiased $N_e$ in the
three well-sampled clades, at clade-specific rates, not as a single
uniform law. The robustness picture is clade-specific: in fishes the
signal is distributed across the phylogeny (largest contrast 17%),
survives dropping the five highest-leverage contrasts ($p = 0.047$), and
survives replacing the constant mutation rate with the divergence-anchored
proxy ($p = 0.027$). In mammals one contrast still carries 55% of the
squared signal, but the association now survives the drop-5 test
($p = 3.2 times 10^(-5)$) — the earlier leverage-fragility was in part an
artifact of contaminated $N_e$ estimates — while the mutation-free proxy
does not confirm it ($p = 0.12$). In birds the signal is distributed
(25%) and drop-5-robust, but also unconfirmed by the mutation-free proxy
($p = 0.16$). Mammal and bird associations are therefore constant-mu
results.

#figure(
  image("results/vgp500/v1/figs/fig20_ne_vs_gbgc.png", width: 100%),
  caption: [Conversion intensity against an unbiased $N_e$. Points are
  species under a single modality: terminal-branch GC-increasing minus
  GC-decreasing substitution asymmetry (CpG excluded) against $N_e$
  derived from GC-conserving heterozygosity. The pooled raw fit (black,
  95% interval) is *null*: $+0.008$ per decade, $p = 0.42$, $n = 428$; the
  dashed line is the no-bias null $"asym" = 0$. Colored lines are
  within-clade least-squares fits over each clade's observed range. Fishes
  (blue; the ray-finned species carrying both axes, $n = 128$), mammals
  (red) and birds (pink) all rise at clade-specific rates; the pooled
  fish PGLS quoted in the text, which also includes cartilaginous and
  jawless fishes, is $+0.075$ per decade $(p = 0.0049)$. The
  flat pooled line is what saturation predicts when most sampled species
  already sit at the ceiling, not a failure of the mechanism.],
) <fig_gbgc_ne>

*A null pooled scaling result is the expected signature of saturation.*
Read as a test of scaling, @fig_gbgc_ne is null: there is no relationship
across the vertebrate tree as a whole. Read as a test of a ceiling, that
flatness is what saturation produces. If most sampled species already sit
at or near the ceiling, differences among them cannot translate into
asymmetry differences, and the pooled slope has nothing to detect. The
result is therefore weak evidence *for* the ceiling, not evidence against
conversion, and the honest summary of this test is the one the whole body
of evidence gives: a level exists, the level is regime-structured, and the
gradient toward it is visible only where within-clade variation and
leverage allow it to be seen — robustly in fishes, suggestively in mammals,
not at all in birds.

== Within-genome recombination gradients

The conversion mechanism makes one prediction that survives every
between-species confound by construction: within a single genome, windows
that recombine more should carry a *lower* GC-class-changing share of
within-individual heterozygosity, because biased repair erases
GC-changing heterozygotes locally. We tested this in the three species for
which a recombination map could be joined to our assemblies: zebra finch
(_Taeniopygia guttata_; population LDhelmet maps), three-spined
stickleback (_Gasterosteus aculeatus_; a dense linkage map), and chicken
(_Gallus gallus_; pedigree linkage maps). Each map was lifted onto the same
assembly our windows are keyed on by whole-genome alignment (the
stickleback reference was verified to be the map's exact build), and the
statistic is the GC-changing to GC-conserving substitution ratio per 3 Mb
window, CpG-heavy windows excluded. All windowed statistics are computed on
the corrected one-to-one alignment backbone (SweepGA default filtering),
and every association is evaluated three ways: pooled, within-chromosome
centered, and centered with window GC content partialled out.

Two cautions turned out to matter as much as the test itself. First,
chromosome-level composition gradients run *opposite* to the local effect
and can cancel or invert it at the pooled scale. Second, the one-to-one
blocks carry on the order of 1--3 Mb of countable sequence per 3 Mb window,
so windows cannot shrink much below this scale without losing countable
substitutions — and a small genome then yields few windows per chromosome.

The results are heterogeneous, and we report them as such. The zebra finch
— the one species with a fine-scale population recombination map — shows
the predicted local signature, and it survives every control: pooled
$rho = -0.20$ ($p = 5.8 times 10^(-4)$), within-chromosome centered
$rho = -0.27$ ($p = 1.1 times 10^(-5)$; 252 windows over 17 chromosome-scale
contigs), and centered with window GC partialled out $rho = -0.25$
($p = 4.6 times 10^(-5)$). The stickleback's pooled association
($-0.175$, $p = 0.032$) does not survive within-chromosome centering
($-0.121$, $p = 0.145$) or the GC control — an apparent signal we
attribute to composition, having first over-estimated it on an earlier,
stricter alignment filter. The chicken is the demonstration of the caution:
its naive pooled association is strongly *positive* ($+0.30$,
$p = 5 times 10^(-8)$) and remains positive within chromosomes, but falls
exactly to zero under the GC control ($+0.04$, $p = 0.53$) — a pure
composition gradient masquerading as a recombination effect. The honest
summary is that the local conversion footprint is detectable where a
fine-scale population map exists and undetectable, or composition-
confounded, elsewhere in this design. We do not present it as a universal
signature — it is exactly the strength of evidence the reframed claim
requires. Conversion is a real, locally detectable force, not a mechanism
whose fingerprint appears wherever one looks.

== Reference anchors: yeast and insects live in different regimes

The ceiling is not a universal number: $2 mu slash (u delta)$ is built from
lineage-specific parameters, and the theory therefore predicts that taxa
with very different conversion or mutation regimes should sit in visibly
different places. We measured the yeast universe directly: 21 triploid
isolates from the 167-isolate / 235-haplotype panel, phased into three
haplotypes each and aligned pairwise with the identical one-to-one
pipeline. Within-individual $pi$ ranges from $2 times 10^(-4)$ to
$3.2 times 10^(-3)$ (median $1.4 times 10^(-3)$), with per-strain values
reproducible to within a few-fold across the three pairwise comparisons. In yeast, direct measurements place $u_"eff"
approx 10^(-2)$ per site per meiosis --- conversion touches ~1% of the
genome every meiosis --- so the gBGC ceiling collapses to $3.3 times 10^(-8) slash delta$
($approx 2 times 10^(-7)$ at $delta = 0.18$): negligible. Yeast diversity is predicted to be drift- and
admixture-dominated, and it is.

The dipteran anchor is sharper still. Drosophila mutation rates ($approx
2.8$--$5.5 times 10^(-9)$) against directly measured non-crossover
conversion rates ($approx 2.1 times 10^(-8)$ per site) leave selection
against weak alleles ineffective ($N_e u delta < 1$): gBGC never engages,
consistent with its published absence in _D. melanogaster_. Drosophilid
and culicid literature $pi$ values ($0.001$--$0.033$) sit where the
drift regime puts them, unconstrained by any ceiling. As a within-modality
check we aligned the primary and alternate haplotype assemblies of a
single _Anopheles coluzzii_ individual: $pi = 0.0128$, matching published
population estimates ($0.017$) for the same species.

#figure(
  image("results/vgp500/v1/figs/fig17_anchor_panel.png", width: 100%),
  caption: [The three-regime canvas, schematic. *Top left:* drosophilids
  (dark blue) have gBGC disengaged ($N_e u_"eff" delta < 1$). *Top right:*
  vertebrates (green) sit at the dashed ceiling line $2 mu \/ (u delta)
  approx 0.011$. *Bottom left:* yeast (magenta; drift- and
  admixture-dominated) is unconstrained by any ceiling. *Bottom right:*
  all anchors together — our yeast modality, drosophilid literature values,
  and our own _Anopheles coluzzii_ pri/alt pair. Each
  regime follows from cited, independently measured lineage parameters,
  not from fitting.],
)

The vertebrate ceiling is thus a prediction about a parameter regime, not a
universal constant --- and the taxa that live outside that regime land
where the theory says they should.

= Limits and open questions

The model's saturation flattens *W/S-site* diversity; genome-wide
flattening is partial:

- *W/S fraction.* Only sites that are (or recently were) W/S
  polymorphisms feel gBGC directly. A partial W/S fraction with an
  $N_e$-independent ceiling and a neutral remainder leaves a mix
  $pi = (1 - X) dot 4 N_e mu + X dot (2 mu \/ (u delta))$, which is flat
  only if $X = 1$ (Lean:
  #link("https://github.com/ekg/lewontin-paradox/blob/main/lean/src/LewontinParadox/GenomeMix.lean")[`GenomeMix.lean`]).
  The linked neutral reduction from gBGC at W/S sites broadens the effect.

- *Effective $u$.* The ceiling magnitude hinges on $u_"eff"$, uncertain by
  orders of magnitude and concentrated in hotspots.

- *Saturation vs. over-compression.* With the genome-wide $u$, $gamma$ is
  huge; the self-limitation and hotspot concentration are what keep the
  bite finite. The distribution of local $u$ sets the genome-wide average.

- *Comparables.* Whether gBGC's $N_e$-scaled saturation can be
  distinguished from, or combined with, weak genetic draft
  (#link("https://doi.org/10.1101/2023.07.19.549703")[Achaz & Schertzer 2023]) and reassessed linked
  selection (#link("https://doi.org/10.7554/eLife.67509")[Buffalo 2021]) is an open empirical
  question.

- *The scaling evidence is heterogeneous across clades.* The association
  between conversion intensity and unbiased $N_e$ is robust in fishes
  (top-1 contrast 17%, drop-5 $p = 0.047$, confirmed by the mutation-free
  proxy), positive but not confirmed by that proxy in mammals (top-1
  contrast 55%, though drop-5-robust) and birds, and null in amphibians
  and reptiles; the clades differ significantly (interaction $p = 0.002$),
  so the association is distributed rather than uniform. The class labels
  were pooled after the fact. The gradient is therefore a supported
  example, not a measured law; the level and the regime structure do not
  depend on it.

= The formalization

The argument is machine-checked in a 17-module Lean 4 library (depending
on Mathlib) at #link("https://github.com/ekg/lewontin-paradox/tree/main/lean/src/LewontinParadox")[`lean/src/LewontinParadox`].
It contains, with no `sorry`, the marginal-coalescent invariance and the
master refutation of the unbiased "homogenization" claim, the gBGC
strength and its $N_e$-linearity, the composition equilibrium, the
self-limiting saturation, the mutation–selection–drift crossover, the
asymmetric-mutation case showing that the ceiling is set by the GC → AT rate
alone, the linkage-based distinction between repeat and single-copy
diversity, the genome-mix flatness theorem, and the recombination-homology
feedback. The
single imported hypothesis is the Kingman mean $E[T_"MRCA"] = 2 N_e$;
everything else is proven. The build is reproducible from two committed lock
files (`lean-toolchain` for the Lean release, `lake-manifest.json` for the
exact Mathlib commit) and is enforced rather than asserted: CI runs the same
guards and build on every push, rejecting any `sorry`, `admit`, or `axiom`
declaration.

```sh
cd lean && ./ci.sh
```

= Methods

== Tier 1: compiled-data fits. We extend the regression framework of Buffalo
(2021) on the combined dataset of 172 metazoan taxa (census sizes $N_c$
estimated from body mass and range; $pi$ from Leffler et al. 2012,
Corbett-Detig et al. 2015, Romiguier et al. 2014): a single log-log power
law, a saturating two-segment model, and a Michaelis--Menten form, compared
by AIC; class-fixed slopes and bootstrap CIs as in the source. The
recombination-residual sign test partials out $N_c$ before testing the gBGC
direction. Data and fitting code: #link("https://github.com/livingcodeslab/lewontin-paradox/blob/main/analysis/extend_buffalo.py")[analysis/extend\_buffalo.py].

== Tier 3: composition and gated diversity. NCBI assembly discovery, staged
freezing, and checksum-validated composition computation follow the tier3c
pipeline (fail-closed stage runner; atomic markers; 135 assemblies, 90 with
native GC3). Class-fixed OLS slopes with bootstrap CIs; the pre-declared
concavity diagnostic is reported as it came out (convex). Coding-panel
diversity (Tier 3A) and the population-level check (Tier 3B) run through
the same fail-closed runner with per-stage digests; headline numbers are
independently recomputed at $10^(-12)$ tolerance. All artifacts:
#link("https://github.com/livingcodeslab/lewontin-paradox/tree/main/results/tier3")[results/tier3].

== VGP-500: within-individual diversity from phased assemblies. For each
species we take the two haploid (primary/alternate) assemblies of the same
individual and the precomputed whole-genome alignments
(#link("https://genomeark.org")[GenomeArk] pri/alt wave; dv/cg
PAFs), one file per direction. Each direction is reduced to a maximal
one-to-one syntenic backbone by SweepGA's plane-sweep filter
(#link("https://github.com/ekg/sweepga")[commit 018e4ce]; default
log-length-ANI scoring, 0.95 overlap tolerance, block chaining enabled,
`--num-mappings 1:1`), and the retained cg CIGARs
are censused for matches, mismatches, and indels, and $pi$ is computed on
target-consuming columns. Runs of $>= 20$ consecutive mismatches are
masked from both numerator and denominator (counted, never silent); the
masked from both numerator and denominator (counted, never silent); the
median retained base coverage of each assembly is 69.7%. As a screen
independent of that mask, every species is windowed at 5 Mb and tested
for retained-haplotig collapse by the *interaction* of window transition
fraction with window mismatch density: collapsed haplotigs and old
paralog cross-pairings are transversion-heavy specifically in
high-density windows, while lineage-specific spectrum differences are
flat across densities. Species failing the screen (106 of 511) are
assigned a clean-core $pi$ from their spectrally clean windows before any
cross-species analysis; the screen is calibrated against published
population values (chimpanzee $0.00177$ vs published $0.00176$; bonobo
$0.00096$ vs $0.00100$; coelacanth $0.00237$ vs the k-mer estimate
$0.0023$; house mouse $0.0083$). Both directions
are processed and averaged; the per-pair forward/reverse discrepancy
(median 3.5%) is reported as QC. Triage removes non-heterozygosity
comparisons and sets aside segmental-duplication-screen candidates,
biosample-unconfirmed pairs, and direction-inconsistent pairs to a
sensitivity set. Pipeline:
#link("https://github.com/livingcodeslab/lewontin-paradox/blob/main/analysis/vgp500_pi.py")[analysis/vgp500\_pi.py];
all per-pair artifacts carry SHA-256 provenance.

== Census sizes. Actual $N_c$ values are compiled from global abundance
models (birds: Callaghan et al. 2021; land mammals: Greenspoon et al.
2023), stock-assessment total biomass (RAM Legacy v4.63) converted to
individuals by adult body mass, and species-specific literature totals
extracted from IUCN assessment text; sub-global values are excluded from
the axis and retained separately. Body mass comes from Myhrvold et al.
(2015), FishBase, GBIF, and targeted literature. Every value carries its
source; derived conversions are flagged. Compilation and merges:
#link("https://github.com/livingcodeslab/lewontin-paradox/tree/main/results/vgp500/v1")[results/vgp500/v1].

== Phylogenetic correction. The primary phylogeny is the official VGP
Phase 1 species tree (ROADIES v1.1.16b from the
#link("https://github.com/VGP/vgp-trees")[VGP/vgp-trees] repository:
123,141 gene trees sampled by ROADIES deep mode over the Phase 1 data
freeze, reconciled by a constrained ASTRAL-Pro3 search; 581 tips,
branch lengths in expected substitutions per site), matching 512 of our
514 species after synonym reconciliation (99.8%; the name map ships with
the results). Independent contrasts use these branch lengths directly ---
substitution-unit lengths are the natural scale for normalizing
contrasts in $pi$, itself a substitution-scale quantity; regressions
through contrasts are forced through the origin. As a sensitivity check
we repeat every regression on dated class-level trees (mammals: Upham et
al. 2019; birds: McTavish et al. 2025; ray-finned fishes: Rabosky et
al. 2018) pruned to the primary set with binomial name reconciliation.
Scripts and results:
#link("https://github.com/livingcodeslab/lewontin-paradox/tree/main/results/vgp500/v1/pgls")[results/vgp500/v1/pgls].

== Conversion intensity and unbiased effective size. $N_e$ is estimated from
heterozygosity at GC-conserving sites only,
$N_e = pi_"gc" \/ (4 mu_"gc")$, with $mu_"gc" = 10^(-8)$ a constant
placeholder that cancels from every log-scale slope. A per-window PSMC
variant was attempted on the same sites and abandoned: over half of 5 Mb
windows failed to converge and per-window estimates within one species
spanned four orders of magnitude, because GC-conserving sites carry too
little polymorphism for the coalescent HMM to resolve window by window;
the closed-form estimator needs only a scale and is used instead. Intensity
is the CpG-excluded terminal-branch substitution asymmetry from polarized
divergence against a per-species outgroup. Class labels are pooled before
fitting (ray-finned, cartilaginous and jawless fishes to *fish*; Reptilia,
Squamata and Testudines to *reptilia*; mammalia, aves and amphibia kept).
Within-clade OLS and PGLS fits use the official VGP Phase 1 tree; the
leverage check refits after removing the five highest-leverage points and
reports the share of squared signal carried by the largest single contrast;
the mutation-free sensitivity replaces $N_e$ with
$R_"gc" = pi_"gc" \/ d_"gc"$; the clade interaction is a single
$ "asym" \~ log_(10) N_e times "clade" $ F-test. Inputs and results:
#link("https://github.com/livingcodeslab/lewontin-paradox/blob/main/results/vgp500/v1/ne_gccons.tsv")[results/vgp500/v1/ne_gccons.tsv],
#link("https://github.com/livingcodeslab/lewontin-paradox/blob/main/results/vgp500/v1/divergence_v2.tsv")[results/vgp500/v1/divergence_v2.tsv];
figure script:
#link("https://github.com/livingcodeslab/lewontin-paradox/blob/main/analysis/fig20_ne_vs_gbgc.R")[analysis/fig20_ne_vs_gbgc.R].

== Yeast and dipteran anchors. The 235-genome yeast panel's phased
haplotype sequences are extracted per sample and aligned pairwise with the
identical pipeline (21 triploid isolates, three pairwise comparisons
each). The _Anopheles coluzzii_ primary/alternate pair was downloaded from
ENA/NCBI and processed identically. Dipteran literature $pi$ and
per-lineage ceiling parameters ($mu$, conversion rates, gBGC bias) are
compiled with per-value citations. All anchor artifacts:
#link("https://github.com/livingcodeslab/lewontin-paradox/tree/main/results/vgp500/v1")[results/vgp500/v1].

= Funding, acknowledgments, contributions

E.G. is funded by NSF PPoSS Award #2118709, NIH R01HG013618,
U01HG013760, U01DA057530, U41HG010972, and R01HG013017; computational
resources were supported by the UTHSC Center for Integrative and
Translational Genomics. We thank the Vertebrate Genomes Project and the
G10K consortium for producing the assemblies and the alignment resource
surveyed here. S.C. developed the census-size compilation; F.S.
contributed the segmental-duplication exclusion methodology; E.G.
developed the theory, the formalization, the measurement pipeline, and
the analyses.

= References

#text(size: 9pt)[
  - Achaz G, Schertzer E (2023). Weak genetic draft and Lewontin's paradox. _bioRxiv_ 2023.07.19.549703. \
  - Corbett-Detig R et al. (2015). Natural selection constrains neutral diversity across a wide range of species. _PLOS Biol_ 13: e1002112. \
  - Ahuja JS et al. (2021). Repeated strand invasion and extensive branch migration are hallmarks of meiotic recombination. _Mol Cell_ 81: 4258. \
  - Buffalo V (2021). Quantifying the relationship between genetic diversity and population size suggests natural selection cannot explain Lewontin's Paradox. _eLife_ 10: e67509. \
  - Leffler EM et al. (2012). Revisiting an old riddle: what determines intraspecific variation? _PLOS Biology_ 10: e1001388. \
  - Romiguier J et al. (2014). Comparative population genomics in animals uncovers the determinants of genetic diversity. _Nature_ 515: 261--263. \
  - Galtier N et al. (2018). Codon usage bias in animals: disentangling the effects of natural selection, effective population size, and GC-biased gene conversion. _Mol Biol Evol_ 35: 1092. \
  - Singhal S, Leffler EM et al. (2015). Stable recombination hotspots in birds. _Science_ 350: 928–932. \
  - Kivikoski M, Rastas P, Peichel CL et al. (2022). Predicting recombination frequency from map distance. _Heredity_ 129: 227–238. \
  - Elferink MG, van As P, Veenendaal T, Crooijmans RP, Groenen MAM (2010). Regional differences in recombination hotspots between two chicken populations. _BMC Genet_ 11: 11. \
  - Peichel CL, Sullivan ST, Liachko I, White MA (2017). Improvement of the threespine stickleback genome using a Hi-C-based proximity-guided assembly. _J Hered_ 108: 693–700. \
  - Lewontin RC (1974). _The Genetic Basis of Evolutionary Change._ Columbia Univ. Press. \
  - Wiuf C, Hein J (2000). The coalescent with gene conversion. _Genetics_ 155: 451–462. \
  - Callaghan CT, Nakagawa S, Cornwell WK (2021). Global abundance estimates for 9,700 bird species. _PNAS_ 118: e2023170118. \
  - Greenspoon L, Krieger E, Sender R et al. (2023). The global biomass of wild mammals. _PNAS_ 120: e2204892120. \
  - Ricard D, Minto C, Jensen OP, Baum JK (2012--2023). RAM Legacy Stock Assessment Database v4.63. _Zenodo_ 10357891. \
  - Yang ZJ et al. (2026). Dynamics of daily vertical migration in mesopelagic fish communities across the Southern Ocean. _Proc. R. Soc. B_ 293: 20252264. \
  - Formenti G et al. (2026). The Vertebrate Genomes Project Phase I: a global reference genome resource. _bioRxiv_ 2026.06.24.732306. \
  - VGP (2025). vgp-trees: trees related to VGP (ROADIES v1.1.16b). #link("https://github.com/VGP/vgp-trees")[github.com/VGP/vgp-trees]. \
  - Upham NS, Esselstyn JA, Jetz W (2019). Inferring the mammal tree: species-level sets of phylogenies for questions in ecology, evolution, and conservation. _PLOS Biology_ 17: e3000494. \
  - McTavish EJ et al. (2025). A complete and dynamic tree of birds. _PNAS_ 122: e2409658122. \
  - Rabosky DL et al. (2018). An inverse clade-age--richness effect suffices to slow the diversification of ray-finned fishes. _Nat. Ecol. Evol._ 2: 1312. \
  - Cole F, Jasin M, Keeney S (2012). Preaching about the converted. _DNA Repair_ 11: 617. \
  - Halldorsson BV et al. (2016). The rate of meiotic gene conversion varies by sex and age. _Nat Genet_ 48: 1377--1384. \
  - Williams AL et al. (2015). Non-crossover gene conversions show strong GC bias and unexpected clustering in humans. _eLife_ 4: e04637. \
  - Narasimhan VM et al. (2017). Estimating the human mutation rate from autozygous segments reveals population differences in human mutational processes. _Nat Commun_ 8: 303. \
  - Boman J, Mugal CF, Backström N (2021). The effects of GC-biased gene conversion on patterns of genetic diversity among and across butterfly genomes. _Genome Biol Evol_ 13: evab064. \
  - Browning SR, Browning BL (2025). Estimating gene conversion rates from population data using multi-individual identity by descent. _Am J Hum Genet_. \
]
