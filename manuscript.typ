// Lewontin's Plateau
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
    Lewontin's Plateau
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
  *Abstract.* Lewontin's paradox may be a pattern rather than a paradox. In a uniform survey of within-individual heterozygosity from 527 phased assembly pairs spanning 515 species, diversity rises toward an upper edge at the low-census end, and that edge is approximately flat above $N_c approx 10^4$. We call this upper limit *Lewontin's Plateau*. Neutral theory with always-on GC-biased gene conversion supplies a candidate explanation for it: at GC-changing sites, mutation--selection--drift balance caps heterozygosity at $pi_(W/S)^max = mu_(S arrow W) \/ (u delta)$, an $N_e$-independent ceiling. Forces that suppress diversity -- linked selection, demography, structure, census error -- move species below the gBGC ceiling in the single-site account; they do not set the theoretical ceiling. That ceiling falls at the 90th percentile of observed GC-changing diversity -- nine species in ten below it, one in ten above, and the exceedances concentrated at high census, exactly the approach from below the model predicts. Whether the ceiling also governs total $pi$ is part of the open question. But the GC-changing stratum does not saturate in the bulk, so the single-site mechanism does not account for the compression of typical diversity in the sampled range. Repair biases a mismatch, but inheritance transmits a tract; biased conversion can therefore affect neighboring GC-conserving variation as well. How far that coupling extends, and whether it accounts for the height of the plateau, is the question the survey leaves open.
]

#text(size: 9pt, fill: luma(90))[Keywords: Lewontin's paradox of variation; nucleotide diversity; GC-biased gene conversion; effective population size; census size; vertebrate genomes; population genomics]

= Introduction

Lewontin's paradox -- census sizes spanning roughly seven orders of
magnitude while neutral diversity spans about two -- may be a pattern
rather than a paradox (#link("https://archive.org/details/geneticbasisofev00lewo")[Lewontin 1974],
_The Genetic Basis of Evolutionary Change_). In a uniform
survey of phased assembly pairs, diversity rises toward an upper edge at
the low-$N_c$ end, and that edge is approximately flat above
$N_c approx 10^4$ (@fig_pi_vs_nc). A plains spadefoot toad
with an estimated census of $5.5 times 10^5$ has core heterozygosity
$0.0164$; an Antarctic lanternfish with an estimated census of
$8.8 times 10^(12)$ has $0.0150$. These are not typical values -- they
are among the highest in the survey -- and they sit at opposite ends of
the census axis. The empirical object is therefore a rise to an upper
edge, not a featureless narrow range.

#figure(
  image("results/vgp500/v1/figs/fig13_pi_vs_real_nc.png", width: 100%),
  caption: [The empirical pattern that motivates the paper. Core
  heterozygosity against actual census size for the VGP-500 survey.
  Typical diversity rises with census size, but per-bin maxima above
  $N_c approx 10^4$ are approximately flat; the limit $L = 0.0165$ is
  the census-bearing sample maximum plus a margin. _Spea bombifrons_
  (0.0164 at $N_c = 5.5 times 10^5$) and _Electrona antarctica_ (0.0150
  at $N_c = 8.8 times 10^(12)$) show that the upper edge is not a
  clade-specific or low-census artifact. _Panel B:_ the two strata at
  the frontier; both are elevated, and the GC-changing stratum does not
  saturate in the bulk. The plateau is an upper edge, not the average.],
) <fig_pi_vs_nc>

Across the vertebrates we surveyed, heterozygosity rises with census
size, yet its observed upper edge changes little. We call this upper
limit *Lewontin's Plateau*.

What sets the plateau? Neutral theory with always-on GC-biased gene
conversion supplies a candidate. At a weak/strong (W/S) site, biased
repair makes conversion selection-like, with genic coefficient
$s = 2 u delta$; mutation--selection--drift balance gives
$pi_(W/S) approx 4 N_e mu$ when $4 N_e u delta << 1$ and
$pi_(W/S) approx mu_(S arrow W) \/ (u delta)$ when
$4 N_e u delta >> 1$, with crossover $N_e approx 1 \/ (4 u delta)$.
The strong-regime ceiling is $N_e$-independent. We call it the *gBGC
ceiling*: a bound on diversity at directly affected sites, not a claim
that typical diversity is flat.

#figure(
  image("results/vgp500/v1/figs/fig_theory_ceiling.png", width: 100%),
  caption: [The formalism, visualized. _Panel A_ shows the crossover
  family: $pi_(W/S)$ (log-log) against $N_e$ for a grid of $u delta$
  values, using the smooth form $H(N_e) = 4 N_e mu \/ (1 + 4 N_e u delta)$
  — neutral slope-1 rise below the crossover $N_e approx 1 \/ (4 u delta)$,
  flattening to the W/S ceiling $mu \/ (u delta)$ above it. _Panel B_
  shows the discriminating prediction at the single-site scale: through
  the crossover, the GC-changing component saturates at $X dot mu \/ (u delta)$ while the
  GC-conserving component keeps its $4 N_e mu$ scaling — the strata
  decouple. _Panel C_ shows the W/S ceiling $mu \/ (u delta)$ as a
  function of $delta$ over the full measured ranges ($u$ 7.0--8.75
  $times 10^(-6)$ per bp per generation, $delta$ 0.08--0.28), spanning
  $[0.004, 0.018]$ at $mu = 10^(-8)$, with the observed high-$N_c$
  pile median (0.0056) marked; the central W/S ceiling is 0.0071
  (total-$pi$ equivalent $approx 0.0093$ at $f_(c h) approx 0.76$).
  _Panel D_ is the tract-level
  reading, as a 2x2: two short pairs side by side, each two haplotypes
  times two sites in one conversion tract. Site 1 is always the G/A W/S
  mismatch; biased repair always favors the G-bearing (top) haplotype's
  tract. At site 2 (the GC-conserving neighbor), the left pair carries C
  on the top haplotype -- C rides with it; the right pair carries G -- G
  rides with it. Same repair bias at the W/S site, different conserving
  allele riding: transmission at the neighboring site is coupled to the
  biased resolution, not biased itself (Lesecque et al. 2013; Liu et al.
  2017).],
) <fig_theory>

Everything that suppresses diversity then has a defined place. Linked
selection, weak genetic draft, demography, structure, and census error
move species *below* the plateau; within the single-site model they do
not set its height, and whether one of them owns the empirical edge is
a separate question
(#link("https://doi.org/10.7554/eLife.67509")[Buffalo 2021];
#link("https://doi.org/10.1101/2023.07.19.549703")[Achaz & Schertzer 2023];
Charlesworth & Jensen 2022). Two distinctions keep the claim honest.
First, the ceiling applies to GC-changing sites; total diversity also
includes GC-conserving sites, so the empirical upper edge is the sum of
a W/S ceiling and whatever caps the other stratum. Second, repair biases
a mismatch but inheritance transmits a tract. In a conversion tract
carrying two mismatches, the allele transmitted at the second site rides
with whichever homolog repair favors at the first, regardless of the
second site's GC class; reversing the phase reverses the rider
(@fig_theory, panel D). A GC-specific molecular bias can therefore have
genealogical consequences in both classes (Lesecque et al. 2013; Liu et
al. 2017). How far that coupling extends, and whether it accounts for
the height of the plateau, is the open question.

The next sections derive the ceiling and its magnitude at the
single-site scale, confront it with compiled data and the VGP-500
survey -- separating the upper edge from the bulk and testing the
single-site prediction -- and machine-check the algebra. The empirical
upper edge is real. Whether gBGC sets its height, alone or through
tract-coupled inheritance, is what the paper asks.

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

Conversion therefore changes the *gamete*, not the *population* allele
frequency: a copying event across a heterozygous site reshuffles which
copy lands in which gamete, and the binomial sampling of gametes
re-averages it away in the next generation. The diversity ceiling derived
below cannot come from conversion alone—it exists only because the
repair bias $delta > 0$ breaks this neutrality. The bias also breaks the
neutrality of the reshuffling itself: within a conversion tract, the
genealogy of a GC-conserving site is coupled to the direction repair
takes at a nearby GC-changing mismatch -- the marginal genealogy at a
single site remains Kingman under unbiased conversion, but the joint
genealogies within tracts are biased, with consequences for both
classes' diversity that the single-site calculation leaves out (the
stratified test, section 8). (Lean:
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

$ s_"eff" = 2 u dot delta, quad gamma = 8 N_e u delta, $

where $u = c dot L$ is the per-site conversion-coverage rate (the
probability a site lies in a conversion tract per generation). This is
*linear in* $N_e$—selection-like—so gBGC compresses the large-$N_e$
end of the diversity–size relationship (the right direction for the
paradox), in contrast to classic background selection, which for strong
deleterious selection is $N_e$-*independent* and thus does not compress
the *scaling* (#link("https://doi.org/10.1371/journal.pbio.1002112")[Corbett-Detig et al. 2015]). (Lean:
#link("https://github.com/ekg/lewontin-paradox/blob/main/lean/src/LewontinParadox/GBGC.lean")[`GBGC.lean`].)

A naive estimate with the *genome-wide* $u approx 1.8 times 10^(-3)$ and
$delta approx 0.18$ gives enormous $gamma$ in every species (e.g. $gamma
approx 26$ in humans, $approx 2.6 times 10^3$ in _Drosophila_), which
would crush $pi$ far below observation. That this does not occur is the
self-limitation of gBGC: its rate is proportional to the W/S heterozygosity
$2 f (1-f)$ and vanishes at fixation—gBGC "wins" by depleting AT, at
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
requires near-identity—mismatches impede it and trigger heteroduplex
rejection—so conversion only occurs between near-identical sequences,
and conversion *makes* sequences more identical: a positive feedback
(homology enables conversion, conversion maintains homology). Because
recombination is essential, selection maintains the homology that
conversion maintains, keeping the genome in a "recombino-genic" state
and, with it, the GC-biased repair machinery ($delta > 0$) and high
conversion rates ($u$). This is a hypothesis for why the parameters
that make the saturation bite are maintained, not a separate
diversity-reducing force -- and it is now testable: Clessin et al.
(2025) derive the same normalization ($B = 4 N_b$ for a net excess
$b$) and find weak stabilizing selection on gBGC around a positive value
set by mutational bias and selective constraints, predicting a
negative $b$--$N_e$ correlation (Clément et al. 2017; Galtier et al.
2018). Their result complicates a clade-uniform $u delta$ and a
load-minimizing maintenance story; Ahuja et al. (2021) supports
homology-dependent crossover resolution, not selection for GC bias
specifically. (Lean:
#link("https://github.com/ekg/lewontin-paradox/blob/main/lean/src/LewontinParadox/RecombinationHomology.lean")[`RecombinationHomology.lean`].)

= Mutation–selection–drift balance at W/S sites: the saturation

With $delta > 0$ always, gBGC acts as genic selection *against* the AT
allele at every W/S site, with $s = 2 u delta$. In a finite population this
is the textbook mutation–selection–drift balance, with two regimes:

$ "weak gBGC" (4 N_e u delta << 1): quad pi_"W\/S" approx 4 N_e mu quad ("neutral, " N_e "-scaled"); \
 "strong gBGC" (4 N_e u delta >> 1): quad pi_"W\/S" approx mu \/ (u delta) quad (N_e "-independent, saturated"). $

The crossover is at $N_e approx 1 \/ (4 u delta)$. In the strong regime
the AT allele is held at the mutation–selection balance frequency $q^* =
mu \/ s = mu \/ (2 u delta)$, so the heterozygosity $2 q^* (1 - q^*) approx
mu \/ (u delta)$. This saturation is
$N_e$-independent and is always on (since $delta > 0$); for $N_e$ past the
crossover it pins W/S diversity at the ceiling, below the neutral
expectation. Below the crossover, the ceiling is not in effect. In the drift
regime, conversion is disengaged, so $pi$ can sit well below $pi_"ceiling"$.
As census size grows, a species crosses into the conversion regime, and
its $pi$ rises to the ceiling—the level at which conversion then holds it.
The rise is the transition between regimes, not an approach to a limit.

Because mutation is not symmetric, the rate that enters the balance is
specifically the one that *creates* the disfavoured allele. Writing
$mu_(S arrow W)$ for the GC → AT rate and $mu_(W arrow S)$ for AT → GC,
the equilibrium frequency of the disfavoured W allele is
$q^*_W = mu_(S arrow W) \/ (2 u delta)$, so
$ pi_"ceiling" = mu_(S arrow W) \/ (u delta). $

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
site. Charlesworth & Jensen (2022) raise a sharper objection: gBGC
cannot constrain *total* diversity below ~0.4--0.5, because
GC-conserving transversions remain. That is correct for complete W/S
suppression; our ceiling is the finite-$u delta$ mutation--selection--drift
balance. The total-$pi$ frontier is an empirical sum of per-stratum
maxima -- a decomposition we examine, not a demonstrated mechanism
(the tract-coupled reading); the quantitative division of labor between
the cap and the compressor is the open question. (Lean:
#link("https://github.com/ekg/lewontin-paradox/blob/main/lean/src/LewontinParadox/AsymmetricMutation.lean")[`AsymmetricMutation.lean`]
proves the symmetric model is a special case (`dAT_asym_eq_dAT`), that above
the level the AT frequency is always falling (`above_level_decreasing`), and
hence that heterozygosity is bounded by $mu_(S arrow W) \/ (u delta)$
(`heterozygosity_le_ceiling`); see also
#link("https://github.com/ekg/lewontin-paradox/blob/main/lean/src/LewontinParadox/MutationSelectionDrift.lean")[`MutationSelectionDrift.lean`],
#link("https://github.com/ekg/lewontin-paradox/blob/main/lean/src/LewontinParadox/Composition.lean")[`Composition.lean`].)

= Magnitude and the effective conversion rate

For the ceiling to address the paradox, it must lie at the observed
diversity magnitude in large-$N_e$ species. Three of the four parameters
in $mu_(S arrow W) \/ (u delta)$ are now measured directly rather than
assumed. Genome-wide non-crossover conversion rates are
$7.0 times 10^(-6)$ per base pair per generation from 3,176 SNP conversion
tracts (Halldorsson et al. 2016) and $8.75 times 10^(-6)$ from autozygous
segments in 3,222 individuals (Narasimhan et al. 2017). The per-conversion
GC bias is measured as a 67.6–68% transmission rate of the GC allele
(Williams et al. 2015, 95% CI 58–78%; Halldorsson et al. 2016), i.e.
$delta = 0.176$–$0.18$. With a GC → AT mutation rate of
$approx 0.6 times (1.2$–$1.45) times 10^(-8)$ per site per generation,

For all cap and inversion arithmetic below I use $mu_(S arrow W) =
10^(-8)$ (the scale of the cap-implied inversion); the
measured-rate alternative is part of the budget item below. The
midpoints of the cited conversion and bias ranges give $u delta approx
7.875 times 10^(-6) times 0.178 approx 1.40 times 10^(-6)$, so

$ mu_(S arrow W) \/ (u delta) approx 0.0071 quad [0.004, 0.018], $

where the bracket spans the full measured parameter ranges ($u$
7.0--8.75 $times 10^(-6)$; $delta$ 0.08--0.28 from the 58--78%
transmission CI at the same $mu$). The pre-declared scenario-grid band
$[0.0007, 0.27]$ is retained as the sensitivity test. The observed
high-$N_c$ pile is *total* $pi$, not W/S-stratum: with the GC-changing
fraction $f_(c h) approx 0.76$, the total-$pi$ equivalent of the
central W/S ceiling is $approx 0.0071 \/ 0.76 approx 0.0093$, and the
pile (median $pi approx 0.0049$) sits below it -- consistent with the
bound, not evidence of agreement at the two-significant-digit level.

The core cap implies $u delta = mu_(S arrow W) \/ "cap"_(c h) approx 7.9
times 10^(-7)$ at the same $mu$ -- a factor $approx 1.78$ *below* the
measured central $1.40 times 10^(-6)$. The W/S cap $0.0127$ compares
directly against the full W/S interval $[0.004, 0.018]$ and sits inside
it; converting that interval to total $pi$ by $f_(c h) approx 0.76$
gives $[0.0053, 0.0237]$ (central equivalent $0.0093$): the total cap
(0.0165) sits inside, and the pile sits just below it. The
point-central agreement is gone; full-range consistency is the claim,
and the remaining budget is explicit. The direction of one candidate
must be stated correctly: underestimating $u$ (silent conversions leave
no molecular footprint) lowers the true ceiling further and therefore
*worsens* the central gap; the bias cannot run downward to rescue the
agreement. The calibration factor is estimable from the 19-species
published-$pi$ concordance subset ($approx 1.4$ wild-only on the
strata-bearing set; median 1.33; 10/16 within 0.7--1.5×; full-set median
1.37), and dividing the cap by that factor brings it to $0.0127 \/
1.33 approx 0.0096$ -- $1.35 times$ the corrected central $0.0071$: the
discrepancy reduced from $approx 1.78 times$ to $approx 1.35 times$,
not a point agreement. But no frontier species has a published
population estimate, so the frontier height itself is uncalibrated by
direct comparison -- the factor enters the budget with that limitation,
not as a correction. The remainder is the $mu$ definition (W/S-stratum
versus genome-wide, including the $0.6 times (1.2$--$1.45) times
10^(-8)$ GC → AT estimate), CpG inflation of the measured $pi_(c h)$
($approx 10$--$26%$ on the CpG-free sensitivity), species-varying $u$
and $delta$ (Clessin et al. 2025), and -- the open compressor -- the
class-blind forces owning the cap. Quantifying $u$ across the genome
(e.g., UK Biobank local-heterozygosity versus detected-tract-rate
regressions, or the multi-individual IBD inference of Browning &
Browning 2025) remains the key remaining empirical input.

The implied crossover $N_e^* approx 1 \/ (4 u delta) approx 1.8 times
10^(5)$ from the measured central parameters (cap-implied $N_e^* approx
"cap"_(c h) \/ (4 mu) approx 3.2 times 10^(5)$) sits above most of the
sampled derived-$N_e$ range -- yet cap-touchers exist at
derived $N_e$ far below it: Mantella's derived $N_e approx 8 times
10^(4)$ is four times below the cap-implied crossover, yet it sits at the
cap. Either the true coalescent $N_e$ of cap-touchers is much higher than
the GC-conserving-derived value, or the cap's owner is the class-blind
compressor, coinciding in magnitude with $mu_(S arrow W) \/ (u delta)$.
(Lean:
#link("https://github.com/ekg/lewontin-paradox/blob/main/lean/src/LewontinParadox/ObservableFraction.lean")[`ObservableFraction.lean`],
#link("https://github.com/ekg/lewontin-paradox/blob/main/lean/src/LewontinParadox/Bounds.lean")[`Bounds.lean`].)

== Where the ceiling falls in the observed distribution

A ceiling is an upper envelope, so the quantity to compare it against is
not the median of the survey but its upper tail. The measured-parameter
W/S ceiling at $mu_(S arrow W) = 10^(-8)$ is $mu \/ (u delta) = 0.0071$
(central), with the measured ranges spanning $[0.004, 0.018]$. In the
observed distribution of $pi_(c h)$ that value sits at the *90th
percentile* -- 89.7% of species lie below it when each is weighted by
$log_(10) N_c$, 91.8% unweighted, so the statement does not depend on a
weighting choice (Fig. 3B).

The 8.4% of species above it are not scattered at random: they are the
high-census ones. The fraction exceeding the central ceiling rises
monotonically with the census tier, from 8.6% at $N_c >= 10^4$ to 9.7%
at $>= 10^5$, 11.2% at $>= 10^6$, 15.6% at $>= 10^7$ and 24.4% at
$>= 10^8$ (Fig. 3C); the median census of species above the ceiling is
$6.3 times 10^7$ against $2.0 times 10^6$ for those below. That is the
approach-from-below signature the model predicts: as effective size
grows, diversity rises toward the ceiling and species begin to crowd
against it. Almost nothing passes *above* the envelope itself: species
exceeding $0.0121$ number two of 275 (0.6--2.4% depending on tier),
and the survey maximum is $0.0127$.

This also resolves the apparent height discrepancy. Comparing the
predicted ceiling with the survey median compares a bound against a
typical value, and the two differ by construction; comparing it with
the upper tail, the measured-parameter prediction and the data agree
closely. The remaining question is not why the median sits below the
ceiling -- the suppressors in the Discussion explain that -- but what
sets the envelope's exact height, which the one-sided fit below and the
height budget in the Discussion address.

#figure(
  image("results/vgp500/v1/figs/fig_ceiling_percentile.png", width: 100%),
  caption: [Where the theory-predicted ceiling falls in the observed
  distribution of the W/S stratum. _Panel A:_ core $pi_(c h)$ against
  actual $N_c$ for all 275 species with strata and census. The dashed
  line is the measured-parameter central ceiling $mu \/ (u delta) =
  0.0071$ at $mu_(S arrow W) = 10^(-8)$; the teal band is the measured
  range $[0.004, 0.018]$; the dotted line is the observed envelope
  $0.0121$. Species above the central ceiling (red, 23 of 275) sit at
  the high-census end. _Panel B:_ cumulative distribution of
  $pi_(c h)$, unweighted and weighted by $log_(10) N_c$; the central
  ceiling falls at the 90th percentile (89.7% weighted, 91.8%
  unweighted) and the envelope at the 99.5th. _Panel C:_ the fraction
  of species above the central ceiling rises monotonically with the
  census tier, from 8.6% at $N_c >= 10^4$ to 24.4% at $>= 10^8$ --
  the approach-from-below signature. Computed by
  `analysis/ceiling_percentile.py`;
  `results/vgp500/v1/swdef_audit/ceiling_percentile.tsv`.],
) <fig_ceiling_pct>

== The census-axis fit and its substitution

The neutral-plus-gBGC expectation reaches the census axis only through
the substitution $N_e := N_c$ (Methods). Fitting it as a one-sided
envelope makes the limits of that substitution explicit: 33 species
(20 screened) have $pi_(c h) > 4 N_c mu$, so no positive $u delta$ puts
every species below the curve, and their current censuses are small
while their long-term effective sizes are not. In the high-census
regime ($N_c >= 10^7$; 82 screened species, 109 overall) the tight
envelope is $u delta = 8.23 times 10^(-7)$, with W/S ceiling $0.01215$
and total-$pi$ equivalent $0.0160$ at $f_(c h) = 0.76$, binding on
_Peromyscus maniculatus_ and with every point in the regime on or below
it. That value is consistent with the cap-implied $u delta = 7.9 times
10^(-7)$ and sits $approx 1.7$ times above the measured-parameter
central $1.40 times 10^(-6)$ -- the same modest tension the percentile
comparison shows. A free-$mu$ envelope recovers the empirical limit
only at parameter values hundreds of times the measured ones, which is
non-identifiability rather than support. Full derivation, sensitivity
fits and the power-law scaling check: Methods and Supplementary
Figs. 12--13.

#figure(
  image("results/vgp500/v1/figs/fig_central_gbgc_fit.png", width: 100%),
  caption: [The neutral-plus-gBGC expectation fitted against census size
  under the explicit substitution $N_e := N_c$. _Panel A:_ core
  $pi_(c h)$ (the W/S stratum) against actual $N_c$ for all 275 species.
  The black curve is $4 N_c mu \/ (1 + 4 N_c u delta)$ at
  $mu = 10^(-8)$ with $u delta = 8.23 times 10^(-7)$, the tight
  one-sided envelope for $N_c >= 10^7$ (every point in the regime on or
  below it; all 109 species give the same value), implying a W/S ceiling
  of $0.01215$ and a total-$pi$ equivalent of $0.0160$ at $f_(c h) =
  0.76$. Red circles mark the 33 species with $pi_(c h) > 4 N_c mu$, for
  which no positive $u delta$ exists; the corroboree frog
  ($N_c = 100$) is the extreme witness. _Panel B:_ the free-$mu$,
  free-$u delta$ envelope of total core $pi$ recovers the empirical
  limit ($A = 0.01646$) only at $mu = 3.87 times 10^(-6)$ and
  $u delta = 2.35 times 10^(-4)$, about 387 and 168 times the measured
  scales -- non-identifiability, not support. Fit and sensitivity table:
  `analysis/central_gbgc_fit.py`,
  `results/vgp500/v1/swdef_audit/central_gbgc_fit.tsv`.],
) <fig_gbgc_fit>


= A test against compiled cross-species data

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
- Quadratic: weakly concave (negative coefficient), but $Delta "AIC" = +1.0$—  the curvature is not justified by the data.
- Pure saturation (Michaelis--Menten, $pi = V_max N_c/(K+N_c)$, i.e. our
  model at $X = 1$): *rejected*, $Delta "AIC" = +179$. It forces a neutral
  slope of $1$ at low $N_c$, but the low-$N_c$ end is far shallower than
  neutral, so it overshoots.
- Saturating power law $pi = A N_c^gamma / (1 + (N_c/K)^gamma)$ (low-$N_c$
  slope $gamma$, high-$N_c$ plateau): $gamma = 0.16$, plateau
  $pi approx 0.026$ above $N_c approx 10^(12)$, $R^2 = 0.272$—but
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
saturation—it is under-identified. This is precisely why Buffalo (and
prior work) could not see gBGC in total $pi$, and it is why stratification
is essential.

*Recombination sign test.* BGS and gBGC make *opposite* predictions about
recombination: BGS says high recombination $arrow$ *higher* $pi$ (it
protects diversity); gBGC says high recombination $arrow$ *lower* $pi$
(biased repair erodes it). Regressing the power-law residual on genetic map
length, controlling for $N_c$, gives a *negative* partial correlation
($r = -0.22$, $n = 39$, $p = 0.17$); genome size gives $r = -0.23$
($p = 0.17$). The sign is in the gBGC direction, not the BGS direction
(Buffalo's recombination column is sparse: the recombination-rate
column has only $n = 18$ joint values).

gBGC over BGS, both from Buffalo's own data. But total $pi$ is
under-identified: the essential, discriminating test is *W/S-stratified*
$pi$ (the saturation should be sharp at W/S sites and absent at non-W/S
sites, a qualitative prediction not defeated by scatter) together with
*GC-content saturation* (gBGC's hallmark: equilibrium GC plateaus with
$N_e$) — and both are what the primary survey below measures. (Code and fits: `analysis/extend_buffalo.py`; data
from #link("https://github.com/vsbuffalo/paradox_variation")[`vsbuffalo/paradox_variation`].)


= VGP-500: a primary-data survey of within-individual diversity

The compiled-data tests above rest on literature-curated $pi$ values and
indirect census estimates. We therefore constructed a uniform primary-data
survey across the vertebrate tree: within-individual heterozygosity measured
by a single modality for every species—phased diploid assemblies (haploid
assembly 1 vs haploid assembly 2 of the same individual), aligned
whole-genome and reduced to exact one-to-one syntenic blocks on both axes.
The survey covers 527 primary/alternate assembly pairs spanning 515
species (509 vertebrates and six non-vertebrate or unclassified rows);
523 pairs were processed in both alignment directions (median
forward/reverse discrepancy 1.2%), with a median of 69.7% of each assembly's
bases retained in the one-to-one set. Triage removed one non-heterozygosity
comparison and set aside 53 species (segmental-duplication screen candidates,
high-divergence pairs with unconfirmed biosample identity, and
direction-inconsistent pairs) into a sensitivity set; 463 species remain in
the primary set. Six non-vertebrate or unclassified rows (four
ascidiaceans, one asteroid, one class-NA) are excluded from all
vertebrate claims. The screen is a coarse triage, not a junk filter:
retained-haplotig contamination can pass it (the great white shark at
11.6% dirty, survey $pi = 0.07$); the compartment partition is what
removes junk from the strata on which the limit and caps are defined.
The estimand is within-individual heterozygosity between two haplotypes
of one individual, not population $pi$. The mapping to the population
quantity in Lewontin's paradox carries factor-$approx 2$ uncertainty:
on the current backbone's 19-species published-$pi$ concordance subset,
the survey/published ratio has median 1.37, wild-only 1.33 (10/16
within 0.7--1.5×; captive/domestic flagged zebra finch 2.30, zebrafish
1.97, chicken 1.11). The audit cuts both ways -- published values from
lab or bottlenecked populations, a wild-caught VGP individual -- which is
why the height comparison is expressed as a budget rather than a point
agreement, and why the plateau/cap result should be checked on the
concordance subset and after removing likely captive or inbred
individuals.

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
  triage-passing species with mass data, colored by class. Black:
  two-segment fit; dashed: core-strata limit 0.0165; Coilia (0.0218)
  and Nannobrachium (0.0179) exceed it on whole-genome survey $pi$
  (both census-less). The measured W/S-stratum range $[0.004, 0.018]$ at
  $mu = 10^(-8)$ converts to the total-$pi$ interval $[0.0053, 0.0237]$
  (central equivalent $approx 0.0093$ at $f_(c h) approx 0.76$), quoted
  in text/caption; the interval is not drawn.],
)

The strongest single piece of evidence is class-internal. Within fishes
($n = 134$), $pi$ is unrelated to mass ($rho = -0.015$, $p = 0.86$) across a
$10^6$-fold mass range, with median $pi = 0.008$—the pattern expected
for a clade whose members are essentially all in the high-$N_c$
regime: once every member is past the selection-efficiency threshold,
census-size differences stop translating into $pi$ differences.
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

The limit is constructed on core strata (the saturated-junk compartment
excluded): $L = 0.0165$ is the census-bearing sample maximum plus a
margin, with zero census-bearing exclusions and $2 slash 354 = 0.56%$
exceedance on the full screened vertebrate survey (Coilia and
Nannobrachium, both census-less). Per-bin maxima on core strata are
approximately flat at $approx 0.0069$--$0.0164$ above
$N_c approx 10^4$; the q90 envelope rises ($+0.065$ per decade,
$p = 0.006$). The frontier is not one-stratum: Spea (GC-changing 0.01266,
GC-conserving 0.00377) and Electrona (0.01118 and 0.00379) show almost
all their difference in the GC-changing stratum, while both strata are
elevated in both species. The core cap implies
$u delta = mu_(S arrow W) \/ "cap"_(c h) approx 7.9 times 10^(-7)$ --
a height budget, not a point-central agreement.

On the actual-$N_c$ axis, $pi$ rises with $N_c$ overall (power-law slope
$+0.090$, $p = 3.4 times 10^(-18)$). Because class membership is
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

The structure is sharp. On a single
tree spanning the vertebrates, $pi$ rises with actual census size at
$+0.097$ per decade ($p = 3.2 times 10^(-16)$, $n = 275$), and every
major class shows the same significant rise—birds ($+0.094$),
mammals ($+0.108$),
ray-finned fishes ($+0.085$, $n = 31$). The mass axis shows no positive
slope anywhere: pooled it is significantly negative ($-0.046$,
$p = 4 times 10^(-9)$), and within
fishes it is significantly negative ($-0.066$), the signature of the
inverse mass--$N_c$ correlation. Dated class-level trees (Upham et al.
2019; McTavish et al. 2025; Rabosky et al. 2018) give concordant
results on the screened survey values (birds $+0.095$, $p = 2 times 10^(-10)$;
mammals $+0.060$, $p = 0.029$; fishes $+0.082$, $p = 1.1 times 10^(-4)$,
$n = 30$). Every corrected slope
sits one to two orders of magnitude below the neutral expectation of
unity: the compression of $N_e$ relative to $N_c$ is phylogenetically
real, in every class, on both trees. Total survey $pi$ is not the
W/S stratum, so no "fraction above the ceiling" is quoted: the
composition-aware statement is the height budget -- the frontier cap
sits $approx 1.78$ times above the measured W/S central value $0.0071$,
$1.35$ times after wild-only estimator calibration -- and the taxa with
the most extreme census sizes (lanternfish, $N_c approx 10^(12)$--
$10^(13)$) arrive at height. The reading consistent with all of this is
a plateau approached from below, with the cap's owner open.

== Magnitude: the neutrality deficit

The limit is the sample maximum of the census-bearing screened set
plus a margin; the "pre-declaration" is a tolerance rule, so zero
census-bearing overlap is definitional, and the non-tautological result
is the exceedance on the screened vertebrate survey with core strata
regardless of census ($2 slash 354 = 0.56%$, Coilia and Nannobrachium,
both census-less). The committed set flow is 515 species $arrow$ 463
primary $arrow$ 279 census-bearing $arrow$ 275 with strata and census
$arrow$ 193 screened census-bearing core (the limit set; 194 with
species-specific composition nulls). The caps themselves are $pi_"ch" approx 0.0127$ and
$pi_"co" approx 0.0038$, summing to the total cap $approx 0.0164$. Per-clade maxima vary, and no uniformity is claimed: core $pi_"ch"$
maxima are fish 0.0112, mammalia 0.0122, aves 0.0095 (implied $u delta$
at $mu = 10^(-8)$: $8.95 times 10^(-7)$, $8.23 times 10^(-7)$,
$1.05 times 10^(-6)$). Frontier species individually sit 1.14--1.33 times their own
species-specific composition nulls (median 1.21), and the CpG-free
sensitivity drops frontier ratios 10--26% (Branta 5.39 $arrow$ 3.97) --
together consistent with CpG-inclusion inflation of $pi_"ch"$ (the null
is CpG-excluded, as is the divergence asymmetry; $pi_"ch"$ is not).
Every species therefore has a distance below the plateau: the neutrality
deficit $D = -log_(10)(pi \/ L)$ (@fig_deficit). The median census-bearing screened species
realizes $approx 19%$ of the limit (median deficit $0.72$ log units;
1.0% of species sit within 10% of the cap — junk was masquerading as
near-limit species on the whole-genome strata); the frontier species top
the realized-fraction ranking (Spea first; Electrona second, realizing
$approx 90%$ of the limit at $N_c approx 8.8 times 10^(12)$ — the
census-tail species is among the closest to neutral; Peromyscus,
Tachyglossus, Mantella follow). The deficit is structured, not uniform:
it falls with census size (Spearman $rho = -0.435$; maximum $2.96$ log
units) -- small-census species sit farthest below, and the compressor
pulls high-census species up toward the plateau. Electrona sits
$approx 0.05$ log units below the plateau yet orders of magnitude below
census-neutrality ($pi = 4 N_c mu$): the plateau-deficit, not the census
gap, is what needs explaining. The deficit decomposes into selection,
demography, structure and census error -- the catalog of Charlesworth &
Jensen (2022), cited not measured -- and it is the open-compressor
question made quantitative.

#figure(
  image("results/vgp500/v1/figs/fig_deficit_ranking.png", width: 100%),
  caption: [The neutrality deficit: distance below Lewontin's Plateau.
  _Panel A:_ every screened species ($n = 193$, census-bearing screened
  set) as one point, ordered by realized fraction of the empirical
  limit $L = 0.0165$ on core strata (the census-bearing sample maximum
  plus a margin); frontier species labeled. _Panel B:_ $D =
  -log_(10)(pi \/ L)$, log units below the empirical upper edge, against
  $log_(10)$ census size: the deficit falls with census size (Spearman
  $rho = -0.435$); the same species' deficit from census-neutrality is
  annotated -- orders of magnitude larger -- the plateau-deficit is
  what needs explaining. The deficit measures distance below the
  empirical plateau, not evidence for any particular ceiling
  mechanism; candidate forces are selection, demography, structure and
  census error (the Charlesworth & Jensen catalog).],
) <fig_deficit>

*Every genome is two-speed.* Rather than excluding suspect windows, we
partition each species' one-to-one aligned sequence at 1 Mb resolution
into three compartments, all reported: the *orthologous core* (the main
low-density component), the *fast fringe* (high-density windows whose
spectrum still looks like real polymorphism—transition-rich), and
*saturated junk* (high-density, transversion-heavy windows: collapsed
retained haplotigs and old paralog cross-pairings—assembly artifacts, not
biology). Three findings follow. First, the partition validates against
published values: the chimpanzee's core sits at 0.0013 against the
published 0.00176, its saturated mode at ~0.15 being the retained-haplotig
blocks that pass one-to-one filtering because the assemblies themselves
carry the duplicates; the mouse's core recovers ordinary rodent
$pi approx 0.008$ from an alignment whose raw density is dominated by
paralog divergence. Second, the two-speed structure tracks population
size: the fringe fraction of aligned sequence falls with census size
(PGLS $-0.017$ per decade, $p = 1.2 times 10^(-5)$; mammal-driven at
$-0.026$, $p = 0.002$)—selection tightens the genome in large
populations—while saturated junk concentrates at *low* census sizes
($-0.006$ per decade, $p = 0.003$; mammals $-0.014$, $p = 8 times
10^(-4)$): contamination inflates the small-population species, and its
removal steepens the compression honestly. Third, both compartments rise
with $N_c$, the fringe roughly twice as fast per decade in every clade:
high-census species have smaller but denser fringes. Species the earlier
aggregate screen had flagged now resolve as median 11% junk (vs 4% in
unflagged species) with *smaller* fringes—the old screen was catching
junk, not fringe. Nothing is silently excluded: 53 species are set
aside, 106 are screen-flagged, six non-vertebrates are excluded from
vertebrate claims, the limit fit uses 193 species with strata and
census, and the median survey $pi$ is 0.0049 over the primary set; every
downstream regression states which compartment or set it uses.

#figure(
  image("results/vgp500/v1/figs/fig06_two_speed_genome.png", width: 100%),
  caption: [The two-speed genome, tested. _Panel A:_ the fast fringe's
  share of aligned sequence falls with census size — selection tightens
  the genome in large populations — while saturated junk concentrates at
  low census sizes (core, fringe, and junk as separate series). _Panel
  B:_ the stratum scatter — $pi_"ch"$ against $pi_"co"$ per species
  (core and fringe markers) with the identity line: the class mix is
  conserved along the cloud (within-clade bulk slopes 0.9-1.0; the
  stratified test). _Panel C:_ the class ratio ($pi_"ch" \/ pi_"co"$) on
  the census axis with within-clade PGLS slope annotations: mammals $+0.014$ per
  decade ($p = 0.035$, the anti-gBGC mutation-spectrum signal); fishes
  $-0.007$ ($p = 0.039$, gBGC direction); birds null ($p = 0.31$).
  Derived-$N_e$ axes are retired: the census axis is the honest axis for
  a $pi$-derived response (see Notation).],
) <fig_two_speed>

== The compression on actual census sizes

Derived effective sizes $N_e = pi slash (4 mu)$ span only $approx 1.63$
orders of magnitude while the compiled census sizes span $approx 11.24$
(from $5 times 10^(1)$ to $9 times 10^(12)$). This is the plateau
restated in coalescent units, not an independent discovery: $N_e$ here is
the survey's $pi$ rescaled by a constant, so its weak correlation with
$N_c$ (Spearman $rho approx 0.46$; slope $+0.087$ per decade) is the
compression portrait (@fig_ne_nc), and the census-tail species sit far
below the diagonal. $N_c$ — however crude — is the only exogenous size
axis in the paper; every $N_e$ is derived from $pi$.

#figure(
  image("results/vgp500/v1/figs/fig15_ne_vs_nc.png", width: 100%),
  caption: [The compression portrait: derived $N_e$ from GC-conserving
  heterozygosity against compiled census size $N_c$, log-log, with the
  identity line. $N_e$ spans 1.63 orders against $N_c$'s 11.24; Spearman
  $rho = 0.46$; census-tail species labeled. $N_e$ here is a monotone
  transform of the same polymorphism data as $pi$ — not an independent
  demographic variable, and never an x-axis for $pi$-derived responses.],
) <fig_ne_nc>

== Conversion intensity against a coalescent effective size

The model's own prediction here is a *scaling* prediction: where conversion
engages, GC-biased conversion intensity should rise with $N_e$. Testing
it requires an $N_e$ axis. An $N_e$ built from sites where the
directional gBGC force acts is circular by construction. Heterozygosity
at GC-conserving sites is immune to the directional force at the
single-site scale -- but under the tract-level reading it is one of the
quantities that can respond to biased tract transmission; it remains
informative as a measure of realized local coalescent history, and
treating it as an independent demographic baseline would assume away the
effect we want to measure. We therefore used it as the best available
proxy for the coalescent $N_e$:
$pi_"gc" = (n_"AT" + n_"CG") \/ n_"aligned"$, where $n_"aligned"$ counts
aligned bases, and set
$N_e = pi_"gc" \/ (4 mu_"gc")$ with the transversion rate $mu_"gc"$; a
constant placeholder ($mu = 10^(-8)$) enters as a log-scale offset and
cancels from every slope. This yields a coalescent-$N_e$ scale for 510
species without a population-size trajectory. The divergence statistic is *pairwise GC asymmetry*: a CpG-excluded
substitution asymmetry between the two species of each comparison, not a
terminal-branch assignment to the focal species -- one extant relative
cannot assign a difference to the focal terminal branch. We therefore
analyze one row per pair, on the official VGP Phase 1 tree, with the
coalescent-$N_e$ difference between the compared species as the
predictor:

$ "asym" = (n_"GCinc" - n_"GCdec") \/ (n_"GCinc" + n_"GCdec"), quad
Delta log_(10) N_e = log_(10) N_e^("query") - log_(10) N_e^("outgroup"). $

The pooled PGLS slope is $+0.0543$ per decade of $N_e$-difference
($p = 3.7 times 10^(-9)$, $n = 325$ pairs); a clustered two-row
sensitivity gives $+0.036$ ($p = 0.0018$). Reciprocal rows are symmetric
in $Delta log_(10) N_e$ (mean 0.000); non-reciprocal rows average
$+0.046$ -- a mild nearest-relative bias worth stating, not a
retraction. Per-clade slopes are method-dependent and exploratory:
canonical PGLS gives fish $+0.0745$ ($p = 0.002$), aves $+0.0498$
($p = 0.001$), mammalia n.s.; the clustered version gives fish $+0.050$
($p = 0.044$), mammalia $+0.036$ ($p = 0.022$), aves n.s. Fish is the
only clade that survives both versions, and no per-clade claim is made
in the headline. The earlier "every major clade" terminal-style claim is
withdrawn.

A bound-based contamination check (analysis/contamination_check.R)
puts realistic polymorphism contamination at a median 4% of observed
asymmetry (worst 6.7%), with the high-asymmetry species that drive the
signal nearly untouched -- a bound, not a masked re-count, which
remains the definitive version on the limits list.

#figure(
  image("results/vgp500/v1/figs/fig20_ne_vs_gbgc.png", width: 100%),
  caption: [Pairwise GC asymmetry against the pair-level $N_e$
  difference. Each point is one focal-species/closest-relative pair
  (CpG-excluded, canonical orientation, one row per pair); the analysis
  unit is the pair, not the focal branch. The pooled PGLS on $Delta
  log_(10) N_e$ is $+0.054$ per decade ($p = 3.7 times 10^(-9)$, $n =
  325$ pairs); the clustered two-row sensitivity is $+0.036$ ($p =
  0.0018$). Per-clade slopes are shown for exploration only and are
  method-dependent (fish is the only clade surviving both versions).
  A pair-level census axis is infeasible -- outgroup census values are
  mostly absent -- so no census-axis version is shown.],
) <fig_gbgc_ne>

== The stratified test: a prediction at the single-site scale

The mechanism can compress diversity only at sites where the GC class
can flip -- under the single-site assumption. Its discriminating
prediction is stratum-specific: the GC-changing component of standing
diversity must stop growing with population size while the
GC-conserving component (immune to the directional force at the
single-site scale) keeps scaling. We measured both components for every
species from the same census: $pi_"ch"$ (AG+CT+AC+GT mismatches per
aligned column) and $pi_"co"$ (AT+CG per aligned column), clean set,
phylogenetically corrected.

Under the single-site assumption the prediction fails in every clade.
On the theory-native axis—the conversion-immune $N_e$ built from
$pi_"co"$—the GC-changing component scales one-to-one with the immune
component in fishes ($+0.94$ per decade, $p = 2 times 10^(-82)$),
mammals ($+1.02$, $p = 5 times 10^(-73)$) and birds ($+0.91$, $p = 2
times 10^(-31)$): the class *mix* of standing variation is conserved
along the entire population-size axis, where the single-site ceiling
requires the touchable class to decouple. Against census size, the
touchable stratum rises *steeper* than the immune one ($+0.158$ vs
$+0.136$ per decade) and does not attenuate at high $N_c$ (high-$N_c$
segment $+0.154$, $p = 0.001$, vs $+0.102$, $p = 0.031$). Nothing
saturates in the bulk. The limit fit locates an upper-envelope
fingerprint at the frontier rather than in the bulk: the maxima of the
GC-changing stratum are approximately flat, but only Spea touches
$pi_"ch" = 0.0127$ and the top-diversity species span $approx
0.0090$--$0.0127$ (@fig_pi_vs_nc, panel B), while the bulk scales
proportionally -- a mostly-below-cap cloud.

The single-site assumption is, however, exactly what the tract-level
reading calls into question. What repair biases is the direction at a
mismatch; what gets inherited is a stretch of sequence. In a conversion
tract carrying two mismatches, the allele transmitted at the second
site rides along with whichever homolog repair favors at the first,
regardless of the second site's GC class; reversing the phase reverses
the rider. The second site can therefore show no consistent preference
for either allele even though its transmission repeatedly depends on
biased repair nearby -- a GC-specific molecular bias with genealogical
consequences across both classes. Lesecque et al. (2013) found in a
yeast crossover dataset that the mismatches at the ends of a conversion
tract predict which donor haplotype is copied, carrying the internal
mismatches with it regardless of base composition; a later tetrad
analysis found no overall GC bias in its yeast data (Liu et al. 2017),
so the prevalence and strength of the mechanism remain empirical
questions -- but the tract-level hypothesis has a concrete molecular
precedent. Under this reading the near-one-to-one scaling of the stratum
scatter (@fig_two_speed, panel B) is compatible with both classes
sharing the genealogical consequences of biased tract transmission;
their coupling also arises under ordinary shared demography, so the
figure leaves those explanations open -- and the ratio itself can erase
the effect it is used to look for: if biased tract transmission shortens
the genealogy shared by nearby GC-changing and GC-conserving variants,
both classes lose diversity together and the shared reduction cancels
in the ratio, so near-one-to-one scaling is compatible with substantial
shared compression as well as with shared demography. The stratified
test decides the
single-site mechanism, not the tract-level one.

The class mix is clade-specific on the census axis (the honest axis for
a $pi$-derived response; see Notation): mammals show a gradient
opposite to gBGC ($+0.014$ per decade, $p = 0.035$), consistent with
mutation-spectrum evolution under the drift-barrier hypothesis
(high-$N_e$ lineages maintain better repair, and repair changes the
spectrum of new mutations) rather than with gBGC, which predicts the
opposite sign; fishes show a small gBGC-direction gradient ($-0.007$,
$p = 0.039$); birds show none ($p = 0.31$). The sign structure across
the two levels reads: fishes polymorphism(negative) + substitution(positive) =
gBGC engaged; mammals (positive) + (positive) = mutation-spectrum and gBGC both
present (weak gBGC lost to drift in small-$N_e$ mammals); birds
(n.s.) + (positive) = substitution-level gBGC without the polymorphism
gradient. Genome-wide GC content is flat against census size (pooled
PGLS $+0.0008$, $p = 0.075$; mammals $+0.0009$, $p = 0.033$—trivially
small; birds null; range 0.386–0.457 across 89 species spanning eleven
orders of $N_c$), so the composition route to the ceiling is absent as
well.

== Within-genome recombination gradients: the local face of both forces

Within a single genome, recombination's local effects on diversity are
the compressor's local face, and the three species for which a
recombination map could be joined to our assemblies -- zebra finch
(_Taeniopygia guttata_; population LDhelmet maps,
#link("https://doi.org/10.1126/science.aad0843")[Singhal et al. 2015]),
three-spined stickleback (_Gasterosteus aculeatus_; a dense linkage map,
#link("https://doi.org/10.1038/s41437-022-00585-3")[Kivikoski et al. 2022];
assembly of #link("https://doi.org/10.1093/jhered/esx058")[Peichel et al. 2017]), and chicken (_Gallus gallus_; pedigree linkage maps,
#link("https://doi.org/10.1186/1471-2156-11-11")[Elferink et al. 2010]) -- give a three-way test, with the pooled and
within-chromosome estimates reported side by side before interpretation
(the three joined input tables are committed so the comparison is
rerunnable on identical windows: analysis_recomb/swdef/). Each map was
lifted onto the same
assembly our windows are keyed on by whole-genome alignment (the
stickleback reference was verified to be the map's exact build); the
statistics are per-window $pi_"ch"$ and $pi_"co"$ and their ratio,
CpG-heavy windows excluded, on the corrected one-to-one alignment
backbone (SweepGA default filtering), evaluated pooled,
within-chromosome centered, and centered with window GC content
partialled out (analysis/f6b_within_genome_triad.R). A practical
caution: the one-to-one blocks carry on the order of 1--3 Mb of
ountable sequence per 3 Mb window, so windows cannot shrink much below
this scale without losing countable substitutions -- and a small genome
then yields few windows per chromosome.

The decomposition runs on four findings. (1) Both strata rise with
recombination, class-blindly: pooled partial-GC finch $pi_"ch"$ $+0.24$ /
$pi_"co"$ $+0.22$ (both $p < 4 times 10^(-6)$); within-chromosome GC-
adjusted finch $pi_"ch"$ $+0.3022$ / $pi_"co"$ $+0.3029$ ($p = 2.3
times 10^(-7)$ and $1.3 times 10^(-7)$) -- identical to three decimals;
chicken pooled $+0.34$ / $+0.28$ (both $p < 3 times 10^(-6)$),
within-chromosome $pi_"ch"$ $+0.12$ ($p = 0.046$), $pi_"co"$ $+0.05$
n.s., ratio $+0.06$ n.s.; stickleback null/weak both ways (within-chr
$pi_"ch"$ $+0.21$ $p = 0.06$). This is the relief of linked selection
(the class-blind compressor) by recombination -- the local face of the
force the census-axis survey measures between species. (2) No local
W/S magnitude suppression appears anywhere: the single-site gBGC local
prediction ($pi_"ch"$ depletes where recombination is intense) is
rejected in all three species. (3) The pooled class-ratio association
that had read as a local gBGC footprint is GC-content covariance, not
conversion: the finch's raw ratio-rho correlation ($-0.20$, $p = 5.8
times 10^(-4)$) falls to $+0.002$ ($p = 0.97$) under the GC control;
stickleback $-0.06$ ($p = 0.64$); chicken $+0.03$ ($p = 0.70$).
(4) The within-chromosome ratio footprint is real in the finch:
$-0.2289$ ($p = 4.3 times 10^(-4)$), GC-adjusted -- a composition-level
signature on top of the class-blind magnitude lift, which is exactly the
tract-coupling reading: proportional suppression of both strata
(magnitude) with a differential W/S residue (composition). The sign is
robust to window coarsening (3 Mb $-0.229$, $p = 4.3 times 10^(-4)$;
6 Mb $-0.360$, $p = 1.3 times 10^(-4)$); rank statistics are
transform-invariant, and finer windows await the raw LDhelmet map.

The finch now shows the cleanest local gBGC evidence in the paper, and
it is a composition-level signature (the ratio) on top of a class-blind
magnitude lift -- both faces of the paper's two forces visible together
in one species at fine scale, but it is one species: the stickleback
($-0.123$, $p = 0.48$) and chicken ($+0.043$, $p = 0.66$) are null at
the same 6 Mb scale, and the chicken's pooled signal is mostly
between-chromosome. Tract coupling is a plausible interpretation of
the finch, not a demonstrated one. The local scale leaves the
quantitative integration of the compression open (Discussion and
Limits).

== Reference anchors: yeast and insects live in different regimes

The ceiling is not a universal number: $mu slash (u delta)$ is built from
lineage-specific parameters, and the theory therefore predicts that taxa
with very different conversion or mutation regimes should sit in visibly
different places. These anchors are consistency checks, not tests—the
yeast ceiling is negligible by construction and no single _Drosophila_
or _Anopheles_ observation could violate the framework—but they are where
the framework says its exceptions should be. We measured the yeast universe directly: 21 triploid
isolates from the 167-isolate / 235-haplotype panel, phased into three
haplotypes each and aligned pairwise with the identical one-to-one
pipeline. Within-individual $pi$ ranges from $2 times 10^(-4)$ to
$3.2 times 10^(-3)$ (median $1.4 times 10^(-3)$), with per-strain values
reproducible to within a few-fold across the three pairwise comparisons. In yeast, direct measurements place $u_"eff"
approx 10^(-2)$ per site per meiosis—conversion touches ~1% of the
genome every meiosis—so the gBGC ceiling collapses to $1.65 times
10^(-8) slash delta$ ($approx 9 times 10^(-8)$ at $delta = 0.18$):
negligible. Yeast diversity is predicted to be drift- and
admixture-dominated, and it is.

The dipteran anchor is sharper still. Drosophila mutation rates ($approx
2.8$--$5.5 times 10^(-9)$) against directly measured non-crossover
conversion rates ($approx 2.1 times 10^(-8)$ per site) leave selection
against weak alleles ineffective ($4 N_e u delta < 1$): gBGC never engages,
consistent with its published absence in _D. melanogaster_. Drosophilid
and culicid literature $pi$ values ($0.001$--$0.033$) sit where the
drift regime puts them, unconstrained by any ceiling. As a within-modality
check we aligned the primary and alternate haplotype assemblies of a
single _Anopheles coluzzii_ individual: $pi = 0.0128$, matching published
population estimates ($0.017$) for the same species.

#figure(
  image("results/vgp500/v1/figs/fig17_anchor_panel.png", width: 100%),
  caption: [The three-regime canvas, schematic. *Top left:* drosophilids
  (dark blue) have gBGC disengaged ($4 N_e u_"eff" delta < 1$). *Top
  right:* vertebrates (green) sit at the dashed W/S ceiling line $mu \/
  (u delta) approx 0.0071$. *Bottom left:* yeast (magenta; drift- and
  admixture-dominated) is unconstrained by any ceiling. *Bottom right:*
  all anchors together—our yeast modality, drosophilid literature values,
  and our own _Anopheles coluzzii_ pri/alt pair. Each
  regime follows from cited, independently measured lineage parameters,
  not from fitting.],
)

The vertebrate ceiling is thus a prediction about a parameter regime, not a
universal constant—and the taxa that live outside that regime land
where the theory says they should.

= Discussion: the limit, the upper edge, and the bulk

Three objects must stay distinct. *Lewontin's Plateau* is the empirical
upper edge: the approximately flat set of per-bin maxima of core
heterozygosity above $N_c approx 10^4$, with $L = 0.0165$ the
census-bearing sample maximum plus a margin. The *gBGC ceiling* is the
theoretical strong-gBGC mutation--selection--drift balance at W/S sites:
$pi_(W/S)^max = mu_(S arrow W) \/ (u delta)$, independent of $N_e$ --
an upper bound on the GC-changing stratum; whether it bounds total
$pi$ is the question. The *bulk* is everything below the edge: typical
diversity rises with census size, and the median and upper quantiles
rise with it.
A shallow average slope does not establish a ceiling, and a flat maximum
does not show that gBGC sets it. Evidence for one object is not evidence
for the others.

The survey establishes that per-bin maxima above $N_c approx 10^4$ are
approximately flat and not one clade's artifact, and that the W/S cap
($0.0127$) lies inside the measured W/S range $[0.004, 0.018]$, while
the total upper edge ($0.0165$) lies inside its stratum-converted
equivalent $[0.0053, 0.0237]$. That is consistency, not ownership. It
does not establish who owns the edge. The single-site mechanism predicts that the GC-changing stratum
should stop growing while the GC-conserving stratum continues; the bulk
shows the opposite, with both strata scaling together. At the frontier
both strata are elevated. The W/S cap may therefore be only one term in
a sum whose other term is set by a class-blind compressor, or biased
tract transmission may extend the reach of gBGC beyond directly
affected mismatches. The present data do not decide between those
possibilities.

Everything that suppresses diversity has a place in this framing:
linked selection, weak genetic draft, demography, structure, and census
error move species below the frontier within the single-site model;
they do not set the theoretical ceiling, and whether one owns the
empirical edge is open. The recombination requirement explains why the bias and conversion rate are
maintained, not why the cap has its observed height. The decisive
theoretical step is tract-level -- the frequency of joint repair, the
persistence of linkage, and coalescence at coupled sites -- and the
decisive empirical steps are correspondingly specific: CpG-free caps,
more than one individual per species, pair-level asymmetry, and
within-genome recombination maps. Until those land, the plateau is a
measured bound and a candidate mechanism, not a demonstrated
resolution. The question is no longer why diversity is nearly constant,
but why there is an upper edge and why species sit below it.

= Limits and open questions

The plateau is measured; its cause is not. What compresses effective
against census size, in a way that is blind to GC class, is the open
question this survey frames. The surviving candidates are class-blind by
construction and now testable against the same 515-species dataset:

- *Weak genetic draft* from sparse sweeps
  (#link("https://doi.org/10.1101/2023.07.19.549703")[Achaz & Schertzer 2023]) gives a
  sub-linear but not flat scaling—the right direction, testable against
  the plateau's residual slope.

- *Reproductive skew* (variance in offspring number) and metapopulation
  structure both compress $N_e$ against $N_c$ class-blindly.

- *Census measurement error* attenuates the $pi$–$N_c$ slope; abundance
  models, stock assessments and literature totals carry order-of-
  magnitude errors, and the extreme census tail (lanternfish,
  $N_c approx 10^(12)$–$10^(13)$, from a single 2026 reference) anchors
  the right end of the axis. A drop-tail sensitivity for the $pi$–$N_c$
  regression is still required.

- *The divergence axis* (substitution asymmetry) is still computed on
  pre-correction alignments; all clean-set numbers here exclude
  saturated-junk species, but the pipeline should be rebuilt on the
  corrected backbone. Alignment retained fraction is currently reported
  against $pi$; it should also be reported against $N_c$, since
  high-diversity species losing more one-to-one sequence could let
  alignability contribute to the compression. Within-individual
  heterozygosity is not population $pi$: inbreeding and population
  structure enter the mapping from one diploid to a species, and the
  cap/plateau result should be shown robust on the published-$pi$
  concordance subset and after excluding likely captive or inbred
  individuals.

- *The compartment thresholds* (1 Mb windows; species-relative density
  and spectrum cut-offs) are operational. The 100 kb census is computed
  and agrees; finer still, k-mer coverage forensics would separate
  collapsed-haplotig junk from genuine old-balanced-polymorphism fringe
  (ancient saturated polymorphisms look like junk on the spectrum
  statistic).

- *CpG asymmetry in the strata:* the polymorphism $pi_"ch"$ includes
  CpG transitions -- the fastest W→S class -- while the divergence
  asymmetry excludes CpG and the composition nulls are CpG-excluded
  approximations; the measured cap_ch therefore carries CpG
  hypermutability that the pure gBGC-tract theory object does not, and
  the cap-vs-ceiling height comparison inherits a CpG-content caveat.

- *Effective $u$* remains the one unmeasured parameter of the ceiling;
  the core cap implies $u delta approx 7.9 times 10^(-7)$ at $mu =
  10^(-8)$, a factor $approx 1.78$ below the measured central $1.40 times
  10^(-6)$ -- yet inside the full measured parameter range $[0.004,
  0.018]$. The implied crossover sits above most of the sampled
  derived-$N_e$ range ($N_e^* approx 1 \/ (4 u delta) approx 1.8 times
  10^(5)$ from the measured central parameters) -- yet cap-touchers
  exist at derived $N_e$ far below it (Mantella), so either their true
  coalescent $N_e$ is much higher than the GC-conserving-derived value,
  or the cap's owner is the class-blind compressor. Underestimating $u$
  cannot rescue the point-central agreement: silent conversions lower
  the ceiling further, worsening the gap.

- *The mammal mutation-spectrum gradient* (class ratio rising with
  census size at $+0.014$ per decade, opposite to gBGC's sign) is a finding
  this survey was not designed to find; the drift-barrier hypothesis is
  the natural reading, and it predicts a specific, testable coupling
  between repair machinery and the mutation spectrum.

- *The substitution-level association is relative and per-clade
  fragile.* On one row per pair, pairwise GC asymmetry rises with the
  coalescent-$N_e$ difference between the compared species (pooled PGLS
  $+0.054$ per decade, $p = 3.7 times 10^(-9)$, $n = 325$ pairs;
  clustered sensitivity $+0.036$, $p = 0.0018$). Per-clade slopes are
  method-dependent and exploratory; only fish survives both versions. The
  earlier "every major clade" terminal-style claim is withdrawn, and no
  per-species census-axis claim is made from this statistic.

= The formalization

The argument is machine-checked in a 19-module Lean 4 library (depending
on Mathlib) at #link("https://github.com/ekg/lewontin-paradox/tree/main/lean/src/LewontinParadox")[`lean/src/LewontinParadox`].
It contains, with no `sorry`, the marginal-coalescent invariance
(neutrality of unbiased conversion), the gBGC
strength and its $N_e$-linearity, the composition equilibrium, the
self-limiting saturation, the mutation–selection–drift crossover, the
asymmetric-mutation case showing that the ceiling is set by the GC → AT rate
alone, the linkage-based distinction between repeat and single-copy
diversity, the genome-mix flatness theorem, and the recombination-homology
feedback. The two-mismatch phase reversal (Fig. 2D) is a proved lemma set
(`PhaseReversal.lean`): orientation irrelevance (the W→S-phase and S→W-phase
configurations are indistinguishable at the outcome level); the opposite-
phase pair inside one tract nets the recipient $2 delta$ expected GC (neutral-
drift contributions cancel, the pure bias doubles); the general $k_W$/$k_S$
tract decomposition ($E["recipient GC gain"] = (k_W - k_S)/2 + (k_W + k_S) delta$);
under phase balance the drift term cancels exactly and the gain is the pure
bias $2k dot delta$ -- the bias term is phase-blind, the drift term is not,
which is why gBGC survives orientation averaging as a selection-like force;
the per-covered-site drive $u dot delta$ is exactly half the genic
coefficient: `genicCoeff_eq_double_drive` records $s_"eff" = 2 u dot delta$
(the factor 2 between the per-generation drive and the genic coefficient),
and `AsymmetricMutation.heterozygosity_le_ceiling` proves the corrected
bound $pi_(W/S) <= mu_(S arrow W) \/ (u delta)$. The joint-transmission
program at coupled sites (the frequency of joint repair, the persistence
of linkage, coalescence at coupled sites) remains the open next module --
the seed of the extension, not the extension. The Kingman mean
$E[T_"MRCA"] = 2 N_e$ is the single imported probabilistic hypothesis.
Alongside it stand the *modeling inputs* of the balance:
`wsDiversityStrong`, `equilibriumAT` and `s_eff` are definitions in
`MutationSelectionDrift.lean`, not theorems derived from a finite-$N$ drift
model (none is formalized), and the crossover is an algebraic identity of
those definitions; `PhaseReversal` proves per-mismatch algebra under an
independence assumption, not tract-level genealogical coupling (the two
phase probabilities are defined identically). What is machine-checked is
the algebra of the stated balance, the asymmetric-mutation bounds, and
the phase-reversal combinatorics -- not the empirical adequacy of the
balance itself. The build is reproducible from two committed lock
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

== Notation. Three $N_e$ estimators appear in this paper. $N_e$ (unsubscripted)
means the effective size derived from total within-individual heterozygosity:
$N_e = pi \/ (4 mu)$ with $mu = 10^(-8)$. $N_e"gc"$ means the effective size
derived from GC-conserving heterozygosity only:
$pi_"gc" = (n_"AT" + n_"CG") \/ n_"aligned"$, $N_e"gc" = pi_"gc" \/ (4 mu_"gc")$ —
the sites the directional conversion bias cannot act on at the
single-site scale -- the axis is immune to the directional force, though
under tract-level coupling it may inherit the genealogical consequences
of biased transmission nearby; it remains the best available proxy for
the coalescent $N_e$. $N_e"core"$ means the effective size derived from the
orthologous-core compartment's $pi_"gc"$ (the compartment partition
above). Every regression and figure caption states which estimator it uses.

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
median retained base coverage of each assembly is 69.7%. Both directions
are processed and averaged; the per-pair forward/reverse discrepancy
(median 1.2%) is reported as QC. Triage removes non-heterozygosity
comparisons and sets aside segmental-duplication-screen candidates,
biosample-unconfirmed pairs, and direction-inconsistent pairs to a
sensitivity set. Pipeline:
#link("https://github.com/livingcodeslab/lewontin-paradox/blob/main/analysis/vgp500_pi.py")[analysis/vgp500\_pi.py];
all per-pair artifacts carry SHA-256 provenance.

== Two-compartment partition. Every 1 Mb window of every direction is
classified, species-relative, into orthologous core (density at or below
2× the species' median), fast fringe (density above that and transition
fraction within 0.05 of the species' low-density baseline), or saturated
junk (dense and transversion-heavy); 100 kb windows are computed as the
scale check and agree. Per species: compartment fractions of aligned
sequence, per-compartment $pi$, transition fraction, and class ratio;
per-compartment $N_e$ is derived from core GC-conserving $pi$. Code:
#link("https://github.com/livingcodeslab/lewontin-paradox/blob/main/analysis/two_compartment.R")[analysis/two\_compartment.R];
per-species table:
#link("https://github.com/livingcodeslab/lewontin-paradox/blob/main/results/vgp500/v1/swdef_audit/two_compartment_1mb.tsv")[two\_compartment\_1mb.tsv].
This partition supersedes the pre-registered flag-and-exclude
primary/sensitivity rule (amendment A4, cited below): the compartments
are the report, not an exclusion device.

== Stratified ceiling test. Per species, $pi_"ch"$ (GC-changing
mismatches per aligned column: AG+CT+AC+GT) and $pi_"co"$
(GC-conserving: AT+CG) are computed from the same census; regressions use
independent contrasts on the official VGP tree, on the core strata
(saturated-junk compartment excluded by the partition). The legacy
variant-class table is row-eroded (only 188/1042 rows retain the
f21-consistent layout); every read therefore uses
`species_rates_from_counts.tsv`, built on the two authoritative sum rules
(1038/1042 rows pass), not positional columns. Code:
#link("https://github.com/livingcodeslab/lewontin-paradox/blob/main/analysis/ws_stratified_ceiling.R")[analysis/ws\_stratified\_ceiling.R].

== Census-axis substitution fit. With $N_e := N_c$, the
neutral-plus-gBGC expectation is the one-parameter W/S-stratum curve
$H(N_c) = 4 N_c mu \/ (1 + 4 N_c u delta)$ at $mu = 10^(-8)$. For a
chosen set of species, a one-sided fit requires $pi_(c h,i) <=
H(N_(c,i))$ for every species; because $H$ decreases in $u delta$, the
tightest such curve has the largest admissible value,

$ u delta <= mu \/ pi_(c h,i) - 1 \/ (4 N_(c,i)) quad "for every" i, $

and the optimum is the minimum right-hand side over the set. The
all-census fit is infeasible: 33 species (20 screened) have
$pi_(c h) > 4 N_c mu$, so no positive $u delta$ exists. Dropping the
33 witnesses does not restore a global fit -- the tight fit over the
remaining 242 species is $u delta = 3.35 times 10^(-7)$, with W/S
ceiling 0.0298 and total-$pi$ equivalent 0.0392, $4.2 times$ *below*
the measured central $u delta = 1.40 times 10^(-6)$ and $4.2 times$
*above* the central ceiling 0.0071; mid-census species constrain it.
For the high-census regime the tight fit is $u delta = 8.23 times
10^(-7)$ at $N_c >= 10^7$ (82 screened species; all 109 give the same
value), binding on _Peromyscus maniculatus_ ($pi_(c h) = 0.012145$ at
$N_c = 4.0 times 10^8$), with W/S ceiling $mu \/ (u delta) = 0.01215$
and total-$pi$ equivalent $0.0160$ at $f_(c h) = 0.76$. This is
consistent with the height budget, not an independent estimate: the
high-census arm constrains the ratio $mu \/ (u delta)$, and the
substitution remains an assumption even there. A free-$mu$,
free-$u delta$ envelope of total core $pi$ recovers the empirical limit
$A = 0.01646$ only at $mu = 3.87 times 10^(-6)$ and $u delta = 2.35
times 10^(-4)$ ($approx 387$ and $168 times$ the measured scales),
which is parameter non-identifiability, not support. Script and full
sensitivity table (thresholds, screened/all, nonviolators, free-$mu$):
#link("https://github.com/livingcodeslab/lewontin-paradox/blob/main/analysis/central_gbgc_fit.py")[analysis/central_gbgc_fit.py],
#link("https://github.com/livingcodeslab/lewontin-paradox/blob/main/results/vgp500/v1/swdef_audit/central_gbgc_fit.tsv")[central_gbgc_fit.tsv].

== Power-law $N_e$–$N_c$ scaling fit. The census-axis substitution
diagnostic generalizes to $N_e = a N_c^b$:

$ pi_(c h)(N_c) = A (N_c \/ K)^b \/ (1 + (N_c \/ K)^b), quad
 A = mu \/ (u delta), quad K^b = 1 \/ (4 u delta a), $

with $mu = 10^(-8)$. We fit $A$, $K$ and $b$ one-sidedly: $A$ is
profiled out as the exact minimum that puts every point on or below the
curve, and the remaining parameters minimize mean log-slack. The
free-$b$ fit returns $b = 2.276$, $A = 0.01269$ (so $u delta = 7.9
times 10^(-7)$), $K = 1.08 times 10^(3)$, and $a = 0.0393$, implying
$N_e = 1.8 times 10^(12)$ at $N_c = 10^6$ and $N_e = 8.0 times
10^(25)$ at $N_c = 10^(12)$ -- an effective size orders of magnitude
above census, the opposite of the measured $N_e$–$N_c$ compression.
Fixing $b = 1$ requires $N_e = 2{,}479 N_c$ everywhere; fixing
$b = 0.087$ (the slope of the derived-$N_e$–census regression) drives
$K$ to the lower boundary of the fit, where the curve is effectively
flat and the scaling normalization is unidentified. The one-sided
upper-envelope criterion therefore does not identify a physical scaling
law; it identifies the low-census points as the binding constraint.
Script and full parameter table:
#link("https://github.com/livingcodeslab/lewontin-paradox/blob/main/analysis/central_gbgc_scaling_fit.py")[analysis/central_gbgc_scaling_fit.py],
#link("https://github.com/livingcodeslab/lewontin-paradox/blob/main/results/vgp500/v1/swdef_audit/central_gbgc_scaling_fit.tsv")[central_gbgc_scaling_fit.tsv].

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
the results). Independent contrasts use these branch lengths directly—substitution-unit lengths are the natural scale for normalizing
contrasts in $pi$, itself a substitution-scale quantity; regressions
through contrasts are forced through the origin. As a sensitivity check
we repeat every regression on dated class-level trees (mammals: Upham et
al. 2019; birds: McTavish et al. 2025; ray-finned fishes: Rabosky et
al. 2018) pruned to the primary set with binomial name reconciliation.
Scripts and results:
#link("https://github.com/livingcodeslab/lewontin-paradox/tree/main/results/vgp500/v1/pgls")[results/vgp500/v1/pgls].

== Pre-registration and amendments. The survey plan was pre-registered
(#link("https://github.com/livingcodeslab/lewontin-paradox/blob/main/docs/vgp500_preregistration.md")[docs/vgp500_preregistration.md])
and amended in a dated supersession packet
(#link("https://github.com/livingcodeslab/lewontin-paradox/blob/main/docs/vgp500_preregistration_amendment_2026-12-12.md")[docs/vgp500_preregistration_amendment_2026-12-12.md]);
the original is not rewritten. The pre-registered flat-slope falsifier
*fired* for the q90 estimand ($+0.065$ per decade, $p = 0.006$): the
q90 envelope rises. The flat per-bin maximum envelope is the *post hoc*
estimand on which the limit claims rest; both facts are stated and no
confirmation is claimed. The amendment records the factor-2
normalization restatement (with its height budget and the
u-underestimation direction-of-effect warning), the pairwise-relative
estimand, the post hoc declarations (including the two-compartment
partition's supersession of the flag-and-exclude rule), P3 (the GC3 cut,
superseded by the stratified framework) and P4 (the PSMC block), and the
data-integrity records (row-eroded `all.tsv`; 509 vertebrates;
triage-not-junk-filter).

== Conversion intensity and coalescent effective size. $N_e$ is estimated from
heterozygosity at GC-conserving sites only,
$N_e = pi_"gc" \/ (4 mu_"gc")$, with $mu_"gc" = 10^(-8)$ a constant
placeholder that cancels from every log-scale slope. A per-window PSMC
variant was attempted on the same sites and abandoned: over half of 5 Mb
windows failed to converge and per-window estimates within one species
spanned four orders of magnitude, because GC-conserving sites carry too
little polymorphism for the coalescent HMM to resolve window by window;
the closed-form estimator needs only a scale and is used instead.
Intensity is pairwise GC asymmetry (CpG-excluded), computed per pair
between the focal species and its extant relative. A single relative
cannot assign a difference to the focal terminal branch, so the analysis
unit is the pair: one row per pair enters the PGLS on the official VGP
Phase 1 tree with the coalescent-$N_e$ difference $Delta log_(10) N_e =
log_(10) N_e^("query") - log_(10) N_e^("outgroup")$ as predictor; a
clustered two-row sensitivity keeps both orientations. Reciprocal rows
are symmetric in $Delta log_(10) N_e$ (mean 0.000); non-reciprocal rows
average $+0.046$ (a mild nearest-relative bias). Per-clade slopes are
exploratory and method-dependent (only fish survives both versions), and
no per-species census-axis claim is made from this statistic. Class
labels are pooled before those exploratory fits (ray-finned,
cartilaginous and jawless fishes to *fish*; Reptilia, Squamata and
Testudines to *reptilia*; mammalia, aves and amphibia kept). Inputs and
results: #link("https://github.com/livingcodeslab/lewontin-paradox/blob/main/results/vgp500/v1/ne_gccons.tsv")[results/vgp500/v1/ne_gccons.tsv],
#link("https://github.com/livingcodeslab/lewontin-paradox/blob/main/results/vgp500/v1/divergence_v2.tsv")[results/vgp500/v1/divergence_v2.tsv];
analysis scripts: #link("https://github.com/livingcodeslab/lewontin-paradox/blob/main/analysis/pairwise_asym_pgls.R")[analysis/pairwise_asym_pgls.R],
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
surveyed here. All authors wrote the manuscript. E.G. conceived the
study, designed the theoretical model and the data analysis, developed
the measurement pipeline and the Lean formalization, and compiled the
census sizes. S.C. developed the alignments from which the
within-genome diversity information is derived (the whole-genome
assembly alignment pipeline). F.S. contributed the segmental-
duplication exclusion methodology.

= Data availability

All analysis code, the machine-checked Lean formalization, and per-species
result tables are archived at
#link("https://github.com/livingcodeslab/lewontin-paradox")[github.com/livingcodeslab/lewontin-paradox]
(with SHA-256 provenance). The windowed class censuses and raw alignment
data are available from the corresponding author on reasonable request.

= References

#text(size: 9pt)[
  - Achaz G, Schertzer E (2023). Weak genetic draft and Lewontin's paradox. _bioRxiv_ 2023.07.19.549703. \
  - Corbett-Detig R et al. (2015). Natural selection constrains neutral diversity across a wide range of species. _PLOS Biol_ 13: e1002112. \
  - Ahuja JS et al. (2021). Repeated strand invasion and extensive branch migration are hallmarks of meiotic recombination. _Mol Cell_ 81: 4258. \
  - Buffalo V (2021). Quantifying the relationship between genetic diversity and population size suggests natural selection cannot explain Lewontin's Paradox. _eLife_ 10: e67509. \
  - Leffler EM et al. (2012). Revisiting an old riddle: what determines intraspecific variation? _PLOS Biology_ 10: e1001388. \
  - Romiguier J et al. (2014). Comparative population genomics in animals uncovers the determinants of genetic diversity. _Nature_ 515: 261--263. \
  - Singhal S, Leffler EM et al. (2015). Stable recombination hotspots in birds. _Science_ 350: 928–932. \
  - Kivikoski M, Rastas P, Löytynoja A, Merilä J (2022). Predicting recombination frequency from map distance. _Heredity_ 130: 114–121. \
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
  - Lesecque Y, Mouchiroud D, Duret L (2013). GC-biased gene conversion in yeast is specifically associated with crossovers: molecular mechanisms and evolutionary significance. _Mol Biol Evol_ 30: 1409--1419. \
  - Liu H et al. (2017). Tetrad analysis in plants and fungi finds large differences in gene conversion rates but no GC bias. _Nat Ecol Evol_ 1: 1650. \
  - Halldorsson BV et al. (2016). The rate of meiotic gene conversion varies by sex and age. _Nat Genet_ 48: 1377--1384. \
  - Williams AL et al. (2015). Non-crossover gene conversions show strong GC bias and unexpected clustering in humans. _eLife_ 4: e04637. \
  - Narasimhan VM et al. (2017). Estimating the human mutation rate from autozygous segments reveals population differences in human mutational processes. _Nat Commun_ 8: 303. \
  - Boman J, Mugal CF, Backström N (2021). The effects of GC-biased gene conversion on patterns of genetic diversity among and across butterfly genomes. _Genome Biol Evol_ 13: evab064. \
  - Clessin A, Joseph J, Lartillot N (2025). Evolution of GC-biased gene conversion by natural selection. _Genetics_ 230: iyaf111. \
  - Clément Y, Sarah G, Holtz Y et al. (2017). Evolutionary forces affecting synonymous variations in plant genomes. _PLOS Genet_ 13: e1006799. \
  - Galtier N, Roux C et al. (2018). Codon usage bias in animals: disentangling the effects of natural selection, effective population size, and GC-biased gene conversion. _Mol Biol Evol_ 35: 1092–1103. \
  - Browning SR, Browning BL (2025). Estimating gene conversion rates from population data using multi-individual identity by descent. _Am J Hum Genet_. \
]
