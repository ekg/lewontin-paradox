# VGP-500 Pre-registration — Amendment 1 (dated supersession)

**Date:** 2026-12-12
**Supersedes:** selected items of `docs/vgp500_preregistration.md` (v1, 2026-11-16)
**Discipline:** per §9 of the original — corrections supersede via dated packets; the
original is NOT rewritten; the manuscript reports against BOTH (the original
predictions and this amendment).

---

## A1. P1 (plateau): FAILED as written — reported honestly

P1 pre-registered that "the high-`Nc` segment slope is statistically
indistinguishable from zero," and the falsifier list includes "the high-`Nc`
slope is positive and significant." **That falsifier fired for the q90
estimand:** the census-axis q90 envelope of `log₁₀ π` rises at +0.065 per census
decade (p = 0.006; `analysis/envelope_fit.R`, `swdef_audit/envelope_census.tsv`).
P1 as written is therefore **not confirmed**, and the paper says so.

What the data support instead, adopted **post hoc** and declared as such: the
**per-bin maximum envelope on CORE strata is flat** (screened census-bearing
bins with n ≥ 4: maxima ≈ 0.0069–0.0164; the two census-less exceeders reach
0.0195, inside the pre-declared 1–2% overlap; no census-bearing screened
species above the pre-declared core limit L = 0.0165). The
flat maximum is the *limit* estimand — a bound — while the rising q90 is the
*bulk approach* to it (the neutrality-deficit structure: the median species
realizes ~19% of the limit; the deficit falls with census, Spearman −0.435).
The paper's plateau claim is the bound, not the pre-registered flat-slope
segment; both facts are reported, and the max-envelope is labeled post hoc.

## A2. Factor-2 normalization correction (the ceiling formula)

The original (§1, §2-P2) used the half-force convention: floor
`2μ/(uδ)` with `s_eff = u·δ`. **Corrected** (colleague review, 2026-12-11;
independently verified): the genic gBGC selection coefficient is
`s = 2·u·δ` — a W/S heterozygote transmits the strong allele with probability
`1/2 + δ` conditional on a conversion covering the site, `1/2 + u·δ` per
generation, giving `Δp = 2uδ·pq` (the drive-to-selection factor of 2;
`Transmission.lean`'s net drive; Clessin et al. 2025). Consequently:

- ceiling: `π_W/S ≤ μ_S→W/(u·δ)` (was `2μ/(u·δ)`) — proved in
  `AsymmetricMutation.heterozygosity_le_ceiling`;
- crossover: `Nₑ* = 1/(4·u·δ)` (was `1/(2uδ)`);
- composition equilibrium: `f* = μ/(2·u·δ)`;
- scaled strength: `γ = 8·Nₑ·u·δ`.

P2's magnitude comparison is restated as a **height budget**: at `μ = 10⁻⁸`,
`u ∈ [7, 8.75]×10⁻⁶`, `δ ∈ [0.08, 0.28]` (the full measured CI), the corrected
W/S-stratum ceiling spans `[0.004, 0.018]`. The total-π quantities compare
against the stratum-converted interval (÷ f_ch ≈ 0.76): the core cap (0.0127),
the total cap (0.0165), and the survey pile (0.0049) all sit within the
measured parameters' full ranges once the stratum conversion is stated. The earlier point-estimate
agreement ("within 12%") used the half-force convention and is withdrawn.
Budget items: the within-individual-vs-published concordance (wild-only median
r = 1.33, closing ~1/3 of the central gap), CpG inflation of `π_ch` (10–26%),
the `μ_S→W` definition, species variation in `u`/`δ`, or the class-blind
compressor owning the cap. Note the direction of effect: published `u` are
lower bounds; larger true `u` *lowers* the ceiling and *worsens* the central
discrepancy — "u is underestimated" is not an available reconciliation.

## A3. Pairwise-relative asymmetry (divergence-arm estimand)

The divergence pipeline uses one extant relative per focal species; the
substitution-level conversion asymmetry is **pairwise**, not terminal-branch.
The pre-registered-style per-clade coalescent gradients (computed
terminal-branch-style) are superseded by the **pooled pairwise-relative**
estimate: canonical-orientation one-row-per-pair PGLS of signed asymmetry on
the `log₁₀ Nₑ` difference, +0.054 per decade (p = 3.7×10⁻⁹, n = 325 pairs;
clustered two-row sensitivity +0.036, p = 0.0018). Per-clade slopes are
method-dependent (canonical PGLS retains fishes and birds; the clustered
version retains fishes and mammals) and are reported as exploratory;
the earlier "every major clade" claim is withdrawn.

## A4. Post hoc analyses, declared as such

Not pre-registered; adopted during the survey with dates in the repo history:

- **Two-compartment partition** (orthologous core / fast fringe / saturated
  junk, 1 Mb windows). This SUPERSEDES the original §5.5 triage rule
  ("primary analysis excludes flagged species; sensitivity includes them;
  both reported"): nothing is excluded; junk is partitioned and reported as
  data. The pre-declared limit (L = 0.0165) is defined on core strata.
- **Species-specific composition nulls** (CpG-excluded) and the frontier
  own-null comparison (~1.21×); the cap-ratio-vs-null quotient is retired
  (max/max over a median null; no clean interpretation).
- **Concordance / calibration budget** (`swdef_audit/height_concordance.tsv`).
- **Neutrality-deficit metric** (per-species distance below the limit;
  `swdef_audit/deficit_ranking.tsv`).
- **Within-genome triad** (finch/stickleback/chicken; `f6b_within_genome_triad.R`,
  `g3_pooled_vs_within.R`) — the pooled-vs-within-chromosome side-by-side was
  run before interpretation per review.

## A5. P3 and P4 status

- **P3 (GC3 composition signature):** the GC3 arm was cut during the survey
  (Tier-3 noise; see repo history) and superseded by the substitution-class /
  stratified analyses (class-mix gradients, composition nulls). The
  pre-declared *direction* survives in the stratified framework; the
  pre-registered *estimand* (GC3) is not reported.
- **P4 (PSMC demographic noise):** not delivered — the PSMC arm is blocked
  (recorded in the objective-surface doc); the demographic-lag separation
  remains open.

## A6. Data-integrity records (same date)

- `variant_classes/all.tsv` (legacy) has a row-eroded header/data drift:
  only 188/1042 rows have the f21-consistent layout; the two authoritative
  sum rules pass 1038/1042. The only safe reader is
  `species_rates_from_counts.tsv` (built on the two sum rules).
- Six non-vertebrate/unclassified rows excluded from vertebrate claims
  (509 vertebrates stated).
- The screen is a coarse triage, not a junk filter (retained-haplotig cases
  passed at 11.6%–58% dirty); the partition, not the screen, handles junk.

---

*This amendment is the dated supersession packet for the items above. The
manuscript reports P1's failure as written, the corrected normalization, the
pairwise-relative estimand, and each post hoc analysis under its own label.*
