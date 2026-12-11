# Exploratory analyses — not in the paper

Artifacts here are **not citable results** and are not referenced by
`manuscript.typ` or `supplement.typ`. They are kept so the reasoning is
reproducible and so the same idea is not re-attempted without knowing why it
was set aside.

## `central_gbgc_weighted_fit.py` — census-weighted upper-quantile fit

**Question.** A species' within-individual heterozygosity reflects its
long-term coalescent `N_e`, not its current census. At small census, `π` is
dominated by drift and recent history (bottleneck, founding, admixture), so
those species are noisy about where the ceiling sits; large-census
populations are closer to equilibrium and should carry more information about
the ceiling. Encode that as `w_i = (N_c,i / median N_c)^gamma` and fit the
W/S-stratum neutral+gBGC expectation by weighted pinball loss at level `τ`.

**Verdict: held out of the paper.** Both review lanes agreed. The estimator
degenerates:

| γ | effective species `1/Σw²` | share carried by Electrona | share in top 5 |
|---|---|---|---|
| 0.00 | 275 | 0.4% | 1.8% |
| 0.25 | 51 | 9% | 26% |
| 0.50 | 4.2 | 41% | 83% |
| 0.75 | 2.3 | 62% | 98% |
| 1.00 | 1.8 | 73% | 99.9% |

With census spanning eleven decades, a power-law weight collapses the sample
onto one or two species. The apparent "convergence" of the ceiling to
`0.0112` for `γ ≥ 0.5` is a one/two-species fit (Electrona's neighbourhood),
not an equilibrated-population estimate, and therefore is not independent
support for the ceiling. The only defensible point in the surface, `γ = 0.25`
(ESS 51, ceiling `0.0121`), reproduces the unweighted high-census envelope
below and so adds no information.

**`τ = 1.0` is excluded.** The weighted pinball loss is flat at zero for any
curve covering every point, so the grid returns `uδ → 1e-12` and a spurious
ceiling of `1e4`. Those rows were a grid artifact and are not emitted.

**What the paper uses instead.** The equilibrated-end idea is already in the
manuscript, transparently and without arbitrary weights, as the `N_c ≥ 10^7`
one-sided envelope in `analysis/central_gbgc_fit.py` (`uδ = 8.23e-7`, W/S
ceiling `0.01215`, binding *Peromyscus maniculatus*, n = 82; all 109 species
in the regime give the same value), together with the cap-implied `uδ = 7.9 ×
10^-7` in the height budget.

**If this is ever revived**, the minimum presentation is: the full
`(γ, τ)` surface, the effective sample size, the top-weight shares, and the
`τ = 1` caveat — with no single ceiling quoted as an estimate.

Run: `python3 analysis/exploratory/central_gbgc_weighted_fit.py`
